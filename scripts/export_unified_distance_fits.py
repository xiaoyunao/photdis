#!/usr/bin/env python3
"""Export the frozen Photdis distance summaries and DR11 photometry as flat sweep FITS."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import socket
from tempfile import TemporaryDirectory

import fitsio
import numpy as np


CORE = (
    ("LS_ID", "ls_id", "i8", ""), ("SOURCE_ID", "source_id", "i8", ""),
    ("TYPE", "TYPE", "S3", ""), ("RA", "RA", "f8", "deg"), ("DEC", "DEC", "f8", "deg"),
    ("L", "l", "f4", "deg"), ("B", "b", "f4", "deg"), ("EBV", "EBV", "f4", "mag"),
    ("MASKBITS", "MASKBITS", "i4", ""),
    ("R_NATIVE", "native_observed_r", "f8", "mag"), ("R_COMMON", "common_observed_r", "f8", "mag"),
)
BANDS = (
    ("MAG0", "common_mag0", "f8", "mag"), ("FLUX", "flux", "f4", "nanomaggy"),
    ("FLUX_IVAR", "flux_ivar", "f4", "nanomaggy**-2"),
    ("MW_TRANSMISSION", "mw_transmission", "f4", ""), ("NOBS", "nobs", "i2", ""),
    ("FRACMASKED", "fracmasked", "f4", ""), ("FRACIN", "fracin", "f4", ""),
    ("FRACFLUX", "fracflux", "f4", ""), ("PSFDEPTH", "psfdepth", "f4", "nanomaggy**-2"),
)
DISTANCES = (
    ("DIST_KPC", "f4", "kpc"), ("DIST_ERR_KPC", "f4", "kpc"),
    ("DIST_ERR_LO_KPC", "f4", "kpc"), ("DIST_ERR_HI_KPC", "f4", "kpc"),
    ("DIST_STATE", "u1", ""), ("REJECTED_FLUX_DRAWS", "i2", ""),
)
COLUMNS = [(name, dtype, unit) for name, _, dtype, unit in CORE] + list(DISTANCES) + [
    (f"{name}_{band}", dtype, unit) for name, _, dtype, unit in BANDS for band in "GRZ"
]
DTYPE = np.dtype([(name, dtype) for name, dtype, _ in COLUMNS])
UNITS = [unit for _, _, unit in COLUMNS]
STATE_NAMES = ("no_model_support", "bounded_pdf", "multimodal_pdf")


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_json(path, data):
    temporary = path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def load_index(source):
    receipt_path = source / "delivery/complete.json"
    receipt = json.loads(receipt_path.read_text())
    index_path = receipt_path.with_name("partition_index.csv")
    sample_path = source / "sample/partitions.json"
    sample_receipt = sample_path.with_name("complete.json")
    if (sha(index_path) != receipt["output_index_sha256"] or sha(sample_receipt) != receipt["sample"]
            or sha(sample_path) != json.loads(sample_receipt.read_text())["partitions_sha256"]):
        raise ValueError("Frozen source index does not match the production audit")
    keys = {Path(row["path"]).parent.name: row for row in json.loads(sample_path.read_text())
            if row["counts"]["sample"] > 0}
    with index_path.open(newline="") as stream:
        index = list(csv.DictReader(stream))
    if ({row["partition"] for row in index} != set(keys) or len(index) != len(keys)
            or len(index) != receipt["output_partitions"]
            or sum(int(row["rows"]) for row in index) != receipt["unique_sources"]
            or sum(int(row["supported"]) for row in index) != receipt["with_pdf"]):
        raise ValueError("Frozen source index has unexpected partitions or counts")
    return receipt, sha(receipt_path), [(row, keys[row["partition"]]) for row in index]


def distance_columns(out, z, expected):
    state = z["state"]
    if np.any(state > 2):
        raise ValueError("Unknown distance state")
    counts = np.bincount(state, minlength=3)
    if counts.tolist() != expected:
        raise ValueError("Source distance states differ from the production receipt")
    good = state > 0
    mu = z["mu_quantiles"]
    if mu.shape != (len(out), 5) or not np.all(np.isnan(mu[~good])):
        raise ValueError("Invalid shape or unsupported-row quantiles")
    middle = mu[good, 1:4].astype("f8")
    if not np.all(np.isfinite(middle)) or np.any(np.diff(middle, axis=1) < 0):
        raise ValueError("Unordered or non-finite supported quantiles")
    lo, mid, hi = np.power(10.0, (middle - 10.0) / 5.0).T
    values = (mid, (hi - lo) / 2, mid - lo, hi - mid)
    for (name, _, _), value in zip(DISTANCES[:4], values):
        out[name].fill(np.nan)
        out[name][good] = value
        if not np.isfinite(out[name][good]).all():
            raise ValueError(f"FITS conversion overflow in {name}")
    out["DIST_STATE"] = state
    draws = z["rejected_flux_draws"]
    if np.any(draws[good] >= 128) or np.any(draws[~good] != 0):
        raise ValueError("Unexpected rejected photometric draws")
    out["REJECTED_FLUX_DRAWS"] = draws
    return state, counts


def read_back(path, binding, count, out=None, probes=None):
    with fitsio.FITS(str(path)) as handle:
        hdu = handle[1]
        header = hdu.read_header()
        if (hdu.get_extname() != "PHOTDIS" or hdu.get_nrows() != count
                or hdu.get_colnames() != list(DTYPE.names) or header["EXPBIND"] != binding):
            raise ValueError(f"Unexpected FITS version, schema or row count in {path}")
        for i, unit in enumerate(UNITS, 1):
            if unit and header[f"TUNIT{i}"] != unit:
                raise ValueError(f"Inconsistent units on column {i} of {path}")
        hdu.verify_checksum()
        if out is not None:
            read = hdu.read(rows=probes)
            for name in DTYPE.names:
                got = read[name]
                if name == "TYPE" and got.dtype.kind == "U":
                    got = got.astype("S3")
                np.testing.assert_array_equal(got, out[name][probes], err_msg=f"{path.name} {name}")
        return np.array([header[f"STATE{i}"] for i in range(3)])


def export_one(entry):
    source, staged, binding, item = entry
    row, sample = item
    name = row["partition"]
    count = int(row["rows"])
    path = staged / f"{name}.fits"
    part = source / "production/production" / name
    receipt_path = part / "complete.json"
    if sha(receipt_path) != row["receipt_sha256"]:
        raise ValueError(f"Unexpected production receipt for {name}")
    receipt = json.loads(receipt_path.read_text())
    expected = receipt["states"]
    if receipt["binding"]["source"] != sample["sha256"] or receipt["sources"] != count or sum(expected[1:]) != int(row["supported"]):
        raise ValueError(f"Observation and prediction provenance differ for {name}")
    if path.exists():
        counts = read_back(path, binding, count)
        np.testing.assert_array_equal(counts, expected, err_msg=name)
        return name, counts.tolist(), path.stat().st_size

    out = np.empty(count, dtype=DTYPE)
    with np.load(sample["path"], allow_pickle=False) as s, np.load(part / "states.npz", allow_pickle=False) as z:
        for stored in ("ls_id", "source_id", "TYPE"):
            np.testing.assert_array_equal(s[stored], z[stored], err_msg=name)
        if not np.all(s["TYPE"] == b"PSF"):
            raise ValueError(f"Unexpected morphology in {name}")
        for output, stored, _, _ in CORE:
            out[output] = s[stored]
        for output, stored, _, _ in BANDS:
            values = s[stored]
            for i, band in enumerate("GRZ"):
                out[f"{output}_{band}"] = values[:, i]
        state, counts = distance_columns(out, z, expected)

    # Inspect at least one row from every present model state in the on-disk table.
    first = [int(np.argmax(state == k)) for k, n in enumerate(counts) if n]
    probes = np.unique(np.r_[np.linspace(0, count - 1, min(count, 32), dtype=int), first])
    header = {
        "SWEEP": name, "PHOTSYS": "N" if row["north"] == "True" else "S",
        "EXPBIND": binding, "DISTDEF": "PDF median",
        "ERRDEF": "(d84-d16)/2", "ERRLO": "d50-d16", "ERRHI": "d84-d50",
        **{f"STATE{i}": int(n) for i, n in enumerate(counts)},
    }
    with TemporaryDirectory(prefix=f".{name}-", dir=staged.parent) as temporary:
        scratch = Path(temporary) / path.name
        with fitsio.FITS(str(scratch), "rw") as handle:
            handle.write(out, extname="PHOTDIS", units=UNITS, header=header)
            handle[1].write_checksum()
        np.testing.assert_array_equal(read_back(scratch, binding, count, out, probes), counts, err_msg=name)
        scratch.rename(path)
    return name, counts.tolist(), path.stat().st_size


def run(source, output, control, workers):
    if not socket.gethostname().startswith("nid") or not os.environ.get("SLURM_JOB_ID"):
        raise RuntimeError("Run the full FITS export on an allocated NERSC compute node")
    if output.exists():
        raise FileExistsError(f"Output already exists: {output}")
    control.mkdir(exist_ok=True)
    with (control / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        receipt, frozen, items = load_index(source)
        exporter = sha(Path(__file__))
        binding = hashlib.sha256(f"{frozen}:{exporter}".encode()).hexdigest()
        staged = control / "staged"
        staged.mkdir(exist_ok=True)
        plan = {"source": str(source), "frozen_audit_sha256": frozen, "exporter_sha256": exporter,
                "export_binding": binding, "units": {c: u for c, _, u in COLUMNS if u}, "output": str(output)}
        plan_path = control / "plan.json"
        if plan_path.exists() and json.loads(plan_path.read_text()) != plan:
            raise ValueError("The staging directory is bound to a different export plan")
        write_json(plan_path, plan)

        pilot_names = {"north_sweep-090p060-095p065", min(
            (item[0] for item in items if item[0]["north"] == "False" and int(item[0]["rows"]) >= 1000),
            key=lambda row: int(row["rows"]))["partition"]}
        arguments = lambda item: (source, staged, binding, item)
        results = []
        for item in items:
            if item[0]["partition"] in pilot_names:
                result = export_one(arguments(item))
                results.append(result)
                print("Pilot verified:", result[0], result[1], flush=True)

        remaining = sorted((item for item in items if item[0]["partition"] not in pilot_names),
                           key=lambda item: -int(item[0]["rows"]))
        with ProcessPoolExecutor(max_workers=workers) as pool:
            for result in pool.map(export_one, map(arguments, remaining)):
                results.append(result)
                if len(results) % 100 == 0:
                    print(f"{len(results)}/{len(items)} sweeps verified", flush=True)

        want = {f"{item[0]['partition']}.fits" for item in items}
        found = {path.name for path in staged.iterdir()}
        counts = np.sum([x[1] for x in results], axis=0, dtype="i8")
        expected = [receipt["states"][name] for name in STATE_NAMES]
        if found != want or len(results) != len(items) or counts.tolist() != expected:
            raise ValueError("FITS export does not conserve source, state or partition counts")
        with (control / "partition_index.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(("file", "rows", *STATE_NAMES, "bytes"))
            writer.writerows((name + ".fits", sum(c), *c, size) for name, c, size in sorted(results))
        if output.exists():
            raise FileExistsError(f"Output already exists: {output}")
        staged.rename(output)
        complete = {**plan, "n_files": len(found), "n_sources": int(counts.sum()),
                    "with_pdf": int(counts[1:].sum()), "states": dict(zip(STATE_NAMES, counts.tolist())),
                    "total_bytes": sum(x[2] for x in results), "job_id": os.environ["SLURM_JOB_ID"],
                    "partition_index_sha256": sha(control / "partition_index.csv")}
        write_json(control / "complete.json", complete)
        print(json.dumps(complete), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--control", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=8)
    options = parser.parse_args()
    run(options.source, options.output, options.control, options.workers)
