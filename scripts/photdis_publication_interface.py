"""Inventory frozen catalogue shards and build a portable real-source readback."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import sys

import numpy as np

from photdis.stage1 import require_compute
from photdis_closeout_common import FROZEN, atomic_npz, csv_rows, read, save_json, sha, verified_input

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "publication_closeout_unified"))
from read_source import files, read_source


EXAMPLES = ("north_sweep-090p060-095p065", "south_sweep-350m085-355m080")


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def visit_records():
    sample = FROZEN / "sample/complete.json"
    sample_index = json.loads(verified_input(sample.with_name("partitions.json"), sample,
                              json.loads(sample.read_text())["partitions_sha256"]).read_text())
    sample_index = {Path(row["path"]).parent.name:row for row in sample_index if row["counts"]["sample"]}
    delivery = FROZEN / "delivery/complete.json"
    info = json.loads(delivery.read_text())
    index = table(verified_input(delivery.with_name("partition_index.csv"), delivery, info["output_index_sha256"]))
    assert len(index) == len(sample_index) == 1730 == info["output_partitions"]
    fits = FROZEN.parent / "20261130"
    export = FROZEN.parent / "20261130_export"
    export_rows = table(export / "partition_index.csv")
    by_name = {Path(row["file"]).stem: row for row in export_rows}
    assert by_name.keys() == sample_index.keys()
    inventory = []
    for record in index:
        name = record["partition"]
        source, state, pdf = files(FROZEN, name)
        rec = state.with_name("complete.json")
        registered = json.loads(verified_input(rec, delivery, record["receipt_sha256"]).read_text())
        n, support = (int(record[k]) for k in ("rows", "supported"))
        assert Path(sample_index[name]["path"]) == source
        assert n == registered["sources"] == sample_index[name]["counts"]["sample"]
        assert support == n - registered["missing"] and registered["binding"]["source"] == sample_index[name]["sha256"]
        for role, path, count, digest in (
            ("sample", source, n, sample_index[name]["sha256"]),
            ("state", state, n, registered["outputs"][state.name]),
            ("pdf", pdf, support, registered["outputs"][pdf.name]),
            ("shard_receipt", rec, None, record["receipt_sha256"]),
        ):
            inventory.append(dict(product="unified_npz", partition=name, role=role,
                                  path=str(path.relative_to(FROZEN)), rows=count, bytes=path.stat().st_size,
                                  checksum=digest, method="registered SHA-256"))
        f_info = by_name[name]
        path = fits / f"{name}.fits"
        from astropy.io import fits as fits_io
        header = fits_io.getheader(path, 1)
        assert header["NAXIS2"] == n
        assert path.stat().st_size == int(f_info["bytes"])
        inventory.append(dict(product="20261130_fits", partition=name, role="point_source_summary",
                              path=path.name, rows=n, bytes=path.stat().st_size,
                              checksum=header["CHECKSUM"], method="registered FITS header checksum"))
    sky = FROZEN/"delivery/catalogue_sky.npz"
    inventory.append(dict(product="unified_npz", partition="", role="aggregated_sky", path=str(sky.relative_to(FROZEN)),
                          rows=None, bytes=sky.stat().st_size, checksum=info["output_sky_sha256"], method="registered SHA-256"))
    assert sum(int(x["rows"]) for x in inventory if x["role"] == "sample") == info["unique_sources"] == 293399980
    assert sum(int(x["rows"]) for x in inventory if x["role"] == "pdf") == info["with_pdf"] == 271296776
    return inventory


def example(output):
    manifest, samples = [], []
    fixture = output / "example"
    for part in EXAMPLES:
        p, s, h = map(read, files(FROZEN, part))
        np.testing.assert_array_equal(p["ls_id"], s["ls_id"])
        assert np.all(p["TYPE"] == b"PSF")
        chosen = []
        for code in (0, 1, 2):
            for domain, bright in (("r<20", True), ("20<=r<23", False)):
                j = np.flatnonzero((s["state"] == code) & ((p["common_observed_r"] < 20) == bright))
                take = j[np.argsort(p["ls_id"][j])[:3]]
                chosen.extend(take)
                manifest.append(dict(partition=part, state=code, magnitude=domain, available=len(j), selected=len(take)))
        j = np.sort(chosen)
        pdf_rows = np.flatnonzero(s["state"][j] > 0)
        loc = np.searchsorted(h["row"], j[pdf_rows])
        np.testing.assert_array_equal(h["ls_id"][loc], p["ls_id"][j[pdf_rows]])
        fp, fs, fh = files(fixture, part)
        for f in (fp, fs):
            f.parent.mkdir(parents=True, exist_ok=True)
        atomic_npz(fp, **{key: value[j] for key, value in p.items()}, production_row=j)
        atomic_npz(fs, **{key: value[j] for key, value in s.items()})
        atomic_npz(fh, **{key: h[key][loc] for key in ("mu_left","mass","ls_id","TYPE")},
                   row=pdf_rows, bin_width=h["bin_width"], n_bins=h["n_bins"])
        for i in j:
            source = int(p["ls_id"][i])
            actual = read_source(FROZEN, part, source, (5.,10.))
            mini = read_source(fixture, part, source, (5.,10.))
            assert actual == mini
            samples.append(mini)
    csv_rows(output / "example_selection.csv", manifest)
    save_json(output / "example_readback.json", samples)
    return samples


def run(output):
    output.mkdir(parents=True, exist_ok=True)
    inventory = visit_records()
    csv_rows(output / "catalogue_file_index.csv", inventory)
    samples = example(output)
    total = Counter()
    for row in inventory:
        total[row["product"], row["role"]] += row["bytes"]
    save_json(output / "interface_verification.json",
              dict(files=len(inventory), size_by_role={f"{p}/{r}":n for (p,r),n in sorted(total.items())},
                   tested_sources=len(samples), state_counts=dict(Counter(r["state"] for r in samples)),
                   quantile_max_error_mag=max(r["quantile_error_mag"] for r in samples if r["state"]),
                   layer_max_error=max(r["layer_error"] for r in samples if r["state"]),
                   input_receipts={str(p.relative_to(FROZEN.parent)):sha(p) for p in
                      (FROZEN/"sample/complete.json", FROZEN/"delivery/complete.json", FROZEN/"model/freeze.json",
                       FROZEN.parent/"20261130_export/complete.json")}))
    print(json.loads((output/"interface_verification.json").read_text()), flush=True)


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    args=cli.parse_args()
    require_compute()
    run(args.output)
