"""Allocated node only. Recover missing columns for the fixed rosters. Outputs stay private."""

from pathlib import Path
import numpy as np, os, sys, json, hashlib, platform, astropy
from astropy.io import fits

assert os.environ.get("SLURM_JOB_ID")
data, out = map(Path, sys.argv[1:])
u = data / "unified_sample_20261127"
s = u / "references"
facts = dict(
    python=platform.python_version(), numpy=np.__version__, astropy=astropy.__version__
)


def meta(p):
    return json.loads(p.read_text())


def read(path, digest):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(2**22), b""):
            h.update(b)
    assert digest == h.hexdigest(), path.name
    facts[str(path.relative_to(data))] = digest
    return np.load(path, allow_pickle=False)


def write(name, **z):
    with (out / name).open("xb") as file:
        np.savez_compressed(file, **z)


if not os.environ.get("DEEP_ONLY"):
    p = read(
        data / "science_closeout_20261208/reference.npz",
        "0aa599fe2c09ade1aab88c7e56a712349e07aed5dcce16e08db11c0aaeb14616",
    )
    assert (p["TYPE"] == b"PSF").all()
    q = {"ls_id": p["ls_id"]}
    for name in ("specdis", "spdist"):

        def inp(tag, receipt):
            path = s / (name + tag + ".npz")
            d = meta(s / (receipt + ".json"))["outputs"]
            return read(path, d[path.name] if path.name in d else d[name]["sha256"])

        m = inp("_all_matches", "spectra_matches")
        k = inp("_gaia_key_only", "positionless_gaia")
        a = inp("_source_index", "spectra_sources")
        assert all((v["TYPE"] == b"PSF").all() for v in (m, k))

        def gather(key):
            return np.r_[m[key][m["accepted"]], k[key]]

        ids = gather("ls_id")
        order = ids.argsort()
        pos = np.searchsorted(ids[order], q["ls_id"]).clip(max=len(ids) - 1)
        valid = ids[order[pos]] == q["ls_id"]
        rows = gather("row")[order[pos]]
        for col in [
            "parameter_quality",
            "teff",
            "logg",
            "feh",
            "rvs_index",
            "qualified",
        ]:
            arr = a[col][rows]
            q[name + "_" + col] = np.where(
                valid,
                arr,
                (
                    False
                    if arr.dtype.kind == "b"
                    else -1 if col == "rvs_index" else np.nan
                ),
            )
        print(name, valid.sum(), flush=True)
    if (out / "rvs.npz").exists():
        for k, v in np.load(out / "rvs.npz").items():
            np.testing.assert_array_equal(v, q[k])
    else:
        write("rvs.npz", **q)
for field in ("ELAIS-N1",):
    folder = u / "deep" / field
    c = meta(folder / "complete.json")
    t = read(folder / "matched.npz", c["products"]["matched.npz"])
    assert (t["TYPE"] == b"PSF").all()
    path = u / "deep/inputs" / (field.removeprefix("E-") + "-HSCpipe-Phosphoros.fits")
    assert path.stat().st_size == c["source_bytes"]
    facts[field + "_source_sha256_receipt"] = c["remote_hash_receipt"]
    if (out / (field + ".npz")).exists():
        continue
    with fits.open(path, memmap=True) as f:
        h = f[1]
        # Pull only fixed counterpart rows before decoding FITS logical columns.
        ix = t["deep_row"]
        order = ix.argsort()
        raw = np.asarray(h.data)[ix[order]][order.argsort()]
        np.testing.assert_array_equal(raw["ID"], t["deep_id"])

        def get(col):
            v = raw[col]
            if h.columns[col].format == "L":
                assert np.isin(v, [70, 84]).all()
                return v == 84
            return v

        z = {"deep_row": ix}
        for key in [
            "isCompact",
            "isOutsideMask",
            "isStarTemp",
            "isStar",
            "Likelihood-Log_star",
            "Likelihood-Log",
            "Posterior-Log",
        ]:
            z[key] = get(key)
        for key in [
            "FLUX_CMODEL",
            "FLUXERR_CMODEL",
            "isClean",
            "notObserved",
            "isNoData",
            "hasBadPhotometry",
            "isDuplicated",
            "isCompact",
            "isParent",
            "isSky",
        ]:
            z[key + "_bands"] = np.stack(
                [get(key + "_" + b) for b in t["bands"][:5]], axis=1
            )
        write(field + ".npz", **z)
    print(field, len(ix), flush=True)
(out / ("deep.json" if os.environ.get("DEEP_ONLY") else "inputs.json")).write_text(
    json.dumps(facts, indent=2)
)
