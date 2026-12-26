"""Small private projections. Invoke only inside the shared allocation."""

import os, sys, time, hashlib, io, json, traceback
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
import healpy as hp
import fitsio

assert os.environ.get("SLURM_JOB_ID")
base, out = map(Path, sys.argv[1:3])
old = base / "unified_sample_20261127"
deep = old / "deep"
q = dict(np.load(out / "queries.npz"))


def xyz(ra, dec):
    return hp.ang2vec(ra, dec, lonlat=True)


def layout(file):
    with fits.open(file, memmap=True) as f:
        h = f[1]
        d = h.columns.dtype.newbyteorder(">")
        assert d.itemsize == h.header["NAXIS1"]
        return d, h.fileinfo()["datLoc"], h.header["NAXIS2"]


def checked(file, digest):
    buff = file.read_bytes()
    assert hashlib.sha256(buff).hexdigest() == digest
    return buff


def phot():
    reg = {
        Path(r["path"]).stem: r
        for r in json.loads((old / "training/registry.json").read_text())
    }
    for part, sha in zip(q["parts"], q["sha"]):
        path = base / "final_a_catalogue_20261208/fits" / (part + ".fits")
        d, off, n = layout(path)
        r = np.frombuffer(checked(path, sha), dtype=d, offset=off, count=n)
        assert (np.char.strip(r["TYPE"]) == b"PSF").all()
        ra, dec = r["RA"], r["DEC"]
        keep = np.isin(hp.ang2pix(64, ra, dec, nest=True, lonlat=True), q["cells"])
        keep |= np.hypot(ra - q["acs"][0], dec - q["acs"][1]) < 0.55
        if len(q[part]):
            tree = cKDTree(xyz(*q[part].T))
            keep |= (
                tree.query(xyz(ra, dec), distance_upper_bound=np.deg2rad(15 / 3600))[0]
                < np.inf
            )
        t = r[keep]
        z = {
            k: t[k]
            for k in "LS_ID SOURCE_ID RA DEC R_COMMON DIST_P16_KPC DIST_P50_KPC DIST_P84_KPC ROUTE".split()
        }
        for k in "NORTH HAS_PDF W1_USED W1_ELIGIBLE".split():
            assert set(np.unique(t[k])) <= {70, 84}
            z[k] = t[k] == 84
        for k in "MAG0 FLUX FLUX_IVAR MW_TRANSMISSION".split():
            z[k] = np.column_stack([t[k + "_" + b] for b in "GRZ"])
        with np.load(
            io.BytesIO(
                checked(
                    old / "training/registry" / (part + ".npz"), reg[part]["sha256"]
                )
            )
        ) as g:
            role = g["reference_role"] == 0
            anchor = (
                role
                & g["gaia_geometry_quality"]
                & (g["specdis_qualified"] | g["spdist_qualified"])
            )
            for flag, m in [("cal", role), ("anchor", anchor)]:
                z[flag] = np.isin(t["LS_ID"], g["ls_id"][m]) | (
                    (t["SOURCE_ID"] > 0) & np.isin(t["SOURCE_ID"], g["source_id"][m])
                )
        np.savez_compressed(out / (part + ".npz"), **z)
        print(part, len(t), z["anchor"].sum(), flush=True)


def spec():
    root = Path("/global/cfs/cdirs/desi/public/dr1/spectro/redux/iron/healpix")
    assert root.is_dir()
    rows = []
    files = []
    for cell in q["cells"]:
        for f in sorted(root.glob(f"*/*/{cell//100}/{cell}/redrock-*.fits")):
            with fitsio.FITS(str(f)) as h:
                a = h["REDSHIFTS"].read(
                    columns="TARGETID SPECTYPE ZWARN DELTACHI2".split()
                )
                fields = "TARGETID TARGET_RA TARGET_DEC OBJTYPE REF_EPOCH PMRA PMDEC DESI_TARGET".split()
                b = h["FIBERMAP"].read(
                    columns=[k for k in fields if k in h["FIBERMAP"].get_colnames()]
                )
                assert np.array_equal(a["TARGETID"], b["TARGETID"])
                survey = f.parts[-5]
                cols = {k: a[k] for k in a.dtype.names}
                cols.update(
                    {
                        k: b[k] if k in b.dtype.names else np.zeros(len(b))
                        for k in fields[1:]
                    }
                )
                cols.update(
                    main=np.full(len(b), survey == "main"), cell=np.full(len(b), cell)
                )
                rows.append(cols)
                files.append(f.name)
    np.savez_compressed(
        out / "spectra.npz",
        files=files,
        **{k: np.concatenate([a[k] for a in rows]) for k in rows[0]},
    )
    print("spectra", len(files), sum(len(a["TARGETID"]) for a in rows))


def cosmos():
    f = deep / "inputs/COSMOS-HSCpipe-Phosphoros.fits"
    d, off, n = layout(f)
    print("layout", off, n, d.itemsize)
    with np.load(deep / "E-COSMOS/matched.npz") as a:
        idx = a["deep_row"]
        ids = a["deep_id"]
    fd = os.open(f, os.O_RDONLY)

    def fetch(j):
        return os.pread(fd, d.itemsize, off + int(j) * d.itemsize)

    order = np.argsort(idx)
    with ThreadPoolExecutor(6) as ex:
        data = np.frombuffer(b"".join(ex.map(fetch, idx[order])), dtype=d)[
            np.argsort(order)
        ]
    os.close(fd)
    assert np.array_equal(data["ID"], ids)
    keys = "ID FLUX_PSF_HSC-I FLUX_CMODEL_HSC-I FLUXERR_CMODEL_HSC-I isCompact_HSC-I".split()
    np.savez_compressed(out / "cosmos.npz", **{k: data[k] for k in keys})
    print("cosmos", len(idx))


for name in sys.argv[3:]:
    try:
        globals()[name]()
    except Exception:
        traceback.print_exc()
