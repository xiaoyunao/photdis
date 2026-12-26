"""Run only interactively inside a shared CPU allocation. Emit private neighbourhoods."""

from pathlib import Path
import os, sys, hashlib
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
import healpy as hp

assert os.environ.get("SLURM_JOB_ID")
data, work = map(Path, sys.argv[1:])
q = dict(np.load(work / "lookup.npz"))


def tree(pos):
    return cKDTree(hp.ang2vec(*pos.T, lonlat=True))


out = []
for part, sha in zip(q["parts"], q["sha"]):
    file = data / "fits" / (part + ".fits")
    with fits.open(file, memmap=True) as hdus:
        h = hdus[1]
        dtype = h.columns.dtype.newbyteorder(">")
        assert h.header["NAXIS1"] == dtype.itemsize
        assert h.columns["DIST_P50_KPC"].unit == "kpc"
        buf = file.read_bytes()
        assert hashlib.sha256(buf).hexdigest() == sha
        a = np.frombuffer(
            buf, dtype, count=h.header["NAXIS2"], offset=h.fileinfo()["datLoc"]
        )
        assert (np.char.strip(a["TYPE"]) == b"PSF").all()
        assert (a["R_COMMON"] < 23).all() and ((a["EBV"] >= 0) & (a["EBV"] < 0.1)).all()
        pos = hp.ang2vec(a["RA"], a["DEC"], lonlat=True)
        m = (
            tree(q["centers"]).query(pos, distance_upper_bound=np.deg2rad(0.14))[0]
            < np.inf
        )
        if len(q[part]):
            m |= (
                tree(q[part]).query(pos, distance_upper_bound=np.deg2rad(7 / 3600))[0]
                < np.inf
            )
        r = a[m]
        z = {
            k: r[k]
            for k in "TYPE LS_ID SOURCE_ID RA DEC R_COMMON ROUTE DIST_P50_KPC EBV MASKBITS".split()
        }
        for key in ["HAS_PDF", "W1_USED", "NORTH"]:
            assert np.isin(r[key], [70, 84]).all()
            z[key] = r[key] == 84
        for (
            key
        ) in "MAG0 FRACFLUX NOBS FRACMASKED FRACIN FLUX FLUX_IVAR MW_TRANSMISSION".split():
            z[key] = np.stack([r[key + "_" + b] for b in "GRZ"], axis=1)
        out.append(z)
        print(len(out), len(r), flush=True)
np.savez_compressed(
    work / "window.npz",
    **{k: np.concatenate([a[k] for a in out]) for k in out[0]},
    digest=q["sha"]
)
