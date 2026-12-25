"""Count locked width selection and join only pre-existing rosters; never read full NPZ archive."""

from pathlib import Path
import numpy as np, os, sys, csv, time, hashlib
from astropy.io import fits
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

assert os.environ.get("SLURM_JOB_ID")
dest = Path(__file__).resolve().parent
root = dest.parents[1] / "data"
cat = root / "final_a_catalogue_20261208"
t = time.monotonic()
files = [
    "science_closeout_20261208/reference",
    "science_closeout_20261208/coverage",
    "three_results_20261203/inputs/fixed_review_clusters",
    "mixed_sky_20261203/rosters/GD-1",
    "unified_sample_20261127/deep/E-COSMOS/matched",
    "unified_sample_20261127/deep/ELAIS-N1/matched",
]
rosters = []
for f in files:
    s = np.load(root / (f + ".npz"))
    assert (s["TYPE"] == b"PSF").all()
    rosters.append(s["ls_id"])
ids = np.unique(np.concatenate(rosters))
cols = "LS_ID TYPE R_COMMON HAS_PDF MULTIMODAL DIST_P16_KPC DIST_P50_KPC DIST_P84_KPC W1_USED".split()


def read(info):
    start = time.monotonic()
    f = cat / info["fits"]
    assert f.stat().st_size == int(info["fits_bytes"]) and (
        cat / info["pdf"]
    ).stat().st_size == int(info["pdf_bytes"])
    raw = f.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == info["fits_sha256"]
    a = {}
    data = np.frombuffer(raw, dtype=layout, count=int(info["rows"]), offset=startbyte)
    for k in cols:
        v = data[k]
        if v.dtype == np.int8:
            assert ((v == 84) | (v == 70)).all()
            v = v == 84
        a[k] = v.copy()
    assert len(a["LS_ID"]) == int(info["rows"]) and a["HAS_PDF"].sum() == int(
        info["supported"]
    )
    assert (a["TYPE"] == b"PSF").all()
    r = a["R_COMMON"]
    ok = a["HAS_PDF"]
    d = a["DIST_P50_KPC"]
    w = (a["DIST_P84_KPC"] - a["DIST_P16_KPC"]) / (2 * d)
    take = ok & (w <= 0.20)
    ix = np.searchsorted(ids, a["LS_ID"]).clip(0, len(ids) - 1)
    keep = ids[ix] == a["LS_ID"]
    rb = np.digitize(r, [18, 20, 21, 22])
    n = np.stack(
        [
            np.bincount(rb[mask], minlength=5)
            for mask in (
                np.ones(len(r), bool),
                ok,
                take,
                take & a["W1_USED"],
                take & a["MULTIMODAL"],
            )
        ]
    )
    z = np.rec.fromarrays(
        [
            a["LS_ID"][keep],
            r[keep],
            d[keep],
            w[keep],
            a["MULTIMODAL"][keep],
            a["W1_USED"][keep],
        ],
        names="ls_id,r,d,w,multi,ir",
    )
    return n, z, time.monotonic() - start


index = list(csv.DictReader((cat / "reports/partition_index.csv").open()))
assert len(index) == 1730
with fits.open(cat / index[0]["fits"]) as hd:
    layout = hd[1].data.dtype
    startbyte = hd[1].fileinfo()["datLoc"]
for example in ("north", "south"):
    stem = (dest / (example + ".txt")).read_text()
    info = next(q for q in index if q["partition"] == stem)
    check = read(info)
    standard = fits.getdata(cat / info["fits"])
    test = standard.HAS_PDF & (standard.DIST_ERR_KPC / standard.DIST_KPC <= 0.20)
    assert test.sum() == check[0][2].sum()
print("probe OK", time.monotonic() - t, flush=True)
results = []
with ProcessPoolExecutor(3, mp_context=get_context("fork")) as ex:
    for i, item in enumerate(ex.map(read, index)):
        results.append(item)
        if i in (0, 9) or i % 100 == 99:
            print(i + 1, time.monotonic() - t, item[2], flush=True)
counts = np.stack([q[0] for q in results])
print("counts", counts.sum(0), flush=True)
assert counts[:, 0].sum() == 293399980 and counts[:, 1].sum() == 266101366
z = np.concatenate([q[1] for q in results])
z.sort(order="ls_id")
np.save(dest / "joined.npy", z)
np.save(dest / "counts.npy", counts)
print("id match", len(ids), len(z), time.monotonic() - t, flush=True)
np.testing.assert_array_equal(ids, z["ls_id"])
