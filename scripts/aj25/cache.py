"""Recover release statistics from archived forecasts on a shared compute node."""

import os, sys, time
from pathlib import Path
import numpy as np
import fitsio
from validation import read_predictions, distance_pit, signed_selection, evaluate
from prepare import ROOT, FROZEN, doc
from final_a import context
from photdis.baseline_v0 import summaries

assert os.getenv("SLURM_JOB_ID")
t = time.time()
cat = ROOT.parent / "final_a_catalogue_20261208"
dest = Path(__file__).resolve().parent
for side in ("north", "south"):
    path = min(
        (cat / "fits").glob(side + "*.fits"),
        key=lambda f: abs(f.stat().st_size - 3000000),
    )
    a = fitsio.read(path)
    print(path.name, len(a), time.time() - t, flush=True)
    np.save(dest / (side + ".npy"), a)
    (dest / (side + ".txt")).write_text(path.stem)
centers = [head.centers for head in context()[0]]
for role in ["reference", "coverage"]:
    p = dict(np.load(ROOT / (role + ".npz")))
    assert (p["TYPE"] == b"PSF").all()
    z = read_predictions(role, p)
    n = len(p["ls_id"])
    row = z["row"]
    q = np.full((n, 5), np.nan)
    q[row] = z["mu"]
    mm = np.zeros(n, bool)
    for i, c in enumerate(centers):
        ids = np.flatnonzero(p["use_w1"][row] == bool(i))
        for j in range(0, len(ids), 2048):
            k = ids[j : j + 2048]
            mm[row[k]] = summaries(z["mass"][k, : len(c)][:, ::-1], c)[2]
    np.savez(dest / (role + "_q.npz"), ls_id=p["ls_id"], mu=q, multi=mm)
    print(role, len(row), time.time() - t, flush=True)
    if role == "reference":
        out = {}
        for k in ("specdis", "spdist"):
            ref = np.c_[
                p[k + "_mu"] + doc(FROZEN / "training/scales.json")["offset_mu"][k],
                p[k + "_sigma_mu"],
            ]
            ref[~p[k + "_qualified"]] = np.nan
            out[k] = distance_pit(z, ref, n)
        _, signed, _ = evaluate(p, z, {})
        sn, cond = signed_selection(p, z, signed)
        np.savez(dest / "pit.npz", **out, gaia=cond[:, 1], signed=signed, sn=sn)
    del z
print("done", time.time() - t)
