"""Private sky mask from external positions and counts. Never reads Photdis distances."""

from pathlib import Path
import hashlib, json, os
import numpy as np
import pandas as pd
import healpy as hp
from prepare import index, inside, shifted
from p0 import A, D

X = Path(os.environ["X"])
Y = Path("manifests/aj28")
roster = D / "data/three_results_20261203/inputs/fixed_review_clusters.npz"
names = {"6205": "M13", "7099": "M30", "6341": "M92", "6362": "NGC_6362"}
bands = ["lt18", "18-20", "20-21", "21-22", "22-23"]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def orbit():
    assert (
        sha(X / "orbits.txt")
        == json.loads(
            Path(
                "manifests/publication_closeout_20261201/hugs/anchor_selection.json"
            ).read_text()
        )["source_sha256"]["orbits_table.txt"]
    )
    d = {}
    for line in (X / "orbits.txt").read_text().splitlines():
        w = line.split()
        if w and w[0][4:] in names:
            d[w[0][4:]] = np.array([w[i] for i in (1, 2, 10, 12)], float)
    assert set(d) == set(names)
    return d


def sample():
    d = (
        pd.read_csv(
            X / "rr.tsv", sep="\t", comment="#", dtype=str, keep_default_na=False
        )
        .iloc[2:]
        .apply(lambda v: v.str.strip())
        .reset_index(drop=True)
    )
    for k in d:
        if k not in ("ID", "Sys", "ACc", "GaiaDR2"):
            d[k] = pd.to_numeric(d[k], errors="coerce")
    assert (
        len(d) == d.ID.nunique() == 6971
        and len(d.drop_duplicates(["RAJ2000", "DEJ2000"])) == 6971
    )
    assert (
        np.isfinite(d[["RAJ2000", "DEJ2000", "mu", "Per", "Amp", "Nobs"]]).all().all()
    )
    assert d.ACc.eq("True").sum() == 11
    return d, d[["RAJ2000", "DEJ2000"]].values, d.ACc.eq("False").values


def plan():
    d, pos, valid = sample()
    faint = ((d.rmag0 + d.Ar) >= 21.75).values & valid & d.Sys.eq("").values
    scan = index[~index.north].copy()
    n = np.stack([inside(pos, k, 0.02) for k in scan.partition])
    scan["faint"] = (n & faint).sum(1)
    scan["total"] = (n & valid).sum(1)
    scan = scan[scan.fits_bytes <= 100_000_000].sort_values(
        ["faint", "total", "partition"], ascending=[False, False, True]
    )
    pilot = scan.head(10)
    # Expansion bound based on published photometry alone, independent of predictions.
    extend = scan.iloc[10:40]
    add = extend.faint.sum() >= 30
    use = scan.head(40 if add else 10)
    center = np.stack(list(orbit().values()))[:, :2]
    cp = index[index.partition.map(lambda v: inside(center, v, -0.15).any())]
    parts = pd.concat([use, cp]).drop_duplicates("partition")
    rows = []
    masks = {}
    for key, g in [("pilot", pilot), ("expansion", extend), ("combined", use)]:
        keep = np.logical_or.reduce([inside(pos, k, 0.02) for k in g.partition])
        masks[key] = keep
        rows.append(
            dict(
                area=key,
                parts=len(g),
                in_rect=keep.sum(),
                valid=(keep & valid).sum(),
                faint_priority=(keep & faint).sum(),
                blocks=len(
                    np.unique(hp.ang2pix(8, *pos[keep].T, lonlat=True, nest=True))
                ),
                summary_bytes=g.fits_bytes.sum(),
            )
        )
    assert not (masks["pilot"] & masks["expansion"]).any()
    print(rows, len(cp))
    pd.DataFrame(rows).to_csv(Y / "footprint.csv", index=False)
    search = np.vstack([pos, shifted(pos)])
    np.savez(
        X / "lookup.npz",
        parts=parts.partition.to_numpy(str),
        sha=parts.fits_sha256.to_numpy(str),
        centers=center,
        **masks,
        **{k: search[inside(search, k, -0.01)] for k in parts.partition},
    )


def historical():
    assert (
        sha(roster)
        == json.loads(
            Path("manifests/three_results_20261203/input_receipt.json").read_text()
        )["fixed_review_clusters"]["sha256"]
    )
    t = dict(np.load(roster))
    assert (t["TYPE"] == b"PSF").all() and not t["in_common_training"].any()
    assert len(np.unique(t["ls_id"])) == 34045
    q = np.load(A / "joined.npy")
    j = q[np.searchsorted(q["ls_id"], t["ls_id"])]
    for k, other in [("ls_id", "ls_id"), ("r", "common_observed_r")]:
        np.testing.assert_array_equal(j[k], t[other])
    rows = []
    for k in names.values():
        z = t["system"] == k
        mu, sigma = [
            np.unique(t[name][z]).item() for name in ("mu", "scale_common_sigma")
        ]
        for b, mag in enumerate(bands):
            m = z & (np.digitize(j["r"], [18, 20, 21, 22]) == b)
            rows.append(
                dict(
                    system=k,
                    mu=mu,
                    sigma_mu=sigma,
                    d_kpc=10 ** ((mu - 10) / 5),
                    r=mag,
                    roster=m.sum(),
                    has_pdf=(m & np.isfinite(j["w"])).sum(),
                    ir=j["ir"][m].sum(),
                )
            )
    pd.DataFrame(rows).to_csv(Y / "heldout.csv", index=False)
    return t


if __name__ == "__main__":
    historical()
    plan()
