"""Freeze a compact, position-only lookup. All coordinates stay private."""

import numpy as np, pandas as pd, healpy as hp
from pathlib import Path
import os, re

J = Path(os.environ["J"])
H = Path("manifests/aj27")
index = pd.read_csv("manifests/final_catalogue_20261208/partition_index.csv")


def read(name):
    d = (
        pd.read_csv(
            J / (name + ".tsv"), comment="#", sep="\t", dtype=str, keep_default_na=False
        )
        .iloc[2:]
        .apply(lambda c: c.str.strip())
        .reset_index(drop=True)
    )
    assert (
        len(d)
        == {"west": 70840, "late": 46463}[name]
        == d.iloc[:, 14].nunique()
        == len(d.drop_duplicates(["RAJ2000", "DEJ2000"]))
    )
    for k in d:
        if k not in ["objID", "ObjID", "QW", "fWcc", "f2c", "Q2", "src"]:
            d[k] = pd.to_numeric(d[k], errors="coerce")
    d["epoch"] = 2000 + ((d.MJDr if name == "west" else d.MJD) - 51544.5) / 365.25
    d["goodpm"] = (
        (d.e_pmRA > 0)
        & (d.e_pmDE > 0)
        & np.isfinite(d.pmRA + d.pmDE)
        & ((d.pmOK == 1) if name == "west" else True)
    )
    d["motion"] = np.hypot(d.pmRA, d.pmDE)
    return d


def positions(d, epoch=2016):
    dt = np.where(d.goodpm, epoch - d.epoch, 0) / 3600000
    return np.column_stack(
        [
            d.RAJ2000 + dt * d.pmRA.fillna(0) / np.cos(np.deg2rad(d.DEJ2000)),
            d.DEJ2000 + dt * d.pmDE.fillna(0),
        ]
    )


def box(part):
    lo, sg, lat, hi, sg2, top = re.search(
        r"(\d+)([pm])(\d+)-(\d+)([pm])(\d+)", part
    ).groups()
    return (
        int(lo),
        int(hi) or 360,
        int(lat) * (1 if sg == "p" else -1),
        int(top) * (1 if sg2 == "p" else -1),
    )


def inside(pos, part, margin=0):
    x, y = pos.T
    l, r, b, t = box(part)
    a = margin / np.cos(np.deg2rad(y))
    return (x >= l + a) & (x < r - a) & (y >= b + margin) & (y < t - margin)


def shifted(a):
    q = a.copy()
    q[:, 0] += 30 / 3600 / np.cos(np.deg2rad(q[:, 1]))
    return q


if __name__ == "__main__":
    pos = np.vstack([positions(read(k)) for k in ("west", "late")])
    idx = index.copy()
    idx["score"] = [inside(pos, p, 0.02).sum() for p in idx.partition]
    acs = pd.read_csv(J / "acs2.csv")[["ra", "dec"]].values
    assert len(acs) == 86924
    fields = []
    for p in idx.partition:
        if inside(acs[::30], p, -0.03).any():
            fields.append(p)
    pick = (
        idx.sort_values(["score", "partition"], ascending=[False, True])
        .groupby("north")
        .head(16)
    )
    sample = idx[idx.partition.isin(fields + list(pick.partition))]
    parts = list(sample.partition)
    coords = np.vstack([pos, shifted(pos)])
    cells = []
    for part in parts:
        l, r, b, t = box(part)
        x, y = (l + r) / 2, (b + t) / 2
        cells.extend(
            hp.query_disc(
                64, hp.ang2vec(x, y, lonlat=True), np.radians(0.93), nest=True
            )
        )
    cells = np.unique(cells)
    print(
        len(parts), sample.fits_bytes.sum(), len(cells), len(fields), sample.score.sum()
    )
    np.savez(
        J / "queries.npz",
        parts=parts,
        sha=sample.fits_sha256.to_numpy(str),
        cells=cells,
        acs=acs.mean(0),
        **{p: coords[inside(coords, p, -0.01)] for p in parts}
    )
