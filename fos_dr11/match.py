"""Rebuild and evaluate the Shipp stream_search polygons on typed DR11 sources."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
import os
from pathlib import Path

import healpy as hp
from matplotlib.path import Path as Polygon
from numba import njit
import numpy as np

from scan import HERE, NSIDE, OUT, REGISTRY, ROOT, require_compute, write_json

MU = np.arange(150, 201) / 10.
DIST = 10 ** ((MU - 10.) / 5.)
CHANNEL = np.searchsorted([15., 26.], DIST, side="right")
# Apparent-g buckets for indexing polygon edges. Each crossing uses the
# exact source coordinates, independent of bucket width.
GSTART = 16.
STEP = .05
NBIN = 151


def polygon(side, mu):
    if side == "south":
        data = np.loadtxt(ROOT / "configs/halo_templates/mist10_a12_z0001_decam.txt")
        g, r = data[:, 10], data[:, 11]
        floor, pivot, scale = .0010908679647672335, 27.091072029215375, 1.0904624484538419
    else:
        data = np.loadtxt(HERE / "mist12_ps1.txt")
        gp, rp, ip = data[:, 9:12].T
        gi = gp-ip
        g = gp + .00464 + gi*(.08672 + gi*(-.00668 - .00255*gi))
        r = rp + .00110 + gi*(-.06875 + gi*(.02480 - .00855*gi))
        floor, pivot, scale = .000631366550, 25.7279516, 1.15917318
    gr = g-r
    keep = (g > 1.) & (g+mu < 23.) & (gr > 0.) & (gr < 1.)
    mag, color = g[keep]+mu, gr[keep]
    red = color + 2*(floor + np.exp((mag+.25-pivot)/scale)) + .10
    blue = color - 2*(floor + np.exp((mag-.25-pivot)/scale)) - .05
    return np.column_stack((np.r_[red, blue[::-1]], np.r_[mag, mag[::-1]]))


@lru_cache(maxsize=2)
def edges(side):
    lines = []
    offsets = np.zeros((len(MU), NBIN+1), dtype="i4")
    for j, mu in enumerate(MU):
        vertices = polygon(side, mu)
        x, y = vertices.T
        x2, y2 = np.roll(x, -1), np.roll(y, -1)
        for k in range(NBIN):
            lo = GSTART + STEP*k
            offsets[j, k] = len(lines)
            keep = (y != y2) & (np.maximum(y,y2) >= lo-1.e-10) & (np.minimum(y,y2) <= lo+STEP+1.e-10)
            for a,b,c,d in zip(x[keep],y[keep],x2[keep],y2[keep]):
                lines.append((min(b,d),max(b,d),a,b,(c-a)/(d-b)))
        offsets[j,-1] = len(lines)
    return offsets, np.asarray(lines)


@njit(cache=True)
def node_hits(g, color, offsets, lines, mu, channel):
    bgr = np.zeros((len(g), 3), np.uint8)
    nodes = np.zeros(len(mu), np.int64)
    for i in range(len(g)):
        m, c = np.float64(g[i]), np.float64(color[i])
        if not (16 < m < 23.5 and 0 < c < 1):
            continue
        k = int((m-GSTART)/STEP)
        for j in range(len(mu)):
            if m <= mu[j]+3.4:
                break
            inside = False
            for e in range(offsets[j,k], offsets[j,k+1]):
                low, high, x, y, slope = lines[e]
                if low <= m < high and c < x + (m-y)*slope:
                    inside = not inside
            if inside:
                bgr[i,channel[j]] += 1
                nodes[j] += 1
    return bgr, nodes


def validate():
    rng = np.random.default_rng(20261203)
    g = rng.uniform(16, 23.5, 10000)
    gr = rng.uniform(-.05, 1.05, len(g))
    for side in ("north", "south"):
        obs = node_hits(g, gr, *edges(side), MU, CHANNEL)
        ref = np.column_stack([Polygon(polygon(side, mu)).contains_points(np.c_[gr, g])
                               & (g > mu+3.4) & (gr > 0) & (gr < 1) for mu in MU])
        np.testing.assert_array_equal(obs[1], ref.sum(axis=0))
        np.testing.assert_array_equal(obs[0], np.stack([ref[:,CHANNEL==i].sum(axis=1) for i in range(3)], axis=1))


def count(path):
    side = path.name.split("_")[0]
    with np.load(path) as t:
        g, gr, pix = t["g"], t["gr"], t["pixel"]
        assert np.all(np.char.strip(t["TYPE"]) == b"PSF") and len(g) == len(pix)
    hits, nodes = node_hits(g, gr, *edges(side), MU, CHANNEL)
    unique, index = np.unique(pix, return_inverse=True)
    sums = np.array([np.bincount(index, weights=v, minlength=len(unique)).astype("i8") for v in hits.T])
    any_hit = np.any(hits > 0, axis=1)
    return side, unique, sums, nodes, np.bincount(index, minlength=len(unique)), int(any_hit.sum())


def main():
    require_compute()
    validate()
    screening = json.loads((OUT / "screening.json").read_text())
    roster = json.loads(REGISTRY.read_text())
    paths = [OUT/"selected"/(s["side"]+"_"+Path(s["path"]).stem+".npz") for s in roster]
    assert len(set(paths)) == len(roster) == screening["sweeps"]
    cube = np.zeros((2,3,hp.nside2npix(NSIDE)), "i8")
    parent = np.zeros((2,hp.nside2npix(NSIDE)), "i8")
    node_totals = np.zeros((2,len(MU)), "i8")
    objects = np.zeros((2,2), "i8")
    with ProcessPoolExecutor(int(os.environ.get("FOS_WORKERS", 24))) as pool:
        for i, (side, pix, hits, nodes, n_parent, union) in enumerate(pool.map(count, paths), 1):
            s = int(side == "north")
            cube[s][:,pix] += hits
            node_totals[s] += nodes
            parent[s,pix] += n_parent
            objects[s] += [n_parent.sum(),union]
            if i % 200 == 0:
                print("matched", i, "/", len(paths), flush=True)
    assert objects[:,0].sum() == screening["flow"]["admitted"]
    for j in range(3):
        np.testing.assert_array_equal(cube[:,j].sum(axis=1), node_totals[:,CHANNEL == j].sum(axis=1))
    np.savez_compressed(OUT/"channel_counts.npz", sums=cube, parent=parent, nodes=node_totals, mu=MU, channel=CHANNEL, objects=objects)
    write_json(HERE/"counts.json", dict(screening=screening, order=["south","north"], admitted_and_any_match=objects.tolist(),
        modulus=MU.tolist(), BGR_node_counts=np.bincount(CHANNEL).tolist(), node_hits=node_totals.tolist(),
        BGR_hits=cube.sum(axis=2).tolist(), nside=NSIDE, ordering="RING", coordinates="ICRS",
        job=os.environ.get("SLURM_JOB_ID"), polygon_test="10000 points x 51 nodes x 2 native systems versus matplotlib.path"))


if __name__ == "__main__":
    main()
