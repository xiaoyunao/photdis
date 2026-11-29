"""Frozen input bindings and weighted statistics for the 2026-11-29 closeout."""

import json
from pathlib import Path

import numpy as np

from unified_sample_references import verified_input
from unified_sample_scan import DATA_ROOT, OUT
from v2_0_common import atomic_npz, csv_rows, save_json, sha

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "configs/scientific_closeout_20261129.json"
CFG = json.loads(CONFIG.read_text())
RESULT = DATA_ROOT / "scientific_closeout_20261129"
FROZEN = OUT
R = np.array([-np.inf, *CFG["magnitude_edges"][1:]])
COLOUR = np.array([-np.inf, *CFG["colour_edges"][1:-1], np.inf])


def read(path, keys=None):
    with np.load(path, allow_pickle=False) as a:
        return {k: a[k] for k in (a.files if keys is None else keys)}


def validation(keys=None):
    p = FROZEN / "validation"
    m = p / "complete.json"
    receipts = json.loads(m.read_text())
    a = p / "final_roster.npz"
    b = p / "same_star_distances.npz"
    t = read(verified_input(a, m, receipts["roster"]))
    z = read(verified_input(b, m, receipts["outputs"][b.name]), keys)
    if {"ls_id", "TYPE"} <= z.keys():
        np.testing.assert_array_equal(t["ls_id"], z["ls_id"])
        np.testing.assert_array_equal(t["TYPE"], z["TYPE"])
    assert np.all(t["TYPE"] == b"PSF") and len(np.unique(t["identity"])) == len(t["ls_id"])
    assert len(t["ls_id"]) == receipts["sources"]
    assert np.all((t["probability"] > 0) & (t["probability"] <= 1))
    inverse = 1 / t["probability"]
    np.testing.assert_allclose(np.bincount(t["reference_stratum"], weights=inverse), t["stratum_population"])
    return t, z


def quantile(x, w, q):
    if not len(x):
        return np.full(len(q), np.nan)
    good = np.isfinite(x) & (w > 0)
    if not good.any():
        return np.full(len(q), np.nan)
    x, w = x[good], w[good]
    if np.all(w == w[0]):
        return np.quantile(x, q)
    i = np.argsort(x, kind="stable")
    wx = w[i]
    return np.interp(q, (np.cumsum(wx) - wx / 2) / wx.sum(), x[i])


def ess(w):
    return float(w.sum() ** 2 / (w @ w)) if np.any(w) else 0.


def interval(x):
    x = np.asarray(x)
    return np.quantile(x[np.isfinite(x)], CFG["bootstrap_quantiles"]) if np.isfinite(x).any() else [np.nan, np.nan]


def block_draws(block):
    """Multiplicities of the same sky-block draw for paired measurements."""
    labels, inv = np.unique(block, return_inverse=True)
    n = len(labels)
    if n == 0:
        return labels, inv, np.zeros((0, 0), dtype=int)
    rng = np.random.default_rng(CFG["bootstrap_seed"])
    draws = rng.multinomial(n, np.full(n, 1 / n), CFG["bootstrap_replicates"])
    return labels, inv, draws


def finish(stage, sources, notes):
    path = RESULT / stage
    baseline = {
        str(p.relative_to(FROZEN)): sha(p)
        for p in (FROZEN / "sample/complete.json", FROZEN / "model/freeze.json", FROZEN / "delivery/complete.json")
    }
    save_json(path / "complete.json", dict(baseline=baseline, config=sha(CONFIG), inputs=sources,
              outputs={x.name: sha(x) for x in sorted(path.iterdir()) if x.is_file() and x.name != "complete.json"},
              notes=notes))
