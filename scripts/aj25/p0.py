from pathlib import Path
import numpy as np
import pandas as pd
import os, json, hashlib, sys
from rules import masks, names, bins

D = Path(os.environ["P"])
A = D / "reports/aj25"
B = D / "data/science_closeout_20261208"
M = Path("manifests/final_catalogue_20261208")
O = Path("manifests/aj25")
channels = ["specdis", "spdist", "gaia"]
offset = json.load(open("manifests/unified_sample_20261127/training/scales.json"))[
    "offset_mu"
]
seed = 20261225


def frame(role):
    file = B / (role + ".npz")
    assert (
        hashlib.sha256(file.read_bytes()).hexdigest()
        == json.load(open("manifests/science_closeout_20261208/inputs.json"))[role][
            "sha256"
        ]
    )
    p = dict(np.load(file))
    z = dict(np.load(A / (role + "_q.npz")))
    assert np.array_equal(p["ls_id"], z["ls_id"]) and (p["TYPE"] == b"PSF").all()
    assert all(len(np.unique(p[k])) == len(p[k]) for k in ("ls_id", "identity"))
    p["q"] = z["mu"]
    d = 10 ** ((z["mu"] - 10) / 5)
    p["w"] = (d[:, 3] - d[:, 1]) / (2 * d[:, 2])
    p["sn"] = (p["flux"][:, :3] * np.sqrt(p["flux_ivar"][:, :3])).min(1)
    p["gr"] = p["common_mag0"][:, 0] - p["common_mag0"][:, 1]
    p["rb"] = np.digitize(p["common_observed_r"], [18, 20, 21, 22])
    p["sel"] = masks(
        np.isfinite(p["w"]), p["w"], z["multi"], p["sn"], p["gr"], p["use_w1"]
    )
    return p


def median(x, w):
    i = np.argsort(x, kind="stable")
    if np.all(w == w[0]):
        return np.median(x)
    v = w[i]
    return np.interp(v.sum() / 2, np.cumsum(v) - v / 2, x[i])


def metric(x, w):
    d = np.expm1(np.log(10) * x / 5)
    b = median(d, w)
    return np.array(
        [
            median(x, w),
            b,
            1.4826 * median(abs(d - b), w),
            np.average(abs(x) > 1, weights=w),
        ]
    )


def split(p):
    u = np.unique(p["sky_block"])
    blocks = np.random.default_rng(seed).permutation(u)[: len(u) // 2]
    return np.isin(p["sky_block"], blocks)


def eligible(p, k):
    return (
        p["gaia_geometry_quality" if k == "gaia" else k + "_qualified"]
        & (p[k + "_sigma_mu"] > 0)
        & np.isfinite(p[k + "_mu"])
    )


def delta(p, k):
    return p["q"][:, 2] - (p[k + "_mu"] + offset[k])


def develop(p):
    for f in [
        "mixed_sky_20261203/rosters/GD-1",
        "three_results_20261203/inputs/fixed_review_clusters",
    ]:
        a = np.load(D / ("data/" + f + ".npz"))
        for col in ("ls_id", "identity"):
            assert not np.intersect1d(p[col], a[col]).size
    t = pd.read_csv(M / "manuscript_external_accuracy.csv")
    replay = []
    for s in t.itertuples():
        k = s.reference
        m = (
            eligible(p, k)
            & p["sel"]["all"]
            & (p["rb"] == (1 if s.domain == "r:18:20" else 2))
        )
        val = metric(delta(p, k)[m], p["weight"][m])
        assert m.sum() == s.common
        np.testing.assert_allclose(
            val[[0, 2, 3]], [s.bias_mu, s.sigma_rel, s.tail], atol=1e-10
        )
        replay.append((s.domain, k, m.sum(), *val))
    print(replay)
    pd.DataFrame(
        replay, columns=["r", "channel", "n", "bias_mu", "bias_d", "scatter", "tail"]
    ).to_csv(O / "replay.csv", index=False)
    dev = split(p)
    w = p["weight"]
    stats = []
    rules = {b: "w20" for b in bins}
    for j in [1, 2]:
        best = -1
        for name in names:
            valid = True
            rate = []
            for k in channels:
                m = dev & eligible(p, k) & (p["rb"] == j) & p["sel"]["all"]
                take = m & p["sel"][name]
                a = w[take]
                eff = a.sum() ** 2 / (a @ a)
                blocks = len(np.unique(p["sky_block"][take]))
                v = metric(delta(p, k)[take], a)
                sufficient = eff >= 30 and blocks >= 5
                if k != "gaia" or sufficient:
                    valid &= (
                        sufficient
                        and abs(v[1]) <= 0.05
                        and v[2] <= 0.15
                        and v[3] <= 0.05
                    )
                    rate.append(a.sum() / w[m].sum())
                stats.append(
                    [bins[j], name, k, len(a), eff, blocks, a.sum() / w[m].sum(), *v]
                )
            if name != "all" and valid and min(rate) > best:
                rules[bins[j]] = name
                best = min(rate)
        print(bins[j], best, rules[bins[j]])
    pd.DataFrame(
        stats,
        columns="r rule channel n ess blocks retention bias_mu bias_d scatter tail".split(),
    ).to_csv(O / "development.csv", index=False)
    lock = dict(
        rules=rules,
        development=np.unique(p["sky_block"][dev]).tolist(),
        review=np.unique(p["sky_block"][~dev]).tolist(),
        protocol=hashlib.sha256(Path("docs/aj25/protocol.md").read_bytes()).hexdigest(),
    )
    (O / "lock.json").write_text(json.dumps(lock, indent=2))


if __name__ == "__main__":
    develop(frame("reference"))
