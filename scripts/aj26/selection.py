"""Replay the locked historical review, with no re-ranking by population."""

from pathlib import Path
import sys, os, json, hashlib
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "aj25"))
from review import (
    frame,
    draws,
    phase,
    channels,
    delta,
    split,
    eligible,
    metric,
    match,
    offset,
    median,
)

D = Path(os.environ["D"])
out = Path("manifests/aj26")
old = Path("manifests/aj25")


def frame_locked():
    p = frame("reference")
    lock = json.loads((old / "lock.json").read_text())
    assert (
        lock["protocol"]
        == hashlib.sha256(Path("docs/aj25/protocol.md").read_bytes()).hexdigest()
    )
    assert (
        len(lock["development"]) == 42
        and len(lock["review"]) == 43
        and set(lock["rules"].values()) == {"w20"}
    )
    test = np.isin(p["sky_block"], lock["review"])
    np.testing.assert_array_equal(test, ~split(p))
    assert (p["reference_role"] == 3).all() and not p[
        "history_training_or_calibration"
    ].any()
    return p, test


def ci(x):
    good = x[1:][np.isfinite(x[1:])]
    return (
        x[0],
        *(np.percentile(good, [2.5, 97.5]) if len(good) >= 350 else [np.nan, np.nan]),
        len(good),
    )


def stat(rec, key, x):
    for k, v in zip(["", "_lo", "_hi", "_rep"], ci(x)):
        rec[key + k] = v


def div(x, y):
    return np.divide(
        x,
        y,
        out=np.full(np.broadcast_shapes(np.shape(x), np.shape(y)), np.nan),
        where=np.array(y) > 0,
    )


def reducer(blocks):
    d, ix = draws(blocks)

    def agg(x):
        return np.r_[x.sum(), d @ np.bincount(ix, x, minlength=d.shape[1])]

    return agg


def main():
    p, test = frame_locked()
    base_table = pd.read_csv(old / "review.csv")
    paired = pd.read_csv(old / "paired.csv")
    classes = []
    diff = []
    for k in channels:
        mask = test & eligible(p, k) & p["sel"]["all"] & (p["rb"] == 1)
        w = p["weight"][mask]
        x = delta(p, k)[mask]
        err = abs(x) > 1
        pop = phase(p)[mask]
        assert not (pop == "unknown Fe").any()
        agg = reducer(p["sky_block"][mask])
        cut = p["sel"]["w20"][mask]
        selections = {
            "w20": cut,
            "bright": match(p["common_observed_r"][mask], w, w[cut].sum()),
            "sn": match(-p["sn"][mask], w, w[cut].sum()),
        }
        pack = {}
        for name, f in selections.items():
            a = w * f
            keep = f > 0
            target = base_table.query(
                "r=='18-20' and channel==@k and group=='all' and rule==@name"
            ).iloc[0]
            assert keep.sum() == target.n and (keep & err).sum() == target.tail_n
            np.testing.assert_allclose(a.sum(), w[cut].sum(), rtol=1e-12)
            np.testing.assert_allclose(
                metric(x[keep], a[keep]),
                target[["bias_mu", "bias_d", "scatter", "tail"]].astype(float),
                rtol=1e-10,
            )
            total = agg(a)
            bad = agg(a * err)
            pack[name] = {"Q": bad / total}
            bins = ["ordinary", "metal poor", "intermediate", "giant", "unclassified"]
            assert np.isin(pop, bins).all()
            for label in bins:
                g = pop == label
                aw = agg(a * g)
                bw = agg(a * g * err)
                share = aw / total
                rate = div(bw, aw)
                row = dict(
                    channel=k,
                    rule=name,
                    population=label,
                    parent=g.sum(),
                    n=(keep & g).sum(),
                    error_n=(keep & g & err).sum(),
                    weight=aw[0],
                    error_weight=bw[0],
                    ess=div(aw[0] ** 2, sum(a[g] ** 2)),
                    partial=((f > 0) & (f < 1) & g).sum(),
                    fractional_n=f[g].sum(),
                    retention=div(aw[0], w[g].sum()),
                    fraction=share[0],
                    error_rate=rate[0],
                    error_share=div(bw[0], bad[0]),
                    contribution=bw[0] / total[0],
                )
                classes.append(row)
                pack[name][label] = (share, rate, bw / total)
            assert (
                sum(t["n"] for t in classes[-5:]) == target.n
                and sum(t["error_n"] for t in classes[-5:]) == target.tail_n
            )
            np.testing.assert_allclose(
                sum(pack[name][l][2] for l in bins), pack[name]["Q"]
            )
        for control in ["bright", "sn"]:
            b, h = pack[control], pack["w20"]
            terms = []
            for label in bins + ["total"]:
                if label != "total":
                    f, q, t = b[label]
                    g, r, z = h[label]
                    terms.append(
                        np.array([t - z, (f - g) * (q + r) / 2, (f + g) * (q - r) / 2])
                    )
                    vals = terms[-1]
                else:
                    vals = np.sum(terms, axis=0)
                    np.testing.assert_allclose(vals[0], b["Q"] - h["Q"], atol=1e-13)
                    comp = "w20 minus " + control
                    orig = paired.query(
                        "channel==@k and r=='18-20' and comparison==@comp"
                    ).iloc[0]
                    np.testing.assert_allclose(
                        ci(-vals[0])[:3],
                        orig[["tail", "tail_lo", "tail_hi"]].astype(float),
                        atol=1e-13,
                    )
                ok = np.isfinite(vals[1])
                np.testing.assert_allclose(
                    vals[0, ok], vals[1, ok] + vals[2, ok], atol=1e-13
                )
                row = dict(channel=k, control=control, population=label)
                for tag, v in zip(["difference_pp", "mix_pp", "within_pp"], vals):
                    stat(row, tag, v * 100)
                diff.append(row)
    pd.DataFrame(classes).to_csv(out / "selection_by_class.csv", index=False)
    df = pd.DataFrame(diff)
    df.to_csv(out / "selection_decomposition.csv", index=False)
    print(df.query("population=='total'").round(3).to_string(index=False))
    print(
        pd.DataFrame(classes).query("rule=='w20' and population=='unclassified'")[
            ["channel", "fraction", "error_share"]
        ]
    )


if __name__ == "__main__":
    main()
