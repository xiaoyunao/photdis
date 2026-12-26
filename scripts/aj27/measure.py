"""Aggregate support, raw colour planes and locked review-region changes."""

from pairs import bins, subset, external, parent, associate, shifted, tree, hp
from locus import train, mask, xy, support, phase, H, J, np, pd, sha
from p0 import frame, A, B, D, metric, delta, eligible, channels
from selection import frame_locked, draws, stat, div, reducer
from prepare_deep_grids import load, HASHES
import os
from pathlib import Path


def ess(w):
    return w.sum() ** 2 / (w @ w) if len(w) else 0.0


def table(name, rows):
    pd.DataFrame(rows).to_csv(H / (name + ".csv"), index=False)


def ci(rec, key, a):
    stat(rec, key, a)
    if rec["sparse"]:
        rec[key + "_lo"] = rec[key + "_hi"] = np.nan


grids = []
planes = []
classes = []
deep = []
matches = []
xe = np.linspace(-0.8, 2.4, 161)
ye = np.linspace(-0.6, 2.6, 161)


def grid(tag, p, sel, w=None):
    col = p["colors"][sel]
    u = np.ones(len(col)) if w is None else w[sel]
    n = np.histogram2d(*col.T, (xe, ye))[0].astype("uint32")
    h = np.histogram2d(*col.T, (xe, ye), weights=u)[0]
    inside = ((col >= [xe[0], ye[0]]) & (col <= [xe[-1], ye[-1]])).all(1)
    assert n.sum() == inside.sum()
    np.testing.assert_allclose(h.sum(), u[inside].sum(), rtol=1e-9)
    grids.append((n, h))
    planes.append(
        dict(
            plane=tag,
            n=len(col),
            weight=u.sum(),
            outside=(~inside).sum(),
            outside_weight=u[~inside].sum(),
            weighted=w is not None,
        )
    )


def selections(p):
    r = p["common_observed_r"]
    w = p["w"]
    for i, name in enumerate(bins):
        m = np.digitize(r, [18, 20, 21, 22]) == i
        for tag, b in [
            ("parent", m),
            ("S", m & np.isfinite(w)),
            ("W" if i == 1 else "narrow", m & (w <= 0.2)),
        ]:
            yield name, tag, b


def coverage():
    tr = train()
    tr["colors"] = xy(tr)[0]
    grid("train", tr, np.ones(len(tr["ls_id"]), bool), tr["reference_weight"])
    p = frame("coverage")
    p["colors"], L = mask(p)
    weights = np.load(B / "coverage_standardized_weights.npz")
    w = weights["weight"]
    np.testing.assert_array_equal(p["ls_id"], weights["ls_id"])
    assert len(w) == 275757 and (w > 0).all()
    np.testing.assert_allclose(w.sum(), 293399980, atol=0.01, rtol=0)
    side = p["north"]
    ir = p["use_w1"]
    for key in np.unique(
        np.digitize(p["common_observed_r"], [16, 18, 20, 21, 22]) + side * 10
    ):
        z = np.digitize(p["common_observed_r"], [16, 18, 20, 21, 22]) + side * 10 == key
        assert np.ptp(w[z] / p["weight"][z]) < 1e-9
    box, nn = support(tr, p).T
    old = pd.read_csv("manifests/aj25/exact.csv")
    rows = []
    for name, rule, b in selections(p):
        for st, z in [
            ("all", b),
            ("north", b & side),
            ("south", b & ~side),
            ("optical", b & ~ir),
            ("infrared", b & ir),
        ]:
            a = w[z]
            if not len(a):
                continue
            if st in ["all", "north", "south"]:
                ref = old[
                    (old.side == ("both" if st == "all" else st)) & (old.r == name)
                ].iloc[0]
                if rule == "parent":
                    np.testing.assert_allclose(a.sum(), ref.parent, atol=0.1, rtol=0)
            rec = dict(
                r=name,
                selection=rule,
                stratum=st,
                n=len(a),
                weight=a.sum(),
                ess=ess(a),
                blocks=len(np.unique(p["sky_block"][z])),
            )
            agg = reducer(p["sky_block"][z])
            for k, v in dict(
                in_range=box,
                neighbor=nn,
                both=box & nn,
                indeterminate=L < 0,
                rejected=L == 0,
                kept=L == 1,
            ).items():
                rec[k + "_n"] = v[z].sum()
                rec[k + "_weight"] = w[z & v].sum()
            stat(
                rec, "reject_fraction", div(agg(a * (L[z] == 0)), agg(a * (L[z] >= 0)))
            )
            rows.append(rec)
            if st == "all":
                grid("coverage/" + name + "/" + rule, p, z, w)
    table("grz_coverage", rows)


def review():
    p, test = frame_locked()
    old = pd.read_csv("manifests/aj26/selection_by_class.csv")
    for k in ["selection_by_class", "selection_decomposition"]:
        assert sha(J / (k + ".csv")) == sha(Path("manifests/aj26") / (k + ".csv"))
    _, l = mask(p)
    rows = []
    for k in channels:
        z = test & eligible(p, k) & p["sel"]["all"] & (p["rb"] == 1)
        w = p["weight"][z]
        pop = phase(p)[z]
        L = l[z]
        blocks = p["sky_block"][z]
        x = delta(p, k)[z]
        d, ix = draws(blocks)
        mult = np.vstack([np.ones(d.shape[1]), d])[:, ix]
        for rule, f in [("S", np.ones(len(x), bool)), ("W", p["sel"]["w20"][z])]:
            for label in [
                "all",
                "ordinary",
                "metal poor",
                "giant",
                "intermediate",
                "unclassified",
            ]:
                m = f if label == "all" else f & (pop == label)
                if rule == "W" and label != "all":
                    a = old[
                        (old.channel == k)
                        & (old.population == label)
                        & (old.rule == "w20")
                    ].iloc[0]
                    assert m.sum() == a.n and (m & (abs(x) > 1)).sum() == a.error_n
                    np.testing.assert_allclose(a.weight, w[m].sum())
                rec = dict(reference=k, selection=rule, population=label)
                rows.append(rec)
                for tag, h in [
                    ("original", m),
                    ("determinate", m & (L >= 0)),
                    ("pass", m & (L == 1)),
                    ("reject", m & (L == 0)),
                    ("unknown", m & (L < 0)),
                ]:
                    rec[tag + "_n"] = h.sum()
                    rec[tag + "_weight"] = w[h].sum()
                    denom = w[
                        f
                        & (
                            {
                                "determinate": L >= 0,
                                "pass": L == 1,
                                "reject": L == 0,
                                "unknown": L < 0,
                            }.get(tag, True)
                        )
                    ].sum()
                    rec[tag + "_mix"] = w[h].sum() / denom if denom else np.nan
                q = m & (L == 1)
                g = m & (L >= 0)
                rec.update(ess=ess(w[q]), blocks=len(np.unique(blocks[q])))
                rec["sparse"] = rec["ess"] < 30 or rec["blocks"] < 5

                def metrics(h):
                    return np.array(
                        [
                            metric(x[h][a > 0], a[a > 0]) if a.sum() else [np.nan] * 4
                            for a in mult[:, h] * w[h]
                        ]
                    )

                if not m.any():
                    continue
                raw = metric(x[m], w[m])
                pre = metrics(g)
                post = metrics(q)
                ci(
                    rec,
                    "loss",
                    div(mult[:, m & (L == 0)] @ w[m & (L == 0)], mult[:, g] @ w[g]),
                )
                for j, key in enumerate(["bias_mu", "bias_frac", "scatter", "tail"]):
                    rec[key + "_original"] = raw[j]
                    for name, v in [
                        ("before", pre),
                        ("after", post),
                        ("change", post - pre),
                    ]:
                        ci(rec, key + "_" + name, v[:, j])
    table("grz_retention", rows)


if __name__ == "__main__":
    coverage()
    review()
