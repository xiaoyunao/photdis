"""Compute paired differences only for cells passing the frozen checks."""

from footprint import X, Y, np, pd, bands
from overlap import distances
from pairs import summ
from review import draws


def scores():
    m = dict(np.load(X / "matched.npz"))
    assert len(m["id"]) == len(np.unique(m["id"]))
    cells = pd.read_csv(Y / "cells.csv")
    x = np.log10(m["ref"])
    y = np.log10(m["d"])
    dm = 5 * np.log10(m["d"] / m["ref"])
    np.testing.assert_allclose(dm, 5 * y + 10 - m["modulus"], atol=2e-13)
    assert np.isfinite([x, y, dm]).all()
    edges = np.linspace(-1.4, 2.4, 96)
    resid = np.linspace(-5, 5, 41)
    grids = dict(log_d_edges=edges, delta_mu_edges=resid)
    groups = {
        "all": np.ones(len(x), bool),
        "unassigned": ~m["associated"],
        "associated": m["associated"],
    }
    metrics = []
    hist = []
    for row in cells.itertuples():
        b = bands.index(row.r)
        mask = (
            groups[row.population] & (m["bin"] == b) & distances(m["ref"])[row.interval]
        )
        assert mask.sum() == row.n
        if row.interval == "all" and row.population == "all":
            # Explicit overflow channels. The x marginal includes both y tails.
            rec = dict(
                r=row.r,
                n=row.n,
                x_low=(x[mask] < edges[0]).sum(),
                x_high=(x[mask] > edges[-1]).sum(),
            )
            hist.append(rec)
            xx = x[mask]
            xm = np.histogram(xx, edges)[0]
            grids["des_" + row.r + "_x"] = xm
            for label, v, e in [
                ("direct", y[mask], edges),
                ("residual", dm[mask], resid),
            ]:
                h = np.histogram2d(xx, v, (edges, e))[0].astype("uint32")
                key = "des_" + row.r + "_" + label
                grids[key] = h
                for tag, g in [("low", v < e[0]), ("high", v > e[-1])]:
                    tails = np.histogram(xx[g], edges)[0]
                    grids[key + "_" + tag] = tails
                    rec[label + "_" + tag] = tails.sum()
                rec[label + "_in"] = int(h.sum())
                np.testing.assert_array_equal(
                    xm, h.sum(1) + grids[key + "_low"] + grids[key + "_high"]
                )
        if not row.quantitative:
            continue
        block = m["block"][mask]
        v = dm[mask]
        raw = summ(v)
        key = "mu_median mu_nmad mu_p16 mu_p84 frac_median frac_nmad frac_p16 frac_p84 tail".split()
        draw, inv = draws(block)
        a = np.stack([summ(np.repeat(v, rep[inv])) for rep in draw])
        a = a[np.isfinite(a).all(axis=1)]
        assert len(a) >= 350
        lo, hi = np.percentile(a, [2.5, 97.5], axis=0)
        rec = dict(
            population=row.population,
            r=row.r,
            interval=row.interval,
            n=row.n,
            blocks=row.blocks,
            rep=len(a),
            seed=20261225,
            tail_n=(abs(v) > 1).sum(),
            below_minus5=(v < -5).sum(),
            above_plus5=(v > 5).sum(),
            largest_block=np.bincount(inv).max(),
        )
        for k, c, l, u in zip(key, raw, lo, hi):
            rec.update({k: c, k + "_lo": l, k + "_hi": u})
        np.testing.assert_allclose(
            raw[4], np.median(m["d"][mask] / m["ref"][mask] - 1), atol=1.0e-12
        )
        metrics.append(rec)
    pd.DataFrame(metrics).to_csv(Y / "metrics.csv", index=False)
    pd.DataFrame(hist).to_csv(Y / "grid_qa.csv", index=False)
    np.savez_compressed(Y / "external_grids.npz", **grids)


if __name__ == "__main__":
    scores()
