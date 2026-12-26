"""Reduce frozen joint masses. No likelihood calls."""

import os, json, hashlib
from pathlib import Path
import numpy as np
import pandas as pd

base = Path("manifests/final_catalogue_20261208")
out = Path("manifests/aj26")
r = Path(os.environ["D"]) / "data/science_closeout_20261208"


def checked(path, sha):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == sha
    return dict(np.load(path))


def main():
    c = json.loads((r / "prior_integrals/complete.json").read_text())
    p = checked(r / "prior_roster.npz", c["parts"][0]["roster"])
    assert (p["TYPE"] == b"PSF").all()
    parts = [
        checked(r / "prior_integrals" / ("%04d.npz" % m["ordinal"]), m["sha256"])
        for m in c["parts"]
    ]
    t = pd.read_csv(base / "prior_source_response.csv.gz", float_precision="round_trip")
    w = t.weight.to_numpy()
    np.testing.assert_array_equal(p["ls_id"], t.ls_id)
    np.testing.assert_array_equal(np.concatenate([q["ls_id"] for q in parts]), t.ls_id)
    gr = p["common_mag0"][:, 0] - p["common_mag0"][:, 1]
    np.testing.assert_allclose(gr, t.gr, atol=2e-7)
    a = np.concatenate([q["joint"] for q in parts]).astype(float)
    e = parts[0]["edges"]
    assert all(
        np.array_equal(e, q["edges"])
        and (q["common_scale"] > 0).all()
        and np.isfinite(q["common_scale"]).all()
        for q in parts
    )
    np.testing.assert_allclose(a.sum((1, 2, 3)), 1, atol=1e-6)
    assert np.isfinite(a).all() and a.min() >= 0 and np.all(np.diff(e) > 0)
    assert a.shape == (1024, 6, 3, len(e) - 1)
    print("grid", e[0], e[-1], len(e), np.diff(e).min(), max(c["p0_l1"]))
    # Same reductions as prior_response.scenarios, applied to the entire tensor.
    b = a[:, :3].sum(1)
    v = np.stack([b, a[:, 3:].sum(1), b - 0.5 * a[:, 2], b + a[:, 2]], axis=1)
    v /= v.sum((2, 3), keepdims=True)
    m = v.sum(2)
    g = v.sum(3)
    dom = g.argmax(2)
    np.testing.assert_allclose(m.sum(2), 1, atol=1e-12)
    mu = np.zeros((1024, 4))
    far = mu.copy()
    branch = np.full((1024, 4, 3), np.nan)
    for s, tag in enumerate(c["scenarios"]):
        for i in range(1024):
            f = np.r_[0, m[i, s].cumsum()]
            mu[i, s] = np.interp(0.5, f, e)
            far[i, s] = 1 - np.interp(10 + 5 * np.log10(5), e, f)
            for j in range(3):
                if g[i, s, j] > 1e-12:
                    branch[i, s, j] = np.interp(
                        0.5, np.r_[0, v[i, s, j].cumsum()] / g[i, s, j], e
                    )
        for j, key in enumerate(["high_gravity", "low_gravity", "intermediate"]):
            np.testing.assert_allclose(
                g[:, s, j], t[tag + "_prob_" + key], atol=1.0e-12
            )
            np.testing.assert_allclose(
                branch[:, s, j], t[tag + "_mu50_" + key], atol=1.0e-8, equal_nan=True
            )
        np.testing.assert_allclose(mu[:, s], t[tag + "_mu50"], atol=1e-8, rtol=0)
        np.testing.assert_allclose(far[:, s], t[tag + "_far"], atol=1e-10)
    ex = np.load(base / "prior_examples.npz")
    np.testing.assert_array_equal(e, ex["edges"])
    jj = np.array([np.flatnonzero(t.ls_id == k).item() for k in ex["ls_id"]])
    np.testing.assert_allclose(ex["pdf"], m[jj], atol=1e-8)
    np.testing.assert_allclose(ex["branch"], g[jj], atol=1e-8)
    np.testing.assert_array_equal(t.r, p["common_observed_r"])
    assert (np.isfinite(w) & (w > 0)).all()
    d = mu - mu[:, [0]]
    dp = far - far[:, [0]]
    shift = abs(d) >= 0.5
    sensitive = shift | (abs(dp) >= 0.2)
    union = sensitive.any(1)
    switch = dom != dom[:, [0]]
    extreme = d[:, 1] > 8
    np.testing.assert_array_equal(union, t.sensitive)
    assert (
        shift[:, 1].sum(),
        (shift[:, 1] & ~switch[:, 1]).sum(),
        switch[:, 1].sum(),
        extreme.sum(),
        (extreme & (gr < 0)).sum(),
    ) == (371, 363, 8, 32, 26)
    np.testing.assert_allclose(np.average(union, weights=w), 0.43268367166447047)
    stats = []

    def record(tag, group, mask, event, y):
        h = mask & y
        stats.append(
            dict(
                scenario=tag,
                domain=group,
                measure=event,
                n=mask.sum(),
                weight=w[mask].sum(),
                event_n=h.sum(),
                event_weight=w[h].sum(),
                fraction=h.sum() / mask.sum(),
                weighted_fraction=w[h].sum() / w[mask].sum(),
            )
        )

    allrows = np.ones(1024, bool)
    for group, mask in [
        ("all", allrows),
        ("excluding_plus8", ~extreme),
        ("plus8", extreme),
    ]:
        record("union", group, mask, "sensitive", union)
        for s, tag in enumerate(c["scenarios"][1:], 1):
            for event, y in [
                ("abs_dmu_ge_0.5", shift[:, s]),
                ("abs_dfar_ge_0.2", abs(dp[:, s]) >= 0.2),
                ("sensitive", sensitive[:, s]),
                ("dominant_change", switch[:, s]),
                ("plus8", d[:, s] > 8),
            ]:
                record(tag, group, mask, event, y)
    record("Ppop", "abs_dmu_ge_0.5", shift[:, 1], "stable_dominant", ~switch[:, 1])
    mode = (e[:-1] + e[1:])[m.argmax(2)] / 2
    high = v[:, :2, 0, :]
    centers = (e[:-1] + e[1:]) / 2
    peaks = high.argmax(2)
    # The two bins maximizing p(mu,high) can each be tested for local
    # maximality in BOTH runs. This is a sufficient, not necessary, test.
    idx = np.arange(len(high))[:, None, None]
    nearpeak = peaks[:, None, :]
    assert np.all((nearpeak > 0) & (nearpeak < high.shape[2] - 1))

    def at(j):
        return high[idx, np.arange(2)[None, :, None], nearpeak + j]

    same = (at(0) > at(-1)) & (at(0) > at(1))
    distant = np.diff(centers[peaks], axis=1)[:, 0] > 8
    print("Examples in extreme group:", extreme[jj])
    for group, mask in [("plus8", extreme), ("rest", ~extreme)]:
        for name, y in [
            ("high_mode_jump_gt8", distant),
            ("high_both_dominant_and_jump", distant & (dom[:, :2] == 0).all(1)),
            ("same_two_peak_bins_in_both", distant & same.all((1, 2))),
            ("negative_gr", gr < 0),
            ("high_both", (dom[:, :2] == 0).all(1)),
            ("mode_jump_gt8", mode[:, 1] - mode[:, 0] > 8),
            (
                "median_terminal_bin",
                ((mu[:, :2] <= e[1]) | (mu[:, :2] >= e[-2])).any(1),
            ),
            (
                "mode_terminal_bin",
                ((mode[:, :2] <= e[1]) | (mode[:, :2] >= e[-2])).any(1),
            ),
            ("nonpositive_input", (~np.isfinite(p["flux"]) | (p["flux"] <= 0)).any(1)),
            ("W1", p["use_w1"]),
        ]:
            record("Ppop", group, mask, name, y)
    table = pd.DataFrame(stats)
    table.to_csv(out / "prior_extremes.csv", index=False)
    rec = []
    for group, mask in [("plus8", extreme), ("rest", ~extreme)]:
        for s, tag in enumerate(c["scenarios"][:2]):
            for name, value in [
                ("mu50", mu[:, s]),
                ("mode", mode[:, s]),
                ("high_mode", centers[peaks[:, s]]),
                ("terminal_mass", m[:, s, 0] + m[:, s, -1]),
                ("boundary_0.5mag_mass", m[:, s, :20].sum(1) + m[:, s, -20:].sum(1)),
                ("prob_far", far[:, s]),
                ("gr", gr),
                ("r", t.r.to_numpy()),
            ] + [
                (f"{name}_{j}", val[:, s, j])
                for j in range(3)
                for name, val in [("prob", g), ("mu50", branch)]
            ]:
                x = value[mask & np.isfinite(value)]
                rec.append(
                    [
                        group,
                        tag,
                        name,
                        len(x),
                        *(
                            np.percentile(x, [0, 16, 50, 84, 100])
                            if len(x)
                            else [np.nan] * 5
                        ),
                    ]
                )
    pd.DataFrame(
        rec, columns="domain scenario quantity n min p16 median p84 max".split()
    ).to_csv(out / "prior_modes.csv", index=False)
    print(
        table.query(
            "domain=='plus8' and scenario=='Ppop' or scenario=='union' or measure=='stable_dominant'"
        )
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
