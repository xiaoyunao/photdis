"""Disjoint accounting on frozen matches, with no additional photometric cuts."""

from prepare_deep_grids import load, HASHES
from pathlib import Path
import os, numpy as np, pandas as pd

D = Path(os.environ["D"])
P = Path(os.environ["P"])


def attrition(row, prefix, mask, steps):
    keep = mask.copy()
    for name, bad in steps:
        row[prefix + name] = (keep & bad).sum()
        keep &= ~bad
    row[prefix + "kept"] = keep.sum()
    assert sum(row[prefix + k] for k, b in steps) + keep.sum() == mask.sum()
    return keep


def main():
    join = np.load(P / "reports/aj25/joined.npy")
    rows = []
    qa = []
    baseline = pd.read_csv("manifests/aj25/deep.csv")
    for field in HASHES:
        t, a, c = load(P / "data", field)
        raw = field == "ELAIS-N1"
        sc = c["selected"]
        z = {
            k: c[k][sc]
            for k in ["isCompact", "isStarTemp", "isOutsideMask", "isStar", "deep_row"]
        }
        for k in [
            "notObserved",
            "isNoData",
            "isClean",
            "hasBadPhotometry",
            "isCompact",
        ]:
            z[k + "_bands"] = np.stack(
                [c[k + "_" + b][sc] for b in t["bands"][:5]], axis=1
            )
        if raw:
            extra = dict(np.load(D / (field + ".npz")))
            for key in z:
                np.testing.assert_array_equal(extra[key], z[key])
            z.update(extra)
        assert np.isin(z["isOutsideMask"], [0, 1]).all()
        z["isOutsideMask"] = z["isOutsideMask"].astype(bool)
        j = join[np.searchsorted(join["ls_id"], t["ls_id"])]
        np.testing.assert_array_equal(j["ls_id"], t["ls_id"])
        np.testing.assert_array_equal(j["r"], a["r"])
        for k, k2 in [
            ("deep_row", "deep_row"),
            ("isOutsideMask", "outside_bright_star_mask"),
            ("isStarTemp", "hsc_star_template"),
            ("isCompact", "hsc_compact"),
            ("isStar", "hsc_star"),
        ]:
            np.testing.assert_array_equal(z[k], t[k2])
        f = t["deep_flux_microjy"][:, :5]
        missing = z["notObserved_bands"] | z["isNoData_bands"]
        bad = ~z["isClean_bands"] | z["hasBadPhotometry_bands"]
        dom = z["isOutsideMask"] & t["in_geometric_proxy"]
        ig = a["i_label"] != 0
        both = a["global_label"] != 0
        if raw:
            m = z["FLUX_CMODEL_bands"]
            me = z["FLUXERR_CMODEL_bands"]
            use = (
                t["deep_quality"][:, :5]
                & (f > 0)
                & np.isfinite(m)
                & (m > 0)
                & np.isfinite(me)
                & (me > 0)
            )
            star = z["Likelihood-Log_star"]
            gal = z["Likelihood-Log"]
            template = (
                np.isfinite(star)
                & np.isfinite(gal)
                & (np.minimum(star, gal) > -1e10)
                & (star != -99)
                & (gal != -99)
            )
            np.testing.assert_array_equal(ig, dom & use[:, 2])
            np.testing.assert_array_equal(both, dom & use.all(1) & template)
        else:
            # Published all-match domains have zero five-band template failures.
            # Therefore the archived joint valid mask is also the five-band mask.
            prev = pd.read_csv(
                "manifests/scientific_closeout_20261129/deep/morphology_domains.csv"
            )
            for x in prev[prev.field == field].itertuples():
                g = (a["r"] >= x.r_low) & (a["r"] < x.r_high)
                assert (
                    x.five_band_good_missing_template == 0
                    and (both & g).sum() == x.global_compact + x.global_extended
                )
                assert (ig & g).sum() == x.i_compact + x.i_extended
        assert not (ig & (~dom | missing[:, 2] | bad[:, 2])).any()
        assert not (both & (~dom | missing.any(1) | bad.any(1) | ~ig)).any()
        compact = z["isCompact"]
        i = z["isCompact_bands"][:, 2]
        np.testing.assert_array_equal(a["i_label"], np.where(ig, np.where(i, 1, 2), 0))
        np.testing.assert_array_equal(
            a["global_label"],
            np.where(both, np.where(z["isStar"], 1, np.where(compact, 2, 3)), 0),
        )
        np.testing.assert_array_equal(z["isStar"], compact & z["isStarTemp"])
        if raw:
            with np.errstate(all="ignore"):
                eq = -2.5 * np.log10(f / m) < 0.02
            flags = z["isDuplicated_bands"] | z["isSky_bands"] | z["isParent_bands"]
            sc = c["selected"]
        for key in ("sample_row", "deep_row"):
            u, inv, n = np.unique(c[key], return_inverse=True, return_counts=True)
            assert (n[inv[sc]] == 1).all()
        qa.append(
            dict(
                field=field,
                candidates=len(sc),
                selected=sc.sum(),
                ambiguous=(~sc).sum(),
                repeated_id=len(j) - len(np.unique(t["deep_id"])),
                i_false_unusable=((~i) & ~ig).sum(),
                template_mismatch=(
                    (both & (z["isStarTemp"] != (star > gal))).sum() if raw else None
                ),
                compact_mismatch=(
                    both & (compact != z["isCompact_bands"].all(1))
                ).sum(),
                eq1_i_mismatch=(ig & (eq[:, 2] != i)).sum() if raw else None,
                notObserved_positive=(z["notObserved_bands"] & (f > 0)).sum(),
                template_invalid=(~template).sum() if raw else None,
            )
        )
        for rec in baseline[baseline.field == field].itertuples():
            mask = np.digitize(a["r"], [18, 20, 21, 22]) == [
                "lt18",
                "18-20",
                "20-21",
                "21-22",
                "22-23",
            ].index(rec.r)
            sel = mask & (np.isfinite(j["w"]) if rec.rule == "pdf" else j["w"] <= 0.2)
            ok, fail = {
                "extended_i": (ig, ~i),
                "nonstellar_template_given_compact": (both & compact, ~z["isStarTemp"]),
                "not_joint_stellar": (both, ~z["isStar"]),
            }[rec.test]
            assert [
                mask.sum(),
                sel.sum(),
                (sel & ok).sum(),
                (sel & ok & fail).sum(),
            ] == [rec.matched, rec.selected, rec.denominator, rec.flagged]
            if rec.r not in ("18-20", "22-23") or rec.test != "extended_i":
                continue
            row = dict(
                field=field,
                r=rec.r,
                rule=rec.rule,
                matched=mask.sum(),
                unsupported=(mask & ~np.isfinite(j["w"])).sum(),
                width_rejected=(mask & np.isfinite(j["w"]) & ~sel).sum(),
                selected=sel.sum(),
            )
            steps = [
                ("outside_proxy", ~t["in_geometric_proxy"]),
                ("bright_mask", ~z["isOutsideMask"]),
            ]
            for prefix, func in [
                ("i_", lambda x: x[:, 2]),
                ("joint_", lambda x: x.any(1)),
            ]:
                valid = ig if prefix == "i_" else both
                exclude = func(~use) if raw else ~valid
                tempfail = ~template if raw else np.zeros(len(i), bool)
                chosen = attrition(
                    row,
                    prefix,
                    sel,
                    steps
                    + [
                        ("missing", func(missing)),
                        ("bad", func(bad)),
                        ("flux", exclude),
                    ]
                    + (
                        []
                        if prefix == "i_"
                        else [("no_template", tempfail), ("not_compact", ~compact)]
                    ),
                )
                np.testing.assert_array_equal(
                    chosen, sel & (ig if prefix == "i_" else (both & compact))
                )
            row.update(
                i_extended=(sel & ig & ~i).sum(),
                template_other=(sel & both & compact & ~z["isStarTemp"]).sum(),
                compact_mismatch=(
                    sel & both & (compact != z["isCompact_bands"].all(1))
                ).sum(),
                i_clean_fail=(
                    sel & dom & ~missing[:, 2] & ~z["isClean_bands"][:, 2]
                ).sum(),
                i_bad_only=(
                    sel
                    & dom
                    & ~missing[:, 2]
                    & z["isClean_bands"][:, 2]
                    & z["hasBadPhotometry_bands"][:, 2]
                ).sum(),
            )
            paired = sel & both
            for key, take in dict(
                paired=paired,
                paired_extended=paired & ~i,
                paired_compact=paired & compact,
                paired_other=paired & ~z["isStarTemp"],
                paired_extended_other=paired & ~i & ~z["isStarTemp"],
                paired_compact_other=paired & compact & ~z["isStarTemp"],
            ).items():
                row[key] = take.sum()
            if raw:
                row["paired_extra_flagged"] = (paired & flags.any(1)).sum()
                for key, take in dict(
                    eq1_i_extended=ig & ~eq[:, 2],
                    flag_compact_eq_extended=ig & i & ~eq[:, 2],
                    flag_extended_eq_compact=ig & ~i & eq[:, 2],
                    eq1_joint_kept=both & eq.all(1),
                    eq1_joint_other=both & eq.all(1) & ~z["isStarTemp"],
                    template_tie=both & compact & (star == gal),
                    template_zero=both & compact & ((star == 0) | (gal == 0)),
                    template_mismatch=both
                    & compact
                    & (z["isStarTemp"] != (star > gal)),
                    eq1_i_mismatch=ig & (eq[:, 2] != i),
                ).items():
                    row[key] = (sel & take).sum()
            rows.append(row)
    for file, records in [("deep_masks", rows), ("deep_matches", qa)]:
        df = pd.DataFrame(records)
        df.to_csv("manifests/aj26/" + file + ".csv", index=False)
        print(df.to_string(index=False))


if __name__ == "__main__":
    main()
