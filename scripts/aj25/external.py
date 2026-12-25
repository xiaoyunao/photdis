from p0 import *


def load(f):
    p = dict(np.load(D / "data" / (f + ".npz")))
    assert (p["TYPE"] == b"PSF").all()
    z = get(p)
    return p, z


joined = np.load(A / "joined.npy")


def get(p):
    z = joined[np.searchsorted(joined["ls_id"], p["ls_id"])]
    np.testing.assert_array_equal(z["ls_id"], p["ls_id"])
    np.testing.assert_allclose(z["r"], p["common_observed_r"], atol=1e-8)
    return z


def audit():
    c = np.load(A / "counts.npy")
    i = pd.read_csv(M / "partition_index.csv")
    for j, k in enumerate(["rows", "supported"]):
        np.testing.assert_array_equal(c[:, j].sum(1), i[k])
    cols = "parent pdf w20 w20_ir w20_multi".split()
    pd.DataFrame(
        [
            dict(side=label, r=name, **dict(zip(cols, row)))
            for label, m in [
                ("both", np.ones(len(i), bool)),
                ("north", i.north),
                ("south", ~i.north),
            ]
            for name, row in zip(bins, c[m].sum(0).T)
        ]
    ).to_csv(O / "exact.csv", index=False)
    out = []
    for role in ["coverage", "reference"]:
        p = frame(role)
        z = get(p)
        np.testing.assert_array_equal(z["w"] <= 0.2, p["sel"]["w20"])
        np.testing.assert_allclose(z["w"], p["w"], atol=1e-12)
        np.testing.assert_array_equal(z["ir"], p["use_w1"] & p["sel"]["all"])
        np.testing.assert_array_equal(
            z["multi"], np.load(A / (role + "_q.npz"))["multi"]
        )
        out.append(
            dict(
                frame=role,
                n=len(z),
                max_dw=np.nanmax(abs(z["w"] - p["w"])),
                selection_diff=0,
                route_used_diff=0,
                multi_diff=0,
            )
        )
    pd.DataFrame(out).to_csv(O / "crosscheck.csv", index=False)


def clusters():
    p, z = load("three_results_20261203/inputs/fixed_review_clusters")
    good = np.isfinite(z["w"])
    a = np.load(M / "cluster_figure_inputs.npz")
    np.testing.assert_array_equal(a["ls_id"], p["ls_id"])
    out = []
    for star in np.unique(p["system"]):
        g = (
            (p["system"] == star)
            & (p["phase"] == "lower_MS")
            & (z["r"] >= 20)
            & (z["r"] < 21)
        )
        for name, sel in [("pdf", good), ("w20", z["w"] <= 0.2)]:
            t = g & sel
            d = 5 * np.log10(z["d"][t]) + 10 - p["mu"][t]
            out.append(
                dict(
                    system=star,
                    rule=name,
                    all=g.sum(),
                    supported=(g & good).sum(),
                    n=t.sum(),
                    ret_all=t.sum() / g.sum(),
                    ret_pdf=t.sum() / (g & good).sum(),
                    median_mu=np.median(d) if len(d) else None,
                    tail=np.mean(abs(d) > 1) if len(d) else None,
                )
            )
    print(pd.DataFrame(out))
    pd.DataFrame(out).to_csv(O / "clusters.csv", index=False)


def gd():
    p, z = load("mixed_sky_20261203/rosters/GD-1")
    a = np.load(B / "GD1_final_a.npz")
    np.testing.assert_array_equal(a["ls_id"], p["ls_id"])
    row = a["row"]
    np.testing.assert_allclose(5 * np.log10(z["d"][row]) + 10, a["mu"][:, 2], atol=1e-6)
    e, m = a["mu_edges"], a["mass"]

    def cdf(x):
        return (
            m
            * np.clip(
                (np.broadcast_to(x, len(row))[:, None] - e[:, :-1]) / np.diff(e), 0, 1
            )
        ).sum(1)

    x = p["mu"][row]
    out = []
    for group in ["all", "thin", "cocoon"]:
        mem = np.ones(len(z), bool) if group == "all" else p["group"] == group
        for name, sel in [("pdf", np.isfinite(z["w"])), ("w20", z["w"] <= 0.2)]:
            take = (mem & sel)[row]
            for win, lo, hi in [
                ("track10", x + 5 * np.log10(0.9), x + 5 * np.log10(1.1)),
                ("5-10", 10 + 5 * np.log10(5), 15),
            ]:
                n = take.sum()
                h = (((a["mu"][:, 2] >= lo) & (a["mu"][:, 2] < hi)) & take).sum()
                v = (cdf(hi) - cdf(lo))[take].sum()
                out.append(
                    dict(
                        group=group,
                        rule=name,
                        window=win,
                        all=mem.sum(),
                        selected=n,
                        ret=n / mem.sum(),
                        hard=h,
                        mass=v,
                        hard_per_all=h / mem.sum(),
                        hard_per_selected=h / n,
                        pdf_per_all=v / mem.sum(),
                        pdf_per_selected=v / n,
                    )
                )
    print(pd.DataFrame(out).head(4))
    pd.DataFrame(out).to_csv(O / "gd1.csv", index=False)


def deep():
    out = []
    for field in ["E-COSMOS", "ELAIS-N1"]:
        p, z = load("unified_sample_20261127/deep/" + field + "/matched")
        old = np.load(
            D
            / "data/scientific_closeout_20261129/deep"
            / (field + "_figure_inputs.npz")
        )
        np.testing.assert_allclose(old["r"], z["r"])
        label = old["global_label"]
        for j, b in enumerate(bins):
            g = np.digitize(z["r"], [18, 20, 21, 22]) == j
            for name, f in [("pdf", np.isfinite(z["w"])), ("w20", z["w"] <= 0.2)]:
                take = g & f
                for kind, test, fail in [
                    ("extended_i", old["i_label"] > 0, old["i_label"] == 2),
                    (
                        "nonstellar_template_given_compact",
                        np.isin(label, [1, 2]),
                        label == 2,
                    ),
                    ("not_joint_stellar", label > 0, label > 1),
                ]:
                    n = (take & test).sum()
                    x = (take & test & fail).sum()
                    out.append(
                        dict(
                            field=field,
                            r=b,
                            rule=name,
                            test=kind,
                            matched=g.sum(),
                            selected=take.sum(),
                            denominator=n,
                            flagged=x,
                            fraction=x / n if n else None,
                        )
                    )
    pd.DataFrame(out).to_csv(O / "deep.csv", index=False)


if __name__ == "__main__":
    audit()
    clusters()
    gd()
    deep()
