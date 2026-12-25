from review import *


def migration():
    p = frame("reference")
    z = np.load(B / "reference_summary.npz")
    np.testing.assert_array_equal(p["ls_id"], z["ls_id"])
    pdf = np.zeros((len(p["ls_id"]), 8))
    pdf[z["row"]] = z["pdf_layer"]
    out = []
    old = pd.read_csv(M / "distance_selection_response.csv")
    for k in channels[:2]:
        for region, mask in [
            ("historical", eligible(p, k)),
            ("review", eligible(p, k) & ~split(p)),
        ]:
            w = p["weight"][mask]
            group = phase(p)[mask]
            blocks = p["sky_block"][mask]
            draw, ix = draws(blocks)
            sig = p[k + "_sigma_mu"][mask]
            ref = p[k + "_mu"][mask] + offset[k]
            a, b, c = ndtr(
                ((10 + 5 * np.log10(np.array([2.0, 5.0, 10.0])[:, None])) - ref) / sig
            )
            far = c - b
            target = pdf[mask, 4]
            near = pdf[mask, :3].sum(1)
            cells = np.floor(p["common_observed_r"][mask] * 2) * 10000 + np.floor(
                p["gr"][mask] * 5
            )

            def summarize(x):
                block = np.bincount(ix, x, minlength=draw.shape[1])
                return np.r_[x.sum(), draw @ block]

            for name, take in [
                ("full", np.ones(len(w), bool)),
                ("width", p["sel"]["w20"][mask]),
                ("width18_20", p["sel"]["w20"][mask] & (p["rb"][mask] == 1)),
            ]:
                for matched in [False, True]:
                    weights = [
                        w * a * take * (group == g) for g in ["ordinary", "metal poor"]
                    ]
                    overlap = [1.0, 1.0]
                    if matched:
                        adj = np.zeros((2, len(w)))
                        for cell in np.unique(cells[take & (a > 0.5)]):
                            use = (cells == cell) & (a > 0.5)
                            if min((x[use] > 0).sum() for x in weights) < 5:
                                continue
                            tot = [x[use].sum() for x in weights]
                            for i in range(2):
                                adj[i, use] = min(tot) * weights[i][use] / tot[i]
                        overlap = [u.sum() / x.sum() for u, x in zip(adj, weights)]
                        weights = adj
                    with np.errstate(invalid="ignore", divide="ignore"):
                        rates = [summarize(x * target) / summarize(x) for x in weights]
                        rates.append(rates[1] / rates[0])
                        cols = ["ordinary", "poor", "ratio"]
                        if not matched:
                            for den, num, key in [
                                (w * take * far * (group == "giant"), near, "giant_in"),
                                (w * take * target, far, "origin5_10"),
                                (w * take * target, a, "origin_lt2"),
                            ]:
                                rates.append(summarize(den * num) / summarize(den))
                                cols.append(key)
                        values = np.stack(rates, 1)
                        rec = dict(
                            channel=k,
                            domain=region,
                            rule=name,
                            matched=matched,
                            ordinary_overlap=overlap[0],
                            poor_overlap=overlap[1],
                            **intervals(values[0], values[1:], cols)
                        )
                        for i, g in enumerate(["ordinary", "poor"]):
                            y = weights[i]
                            rec[g + "_ess"] = y.sum() ** 2 / (y @ y)
                            rec[g + "_n"] = (y > 0).sum()
                        out.append(rec)
                        if region == "historical" and not matched and name == "full":
                            original = old.query(
                                "reference==@k and scenario=='empirical'"
                            ).estimate.values
                            np.testing.assert_allclose(
                                values[0, [0, 1, 3, 4, 5]],
                                original[[1, 3, 6, 12, 13]],
                                atol=1e-8,
                            )
    df = pd.DataFrame(out)
    df.to_csv(O / "migration.csv", index=False)
    print(
        df.query("domain=='historical'")[
            "channel rule matched ordinary poor ratio ratio_lo ratio_hi poor_overlap giant_in".split()
        ]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    migration()
