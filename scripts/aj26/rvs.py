"""DR1 label sensitivity. Run with official source saved to D/feh_correct.py."""

from selection import *
from scipy.special import ndtr
from importlib.util import spec_from_file_location, module_from_spec


def correct(q, p):
    src = D / "feh_correct.py"
    assert (
        hashlib.sha256(src.read_bytes()).hexdigest()
        == "d3484f167eb0a317481789ec22c743b2a88b44f73064d1da2c147e011e84ccd3"
    )
    spec = spec_from_file_location("official", src)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    np.testing.assert_allclose(
        mod.calibrate(
            np.zeros(5), np.full(5, 5000.0), np.array([1.8, 4.29, 4.3, 5.5, np.nan])
        ),
        [-0.197, -0.197, -0.039, np.nan, np.nan],
        equal_nan=True,
    )
    np.testing.assert_array_equal(
        np.isfinite(
            mod.calibrate(
                np.zeros(4), np.array([4199.0, 4200, 6599.0, 6600]), np.full(4, 4.0)
            )
        ),
        [False, True, True, False],
    )
    np.testing.assert_array_equal(q["ls_id"], p["ls_id"])
    a, b = [q[k + "_parameter_quality"] for k in channels[:2]]
    for k in channels[:2]:
        np.testing.assert_array_equal(q[k + "_qualified"], p[k + "_qualified"])
    assert not np.any(a & b & (q["specdis_rvs_index"] != q["spdist_rvs_index"]))

    def param(key):
        return np.where(
            a, q["specdis_" + key], np.where(b, q["spdist_" + key], np.nan)
        ).astype(float)

    t, g, fe = map(param, ["teff", "logg", "feh"])
    np.testing.assert_array_equal(fe, p["feh"])
    np.testing.assert_array_equal(
        np.where(a | b, np.select([g >= 4, g < 3.5], [0, 1], default=2), -1),
        p["class_label"],
    )
    ok = (t >= 4200) & (t < 6600) & (g >= 1.8) & (g < 5.5) & np.isfinite(fe)
    new = np.full(len(t), np.nan)
    new[ok] = mod.calibrate(fe[ok], t[ok], g[ok], pipeline="RVS", release="DR1")
    assert np.array_equal(np.isfinite(new), ok)
    return new


def ess(w):
    return div(w.sum() ** 2, w @ w)


def main():
    p, test = frame_locked()
    q = dict(np.load(D / "rvs.npz"))
    new = correct(q, p)
    z = np.load(
        Path(os.environ["P"]) / "data/science_closeout_20261208/reference_summary.npz"
    )
    np.testing.assert_array_equal(z["ls_id"], p["ls_id"])
    pdf = np.zeros(len(new))
    pdf[z["row"]] = z["pdf_layer"][:, 4]
    ret = []
    labels = []
    transfer = []
    orig = p["feh"] < -1.5
    alt = new < -1.5
    valid = np.isfinite(new)
    for k in channels[:2]:
        base = eligible(p, k)
        dw = base & (p["class_label"] == 0)
        region = base & test & (p["rb"] == 1)
        ok = p["sel"]["all"]
        cut = p["sel"]["w20"]
        w = p["weight"]
        d = delta(p, k)
        for scope, u in [("reserved", dw & region), ("historical", dw)]:
            for denom, use in [("eligible", u), ("supported", u & ok)]:
                for i in [0, 1]:
                    for j in [0, 1]:
                        mask = use & valid & (orig == i) & (alt == j)
                        labels.append(
                            dict(
                                channel=k,
                                scope=scope,
                                denominator=denom,
                                full=use.sum(),
                                paired=(use & valid).sum(),
                                full_weight=w[use].sum(),
                                paired_weight=w[use & valid].sum(),
                                from_poor=i,
                                to_poor=j,
                                n=mask.sum(),
                                weight=w[mask].sum(),
                                ess=ess(w[mask]),
                            )
                        )
        # Use identical full-channel block draws across the two labels.
        agg = reducer(p["sky_block"][region & ok])
        use = region & ok
        bdraw, ix = draws(p["sky_block"][use])
        aggfull = reducer(p["sky_block"][base])
        ref = p[k + "_mu"][base] + offset[k]
        near = ndtr(
            (10 + 5 * np.log10(2) - ref.astype(float)) / p[k + "_sigma_mu"][base]
        )
        cells = np.floor(p["common_observed_r"][base] * 2) * 10000 + np.floor(
            p["gr"][base] * 5
        )
        common = {}
        for status, mask, poor in [
            ("original", dw, orig),
            ("paired_raw", dw & valid, orig),
            ("paired_corrected", dw & valid, alt),
        ]:
            rr = []
            rates = []
            for i, name in enumerate(["ordinary", "metal poor"]):
                g = mask & region & (poor == i)
                r = g & ok
                h = g & cut
                row = dict(
                    channel=k,
                    labels=status,
                    population=name,
                    eligible=g.sum(),
                    supported=r.sum(),
                    weight=w[r].sum(),
                    ess=ess(w[r]),
                    support=w[r].sum() / w[g].sum(),
                    selected=h.sum(),
                    selected_ess=ess(w[h]),
                )
                rate = div(agg((w * h)[use]), agg((w * r)[use]))
                rates.append(rate)
                stat(row, "retention", rate)

                def score(weight):
                    a = weight > 0
                    return metric(d[h][a], weight[a]) if a.any() else np.full(4, np.nan)

                scores = np.array(
                    [score(w[h])] + [score(w[h] * draw[ix[h[use]]]) for draw in bdraw]
                )
                for key, v in zip(["bias_mu", "bias_d", "scatter", "tail"], scores.T):
                    stat(row, key, v)
                rr.append(row)
            if status == "original":
                np.testing.assert_allclose(
                    [v[0] for v in rates],
                    [0.801, 0.369] if k == "specdis" else [0.781, 0.301],
                    atol=0.0005,
                )
            for row in rr:
                stat(row, "poor_over_ordinary", div(rates[1], rates[0]))
            if status == "paired_raw":
                common["ret"] = rates
            if status == "paired_corrected":
                for i, row in enumerate(rr):
                    stat(row, "delta_retention", rates[i] - common["ret"][i])
            ret.extend(rr)
            orig_w = [(w * mask * (poor == i))[base] * near for i in (0, 1)]
            med = [a * (near > 0.5) for a in orig_w]
            shared = np.zeros(len(near), bool)
            adj = np.zeros((2, len(near)))
            for cell in np.unique(cells[near > 0.5]):
                take = cells == cell
                if min((m[take] > 0).sum() for m in med) < 5:
                    continue
                shared |= take
                sums = [m[take].sum() for m in med]
                for i in [0, 1]:
                    adj[i, take] = min(sums) * med[i][take] / sums[i]
            for variant, weights in [
                ("full", orig_w),
                ("median", med),
                ("shared", [m * shared for m in med]),
                ("matched", adj),
            ]:
                row = dict(
                    channel=k,
                    labels=status,
                    stage=variant,
                    shared_cells=len(np.unique(cells[shared])),
                )
                rate = []
                for name, a, parent in zip(["ordinary", "poor"], weights, orig_w):
                    row.update(
                        {
                            name + "_n": (a > 0).sum(),
                            name + "_ess": ess(a),
                            name + "_weight": a.sum(),
                            name + "_overlap": a.sum() / parent.sum(),
                            name + "_support": (a @ ok[base]) / a.sum(),
                        }
                    )
                    v = div(aggfull(a * pdf[base]), aggfull(a))
                    stat(row, name, v)
                    rate.append(v)
                ratio = div(rate[1], rate[0])
                stat(row, "ratio", ratio)
                if status == "paired_raw":
                    common[variant] = ratio
                if status == "paired_corrected":
                    stat(row, "delta_ratio", ratio - common[variant])
                if status == "original" and variant in ("full", "matched"):
                    m = variant == "matched"
                    table = (
                        pd.read_csv(old / "migration.csv")
                        .query(
                            "domain=='historical' and rule=='full' and matched==@m and channel==@k"
                        )
                        .iloc[0]
                    )
                    for col in ["ordinary", "poor", "ratio", "ratio_lo", "ratio_hi"]:
                        np.testing.assert_allclose(row[col], table[col], atol=1e-10)
                transfer.append(row)
    for kind, data in [("retention", ret), ("labels", labels), ("transfer", transfer)]:
        pd.DataFrame(data).to_csv(out / ("rvs_" + kind + ".csv"), index=False)
    print(
        pd.DataFrame(ret)[
            [
                "channel",
                "labels",
                "population",
                "supported",
                "retention",
                "delta_retention",
                "delta_retention_lo",
                "delta_retention_hi",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )
    print(
        pd.DataFrame(transfer)
        .query("labels=='paired_corrected'")[
            [
                "channel",
                "stage",
                "ordinary",
                "poor",
                "ratio",
                "ratio_lo",
                "ratio_hi",
                "shared_cells",
            ]
        ]
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
