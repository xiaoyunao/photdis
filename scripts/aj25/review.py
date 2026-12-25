"""One spatial review with fixed comparisons. Shared within-cell block draws."""

from p0 import *
from scipy.special import ndtr


def phase(p):
    g = p["class_label"]
    f = p["feh"]
    return np.select(
        [g == 0, g == 1, g == 2],
        [
            np.select(
                [~np.isfinite(f), f < -1.5], ["unknown Fe", "metal poor"], "ordinary"
            ),
            "giant",
            "intermediate",
        ],
        "unclassified",
    )


def match(x, w, target):
    i = np.argsort(x, kind="stable")
    a = np.zeros(len(w))
    a[i] = np.clip((target - np.cumsum(w[i]) + w[i]) / w[i], 0, 1)
    return a


def draws(b):
    u, ix = np.unique(b, return_inverse=True)
    return (
        np.random.default_rng(seed).multinomial(
            len(u), np.full(len(u), 1 / len(u)), size=384
        ),
        ix,
    )


def intervals(v, arr, names):
    out = {}
    for k, x, a in zip(names, v, arr.T):
        out[k] = x
        if np.isfinite(a).sum() >= 350:
            out[k + "_lo"], out[k + "_hi"] = np.nanpercentile(a, [2.5, 97.5])
    return out


def review():
    p = frame("reference")
    lock = json.load(open(O / "lock.json"))
    assert set(lock["rules"].values()) == {"w20"}
    test = np.isin(p["sky_block"], lock["review"])
    assert (test == ~split(p)).all()
    pit = dict(np.load(A / "pit.npz"))
    pop = phase(p)
    parts = {
        "all": test,
        "north": p["north"],
        "south": ~p["north"],
        "optical": ~p["use_w1"],
        "infrared": p["use_w1"],
    }
    parts.update({k: pop == k for k in np.unique(pop)})
    records = []
    paired = []
    negative = []
    for k in channels:
        ref = p[k + "_mu"] + offset[k]
        dd = delta(p, k)
        base = test & eligible(p, k) & p["sel"]["all"]
        assert np.isfinite(pit[k][base]).all()
        for j, label in enumerate(bins):
            for key, part in parts.items():
                use = base & part & (p["rb"] == j)
                if not use.any():
                    records.append(
                        dict(channel=k, r=label, group=key, rule="all", parent=0, n=0)
                    )
                    continue
                w = p["weight"][use]
                x = dd[use]
                mu = p["q"][use]
                u = pit[k][use]
                e = ref[use]
                tail = abs(x) > 1
                centre = (mu[:, 1] <= e) & (mu[:, 3] >= e)
                cols = np.array(
                    [
                        centre,
                        (mu[:, 0] <= e) & (mu[:, 4] >= e),
                        (u >= 0.16) & (u <= 0.84),
                        (u >= 0.025) & (u <= 0.975),
                    ]
                )
                b = p["sky_block"][use]
                draw, ix = draws(b)
                cut = p["sel"]["w20"][use]
                modes = {"all": np.ones(len(x)), "w20": cut, "rejected": ~cut}
                if key == "all":
                    modes.update(
                        bright=match(p["common_observed_r"][use], w, w[cut].sum()),
                        sn=match(-p["sn"][use], w, w[cut].sum()),
                        w20single=p["sel"]["w20single"][use],
                    )
                vectors = {}
                for name, f in modes.items():
                    take = f > 0
                    a = w * f
                    rec = dict(
                        channel=k,
                        r=label,
                        group=key,
                        rule=name,
                        parent=len(w),
                        n=take.sum(),
                        blocks=len(np.unique(b[take])),
                    )
                    records.append(rec)
                    if not take.any():
                        continue
                    rec.update(
                        ess=a.sum() ** 2 / (a @ a),
                        tail_n=int((take & tail).sum()),
                        weight=a.sum(),
                    )

                    def calc(v):
                        z = v * a
                        y = z > 0
                        if not y.any():
                            return np.full(11, np.nan)
                        return np.r_[
                            metric(x[y], z[y]),
                            z.sum() / (v @ w),
                            (
                                1 - z[tail].sum() / (v * w)[tail].sum()
                                if (v * w)[tail].sum()
                                else np.nan
                            ),
                            (
                                1 - z[~tail].sum() / (v * w)[~tail].sum()
                                if (v * w)[~tail].sum()
                                else np.nan
                            ),
                            (cols * z).sum(axis=1) / z.sum(),
                        ]

                    fields = "bias_mu bias_d scatter tail retention bad_rejected good_lost center68 center95 predictive68 predictive95".split()
                    point = calc(np.ones(len(a)))
                    boot = np.full((384, len(fields)), np.nan)
                    if rec["blocks"] >= 2:
                        boot = np.array([calc(z[ix]) for z in draw])
                    rec.update(intervals(point, boot, fields))
                    rec["sparse"] = rec["ess"] < 30 or rec["blocks"] < 5
                    vectors[name] = (point, boot)
                if key == "all" and "w20" in vectors:
                    pt, bt = vectors["w20"]
                    for name in ["all", "bright", "sn"]:
                        if name not in vectors:
                            continue
                        v, h = vectors[name]
                        paired.append(
                            dict(
                                channel=k,
                                r=label,
                                comparison="w20 minus " + name,
                                **intervals(pt - v, bt - h, fields)
                            )
                        )
    pd.DataFrame(records).to_csv(O / "review.csv", index=False)
    pd.DataFrame(paired).to_csv(O / "paired.csv", index=False)
    for j, label in enumerate(bins):
        for name in ["all", "w20"]:
            for source, flag, vals in [
                ("signed", p["gaia_signed_quality"], pit["signed"][:, 1]),
                ("10-20", (pit["sn"] >= 10) & (pit["sn"] < 20), pit["gaia"]),
                ("ge20", pit["sn"] >= 20, pit["gaia"]),
            ]:
                sel = test & (p["rb"] == j) & flag & np.isfinite(vals) & p["sel"][name]
                a = p["weight"][sel]
                if len(a):
                    u = vals[sel]
                    negative.append(
                        dict(
                            r=label,
                            channel=source,
                            rule=name,
                            n=len(a),
                            negative=(pit["sn"][sel] < 0).sum(),
                            ess=a.sum() ** 2 / (a @ a),
                            pit68=np.average((u >= 0.16) & (u <= 0.84), weights=a),
                            pit95=np.average((u >= 0.025) & (u <= 0.975), weights=a),
                        )
                    )
    pd.DataFrame(negative).to_csv(O / "parallax.csv", index=False)
    domain(p, test)


def domain(p, test):
    z = frame("coverage")
    a = np.load(B / "coverage_standardized_weights.npz")["weight"]

    def cells(u):
        return (
            (u["rb"] * 2 + u["north"]) * 6 + np.digitize(u["gr"], [0, 0.5, 0.8, 1.4, 2])
        ) * 2 + u["use_w1"]

    out = []
    dist = []
    for j, label in enumerate(bins):
        m = (z["rb"] == j) & z["sel"]["w20"]
        for k in ["target"] + channels:
            v = (
                m
                if k == "target"
                else (p["rb"] == j) & test & eligible(p, k) & p["sel"]["w20"]
            )
            t = z if k == "target" else p
            w = a if k == "target" else t["weight"]
            count = np.bincount(cells(t)[v], minlength=120)
            supported = count[cells(z)] >= 5
            sky = np.isin(z["sky_block"], t["sky_block"][v])
            out.append(
                dict(
                    channel=k,
                    r=label,
                    n=v.sum(),
                    target_cell=np.average(supported[m], weights=a[m]),
                    target_block=np.average(sky[m], weights=a[m]),
                    both=np.average((sky & supported)[m], weights=a[m]),
                )
            )
            for cell in np.unique(cells(t)[v]):
                h = v & (cells(t) == cell)
                dist.append(
                    dict(
                        r=label,
                        channel=k,
                        cell=cell,
                        n=h.sum(),
                        north=bool(t["north"][h][0]),
                        ir=bool(t["use_w1"][h][0]),
                        colour_bin=cell // 2 % 6,
                        weight=w[h].sum(),
                        fraction=w[h].sum() / w[v].sum(),
                    )
                )
    pd.DataFrame(out).to_csv(O / "coverage.csv", index=False)
    pd.DataFrame(dist).to_csv(O / "distributions.csv", index=False)


if __name__ == "__main__":
    review()
