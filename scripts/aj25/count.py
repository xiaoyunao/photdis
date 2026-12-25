from p0 import *


def project():
    assert set(json.load(open(O / "lock.json"))["rules"].values()) == {"w20"}
    p = frame("coverage")
    z = np.load(B / "coverage_standardized_weights.npz")
    assert np.array_equal(p["ls_id"], z["ls_id"])
    w = z["weight"]
    assert np.isclose(w.sum(), 293399980)
    m = p["sel"]["w20"]
    rec = []
    for j, b in enumerate(bins):
        region = p["rb"] == j
        i = region & m
        _, ix = np.unique(p["sky_block"][region], return_inverse=True)
        a = np.bincount(ix, w[region] * m[region])
        h = np.bincount(ix, w[region])
        draw = np.random.default_rng(seed).multinomial(
            len(a), np.ones(len(a)) / len(a), size=384
        )
        boot = (draw @ a) / (draw @ h) * h.sum()
        rec.append(
            [
                b,
                i.sum(),
                w[i].sum(),
                *np.quantile(boot, [0.025, 0.975]),
                w[i].sum() ** 2 / (w[i] @ w[i]),
                w[region & p["sel"]["all"]].sum(),
            ]
        )
    t = pd.DataFrame(rec, columns="r n estimated lo hi ess estimated_pdf".split())
    print(t)
    t.to_csv(O / "estimated.csv", index=False)


if __name__ == "__main__":
    project()
