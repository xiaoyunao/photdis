"""Training-only calibration and fixed uncertainty-aware grz mask."""

import hashlib, json
from prepare import J, H, Path, np, pd
from photdis.unified_photometry import (
    COLOUR,
    jacobian,
    magnitudes,
    to_common,
    observed_r,
)
from review import phase
from scipy.spatial import cKDTree

models = Path("manifests/three_results_20261203")
trans = dict(np.load("manifests/unified_sample_20261127/calibration/fit/transform.npz"))


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def train():
    file = J / "three_results_20261203/inputs/representative.npz"
    p = dict(np.load(file))
    assert (p["TYPE"] == b"PSF").all()
    f, i = p["flux"], p["flux_ivar"]
    opt = (np.isfinite(f + i) & (i > 0) & (f * np.sqrt(i) > 20)).all(1)
    np.testing.assert_array_equal(opt, p["optical20"])
    f, i, a, n, m, q = [
        p["wise_" + k][:, 0]
        for k in (
            "flux",
            "flux_ivar",
            "mw_transmission",
            "nobs",
            "wisemask",
            "fracflux",
        )
    ]
    ir = (
        np.isfinite(f + i + a + q)
        & (i > 0)
        & (a > 0)
        & (a <= 1)
        & (n >= 1)
        & (m == 0)
        & (q < 1)
        & (f * np.sqrt(np.maximum(0, i)) > 20)
    )
    np.testing.assert_array_equal(ir, p["use_w1"])
    for name, rows in [("A_grz", opt), ("A_grzW1", opt & ir)]:
        rec = json.loads((models / (name + ".json")).read_text())
        assert rec["input"] == sha(file) and rows.sum() == rec["n"]
        for k, j in [("identity", "identity"), ("reference_weight", "weights")]:
            assert rec[j] == hashlib.sha256(p[k][rows].tobytes()).hexdigest()
    np.testing.assert_allclose(p["reference_weight"] * p["inclusion_probability"], 1.0)
    return {k: v[opt] for k, v in p.items()}


def xy(p):
    f, i, a = (
        np.asarray(p[k][:, :3], float) for k in ("flux", "flux_ivar", "mw_transmission")
    )
    assert (np.isfinite(f + i + a) & (f > 0) & (i > 0) & (a > 0)).all()
    n = p["north"]
    par = trans["parameters"]
    native = magnitudes(f, a)
    g = native.copy()
    g[n] = to_common(native[n], par)
    stored = p["common_mag0"].astype(float)
    np.testing.assert_allclose(g, stored, rtol=0, atol=4e-6)
    np.testing.assert_allclose(
        observed_r(stored, a), p["common_observed_r"], rtol=0, atol=4e-6
    )
    var = (2.5 / np.log(10) / f) ** 2 / i
    cov = var[:, None, :] * np.eye(3)
    b = np.zeros((n.sum(), 3, 6))
    for j in range(3):
        b[:, j, 2 * j] = 1
        b[:, j, 2 * j + 1] = native[n] @ COLOUR[j]
    j = jacobian(par[:, 1])
    cov[n] = (
        j @ cov[n] @ j.T
        + trans["intrinsic_covariance"]
        + b @ trans["parameter_covariance"] @ b.transpose(0, 2, 1)
    )
    c = COLOUR[:2]
    cov = c @ cov @ c.T
    assert np.linalg.eigvalsh(cov).min() > 0
    np.testing.assert_allclose(cov[~n, 0, 1], -var[~n, 1])
    return stored @ c.T, cov


def variance(c, s):
    return s * s * c[:, 0, 0] + (1 - s) ** 2 * c[:, 1, 1] - 2 * s * (1 - s) * c[:, 0, 1]


def quant(x, w, q):
    j = np.argsort(x, kind="stable")
    return np.interp(np.asarray(q) * w.sum(), np.cumsum(w[j]) - 0.5 * w[j], x[j])


def fit(p):
    colors, c = xy(p)
    t = colors.sum(1)
    u = colors[:, 1]
    w = p["reference_weight"]
    pop = phase(p)
    groups = np.floor(t * 10).astype(int)
    rows = []
    for b in range(groups.min(), groups.max() + 1):
        z = groups == b
        a = w[z]
        l, m, h = quant(u[z], a, [0.005, 0.5, 0.995]) if z.any() else (np.nan,) * 3
        rows.append(
            dict(
                bin=b,
                t=(b + 0.5) / 10,
                n=z.sum(),
                weight=a.sum(),
                ess=a.sum() ** 2 / (a @ a) if len(a) else 0,
                lo=l,
                median_u=m,
                hi=h,
                **{k.replace(" ", "_"): w[z & (pop == k)].sum() for k in np.unique(pop)}
            )
        )
    tab = pd.DataFrame(rows)
    good = tab.ess >= 400
    tab["linked"] = good & good.shift(-1, fill_value=False)
    for i in tab.index[tab.linked]:
        s = 10 * (tab.at[i + 1, "median_u"] - tab.at[i, "median_u"])
        tab.loc[i, "slope"] = s
        for k in (0, 1):
            z = groups == tab.at[i + k, "bin"]
            tab.loc[i, "var" + str(k)] = quant(variance(c[z], s), w[z], 0.5)
    tab.to_csv(H / "grz_locus.csv", index=False, mode="x")


def mask(p):
    cols, c = xy(p)
    t = cols.sum(1)
    a = pd.read_csv(H / "grz_locus.csv", float_precision="round_trip")
    j = np.searchsorted(a.t, t, side="right") - 1
    ok = (j >= 0) & (j < len(a) - 1)
    j = j.clip(0, len(a) - 2)
    ok &= a.linked.values[j]
    f = (t - a.t.values[j]) * 10

    def lerp(v):
        return v[j] + f * (v[j + 1] - v[j])

    l, m, h = [lerp(a[key].values) for key in ("lo", "median_u", "hi")]
    base = a.var0.values[j] * (1 - f) + a.var1.values[j] * f
    excess = np.maximum(0, variance(c, a.slope.values[j]) - base) * 2.576**2
    r = cols[:, 1] - m
    pass_l = (r >= -np.sqrt((m - l) ** 2 + excess)) & (
        r <= np.sqrt((h - m) ** 2 + excess)
    )
    return cols, np.where(ok, pass_l.astype(int), -1)


def support(train, p):
    def features(r, sel, ir):
        x = r["common_mag0"][sel].astype(float)
        if ir:
            x = np.column_stack(
                [
                    x,
                    magnitudes(
                        r["wise_flux"][sel, 0], r["wise_mw_transmission"][sel, 0]
                    ),
                ]
            )
        return x[:, :-1] - x[:, 1:]

    out = np.zeros((len(p["ls_id"]), 2), bool)
    for ir in (False, True):
        m = p["use_w1"] == ir
        x = features(train, train["use_w1"] | (not ir), ir)
        a = features(p, m, ir)
        z = (x - x.mean(0)) / x.std(0)
        tree = cKDTree(z)
        radius = np.percentile(tree.query(z, k=[11])[0], 99)
        out[m, 0] = ((a >= x.min(0)) & (a <= x.max(0))).all(1)
        out[m, 1] = tree.query((a - x.mean(0)) / x.std(0), k=[10])[0][:, 0] <= radius
        print(ir, radius)
    print("support mismatch", np.sum(out.all(1) != p["sel"]["all"]))
    np.testing.assert_array_equal(out.all(1), p["sel"]["all"])
    return out


if __name__ == "__main__":
    fit(train())
