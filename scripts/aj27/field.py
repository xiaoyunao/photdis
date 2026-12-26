import numpy as np
from pathlib import Path
from p0 import frame, eligible, offset, delta
from p0 import M, metric, split, pd

qa = []
v = pd.read_csv(M / "external_validation.csv")
small = dict(np.load(M / "field_figure_inputs.npz"))
p = frame("reference")
assert len(p["ls_id"]) == 85693 and p["sel"]["all"].sum() == 84310
titles = ["gaia", "specdis", "spdist"]
xe = np.linspace(-1.4, 2.4, 96)
re = np.linspace(-5.0, 5.0, 41)
out = dict(channels=np.array(titles), log_d_edges=xe, delta_mu_edges=re)
fields = {x: [] for x in ("direct", "residual", "direct_n", "residual_n")}
allpairs = []
i = np.argsort(p["ls_id"])
i = i[np.searchsorted(p["ls_id"][i], small["ls_id"])]
assert len(np.unique(i)) == 15000
for key, other in [("ls_id", "ls_id"), ("block", "sky_block"), ("use_w1", "use_w1")]:
    np.testing.assert_array_equal(small[key], p[other][i])
dev = split(p)
assert len(np.unique(p["sky_block"])) == 85
for j, k in enumerate(titles):
    m = eligible(p, k)
    assert int(m.sum()) == [18671, 37525, 38941][j]
    m = m & p["sel"]["all"]
    allpairs.append(m)
    assert m.sum() == [18417, 37126, 38783][j]
    ref = np.asarray(p[k + "_mu"][m], float) + offset[k]
    pred = np.asarray(p["q"][m, 2], float)
    x, y = (ref - 10.0) / 5.0, (pred - 10.0) / 5.0
    dm = pred - ref
    np.testing.assert_allclose(dm, delta(p, k)[m], atol=1.0e-5)
    w = np.asarray(p["weight"][m], float)
    assert np.isfinite([x, y, dm, w]).all() and (w > 0).all()
    check = np.isfinite(small[k]) & np.isfinite(small["A"])
    a = i[check]
    assert m[a].all() and len(a) == [2095, 6116, 7370][j]
    np.testing.assert_allclose(p["q"][a, 2], small["A"][check], rtol=0, atol=1e-5)
    np.testing.assert_allclose(
        p[k + "_mu"][a] + offset[k], small[k][check], rtol=0, atol=1e-5
    )
    row = dict(
        reference=k,
        eligible=eligible(p, k).sum(),
        pairs=m.sum(),
        unique=len(np.unique(p["ls_id"][m])),
        weight=w.sum(),
        ess=w.sum() ** 2 / (w @ w),
        blocks=len(np.unique(p["sky_block"][m])),
        development=(m & dev).sum(),
        review=(m & ~dev).sum(),
        small=len(a),
        offset=offset[k],
        x_low=(x < xe[0]).sum(),
        x_high=(x > xe[-1]).sum(),
    )
    for domain, b in [
        ("all", m),
        ("r:18:20", m & (p["rb"] == 1)),
        ("r:20:21", m & (p["rb"] == 2)),
    ]:
        z = v[(v.reference == k) & (v.domain == domain)].iloc[0]
        assert z.common == b.sum()
        scores = metric(delta(p, k)[b], p["weight"][b])[[0, 2, 3]]
        np.testing.assert_allclose(
            scores, [z.bias_mu, z.sigma_rel, z["tail"]], atol=1e-10
        )
        for tag, value in zip(["n", "bias", "scatter", "tail"], [b.sum(), *scores]):
            row[domain.replace(":", "_") + "_" + tag] = value
    qa.append(row)
    for name, vv, ye in (("direct", y, xe), ("residual", dm, re)):
        n = np.histogram2d(x, vv, bins=(xe, ye))[0].astype("uint32")
        a = np.histogram2d(x, vv, bins=(xe, ye), weights=w)[0]
        keep = (x >= xe[0]) & (x <= xe[-1]) & (vv >= ye[0]) & (vv <= ye[-1])
        np.testing.assert_allclose(a.sum(), w[keep].sum(), rtol=1.0e-9)
        assert int(n.sum()) == int(keep.sum())
        inside = (x >= xe[0]) & (x <= xe[-1])
        row.update(
            {
                name + "_" + tag: value
                for tag, value in dict(
                    low=(inside & (vv < ye[0])).sum(),
                    high=(inside & (vv > ye[-1])).sum(),
                    n=keep.sum(),
                    weight=w[keep].sum(),
                    peak=a.max(),
                ).items()
            }
        )
        fields[name].append(a)
        fields[name + "_n"].append(n)
assert np.logical_or.reduce(allpairs).sum() == 64129
out["n_valid"] = np.array([m.sum() for m in allpairs], dtype="int64")
out.update({k: np.stack(v) for k, v in fields.items()})
pd.DataFrame(qa).assign(unique_union=64129).to_csv(
    "manifests/aj27/field_qa.csv", index=False
)
with Path("manifests/aj27/field_all_grids.npz").open("xb") as f:
    np.savez_compressed(f, **out)
