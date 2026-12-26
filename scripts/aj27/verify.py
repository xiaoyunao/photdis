"""Read-only offline QA from repository root. Requires numpy and pandas only."""

import hashlib
from pathlib import Path
import numpy as np
import pandas as pd

H = Path("manifests/aj27")


def read(name):
    return pd.read_csv(H / (name + ".csv"))


def equal(x, y):
    np.testing.assert_allclose(x, y, rtol=1e-9, atol=1e-7)


assert __debug__
assert (
    hashlib.sha256((H / "grz_locus.csv").read_bytes()).hexdigest()
    == "96109a0603932c0dc2f496aea7564f915d5fd0af3dbab1eefe423bcb7900e658"
)
for line in (H / "SHA256SUMS").read_text().splitlines():
    expected, file = line.split(maxsplit=1)
    assert hashlib.sha256(Path(file).read_bytes()).hexdigest() == expected, file
base = pd.read_csv("manifests/aj25/exact.csv")
equal(
    base.query("r=='18-20' and side=='both'")[["parent", "pdf", "w20"]].iloc[0],
    [60542266, 59660064, 42026834],
)
old = pd.read_csv("manifests/final_catalogue_20261208/external_validation.csv")
field = read("field_qa")
f = np.load(H / "field_all_grids.npz", allow_pickle=False)
assert f["channels"].tolist() == field.reference.tolist()
equal(f["log_d_edges"], np.linspace(-1.4, 2.4, 96))
equal(f["delta_mu_edges"], np.linspace(-5, 5, 41))
equal(f["n_valid"], [18417, 37126, 38783])
assert field.pairs.sum() == 94326 and (field.unique_union == 64129).all()
equal(field.review + field.development, field.pairs)
equal(field.small, [2095, 6116, 7370])
equal(field.r_18_20_n, [6360, 16793, 16908])
equal(field.r_20_21_n, [334, 2370, 1814])
for i, row in field.iterrows():
    for domain in ("all", "r:18:20", "r:20:21"):
        a = old[(old.reference == row.reference) & (old.domain == domain)].iloc[0]
        for key, col in zip(
            ["n", "bias", "scatter", "tail"], ["common", "bias_mu", "sigma_rel", "tail"]
        ):
            equal(row[domain.replace(":", "_") + "_" + key], a[col])
    for k, ny in [("direct", 95), ("residual", 40)]:
        v = f[k][i]
        assert v.shape == (95, ny) and np.all(v >= 0)
        equal(v.sum(), row[k + "_weight"])
        equal(v.max(), row[k + "_peak"])
        n = row[k + "_n"]
        assert n == f[k + "_n"][i].sum()
        assert (
            n + row.x_low + row.x_high + row[k + "_low"] + row[k + "_high"] == row.pairs
        )
g = np.load(H / "grz_grids.npz", allow_pickle=False)
a = read("grz_planes")
assert a.plane.tolist() == g["plane"].tolist()
assert a.plane.is_unique
equal(g["raw"].sum((1, 2)) + a.outside, a.n)
equal(g["weighted"].sum((1, 2)) + a.outside_weight, a.weight)
curve = read("grz_locus")
assert (
    curve.n.sum() == 290786
    and (curve.linked == ((curve.ess >= 400) & (curve.ess.shift(-1) >= 400))).all()
)
equal(
    curve.weight,
    curve[["giant", "ordinary", "metal_poor", "intermediate", "unclassified"]].sum(
        axis=1
    ),
)
for k in g.files:
    if k.startswith("locus_"):
        equal(g[k], curve[k[6:]])
a = read("grz_coverage")
equal(a.kept_weight + a.indeterminate_weight + a.rejected_weight, a.weight)
equal(a.kept_n + a.indeterminate_n + a.rejected_n, a.n)
equal(a.query("selection=='parent' and stratum=='all'").weight.sum(), 293399980)
equal(a.query("selection=='parent' and stratum=='all'").n.sum(), 275757)
for _, b in a.groupby(["r", "stratum"]):
    equal(
        b[b.selection == "S"].weight.sum(), b[b.selection == "parent"].both_weight.sum()
    )
c = read("grz_classes")
equal(c.kept + c.rejected + c.indeterminate, c.n)
for _, b in c.groupby(["source", "r", "selection", "stratum"]):
    z = b[b.secure]
    assert b.n.sum() == b.base.iloc[0] and z.n.sum() == b.secure_n.iloc[0]
    assert b.indeterminate.sum() == b.unknown.iloc[0]
    assert (
        z.rejected.sum() == b.reject_secure.iloc[0]
        and z.kept.sum() == b.pass_secure.iloc[0]
    )
    if b.evaluable_secure.iloc[0] > 0:
        equal(z.before.sum(), 1)
    if b.pass_secure.iloc[0] > 0:
        equal(z.after.sum(), 1)
r = read("grz_retention")
equal(r.original_n, r.pass_n + r.reject_n + r.unknown_n)
equal(r.determinate_n, r.pass_n + r.reject_n)
a = pd.read_csv("manifests/aj26/selection_by_class.csv")
for case in a.query("rule=='w20'").itertuples():
    b = r[
        (r.reference == case.channel)
        & (r.population == case.population)
        & (r.selection == "W")
    ].iloc[0]
    assert b.original_n == case.n
    equal(b.original_weight, case.weight)
d = read("deep_labels")
equal(d.i_usable + d.missing, d.n)
equal(d.extended - d.eq_extended, d.flag_only - d.eq_only)
for _, b in d.groupby(["field", "selection", "r"]):
    equal(b.iloc[0, 4:].astype(float), b.iloc[1:, 4:].sum().astype(float))
equal(
    d.query("selection=='W' and locus=='all'")[
        ["n", "i_usable", "extended", "five_compact", "other_template"]
    ],
    [[6419, 2158, 307, 1839, 850], [6832, 2740, 572, 2133, 616]],
)
flow = read("external_flow")
equal(flow.no_edge + flow.ambiguous + flow.annulus + flow.parent, flow.covered)
e = np.load(H / "external_grids.npz", allow_pickle=False)
for k in ("log_d_edges", "delta_mu_edges"):
    equal(f[k], e[k])
m = read("external_metrics")
for row in m.itertuples():
    for plane, ny in [("direct", 95), ("residual", 40)]:
        v = e["_".join((row.catalog, row.sample, row.r, plane))]
        assert (
            v.shape == (95, ny) and v.sum() + getattr(row, plane + "_outside") == row.n
        )
    assert row.rep == (0 if row.sparse else 384)
    if row.n >= 3 and row.n % 2:
        equal(10 ** (row.med_mu / 5), 1 + row.med_frac)
for row in flow.query("subset=='good'").itertuples():
    assert m[(m.catalog == row.catalog) & (m["sample"] != "W")].n.sum() == row.supported
print(
    "PASS: full fields, selections, class denominators, both deep labels, external counts and three x-first archives."
)
