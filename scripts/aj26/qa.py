"""Offline public checks. Run from the repository root, no private archives."""

from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd

root = Path("manifests/aj26")


def check(f, h):
    assert hashlib.sha256(Path(f).read_bytes()).hexdigest() == h, f


for line in (root / "SHA256SUMS").read_text().splitlines():
    h, f = line.split()
    check(f, h)
for f, h in json.loads((root / "inputs.json").read_text())["repo"].items():
    check(f, h)


def csv(name):
    return pd.read_csv(root / (name + ".csv"))


close = np.testing.assert_allclose
z = np.load(root / "deep_grids.npz", allow_pickle=False)
assert set(z.files) == set(
    "fields bands mag_edges delta_edges direct residual n_valid nmad_faint".split()
)
assert z["fields"].tolist() == ["ELAIS-N1", "E-COSMOS"] and z["bands"].tolist() == list(
    "grz"
)
np.testing.assert_array_equal(z["mag_edges"], np.linspace(14, 26, 241))
np.testing.assert_array_equal(z["delta_edges"], np.linspace(-0.5, 0.5, 101))
q = csv("deep_qa")
assert len(q) == 36 and q.max_dx.max() < 1e-10
close(z["n_valid"], [[10135] * 3, [13013] * 3])
close(z["nmad_faint"], [[0.141, 0.073, 0.044], [0.091, 0.049, 0.039]], atol=0.0005)
for plane, n in [("direct", 240), ("residual", 100)]:
    a = z[plane]
    assert a.shape == (2, 3, 240, n) and a.dtype == np.uint32
    close(q.filter(regex="^" + plane + "_").sum(axis=1), q.valid)
    for i, f in enumerate(z["fields"]):
        for j, b in enumerate(z["bands"]):
            u = q[(q.field == f) & (q.band == b)]
            v = u[u.r == "all"].iloc[0]
            assert v.valid == z["n_valid"][i, j] == u[u.r != "all"].valid.sum()
            assert (
                v[plane + "_kept"]
                == a[i, j].sum()
                == u[u.r != "all"][plane + "_kept"].sum()
            )
            close(u[u.r == "22-23"].nmad.item(), z["nmad_faint"][i, j])
d = csv("deep_masks")
assert len(d) == 8
close(d.unsupported + d.width_rejected + d.selected, d.matched)
for p in ["i", "joint"]:
    fields = "outside_proxy bright_mask missing bad flux kept" + (
        " no_template not_compact" if p == "joint" else ""
    )
    close(d[[p + "_" + k for k in fields.split()]].sum(axis=1), d.selected)
close(d.paired, d.joint_kept + d.joint_not_compact)
close(d.paired_compact_other, d.template_other)
close(d.i_bad, d.i_clean_fail + d.i_bad_only)
v = d.query("r=='18-20' and rule=='w20'")
close(
    v[["selected", "i_kept", "i_extended", "joint_kept", "template_other"]],
    [[6419, 2158, 307, 1839, 850], [6832, 2740, 572, 2133, 616]],
)
assert v.eq1_i_mismatch.iloc[0] == 146 and pd.isna(v.eq1_i_mismatch.iloc[1])
a = csv("prior_extremes")
for name, s in [("union", 425), ("Ppop", 424), ("Phalf", 8), ("Pdouble", 7)]:
    v = a.query("scenario==@name and measure=='sensitive' and domain=='all'").iloc[0]
    assert v.n == 1024 and v.event_n == s
    if name != "union":
        t = pd.read_csv("manifests/final_catalogue_20261208/prior_scenarios.csv")
        close(
            t.query("domain=='all' and scenario==@name").sensitive.item(),
            v.weighted_fraction,
        )
close(a.event_weight / a.weight, a.weighted_fraction)
assert (
    a.query("domain=='plus8' and measure=='high_both_dominant_and_jump'").event_n.item()
    == 31
)
r = csv("rvs_labels")
for _, g in r.groupby(["channel", "scope", "denominator"]):
    assert len(g) == 4 and g.n.sum() == g.paired.iloc[0]
    close(g.weight.sum(), g.paired_weight.iloc[0])
r = csv("rvs_retention")
close(
    r.query("labels=='original'").retention, [0.801, 0.369, 0.781, 0.301], atol=0.0005
)
t = csv("rvs_transfer")
close(t.poor / t.ordinary, t.ratio)
s = csv("selection_by_class")
x = csv("selection_decomposition")
for k, g in s.groupby("channel"):
    for name, h in g.groupby("rule"):
        close([h.fraction.sum(), h.error_share.sum()], [1, 1])
        close(h.contribution.sum(), h.error_weight.sum() / h.weight.sum())
        close(h.contribution, h.error_weight / h.weight.sum())
        if name == "w20":
            continue
        rows = x[(x.channel == k) & (x.control == name)]
        total = rows[rows.population == "total"].iloc[0]
        close(
            total.difference_pp,
            100 * (h.contribution.sum() - g[g.rule == "w20"].contribution.sum()),
        )
        if k != "gaia":
            close(total.difference_pp, total.mix_pp + total.within_pp)
            assert total.mix_pp_rep == total.within_pp_rep == 384
        else:
            assert (
                pd.isna(total.mix_pp)
                and total.difference_pp_lo < 0 < total.difference_pp_hi
            )
print(
    "PASS: frozen dependencies, checksums, 6 grid pairs, mask accounting, priors, RVS and selection."
)
