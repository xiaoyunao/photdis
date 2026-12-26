"""Offline receipt, grids, cell tests and published totals. Run from review root."""

import hashlib, json
from pathlib import Path
import pandas as pd
import numpy as np

Y = Path("manifests/aj28")


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    lines = (Y / "SHA256SUMS").read_text().splitlines()
    for line in lines:
        digest, file = line.split("  ", 1)
        assert hashlib.sha256(Path(file).read_bytes()).hexdigest() == digest, file
    data = json.loads((Y / "inputs.json").read_text())
    assert data["summary_files"] == 45 and data["production_window"] == 42412
    oldfile = Path("manifests/aj27/external_grids.npz")
    assert (
        hashlib.sha256(oldfile.read_bytes()).hexdigest()
        == data["repository"]["aj27/external_grids.npz"]
    )
    old = np.load(oldfile)

    def read(tag):
        return pd.read_csv(Y / (tag + ".csv"))

    reg = read("regression")
    for cat, n in [("west", 9119), ("late", 949)]:
        catrows = reg[reg.catalog == cat]
        assert len(catrows) == 5 and catrows.n.sum() == n
        for r in catrows.itertuples():
            a, b = [old[f"{cat}_primary_{r.r}_{key}"] for key in ("direct", "residual")]
            assert a.sum() == b.sum() == r.n
            np.testing.assert_array_equal(a.sum(1), b.sum(1))
    sky = read("sky")
    for area, t in sky.groupby("area"):
        for k in ["eligible", "unique", "shift"]:
            assert t[k].iloc[0] == t[k].iloc[1:].sum()
        assert (t.eligible == t.no_edge + t.multiple + t.annulus + t.unique).all()
    flow = read("flow")
    f = flow[flow.area == "combined"]
    assert (f.unique == f.train + f.cal + f.eligible).all()
    assert (f.pdf == f.valid).all() and (f.valid == f.new).all()
    assert f.new.tolist() == [255, 99, 71, 192, 79] and f.new_ge5.sum() == 696
    assert f.new_g3.sum() == 503 and f.iloc[-1].new_g3 == 0
    assert f.new_ir.sum() == 262 and f.iloc[-1].new_ir == 0
    cells = read("cells")
    assert len(cells) == 90
    for _, t in cells.groupby(["population", "r"]):
        a = t.set_index("interval").n
        assert a["all"] == a.lt034 + a.b034_2 + a.b2_5 + a.ge5 == a.ge5 == a.ge2
    assert (
        cells.quantitative
        == (
            (cells.n >= 30)
            & (cells.blocks >= 5)
            & (cells["shift"] <= 0.05 * cells.n)
            & (cells.sep50 <= 0.30)
        )
    ).all()
    metrics = read("metrics")
    cols = ["population", "r", "interval", "n", "blocks"]
    assert (
        len(metrics)
        == len(cells[cells.quantitative])
        == len(cells[cells.quantitative].merge(metrics, on=cols, validate="one_to_one"))
    )
    assert (metrics.rep == 384).all() and (metrics.seed == 20261225).all()
    assert np.isfinite(metrics.select_dtypes("number")).all().all()
    np.testing.assert_allclose(metrics["tail"], metrics.tail_n / metrics.n)
    for k in metrics:
        if k.endswith("_lo"):
            assert (metrics[k] <= metrics[k[:-3] + "_hi"]).all()
    r = metrics.query("population=='all' and r=='22-23' and interval=='ge2'").iloc[0]
    assert (r.n, r.blocks, r.tail_n) == (79, 30, 75) and round(r.mu_median, 3) == -3.273
    g = np.load(Y / "external_grids.npz")
    ext = np.load(Y / "display.npz")
    for k, v in [
        ("log_d_edges", np.linspace(-1.4, 2.4, 96)),
        ("delta_mu_edges", np.linspace(-5, 5, 41)),
    ]:
        np.testing.assert_array_equal(g[k], v)
    qa = read("grid_qa")
    for r in qa.itertuples():
        key = "des_" + r.r + "_"
        assert r.n == f[f.r == r.r].new.item()
        x = g[key + "x"]
        assert x.sum() + r.x_low + r.x_high == r.n
        for label in ["direct", "residual"]:
            k = key + label
            assert g[k].sum() == getattr(r, label + "_in")
            np.testing.assert_array_equal(
                g[k].sum(1) + g[k + "_low"] + g[k + "_high"], x
            )
            np.testing.assert_array_equal(
                g[k], ext[k][:95, :95] if label == "direct" else ext[k][:95, -40:]
            )
            assert ext[k].sum() == r.n and (ext[k] >= 0).all()
        np.testing.assert_array_equal(
            ext[key + "direct"].sum(1), ext[key + "residual"].sum(1)
        )
    held = read("heldout")
    assert (
        held.roster.sum() == 34045
        and held[held.r == "21-22"].has_pdf.sum() == 9
        and held[held.r == "22-23"].roster.sum() == 0
    )
    h = read("hugs_flow")
    assert (h.prior + h.new == h.pdf).all()
    assert h.pdf.sum() == 742 and h.new.sum() == 58 and h.strict_new.sum() == 3
    assert h[h.r.isin(["21-22", "22-23"])].unique.sum() == 0
    assert (
        h.groupby("system").pdf.sum() == read("hugs").set_index("system").valid_pdf
    ).all()
    assert read("anchors").n.sum() == 742
    print(
        f"PASS {len(lines)} hashes, 20 AJ27 grids, 90 cells, {len(metrics)} qualifying rows, 696 new DES objects, 4 systems"
    )


if __name__ == "__main__":
    verify()
