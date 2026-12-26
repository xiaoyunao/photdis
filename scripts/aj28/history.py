"""Recover old identities privately and reproduce all primary Figure 8 pixels."""

from footprint import np, pd, hp, X, Y, bands, sha, json, Path, inside
from pairs import parent, associate, tree
from prepare import read, positions, J


def previous():
    root = Path("manifests/aj27")
    hashes = json.loads((root / "inputs.json").read_text())["sha256"]
    query = dict(np.load(J / "queries.npz"))
    import hashlib

    assert (
        hashlib.sha256(
            "".join(sha(J / (part + ".npz")) for part in query["parts"]).encode()
        ).hexdigest()
        == json.loads((root / "inputs.json").read_text())["projection_bundle"]
    )
    parts = [
        s for s in query["parts"] if not inside(query["acs"][None], s, -0.55).any()
    ]
    p = parent()
    grid = np.load(root / "external_grids.npz")
    u = grid["log_d_edges"]
    out = {}
    rows = []
    for cat in ["west", "late"]:
        assert sha(J / (cat + ".tsv")) == hashes[cat + ".tsv"]
        d = read(cat)
        pos = positions(d)
        idx, _ = associate(pos, p["pos"])
        ok = (idx >= 0) & np.logical_or.reduce([inside(pos, s, 0.02) for s in parts])
        pm = d.goodpm & (np.hypot(d.e_pmRA, d.e_pmDE) * abs(2016 - d.epoch) <= 500)
        valid = (d.Dist > 0) & (d.Dist < 999999.9)
        if cat == "west":
            west = p["ls_id"][idx[ok]]
            wpos = pos
            valid &= (
                (d.q == 1)
                & (d.WDM == 0)
                & (d.rmag - d.zmag > 0.5)
                & (d.rmag - d.zmag < 4.53)
            )
        else:
            common = tree(wpos).query(hp.ang2vec(*pos.T, lonlat=True))[0] <= np.deg2rad(
                1.5 / 3600
            )
            valid &= (
                ~common
                & ~np.isin(p["ls_id"][idx], west)
                & (d.e_Dist > 0)
                & d.fWcc.str.startswith("00")
                & (d.fWe == 0)
                & d.QW.str[0].isin(list("ABC"))
            )
        m = (
            ok
            & pm.values
            & valid.values
            & p["g3"][idx]
            & ~p["cal"][idx]
            & ~p["fit"][idx]
            & np.isfinite(p["w"][idx])
        )
        a = idx[m]
        out[cat] = p["ls_id"][a]
        ref = d.Dist.values[m] / 1000
        pred = p["d"][a]
        r = p["common_observed_r"][a]
        for b, name in enumerate(bands):
            z = np.digitize(r, [18, 20, 21, 22]) == b
            rec = dict(
                catalog=cat,
                r=name,
                n=z.sum(),
                faintest=r[z].max() if z.any() else None,
                max_kpc=ref[z].max() if z.any() else None,
            )
            for key, y, e in [
                ("direct", np.log10(pred), u),
                ("residual", 5 * np.log10(pred / ref), grid["delta_mu_edges"]),
            ]:
                expected = grid[f"{cat}_primary_{name}_{key}"]
                np.testing.assert_array_equal(
                    np.histogram2d(np.log10(ref[z]), y[z], (u, e))[0], expected
                )
                rec[key] = int(expected.sum())
                rec[key + "_outside"] = int(z.sum() - expected.sum())
            rows.append(rec)
    assert (
        len(out["west"]) == 9119
        and len(out["late"]) == 949
        and len(np.unique(np.r_[out["west"], out["late"]])) == 10068
    )
    np.savez(X / "prior.npz", **out)
    pd.DataFrame(rows).to_csv(Y / "regression.csv", index=False)


if __name__ == "__main__":
    previous()
