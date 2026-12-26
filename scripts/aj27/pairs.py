"""Spherical associations and external distance summaries. No photometric inference."""

from prepare import J, H, read, positions, inside, shifted, np, pd, hp
from locus import train, mask, cKDTree
from review import draws

bins = ["lt18", "18-20", "20-21", "21-22", "22-23"]


def subset(p, m):
    return {k: v[m] for k, v in p.items()}


def parent():
    q = dict(np.load(J / "queries.npz"))
    rows = [dict(np.load(J / (part + ".npz"))) for part in q["parts"]]
    r = {k: np.concatenate([d[k] for d in rows]) for k in rows[0]}
    assert len(np.unique(r["LS_ID"])) == len(r["RA"])
    np.testing.assert_array_equal(r["ROUTE"], 2 * r["W1_ELIGIBLE"] + r["HAS_PDF"])
    np.testing.assert_array_equal(r["W1_USED"], r["ROUTE"] == 3)
    w = (r["DIST_P84_KPC"] - r["DIST_P16_KPC"]) / (2 * r["DIST_P50_KPC"])
    np.testing.assert_array_equal(np.isfinite(w), r["HAS_PDF"])
    s = train()
    fit = np.isin(r["LS_ID"], s["ls_id"]) | (
        (r["SOURCE_ID"] > 0) & np.isin(r["SOURCE_ID"], s["source_id"])
    )
    p = dict(
        ls_id=r["LS_ID"],
        g3=r["SOURCE_ID"] > 0,
        pos=np.column_stack((r["RA"], r["DEC"])),
        north=r["NORTH"],
        ir=r["W1_USED"],
        flux=r["FLUX"],
        flux_ivar=r["FLUX_IVAR"],
        mw_transmission=r["MW_TRANSMISSION"],
        common_mag0=r["MAG0"],
        common_observed_r=r["R_COMMON"],
        w=w,
        d=r["DIST_P50_KPC"],
        fit=fit,
        anchor=r["anchor"],
        cal=r["cal"],
        sky_block=hp.ang2pix(8, r["RA"], r["DEC"], nest=True, lonlat=True),
    )
    from photdis.stage1 import hash_ids

    # Coordinate-only veto catches even potential N/S photometric calibrators.
    region = hash_ids(p["sky_block"] + 20261127) % 100 < 15
    assert not (p["cal"] & ~region).any()
    p["cal"] = region
    p["colors"], p["L"] = mask(p)
    return p


def tree(x):
    return cKDTree(hp.ang2vec(*x.T, lonlat=True))


def associate(pos, catalog, radius=1.5):
    a, b = tree(pos), tree(catalog)
    pairs = a.sparse_distance_matrix(
        b, np.deg2rad(radius / 3600), output_type="coo_matrix"
    )
    i, j = pairs.row, pairs.col
    n = np.bincount(i, minlength=len(pos))
    ok = (n[i] == 1) & (np.bincount(j)[j] == 1)
    sep = np.rad2deg(2 * np.arcsin(0.5 * pairs.data)) * 3600
    ids = np.where(n > 0, -2, -1)
    ids[i[ok]] = -3
    ok &= sep <= 1
    ids[i[ok]] = j[ok]
    dist = np.full(len(pos), np.nan)
    dist[i[ok]] = sep[ok]
    return ids, dist


def summ(x):
    d = np.expm1(x * np.log(10) / 5)

    def stats(v):
        a, b, c = np.percentile(v, [16, 50, 84])
        return b, 1.4826 * np.median(abs(v - b)), a, c

    return np.array([*stats(x), *stats(d), np.mean(abs(x) > 1)])


def external(p):
    query = dict(np.load(J / "queries.npz"))
    parts = [
        s for s in query["parts"] if not inside(query["acs"][None], s, -0.55).any()
    ]
    assert len(parts) == 32
    flow = []
    qa = []
    metrics = []
    grid = {}
    west_ids = []
    wider = {}
    xe = np.linspace(-1.4, 2.4, 96)
    re = np.linspace(-5, 5, 41)
    grid.update(log_d_edges=xe, delta_mu_edges=re)
    for cat in ("west", "late"):
        isw = cat == "west"
        d = read(cat)
        pos = positions(d)
        covered = np.logical_or.reduce([inside(pos, s, 0.02) for s in parts])
        target = p["pos"]
        idx, sep = associate(pos, target)
        ctrl, _ = associate(shifted(pos), target)
        ok = covered & (idx >= 0)
        pm = d.goodpm.to_numpy()
        reliable = (
            pm & (np.hypot(d.e_pmRA, d.e_pmDE) * abs(2016 - d.epoch) <= 500).values
        )
        fast = d.motion.values >= 100
        secure = ok & reliable & p["g3"][idx]
        width = p["w"][idx]
        rb = np.digitize(p["common_observed_r"][idx], [18, 20, 21, 22])
        supported = np.isfinite(width)
        raw = (np.isfinite(d.Dist) & (d.Dist > 0) & (d.Dist < 999999.9)).values
        if isw:
            west_ids = p["ls_id"][idx[ok]]
            westpos = pos
            shared = np.zeros(len(d), bool)
            flagged = raw & (d.q == 1).values
            good = (
                flagged
                & (d.WDM == 0).values
                & ((d.rmag - d.zmag > 0.50) & (d.rmag - d.zmag < 4.53)).values
            )
            pop = d.SpT.values
        else:
            common = tree(westpos).query(hp.ang2vec(*pos.T, lonlat=True))[
                0
            ] <= np.deg2rad(1.5 / 3600)
            shared = common | (ok & np.isin(p["ls_id"][idx], west_ids))
            flagged = raw & (np.isfinite(d.e_Dist) & (d.e_Dist > 0)).values
            good = (
                flagged
                & (
                    d.fWcc.str.startswith("00")
                    & (d.fWe == 0)
                    & d.QW.str[0].isin(list("ABC"))
                ).values
            )
            pop = d.Temp.values
        cal = p["cal"][idx]
        fit = p["fit"][idx]
        anchor = p["anchor"][idx]
        independent = secure & ~cal & ~fit
        clean = independent & good & supported
        wider[cat] = subset(p, idx[secure])
        for tag, z in [
            ("all", np.ones(len(d), bool)),
            ("provider_flags", flagged),
            ("good", good),
            ("fast", good & fast),
            ("shared", good & shared),
            ("north", good & (pos[:, 1] >= 32.375)),
            ("south", good & (pos[:, 1] < 32.375)),
        ]:

            def n(x):
                return int((z & x).sum())

            flow.append(
                dict(
                    catalog=cat,
                    subset=tag,
                    input=z.sum(),
                    covered=n(covered),
                    no_edge=n(covered & (idx == -1)),
                    ambiguous=n(covered & (idx == -2)),
                    annulus=n(covered & (idx == -3)),
                    parent=n(ok),
                    shift=n(covered & (ctrl >= 0)),
                    position_pdf=n(ok & supported),
                    pm_ok=n(ok & pm),
                    g3=n(ok & p["g3"][idx]),
                    secure=n(secure),
                    secure_pdf=n(secure & supported),
                    training=n(secure & fit),
                    anchor=n(secure & anchor),
                    cal_role=n(secure & cal),
                    independent=n(independent),
                    supported=n(independent & supported),
                    W=n(independent & (rb == 1) & (width <= 0.2)),
                )
            )
        # Proper-motion convention check at fixed identities with appreciable RA motion.
        observed = target[idx, 0]
        significant = secure & (np.abs(d.pmRA.values) > 50)
        ra0 = d.RAJ2000.values
        scale = 3600 * np.cos(np.deg2rad(d.DEJ2000.values))

        def error(ra):
            return np.median(abs((observed - ra) * scale)[significant])

        alt = ra0 + d.pmRA.values * (2016 - d.epoch.values) / 3.6e6
        qa.append(
            dict(
                catalog=cat,
                ra_check_n=significant.sum(),
                ra_err_start=error(ra0),
                ra_err_propagated=error(pos[:, 0]),
                ra_err_without_cos=error(alt),
                raw=len(d),
                invalid_or_topcode=(~raw).sum(),
                flagged_valid=flagged.sum(),
                good=good.sum(),
                epoch_min=d.epoch.min(),
                epoch_max=d.epoch.max(),
                usable_motion=pm.sum(),
                shared_position=shared.sum(),
                shared_parent=(
                    np.isin(p["ls_id"][idx[ok]], west_ids).sum() if not isw else 0
                ),
                separation50=np.nanmedian(sep[secure]),
                separation95=np.nanpercentile(sep[secure], 95),
                fast_covered=(covered & fast).sum(),
                fast_secure=(secure & fast).sum(),
                selected_sweeps=len(parts),
                distinct_blocks=len(np.unique(p["sky_block"][idx[secure]])),
            )
        )
        for selection, s in [
            ("primary", ~shared),
            ("W", (~shared) & (width <= 0.2)),
            ("shared", shared),
        ]:
            if isw and selection == "shared":
                continue
            for b, k in enumerate(bins):
                if selection == "W" and b != 1:
                    continue
                m = (rb == b) & s
                u = m & clean
                i = idx[u]
                n = len(i)
                blocks = p["sky_block"][i]
                nb = len(np.unique(blocks))
                r = dict(
                    catalog=cat,
                    sample=selection,
                    r=k,
                    matched=(ok & m & good).sum(),
                    secure=(secure & m & good).sum(),
                    independent=(independent & m & good).sum(),
                    n=n,
                    ess=n,
                    blocks=nb,
                    sparse=n < 30 or nb < 5,
                    north=p["north"][i].sum(),
                    ir=p["ir"][i].sum(),
                    rep=0,
                )
                metrics.append(r)
                ref = d.Dist.values[u] / 1000
                pred = p["d"][i]
                mu = 5 * np.log10(pred / ref)
                x, y = np.log10(ref), np.log10(pred)
                assert np.isfinite(mu).all()
                for name, val, e in [("direct", y, xe), ("residual", mu, re)]:
                    hist = np.histogram2d(x, val, (xe, e))[0].astype("uint32")
                    grid["_".join([cat, selection, k, name])] = hist
                    r[name + "_outside"] = n - int(hist.sum())
                if not n:
                    continue
                for key, a in [
                    ("r_observed", p["common_observed_r"][i]),
                    ("gr", p["colors"][i, 0]),
                    ("rz", p["colors"][i, 1]),
                    ("subtype_or_K", pop[u]),
                ]:
                    r[key + "_min"] = np.nanmin(a)
                    r[key + "_max"] = np.nanmax(a)
                er = np.full(n, 0.2) if isw else d.e_Dist.values[u] / d.Dist.values[u]
                r["median_ref_fracerr"] = np.median(er)
                r["referr84"] = np.percentile(er, 84)
                if n < 3:
                    continue
                keys = "med_mu nmad_mu p16_mu p84_mu med_frac nmad_frac p16_frac p84_frac tail".split()
                stats = summ(mu)
                r.update(zip(keys, stats))
                if not r["sparse"]:
                    draw, inv = draws(blocks)
                    v = np.array([summ(np.repeat(mu, a[inv])) for a in draw])
                    r["rep"] = len(v)
                    for tag, vals in zip(
                        ["lo", "hi"], np.percentile(v, [2.5, 97.5], axis=0)
                    ):
                        r.update(zip([key + "_" + tag for key in keys], vals))
    for name, rows in [("flow", flow), ("qa", qa), ("metrics", metrics)]:
        pd.DataFrame(rows).to_csv(H / ("external_" + name + ".csv"), index=False)
    np.savez_compressed(H / "external_grids.npz", **grid)
    return wider


if __name__ == "__main__":
    external(parent())
