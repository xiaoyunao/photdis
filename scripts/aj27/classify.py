"""Observed classes, conditional retention and paired composition."""

from measure import (
    np,
    pd,
    os,
    H,
    J,
    D,
    A,
    Path,
    bins,
    load,
    HASHES,
    subset,
    mask,
    parent,
    external,
    grid,
    grids,
    planes,
    xe,
    ye,
    classes,
    deep,
    matches,
    associate,
    shifted,
    tree,
    hp,
    selections,
    reducer,
    ci,
    div,
    coverage,
    table,
)


def summarize(name, p, labels, secure, extra=None):
    r = p["common_observed_r"]
    assert (r < 23).all()
    names = np.unique(labels)
    for mag, rule, b in selections(p):
        if not b.any():
            continue
        modes = {"all": b}
        if mag == "18-20":
            modes.update(
                north=b & p["north"],
                south=b & ~p["north"],
                optical=b & ~p["ir"],
                infrared=b & p["ir"],
            )
            if extra is not None:
                modes.update({k: b & (extra == k) for k in np.unique(extra)})
        for tag, z in modes.items():
            if not z.any():
                continue
            lab = labels[z]
            l = p["L"][z]
            bk = p["sky_block"][z]
            active = np.isin(lab, secure) & (l >= 0)
            kept = active & (l == 1)
            rej = active & (l == 0)
            agg = reducer(bk)
            den, after, drop = [agg(v.astype(float)) for v in (active, kept, rej)]
            rbin = np.floor(r[z] * 2)
            for k in names:
                m = lab == k
                if not m.any():
                    continue
                known = m & (l >= 0)
                passed = m & (l == 1)
                failed = m & (l == 0)
                blocks = len(np.unique(bk[known]))
                a = dict(
                    source=name,
                    r=mag,
                    selection=rule,
                    stratum=tag,
                    label=k,
                    secure=k in secure,
                    base=len(m),
                    n=m.sum(),
                    unknown=(l < 0).sum(),
                    secure_n=np.isin(lab, secure).sum(),
                    evaluable_secure=active.sum(),
                    pass_secure=kept.sum(),
                    reject_secure=rej.sum(),
                    indeterminate=(m & (l < 0)).sum(),
                    kept=passed.sum(),
                    rejected=failed.sum(),
                    blocks=blocks,
                    sparse=known.sum() < 30 or blocks < 5,
                )
                classes.append(a)
                ca, cb, cc = [agg(v.astype(float)) for v in (known, passed, failed)]
                ci(a, "retention", div(cb, ca))
                if k in secure:
                    before = div(ca, den)
                    post = div(cb, after)
                    for field, v in [
                        ("before", before),
                        ("after", post),
                        ("change", post - before),
                        ("share_rejected", div(cc, drop)),
                    ]:
                        ci(a, field, v)
                    if mag == "18-20" and tag == "all":
                        # Common pre-cut distribution. No transfer across a missing bin.
                        q = pd.crosstab(rbin[active], lab[active])
                        common_bins = q.index[
                            (q.reindex(columns=secure, fill_value=0) > 0).all(axis=1)
                        ]
                        take = active & np.isin(rbin, common_bins)
                        a["common_n"] = take.sum()
                        if take.any():
                            a["common_retention"] = (
                                sum(
                                    (take & (rbin == j)).sum()
                                    * passed[rbin == j].sum()
                                    / known[rbin == j].sum()
                                    for j in common_bins
                                )
                                / take.sum()
                            )
                if tag == "all" and mag == "18-20" and k in secure:
                    grid(name + "/" + rule + "/" + k, p, np.flatnonzero(z)[m])


def deep_fields():
    for field in HASHES:
        t, a, c = load(D / "data", field)
        assert (t["TYPE"] == b"PSF").all() and t["ls_id"].dtype.itemsize == 8
        sel = c["selected"]
        for key in ("sample_row", "deep_row"):
            _, inv, n = np.unique(c[key], return_inverse=True, return_counts=True)
            assert (n[inv[sel]] == 1).all()
        assert np.array_equal(c["deep_row"][sel], t["deep_row"])
        src = np.column_stack([t["RA"], t["DEC"]])
        ref = np.column_stack([c["RA"], c["DEC"]])
        # The original candidate table contains edges, not the full parent sky.
        shift = associate(shifted(src), ref, 1)[0]
        sep = np.rad2deg(2 * np.arcsin(c["separation_chord"][sel] / 2)) * 3600
        assert sep.max() <= 1.00001
        matches.append(
            dict(
                source=field,
                baseline=len(sel),
                matched=len(src),
                shift=(shift >= 0).sum(),
                sep50=np.median(sep),
                sep95=np.percentile(sep, 95),
            )
        )
        j = np.load(A / "joined.npy")
        assert np.all(np.diff(j["ls_id"]) > 0)
        j = j[np.searchsorted(j["ls_id"], t["ls_id"])]
        np.testing.assert_array_equal(j["ls_id"], t["ls_id"])
        np.testing.assert_array_equal(j["r"], a["r"])
        np.testing.assert_array_equal(j["r"], t["common_observed_r"])
        t.update(w=j["w"], ir=j["ir"])
        t["colors"], t["L"] = mask(t)
        ig = a["i_label"] != 0
        compact = a["i_label"] == 1
        five = np.isin(a["global_label"], [1, 2])
        other = a["global_label"] == 2
        flux = t["deep_flux_microjy"][:, 2]
        fl = c["isCompact_HSC-I"][sel]
        np.testing.assert_array_equal(ig & fl, compact)
        if field == "E-COSMOS":
            e = np.load(J / "cosmos.npz")
            np.testing.assert_array_equal(e["ID"], t["deep_id"])
            np.testing.assert_array_equal(fl, e["isCompact_HSC-I"] == 84)
            assert np.isin(e["isCompact_HSC-I"], [70, 84]).all()
            np.testing.assert_allclose(flux, e["FLUX_PSF_HSC-I"], equal_nan=True)
            model = e["FLUX_CMODEL_HSC-I"]
            err = e["FLUXERR_CMODEL_HSC-I"]
        else:
            e = np.load(Path(os.environ["D"]) / (field + ".npz"))
            np.testing.assert_array_equal(e["deep_row"], t["deep_row"])
            model = e["FLUX_CMODEL_bands"][:, 2]
            err = e["FLUXERR_CMODEL_bands"][:, 2]
        use = (
            t["in_geometric_proxy"]
            & t["outside_bright_star_mask"].astype(bool)
            & t["deep_quality"][:, 2]
            & (flux > 0)
            & np.isfinite(model)
            & (model > 0)
            & np.isfinite(err)
            & (err > 0)
        )
        np.testing.assert_array_equal(use, ig)
        with np.errstate(all="ignore"):
            eq = -2.5 * np.log10(flux / model) < 0.02
        for mag, rule, b in selections(t):
            for label, s in [
                ("all", b),
                ("kept", b & (t["L"] == 1)),
                ("rejected", b & (t["L"] == 0)),
                ("indeterminate", b & (t["L"] < 0)),
            ]:

                def n(m):
                    return (s & m).sum()

                row = dict(
                    field=field,
                    r=mag,
                    selection=rule,
                    locus=label,
                    n=s.sum(),
                    i_usable=n(ig),
                    missing=n(~ig),
                    extended=n(ig & ~compact),
                    eq_extended=n(ig & ~eq),
                    flag_only=n(ig & ~compact & eq),
                    eq_only=n(ig & compact & ~eq),
                    five_compact=n(five),
                    other_template=n(other),
                )
                deep.append(row)
                if rule == "W" and label == "all":
                    assert [
                        row[k]
                        for k in [
                            "n",
                            "i_usable",
                            "extended",
                            "five_compact",
                            "other_template",
                        ]
                    ] == (
                        [6419, 2158, 307, 1839, 850]
                        if field == "ELAIS-N1"
                        else [6832, 2740, 572, 2133, 616]
                    )
                    if field == "ELAIS-N1":
                        assert (
                            row["eq_extended"] == 161
                            and row["flag_only"] == 146
                            and row["eq_only"] == 0
                        )
        for k, x in [("flag", compact), ("eq1", eq)]:
            summarize(
                field + "_" + k,
                t,
                np.select([~ig, x], ["missing", "compact"], "extended"),
                ["compact", "extended"],
            )
        summarize(
            field + "_template",
            t,
            np.select(
                [five & other, five, a["global_label"] == 3],
                ["galaxy", "star", "not_compact"],
                "missing",
            ),
            ["star", "galaxy"],
        )
        if field == "E-COSMOS":
            yield t["ls_id"], np.select(
                [~ig, eq != compact, compact],
                ["i_missing", "disputed", "i_compact"],
                "i_extended",
            )


def acs(p, ids, groups):
    a = pd.read_csv(J / "acs2.csv")
    coords = a[["ra", "dec"]].values
    # Use the documented pointing from the private TAP query.
    center = np.load(J / "pointing.npy")
    inside = tree(center[None]).query(hp.ang2vec(*p["pos"].T, lonlat=True))[
        0
    ] < np.deg2rad(0.46)
    t = subset(p, inside)
    i, d = associate(t["pos"], coords)
    ctrl, _ = associate(shifted(t["pos"]), coords)
    keys = np.argsort(ids)
    u = np.searchsorted(ids[keys], t["ls_id"]).clip(0, len(ids) - 1)
    group = np.where(t["ls_id"] == ids[keys[u]], groups[keys[u]], "no_HSC")
    ok = i >= 0
    m = a.mu_class.values[i]
    blend = tree(coords).query(hp.ang2vec(*coords.T, lonlat=True), k=2)[0][
        :, 1
    ] < np.deg2rad(1.5 / 3600)
    lab = np.select(
        [
            i == -1,
            i == -2,
            i == -3,
            a.mag_auto.values[i] < 19,
            blend[i],
            a["flags"].values[i] != 0,
            m == 3,
            m == 1,
            m == 2,
        ],
        [
            "unmatched",
            "ambiguous",
            "annulus",
            "bright",
            "blend",
            "flag",
            "spurious",
            "galaxy",
            "point",
        ],
        "missing",
    )
    summarize("ACS", t, lab, ["point", "galaxy"], group)
    matches.append(
        dict(
            source="ACS",
            baseline=len(i),
            matched=ok.sum(),
            shift=(ctrl >= 0).sum(),
            sep50=np.nanmedian(d),
            sep95=np.nanpercentile(d, 95),
        )
    )


def desi(p):
    s = dict(np.load(J / "spectra.npz"))
    cells = np.unique(s["cell"])
    assert not any("-main-other-" in name for name in s["files"])
    # One representative coordinate per coadd target, regardless of class.
    _, first, inv, n = np.unique(
        s["TARGETID"], return_index=True, return_inverse=True, return_counts=True
    )
    conf = np.bincount(inv, weights=(s["SPECTYPE"] != s["SPECTYPE"][first[inv]])) > 0
    assert not (
        np.bincount(inv, weights=(s["cell"] != s["cell"][first[inv]])) > 0
    ).any()
    r = {k: v[first] for k, v in s.items() if k != "files"}
    epoch = r["REF_EPOCH"]
    ra, dec = r["TARGET_RA"], r["TARGET_DEC"]
    dt = (
        np.where((epoch > 0) & np.isfinite(r["PMRA"] + r["PMDEC"]), 2016 - epoch, 0)
        / 3.6e6
    )
    pos = np.column_stack(
        (
            ra + dt * np.nan_to_num(r["PMRA"]) / np.cos(np.deg2rad(dec)),
            dec + dt * np.nan_to_num(r["PMDEC"]),
        )
    )
    obs = hp.ang2pix(64, *p["pos"].T, nest=True, lonlat=True)
    take = np.isin(obs, cells)
    for fac in [-1, 1]:
        for k in [0, 1]:
            test = p["pos"].copy()
            test[:, k] += (
                fac * 0.012 / (np.cos(np.deg2rad(test[:, 1])) if k == 0 else 1)
            )
            take &= hp.ang2pix(64, *test.T, nest=True, lonlat=True) == obs
    t = subset(p, take)
    j, d = associate(t["pos"], pos)
    ctrl, _ = associate(shifted(t["pos"]), pos)
    valid = (r["OBJTYPE"] == "TGT") & (r["ZWARN"] == 0)
    lab = np.select(
        [j == -1, j == -2, j == -3, conf[j], n[j] > 1, ~valid[j]],
        ["unmatched", "ambiguous", "annulus", "conflict", "repeat", "unusable"],
        r["SPECTYPE"][j],
    )
    assert set(np.unique(r["SPECTYPE"])) == {"STAR", "GALAXY", "QSO"}
    flags = r["DESI_TARGET"][j].astype("i8")
    program = np.select(
        [
            j < 0,
            ~r["main"][j],
            flags & (1 << 61) != 0,
            flags & (1 << 62) != 0,
            flags & (1 << 60) != 0,
            flags & 7 != 0,
        ],
        ["no_target", "nonmain", "MWS", "secondary", "BGS", "LRG_ELG_QSO"],
        "other",
    )
    rows = []
    for mag, rule, b in selections(t):
        for k in ["STAR", "GALAXY", "QSO"]:
            z = b & (lab == k)
            low = r["DELTACHI2"][j] < 25
            rows.append(
                dict(
                    r=mag,
                    selection=rule,
                    label=k,
                    n=z.sum(),
                    low_confidence=(low & z).sum(),
                    low_rejected=(low & z & (t["L"] == 0)).sum(),
                    missing_epoch=(z & (epoch[j] <= 0)).sum(),
                )
            )
    table("desi_quality", rows)
    summarize("DESI", t, lab, ["STAR", "GALAXY", "QSO"], program)
    matches.append(
        dict(
            source="DESI",
            baseline=len(j),
            matched=(j >= 0).sum(),
            shift=(ctrl >= 0).sum(),
            sep50=np.nanmedian(d),
            sep95=np.nanpercentile(d, 95),
            coadds=len(inv),
            targets=len(n),
            files=len(s["files"]),
            pixels=len(cells),
            repeat=(n > 1).sum(),
            conflict=conf.sum(),
            low_dchi=(
                (j >= 0) & (n[j] == 1) & valid[j] & (r["DELTACHI2"][j] < 25)
            ).sum(),
        )
    )


if __name__ == "__main__":
    coverage()
    p = parent()
    for k, t in external(p).items():
        summarize(k, t, np.full(len(t["w"]), k), [k])
    for ids, g in deep_fields():
        acs(p, ids, g)
    desi(p)
    for name, rows in [
        ("deep_labels", deep),
        ("grz_classes", classes),
        ("associations", matches),
        ("grz_planes", planes),
    ]:
        table(name, rows)
    loc = pd.read_csv(H / "grz_locus.csv")
    np.savez_compressed(
        H / "grz_grids.npz",
        x_edges=xe,
        y_edges=ye,
        plane=np.array([r["plane"] for r in planes]),
        raw=np.stack([r[0] for r in grids]),
        weighted=np.stack([r[1] for r in grids]),
        **{
            "locus_" + k: loc[k].values
            for k in ("t", "lo", "median_u", "hi", "linked", "var0", "var1", "slope")
        }
    )
