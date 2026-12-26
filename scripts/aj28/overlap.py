"""Counting stage. No use of the numerical distance residual."""

from footprint import X, Y, sha, bands, sample, np, pd, hp, shifted
from pairs import associate
from locus import train
from photdis.stage1 import hash_ids


def window():
    t = dict(np.load(X / "window.npz"))
    np.testing.assert_array_equal(t.pop("digest"), np.load(X / "lookup.npz")["sha"])
    assert np.all(np.char.strip(t["TYPE"]) == b"PSF")
    assert len(np.unique(t["LS_ID"])) == len(t["RA"])
    assert ((t["MASKBITS"] & sum(1 << i for i in [2, 3, 4, 5, 6, 7, 10])) == 0).all()
    assert (
        (t["NOBS"] >= 1)
        & (t["FRACMASKED"] < 0.4)
        & (t["FRACIN"] > 0.7)
        & (t["FRACFLUX"] < 0.5)
        & (t["FLUX"] * np.sqrt(t["FLUX_IVAR"]) >= 5)
    ).all()
    assert np.isfinite(t["MAG0"]).all()
    np.testing.assert_allclose(
        t["MAG0"][:, 1] - 2.5 * np.log10(t["MW_TRANSMISSION"][:, 1].astype(float)),
        t["R_COMMON"],
        atol=4e-6,
        rtol=0,
    )
    assert np.array_equal(t["HAS_PDF"], np.isin(t["ROUTE"], [1, 3]))
    t["valid"] = np.isfinite(t["DIST_P50_KPC"]) & (t["DIST_P50_KPC"] > 0)
    assert np.array_equal(t["HAS_PDF"], t["valid"])
    t["pos"] = np.c_[t["RA"], t["DEC"]]
    t["block"] = hp.ang2pix(8, *t["pos"].T, nest=True, lonlat=True)
    t["cal"] = hash_ids(t["block"] + 20261127) % 100 < 15
    a = train()
    t["fit"] = np.isin(t["LS_ID"], a["ls_id"]) | (
        (t["SOURCE_ID"] > 0) & np.isin(t["SOURCE_ID"], a["source_id"])
    )
    for name, ids in np.load(X / "prior.npz").items():
        t[name] = np.isin(t["LS_ID"], ids)
    t["bin"] = np.digitize(t["R_COMMON"], [18, 20, 21, 22])
    return t


def summarize(p, j, d):
    out = dict(
        n=len(j),
        blocks=len(np.unique(p["block"][j])),
        ge2=(d >= 2).sum(),
        ge5=(d >= 5).sum(),
        g3=(p["SOURCE_ID"][j] > 0).sum(),
        ir=p["W1_USED"][j].sum(),
    )
    if not len(j):
        return out
    a = p["MAG0"][j]
    for k, v in [
        ("gr", a[:, 0] - a[:, 1]),
        ("rz", a[:, 1] - a[:, 2]),
        ("d_kpc", d),
        ("r_obs", p["R_COMMON"][j]),
    ]:
        for suffix, value in zip(
            ["min", "p16", "median", "p84", "max"],
            np.percentile(v, [0, 16, 50, 84, 100]),
        ):
            out[k + "_" + suffix] = value
    return out


def distances(d):
    return dict(
        all=np.ones(len(d), bool),
        lt034=d < 0.34,
        b034_2=(d >= 0.34) & (d < 2),
        b2_5=(d >= 2) & (d < 5),
        ge5=d >= 5,
        ge2=d >= 2,
    )


def count():
    p = window()
    d, pos, q = sample()
    ref = 10 ** ((d.mu.values - 10) / 5)
    ix, sep = associate(pos, p["pos"])
    ctrl, sd = associate(shifted(pos), p["pos"])
    # Negative sentinel indices are never counted.
    ok = (ix >= 0) & (sep <= 0.6)
    shift = (ctrl >= 0) & (sd <= 0.6)
    survey = np.load(X / "lookup.npz")
    rows = []
    counts = []
    cells = []
    sys = d.Sys.ne("").values
    des = (d.rmag0 + d.Ar).values
    for area in ["pilot", "expansion", "combined"]:
        selected = survey[area] & q
        for m, tag in (
            [(selected, "all")]
            + [
                (
                    selected
                    & (np.digitize(des, [18, 20, 21, 22, 23]) == b)
                    & np.isfinite(des),
                    k,
                )
                for b, k in enumerate(bands + ["ge23"])
            ]
            + [(selected & ~np.isfinite(des), "missing")]
        ):

            def num(v):
                return (m & v).sum()

            rows.append(
                dict(
                    area=area,
                    DES_mean_r=tag,
                    eligible=m.sum(),
                    no_edge=num(ix == -1),
                    multiple=num(ix == -2),
                    annulus=num((ix == -3) | ((ix >= 0) & (sep > 0.60))),
                    unique=num(ok),
                    within03=num(ok & (sep <= 0.30)),
                    shift=num(shift),
                    no_G3=num(ok & (p["SOURCE_ID"][ix] == 0)),
                    fracflux_ge01=num(ok & (p["FRACFLUX"][ix].max(1) >= 0.1)),
                )
            )
        keep = selected & ok
        independent = keep & ~p["cal"][ix] & ~p["fit"][ix]
        supported = independent & p["HAS_PDF"][ix] & p["valid"][ix]
        new = supported & ~p["west"][ix] & ~p["late"][ix]
        for b, k in enumerate(bands):
            z = p["bin"][ix] == b

            def num(v):
                return (z & v).sum()

            counts.append(
                dict(
                    area=area,
                    r=k,
                    unique=num(keep),
                    train=num(keep & p["fit"][ix]),
                    cal=num(keep & p["cal"][ix]),
                    eligible=num(independent),
                    pdf=num(independent & p["HAS_PDF"][ix]),
                    valid=num(supported),
                    west=num(supported & p["west"][ix]),
                    late=num(supported & p["late"][ix]),
                    new=num(new),
                    new_g3=num(new & (p["SOURCE_ID"][ix] > 0)),
                    new_ir=num(new & p["W1_USED"][ix]),
                    new_ge2=num(new & (ref >= 2)),
                    new_ge5=num(new & (ref >= 5)),
                )
            )
        if area != "combined":
            continue
        assert new.sum() == len(np.unique(p["LS_ID"][ix[new]]))
        for population, strong in [
            ("all", q),
            ("unassigned", ~sys),
            ("associated", sys),
        ]:
            for b, mag in enumerate(bands):
                for interval, take in distances(ref).items():
                    source = selected & strong & take
                    z = new & source & (p["bin"][ix] == b)
                    i = ix[z]
                    control = (
                        source
                        & shift
                        & (p["bin"][ctrl] == b)
                        & ~p["cal"][ctrl]
                        & ~p["fit"][ctrl]
                        & p["valid"][ctrl]
                        & ~p["west"][ctrl]
                        & ~p["late"][ctrl]
                    )
                    rec = dict(
                        population=population,
                        r=mag,
                        interval=interval,
                        shift=control.sum(),
                        within03=(sep[z] <= 0.3).sum(),
                        blended=(p["FRACFLUX"][i].max(1) >= 0.1).sum(),
                        **summarize(p, i, ref[z])
                    )
                    if z.any():
                        rec.update(
                            sep50=np.median(sep[z]),
                            sep95=np.percentile(sep[z], 95),
                            median_Ar=d.Ar[z].median(),
                            median_Nobs=d.Nobs[z].median(),
                            median_RF3=d.RF3[z].median(),
                        )
                    rec["quantitative"] = (
                        len(i) >= 30
                        and rec["blocks"] >= 5
                        and rec["shift"] <= len(i) * 0.05
                        and rec["sep50"] <= 0.30
                    )
                    cells.append(rec)
        np.savez(
            X / "matched.npz",
            ref=ref[new],
            modulus=d.mu.values[new],
            d=p["DIST_P50_KPC"][ix[new]],
            block=p["block"][ix[new]],
            bin=p["bin"][ix[new]],
            associated=sys[new],
            id=p["LS_ID"][ix[new]],
        )
    for key, table in [("sky", rows), ("flow", counts), ("cells", cells)]:
        pd.DataFrame(table).to_csv(Y / (key + ".csv"), index=False)


if __name__ == "__main__":
    count()
