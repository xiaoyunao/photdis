"""Separate conditional cluster anchors. Use HUGS published membership in percent."""

from footprint import X, Y, np, pd, hp, orbit, historical, bands, names, shifted, sha
from pairs import associate, tree
from overlap import window


def counts():
    p = window()
    prev = historical()
    audit = []
    flow = []
    anchors = []
    for code, name in names.items():
        ra, dec, pma, pmd = orbit()[code]
        path = next(X.glob("*ngc" + code + "*meth1.txt"))
        with path.open() as f:
            header = "".join(next(f) for _ in range(51))
        assert "Membership Probability" in header and "epoch 2015.0" in header
        mag, prob, x, y = np.loadtxt(path, usecols=(20, 32, 33, 34), unpack=True)
        assert np.isfinite(x + y).all()
        eligible = np.isfinite(prob) & (prob > 90) & (prob <= 100)
        invalid = ~np.isfinite(prob) | (prob < 0) | (prob > 100)
        pos = np.c_[x + pma / 3600000 / np.cos(np.deg2rad(y)), y + pmd / 3600000]
        a = hp.ang2vec(*pos.T, lonlat=True)
        radii = (
            np.rad2deg(
                2
                * np.arcsin(
                    np.linalg.norm(a - hp.ang2vec(ra, dec, lonlat=True), axis=1) / 2
                )
            )
            * 60
        )
        assert radii.max() < 7.5
        idx, sep = associate(pos, p["pos"], 0.30)
        ctrl, _ = associate(shifted(pos), p["pos"], 0.30)
        candidate = eligible & (idx >= 0)
        blur = np.zeros(len(x), bool)
        neighbor = np.zeros(len(x), bool)
        validmag = np.isfinite(mag) & (mag > 0) & (mag < 90)
        near = tree(pos).query_ball_point(a[candidate], np.deg2rad(1 / 3600))
        for i, js in zip(np.flatnonzero(candidate), near):
            j = np.array(js)
            j = j[j != i]
            neighbor[i] = len(j) > 0
            blur[i] = np.any(validmag[j] & (mag[j] <= mag[i] + 2.5))
        isolated = candidate & ~blur & validmag
        k = prev["system"] == name
        mu = np.unique(prev["mu"][k]).item()
        err = np.unique(prev["scale_common_sigma"][k]).item()
        base = isolated & ~p["cal"][idx] & ~p["fit"][idx]
        current = base & p["valid"][idx]
        old = np.isin(p["LS_ID"][idx], prev["ls_id"][k])
        other = np.isin(p["LS_ID"][idx], prev["ls_id"][~k])
        assert not (candidate & other).any()
        rbin = p["bin"][idx]
        assert len(np.unique(idx[current])) == current.sum()
        rec = dict(
            system=name,
            release_sha=sha(path),
            rows=len(x),
            unavailable=(prob == -1).sum(),
            invalid_including_missing=invalid.sum(),
            above90=eligible.sum(),
            multiple=(eligible & (idx == -2)).sum(),
            unique=candidate.sum(),
            offset_unique=(eligible & (ctrl >= 0)).sum(),
            bad606=(candidate & ~validmag).sum(),
            bright_neighbor=(candidate & validmag & blur).sum(),
            isolated=isolated.sum(),
            train=(isolated & p["fit"][idx]).sum(),
            cal=(isolated & p["cal"][idx]).sum(),
            valid_pdf=current.sum(),
            prior=(current & old).sum(),
            incremental=(current & ~old).sum(),
            mu=mu,
            sigma_mu=err,
        )
        for tag, take in [
            ("members", eligible),
            ("matched", candidate),
            ("isolated", isolated),
            ("valid", current),
        ]:
            if take.any():
                for label, v in zip(
                    ["min", "med", "max"], np.percentile(radii[take], [0, 50, 100])
                ):
                    rec[tag + "_arcmin_" + label] = v
        audit.append(rec)
        for b, band in enumerate(bands):
            z = rbin == b
            q = current & z
            flow.append(
                dict(
                    system=name,
                    r=band,
                    unique=(candidate & z).sum(),
                    isolated=(isolated & z).sum(),
                    independent=(base & z).sum(),
                    pdf=q.sum(),
                    prior=(q & old).sum(),
                    new=(q & ~old).sum(),
                    no_neighbor=(q & ~neighbor).sum(),
                    strict_new=(q & ~neighbor & ~old).sum(),
                )
            )
            if q.any():
                anchors.append(
                    dict(
                        system=name,
                        r=band,
                        mu=mu,
                        common_sigma=err,
                        n=q.sum(),
                        new=(q & ~old).sum(),
                        n_systems=1,
                        radial_med_arcmin=np.median(radii[q]),
                        sep_med_arcsec=np.median(sep[q]),
                    )
                )
    for tag, rows in [("hugs", audit), ("hugs_flow", flow), ("anchors", anchors)]:
        pd.DataFrame(rows).to_csv(Y / (tag + ".csv"), index=False)


if __name__ == "__main__":
    counts()
