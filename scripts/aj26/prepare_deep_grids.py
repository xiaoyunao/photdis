"""Aggregate observed Legacy and transformed HSC magnitudes for Figure 8.
Usage: python prepare_deep_grids.py DATA_ROOT NEW_FILE.npz
Contract: binned counts, x first. Check band order and residual sign against
the original closeout script before use. No input files are modified.
"""

import argparse
import hashlib
from pathlib import Path
import numpy as np

HASHES = {
    "ELAIS-N1": (
        "dc0e3877a9ce1c9545a073e75d5b02151c483f20dd8ad4ace90695376e84c706",
        "3a6c8b5fd989e7656dd8370e63a58e2ac639043bf141ba5ea29e8d079204c6d9",
    ),
    "E-COSMOS": (
        "073c72cd9f4035828736cdd8bf854ce697bcc95bc5f96829f0462783fedc3bf5",
        "dd771e777864f51e6fcc63b0e438634edefc386ed9d4373e19f0d1801be775a7",
    ),
}


def verified(path, expected):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1048576), b""):
            digest.update(chunk)
    if digest.hexdigest() != expected:
        raise ValueError(f"Unexpected archive checksum: {path}")
    return np.load(path, allow_pickle=False)


import csv, json, os
import healpy as hp
from photdis.stage1 import hash_ids
from photdis.unified_photometry import paired_measurement_covariance, magnitude_error

old = Path("manifests/final_catalogue_20261208")
uni = Path("manifests/unified_sample_20261127/deep")


def load(root, field):
    hm, ha = HASHES[field]
    raw = root / "unified_sample_20261127/deep" / field / "matched.npz"
    summary = (
        root / "scientific_closeout_20261129/deep" / (field + "_figure_inputs.npz")
    )
    t = dict(verified(raw, hm))
    a = dict(verified(summary, ha))
    assert (t["TYPE"] == b"PSF").all() and t["bands"][:5].tolist() == [
        "HSC-" + b for b in "GRIZY"
    ]
    np.testing.assert_array_equal(t["common_observed_r"], a["r"])
    info = json.loads((uni / field / "complete.json").read_text())
    c = verified(
        Path(os.environ["D"])
        / "data/unified_sample_20261127/deep"
        / field
        / "candidate_matches.npz",
        info["products"]["candidate_matches.npz"],
    )
    sel = c["selected"]
    for k in ("ls_id", "deep_row"):
        np.testing.assert_array_equal(c[k][sel], t[k])
        assert len(np.unique(t[k])) == sel.sum()
    assert (c["TYPE"] == b"PSF").all()
    np.testing.assert_array_equal(c["ID"][sel], t["deep_id"])
    return t, a, c


def exclusions(x, y, xe, ye, n):
    valid = (x >= xe[0]) & (x <= xe[-1])
    v = [
        sum(x < xe[0]),
        sum(x > xe[-1]),
        sum(valid & (y < ye[0])),
        sum(valid & (y > ye[-1])),
    ]
    assert sum(v) + n == len(x)
    return [n, *v]


def make(root, output):
    xedges = np.linspace(14.0, 26.0, 241)
    dedges = np.linspace(-0.5, 0.5, 101)
    upper = np.zeros((2, 3, 240, 240), np.uint32)
    lower = np.zeros((2, 3, 240, 100), np.uint32)
    counts = np.zeros((2, 3), np.int64)
    nmad = np.empty((2, 3))
    frozen = np.load(old / "HSC_independent_photometry.npz")
    rows = []
    for i, field in enumerate(HASHES):
        t, a, c = load(root, field)
        r = a["r"]
        flux = t["flux"]
        delta = a["residual"]
        std = a["standardized"]
        assert flux.shape == delta.shape == std.shape == (len(r), 3)
        np.testing.assert_array_equal(frozen[field + "_r"], r)
        np.testing.assert_array_equal(frozen[field + "_sigma_residual"], std[:, 0])
        block = hp.ang2pix(128, t["RA"], t["DEC"], lonlat=True, nest=True)
        anchor = hash_ids(block + 20261127) % 3 == 0
        assert (t["north"] == (i == 0)).all()
        model = json.loads((uni / field / "external_multicolour.json").read_text())[
            "photometry_models"
        ][str(1 - i)]
        p = np.array(model["parameters"])
        h = t["deep_flux_microjy"][:, [0, 1, 3]]
        ok = (
            t["deep_quality"][:, [0, 1, 3]].all(1)
            & (h > 0).all(1)
            & t["hsc_star"].astype(bool)
            & t["outside_bright_star_mask"].astype(bool)
            & t["in_geometric_proxy"]
        )
        he = (
            2.5
            / np.log(10)
            * t["deep_error_microjy"][:, [0, 1, 3]]
            / np.where(h > 0, h, np.nan)
        )
        le = magnitude_error(flux, t["flux_ivar"])
        cal = (
            anchor
            & ok
            & (r >= 16)
            & (r < 20)
            & (he < 0.04).all(1)
            & (le < 0.037).all(1)
        )
        assert cal.sum() == model["n"]
        use = ok & ~anchor
        mag = 2.5 * np.log10(3631e6) - 2.5 * np.log10(h[use])
        trans = mag + p[:, 0] + p[:, 1] * (mag[:, [0, 1, 1]] - mag[:, [1, 2, 2]])
        cov = paired_measurement_covariance(he[use], le[use], p[:, 1])
        np.testing.assert_allclose(
            std[use], delta[use] / np.sqrt(cov.diagonal(axis1=1, axis2=2)), atol=1.0e-8
        )
        original = np.genfromtxt(
            uni / field / "photometry_agreement.csv",
            delimiter=",",
            names=True,
            dtype=None,
            encoding="utf8",
        )
        for j, band in enumerate("grz"):
            valid = np.isfinite(std[:, j])
            assert np.array_equal(valid, use) and np.array_equal(
                valid, np.isfinite(delta[:, j])
            )
            diff = delta[valid, j].astype(float)
            y = 22.5 - 2.5 * np.log10(flux[valid, j].astype(float))
            x = y - diff
            err = abs(x - trans[:, j]).max()
            assert np.isfinite(y).all() and err < 1e-10
            counts[i, j] = len(y)
            if j == 0:
                assert len(y) == (10135, 13013)[i]
            upper[i, j] = np.histogram2d(x, y, bins=(xedges, xedges))[0]
            lower[i, j] = np.histogram2d(x, diff, bins=(xedges, dedges))[0]
            for label, lo, hi in [
                ("all", -np.inf, 23),
                ("lt18", -np.inf, 18),
                ("18-20", 18, 20),
                ("20-21", 20, 21),
                ("21-22", 21, 22),
                ("22-23", 22, 23),
            ]:
                z = (r[valid] >= lo) & (r[valid] < hi)
                v = diff[z]
                l, m, u = np.quantile(v, [0.16, 0.5, 0.84]) if len(v) else ("", "", "")
                s = 1.4826 * np.median(abs(v - m)) if len(v) else ""
                if lo >= 18:
                    orig = original[
                        (original["filter"] == band) & (original["r_lo"] == lo)
                    ][0]
                    assert orig["n"] == len(v) and abs(orig["nmad"] - s) < 1e-10
                if lo == 22:
                    nmad[i, j] = s
                out = []
                for yy, edges in ((y, xedges), (diff, dedges)):
                    n = int(np.histogram2d(x[z], yy[z], bins=(xedges, edges))[0].sum())
                    out += exclusions(x[z], yy[z], xedges, edges, n)
                rows.append(
                    [field, band, label, len(v), l, m, u, s, err, cal.sum(), *out]
                )
            print(field, band, len(y), err, s)
    np.testing.assert_allclose(
        nmad, [[0.141, 0.073, 0.044], [0.091, 0.049, 0.039]], atol=0.0005, rtol=0
    )
    with (output.parent / "deep_qa.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "field band r valid p16 median p84 nmad max_dx calibration_n".split()
            + [
                a + "_" + b
                for a in ("direct", "residual")
                for b in "kept xlow xhigh ylow yhigh".split()
            ]
        )
        w.writerows(rows)
    with output.open("xb") as f:
        np.savez_compressed(
            f,
            fields=np.array(list(HASHES)),
            bands=np.array(list("grz")),
            mag_edges=xedges,
            delta_edges=dedges,
            direct=upper,
            residual=lower,
            n_valid=counts,
            nmad_faint=nmad,
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("root", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    make(args.root, args.output)
