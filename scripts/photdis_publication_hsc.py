"""Audit the fixed HSC distance-scale candidate by observed magnitude."""

import argparse
import csv
import json
from pathlib import Path

import healpy as hp
import numpy as np

from photdis.stage1 import hash_ids, require_compute
from photdis_closeout_common import FROZEN, block_draws, csv_rows, interval, read, save_json, sha, verified_input
from photdis_closeout_deep import AB_MICROJY, BC, MIST, SURVEY_FIELDS, archived, fit_distance, hsc_dust_coefficients, mist_grid, mixture_parallax
from unified_sample_training_pool import index


BINS = (("all", -np.inf, np.inf), ("20–21", 20, 21), ("21–22", 21, 22), ("22–23", 22, 23))


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def load_field(field, receipt):
    root = FROZEN / "deep" / field
    sources = (("match", "complete.json", "matched.npz"),
               ("ext", "external_multicolour.json", "external_multicolour.npz"),
               ("comparison", "photdis_comparison.json", "photdis_comparison.npz"))
    out = []
    for role, name, payload in sources:
        path = verified_input(root / name, receipt, receipt["inputs"][field][role])
        record = json.loads(path.read_text())
        digest = record["model_pdf_summary_sha256"] if role == "ext" else (
            record["products" if role == "match" else "outputs"][payload])
        out.append(read(verified_input(root / payload, path, digest)))
    return out


def join(base, other, *, require_all):
    assert base.dtype == other.dtype == np.dtype("int64")
    order = np.argsort(base)
    assert len(np.unique(base)) == len(base) and len(np.unique(other)) == len(other)
    loc = index(base[order], other)
    assert not require_all or (loc >= 0).all()
    return np.where(loc >= 0, order[loc], -1)


def compare(block, raw, shifted):
    labels, inverse, draws = block_draws(block)
    n = len(raw)
    counts = np.bincount(inverse)
    gain = shifted - raw
    numerator = np.bincount(inverse, weights=gain)
    lo, hi = interval((draws @ numerator) / (draws @ counts)) if n else (np.nan, np.nan)
    loo = (gain.sum() - numerator) / (n - counts) if len(counts) > 1 else np.full(len(counts), np.nan)
    extreme = (int(np.argmin(loo)), int(np.argmax(loo))) if len(counts) > 1 else None
    grade = ("insufficient_blocks" if len(counts) < 10 else
             "positive" if lo > 0 and min(loo) > 0 else "negative" if hi < 0 else
             "one_block_sensitive" if lo > 0 else "unresolved")
    return dict(n=n, blocks=len(counts), source_kish_ess=n,
                effective_blocks=n*n/(counts@counts) if n else None,
                max_block_fraction=max(counts)/n if n else None,
                mean_raw=np.mean(raw) if n else None, mean_shifted=np.mean(shifted) if n else None,
                gain=np.mean(gain) if n else None, low95=lo, high95=hi,
                loo_min=loo[extreme[0]] if extreme else None, loo_max=loo[extreme[1]] if extreme else None,
                loo_min_block=int(labels[extreme[0]]) if extreme else None,
                loo_max_block=int(labels[extreme[1]]) if extreme else None, grade=grade), zip(labels, counts)


def run(prior, output):
    receipt = json.loads((prior / "complete.json").read_text())
    cached = rows(verified_input(prior / "heldout_signed_parallax.csv", prior, receipt["outputs"]["heldout_signed_parallax.csv"]))
    decisions = rows(verified_input(prior / "scale_decisions.csv", prior, receipt["outputs"]["scale_decisions.csv"]))
    stats, memberships, block_counts, sensitivity = [], [], [], []
    mist_context = None
    for field in SURVEY_FIELDS:
        t, ext, comparator = load_field(field, receipt)
        j = join(t["ls_id"], ext["ls_id"], require_all=True)
        assert np.all(t["TYPE"][j] == b"PSF")
        hsc = ext["support"]
        block = hp.ang2pix(128, t["RA"][j], t["DEC"][j], nest=True, lonlat=True)
        anchor = (hash_ids(block + 20261127) % 3) == 0
        np.testing.assert_array_equal(anchor, ext["anchor"])
        parallax, formal = ext["gaia_signed"], ext["gaia_error"]
        error = np.hypot(formal, .015)
        held = hsc & ~anchor & np.isfinite(parallax + error) & (error > 0)
        z = [row for row in cached if row["field"] == field]
        np.testing.assert_array_equal(ext["ls_id"][held], np.array([int(row["ls_id"]) for row in z], "i8"))
        for actual, column in ((block, "block"), (parallax, "signed_parallax"), (formal, "signed_error")):
            np.testing.assert_allclose(actual[held], [float(row[column]) for row in z], rtol=1e-7, atol=1e-12)
        raw, shifted = (np.array([float(row[name]) for row in z]) for name in ("score_raw", "score_candidate"))
        comparison_row = join(comparator["ls_id"], ext["ls_id"], require_all=False)
        paired = (comparison_row >= 0) & comparator["external_comparison_supported"][comparison_row]
        paired &= np.isfinite(comparator["qrf_mu"][comparison_row, 2])
        r = t["common_observed_r"][j]
        d = next(row for row in decisions if row["field"] == field)
        for i, a in enumerate(np.flatnonzero(held)):
            memberships.append(dict(field=field, ls_id=int(ext["ls_id"][a]), source_id=int(t["source_id"][j[a]]),
                                    block=int(block[a]), common_observed_r=r[a], hsc_gi=ext["hsc_color_gi"][a],
                                    photdis_hsc_pair=bool(paired[a]), gaia_formal_mas=formal[a], signed_parallax_mas=parallax[a],
                                    predicted_parallax_mas=ext["predicted_plx_mean"][a], score_raw=raw[i], score_candidate=shifted[i]))
        for label, lower, upper in BINS:
            select = (r >= lower) & (r < upper)
            use = select[held]
            union = select & held
            scores, counts = compare(block[union], raw[use], shifted[use])
            entry = dict(field=field, magnitude_bin=label, candidate_mu_mag=float(d["candidate"]),
                         external_rows=int(select.sum()), hsc_supported=int((select & hsc).sum()),
                         photdis_pdf_paired=int((select & paired).sum()), **scores)
            for column, values in (("predicted_parallax_mas", ext["predicted_plx_mean"]),
                                   ("gaia_formal_mas", formal), ("hsc_gi_mag", ext["hsc_color_gi"])):
                values = values[union & np.isfinite(values)]
                entry.update({f"{column}_q{p}": np.percentile(values, p) if len(values) else None for p in (16, 50, 84)})
            stats.append(entry)
            block_counts.extend(dict(field=field, magnitude_bin=label, block=int(b), sources=int(n)) for b, n in counts)
            if label == "all":
                expected = {"ELAIS-N1": (1029, 32, .052208, 22.217, .048447, .055848),
                            "E-COSMOS": (826, 37, .014314, 28.969, .009739, .018730)}[field]
                np.testing.assert_allclose([entry[k] for k in ("n", "blocks", "gain", "effective_blocks", "loo_min", "loo_max")],
                                           expected, atol=.00051, rtol=0)
                np.testing.assert_allclose([entry["low95"], entry["high95"]],
                                           [float(d["holdout_gain_lower95"]), float(d["holdout_gain_upper95"])], atol=1e-10)
            if lower == 22:
                assert entry["photdis_pdf_paired"] == {"ELAIS-N1": 764, "E-COSMOS": 906}[field]
            if lower >= 21 and entry["grade"] == "positive":
                if mist_context is None:
                    mist = verified_input(archived(MIST), prior, receipt["inputs"]["MIST"])
                    bc = verified_input(archived(BC), prior, receipt["inputs"]["bolometric_correction"])
                    grid, population, _ = mist_grid(mist)
                    mist_context = grid, population, hsc_dust_coefficients(bc)
                grid, population, extinction = mist_context
                p = j[union]
                flux, ferr = t["deep_flux_microjy"][p, :5], t["deep_error_microjy"][p, :5]
                good = t["deep_quality"][p, :5] & (flux > 0)
                with np.errstate(divide="ignore", invalid="ignore"):
                    mag = np.where(good, AB_MICROJY - 2.5*np.log10(flux), np.nan)
                    sig = np.where(good, (2.5/np.log(10))*ferr/flux, np.nan)
                mu, sigma, mass, chi = fit_distance(mag - t["EBV"][p, None]*extinction, sig, grid, population)
                np.testing.assert_allclose(chi, ext["min_chi2"][union], atol=1e-7, rtol=0)
                for zp in (-.015, 0., .015):
                    a, b = (mixture_parallax(mu, sigma, mass, shift, parallax[union]-zp, error[union])[:, 0]
                            for shift in (0., entry["candidate_mu_mag"]))
                    if zp == 0:
                        np.testing.assert_allclose(a, raw[use], atol=1e-8, rtol=0)
                        np.testing.assert_allclose(b, shifted[use], atol=1e-8, rtol=0)
                    result, _ = compare(block[union], a, b)
                    sensitivity.append(dict(field=field, magnitude_bin=label, added_to_prediction_mas=zp, **result))
    output.mkdir(parents=True, exist_ok=True)
    for name, records in (("hsc_magnitude_bins", stats), ("hsc_heldout_identities", memberships),
                          ("hsc_block_counts", block_counts), ("hsc_shared_zero_point", sensitivity)):
        if records:
            csv_rows(output / f"{name}.csv", records)
    save_json(output / "complete.json", dict(input=sha(prior / "complete.json"), source=sha(Path(__file__)),
              objects=len(memberships), magnitude_rows=len(stats), sensitivity_rows=len(sensitivity),
              output={p.name:sha(p) for p in output.glob("*.csv")}))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prior", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    require_compute()
    run(args.prior, args.output)
