#!/usr/bin/env python3
"""Compare the frozen common QRF with HSC multicolour estimates on identical S rows."""

import argparse
import json

import joblib
import numpy as np

from photdis.stage1 import require_compute
from photdis.v3.metrics import distance_summary
from unified_sample_catalogue import R_CELLS
from unified_sample_deep import DEST, SURVEY_FIELDS
from unified_sample_model import DEST as MODEL, model_inputs, predict_batches
from unified_sample_references import DEST as REFERENCES, columns, verified_input
from unified_sample_training_pool import index
from v2_0_common import atomic_npz, csv_rows, save_json, sha


def run(field, workers):
    p = DEST / field
    source = p / 'matched.npz'
    core = columns(source, ('ls_id', 'TYPE', 'source_id', 'flux', 'flux_ivar', 'mw_transmission', 'north', 'common_observed_r'))
    a = p / 'external_multicolour.npz'
    receipt = p / 'external_multicolour.json'
    external = columns(verified_input(a, receipt, json.loads(receipt.read_text())['model_pdf_summary_sha256']),
                       ('ls_id', 'TYPE', 'support', 'mu_quantiles', 'anchor'))
    order = np.argsort(core['ls_id'])
    j = index(core['ls_id'][order], external['ls_id'])
    if (j < 0).any() or not np.all((core['TYPE'][order[j]] == b'PSF') & (external['TYPE'] == b'PSF')):
        raise ValueError('External estimates are not registered to the same typed S sources')
    good = external['support'] & ~external['anchor']
    i = order[j[good]]
    pht = {k: v[i] for k, v in core.items()}
    pht['identity'] = np.where(pht['source_id'] > 0, pht['source_id'], -pht['ls_id'])
    freeze = MODEL / 'freeze.json'
    m = json.loads(freeze.read_text())
    model = joblib.load(verified_input(MODEL / f"{m['selected']}.joblib", freeze, m['adopted_model_sha256']))
    transform, _ = model_inputs()
    if np.intersect1d(model.training_identity, pht['identity']).size:
        raise ValueError('The held-out deep-field roster overlaps the common fit')
    predicted = predict_batches(model, pht, transform, workers)
    q = np.full((len(external['ls_id']), 5), np.nan)
    q[np.flatnonzero(good)[predicted['index']]] = predicted['mu']
    r = core['common_observed_r'][order[j]]
    rows = []
    for lo, hi in zip(R_CELLS[:-1], R_CELLS[1:]):
        chosen = good & (r >= lo) & (r < hi)
        rows.append(dict(field=field, lower=lo, upper=hi, hsc_support=int(chosen.sum()), **distance_summary(q[chosen], external['mu_quantiles'][chosen,2])))
    output = p / 'photdis_comparison.npz'
    atomic_npz(output, ls_id=external['ls_id'], TYPE=external['TYPE'], external_mu=external['mu_quantiles'], qrf_mu=q,
               external_comparison_supported=good, r=r)
    csv_rows(p / 'photdis_comparison.csv', rows)
    save_json(p / 'photdis_comparison.json', dict(frozen_common_qrf=sha(freeze), external_distance_source=sha(receipt),
              denominator=int(good.sum()), with_qrf=int(np.isfinite(q[:,2]).sum()), source_matched=sha(source),
              outputs={k.name: sha(k) for k in (output, p / 'photdis_comparison.csv')}))
    print(field, int(good.sum()), int(np.isfinite(q[:,2]).sum()), flush=True)


def colours(field):
    p = DEST / field
    obs = p / 'matched.npz'
    links = p / 'complete.json'
    t = columns(verified_input(obs, links, json.loads(links.read_text())['products'][obs.name]),
                ('ls_id', 'TYPE', 'bands', 'deep_flux_microjy', 'deep_error_microjy', 'deep_quality',
                 'hsc_star', 'hsc_compact', 'in_geometric_proxy', 'outside_bright_star_mask', 'common_observed_r'))
    if not np.all(t['TYPE'] == b'PSF'):
        raise ValueError('Deep colour diagnostics require a typed main-sample match')
    filters = [np.flatnonzero(t['bands'] == k)[0] for k in ('MegaCam-u', 'HSC-G', 'HSC-I', 'HSC-Y')]
    flux, error, usable = (t[k][:, filters] for k in ('deep_flux_microjy', 'deep_error_microjy', 'deep_quality'))
    clean = (t['in_geometric_proxy'] & t['outside_bright_star_mask'].astype(bool) & usable.all(axis=1)
             & (flux > 7 * error).all(axis=1))
    with np.errstate(invalid='ignore', divide='ignore'):
        u, g, i, y = (-2.5*np.log10(flux)).T
        gi, ug, iy = g-i, u-g, i-y
    star = t['hsc_star'].astype(bool)
    compact = t['hsc_compact'].astype(bool)
    match_receipt, cat_receipt = REFERENCES / 'spectra_matches.json', REFERENCES / 'spectra_sources.json'
    match_path, cat_path = REFERENCES / 'specdis_all_matches.npz', REFERENCES / 'specdis_source_index.npz'
    match = columns(verified_input(match_path, match_receipt, json.loads(match_receipt.read_text())['outputs'][match_path.name]),
                    ('ls_id', 'TYPE', 'row', 'accepted'))
    cat = columns(verified_input(cat_path, cat_receipt, json.loads(cat_receipt.read_text())['outputs'][cat_path.name]),
                  ('parameter_quality', 'spectral_stellar', 'feh', 'feh_err', 'logg', 'logg_err', 'binary_flag'))
    eligible = np.flatnonzero(match['accepted'])
    order = eligible[np.argsort(match['ls_id'][eligible])]
    join = index(match['ls_id'][order], t['ls_id'])
    found = join >= 0
    cat_rows = match['row'][order[join[found]]]
    if not np.all(match['TYPE'][order[join[found]]] == b'PSF'):
        raise ValueError('Deep colours joined to untyped spectroscopy')
    logg, feh = np.full(len(found), np.nan), np.full(len(found), np.nan)
    good = cat['parameter_quality'][cat_rows] & cat['spectral_stellar'][cat_rows] & (cat['binary_flag'][cat_rows] == 1)
    good &= (cat['feh_err'][cat_rows] <= .3) & (cat['logg_err'][cat_rows] <= .4)
    logg[np.flatnonzero(found)[good]] = cat['logg'][cat_rows[good]]
    feh[np.flatnonzero(found)[good]] = cat['feh'][cat_rows[good]]
    definitions = dict(deep_stellar=star, deep_compact_other=compact & ~star, deep_extended=~compact & ~star,
                       spectral_metal_poor_dwarf=(logg >= 4) & (feh < -1.5),
                       spectral_other_dwarf=(logg >= 4) & (feh >= -1.5), spectral_evolved=(logg < 3.5) & np.isfinite(feh))
    mag_edges = [-np.inf, 20, 21, 22, 23]
    colour_edges = [-np.inf, .45, .75, 1.05, 1.5, 2.5, np.inf]
    rows = []
    for name, selection in definitions.items():
        for lo, hi in zip(mag_edges[:-1], mag_edges[1:]):
            native = clean & selection & (t['common_observed_r'] >= lo) & (t['common_observed_r'] < hi)
            for a, b in zip(colour_edges[:-1], colour_edges[1:]):
                use = native & (gi >= a) & (gi < b)
                row = dict(field=field, cohort=name, r_lower=lo, r_upper=hi, gi_lower=a, gi_upper=b, n=int(use.sum()))
                if use.any():
                    for tag, values in (('ug', ug), ('iy', iy)):
                        data = values[use]
                        median = np.median(data)
                        row.update({tag+'_median': median, tag+'_nmad': 1.4826*np.median(abs(data-median))})
                rows.append(row)
    output = p / 'extra_band_colours.csv'
    csv_rows(output, rows)
    save_json(p / 'extra_band_colours.json', dict(field=field, matches=sha(links), spectra=sha(cat_receipt),
              typed_matches=int(len(t['ls_id'])), four_band_usable=int(clean.sum()),
              spectra_verified=int(good.sum()), spectra_four_band_usable=int((clean & np.isfinite(logg)).sum()),
              table_sha256=sha(output)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('field', choices=SURVEY_FIELDS)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--colours', action='store_true')
    args = parser.parse_args()
    require_compute()
    if args.colours:
        colours(args.field)
    else:
        run(args.field, args.workers)
