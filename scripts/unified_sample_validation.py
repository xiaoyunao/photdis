#!/usr/bin/env python3
"""Evaluate final held-out reference cohorts and preserve PDF calibration evidence."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing as mp
from pathlib import Path

import joblib
import numpy as np
from scipy.spatial import cKDTree
from scipy.special import ndtr

from photdis.stage1 import hash_ids, require_compute
from photdis.unified_photometry import magnitude_error, magnitudes
from photdis.v3.metrics import distance_summary, histogram_parallax, histogram_reference_score
from photdis.v3_3 import frozen_qrf
from unified_sample_model import DEST as MODEL, PHOTO, R_BOUNDS, development_systems, model_inputs, predict_batches, system_scores
from unified_sample_production import DISTANCE_EDGES, histogram_cdf, layers
from unified_sample_references import C, columns, verified_input
from unified_sample_scan import DATA_ROOT, OUT
from unified_sample_training_pool import CHANNELS, DEST as TRAINING, index
from v2_0_common import atomic_npz, csv_rows, save_json, sha

DEST = OUT / 'validation'
ROWS = (*PHOTO, 'RA', 'DEC', 'b', 'EBV', 'feh_error', 'history_training_or_calibration', 'gaia_signed_quality',
        'gaia_parallax_corrected', 'gaia_parallax_error', 'gaia_geometry_quality', 'specdis_qualified', 'spdist_qualified',
        *(f'{name}_{key}' for name in CHANNELS for key in ('mu', 'sigma_mu')))
N_PER_CELL = 512


class SimpleColourGrid:
    """Weighted .10 mag histograms in the same two common colour coordinates."""

    def __init__(self, qrf, table):
        y = table['common_mag0'][:, 0] - table['label_mu']
        x = self.feature_matrix(table['common_mag0'])
        cell, group, n = np.unique(np.floor(x / .1).astype('i4'), axis=0, return_inverse=True, return_counts=True)
        choose = n >= 20
        self.edges, self.centers = qrf.edges, qrf.centers
        bins = np.searchsorted(self.edges, y, side='right') - 1
        h = np.bincount(group * len(self.centers) + bins, weights=table['reference_weight'],
                        minlength=len(cell)*len(self.centers)).reshape(len(cell), -1)[choose]
        self.histograms = h / h.sum(axis=1, keepdims=True)
        self.tree = cKDTree((cell[choose] + .5) * .1)
        # Use the same empirical support boundary for comparisons of model form.
        self.mean, self.scale, self.nn = qrf.mean, qrf.scale, qrf.nn
        self.lo, self.hi, self.radius = qrf.lo, qrf.hi, qrf.radius

    def feature_matrix(self, mags):
        return mags[:, :2] - mags[:, 1:3]

    def distribution(self, x):
        distance, rows = self.tree.query(x, k=np.arange(1, min(4, len(self.histograms)) + 1))
        weight = 1 / np.maximum(distance, .025)**2
        weight /= weight.sum(axis=1, keepdims=True)
        return np.sum(self.histograms[rows] * weight[:, :, None], axis=1), None


def roster():
    record = TRAINING / 'registry.json'
    pieces = []
    for row in json.loads(record.read_text()):
        part = Path(row['path'])
        t = columns(verified_input(part, record, row['sha256']), ROWS)
        use = ((t['reference_role'] == 3) & ~t['history_training_or_calibration']
               & (t['gaia_signed_quality'] | t['specdis_qualified'] | t['spdist_qualified']))
        if np.any(use):
            pieces.append({k: a[use] for k, a in t.items()})
    pool = {k: np.concatenate([p[k] for p in pieces]) for k in ROWS}
    if len(pool['ls_id']) != len(np.unique(pool['identity'])) or not (pool['TYPE'] == b'PSF').all():
        raise ValueError('The final reference roster must contain independent typed identities')
    group_cols = ('north', 'gaia_geometry_quality', 'specdis_qualified', 'spdist_qualified', 'class_label')
    r = np.digitize(pool['common_observed_r'], R_BOUNDS[1:-1])
    e = np.digitize(pool['EBV'], [.03, .06])
    _, group, n = np.unique(np.column_stack([*(pool[k] for k in group_cols), r, e]), axis=0, return_inverse=True, return_counts=True)
    preferred = np.minimum(N_PER_CELL, n)
    key = hash_ids(pool['identity'].astype('u8') + np.uint64(2026112707))
    order = np.lexsort((pool['ls_id'], key, group))
    rank = np.arange(len(order)) - np.r_[0, np.cumsum(n)[:-1]][group[order]]
    take = order[rank < preferred[group[order]]]
    p = {key: a[take] for key, a in pool.items()}
    p['probability'] = preferred[group[take]] / n[group[take]]
    p['reference_stratum'] = group[take]
    return p, n


def legacy_models():
    south = DATA_ROOT.parent / 'manifests/v3_3/model_freeze.json'
    rec = json.loads(south.read_text())['models']['qrf']
    s_path = DATA_ROOT.parent / rec['path']
    north = DATA_ROOT / 'v3_9/expansion/north/native_model/complete.json'
    if not north.exists():
        north = DATA_ROOT / 'v3_9/north/native_model/complete.json'
    rec_n = json.loads(north.read_text())['outputs']
    aliases = {'south': (s_path, rec['sha256'], south),
               'north': (north.parent / 'model.joblib', rec_n['model.joblib'], north)}
    result = {}
    for name, (path, h, source) in aliases.items():
        old = joblib.load(verified_input(path, source, h))
        result[name] = (old['qrf'] if isinstance(old, dict) else old, old.get('mu_offset', 0.) if isinstance(old, dict) else 0.)
    return result, {name: vals[1] for name, vals in aliases.items()}


def historical_part(rows):
    p, old_models = _HISTORICAL
    u = []
    for native, label in enumerate(('south', 'north')):
        j = rows[p['north'][rows] == bool(native)]
        if not len(j):
            continue
        model, offset = old_models[label]
        m = magnitudes(p['flux'][j], p['mw_transmission'][j])
        e = magnitude_error(p['flux'][j], p['flux_ivar'][j])
        q = frozen_qrf(model, m, e, p['identity'][j])
        supported = q['supported']
        u.append((j[supported], q['mu'][supported] + offset))
    return np.concatenate([i for i, q in u]), np.concatenate([q for i, q in u])


def old_summary(p, workers):
    global _HISTORICAL
    models, bound = legacy_models()
    _HISTORICAL = (p, models)
    batches = [np.arange(start, min(start + 384, len(p['ls_id']))) for start in range(0, len(p['ls_id']), 384)]
    with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context('fork')) as pool:
        result = list(pool.map(historical_part, batches))
    _HISTORICAL = None
    q = np.full((len(p['ls_id']), 5), np.nan)
    for rows, value in result:
        q[rows] = value
    return q, bound


def channel_scores(p, pred, name):
    rows = pred['index']
    mass, edges = pred['mass'], pred['mu_edges']
    u = 'gaia_geometry_quality' if name == 'gaia' else f'{name}_qualified'
    center = p[name + '_mu'][rows]
    sigma = p[name + '_sigma_mu'][rows]
    have = p[u][rows] & np.isfinite(center) & (sigma > 0)
    arrays = {key: np.full(len(rows), np.nan) for key in ('log_score', 'reference_pit', 'reference_error_interval68')}
    j = np.flatnonzero(have)
    for idx in j:
        score = histogram_reference_score(edges[idx], mass[idx], center[idx], sigma[idx])
        arrays['log_score'][idx] = score
    arrays['reference_pit'][j] = histogram_cdf(edges[j], mass[j], center[j])
    arrays['reference_error_interval68'][j] = (ndtr((pred['mu'][j, 3] - center[j])/sigma[j])
                                            - ndtr((pred['mu'][j, 1] - center[j])/sigma[j]))
    if name == 'gaia':
        loc = p['gaia_signed_quality'][rows]
        arrays.update(parallax_pit=np.full(len(rows), np.nan), parallax_log_score=np.full(len(rows), np.nan))
        for i in np.flatnonzero(loc):
            p0, ep = (p[k][rows[i]] for k in ('gaia_parallax_corrected', 'gaia_parallax_error'))
            result = histogram_parallax(edges[i], mass[i], p0, np.hypot(ep, C['gaia']['geometry_systematic_mas']))
            arrays['parallax_log_score'][i], arrays['parallax_pit'][i] = result['log_score'], result['pit']
    return arrays


def performance(t, predictions, diagnostics):
    common = np.logical_and.reduce([np.isfinite(q).all(axis=1) for q in predictions.values()])
    result = []
    for name in CHANNELS:
        qual = 'gaia_geometry_quality' if name == 'gaia' else f'{name}_qualified'
        for native in (False, True):
            strata = [('r', t['common_observed_r'], R_BOUNDS), ('E(B-V)', t['EBV'], [0, .03, .06, .1]),
                      ('abs_b', abs(t['b']), [0, 15, 30, 60, 90]),
                      ('g-r', t['common_mag0'][:, 0] - t['common_mag0'][:, 1], [-np.inf, 0, .5, 1, 1.5, 2, np.inf]),
                      ('logg_class', t['class_label'], [-1.5, -.5, .5, 1.5, 2.5]),
                      ('FeH', t['feh'], [-np.inf, -2, -1.2, -.5, 0, np.inf])]
            for variable, arr, boundary in strata:
                for low, high in zip(boundary[:-1], boundary[1:]):
                    cell = (t['north'] == native) & (arr >= low) & (arr < high)
                    reference = cell & t[qual]
                    for arm, q in predictions.items():
                        select = reference & np.isfinite(q).all(axis=1)
                        for cohort, okay in (('own_support', select), ('three_method_common', select & common)):
                            point = distance_summary(q[okay], t[f'{name}_mu'][okay])
                            result.append(dict(reference=name, north=bool(native), coordinate=variable, low=low, high=high,
                                               method=arm, cohort=cohort, reference_input_rows=int(reference.sum()),
                                               estimated_reference_stratum_total=float(np.sum(1/t['probability'][reference])),
                                               **point))
    return result


def foreground_dust_response(model, parent, transform, workers, nominal):
    """Fixed same-source all-band half-column sensitivity on nearby Gaia anchors."""
    near = parent['gaia_geometry_quality'] & (parent['gaia_mu'] < 10) & np.isfinite(nominal).all(axis=1)
    i = np.flatnonzero(near)
    selected = []
    for side in (False, True):
        for lo, hi in ((0., .03), (.03, .06), (.06, .1)):
            j = i[(parent['north'][i] == side) & (parent['EBV'][i] >= lo) & (parent['EBV'][i] < hi)]
            rank = np.argsort(hash_ids(parent['ls_id'][j] + 2471))[:1024]
            selected.append(j[rank])
    j = np.concatenate(selected)
    if not len(j):
        return []
    control = {k: parent[k][j] for k in ('ls_id', 'identity', 'TYPE', 'north', 'flux', 'flux_ivar', 'mw_transmission')}
    control['mw_transmission'] = np.sqrt(control['mw_transmission'])
    out = predict_batches(model, control, transform, workers)
    source = j[out['index']]
    offset = out['mu'][:, 2] - nominal[source, 2]
    rows = []
    for north in (False, True):
        for lo, hi in ((0., .03), (.03, .06), (.06, .1)):
            good = (parent['north'][source] == north) & (parent['EBV'][source] >= lo) & (parent['EBV'][source] < hi)
            ids = source[good]
            if len(ids):
                rows.append(dict(north=north, ebv_lower=lo, ebv_upper=hi, paired=len(ids),
                   nominal_median=np.median(nominal[ids, 2] - parent['gaia_mu'][ids]),
                   half_column_median=np.median(out['mu'][good, 2] - parent['gaia_mu'][ids]),
                   median_same_source_shift=np.median(offset[good])))
    return rows


def write_pdf_calibration(t, pred, diagnostics):
    j = pred['index']
    rows = []
    for source, values in diagnostics.items():
        for key, v in values.items():
            for lo, hi in zip(R_BOUNDS[:-1], R_BOUNDS[1:]):
                use = (t['common_observed_r'][j] >= lo) & (t['common_observed_r'][j] < hi) & np.isfinite(v)
                sample = v[use]
                if len(sample):
                    rows.append(dict(reference=source, metric=key, r_min=lo, r_max=hi, n=len(sample),
                                     mean=float(sample.mean()), q16=float(np.quantile(sample,.16)),
                                     median=float(np.median(sample)), q84=float(np.quantile(sample,.84)),
                                     outside_central_95=float(np.mean((sample < .025) | (sample > .975))) if key.endswith('pit') else ''))
    csv_rows(DEST / 'pdf_calibration.csv', rows)

def binary_check():
    from unified_sample_training_pool import spec_payload

    receipt = DEST / 'complete.json'
    state = json.loads(receipt.read_text())
    reference_path = DEST / 'final_roster.npz'
    result_path = DEST / 'same_star_distances.npz'
    t = columns(verified_input(reference_path, receipt, state['roster']),
                ('ls_id', 'TYPE', 'north', 'gaia_geometry_quality', 'gaia_mu', 'common_observed_r'))
    pred = columns(verified_input(result_path, receipt, state['outputs'][result_path.name]), ('ls_id', 'TYPE', 'qrf'))
    np.testing.assert_array_equal(t['ls_id'], pred['ls_id'])
    if not np.all((t['TYPE'] == b'PSF') & (pred['TYPE'] == b'PSF')):
        raise ValueError('Binary flag check requires verified native PSFs')
    spectra, source, positions, keys = spec_payload()
    spec = spectra['specdis']
    i = index(spec['ls_id'], t['ls_id'])
    found = i >= 0
    known = np.unique(spec['binary_flag'][i[found]])
    cases = {'No matched SpecDis': ~found}
    cases.update({str(flag): found & (spec['binary_flag'][i] == flag) for flag in known})
    rows = []
    for north in (False, True):
        for lo, hi in zip(R_BOUNDS[:-1], R_BOUNDS[1:]):
            selection = (t['north']==north) & t['gaia_geometry_quality'] & (t['common_observed_r']>=lo) & (t['common_observed_r']<hi)
            for flag, group in cases.items():
                use = selection & group
                q = distance_summary(pred['qrf'][use], t['gaia_mu'][use])
                rows.append(dict(native='north' if north else 'south', r_lower=lo, r_upper=hi, binary_flag=flag,
                                 gaia_geometry=int(use.sum()), **q))
    path = DEST / 'specdis_binary_flag_gaia.csv'
    csv_rows(path, rows)
    save_json(DEST / 'specdis_binary_flag_gaia.json', dict(frozen_validation=sha(receipt), spectra_source=source,
              positions=positions, alternate_keys=keys, table_sha256=sha(path),
              interpretation='Gaia-geometry response conditional on published SpecDis flag and its observability'))


def run(workers):
    freeze = MODEL / 'freeze.json'
    receipt = json.loads(freeze.read_text())
    source = MODEL / f"{receipt['selected']}.joblib"
    model = joblib.load(verified_input(source, freeze, receipt['adopted_model_sha256']))
    transform, _ = model_inputs()
    parent, n = roster()
    if np.intersect1d(parent['identity'], model.training_identity).size:
        raise ValueError('Selected model overlaps the independent reference roster')
    train = TRAINING / f"{receipt['selected']}.npz"
    p = columns(train, ('common_mag0', 'label_mu', 'reference_weight'))
    simple = SimpleColourGrid(model, p)
    DEST.mkdir(parents=True, exist_ok=True)
    frozen_roster = DEST / 'final_roster.npz'
    atomic_npz(frozen_roster, **parent, stratum_population=n)
    pred = predict_batches(model, parent, transform, workers)
    m5, same_physical = development_systems(transform, overlap_role=3, get_sequence=False)
    seam = system_scores(model, m5, same_physical, transform, workers)
    csv_rows(DEST / 'independent_distance_seam.csv', seam['seam'])
    qrf = np.full((len(parent['ls_id']), 5), np.nan)
    qrf[pred['index']] = pred['mu']
    grid = predict_batches(simple, parent, transform, workers)
    simple_q = np.full_like(qrf, np.nan)
    simple_q[grid['index']] = grid['mu']
    historical, baseline = old_summary(parent, workers)
    scores = {name: channel_scores(parent, pred, name) for name in CHANNELS}
    results = dict(qrf=qrf, simple=simple_q, historical=historical)
    metric_dust = foreground_dust_response(model, parent, transform, workers, qrf)
    csv_rows(DEST / 'foreground_full_column_response.csv', metric_dust)
    metrics = performance(parent, results, scores)
    write_pdf_calibration(parent, pred, scores)
    csv_rows(DEST / 'matched_distance_statistics.csv', metrics)
    atomic_npz(DEST / 'same_star_distances.npz', **results, ls_id=parent['ls_id'], TYPE=parent['TYPE'], supported_rows=pred['index'],
               qrf_mass=pred['mass'], qrf_mu_edges=pred['mu_edges'], qrf_pdf_shells=layers(pred['mu_edges'], pred['mass']),
               **{f'{name}_{key}': value for name, score in scores.items() for key, value in score.items()})
    save_json(DEST / 'complete.json', dict(frozen_model=sha(freeze), historical_models=baseline, roster=sha(frozen_roster),
              paired_distance_seam_sources=seam['seam_pairs'], sources=len(parent['ls_id']), supported_new=len(pred['index']), supported_simple=len(grid['index']),
              supported_historical=int(np.isfinite(historical).all(axis=1).sum()), inner_reference_cells=len(n),
              outputs={x.name: sha(x) for x in DEST.iterdir() if x.suffix in ('.npz', '.csv')}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--binary-check', action='store_true')
    args = parser.parse_args()
    require_compute()
    if args.binary_check:
        binary_check()
    else:
        run(args.workers)
