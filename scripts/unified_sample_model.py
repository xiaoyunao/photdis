#!/usr/bin/env python3
"""Compare exactly two weighted luminosity forests before freezing one model."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing as mp
import os
from pathlib import Path
import time

import joblib
import numpy as np

from photdis.baseline_v0 import HistogramQRF
from photdis.stage1 import hash_ids, require_compute
from photdis.unified_photometry import magnitudes, observed_r, to_common
from photdis.unified_qrf import forecast
from photdis.v3.metrics import distance_summary, histogram_reference_score
from unified_sample_calibration import DEST as CALIBRATION
from unified_sample_references import CONFIG, columns, verified_input
from unified_sample_training_pool import CHANNELS, CFG, DEST as TRAINING, LARGE, SMALL, selected_labels
from unified_sample_scan import OUT
from unified_sample_systems import DEST as SYSTEMS, pull_sample
from v2_0_common import atomic_npz, csv_rows, save_json, sha

DEST = OUT / 'model'
MODELS = (SMALL, LARGE)
PHOTO = ('ls_id', 'identity', 'TYPE', 'north', 'flux', 'flux_ivar', 'mw_transmission', 'common_observed_r',
         'common_mag0', 'class_label', 'feh', 'reference_role', 'sky_block')
R_BOUNDS = [-np.inf, 16., 18., 20., 21., 22., 23.]
DRAW_COUNT = CFG['forecast_draws']


def model_inputs():
    path = CALIBRATION / 'fit/transform.npz'
    recorded = json.loads((path.parent / 'complete.json').read_text())['outputs'][path.name]
    t = columns(verified_input(path, path.parent / 'complete.json', recorded),
                ('parameters', 'intrinsic_covariance', 'parameter_covariance'))
    return tuple(t[k] for k in ('parameters', 'intrinsic_covariance', 'parameter_covariance')), recorded


def fit_one(name, workers):
    receipt = TRAINING / 'complete.json'
    record = json.loads(receipt.read_text())
    path = TRAINING / f'{name}.npz'
    t = columns(verified_input(path, receipt, record['training'][name]['sha256']),
                ('TYPE', 'ls_id', 'identity', 'common_mag0', 'label_mu', 'class_label', 'reference_weight'))
    if not (t['TYPE'] == b'PSF').all() or len(np.unique(t['identity'])) != len(t['identity']):
        raise ValueError(f'Invalid training identities for {name}')
    model = HistogramQRF(2, seed=CFG['train_seed'])
    model.forest.n_jobs = workers
    start = time.monotonic()
    model.fit(t['common_mag0'], t['common_mag0'][:, 0] - t['label_mu'], t['class_label'], sample_weight=t['reference_weight'])
    model.forest.n_jobs = 1
    model.training_identity = t['identity']
    model.training_LSID = t['ls_id']
    dest = DEST / f'{name}.joblib'
    tmp = dest.with_suffix('.tmp.joblib')
    joblib.dump(model, tmp)
    tmp.replace(dest)
    record = dict(n=len(t['identity']), seconds=time.monotonic() - start, bytes=dest.stat().st_size,
                  training_sha256=sha(receipt), raw_roster_sha256=sha(path), model_sha256=sha(dest),
                  config=sha(CONFIG), entry=sha(Path(__file__)))
    save_json(dest.with_suffix('.json'), record)
    print(name, record, flush=True)


def development_set():
    config = TRAINING / 'scales.json'
    offsets = json.loads(config.read_text())['offset_mu']
    fields = tuple(f'{n}_{k}' for n in CHANNELS for k in ('mu', 'sigma_mu'))
    flags = ('gaia_geometry_quality', 'specdis_qualified', 'spdist_qualified')
    roster = TRAINING / 'registry.json'
    pieces = []
    for row in json.loads(roster.read_text()):
        path = Path(row['path'])
        d = columns(verified_input(path, roster, row['sha256']), (*PHOTO, *fields, *flags))
        src, reference, sigma = selected_labels(d, offsets)
        use = ((d['reference_role'] == 2) & (src >= 0))
        if np.any(use):
            pieces.append(dict({k: d[k][use] for k in PHOTO}, label_source=src[use], reference_mu=reference[use], reference_sigma=sigma[use]))
    pool = {key: np.concatenate([p[key] for p in pieces]) for key in pieces[0]}
    group_inputs = np.column_stack([pool['north'], pool['label_source'], pool['class_label'],
                                   np.digitize(pool['common_observed_r'], R_BOUNDS[1:-1])])
    _, group, count = np.unique(group_inputs, axis=0, return_inverse=True, return_counts=True)
    ranked = np.lexsort((hash_ids(pool['identity'].astype('u8') + np.uint64(CFG['train_seed'] + 17)), group))
    rank = np.arange(len(ranked)) - np.r_[0, np.cumsum(count)[:-1]][group[ranked]]
    requested = np.minimum(count, CFG['model_evaluation_maximum_per_stratum'])
    use = ranked[rank < requested[group[ranked]]]
    return dict({key: value[use] for key, value in pool.items()}, probability=requested[group[use]] / count[group[use]])


def calculate_batch(rows):
    model, p, t = _PROCESS
    z = forecast(model, p['flux'][rows], p['flux_ivar'][rows], p['mw_transmission'][rows], p['identity'][rows], p['north'][rows], *t, draws=DRAW_COUNT)
    return dict(index=rows[z['supported']], **{k: z[k] for k in ('mu', 'mass', 'mu_edges', 'ambiguous', 'rejected')})


def predict_batches(model, data, transform, workers):
    global _PROCESS
    _PROCESS = (model, data, transform)
    split = [np.arange(i, min(i + 384, len(data['ls_id']))) for i in range(0, len(data['ls_id']), 384)]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context('fork')) as pool:
            outcomes = list(pool.map(calculate_batch, split))
    else:
        outcomes = list(map(calculate_batch, split))
    _PROCESS = None
    if not outcomes:
        raise ValueError('The selected model comparison has no input rows')
    return {k: np.concatenate([v[k] for v in outcomes]) for k in outcomes[0]}


def method_scores(outputs, dev, common, name):
    j = outputs['index']
    supported = np.zeros(len(dev['ls_id']), bool)
    supported[j] = True
    logs = np.full(len(supported), np.nan)
    for row, k in enumerate(j):
        if common[k]:
            logs[k] = histogram_reference_score(outputs['mu_edges'][row], outputs['mass'][row], dev['reference_mu'][k], dev['reference_sigma'][k])
    rows = []
    selected = []
    for native in (False, True):
        for channel in range(len(CHANNELS)):
            for klass in (-1, 0, 1, 2):
                for lo, hi in zip(R_BOUNDS[:-1], R_BOUNDS[1:]):
                    target = ((dev['north'] == native) & (dev['label_source'] == channel) & (dev['class_label'] == klass)
                              & (dev['common_observed_r'] >= lo) & (dev['common_observed_r'] < hi))
                    use = target[j] & common[j]
                    stats = distance_summary(outputs['mu'][use], dev['reference_mu'][j[use]])
                    scores = logs[j[use]]
                    finite_score = np.isfinite(scores)
                    if target.any():
                        rows.append(dict(model=name, native='north' if native else 'south', anchor=CHANNELS[channel],
                                         logg_class=klass, r_min=lo, r_max=hi, requested=int(target.sum()),
                                         model_supported=int((target & supported).sum()), common_supported=int(use.sum()),
                                         mean_log_score=float(scores[finite_score].mean()) if finite_score.any() else None,
                                         finite_log_score=int(finite_score.sum()), **stats))
                    if stats['n'] >= 32:
                        selected.append(stats)
    return rows, selected


def objective(groups):
    # Equal weight per populated reference, hemisphere, class and magnitude cell.
    if not groups:
        raise ValueError('No independently supported model-selection groups')
    quality = np.array([abs(r['median_mu_residual']) + r['nmad_relative'] + r['severe_fraction']
                        + abs(r['coverage68'] - .68) + abs(r['coverage95'] - .95) for r in groups])
    return float(np.mean(quality))


def development_systems(transform, *, overlap_role=2, get_sequence=True):
    m5 = dict(ls_id=np.empty(0, 'i8'))
    if get_sequence:
        path = SYSTEMS / 'members.npz'
        row = columns(path, ('sequence_development', 'ls_id'))
        wanted = ('ls_id', 'identity', 'TYPE', 'mu', 'north', 'flux', 'flux_ivar', 'mw_transmission', 'phase')
        original = columns(path, wanted)
        m5 = {name: value[row['sequence_development']] for name, value in original.items()}
    overlap = CALIBRATION / 'fit/pairs.npz'
    keys = ('role', 'north_owner', 'north_ls_id', 'south_ls_id', 'north_source_id', 'south_source_id')
    side_keys = ('TYPE', 'flux', 'flux_ivar', 'mw_transmission')
    keys += tuple(f'{side}_{key}' for side in ('north', 'south') for key in side_keys)
    pool = columns(overlap, keys)
    tr = pool['north_mw_transmission']
    nr = observed_r(to_common(magnitudes(pool['north_flux'], tr), transform[0]), tr)
    tr = pool['south_mw_transmission']
    sr = observed_r(magnitudes(pool['south_flux'], tr), tr)
    ids = np.where(pool['north_owner'], pool['north_ls_id'], pool['south_ls_id'])
    groups = []
    for lo, hi in zip(R_BOUNDS[:-1], R_BOUNDS[1:]):
        selected = np.flatnonzero((pool['role'] == overlap_role) & (nr < 23) & (sr >= lo) & (sr < hi))
        order = np.argsort(hash_ids(ids[selected] + CFG['train_seed']))[:768]
        groups.append(selected[order])
    j = np.concatenate(groups)
    if len(j):
        on_s, _ = pull_sample(dict(ls_id=ids[j]))
        j = j[on_s['row']]
    pair = {}
    for side in ('north', 'south'):
        pair[side] = {key: pool[f'{side}_{key}'][j] for key in side_keys}
        pair[side].update(ls_id=ids[j], identity=ids[j], north=np.full(len(j), side=='north'), r=sr[j])
    return m5, pair


def system_scores(model, m5, pair, transform, workers):
    if len(m5['ls_id']):
        assert not np.intersect1d(model.training_identity, m5['identity']).size
        p = predict_batches(model, m5, transform, workers)
        sequence = []
        for phase in np.unique(m5['phase']):
            j = p['index']
            use = m5['phase'][j] == phase
            s = distance_summary(p['mu'][use], m5['mu'][j[use]])
            if s['n'] >= 10:
                sequence.append(dict(phase=str(phase), **s))
    else:
        sequence = []
    seam = []
    if len(pair['north']['ls_id']):
        z = {key: predict_batches(model, data, transform, workers) for key, data in pair.items()}
        j, north, south = np.intersect1d(z['north']['index'], z['south']['index'], return_indices=True)
        r = pair['north']['r'][j]
        delta = z['north']['mu'][north, 2] - z['south']['mu'][south, 2]
        for lo, hi in zip(R_BOUNDS[:-1], R_BOUNDS[1:]):
            selected = (r >= lo) & (r < hi)
            if selected.any():
                values = delta[selected]
                mid = np.median(values)
                seam.append(dict(r_lower=lo, r_upper=hi, n=len(values), median_mu_seam=mid,
                                 nmad=1.4826*np.median(abs(values-mid))))
    return dict(m5=sequence, seam=seam, m5_admitted=len(m5['ls_id']), seam_pairs=len(pair['north']['ls_id']))


def compare(workers):
    DEST.mkdir(parents=True, exist_ok=True)
    transform, transform_digest = model_inputs()
    dev = development_set()
    m5, pair = development_systems(transform)
    systems = {}
    if np.any(dev['reference_role'] != 2) or (dev['TYPE'] != b'PSF').any():
        raise ValueError('Nondevelopment identity in model comparison')
    record = {}
    products = {}
    outputs = {}
    times = {}
    common = np.ones(len(dev['ls_id']), bool)
    freeze = DEST / 'freeze.json'
    if freeze.exists():
        raise FileExistsError(f'The common scientific model is already frozen: {freeze}')
    atomic_npz(DEST / 'model_selection_roster.npz', **dev)
    for name in MODELS:
        path = DEST / f'{name}.joblib'
        record[name] = json.loads(path.with_suffix('.json').read_text())
        model = joblib.load(verified_input(path, path.with_suffix('.json'), record[name]['model_sha256']))
        if np.intersect1d(dev['identity'], model.training_identity).size:
            raise ValueError('A training source is present at model selection')
        start = time.monotonic()
        o = predict_batches(model, dev, transform, workers)
        times[name] = time.monotonic() - start
        systems[name] = system_scores(model, m5, pair, transform, workers)
        supported = np.zeros(len(common), bool)
        supported[o['index']] = True
        common &= supported
        products[name] = o
        output = DEST / f'{name}_development.npz'
        atomic_npz(output, **o, ls_id=dev['ls_id'][o['index']], TYPE=dev['TYPE'][o['index']])
        outputs[name] = sha(output)
    scores = {}
    result = []
    for name in MODELS:
        rows, groups = method_scores(products[name], dev, common, name)
        result.extend(rows)
        baseline = objective(groups)
        evidence = systems[name]
        sequence = [abs(x['median_mu_residual']) for x in evidence['m5']]
        seam = [abs(x['median_mu_seam']) for x in evidence['seam'] if x['n'] >= 16]
        scores[name] = float(np.mean([baseline, *([np.mean(sequence)] if sequence else []), *([np.mean(seam)] if seam else [])]))
    metric_path = DEST / 'development_model_metrics.csv'
    csv_rows(metric_path, result)
    # Use the extra training cost when the full independent multimetric mean improves materially.
    selected = LARGE if scores[LARGE] < scores[SMALL] * .98 else SMALL
    for name in MODELS:
        records = record[name]
        records.update(development_seconds=times[name], development_pdf_sha256=outputs[name])
    save_json(freeze, dict(selected=selected, candidates=record, objectives=scores, development_roster_sha256=sha(DEST / 'model_selection_roster.npz'),
              development_systems=systems, compared=len(dev['ls_id']), common_support=int(common.sum()), on_common_support_metrics=sha(metric_path),
              transform_sha256=transform_digest, adopted_model_sha256=record[selected]['model_sha256'],
              draws=DRAW_COUNT, final_reference_outcomes_opened=False))
    print(scores, selected, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=(*MODELS, 'compare'))
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    require_compute()
    DEST.mkdir(parents=True, exist_ok=True)
    if args.stage == 'compare':
        compare(args.workers)
    else:
        fit_one(args.stage, args.workers)
