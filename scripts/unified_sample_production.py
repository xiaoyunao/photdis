#!/usr/bin/env python3
"""Perform one resumable, immutable catalogue forecast with the selected common model."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing as mp
import os
from pathlib import Path
import time

import joblib
import numpy as np

from photdis.stage1 import require_compute
from photdis.unified_qrf import forecast
from unified_sample_catalogue import DEST as SAMPLE, R_CELLS
from unified_sample_model import DEST as MODEL, model_inputs
from unified_sample_references import columns, verified_input
from unified_sample_scan import OUT
from unified_sample_training_pool import DEST as TRAINING, index
from v2_0_common import atomic_npz, save_json, sha

DEST = OUT / 'production'
DISTANCE_EDGES = np.array([0., .5, 1., 2., 5., 10., 20., 50., np.inf])
MU_CUTS = np.r_[-np.inf, 10 + 5 * np.log10(DISTANCE_EDGES[1:])]
STATES = ('no_model_support', 'bounded_pdf', 'multimodal_pdf')
KEYS = ('ls_id', 'TYPE', 'source_id', 'flux', 'flux_ivar', 'mw_transmission', 'north', 'sky_role', 'sky_block',
        'RA', 'DEC', 'l', 'b', 'EBV', 'common_observed_r', 'common_mag0')
BLOCK_ROWS = 512
LARGE_PARTITION = 300_000
FORECAST_INPUTS = ('flux', 'flux_ivar', 'mw_transmission', 'identity', 'north')


def histogram_cdf(edges, mass, cut):
    boundary = np.broadcast_to(cut, len(mass))[:, None]
    f = np.clip((boundary - edges[:, :-1]) / np.diff(edges, axis=1), 0, 1)
    return np.sum(mass * f, axis=1)


def layers(edges, mass):
    return np.diff([histogram_cdf(edges, mass, cut) for cut in MU_CUTS], axis=0).T


def load_freeze():
    path = MODEL / 'freeze.json'
    receipt = json.loads(path.read_text())
    sample = SAMPLE / 'complete.json'
    training = TRAINING / 'complete.json'
    files = (path, sample, training)
    model_path = MODEL / f"{receipt['selected']}.joblib"
    model = joblib.load(verified_input(model_path, path, receipt['adopted_model_sha256']))
    transform, calibration = model_inputs()
    if calibration != receipt['transform_sha256']:
        raise ValueError('Production and model-selection transforms differ')
    binding = dict(model_freeze=sha(path), model=receipt['adopted_model_sha256'], sample=sha(sample),
                   training=sha(training), code=sha(Path(__file__)), draws=receipt['draws'])
    return model, transform, binding


def forecast_blocks(starts):
    model, transform, draws, p = _PHOTO_FORECAST
    return [(i, forecast(model, *(p[k][i:i + BLOCK_ROWS] for k in FORECAST_INPUTS),
                         *transform, draws=draws)) for i in starts]


def partition_forecasts(p, model, transform, draws, workers):
    # Use the same ordered numerical batches as serial execution.
    global _PHOTO_FORECAST
    _PHOTO_FORECAST = (model, transform, draws, p)
    starts = range(0, len(p['ls_id']), BLOCK_ROWS)
    if workers == 1:
        for start in starts:
            yield from forecast_blocks((start,))
    else:
        groups = [starts[i:i + 8] for i in range(0, len(starts), 8)]
        if len(groups) == 1:
            groups = [(i,) for i in starts]
        with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context('fork')) as pool:
            for block in pool.map(forecast_blocks, groups):
                yield from block
    _PHOTO_FORECAST = None


def predict_part(summary):
    start = time.monotonic()
    model, transform, binding, mode, large_workers = _CONTEXT
    source = Path(summary['path'])
    dest = DEST / mode / source.parent.name
    marker, output = dest / 'complete.json', dest / 'states.npz'
    archive = dest / 'histograms.npz'
    receipt = dict(binding, source=summary['sha256'])
    if marker.exists():
        old = json.loads(marker.read_text())
        if old['binding'] != receipt or any(sha(dest / k) != v for k, v in old['outputs'].items()):
            raise ValueError(f'Production shard already has a different configuration: {marker}')
        return old
    p = columns(verified_input(source, source.parent / 'complete.json', summary['sha256']), KEYS)
    if np.any(p['TYPE'] != b'PSF'):
        raise ValueError(f'Non-PSF in production source: {source}')
    n = len(p['ls_id'])
    if mode != 'production':
        # Fixed identity-only sample for resource and numerical acceptance.
        from photdis.stage1 import hash_ids
        order = np.argsort(hash_ids(p['ls_id']))[:512 if mode == 'representative' else 2048]
        p = {k: v[order] for k, v in p.items()}
        n = len(order)
    p['identity'] = np.where(p['source_id'] > 0, p['source_id'], -p['ls_id'])
    p['reference_role'] = p['sky_role'].copy()
    reference = TRAINING / 'registry' / f'{source.parent.name}.npz'
    if reference.exists():
        raw = columns(reference, ('ls_id', 'reference_role'))
        order = np.argsort(raw['ls_id'])
        idx = index(raw['ls_id'][order], p['ls_id'])
        found = idx >= 0
        p['reference_role'][found] = raw['reference_role'][order[idx[found]]]
    state = np.zeros(n, dtype='u1')
    mu = np.full((n, 5), np.nan, 'f4')
    faint_bad_draws = np.zeros(n, 'u2')
    hard_layer = np.zeros(n, 'i1') - 1
    layer_probs = np.full((n, len(DISTANCE_EDGES) - 1), np.nan, 'f4')
    records = []
    parallel = large_workers if n >= LARGE_PARTITION or mode == 'representative_parallel' else 1
    for i, t in partition_forecasts(p, model, transform, binding['draws'], parallel):
        take = np.flatnonzero(t['supported']) + i
        if not len(take):
            continue
        n_prob = layers(t['mu_edges'], t['mass'])
        np.testing.assert_allclose(n_prob.sum(axis=1), 1, atol=2e-6, rtol=0)
        mu[take] = t['mu']
        state[take] = np.where(t['ambiguous'], 2, 1)
        layer_probs[take] = n_prob
        hard_layer[take] = np.searchsorted(DISTANCE_EDGES, t['distance'][:, 2], side='right') - 1
        faint_bad_draws[take] = t['rejected']
        records.append(dict(row=take, ls_id=p['ls_id'][take], TYPE=p['TYPE'][take], mass=t['mass'],
                            mu_left=t['mu_edges'][:, 0].astype('f4')))
    good = state > 0
    total_mass = np.nansum(layer_probs, axis=0, dtype='f8')
    if not np.isclose(total_mass.sum(), int(good.sum()), atol=0.002, rtol=6e-8):
        raise ValueError(f'Distance layers failed conservation: {source}')
    dest.mkdir(parents=True, exist_ok=True)
    atomic_npz(output, ls_id=p['ls_id'], TYPE=p['TYPE'], source_id=p['source_id'], state=state, mu_quantiles=mu,
               hard_layer=hard_layer, layer_probs=layer_probs, rejected_flux_draws=faint_bad_draws, reference_role=p['reference_role'])
    full = {k: np.concatenate([x[k] for x in records]) for k in records[0]} if records else {}
    if full:
        np.testing.assert_array_equal(full['row'], np.flatnonzero(good))
        np.testing.assert_allclose(full['mass'].sum(axis=1, dtype='f8'), 1., atol=1e-7, rtol=0)
    atomic_npz(archive, **full, bin_width=np.array(model.bin_width), n_bins=np.array(len(model.centers)))
    r_bin = np.histogram(p['common_observed_r'], bins=R_CELLS)[0]
    hard = np.bincount(hard_layer[good], minlength=len(DISTANCE_EDGES) - 1)
    result = dict(binding=receipt, sources=n, missing=int((~good).sum()), states=np.bincount(state, minlength=len(STATES)),
                  hard_layers=hard, probability_layers=total_mass, observed_r=r_bin,
                  job_id=os.environ.get('SLURM_JOB_ID'), seconds=time.monotonic() - start,
                  outputs={x.name: sha(x) for x in (output, archive)})
    save_json(marker, result)
    print(source.parent.name, n, int(good.sum()), result['seconds'], flush=True)
    return result


def run(stage, index, count, workers):
    model, transform, binding = load_freeze()
    input_roster = SAMPLE / 'partitions.json'
    receipt = json.loads((SAMPLE / 'complete.json').read_text())
    verified_input(input_roster, SAMPLE / 'complete.json', receipt['partitions_sha256'])
    roster = [x for x in json.loads(input_roster.read_text()) if x['counts']['sample'] > 0]
    roster.sort(key=lambda a: -a['counts']['sample'])
    if stage != 'production':
        # Take an exposure in each native system from each observed-count quartile.
        group = [r for side in ('north', 'south') for r in np.array_split(
            [x for x in roster if Path(x['path']).parent.name.startswith(side)], 4)]
        chosen = [q[0] for q in group if len(q)]
    else:
        check = DEST / 'representative_parallel' / 'complete_000.json'
        if not check.exists() or json.loads(check.read_text())['binding'] != binding:
            raise ValueError('The selected implementation has not passed its production-path replay')
        # Assign the native files in size order to the least populated batch.
        import heapq
        loads = [(0, i) for i in range(count)]
        heapq.heapify(loads)
        groups = [[] for _ in range(count)]
        for row in roster:
            load, group = heapq.heappop(loads)
            groups[group].append(row)
            heapq.heappush(loads, (load + row['counts']['sample'], group))
        chosen = groups[index]
    outer = min(workers, len(chosen))
    if not outer:
        raise ValueError('This production assignment has no native partitions')
    large = sum(r['counts']['sample'] >= LARGE_PARTITION for r in chosen)
    cpus = int(os.environ.get('SLURM_CPUS_PER_TASK', workers))
    large_workers = 4 if stage == 'representative_parallel' else max(1, min(8, (cpus - outer) // max(1, large)))
    if stage == 'production' and large and large_workers < 2:
        raise ValueError('Leave CPU capacity for the largest catalogue partitions')
    global _CONTEXT
    _CONTEXT = (model, transform, binding, stage, large_workers)
    with ProcessPoolExecutor(max_workers=outer, mp_context=mp.get_context('fork')) as pool:
        logs = list(pool.map(predict_part, chosen))
    if stage == 'production' and sum(x['sources'] for x in logs) != sum(x['counts']['sample'] for x in chosen):
        raise ValueError('Production lost sample rows')
    path = DEST / stage / f'complete_{index:03d}.json'
    totals = dict(sources=sum(x['sources'] for x in logs), with_pdf=sum(x['sources'] - x['missing'] for x in logs),
                  sum_partition_seconds=sum(x['seconds'] for x in logs), shards=count, part=index,
                  roster_verified=True, outer_workers=outer, large_partition_workers=large_workers)
    if stage == 'representative_parallel':
        control = DEST / 'representative'
        old = json.loads((control / 'complete_000.json').read_text())
        match_keys = ('model_freeze', 'model', 'sample', 'training', 'draws')
        if any(old['binding'][k] != binding[k] for k in match_keys) or old['partitions'] != [Path(r['path']).parent.name for r in chosen]:
            raise ValueError('The parallel replay and serial control are drawn from different data')
        for name in old['partitions']:
            for filename in ('states.npz', 'histograms.npz'):
                with np.load(control / name / filename, allow_pickle=False) as solo, np.load(DEST / stage / name / filename, allow_pickle=False) as multiple:
                    if solo.files != multiple.files:
                        raise ValueError('Parallel replay has different catalogue or histogram columns')
                    for key in solo.files:
                        observed = multiple[key] if multiple[key].ndim == 0 else multiple[key][:len(solo[key])]
                        np.testing.assert_array_equal(observed, solo[key])
        totals['serial_control_exact_rows'] = old['totals']['sources']
    save_json(path, dict(binding=binding, totals=totals, partitions=[Path(r['path']).parent.name for r in chosen],
                         performance='only representative rows in representative stage'))
    print(totals, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage', choices=('representative', 'representative_parallel', 'production'))
    p.add_argument('--index', type=int, default=0)
    p.add_argument('--count', type=int, default=1)
    p.add_argument('--workers', type=int, default=1)
    a = p.parse_args()
    require_compute()
    if not 0 <= a.index < a.count:
        p.error('Shard index must be in [0, count)')
    run(a.stage, a.index, a.count, a.workers)
