#!/usr/bin/env python3
"""Audit complete source/status/PDF linkage and aggregate portable sky arrays."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import healpy as hp
import numpy as np

from photdis.stage1 import hash_ids, require_compute
from unified_sample_catalogue import DEST as SAMPLE, R_CELLS
from unified_sample_model import DEST as MODEL
from unified_sample_production import DEST as MODEL_OUTPUT, DISTANCE_EDGES, STATES, layers
from unified_sample_references import columns, verified_input
from unified_sample_scan import OUT
from v2_0_common import atomic_npz, csv_rows, save_json, sha

DEST = OUT / 'delivery'
NSIDE = 64
NP = hp.nside2npix(NSIDE)


def audit(part):
    source = Path(part['path'])
    d = MODEL_OUTPUT / 'production' / source.parent.name
    p = d / 'complete.json'
    result = json.loads(p.read_text())
    if result['binding']['source'] != part['sha256'] or result['sources'] != part['counts']['sample']:
        raise ValueError(f'Production owner/input mismatch: {source}')
    parent = columns(verified_input(source, source.parent / 'complete.json', part['sha256']),
                     ('ls_id', 'TYPE', 'RA', 'DEC', 'north', 'common_observed_r'))
    states = d / 'states.npz'
    family = d / 'histograms.npz'
    verified_input(states, p, result['outputs'][states.name])
    verified_input(family, p, result['outputs'][family.name])
    a = columns(states, ('ls_id', 'TYPE', 'state', 'mu_quantiles', 'layer_probs', 'hard_layer'))
    np.testing.assert_array_equal(a['ls_id'], parent['ls_id'])
    if not np.all((a['TYPE'] == b'PSF') & (parent['TYPE'] == b'PSF')):
        raise ValueError(f'Untyped production source: {p}')
    available = a['state'] > 0
    if (a['state'] >= len(STATES)).any() or not np.array_equal(np.isfinite(a['mu_quantiles']).all(axis=1), available):
        raise ValueError(f'Invalid distance-state records: {p}')
    if np.any(np.diff(a['mu_quantiles'][available], axis=1) < 0) or np.any(np.isfinite(a['layer_probs'][~available])):
        raise ValueError(f'Invalid unsupported state or nonmonotonic quantiles: {p}')
    with np.load(family, allow_pickle=False) as h:
        if available.any():
            ix = np.flatnonzero(available)
            np.testing.assert_array_equal(h['row'], ix)
            np.testing.assert_array_equal(h['ls_id'], a['ls_id'][ix])
            assert np.all(h['TYPE'] == b'PSF')
            mass = h['mass']
            if np.any(mass < 0):
                raise ValueError(f'Negative PDF mass: {p}')
            np.testing.assert_allclose(mass.sum(axis=1, dtype='f8'), 1, atol=1e-7, rtol=0)
            q = np.argsort(hash_ids(a['ls_id'][ix]))[:512]
            edges = h['mu_left'][q, None] + np.arange(mass.shape[1] + 1) * float(h['bin_width'])
            np.testing.assert_allclose(layers(edges, mass[q]), a['layer_probs'][ix[q]], atol=4e-5, rtol=0)
    pixel = hp.ang2pix(NSIDE, parent['RA'], parent['DEC'], nest=True, lonlat=True)
    observed, inv = np.unique(pixel, return_inverse=True)
    state_map = np.array([np.bincount(inv[a['state'] == i], minlength=len(observed)) for i in range(len(STATES))])
    size_map = np.array([np.bincount(inv[(parent['common_observed_r'] >= lo) & (parent['common_observed_r'] < hi)],
                                    minlength=len(observed)) for lo, hi in zip(R_CELLS[:-1], R_CELLS[1:])])
    cube = np.array([np.bincount(inv[available], weights=q[available], minlength=len(observed)) for q in a['layer_probs'].T])
    totals = dict(partition=source.parent.name, rows=int(len(available)), supported=int(available.sum()),
                  north=bool(np.all(parent['north'])), receipt_sha256=sha(p), seconds=result['seconds'])
    return totals, observed, state_map, size_map, cube


def run(workers):
    receipt = SAMPLE / 'complete.json'
    sample = SAMPLE / 'partitions.json'
    verified_input(sample, receipt, json.loads(receipt.read_text())['partitions_sha256'])
    records = [r for r in json.loads(sample.read_text()) if r['counts']['sample']]
    program = MODEL_OUTPUT / 'production'
    receipts = sorted(program.glob('complete_*.json'))
    a = [json.loads(p.read_text()) for p in receipts]
    if not a or sorted(x['totals']['part'] for x in a) != list(range(a[0]['totals']['shards'])):
        raise ValueError('Production array is incomplete')
    totals = [part for result in a for part in result['partitions']]
    if sorted(totals) != sorted(Path(r['path']).parent.name for r in records):
        raise ValueError('Production array failed exact full partition coverage')
    recent = sha(MODEL / 'freeze.json')
    if any(x['binding']['model_freeze'] != recent for x in a):
        raise ValueError('Production shards used more than one final model')
    ordered = (len(STATES), len(R_CELLS)-1, len(DISTANCE_EDGES)-1)
    maps = [np.zeros((2, i, NP), dtype='f8' if k == 2 else 'i8') for k, i in enumerate(ordered)]
    rows = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for row, pix, *values in pool.map(audit, records, chunksize=4):
            rows.append(row)
            for canvas, p in zip(maps, values):
                canvas[int(row['north'])][:, pix] += p
    N = sum(r['rows'] for r in rows)
    N_pdf = sum(r['supported'] for r in rows)
    if N != json.loads(receipt.read_text())['totals']['sample'] or maps[0].sum() != N or maps[1].sum() != N or not np.isclose(maps[2].sum(), N_pdf, atol=2., rtol=5e-8):
        raise ValueError('All-sky inference coverage and layer mass do not conserve')
    DEST.mkdir(parents=True, exist_ok=True)
    path = DEST / 'catalogue_sky.npz'
    atomic_npz(path, states=maps[0], r_counts=maps[1], layer_pdf_mass=maps[2], nside=np.array(NSIDE),
               observed_r_edges=np.asarray(R_CELLS), shell_distance_kpc=DISTANCE_EDGES)
    csv_rows(DEST / 'partition_index.csv', rows)
    save_json(DEST / 'complete.json', dict(sample=sha(receipt), model_freeze=recent, output_partitions=len(rows),
              unique_sources=N, with_pdf=N_pdf, unsupported=N-N_pdf, proposal_batches=len(a),
              output_sky_sha256=sha(path), output_index_sha256=sha(DEST / 'partition_index.csv')))
    print('Production exact total:', N, 'with PDF:', N_pdf, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    require_compute()
    run(args.workers)
