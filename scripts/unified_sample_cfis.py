#!/usr/bin/env python3
"""Measure coverage and reference overlap of the released CFIS comparison set."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing as mp
from pathlib import Path

from astropy.io import fits
import numpy as np
from scipy.spatial import cKDTree

from photdis.stage1 import require_compute, tile_bounds
from unified_sample_calibration import chord, unique_edges, unit
from unified_sample_catalogue import DEST as SAMPLE, R_CELLS
from unified_sample_references import columns, verified_input
from unified_sample_systems import DEST
from unified_sample_training_pool import DEST as TRAINING
from v2_0_common import atomic_npz, csv_rows, save_json, sha

RADIUS_ARCSEC = .75
FIELDS = ('RAJ2000', 'DEJ2000', 'ucfis', 'gPS', 'rPS', 'iPS', 'zPS', 'yPS', 'Gmag',
          'Pdwarf', 'Pgiant', 'Distp', '__Fe_H_')


def match_part(part):
    reference, sorted_dec, order = _REFERENCE
    path = Path(part['path'])
    left, bottom, right, top = tile_bounds(path.parent.name.split('_', 1)[1] + '.fits')
    pad = RADIUS_ARCSEC / 3600
    margin = pad / max(np.cos(np.deg2rad(max(abs(bottom), abs(top)) + pad)), 1e-7)
    a, b = np.searchsorted(sorted_dec, [bottom - pad, top + pad])
    j = order[a:b]
    width = min(((right - left) % 360 or 360) + 2 * margin, 360)
    j = j[((reference['RAJ2000'][j] - left + margin) % 360) <= width]
    if not len(j):
        return None
    keys = ('ls_id', 'TYPE', 'RA', 'DEC', 'sky_role', 'common_observed_r')
    p = columns(verified_input(path, path.parent / 'complete.json', part['sha256']), keys)
    if not np.all(p['TYPE'] == b'PSF'):
        raise ValueError('CFIS crossmatch input lacks verified native TYPE')
    result = cKDTree(unit(p['RA'], p['DEC'])).sparse_distance_matrix(
        cKDTree(unit(reference['RAJ2000'][j], reference['DEJ2000'][j])),
        chord(RADIUS_ARCSEC), output_type='coo_matrix')
    if not len(result.row):
        return None
    return dict(ls_id=p['ls_id'][result.row], TYPE=p['TYPE'][result.row],
                observed_r=p['common_observed_r'][result.row], sky_role=p['sky_role'][result.row],
                external_row=j[result.col], separation_arcsec=np.rad2deg(2 * np.arcsin(result.data / 2)) * 3600)


def run(workers):
    path = DEST / 'inputs/cfis_thomas.fits'
    checksum = path.with_suffix('.fits.sha256')
    verified_input(path, checksum, checksum.read_text().split()[0])
    with fits.open(path, memmap=True) as h:
        ref = {name: np.array(h[1].data[name]) for name in FIELDS}
    valid = np.flatnonzero(np.isfinite(ref['RAJ2000'] + ref['DEJ2000']) & (abs(ref['DEJ2000']) <= 90))
    order = valid[np.argsort(ref['DEJ2000'][valid])]
    global _REFERENCE
    _REFERENCE = ref, ref['DEJ2000'][order], order
    parent = SAMPLE / 'partitions.json'
    receipt = SAMPLE / 'complete.json'
    verified_input(parent, receipt, json.loads(receipt.read_text())['partitions_sha256'])
    tasks = (p for p in json.loads(parent.read_text()) if p['counts']['sample'])
    with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context('fork')) as pool:
        parts = [p for p in pool.map(match_part, tasks, chunksize=3) if p is not None]
    t = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    selected = unique_edges(t['ls_id'], t['external_row'], np.zeros(len(t['ls_id']), bool))
    t['unique'] = np.isin(np.arange(len(t['ls_id'])), selected)
    t.update({k: v[t['external_row']] for k, v in ref.items()})
    training = TRAINING / 'complete.json'
    policy = json.loads(training.read_text())
    for name, roster in policy['training'].items():
        ids = columns(verified_input(TRAINING / f'{name}.npz', training, roster['sha256']), ('ls_id',))['ls_id']
        t[name] = np.isin(t['ls_id'], ids)
    d = DEST / 'cfis'
    d.mkdir(parents=True, exist_ok=True)
    rows = []
    for lo, hi in zip(R_CELLS[:-1], R_CELLS[1:]):
        use = t['unique'] & (t['observed_r'] >= lo) & (t['observed_r'] < hi)
        rows.append(dict(r_lo=lo, r_hi=hi, S=int(use.sum()), final_sky=int((use & (t['sky_role'] == 3)).sum()),
                         external_distance=int((use & np.isfinite(t['Distp']) & (t['Distp'] > 0)).sum()),
                         external_metallicity=int((use & np.isfinite(t['__Fe_H_'])).sum()),
                         dwarf_probability_ge_90=int((use & (t['Pdwarf'] >= .90)).sum()),
                         giant_probability_ge_90=int((use & (t['Pgiant'] >= .90)).sum()),
                         **{name: int((use & t[name]).sum()) for name in policy['training']}))
    summary, candidates = d / 'coverage.csv', d / 'candidates.npz'
    csv_rows(summary, rows)
    atomic_npz(candidates, **t)
    record = dict(external_catalogue=len(ref['RAJ2000']), valid_positions=len(valid),
                  all_pairs=len(t['ls_id']), unique=len(selected), radius_arcsec=RADIUS_ARCSEC,
                  source='https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJ/886/10',
                  catalogue_sha256=sha(path), sample=sha(parent), training=sha(training),
                  outputs={p.name: sha(p) for p in (summary, candidates)},
                  scope='Released training/test sample. The table has no source-level train/test flag or Gaia source ID.')
    save_json(d / 'complete.json', record)
    print(record, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    require_compute()
    run(args.workers)
