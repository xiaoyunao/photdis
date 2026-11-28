#!/usr/bin/env python3
"""Audit independently selected HACKS proper-motion members inside S."""

import argparse
import json
from pathlib import Path

from astropy.io import fits
import numpy as np
from scipy.spatial import cKDTree

from photdis.stage1 import require_compute
from unified_sample_calibration import chord, unique_edges, unit
from unified_sample_catalogue import R_CELLS
from unified_sample_deep import parent_sample
from unified_sample_references import columns, verified_input
from unified_sample_systems import DEST
from v2_0_common import atomic_npz, csv_rows, save_json, sha

SYSTEMS = {'M92': dict(filename='ngc6341', ra=259.2808, dec=43.1359, radius_deg=.17, mu=10+5*np.log10(8.50)),
           'NGC 6362': dict(filename='ngc6362', ra=262.9791, dec=-67.0483, radius_deg=.17, mu=14.45)}
FIELDS = ('RA', 'DEC', 'PMRAC', 'PMDECC', 'EPMRAC', 'EPMDECC', 'CHI2RX', 'CHI2RY', 'NU', 'NF', 'TIME', 'ID', 'CORRFLAG', 'PMRAR', 'PMDECR', 'EPMRAR', 'EPMDECR')


def run():
    out = DEST / 'hacks'
    out.mkdir(parents=True, exist_ok=True)
    original = columns(DEST / 'members.npz', ('ls_id',))['ls_id']
    rows, receipts = [], {}
    for label, cfg in SYSTEMS.items():
        path = DEST / 'inputs' / (cfg['filename']+'-pm.fits')
        checksum = path.with_suffix(path.suffix + '.sha256')
        verified_input(path, checksum, checksum.read_text().split()[0])
        with fits.open(path, memmap=True) as h:
            data = {k: np.asarray(h[1].data[k]).copy() for k in FIELDS}
        m, parent = parent_sample(cfg)
        if not m:
            raise ValueError('No native S geometry at the declared HACKS footprint')
        has_position = np.isfinite(data['RA'] + data['DEC']) & (abs(data['DEC']) <= 90)
        corrected = data['CORRFLAG'] == 1
        valid = has_position & (data['NU'] >= .8*data['NF']) & (data['NU'] >= 5) & (data['TIME'] > 1)
        err = np.column_stack((np.where(corrected, data['EPMRAC'], data['EPMRAR']),
                               np.where(corrected, data['EPMDECC'], data['EPMDECR'])))
        chi = np.column_stack((data['CHI2RX'], data['CHI2RY']))
        valid &= (np.isfinite(err) & (err > 0) & (err <= .5)).all(axis=1)
        valid &= (np.isfinite(chi) & (chi >= 0) & (chi <= 1.5)).all(axis=1)
        pm = np.column_stack((np.where(corrected, data['PMRAC'], data['PMRAR']),
                              np.where(corrected, data['PMDECC'], data['PMDECR'])))
        radial = valid & (np.sum(pm**2/(err**2+.25**2), axis=1) <= 9.)
        i = np.flatnonzero(has_position)
        r = cKDTree(unit(m['RA'], m['DEC'])).sparse_distance_matrix(
            cKDTree(unit(data['RA'][i], data['DEC'][i])), chord(.25), output_type='coo_matrix')
        eligible = i[r.col]
        chosen = unique_edges(r.row, eligible, np.zeros(len(eligible), bool))
        in_s = r.row[chosen]
        pm_member = radial[eligible[chosen]]
        ever = np.isin(m['ls_id'][in_s], original)
        for lo, hi in zip(R_CELLS[:-1], R_CELLS[1:]):
            sel = (m['common_observed_r'][in_s] >= lo) & (m['common_observed_r'][in_s] < hi)
            rows.append(dict(system=label, r_lo=lo, r_hi=hi, unique_spatial_matches=int(sel.sum()),
                             pm_consistent=int((sel & pm_member).sum()), pm_corrected_and_consistent=int((sel & pm_member & corrected[eligible[chosen]]).sum()), already_registered=int((sel & pm_member & ever).sum()),
                             additional_pm_consistent=int((sel & pm_member & ~ever).sum())))
        output = out / (cfg['filename'] + '_candidates.npz')
        atomic_npz(output, **{key: val[r.row] for key, val in m.items()}, pm_row=eligible, pm_identifier=data['ID'][eligible],
                   pm_consistent=radial[eligible], pm_corrected=corrected[eligible], pm_quality=valid[eligible], assigned=np.isin(np.arange(len(eligible)), chosen),
                   new_member=~np.isin(m['ls_id'][r.row], original), track_reference_mu=np.full(len(eligible), cfg['mu']))
        receipts[label] = dict(input=sha(path), sample=parent, candidate_pairs=len(eligible), quality_catalogue_rows=int(valid.sum()),
                               member_motion_rows=int((valid & radial).sum()), realized_unique=len(chosen), output=sha(output))
    csv_rows(out / 'same_sample_faint_coverage.csv', rows)
    save_json(out / 'complete.json', dict(source='https://doi.org/10.17909/jpfd-2m08', systems=receipts,
              note='Use corrected relative motion when CORRFLAG=1 and published raw relative motion otherwise. Keep raw and corrected support counts and a three-sigma quadratic cut with a 0.25 mas/yr intrinsic allowance.',
              summary_sha256=sha(out / 'same_sample_faint_coverage.csv')))
    print(receipts, flush=True)


def distance(workers):
    import joblib
    from unified_sample_model import DEST as MODEL, model_inputs, predict_batches
    from photdis.v3.metrics import distance_summary
    d = DEST / 'hacks'
    freeze = MODEL / 'freeze.json'
    assembly = json.loads(freeze.read_text())
    model = joblib.load(verified_input(MODEL / f"{assembly['selected']}.joblib", freeze, assembly['adopted_model_sha256']))
    transform, _ = model_inputs()
    rows = []
    for name, cfg in SYSTEMS.items():
        path = d / (cfg['filename']+'_candidates.npz')
        with np.load(path, allow_pickle=False) as z:
            use = z['assigned'] & z['pm_consistent'] & z['new_member']
            t = {key: z[key][use] for key in ('ls_id', 'TYPE', 'source_id', 'north', 'flux', 'flux_ivar', 'mw_transmission', 'common_observed_r')}
        t['identity'] = np.where(t['source_id'] > 0, t['source_id'], -t['ls_id'])
        if np.intersect1d(t['identity'], model.training_identity).size:
            raise ValueError(f'HACKS system overlaps the common reference fit: {name}')
        q = np.full((len(t['ls_id']), 5), np.nan)
        if len(q):
            r = predict_batches(model, t, transform, workers)
            q[r['index']] = r['mu']
        for lo, hi in zip(R_CELLS[:-1], R_CELLS[1:]):
            choose = (t['common_observed_r'] >= lo) & (t['common_observed_r'] < hi)
            rows.append(dict(system=name, lower=lo, upper=hi, candidate=int(choose.sum()),
                             **distance_summary(q[choose], np.full(choose.sum(), cfg['mu']))))
        atomic_npz(d / (cfg['filename']+'_distance.npz'), ls_id=t['ls_id'], TYPE=t['TYPE'], mu_quantiles=q, measured_r=t['common_observed_r'])
    csv_rows(d / 'new_member_distance_summary.csv', rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('match', 'distance'))
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    require_compute()
    if args.stage == 'match':
        run()
    else:
        distance(args.workers)
