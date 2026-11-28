#!/usr/bin/env python3
"""Intersect independently selected clusters and GD-1 with the common sample."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from photdis.stage1 import require_compute
from photdis.v3.metrics import distance_summary
from unified_sample_catalogue import DEST as SAMPLE, R_CELLS
from unified_sample_scan import DATA_ROOT, OUT
from unified_sample_references import columns, verified_input
from v2_0_common import atomic_npz, csv_rows, save_json, sha

DEST = OUT / 'systems'
PHOT = ('ls_id', 'TYPE', 'source_id', 'RA', 'DEC', 'north', 'sky_block', 'flux', 'flux_ivar', 'mw_transmission',
        'EBV', 'common_mag0', 'common_observed_r')


def existing_members():
    roots = DATA_ROOT / 'sequence_mechanisms_20261119/prepare/roster.npz'
    with np.load(roots, allow_pickle=False) as a:
        ids = a['ls_id']
        assert np.all(a['TYPE'] == 'PSF')
        system = a['system']
        phase = np.where(a['v5'], a['phase'], 'unmeasured')
        scale = a['ref']
        sigma = np.full(len(system), np.nan)
        for name in np.unique(system):
            sigma[system == name] = np.std(5 * np.log10(a[f'scale_{name}']), ddof=1)
        t = dict(ls_id=ids, system=system, mu=10 + 5 * np.log10(scale), scale_common_sigma=sigma,
                 phase=phase, phi1=np.full(len(ids), np.nan), sequence_development=system == 'M5',
                 group=np.full(len(ids), 'cluster', 'U12'), older_prediction_used=np.array(a['v5']))
    bindings = dict(m5_m13_m30=sha(roots))
    m92 = DATA_ROOT / 'v3_14/audit/M92/native_join.npz'
    a = columns(m92, ('ls_id', 'TYPE', 'member', 'training_or_calibration', 'phase_box'))
    cut = a['member'] & (a['TYPE'] == 'PSF')
    n = int(cut.sum())
    m = dict(ls_id=a['ls_id'][cut], system=np.full(n, 'M92'), mu=np.full(n, 10 + 5 * np.log10(8.5)),
             scale_common_sigma=np.full(n, 5 / np.log(10) * .07 / 8.5), phase=a['phase_box'][cut], phi1=np.full(n, np.nan),
             sequence_development=np.zeros(n, bool), group=np.full(n, 'cluster'), older_prediction_used=a['training_or_calibration'][cut])
    rows = [t, m]
    bindings['m92'] = sha(m92)
    cfg = DATA_ROOT.parent / 'configs/faint_signed_20261120.json'
    for name, meta in json.loads(cfg.read_text())['cluster_candidates'].items():
        path = DATA_ROOT / 'cluster_depth_20261120' / f'{name}_native.npz'
        b = columns(path, ('ls_id', 'TYPE', 'mag_grz'))
        cut = b['TYPE'] == 'PSF'
        mag = b['mag_grz'][cut]
        phase = np.where((mag[:, 1] - meta['rrl_mu'] >= 5) & (mag[:, 0] - mag[:, 1] >= .4), 'lower_MS', 'other')
        n = int(cut.sum())
        rows.append(dict(ls_id=b['ls_id'][cut], system=np.full(n, name), mu=np.full(n, meta['rrl_mu']),
                         scale_common_sigma=np.full(n, np.hypot(meta['rrl_sigma_mag'], .1)), phase=phase, phi1=np.full(n, np.nan),
                         sequence_development=np.zeros(n, bool), group=np.full(n, 'cluster'), older_prediction_used=np.ones(n, bool)))
        bindings[name] = sha(path)
    path = DATA_ROOT.parent / 'manifests/v3_18/members/roster.csv'
    with path.open() as stream:
        raw = [row for row in csv.DictReader(stream) if row['TYPE'] == 'PSF' and row['group'] in ('thin', 'cocoon')]
    n = len(raw)
    rows.append(dict(ls_id=np.array([int(row['ls_id']) for row in raw]), system=np.full(n, 'GD-1'),
                     mu=10 + 5 * np.log10([float(row['desi_kpc']) for row in raw]), scale_common_sigma=np.full(n, np.nan),
                     phase=np.array([row['phase'] for row in raw]), phi1=np.array([float(row['phi1']) for row in raw]),
                     sequence_development=np.zeros(n, bool), group=np.array([row['group'] for row in raw]),
                     older_prediction_used=np.array([row['science'] == 'True' for row in raw])))
    bindings['gd1'] = sha(path)
    members = {key: np.concatenate([row[key] for row in rows]) for key in t}
    if len(members['ls_id']) != len(np.unique(members['ls_id'])):
        raise ValueError('The same native source appears in multiple cluster or stream member rosters')
    return members, bindings


def pull_sample(members):
    roster = SAMPLE / 'partitions.json'
    sha_roster = json.loads((roster.parent / 'complete.json').read_text())['partitions_sha256']
    j = np.argsort(members['ls_id'])
    keys = members['ls_id'][j]
    pieces = []
    for part in json.loads(verified_input(roster, roster.parent / 'complete.json', sha_roster).read_text()):
        if not part['counts']['sample']:
            continue
        path = Path(part['path'])
        ls = columns(path, ('ls_id',))['ls_id']
        i = np.flatnonzero(np.isin(ls, keys))
        if not len(i):
            continue
        raw = columns(verified_input(path, roster, part['sha256']), PHOT)
        lines = {key: value[i] for key, value in raw.items()}
        if not np.all(lines['TYPE'] == b'PSF'):
            raise ValueError('System membership is not tied to survey PSF types')
        match = j[np.searchsorted(keys, lines['ls_id'])]
        lines.update(row=match, partition=np.full(len(i), path.parent.name), photo_row=i)
        pieces.append(lines)
    rows = {key: np.concatenate([part[key] for part in pieces]) for key in pieces[0]}
    rows.update({key: value[rows['row']] for key, value in members.items() if key != 'ls_id'})
    np.testing.assert_array_equal(rows['ls_id'], members['ls_id'][rows['row']])
    rows['identity'] = np.where(rows['source_id'] > 0, rows['source_id'], -rows['ls_id'])
    return rows, sha_roster


def prepare():
    m, inputs = existing_members()
    p, parent = pull_sample(m)
    DEST.mkdir(parents=True, exist_ok=True)
    path = DEST / 'members.npz'
    atomic_npz(path, **p)
    sample = []
    for name in np.unique(m['system']):
        found = p['system'] == name
        counts = np.histogram(p['common_observed_r'][found], bins=R_CELLS)[0]
        sample.append(dict(system=name, known_member_rows=int((m['system'] == name).sum()), S=int(found.sum()),
                           S_lt20=int(counts[:4].sum()), S_20_21=int(counts[4]), S_21_22=int(counts[5]), S_22_23=int(counts[6]),
                           role='model_selection' if name == 'M5' else 'final_structure_check'))
    csv_rows(DEST / 'member_coverage.csv', sample)
    save_json(DEST / 'roster.json', dict(sample=parent, historical_member_inputs=inputs, members_sha256=sha(path), summary=sample))
    print(sample, flush=True)


def member_inputs():
    mark = DEST / 'roster.json'
    path = DEST / 'members.npz'
    with np.load(verified_input(path, mark, json.loads(mark.read_text())['members_sha256']), allow_pickle=False) as z:
        return {key: z[key] for key in z.files}


def member_mass(t, chosen, edges, mass, broad_layer):
    from unified_sample_production import histogram_cdf

    y = t['mu'][chosen]
    common = t['scale_common_sigma'][chosen]
    interval = histogram_cdf(edges, mass, y + 5*np.log10(1.1)) - histogram_cdf(edges, mass, y + 5*np.log10(.9))
    scale = histogram_cdf(edges, mass, y + common) - histogram_cdf(edges, mass, y - common)
    return np.column_stack((interval, broad_layer, scale))


def assess():
    from unified_sample_production import DEST as PROD, DISTANCE_EDGES
    t = member_inputs()
    n = len(t['row'])
    mu = np.full((n, 5), np.nan)
    mass_window = np.full((n, 3), np.nan)
    for part in np.unique(t['partition']):
        target = np.flatnonzero(t['partition'] == part)
        folder = PROD / 'production' / part
        s = columns(folder / 'states.npz', ('TYPE', 'ls_id', 'mu_quantiles', 'state', 'layer_probs'))
        i = t['photo_row'][target]
        np.testing.assert_array_equal(t['ls_id'][target], s['ls_id'][i])
        if not (s['TYPE'][i] == b'PSF').all():
            raise ValueError('Production join violates typed system cohort')
        mu[target] = s['mu_quantiles'][i]
        good = s['state'][i] > 0
        if not good.any():
            continue
        a = columns(folder / 'histograms.npz', ('row', 'mass', 'mu_left', 'bin_width'))
        k = np.searchsorted(a['row'], i[good])
        np.testing.assert_array_equal(a['row'][k], i[good])
        edges = a['mu_left'][k, None] + np.arange(a['mass'].shape[1] + 1) * float(a['bin_width'])
        broad = s['layer_probs'][i[good], np.flatnonzero(DISTANCE_EDGES == 5)[0]]
        mass_window[target[good]] = member_mass(t, target[good], edges, a['mass'][k], broad)
    heldout_path = DEST / 'heldout_forecast/member_distances.npz'
    mark = heldout_path.with_name('complete.json')
    evidence = json.loads(mark.read_text())
    with np.load(verified_input(heldout_path, mark, evidence['products'][heldout_path.name]), allow_pickle=False) as check:
        np.testing.assert_array_equal(check['ls_id'], t['ls_id'])
        np.testing.assert_allclose(check['mu_qrf'], mu, atol=5e-6, rtol=0)
        np.testing.assert_allclose(check['pdf_windows'], mass_window, atol=4e-5, rtol=0)
    write_distances(t, mu, mass_window, DEST)


def heldout(workers):
    import joblib
    from unified_sample_model import DEST as MODEL, model_inputs, predict_batches
    from unified_sample_production import DISTANCE_EDGES, layers

    t = member_inputs()
    freeze = MODEL / 'freeze.json'
    receipt = json.loads(freeze.read_text())
    model = joblib.load(verified_input(MODEL / f"{receipt['selected']}.joblib", freeze, receipt['adopted_model_sha256']))
    if np.intersect1d(t['identity'], model.training_identity).size:
        raise ValueError('A cluster or stream member overlaps the common reference training')
    transform, calibration = model_inputs()
    if calibration != receipt['transform_sha256']:
        raise ValueError('Held-out structures require the frozen passband transform')
    result = predict_batches(model, t, transform, workers)
    mu = np.full((len(t['ls_id']), 5), np.nan)
    mass_window = np.full((len(mu), 3), np.nan)
    j = result['index']
    mu[j] = result['mu']
    broad = layers(result['mu_edges'], result['mass'])[:, np.flatnonzero(DISTANCE_EDGES == 5)[0]]
    mass_window[j] = member_mass(t, j, result['mu_edges'], result['mass'], broad)
    folder = DEST / 'heldout_forecast'
    folder.mkdir(exist_ok=True)
    write_distances(t, mu, mass_window, folder)
    save_json(folder / 'complete.json', dict(members=sha(DEST / 'roster.json'), frozen_model=sha(freeze),
              sources=len(mu), with_pdf=len(j), products={p.name: sha(p) for p in folder.iterdir() if p.suffix in ('.npz', '.csv')}))


def write_distances(t, mu, mass_window, dest):
    table = []
    for system in np.unique(t['system']):
        for phase in ('all', *np.unique(t['phase'][t['system'] == system])):
            for lower, upper in zip((-np.inf, 20, 21, 22), (20, 21, 22, 23)):
                use = ((t['system'] == system) & ((phase == 'all') | (t['phase'] == phase))
                       & (t['common_observed_r'] >= lower) & (t['common_observed_r'] < upper))
                r = distance_summary(mu[use], t['mu'][use])
                calibration = mass_window[use, 2]
                table.append(dict(system=system, phase=phase, r_lower=lower, r_upper=upper, admitted=int(use.sum()),
                                  with_pdf=int(np.isfinite(mu[use, 2]).sum()),
                                  within_system_10pct_mass=float(np.nansum(mass_window[use, 0])),
                                  between_5_10_kpc_mass=float(np.nansum(mass_window[use, 1])),
                                  conditional_reference_scale_mass=float(np.nansum(calibration)) if np.isfinite(calibration).any() else None,
                                  **r))
    csv_rows(dest / 'distance_summary.csv', table)
    stream = t['system'] == 'GD-1'
    phi = t['phi1']
    inferred = np.power(10., (mu[:, 2] - 10) / 5)
    reference = np.power(10., (t['mu'] - 10) / 5)
    finite = np.isfinite(inferred)
    reference_broad = (reference >= 5) & (reference < 10)
    inferred_broad = (inferred >= 5) & (inferred < 10)
    bins = np.arange(10*np.floor(np.min(phi[stream])/10), 10*np.ceil(np.max(phi[stream])/10)+10, 10)
    segments = []
    for lo, hi in [(-np.inf, np.inf), *zip(bins[:-1], bins[1:])]:
        use = stream & (phi >= lo) & (phi < hi)
        broad_ref = use & reference_broad
        paired = broad_ref & finite
        segments.append(dict(phi1_lower=lo, phi1_upper=hi, admitted=int(use.sum()), with_pdf=int((use & finite).sum()),
                             broad_reference_5_10=int(broad_ref.sum()), broad_reference_with_pdf=int(paired.sum()),
                             recovered_hard_5_10=int((paired & inferred_broad).sum()),
                             recovered_pdf_5_10=float(np.nansum(mass_window[paired, 1])),
                             any_member_hard_within_10pct=int((use & (inferred >= .90*reference) & (inferred <= 1.10*reference)).sum()),
                             any_member_pdf_within_10pct=float(np.nansum(mass_window[use, 0])),
                             **distance_summary(mu[use], t['mu'][use])))
    csv_rows(dest / 'gd1_by_longitude.csv', segments)
    atomic_npz(dest / 'member_distances.npz', **t, mu_qrf=mu, pdf_windows=mass_window)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('prepare', 'heldout', 'assess'))
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    require_compute()
    if args.stage == 'heldout':
        heldout(args.workers)
    else:
        globals()[args.stage]()
