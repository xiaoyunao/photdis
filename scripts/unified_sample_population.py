#!/usr/bin/env python3
"""Measure reference-conditioned population migration in the common sample."""

import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr

from final_catalogue_population import LABELS as OLD_LABELS, SCENARIOS, tilt
from photdis.stage1 import require_compute
from unified_sample_catalogue import DEST as SAMPLE
from unified_sample_production import DISTANCE_EDGES, MU_CUTS
from unified_sample_references import columns, verified_input
from unified_sample_scan import OUT
from unified_sample_validation import DEST as VALIDATION, R_BOUNDS
from v2_0_common import atomic_npz, csv_rows, save_json, sha

DEST = OUT / 'population'
GROUPS = ('dwarf', 'metal_poor_dwarf', 'dwarf_metallicity_unknown', 'giant', 'intermediate', 'unknown')
COLOUR = np.array([-np.inf, 0., .5, .8, 1.4, 2., np.inf])
DUST = np.array([0., .03, .06, .1])
HARD_BIN = len(DISTANCE_EDGES) - 1
MIGRATE = HARD_BIN + 1


def visible_cells(t):
    col = t['common_mag0'][:, 0] - t['common_mag0'][:, 1]
    return np.column_stack((t['north'], t['common_observed_r'], col, t['EBV']))


def sample_counts():
    bins = ([0, 1, 2], R_BOUNDS, COLOUR, DUST)
    dimensions = tuple(len(edge) - 1 for edge in bins)
    parent = SAMPLE / 'partitions.json'
    freeze = SAMPLE / 'complete.json'
    verified_input(parent, freeze, json.loads(freeze.read_text())['partitions_sha256'])
    total = np.zeros(dimensions, 'i8')
    for row in json.loads(parent.read_text()):
        if row['counts']['sample']:
            a = columns(row['path'], ('north', 'TYPE', 'common_observed_r', 'common_mag0', 'EBV'))
            if not np.all(a['TYPE'] == b'PSF'):
                raise ValueError('The observable population is not the typed main sample')
            total += np.histogramdd(visible_cells(a), bins=bins)[0].astype('i8')
    if int(total.sum()) != json.loads(freeze.read_text())['totals']['sample']:
        raise ValueError('Common observable sample bins do not conserve sources')
    return total, bins


def phase_group(t):
    g = t['class_label']
    f = t['feh']
    return np.select([g == 0, g == 1, g == 2],
                     [np.select([~np.isfinite(f), f < -1.5], [2, 1], default=0), 3, 4], default=5)


def matrix_statistics(ref_hard, ref_probability, hard, probability, weights, category):
    shape = (len(GROUPS), HARD_BIN, MIGRATE)
    results = np.zeros((4, *shape))
    nh = np.eye(HARD_BIN)[ref_hard]
    hp = np.eye(MIGRATE)[hard]
    for k in range(len(GROUPS)):
        rows = category == k
        w = weights[rows, None]
        rr, rf = nh[rows], ref_probability[rows]
        hh, pp = hp[rows], probability[rows]
        results[:, k] = np.stack(((w * rr).T @ hh, (w * rr).T @ pp,
                                  (w * rf).T @ hh, (w * rf).T @ pp))
    np.testing.assert_allclose(results.sum(axis=(1, 2, 3)), weights.sum(), rtol=1e-7)
    return results


def run():
    state = VALIDATION / 'complete.json'
    receipt = json.loads(state.read_text())
    a = VALIDATION / 'final_roster.npz'
    b = VALIDATION / 'same_star_distances.npz'
    with np.load(verified_input(a, state, receipt['outputs'][a.name]), allow_pickle=False) as p:
        t = {k: p[k] for k in p.files}
    z = columns(verified_input(b, state, receipt['outputs'][b.name]), ('TYPE', 'ls_id', 'qrf', 'supported_rows', 'qrf_pdf_shells'))
    np.testing.assert_array_equal(z['ls_id'], t['ls_id'])
    if not np.all((z['TYPE'] == b'PSF') & (t['TYPE'] == b'PSF')):
        raise ValueError('Population inputs include a row outside the typed sample')
    hard = np.full(len(t['ls_id']), MIGRATE - 1, dtype='i1')
    p = np.zeros((len(hard), MIGRATE))
    p[:, -1] = 1
    supported = z['supported_rows']
    hard[supported] = np.searchsorted(MU_CUTS, z['qrf'][supported, 2], side='right') - 1
    p[supported] = np.column_stack((z['qrf_pdf_shells'], np.zeros(len(supported))))
    category = phase_group(t)
    baseline = 1 / t['probability']
    destination = DEST
    destination.mkdir(parents=True, exist_ok=True)
    N, bins = sample_counts()
    support = []
    summary = []
    matrix = {}
    for name in ('specdis', 'spdist'):
        good = t[f'{name}_qualified'] & np.isfinite(t[f'{name}_mu']) & (t[f'{name}_sigma_mu'] > 0)
        ref_counts = np.histogramdd(visible_cells(t)[good], bins=bins, weights=baseline[good])[0]
        sky = t['sky_block'][good]
        common = ref_counts > 0
        support.append(dict(reference=name, estimated_resolved_blocks=len(np.unique(sky)), measured_valid=int(good.sum()),
                            represented_cells=int(common.sum()), total_cells=int((N > 0).sum()),
                            target_observable_count_in_occupied_cells=int(N[common].sum()), full_S=int(N.sum())))
        dist = 10**((t[f'{name}_mu'][good] - 10) / 5)
        mu = t[f'{name}_mu'][good]
        sig = t[f'{name}_sigma_mu'][good]
        observed_hard = np.searchsorted(MU_CUTS, mu, side='right') - 1
        observed_pdf = np.diff(ndtr((MU_CUTS[None, :] - mu[:, None]) / sig[:, None]), axis=1)
        u = dict(RA=t['RA'][good], DEC=t['DEC'][good], r0=t['common_mag0'][good, 1],
                 rvs_feh=t['feh'][good], rvs_feh_err=t['feh_error'][good])
        pop = category[good]
        from_old = np.where(pop == 3, OLD_LABELS.index('giant'), -1)
        for scenario in SCENARIOS:
            weight = baseline[good] * tilt(u, dist, from_old, scenario)
            weight *= baseline[good].sum() / weight.sum()
            result = matrix_statistics(observed_hard, observed_pdf, hard[good], p[good], weight, pop)
            matrix[f'{name}_{scenario}'] = result
            for k, label in enumerate(GROUPS):
                m = weight[pop == k]
                rows = result[:, k]
                summary.append(dict(reference=name, scenario=scenario, class_label=label, sources=len(m),
                                    effective_sample_size=float(m.sum()**2 / (m @ m)) if len(m) else None,
                                    reference_weight=float(m.sum()), hard_unsupported_weight=float(rows[0, :, -1].sum()),
                                    pdf_unsupported_weight=float(rows[1, :, -1].sum())))
    atomic_npz(destination / 'migration.npz', **matrix, target_support=N, r_bins=np.array(R_BOUNDS), colour_bins=COLOUR,
               dust_bins=DUST, layers=DISTANCE_EDGES, population=np.array(GROUPS),
               definitions=np.array(['hard_reference_and_prediction', 'hard_reference_pdf_prediction',
                                     'integrated_reference_hard_prediction', 'integrated_reference_and_prediction']))
    csv_rows(destination / 'support.csv', support)
    csv_rows(destination / 'scenario_totals.csv', summary)
    save_json(destination / 'complete.json', dict(frozen_validation=sha(state), source=sha(Path(__file__)),
              inherited_tilt=sha(Path(tilt.__code__.co_filename)), scenarios=SCENARIOS,
              scope='reference-conditioned responses; no modification of p_ref(M_g | colours), no target truth claim',
              outputs={p.name: sha(p) for p in destination.iterdir() if p.suffix in ('.npz', '.csv')}))


if __name__ == '__main__':
    require_compute()
    run()
