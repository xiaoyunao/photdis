#!/usr/bin/env python3
"""Freeze common reference labels and auditable two-size training rosters."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from photdis.stage1 import hash_ids, require_compute
from unified_sample_calibration import unit
from unified_sample_catalogue import DEST as SAMPLE
from unified_sample_references import C, CHANNELS, CONFIG, DEST as REF, columns, verified_input
from unified_sample_scan import C as SURVEY, DATA_ROOT, OUT
from v2_0_common import atomic_npz, csv_rows, save_json, sha

DEST = OUT / 'training'
CFG = C['training']
SMALL = 'representative'
LARGE = 'complete_or_probability_sampled'
SAMPLE_KEYS = ('ls_id', 'source_id', 'TYPE', 'RA', 'DEC', 'l', 'b', 'EBV', 'sky_block', 'sky_role', 'north',
               'flux', 'flux_ivar', 'mw_transmission', 'common_mag0', 'common_observed_r')
DENSE_GAIA = ('ls_id', 'mu', 'sigma_mu', 'signed_quality', 'geometry_quality', 'parallax_corrected', 'parallax_error')
SPECTRAL = ('targetid', 'distance_kpc', 'sigma_mu', 'qualified', 'parameter_quality', 'teff', 'logg', 'feh',
            'logg_err', 'feh_err', 'spectral_stellar', 'rvs_index')
CLUSTERS = ((229.6384, 2.0810), (250.42181, 36.45986), (325.092, -23.180), (259.2808, 43.1359),
            (261.9346, -67.0483), (284.8879, -36.6323), (294.9988, -30.9622))


def index(keys, query):
    pos = np.searchsorted(keys, query)
    j = np.flatnonzero(pos < len(keys))
    found = j[keys[pos[j]] == query[j]]
    result = np.full(len(query), -1, 'i8')
    result[found] = pos[found]
    return result


def historical_ids():
    south = DATA_ROOT / 'v3_0/controls/training.npz'
    north = DATA_ROOT / 'v3_9/expansion/north/native_model/roles.npz'
    if not north.exists():
        north = DATA_ROOT / 'v3_9/north/native_model/roles.npz'
    a, b = columns(south, ('identity',)), columns(north, ('ls_id', 'source_id', 'role'))
    south_ref = DATA_ROOT / 'v3_0/references.npz'
    s = columns(south_ref, ('identity', 'role'))
    used = np.isin(s['role'], (2, 3))
    a['identity'] = np.r_[a['identity'], s['identity'][used]]
    train = np.isin(b['role'], ('gaia_fit', 'specdis_fit', 'calibration'))
    return np.unique(np.r_[a['identity'], b['source_id'][train & (b['source_id'] > 0)], -b['ls_id'][train]]), {
        'south_fit': sha(south), 'south_ref_roles': sha(south_ref), 'north_fit_and_calibration': sha(north),
    }


def external_fields():
    fields = [(*center, 1.) for center in CLUSTERS]
    fields.extend((v['ra'], v['dec'], v['radius_deg']) for v in SURVEY['deep_fields'].values())
    roster = DATA_ROOT.parent / 'manifests/v3_18/members/roster.csv'
    ids = []
    with roster.open() as handle:
        for row in csv.DictReader(handle):
            if row['TYPE'] == 'PSF':
                ids.append(int(row['ls_id']))
    return fields, np.unique(ids), sha(roster)


def gaia_payload():
    receipt = REF / 'gaia_sources.json'
    pieces = []
    for row in json.loads(receipt.read_text())['tiles']:
        if row['matches']:
            path = REF / f"gaia_tiles/{row['pixel']:05d}.npz"
            verified_input(path, receipt, row['sha256'])
            pieces.append(columns(path, DENSE_GAIA))
    arrays = {key: np.concatenate([p[key] for p in pieces]) for key in DENSE_GAIA}
    order = np.argsort(arrays['ls_id'])
    if np.any(np.diff(arrays['ls_id'][order]) <= 0):
        raise ValueError('Gaia reference pool has duplicate sample keys')
    return {name: value[order] for name, value in arrays.items()}, sha(receipt)


def spec_payload():
    result = {}
    source_receipt, match_receipt = (REF / name for name in ('spectra_sources.json', 'spectra_matches.json'))
    positionless = REF / 'positionless_gaia.json'
    rec1, rec2, additional = (json.loads(path.read_text())['outputs'] for path in (source_receipt, match_receipt, positionless))
    for name in CHANNELS[1:]:
        path = REF / f'{name}_all_matches.npz'
        matched = columns(verified_input(path, match_receipt, rec2[path.name]), ('ls_id', 'accepted', 'TYPE', 'row', 'exact'))
        if not np.all(matched['TYPE'] == b'PSF'):
            raise ValueError('Untyped spectroscopy reference')
        take = matched['accepted']
        key_only_path = REF / f'{name}_gaia_key_only.npz'
        key_only = columns(verified_input(key_only_path, positionless, additional[name]['sha256']), ('ls_id', 'row', 'TYPE'))
        if not np.all(key_only['TYPE'] == b'PSF'):
            raise ValueError('Untyped Gaia-only reference')
        ids = np.r_[matched['ls_id'][take], key_only['ls_id']]
        raw_rows = np.r_[matched['row'][take], key_only['row']]
        exact = np.r_[matched['exact'][take], np.ones(len(key_only['row']), bool)]
        order = np.argsort(ids)
        src = REF / f'{name}_source_index.npz'
        extra = ('binary_flag', 'binary_possibility') if name == 'specdis' else ()
        archive = columns(verified_input(src, source_receipt, rec1[src.name]), SPECTRAL + extra)
        rows = raw_rows[order]
        result[name] = {key: val[rows] for key, val in archive.items()}
        result[name].update(ls_id=ids[order], raw_row=rows, verified_gaia_key=exact[order])
    return result, sha(source_receipt), sha(match_receipt), sha(positionless)


def fill(target_rows, lookup, values, name, dtype, missing, output):
    result = np.full(len(target_rows), missing, dtype=dtype)
    valid = lookup >= 0
    result[valid] = values[lookup[valid]]
    output[name] = result


def bind_shard(path, gaia, spectra, old_ids, fields, external):
    p = columns(path, SAMPLE_KEYS)
    ids = p['ls_id']
    gi = index(gaia['ls_id'], ids)
    si = {name: index(q['ls_id'], ids) for name, q in spectra.items()}
    any_ref = (gi >= 0) | np.logical_or.reduce([row >= 0 for row in si.values()])
    used = np.flatnonzero(any_ref)
    p, gi, si = {k: v[used] for k, v in p.items()}, gi[used], {k: v[used] for k, v in si.items()}
    if not np.all(p['TYPE'] == b'PSF'):
        raise ValueError(f'Untyped source in {path}')
    ids = p['ls_id']
    positions = unit(p['RA'], p['DEC'])
    known = np.isin(ids, external)
    for ra, dec, radius in fields:
        length = 2 * np.sin(np.deg2rad(radius) / 2)
        known |= np.linalg.norm(positions - unit(ra, dec), axis=1) <= length
    p['identity'] = np.where(p['source_id'] > 0, p['source_id'], -ids)
    p['history_training_or_calibration'] = np.isin(p['identity'], old_ids) | np.isin(-ids, old_ids)
    p['reference_role'] = np.where(known, 4, p['sky_role']).astype('u1')
    p['external_system_or_deep_field'] = known
    for key in DENSE_GAIA[1:]:
        dtype = gaia[key].dtype
        fill(used, gi, gaia[key], 'gaia_' + key, dtype, False if dtype.kind == 'b' else np.nan, p)
    for name, q in spectra.items():
        for key, val in q.items():
            if key == 'ls_id':
                continue
            missing = {'b': False, 'f': np.nan, 'i': -1}.get(val.dtype.kind, 0)
            fill(used, si[name], val, f'{name}_{key}', val.dtype, missing, p)
        distance = p[f'{name}_distance_kpc']
        p[f'{name}_mu'] = np.full(len(distance), np.nan, 'f4')
        good = np.isfinite(distance) & (distance > 0)
        p[f'{name}_mu'][good] = 10 + 5 * np.log10(distance[good])
    # Distance-label eligibility is independent of whether a class label exists.
    source_sp = ~p['specdis_parameter_quality'] & p['spdist_parameter_quality']
    p['feh'] = np.where(source_sp, p['spdist_feh'], p['specdis_feh'])
    p['logg'] = np.where(source_sp, p['spdist_logg'], p['specdis_logg'])
    p['logg_error'] = np.where(source_sp, p['spdist_logg_err'], p['specdis_logg_err'])
    p['feh_error'] = np.where(source_sp, p['spdist_feh_err'], p['specdis_feh_err'])
    use_label = p['specdis_parameter_quality'] | p['spdist_parameter_quality']
    g = p['logg']
    p['class_label'] = np.where(use_label, np.select([g >= 4., g < 3.5], [0, 1], default=2), -1).astype('i1')
    for field in ('feh', 'logg', 'logg_error', 'feh_error'):
        p[field] = np.where(use_label, p[field], np.nan).astype('f4')
    p['candidate_specdis'] = si['specdis'] >= 0
    p['candidate_spdist'] = si['spdist'] >= 0
    p['candidate_gaia'] = gi >= 0
    return p


def calibrate_labels(parts):
    offsets = {'gaia': 0.}
    rows = []
    rng = np.random.default_rng(CFG['train_seed'])
    for name in CHANNELS[1:]:
        residual, block, north = [], [], []
        for p in parts:
            use = (p['reference_role'] == 0) & p['gaia_geometry_quality'] & p[f'{name}_qualified']
            residual.append(p['gaia_mu'][use] - p[f'{name}_mu'][use])
            block.append(p['sky_block'][use])
            north.append(p['north'][use])
        r, b, n = (np.concatenate(p) for p in (residual, block, north))
        blocks = np.unique(b)
        accepted = len(r) >= C['spectroscopy']['anchor_minimum_common_sources'] and len(blocks) >= C['spectroscopy']['anchor_minimum_blocks']
        offsets[name] = float(np.median(r)) if accepted else 0.
        boot = np.empty(0)
        if accepted:
            groups = [r[b == pixel] for pixel in blocks]
            boot = np.asarray([np.median(np.concatenate([groups[k] for k in rng.integers(len(groups), size=len(groups))])) for _ in range(256)])
        rows.append(dict(source=name, geographic_blocks=len(blocks), matched_geometry=len(r), north=int(n.sum()), south=int((~n).sum()),
                         additive_mu=offsets[name], applied=accepted, q16=float(np.quantile(boot, .16)) if accepted else None,
                         q84=float(np.quantile(boot, .84)) if accepted else None,
                         residual_nmad=1.4826 * float(np.median(np.abs(r - np.median(r)))) if len(r) else None))
    return offsets, rows


def selected_labels(table, offsets):
    code = np.full(len(table['ls_id']), -1, 'i1')
    center = np.full(len(code), np.nan, 'f4')
    uncertainty = center.copy()
    for name in C['spectroscopy']['primary_order']:
        flag = 'geometry_quality' if name == 'gaia' else 'qualified'
        take = (code < 0) & table[f'{name}_{flag}']
        code[take] = CHANNELS.index(name)
        center[take] = table[f'{name}_mu'][take] + offsets[name]
        uncertainty[take] = table[f'{name}_sigma_mu'][take]
    return code, center, uncertainty


def strata(p, mg):
    m = p['common_mag0']
    z = [p['north'], p['label_source'], p['class_label'], np.digitize(p['common_observed_r'], CFG['group_r_edges']),
         np.digitize(m[:, 0] - m[:, 1], CFG['group_gr_edges']), np.digitize(m[:, 1] - m[:, 2], CFG['group_rz_edges']),
         np.digitize(mg, CFG['group_Mg_edges']), np.digitize(p['feh'], CFG['group_FeH_edges'])]
    _, inv, counts = np.unique(np.column_stack(z), axis=0, return_counts=True, return_inverse=True)
    return inv, counts


def allocation(counts, target, floor):
    reserve = np.minimum(counts, floor)
    if reserve.sum() > target:
        while reserve.sum() > target and floor > 1:
            floor //= 2
            reserve = np.minimum(counts, floor)
    if reserve.sum() > target:
        raise ValueError('Training budget cannot represent all occupied luminosity strata')
    extra = counts - reserve
    if extra.sum() == 0:
        return reserve
    pieces = extra * ((target - reserve.sum()) / extra.sum())
    allocate = np.floor(pieces).astype(int)
    left = target - (reserve + allocate).sum()
    i = np.argsort(allocate - pieces, kind='stable')[:left]
    allocate[i] += 1
    result = reserve + allocate
    if result.sum() != target or np.any(result <= 0) or np.any(result > counts):
        raise ValueError('Training allocation violates registered sample size/support')
    return result


def choose_rosters(p):
    y = p['common_mag0'][:, 0] - p['label_mu']
    group, counts = strata(p, y)
    rank = hash_ids(p['identity'].astype('u8') + np.uint64(CFG['train_seed']))
    order = np.lexsort((p['ls_id'], rank, group))
    r = np.empty(len(y), int)
    r[order] = np.arange(len(y)) - np.r_[0, np.cumsum(counts)[:-1]][group[order]]
    big = allocation(counts, min(len(y), CFG['full_limit_eligible_for_direct_fit']), CFG['minimum_per_stratum_if_compressed'])
    small = np.minimum(big, np.maximum(np.ceil(big * CFG['representative_fraction']).astype(int),
                                       CFG['representative_minimum_per_stratum']))
    if np.array_equal(small, big):
        raise ValueError('Representative and full training designs coincide')
    return {name: (r < wanted[group], wanted[group] / counts[group]) for name, wanted in ((SMALL, small), (LARGE, big))}


def run():
    DEST.mkdir(parents=True, exist_ok=True)
    references = DEST / 'registry'
    references.mkdir(exist_ok=True)
    roster = SAMPLE / 'partitions.json'
    gaia, g_hash = gaia_payload()
    spectra, s_hash, m_hash, k_hash = spec_payload()
    historic, h_hash = historical_ids()
    fields, members, system_hash = external_fields()
    inputs = dict(sample=sha(roster), gaia=g_hash, spectra=s_hash, matches=m_hash, added_positionless_keys=k_hash, system=system_hash,
                  config=sha(CONFIG), code=sha(Path(__file__)), **h_hash)
    receipts, calibration = [], []
    sample_records = json.loads(roster.read_text())
    for summary in sample_records:
        path = Path(summary['path'])
        if not summary['counts']['sample']:
            continue
        if sha(path) != summary['sha256']:
            raise ValueError(f'Sample input changed: {path}')
        p = bind_shard(path, gaia, spectra, historic, fields, members)
        dest = references / f'{path.parent.name}.npz'
        atomic_npz(dest, **p)
        receipts.append(dict(path=str(dest), n=len(p['ls_id']), sha256=sha(dest), source_sha256=summary['sha256']))
        columns_cal = ('reference_role', 'gaia_mu', 'gaia_geometry_quality', 'sky_block', 'north',
                       'specdis_mu', 'spdist_mu', 'specdis_qualified', 'spdist_qualified')
        take = p['reference_role'] == 0
        calibration.append({k: p[k][take] for k in columns_cal})
    del gaia, spectra
    offsets, scales = calibrate_labels(calibration)
    csv_rows(DEST / 'scale_anchors.csv', scales)
    save_json(DEST / 'scales.json', dict(offset_mu=offsets, channels=CHANNELS, anchors=scales, binding=inputs))
    del calibration
    training = []
    for receipt in receipts:
        with np.load(receipt['path'], allow_pickle=False) as data:
            p = {k: data[k] for k in data.files}
        p['label_source'], p['label_mu'], p['label_sigma_mu'] = selected_labels(p, offsets)
        use = (p['reference_role'] == 1) & (p['label_source'] >= 0)
        training.append({k: v[use] for k, v in p.items() if k in (
            'ls_id', 'identity', 'source_id', 'TYPE', 'common_mag0', 'common_observed_r', 'class_label', 'feh', 'logg',
            'north', 'label_source', 'label_mu', 'label_sigma_mu', 'sky_block', 'reference_role')})
    t = {k: np.concatenate([part[k] for part in training]) for k in training[0]}
    if len(np.unique(t['identity'])) != len(t['identity']) or not np.all(t['TYPE'] == b'PSF'):
        raise ValueError('The joint training pool is not one source per verified PSF')
    outputs = {}
    for name, (keep, probability) in choose_rosters(t).items():
        p = DEST / f'{name}.npz'
        atomic_npz(p, **{k: v[keep] for k, v in t.items()}, inclusion_probability=probability[keep],
                   reference_weight=1 / probability[keep])
        counts = np.bincount(t['label_source'][keep], minlength=len(CHANNELS))
        outputs[name] = dict(n=int(keep.sum()), training_by_channel=dict(zip(CHANNELS, counts)),
                             inverse_probability_total=float(np.sum(1 / probability[keep])), sha256=sha(p))
    save_json(DEST / 'registry.json', receipts)
    result = dict(binding=inputs, reference_matches=sum(row['n'] for row in receipts), full_training_eligible=len(t['ls_id']),
                  scales=sha(DEST / 'scales.json'), registration_sha256=sha(DEST / 'registry.json'), training=outputs)
    save_json(DEST / 'complete.json', result)
    print(result, flush=True)


def audit_rosters():
    receipt = DEST / 'complete.json'
    frozen = json.loads(receipt.read_text())
    columns_to_read = ('TYPE', 'identity', 'north', 'label_source', 'class_label', 'common_observed_r',
                       'common_mag0', 'label_mu', 'feh', 'reference_weight')
    dims = ('north', 'label_source', 'class_label', 'r_bin', 'gr_bin', 'rz_bin', 'absolute_g_bin', 'feh_bin')
    rosters = {}
    for name in (SMALL, LARGE):
        expected = frozen['training'][name]
        path = verified_input(DEST / f'{name}.npz', receipt, expected['sha256'])
        p = columns(path, columns_to_read)
        if not np.all(p['TYPE'] == b'PSF') or len(p['identity']) != expected['n']:
            raise ValueError(f'Invalid typed training roster: {name}')
        g, r, z = p['common_mag0'].T
        coordinates = np.column_stack((p['north'], p['label_source'], p['class_label'],
            np.digitize(p['common_observed_r'], CFG['group_r_edges']),
            np.digitize(g-r, CFG['group_gr_edges']), np.digitize(r-z, CFG['group_rz_edges']),
            np.digitize(g-p['label_mu'], CFG['group_Mg_edges']), np.digitize(p['feh'], CFG['group_FeH_edges'])))
        cell, inverse, n = np.unique(coordinates, axis=0, return_inverse=True, return_counts=True)
        w = p['reference_weight']
        total = np.bincount(inverse, weights=w)
        ess = total**2 / np.bincount(inverse, weights=w*w)
        rosters[name] = (p['identity'], cell, n, total, ess)
    s, a, m, u, e = rosters[SMALL]
    l, b, n, v, f = rosters[LARGE]
    np.testing.assert_array_equal(a, b)
    np.testing.assert_allclose(u, v, rtol=1e-10, atol=1e-8)
    np.testing.assert_allclose(u, np.rint(u), rtol=1e-10, atol=1e-8)
    if len(np.setdiff1d(s, l)) or int(np.rint(u).sum()) != frozen['full_training_eligible']:
        raise ValueError('The rosters did not recover the same complete training support')
    table = DEST / 'luminosity_support.csv'
    csv_rows(table, (dict(zip(dims, map(int, tag)), eligible=int(round(total)), small=int(ns), large=int(nl),
                          ess_small=float(es), ess_large=float(el))
                     for tag, total, ns, nl, es, el in zip(a, u, m, n, e, f)))
    ratios = dict(small=int(m.sum()), large=int(n.sum()), eligible=int(np.rint(u).sum()))
    record = dict(training_receipt=sha(receipt), occupied_cells=len(a), both_designs_recover_same_counts=True,
                  totals=ratios, table_sha256=sha(table))
    save_json(DEST / 'luminosity_support.json', record)
    print(record, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('register', 'audit'), nargs='?', default='register')
    args = parser.parse_args()
    require_compute()
    (audit_rosters if args.stage == 'audit' else run)()
