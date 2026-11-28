#!/usr/bin/env python3
"""Match DR11 same-star measurements and freeze the common photometric scale."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from functools import lru_cache
import json
from pathlib import Path

import healpy as hp
import numpy as np
from scipy.spatial import cKDTree

from photdis.stage1 import galactic, hash_ids, require_compute, tile_bounds
from photdis.unified_photometry import (fit_transform, intrinsic_scatter, magnitude_error, magnitudes,
                                       observed_r, paired_measurement_covariance, to_common)
from unified_sample_scan import BANDS, C, CONFIG, OUT, inventory, pilot
from v2_0_common import ROOT, atomic_npz, csv_rows, save_json, sha

KEYS = ('TYPE', 'ls_id', 'source_id', 'RA', 'DEC', 'flux', 'flux_ivar', 'mw_transmission', 'EBV', 'b')
ROLES = ('calibration', 'training', 'model_selection', 'final')
ROLE_CONFIG = ROOT / 'configs/unified_sky_roles_20261127.json'
IDENTITY = dict(C['identity'], **json.loads(ROLE_CONFIG.read_text()))
CAL = C['passband']
PUBLISHED = np.column_stack((CAL['published_offset'], CAL['published_color_coefficient']))
DEST = OUT / 'calibration'


def role_at(ra, dec):
    block = hp.ang2pix(IDENTITY['role_nside'], ra, dec, nest=True, lonlat=True)
    cuts = np.cumsum([IDENTITY['role_percentages'][role] for role in ROLES])
    role = np.searchsorted(cuts, hash_ids(np.atleast_1d(block) + IDENTITY['role_salt']) % 100, side='right')
    return block, role.astype('u1')


def unit(ra, dec):
    return hp.ang2vec(ra, dec, lonlat=True)


def chord(arcsec):
    return 2 * np.sin(np.deg2rad(arcsec / 3600.) / 2)


def nearby_bounds(north, south):
    ra1, dec1, ra2, dec2 = north
    lo, bottom, hi, top = south
    radius_deg = IDENTITY['gaia_pair_radius_arcsec'] / 3600
    if dec2 + radius_deg < bottom or top + radius_deg < dec1:
        return False
    margin = radius_deg / max(np.cos(np.deg2rad(max(abs(dec1), abs(dec2), abs(top), abs(bottom)))), 1e-7)
    return any(ra1 - margin <= hi + offset and lo + offset <= ra2 + margin for offset in (-360, 0, 360))


@lru_cache(maxsize=8)
def load_photo(path):
    with np.load(path, allow_pickle=False) as data:
        if not data.files:
            return None
        result = {key: data[key] for key in KEYS}
    if not np.all(result['TYPE'] == b'PSF'):
        raise ValueError(f'Match input lacks verified native PSF: {path}')
    return result


def native_cache(source):
    return OUT / 'native' / f"{source['side']}_{Path(source['path']).stem}" / 'photometry.npz'


def candidate_pairs(north, south):
    a, b = unit(north['RA'], north['DEC']), unit(south['RA'], south['DEC'])
    found = cKDTree(a).sparse_distance_matrix(cKDTree(b), chord(IDENTITY['gaia_pair_radius_arcsec']), output_type='coo_matrix')
    i, j = found.row, found.col
    ni, si = north['source_id'][i], south['source_id'][j]
    same_gaia = (ni > 0) & (ni == si)
    close = found.data <= chord(IDENTITY['unique_position_radius_arcsec'])
    compatible = (ni <= 0) | (si <= 0) | same_gaia
    take = same_gaia | (close & compatible)
    return i[take], j[take], same_gaia[take], found.data[take], int((close & ~compatible).sum())


def pair_job(task):
    source, neighbours = task
    north = load_photo(native_cache(source))
    pieces = []
    conflicts = 0
    if north is None:
        return pieces, conflicts
    for other in neighbours:
        south = load_photo(native_cache(other))
        if south is None:
            continue
        i, j, same, separation, incompatible = candidate_pairs(north, south)
        if len(i):
            record = dict(same_gaia=same, separation=separation)
            for key in KEYS:
                record[f'north_{key}'] = north[key][i]
                record[f'south_{key}'] = south[key][j]
            pieces.append(record)
        conflicts += incompatible
    return pieces, conflicts


def unique_edges(north_id, south_id, same_gaia):
    def unique(ids):
        _, inv, counts = np.unique(ids, return_inverse=True, return_counts=True)
        return counts[inv] == 1

    first = np.flatnonzero(same_gaia)
    # An ambiguous same-Gaia counterpart cannot fall through to a position match.
    remaining = ~same_gaia & ~np.isin(north_id, north_id[first]) & ~np.isin(south_id, south_id[first])
    second = np.flatnonzero(remaining)
    return np.concatenate([idx[unique(north_id[idx]) & unique(south_id[idx])] for idx in (first, second)])


def match_sweeps(sources, workers):
    south = [(source, tile_bounds(source['path'])) for source in sources if source['side'] == 'south']
    tasks = []
    for source in sources:
        if source['side'] != 'north':
            continue
        bounds = tile_bounds(source['path'])
        neighbours = [other for other, bb in south if nearby_bounds(bounds, bb)]
        if neighbours:
            tasks.append((source, neighbours))
    pieces, conflicts = [], 0
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for matched, incompatible in pool.map(pair_job, tasks):
            pieces.extend(matched)
            conflicts += incompatible
    if not pieces:
        raise ValueError('No quality-qualified DR11 overlap candidates')
    pairs = {key: np.concatenate([part[key] for part in pieces]) for key in pieces[0]}
    chosen = unique_edges(pairs['north_ls_id'], pairs['south_ls_id'], pairs['same_gaia'])
    result = {key: value[chosen] for key, value in pairs.items()}
    xyz = unit(result['north_RA'], result['north_DEC']) + unit(result['south_RA'], result['south_DEC'])
    ra, dec = hp.vec2ang(xyz, lonlat=True)
    result['RA'], result['DEC'] = ra, dec
    result['north_owner'] = (dec >= IDENTITY['north_boundary_dec_deg']) & (galactic(ra, dec)[1] > 0)
    result['block'], result['role'] = role_at(ra, dec)
    return result, dict(candidates=len(pairs['north_ls_id']), paired=len(chosen), incompatible_gaia=conflicts,
                        candidate_pairs_without_unique_assignment=len(pairs['north_ls_id']) - len(chosen), matched_tiles=len(tasks))


def paired_magnitudes(pairs, side):
    return (magnitudes(pairs[f'{side}_flux'], pairs[f'{side}_mw_transmission']),
            magnitude_error(pairs[f'{side}_flux'], pairs[f'{side}_flux_ivar']))


def residual_rows(pairs, north, south, parameters, mask):
    residual = south - to_common(north, parameters)
    r = observed_r(south, pairs['south_mw_transmission'])
    colour = south[:, 0] - south[:, 1]
    for role in (0, 2, 3):
        for axis, values, limits in (
            ('observed_r', r, [-np.inf, 16, 18, 20, 21, 22, 23]),
            ('g_minus_r', colour, [-np.inf, 0, .5, 1, 1.5, 2, np.inf]),
            ('ebv', pairs['south_EBV'], [0, .03, .06, .1]),
            ('latitude', pairs['south_b'], [-90, -30, 0, 30, 60, 90]),
        ):
            for lo, hi in zip(limits[:-1], limits[1:]):
                take = mask & (pairs['role'] == role) & (values >= lo) & (values < hi)
                for name, sample in zip((*BANDS, 'G-R', 'R-Z'), (*residual.T, residual[:, 0] - residual[:, 1], residual[:, 1] - residual[:, 2])):
                    data = sample[take]
                    center = np.median(data) if len(data) else np.nan
                    yield dict(role=ROLES[role], axis=axis, low=lo, high=hi, band=name, n=len(data),
                               median=center, nmad=1.4826 * np.median(abs(data - center)) if len(data) else np.nan)


def run(stage, workers):
    sources = inventory()
    sources = pilot(sources) if stage == 'pilot' else sources
    destination = DEST / stage
    marker = destination / 'complete.json'
    binding = dict(config=sha(CONFIG), code=sha(Path(__file__)), math=sha(Path(fit_transform.__code__.co_filename)),
                   inventory=sha(OUT / 'sweeps.json'), roles=sha(ROLE_CONFIG))
    if marker.exists():
        result = json.loads(marker.read_text())
        if result['binding'] != binding or any(sha(destination / p) != h for p, h in result['outputs'].items()):
            raise ValueError(f'Invalid overlap receipt: {marker}')
        return
    pairs, counts = match_sweeps(sources, workers)
    north, en = paired_magnitudes(pairs, 'north')
    south, es = paired_magnitudes(pairs, 'south')
    north_tr, south_tr = pairs['north_mw_transmission'], pairs['south_mw_transmission']
    r_s = observed_r(south, south_tr)
    bright = (r_s < 22) & (observed_r(to_common(north, PUBLISHED), north_tr) < 22)
    snr = CAL['fit_min_snr_each_band_both_sides']
    high_quality = (en <= (2.5 / np.log(10)) / snr).all(axis=1) & (es <= (2.5 / np.log(10)) / snr).all(axis=1)
    calibration = (pairs['role'] == 0) & bright & high_quality
    destination.mkdir(parents=True, exist_ok=True)
    output = destination / 'pairs.npz'
    pairs['fit_qualified'] = calibration
    atomic_npz(output, **pairs)
    outputs = {output.name: sha(output)}
    if stage == 'fit':
        parameters, covariance = fit_transform(north[calibration], south[calibration], en[calibration], es[calibration], pairs['block'][calibration])
        r_n = observed_r(to_common(north, parameters), north_tr)
        if np.any(calibration & (np.where(pairs['north_owner'], r_n, r_s) >= 23)):
            raise ValueError('A calibration source falls outside the frozen common magnitude limit')
        good = (r_n < 23) & (r_s < 23)
        ep = paired_measurement_covariance(en[calibration], es[calibration], parameters[:, 1])
        intrinsic, nmad, core, excess = intrinsic_scatter(south[calibration] - to_common(north[calibration], parameters), ep)
        model = destination / 'transform.npz'
        atomic_npz(model, parameters=parameters, parameter_covariance=covariance,
                   intrinsic_covariance=intrinsic, raw_excess=excess, calibration_nmad=nmad,
                   published_parameters=PUBLISHED)
        outputs[model.name] = sha(model)
        # Final residual outcomes are evaluated only after the final QRF freeze.
        report = destination / 'development_residuals.csv'
        csv_rows(report, list(residual_rows(pairs, north, south, parameters, good & (pairs['role'] != 3))))
        outputs[report.name] = sha(report)
        counts.update(calibration=int(calibration.sum()), calibration_intrinsic_core=int(core.sum()),
                      calibration_sky_blocks=len(np.unique(pairs['block'][calibration])))
    for role, name in enumerate(ROLES):
        counts[f'{name}_paired'] = int(np.sum(pairs['role'] == role))
    save_json(marker, dict(binding=binding, counts=counts, outputs=outputs))
    print(json.dumps(counts), flush=True)


def validate(population=False, workers=1):
    from unified_sample_model import DEST as MODEL
    from unified_sample_references import columns, verified_input
    from unified_sample_systems import pull_sample

    source = DEST / 'fit' / 'complete.json'
    evidence = json.loads(source.read_text())
    freeze = MODEL / 'freeze.json'
    adopted = json.loads(freeze.read_text())
    transform = DEST / 'fit' / 'transform.npz'
    parameters = columns(verified_input(transform, source, adopted['transform_sha256']), ('parameters',))['parameters']
    archive = DEST / 'fit' / 'pairs.npz'
    verified_input(archive, source, evidence['outputs'][archive.name])
    with np.load(archive, allow_pickle=False) as data:
        take = data['role'] == 3
        keys = ('block', 'role', 'north_owner', 'north_ls_id', 'south_ls_id', 'south_EBV', 'south_b')
        typed = tuple(f'{side}_{key}' for side in ('north', 'south')
                      for key in ('TYPE', 'flux', 'flux_ivar', 'mw_transmission'))
        p = {key: data[key][take] for key in (*keys, *typed)}
    north, _ = paired_magnitudes(p, 'north')
    south, _ = paired_magnitudes(p, 'south')
    calibrated = to_common(north, parameters)
    nr = observed_r(calibrated, p['north_mw_transmission'])
    sr = observed_r(south, p['south_mw_transmission'])
    eligible = (nr < 23) & (sr < 23)
    if not np.all((p['north_TYPE'] == b'PSF') & (p['south_TYPE'] == b'PSF')):
        raise ValueError('Final same-star photometry requires native PSF on both sides')
    ids = np.where(p['north_owner'], p['north_ls_id'], p['south_ls_id'])
    photo, sample = pull_sample(dict(ls_id=ids[eligible]))
    retained = np.isin(ids, photo['ls_id'])
    if population:
        validate_populations(p, ids, sr, retained, south-calibrated, freeze, sample, workers)
        return
    destination = DEST / 'validation'
    destination.mkdir(parents=True, exist_ok=True)
    output, blocks = destination / 'final_photometric_residuals.csv', destination / 'sky_block_medians.csv'
    csv_rows(output, (r for r in residual_rows(p, north, south, parameters, retained) if r['role'] == 'final'))
    residual = south - calibrated
    rows = []
    for block in np.unique(p['block'][retained]):
        group = retained & (p['block'] == block)
        for lo, hi in zip((-np.inf, 16, 18, 20, 21, 22), (16, 18, 20, 21, 22, 23)):
            use = group & (sr >= lo) & (sr < hi)
            if use.any():
                for band, value in zip(BANDS, np.median(residual[use], axis=0)):
                    rows.append(dict(block=int(block), band=band, lower=lo, upper=hi, n=int(use.sum()), median=float(value)))
    csv_rows(blocks, rows)
    result = dict(sample=sample, calibration=sha(source), frozen_model=sha(freeze), pairs=int(retained.sum()),
                  sky_blocks=len(np.unique(p['block'][retained])),
                  outputs={x.name: sha(x) for x in (output, blocks)})
    save_json(destination / 'complete.json', result)
    print(result, flush=True)


def validate_populations(pairs, ids, observed_r, retained, residual, freeze, sample, workers):
    import joblib

    from unified_sample_model import DEST as MODEL, R_BOUNDS, development_systems, model_inputs, predict_batches
    from unified_sample_references import verified_input
    from unified_sample_training_pool import CHANNELS, index, spec_payload

    registration = json.loads(freeze.read_text())
    model_path = MODEL / f"{registration['selected']}.joblib"
    model = joblib.load(verified_input(model_path, freeze, registration['adopted_model_sha256']))
    transform, digest = model_inputs()
    if digest != registration['transform_sha256']:
        raise ValueError('Population seam estimate must use the frozen passband transform')
    spectra, source, matches, positionless = spec_payload()

    def population_labels(source_ids):
        gravity = np.full(len(source_ids), np.nan)
        feh = gravity.copy()
        for channel in CHANNELS[1:]:
            c = spectra[channel]
            i = index(c['ls_id'], source_ids)
            use = (i >= 0) & ~np.isfinite(gravity) & c['parameter_quality'][i]
            gravity[use] = c['logg'][i[use]]
            feh[use] = c['feh'][i[use]]
        return np.select([(gravity >= 4.) & (feh < -1.5), gravity >= 4., gravity < 3.5, np.isfinite(gravity)],
                         ['Metal-poor dwarf', 'Other dwarf', 'Evolved', 'Intermediate gravity'], default='Unclassified')

    _, members = development_systems(transform, overlap_role=3, get_sequence=False)
    n = len(members['north']['ls_id'])
    if not n:
        raise ValueError('No paired distance validation sources')
    forecasts = {side: predict_batches(model, t, transform, workers) for side, t in members.items()}
    j, ni, si = np.intersect1d(forecasts['north']['index'], forecasts['south']['index'], return_indices=True)
    nmu, smu = forecasts['north']['mu'][ni, 2], forecasts['south']['mu'][si, 2]
    r_distance, id_distance = (members['north'][k][j] for k in ('r', 'ls_id'))
    order = np.argsort(ids)
    ix = order[np.searchsorted(ids[order], id_distance)]
    np.testing.assert_array_equal(ids[ix], id_distance)
    distance_block = pairs['block'][ix]
    original_seam = OUT / 'validation' / 'independent_distance_seam.csv'
    delta_distance = nmu-smu
    with original_seam.open() as stream:
        for row in csv.DictReader(stream):
            use = (r_distance >= float(row['r_lower'])) & (r_distance < float(row['r_upper']))
            if int(use.sum()) != int(row['n']):
                raise ValueError('The repeated seam calculation changed source support')
            np.testing.assert_allclose(np.median(delta_distance[use]), float(row['median_mu_seam']), rtol=0, atol=1e-10)
    phot_labels = population_labels(ids[retained])
    dist_labels = population_labels(id_distance)
    rows = []
    for context, r, values, labels, block, bands in (
            ('South minus transformed north', observed_r[retained], residual[retained], phot_labels, pairs['block'][retained], BANDS),
            ('North minus south distance modulus', r_distance, delta_distance[:, None], dist_labels, distance_block, ('mu',))):
        for name in np.unique(labels):
            for lo, hi in zip(R_BOUNDS[:-1], R_BOUNDS[1:]):
                use = (labels == name) & (r >= lo) & (r < hi)
                unique_blocks = np.unique(block[use])
                for i, band in enumerate(bands):
                    item = dict(measurement=context, population=name, band=band, lower=lo, upper=hi, n=int(use.sum()),
                                sky_blocks=len(unique_blocks))
                    if use.any():
                        delta = values[use, i]
                        mid = np.median(delta)
                        block_medians = [np.median(values[use & (block == k), i]) for k in unique_blocks]
                        item.update(median=float(mid), nmad=float(1.4826*np.median(abs(delta-mid))),
                                    min_block_median=float(min(block_medians)), max_block_median=float(max(block_medians)))
                    rows.append(item)
    dest = DEST / 'validation'
    output = dest / 'population_residuals.csv'
    csv_rows(output, rows)
    receipt = dict(sample=sample, freeze=sha(freeze), measured_seam=sha(original_seam), code=sha(Path(__file__)),
                   matched_sources=source, matched_positions=matches, key_additions=positionless,
                   photometric_pairs=int(retained.sum()), distance_pairs_requested=n, distance_pdf_pairs=len(j),
                   class_photometry_counts=dict(zip(*np.unique(phot_labels, return_counts=True))),
                   class_distance_counts=dict(zip(*np.unique(dist_labels, return_counts=True))), table_sha256=sha(output))
    save_json(dest / 'population_residuals.json', receipt)
    print(receipt, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('pilot', 'fit', 'validation', 'population-validation'))
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    require_compute()
    if args.stage in ('validation', 'population-validation'):
        validate(args.stage == 'population-validation', args.workers)
    else:
        run(args.stage, args.workers)
