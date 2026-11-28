#!/usr/bin/env python3
"""Build source-aligned, source-specific Gaia and DESI reference registries."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from photdis.gaia import SOURCE_ID_HEALPIX_FACTOR, derive_gaia_labels, join_gaia
from photdis.reference_v1_4 import pair_keys, unique_join
from photdis.spectroscopy import desi_quality_mask, normalize_source_ids
from photdis.stage1 import require_compute, tile_bounds
from unified_sample_calibration import chord, unique_edges, unit
from unified_sample_catalogue import DEST as SAMPLE
from unified_sample_scan import DATA_ROOT, OUT
from v2_0_common import ROOT, atomic_npz, save_json, sha

CONFIG = ROOT / 'configs/unified_reference_20261127.json'
C = json.loads(CONFIG.read_text())
DEST = OUT / 'references'
OLD = DATA_ROOT / 'baseline_v1_4'
VAC = DATA_ROOT / 'v3_6/vac_distances'
GAIA_ROOT = Path(C['gaia']['root'])
CHANNELS = ('gaia', 'specdis', 'spdist')
MWS_FIELDS = ('source_id', 'ra', 'dec') + tuple('rvs_' + key for key in (
    'targetid', 'rr_spectype', 'rvs_warn', 'success', 'sn_r', 'primary', 'vsini',
    'teff', 'logg', 'feh', 'teff_err', 'logg_err', 'feh_err'))
VAC_FIELDS = ('source_id', 'targetid', 'reference_ra', 'reference_dec', 'distance_kpc', 'sigma_mu', 'historical_quality',
              'finite_distance', 'usable_uncertainty')


def columns(path, keys):
    with np.load(path, allow_pickle=False) as data:
        return {key: data[key] for key in keys}


def verified_input(path, receipt, expected):
    if sha(path) != expected:
        raise ValueError(f'Photdis reference archive differs from {receipt}: {path}')
    return path


def prepare_spectra():
    marker = DEST / 'spectra_sources.json'
    if marker.exists():
        saved = json.loads(marker.read_text())
        if saved['configuration'] != sha(CONFIG) or saved['code'] != sha(Path(__file__)):
            raise ValueError(f'Existing spectral source freeze uses another configuration: {marker}')
        for name, digest in saved['outputs'].items():
            verified_input(DEST / name, marker, digest)
        return
    parent = OLD / 'sources.json'
    raw = verified_input(OLD / 'sources.npz', parent, json.loads(parent.read_text())['source_sha256'])
    mws = columns(raw, MWS_FIELDS)
    mws['source_id'] = normalize_source_ids(mws['source_id'], desi=True)
    # Prefer the declared primary visit and preserve its raw source row.
    spec = {name.removeprefix('rvs_'): value for name, value in mws.items() if name.startswith('rvs_')}
    row = np.flatnonzero(np.asarray(spec['primary'], dtype=bool) & (spec['targetid'] > 0))
    keys = pair_keys(spec['targetid'][row], mws['source_id'][row])
    visits = {key: spec[key][row] for key in spec}
    param_ok = desi_quality_mask(visits)
    results = {}
    bindings = dict(mws=sha(parent))
    for name in CHANNELS[1:]:
        path, receipt = VAC / name / 'vac.npz', VAC / name / 'complete.json'
        verified_input(path, receipt, json.loads(receipt.read_text())['outputs'][path.name])
        extra = ('binary_flag', 'binary_possibility') if name == 'specdis' else ('flag_good', 'qflag_input', 'teff_cor', 'logg_cor')
        cat = columns(path, VAC_FIELDS + extra)
        cat['source_id'] = normalize_source_ids(cat['source_id'], desi=True)
        source = unique_join(pair_keys(cat['targetid'], cat['source_id']), keys)
        unresolved = (source < 0) & (cat['targetid'] > 0)
        fallback = unique_join(cat['targetid'][unresolved], visits['targetid'])
        idx = np.flatnonzero(unresolved)[fallback >= 0]
        other = fallback[fallback >= 0]
        compatible = (mws['source_id'][row[other]] <= 0) | (cat['source_id'][idx] <= 0) | (cat['source_id'][idx] == mws['source_id'][row[other]])
        source[idx[compatible]] = other[compatible]
        match = source >= 0
        k = source[match]
        cat['rvs_index'] = np.full(len(source), -1, 'i8')
        cat['rvs_index'][match] = row[k]
        cat['parameter_quality'] = np.zeros(len(source), bool)
        cat['parameter_quality'][match] = param_ok[k]
        cat['spectral_stellar'] = np.zeros(len(source), bool)
        cat['spectral_stellar'][match] = np.char.strip(visits['rr_spectype'][k].astype('S8')) == b'STAR'
        for key in ('teff', 'logg', 'feh', 'teff_err', 'logg_err', 'feh_err', 'sn_r'):
            cat[key] = np.full(len(source), np.nan, 'f4')
            cat[key][match] = visits[key][k]
        for native_key, rvs_key in (('reference_ra', 'ra'), ('reference_dec', 'dec')):
            fill = match & ~np.isfinite(cat[native_key])
            cat[native_key][fill] = mws[rvs_key][row[source[fill]]]
        cat['qualified'] = (cat['historical_quality'] & cat['usable_uncertainty']
                            & np.isfinite(cat['sigma_mu']) & (cat['sigma_mu'] <= C['spectroscopy']['maximum_sigma_mu'])
                            & (~match | cat['spectral_stellar']))
        cat['valid_position'] = (np.isfinite(cat['reference_ra']) & np.isfinite(cat['reference_dec'])
                                 & (np.abs(cat['reference_dec']) <= 90))
        results[name] = cat
        bindings[name] = sha(receipt)
    for name, cat in results.items():
        path = DEST / f'{name}_source_index.npz'
        atomic_npz(path, **cat)
    counts = {name: dict(raw=len(cat['source_id']), with_position=int(cat['valid_position'].sum()),
                         qualified=int(cat['qualified'].sum()), with_rvs_primary=int((cat['rvs_index']>=0).sum()))
              for name, cat in results.items()}
    save_json(marker, dict(configuration=sha(CONFIG), code=sha(Path(__file__)), inputs=bindings, counts=counts,
              outputs={f'{name}_source_index.npz': sha(DEST / f'{name}_source_index.npz') for name in results}))
    print(json.dumps(counts), flush=True)


def gaia_tile(task):
    pixel, arrays = task
    output = DEST / 'gaia_tiles' / f'{pixel:05d}.npz'
    marker = output.with_suffix('.json')
    if marker.exists():
        record = json.loads(marker.read_text())
        if record['sha256'] != sha(output) or record['n'] != len(arrays['source_id']):
            raise ValueError(f'Invalid Gaia reference tile: {output}')
        return record
    gaia = join_gaia(arrays['source_id'], GAIA_ROOT)
    flag = derive_gaia_labels(gaia, anchor_snr_min=C['gaia']['minimum_geometry_snr'])
    g = gaia['gaia_match']
    ast = np.flatnonzero(g)
    nearby = np.zeros(len(g), bool)
    nearby[ast] = np.linalg.norm(unit(arrays['RA'][ast], arrays['DEC'][ast]) - unit(gaia['ra'][ast], gaia['dec'][ast]), axis=1) <= chord(C['identity']['verified_key_arcsec'])
    signed = nearby & flag['astro_quality'] & flag['zpt_valid'] & flag['finite_parallax'] & ~flag['contaminant_candidate']
    geom = signed & flag['anchor_astrometry'] & (gaia['non_single_star'] == 0)
    corr, err = flag['p_corr'].astype('f8'), gaia['parallax_error'].astype('f8')
    model_error = np.hypot(err, C['gaia']['geometry_systematic_mas'])
    geom &= corr >= C['gaia']['minimum_geometry_snr'] * model_error
    mu, sigma = np.full(len(g), np.nan, 'f4'), np.full(len(g), np.nan, 'f4')
    mu[geom] = 10 - 5 * np.log10(corr[geom])
    sigma[geom] = (5 / np.log(10)) * model_error[geom] / corr[geom]
    archive = {key: value[g] for key, value in arrays.items() if key in ('ls_id', 'source_id')}
    archive.update(TYPE=np.full(int(g.sum()), 'PSF', 'S3'), position_ok=nearby[g], signed_quality=signed[g],
                   geometry_quality=geom[g], parallax=gaia['parallax'][g], parallax_corrected=corr[g].astype('f4'),
                   parallax_error=err[g].astype('f4'), zpt=flag['zpt_mas'][g], mu=mu[g], sigma_mu=sigma[g],
                   gaia_g=gaia['phot_g_mean_mag'][g], bp_rp=gaia['bp_rp'][g], non_single_star=gaia['non_single_star'][g])
    output.parent.mkdir(parents=True, exist_ok=True)
    atomic_npz(output, **archive)
    path = GAIA_ROOT / f'healpix-{pixel:05d}.fits'
    source = path.stat() if path.exists() else None
    result = dict(n=len(g), matches=int(g.sum()), position_ok=int(nearby.sum()), signed=int(signed.sum()),
                  geometry=int(geom.sum()), negative_signed=int((signed & (corr < 0)).sum()),
                  missing_raw_tile=int(gaia['gaia_file_missing'].sum()), sha256=sha(output), pixel=pixel,
                  raw_file_bytes=None if source is None else source.st_size,
                  raw_file_mtime_ns=None if source is None else source.st_mtime_ns)
    save_json(marker, result)
    return result


def prepare_gaia(workers):
    state, roster = SAMPLE / 'complete.json', SAMPLE / 'partitions.json'
    if json.loads(state.read_text())['partitions_sha256'] != sha(roster):
        raise ValueError('Sample roster failed validation')
    bind = DEST / 'gaia_inputs.json'
    inputs = dict(sample=sha(state), config=sha(CONFIG), calculation=sha(Path(__file__)))
    if bind.exists() and json.loads(bind.read_text()) != inputs:
        raise ValueError('Gaia inputs changed since the tile receipts were created')
    if not bind.exists():
        save_json(bind, inputs)
    pieces = []
    for summary in json.loads(roster.read_text()):
        if not summary['counts']['sample']:
            continue
        p = columns(summary['path'], ('TYPE', 'source_id', 'ls_id', 'RA', 'DEC'))
        if not (p['TYPE'] == b'PSF').all():
            raise ValueError(f'Typed Gaia reference condition failed: {summary["path"]}')
        take = p['source_id'] > 0
        pieces.append({k: v[take] for k, v in p.items() if k != 'TYPE'})
    arrays = {k: np.concatenate([p[k] for p in pieces]) for k in pieces[0]}
    del pieces
    order = np.argsort(arrays['source_id'])
    keys = arrays['source_id'][order]
    if (np.diff(keys) <= 0).any():
        raise ValueError('More than one sample object owns a Gaia identity')
    pixel = keys // SOURCE_ID_HEALPIX_FACTOR
    cuts = np.r_[0, np.flatnonzero(np.diff(pixel)) + 1, len(pixel)]
    # Keep only a bounded number of future inputs in memory.
    jobs = ((int(pixel[lo]), {k: v[order[lo:hi]] for k, v in arrays.items()}) for lo, hi in zip(cuts[:-1], cuts[1:]))
    rows = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for result in pool.map(gaia_tile, jobs, chunksize=1):
            rows.append(result)
    if sum(row['n'] for row in rows) != len(keys):
        raise ValueError('Gaia tile outputs do not conserve the positive-ID sample')
    totals = {k: sum(row[k] for row in rows) for k in ('n', 'matches', 'position_ok', 'signed', 'geometry', 'negative_signed', 'missing_raw_tile')}
    save_json(DEST / 'gaia_sources.json', dict(binding=inputs, totals=totals, tiles=rows))
    print(json.dumps(totals), flush=True)


def spectral_edges(photo, reference, candidates):
    src = np.asarray(candidates)
    if src.dtype.kind == 'b':
        src = np.flatnonzero(src)
    src = src[reference['valid_position'][src]]
    if not len(src):
        return np.empty(0, 'i8'), np.empty(0, 'i8'), np.empty(0, bool), np.empty(0), 0
    a = unit(photo['RA'], photo['DEC'])
    b = unit(reference['reference_ra'][src], reference['reference_dec'][src])
    edges = cKDTree(a).sparse_distance_matrix(cKDTree(b), chord(C['identity']['verified_key_arcsec']), output_type='coo_matrix')
    i, j = edges.row, src[edges.col]
    p, q = photo['source_id'][i], reference['source_id'][j]
    exact = (p > 0) & (p == q)
    close = edges.data <= chord(C['identity']['position_only_arcsec'])
    compatible = (p <= 0) | (q <= 0) | exact
    take = exact | (close & compatible)
    return i[take], j[take], exact[take], edges.data[take], int((close & ~compatible).sum())


def spectra_part(summary, catalogs):
    photo = columns(summary['path'], ('ls_id', 'TYPE', 'source_id', 'RA', 'DEC'))
    if not np.all(photo['TYPE'] == b'PSF'):
        raise ValueError('Spectral matching requires native PSF evidence')
    bounds = tile_bounds(Path(summary['path']).parent.name.split('_', 1)[1] + '.fits')
    r0, d0, r1, d1 = bounds
    delta = C['identity']['verified_key_arcsec'] / 3600
    lo, hi = d0 - delta, d1 + delta
    margin = delta / max(np.cos(np.deg2rad(max(abs(lo), abs(hi)))), 1e-7)
    span = min(((r1-r0) % 360 or 360) + 2*margin, 360.)
    result, count = {}, {}
    for name, ref in catalogs.items():
        ends = np.searchsorted(ref['sorted_dec'], [lo, hi])
        candidates = ref['dec_order'][ends[0]:ends[1]]
        ra = ref['reference_ra'][candidates]
        candidates = candidates[((ra-r0+margin) % 360) <= span]
        i, j, exact, sep, conflict = spectral_edges(photo, ref, candidates)
        result[name] = dict(ls_id=photo['ls_id'][i], row=j, exact=exact, separation=sep)
        count[name] = conflict
    return result, count


def spectral_roster(workers):
    roster = SAMPLE / 'partitions.json'
    sources = DEST / 'spectra_sources.json'
    registration = json.loads(sources.read_text())
    cats = {}
    for name in CHANNELS[1:]:
        path = DEST / f'{name}_source_index.npz'
        if sha(path) != registration['outputs'][path.name]:
            raise ValueError(f'Spectral source index changed: {path}')
        cat = columns(path, ('source_id', 'reference_ra', 'reference_dec', 'valid_position'))
        order = np.argsort(cat['reference_dec'])
        cats[name] = dict(cat, sorted_dec=cat['reference_dec'][order], dec_order=order)
    records = {name: [] for name in cats}
    conflicts = dict.fromkeys(records, 0)
    tasks = (r for r in json.loads(roster.read_text()) if r['counts']['sample'])
    # Fork inherits two shared read-only archives instead of copying them for each tile.
    global _SPECTRAL_CATS
    _SPECTRAL_CATS = cats
    import multiprocessing as mp
    with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context('fork')) as pool:
        for result, conflict in pool.map(spectra_worker, tasks, chunksize=4):
            for name in cats:
                records[name].append(result[name])
                conflicts[name] += conflict[name]
    outputs, stats = {}, {}
    for name, record in records.items():
        merged = {key: np.concatenate([v[key] for v in record]) for key in record[0]}
        keep = unique_edges(merged['ls_id'], merged['row'], merged['exact'])
        path = DEST / f'{name}_all_matches.npz'
        atomic_npz(path, **merged, accepted=np.isin(np.arange(len(merged['row'])), keep),
                   TYPE=np.full(len(merged['row']), 'PSF', 'S3'))
        outputs[path.name] = sha(path)
        stats[name] = dict(candidates=len(merged['row']), unique=len(keep), conflicts=conflicts[name])
    save_json(DEST / 'spectra_matches.json', dict(outputs=outputs, counts=stats, sample=sha(roster), source_receipt=sha(sources)))
    print(json.dumps(stats), flush=True)


def spectra_worker(summary):
    return spectra_part(summary, _SPECTRAL_CATS)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('spectra_sources', 'gaia', 'spectra_matches'))
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    require_compute()
    DEST.mkdir(parents=True, exist_ok=True)
    if args.stage == 'spectra_sources':
        prepare_spectra()
    elif args.stage == 'gaia':
        prepare_gaia(args.workers)
    else:
        spectral_roster(args.workers)


if __name__ == '__main__':
    main()
