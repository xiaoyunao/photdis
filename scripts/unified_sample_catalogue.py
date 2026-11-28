#!/usr/bin/env python3
"""Apply common r and native physical ownership to the frozen sweep measurements."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
from pathlib import Path

import numpy as np

from photdis.stage1 import require_compute
from photdis.unified_photometry import magnitudes, observed_r, to_common
from unified_sample_calibration import DEST as CALIBRATION, native_cache, role_at
from unified_sample_scan import C, CONFIG, DATA_ROOT, OUT, inventory
from v2_0_common import atomic_npz, save_json, sha

DEST = OUT / 'sample'
R_LIMIT = C['selection']['common_observed_r_max_exclusive']
R_CELLS = [-np.inf, 16, 18, 19, 20, 21, 22, R_LIMIT]


def owner_lookup(ids, overrides, default):
    keys, flags = overrides
    i = np.searchsorted(keys, ids)
    found = np.flatnonzero(i < len(keys))
    found = found[keys[i[found]] == ids[found]]
    result = default.copy()
    result[found] = flags[i[found]]
    return result


def ownership(pairs_path, historical_path):
    with np.load(historical_path, allow_pickle=False) as historical:
        old_ids, old_flags = historical['ls_id'], historical['primary_survey_owner']
    with np.load(pairs_path, allow_pickle=False) as pairs:
        north, south, keep_north = (pairs[key] for key in ('north_ls_id', 'south_ls_id', 'north_owner'))
        pair_block, pair_role = pairs['block'], pairs['role']
        if not np.all((pairs['north_TYPE'] == b'PSF') & (pairs['south_TYPE'] == b'PSF')):
            raise ValueError('Invalid typed pair receipt')
    paired = np.concatenate([north, south])
    override = np.concatenate([keep_north, ~keep_north])
    old = ~np.isin(old_ids, paired)
    keys, flags = np.r_[paired, old_ids[old]], np.r_[override, old_flags[old]]
    i = np.argsort(keys)
    if np.any(np.diff(keys[i]) <= 0):
        raise ValueError('An overlap identity carries multiple ownership assignments')
    paired_order = np.argsort(paired)
    return (keys[i], flags[i]), (paired[paired_order], np.tile(pair_block, 2)[paired_order], np.tile(pair_role, 2)[paired_order])


def form_candidate(source, *, transform, overrides, paired_roles, binding):
    native = native_cache(source)
    folder = DEST / 'before_gaia_dedup' / native.parent.name
    output, marker = folder / 'catalogue.npz', folder / 'complete.json'
    source_receipt = json.loads((native.parent / 'complete.json').read_text())
    inputs = dict(binding, native_sha256=source_receipt['photometry_sha256'])
    if marker.exists():
        prior = json.loads(marker.read_text())
        if prior['binding'] != inputs or prior['sha256'] != sha(output):
            raise ValueError(f'Inconsistent sample checkpoint: {marker}')
        return output
    north = source['side'] == 'north'
    with np.load(native, allow_pickle=False) as data:
        photo = {key: data[key] for key in data.files}
    counts = dict(quality_pass=0, nonowner=0, magnitude=0, candidate=0, promoted_across_native_23=0, excluded_across_native_23=0)
    if photo:
        if not np.all(photo['TYPE'] == b'PSF'):
            raise ValueError(f'Missing verified native TYPE at sample entry: {native}')
        ids = photo['ls_id']
        own = owner_lookup(ids, overrides, photo['geometric_north'] == north)
        counts['quality_pass'] = len(ids)
        counts['nonowner'] = int((~own).sum())
        photo = {k: a[own] for k, a in photo.items()}
        common = magnitudes(photo['flux'], photo['mw_transmission'])
        native_r = observed_r(common, photo['mw_transmission'])
        if north:
            common = to_common(common, transform)
        common_r = observed_r(common, photo['mw_transmission'])
        admit = common_r < R_LIMIT
        counts['magnitude'] = int((~admit).sum())
        counts['candidate'] = int(admit.sum())
        counts['promoted_across_native_23'] = int((admit & (native_r >= R_LIMIT)).sum())
        counts['excluded_across_native_23'] = int((~admit & (native_r < R_LIMIT)).sum())
        photo = {k: a[admit] for k, a in photo.items()}
        block, role = role_at(photo['RA'], photo['DEC'])
        keys, paired_block, paired_role = paired_roles
        block = owner_lookup(photo['ls_id'], (keys, paired_block), block)
        role = owner_lookup(photo['ls_id'], (keys, paired_role), role)
        photo.update(common_mag0=common[admit], native_observed_r=native_r[admit], common_observed_r=common_r[admit],
                     north=np.full(int(admit.sum()), north), sky_block=block.astype('i2'), sky_role=role)
    if counts['quality_pass'] != sum(counts[key] for key in ('nonowner', 'magnitude', 'candidate')):
        raise ValueError(f'Nonconserving owner/magnitude count: {native}')
    folder.mkdir(parents=True, exist_ok=True)
    atomic_npz(output, **photo)
    save_json(marker, dict(binding=inputs, counts=counts, sha256=sha(output)))
    return output


def aliases(ids, gaia):
    order = np.argsort(ids)
    if np.any(np.diff(ids[order]) == 0):
        raise ValueError('Repeated native LS source across candidate sweep partitions')
    i = np.flatnonzero(gaia > 0)
    ordered = i[np.lexsort((ids[i], gaia[i]))]
    if not len(ordered):
        return np.empty(0, dtype=ids.dtype)
    duplicate = np.r_[False, np.diff(gaia[ordered]) == 0]
    return np.sort(ids[ordered[duplicate]])


def finalise(path, *, exclude, alias_hash):
    folder = DEST / 'partitions' / path.parent.name
    marker, output = folder / 'complete.json', folder / 'sources.npz'
    previous = json.loads(path.with_name('complete.json').read_text())
    binding = dict(candidate_sha256=previous['sha256'], alias_sha256=alias_hash)
    if marker.exists():
        old = json.loads(marker.read_text())
        if old['binding'] != binding or old['sha256'] != sha(output):
            raise ValueError(f'Inconsistent final sample: {marker}')
        return old
    with np.load(path, allow_pickle=False) as data:
        photo = {key: data[key] for key in data.files}
    counts = dict(previous['counts'], repeated_positive_gaia=0, sample=0)
    layers = np.zeros(len(R_CELLS) - 1, dtype=int)
    if photo:
        keep = ~np.isin(photo['ls_id'], exclude)
        counts['repeated_positive_gaia'] = int((~keep).sum())
        counts['sample'] = int(keep.sum())
        photo = {k: v[keep] for k, v in photo.items()}
        if not np.all(photo['TYPE'] == b'PSF'):
            raise ValueError(f'Non-PSF source export: {path}')
        layers = np.histogram(photo['common_observed_r'], bins=R_CELLS)[0]
    if counts['sample'] != int(layers.sum()) or counts['sample'] + counts['repeated_positive_gaia'] != counts['candidate']:
        raise ValueError(f'Sample does not conserve rows: {path}')
    folder.mkdir(parents=True, exist_ok=True)
    atomic_npz(output, **photo)
    result = dict(binding=binding, counts=counts, r_bin_counts=layers, sha256=sha(output), path=str(output))
    save_json(marker, result)
    return result


def run(workers):
    sources = inventory()
    model = CALIBRATION / 'fit/transform.npz'
    pairs = CALIBRATION / 'fit/pairs.npz'
    old = DATA_ROOT / 'v3_9/delivery/seam/ownership_overrides.npz'
    station = CALIBRATION / 'fit/complete.json'
    checked = json.loads(station.read_text())['outputs']
    if any(sha(p) != checked[p.name] for p in (model, pairs)):
        raise ValueError('Common calibration product changed')
    with np.load(model, allow_pickle=False) as data:
        transform = data['parameters']
    overrides, paired_roles = ownership(pairs, old)
    binding = dict(code=sha(Path(__file__)), config=sha(CONFIG), calibration=sha(station), historical_owners=sha(old))
    DEST.mkdir(parents=True, exist_ok=True)
    work = partial(form_candidate, transform=transform, overrides=overrides, paired_roles=paired_roles, binding=binding)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        candidates = list(pool.map(work, sources, chunksize=16))
    ids, gaia = [], []
    for path in candidates:
        with np.load(path, allow_pickle=False) as data:
            if data.files:
                ids.append(data['ls_id'])
                gaia.append(data['source_id'])
    exclude = aliases(np.concatenate(ids), np.concatenate(gaia))
    del ids, gaia
    archive = DEST / 'positive_gaia_alias_exclusions.npz'
    atomic_npz(archive, ls_id=exclude, TYPE=np.full(len(exclude), 'PSF', 'S3'))
    archive_hash = sha(archive)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(partial(finalise, exclude=exclude, alias_hash=archive_hash), candidates, chunksize=16))
    totals = {key: sum(row['counts'][key] for row in rows) for key in rows[0]['counts']}
    if totals['repeated_positive_gaia'] != len(exclude):
        raise ValueError('Alias removal count does not match exclusion roster')
    save_json(DEST / 'partitions.json', rows)
    save_json(DEST / 'complete.json', dict(binding=binding, totals=totals, alias_sha256=archive_hash,
              r_bin_counts=np.sum([row['r_bin_counts'] for row in rows], axis=0), partitions_sha256=sha(DEST / 'partitions.json')))
    print(json.dumps(totals), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    require_compute()
    run(args.workers)
