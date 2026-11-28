#!/usr/bin/env python3
"""Extract the native measurements required to construct the unified DR11 sample."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path

from astropy.io import fits
import numpy as np

from photdis.photometry import CLEAN_REJECT_MASKBITS
from photdis.stage1 import galactic, legacy_ids, require_compute, tile_bounds
from v2_0_common import ROOT, atomic_npz, save_json, sha

CONFIG = ROOT / 'configs/unified_sample_20261127.json'
DATA_ROOT = Path(os.environ.get('PHOTDIS_DATA_ROOT', ROOT / 'data'))
OUT = DATA_ROOT / 'unified_sample_20261127'
C = json.loads(CONFIG.read_text())
SELECTION = C['selection']
NATIVE_CONFIG = ROOT / C['native_inventory']
NATIVE = json.loads(NATIVE_CONFIG.read_text())
BANDS = 'GRZ'
BASE = ('RELEASE', 'BRICKID', 'OBJID', 'RA', 'DEC', 'EBV', 'REF_CAT', 'REF_ID', 'MASKBITS')
MEASUREMENTS = ('FLUX', 'FLUX_IVAR', 'MW_TRANSMISSION', 'NOBS', 'FRACMASKED', 'FRACIN', 'FRACFLUX', 'PSFDEPTH')
REQUIRED = BASE + tuple(f'{quantity}_{b}' for quantity in MEASUREMENTS for b in BANDS)
COUNTS = ('outside_tile', 'other_release', 'missing_type', 'non_psf', 'ebv',
          'measurement', 'snr', 'fractions', 'maskbits', 'quality_pass')
assert tuple(SELECTION['mask_veto_bits']) == CLEAN_REJECT_MASKBITS
REJECT = sum(1 << bit for bit in CLEAN_REJECT_MASKBITS)


def in_tile(ra, dec, bounds):
    r0, d0, r1, d1 = bounds
    return (np.isfinite(ra) & np.isfinite(dec) & ((ra - r0) % 360 < ((r1 - r0) % 360 or 360)) & (dec >= d0)
            & ((dec < d1) | ((d1 == 90) & (dec == 90))))


def screen(raw, bounds, release):
    """Keep every base-quality candidate, including native r above the final limit."""
    remaining = np.arange(len(raw))
    counts = {}

    def require(label, valid):
        nonlocal remaining
        counts[label] = int(len(remaining) - np.count_nonzero(valid))
        remaining = remaining[valid]

    def values(name):
        return np.asarray(raw[name])[remaining]

    def bands(name):
        return np.column_stack([values(f'{name}_{b}') for b in BANDS])

    require('outside_tile', in_tile(values('RA'), values('DEC'), bounds))
    require('other_release', values('RELEASE') == release)
    if 'TYPE' not in raw.dtype.names:
        counts['missing_type'] = len(remaining)
        counts.update({name: 0 for name in COUNTS[3:]})
        return None, counts
    require('missing_type', np.char.strip(values('TYPE').astype('S4')) != b'')
    require('non_psf', np.char.strip(values('TYPE').astype('S4')) == b'PSF')
    ebv = values('EBV')
    require('ebv', np.isfinite(ebv) & (ebv >= SELECTION['ebv_min']) & (ebv < SELECTION['ebv_max_exclusive']))
    valid = np.ones(len(remaining), dtype=bool)
    for field in ('FLUX', 'FLUX_IVAR', 'MW_TRANSMISSION'):
        data = bands(field)
        valid &= (np.isfinite(data) & (data > 0)).all(axis=1)
    valid &= (bands('NOBS') >= SELECTION['min_nobs']).all(axis=1)
    require('measurement', valid)
    snr = bands('FLUX').astype('f8') * np.sqrt(bands('FLUX_IVAR').astype('f8'))
    require('snr', (np.isfinite(snr) & (snr >= SELECTION['min_snr'])).all(axis=1))
    fm, fi, ff = (bands(field) for field in ('FRACMASKED', 'FRACIN', 'FRACFLUX'))
    valid = (np.isfinite(fm) & (fm < SELECTION['fracmasked_max_exclusive'])
             & np.isfinite(fi) & (fi > SELECTION['fracin_min_exclusive'])
             & np.isfinite(ff) & (ff < SELECTION['fracflux_max_exclusive']))
    require('fractions', valid.all(axis=1))
    require('maskbits', (values('MASKBITS').astype('i8') & REJECT) == 0)
    counts['quality_pass'] = len(remaining)
    ra, dec = values('RA').astype('f8'), values('DEC').astype('f8')
    longitude, latitude = galactic(ra, dec)
    native_id = legacy_ids({key: values(key) for key in ('RELEASE', 'BRICKID', 'OBJID')})
    source_id = np.where(np.char.strip(values('REF_CAT').astype('S2')) == b'G3', values('REF_ID'), 0)
    photo = dict(ls_id=native_id, source_id=source_id.astype('i8'), TYPE=np.full(len(remaining), 'PSF', 'S3'),
                 RA=ra, DEC=dec, l=longitude.astype('f4'), b=latitude.astype('f4'),
                 EBV=values('EBV').astype('f4'), MASKBITS=values('MASKBITS').astype('i4'), row=remaining)
    photo['geometric_north'] = (dec >= C['identity']['north_boundary_dec_deg']) & (latitude > 0)
    for field in MEASUREMENTS:
        photo[field.lower()] = bands(field).astype('i2' if field == 'NOBS' else 'f4')
    return photo, counts


def source_roster():
    result = []
    for side in ('north', 'south'):
        paths = sorted(Path(NATIVE[side]['sweep_root']).glob('sweep-*.fits'))
        if not paths:
            raise ValueError(f'Missing native {side} sweep inventory')
        for path in paths:
            stat = path.stat()
            result.append(dict(side=side, path=str(path), bytes=stat.st_size, mtime_ns=stat.st_mtime_ns))
    return result


def scan(source):
    path = Path(source['path'])
    side = source['side']
    destination = OUT / 'native' / f'{side}_{path.stem}'
    marker = destination / 'complete.json'
    photo_path = destination / 'photometry.npz'
    binding = dict(source=source, configuration=sha(CONFIG), native_configuration=sha(NATIVE_CONFIG), code=sha(Path(__file__)))
    stat = path.stat()
    if (stat.st_size, stat.st_mtime_ns) != (source['bytes'], source['mtime_ns']):
        raise ValueError(f'Changed raw file: {path}')
    if marker.exists():
        prior = json.loads(marker.read_text())
        if prior['binding'] != binding or prior['photometry_sha256'] != sha(photo_path):
            raise ValueError(f'Mismatched scan receipt: {marker}')
        return prior
    counts = dict.fromkeys(COUNTS, 0)
    parts = []
    with fits.open(path, memmap=True, character_as_bytes=True) as handle:
        hdu = handle[1]
        dtype = hdu.data.dtype
        rows = hdu.header['NAXIS2']
        missing = set(REQUIRED) - set(dtype.names)
        if missing:
            raise ValueError(f'{path} lacks required imaging columns: {sorted(missing)}')
        columns = REQUIRED + (('TYPE',) if 'TYPE' in dtype.names else ())
        for name in columns:
            index = dtype.names.index(name) + 1
            if hdu.header.get(f'TSCAL{index}', 1) != 1 or hdu.header.get(f'TZERO{index}', 0) != 0:
                raise ValueError(f'{path} column {name} requires explicit FITS scaling')
        if dtype.itemsize != hdu.header['NAXIS1'] or any(dtype[k].hasobject for k in columns):
            raise ValueError(f'{path} has an unsupported binary table layout')
        raw = hdu.data if rows == 0 else np.memmap(
            path, mode='r', dtype=dtype, offset=hdu.fileinfo()['datLoc'], shape=(rows,),
        )
        bounds = tile_bounds(path)
        for start in range(0, rows, 150_000):
            values, chunk_counts = screen(raw[start:start + 150_000], bounds, NATIVE[side]['release'])
            for key, value in chunk_counts.items():
                counts[key] += value
            if values is not None:
                values['row'] += start
                parts.append(values)
    if sum(counts.values()) != rows:
        raise ValueError(f'Selection does not conserve FITS rows: {path}')
    photo = {name: np.concatenate([part[name] for part in parts]) for name in parts[0]} if parts else {}
    if photo and (not np.all(photo['TYPE'] == b'PSF') or len(np.unique(photo['ls_id'])) != counts['quality_pass']):
        raise ValueError(f'Invalid native identities: {path}')
    destination.mkdir(parents=True, exist_ok=True)
    atomic_npz(photo_path, **photo)
    receipt = dict(binding=binding, counts=counts, rows=rows, missing_type_column='TYPE' not in dtype.names,
                   photometry_sha256=sha(photo_path), job_id=os.environ.get('SLURM_JOB_ID'))
    save_json(marker, receipt)
    return receipt


def inventory():
    path = OUT / 'sweeps.json'
    result = source_roster()
    if path.exists() and json.loads(path.read_text()) != result:
        raise ValueError(f'Raw inventory changed: {path}')
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        save_json(path, result)
    return result


def pilot(roster):
    selected = {}
    for field, region in C['deep_fields'].items():
        choices = [source for source in roster if source['side'] == region['native']
                   and in_tile(region['ra'], region['dec'], tile_bounds(source['path']))]
        if len(choices) != 1:
            raise ValueError(f'Expected one native sweep at {field}: {choices}')
        selected[field] = choices[0]
    for source in roster:
        bounds = tile_bounds(source['path'])
        if bounds[1] < 32.375 < bounds[3] and 180 <= bounds[0] < 185:
            selected[f"seam_{source['side']}"] = source
    if not {'seam_north', 'seam_south'} <= selected.keys():
        raise ValueError('Could not identify the two registered seam pilot inputs')
    return list(selected.values())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('pilot', 'scan'))
    parser.add_argument('--shard', type=int, default=0)
    parser.add_argument('--shards', type=int, default=1)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    require_compute()
    if not 0 <= args.shard < args.shards or not 1 <= args.workers <= int(os.environ.get('SLURM_CPUS_PER_TASK', '1')):
        raise ValueError('Invalid sweep shard or worker count')
    roster = inventory()
    sources = pilot(roster) if args.stage == 'pilot' else sorted(roster, key=lambda source: -source['bytes'])[args.shard::args.shards]
    receipts = []
    with ProcessPoolExecutor(args.workers) as executor:
        for result in executor.map(scan, sources):
            receipts.append(result)
            print(result['binding']['source']['side'], Path(result['binding']['source']['path']).name,
                  result['rows'], result['counts']['quality_pass'], flush=True)
    totals = {key: sum(result['counts'][key] for result in receipts) for key in COUNTS}
    save_json(OUT / f'{args.stage}_{args.shard:03d}.json', dict(inventory_sha256=sha(OUT / 'sweeps.json'),
              completed=len(receipts), totals=totals, sha256=[result['photometry_sha256'] for result in receipts],
              job_id=os.environ.get('SLURM_JOB_ID')))


if __name__ == '__main__':
    main()
