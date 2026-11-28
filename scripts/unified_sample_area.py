#!/usr/bin/env python3
"""Measure native imaging area and depth using independent DR11 randoms."""

import argparse
import os
from pathlib import Path

import healpy as hp
import numpy as np

from photdis.stage1 import galactic, require_compute, tile_bounds
from unified_sample_scan import BANDS, C, CONFIG, NATIVE, OUT, REJECT, inventory
from v2_0_common import atomic_npz, csv_rows, save_json, sha
from v3_5_dr11_area import random_memmap, tile_map

NSIDE = 64
LEVELS = [19., 20., 21., 22., 23.]
FIELDS = ['grz_imaging', 'grz_unmasked', *(f'each_band_native_5sigma_ge_{p:g}' for p in LEVELS)]


def run(side):
    source = Path(NATIVE[side]['sweep_root']).parents[1] / 'randoms' / f'randoms-{side}-1-0.fits'
    before = source.stat()
    raw, density, keys = random_memmap(source)
    native = [row for row in inventory() if row['side'] == side]
    lookup = tile_map([dict(filename=Path(row['path']).name, bounds_deg=tile_bounds(row['path'])) for row in native])
    npix = hp.nside2npix(NSIDE)
    counts = np.zeros((2, len(FIELDS), npix), 'i8')
    depth_sum = np.zeros((3, npix))
    for start in range(0, len(raw), 300_000):
        chunk = raw[start:start + 300_000]
        t = {name: chunk[key] for name, key in keys.items()}
        ra, dec = t['RA'], t['DEC']
        b = galactic(ra, dec)[1]
        geo = ((dec >= C['identity']['north_boundary_dec_deg']) & (b > 0)) == (side == 'north')
        geo &= (t['EBV'] >= C['selection']['ebv_min']) & (t['EBV'] < C['selection']['ebv_max_exclusive'])
        geo &= (lookup[(ra % 360).astype(int), np.minimum((dec + 90).astype(int), 179)] >= 0)
        geo &= (t['RELEASE'] == NATIVE[side]['release']) & (np.char.strip(t['PHOTSYS']) == side[0].upper().encode())
        for k in BANDS:
            geo &= (t[f'NOBS_{k}'] > 0) & np.isfinite(t[f'PSFDEPTH_{k}']) & (t[f'PSFDEPTH_{k}'] > 0)
        j = np.flatnonzero(geo)
        if not len(j):
            continue
        pix = hp.ang2pix(NSIDE, ra[j], dec[j], nest=True, lonlat=True)
        depth = 22.5 - 2.5 * np.log10(5 / np.sqrt(np.column_stack([t[f'PSFDEPTH_{band}'][j] for band in BANDS])))
        mask = (t['MASKBITS'][j].astype('i8') & REJECT) == 0
        for band in range(3):
            depth_sum[band] += np.bincount(pix[mask], weights=depth[mask, band], minlength=npix)
        low = np.abs(b[j]) <= 30
        for z, region in enumerate((low, ~low)):
            for i, use in enumerate((region, region & mask, *(region & mask & (depth >= k).all(axis=1) for k in LEVELS))):
                counts[z, i] += np.bincount(pix[use], minlength=npix)
    if not counts[:, 0].sum() or (np.diff(counts, axis=1) > 0).any():
        raise ValueError(f'Invalid imaging geometry/detection-depth counters: {side}')
    if source.stat().st_mtime_ns != before.st_mtime_ns:
        raise ValueError(f'Random source changed during scan: {source}')
    area = counts / density
    depth_n = counts[:, 1].sum(axis=0)
    mean_depth = np.divide(depth_sum, depth_n, where=depth_n > 0, out=np.full_like(depth_sum, np.nan))
    d = OUT / 'area' / side
    d.mkdir(parents=True, exist_ok=True)
    atomic_npz(d / 'area.npz', counts=counts, deg2=area, mean_native_unmasked_depth=mean_depth,
               nside=np.array(NSIDE), fields=np.asarray(FIELDS), density=np.array(density))
    summary = [dict(native=side, galactic_latitude=label, **dict(zip(FIELDS, a.sum(axis=1))))
               for label, a in zip(('absolute_latitude_le_30', 'absolute_latitude_gt_30'), area)]
    csv_rows(d / 'area_total.csv', summary)
    save_json(d / 'complete.json', dict(random=str(source), bytes=before.st_size, mtime_ns=before.st_mtime_ns,
              density=density, rows=len(raw), configuration=sha(CONFIG), inventory=sha(OUT / 'sweeps.json'),
              source=sha(Path(__file__)), scope='geometric imaging and native-flux depth, before per-source deblend and PSF selection',
              job_id=os.environ.get('SLURM_JOB_ID'), outputs={i.name: sha(i) for i in d.iterdir() if i.suffix in ('.npz', '.csv')}))
    print(summary, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('side', choices=('south', 'north'))
    args = parser.parse_args()
    require_compute()
    run(args.side)
