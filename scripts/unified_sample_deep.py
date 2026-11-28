#!/usr/bin/env python3
"""Match the public CLAUDS×HSC measurements against the single DR11 catalogue."""

import argparse
import json
from pathlib import Path

from astropy.io import fits
import healpy as hp
import numpy as np
from scipy.spatial import cKDTree

from photdis.stage1 import require_compute, tile_bounds
from unified_sample_calibration import chord, nearby_bounds, unique_edges, unit
from unified_sample_catalogue import DEST as SAMPLE, R_CELLS
from unified_sample_references import columns, verified_input
from unified_sample_scan import C, OUT
from v2_0_common import atomic_npz, csv_rows, save_json, sha

DEST = OUT / 'deep'
SURVEY_FIELDS = C['deep_fields']
PHOT = ('ls_id', 'TYPE', 'source_id', 'RA', 'DEC', 'north', 'flux', 'flux_ivar', 'mw_transmission',
        'common_observed_r', 'common_mag0', 'EBV', 'sky_block')
MANDATORY_BANDS = ('HSC-G', 'HSC-R', 'HSC-I', 'HSC-Z', 'HSC-Y', 'MegaCam-u')
FLAGS = ('isClean', 'hasBadPhotometry', 'notObserved', 'isNoData')
APERTURE_NSIDE = 1024
RADIUS_ARCSEC = 1.


def inputs(field):
    meta = SURVEY_FIELDS[field]
    path = DEST / 'inputs' / Path(meta['url']).name
    checksum = path.with_suffix(path.suffix + '.sha256')
    verified_input(path, checksum, checksum.read_text().split()[0])
    return path, sha(checksum)


def field_geometry(meta):
    ra, dec, radius = meta['ra'], meta['dec'], meta['radius_deg']
    margin = radius / np.cos(np.deg2rad(abs(dec) + radius))
    return ra - margin, dec - radius, ra + margin, dec + radius


def parent_sample(meta):
    parent = SAMPLE / 'partitions.json'
    binding = json.loads((SAMPLE / 'complete.json').read_text())
    if sha(parent) != binding['partitions_sha256']:
        raise ValueError('Sample roster changed before deep-field matching')
    pieces = []
    center = unit(meta['ra'], meta['dec'])
    limit = 2 * np.sin(np.deg2rad(meta['radius_deg']) / 2)
    bounds = field_geometry(meta)
    for shard in json.loads(parent.read_text()):
        path = Path(shard['path'])
        angle = tile_bounds(path.parent.name.split('_', 1)[1] + '.fits')
        if not shard['counts']['sample'] or not nearby_bounds(bounds, angle):
            continue
        photo = columns(verified_input(path, parent, shard['sha256']), PHOT)
        if not (photo['TYPE'] == b'PSF').all():
            raise ValueError(f'Deep-field target violates native TYPE: {path}')
        close = np.linalg.norm(unit(photo['RA'], photo['DEC']) - center, axis=1) <= limit
        pieces.append({key: value[close] for key, value in photo.items()})
    if not pieces:
        return {}, sha(parent)
    return {key: np.concatenate([piece[key] for piece in pieces]) for key in PHOT}, sha(parent)


def fits_projection(table):
    schema = set(table.columns.names)
    optional = ('MegaCam-uS',) if 'FLUX_PSF_MegaCam-uS' in schema else ()
    bands = MANDATORY_BANDS + optional
    morphology = ('isCompact', 'isStarTemp', 'isStar', 'isOutsideMask')
    morphology += tuple('isCompact_' + name for name in MANDATORY_BANDS[:5])
    required = ('ID', 'RA', 'DEC', *morphology) + tuple(
        p + '_' + b for b in bands for p in ('FLUX_PSF', 'FLUXERR_PSF', *FLAGS)
    )
    if absent := set(required) - schema:
        raise ValueError(f'Missing documented CLAUDS photometry or flags: {sorted(absent)}')
    return bands, morphology, required


def read_candidates(path, sample, meta):
    center = unit(meta['ra'], meta['dec'])
    limit = 2 * np.sin(np.deg2rad(meta['radius_deg']) / 2)
    fit = cKDTree(unit(sample['RA'], sample['DEC']))
    footprint = np.zeros(hp.nside2npix(APERTURE_NSIDE), bool)
    archives = []
    with fits.open(path, memmap=True, character_as_bytes=True) as hdus:
        table = hdus[1]
        bands, morphology, requested = fits_projection(table)
        nrows = table.header['NAXIS2']
        for start in range(0, nrows, 100_000):
            t = table.data[start:start + 100_000]
            ra, dec = np.asarray(t['RA'], 'f8'), np.asarray(t['DEC'], 'f8')
            valid = np.isfinite(ra + dec) & (np.abs(dec) <= 90)
            j = np.flatnonzero(valid)
            xyz = unit(ra[j], dec[j])
            near = np.linalg.norm(xyz - center, axis=1) <= limit
            j, xyz = j[near], xyz[near]
            if not len(j):
                continue
            exposed = np.asarray(t['isOutsideMask'][j], bool)
            for b in ('HSC-G', 'HSC-R', 'HSC-Z'):
                exposed &= ~np.asarray(t['notObserved_' + b][j], bool) & ~np.asarray(t['isNoData_' + b][j], bool)
            pix = hp.ang2pix(APERTURE_NSIDE, ra[j[exposed]], dec[j[exposed]], nest=True, lonlat=True)
            footprint[pix] = True
            edges = fit.sparse_distance_matrix(cKDTree(xyz), chord(RADIUS_ARCSEC), output_type='coo_matrix')
            if not len(edges.row):
                continue
            target, k = edges.row, j[edges.col]
            archive = dict(sample_row=target, deep_row=start + k, separation_chord=edges.data)
            archive.update({key: np.asarray(t[key])[k] for key in requested})
            archives.append(archive)
    status = np.zeros(len(sample['ls_id']), bool)
    pix = hp.ang2pix(APERTURE_NSIDE, sample['RA'], sample['DEC'], nest=True, lonlat=True)
    status[:] = footprint[pix]
    if not archives:
        raise ValueError(f'No actual shared LS/CLAUDS positions: {path}')
    out = {key: np.concatenate([q[key] for q in archives]) for key in archives[0]}
    match = unique_edges(out['sample_row'], out['deep_row'], np.zeros(len(out['sample_row']), bool))
    out.update(selected=np.isin(np.arange(len(out['sample_row'])), match), ls_id=sample['ls_id'][out['sample_row']],
               TYPE=sample['TYPE'][out['sample_row']])
    return out, status, bands, nrows, int(footprint.sum())


def band_quality(data, bands):
    flux = np.column_stack([data['FLUX_PSF_' + name] for name in bands]).astype('f8')
    sigma = np.column_stack([data['FLUXERR_PSF_' + name] for name in bands]).astype('f8')
    flags = {key: np.column_stack([data[key + '_' + name] for name in bands]).astype(bool) for key in FLAGS}
    valid = (np.isfinite(flux) & np.isfinite(sigma) & (sigma > 0) & flags['isClean']
             & ~flags['hasBadPhotometry'] & ~flags['notObserved'] & ~flags['isNoData'])
    return flux, sigma, valid


def run(field):
    meta = SURVEY_FIELDS[field]
    path, digest = inputs(field)
    p, sample_hash = parent_sample(meta)
    if not p:
        raise ValueError(f'The registered S input lacks imaging in {field}')
    full, footprint, bands, raw_rows, pixels = read_candidates(path, p, meta)
    take = full['selected']
    j = full['sample_row'][take]
    inside = footprint[j]
    deep = {key: a[take] for key, a in full.items()}
    flux, sigma, good = band_quality(deep, bands)
    phot_good = good & (flux > 0)
    hsc = np.full(len(p['ls_id']), -1, dtype='i8')
    hsc[j] = deep['deep_row']
    summary = []
    for lo, hi in zip(R_CELLS[:-1], R_CELLS[1:]):
        a = (p['common_observed_r'] >= lo) & (p['common_observed_r'] < hi)
        b = a[j] & inside
        keep = b & np.all(phot_good[:, [0, 1, 3]], axis=1) & deep['isOutsideMask'].astype(bool)
        summary.append(dict(field=field, low=lo, high=hi, ls_cone=int(a.sum()), ls_deep_geometric=int((a & footprint).sum()),
                            candidate_pairs=int(a[full['sample_row']].sum()), unique_inside_proxy=int(b.sum()),
                            both_usable_grz=int(keep.sum()), hsc_star=int((keep & deep['isStar'].astype(bool)).sum()),
                            hsc_star_template=int((keep & deep['isStarTemp'].astype(bool)).sum()),
                            hsc_compact=int((keep & deep['isCompact'].astype(bool)).sum()),
                            **{name: int((b & phot_good[:, k]).sum()) for k, name in enumerate(bands)}))
    folder = DEST / field
    folder.mkdir(parents=True, exist_ok=True)
    atomic_npz(folder / 'candidate_matches.npz', **full)
    atomic_npz(folder / 'parent.npz', **p, in_geometric_proxy=footprint, hsc_row=hsc)
    atomic_npz(folder / 'matched.npz', **{key: value[j] for key, value in p.items()}, deep_row=deep['deep_row'],
               deep_id=deep['ID'], deep_flux_microjy=flux, deep_error_microjy=sigma, deep_quality=good,
               outside_bright_star_mask=deep['isOutsideMask'], hsc_star=deep['isStar'], hsc_star_template=deep['isStarTemp'],
               hsc_compact=deep['isCompact'], in_geometric_proxy=inside, bands=np.asarray(bands))
    csv_rows(folder / 'coverage.csv', summary)
    result = dict(field=field, sample=sample_hash, remote_hash_receipt=digest, code=sha(Path(__file__)),
                  source_bytes=path.stat().st_size, deep_rows=raw_rows, cone_sources=len(footprint),
                  potential_coverage_sources=int(footprint.sum()), footprint_nside=APERTURE_NSIDE,
                  footprint_pixels=pixels, matching_radius_arcsec=RADIUS_ARCSEC, observed_pairs=int(take.sum()),
                  accepted_pairs_by_r=summary, products={x.name: sha(x) for x in folder.iterdir() if x.suffix in ('.npz', '.csv')})
    save_json(folder / 'complete.json', result)
    print(json.dumps({k: v for k, v in result.items() if k != 'accepted_pairs_by_r'}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('field', choices=SURVEY_FIELDS)
    args = parser.parse_args()
    require_compute()
    run(args.field)
