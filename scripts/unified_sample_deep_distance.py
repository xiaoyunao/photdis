#!/usr/bin/env python3
"""Validate independent HSC photometry and a conditional MIST main-sequence scale."""

import argparse
import json
from pathlib import Path
import tarfile

import healpy as hp
import numpy as np
from scipy.special import logsumexp, ndtr

from photdis.photometry import MAG_ERROR_FACTOR
from photdis.stage1 import hash_ids, require_compute
from photdis.unified_photometry import (fit_transform, magnitude_error, magnitudes, paired_measurement_covariance,
                                       to_common)
from photdis.v3.metrics import distance_summary
from unified_sample_deep import DEST, SURVEY_FIELDS
from unified_sample_references import DEST as REFERENCE, columns, verified_input
from unified_sample_training_pool import index
from v2_0_common import atomic_npz, csv_rows, save_json, sha

MIST = 'MIST_v1.2_vvcrit0.0_HSC.txz'
BC = 'HSC_BC.txz'
MIST_BANDS = ('hsc_g', 'hsc_r', 'hsc_i', 'hsc_z', 'hsc_y')
AGES = (9.5, 9.8, 10.05)
IRON = (-2., -1.5, -1., -.5, 0., .25)
AB_MICROJY = 2.5 * np.log10(3631e6)
MODULUS_GRID = np.linspace(0., 25., 501)
R_EDGES = (-np.inf, 16., 18., 20., 21., 22., 23.)


def archived(name):
    path = DEST / 'inputs' / name
    receipt = path.with_suffix(path.suffix + '.sha256')
    return verified_input(path, receipt, receipt.read_text().split()[0])


def mist_grid(path):
    values, weight, tags = [], [], []
    with tarfile.open(path, 'r|xz') as tar:
        for entry in tar:
            if not entry.name.endswith('.iso.cmd'):
                continue
            label = entry.name.split('_feh_')[1].split('_')[0]
            feh = float(label[1:]) * (-1 if label[0] == 'm' else 1)
            if feh not in IRON:
                continue
            with tar.extractfile(entry) as source:
                rows = source.read().decode().splitlines()
            fields = next(line.lstrip('# ').split() for line in rows if line.startswith('# EEP '))
            age = next(name for name in fields if 'isochrone_age_yr' in name)
            keys = (age, 'initial_mass', 'phase', 'log_Teff', 'log_g', *MIST_BANDS)
            data = np.loadtxt(rows, usecols=[fields.index(k) for k in keys])
            for epoch in AGES:
                chosen = np.isclose(data[:, 0], epoch, atol=1e-8, rtol=0) & (data[:, 2] == 0)
                t = data[chosen]
                edges = np.r_[t[0, 1], (t[1:, 1] + t[:-1, 1]) / 2, t[-1, 1]]
                m = t[:, 1]
                initial_weight = np.diff(edges) * np.where(m < .5, m**-1.3, .5 * m**-2.3)
                allowed = (t[:, 4] >= 4.) & (t[:, 5] - t[:, 7] >= .45) & (t[:, 5] - t[:, 7] <= 1.5)
                if np.any(allowed):
                    w = initial_weight[allowed]
                    values.append(t[allowed, 5:])
                    weight.append(w / w.sum())
                    tags.append(np.column_stack((np.full(allowed.sum(), feh), t[allowed, :5])))
    m, w, system = np.concatenate(values), np.concatenate(weight), np.concatenate(tags)
    if len(values) != len(AGES) * len(IRON):
        raise ValueError('Incomplete MIST age and metallicity coverage')
    return m, w / w.sum(), system


def hsc_dust_coefficients(path):
    with tarfile.open(path, 'r|xz') as table:
        for entry in table:
            if not entry.isfile() or 'fehp000' not in entry.name.lower():
                continue
            with table.extractfile(entry) as stream:
                lines = stream.read().decode().splitlines()
            header = next(line.lstrip('# ').lower().split() for line in lines if 'hsc_g' in line.lower() and 'hsc_y' in line.lower())
            raw = np.loadtxt(lines)
            fields = [header.index(key) for key in MIST_BANDS]
            # MIST bolometric-correction grid uses temperature, log g, metallicity, Av, Rv.
            temp, gravity, _, av, rv = raw[:, :5].T
            ref = (np.isclose(temp, 5500) & np.isclose(gravity, 4.5) & np.isclose(rv, 3.1))
            low = raw[ref & np.isclose(av, 0), :]
            positive = raw[ref & (av > 0), :]
            if len(low) != 1 or not len(positive):
                raise ValueError('Cannot identify official MIST extinction reference nodes')
            higher = positive[np.argmin(positive[:, 3])]
            return .86 * 3.1 * (low[0, fields] - higher[fields]) / higher[3]
    raise ValueError('No solar MIST HSC bolometric-correction table')


def fit_distance(magnitude, error, components, weights):
    # Independent measurement plus a declared 0.04 mag band model term.
    ivar = 1 / (error**2 + .04**2)
    sumw = ivar.sum(axis=1, keepdims=True)
    mu = ((magnitude * ivar).sum(axis=1, keepdims=True) - ivar @ components.T) / sumw
    squared = ((magnitude**2 * ivar).sum(axis=1, keepdims=True) - 2 * (magnitude * ivar) @ components.T
               + ivar @ (components**2).T)
    chi = np.maximum(squared - mu**2 * sumw, 0.)
    sigma = np.sqrt(1 / sumw + .20**2)
    logw = np.log(weights) - chi / 2
    w = np.exp(logw - logsumexp(logw, axis=1, keepdims=True))
    return mu, sigma, w, chi.min(axis=1)


def mixture_quantiles(mu, sigma, mass, offset):
    q = np.array([.025, .16, .5, .84, .975])
    low = np.repeat((np.min(mu, axis=1, keepdims=True) - 4 * sigma), len(q), axis=1)
    high = np.repeat((np.max(mu, axis=1, keepdims=True) + 4 * sigma), len(q), axis=1)
    for _ in range(25):
        mid = (low + high) / 2
        for j, target in enumerate(q):
            cdf = np.sum(mass * ndtr((mid[:, j:j+1] - mu) / sigma), axis=1)
            keep = cdf >= target
            high[keep, j] = mid[keep, j]
            low[~keep, j] = mid[~keep, j]
    return (low + high) / 2 + offset


def gaia_sources(ids):
    out = np.full(len(ids), np.nan)
    pixel = ids // 2**49
    for k in np.unique(pixel[ids > 0]):
        path = REFERENCE / f'gaia_tiles/{k:05d}.npz'
        if not path.exists():
            continue
        t = columns(path, ('source_id', 'mu', 'geometry_quality'))
        take = np.flatnonzero((pixel == k) & (ids > 0))
        idx = index(t['source_id'], ids[take])
        rows = np.flatnonzero(idx >= 0)
        okay = rows[t['geometry_quality'][idx[rows]]]
        out[take[okay]] = t['mu'][idx[okay]]
    return out


def record_photometry(p, deep_mag, deep_error, valid, role):
    ls = magnitudes(p['flux'], np.ones_like(p['flux']))
    les = magnitude_error(p['flux'], p['flux_ivar'])
    j = [0, 1, 3]
    clean = (p['outside_bright_star_mask'].astype(bool) & p['in_geometric_proxy'] & p['hsc_star'].astype(bool)
             & valid[:, j].all(axis=1))
    r = p['common_observed_r']
    blocks = hp.ang2pix(128, p['RA'], p['DEC'], nest=True, lonlat=True)
    result = {}
    reports = []
    for north in np.unique(p['north']):
        side = p['north'] == north
        calibrate = side & clean & role & (r >= 16.) & (r < 20.) & (les < .037).all(axis=1) & (deep_error[:, j] < .04).all(axis=1)
        if calibrate.sum() < 50 or len(np.unique(blocks[calibrate])) < 4:
            result[str(int(north))] = dict(status='insufficient bright calibration support', n=int(calibrate.sum()))
            continue
        h = deep_mag[:, j]
        he = deep_error[:, j]
        params, cov = fit_transform(h[calibrate], ls[calibrate], he[calibrate], les[calibrate], blocks[calibrate])
        residual = ls - to_common(h, params)
        projected = paired_measurement_covariance(he, les, params[:, 1])
        diagonal = np.sqrt(np.diagonal(projected, axis1=1, axis2=2))
        evaluation = side & clean & ~role
        for lo, hi in zip(R_EDGES[:-1], R_EDGES[1:]):
            take = evaluation & (r >= lo) & (r < hi)
            if take.any():
                for i, label in enumerate('grz'):
                    z = residual[take, i]
                    center = np.median(z)
                    normalized = z / diagonal[take, i]
                    reports.append(dict(native='north' if north else 'south', filter=label, r_lo=lo, r_hi=hi, n=int(take.sum()),
                                        median=center, nmad=1.4826 * np.median(abs(z - center)),
                                        normalized_nmad=1.4826 * np.median(abs(normalized-np.median(normalized)))))
        result[str(int(north))] = dict(n=int(calibrate.sum()), parameters=params, covariance=cov,
                                      fit_sky_blocks=len(np.unique(blocks[calibrate])))
    return reports, result


def run(field):
    folder = DEST / field
    path = folder / 'matched.npz'
    mark = folder / 'complete.json'
    verified_input(path, mark, json.loads(mark.read_text())['products'][path.name])
    with np.load(path, allow_pickle=False) as source:
        p = {k: source[k] for k in source.files}
    if not np.all(p['TYPE'] == b'PSF'):
        raise ValueError('HSC distance targets must come from the typed main sample')
    flux, sig, quality = (p[k] for k in ('deep_flux_microjy', 'deep_error_microjy', 'deep_quality'))
    valid = quality & (flux > 0)
    with np.errstate(invalid='ignore', divide='ignore'):
        mag = np.where(valid, AB_MICROJY - 2.5 * np.log10(flux), np.nan)
        err = np.where(valid, MAG_ERROR_FACTOR * sig / flux, np.nan)
    # Reserve disjoint sky microblocks even within a single independent deep field.
    block = hp.ang2pix(128, p['RA'], p['DEC'], nest=True, lonlat=True)
    anchor = (hash_ids(block + 20261127) % 3) == 0
    diagnostics, phot_model = record_photometry(p, mag, err, valid, anchor)
    csv_rows(folder / 'photometry_agreement.csv', diagnostics)
    grid_path, dust_path = (archived(name) for name in (MIST, BC))
    grid, weights, tags = mist_grid(grid_path)
    coeff = hsc_dust_coefficients(dust_path)
    dered = mag[:, :5] - p['EBV'][:, None] * coeff
    colour = dered[:, 0] - dered[:, 2]
    use = (p['outside_bright_star_mask'].astype(bool) & p['in_geometric_proxy'] & p['hsc_star'].astype(bool)
           & valid[:, :5].all(axis=1) & (err[:, :5] < .11).all(axis=1) & (colour >= .45) & (colour <= 1.5))
    if not np.any(use):
        save_json(folder / 'external_multicolour.json', dict(field=field, support=0, photometry_models=phot_model))
        return
    x = np.flatnonzero(use)
    all_quantiles, all_chi = [], []
    for start in range(0, len(x), 384):
        j = x[start:start + 384]
        mu, error, mass, chi = fit_distance(dered[j], err[j, :5], grid, weights)
        all_quantiles.append(mixture_quantiles(mu, error, mass, 0.))
        all_chi.append(chi)
    quantiles, chi = np.concatenate(all_quantiles), np.concatenate(all_chi)
    supported = chi <= 13.28
    geom = gaia_sources(p['source_id'][x])
    check = supported & np.isfinite(geom)
    train = check & anchor[x]
    hold = check & ~anchor[x]
    n_sky = len(np.unique(block[x[train]]))
    adequate = train.sum() >= 20 and n_sky >= 3
    shift = np.median((geom - quantiles[:, 2])[train]) if adequate else 0.
    final = quantiles + shift
    final[~supported] = np.nan
    scale = distance_summary(final[hold], geom[hold])
    output = folder / 'external_multicolour.npz'
    atomic_npz(output, ls_id=p['ls_id'][x], TYPE=p['TYPE'][x], support=supported, mu_quantiles=final,
               min_chi2=chi, anchor=anchor[x], geometry_mu=geom, hsc_color_gi=colour[x])
    result = dict(field=field, registered_locus='conditional single-star main sequence; HSC grizy only',
                  source_mist=sha(grid_path), source_extinction=sha(dust_path), hsc_Rb=coeff,
                  age_logyr=AGES, metallicity=IRON, mist_templates=len(weights), profile_fit=len(x),
                  model_supported=int(supported.sum()), geometry_anchor=int(train.sum()), anchor_blocks=n_sky,
                  anchor_calibration_applied=adequate, shared_anchor_shift_mu=shift,
                  independent_anchor_evaluation=scale, photometry_models=phot_model, model_pdf_summary_sha256=sha(output))
    save_json(folder / 'external_multicolour.json', result)
    print(field, 'external multicolour', int(supported.sum()), 'Gaia held-out', int(hold.sum()), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('field', choices=SURVEY_FIELDS)
    args = parser.parse_args()
    require_compute()
    run(args.field)
