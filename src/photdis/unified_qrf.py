"""Weighted luminosity forecasts propagated from native photometric measurements."""

from functools import lru_cache

import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc

from photdis.baseline_v0 import band_noise, distance_quantiles, summaries
from photdis.baseline_v1 import quantiles_interpolated, shift_pdf, support
from photdis.stage1 import hash_ids
from photdis.unified_photometry import magnitudes, to_common


def covariance_root(covariance):
    values, vectors = np.linalg.eigh(covariance)
    if np.any(values < -1e-12):
        raise ValueError('Covariance is not positive semidefinite')
    return vectors * np.sqrt(np.maximum(values, 0))


@lru_cache(maxsize=4)
def sobol_bits(seed):
    samples = qmc.Sobol(6, scramble=True, seed=seed).random_base2(10)
    return (samples * 2**32).astype('u4')


def independent_bits(ids, replicate):
    return np.column_stack([(hash_ids(np.asarray(ids, dtype='u8') + np.uint64(398203 * band + replicate * 6412027)) >> 32)
                            .astype('u4') for band in range(6)])


def formal_error_features(flux, ivar):
    return np.log((2.5 / np.log(10)) / (flux * np.sqrt(ivar)))


def forecast(model, flux, ivar, transmission, ids, north, transform, intrinsic_covariance,
             shared_covariance, *, draws=128, replicate=0, shared_seed=20261127, wise=None, diagnostic=False,
             fixed_features=None, support_model=None):
    """Marginalize each histogram over joint raw-flux and common-scale perturbations.

    A shared coefficient draw has a fixed index across sources and partitions.
    This permits conditional replays for sky-block and count systematics.
    """
    if not 0 < draws <= 1024 or draws & (draws - 1):
        raise ValueError('Use an aligned power-of-two sequence of 1 to 1024 draws')
    flux, ivar, transmission = (np.asarray(a, dtype='f8') for a in (flux, ivar, transmission))
    north = np.broadcast_to(north, len(ids))
    nominal = magnitudes(flux, transmission)
    nominal[north] = to_common(nominal[north], transform)
    metadata = None
    if getattr(model, 'feature_schema', None) == 'CME':
        metadata = formal_error_features(flux, ivar)
    if wise is not None:
        wf, wi, wt = (np.asarray(a, dtype='f8') for a in wise)
        metadata = magnitudes(wf, wt)
    model_input = nominal if metadata is None else np.column_stack((nominal, metadata))
    if fixed_features is not None:
        fixed_features = np.asarray(fixed_features, dtype=float)
        if fixed_features.ndim != 2 or len(fixed_features) != len(ids) or not np.isfinite(fixed_features).all():
            raise ValueError("Static features must align with the photometry")
        if support_model is None:
            raise ValueError("Supply the frozen photometric support model for a direction experiment")
    supported = support(model if support_model is None else support_model, model_input)
    rows = np.arange(len(ids)) if diagnostic else np.flatnonzero(supported)
    if not len(rows):
        return dict(supported=supported, rows=rows, mu=np.empty((0, 5)), distance=np.empty((0, 5)),
                    mass=np.empty((0, len(model.centers)), 'f4'), mu_edges=np.empty((0, len(model.edges))),
                    modes=np.empty((0, 4)), ambiguous=np.empty(0, bool), rejected=np.empty(0, 'u2'))
    base_mag = nominal[rows]
    flux, err, tr, north = flux[rows], 1/np.sqrt(ivar[rows]), transmission[rows], north[rows]
    shifts = independent_bits(np.asarray(ids)[rows], replicate)
    shared = ndtri((sobol_bits(shared_seed).astype('f8') + .5) / 2**32) @ covariance_root(shared_covariance).T
    local = covariance_root(intrinsic_covariance)
    pdf = np.zeros((len(rows), len(model.centers)))
    n_valid = np.zeros(len(rows), dtype='u2')
    for k, draw in enumerate(sobol_bits(shared_seed + 19)[:draws]):
        zz = ndtri(((shifts ^ draw).astype('f8') + .5) / 2**32)
        noisy = flux + err * zz[:, :3]
        usable = (noisy > 0).all(axis=1)
        if wise is not None:
            ir_draw = band_noise(np.asarray(ids)[rows], 2201 + k + 1024 * replicate, wf.shape[1])
            ir_noisy = wf[rows] + ir_draw / np.sqrt(wi[rows])
            usable &= (ir_noisy > 0).all(axis=1)
        use = np.flatnonzero(usable)
        if not len(use):
            continue
        noisy_mag = magnitudes(noisy[use], tr[use])
        n = north[use]
        if np.any(n):
            p = transform + shared[k].reshape(3, 2)
            noisy_mag[n] = to_common(noisy_mag[n], p) + zz[use[n], 3:] @ local.T
        inputs = noisy_mag
        if wise is not None:
            inputs = np.column_stack((noisy_mag, magnitudes(ir_noisy[use], wt[rows[use]])))
        elif metadata is not None:
            inputs = np.column_stack((noisy_mag, metadata[rows[use]]))
        if fixed_features is not None:
            inputs = np.column_stack((inputs, fixed_features[rows[use]]))
        mass, _ = model.distribution(model.feature_matrix(inputs))
        pdf[use] += shift_pdf(mass, noisy_mag[:, 0] - base_mag[use, 0], model.edges)
        n_valid[use] += 1
    good = n_valid > 0
    supported[rows[~good]] = False
    pdf = pdf[good]
    pdf /= pdf.sum(axis=1, keepdims=True)
    quantiles = quantiles_interpolated(pdf, model.edges)
    mu, distance = distance_quantiles(base_mag[good, 0], quantiles)
    _, modes, ambiguity = summaries(pdf, model.centers)
    return dict(supported=supported, rows=rows[good], mu=mu, distance=distance, mass=pdf[:, ::-1].astype('f4'),
                mu_edges=base_mag[good, :1] - model.edges[None, ::-1], modes=modes,
                ambiguous=ambiguity, rejected=draws-n_valid[good])
