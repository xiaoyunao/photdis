"""Photometric coordinates and uncertainty for the common DR11 distance scale."""

import numpy as np
from scipy.optimize import minimize

from photdis.photometry import MAG_ERROR_FACTOR

# Rows select the native colours used by the low-order g, r and z relations.
COLOUR = np.array([[1., -1., 0.], [0., 1., -1.], [0., 1., -1.]])


def magnitudes(flux, transmission):
    return 22.5 - 2.5 * np.log10(np.asarray(flux, dtype='f8') / transmission)


def jacobian(coefficients):
    return np.eye(3) + np.asarray(coefficients)[:, None] * COLOUR


def to_common(native_mag0, parameters):
    """Map dereddened northern photometry to the dereddened southern system."""
    parameters = np.asarray(parameters)
    return np.asarray(native_mag0) @ jacobian(parameters[:, 1]).T + parameters[:, 0]


def observed_r(common_mag0, transmission):
    """Add back the DR11 r extinction after the dereddened colour transform."""
    return np.asarray(common_mag0)[..., 1] - 2.5 * np.log10(np.asarray(transmission, dtype='f8')[..., 1])


def paired_measurement_covariance(north_error, south_error, coefficients):
    transform = jacobian(coefficients)
    cov = (transform * np.square(north_error)[:, None, :]) @ transform.T
    cov[:, np.arange(3), np.arange(3)] += np.square(south_error)
    return cov


def fit_transform(north, south, north_error, south_error, blocks):
    """Fit three robust linear relations and their joint sky-block uncertainty."""
    col = north @ COLOUR.T
    delta = south - north
    parameters = np.empty((3, 2))
    _, block_id = np.unique(blocks, return_inverse=True)
    n_blocks = int(block_id.max()) + 1 if len(block_id) else 0
    if n_blocks < 4:
        raise ValueError('The passband fit requires at least four calibration sky blocks')
    influence = np.empty((n_blocks, 6))
    for band, direction in enumerate(COLOUR):
        x = np.column_stack((np.ones(len(col)), col[:, band]))
        y = delta[:, band]
        # For each trial slope, propagate the noisy colour and its covariance
        # with the north magnitude through the relation itself.
        initial = np.linalg.lstsq(x, y, rcond=None)[0]

        def noise_variance(slope):
            row = np.eye(3)[band] + slope * direction
            return np.square(north_error) @ np.square(row) + np.square(south_error[:, band])

        raw = y - x @ initial
        scale = 1.4826 * np.median(np.abs(raw - np.median(raw)))
        floor = max(scale**2 - np.median(noise_variance(initial[1])), 0.)

        def terms(p):
            variance = noise_variance(p[1]) + floor
            residual = y - x @ p
            weight = 5. / (4. * variance + residual**2)
            score = x * (weight * residual)[:, None]
            slope_variance_derivative = 2 * np.square(north_error) @ (
                (np.eye(3)[band] + p[1] * direction) * direction
            )
            score[:, 1] += (weight * residual**2 - 1) * slope_variance_derivative / (2 * variance)
            # Student-t likelihood downweights blends, variables and bad matches.
            loss = np.mean(0.5 * np.log(variance) + 2.5 * np.log1p(residual**2 / (4 * variance)))
            return loss, score, weight

        def likelihood(p):
            loss, score, _ = terms(p)
            return loss, -score.mean(axis=0)

        fitted = minimize(likelihood, initial, method='BFGS', jac=True, options={'gtol': 1e-7})
        if not fitted.success and np.linalg.norm(fitted.jac) > 5e-6:
            raise ValueError(f'Unconverged passband fit in band {band}: {fitted.message}')
        parameters[band] = fitted.x
        _, score, weight = terms(fitted.x)
        bread = np.linalg.inv(x.T @ (x * weight[:, None]))
        by_block = np.column_stack([np.bincount(block_id, weights=v) for v in score.T])
        influence[:, 2 * band:2 * band + 2] = by_block @ bread
    covariance = np.cov(influence, rowvar=False, ddof=1) * n_blocks
    return parameters, covariance


def intrinsic_scatter(residual, measured_covariance):
    """Estimate core transform covariance with known heteroscedastic measurement noise."""
    center = np.median(residual, axis=0)
    error = residual - center
    nmad = 1.4826 * np.median(np.abs(error), axis=0)
    core = (np.abs(error) <= 5 * np.maximum(nmad, 1e-6)).all(axis=1)
    if np.count_nonzero(core) < 16:
        raise ValueError('Too few passband residuals to measure the core covariance')
    empirical = error[core].T @ error[core] / np.count_nonzero(core)
    excess = empirical - measured_covariance[core].mean(axis=0)
    values, vectors = np.linalg.eigh(excess)
    covariance = (vectors * np.maximum(values, 0.)) @ vectors.T
    return covariance, nmad, core, excess


def magnitude_error(flux, ivar):
    return MAG_ERROR_FACTOR / (np.asarray(flux, dtype='f8') * np.sqrt(np.asarray(ivar, dtype='f8')))
