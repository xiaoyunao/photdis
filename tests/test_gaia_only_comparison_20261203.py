from pathlib import Path
import sys

import numpy as np
from scipy.special import ndtr

ROOT = Path(__file__).resolve().parents[1]
for folder in ('scripts', 'scripts/physical_priors_20261202', 'scripts/gaia_only_comparison_20261203'):
    sys.path.insert(0, str(ROOT / folder))

from paired_evaluation import routed_pdf
from truncation import log_selection


def test_truncated_parallax_normalization_for_a_narrow_distance_bin():
    mu = 10.0
    error = 1.0 / 15
    edges = np.array([mu - 1.e-7, mu + 1.e-7])
    mass = np.ones(1)
    for low, high in [(10, 20), (20, np.inf)]:
        truth = ndtr(15 - low) - ndtr(15 - high)
        np.testing.assert_allclose(np.exp(log_selection(edges, mass, error, low, high)), truth, rtol=1.e-8)


def test_routing_preserves_native_bin_probabilities_and_optical_fallback():
    def pdf(rows, mass, start):
        rows = np.asarray(rows)
        m = np.tile(mass, (len(rows), 1))
        edges = np.tile(np.arange(len(mass) + 1) + start, (len(rows), 1))
        return dict(row=rows, supported=np.isin(np.arange(5), rows), mass=m, mu_edges=edges,
                    mu=np.full((len(rows), 5), start))
    optical = pdf([0, 1, 2], [.1, .2, .7], 10)
    wise = pdf([0, 3], [.8, .2], 12)
    z = routed_pdf(dict(w1=np.array([True, False, True, True, False])), optical, wise)
    np.testing.assert_array_equal(z['row'], [0, 1, 2, 3])
    np.testing.assert_array_equal(z['supported'], [True, True, True, True, False])
    np.testing.assert_array_equal(z['mu'][:, 2], [12, 10, 10, 12])
    np.testing.assert_allclose(z['mass'][[0, 3]], [[.8, .2, 0]]*2)
    np.testing.assert_allclose(z['mass'][[1, 2]], [[.1, .2, .7]]*2)
    assert (np.diff(z['mu_edges']) > 0).all()
