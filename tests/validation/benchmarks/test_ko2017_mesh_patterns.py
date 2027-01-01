"""The distorted meshes of the Ko et al. (2017) benchmarks, against the drawings of the paper."""

import numpy as np

from tests.validation.benchmarks.test_ko2017_performance import _oblique_grid


def test_distorted_patterns_are_the_drawn_ones():
    """N = 4 patterns read off Fig. 3(c) and Fig. 9(c) of the paper: oblique lines, not a graded rectangle."""
    u, v = _oblique_grid(4, 4, bottom=1, top=-1, left=1, right=-1)  # Fig. 3(c), origin at A
    np.testing.assert_allclose(u[:, 0], [0.0, 0.1, 0.3, 0.6, 1.0], atol=1e-14)
    np.testing.assert_allclose(u[:, -1], [0.0, 0.4, 0.7, 0.9, 1.0], atol=1e-14)
    np.testing.assert_allclose(v[0], [0.0, 0.1, 0.3, 0.6, 1.0], atol=1e-14)
    np.testing.assert_allclose(v[-1], [0.0, 0.4, 0.7, 0.9, 1.0], atol=1e-14)
    np.testing.assert_allclose((u[2, 2], v[2, 2]), (0.5, 0.5), atol=1e-14)  # the centre, by symmetry
    u, v = _oblique_grid(4, 4, bottom=1, top=-1)  # Fig. 9(c), origin at A, AB along u
    np.testing.assert_allclose(u[1], [0.1, 0.175, 0.25, 0.325, 0.4], atol=1e-14)
    np.testing.assert_allclose(v[1], [0.0, 0.25, 0.5, 0.75, 1.0], atol=1e-14)
