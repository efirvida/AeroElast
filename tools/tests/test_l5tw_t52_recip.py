"""L5 two-way T52 H-E1b reciprocity: pure helpers of ``tools/l5tw_t52_recip.py`` (work-conjugate asymmetry of two load / response pairs, matrix asymmetry)."""

import sys
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t52_recip as K  # noqa: E402


def _spd(n, seed, symmetric=True):
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(n, n))
    M = A @ A.T + n * np.eye(n)
    return M if symmetric else M + 0.3 * (A - A.T)


def test_work_asymmetry_is_zero_for_a_symmetric_operator():
    M = _spd(8, 0)
    fa, fb = np.random.default_rng(1).normal(size=(2, 8))
    ua, ub = np.linalg.solve(M, fa), np.linalg.solve(M, fb)
    assert K.work_asymmetry(fa, ua, fb, ub) == pytest.approx(0.0, abs=1e-12)


def test_work_asymmetry_sees_a_nonsymmetric_operator():
    M = _spd(8, 0, symmetric=False)
    fa, fb = np.random.default_rng(1).normal(size=(2, 8))
    ua, ub = np.linalg.solve(M, fa), np.linalg.solve(M, fb)
    assert K.work_asymmetry(fa, ua, fb, ub) > 1e-3


def test_work_asymmetry_is_relative_to_the_larger_work_term():
    # W_ab = fb.ua = 1.0 and W_ba = fa.ub = 0.9 -> |1.0 - 0.9| / 1.0
    fa, fb = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    ua, ub = np.array([0.0, 1.0]), np.array([0.9, 0.0])
    assert K.work_asymmetry(fa, ua, fb, ub) == pytest.approx(0.1)


def test_matrix_asymmetry_of_symmetric_and_skew_perturbed_sparse_matrices():
    M = sp.csr_matrix(_spd(6, 2))
    assert K.matrix_asymmetry(M) == pytest.approx(0.0, abs=1e-15)
    N = sp.csr_matrix(_spd(6, 2, symmetric=False))
    assert K.matrix_asymmetry(N) > 1e-3


def test_reading_symmetric_to_solver_precision_vs_code_finding():
    assert K.reading(1e-12, 1e-14).startswith("symmetric")
    assert K.reading(1e-6, 1e-14).startswith("NOT symmetric")
    assert K.reading(1e-12, 1e-8).startswith("NOT symmetric")
