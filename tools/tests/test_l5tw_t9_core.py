"""L5 two-way T9: pure helpers of ``tools/l5tw_t9_core.py`` (closed forms, no ``aeroelast`` import).

``matrix_diff`` of equal matrices is zero and of a known perturbation equals the hand value on the free block only; ``peak_node_free`` ignores a
huge clamped-DOF reaction (the T8 diag mistake); ``newton_ls`` without line search is the T8 ``newton`` iteration by iteration, finds the root of a
cubic spring, and with the line search converges on an arctan residual where the full Newton diverges; ``fit_offset_slope`` recovers a constant
offset and a slope exactly."""

import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import csr_matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t8_core as C8  # noqa: E402
import l5tw_t9_core as C  # noqa: E402


def dense_solver(tangent):
    def solve(u, rhs, free):
        du = np.zeros_like(rhs)
        T = tangent(u)
        du[free] = np.linalg.solve(T[np.ix_(free, free)], rhs[free])
        return du

    return solve


def test_matrix_diff_equal_is_zero():
    A = csr_matrix(np.diag([1.0, 2.0, 3.0]) + 0.5)
    d = C.matrix_diff(A, A.copy(), np.arange(3))
    assert d["frob"] == 0.0 and d["inf"] == 0.0 and d["max_entry"] == 0.0 and d["nnz_diff"] == 0


def test_matrix_diff_known_perturbation_on_free_block_only():
    B = np.diag([4.0, 4.0, 4.0, 4.0])
    A = B.copy()
    A[1, 1] += 1.0  # free
    A[3, 3] += 100.0  # clamped: must not count
    d = C.matrix_diff(csr_matrix(A), csr_matrix(B), np.array([0, 1, 2]))
    assert d["frob"] == pytest.approx(1.0 / np.sqrt(3 * 16.0), rel=1e-14)
    assert d["inf"] == pytest.approx(1.0 / 4.0, rel=1e-14)
    assert d["max_entry"] == pytest.approx(1.0 / 4.0, rel=1e-14)
    assert d["nnz_diff"] == 1


def test_peak_node_free_ignores_the_clamped_reaction():
    dpn = 3
    R = np.zeros(12)
    R[0 * dpn + 1] = 1e6  # clamped node 0 (reaction)
    R[2 * dpn + 2] = -5.0
    R[3 * dpn + 0] = 2.0
    free = np.arange(dpn, 12)
    p = C.peak_node_free(R, free, dpn)
    assert (p["node"], p["dof_in_node"], p["value"]) == (2, 2, 5.0)
    assert (p["all_dofs_node"], p["all_dofs_value"]) == (0, 1e6)


def test_newton_ls_without_line_search_is_the_t8_newton():
    K0 = np.array([4.0, 3.0, 5.0])
    fint = lambda u: K0 * u + 2.0 * u**3  # noqa: E731
    tangent = lambda u: np.diag(K0 + 6.0 * u**2)  # noqa: E731
    f = np.array([1.0, 2.0, 0.5])
    free = np.arange(3)
    res = lambda u: fint(u) - f  # noqa: E731
    a = C.newton_ls(np.zeros(3), res, dense_solver(tangent), free, ref_norm=float(np.linalg.norm(f)), rtol=1e-12)
    b = C8.newton(np.zeros(3), res, dense_solver(tangent), free, ref_norm=float(np.linalg.norm(f)), rtol=1e-12)
    assert a["converged"] and b["converged"]
    assert a["iterations"] == b["iterations"]
    assert np.allclose(a["history"], b["history"], rtol=0, atol=0)
    assert np.allclose(fint(a["u"]), f, atol=1e-11)
    assert a["steps"] == [1.0] * a["iterations"]


def test_newton_ls_on_iter_sees_every_iteration():
    seen = []
    K = np.diag([2.0, 3.0])
    f = np.array([1.0, 1.0])
    out = C.newton_ls(np.zeros(2), lambda u: K @ u - f, dense_solver(lambda u: K), np.arange(2), ref_norm=1.0, rtol=1e-12,
                      on_iter=lambda it, u, R, r: seen.append((it, r)))
    assert out["converged"] and out["iterations"] == 1  # linear problem: one step
    assert [s[0] for s in seen] == [0, 1] and seen[1][1] < 1e-12


def test_line_search_rescues_the_arctan_where_full_newton_diverges():
    res = lambda u: np.arctan(u) - np.array([0.0])  # noqa: E731
    tangent = lambda u: np.diag(1.0 / (1.0 + u**2))  # noqa: E731
    u0 = np.array([2.0])  # |u0| > 1.39: the full Newton step overshoots and diverges
    free = np.arange(1)
    plain = C.newton_ls(u0, res, dense_solver(tangent), free, ref_norm=1.0, rtol=1e-10, max_it=4)  # |u| grows 2 -> 3.5 -> 14 -> 280 -> 1e5
    damped = C.newton_ls(u0, res, dense_solver(tangent), free, ref_norm=1.0, rtol=1e-10, max_it=15, line_search=True)
    assert not plain["converged"]
    assert damped["converged"] and abs(damped["u"][0]) < 1e-9
    assert min(damped["steps"]) < 1.0


def test_non_converged_newton_returns_the_start():
    res = lambda u: np.arctan(u)  # noqa: E731
    tangent = lambda u: np.diag(1.0 / (1.0 + u**2))  # noqa: E731
    u0 = np.array([5.0])
    out = C.newton_ls(u0, res, dense_solver(tangent), np.arange(1), ref_norm=1.0, rtol=1e-10, max_it=4)
    assert not out["converged"] and np.array_equal(out["u"], u0)


def test_fit_offset_slope_exact_and_validates():
    lams = np.array([0.001, 0.005, 0.01, 0.02])
    y = -2.5 + 17.0 * lams
    f = C.fit_offset_slope(lams, y)
    assert f["y0"] == pytest.approx(-2.5, abs=1e-12) and f["slope"] == pytest.approx(17.0, abs=1e-9) and f["resid"] < 1e-12
    with pytest.raises(ValueError):
        C.fit_offset_slope([0.01, 0.01], [1.0, 2.0])
