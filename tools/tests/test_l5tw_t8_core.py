"""L5 two-way T8: the nonlinear static driver of ``tools/l5tw_t8_core.py`` (pure logic, closed forms).

Closed forms: a cubic-spring chain converges to the exact root in a handful of full Newton iterations and in ONE iteration when the
spring is linear; the centrifugal residual (load ``f0 + w^2 M u``, tangent ``K + K_SP`` with ``K_SP = -w^2 M``) gives the exact
softened static solution of a linear chain; the dead aero load at a small scale reproduces the linear response per unit load; the
continuation halves a step whose corrector fails and still reaches the target; a corrector that never converges is reported, not
returned as a solution; the per-unit increment is ``(u(lam) - u(0)) / lam``."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t8_core as C  # noqa: E402

K0 = np.array([4.0, 3.0, 5.0])
CUBIC = 2.0


def fint_cubic(u):
    return K0 * u + CUBIC * u**3


def dense_solver(tangent):
    """``solve(u, rhs) -> du`` of a dense tangent ``tangent(u)`` on the free dofs, zero elsewhere (the role the MUMPS factorisation plays)."""

    def solve(u, rhs, free):
        du = np.zeros_like(rhs)
        T = tangent(u)
        du[free] = np.linalg.solve(T[np.ix_(free, free)], rhs[free])
        return du

    return solve


def test_newton_cubic_reaches_the_exact_root():
    f = np.array([1.0, 2.0, 0.5])
    free = np.arange(3)
    res = C.newton(np.zeros(3), lambda u: fint_cubic(u) - f, dense_solver(lambda u: np.diag(K0 + 3 * CUBIC * u**2)), free, ref_norm=np.linalg.norm(f))
    assert res["converged"] and res["iterations"] <= 8
    assert np.allclose(fint_cubic(res["u"]), f, atol=1e-9)


def test_newton_linear_problem_is_one_step():
    f = np.array([1.0, 2.0, 0.5])
    res = C.newton(np.zeros(3), lambda u: K0 * u - f, dense_solver(lambda u: np.diag(K0)), np.arange(3), ref_norm=np.linalg.norm(f))
    assert res["converged"] and res["iterations"] <= 2
    assert np.allclose(res["u"], f / K0, rtol=1e-12)


def test_clamped_dof_is_left_alone():
    f = np.array([1.0, 2.0, 0.5])
    free = np.array([1, 2])
    res = C.newton(np.zeros(3), lambda u: fint_cubic(u) - f, dense_solver(lambda u: np.diag(K0 + 3 * CUBIC * u**2)), free, ref_norm=np.linalg.norm(f[free]))
    assert res["converged"] and res["u"][0] == 0.0


def test_non_convergence_is_reported():
    # a fixed (wrong) tangent of the wrong sign never converges
    f = np.array([1.0, 2.0, 0.5])
    res = C.newton(np.zeros(3), lambda u: fint_cubic(u) - f, dense_solver(lambda u: -np.diag(K0)), np.arange(3), ref_norm=np.linalg.norm(f), max_it=6)
    assert not res["converged"]


def test_rotating_residual_is_the_softened_linear_solution():
    """Linear chain, f_cf(u) = f0 + w^2 M u, dead aero lam f: (K - w^2 M) u = f0 + lam f exactly."""
    M, w2 = np.array([0.5, 0.4, 0.3]), 2.0
    f0, f = np.array([0.3, 0.1, 0.2]), np.array([1.0, -1.0, 0.5])
    Ksp = -w2 * M
    res_fn = C.make_residual(fint_lin := (lambda u: K0 * u), f_cf0=f0, ksp_apply=lambda u: Ksp * u, f_aero=f)
    solve = dense_solver(lambda u: np.diag(K0 + Ksp))
    for lam in (0.0, 0.01, 1.0):
        r = C.newton(np.zeros(3), lambda u, lam=lam: res_fn(u, lam), solve, np.arange(3), ref_norm=1.0)
        assert r["converged"]
        assert np.allclose(r["u"], (f0 + lam * f) / (K0 + Ksp), rtol=1e-10)
    assert fint_lin(np.ones(3)).shape == (3,)


def test_small_scale_is_the_linear_response_per_unit_load():
    f = np.array([1.0, 2.0, 0.5])
    res_fn = C.make_residual(fint_cubic, f_cf0=np.zeros(3), ksp_apply=lambda u: np.zeros(3), f_aero=f)
    solve = lambda u, rhs, free: dense_solver(lambda uu: np.diag(K0 + 3 * CUBIC * uu**2))(u, rhs, free)  # noqa: E731
    lam = 1e-4
    r = C.newton(np.zeros(3), lambda u: res_fn(u, lam), solve, np.arange(3), ref_norm=lam * np.linalg.norm(f))
    assert r["converged"]
    assert np.allclose(C.per_unit(r["u"], np.zeros(3), lam), f / K0, rtol=1e-6)
    r1 = C.newton(np.zeros(3), lambda u: res_fn(u, 1.0), solve, np.arange(3), ref_norm=np.linalg.norm(f))
    assert np.all(C.per_unit(r1["u"], np.zeros(3), 1.0) < f / K0)  # cubic hardening: the stiffening shows at full scale


def test_march_halves_a_failing_step_and_reaches_the_target():
    f = np.array([1.0, 2.0, 0.5])
    solve = dense_solver(lambda u: np.diag(K0 + 3 * CUBIC * u**2))
    calls = []

    def corrector(u0, lam, max_it):
        calls.append(lam)
        r = C.newton(u0, lambda u: fint_cubic(u) - lam * f, solve, np.arange(3), ref_norm=lam * np.linalg.norm(f), max_it=max_it)
        return r

    # allow 1 iteration only: the jump 0 -> 1 fails, so the march must bisect until the steps converge
    out = C.march(corrector, np.zeros(3), 0.0, [1.0], max_it=2, max_halvings=12)
    assert out["converged"] and np.isclose(out["lam"], 1.0)
    assert len(calls) > 1 and out["halvings"] >= 1
    assert np.allclose(fint_cubic(out["u"]), f, atol=1e-8)


def test_march_stops_when_the_step_cannot_be_halved_further():
    def corrector(u0, lam, max_it):
        return {"u": u0, "converged": False, "iterations": max_it, "residual": 1.0, "history": []}

    out = C.march(corrector, np.zeros(2), 0.0, [1.0], max_it=3, max_halvings=3)
    assert not out["converged"] and out["lam"] == 0.0


def test_march_records_every_target():
    f = np.array([1.0, 2.0, 0.5])
    solve = dense_solver(lambda u: np.diag(K0 + 3 * CUBIC * u**2))
    corrector = lambda u0, lam, max_it: C.newton(u0, lambda u: fint_cubic(u) - lam * f, solve, np.arange(3), ref_norm=lam * np.linalg.norm(f), max_it=max_it)  # noqa: E731
    out = C.march(corrector, np.zeros(3), 0.0, [0.25, 0.5, 1.0])
    assert [round(s["lam"], 12) for s in out["states"]] == [0.25, 0.5, 1.0]
    assert all(s["converged"] for s in out["states"])


def test_per_unit_requires_a_positive_scale():
    with pytest.raises(ValueError):
        C.per_unit(np.ones(2), np.zeros(2), 0.0)
    assert np.allclose(C.per_unit(np.array([2.0, 4.0]), np.array([1.0, 1.0]), 0.5), [2.0, 6.0])


def test_nonlinear_minus_linear_is_a_difference_of_two_scales():
    assert C.nl_minus_lin(np.array([1.0, 2.0]), np.array([0.5, 2.5])) == pytest.approx([0.5, -0.5])


def test_fraction_read_interpolates_the_strip_profile():
    r = np.array([0.0, 50.0, 100.0])
    y = np.array([0.0, 1.0, 4.0])
    out = C.at_fractions(r, y, (0.5, 0.75, 1.0))
    assert out[0.5] == pytest.approx(1.0) and out[0.75] == pytest.approx(2.5) and out[1.0] == pytest.approx(4.0)


def test_lumped_mass_is_the_translational_row_sum_over_three():
    # two nodes, 6 dof each; consistent-mass COO rows: node 0 translation rows sum to 3.0, a rotation row is ignored
    rows = np.array([0, 0, 1, 2, 3, 6, 7, 8])
    vals = np.array([1.0, 0.5, 0.75, 0.75, 9.0, 2.0, 2.0, 2.0])
    m = C.lumped_translational_mass(rows, vals, dpn=6, n_node=2)
    assert m == pytest.approx([3.0 / 3.0, 6.0 / 3.0])


def test_spin_softening_block_removes_the_axis_component():
    """K_SP u = -w^2 m (u - (a.u) a) node by node; symmetric; the flap (axis) displacement feels nothing."""
    m, w, axis = np.array([2.0, 3.0]), 0.8, np.array([0.0, 1.0, 0.0])
    r, c, v = C.ksp_coo(m, dpn=6, axis=axis, omega=w)
    n = 12
    K = np.zeros((n, n))
    np.add.at(K, (r, c), v)
    assert np.allclose(K, K.T)
    u = np.zeros(n)
    u[0:3] = [1.0, 2.0, 3.0]
    u[6:9] = [-1.0, 0.5, 0.25]
    Ku = K @ u
    assert Ku[0:3] == pytest.approx(-w**2 * 2.0 * np.array([1.0, 0.0, 3.0]))
    assert Ku[6:9] == pytest.approx(-w**2 * 3.0 * np.array([-1.0, 0.0, 0.25]))
    assert not np.any(Ku[3:6]) and not np.any(Ku[9:12])  # rotations carry no spin softening


def test_stall_at_a_noise_floor_is_accepted_only_when_asked():
    """The residual cannot go below 2e-9 (round-off of f_int); with ``stall_rel`` the solve ends converged, without it the iteration cap is hit."""
    f = np.array([1.0, 2.0, 0.5])
    rng = np.random.default_rng(3)

    def noisy(u):
        return fint_cubic(u) - f + 2e-9 * rng.standard_normal(3)

    solve = dense_solver(lambda u: np.diag(K0 + 3 * CUBIC * u**2))
    kw = {"ref_norm": np.linalg.norm(f), "rtol": 1e-12, "etol": 0.0, "max_it": 12}
    strict = C.newton(np.zeros(3), noisy, solve, np.arange(3), **kw)
    loose = C.newton(np.zeros(3), noisy, solve, np.arange(3), stall_rel=1e-6, **kw)
    assert not strict["converged"]
    assert loose["converged"] and loose.get("stalled") and np.allclose(fint_cubic(loose["u"]), f, atol=1e-7)


def test_log_is_called_every_iteration():
    seen = []
    f = np.array([1.0, 2.0, 0.5])
    C.newton(np.zeros(3), lambda u: fint_cubic(u) - f, dense_solver(lambda u: np.diag(K0 + 3 * CUBIC * u**2)), np.arange(3), ref_norm=1.0, log=lambda *a: seen.append(a))
    assert len(seen) >= 3
