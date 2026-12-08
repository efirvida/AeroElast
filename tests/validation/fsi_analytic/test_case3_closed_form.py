"""Case 3 of the FSI analytic ladder, part A: the closed form of torsional divergence, checked on its own (no finite elements).

Reference: Hodges and Pierce, *Introduction to Structural Dynamics and Aeroelasticity* (Cambridge, 2002), static aeroelasticity
chapter, as stated in the "Divergence" section of Wikipedia "Aeroelasticity" (fetched 2026-12-08):
``theta'' + lam^2 theta = -lam^2 alpha0``, ``theta(0) = theta'(L) = 0``  =>  ``theta = alpha0 [tan(lam L) sin(lam y) + cos(lam y) - 1]``,
divergence at ``lam L = pi/2``.  The module derives the same expression from the equilibrium equation, so the tests below
substitute it back (symbolically), recover the tip expression, the divergence pressure and the one-way limit, derive the
``e < 0`` hyperbolic form, and bound the strip-discretised variant the production flow integrates.
"""

import numpy as np
import pytest
import sympy as sp

from tests.support.assertions import assert_residual_below
from tests.validation.fsi_analytic.case3_helpers import (
    TOLERANCE_ONE_WAY,
    Divergence,
    _min_integral,
    two_way_sensitivity,
)

WING = Divergence(gj=9.0e7, span=30.0, chord=1.0, e=0.25, lift_slope=2.0 * np.pi, alpha0=1.0e-3)


def _symbols():
    z, lam, length, a0 = sp.symbols("z lam l alpha0", positive=True)
    return z, lam, length, a0


def test_ode_boundary_conditions_and_tip_by_substitution():
    """The derived theta(z) satisfies theta'' + lam^2 theta = -lam^2 alpha0, theta(0) = 0, theta'(l) = 0 identically."""
    z, lam, length, a0 = _symbols()
    theta = a0 * (sp.cos(lam * z) + sp.tan(lam * length) * sp.sin(lam * z) - 1)
    ode = sp.simplify(sp.diff(theta, z, 2) + lam**2 * theta + lam**2 * a0)
    assert ode == 0
    assert sp.simplify(theta.subs(z, 0)) == 0
    assert sp.simplify(sp.diff(theta, z).subs(z, length)) == 0
    tip = sp.simplify(theta.subs(z, length) - a0 * (1 / sp.cos(lam * length) - 1))
    assert tip == 0


def test_hyperbolic_form_for_the_aerodynamic_centre_behind_the_axis():
    """With lam2 = -mu^2 the solution is alpha0 [cosh(mu z) - tanh(mu l) sinh(mu z) - 1] and its tip is alpha0 (1/cosh(mu l) - 1)."""
    z, mu, length, a0 = _symbols()
    theta = a0 * (sp.cosh(mu * z) - sp.tanh(mu * length) * sp.sinh(mu * z) - 1)
    assert (
        sp.simplify(sp.diff(theta, z, 2) - mu**2 * theta - mu**2 * a0) == 0
    )  # theta'' + lam2 theta = -lam2 alpha0, lam2 = -mu^2
    assert sp.simplify(theta.subs(z, 0)) == 0
    assert sp.simplify(sp.diff(theta, z).subs(z, length)) == 0
    assert sp.simplify(theta.subs(z, length) - a0 * (1 / sp.cosh(mu * length) - 1)) == 0


def test_code_matches_the_symbolic_solution_and_its_derivatives():
    """The implementation equals the symbolic expression, and satisfies the ODE through finite differences."""
    q = WING.q_from_ratio(0.6)
    z = np.linspace(0.0, WING.span, 4001)
    th = WING.theta(z, q)
    lam = np.sqrt(WING.lam2(q))
    expected = WING.alpha0 * (np.cos(lam * z) + np.tan(lam * WING.span) * np.sin(lam * z) - 1.0)
    assert_residual_below(
        np.max(np.abs(th - expected)) / np.max(np.abs(th)),
        tol=1e-14,
        kind="analytical",
        reference_name="the symbolic expression, evaluated in float64",
        what="theta(z) implementation",
    )
    h = z[1] - z[0]
    second = (th[2:] - 2.0 * th[1:-1] + th[:-2]) / h**2
    residual = second + WING.lam2(q) * (th[1:-1] + WING.alpha0)
    assert_residual_below(
        np.max(np.abs(residual)) / (WING.lam2(q) * WING.alpha0),
        tol=1e-5,
        kind="analytical",
        reference_name="theta'' + lam2 (theta + alpha0) = 0, central differences h = l/4000",
        what="ODE residual of the implementation",
    )
    assert th[0] == 0.0
    assert abs((th[-1] - th[-2]) / h) < 1e-3 * np.max(
        np.abs(np.gradient(th, h))
    )  # free tip: theta'(l) ~ 0


@pytest.mark.parametrize("ratio", [0.2, 0.4, 0.6, 0.8])
def test_tip_amplification_and_divergence_pressure(ratio):
    """Tip twist alpha0 (1/cos(lam l) - 1), lam l = (pi/2) sqrt(q/q_D); ratio to the one-way tip equals the closed expression."""
    q = WING.q_from_ratio(ratio)
    x = 0.5 * np.pi * np.sqrt(ratio)
    assert WING.lam2(q) == pytest.approx((x / WING.span) ** 2, rel=1e-13)
    tip = WING.alpha0 * (1.0 / np.cos(x) - 1.0)
    assert float(WING.theta(WING.span, q)) == pytest.approx(tip, rel=1e-12)
    one_way = WING.lam2(q) * WING.alpha0 * WING.span**2 / 2.0  # (q c e a alpha0 / GJ) l^2 / 2
    assert float(WING.theta_oneway(WING.span, q)) == pytest.approx(one_way, rel=1e-13)
    assert WING.tip_amplification(q) == pytest.approx(
        (1.0 / np.cos(x) - 1.0) / (x**2 / 2.0), rel=1e-12
    )
    assert WING.tip_amplification(q) > 1.0


def test_divergence_pressure_formula_and_blow_up():
    """q_D = pi^2 GJ / (4 l^2 e c a); theta(l) grows without bound as q -> q_D from below."""
    expected = np.pi**2 * WING.gj / (4.0 * WING.span**2 * WING.e * WING.chord * WING.lift_slope)
    assert WING.q_divergence == pytest.approx(expected, rel=1e-14)
    tips = [
        float(WING.theta(WING.span, WING.q_from_ratio(1.0 - d))) for d in (1e-1, 1e-2, 1e-3, 1e-4)
    ]
    assert tips == sorted(tips) and tips[-1] > 1e2 * tips[0]
    # past divergence the clamped-free closed form has no positive monotone meaning: lam l > pi/2 flips the tip sign
    assert float(WING.theta(WING.span, WING.q_from_ratio(1.2))) < 0.0


def test_one_way_limit_is_the_small_q_limit_of_the_two_way_solution():
    """theta_tw / theta_ow -> 1 as q -> 0, with the expansion 1 + (5/12) (lam l)^2 at the tip."""
    for ratio in (1e-6, 1e-4):
        q = WING.q_from_ratio(ratio)
        z = np.linspace(0.0, WING.span, 7)[1:]
        assert (
            np.max(np.abs(WING.theta(z, q) / WING.theta_oneway(z, q) - 1.0))
            < 2.0 * ratio * (np.pi / 2) ** 2
        )
    x2 = WING.lam2(WING.q_from_ratio(1e-4)) * WING.span**2
    assert WING.tip_amplification(WING.q_from_ratio(1e-4)) == pytest.approx(
        1.0 + 5.0 / 12.0 * x2, rel=1e-6
    )


def test_aerodynamic_centre_behind_the_axis_reduces_the_load():
    """e < 0: theta has the sign of e alpha0, |theta_tw| < |theta_ow| (feedback relieves), tip 1/cosh(mu l) - 1."""
    behind = Divergence(WING.gj, WING.span, WING.chord, -WING.e, WING.lift_slope, WING.alpha0)
    q = WING.q_from_ratio(0.6)  # the same q as the divergent wing at q/q_D = 0.6
    mu_l = np.sqrt(-behind.lam2(q)) * behind.span
    assert float(behind.theta(behind.span, q)) == pytest.approx(
        behind.alpha0 * (1.0 / np.cosh(mu_l) - 1.0), rel=1e-12
    )
    z = np.linspace(0.0, behind.span, 41)[1:]
    th, ow = behind.theta(z, q), behind.theta_oneway(z, q)
    assert np.all(th < 0.0) and np.all(ow < 0.0)
    assert np.all(np.abs(th) < np.abs(ow))
    assert 0.0 < behind.tip_amplification(q) < 1.0
    with pytest.raises(ValueError):
        _ = behind.q_divergence


def test_two_way_sensitivity_matches_numerical_derivative():
    """S(q/q_D) = d ln theta_tip / d ln lam2 (the tolerance propagation), by finite differences of the closed form."""
    for ratio in (0.2, 0.4, 0.6, 0.8):
        q = WING.q_from_ratio(ratio)
        h = 1e-6
        up = float(WING.theta(WING.span, q * (1 + h)))
        dn = float(WING.theta(WING.span, q * (1 - h)))
        numeric = (np.log(up) - np.log(dn)) / (np.log(1 + h) - np.log(1 - h))
        assert two_way_sensitivity(ratio) == pytest.approx(numeric, rel=1e-6)


def test_min_integral_is_the_exact_green_function_integral():
    a, b, z = 2.0, 5.0, np.array([0.0, 1.0, 2.0, 3.5, 5.0, 8.0])
    sym_s, sym_z = sp.symbols("s zz")
    for zi in z:
        exact = sp.integrate(sp.Min(zi, sym_s), (sym_s, a, b))
        assert float(_min_integral(zi, a, b)) == pytest.approx(float(exact), rel=1e-13, abs=1e-13)


@pytest.mark.parametrize("ratio", [0.2, 0.4, 0.6, 0.8])
def test_strip_discretisation_of_the_law_is_second_order_and_small_at_twenty_strips(ratio):
    """The production strip law (piecewise-constant lift read at the station) vs the continuous closed form.

    Measured on the closed form alone (maximum over the profile, normalised by the tip twist): at 20 strips 0.006 % at
    q/q_D = 0.2 rising to 0.10 % at 0.8, falling ~4x when the strip count doubles (second order).  The test asserts the order
    and that the error stays a tenth of the one-way tolerance budget (``TOLERANCE_ONE_WAY / 10``), so the strip law is not
    what the finite-element runs measure.
    """
    q = WING.q_from_ratio(ratio)
    z = np.linspace(0.0, WING.span, 61)
    errors = {}
    for n in (10, 20, 40):
        errors[n] = np.max(np.abs(WING.theta_at(z, q, n) - WING.theta(z, q))) / float(
            WING.theta(WING.span, q)
        )
    print(
        f"\nq/q_D={ratio}: strip-law error / tip twist, N = 10/20/40: {errors[10]:.2e} / {errors[20]:.2e} / {errors[40]:.2e}"
    )
    assert errors[20] < TOLERANCE_ONE_WAY / 10.0
    assert 3.0 < errors[10] / errors[20] < 5.0 and 3.0 < errors[20] / errors[40] < 5.0
