"""Load march of the nonlinear static (logs/nl_blade/PRESET.md) on a von Mises truss, whose snap-through is known in closed form."""

import numpy as np
import pytest

from tools import nlblade_march as nl

H, B = 0.2, 1.0  # rise and half span; bar stiffness EA = 1
L0 = np.hypot(H, B)


def fint(u):
    """Vertical internal force of a two-bar shallow truss pushed down by ``u`` (Green-Lagrange strain)."""
    y = H - u
    strain = (y**2 - H**2) / (2 * L0**2)
    return -2.0 * strain * y / L0


def tangent(u):
    y = H - u
    return 2.0 * (y**2 / L0**2 + (y**2 - H**2) / (2 * L0**2)) / L0


LIMIT = 2.0 * H**3 / (3 * np.sqrt(3) * L0**3)


def problem(p):
    return (lambda u: fint(u) - p), (lambda u, rhs, diag=0.0: rhs / (tangent(u) + diag))


def test_newton_reaches_the_equilibrium_below_the_limit_load():
    residual, solve = problem(0.5 * LIMIT)
    u = nl.newton(np.zeros(1), residual, solve, LIMIT, 1e-12, 30)
    assert abs(residual(u)[0]) <= 1e-12 * LIMIT and 0 < u[0] < H


def test_pseudo_time_crosses_the_snap_through_and_leaves_no_artificial_stiffness():
    p = 1.2 * LIMIT  # no equilibrium on the near side
    residual, solve = problem(p)
    start = nl.newton(np.zeros(1), *problem(0.95 * LIMIT), LIMIT, 1e-12, 30)
    u, ok = nl.pseudo_time(start, residual, solve, np.ones(1), LIMIT, 1e-10, 1.0, 200)
    assert ok and u[0] > 2 * H  # past the inverted shape: the stable far branch
    assert fint(u[0]) == pytest.approx(p, rel=1e-8)
    assert tangent(u[0]) > 0


def test_advance_uses_the_robust_solver_only_after_the_halvings():
    calls = []

    def eq(u, level, robust):
        calls.append((round(level, 4), robust))
        return u + 1 if robust or level <= 0.5 else None

    u, got, ok = nl.advance(0, 0.0, 1.0, eq, halvings=2)
    assert ok and got == 1.0
    assert calls[:2] == [(1.0, False), (0.5, False)] and any(r for _, r in calls)


def test_advance_reports_the_last_level_reached_when_everything_fails():
    u, got, ok = nl.advance(0, 0.0, 1.0, lambda u, level, robust: u if level <= 0.25 else None, halvings=3)
    assert not ok and got == 0.25
