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


def test_the_energy_step_stops_the_overshoot_of_a_soft_spring_that_stiffens():
    """f = 1e-3 u + u^3: soft at rest, so the first full step is a hundred times too long."""
    load = 0.1
    residual = lambda u: 1e-3 * u + u**3 - load  # noqa: E731
    tangents = []

    def solve(u, rhs):
        tangents.append(u)
        return rhs / (1e-3 + 3 * u**2)

    u = nl.newton(np.zeros(1), residual, solve, load, 1e-10, 30)
    assert u is not None and abs(residual(u)[0]) <= 1e-10 * load and len(tangents) <= 8


def test_a_step_starts_from_the_line_through_the_last_two_states():
    starts = []

    def eq(u, level, robust):
        starts.append((round(level, 6), float(u)))
        return 3.0 * level  # a linear path: the extrapolated start is already the answer

    nl.advance(1.5, 0.5, 0.75, eq, before=(0.25, 0.75))
    assert starts == [(0.75, 2.25)]
    starts.clear()
    nl.advance(1.5, 0.5, 1.5, eq, before=(0.25, 0.75))
    assert starts == [(1.5, 2.25)]  # capped at one step length


def test_advance_reports_the_last_level_reached_when_everything_fails():
    u, got, ok = nl.advance(0, 0.0, 1.0, lambda u, level, robust: u if level <= 0.25 else None, halvings=3)
    assert not ok and got == 0.25


def test_march_follows_two_loads_applied_together_and_resumes_where_it_stopped():
    """Truss with a second, linear load -s * k * u, as the centrifugal term K_SP u: both grow with s."""
    k, seen = 0.02, []

    def eq(u, s, robust):
        seen.append(round(s, 6))
        residual = lambda v: fint(v) + s * k * v - s * 0.8 * LIMIT  # noqa: E731
        return nl.newton(u, residual, lambda v, rhs, diag=0.0: rhs / (tangent(v) + s * k + diag), LIMIT, 1e-12, 60)

    u, s, ok = nl.march(np.zeros(1), 0.0, eq)
    assert ok and s == 1.0 and seen == list(nl.MU_PATH)
    assert fint(u[0]) + k * u[0] == pytest.approx(0.8 * LIMIT, rel=1e-9)
    seen.clear()
    half = eq(np.zeros(1), 0.5, False)
    again, s, ok = nl.march(half, 0.5, eq)
    assert ok and seen == [0.5, *[x for x in nl.MU_PATH if x > 0.5]] and again[0] == pytest.approx(u[0], rel=1e-8)


def test_states_of_one_load_path_are_not_continued_on_the_other(tmp_path):
    nl.same_path({"states": []}, True, tmp_path)
    nl.same_path({"states": [1]}, False, tmp_path)  # a log older than the option
    nl.same_path({"states": [1], "together": True}, True, tmp_path)
    for doc, together in (({"states": [1]}, True), ({"states": [1], "together": True}, False)):
        with pytest.raises(SystemExit):
            nl.same_path(doc, together, tmp_path)


class _Counting:
    """The truss tangent with a kept value, counting how often it is formed."""

    def __init__(self):
        self.formed, self.k = 0, None

    def __call__(self, u, rhs, diag=0.0):
        self.formed += 1
        self.k = tangent(u) + diag
        return rhs / self.k

    def again(self, rhs):
        return rhs / self.k


def test_a_kept_tangent_reaches_the_same_state_with_fewer_tangents():
    residual, _ = problem(0.8 * LIMIT)
    every, kept = _Counting(), _Counting()
    a = nl.newton(np.zeros(1), residual, every, LIMIT, 1e-12, 60)
    b = nl.newton(np.zeros(1), residual, kept, LIMIT, 1e-12, 60, keep=0.5)
    assert b[0] == pytest.approx(a[0], rel=1e-9) and kept.formed < every.formed


def test_pseudo_time_with_a_kept_tangent_crosses_the_snap_through_too():
    p = 1.2 * LIMIT
    residual, _ = problem(p)
    start = nl.newton(np.zeros(1), problem(0.95 * LIMIT)[0], _Counting(), LIMIT, 1e-12, 30)
    u, ok = nl.pseudo_time(start, residual, _Counting(), np.ones(1), LIMIT, 1e-10, 1.0, 400, keep=0.5)
    assert ok and u[0] > 2 * H and fint(u[0]) == pytest.approx(p, rel=1e-8)


class _Dense:
    def __init__(self, tangent):
        self.tangent, self.formed = tangent, 0

    def __call__(self, u, rhs):
        self.formed += 1
        self.k = self.tangent(u)
        return self.again(rhs)

    def again(self, rhs):
        return np.linalg.solve(self.k, rhs)


def test_minimise_solves_a_soft_bending_mode_tied_to_a_stiff_membrane_with_few_tangents():
    """Energy 1/2 A (x + y^2)^2 + 1/2 b y^2 - p y, a panel that bends (y) and stretches (x).

    ``A y^2 / b`` is the square of the deflection in wall thicknesses: 100 here, ten thicknesses, more than a panel of the blade
    moves in one load step.
    """
    A, b, p = 1100.0, 1.0, 0.3

    def residual(u):
        x, y = u
        e = x + y**2
        return np.array([A * e, 2 * A * e * y + b * y - p])

    def tangent(u):
        x, y = u
        return np.array([[A, 2 * A * y], [2 * A * y, 4 * A * y**2 + 2 * A * (x + y**2) + b]])

    solve = _Dense(tangent)
    u = nl.minimise(np.zeros(2), residual, solve, p, 1e-6, tangents=4)
    assert u is not None and u[1] == pytest.approx(p / b, rel=1e-5) and u[0] == pytest.approx(-((p / b) ** 2), rel=1e-5)


def test_minimise_refuses_a_state_that_is_not_a_minimum():
    assert nl.minimise(np.zeros(1), lambda u: -u - 1.0, _Dense(lambda u: np.array([[-1.0]])), 1.0, 1e-8) is None
