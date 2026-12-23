"""L5 two-way T112 step 0 (C0): the pure parts of ``tools/l5tw_t112_c0.py`` (README amendment A7: T105's wall-network machinery extended to eta 0.95, a stored comparator)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t112_c0 as C0  # noqa: E402


def test_station_list_extends_t105s_unchanged_and_holds_the_two_study_stations():
    import l5tw_t105_blade_run as R105

    assert C0.ETAS[: len(R105.ETAS)] == R105.ETAS  # T105's own list is kept as it is
    assert max(C0.ETAS) == pytest.approx(0.95)
    assert 0.7932 in C0.ETAS and 0.9483 in C0.ETAS
    assert C0.ETAS == sorted(C0.ETAS) and len(set(C0.ETAS)) == len(C0.ETAS)


def test_network_twist_of_constant_coefficients_is_the_closed_integral():
    zq = np.linspace(0.0, 100.0, 1001)
    one = np.ones_like(zq)
    z_st = np.array([29.25, 60.0, 90.0])
    tau = np.array([2e-3, 2e-3, 2e-3])
    got = C0.network_twist_deg(zq, 1.0e6 * one, 0.0 * one, 1.0e8 * one, z_st, tau, 0.0 * tau, 60.0, "const")
    assert got == pytest.approx(np.degrees(1.0e6 * 2e-3 / 1.0e8 * 60.0), rel=1e-9)
    zero = C0.network_twist_deg(zq, 1.0e6 * one, 0.0 * one, 1.0e8 * one, z_st, tau, 0.0 * tau, 60.0, "zero")
    assert zero == pytest.approx(np.degrees(1.0e6 * 2e-3 / 1.0e8 * (60.0 - 0.5 * 29.25)), rel=1e-6)  # the inboard value is ramped to zero at the root


def test_the_edgewise_part_adds_with_its_own_moment():
    zq = np.linspace(0.0, 100.0, 1001)
    one = np.ones_like(zq)
    z_st = np.array([29.25, 90.0])
    h = C0.network_twist_deg(zq, 1.0e6 * one, 2.0e5 * one, 1.0e8 * one, z_st, np.array([1e-3, 1e-3]), np.array([0.0, 0.0]), 50.0, "const")
    hc = C0.network_twist_deg(zq, 1.0e6 * one, 2.0e5 * one, 1.0e8 * one, z_st, np.array([1e-3, 1e-3]), np.array([5e-3, 5e-3]), 50.0, "const")
    assert hc - h == pytest.approx(np.degrees(2.0e5 * 5e-3 / 1.0e8 * 50.0), rel=1e-9)
