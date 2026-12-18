"""L5 T68 (odd/tasks/l5-two-way.md S5 S11): B4 / B5 of logs/l5_twoway/t68/README.md (sections 2.2, 2.6): loads by span of ours against OpenFAST's AeroDyn per-node loads.

Pure helpers of ``tools/l5tw_t68_loads.py``: the common-weights contributions of strip loads (CCBlade's integrals with the strips' reference widths and levers), the deformed radial coordinate of an
OpenFAST node (README 2.6 B4-def), the reconstruction gate G-B4, and the cumulative section moment of a load distribution (B5)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t68_loads as K  # noqa: E402


def test_common_contributions_of_uniform_strip_loads_match_the_ccblade_integrals():
    """Np = 100, Tp = 10 N/m on strips of width 2 m at r = 5, 7, 9 (hub datum), cone 4 deg, 3 blades: thrust = 3 Np w cos(g) each, torque = 3 Tp w r cos(g) each."""
    g = np.cos(np.radians(4.0))
    c = K.common_contributions(np.full(3, 100.0), np.full(3, 10.0), np.array([5.0, 7.0, 9.0]), np.full(3, 2.0), 4.0)
    assert c["thrust"] == pytest.approx([3 * 100.0 * 2.0 * g] * 3)
    assert c["torque"] == pytest.approx([3 * 10.0 * 2.0 * r * g for r in (5.0, 7.0, 9.0)])


def test_deformed_radial_coordinate_adds_the_flap_and_the_shortening():
    """z' = cos(g) (3.97 + z + s) + sin(g) flap; reference geometry (no displacement) is cos(g) (3.97 + z)."""
    z = np.array([0.0, 50.0, 100.0])
    ref = K.radial_coordinate(z, np.zeros(3), np.zeros(3), 4.0)
    assert ref == pytest.approx(np.cos(np.radians(4.0)) * (3.97 + z))
    d = K.radial_coordinate(z, np.array([0.0, 2.0, 10.0]), np.array([0.0, -0.1, -1.0]), 4.0)
    assert d == pytest.approx(np.cos(np.radians(4.0)) * (3.97 + z + np.array([0.0, -0.1, -1.0])) + np.sin(np.radians(4.0)) * np.array([0.0, 2.0, 10.0]))


def test_gate_b4_thresholds_are_one_percent_and_a_tenth_of_a_pp():
    good = K.gate_b4({"thrust": 1.005, "torque": 0.995}, {"thrust": 1.0, "torque": 1.0}, {"D1": -4.05, "D3": -12.0}, {"D1": -4.0, "D3": -12.05})
    assert good["pass"] is True
    bad_total = K.gate_b4({"thrust": 1.011, "torque": 1.0}, {"thrust": 1.0, "torque": 1.0}, {"D1": -4.0, "D3": -12.0}, {"D1": -4.0, "D3": -12.0})
    assert bad_total["pass"] is False
    bad_d = K.gate_b4({"thrust": 1.0, "torque": 1.0}, {"thrust": 1.0, "torque": 1.0}, {"D1": -4.0, "D3": -12.0}, {"D1": -4.11, "D3": -12.0})
    assert bad_d["pass"] is False


def test_cumulative_moment_of_a_uniform_load_is_the_hand_integral():
    """q = 10 N/m on s = 0..10 (trapezoid nodes every 1 m): the moment about s = 0 is q L^2 / 2 = 500, about s = 5 it is 125; the profile is non-increasing to zero at the tip."""
    s = np.linspace(0.0, 10.0, 11)
    m = K.cumulative_moment(s, np.full(11, 10.0))
    assert m[0] == pytest.approx(500.0)
    assert m[5] == pytest.approx(125.0)
    assert m[-1] == pytest.approx(0.0)


def test_compliance_ratio_is_the_deflection_over_the_root_moment_of_ours_against_the_reference():
    r = K.compliance_ratio(deflection_ours=1.2, moment_ours=100.0, deflection_ref=1.5, moment_ref=100.0)
    assert r == pytest.approx(0.8)
    assert K.compliance_ratio(1.2, 90.0, 1.5, 100.0) == pytest.approx((1.2 / 90.0) / (1.5 / 100.0))


def test_load_difference_table_interpolates_flexible_minus_rigid_to_the_stations():
    r = np.array([10.0, 20.0, 30.0, 40.0])
    flex = np.array([5.0, 6.0, 7.0, 8.0])
    rigid = np.array([4.0, 4.0, 4.0, 4.0])
    out = K.delta_load_at(r, flex, rigid, (0.5, 0.75), r_ref=40.0)
    assert out == pytest.approx([2.0, 3.0])  # r = 20: 6 - 4; r = 30: 7 - 4
