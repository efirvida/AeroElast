"""Pure helpers of the L5 two-way T43 regional twist swap (tools/l5tw_t43_region_swap.py): no BEM, no mesh, no snapshot."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t43_region_swap as R  # noqa: E402

X = np.linspace(0.05, 1.0, 20)


def test_weights_are_one_inboard_zero_outboard_and_linear_between():
    w = R.blend_weights(np.array([0.5, 0.675, 0.7, 0.725, 0.9]), 0.7, 0.025)
    assert w == pytest.approx([1.0, 1.0, 0.5, 0.0, 0.0])
    w = R.blend_weights(np.array([0.6875, 0.7125]), 0.7, 0.025)
    assert w == pytest.approx([0.75, 0.25])


def test_hard_step_has_no_ramp_and_puts_the_cut_strip_outboard():
    w = R.blend_weights(np.array([0.69, 0.7, 0.71]), 0.7, 0.0)
    assert w.tolist() == [1.0, 0.0, 0.0]


def test_weights_are_monotone_and_bounded():
    w = R.blend_weights(X, 0.65, 0.025)
    assert np.all(np.diff(w) <= 0) and w.min() >= 0.0 and w.max() <= 1.0


def test_weights_reject_a_negative_half_width():
    with pytest.raises(ValueError):
        R.blend_weights(X, 0.7, -0.01)


def test_blend_twist_takes_the_other_field_inboard_and_the_base_outboard():
    a, b = np.full(4, 1.0), np.full(4, 3.0)
    out = R.blend_twist(a, b, np.array([1.0, 0.5, 0.0, 0.0]))
    assert out.tolist() == [3.0, 2.0, 1.0, 1.0]


def test_blend_twist_rejects_a_shape_mismatch():
    with pytest.raises(ValueError):
        R.blend_twist(np.zeros(4), np.zeros(4), np.zeros(3))


def test_inboard_and_outboard_twists_add_up_to_the_all_span_swap_exactly_in_twist():
    """weights w and 1 - w: the two single-region twist increments sum to the all-span increment at every strip."""
    rng = np.random.default_rng(3)
    a, b = rng.normal(size=20), rng.normal(size=20)
    w = R.blend_weights(X, 0.7, 0.025)
    inc_in = R.blend_twist(a, b, w) - a
    inc_out = R.blend_twist(a, b, 1.0 - w) - a
    assert inc_in + inc_out == pytest.approx(b - a, abs=1e-14)


def test_pp_of_rigid_is_the_change_in_percent_of_the_rigid_value_per_quantity():
    rigid = {"thrust": 2.0e6, "torque": 20.0e6, "power": 16.0e6}
    base = {"thrust": 1.8e6, "torque": 19.0e6, "power": 15.0e6}
    case = {"thrust": 1.9e6, "torque": 19.2e6, "power": 14.4e6}
    pp = R.pp_of_rigid(case, base, rigid)
    assert pp == pytest.approx({"thrust": 5.0, "torque": 1.0, "power": -3.75})


def test_pp_of_rigid_equals_the_difference_of_the_two_deltas():
    rigid = {"thrust": 2.0e6, "torque": 20.0e6, "power": 16.0e6}
    base = {"thrust": 1.8e6, "torque": 19.0e6, "power": 15.0e6}
    case = {"thrust": 1.9e6, "torque": 19.2e6, "power": 14.4e6}
    pp = R.pp_of_rigid(case, base, rigid)
    for q in R.QTY:
        assert pp[q] == pytest.approx(100 * (case[q] / rigid[q] - 1) - 100 * (base[q] / rigid[q] - 1))


def test_to_units_converts_pp_to_mn_mnm_mw_through_the_rigid_value():
    rigid = {"thrust": 2.5e6, "torque": 20.0e6, "power": 16.0e6}
    u = R.to_units({"thrust": 2.0, "torque": -1.0, "power": 0.5}, rigid)
    assert u == pytest.approx({"thrust": 0.05, "torque": -0.2, "power": 0.08})


def test_closure_reports_the_residual_in_pp_and_as_a_share_of_the_all_span_swap():
    inb = {"thrust": 0.6, "torque": 0.3, "power": 0.3}
    out = {"thrust": 0.5, "torque": 0.8, "power": 0.8}
    allspan = {"thrust": 1.0, "torque": 1.0, "power": 2.0}
    c = R.closure(inb, out, allspan)
    assert c["residual_pp"] == pytest.approx({"thrust": 0.1, "torque": 0.1, "power": -0.9})
    assert c["residual_share_of_allspan"] == pytest.approx({"thrust": 0.1, "torque": 0.1, "power": -0.45})


def test_closure_of_an_exactly_additive_split_is_zero():
    a = {"thrust": 1.0, "torque": -2.0, "power": 3.0}
    c = R.closure({q: 0.25 * v for q, v in a.items()}, {q: 0.75 * v for q, v in a.items()}, a)
    assert all(abs(v) < 1e-15 for v in c["residual_pp"].values())


def test_share_is_nan_when_the_whole_is_zero_not_a_division_error():
    s = R.share({"thrust": 1.0, "torque": 1.0, "power": 1.0}, {"thrust": 2.0, "torque": 0.0, "power": -4.0})
    assert s["thrust"] == 0.5 and s["power"] == -0.25 and np.isnan(s["torque"])


def test_nearest_strip_picks_the_closest_r_over_R():
    x = np.array([0.5, 0.58, 0.61, 0.7])
    assert R.nearest_strip(x, 0.6) == 2
    assert R.nearest_strip(x, 0.1) == 0


def test_rr_divides_by_the_rotor_radius_of_the_t33_convention():
    assert R.R_ROTOR == 120.97
    assert R.rr(np.array([120.97, 60.485])).tolist() == [1.0, 0.5]


def test_gate_passes_inside_the_tolerance_and_raises_outside_with_the_name():
    R.check_gate("x", {"thrust": 1e-8, "torque": 0.0, "power": -1e-8}, 1e-6)
    with pytest.raises(RuntimeError, match="gate stored-delta"):
        R.check_gate("stored-delta", {"thrust": 1e-3, "torque": 0.0, "power": 0.0}, 1e-6)
