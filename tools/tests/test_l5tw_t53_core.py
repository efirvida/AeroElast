"""L5 two-way T53 (S5 S15 S16): pure helpers of ``tools/l5tw_t53_core.py``.

The rules they implement are written in ``logs/l5_twoway/t53/README.md`` Part A before any number of the task was computed:
the own-ring station read with its NaN rule, the TE-panel node cut, the +/-0.04 deg INSIDE verdict, the S5 5 % verdict, the user's pre-set reading of the
nonlinearity term, the three mechanism tests (definition share, order in the load, load groups) and the spanwise build-up.
"""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t53_core as T  # noqa: E402
import twist_p1 as TP  # noqa: E402

# ---------------------------------------------------------------------------------------------------------------
# station read
# ---------------------------------------------------------------------------------------------------------------


def test_station_value_is_linear_between_the_bracketing_strips():
    ref_r = [100.0, 110.0, 120.0]
    v, lo, hi = T.station_value(ref_r, [-1.0, -3.0, -9.0], 105.0)
    assert v == pytest.approx(-2.0)
    assert (lo, hi) == (0, 1)


def test_station_value_on_a_strip_returns_that_strip():
    v, lo, hi = T.station_value([100.0, 110.0, 120.0], [-1.0, -3.0, -9.0], 110.0)
    assert v == pytest.approx(-3.0)
    assert lo in (0, 1) and hi in (1, 2)


def test_station_value_is_nan_when_a_bracketing_strip_has_no_read():
    v, lo, hi = T.station_value([100.0, 110.0, 120.0], [-1.0, float("nan"), -9.0], 105.0)
    assert math.isnan(v)
    assert (lo, hi) == (0, 1)


def test_station_value_ignores_a_nan_strip_that_does_not_bracket():
    v, _, _ = T.station_value([100.0, 110.0, 120.0], [-1.0, -3.0, float("nan")], 105.0)
    assert v == pytest.approx(-2.0)


def test_station_value_outside_the_strips_is_an_error():
    with pytest.raises(ValueError):
        T.station_value([100.0, 110.0], [-1.0, -3.0], 125.0)


# ---------------------------------------------------------------------------------------------------------------
# TE panel cut
# ---------------------------------------------------------------------------------------------------------------


def test_te_keep_mask_drops_nodes_aft_of_the_trailing_outer_junction():
    f = np.array([0.0, 0.1, 0.2, 0.35, 0.5, 1.0])
    window = (0.7, 0.4, 0.8, 0.2)  # (f_web_a, f_web_b, f_max, f_min)
    keep = T.te_keep_mask(f, window)
    assert keep.tolist() == [False, False, True, True, True, True]


def test_te_keep_mask_keeps_the_junction_node_itself():
    f = np.array([0.1, 0.2 - 1e-12, 0.5])
    keep = T.te_keep_mask(f, (0.7, 0.4, 0.8, 0.2))
    assert keep.tolist() == [False, True, True]


def test_te_keep_mask_without_window_is_none():
    assert T.te_keep_mask(np.array([0.0, 1.0]), None) is None


# ---------------------------------------------------------------------------------------------------------------
# verdicts
# ---------------------------------------------------------------------------------------------------------------


def test_inside_is_symmetric_and_inclusive_at_the_tolerance():
    assert T.inside_f2(-3.30, -3.3232, 0.04)["inside"]
    assert T.inside_f2(-3.3631, -3.3232, 0.04)["inside"] is True
    assert T.inside_f2(-3.3633, -3.3232, 0.04)["inside"] is False
    assert T.inside_f2(-3.2833, -3.3232, 0.04)["inside"] is True
    assert T.inside_f2(-3.2831, -3.3232, 0.04)["inside"] is False
    out = T.inside_f2(-3.2874, -3.3232, 0.04)
    assert out["D"] == pytest.approx(0.0358)
    assert out["inside"]


def test_inside_nan_read_is_not_inside():
    assert T.inside_f2(float("nan"), -3.3, 0.04)["inside"] is False


def test_h3a_is_confirmed_only_when_every_field_is_inside():
    assert T.h3a_confirmed([True, True, True]) is True
    assert T.h3a_confirmed([True, False, True]) is False
    assert T.h3a_confirmed([]) is False


def test_s5_error_and_verdict_use_the_reference_magnitude_and_the_5_percent_band():
    assert T.s5_error_pct(-4.28891, -3.67061) == pytest.approx(16.845, abs=1e-3)
    assert T.s5_error_pct(-3.67061 * 1.05, -3.67061) == pytest.approx(5.0)
    assert T.s5_verdict(16.845) == "RED"
    assert T.s5_verdict(5.0) == "PASS"
    assert T.s5_verdict(-5.0000001) == "RED"
    assert T.s5_verdict(float("nan")) == "NOT READ"


def test_mesh_band_flag_is_one_percent_of_the_reference():
    assert T.mesh_band_inside(-4.2712, -4.2599, -3.67061) is True  # 0.0113 < 0.0367
    assert T.mesh_band_inside(-3.2874, -3.3354, -3.67061) is False  # 0.0480 > 0.0367


# ---------------------------------------------------------------------------------------------------------------
# H-W3b readings
# ---------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("d_nl", "status"),
    [
        (-0.466, "model_difference"),
        (-0.4, "model_difference"),
        (-0.3999, "unexplained"),
        (+0.5, "unexplained"),
        (0.0, "unexplained"),
    ],
)
def test_user_reading_needs_at_least_0_4_deg_and_the_sign_of_the_term(d_nl, status):
    assert T.nl_reading(d_nl)["status"] == status


def test_user_reading_reports_the_size_always():
    assert T.nl_reading(-0.2)["size_deg"] == pytest.approx(0.2)


def test_rescaled_total_adds_the_response_over_the_scale_to_the_base():
    base = np.array([1.0, 2.0])
    assert T.rescaled_total(base, base + 0.01 * np.array([3.0, 4.0]), 0.01) == pytest.approx(
        base + [3.0, 4.0]
    )
    with pytest.raises(ValueError):
        T.rescaled_total(base, base, 0.0)


def test_definition_share_classes():
    assert T.share_class(0.10) == "definition"
    assert T.share_class(0.25) == "mixed"
    assert T.share_class(0.75) == "mixed"
    assert T.share_class(0.80) == "own_axis"
    assert T.share_class(float("nan")) == "not_defined"


def test_definition_share_is_the_ratio_of_the_two_differences():
    assert T.definition_share(-0.40, -0.466) == pytest.approx(0.40 / 0.466)
    assert math.isnan(T.definition_share(-0.1, 0.0))


def test_order_exponent_recovers_a_power_law_and_its_class():
    s = np.array([1.0, 0.75, 0.5, 0.25])
    for p, cls in ((1.0, "quadratic"), (2.0, "cubic"), (1.5, "mixed")):
        n = T.order_exponent(s, -0.5 * s**p)
        assert n == pytest.approx(p)
        assert T.order_class(n) == cls
    assert T.order_class(0.7) == "quadratic" and T.order_class(1.3) == "quadratic"
    assert T.order_class(1.7) == "cubic" and T.order_class(2.3) == "cubic"
    assert T.order_class(float("nan")) == "not_defined"


def test_order_exponent_needs_two_nonzero_differences():
    assert math.isnan(T.order_exponent([1.0, 0.5], [0.0, 0.0]))
    assert math.isnan(T.order_exponent([1.0], [-0.1]))


def test_group_rows_keeps_only_the_named_force_or_moment_columns():
    rows = np.arange(1.0, 22.0).reshape(3, 7)  # eta, Fx Fy Fz Mx My Mz
    flap = T.group_rows(rows, "flap")
    edge = T.group_rows(rows, "edge")
    rest = T.group_rows(rows, "rest")
    assert flap[:, 0].tolist() == rows[:, 0].tolist()
    assert (flap[:, 1] == rows[:, 1]).all() and (flap[:, 2:] == 0).all()
    assert (edge[:, 2] == rows[:, 2]).all() and (edge[:, 1] == 0).all() and (edge[:, 3:] == 0).all()
    assert (rest[:, 3:] == rows[:, 3:]).all() and (rest[:, 1:3] == 0).all()
    assert flap[:, 1:].sum() + edge[:, 1:].sum() + rest[:, 1:].sum() == pytest.approx(
        rows[:, 1:].sum()
    )
    assert rows[0, 1] == 2.0  # the input is not modified
    with pytest.raises(ValueError):
        T.group_rows(rows, "bogus")


def test_group_shares_cross_and_named_group():
    out = T.group_split(-0.50, {"flap": -0.40, "edge": -0.02, "rest": -0.03})
    assert out["cross"] == pytest.approx(-0.05)
    assert out["shares"]["flap"] == pytest.approx(0.8)
    assert out["named"] == "flap"
    assert out["interaction"] is False
    out2 = T.group_split(-0.50, {"flap": -0.10, "edge": -0.05, "rest": -0.05})
    assert out2["named"] is None
    assert out2["interaction"] is True  # |cross| = 0.30 >= 50 % of 0.50


def test_group_split_with_zero_total_has_no_shares():
    out = T.group_split(0.0, {"flap": 0.0})
    assert out["named"] is None and out["interaction"] is False


def test_build_height_is_where_the_cumulative_difference_reaches_the_fractions():
    z = np.array([0.0, 10.0, 20.0, 30.0, 40.0])
    delta = np.array([0.0, 1.0, 3.0, 4.0, 4.0])  # value at the station = delta at z = 30 (4.0)
    out = T.build_height(z, delta, 30.0, (0.5, 0.9))
    assert out[0.5] == pytest.approx(15.0)  # 2.0 at z = 15 by linear interpolation
    assert out[0.9] == pytest.approx(26.0)  # 3.6 between z = 20 (3.0) and z = 30 (4.0)


def test_build_height_is_nan_for_a_zero_total():
    out = T.build_height(np.array([0.0, 1.0]), np.zeros(2), 1.0, (0.5,))
    assert math.isnan(out[0.5])


# ---------------------------------------------------------------------------------------------------------------
# rotation definitions
# ---------------------------------------------------------------------------------------------------------------


def _wm(R):
    q = TP.rot_to_quat(R)
    return 4.0 * q[1:] / (1.0 + q[0])


def test_tangent_twist_of_a_pure_z_rotation_equals_the_wm_z_angle():
    psi = np.radians(3.7)
    c = np.array([[0.0, 0.0, 4.0 * math.tan(psi / 4.0)]])
    assert T.tangent_twist_deg(c, np.array([[0.0, 0.0, 1.0]]))[0] == pytest.approx(
        math.degrees(psi), abs=1e-12
    )
    assert T.rdzr_deg(c)[0] == pytest.approx(math.degrees(psi), abs=1e-12)


def test_tangent_twist_removes_the_swing_that_rdzr_keeps():
    ez = np.array([0.0, 0.0, 1.0])
    swing = TP.rotation_matrix([1.0, 0.0, 0.0], 0.3)
    t_def = swing @ ez
    psi = np.radians(4.0)
    R = TP.rotation_matrix(t_def, psi) @ swing
    c = _wm(R)[None, :]
    tw = T.tangent_twist_deg(c, ez[None, :])[0]
    assert tw == pytest.approx(4.0, abs=1e-9)
    # the z component of the same rotation is not the twist about the deformed axis
    assert abs(T.rdzr_deg(c)[0] - 4.0) > 1e-3


def test_tangent_twist_rejects_a_shape_mismatch():
    with pytest.raises(ValueError):
        T.tangent_twist_deg(np.zeros((3, 3)), np.zeros((2, 3)))


def test_component_rows_keep_only_the_named_columns_and_the_station_coordinate():
    rows = np.arange(1.0, 22.0).reshape(3, 7)
    out = T.component_rows(rows, (4, 1))
    assert out[:, 0].tolist() == rows[:, 0].tolist()
    assert (out[:, 1] == rows[:, 1]).all() and (out[:, 4] == rows[:, 4]).all()
    assert (out[:, [2, 3, 5, 6]] == 0).all()
    assert rows[0, 2] == 3.0  # the input is not modified
    assert np.array_equal(T.component_rows(rows, (1, 2, 3, 4, 5, 6)), rows)


@pytest.mark.parametrize("bad", [(), (0,), (7,), (1, 8)])
def test_component_rows_reject_columns_outside_1_to_6(bad):
    with pytest.raises(ValueError):
        T.component_rows(np.ones((2, 7)), bad)


def test_the_groups_are_unions_of_components():
    rows = np.arange(1.0, 22.0).reshape(3, 7)
    for name, cols in T.GROUPS.items():
        assert np.array_equal(T.group_rows(rows, name), T.component_rows(rows, cols))


def test_interaction_is_zero_for_an_additive_response_and_the_cross_term_otherwise():
    assert T.interaction(-0.5, -0.2, -0.3) == pytest.approx(0.0)
    assert T.interaction(-0.9, -0.2, -0.3) == pytest.approx(-0.4)
