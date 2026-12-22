"""L5 T98 (logs/l5_twoway/t98/README.md sections 4, 7): the station pick, the controls' tolerance and the decision rule of ``tools/l5tw_t98_report.py`` / ``tools/l5tw_t98_core.py``.

Written BEFORE ``tools/l5tw_t98_report.py`` and ``pick_rings`` existed (RED first).  The references are the pre-set rule written out by hand, with the numbers of the README
(S_A = +0.3175 at 0.6 R, eps 0.0225 / 0.1288 / 0.2014): the module is never used to produce its own reference.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t98_core as C  # noqa: E402
import l5tw_t98_report as R  # noqa: E402


# ------------------------------------------------------------------------------------------------ station pick
def test_pick_rings_with_a_zero_gap_takes_every_ring():
    z = np.array([0.0, 0.2, 0.4, 0.6])
    assert list(C.pick_rings(z, 0.0)) == [0, 1, 2, 3]


def test_pick_rings_is_greedy_in_z_and_keeps_the_gap():
    z = np.array([0.0, 0.3, 0.9, 1.0, 1.9, 2.0, 3.5])
    sel = C.pick_rings(z, 1.0)
    assert list(sel) == [0, 3, 5, 6]  # 0.0; first >= 1.0 is 1.0; first >= 2.0 is 2.0; first >= 3.0 is 3.5
    assert np.all(np.diff(z[sel]) >= 1.0 - 1e-12)


def test_pick_rings_works_on_unsorted_input_and_returns_indices_of_the_input_order():
    z = np.array([2.0, 0.0, 1.0, 3.1])
    sel = C.pick_rings(z, 1.0)
    assert list(sel) == [1, 2, 0, 3]


# ------------------------------------------------------------------------------------------------ shares and classes
def test_recovered_share_is_one_minus_the_ratio_of_residuals():
    assert R.recovered_share(0.3175, 0.02) == pytest.approx(1.0 - 0.02 / 0.3175)
    assert R.recovered_share(0.3175, 0.3175) == pytest.approx(0.0)
    assert R.recovered_share(-1.5273, 0.5) == pytest.approx(1.0 - 0.5 / 1.5273)  # the sign of res_A does not matter
    assert R.recovered_share(0.3175, -0.4) < 0.0  # worse and sign-reversed: negative share


@pytest.mark.parametrize(
    ("res_a", "res_b", "eps", "expected"),
    [
        (0.3175, 0.020, 0.0225, "SUPPORTED"),  # q = 0.937 and inside eps
        (0.3175, 0.030, 0.0225, "PARTLY"),  # q = 0.906 but outside eps: not SUPPORTED, share kept
        (0.3175, 0.120, 0.0225, "PARTLY"),  # q = 0.622
        (0.3175, 0.250, 0.0225, "PARTLY"),  # q = 0.213 >= 0.2
        (0.3175, 0.260, 0.0225, "CONTRADICTED"),  # q = 0.181 < 0.2
        (0.3175, 0.3175, 0.0225, "CONTRADICTED"),  # nothing recovered
        (0.3175, -0.40, 0.0225, "CONTRADICTED"),  # worse, sign reversed
        (-1.5273, 0.19, 0.2014, "SUPPORTED"),  # q = 0.876, inside eps(0.95 R)
        (-1.5273, 0.30, 0.2014, "PARTLY"),  # q = 0.804 but outside eps
    ],
)
def test_class_of_one_read_and_spacing(res_a, res_b, eps, expected):
    assert R.class_of(res_a, res_b, eps) == expected


def test_a_residual_already_inside_eps_is_not_classed():
    assert R.class_of(0.02, 0.0, 0.0225) == "INSIDE EPS"
    assert R.class_of(-0.0225, 0.0, 0.0225) == "INSIDE EPS"  # the boundary counts as inside


@pytest.mark.parametrize(
    ("c_all", "c_1m", "expected_class", "spacing_dependent"),
    [
        ("SUPPORTED", "SUPPORTED", "SUPPORTED", False),
        ("PARTLY", "PARTLY", "PARTLY", False),
        ("CONTRADICTED", "CONTRADICTED", "CONTRADICTED", False),
        ("SUPPORTED", "PARTLY", "PARTLY", True),  # one level apart: the lower one, flagged
        ("CONTRADICTED", "PARTLY", "CONTRADICTED", True),
        ("SUPPORTED", "CONTRADICTED", "NOT DECIDED (spacing)", True),  # two levels apart
    ],
)
def test_the_two_dense_spacings_must_agree(c_all, c_1m, expected_class, spacing_dependent):
    assert R.combine_spacings(c_all, c_1m) == (expected_class, spacing_dependent)


def test_overreach_removes_a_spacing_from_the_class_and_both_overreaching_is_not_decided():
    cls = {"ALL": "SUPPORTED", "1m": "CONTRADICTED"}
    assert R.radius_class(cls, overreach={"ALL": False, "1m": True}) == ("SUPPORTED", False)  # 1 m overreaches: only ALL counts
    assert R.radius_class(cls, overreach={"ALL": True, "1m": True}) == ("NOT DECIDED (overreach)", False)
    assert R.radius_class(cls, overreach={"ALL": False, "1m": False}) == ("NOT DECIDED (spacing)", True)
    assert R.radius_class({"ALL": "PARTLY", "1m": "PARTLY"}, overreach={"ALL": False, "1m": False}) == ("PARTLY", False)


def test_overreach_flag_is_a_relative_move_of_the_tip_beyond_one_percent():
    assert R.overreach(-1.000, -1.0099) is False
    assert R.overreach(-1.000, -1.0101) is True
    assert R.overreach(1.0, 0.989) is True
    assert R.overreach(0.0, 0.0) is False


# ------------------------------------------------------------------------------------------------ controls and the T96 definitions
def test_state_control_tolerance_is_the_larger_of_the_absolute_and_the_relative_limit():
    assert R.control_tol(0.0) == 0.01
    assert R.control_tol(2.0) == 0.01
    assert R.control_tol(8.12) == pytest.approx(0.01624)
    assert R.control_tol(-8.99) == pytest.approx(0.01798)


def test_f_cum_is_the_t96_definition_and_valid_split_is_the_three_degree_line():
    # T96 stage2.json 0.6 R, N20, slab: pair_sh = bend + shear = 0.2491 - 0.1648; BD0R pair_bd0 = no_shear_twist bend + rest_shear; pair_bd = bend + shear of the full table
    pair_sh, pair_bd0, pair_bd = 0.0843, 0.0233, 0.230 - 0.476
    assert R.f_cum(pair_sh, pair_bd0, pair_bd) == pytest.approx((0.0843 - 0.0233) / (-0.246 - 0.0233))
    assert R.valid_split(2.99, -2.99) is True
    assert R.valid_split(7.6, -7.5) is False
    assert R.valid_split(0.5, -3.01) is False


def test_eps_by_radius_is_the_t93_resolution_with_the_t96_convention_off_the_three_stations():
    assert R.eps(0.6) == 0.0225 and R.eps(0.8) == 0.1288 and R.eps(0.95) == 0.2014
    assert R.eps(0.4) == 0.0225 and R.eps(0.5) == 0.0225 and R.eps(0.7) == 0.0225


# ------------------------------------------------------------------------------------------------ helpers added with the report driver (written before they existed)
def test_ratio_if_resolved_returns_the_share_only_when_the_beam_effect_is_above_the_floor():
    assert R.ratio_if_resolved(0.0015, 0.002, floor=0.001) == pytest.approx(0.75)
    assert R.ratio_if_resolved(0.0015, 0.0009, floor=0.001) is None  # the beam effect is below the floor: no ratio
    assert R.ratio_if_resolved(-0.004, -0.005, floor=0.001) == pytest.approx(0.8)


def test_compare_to_stored_reports_the_worst_excess_over_the_tolerance_and_the_count():
    new = {"a": 1.000, "b": 8.130, "c": -0.50}
    old = {"a": 1.004, "b": 8.100, "c": -0.45}
    out = R.compare_to_stored(new, old, R.control_tol)
    # tolerances: a 0.01 (diff 0.004 inside), b max(0.01, 0.0162) = 0.0162 (diff 0.030 over), c 0.01 (diff 0.05 over)
    assert out["n"] == 3 and out["n_over"] == 2
    assert out["worst_key"] == "c"
    assert out["max_excess"] == pytest.approx(0.05 / 0.01)  # |diff| / tol, the largest
    assert out["met"] is False
    ok = R.compare_to_stored({"a": 1.0}, {"a": 1.0}, R.control_tol)
    assert ok["met"] is True and ok["n_over"] == 0 and ok["max_excess"] == 0.0


def test_compare_to_stored_refuses_keys_that_do_not_match():
    with pytest.raises(KeyError):
        R.compare_to_stored({"a": 1.0}, {"b": 1.0}, R.control_tol)
