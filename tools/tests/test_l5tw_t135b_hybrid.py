"""L5 T135b (odd/tasks/l5-two-way.md T135, S27, L310; pre-set ``logs/l5_twoway/t135/t135b/README.md``): the pure arithmetic of ``tools/l5tw_t135b_hybrid.py``.

The blended hybrid twist profile (``flat_cut`` on one side of a switch radius, ``box_skin`` on the other), the complementarity of a hybrid and its reverse, the additivity
bookkeeping of the D shifts, the implied gap, the HIT / MISS judgement at the resolution of the D rows and the thrust-weighted mean of a profile difference.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t135b_hybrid as H  # noqa: E402

X = np.linspace(0.03, 1.0, 50)
CUT = -4.0 * X**2
BOX = -3.0 * X**2 + 0.1 * np.sin(7.0 * X)


# ---- the blend weight ------------------------------------------------------------------------------------------------
def test_cut_weight_is_one_inboard_zero_outboard_and_linear_in_the_blend():
    w = H.cut_weight(np.array([0.1, 0.65, 0.675, 0.70, 0.725, 0.75, 0.9]), 0.70, 0.05)
    assert w == pytest.approx([1.0, 1.0, 0.75, 0.5, 0.25, 0.0, 0.0])


def test_cut_weight_without_blend_is_a_step_with_the_switch_radius_inboard():
    w = H.cut_weight(np.array([0.69, 0.70, 0.7000001, 0.71]), 0.70, 0.0)
    assert w.tolist() == [1.0, 1.0, 0.0, 0.0]


def test_cut_weight_rejects_a_negative_half_width():
    with pytest.raises(ValueError):
        H.cut_weight(X, 0.7, -0.01)


# ---- the hybrid profile ----------------------------------------------------------------------------------------------
def test_hybrid_is_cut_inboard_and_box_outboard_of_the_blend():
    h = H.hybrid(CUT, BOX, X, 0.70, 0.05, inboard="cut")
    assert np.array_equal(h[X <= 0.65], CUT[X <= 0.65])
    assert np.array_equal(h[X >= 0.75], BOX[X >= 0.75])
    mid = (X > 0.65) & (X < 0.75)
    assert mid.sum() >= 3
    lo, hi = np.minimum(CUT, BOX)[mid], np.maximum(CUT, BOX)[mid]
    assert np.all(h[mid] >= lo - 1e-15) and np.all(h[mid] <= hi + 1e-15)


def test_hybrid_at_the_switch_radius_is_the_mean_of_the_two_reads():
    x = np.array([0.5, 0.70, 0.9])
    h = H.hybrid(np.array([1.0, 2.0, 3.0]), np.array([10.0, 20.0, 30.0]), x, 0.70, 0.05)
    assert h == pytest.approx([1.0, 11.0, 30.0])


def test_reverse_hybrid_is_box_inboard_and_cut_outboard():
    i = H.hybrid(CUT, BOX, X, 0.70, 0.05, inboard="box")
    assert np.array_equal(i[X <= 0.65], BOX[X <= 0.65])
    assert np.array_equal(i[X >= 0.75], CUT[X >= 0.75])


@pytest.mark.parametrize("switch,half", [(0.6, 0.05), (0.7, 0.05), (0.8, 0.05), (0.7, 0.0)])
def test_a_hybrid_and_its_reverse_sum_to_cut_plus_box(switch, half):
    h = H.hybrid(CUT, BOX, X, switch, half, inboard="cut")
    i = H.hybrid(CUT, BOX, X, switch, half, inboard="box")
    assert np.abs((h - CUT) + (i - CUT) - (BOX - CUT)).max() < 1e-14


def test_hybrid_rejects_an_unknown_inboard_read_and_unequal_shapes():
    with pytest.raises(ValueError):
        H.hybrid(CUT, BOX, X, 0.7, 0.05, inboard="ring")
    with pytest.raises(ValueError):
        H.hybrid(CUT[:-1], BOX, X, 0.7, 0.05)


def test_case_table_names_the_five_hybrids_of_the_pre_set():
    assert H.CASES["H07"] == {"switch": 0.70, "half": 0.05, "inboard": "cut"}
    assert H.CASES["H06"]["switch"] == 0.60 and H.CASES["H08"]["switch"] == 0.80
    assert H.CASES["I07"] == {"switch": 0.70, "half": 0.05, "inboard": "box"}
    assert H.CASES["H07s"] == {"switch": 0.70, "half": 0.0, "inboard": "cut"}
    assert H.CASES["I07s"] == {"switch": 0.70, "half": 0.0, "inboard": "box"}


# ---- bookkeeping of the D rows ---------------------------------------------------------------------------------------
def test_shifts_are_taken_against_the_flat_cut_twin():
    d = {"none": -10.3, "Va": -8.5, "H07": -8.9}
    s = H.shifts(d, base="none")
    assert s == pytest.approx({"Va": 1.8, "H07": 1.4}) and "none" not in s


def test_implied_gap_adds_the_shift_to_the_accepted_nodal_gap():
    assert H.implied_gap(1.636, 1.4) == pytest.approx(3.036)
    assert H.implied_gap(1.673, -0.2) == pytest.approx(1.473)


def test_additivity_residual_is_zero_for_a_linear_response_and_signed_otherwise():
    a = H.additivity(shift_outboard=1.5, shift_inboard=0.35, shift_full=1.85)
    assert a["sum"] == pytest.approx(1.85) and a["residual"] == pytest.approx(0.0, abs=1e-12)
    b = H.additivity(shift_outboard=1.5, shift_inboard=0.40, shift_full=1.85)
    assert b["residual"] == pytest.approx(+0.05)
    assert b["within_resolution"] is True
    assert H.additivity(1.5, 0.6, 1.85)["within_resolution"] is False


def test_additivity_of_a_linear_functional_of_the_twist_is_exact_on_real_hybrids():
    k = 0.02 - 0.15 * X  # any linear kernel

    def d(p):
        return float(np.sum(k * (p - CUT)))

    a = H.additivity(
        d(H.hybrid(CUT, BOX, X, 0.7, 0.05, "cut")),
        d(H.hybrid(CUT, BOX, X, 0.7, 0.05, "box")),
        d(BOX),
    )
    assert abs(a["residual"]) < 1e-12


def test_judge_is_hit_within_the_resolution_of_the_d_rows_and_miss_outside():
    assert H.EPS_D == 0.2
    assert H.judge(1.40, 1.55)["verdict"] == "HIT"
    j = H.judge(1.40, 1.65)
    assert j["verdict"] == "MISS" and j["miss"] == pytest.approx(0.25)
    assert H.judge(-0.30, -0.50 + 1e-9)["verdict"] == "HIT"


# ---- thrust-weighted mean of a profile difference --------------------------------------------------------------------
def test_weighted_mean_of_a_constant_is_the_constant_on_either_side():
    z = np.linspace(0.0, 117.0, 50)
    f = 1000.0 + 50.0 * z
    m = H.weighted_means(z, np.full(50, 0.3), f, X, 0.7)
    assert m["inboard"] == pytest.approx(0.3) and m["outboard"] == pytest.approx(0.3)
    assert m["all"] == pytest.approx(0.3)


def test_weighted_mean_uses_trapezoid_span_weights_times_the_thrust_per_unit_span():
    z = np.array([0.0, 1.0, 3.0])
    x = np.array([0.1, 0.5, 0.9])
    d = np.array([1.0, 2.0, 4.0])
    f = np.array([2.0, 1.0, 3.0])
    # trapezoid weights 0.5, 1.5, 1.0; inboard = nodes with x <= 0.7
    m = H.weighted_means(z, d, f, x, 0.7)
    assert m["inboard"] == pytest.approx((0.5 * 2 * 1 + 1.5 * 1 * 2) / (0.5 * 2 + 1.5 * 1))
    assert m["outboard"] == pytest.approx(4.0)
    assert m["all"] == pytest.approx((1.0 + 3.0 + 12.0) / (1.0 + 1.5 + 3.0))
    assert m["weight_share_outboard"] == pytest.approx(3.0 / 5.5)


def test_span_fraction_of_the_aerodyn_nodes_ends_at_one_at_the_tip():
    x = H.span_fraction(np.array([0.0, 117.0]))
    assert x[0] == pytest.approx(3.97 / 120.97) and x[1] == pytest.approx(1.0)
