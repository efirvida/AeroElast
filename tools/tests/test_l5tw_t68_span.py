"""L5 T68 (odd/tasks/l5-two-way.md S5 S11): the spanwise tools of the re-diagnosis (B1, B2, B4 of logs/l5_twoway/t68/README.md section 2.2), pure helpers pinned on hand cases.

The readings and their thresholds are the PRE-SET ones of README 2.2 / 2.3 / 2.6 (written before any number of these tools was computed): the shortening classes (+-25 % carries, <= 10 % does not), the first
station where the gap exceeds half of its tip value, the loads reconstruction, the share of the gap explained by the deformation (0.8 / 0.2) and the per-row verdict classes (0.8 / 0.5)."""

import os
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t68_span as K  # noqa: E402

SCRATCH = Path(os.environ.get("SCRATCH", "/nonexistent"))
T3_FLEX = SCRATCH / "l5_twoway/t3/flex/run.out"


# ------------------------------------------------------------------------------------------------------------
# B1: the second-order shortening
# ------------------------------------------------------------------------------------------------------------
def test_shortening_of_a_parabolic_flap_matches_the_closed_form():
    """flap = a z^2 on 0..L: slope 2 a z, s(L) = -1/2 integral (2 a z)^2 dz = -(2/3) a^2 L^3; edge adds in quadrature (edge = b z: -1/2 b^2 L)."""
    a, b, length = 0.001, 0.01, 100.0
    z = np.linspace(0.0, length, 2001)
    s = K.shortening_estimate(z, a * z**2, b * z)
    assert s[0] == 0.0
    expected = -(2.0 / 3.0) * a**2 * length**3 - 0.5 * b**2 * length
    assert s[-1] == pytest.approx(expected, rel=2e-4)
    assert np.all(np.diff(s) <= 1e-12), "shortening only accumulates toward the tip"


def test_shortening_of_a_straight_blade_is_zero():
    z = np.linspace(0.0, 10.0, 11)
    assert np.all(K.shortening_estimate(z, np.zeros(11), np.zeros(11)) == 0.0)


@pytest.mark.parametrize(
    ("d_tdz", "s_tip", "expected"),
    [(-0.5, -0.5, "carries"), (-0.375, -0.5, "carries"), (-0.625, -0.5, "carries"), (-0.37, -0.5, "other"), (-0.64, -0.5, "other"), (-0.05, -0.5, "does_not"), (0.05, -0.5, "does_not"), (-0.06, -0.5, "other"), (0.2, -0.5, "other")],
)
def test_shortening_class_thresholds_are_25_and_10_percent(d_tdz, s_tip, expected):
    assert K.shortening_class(d_tdz, s_tip) == expected


def test_shortening_class_refuses_a_zero_estimate():
    with pytest.raises(ValueError, match="zero"):
        K.shortening_class(0.1, 0.0)


# ------------------------------------------------------------------------------------------------------------
# B2: where the gap is built
# ------------------------------------------------------------------------------------------------------------
def test_first_station_exceeding_half_of_the_tip_gap():
    st = np.array([0.3, 0.5, 0.7, 0.9, 0.95])
    gap = np.array([0.0, -0.1, -0.4, -0.9, -1.0])
    assert K.first_station_exceeding(st, gap, 0.5) == 0.9  # |-0.4| = 0.4 <= 0.5, |-0.9| > 0.5
    assert K.first_station_exceeding(st, np.array([0.6, 0.6, 0.6, 0.6, 0.6]), 0.5) == 0.3  # a flat gap exceeds half of itself at once
    assert K.first_station_exceeding(st, np.zeros(5), 0.5) is None  # no gap, nothing is built


def test_largest_increment_is_reported_at_the_outer_end_of_its_interval():
    st = np.array([0.3, 0.5, 0.7, 0.9, 0.95])
    gap = np.array([0.0, 0.1, 0.2, 1.0, 1.1])
    assert K.largest_increment_station(st, gap) == 0.9


# ------------------------------------------------------------------------------------------------------------
# B4: loads by span
# ------------------------------------------------------------------------------------------------------------
def test_trapezoid_weights_have_half_end_intervals_and_sum_to_the_length():
    s = np.array([0.0, 1.0, 3.0, 6.0])
    w = K.trapezoid_weights(s)
    assert w == pytest.approx([0.5, 1.5, 2.5, 1.5])
    assert w.sum() == pytest.approx(6.0)


def test_reconstruction_of_a_uniform_load_matches_the_hand_integral():
    """fx = 100 N/m, fy = 10 N/m over s = 0..10 m, cone 4 deg, hub 3.97: thrust = 3 * 100 * 10 cos(g); torque = 3 * 10 * integral (3.97 + s) cos(g) ds."""
    s = np.linspace(0.0, 10.0, 11)
    g = np.radians(4.0)
    z_prime = (3.97 + s) * np.cos(g)
    rec = K.reconstruct_rotor(np.full(11, 100.0), np.full(11, 10.0), s, z_prime, 4.0)
    assert rec["thrust"] == pytest.approx(3 * 100.0 * 10.0 * np.cos(g), rel=1e-12)
    assert rec["torque"] == pytest.approx(3 * 10.0 * (3.97 * 10.0 + 50.0) * np.cos(g), rel=1e-12)


def test_bin_sums_split_a_sequence_on_the_edges_and_conserve_the_total():
    r_rr = np.array([0.05, 0.25, 0.35, 0.55, 0.95, 1.0])
    q = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    out = K.bin_sums(r_rr, q, (0.0328, 0.2, 0.3, 0.5, 0.9, 1.0))
    assert out == pytest.approx([1.0, 2.0, 3.0, 4.0, 11.0])  # the tip value r/R = 1 belongs to the last bin
    assert out.sum() == pytest.approx(q.sum())


def test_bin_sums_refuse_a_value_outside_every_bin():
    with pytest.raises(ValueError, match="outside"):
        K.bin_sums(np.array([0.01]), np.array([1.0]), (0.0328, 0.5, 1.0))


# ------------------------------------------------------------------------------------------------------------
# B3 reading and the per-row verdict
# ------------------------------------------------------------------------------------------------------------
def test_share_of_the_gap_explained_by_the_deformation_and_its_classes():
    # ours -4.34, fed with the reference deformation -3.97 (the reference itself), reference -3.97: the whole gap is the deformation
    assert K.f_def(-4.34, -3.97, -3.97) == pytest.approx(1.0)
    assert K.f_def(-4.34, -4.34, -3.97) == pytest.approx(0.0)
    assert K.f_def_class(0.80) == "DEFORMATION"
    assert K.f_def_class(0.7999) == "MIXED"
    assert K.f_def_class(0.20) == "AERO_RESPONSE"
    assert K.f_def_class(0.2001) == "MIXED"
    with pytest.raises(ValueError, match="no gap"):
        K.f_def(-3.97, -3.5, -3.97)


def test_additivity_residual_is_the_sum_of_the_single_effects_minus_the_joint_one():
    assert K.additivity_residual([0.1, 0.2, 0.3], 0.5) == pytest.approx(0.1)


def test_row_verdict_classes_follow_the_preset_thresholds():
    gap = -1.0
    assert K.row_verdict({"a": -0.85, "b": -0.1}, gap, True)["class"] == "CAUSE MEASURED"
    assert K.row_verdict({"a": -0.85, "b": -0.1}, gap, True)["term"] == "a"
    assert K.row_verdict({"a": -0.85, "b": -0.1}, gap, False)["class"] == "CAUSE CONSISTENT BUT NOT ISOLATED"  # a guarding gate failed
    assert K.row_verdict({"a": -0.6, "b": -0.3}, gap, True)["class"] == "CAUSE CONSISTENT BUT NOT ISOLATED"  # none reaches 80 %
    assert K.row_verdict({"a": -0.45, "b": -0.3}, gap, True)["class"] == "UNKNOWN"  # none reaches 50 %
    assert K.row_verdict({"a": +0.9}, gap, True)["class"] == "UNKNOWN"  # a term of the wrong sign explains nothing
    with pytest.raises(ValueError, match="gap"):
        K.row_verdict({"a": 1.0}, 0.0, True)


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), float("-inf")])
def test_row_verdict_raises_on_a_non_finite_gap_or_term_instead_of_returning_a_class(bad):
    """A NaN share compares False against every threshold and used to fall through to "CAUSE CONSISTENT BUT NOT ISOLATED": a non-measurement must never read as a diagnosis."""
    with pytest.raises(ValueError, match="finite"):
        K.row_verdict({"a": -0.5, "b": bad}, -1.0, True)
    with pytest.raises(ValueError, match="finite"):
        K.row_verdict({"a": -0.5}, bad, True)


def test_row_verdict_threshold_shares_are_inclusive_with_the_gates_passed():
    """Exactly 0.8 with the gates True is CAUSE MEASURED; just below is not; exactly 0.5 is not UNKNOWN (README 2.3: 'accounts for 50 %'), just below is."""
    assert K.row_verdict({"a": -0.8}, -1.0, True)["class"] == "CAUSE MEASURED"
    assert K.row_verdict({"a": -0.8}, -1.0, False)["class"] == "CAUSE CONSISTENT BUT NOT ISOLATED"
    assert K.row_verdict({"a": -0.7999}, -1.0, True)["class"] == "CAUSE CONSISTENT BUT NOT ISOLATED"
    assert K.row_verdict({"a": -0.5}, -1.0, True)["class"] == "CAUSE CONSISTENT BUT NOT ISOLATED"
    assert K.row_verdict({"a": -0.4999}, -1.0, True)["class"] == "UNKNOWN"


def test_row_verdict_flags_an_overshoot_or_a_cancellation_beside_the_unchanged_class():
    """README 2.3 labels any share >= 0.8 CAUSE MEASURED, also a share > 1 (the other terms cancel it) and two terms of opposite sign that each reach 0.8; the class stays, an explicit flag says so."""
    plain = K.row_verdict({"a": -0.85, "b": -0.1}, -1.0, True)
    assert plain["overshoot"] is False and plain["class"] == "CAUSE MEASURED"
    over = K.row_verdict({"a": -1.45, "b": +0.45}, -1.0, True)  # share 1.45 of the term, the other term cancels
    assert over["class"] == "CAUSE MEASURED" and over["overshoot"] is True and "share > 1" in over["overshoot_reason"]
    assert K.row_verdict({"a": -1.0}, -1.0, True)["overshoot"] is False  # exactly 1 is a full closure, not an overshoot
    cancel = K.row_verdict({"slab: linear": -0.9, "slab: nonlinearity": +0.9}, 1.0, True)  # shares +-0.9: two terms each at the 0.8 threshold, no share > 1
    assert cancel["overshoot"] is True and "cancel" in cancel["overshoot_reason"]
    # BeamDyn W2 0.8 R slab read (bd_read.md): gap +0.0013 deg, terms -0.3746 / +0.3951 / -0.0192: shares +296 against the pre-set rule, class CAUSE MEASURED, flagged
    w2 = K.row_verdict({"linear": -0.3746, "nonlinearity": +0.3951, "loads": -0.0192}, 0.0013, True)
    assert w2["class"] == "CAUSE MEASURED" and w2["term"] == "nonlinearity" and w2["overshoot"] is True
    assert K.row_verdict({"a": -0.6, "b": -0.3}, -1.0, True)["overshoot"] is False
    assert K.row_verdict({"a": +0.9}, -1.0, True)["overshoot"] is False  # a term of the wrong sign explains nothing and does not overshoot


# ------------------------------------------------------------------------------------------------------------
# the OpenFAST reader (same window rule and conventions as the existing table tools)
# ------------------------------------------------------------------------------------------------------------
def _write_out(path, t, cols):
    names = ["Time", *cols]
    lines = ["", "", "", "", "", "", "\t".join(names), "\t".join(["(s)"] + ["(-)"] * len(cols))]
    for i, ti in enumerate(t):
        lines.append("\t".join([f"{ti:.6f}"] + [f"{cols[c][i]:.9e}" for c in cols]))
    path.write_text("\n".join(lines) + "\n")


def test_reader_means_the_last_whole_revolution_only(tmp_path):
    t_rev = 60.0 / 7.56
    t = np.arange(0.5, 60.0 + 1e-9, 0.5)
    ramp = np.where(t > 60.0 - t_rev + 1e-9, 2.0, 1.0)  # the last revolution is 2, before it 1
    cols = {"RtAeroPwr": ramp * 1e6, "RtAeroFxh": ramp * 1e6, "RtAeroMxh": ramp * 1e6, "B1TipTDxr": ramp, "B1TipTDyr": ramp, "B1TipTDzr": ramp, "B1TipRDzr": ramp * 0.0,
            "B1N001_TDxr": ramp, "B1N001_TDyr": ramp, "B1N001_RDzr": ramp * 0.0, "AB1N001Fx": ramp, "AB1N001Fy": ramp, "AB1N001Alpha": ramp}
    p = tmp_path / "run.out"
    _write_out(p, t, cols)
    d = K.read_of_run(p, with_geometry=False)
    assert d["rotor"] == {"power_MW": 2.0, "thrust_MN": 2.0, "torque_MNm": 2.0}
    assert d["tip"] == {"TDxr": 2.0, "TDyr": 2.0, "TDzr": 2.0}
    assert d["bd"]["flap"] == [2.0] and d["ad"]["Fx"] == [2.0] and d["ad"]["Alpha"] == [2.0]
    assert d["n_samples"] == int(((t > 60.0 - t_rev + 1e-9) & (t <= 60.0 + 1e-9)).sum())


@pytest.mark.skipif(not T3_FLEX.exists(), reason="OpenFAST t3 reference outputs not on this machine")
def test_reader_reproduces_the_stored_rotor_rows_of_the_existing_table():
    """The stored OpenFAST set of the S5 table (logs/l5_twoway/t64/long/rebase/table.json): P1 15.310919 MW, P2 19.339883 MN m, P3 2.184335 MN, to 1e-6 relative."""
    import json

    rows = {r["id"]: r for r in json.load(open(Path(__file__).resolve().parents[2] / "logs/l5_twoway/t64/long/rebase/table.json"))["rows"]}
    d = K.read_of_run(T3_FLEX)
    assert d["rotor"]["power_MW"] == pytest.approx(rows["P1"]["stored"], rel=1e-6)
    assert d["rotor"]["torque_MNm"] == pytest.approx(rows["P2"]["stored"], rel=1e-6)
    assert d["rotor"]["thrust_MN"] == pytest.approx(rows["P3"]["stored"], rel=1e-6)
    assert len(d["bd"]["flap"]) == 51 and len(d["ad"]["Fx"]) == 50 and len(d["z_qp"]) == 51
    assert C5.R_HUB == 3.97


# ------------------------------------------------------------------------------------------------------------
# the rotor deltas of a pair of OpenFAST runs
# ------------------------------------------------------------------------------------------------------------
def test_rotor_deltas_are_flexible_minus_rigid_in_percent_of_rigid():
    flex = {"power_MW": 15.0, "torque_MNm": 19.0, "thrust_MN": 2.0}
    rigid = {"power_MW": 16.0, "torque_MNm": 20.0, "thrust_MN": 2.5}
    d = K.rotor_deltas(flex, rigid)
    assert d == pytest.approx({"D1": -6.25, "D2": -5.0, "D3": -20.0})


# ------------------------------------------------------------------------------------------------------------
# post hoc additions (declared in the README after the pre-set carrier failed its gate and the B1 ratio was seen)
# ------------------------------------------------------------------------------------------------------------
def test_total_axis_shortening_includes_the_cross_term_with_the_reference_slope():
    """Reference slope c and deflection slope d, both constant: the extent shortens by -1/2 ((c + d)^2 - c^2) L = -(c d + d^2 / 2) L; c = 0 gives the deflection-only estimate."""
    z = np.linspace(0.0, 100.0, 1001)
    c, d = -0.05, 0.2
    s = K.shortening_estimate_total(z, c * z, np.zeros_like(z), d * z, np.zeros_like(z))
    assert s[-1] == pytest.approx(-(c * d + 0.5 * d * d) * 100.0, rel=1e-9)
    s0 = K.shortening_estimate_total(z, np.zeros_like(z), np.zeros_like(z), d * z, np.zeros_like(z))
    assert s0[-1] == pytest.approx(K.shortening_estimate(z, d * z, np.zeros_like(z))[-1], rel=1e-12)


def test_first_order_extrapolation_is_twice_the_finer_minus_the_coarser_elementwise_and_recursive():
    a = {"rotor": {"p": 1.0}, "bd": {"flap": [1.0, 2.0]}, "n_samples": 10}
    b = {"rotor": {"p": 1.5}, "bd": {"flap": [1.5, 2.0]}, "n_samples": 20}
    out = K.first_order_extrapolation(a, b)
    assert out["rotor"]["p"] == pytest.approx(2.0) and out["bd"]["flap"] == pytest.approx([2.0, 2.0])
    assert "n_samples" not in out, "counts are not extrapolated"
    with pytest.raises(ValueError, match="structure"):
        K.first_order_extrapolation({"x": [1.0]}, {"x": [1.0, 2.0]})


# ------------------------------------------------------------------------------------------------------------
# the import proof (the run's own snapshot, not the working tree)
# ------------------------------------------------------------------------------------------------------------
def test_import_proof_accepts_the_expected_tree_and_refuses_another(tmp_path):
    import numpy

    here = Path(numpy.__file__).resolve().parents[1]
    assert K.import_proof("numpy", str(here)) == str(Path(numpy.__file__))
    with pytest.raises(SystemExit) as exc:
        K.import_proof("numpy", str(tmp_path))
    assert exc.value.code == 5
