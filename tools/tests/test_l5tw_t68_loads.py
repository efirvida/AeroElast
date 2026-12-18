"""L5 T68 (odd/tasks/l5-two-way.md S5 S11): B4 / B5 of logs/l5_twoway/t68/README.md (sections 2.2, 2.6): loads by span of ours against OpenFAST's AeroDyn per-node loads.

Pure helpers of ``tools/l5tw_t68_loads.py``: the common-weights contributions of strip loads (CCBlade's integrals with the strips' reference widths and levers), the deformed radial coordinate of an
OpenFAST node (README 2.6 B4-def), the reconstruction gate G-B4, and the cumulative section moment of a load distribution (B5)."""

import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t68_loads as K  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
T68 = REPO / "logs/l5_twoway/t68"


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


# ------------------------------------------------------------------------------------------------------------
# C1: the common weights are CCBlade's path weights, not the mirrored half cell of the radial strip widths
# ------------------------------------------------------------------------------------------------------------
def _ccblade_thrust(r, hub, tip, loads):
    """CCBlade's own integral (``bem.f90::thrustTorque``): trapezoid of the per-unit-length load over ``[Rhub, r_1 .. r_n, Rtip]`` with zero load at the two end nodes (hand-formed, no production helper)."""
    s = np.concatenate([[hub], r, [tip]])
    q = np.concatenate([[0.0], loads, [0.0]])
    return float(np.sum(0.5 * (q[1:] + q[:-1]) * np.diff(s)))


def test_common_contributions_fed_the_ccblade_path_weights_reproduce_the_ccblade_integral_and_a_dr_fed_one_does_not():
    """Synthetic blade Rhub 4, Rtip 20, r = 5, 8, 12, 17 (no prebend): CCBlade's trapezoid weights are 2, 3.5, 4.5, 4 (sum 14); the mirrored half cell ``dr`` of the radial strip widths gives 3, 4.5, 6, 5 (sum 18.5)."""
    from aeroelast.solvers.bem.force_projection import ccblade_strip_lengths, strip_edges

    r, hub, tip = np.array([5.0, 8.0, 12.0, 17.0]), 4.0, 20.0
    np_, tp_ = np.array([10.0, 40.0, 90.0, 60.0]), np.array([1.0, 3.0, 5.0, 2.0])
    lengths = ccblade_strip_lengths(r, np.zeros(4), None, hub, tip)
    assert lengths.tolist() == [2.0, 3.5, 4.5, 4.0]
    g = np.cos(np.radians(4.0))
    c = K.common_contributions(np_, tp_, r, lengths, 4.0)
    assert float(c["thrust"].sum()) == pytest.approx(3 * g * _ccblade_thrust(r, hub, tip, np_), rel=1e-12)
    assert float(c["torque"].sum()) == pytest.approx(3 * g * _ccblade_thrust(r, hub, tip, tp_ * r), rel=1e-12)
    lo, hi = strip_edges(r)
    wrong = K.common_contributions(np_, tp_, r, hi - lo, 4.0)
    assert float(wrong["thrust"].sum()) != pytest.approx(3 * g * _ccblade_thrust(r, hub, tip, np_), rel=1e-3)


def test_reference_strip_lengths_are_the_production_path_weights_of_the_blade_and_refuse_other_radii():
    from aeroelast.solvers.bem.force_projection import ccblade_strip_lengths

    blade = SimpleNamespace(r=np.array([5.0, 8.0, 12.0, 17.0]), prebend=np.array([0.0, 0.1, 0.4, 0.9]), hub_radius=4.0, tip_radius=20.0)
    got = K.reference_strip_lengths(blade, np.array([5.0, 8.0, 12.0, 17.0]))
    assert got == pytest.approx(ccblade_strip_lengths(blade.r, blade.prebend, None, 4.0, 20.0), rel=0, abs=0)
    with pytest.raises(ValueError, match="radii"):
        K.reference_strip_lengths(blade, np.array([5.0, 8.0, 12.0, 17.1]))


# ------------------------------------------------------------------------------------------------------------
# C2: no G-B4 variant passes -> the OpenFAST split by span is NOT SHOWN (README 2.2)
# ------------------------------------------------------------------------------------------------------------
def test_split_block_is_the_split_only_when_a_gb4_variant_passed():
    gate = {"B4-ref": {"pass": False, "gates": {"flex": {"rel": {"thrust": -0.0017, "torque": -0.0092}, "d_pp": {"D1": -0.61, "D3": -0.47}, "pass": False}}}}
    shown = K.split_block("B4-ref", gate, lambda: {"thrust": {"gap_by_bin_pp": [1.0]}})
    assert shown == {"thrust": {"gap_by_bin_pp": [1.0]}}
    hidden = K.split_block(None, gate, lambda: pytest.fail("the split must not be computed into the result when G-B4 failed"))
    assert hidden["not_shown"] is True and "G-B4" in hidden["reason"] and "0.1" in hidden["reason"]
    assert hidden["failed_gate_values"]["B4-ref"]["flex"]["d_pp"] == {"D1": -0.61, "D3": -0.47}
    assert "thrust" not in hidden and "bins_with_25pct" not in json.dumps(hidden)


@pytest.mark.skipif(not all(p.exists() for p in (T68 / "of_sets.json", T68 / "instrument_all.json", REPO / "logs/l5_twoway/t64/long/means.npz", REPO / "logs/l5_twoway/t64/long/rebase/table.json", K.AD_BLADE)), reason="stored B4 inputs not present")
def test_build_on_the_stored_inputs_marks_the_split_not_shown_in_json_and_markdown_and_keeps_the_gate_values():
    from aeroelast.solvers.bem.force_projection import ccblade_strip_lengths

    instrument = json.load(open(T68 / "instrument_all.json"))
    r_ref = np.asarray(instrument["rigid"]["strips"]["r"], float)  # reference radii (the csv r[m] of the flexible run is the DEFORMED radius)
    lengths = ccblade_strip_lengths(r_ref, np.zeros(len(r_ref)), None, 3.97, 120.97)
    doc = K.build(json.load(open(T68 / "of_sets.json")), REPO / "logs/l5_twoway/t64/long/means.npz", instrument, json.load(open(REPO / "logs/l5_twoway/t64/long/rebase/table.json"))["rows"], lengths)
    for sd in doc["sets"].values():
        assert sd["chosen_variant"] is None and not any(g["pass"] for g in sd["gate_G_B4"].values())
        assert sd["split"]["not_shown"] is True and sd["split"]["failed_gate_values"].keys() == sd["gate_G_B4"].keys()
        assert "moments" in sd and "delta_loads_Nm" in sd  # B5 and the per-strip loads are not the split
    rig = instrument["rigid"]["strips"]  # CCBlade's own thrust integral of the rigid twin's loads over the path [Rhub, r..., Rtip] (hand-formed), against the totals the builder reports
    assert doc["ours_totals"]["rigid"]["thrust"] == pytest.approx(3 * np.cos(np.radians(4.0)) * _ccblade_thrust(r_ref, 3.97, 120.97, np.asarray(rig["Np"], float)), rel=1e-12)
    md = K.render(doc)
    assert md.count("NOT SHOWN") >= 2 and "Bins carrying >= 25 %" not in md and "gap (ours - OF)" not in md
