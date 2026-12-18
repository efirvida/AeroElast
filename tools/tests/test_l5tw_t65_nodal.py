"""L5 T65 (odd/tasks/l5-two-way.md S5 S11, user decision L169 b): D1-D3 as the NODAL resultants at the deformed positions, CCBlade's integral as the diagnostic column.

Pure helpers of ``tools/l5tw_t65_nodal.py``: the definition pinned on a synthetic case with a hand value, flexible and rigid in the SAME definition, the S5 band untouched, the same revolution window as the
existing table, the CCBlade column reproducing the existing table's D1-D3 of the same run, the lever-offset split and its effect on the deltas, the rendering with both reference sets."""

import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t5f_core as F5  # noqa: E402
import l5tw_t63_torque as T63  # noqa: E402
import l5tw_t65_nodal as K  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
RUN = Path(os.environ.get("SCRATCH", "/nonexistent")) / "l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528"
REPORT = REPO / "logs/l5_twoway/t64/long/report.json"
RIGID = REPO / "logs/l5_twoway/t23/rigid_cone_N20_t23.json"


# ------------------------------------------------------------------------------------------------------------
# the definition: nodal resultant at X + U
# ------------------------------------------------------------------------------------------------------------
def _two_nodes():
    """Rotor axis y through (0, 0, -3.97).  Node A: X = (0, 0, 6.03) (z' = 10), U = (0.5, 0.2, -1) -> z' = 9, x' = 0.5; F = (100, 7, 20).  Node B: X = (1, 0, 16.03) (z' = 20), U = (-1, 0, 0) -> x' = 0, z' = 20;
    F = (50, 3, -10)."""
    X = np.array([[0.0, 0.0, 6.03], [1.0, 0.0, 16.03]])
    U = np.array([[0.5, 0.2, -1.0], [-1.0, 0.0, 0.0]])
    F = np.array([[100.0, 7.0, 20.0], [50.0, 3.0, -10.0]])
    return X, U, F


def test_nodal_resultant_hand_value_at_the_deformed_positions():
    X, U, F = _two_nodes()
    r = K.nodal_resultants(X, U, F)
    # torque = sum z' F_x - sum x' F_z: A 9 * 100 - 0.5 * 20 = 890, B 20 * 50 - 0 * (-10) = 1000; thrust = sum F_y = 10
    assert r["Qt"] == pytest.approx(900.0 + 1000.0)
    assert r["Qr"] == pytest.approx(-0.5 * 20.0)
    assert r["torque"] == pytest.approx(1890.0)
    assert r["thrust"] == pytest.approx(10.0)


def test_nodal_resultant_is_not_the_one_at_the_reference_positions():
    X, U, F = _two_nodes()
    ref = K.nodal_resultants(X, np.zeros_like(U), F)
    # at X: A 10 * 100 - 0 = 1000, B 20 * 50 - 1 * (-10) = 1010 -> 2010; the deformed value 1890 differs (the lever arms move with U)
    assert ref["torque"] == pytest.approx(2010.0)
    assert K.nodal_resultants(X, U, F)["torque"] != pytest.approx(ref["torque"])


def test_nodal_resultant_is_the_same_number_as_the_t63_decomposition_at_the_deformed_positions():
    X, U, F = _two_nodes()
    assert K.nodal_resultants(X, U, F)["torque"] == pytest.approx(T63.torque_terms(X, U, F)["Q_def"], rel=1e-14)


# ------------------------------------------------------------------------------------------------------------
# flexible and rigid in the same definition, the S5 band
# ------------------------------------------------------------------------------------------------------------
def test_rotor_values_power_is_omega_times_torque_and_blades_scale_the_single_blade():
    v = K.rotor_values(torque_blade=6.0e6, thrust_blade=7.0e5, omega=0.8, blades=3)
    assert v["torque"] == pytest.approx(1.8e7) and v["thrust"] == pytest.approx(2.1e6) and v["power"] == pytest.approx(0.8 * 1.8e7)


def test_deltas_are_flexible_minus_rigid_in_percent_of_rigid_each_channel_its_own():
    flex = {"power": 15.0, "torque": 19.0, "thrust": 2.2}
    rigid = {"power": 16.0, "torque": 20.0, "thrust": 2.5}
    d = K.deltas_pp(flex, rigid)
    assert d["D1"] == pytest.approx(100 * (15.0 - 16.0) / 16.0)
    assert d["D2"] == pytest.approx(100 * (19.0 - 20.0) / 20.0)
    assert d["D3"] == pytest.approx(100 * (2.2 - 2.5) / 2.5)


def _refs():
    return {"D1": {"stored": -2.7, "q0": -3.96, "loose": -3.95}, "D2": {"stored": -2.7, "q0": -3.96, "loose": -3.95}, "D3": {"stored": -11.78, "q0": -12.17, "loose": -12.17}}


def test_definition_rows_carry_value_error_verdict_gap_and_margin_to_the_band_against_both_sets():
    flex = {"power": 96.2, "torque": 96.2, "thrust": 89.0}
    rigid = {"power": 100.0, "torque": 100.0, "thrust": 100.0}
    rows = K.definition_rows(flex, rigid, _refs())
    d1 = rows["D1"]
    assert d1["ours"] == pytest.approx(-3.8)
    assert d1["rel_stored"] == pytest.approx(100 * (-3.8 / -2.7 - 1.0)) and d1["verdict_stored"] == "RED"
    assert d1["rel_q0"] == pytest.approx(100 * (-3.8 / -3.96 - 1.0)) and d1["verdict_q0"] == "PASS"
    assert d1["gap_q0"] == pytest.approx(-3.8 + 3.96)
    assert d1["margin_q0_pp"] == pytest.approx(5.0 - abs(d1["rel_q0"]))
    assert rows["D3"]["ours"] == pytest.approx(-11.0) and rows["D3"]["verdict_q0"] == "RED"  # -9.6 % against q0


def test_the_band_is_the_s5_band_and_a_row_just_inside_or_outside_it_changes_colour_only_there():
    assert K.BAND_PCT == 5.0 == C5.BAND_PCT
    ref = {k: {"stored": -4.0, "q0": -4.0, "loose": -4.0} for k in ("D1", "D2", "D3")}
    rigid = {"power": 100.0, "torque": 100.0, "thrust": 100.0}
    inside = K.definition_rows({"power": 100.0 - 4.0 * 1.0499, "torque": 100.0, "thrust": 100.0}, rigid, ref)["D1"]
    outside = K.definition_rows({"power": 100.0 - 4.0 * 1.0501, "torque": 100.0, "thrust": 100.0}, rigid, ref)["D1"]
    assert inside["rel_q0"] == pytest.approx(4.99, abs=1e-9) and inside["verdict_q0"] == "PASS"
    assert outside["rel_q0"] == pytest.approx(5.01, abs=1e-9) and outside["verdict_q0"] == "RED"


# ------------------------------------------------------------------------------------------------------------
# the revolution window and the CCBlade column of the existing table
# ------------------------------------------------------------------------------------------------------------
def test_the_revolution_period_is_the_one_of_the_existing_tools():
    assert K.T_REV == F5.T_REV == 60.0 / 7.56


def _csvs(n=6000):
    t = 0.01 * np.arange(1, n + 1)
    perf = {"Time [s]": t, "Aero Torque [Nm]": 1.0e6 + 100.0 * t, "Aero Thrust [N]": 2.0e5 + 10.0 * t, "Aero Power Rotor Equivalent [W]": 3.0e6 * 0.8 * (1.0 + 1e-3 * t), "Blade Count [-]": np.full(n, 3.0)}
    bem = {"Time [s]": t, "Torque [N.m]": 3.2e6 + 300.0 * t, "Thrust [N]": 7.0e5 + 30.0 * t, "Power [W]": 2.5e6 + 250.0 * t}
    return perf, bem


def test_flexible_values_are_last_revolution_means_nodal_from_the_run_own_csv_and_ccblade_from_the_report():
    perf, bem = _csvs()
    v = K.flexible_values(perf, bem, t_end=60.0)
    last = perf["Time [s]"] > 60.0 - 60.0 / 7.56 + 1e-9  # the 794 windows (52.07 .. 60.00)
    assert last.sum() == 794
    assert v["nodal"]["torque"] == pytest.approx(3.0 * perf["Aero Torque [Nm]"][last].mean(), rel=1e-14)
    assert v["nodal"]["thrust"] == pytest.approx(3.0 * perf["Aero Thrust [N]"][last].mean(), rel=1e-14)
    assert v["nodal"]["power"] == pytest.approx(perf["Aero Power Rotor Equivalent [W]"][last].mean(), rel=1e-14)
    assert v["ccb"]["torque"] == pytest.approx(bem["Torque [N.m]"][last].mean(), rel=1e-14)
    assert v["ccb"]["thrust"] == pytest.approx(bem["Thrust [N]"][last].mean(), rel=1e-14)
    assert v["ccb"]["power"] == pytest.approx(bem["Power [W]"][last].mean(), rel=1e-14)


def test_flexible_values_refuse_a_blade_count_other_than_three():
    perf, bem = _csvs()
    perf["Blade Count [-]"] = np.full(6000, 2.0)
    with pytest.raises(ValueError, match="blade"):
        K.flexible_values(perf, bem, t_end=60.0)


def test_ccblade_rigid_values_are_the_stored_twin_record():
    rec = {"power_W": 15.8e6, "torque_Nm": 20.0e6, "thrust_N": 2.5e6}
    assert K.rigid_ccblade(rec) == {"power": 15.8e6, "torque": 20.0e6, "thrust": 2.5e6}


@pytest.mark.skipif(not (RUN.exists() and REPORT.exists() and RIGID.exists()), reason="needs the T64 60 s run and its read (report.json; logs/ is not tracked)")
def test_the_ccblade_diagnostic_column_reproduces_the_existing_tables_d1_d3_for_the_same_run():
    perf = C5.read_csv_columns(RUN / "results" / "rotor_performance.csv")
    bem = C5.read_csv_columns(RUN / "bem_fsi_results" / "bem_report.csv")
    flex = K.flexible_values(perf, bem, t_end=60.0)["ccb"]
    d = K.deltas_pp(flex, K.rigid_ccblade(json.loads(RIGID.read_text())))
    ours = json.loads(REPORT.read_text())["base"]["vs"]["n20"]["sonata"]["delta_vs_of"]
    assert d["D1"] == pytest.approx(ours["power_MW"]["ours_pp"], rel=1e-9)
    assert d["D2"] == pytest.approx(ours["torque_MNm"]["ours_pp"], rel=1e-9)
    assert d["D3"] == pytest.approx(ours["thrust_MN"]["ours_pp"], rel=1e-9)
    # and the printed values of logs/l5_twoway/t64/long/table.md
    assert d["D1"] == pytest.approx(-3.7640942, abs=5e-8) and d["D2"] == pytest.approx(-3.7640945, abs=5e-8) and d["D3"] == pytest.approx(-10.6771, abs=5e-5)


# ------------------------------------------------------------------------------------------------------------
# the lever offset: split and effect on the deltas
# ------------------------------------------------------------------------------------------------------------
def test_lever_split_three_terms_sum_to_the_offset_of_the_nodal_lever_against_ccblades():
    # strip 0: nodes 0, 1; strip 1: nodes 2, 3; node 4 outside every strip (no force)
    node_strip = np.array([0, 0, 1, 1, -1])
    z_ref = np.array([10.0, 12.0, 20.0, 22.0, 30.0])
    uz = np.array([-0.2, -0.4, -1.0, -3.0, 0.0])
    fx = np.array([100.0, 100.0, 200.0, 0.0, 0.0])
    z_az_ref = np.array([11.5, 21.0])  # CCBlade's lever at the reference arrays
    z_az_def = np.array([11.0, 19.5])  # at the deformed arrays
    s = K.lever_split(node_strip, z_ref, uz, fx, z_az_ref, z_az_def)
    # strip 0: w = 200, lever_ref = 11, lever_def = 10.7, mean U = -0.3; strip 1: w = 200, lever_ref = 21 - ... see below
    # strip 1 nodes 2, 3 carry fx = 200, 0: lever_ref = 20, lever_def = 19, plain mean U = -2.0
    # T1 = lever_ref - z_az_ref: 11 - 11.5 = -0.5, 20 - 21 = -1.0
    # T2 = (lever_def - lever_ref) - mean U: (-0.3 + 0.3) = 0.0, (-1.0 + 2.0) = +1.0
    # T3 = mean U - (z_az_def - z_az_ref): -0.3 - (-0.5) = +0.2, -2.0 - (-1.5) = -0.5
    assert s["w"] == pytest.approx([200.0, 200.0])
    assert s["T1"] == pytest.approx(200.0 * (-0.5) + 200.0 * (-1.0))
    assert s["T2"] == pytest.approx(200.0 * 0.0 + 200.0 * 1.0)
    assert s["T3"] == pytest.approx(200.0 * 0.2 + 200.0 * (-0.5))
    # the identity: Qt_nodal - sum_k w_k z_az_def_k = T1 + T2 + T3
    qt = float((fx * (z_ref + uz)).sum())
    assert s["Qt"] == pytest.approx(qt)
    assert s["offset"] == pytest.approx(qt - (200.0 * 11.0 + 200.0 * 19.5))
    assert s["T1"] + s["T2"] + s["T3"] == pytest.approx(s["offset"], rel=1e-12)


def test_lever_effect_is_the_delta_with_minus_the_delta_without_the_offset_removed_from_both_runs():
    # nodal torque = CCBlade's strip torque (1 + eps) + radial-force term; hand numbers
    q_cf, q_cr = 100.0, 120.0
    eps_f, eps_r = 0.003, -0.001
    q_nf, q_nr = 99.0 + eps_f * q_cf, 119.0 + eps_r * q_cr
    e = K.lever_effect(q_nf, q_nr, q_cf, q_cr, eps_f, eps_r)
    assert e["D_with"] == pytest.approx(100 * (q_nf / q_nr - 1.0))
    assert e["D_without"] == pytest.approx(100 * ((q_nf - eps_f * q_cf) / (q_nr - eps_r * q_cr) - 1.0))
    assert e["effect_pp"] == pytest.approx(e["D_with"] - e["D_without"])
    # no offset in either run: no effect
    assert K.lever_effect(q_nf, q_nr, q_cf, q_cr, 0.0, 0.0)["effect_pp"] == pytest.approx(0.0, abs=1e-12)


# ------------------------------------------------------------------------------------------------------------
# gates and rendering
# ------------------------------------------------------------------------------------------------------------
def test_flexible_gate_compares_the_nodal_resultant_with_the_runs_own_reported_torque_and_thrust():
    ok = K.flexible_gate([100.0, 200.0], [100.0 * (1 + 1e-8), 200.0], [10.0, 20.0], [10.0, 20.0 * (1 + 1e-9)])
    assert ok["pass"] and ok["max_torque_rel"] == pytest.approx(1e-8, rel=1e-3)
    bad = K.flexible_gate([100.0], [100.0 * 1.001], [10.0], [10.0])  # 1e-3 > 5e-4 (T63 G1')
    assert not bad["pass"]


def test_render_shows_both_reference_sets_both_definitions_and_the_verdicts():
    ref = _refs()
    nodal = K.definition_rows({"power": 96.2, "torque": 96.2, "thrust": 89.0}, {"power": 100.0, "torque": 100.0, "thrust": 100.0}, ref)
    ccb = K.definition_rows({"power": 96.0, "torque": 96.0, "thrust": 89.3}, {"power": 100.0, "torque": 100.0, "thrust": 100.0}, ref)
    md = K.render_rows(nodal, ccb)
    for token in ("D1", "D2", "D3", "stored", "q0", "nodal", "CCBlade", "PASS", "RED", "-3.8", "-4.0"):
        assert token in md


@pytest.mark.skipif(not REPORT.exists() or not (REPO / "logs/l5_twoway/t44/dt_refs5.json").exists(), reason="needs the T64 read (report.json) and the T44 references; logs/ is not tracked")
def test_the_reference_sets_are_the_ones_of_the_existing_rebase_table():
    import l5tw_t47_rebase as T47

    report = json.loads(REPORT.read_text())
    refs = json.loads((REPO / "logs/l5_twoway/t44/dt_refs5.json").read_text())
    ref = K.reference_sets(report, refs)
    rows = {r["id"]: r for r in T47.build_rows(report, refs)}
    for k in ("D1", "D2", "D3"):
        assert ref[k]["stored"] == rows[k]["stored"] and ref[k]["q0"] == rows[k]["q0"] and ref[k]["loose"] == rows[k]["loose"]


# ------------------------------------------------------------------------------------------------------------
# the T3 term against the BEM's second-order span shortening (added after the first measurement showed T3 dominates, README "A1")
# ------------------------------------------------------------------------------------------------------------
def test_shortening_part_is_the_force_weighted_shortening_times_cos_of_the_precone():
    w, sh = np.array([200.0, 100.0]), np.array([0.5, 1.0])
    pc = np.radians(-4.0)
    assert K.shortening_part(w, sh, pc) == pytest.approx((200.0 * 0.5 + 100.0 * 1.0) * np.cos(pc))
    assert K.shortening_part(w, np.zeros(2), pc) == 0.0


def test_term_effects_are_the_lever_effect_of_each_named_term_and_zero_where_a_run_has_none():
    q_cf, q_cr = 100.0, 120.0
    q_nf, q_nr = 99.0, 119.0
    e = K.term_effects(q_nf, q_nr, q_cf, q_cr, {"T3": 0.004, "T2": 0.0005}, {"T1": -0.001, "T3": 0.0})
    assert e["T3"] == pytest.approx(K.lever_effect(q_nf, q_nr, q_cf, q_cr, 0.004, 0.0)["effect_pp"])
    assert e["T1"] == pytest.approx(K.lever_effect(q_nf, q_nr, q_cf, q_cr, 0.0, -0.001)["effect_pp"])
    assert set(e) == {"T1", "T2", "T3"}
