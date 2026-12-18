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


# ------------------------------------------------------------------------------------------------------------
# T69 N30-read guards (review findings A1-A4): the nodal definition in sign and frame, a failed gate is on record and stops the exit code,
# the measure / flex of another run is refused, the averaged window is written
# ------------------------------------------------------------------------------------------------------------
def test_nodal_resultant_sign_and_frame_on_negative_and_rotated_layouts():
    c = K.CENTER
    # a tangential force against the rotation: torque = z' F_x with F_x < 0; the axial force is the plain sum of F_y
    X = np.array([[c[0], 0.0, c[2] + 10.0]])
    r = K.nodal_resultants(X, np.zeros((1, 3)), np.array([[-100.0, -5.0, 0.0]]))
    assert r["torque"] == pytest.approx(-1000.0) and r["thrust"] == pytest.approx(-5.0) and r["Qr"] == pytest.approx(0.0)
    # blade swung a quarter turn to x' = +10 / -10 (z' = 0): only the radial force F_z lever counts, torque = -x' F_z (one sign each side)
    Xr = np.array([[c[0] + 10.0, 0.0, c[2]], [c[0] - 10.0, 0.0, c[2]]])
    r = K.nodal_resultants(Xr, np.zeros((2, 3)), np.array([[0.0, 0.0, -50.0], [0.0, 0.0, 50.0]]))
    assert r["Qt"] == pytest.approx(0.0) and r["Qr"] == pytest.approx(500.0 + 500.0) and r["torque"] == pytest.approx(1000.0)
    # the displacement moves the lever of the deformed position: x' = 10 - 4, z' = 0 + 2
    r = K.nodal_resultants(Xr[:1], np.array([[-4.0, 0.0, 2.0]]), np.array([[30.0, 0.0, -50.0]]))
    assert r["torque"] == pytest.approx(2.0 * 30.0 + 6.0 * 50.0)


RUN_A, RUN_B = "/synthetic/l5_twoway/n20_a-1", "/synthetic/l5_twoway/n20_b-2"


def test_exit_codes_are_distinct_and_documented():
    assert K.EXIT_GATE_FAILED not in (0, 1, 2, 5) and K.EXIT_FOREIGN_INPUT not in (0, 1, 2, 5) and K.EXIT_GATE_FAILED != K.EXIT_FOREIGN_INPUT
    assert f"{K.EXIT_GATE_FAILED}" in K.__doc__ and f"{K.EXIT_FOREIGN_INPUT}" in K.__doc__
    assert str(K.EXIT_GATE_FAILED) in K.EXIT_CODES_HELP and str(K.EXIT_FOREIGN_INPUT) in K.EXIT_CODES_HELP


def _gate(ok=True):
    return {"thrust_rel": 0.0, "torque_rel": 0.0, "pass": ok}


def _measure_doc(run, strip_rel=7.0e-7, r_ok=True, n_ok=True):
    lever = {"eps_Qt": 1.0e-3, "qr_over_Qccb": 2.0e-3, "rho_nodal_over_ccb": 1.003, "gate_strip_torque_max_rel": strip_rel,
             "split_over_Qccb": {"T1": 1.0e-4, "T2": 2.0e-4, "T3": 3.0e-4, "T3a": 1.0e-4, "T3b": 2.0e-4}}
    rigid = {"nodal_rotor": {"power": 2.4e6, "torque": 3.0e6, "thrust": 7.0e5}, "gate_R_stored_twin": _gate(r_ok), "gate_N_nodal_vs_ccblade": _gate(n_ok), "gate_omega": 0.0, "ladder": {}, "ladder_met_t64_bound": True,
             "eps_Qt": 5.0e-4, "qr_over_Qccb": 1.0e-3}
    return {"config": {"run": run, "src": {"aeroelast": "/syn/aeroelast"}, "snapshot_commit": "abc", "omega_rad_s": 0.8, "times_s": K.TIMES}, "rigid": rigid, "lever": {"mean": lever}}


def _flex_doc(run, ok=True):
    return {"config": {"run": run, "src": {"aeroelast": "/syn/aeroelast"}, "times_s": K.TIMES}, "gate_G1prime": {"max_torque_rel": 1e-8, "max_thrust_rel": 1e-8, "pass": ok},
            "sampling": {"csv_torque_snapshot_mean_over_revolution_mean": 0.0, "csv_thrust_snapshot_mean_over_revolution_mean": 0.0}, "power_over_blades_torque_rev_mean": 0.8}


def _table_case(tmp_path, monkeypatch, measure_run=RUN_A, flex_run=RUN_A, g1_ok=True, strip_rel=7.0e-7, r_ok=True, n_ok=True, ccb_off=0.0, extra=()):
    """A synthetic run: csvs (6000 windows to t = 60 s), references, the existing-table rows the CCBlade column is checked against, measure and flex of the given runs; returns ``(argv, out)``."""
    import l5tw_t47_rebase as T47

    perf, bem = _csvs()
    monkeypatch.setattr(C5, "read_csv_columns", lambda p: perf if "rotor_performance" in str(p) else bem)
    stored = {"power_W": 2.5e6, "torque_Nm": 3.2e6, "thrust_N": 7.5e5, "omega_rad_s": 0.8}
    report = {"base": {"vs": {"n20": {"sonata": {"delta_vs_of": {"power_MW": {"of_pp": -2.7}, "torque_MNm": {"of_pp": -2.7}, "thrust_MN": {"of_pp": -11.78}}}}}}}
    refs = {"table": {rk: {"richardson": {"q0_last": q0}, "loose_values": [q0]} for rk, q0 in (("delta_power", -3.96), ("delta_torque", -3.96), ("delta_thrust", -12.17))}}
    ccb_rows = K.definition_rows(K.flexible_values(perf, bem, t_end=60.0)["ccb"], K.rigid_ccblade(stored), K.reference_sets(report, refs))
    existing = [dict(ccb_rows[k], id=k, ours=ccb_rows[k]["ours"] * (1.0 + ccb_off)) for k in ("D1", "D2", "D3")]
    monkeypatch.setattr(T47, "build_rows", lambda rep, rf: existing)
    paths = {n: tmp_path / f"{n}.json" for n in ("report", "refs", "stored", "measure", "flex")}
    for n, doc in (("report", report), ("refs", refs), ("stored", stored), ("measure", _measure_doc(measure_run, strip_rel, r_ok, n_ok)), ("flex", _flex_doc(flex_run, g1_ok))):
        paths[n].write_text(json.dumps(doc))
    out = tmp_path / "out"
    argv = ["table", "--run", RUN_A, "--measure", str(paths["measure"]), "--flex", str(paths["flex"]), "--report", str(paths["report"]), "--refs", str(paths["refs"]), "--stored-rigid", str(paths["stored"]), "--out", str(out), *extra]
    return argv, out


def test_a_table_whose_gates_all_pass_exits_zero_without_banner_and_records_the_window(tmp_path, monkeypatch):
    argv, out = _table_case(tmp_path, monkeypatch)
    assert K.main(argv) == 0
    doc = json.loads((out / "table.json").read_text())
    assert doc["failed_gates"] == []
    md = (out / "table.md").read_text()
    assert "GATE FAILED" not in md and "another run" not in md
    w = doc["averaging_window"]
    assert w["nodal"]["n_windows"] == 794 and w["ccb"]["n_windows"] == 794 and w["nodal"]["t_end"] == pytest.approx(60.0) and w["nodal"]["t_start"] == pytest.approx(52.07)
    assert w["nodal"]["t_end_requested"] == 60.0 and w["nodal"]["t_rev_s"] == K.T_REV


@pytest.mark.parametrize("kw, failed", [({"g1_ok": False}, ["G1prime_flexible"]), ({"r_ok": False}, ["R_rigid_ccblade_vs_stored_twin"]), ({"n_ok": False}, ["N_rigid_nodal_vs_ccblade"]),
                                        ({"ccb_off": 1e-6}, ["ccblade_column_vs_existing_table"]),
                                        ({"g1_ok": False, "strip_rel": 1.5e-6}, ["G1prime_flexible"]), ({"r_ok": False, "n_ok": False, "g1_ok": False}, ["G1prime_flexible", "R_rigid_ccblade_vs_stored_twin", "N_rigid_nodal_vs_ccblade"])])
def test_a_failed_gate_still_writes_the_table_names_the_gate_in_the_json_and_a_top_banner_and_exits_with_the_gate_code(tmp_path, monkeypatch, capsys, kw, failed):
    argv, out = _table_case(tmp_path, monkeypatch, **kw)
    assert K.main(argv) == K.EXIT_GATE_FAILED
    doc = json.loads((out / "table.json").read_text())
    assert doc["failed_gates"] == failed
    md = (out / "table.md").read_text()
    first = md.splitlines()[0]
    assert "GATE FAILED" in first and all(g in first for g in failed)
    assert "NOT read as results" in first
    err = capsys.readouterr().err
    assert all(g in err for g in failed)


@pytest.mark.parametrize("strip_rel, recorded_pass", [(7.7e-7, True), (1.5e-6, False), (2.0e-6, False)])
def test_the_strip_identity_is_reported_against_the_preset_and_the_recorded_limit_and_never_refuses_the_d_rows(tmp_path, monkeypatch, capsys, strip_rel, recorded_pass):
    """README T69 3 (G-N): FAILED against the pre-set 1e-9 whatever its value, the recorded 1e-6 printed beside it, guards the lever split and not D1-D3: exit 0, no failed gate, D rows written."""
    argv, out = _table_case(tmp_path, monkeypatch, strip_rel=strip_rel)
    assert K.main(argv) == 0
    doc = json.loads((out / "table.json").read_text())
    assert doc["failed_gates"] == [] and set(doc["rows"]["nodal"]) == {"D1", "D2", "D3"}
    g = doc["lever_split_guard"]
    assert g["max_rel"] == strip_rel and g["preset_limit"] == 1e-9 and g["preset_pass"] is False and g["recorded_limit"] == 1e-6 and g["recorded_pass"] is recorded_pass
    assert doc["gates"]["strip_torque_nodal_weights"]["max_rel"] == strip_rel  # the stored key is unchanged
    md = (out / "table.md").read_text()
    line = next(l for l in md.splitlines() if "Strip identity" in l)
    assert "FAILED against the pre-set 1e-9" in line and "recorded, not pre-set" in line and "lever split" in line and "not D1-D3" in line
    assert ("NOT to be read as a result" in line) is (not recorded_pass)
    assert "GATE FAILED" not in md and "GATE FAILED" not in capsys.readouterr().err


def test_the_omega_consistency_values_are_printed_as_recorded_with_no_preset_limit(tmp_path, monkeypatch):
    argv, out = _table_case(tmp_path, monkeypatch)
    assert K.main(argv) == 0
    md = (out / "table.md").read_text()
    line = next(l for l in md.splitlines() if "omega" in l and "no pre-set limit" in l)
    assert "recorded, no pre-set limit" in line and line.count("0.000e+00") == 2
    doc = json.loads((out / "table.json").read_text())
    assert doc["gates"]["omega_rigid"] == 0.0 and "flex_power_over_omega_blades_torque" in doc["gates"] and doc["failed_gates"] == []


def test_the_lever_split_gate_name_is_the_one_the_consumers_exempt_from_refusal():
    import l5tw_t68_coupled as C68

    assert K.GATE_STRIP_NAME == C68.LEVER_SPLIT_GATE


def test_a_measure_of_another_run_is_refused_and_nothing_is_written(tmp_path, monkeypatch, capsys):
    argv, out = _table_case(tmp_path, monkeypatch, measure_run=RUN_B)
    assert K.main(argv) == K.EXIT_FOREIGN_INPUT
    err = capsys.readouterr().err
    assert RUN_A in err and RUN_B in err and "measure" in err
    assert not out.exists()


def test_a_flex_of_another_run_is_refused_even_with_the_measure_opt_in(tmp_path, monkeypatch, capsys):
    argv, out = _table_case(tmp_path, monkeypatch, flex_run=RUN_B, extra=("--allow-foreign-measure",))
    assert K.main(argv) == K.EXIT_FOREIGN_INPUT
    assert "flex" in capsys.readouterr().err and not out.exists()


def test_a_measure_without_a_recorded_run_is_refused(tmp_path, monkeypatch):
    argv, out = _table_case(tmp_path, monkeypatch)
    p = Path(argv[argv.index("--measure") + 1])
    d = json.loads(p.read_text())
    del d["config"]["run"]
    p.write_text(json.dumps(d))
    assert K.main(argv) == K.EXIT_FOREIGN_INPUT and not out.exists()


def test_the_foreign_measure_opt_in_is_printed_in_the_banner_and_recorded(tmp_path, monkeypatch):
    argv, out = _table_case(tmp_path, monkeypatch, measure_run=RUN_B, extra=("--allow-foreign-measure",))
    assert K.main(argv) == 0
    md = (out / "table.md").read_text()
    assert "--allow-foreign-measure" in md.splitlines()[0] and RUN_B in md.splitlines()[0]
    doc = json.loads((out / "table.json").read_text())
    assert doc["inputs"]["measure_is_foreign"] is True and doc["inputs"]["measure_run"] == RUN_B and doc["inputs"]["flex_run"] == RUN_A


def test_a_run_that_does_not_end_at_the_averaging_end_time_is_refused_before_anything_is_written(tmp_path, monkeypatch):
    argv, out = _table_case(tmp_path, monkeypatch)
    perf, bem = _csvs(n=5000)  # ends at 50 s, the constant 60 s would average an empty / wrong window
    monkeypatch.setattr(C5, "read_csv_columns", lambda p: perf if "rotor_performance" in str(p) else bem)
    with pytest.raises(ValueError, match="60"):
        K.main(argv)
    assert not out.exists()


def test_window_info_reports_first_last_and_count_of_the_averaged_samples():
    perf, _ = _csvs()
    w = K.window_info(perf["Time [s]"])
    assert w == {"t_end_requested": 60.0, "t_rev_s": K.T_REV, "t_start": pytest.approx(52.07), "t_end": pytest.approx(60.0), "n_windows": 794}


def test_measure_and_flex_still_write_their_product_when_a_gate_fails_and_exit_with_the_gate_code(tmp_path, monkeypatch):
    docs = {"measure": _measure_doc(RUN_A, r_ok=False), "flex": _flex_doc(RUN_A, ok=False)}
    docs["measure"]["failed_gates"] = K.measure_failed_gates(docs["measure"])
    docs["flex"]["failed_gates"] = K.flex_failed_gates(docs["flex"])
    assert docs["measure"]["failed_gates"] == ["R_rigid_ccblade_vs_stored_twin"] and docs["flex"]["failed_gates"] == ["G1prime_flexible"]
    for cmd in ("measure", "flex"):
        monkeypatch.setattr(K, cmd, lambda a, stamp, _d=docs[cmd]: _d)
        out = tmp_path / f"{cmd}.json"
        assert K.main([cmd, "--run", RUN_A, "--out", str(out)]) == K.EXIT_GATE_FAILED
        assert json.loads(out.read_text())["failed_gates"] == docs[cmd]["failed_gates"]
        docs[cmd]["failed_gates"] = []
        assert K.main([cmd, "--run", RUN_A, "--out", str(out)]) == 0


def test_measure_failed_gates_lists_r_and_n_and_not_the_strip_identity():
    assert K.measure_failed_gates(_measure_doc(RUN_A)) == []
    assert K.measure_failed_gates(_measure_doc(RUN_A, strip_rel=1.0000001e-6)) == []   # the strip identity is reported (lever_split_guard), not a refusing gate
    assert K.measure_failed_gates(_measure_doc(RUN_A, r_ok=False, n_ok=False)) == ["R_rigid_ccblade_vs_stored_twin", "N_rigid_nodal_vs_ccblade"]
