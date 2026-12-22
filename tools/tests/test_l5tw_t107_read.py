"""L5 T107 reading tool (logs/l5_twoway/t107/README_addendum1.md): the pure parts of ``tools/l5tw_t107_read.py``.

Pinned here: the classes of the frozen pre-set (HIT / INSIDE-NEITHER / CONTRADICTED) with the two arithmetic notes of the addendum (D1 point on the edge of its own band, D3 point that does
not follow from the stated hand-off), the provenance gates G-P1 .. G-P4 on synthetic run directories (a run that ran as if an option were off must FAIL, a good one must pass), the health
verdict with the CCBlade root-failure file rule of AGENTS (header only = recorded none, absent = unknown), the rigid-twin gate G-R2, the hand-off arithmetic and the reading of rows against the
three q0 columns (reproducing the stored T92 closing table of run 11790528 with the same row-class function).  The replay, the definition-C replay and the box_skin read need the participant (a
compute-node job) and are exercised by the rehearsal of the addendum, not here.
"""

import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t107_read as K  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
CLOSING = REPO / "logs/l5_twoway/t92/closing_table.json"
COUPLED = REPO / "logs/l5_twoway/t68/coupled.json"

KEY_LINES = ["> " + "  deformed_load_direction: true   # T58", "> " + "  deformed_moment_axis: true   # T107"]


# ------------------------------------------------------------------------------------------------------------
# classes of the pre-set and the two arithmetic notes
# ------------------------------------------------------------------------------------------------------------
def test_classify_uses_the_written_inequalities_on_the_unrounded_value():
    c = K.classify
    assert c(-3.0299 + 0.0599, -3.0299, 0.06, 0.12)["class"] == "HIT"
    assert c(-3.0299 - 0.0599, -3.0299, 0.06, 0.12)["class"] == "HIT"
    assert c(-3.0299 + 0.0601, -3.0299, 0.06, 0.12)["class"] == "INSIDE-NEITHER"
    assert c(-3.0299 + 0.1199, -3.0299, 0.06, 0.12)["class"] == "INSIDE-NEITHER"
    assert c(-3.0299 + 0.1201, -3.0299, 0.06, 0.12)["class"] == "CONTRADICTED"
    assert c(-3.0299 - 0.5, -3.0299, 0.06, 0.12)["class"] == "CONTRADICTED"


def test_classify_without_a_separate_contradiction_limit_has_no_middle_class():
    c = K.classify
    assert c(1.0, 1.0, 0.1, None)["class"] == "HIT"
    assert c(1.2, 1.0, 0.1, None)["class"] == "CONTRADICTED"


def test_classify_reports_the_signed_difference_and_flags_the_edge_without_changing_the_class():
    r = K.classify(-3.0299 + 0.0592, -3.0299, 0.06, 0.12)
    assert r["class"] == "HIT" and r["edge"] is True
    assert r["difference"] == pytest.approx(0.0592)
    assert K.classify(-3.0299 + 0.01, -3.0299, 0.06, 0.12)["edge"] is False
    assert K.classify(-3.0299 + 0.0601, -3.0299, 0.06, 0.12)["edge"] is False  # outside: the class says it, no edge flag


def test_note_d1_point_prediction_sits_on_the_edge_of_its_own_band():
    point = K.N2_D1 + K.HANDOFF_D1_DIRECTION_ONLY
    assert abs(point - (-2.97)) < 0.002  # the pre-set's rounded point
    assert K.HIT_D <= abs(point - K.N2_D1) + 1e-3  # 0.0592 against the band 0.06: the margin is 0.0008
    assert K.HIT_D - abs(point - K.N2_D1) < 0.002
    assert K.classify(point, K.N2_D1, K.HIT_D, K.CONTRA_D)["class"] == "HIT"
    assert K.classify(point + 0.001, K.N2_D1, K.HIT_D, K.CONTRA_D)["class"] == "INSIDE-NEITHER"  # one thousandth above the point: out of the band


def test_note_d3_stated_hand_off_gives_minus_10_703_not_minus_10_69():
    point = K.N2_D3 + K.HANDOFF_D3_DIRECTION_ONLY
    assert point == pytest.approx(-10.7030, abs=2e-3)
    assert abs(point - (-10.69)) > 0.01  # the pre-set's printed point does not follow from its own hand-off
    assert K.D3_POINT == pytest.approx(point, abs=1e-12)
    assert K.D3_POINT_PRESET_PRINTED == -10.69
    # the gap to q0 0R the pre-set prints (+1.74) goes with -10.69; with the arithmetic point it is +1.73
    assert round(K.D3_POINT_PRESET_PRINTED - K.Q0_D3_0R, 2) == 1.74
    assert round(K.D3_POINT - K.Q0_D3_0R, 2) == 1.73


def test_hand_off_of_the_direction_only_run_is_what_the_stored_run_and_replay_give():
    assert K.HANDOFF_D1_DIRECTION_ONLY == pytest.approx(-2.40345 - (-2.4626), abs=1e-4)
    assert K.HANDOFF_D3_DIRECTION_ONLY == pytest.approx(-10.70303 - (-10.6714), abs=1e-4)


# ------------------------------------------------------------------------------------------------------------
# G-P1 .. G-P4 on synthetic run directories
# ------------------------------------------------------------------------------------------------------------
GOOD_DIFF = "diff -r /a/case/fluid.yaml /b/case/fluid.yaml\n47a48,49\n" + "\n".join(KEY_LINES) + "\n"


def test_case_diff_accepts_only_the_two_key_lines():
    assert K.check_case_diff(GOOD_DIFF)["pass"] is True
    two_hunks = "diff -r a b\n47a48\n" + KEY_LINES[0] + "\n50a52\n" + KEY_LINES[1] + "\n"
    assert K.check_case_diff(two_hunks)["pass"] is True


@pytest.mark.parametrize(
    "text",
    [
        "diff -r a b\n47a48\n" + KEY_LINES[0] + "\n",  # one key missing: ran as if the moment axis were off
        "diff -r a b\n47a48\n" + KEY_LINES[1] + "\n",
        "",  # empty diff: neither key present
        GOOD_DIFF + "12c13\n< a: 1\n---\n> a: 2\n",  # something else changed
        "diff -r a b\n47a48,49\n" + KEY_LINES[0] + "\n> " + "  deformed_moment_axis: false\n",  # the key is there but off
        GOOD_DIFF + "> " + "  extra_key: true\n",
    ],
)
def test_case_diff_rejects_anything_else(text):
    assert K.check_case_diff(text)["pass"] is False


def test_proof_gate_needs_the_ok_line_and_no_failure_line():
    assert K.check_proof("noise\nT107 PROOF imports x\nT107 PROOF OK\n")["pass"] is True
    assert K.check_proof("T107 PROOF FAILED [] True True True False ring\n")["pass"] is False
    assert K.check_proof("T68 PROOF OK\n")["pass"] is False  # another task's proof is not this run's
    assert K.check_proof("")["pass"] is False


def test_fluid_log_gate_needs_the_construction_line_of_the_option():
    assert K.check_fluid_log("a\nbem.deformed_moment_axis on: Mp acts about the tangent ...\nb\n")["pass"] is True
    assert K.check_fluid_log("only the direction option is on\n")["pass"] is False


def test_case_equal_gate_compares_bytes(tmp_path):
    a, b = tmp_path / "a.yaml", tmp_path / "b.yaml"
    a.write_bytes(b"bem:\n  x: 1\n")
    b.write_bytes(b"bem:\n  x: 1\n")
    assert K.check_case_equal(a, b.read_bytes())["pass"] is True
    assert K.check_case_equal(a, b"bem:\n  x: 2\n")["pass"] is False


def _write_window(run, t, names, cone_deg, second=None, a_ref_deg=None):
    d = run / "bem_fsi_results" / f"{t:g}"
    d.mkdir(parents=True)
    n = len(cone_deg)
    cols = [np.linspace(4, 120, n)] * (len(names) - 2) + [np.asarray(cone_deg), np.asarray(cone_deg if second is None else second)]
    header = ",".join(names)
    np.savetxt(d / "bem_sectional.csv", np.column_stack(cols), delimiter=",", header=header, comments="")


NAMES = ["r[m]", "dr[m]", "L_applied[m]", "load_cone[deg]", "moment_axis_cone[deg]"]


def _run_with_windows(tmp_path, tips_deg, second=None, names=NAMES, a_ref=None, times=(50.0, 54.0, 55.5, 58.0, 60.0)):
    a_ref = np.full(6, -5.6) if a_ref is None else a_ref
    run = tmp_path / "run"
    for t in times:
        cone = a_ref.copy()
        cone[-3:] = tips_deg
        _write_window(run, t, names, cone, second)
    return run, a_ref


def test_csv_gate_passes_when_both_columns_equal_and_the_tip_left_the_reference_slope(tmp_path):
    run, a_ref = _run_with_windows(tmp_path, tips_deg=[-14.0, -15.0, -16.0])
    r = K.check_csv_provenance(run, a_ref, t_end=60.0, t_rev=7.9365)
    assert r["pass"] is True
    assert r["windows_read"] == 4  # 50.0 is before the last revolution
    assert r["min_tip_departure_deg"] > 5.0


def test_csv_gate_fails_without_the_columns(tmp_path):
    run, a_ref = _run_with_windows(tmp_path, [-14.0, -15.0, -16.0], names=["r[m]", "dr[m]", "L_applied[m]", "a[deg]", "b[deg]"])
    assert K.check_csv_provenance(run, a_ref, t_end=60.0, t_rev=7.9365)["pass"] is False


def test_csv_gate_fails_when_the_two_columns_differ(tmp_path):
    run, a_ref = _run_with_windows(tmp_path, [-14.0, -15.0, -16.0], second=np.full(6, -5.6))
    assert K.check_csv_provenance(run, a_ref, t_end=60.0, t_rev=7.9365)["pass"] is False


def test_csv_gate_fails_when_the_applied_angle_is_the_reference_one_everywhere(tmp_path):
    run, a_ref = _run_with_windows(tmp_path, tips_deg=[-5.6, -5.6, -5.6])  # the option acted on nothing
    r = K.check_csv_provenance(run, a_ref, t_end=60.0, t_rev=7.9365)
    assert r["pass"] is False and r["min_tip_departure_deg"] < 5.0


def test_csv_gate_fails_when_no_window_of_the_last_revolution_exists(tmp_path):
    run, a_ref = _run_with_windows(tmp_path, [-14.0, -15.0, -16.0], times=(1.0, 2.0))
    assert K.check_csv_provenance(run, a_ref, t_end=60.0, t_rev=7.9365)["pass"] is False


# ------------------------------------------------------------------------------------------------------------
# health and the root-failure file rule
# ------------------------------------------------------------------------------------------------------------
def _root_csv(run, rows):
    d = run / "bem_fsi_results"
    d.mkdir(parents=True, exist_ok=True)
    head = "Window,Time [s],Converged,Evaluations,Real-azimuth strips,Sector strips"
    (d / "bem_root_failures.csv").write_text("\n".join([head, *rows]) + "\n")


def test_root_failure_rule_header_only_is_recorded_none(tmp_path):
    _root_csv(tmp_path, [])
    r = K.root_failure_status(tmp_path)
    assert r["status"] == "recorded, none" and r["unknown"] is False and r["read_window_converged"] == 0


def test_root_failure_rule_absent_file_is_unknown_never_zero(tmp_path):
    r = K.root_failure_status(tmp_path)
    assert r["status"] == "unknown (no file)" and r["unknown"] is True and r["read_window_converged"] is None


def test_root_failure_rule_not_observable_rows_are_unknown(tmp_path):
    _root_csv(tmp_path, ["5000,57.0,1,not observable,3,"])
    r = K.root_failure_status(tmp_path)
    assert r["unknown"] is True and r["status"] == "unknown (not observable)"


def test_root_failure_rule_a_converged_failure_in_the_read_window_is_counted(tmp_path):
    _root_csv(tmp_path, ["5000,57.0,1,31,3,", "10,0.14,0,31,3,"])
    r = K.root_failure_status(tmp_path)
    assert r["status"] == "recorded, failures" and r["read_window_converged"] == 1 and r["unknown"] is False


def _h61(healthy=True, root_ok=None):
    return {"verdict": {"healthy": healthy, "reached_span": True, "converged": 5998, "converged_minimum": 5997, "ratio": 1.02, "non_finite": 0, "growth_new": 0.9999, "root_search_ok": root_ok}}


def test_health_verdict_needs_the_t61_verdict_and_the_t51_drift_limit():
    drift = {"power_drift_last_vs_prev_rev": 1e-6, "thrust_drift_last_vs_prev_rev": -2e-6, "torque_drift_last_vs_prev_rev": 3e-7}
    assert K.health_verdict(_h61(), drift, {"unknown": False})["healthy"] is True
    assert K.health_verdict(_h61(healthy=False), drift, {"unknown": False})["healthy"] is False
    bad = drift | {"thrust_drift_last_vs_prev_rev": 2e-4}
    r = K.health_verdict(_h61(), bad, {"unknown": False})
    assert r["healthy"] is False and r["drift_ok"] is False


def test_health_verdict_with_unknown_root_failures_is_not_a_failure_but_is_carried():
    drift = {"power_drift_last_vs_prev_rev": 0.0, "thrust_drift_last_vs_prev_rev": 0.0, "torque_drift_last_vs_prev_rev": 0.0}
    r = K.health_verdict(_h61(), drift, {"unknown": True, "status": "unknown (no file)"})
    assert r["healthy"] is True and r["root_failures_unknown"] is True


# ------------------------------------------------------------------------------------------------------------
# the rigid twin with the run's own keys (G-R2) and the hand-off
# ------------------------------------------------------------------------------------------------------------
def _measure(q, t, run="/r", failed=()):
    return {"config": {"run": run}, "rigid": {"nodal_mean_single_blade": {"Q": q, "T": t}}, "failed_gates": list(failed)}


def _replay(mode, q, t):
    return {"cells": {"rigid": {mode: {"torque": q, "thrust": t}}}}


def test_rigid_twin_gate_passes_at_1e_9_and_fails_beyond():
    rep = _replay("full", 6676226.4426875515, 829657.4723176941)
    assert K.check_rigid_twin(_measure(6676226.4426875515 * (1 + 5e-10), 829657.4723176941), rep, "full", "/r")["pass"] is True
    assert K.check_rigid_twin(_measure(6676226.4426875515 * (1 + 5e-9), 829657.4723176941), rep, "full", "/r")["pass"] is False
    assert K.check_rigid_twin(_measure(6664847.199579627, 829657.4723176941), rep, "full", "/r")["pass"] is False  # the keys-off twin is not this run's twin (-0.17 %)


def test_rigid_twin_gate_fails_for_a_foreign_run_or_a_measure_with_failed_gates():
    rep = _replay("full", 1.0, 1.0)
    assert K.check_rigid_twin(_measure(1.0, 1.0, run="/other"), rep, "full", "/r")["pass"] is False
    assert K.check_rigid_twin(_measure(1.0, 1.0, failed=["R_rigid_ccblade_vs_stored_twin"]), rep, "full", "/r")["pass"] is False


def test_mode_of_the_case_keys():
    assert K.mode_of({"deformed_load_direction": True, "deformed_moment_axis": True}) == "full"
    assert K.mode_of({"deformed_load_direction": True}) == "follow"
    assert K.mode_of({"deformed_moment_axis": True}) == "axis"
    assert K.mode_of({}) == "dead"


def test_hand_off_is_coupled_minus_replay_of_the_same_state():
    r = K.hand_offs({"D1": -2.97, "D3": -10.70}, {"D1": -3.0299, "D3": -10.6714}, n2={"D1": K.N2_D1, "D3": K.N2_D3})
    assert r["own"]["D1"] == pytest.approx(0.0599)
    assert r["own"]["D3"] == pytest.approx(-0.0286)
    assert r["against_n2"]["D1"] == pytest.approx(-2.97 - K.N2_D1)


# ------------------------------------------------------------------------------------------------------------
# rows against the three q0 columns
# ------------------------------------------------------------------------------------------------------------
@pytest.mark.skipif(not (CLOSING.exists() and COUPLED.exists()), reason="stored T92 / T68 products absent")
def test_reread_reproduces_the_stored_t92_closing_table_for_run_11790528():
    closing = json.loads(CLOSING.read_text())
    prod = json.loads(COUPLED.read_text())["rows"]["production"]
    out = {(r["id"], "diagnostic" in r["definition"]): r for r in K.reread(prod, closing)}
    for c in closing["rows"]:
        got = out[(c["id"], c["diagnostic"])]
        for s in K.SETS:
            want = c["reads"][s]["n20"]
            assert got["reads"][s]["class"] == want["class"], (c["id"], s)
            assert got["reads"][s]["rel"] == pytest.approx(want["rel"], abs=1e-9)
            assert got["reads"][s]["gap"] == pytest.approx(want["gap"], abs=1e-9)


@pytest.mark.skipif(not CLOSING.exists(), reason="stored T92 products absent")
def test_reread_refuses_a_row_without_a_reference():
    closing = json.loads(CLOSING.read_text())
    with pytest.raises(KeyError):
        K.reread([{"id": "X9", "definition": "T64 table definition", "ours": 1.0}], closing)


# ------------------------------------------------------------------------------------------------------------
# predicted against measured
# ------------------------------------------------------------------------------------------------------------
def _at_the_points():
    m = {"D1": K.N2_D1 + 0.03, "D1_C": -3.4379, "D3": K.D3_POINT, "D3_C_gap": 1.75, "D1_diag": -3.669}
    m |= {"P1": 15.2499, "P2": 19.2627, "P3": 2.2226, "F1": 13.826, "E1": -1.4363, "W1": -0.4097, "W2": -2.2104, "W3": -4.3327}
    m |= {"W1_box": -0.504, "W2_box": -1.911, "W3_box": -3.339}
    return m


def _ctx(**over):
    ctx = {"D2": K.N2_D1 + 0.03, "classes_0R": {"P1": "PASS", "P2": "PASS", "P3": "PASS", "F1": "PASS", "E1": "PASS", "W1": "diag RED-", "W2": "diag RED-", "W3": "RED+"},
           "r_production": {"R1": 15.83072, "R2": 19.9963, "R3": 2.48896}, "r_measured": {"R1": 15.83072, "R2": 19.9963, "R3": 2.48896}}
    return ctx | over


def test_evaluate_at_the_preset_points_everything_is_a_hit():
    res = K.evaluate(_at_the_points(), _ctx())
    by = {r["key"]: r for r in res}
    assert all(r["class"] == "HIT" for r in res), {k: v["class"] for k, v in by.items() if v["class"] != "HIT"}
    assert {"D1", "D1_C", "D3", "D3_C_gap", "D1_diag", "P1", "R1", "F1", "E1", "W1", "W3_box"} <= set(by)


def test_evaluate_contradictions_follow_the_contradicted_if_column():
    m = _at_the_points() | {"D1": K.N2_D1 + 0.13}
    assert {r["key"]: r for r in K.evaluate(m, _ctx())}["D1"]["class"] == "CONTRADICTED"
    # D1 and D2 apart by more than 0.02
    r = {r["key"]: r for r in K.evaluate(_at_the_points(), _ctx(D2=K.N2_D1 + 0.03 + 0.05))}["D1"]
    assert r["class"] == "CONTRADICTED" and "D1 - D2" in " ".join(r["contradicted_by"])
    # a twist row that turns PASS contradicts the "no change of class" prediction
    r = {r["key"]: r for r in K.evaluate(_at_the_points(), _ctx(classes_0R={"P1": "PASS", "P2": "PASS", "P3": "PASS", "F1": "PASS", "E1": "PASS", "W1": "diag PASS", "W2": "diag RED-", "W3": "RED+"}))}["W1"]
    assert r["class"] == "CONTRADICTED"
    # F1 turning RED, a P row leaving PASS
    ctx = _ctx(classes_0R={"P1": "PASS", "P2": "PASS", "P3": "RED+", "F1": "RED+", "E1": "PASS", "W1": "diag RED-", "W2": "diag RED-", "W3": "RED+"})
    by = {r["key"]: r for r in K.evaluate(_at_the_points(), ctx)}
    assert by["F1"]["class"] == "CONTRADICTED" and by["P3"]["class"] == "CONTRADICTED"


def test_evaluate_a_value_between_tolerance_and_contradiction_is_inside_neither():
    by = {r["key"]: r for r in K.evaluate(_at_the_points() | {"F1": 13.826 + 0.15}, _ctx())}
    assert by["F1"]["class"] == "INSIDE-NEITHER"
    by = {r["key"]: r for r in K.evaluate(_at_the_points() | {"F1": 13.826 + 0.25}, _ctx())}
    assert by["F1"]["class"] == "CONTRADICTED"


def test_evaluate_rigid_rows_demand_the_production_value_to_1e_9():
    ctx = _ctx(r_measured={"R1": 15.83072 * (1 + 2e-9), "R2": 19.9963, "R3": 2.48896})
    by = {r["key"]: r for r in K.evaluate(_at_the_points(), ctx)}
    assert by["R1"]["class"] == "CONTRADICTED" and by["R2"]["class"] == "HIT"


def test_evaluate_d3_is_contradicted_when_the_axis_option_moved_the_thrust():
    by = {r["key"]: r for r in K.evaluate(_at_the_points() | {"D3": K.N2_D3 - 0.11}, _ctx())}
    assert by["D3"]["class"] in ("INSIDE-NEITHER", "CONTRADICTED")
    by = {r["key"]: r for r in K.evaluate(_at_the_points() | {"D3": K.D3_POINT - 0.13}, _ctx())}
    assert by["D3"]["class"] == "CONTRADICTED"


def test_d_row_classes_by_the_resolution_rule_and_the_five_percent_colour_are_both_reported():
    row = {"id": "D1", "definition": "nodal at X+U (reported)", "ours": -2.97, "verdict_q0": "RED"}
    closing = {"rows": [{"id": "D1", "diagnostic": False, "q0": {"style0R": -3.84206, "style0": -3.91418, "style2": -3.96183}}]}
    r = K.reread([row], closing)[0]
    assert r["reads"]["style0R"]["class"] == "resolved+"
    assert r["reads"]["style0R"]["gap"] == pytest.approx(0.87206)
    assert r["colour_t65_q0_style2"] == "RED"


def test_render_markdown_names_failed_gates_and_the_rehearsal_label():
    doc = {"title": "REHEARSAL", "failed_gates": ["G-P1 case diff"], "rows": [], "predictions": [], "gates": [], "notes": []}
    md = K.render_md(doc)
    assert "GATE FAILED" in md and "G-P1 case diff" in md and "REHEARSAL" in md.splitlines()[0]
    assert "GATE FAILED" not in K.render_md(doc | {"failed_gates": []})


# ------------------------------------------------------------------------------------------------------------
# the assembly on stored products (no participant): a run read without its gates is refused, the missing steps are named
# ------------------------------------------------------------------------------------------------------------
T68_RUN = Path(os.environ.get("SCRATCH", "/nonexistent")) / "l5_twoway/t68/n20_sv_tight60_t68_follow_kgu_false-11791380"
T68_LONG, T68_NODAL = REPO / "logs/l5_twoway/t68/long_follow", REPO / "logs/l5_twoway/t68/nodal_follow"


@pytest.mark.skipif(not (T68_RUN.exists() and (T68_LONG / "rebase/table.json").exists() and (T68_NODAL / "table.json").exists() and CLOSING.exists()), reason="stored T68 products absent")
def test_read_without_gates_and_participant_steps_exits_6_names_what_is_missing_and_writes_the_products(tmp_path, capsys):
    rc = K.main(["read", "--run", str(T68_RUN), "--long", str(T68_LONG), "--nodal", str(T68_NODAL), "--title", "REHEARSAL test", "--out", str(tmp_path)])
    assert rc == K.EXIT_GATE_FAILED
    doc = json.loads((tmp_path / "read.json").read_text())
    assert "gates.json (provenance, health)" in doc["failed_gates"]
    assert {"D1", "D3", "P1", "R1", "F1", "W3"} <= {p["key"] for p in doc["predictions"]}
    assert not {"D1_C", "D3_C_gap", "W1_box"} & {p["key"] for p in doc["predictions"]}
    assert any("NOT EVALUATED" in n and "D1_C" in n for n in doc["notes"])
    md = (tmp_path / "read.md").read_text()
    assert md.splitlines()[0] == "# REHEARSAL test" and "GATE FAILED" in md and "T92 flags" in md
