"""L5 T77 (odd/tasks/l5-two-way.md S5 S6 S11; README logs/l5_twoway/t77/README.md section 2): the repeatability reading of the S5 rows between run 11790528 and the T77 run.

``tools/l5tw_t77_repeat.py``: delta_r = q_T77 - q_11790528 per row, B_r the S6 band of the row (1 % of |q_11790528|; D rows 0.2 pp), HOLDS iff |delta_r| <= 0.1 B_r (boundary included), u_e = |delta_r| (and |delta_r| / sqrt 2 beside),
the gates of the T69 reading (health first, exit 3; mesh counts 33091 / 33138, nodal gates, CCBlade column, the two runs distinct, exit 4) and no file left behind by a refusal."""

import json
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t77_repeat as R  # noqa: E402

DEF = "T64 table definition"
NOD = "nodal at X+U (reported)"
DIAG = "CCBlade integral (diagnostic)"
D_NAMES = ("D1", "D2", "D3")
RUN_REF = "/runs/11790528"
RUN_NEW = "/runs/11792329"


def _row(rid, ours, q0, stored=None, definition=DEF):
    stored = q0 if stored is None else stored
    d = {"id": rid, "name": rid, "unit": "u", "definition": definition, "ours": ours, "stored": stored, "q0": q0, "loose": q0}
    for k, ref in (("stored", stored), ("q0", q0), ("loose", q0)):
        rel = C5.pct(ours, ref)
        d[f"rel_{k}"], d[f"verdict_{k}"], d[f"gap_{k}"] = rel, C5.verdict(rel), ours - ref
    return d


def test_the_constants_are_the_pre_set_ones():
    assert R.HOLD_SHARE == 0.1 and R.RIGID_COUNTS == (33091, 33138) and R.HEALTH_WINDOWS == 6000


def test_the_band_is_one_percent_of_the_reference_value_and_for_the_d_rows_0_2_pp():
    assert R.band("F1", -100.0) == (1.0, "%")                 # 1 % of |q_11790528|, the reference of the band is the old run
    assert R.band("D2", -4.0) == (0.2, "pp")
    assert R.band("D3", +12.3) == (0.2, "pp")


def test_a_delta_at_a_tenth_of_the_band_holds_and_above_it_is_refuted():
    r = R.build([_row("F1", 100.0, 100.0)], [_row("F1", 100.1, 100.0)])[0]    # B = 1.0, 0.1 B = 0.1: exactly on the boundary
    assert r["verdict"] == "HOLDS" and r["delta"] == pytest.approx(0.1) and r["band"] == 1.0 and r["ratio"] == pytest.approx(0.1)
    r = R.build([_row("F1", 100.0, 100.0)], [_row("F1", 100.1001, 100.0)])[0]
    assert r["verdict"] == "REFUTED"
    r = R.build([_row("F1", 100.0, 100.0)], [_row("F1", 99.8999, 100.0)])[0]   # the sign of the delta does not matter
    assert r["verdict"] == "REFUTED" and r["delta"] < 0


def test_d_rows_use_0_2_pp_and_so_a_hundredth_of_a_pp_holds_and_three_hundredths_refute():
    old = [_row("D1", -4.5, -4.0, definition=NOD), _row("D2", -4.5, -4.0, definition=DIAG)]
    new = [_row("D1", -4.49, -4.0, definition=NOD), _row("D2", -4.47, -4.0, definition=DIAG)]
    out = {(r["id"], r["definition"]): r for r in R.build(old, new)}
    assert out[("D1", NOD)]["verdict"] == "HOLDS" and out[("D1", NOD)]["band_unit"] == "pp" and out[("D1", NOD)]["band"] == 0.2
    assert out[("D2", DIAG)]["verdict"] == "REFUTED"


def test_the_band_does_not_move_with_the_new_value():
    # |delta| 0.15 against B = 1 % of the OLD value 10 (0.1) -> REFUTED; against 1 % of the new value 15 it would be 0.1 x 0.15 = 0.015 band and also refuted, so use a case where the two differ:
    # old 100, new 90: delta -10; the band of the old value is 1, of the new 0.9; the ratio printed is against the old one
    r = R.build([_row("F1", 100.0, 100.0)], [_row("F1", 90.0, 100.0)])[0]
    assert r["band"] == 1.0 and r["ratio"] == pytest.approx(10.0)


def test_u_e_is_the_absolute_delta_and_the_sqrt_two_value_is_only_beside_it():
    r = R.build([_row("W3", 5.0, 5.0)], [_row("W3", 4.9, 5.0)])[0]
    assert r["u_e"] == pytest.approx(0.1) and r["u_e_over_sqrt2"] == pytest.approx(0.1 / math.sqrt(2.0))


def test_pairing_is_by_id_and_definition_a_missing_row_and_a_duplicate_are_errors():
    old = [_row("D1", -4.3, -4.0, definition=NOD), _row("D1", -3.8, -4.0, definition=DIAG)]
    new = [_row("D1", -3.8, -4.0, definition=DIAG), _row("D1", -4.3, -4.0, definition=NOD)]
    assert [(r["id"], r["definition"]) for r in R.build(old, new)] == [("D1", NOD), ("D1", DIAG)]
    with pytest.raises(ValueError, match="P1"):
        R.build([_row("F1", 1.0, 1.0)], [_row("P1", 1.0, 1.0)])
    with pytest.raises(ValueError, match="duplicate"):
        R.build([_row("F1", 1.0, 1.0), _row("F1", 1.0, 1.0)], [_row("F1", 1.0, 1.0)])


def test_a_reference_that_differs_between_the_two_tables_is_an_error():
    with pytest.raises(ValueError, match="reference differs"):
        R.build([_row("F1", 94.0, 100.0)], [_row("F1", 94.0, 101.0)])


def test_a_run_against_itself_holds_on_every_row_with_zero_delta():
    rows = [_row("F1", 94.0, 100.0), _row("D1", -4.5, -4.0, definition=NOD)]
    out = R.build(rows, rows)
    assert all(r["verdict"] == "HOLDS" and r["delta"] == 0.0 and r["u_e"] == 0.0 for r in out)


def test_the_summary_says_whether_any_row_is_refuted():
    rows = R.build([_row("F1", 100.0, 100.0), _row("W3", 5.0, 5.0)], [_row("F1", 100.0, 100.0), _row("W3", 4.0, 5.0)])
    s = R.summary(rows)
    assert s["any_refuted"] is True and s["refuted"] == [["W3", DEF]] and s["holds"] == 1 and s["n"] == 2
    assert R.summary(R.build([_row("F1", 1.0, 1.0)], [_row("F1", 1.0, 1.0)]))["any_refuted"] is False


# ---- the end-to-end read (files on disk) ----

def _strip(rel):
    return {"max_rel": rel, "limit": 1e-6, "pass": rel <= 1e-6, "preset_limit": 1e-9, "preset_pass": rel <= 1e-9}


def _case(tmp_path, d_old, d_new, w3=(6.0, 6.0), health=None, rigid=(33091, 33138), ccb_off=0.0, gates_new=None, gates_old=None, run_old=RUN_REF, run_new=RUN_NEW, long_new=None, long_old=None):
    q0 = {"D1": -4.0, "D2": -4.0, "D3": -10.0}

    def tables(d, w3v, run, gates, off):
        rb = [_row("F1", 94.0, 100.0)] + [_row(k, -3.9, q0[k]) for k in D_NAMES] + [_row("W3", w3v, 5.0)]
        nodal = {k: _row(k, d[k], q0[k], definition=NOD) for k in D_NAMES}
        ccb = {k: _row(k, -3.9, q0[k], definition=DIAG) for k in D_NAMES}
        for r in rb:
            if r["id"] in D_NAMES:
                r["ours"] = ccb[r["id"]]["ours"] * (1.0 + off)
        g = {"G1prime_flexible": {"pass": True}, "strip_torque_nodal_weights": _strip(7.7e-7), "omega_rigid": 0.0, "flex_power_over_omega_blades_torque": 8.0e-6} if gates is None else gates
        return {"rows": rb}, {"run": run, "rows": {"nodal": nodal, "ccb": ccb}, "gates": g, "gate_ccblade_column_vs_existing_table": {"pass": True}}

    rb_old, nd_old = tables(d_old, w3[0], run_old, gates_old, 0.0)
    rb_new, nd_new = tables(d_new, w3[1], run_new, gates_new, ccb_off)
    health = health or {"windows_expected": 6000, "verdict": {"healthy": True}, "new": {"run": run_new}, "ref": {"run": run_old}}
    p = {"nd_old": tmp_path / "nd_old.json", "nd_new": tmp_path / "nd_new.json", "health": tmp_path / "health.json", "rigid": tmp_path / "rigid.json"}
    for k, v in (("nd_old", nd_old), ("nd_new", nd_new), ("health", health), ("rigid", {"nodes": rigid[0], "elements": rigid[1]})):
        p[k].write_text(json.dumps(v))
    for k, rb, run in (("old", rb_old, long_old or run_old), ("new", rb_new, long_new or run_new)):   # a long read: <dir>/report.json and <dir>/rebase/table.json (which records no run)
        p[f"rb_{k}"] = tmp_path / f"long_{k}" / "rebase" / "table.json"
        p[f"rb_{k}"].parent.mkdir(parents=True)
        p[f"rb_{k}"].write_text(json.dumps(rb))
        (tmp_path / f"long_{k}" / "report.json").write_text(json.dumps({"base": {"runs": {"n20": {"run_dir": run}}}}))
    out = tmp_path / "out"
    argv = ["--ref-rebase", str(p["rb_old"]), "--ref-nodal", str(p["nd_old"]), "--new-rebase", str(p["rb_new"]), "--new-nodal", str(p["nd_new"]), "--health", str(p["health"]), "--rigid", str(p["rigid"]), "--out", str(out)]
    return argv, out, p


STILL = {"D1": -4.5, "D2": -4.5, "D3": -12.0}


def _assert_nothing_written(out):
    assert not (out / "repeat_table.md").exists() and not (out / "repeat_table.json").exists()


def test_the_gated_read_of_healthy_distinct_passing_tables_writes_the_table(tmp_path):
    argv, out, _ = _case(tmp_path, STILL, {"D1": -4.49, "D2": -4.5, "D3": -12.0}, w3=(6.0, 6.0))
    assert R.main(argv) == 0
    j = json.loads((out / "repeat_table.json").read_text())
    rows = {(r["id"], r["definition"]): r for r in j["rows"]}
    assert rows[("D1", NOD)]["delta"] == pytest.approx(0.01) and rows[("D1", NOD)]["verdict"] == "HOLDS"
    assert j["summary"]["any_refuted"] is False and j["rule"]["HOLD_SHARE"] == 0.1
    assert j["runs"]["health_new"] == RUN_NEW and j["runs"]["health_ref"] == RUN_REF
    md = (out / "repeat_table.md").read_text()
    assert "GATES NOT CHECKED" not in md and "HOLDS" in md


def test_the_band_column_carries_the_unit_of_the_row_and_pp_for_the_d_rows_never_a_percent_sign(tmp_path):
    argv, out, _ = _case(tmp_path, STILL, STILL)
    assert R.main(argv) == 0
    lines = {l.split("|")[1].strip() + "/" + l.split("|")[2].strip(): l.split("|") for l in (out / "repeat_table.md").read_text().splitlines() if l.startswith("| F1") or l.startswith("| D1")}
    assert lines["F1/" + DEF][7].strip() == "u"           # B = 1 % of |q| in the row's own unit (the fixture's unit is "u")
    assert lines["D1/" + NOD][7].strip() == "pp"


def test_a_refuted_row_is_reported_in_the_table_and_does_not_fail_the_read(tmp_path):
    argv, out, _ = _case(tmp_path, STILL, {"D1": -4.3, "D2": -4.5, "D3": -12.0}, w3=(6.0, 5.0))
    assert R.main(argv) == 0
    j = json.loads((out / "repeat_table.json").read_text())
    assert j["summary"]["any_refuted"] is True and ["D1", NOD] in j["summary"]["refuted"] and ["W3", DEF] in j["summary"]["refuted"]
    assert "REFUTED" in (out / "repeat_table.md").read_text()


@pytest.mark.parametrize("health", [{"windows_expected": 6000, "verdict": {"healthy": False, "converged": 10}}, {"windows_expected": 1000, "verdict": {"healthy": True}}])
def test_an_unhealthy_or_1000_window_health_exits_3_writes_no_table_and_removes_an_earlier_one(tmp_path, health, capsys):
    argv, out, _ = _case(tmp_path, STILL, STILL, health=health)
    out.mkdir()
    (out / "repeat_table.md").write_text("stale")
    (out / "repeat_table.json").write_text("{}")
    assert R.main(argv) == 3
    assert "NOT HEALTHY" in capsys.readouterr().err
    _assert_nothing_written(out)


def test_the_health_check_runs_before_the_new_tables_are_loaded(tmp_path):
    argv, out, p = _case(tmp_path, STILL, STILL, health={"windows_expected": 6000, "verdict": {"healthy": False}})
    p["rb_new"].unlink()
    p["nd_new"].unlink()
    assert R.main(argv) == 3
    _assert_nothing_written(out)


@pytest.mark.parametrize("kw", [{"rigid": (70681, 70756)}, {"ccb_off": 1e-6}, {"gates_new": {"G1prime_flexible": {"pass": False}}}, {"gates_old": {"G1prime_flexible": {"pass": False}}}, {"run_new": RUN_REF}])
def test_a_failed_mesh_ccblade_or_nodal_gate_or_the_same_run_exit_4_and_write_no_table(tmp_path, kw):
    argv, out, _ = _case(tmp_path, STILL, STILL, **kw)
    out.mkdir()
    (out / "repeat_table.md").write_text("stale")
    assert R.main(argv) == 4
    _assert_nothing_written(out)


def test_the_new_files_being_the_reference_files_exit_4(tmp_path):
    argv, out, p = _case(tmp_path, STILL, STILL)
    argv[argv.index("--new-nodal") + 1] = str(p["nd_old"])
    assert R.main(argv) == 4
    _assert_nothing_written(out)


def test_a_long_read_of_another_run_than_its_nodal_table_exits_4(tmp_path, capsys):
    argv, out, _ = _case(tmp_path, STILL, STILL, long_new="/runs/other")
    assert R.main(argv) == 4
    assert "gate failed" in capsys.readouterr().err
    _assert_nothing_written(out)


def test_a_health_file_of_another_run_than_the_new_tables_exits_3(tmp_path, capsys):
    argv, out, _ = _case(tmp_path, STILL, STILL, health={"windows_expected": 6000, "verdict": {"healthy": True}, "new": {"run": "/runs/other"}, "ref": {"run": RUN_REF}})
    assert R.main(argv) == 3
    assert "NOT HEALTHY" in capsys.readouterr().err
    _assert_nothing_written(out)


def test_a_nodal_table_with_no_gates_key_exits_4(tmp_path):
    argv, out, p = _case(tmp_path, STILL, STILL)
    nd = json.loads(p["nd_new"].read_text())
    del nd["gates"]
    p["nd_new"].write_text(json.dumps(nd))
    assert R.main(argv) == 4
    _assert_nothing_written(out)


def test_the_default_out_directory_is_the_t77_one_and_never_the_t69_one():
    assert R.DEFAULT_OUT == R.REPO / "logs/l5_twoway/t77/repeat"
    assert "t69" not in str(R.DEFAULT_OUT)


def test_the_strip_identity_failure_is_reported_in_the_table_and_the_json_and_does_not_refuse(tmp_path):
    argv, out, _ = _case(tmp_path, STILL, STILL, gates_new={"G1prime_flexible": {"pass": True}, "strip_torque_nodal_weights": _strip(2.0e-6), "omega_rigid": 0.0, "flex_power_over_omega_blades_torque": 8.0e-6})
    assert R.main(argv) == 0   # 2e-6 exceeds the recorded 1e-6 too, as T69 reports it: reported, not a refusal
    line = next(l for l in (out / "repeat_table.md").read_text().splitlines() if "Strip identity" in l and "T77" in l)
    assert "FAILED against the pre-set 1e-9" in line and "recorded, not pre-set" in line and "2.000e-06" in line
    assert json.loads((out / "repeat_table.json").read_text())["gates"]["nodal_failed_gates"]["new"] == []
