"""L5 T69 (odd/tasks/l5-two-way.md S5 S6 S11; README logs/l5_twoway/t69/README.md section 2): the N20-N30 reading of the S5 rows.

Pure helpers of ``tools/l5tw_t69_mesh.py``: the pre-set rule (a RED row is MESH-DEPENDENT iff |N30 - N20| > 0.25 |N20 - q0|, strict), the direction and the CLOSES flag (toward q0 and >= 0.8 of the gap),
the S6 band of each row (1 % of the N30 value; D1-D3 0.2 pp), the pairing of the two tables by (id, definition), the colour changes, the health refusal and the end-to-end identity (N20 against itself)."""

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t69_mesh as M  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
DEF = "T64 table definition"
NOD = "nodal at X+U (reported)"
DIAG = "CCBlade integral (diagnostic)"


def _row(rid, ours, q0, stored=None, definition=DEF):
    stored = q0 if stored is None else stored
    d = {"id": rid, "name": rid, "unit": "u", "definition": definition, "ours": ours, "stored": stored, "q0": q0, "loose": q0}
    for k, ref in (("stored", stored), ("q0", q0), ("loose", q0)):
        rel = C5.pct(ours, ref)
        d[f"rel_{k}"], d[f"verdict_{k}"], d[f"gap_{k}"] = rel, C5.verdict(rel), ours - ref
    return d


def test_the_rule_constants_are_the_pre_set_ones():
    assert M.MESH_X == 0.25 and M.CLOSE_SHARE == 0.8


def test_change_above_a_quarter_of_the_gap_is_mesh_dependent_and_below_it_is_not():
    assert M.classify(gap=-6.0, change=+2.0)["class"] == "MESH-DEPENDENT"          # rho 0.333
    assert M.classify(gap=-6.0, change=+1.0)["class"] == "NOT MESH-DEPENDENT"      # rho 0.167


def test_exactly_a_quarter_is_not_mesh_dependent():
    c = M.classify(gap=-8.0, change=+2.0)
    assert c["rho"] == 0.25 and c["class"] == "NOT MESH-DEPENDENT"


def test_direction_toward_and_away_from_q0_and_the_closes_flag():
    toward = M.classify(gap=-6.0, change=+4.9)   # rho 0.817, toward q0
    assert toward["direction"] == "TOWARD" and toward["closes"] is True
    short = M.classify(gap=-6.0, change=+4.7)    # rho 0.783
    assert short["direction"] == "TOWARD" and short["closes"] is False
    away = M.classify(gap=-6.0, change=-5.0)     # larger than the gap but the wrong way
    assert away["direction"] == "AWAY" and away["closes"] is False and away["class"] == "MESH-DEPENDENT"
    none = M.classify(gap=-6.0, change=0.0)
    assert none["direction"] == "NONE" and none["closes"] is False and none["class"] == "NOT MESH-DEPENDENT"


def test_a_zero_gap_has_no_class():
    with pytest.raises(ValueError, match="gap"):
        M.classify(gap=0.0, change=1.0)


def test_s6_band_is_one_percent_of_the_n30_value_and_for_the_d_rows_0_2_pp():
    change, unit, inside = M.s6("F1", 99.1, 100.0)                         # N30 - N20 in % of |N30|
    assert change == pytest.approx(0.9) and unit == "%" and inside is True
    assert M.s6("F1", 98.9, 100.0)[2] is False
    assert M.s6("W1", -0.40, -0.39)[0] == pytest.approx(100 * 0.01 / 0.39) and M.s6("W1", -0.40, -0.39)[2] is False   # sign of N30 - N20, size against |N30|
    change, unit, inside = M.s6("D1", -4.30, -4.45)                        # 0.15 pp
    assert change == pytest.approx(-0.15) and unit == "pp" and inside is True
    assert M.s6("D1", -4.30, -4.55)[2] is False                            # 0.25 pp


def test_pairing_is_by_id_and_definition_and_a_missing_row_is_an_error():
    r20 = [_row("D1", -4.3, -4.0, definition=NOD), _row("D1", -3.8, -4.0, definition=DIAG)]
    r30 = [_row("D1", -3.8 + 0.01, -4.0, definition=DIAG), _row("D1", -4.2, -4.0, definition=NOD)]
    out = {(r["id"], r["definition"]): r for r in M.build(r20, r30)}
    assert out[("D1", NOD)]["change"] == pytest.approx(+0.1) and out[("D1", DIAG)]["change"] == pytest.approx(+0.01)
    with pytest.raises(ValueError, match="P1"):
        M.build([_row("F1", 1.0, 1.0)], [_row("P1", 1.0, 1.0)])


def test_a_reference_that_differs_between_the_two_tables_is_an_error():
    with pytest.raises(ValueError, match="q0"):
        M.build([_row("F1", 94.0, 100.0, stored=100.0)], [_row("F1", 94.0, 101.0, stored=100.0)])


def test_only_the_red_reported_rows_against_q0_get_a_class():
    r20 = [_row("F1", 94.0, 100.0), _row("P1", 99.0, 100.0), _row("D1", -3.9, -4.0, definition=DIAG), _row("D1", -4.5, -4.0, definition=NOD)]
    r30 = [_row("F1", 96.0, 100.0), _row("P1", 99.5, 100.0), _row("D1", -3.95, -4.0, definition=DIAG), _row("D1", -4.4, -4.0, definition=NOD)]
    out = {(r["id"], r["definition"]): r for r in M.build(r20, r30)}
    assert out[("F1", DEF)]["class"] == "MESH-DEPENDENT"
    assert out[("D1", NOD)]["class"] == "NOT MESH-DEPENDENT"      # gap -0.5 pp, change +0.1 pp: rho 0.2
    assert out[("P1", DEF)]["class"] is None and out[("D1", DIAG)]["class"] is None
    assert out[("P1", DEF)]["sets"]["q0"]["rho"] == pytest.approx(0.5)   # the arithmetic is printed for every row and every set


def test_colour_change_between_n20_and_n30_is_reported_per_set():
    r20 = [_row("F1", 94.0, 100.0, stored=100.0)]
    r30 = [_row("F1", 96.0, 100.0, stored=100.0)]
    row = M.build(r20, r30)[0]
    assert row["sets"]["q0"]["verdict_n20"] == "RED" and row["sets"]["q0"]["verdict_n30"] == "PASS" and row["sets"]["q0"]["colour_change"] is True
    assert [c["set"] for c in M.colour_changes(M.build(r20, r30))] == ["stored", "q0", "loose"]


def test_the_gap_is_the_n20_value_minus_the_reference_and_the_change_is_n30_minus_n20():
    row = M.build([_row("E1", -1.4255, -1.5602)], [_row("E1", -1.4800, -1.5602)])[0]
    assert row["gap"] == pytest.approx(+0.1347) and row["change"] == pytest.approx(-0.0545)
    assert row["direction"] == "TOWARD" and row["rho"] == pytest.approx(0.0545 / 0.1347)


def test_an_unhealthy_run_is_refused(tmp_path):
    p = tmp_path / "health.json"
    p.write_text(json.dumps({"windows_expected": 6000, "verdict": {"healthy": False, "converged": 10, "growth_new": 1.5}}))
    with pytest.raises(M.NotHealthy, match="NOT HEALTHY"):
        M.require_healthy(p)
    p.write_text(json.dumps({"windows_expected": 6000, "verdict": {"healthy": True}}))
    assert M.require_healthy(p)["healthy"] is True


def test_the_mesh_gate_checks_the_n30_node_and_element_counts(tmp_path):
    p = tmp_path / "rigid.json"
    p.write_text(json.dumps({"nodes": 70681, "elements": 70756}))
    assert M.mesh_gate(p)["pass"] is True
    p.write_text(json.dumps({"nodes": 33091, "elements": 33138}))
    assert M.mesh_gate(p)["pass"] is False


def test_n20_against_itself_gives_no_change_no_class_above_the_rule_and_no_colour_change(tmp_path):
    rb, nd = REPO / "logs/l5_twoway/t64/long/rebase/table.json", REPO / "logs/l5_twoway/t65/table.json"
    rc = M.main(["--n20-rebase", str(rb), "--n20-nodal", str(nd), "--n30-rebase", str(rb), "--n30-nodal", str(nd), "--out", str(tmp_path), "--no-gates"])
    assert rc == 0
    doc = json.loads((tmp_path / "mesh_table.json").read_text())
    assert doc["colour_changes"] == [] and all(r["change"] == 0.0 for r in doc["rows"])
    reds = [r for r in doc["rows"] if r["class"] is not None]
    assert {r["id"] for r in reds} == {"D1", "D2", "D3", "F1", "E1", "W1", "W2", "W3"} and {r["class"] for r in reds} == {"NOT MESH-DEPENDENT"}
    assert "X = 0.25" in (tmp_path / "mesh_table.md").read_text()


# ------------------------------------------------------------------------------------------------------------
# T69 N30-read guards (review findings B1-B6): a gate that fails stops the reading, the health file is the 6000-window one and is read first,
# the N30 tables are not the N20 ones, no stale mesh_table.* survives a refusal, --no-gates is printed in the header
# ------------------------------------------------------------------------------------------------------------
RUN20, RUN30 = "/synthetic/n20-1", "/synthetic/n30-2"
D_NAMES = ("D1", "D2", "D3")


def test_the_closes_flag_at_exactly_eighty_percent_toward_q0():
    c = M.classify(-5.0, 4.0)
    assert c["closes"] is True and c["rho"] == 0.8 and c["direction"] == "TOWARD" and c["class"] == "MESH-DEPENDENT"


def test_a_duplicate_id_and_definition_row_is_an_error_in_either_table():
    with pytest.raises(ValueError, match="duplicate"):
        M.build([_row("F1", 94.0, 100.0), _row("F1", 94.0, 100.0)], [_row("F1", 96.0, 100.0)])
    with pytest.raises(ValueError, match="duplicate"):
        M.build([_row("F1", 94.0, 100.0)], [_row("F1", 96.0, 100.0), _row("F1", 96.0, 100.0)])


def test_a_health_file_of_1000_windows_or_without_the_window_count_is_refused(tmp_path):
    p = tmp_path / "health.json"
    p.write_text(json.dumps({"windows_expected": 1000, "verdict": {"healthy": True}}))
    with pytest.raises(M.NotHealthy, match="NOT HEALTHY.*6000"):
        M.require_healthy(p)
    p.write_text(json.dumps({"verdict": {"healthy": True}}))
    with pytest.raises(M.NotHealthy, match="6000"):
        M.require_healthy(p)
    p.write_text(json.dumps({"windows_expected": 6000, "verdict": {"healthy": True}}))
    assert M.require_healthy(p)["healthy"] is True


def _case(tmp_path, d20, d30, w3=(6.0, 6.0), run20=RUN20, run30=RUN30, health=None, rigid=(70681, 70756), ccb_off=0.0, gates30=None, gates20=None, long20=None, long30=None, h_new=None, h_ref=None, no_gates_key=()):
    q0 = {"D1": -4.0, "D2": -4.0, "D3": -10.0}

    def tables(d, w3v, run, gates, off):
        rb = [dict(_row("F1", 94.0, 100.0), definition=DEF)] + [dict(_row(k, -3.9, q0[k]), definition=DEF) for k in D_NAMES] + [_row("W3", w3v, 5.0)]
        rb = [dict(r, definition=DEF) for r in rb]
        nodal = {k: _row(k, d[k], q0[k], definition=NOD) for k in D_NAMES}
        ccb = {k: _row(k, -3.9, q0[k], definition=DIAG) for k in D_NAMES}
        for r in rb:
            if r["id"] in D_NAMES:
                r["ours"] = ccb[r["id"]]["ours"] * (1.0 + off)
        gates = {"G1prime_flexible": {"pass": True}, "strip_torque_nodal_weights": _strip(7.7e-7), "omega_rigid": 0.0, "flex_power_over_omega_blades_torque": 8.0e-6} if gates is None else gates
        nd = {"run": run, "rows": {"nodal": nodal, "ccb": ccb}, "gates": gates, "gate_ccblade_column_vs_existing_table": {"pass": True}}
        if run in no_gates_key:
            del nd["gates"]
        return {"rows": rb}, nd

    rb20, nd20 = tables(d20, w3[0], run20, gates20, 0.0)
    rb30, nd30 = tables(d30, w3[1], run30, gates30, ccb_off)
    health = health or {"windows_expected": 6000, "verdict": {"healthy": True}, "new": {"run": h_new or run30}, "ref": {"run": h_ref or run20}}
    f = {"rb20": rb20, "nd20": nd20, "rb30": rb30, "nd30": nd30, "health": health, "rigid": {"nodes": rigid[0], "elements": rigid[1]}}
    p = {k: tmp_path / f"{k}.json" for k in f}
    for k in ("rb20", "rb30"):  # a long read: <dir>/report.json (base.runs.n20.run_dir = the run read) and <dir>/rebase/table.json, which records no run
        p[k] = tmp_path / f"long_{k}" / "rebase" / "table.json"
        p[k].parent.mkdir(parents=True)
    for k, v in f.items():
        p[k].write_text(json.dumps(v))
    for k, run in (("20", long20 or run20), ("30", long30 or run30)):
        (tmp_path / f"long_rb{k}" / "report.json").write_text(json.dumps({"base": {"runs": {"n20": {"run_dir": run}}}}))
    out = tmp_path / "out"
    argv = ["--n20-rebase", str(p["rb20"]), "--n20-nodal", str(p["nd20"]), "--n30-rebase", str(p["rb30"]), "--n30-nodal", str(p["nd30"]), "--health", str(p["health"]), "--rigid", str(p["rigid"]), "--out", str(out)]
    return argv, out, p


STILL = {"D1": -4.5, "D2": -4.5, "D3": -12.0}


def _assert_nothing_written(out):
    assert not (out / "mesh_table.md").exists() and not (out / "mesh_table.json").exists()


def test_the_synthetic_n20_n30_read_gives_rho_class_and_closes_around_the_thresholds(tmp_path):
    # D1 gap -0.5, change +0.375 (rho 0.75: MESH-DEPENDENT, not CLOSES); D2 change +0.5 (rho 1.0: CLOSES); D3 gap -2, change +0.5 (rho exactly 0.25: NOT MESH-DEPENDENT)
    argv, out, _ = _case(tmp_path, STILL, {"D1": -4.125, "D2": -4.0, "D3": -11.5}, w3=(6.0, 5.1875))   # W3 gap +1.0, change -0.8125: CLOSES
    assert M.main(argv) == 0
    rows = {(r["id"], r["definition"]): r for r in json.loads((out / "mesh_table.json").read_text())["rows"]}
    d1, d2, d3, w3 = rows[("D1", NOD)], rows[("D2", NOD)], rows[("D3", NOD)], rows[("W3", DEF)]
    assert (d1["rho"], d1["class"], d1["closes"], d1["direction"]) == (0.75, "MESH-DEPENDENT", False, "TOWARD")
    assert (d2["rho"], d2["class"], d2["closes"]) == (1.0, "MESH-DEPENDENT", True)
    assert (d3["rho"], d3["class"], d3["closes"]) == (0.25, "NOT MESH-DEPENDENT", False)
    assert (w3["rho"], w3["class"], w3["closes"], w3["direction"]) == (0.8125, "MESH-DEPENDENT", True, "TOWARD")
    md = (out / "mesh_table.md").read_text()
    assert "(CLOSES)" in md and "GATES NOT CHECKED" not in md


@pytest.mark.parametrize("health", [{"windows_expected": 6000, "verdict": {"healthy": False, "converged": 10}}, {"windows_expected": 1000, "verdict": {"healthy": True}}])
def test_an_unhealthy_or_1000_window_health_exits_3_and_writes_no_table(tmp_path, health, capsys):
    argv, out, _ = _case(tmp_path, STILL, STILL, health=health)
    assert M.main(argv) == 3
    assert "NOT HEALTHY" in capsys.readouterr().err
    _assert_nothing_written(out)


def test_the_health_check_runs_before_the_n30_tables_are_loaded(tmp_path):
    argv, out, p = _case(tmp_path, STILL, STILL, health={"windows_expected": 6000, "verdict": {"healthy": False}})
    p["rb30"].unlink()
    p["nd30"].unlink()
    assert M.main(argv) == 3
    _assert_nothing_written(out)


def test_a_refusal_removes_the_mesh_table_of_an_earlier_invocation(tmp_path):
    argv, out, _ = _case(tmp_path, STILL, STILL, health={"windows_expected": 1000, "verdict": {"healthy": True}})
    out.mkdir()
    (out / "mesh_table.md").write_text("stale")
    (out / "mesh_table.json").write_text("{}")
    assert M.main(argv) == 3
    _assert_nothing_written(out)


@pytest.mark.parametrize("kw", [{"rigid": (33091, 33138)}, {"ccb_off": 1e-6}, {"gates30": {"G1prime_flexible": {"pass": False}}}, {"gates20": {"G1prime_flexible": {"pass": False}}},
                                {"run30": RUN20}])
def test_a_failed_mesh_ccblade_or_nodal_gate_or_n30_tables_of_the_n20_run_exit_4_and_write_no_table(tmp_path, kw):
    argv, out, _ = _case(tmp_path, STILL, STILL, **kw)
    out.mkdir()
    (out / "mesh_table.md").write_text("stale")
    assert M.main(argv) == 4
    _assert_nothing_written(out)


def test_the_n30_files_being_the_n20_files_exit_4(tmp_path):
    argv, out, p = _case(tmp_path, STILL, STILL)
    argv[argv.index("--n30-nodal") + 1] = str(p["nd20"])
    assert M.main(argv) == 4
    _assert_nothing_written(out)


def test_a_nodal_table_that_records_no_run_exits_4(tmp_path):
    argv, out, p = _case(tmp_path, STILL, STILL)
    d = json.loads(p["nd30"].read_text())
    del d["run"]
    p["nd30"].write_text(json.dumps(d))
    assert M.main(argv) == 4
    _assert_nothing_written(out)


def test_the_gated_read_of_healthy_distinct_passing_tables_succeeds(tmp_path):
    argv, out, _ = _case(tmp_path, STILL, STILL)
    assert M.main(argv) == 0
    assert json.loads((out / "mesh_table.json").read_text())["gates"]["health"]["healthy"] is True


def test_no_gates_is_printed_in_the_header_of_the_rendered_table_and_not_otherwise(tmp_path):
    argv, out, _ = _case(tmp_path, STILL, STILL)
    assert M.main([*argv, "--no-gates"]) == 0
    first = (out / "mesh_table.md").read_text().splitlines()[0]
    assert "GATES NOT CHECKED" in first and "--no-gates" in first
    assert M.main(argv) == 0
    assert "GATES NOT CHECKED" not in (out / "mesh_table.md").read_text()


# ------------------------------------------------------------------------------------------------------------
# every input of a side names the same run: health (new.run, ref.run), nodal table (run), long read (report.json base.runs.n20.run_dir of <long>/report.json)
# ------------------------------------------------------------------------------------------------------------
def test_the_health_run_that_differs_from_the_n30_nodal_run_exits_3(tmp_path, capsys):
    argv, out, _ = _case(tmp_path, STILL, STILL, h_new="/synthetic/other-3")
    assert M.main(argv) == 3
    err = capsys.readouterr().err
    assert "/synthetic/other-3" in err and RUN30 in err
    _assert_nothing_written(out)


def test_the_health_reference_run_that_is_not_the_n20_nodal_run_exits_3(tmp_path, capsys):
    argv, out, _ = _case(tmp_path, STILL, STILL, h_ref="/synthetic/other-3")
    assert M.main(argv) == 3
    err = capsys.readouterr().err
    assert "/synthetic/other-3" in err and RUN20 in err
    _assert_nothing_written(out)


@pytest.mark.parametrize("drop", ["new", "ref"])
def test_a_health_file_without_its_run_exits_3_before_the_tables_are_loaded(tmp_path, drop, capsys):
    argv, out, p = _case(tmp_path, STILL, STILL)
    d = json.loads(p["health"].read_text())
    del d[drop]["run"]
    p["health"].write_text(json.dumps(d))
    for k in ("rb20", "nd20", "rb30", "nd30"):
        p[k].unlink()
    assert M.main(argv) == 3
    assert f"{drop}.run" in capsys.readouterr().err
    _assert_nothing_written(out)


def test_an_n30_long_read_of_another_run_than_the_n30_nodal_table_exits_4(tmp_path, capsys):
    argv, out, _ = _case(tmp_path, STILL, STILL, long30="/synthetic/other-3")
    assert M.main(argv) == 4
    err = capsys.readouterr().err
    assert "/synthetic/other-3" in err and RUN30 in err
    _assert_nothing_written(out)


def test_an_n20_long_read_of_another_run_than_the_n20_nodal_table_exits_4(tmp_path, capsys):
    argv, out, _ = _case(tmp_path, STILL, STILL, long20="/synthetic/other-3")
    assert M.main(argv) == 4
    err = capsys.readouterr().err
    assert "/synthetic/other-3" in err and RUN20 in err
    _assert_nothing_written(out)


def test_a_long_read_without_a_recorded_run_exits_4(tmp_path):
    argv, out, p = _case(tmp_path, STILL, STILL)
    p["rb30"].parent.parent.joinpath("report.json").unlink()
    assert M.main(argv) == 4
    _assert_nothing_written(out)


def test_the_tables_disagreeing_among_themselves_is_a_table_refusal_even_if_the_health_agrees_with_the_long_read(tmp_path):
    argv, out, _ = _case(tmp_path, STILL, STILL, run30="/synthetic/n30-2", long30="/synthetic/n30-9", h_new="/synthetic/n30-9")
    assert M.main(argv) == 4
    _assert_nothing_written(out)


def test_spellings_of_one_run_agree_after_resolving_a_trailing_slash_a_dot_segment_and_a_symlink(tmp_path):
    real = tmp_path / "runs" / "n30-2"
    real.mkdir(parents=True)
    link = tmp_path / "link_n30"
    link.symlink_to(real)
    argv, out, _ = _case(tmp_path, STILL, STILL, run30=str(real), long30=str(link) + "/", h_new=str(real / "x" / ".."))
    assert M.main(argv) == 0


def test_the_runs_of_every_input_are_recorded_in_the_json_and_printed_in_the_header(tmp_path):
    argv, out, _ = _case(tmp_path, STILL, STILL)
    assert M.main(argv) == 0
    runs = json.loads((out / "mesh_table.json").read_text())["runs"]
    assert runs == {"health_new": RUN30, "health_ref": RUN20, "n20_nodal": RUN20, "n20_long": RUN20, "n30_nodal": RUN30, "n30_long": RUN30}
    head = (out / "mesh_table.md").read_text().split("\n\n")[0:3]
    text = "\n".join(head)
    assert all(r in text for r in (RUN20, RUN30)) and "health" in text and "long read" in text and "nodal" in text


def test_no_gates_records_the_runs_it_can_read_and_none_for_the_rest(tmp_path):
    argv, out, p = _case(tmp_path, STILL, STILL)
    p["health"].unlink()
    p["rb30"].parent.parent.joinpath("report.json").unlink()
    assert M.main([*argv, "--no-gates"]) == 0
    runs = json.loads((out / "mesh_table.json").read_text())["runs"]
    assert runs["n20_nodal"] == RUN20 and runs["n30_nodal"] == RUN30 and runs["n20_long"] == RUN20
    assert runs["health_new"] is None and runs["health_ref"] is None and runs["n30_long"] is None


# ------------------------------------------------------------------------------------------------------------
# README T69 3 (G-N): the strip identity is reported (FAILED against the pre-set 1e-9, the recorded 1e-6 beside it), it guards the lever split, not D1-D3: no refusal.
# A nodal table with no gates at all is not a pass.  The omega consistency values have no limit: printed as recorded.
# ------------------------------------------------------------------------------------------------------------
def _strip(max_rel):
    return {"max_rel": max_rel, "limit": 1e-6, "pass": max_rel <= 1e-6, "preset_limit": 1e-9, "preset_pass": max_rel <= 1e-9}


@pytest.mark.parametrize("side", ["n20", "n30"])
def test_a_strip_identity_failure_in_a_nodal_table_is_reported_in_the_header_and_the_json_and_does_not_refuse(tmp_path, side):
    gates = {"G1prime_flexible": {"pass": True}, "strip_torque_nodal_weights": _strip(2.0e-6), "omega_rigid": 0.0, "flex_power_over_omega_blades_torque": 8.0e-6}
    argv, out, _ = _case(tmp_path, STILL, STILL, **{f"gates{side[1:]}": gates})
    assert M.main(argv) == 0
    md = (out / "mesh_table.md").read_text()
    line = next(l for l in md.splitlines() if "Strip identity" in l and side.upper() in l)
    assert "FAILED against the pre-set 1e-9" in line and "recorded, not pre-set" in line and "2.000e-06" in line and "lever split" in line and "not D1-D3" in line
    rep = json.loads((out / "mesh_table.json").read_text())["reported_gates"]
    assert rep[side]["strip_torque_nodal_weights"]["max_rel"] == 2.0e-6 and rep[side]["strip_torque_nodal_weights"]["preset_pass"] is False and rep[side]["strip_torque_nodal_weights"]["pass"] is False
    assert json.loads((out / "mesh_table.json").read_text())["gates"]["nodal_failed_gates"][side] == []


def test_the_omega_consistency_values_are_printed_in_the_header_as_recorded_with_no_preset_limit(tmp_path):
    gates = {"G1prime_flexible": {"pass": True}, "strip_torque_nodal_weights": _strip(7.7e-7), "omega_rigid": 0.0, "flex_power_over_omega_blades_torque": 8.0004e-06}
    argv, out, _ = _case(tmp_path, STILL, STILL, gates20=gates)
    assert M.main(argv) == 0
    md = (out / "mesh_table.md").read_text()
    line = next(l for l in md.splitlines() if "omega" in l and "N20" in l)
    assert "recorded, no pre-set limit" in line and "0.000e+00" in line and "8.000e-06" in line
    assert json.loads((out / "mesh_table.json").read_text())["reported_gates"]["n20"]["flex_power_over_omega_blades_torque"] == 8.0004e-06


def test_the_strip_identity_within_the_recorded_limit_is_still_reported_as_failed_against_the_preset(tmp_path):
    gates = {"G1prime_flexible": {"pass": True}, "strip_torque_nodal_weights": _strip(7.7e-7), "omega_rigid": 0.0}
    argv, out, _ = _case(tmp_path, STILL, STILL, gates20=gates)
    assert M.main(argv) == 0
    line = next(l for l in (out / "mesh_table.md").read_text().splitlines() if "Strip identity" in l and "N20" in l)
    assert "FAILED against the pre-set 1e-9" in line and "NOT to be read" not in line


@pytest.mark.parametrize("run", [RUN20, RUN30])
def test_a_nodal_table_with_no_gates_key_exits_4_and_writes_no_table(tmp_path, run, capsys):
    argv, out, _ = _case(tmp_path, STILL, STILL, no_gates_key=(run,))
    assert M.main(argv) == 4
    assert "gates absent" in capsys.readouterr().err
    _assert_nothing_written(out)


def test_another_failed_nodal_gate_still_exits_4_next_to_a_strip_identity_failure(tmp_path):
    gates = {"G1prime_flexible": {"pass": False}, "strip_torque_nodal_weights": _strip(2.0e-6)}
    argv, out, _ = _case(tmp_path, STILL, STILL, gates30=gates)
    assert M.main(argv) == 4
    _assert_nothing_written(out)


def test_the_unchecked_read_reports_the_strip_identity_too(tmp_path):
    gates = {"strip_torque_nodal_weights": _strip(2.0e-6)}
    argv, out, _ = _case(tmp_path, STILL, STILL, gates30=gates)
    assert M.main([*argv, "--no-gates"]) == 0
    assert "Strip identity" in (out / "mesh_table.md").read_text()
