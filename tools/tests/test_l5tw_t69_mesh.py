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
    p.write_text(json.dumps({"verdict": {"healthy": False, "converged": 10, "growth_new": 1.5}}))
    with pytest.raises(M.NotHealthy, match="NOT HEALTHY"):
        M.require_healthy(p)
    p.write_text(json.dumps({"verdict": {"healthy": True}}))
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
