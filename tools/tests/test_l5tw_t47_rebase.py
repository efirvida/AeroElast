"""L5 two-way T47: ``tools/l5tw_t47_rebase.py`` re-judges the T46 rows against the artefact-free OpenFAST references of T44 (stored references kept beside)."""

import copy
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t47_rebase as K  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
REAL_REPORT = REPO / "logs/l5_twoway/t46/report.json"
REAL_REFS = REPO / "logs/l5_twoway/t44/dt_refs5.json"


def _report():
    def fx(ours, of, v="PASS"):
        return {"ours": ours, "of": of, "rel_pct": 100 * (ours / of - 1), "verdict": v}

    def dl(ours, of, v):
        return {"ours_pp": ours, "of_pp": of, "diff_pp": ours - of, "delta_rel_pct": 100 * (ours / of - 1), "verdict": v}

    sonata = {"flex_vs_of_flex": {"power_MW": fx(15.4, 15.3), "torque_MNm": fx(19.4, 19.3), "thrust_MN": fx(2.24, 2.18)},
              "delta_vs_of": {"power_MW": dl(-2.73, -2.726, "PASS"), "torque_MNm": dl(-2.73, -2.717, "PASS"), "thrust_MN": dl(-10.15, -11.78, "RED")},
              "rigid_vs_of_rigid_pct": {"power_MW": 0.58, "thrust_MN": 0.52, "torque_MNm": 0.58}}
    ver = {"tip_flap": fx(14.19, 15.03, "RED"), "tip_edge": fx(-1.43, -1.57, "RED"),
           "twist_prod_0.6": fx(-0.379, -0.909, "RED"), "twist_prod_0.8": fx(-2.144, -2.409, "RED"), "twist_prod_0.95": fx(-4.27, -3.672, "RED")}
    return {"base": {"vs": {"n20": {"sonata": sonata}}}, "verdict": {"n20": ver}}


def _refs():
    def row(q0, loose, **kw):
        return {"richardson": {"q0_last": q0, "uncertainty": 0.001}, "loose_values": [loose, loose], **kw}

    t = {"power_MW/flex": row(15.25, 15.251), "torque_MNm/flex": row(19.27, 19.271), "thrust_MN/flex": row(2.181, 2.1811),
         "delta_power": row(-3.9618, -3.9612), "delta_torque": row(-3.9618, -3.9612), "delta_thrust": row(-12.1715, -12.1726),
         "tip_flap_m/flex": row(15.0, 14.999), "tip_edge_m/flex": row(-1.56, -1.5604),
         "twist_0.6/flex": row(-0.908, -0.9082), "twist_0.8/flex": row(-2.407, -2.4073), "twist_0.95/flex": row(-3.6706, -3.6708)}
    t["power_MW/rigid"] = row(15.884, 15.884, ours=15.83)
    t["thrust_MN/rigid"] = row(2.4838, 2.4838, ours=2.489)
    t["torque_MNm/rigid"] = row(20.064, 20.064, ours=19.996)
    return {"table": t}


def test_rel_pct_is_percent_of_the_reference_value_sign_kept():
    assert K.rel_pct(-2.73, -3.9618) == pytest.approx(-31.09, abs=0.01)
    assert K.rel_pct(15.4, 15.25) == pytest.approx(0.9836, abs=1e-3)


def test_rows_have_both_references_side_by_side_and_the_s5_band_unchanged():
    rows = {r["id"]: r for r in K.build_rows(_report(), _refs())}
    d1 = rows["D1"]
    assert d1["verdict_stored"] == "PASS" and d1["verdict_q0"] == "RED"
    assert d1["gap_q0"] == pytest.approx(-2.73 + 3.9618)
    assert d1["gap_stored"] == pytest.approx(-2.73 + 2.726)
    assert rows["D3"]["verdict_stored"] == "RED" and rows["D3"]["verdict_q0"] == "RED"
    assert rows["P1"]["verdict_q0"] == "PASS" and rows["W3"]["verdict_q0"] == "RED"
    assert rows["F1"]["stored"] == 15.03 and rows["F1"]["q0"] == 15.0
    assert rows["P1"]["loose"] == 15.251 and rows["P1"]["verdict_loose"] == "PASS"


def test_the_band_is_not_an_input():
    with pytest.raises(TypeError):
        K.build_rows(_report(), _refs(), band=50.0)


def test_stored_verdict_disagreeing_with_the_report_raises():
    rep = _report()
    rep["base"]["vs"]["n20"]["sonata"]["delta_vs_of"]["power_MW"]["verdict"] = "RED"
    with pytest.raises(ValueError, match="D1"):
        K.build_rows(rep, _refs())


def test_a_missing_reference_row_raises_instead_of_dropping_the_row():
    refs = _refs()
    del refs["table"]["tip_edge_m/flex"]
    with pytest.raises(KeyError):
        K.build_rows(_report(), refs)


def test_moved_lists_exactly_the_rows_whose_verdict_changes():
    rows = K.build_rows(_report(), _refs())
    assert [r["id"] for r in rows if r["verdict_stored"] != r["verdict_q0"]] == ["D1", "D2"]


@pytest.mark.skipif(not (REAL_REPORT.exists() and REAL_REFS.exists()), reason="products of T44 / T46 not in this checkout")
def test_real_products_reproduce_the_t46_stored_verdicts_and_the_l130_deltas():
    rows = {r["id"]: r for r in K.build_rows(json.loads(REAL_REPORT.read_text()), json.loads(REAL_REFS.read_text()))}
    assert {k: rows[k]["verdict_stored"] for k in ("P1", "P2", "P3", "D1", "D2", "D3", "F1", "E1", "W1", "W2", "W3")} == {
        "P1": "PASS", "P2": "PASS", "P3": "PASS", "D1": "PASS", "D2": "PASS", "D3": "RED", "F1": "RED", "E1": "RED", "W1": "RED", "W2": "RED", "W3": "RED"}
    assert rows["D1"]["gap_q0"] == pytest.approx(1.2318, abs=1e-3)
    assert rows["D3"]["gap_q0"] == pytest.approx(2.0153, abs=1e-3)
    assert copy.deepcopy(rows["D1"])["verdict_q0"] == "RED"


# ---- T51: the same re-base on another run's report (``--ours`` / ``--title``); the defaults print the T47 text exactly --------
def test_render_defaults_name_the_t46_run_and_an_ours_label_replaces_it():
    rows = K.build_rows(_report(), _refs())
    default = K.render(rows, "a.json", "b.json")
    assert default.startswith("# L5 T47: the T46 rows against") and "ours = run 11785736 (T46, N20)" in default
    t51 = K.render(rows, "a.json", "b.json", ours="run <T51 job> (T51, N20, deformed_presweep)", title="# L5 T51: the T51 rows against the artefact-free OpenFAST references of T44")
    assert t51.startswith("# L5 T51: the T51 rows against") and "ours = run <T51 job> (T51, N20, deformed_presweep) and its stored rigid twin" in t51
    assert "11785736" not in t51
    assert t51.split("\n", 3)[3] == default.split("\n", 3)[3].replace("ours = run 11785736 (T46, N20)", "ours = run <T51 job> (T51, N20, deformed_presweep)")


def test_main_passes_ours_and_title_to_the_table(tmp_path):
    if not (REAL_REPORT.exists() and REAL_REFS.exists()):
        pytest.skip("products of T44 / T46 not in this checkout")
    assert K.main(["--report", str(REAL_REPORT), "--out", str(tmp_path), "--ours", "run X (T51)", "--title", "# T51 title"]) == 0
    md = (tmp_path / "table.md").read_text()
    assert md.startswith("# T51 title") and "ours = run X (T51)" in md
