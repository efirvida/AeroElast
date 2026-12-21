"""sonata-style0-adoption T3 (tools/sonata_style0_t3.py): decks with only the blade replaced, the S5 rows beside the old reference, the T74 budget recomputed.

Pure parts only; the real stored files are the fixtures of the PRESERVE tests (the table with the OLD reference reproduces the stored verdicts and the budget with the OLD reference reproduces the
stored resolution of every row)."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import sonata_style0_t3 as S  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
COUPLED = REPO / "logs/l5_twoway/t68/coupled.json"
REFS = REPO / "logs/l5_twoway/t44/dt_refs5.json"
BUDGET = REPO / "logs/l5_twoway/t74/budget.json"
FILES = ("AeroDyn15.dat", "BeamDyn.dat", "ElastoDyn.dat", "IEA-15-240-RWT_BeamDyn_blade.dat", "run.fst")


def stored():
    return json.loads(COUPLED.read_text()), S.ref_summary(json.loads(REFS.read_text())["table"])


def make_case(d: Path, tag: str) -> Path:
    d.mkdir(parents=True)
    for f in FILES:
        (d / f).write_text(f"{f} {tag}\n")
    return d


# ---------------------------------------------------------------------------------------------------------------- decks
def test_case_plan_names_every_run_once_and_splits_short_from_long_runs():
    plan = S.case_plan(Path("/r"))
    ids = [c["id"] for c in plan]
    assert len(ids) == len(set(ids))
    assert {c["id"] for c in plan if c["flavour"] == "rigid" and c["kind"] == "ladder"} == {"rig_dt010", "rig_dt005", "rig_dt0025", "rig_dt00125"}
    long_runs = {c["id"] for c in plan if c["group"] == "B"}
    assert long_runs == {"rig_dt0025", "rig_dt00125"}  # recorded 10:08 and 21:41; every other run is at most 5:12
    for c in plan:
        assert c["dst"].parts[-1] == c["flavour"]  # the deck is run from <case>/<flavour>, `../common` beside it
    assert all(c["dst"].is_relative_to(Path("/r")) for c in plan)


def test_build_case_replaces_only_the_blade_and_links_common(tmp_path):
    src = make_case(tmp_path / "q0" / "ref_dt010" / "rigid", "q0")
    (src.parent / "common").mkdir()
    blade = tmp_path / "blade.dat"
    blade.write_text("new blade\n")
    dst = tmp_path / "runs" / "rig_dt010" / "rigid"
    rep = S.build_case(src, dst, blade)
    assert rep["differing"] == ["IEA-15-240-RWT_BeamDyn_blade.dat"]
    assert (dst.parent / "common").resolve() == (src.parent / "common").resolve()
    assert not (dst / "run.out").exists()


def test_build_case_with_the_stored_blade_changes_nothing(tmp_path):
    src = make_case(tmp_path / "q0" / "ref_dt010" / "rigid", "q0")
    (src.parent / "common").mkdir()
    rep = S.build_case(src, tmp_path / "runs" / "k0" / "rigid", src / "IEA-15-240-RWT_BeamDyn_blade.dat")
    assert rep["differing"] == []


def test_build_case_refuses_an_existing_destination(tmp_path):
    src = make_case(tmp_path / "q0" / "ref_dt010" / "rigid", "q0")
    (src.parent / "common").mkdir()
    blade = tmp_path / "b.dat"
    blade.write_text("x\n")
    S.build_case(src, tmp_path / "d" / "rigid", blade)
    with pytest.raises(FileExistsError):
        S.build_case(src, tmp_path / "d" / "rigid", blade)


def test_rigid_blade_is_the_stored_construction_stiffness_x1e3_mass_unchanged():
    old = REPO / "logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat"
    stored_rigid = S.SCRATCH / "l5_twoway/t3/rigid/IEA-15-240-RWT_BeamDyn_blade.dat"
    if not stored_rigid.exists():
        pytest.skip("stored t3 rigid deck not on this machine")
    g = S.rigid_blade_gate(old, stored_rigid)
    assert g["ok"], g


def test_rigid_blade_gate_fails_on_another_blade(tmp_path):
    a, b = tmp_path / "a.dat", tmp_path / "b.dat"
    a.write_text(" 0.5 \n")
    b.write_text("something else\n")
    assert not S.rigid_blade_gate(a, b)["ok"]


# ---------------------------------------------------------------------------------------------------------------- reads
def test_max_rel_diff_names_the_worst_key_and_ignores_non_numbers():
    a = {"power_MW": 15.0, "twist_deg": {"0.6": -0.9, "0.8": -2.4}, "n_samples": 794, "tag": "x"}
    b = {"power_MW": 15.0, "twist_deg": {"0.6": -0.9, "0.8": -2.4 * (1 + 3e-6)}, "n_samples": 794, "tag": "y"}
    d = S.max_rel_diff(a, b)
    assert d["where"] == "twist_deg/0.8"
    assert d["max_rel"] == pytest.approx(3e-6 / (1 + 3e-6), rel=1e-9)  # relative to b, the reference
    assert S.max_rel_diff(a, a)["max_rel"] == 0.0


def test_max_rel_diff_refuses_reads_with_different_keys():
    with pytest.raises(ValueError):
        S.max_rel_diff({"a": 1.0}, {"b": 1.0})


# ---------------------------------------------------------------------------------------------------------------- the closing table
def test_closing_rows_with_the_old_reference_reproduce_every_stored_verdict_and_relative_difference():
    coupled, old = stored()
    out = S.closing_rows(coupled, old, old)
    n = 0
    for v in S.VARIANTS:
        for r in out[v]:
            st = next(x for x in coupled["rows"][v] if x["id"] == r["id"] and x["definition"] == r["definition"])
            assert r["verdict_old"] == st["verdict_q0"] == r["verdict_new"]
            assert r["rel_old"] == pytest.approx(st["rel_q0"], abs=1e-9)
            assert r["rel_new"] == pytest.approx(st["rel_q0"], abs=1e-9)
            assert r["moved"] is False
            n += 1
    assert n == 4 * 17  # P1-P3, D1-D3 in two definitions, F1, E1, W1-W3, R1-R3


def test_closing_rows_refuse_an_old_reference_that_is_not_the_one_the_stored_rows_carry():
    coupled, old = stored()
    wrong = {k: dict(v) for k, v in old.items()}
    wrong["power_MW/flex"]["q0"] *= 1.001
    with pytest.raises(ValueError, match="power_MW/flex"):
        S.closing_rows(coupled, wrong, old)


def test_closing_rows_keep_the_band_and_report_a_verdict_that_moves():
    coupled, old = stored()
    new = {k: dict(v) for k, v in old.items()}
    new["tip_flap_m/flex"]["q0"] = 14.15089  # T84's corrected q0
    out = S.closing_rows(coupled, old, new)
    f1 = next(r for r in out["production"] if r["id"] == "F1")
    assert (f1["verdict_old"], f1["verdict_new"], f1["moved"]) == ("RED", "PASS", True)
    assert f1["rel_new"] == pytest.approx(100 * (f1["ours"] / 14.15089 - 1), abs=1e-9)
    assert f1["gap_new"] == pytest.approx(f1["ours"] - 14.15089, abs=1e-12)
    assert all(not r["moved"] for r in out["production"] if r["id"] != "F1")  # nothing else was moved


def test_band_is_the_s5_five_percent_and_is_inclusive():
    assert S.C5.BAND_PCT == 5.0
    assert S.C5.verdict(5.0) == "PASS"
    assert S.C5.verdict(5.0001) == "RED"


def test_delta_split_is_exactly_additive():
    s = S.delta_split(q0_old=-3.96183, q0_flex_new=-3.91409, q0_both_new=-3.9301)
    assert s["flex"] == pytest.approx(-3.91409 + 3.96183)
    assert s["rigid"] == pytest.approx(-3.9301 + 3.91409)
    assert s["flex"] + s["rigid"] == pytest.approx(s["total"], abs=1e-15)
    assert s["total"] == pytest.approx(-3.9301 + 3.96183)


def test_d_rule_is_the_s5_text_point_two_pp():
    assert S.d_rule(0.2) == "not resolved"
    assert S.d_rule(-0.2) == "not resolved"
    assert S.d_rule(0.2001) == "resolved"
    assert S.d_rule(-1.0) == "resolved"


def test_blade_effect_is_the_relative_difference_of_every_numeric_read():
    base = {"power_MW": 15.0, "twist_deg": {"0.6": -1.0}, "n_samples": 794}
    other = {"power_MW": 15.0015, "twist_deg": {"0.6": -1.0001}, "n_samples": 794}
    e = S.blade_effect(other, base)
    assert e["power_MW"]["rel_pct"] == pytest.approx(0.01)
    assert e["twist_deg/0.6"]["abs"] == pytest.approx(-0.0001)
    assert "n_samples" not in e


def test_adjusted_verdict_applies_the_dt_010_relative_blade_effect_to_the_reference():
    coupled, old = stored()
    f1 = next(r for r in S.closing_rows(coupled, old, old)["box"] if r["id"] == "F1")
    adj = S.adjust_row(f1, q0_new=14.15089, effect_rel_pct=1.0)
    assert adj["q0_adj"] == pytest.approx(14.15089 * 1.01)
    assert adj["rel_adj"] == pytest.approx(100 * (f1["ours"] / (14.15089 * 1.01) - 1))
    assert adj["verdict_adj"] in ("PASS", "RED")


# ---------------------------------------------------------------------------------------------------------------- D11
def test_budget_with_the_old_reference_reproduces_the_stored_resolution_of_every_row():
    budget = json.loads(BUDGET.read_text())
    _, old = stored()
    new = S.budget_new(budget, old, old)
    n = 0
    for lab, rows in new.items():
        for r in rows:
            st = next(x for x in budget["rows"][lab] if x["id"] == r["id"] and x["definition"] == r["definition"])
            assert r["ratio_old"] == pytest.approx(st["resolution_with_ref"]["ratio"], rel=1e-9)
            assert r["ratio_new"] == pytest.approx(st["resolution_with_ref"]["ratio"], rel=1e-9)
            assert r["resolved_old"] == st["resolution_with_ref"]["resolved"] == r["resolved_new"]
            n += 1
    assert n == 4 * 17


def test_budget_new_uses_the_new_gap_and_the_new_reference_uncertainty_and_keeps_u_row():
    budget = json.loads(BUDGET.read_text())
    _, old = stored()
    new_ref = {k: dict(v) for k, v in old.items()}
    new_ref["tip_flap_m/flex"] = {"q0": 14.15089, "unc": 0.00078}
    rows = S.budget_new(budget, old, new_ref)["production"]
    f1 = next(r for r in rows if r["id"] == "F1")
    st = next(x for x in budget["rows"]["production"] if x["id"] == "F1")
    assert f1["u_row"] == st["u_row"]
    gap = st["stored"] - 14.15089
    assert f1["gap_new"] == pytest.approx(gap)
    assert f1["ratio_new"] == pytest.approx(gap / math.hypot(st["u_row"], 0.00078))
    assert f1["resolved_new"] is True


def test_budget_flags_a_d_gap_inside_the_s5_resolution():
    budget = json.loads(BUDGET.read_text())
    _, old = stored()
    new_ref = {k: dict(v) for k, v in old.items()}
    st = next(x for x in budget["rows"]["production"] if x["id"] == "D1" and "nodal" in x["definition"])
    new_ref["delta_power"] = {"q0": st["stored"] - 0.15, "unc": 0.001}
    d1 = next(r for r in S.budget_new(budget, old, new_ref)["production"] if r["id"] == "D1" and "nodal" in r["definition"])
    assert d1["d_rule_new"] == "not resolved"
    assert d1["d_rule_old"] == "resolved"


# ---------------------------------------------------------------------------------------------------------------- the rendering
def test_caption_carries_the_declared_uncertainty_and_the_one_mesh_statement():
    cap = S.caption()
    for s in ("EI_edge", "0.45-0.50", "1.26e-5", "22 of 26", "+1.65 %", "+1.21 %", "N20", "SONATA mesh 400", "bands of the Specs"):
        assert s in cap, s


def test_f1_note_keeps_the_cancellation_visible(tmp_path):
    p = tmp_path / "result_numbers.json"
    p.write_text(json.dumps({"flap": {"lin_m": -0.3345776, "nl_m": 0.2802776, "clo_new_m": 0.0228533, "gap_new_m": -0.0314467}}))
    note = S.f1_note(p)
    assert "-0.335" in note and "+0.280" in note and "cancel" in note


def test_e1_note_gives_the_three_terms_of_the_edge_row(tmp_path):
    p = tmp_path / "result_numbers.json"
    p.write_text(json.dumps({"edge": {"lin_m": -0.0162156, "nl_m": 0.0432331, "clo_new_m": 0.023564, "gap_new_m": 0.0505815}}))
    note = S.e1_note(p)
    assert "-0.016" in note and "+0.043" in note and "+0.024" in note and "+0.0506" in note


def test_write_new_refuses_to_overwrite(tmp_path):
    p = tmp_path / "x.json"
    S.write_new(p, "a")
    with pytest.raises(FileExistsError):
        S.write_new(p, "b")
    assert p.read_text() == "a"
