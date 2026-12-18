"""L5 T68 (odd/tasks/l5-two-way.md S5 S11; README logs/l5_twoway/t68/README.md section 8): the reading of the three coupled runs.

Pure helpers of ``tools/l5tw_t68_coupled.py``: the colour change of a run against production, the interaction of two keys, the R1 classes of the follower shift against the replay,
the CCBlade-column gate of the nodal tables, the A5 / R2 checks."""

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t68_coupled as K  # noqa: E402
import l5tw_t68_inventory as INV  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
T68 = REPO / "logs/l5_twoway/t68"
DEF = "T64 table definition"
NOD = "nodal at X+U (reported)"


def _row(rid, ours, q0, stored=None, definition=DEF):
    stored = q0 if stored is None else stored
    d = {"id": rid, "name": rid, "unit": "u", "definition": definition, "ours": ours, "stored": stored, "q0": q0, "loose": q0}
    for k, ref in (("stored", stored), ("q0", q0), ("loose", q0)):
        rel = C5.pct(ours, ref)
        d[f"rel_{k}"], d[f"verdict_{k}"], d[f"gap_{k}"] = rel, C5.verdict(rel), ours - ref
    return d


def test_colour_change_lists_only_rows_whose_verdict_differs_in_a_set():
    prod = [_row("F1", 94.0, 100.0), _row("P1", 100.0, 100.0)]
    run = [_row("F1", 98.0, 100.0), _row("P1", 100.5, 100.0)]
    ch = K.colour_changes(prod, run)
    assert ch == [{"id": "F1", "definition": DEF, "set": s, "from": "RED", "to": "PASS"} for s in ("stored", "q0", "loose")]


def test_colour_change_matches_rows_by_id_and_definition_not_by_position():
    prod = [_row("D1", -4.1, -4.0, definition=NOD), _row("D1", -3.8, -4.0, definition="CCBlade integral (diagnostic)")]
    run = [_row("D1", -3.8, -4.0, definition="CCBlade integral (diagnostic)"), _row("D1", -3.0, -4.0, definition=NOD)]
    ch = K.colour_changes(prod, run)
    assert {(c["id"], c["definition"]) for c in ch} == {("D1", NOD)} and ch[0]["from"] == "PASS" and ch[0]["to"] == "RED"


def test_colour_change_with_a_missing_row_is_an_error():
    with pytest.raises(ValueError, match="P1"):
        K.colour_changes([_row("F1", 1.0, 1.0)], [_row("P1", 1.0, 1.0)])


def test_interaction_is_both_minus_box_minus_follow_plus_production_with_the_limits_of_a5():
    prod = [_row("D1", -4.0, -4.0, definition=NOD), _row("F1", 100.0, 100.0)]
    box = [_row("D1", -3.0, -4.0, definition=NOD), _row("F1", 105.0, 100.0)]
    fol = [_row("D1", -2.0, -4.0, definition=NOD), _row("F1", 100.0, 100.0)]
    both = [_row("D1", -0.5, -4.0, definition=NOD), _row("F1", 105.9, 100.0)]
    out = {(r["id"], r["definition"]): r for r in K.interaction(prod, box, fol, both)}
    d, f = out[("D1", NOD)], out[("F1", DEF)]
    assert d["I"] == pytest.approx(-0.5 + 3.0 + 2.0 - 4.0) and d["unit"] == "pp" and d["limit"] == 0.2 and d["ok"] is False
    assert f["I"] == pytest.approx(0.9) and f["unit"] == "% of production" and f["limit"] == 1.0 and f["ok"] is True and f["value"] == pytest.approx(0.9)


def test_interaction_of_a_delta_inside_the_limit_is_additive():
    prod = [_row("D3", -10.0, -10.0, definition=NOD)]
    out = K.interaction(prod, [_row("D3", -9.0, -10.0, definition=NOD)], [_row("D3", -9.5, -10.0, definition=NOD)], [_row("D3", -8.6, -10.0, definition=NOD)])
    assert out[0]["I"] == pytest.approx(-0.1) and out[0]["ok"] is True


@pytest.mark.parametrize("shift,cls", [(1.8948, "CONFIRMED"), (1.41, "SAME SIGN, SMALLER"), (0.95, "SAME SIGN, SMALLER"), (3.0, "SAME SIGN, LARGER"), (0.5, "NOT CONFIRMED"), (-1.0, "NOT CONFIRMED"), (1.43, "CONFIRMED"), (2.36, "CONFIRMED"), (2.38, "SAME SIGN, LARGER")])
def test_follower_shift_classes_against_the_replay(shift, cls):
    assert K.shift_class(shift, 1.8948) == cls


def test_follower_shift_class_of_a_replay_with_negative_sign_uses_the_ratio():
    assert K.shift_class(-0.4, -0.48) == "CONFIRMED" and K.shift_class(0.4, -0.48) == "NOT CONFIRMED"


def test_replay_shift_is_lambda_one_minus_lambda_zero_of_the_V0_field():
    scan = {"carrier_fo": {"V0": {"lambdas": [0.0, 0.5, 1.0], "D1": [-4.0, -3.0, -2.0], "D3": [-11.0, -10.0, -10.5]}}}
    assert K.replay_shift(scan, "D1") == pytest.approx(2.0) and K.replay_shift(scan, "D3") == pytest.approx(0.5)


def test_replay_shift_requires_lambda_zero_and_one():
    scan = {"carrier_fo": {"V0": {"lambdas": [0.0, 0.5], "D1": [-4.0, -3.0], "D3": [-1.0, -1.0]}}}
    with pytest.raises(ValueError, match="lambda"):
        K.replay_shift(scan, "D1")


def test_ccblade_column_gate_is_the_max_relative_difference_to_the_long_read_rows():
    rebase = [_row("D1", -3.0, -4.0), _row("P1", 10.0, 10.0)]
    nodal = {"rows": {"ccb": {"D1": {"ours": -3.0 * (1 + 1e-12)}}}}
    assert K.ccblade_gate(rebase, nodal) == pytest.approx(1e-12, rel=1e-3)
    nodal_bad = {"rows": {"ccb": {"D1": {"ours": -3.3}}}}
    assert K.ccblade_gate(rebase, nodal_bad) == pytest.approx(0.1)


def test_r2_checks_are_reported_separately():
    prod = [_row("F1", 94.0, 100.0), _row("W3", 117.7, 100.0), _row("D1", -4.3, -3.96, definition=NOD), _row("D2", -4.3, -3.96, definition=NOD), _row("D3", -11.1, -12.17, definition=NOD)]
    box = [_row("F1", 99.0, 100.0), _row("W3", 90.0, 100.0), _row("D1", -3.2, -3.96, definition=NOD), _row("D2", -3.2, -3.96, definition=NOD), _row("D3", -9.0, -12.17, definition=NOD)]
    r = K.r2_box(prod, box)
    assert r["i_F1_pass_all_sets"] is True and r["ii_W3_sign_flip_not_pass"] is True and r["iii_D_farther_none_inside"] is True and r["reproduced"] == "REPRODUCED"
    box2 = [_row("F1", 94.0, 100.0)] + box[1:]
    r2 = K.r2_box(prod, box2)
    assert r2["i_F1_pass_all_sets"] is False and r2["reproduced"] == "PARTIAL"
    box3 = [_row("F1", 94.0, 100.0), _row("W3", 117.0, 100.0)] + box[2:]
    assert K.r2_box(prod, box3)["reproduced"] == "PARTIAL"
    box4 = [_row("F1", 94.0, 100.0), _row("W3", 117.0, 100.0)] + prod[2:]
    assert K.r2_box(prod, box4)["reproduced"] == "NOT REPRODUCED"


def test_the_inventory_build_is_what_loads_a_run():
    """The run loader is the inventory's own ``build`` (no second copy of the D1-D3 rule): same call on the same files gives the same rows."""
    rebase, nodal = {"rows": [_row("P1", 1.0, 1.0)]}, {"rows": {"nodal": {}, "ccb": {}}}
    assert K.rows_of(rebase, nodal) == INV.build(rebase["rows"], nodal)


def _tab(def_gap, radial, lever):
    return {"lever": {"definition_gap_D2_pp": def_gap, "components": {"radial_force_effect_pp": radial}, "effect_on_D1_D2": {"effect_pp": lever}}}


@pytest.mark.parametrize("radial,cls", [(0.41, "THE RADIAL-FORCE TERM"), (0.39, "PARTLY"), (0.26, "PARTLY"), (0.24, "NOT SHOWN TO BE"), (0.0, "NOT SHOWN TO BE"), (-0.3, "NOT SHOWN TO BE")])
def test_radial_force_share_of_the_definition_gap_change_uses_the_pre_set_thresholds(radial, cls):
    """README 8.2 R-Qr: share = d(radial-force effect) / d(definition gap), >= 0.8 the term, 0.5 <= share < 0.8 partly, else not shown to be (production radial -1.0, definition gap -0.5; delta 0.5)."""
    prod = _tab(-0.5, -1.0, 0.4)
    run = _tab(0.0, -1.0 + radial, 0.4)
    out = K.radial_share(prod, run)
    assert out["delta_definition_gap_pp"] == pytest.approx(0.5) and out["delta_radial_pp"] == pytest.approx(radial) and out["delta_lever_pp"] == pytest.approx(0.0)
    assert out["class"] == cls


def test_radial_share_of_a_run_without_a_definition_gap_change_is_undefined():
    out = K.radial_share(_tab(-0.5, -1.0, 0.4), _tab(-0.5, -1.0, 0.4))
    assert out["share"] is None and out["class"] == "NOT SHOWN TO BE"


# ------------------------------------------------------------------------------------------------------------
# E1 / E2: non-finite input raises; a share above 1 is flagged, the pre-set classes keep their names
# ------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("bad", [float("nan"), float("inf"), float("-inf")])
@pytest.mark.parametrize("where", ["gap", "radial", "lever"])
def test_radial_share_raises_on_a_non_finite_input(bad, where):
    prod = _tab(-0.5, -1.0, 0.4)
    run = {"gap": _tab(bad, -0.5, 0.4), "radial": _tab(0.0, bad, 0.4), "lever": _tab(0.0, -0.5, bad)}[where]
    with pytest.raises(ValueError, match="finite"):
        K.radial_share(prod, run)


def test_radial_share_flags_a_share_above_one_and_keeps_the_class_names():
    """Stored coupled.json, box run: delta gap -0.0318, delta radial -0.0881, share 2.77 labelled THE RADIAL-FORCE TERM while README 9.4 calls it not meaningful: the class stays (pre-set), the flag says so."""
    out = K.radial_share(_tab(-0.5, -1.0, 0.4), _tab(-0.5318, -1.0881, 0.4493))
    assert out["share"] == pytest.approx(2.77, abs=0.01) and out["class"] == "THE RADIAL-FORCE TERM" and out["overshoot"] is True
    for radial, flag in ((0.5, False), (0.4, False), (0.55, True), (0.4999, False)):  # delta gap 0.5: share 1.0 is not above 1
        assert K.radial_share(_tab(-0.5, -1.0, 0.4), _tab(0.0, -1.0 + radial, 0.4))["overshoot"] is flag
    assert K.radial_share(_tab(-0.5, -1.0, 0.4), _tab(-0.5, -1.0, 0.4))["overshoot"] is False  # share None


@pytest.mark.parametrize(("shift", "replay"), [(float("nan"), 1.0), (1.0, float("nan")), (float("inf"), 1.0), (1.0, float("-inf"))])
def test_shift_class_raises_on_a_non_finite_input(shift, replay):
    with pytest.raises(ValueError, match="finite"):
        K.shift_class(shift, replay)


# ------------------------------------------------------------------------------------------------------------
# E3: the per-run nodal gates are rendered, and a failed one is a distinct exit code (the products are still written)
# ------------------------------------------------------------------------------------------------------------
def _gates(strip_pass=True, g1=True):
    return {"G1prime_flexible": {"max_torque_rel": 7e-8, "max_thrust_rel": 6e-8, "pass": g1}, "omega_rigid": 0.0,
            "strip_torque_nodal_weights": {"max_rel": 1.5e-6, "limit": 1e-6, "pass": strip_pass, "preset_limit": 1e-9, "preset_pass": False}}


def test_failed_nodal_gates_lists_the_gates_with_pass_false_but_not_the_strip_identity_which_is_only_reported():
    """README T69 3 (G-N), L181 (g): the strip identity guards the lever split, not the D1-D3 values."""
    assert K.failed_nodal_gates({"production": _gates(), "follow": _gates(strip_pass=False)}) == {}
    assert K.failed_nodal_gates({"production": _gates()}) == {}
    assert K.failed_nodal_gates({"x": _gates(strip_pass=False, g1=False)}) == {"x": ["G1prime_flexible"]}
    assert K.failed_nodal_gates({"x": None}) == {"x": ["nodal_gates absent"]}  # a run without recorded gates is not a pass


def test_render_gates_shows_every_run_every_gate_with_pass_fail_and_the_preset_limit():
    md = K.render_gates({"production": _gates(), "follow": _gates(strip_pass=False)})
    assert "strip_torque_nodal_weights" in md and "FAIL" in md and "PASS" in md and "1e-9" in md and "production" in md and "follow" in md
    assert "nodal_gates absent" in K.render_gates({"box": None})
    row = next(l for l in md.splitlines() if l.startswith("| follow | strip_torque_nodal_weights"))
    assert "FAILED against the pre-set 1e-9" in row and "recorded, not pre-set" in row and "lever split" in row and "not a refusal" in row


def test_exit_code_distinguishes_a_failed_gate_from_success():
    assert K.EXIT_GATE_FAILED not in (0, 1, 2)
    assert K.exit_code({}) == 0 and K.exit_code({"follow": ["G1prime_flexible"]}) == K.EXIT_GATE_FAILED
    assert K.exit_code(K.failed_nodal_gates({"follow": _gates(strip_pass=False)})) == 0


def _stored_tree(tmp_path):
    """The stored T68 inputs copied into ``tmp_path/t68`` (+ the production tables the loader reads at ``../t64`` / ``../t65``), so that a test can edit the recorded gates of a copy."""
    import shutil

    dst = tmp_path / "t68"
    dst.mkdir()
    for n in K.RUNS[1:]:
        shutil.copytree(T68 / f"nodal_{n}", dst / f"nodal_{n}")
        shutil.copytree(T68 / f"long_{n}/rebase", dst / f"long_{n}/rebase")
    shutil.copy(T68 / "follow_scan.json", dst / "follow_scan.json")
    (tmp_path / "t64/long").mkdir(parents=True)
    shutil.copytree(REPO / "logs/l5_twoway/t64/long/rebase", tmp_path / "t64/long/rebase")
    (tmp_path / "t65").mkdir()
    shutil.copy(REPO / "logs/l5_twoway/t65/table.json", tmp_path / "t65/table.json")
    return dst


def _edit_gates(path, fn):
    d = json.loads(path.read_text())
    fn(d["gates"])
    path.write_text(json.dumps(d))


needs_stored = pytest.mark.skipif(not (T68 / "nodal_follow" / "table.json").exists(), reason="stored T68 tables not present")


@needs_stored
def test_main_with_only_the_strip_identity_failed_writes_the_products_reports_it_and_exits_0(tmp_path):
    """The stored follower fails the strip identity alone (1.50e-6 against 1e-6, L181 g): reported in coupled.md / .json, not a refusal.  Inputs read from a copy, products to ``tmp_path/out``."""
    src = _stored_tree(tmp_path)
    assert json.loads((src / "nodal_follow/table.json").read_text())["gates"]["strip_torque_nodal_weights"]["pass"] is False
    rc = K.main(["--src", str(src), "--out", str(tmp_path / "out")])
    assert rc == 0
    doc = json.loads((tmp_path / "out/coupled.json").read_text())
    md = (tmp_path / "out/coupled.md").read_text()
    assert doc["failed_gates"] == {} and doc["lever_split_guard"]["follow"]["pass"] is False and doc["lever_split_guard"]["follow"]["preset_pass"] is False
    assert doc["lever_split_guard"]["production"]["pass"] is True
    assert "FAILED against the pre-set 1e-9" in md and "OVERSHOOT" in md  # box share 2.77


@needs_stored
def test_main_with_another_gate_failed_besides_the_strip_identity_exits_3_and_still_writes_the_products(tmp_path):
    src = _stored_tree(tmp_path)
    _edit_gates(src / "nodal_box/table.json", lambda g: g["G1prime_flexible"].__setitem__("pass", False))
    rc = K.main(["--src", str(src), "--out", str(tmp_path / "out")])
    assert rc == K.EXIT_GATE_FAILED
    doc = json.loads((tmp_path / "out/coupled.json").read_text())
    assert doc["failed_gates"] == {"box": ["G1prime_flexible"]} and (tmp_path / "out/coupled.md").exists()


@needs_stored
def test_main_with_a_table_without_gates_exits_3(tmp_path):
    src = _stored_tree(tmp_path)
    d = json.loads((src / "nodal_both/table.json").read_text())
    del d["gates"]
    (src / "nodal_both/table.json").write_text(json.dumps(d))
    assert K.main(["--src", str(src), "--out", str(tmp_path / "out")]) == K.EXIT_GATE_FAILED


@needs_stored
def test_main_with_a_foreign_lever_block_exits_3(tmp_path):
    src = _stored_tree(tmp_path)
    t65 = json.loads((tmp_path / "t65/table.json").read_text())
    d = json.loads((src / "nodal_box/table.json").read_text())
    d["lever"] = t65["lever"]  # the T65 block copied into another run's table (the defect of L181 g)
    (src / "nodal_box/table.json").write_text(json.dumps(d))
    assert K.main(["--src", str(src), "--out", str(tmp_path / "out")]) == K.EXIT_GATE_FAILED
    assert "lever block is not the run's own" in json.loads((tmp_path / "out/coupled.json").read_text())["failed_gates"]["box"]


# ------------------------------------------------------------------------------------------------------------
# E4: a run's nodal table that carries a lever block of another run is detected from the fields the table holds
# ------------------------------------------------------------------------------------------------------------
def _table(q_nodal, qr, torque):
    return {"values": {"flex": {"nodal": {"torque": torque}}}, "lever": {"flex_snapshot_means": {"Q_nodal": q_nodal, "Qr": qr}}}


def test_a_lever_block_of_the_run_itself_is_accepted_and_one_copied_from_production_is_not():
    prod = _table(6377514.9, -59430.5, 3 * 6377514.9 * 1.00025)
    own = _table(6452513.3, -65221.8, 3 * 6452513.3 * 1.00029)
    assert K.foreign_lever_block(own, prod) == []
    copied = _table(6377514.9, -59430.5, 3 * 6452513.3 * 1.00029)  # production's block under the box run's own flexible torque
    reasons = K.foreign_lever_block(copied, prod)
    assert any("identical to production" in r for r in reasons) and any("flexible nodal torque" in r for r in reasons)
    assert K.foreign_lever_block(prod, prod, is_production=True) == []


@pytest.mark.skipif(not (T68 / "nodal_both" / "table_T65_lever_block.json").exists(), reason="stored T68 tables not present")
def test_the_stored_tables_carry_their_own_block_and_the_T65_copies_kept_beside_them_do_not():
    prod = json.load(open(T68 / "../t65/table.json"))
    assert K.foreign_lever_block(prod, prod, is_production=True) == []
    for n in ("box", "follow", "both"):
        assert K.foreign_lever_block(json.load(open(T68 / f"nodal_{n}/table.json")), prod) == [], n
        assert K.foreign_lever_block(json.load(open(T68 / f"nodal_{n}/table_T65_lever_block.json")), prod) != [], n
