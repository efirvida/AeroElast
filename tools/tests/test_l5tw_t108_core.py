"""Tests of tools/l5tw_t108_core.py (L5 T108, logs/l5_twoway/t108/README.md): the switch registry, the deck edit and its V1 check, the credit and the classes of README section 5, the gates of section 4, the CCBlade override patch."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t108_core as K  # noqa: E402

AD = """------- AERODYN v15.03.* INPUT FILE ------
1                      Wake_Mod    - Wake/induction model
1                      Skew_Mod    - Skew model
True                   TipLoss     - Use the Prandtl tip-loss model? (flag)
True                   HubLoss     - Use the Prandtl hub-loss model? (flag)
True                   TanInd      - Include tangential induction? (flag)
True                   AIDrag      - Include the drag term in the axial-induction calculation? (flag)
True                   TIDrag      - Include the drag term in the tangential-induction calculation? (flag)
3                      UA_Mod      - Unsteady Aero Model Switch (switch)
"""


def test_registry_lists_the_seven_cases_of_the_preset():
    assert list(K.SWITCHES) == ["S0", "S1", "S2", "S3", "S4", "S5", "S6"]
    assert K.SWITCHES["S0"]["edits"] == []
    assert K.SWITCHES["S1"]["edits"] == [("UA_Mod", "0")]
    assert K.SWITCHES["S2"]["edits"] == [("Skew_Mod", "0")]
    assert K.SWITCHES["S3"]["edits"] == [("TipLoss", "False")]
    assert K.SWITCHES["S4"]["edits"] == [("HubLoss", "False")]
    assert K.SWITCHES["S5"]["edits"] == [("TanInd", "False")]
    assert K.SWITCHES["S6"]["edits"] == [("AIDrag", "False"), ("TIDrag", "False")]


def test_ccblade_counterparts_follow_the_preset_table():
    assert K.ccblade_overrides("S0") == {}
    assert K.ccblade_overrides("S1") == {}  # CCBlade is quasi-steady: no counterpart
    assert K.ccblade_overrides("S2") == {}  # no skewed-wake correction in CCBlade
    assert K.ccblade_overrides("S3") == {"tiploss": False}
    assert K.ccblade_overrides("S4") == {"hubloss": False}
    assert K.ccblade_overrides("S5") == {"wakerotation": False}
    assert K.ccblade_overrides("S6") == {"usecd": False}
    assert K.has_counterpart("S3") and not K.has_counterpart("S1") and not K.has_counterpart("S0")


def test_edit_changes_exactly_the_lines_of_the_switch_and_keeps_columns():
    new = K.edit_aerodyn(AD, K.SWITCHES["S6"]["edits"])
    changed = K.changed_lines(AD, new)
    assert [i for i, _, _ in changed] == [6, 7]
    assert new.splitlines()[6].startswith("False") and "AIDrag" in new.splitlines()[6]
    assert new.splitlines()[6].index("AIDrag") == AD.splitlines()[6].index("AIDrag")
    assert K.edit_aerodyn(AD, []) == AD


def test_edit_refuses_a_missing_key_and_a_no_op_edit():
    with pytest.raises(ValueError):
        K.edit_aerodyn(AD, [("NoSuchKey", "0")])
    with pytest.raises(ValueError):
        K.edit_aerodyn(AD, [("TipLoss", "True")])  # already True: not a switch


def test_v1_check_accepts_the_intended_lines_only():
    new = K.edit_aerodyn(AD, K.SWITCHES["S3"]["edits"])
    assert K.v1_aerodyn(AD, new, K.SWITCHES["S3"]["edits"])["pass"] is True
    wrong = new.replace("True                   HubLoss", "False                  HubLoss")
    r = K.v1_aerodyn(AD, wrong, K.SWITCHES["S3"]["edits"])
    assert r["pass"] is False and r["keys_changed"] == ["TipLoss", "HubLoss"]
    assert K.v1_aerodyn(AD, AD, [])["pass"] is True


def test_build_case_writes_both_twins_and_leaves_other_files_byte_identical(tmp_path):
    src = tmp_path / "src"
    for st in ("flex", "rigid"):
        (src / st).mkdir(parents=True)
        (src / st / "AeroDyn15.dat").write_text(AD)
        (src / st / "run.fst").write_text(f"deck {st}\n")
        (src / st / "run.out").write_text("BIG OUTPUT\n")
    dst = tmp_path / "dst"
    rep = K.build_case("S4", src, dst)
    for st in ("flex", "rigid"):
        assert (dst / "S4" / st / "run.fst").read_bytes() == (src / st / "run.fst").read_bytes()
        assert not (dst / "S4" / st / "run.out").exists()  # the stored output is never copied
        assert "False" in (dst / "S4" / st / "AeroDyn15.dat").read_text().splitlines()[4]
        assert rep[st]["aerodyn"]["pass"] is True and rep[st]["other_files_identical"] is True
    # the source decks are untouched
    assert (src / "flex" / "AeroDyn15.dat").read_text() == AD


def test_credit_is_da_minus_do():
    assert K.credit(-0.25, -0.19) == pytest.approx(-0.06)
    assert K.credit(0.003, 0.0) == pytest.approx(0.003)


R = 0.1038


@pytest.mark.parametrize(
    "c,cls",
    [(0.0519, "CARRIES"), (0.0518, "CONTRIBUTES"), (0.02, "CONTRIBUTES"), (0.0199, "NOT A CONTRIBUTOR"), (0.0, "NOT A CONTRIBUTOR"), (-0.0199, "NOT A CONTRIBUTOR"), (-0.02, "OPPOSES"), (-0.3, "OPPOSES"), (0.2, "CARRIES")],
)
def test_switch_classes_and_their_boundaries(c, cls):
    assert K.classify_switch(c, R) == cls


def test_row_classes_use_only_carrying_and_contributing_credits():
    cr = {"S1": 0.003, "S2": -0.0145, "S3": 0.06, "S4": 0.0, "S5": 0.0, "S6": 0.0}
    r = K.classify_row(cr, R)
    assert r["S"] == pytest.approx(0.06) and r["class"] == "PARTLY LOCATED"
    assert r["classes"]["S3"] == "CARRIES" and r["classes"]["S2"] == "NOT A CONTRIBUTOR"
    assert r["remainder"] == pytest.approx(R - 0.06)


@pytest.mark.parametrize("s,cls", [(0.0727, "LOCATED"), (0.0726, "PARTLY LOCATED"), (0.0312, "PARTLY LOCATED"), (0.0311, "NOT LOCATED"), (0.0, "NOT LOCATED")])
def test_row_class_boundaries(s, cls):
    assert K.classify_row({"S3": s}, R)["class"] == cls


def test_row_is_not_located_when_an_opposing_term_is_left_out_of_a_located_sum():
    r = K.classify_row({"S3": 0.09, "S2": -0.03}, R)
    assert r["S"] == pytest.approx(0.09)
    assert r["class"] == "PARTLY LOCATED"  # S >= 0.7 R but an OPPOSES term > 0.02 is left out: the LOCATED clause fails


def test_gate_ctrl_limits_of_the_preset():
    stored = {"D1": -3.5811, "D3": -10.6135}
    vals = {"flex": {"torque": 100.0, "thrust": 50.0}, "rigid": {"torque": 100.0, "thrust": 50.0}}
    ok = K.gate_ctrl({"D1": -3.5811 + 0.0049, "D3": -10.6135 - 0.0049}, stored, vals, vals)
    assert ok["pass"] is True
    bad = K.gate_ctrl({"D1": -3.5811 + 0.0051, "D3": -10.6135}, stored, vals, vals)
    assert bad["pass"] is False
    moved = {"flex": {"torque": 100.0 * (1 + 1.1e-4), "thrust": 50.0}, "rigid": dict(vals["rigid"])}
    assert K.gate_ctrl({"D1": -3.5811, "D3": -10.6135}, stored, moved, vals)["pass"] is False


def test_gate_eff_requires_a_change_above_1e5_of_the_rigid_channel():
    base = {"torque": 20.0, "thrust": 2.5, "power": 15.0}
    same = dict(base)
    moved = {"torque": 20.0 * (1 + 2e-5), "thrust": 2.5, "power": 15.0}
    assert K.gate_eff(same, base)["pass"] is False
    assert K.gate_eff(moved, base)["pass"] is True


def test_gate_sign_for_loss_factors():
    base = {"torque": 20.0, "thrust": 2.5, "power": 15.0}
    up = {"torque": 20.5, "thrust": 2.6, "power": 15.4}
    assert K.gate_sign("S3", up, base)["pass"] is True
    assert K.gate_sign("S3", {"torque": 19.0, "thrust": 2.6, "power": 15.4}, base)["pass"] is False
    assert K.gate_sign("S1", {"torque": 19.0, "thrust": 2.6, "power": 15.4}, base)["pass"] is None  # no sign is pre-set for the other switches


def test_ccblade_patch_forces_the_options_and_restores_the_class():
    class Fake:
        def __init__(self, r, tiploss=True, hubloss=True, wakerotation=True, usecd=True):
            self.kw = (r, tiploss, hubloss, wakerotation, usecd)

    orig = Fake.__init__
    with K.patched_ccblade(Fake, {"tiploss": False}):
        assert Fake(1).kw == (1, False, True, True, True)
        assert Fake(1, tiploss=True).kw == (1, False, True, True, True)  # forced even when the caller passes True
    assert Fake.__init__ is orig and Fake(1).kw == (1, True, True, True, True)
    with K.patched_ccblade(Fake, {}):
        assert Fake(2).kw == (2, True, True, True, True)
    assert Fake.__init__ is orig


def test_ccblade_patch_is_restored_after_an_error():
    class Fake:
        def __init__(self, r, usecd=True):
            self.kw = (r, usecd)

    orig = Fake.__init__
    with pytest.raises(RuntimeError):
        with K.patched_ccblade(Fake, {"usecd": False}):
            raise RuntimeError("boom")
    assert Fake.__init__ is orig


def test_ccblade_patch_refuses_an_option_the_class_does_not_know():
    class Fake:
        def __init__(self, r):
            self.r = r

    with pytest.raises(ValueError):
        with K.patched_ccblade(Fake, {"tiploss": False}):
            pass


def test_table_rows_join_da_do_credit_class_and_the_predicted_bands():
    da = {"S1": 0.002, "S2": -0.015, "S3": -0.30, "S4": 0.004, "S5": 0.01, "S6": 0.0}
    do = {"S3": -0.22, "S4": 0.004, "S5": 0.012, "S6": 0.001}
    rows = K.table_rows(da, do, R)
    assert [r["id"] for r in rows] == ["S1", "S2", "S3", "S4", "S5", "S6"]
    s3 = rows[2]
    assert s3["Da"] == -0.30 and s3["Do"] == -0.22 and s3["c"] == pytest.approx(-0.08) and s3["class"] == "OPPOSES"
    assert s3["hit"]["Da"] is True and s3["hit"]["Do"] is True and s3["hit"]["c"] is False  # predicted c +0.02 .. +0.10
    s1 = rows[0]
    assert s1["Do"] == 0.0 and s1["c"] == pytest.approx(0.002) and s1["hit"]["c"] is True and s1["class"] == "NOT A CONTRIBUTOR"


def test_table_rows_refuse_a_missing_ours_value_for_a_switch_with_a_counterpart():
    with pytest.raises(KeyError):
        K.table_rows({"S1": 0.0, "S2": 0.0, "S3": 0.1, "S4": 0.0, "S5": 0.0, "S6": 0.0}, {"S4": 0.0, "S5": 0.0, "S6": 0.0}, R)


def test_read_status_applies_the_preset_gate_clauses():
    ok = {"G-reb": True, "G-steady": True, "G-eff": {"pass": True}, "G-sign": {"pass": True}}
    assert K.read_status(ok) == "READ"
    assert K.read_status(ok | {"G-sign": {"pass": None}}) == "READ"
    assert K.read_status(ok | {"G-sign": {"pass": False}}) == "NOT READ (G-sign failed as pre-set)"
    assert K.read_status(ok | {"G-reb": False}) == "NOT READ (G-reb failed)"
    assert K.read_status(ok | {"G-eff": {"pass": False}}) == "NO EFFECT (G-eff): credit 0, NOT A CONTRIBUTOR"
    assert K.read_status(ok | {"G-eff-ours": {"pass": False}}) == "NO EFFECT (G-eff): credit 0, NOT A CONTRIBUTOR"
    assert K.read_status(ok | {"G-steady": False}) == "READ (G-steady violated: read with that caveat)"
