"""Tests of the block builders of ``tools/l5tw_t56_table.py`` (L5 T56): reads in, the fixed readings of README Part A / B out."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t56_table as T  # noqa: E402


def reads(prod, box, note):
    return {"station": {"skin_arc": {"value": prod}, "box": {"value": box}, "skin_noTE_arc": {"value": note}}}


R = {
    "n20o": reads(-4.2878, -3.3086, -3.2167),  # TE_rot -0.9792
    "n20oc": reads(-3.40, -3.30, -3.28),  # TE_rot -0.10 -> rel 0.90
    "n20ow": reads(-4.20, -3.30, -3.21),  # -0.90 -> rel 0.08
    "n20oq": reads(-4.30, -3.30, -3.22),  # -1.00 -> rel 0.02
    "n20s": reads(-4.30, -3.31, -3.22),
    "n20sc": reads(-3.40, -3.31, -3.29),
    "n30s": reads(-4.31, -3.33, -3.23),
    "n30sc": reads(-3.41, -3.33, -3.30),
    "n20ok": reads(-4.00, -3.10, -3.00),
    "n20og": reads(-4.20, -3.20, -3.10),
    "ccx_n20_P": reads(-4.05, -3.10, -3.01),
    "ccx_n20_R": reads(-5.00, -3.20, -3.10),
}


def test_a1_block_reports_te_rot_per_variant_and_the_fixed_class():
    out = T.a1_block(R, twin={})
    assert out["variants"]["o"]["te_rot"] == pytest.approx(-0.9792)
    assert out["variants"]["c"]["rel"] == pytest.approx(0.8979, abs=1e-3)
    assert out["variants"]["w"]["rel"] < 0.5 and out["variants"]["q"]["rel"] < 0.5
    assert out["class"]["class"] == "requires_panel_load"
    assert out["class"]["production_path"] == "within_half_of_pressure_law"
    assert out["variants"]["o"]["te_rot2"] == pytest.approx(-1.0711)


def test_a1_block_without_the_pressure_law_leaves_the_path_unjudged():
    r = {k: v for k, v in R.items() if k != "n20oq"}
    assert T.a1_block(r, twin={})["class"]["production_path"] == "not_judged"


def test_a2_block_compares_N30_to_N20_for_both_load_sets():
    out = T.a2_block(R)
    assert out["s"]["te_rot"] == pytest.approx({"n20": -0.99, "n30": -0.98})
    assert out["s"]["class"]["class"] == "converged"  # |-0.98 + 0.99| / 0.99 = 1 %
    assert out["sc"]["class"]["class"] == "mesh_effect"  # -0.09 -> -0.08 : 11 %


def test_a3_block_gates_on_the_parked_production_read_then_classifies_both_cases():
    out = T.a3_block(R)
    assert out["P"]["gate"] is True and out["R"]["gate_note"] is not None
    assert out["P"]["class"]["class"] == "code_independent"  # -0.95 vs -1.00
    assert out["R"]["class"]["class"] == "disagree"  # -1.80 vs -1.00


def test_a3_block_not_read_when_the_gate_fails():
    r = dict(R)
    r["ccx_n20_P"] = reads(-3.0, -3.10, -3.01)
    out = T.a3_block(r)
    assert out["P"]["gate"] is False and out["P"]["class"] is None and out["R"]["class"] is None


def test_a3_block_missing_ccx_is_reported_not_raised():
    r = {k: v for k, v in R.items() if not k.startswith("ccx")}
    assert T.a3_block(r)["status"] == "not_run"


def test_b_block_reads_d_shell_from_the_lam1_and_lam0p01_fields():
    r = {
        "nl_n20_o_lam1": reads(-4.70, -3.76, -3.60),
        "nl_n20_o_lam0.01": reads(-4.25, -3.33, -3.20),
    }
    out = T.b_block(r, "o", d_bd=-0.4467, lam_reached=1.0)
    assert out["d"]["skin_arc"] == pytest.approx(-0.45) and out["d"]["box"] == pytest.approx(-0.43)
    assert out["status"] == "confirmed"


def test_b_block_not_evaluated_without_the_fields_or_below_lam_one():
    assert T.b_block({}, "o", -0.4467, 0.047)["status"] == "not_evaluated"
    r = {"nl_n20_o_lam0.047": reads(-4.0, -3.0, -3.0), "nl_n20_o_lam0.01": reads(-3.9, -2.9, -2.9)}
    assert T.b_block(r, "o", -0.4467, 0.047)["status"] == "not_evaluated"
