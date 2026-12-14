"""Pure functions of the L5 T38 coupled flexible OLAF at 8 D (tools/l5tw_t38_fluid_term.py, README section 14): the case table and the pre-set reading rules.

Nothing here reads SCRATCH, a run directory or a product of logs/l5_twoway/t38: the numbers are the ones of the T38 README sections 12 / 14 (L116) or synthetic.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t38_fluid_term as T  # noqa: E402


def line_of(text: str, key: str) -> str:
    return next(ln for ln in text.splitlines() if key in ln)


# ---------------------------------------------------------------------------------------------------------------
# case table and decks
# ---------------------------------------------------------------------------------------------------------------
def test_coupled_8_d_cases_are_flex_lc_with_the_8_d_wake_and_318_s():
    table = T.case_table()
    for name, wake in (("flex_w8", "w8"), ("flex_w8z", "w8z")):
        assert table[name] == {"structure": "flex", "wake": wake, "gravity": False, "family": "lc"}  # the settings of flex_w1 / flex_w2 (loose coupling, DT 0.01)
        assert T.tmax_of(wake, "lc") == 318.0
        assert T.olaf_of(wake, "lc")["nNWPanels"] == 2196
        assert T.olaf_of(wake, "lc")["nNWPanelsFree"] == T.olaf_of("w2", "lc")["nNWPanelsFree"] == 274  # one diameter of free wake, as flex_w1 / flex_w2
        assert T.olaf_of(wake, "lc")["DTfvw"] == T.DT_FVW_LC == 0.13


def test_coupled_8_d_decks_differ_from_flex_w2_only_in_wake_length_title_and_regularisation():
    base = T.olaf_deck("w2", "lc").splitlines()
    guide, zhou = T.olaf_deck("w8", "lc").splitlines(), T.olaf_deck("w8z", "lc").splitlines()
    assert len(guide) == len(zhou) == len(base)
    changed = [i for i, (x, y) in enumerate(zip(base, guide, strict=True)) if x != y]
    assert [("title" if i == 1 else base[i].split()[1]) for i in changed] == ["title", "nNWPanels"]  # wake length only (free wake 274 panels in both)
    reg = [i for i, (a, b) in enumerate(zip(guide, zhou, strict=True)) if a != b]
    assert all("RegFactor" in guide[i] for i in reg) and len(reg) == 2
    assert line_of(T.olaf_deck("w8z", "lc"), "WingRegFactor").split()[0] == "0.7" and line_of(T.olaf_deck("w8z", "lc"), "WakeRegFactor").split()[0] == "0.4"


def test_existing_coupled_cases_are_unchanged():
    table = T.case_table()
    for name, wake in (("flex_w1", "w1"), ("flex_w2", "w2"), ("rigid_w1", "w1"), ("rigid_w2", "w2")):
        assert table[name]["wake"] == wake and table[name]["family"] == "lc" and table[name]["gravity"] is False
    assert T.tmax_of("w1", "lc") == 68.0 and T.tmax_of("w2", "lc") == 104.0
    assert "rigid_w8" not in table and "rigid_w8z" not in table  # no coupled rigid blade at 8 D is queued (README 14.3)


# ---------------------------------------------------------------------------------------------------------------
# reading (i): the twin-vs-coupled offset
# ---------------------------------------------------------------------------------------------------------------
THRUST_REFS, POWER_REFS = [-0.959, -1.028], [-0.809, -0.835]


def test_offset_inside_the_1d_2d_span_is_constant_and_the_span_ends_are_inclusive():
    assert T.offset_reading(-1.0, THRUST_REFS, 1.39) == "CONSTANT"
    assert T.offset_reading(-1.028, THRUST_REFS, 1.39) == "CONSTANT"
    assert T.offset_reading(-0.959, THRUST_REFS, 1.39) == "CONSTANT"
    assert T.offset_reading(-0.82, POWER_REFS, 1.22) == "CONSTANT"


def test_offset_outside_the_span_with_the_same_sign_inside_the_allowance_is_not_constant():
    assert T.offset_reading(-1.2, THRUST_REFS, 1.39) == "NOT CONSTANT, INSIDE THE L116 ALLOWANCE"
    assert T.offset_reading(-0.5, THRUST_REFS, 1.39) == "NOT CONSTANT, INSIDE THE L116 ALLOWANCE"
    assert T.offset_reading(-1.39, THRUST_REFS, 1.39) == "NOT CONSTANT, INSIDE THE L116 ALLOWANCE"  # the allowance is inclusive
    assert T.offset_reading(-0.95, POWER_REFS, 1.22) == "NOT CONSTANT, INSIDE THE L116 ALLOWANCE"


def test_offset_of_the_opposite_sign_or_beyond_the_allowance_exceeds_it():
    assert T.offset_reading(-1.391, THRUST_REFS, 1.39) == "ALLOWANCE EXCEEDED"
    assert T.offset_reading(-1.23, POWER_REFS, 1.22) == "ALLOWANCE EXCEEDED"
    assert T.offset_reading(+0.1, THRUST_REFS, 1.39) == "ALLOWANCE EXCEEDED"
    assert T.offset_reading(0.0, THRUST_REFS, 1.39) == "ALLOWANCE EXCEEDED"  # a zero offset has no sign of the 1 D / 2 D values: not inside the span either


def test_offset_without_both_references_is_not_read():
    assert T.offset_reading(None, THRUST_REFS, 1.39) == "NOT READ"
    assert T.offset_reading(-1.0, [], 1.39) == "NOT READ"


# ---------------------------------------------------------------------------------------------------------------
# reading (ii): S17 rows restated with the coupled fluid term
# ---------------------------------------------------------------------------------------------------------------
def test_coupled_gaps_are_the_l116_gaps():
    g = T.coupled_gaps()
    assert g["delta_thrust"] == pytest.approx(2.338, abs=5e-4)
    assert g["delta_power"] == pytest.approx(3.388, abs=5e-4)
    assert g["flex_power"] == pytest.approx(5.537, abs=5e-4)
    assert g["tip_flap"] == pytest.approx(0.0652, abs=5e-5)
    assert g["tip_edge"] == pytest.approx(0.1938, abs=5e-5)
    assert g["tip_twist"] == pytest.approx(0.1663, abs=5e-5)


def test_coupled_terms_are_positive_when_olaf_moves_ours_toward_zhou():
    # delta rows: BEM delta minus OLAF delta (pp); a vortex wake that makes the delta more negative explains a gap of "ours less negative than Zhou"
    assert T.coupled_term("delta", bem=-13.477, olaf=-13.9) == pytest.approx(0.423)
    assert T.coupled_term("delta", bem=-13.477, olaf=-13.0) == pytest.approx(-0.477)
    # flexible power in % of Zhou's value: lower power with OLAF explains (ours is above Zhou)
    assert T.coupled_term("flex_power", bem=15.258, olaf=14.258) == pytest.approx(100 * 1.0 / 14.76)
    # tip reads: flap lowered, edge and twist raised, as the proxy rows of README 12.4
    assert T.coupled_term("tip_flap", bem=14.5, olaf=14.4) == pytest.approx(0.1)
    assert T.coupled_term("tip_edge", bem=-1.51, olaf=-1.46) == pytest.approx(0.05)
    assert T.coupled_term("tip_twist", bem=-3.70, olaf=-3.75) == pytest.approx(-0.05)
    with pytest.raises(KeyError):
        T.coupled_term("rigid_thrust", bem=1.0, olaf=1.0)


def test_row_is_does_only_when_both_sets_reach_the_gap_and_overshoot_counts():
    assert T.coupled_verdict(2.338, {"w8": 2.338, "w8z": 5.0})["verdict"] == "DOES"  # inclusive boundary, overshoot reaches
    v = T.coupled_verdict(2.0, {"w8": 2.5, "w8z": 4.0})
    assert v["verdict"] == "DOES" and v["share"] == {"w8": 1.25, "w8z": 2.0}


def test_row_is_does_not_when_the_larger_term_is_below_the_gap_or_every_term_has_the_wrong_direction():
    assert T.coupled_verdict(3.388, {"w8": 1.105, "w8z": -1.358})["verdict"] == "DOES NOT"  # the L116 fluid terms of the delta power row
    assert T.coupled_verdict(2.338, {"w8": -0.149, "w8z": -0.614})["verdict"] == "DOES NOT"  # every term wrong direction
    assert T.coupled_verdict(1.0, {"w8": 0.999, "w8z": 0.5})["verdict"] == "DOES NOT"


def test_row_is_not_decided_when_one_set_reaches_and_the_other_does_not():
    v = T.coupled_verdict(1.0, {"w8": 1.5, "w8z": -0.3})
    assert v["verdict"] == "NOT DECIDED" and "one set" in v["reason"]


def test_a_missing_set_gives_incomplete_and_no_verdict():
    v = T.coupled_verdict(1.0, {"w8": 1.5, "w8z": None})
    assert v["verdict"] == "INCOMPLETE" and v["missing"] == ["w8z"]


# ---------------------------------------------------------------------------------------------------------------
# the stage on synthetic products
# ---------------------------------------------------------------------------------------------------------------
def _products(tmp_path, truncate=()):
    import json

    def run(thrust, power, flap=14.0, edge=-1.5, twist=-3.7, tmax=100.0, name=""):
        return {"t_end": 50.0 if name in truncate else tmax, "last": {"thrust_MN": thrust, "power_MW": power, "tip_flap_m": flap, "tip_edge_m": edge, "tip_twist_deg": twist}}

    means, man = {}, {}
    for w in ("w1", "w2", "w8", "w8z"):
        means[f"rigid_ed_{w}"] = run(1.0, 10.0)
        means[f"twin_{w}"] = run(0.86, 9.0)  # twin delta -14 % / -10 %
    means["flex_w1"], means["flex_w2"] = run(0.8695, 9.092), run(0.8700, 9.085)  # coupled delta -13.05 / -9.08, -13.0 / -9.15 -> offsets -0.95 / -0.92, -1.0 / -0.85
    means["flex_w8"] = run(0.8690, 9.08, flap=14.3, edge=-1.45, twist=-3.65)  # offset -0.9 / -0.8 : inside the span for power? -0.8 is outside [-0.92, -0.85]
    means["flex_w8z"] = run(0.8, 9.0, flap=13.0, name="flex_w8z")
    means["flex_bem_lc"], means["rigid_bem_lc"] = run(0.865, 9.3, flap=14.5, edge=-1.51, twist=-3.7), run(1.0, 10.0)
    for n in means:
        man[n] = {"tmax": 100.0}
    (tmp_path / "means.json").write_text(json.dumps(means))
    (tmp_path / "manifest.json").write_text(json.dumps(man))
    return means


def test_stage_reads_offsets_and_restates_the_rows(tmp_path, monkeypatch):
    import json

    _products(tmp_path)
    monkeypatch.setattr(T, "OUT", tmp_path)
    assert T.main(["coupled"]) == 0
    rec = json.loads((tmp_path / "coupled.json").read_text())
    assert rec["offset"]["w1"]["o"] == pytest.approx([-0.95, -0.92], abs=0.02)
    o8 = rec["offset"]["w8"]["o"]
    assert o8[0] == pytest.approx(-14.0 - (100 * (0.8690 - 1)), abs=1e-6)
    assert rec["offset"]["w8"]["reading"][0] in ("CONSTANT", "NOT CONSTANT, INSIDE THE L116 ALLOWANCE")
    dt = rec["rows"]["delta_thrust"]
    assert dt["terms"]["w8"] == pytest.approx(100 * (0.865 / 1.0 - 1) - 100 * (0.8690 - 1), abs=1e-6)  # BEM delta minus OLAF delta
    assert dt["verdict"] == "NOT DECIDED" and dt["l116"] == "DOES NOT"  # w8 term -0.4 pp (below the gap), w8z +6.5 pp (above): one set reaches
    assert rec["rows"]["tip_flap"]["terms"]["w8"] == pytest.approx(0.2) and rec["rows"]["tip_flap"]["terms"]["w8z"] == pytest.approx(1.5)
    assert rec["rows"]["tip_flap"]["verdict"] == "DOES"  # both terms above the 0.0652 m gap
    assert (tmp_path / "coupled.md").exists()


def test_stage_never_reads_a_truncated_run(tmp_path, monkeypatch):
    import json

    _products(tmp_path, truncate=("flex_w8z",))
    monkeypatch.setattr(T, "OUT", tmp_path)
    T.main(["coupled"])
    rec = json.loads((tmp_path / "coupled.json").read_text())
    assert rec["offset"]["w8z"]["o"] is None and rec["offset"]["w8z"]["reading"] == ["NOT READ", "NOT READ"]
    assert all(r["verdict"] == "INCOMPLETE" and r["terms"]["w8z"] is None for r in rec["rows"].values())
