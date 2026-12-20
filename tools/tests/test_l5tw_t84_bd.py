"""L5 T84 step 3(a): the same-load terms of the corrected blade (tools/l5tw_t84_bd.py), pure reading part.

The reading function is pinned against the STORED T68 products (`bd_t64.json`, `bd_read.json`): fed the old blade's profiles it must give T68's own terms (PRESERVE),
and the pre-set classification of README 4 is exercised on constructed values at its edges.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t84_bd as T  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
T68 = REPO / "logs/l5_twoway/t68"


@pytest.fixture(scope="module")
def stored():
    return json.loads((T68 / "bd_t64.json").read_text()), json.loads((T68 / "bd_read.json").read_text())["rows"]


def test_tip_and_station_values_are_read_from_the_total_profiles(stored):
    doc, _ = stored
    v = T.bd_values(doc)
    assert v["flap"]["BDnl"] == pytest.approx(14.9217749) and v["flap"]["BDlin"] == pytest.approx(15.25320884)
    assert v["edge"]["BDnl"] == pytest.approx(-1.52888155)
    assert v["twist_0.95"]["BDnl"] == pytest.approx(-3.8169986, abs=1e-6) and v["twist_0.6"]["BDlin"] == pytest.approx(-0.6610959, abs=1e-6)


def test_terms_with_the_old_blade_reproduce_t68_percentages_to_the_stored_digits(stored):
    doc, rows = stored
    out = T.terms(T.bd_values(doc), rows)
    for key, row in (("flap", "tip flap"), ("edge", "tip edge")):
        st = rows[row]["relative_to_OF_pct"]
        assert out[key]["lin_pct_q0"] == pytest.approx(st["linear stiffness (shell - BDlin)"], abs=1e-9)
        assert out[key]["nl_pct_q0"] == pytest.approx(st["nonlinearity (BDlin - BDnl)"], abs=1e-9)
        assert out[key]["clo_pct_q0"] == pytest.approx(st["loads + closure (BDnl - OF)"], abs=1e-9)


def test_second_ruler_is_the_term_over_the_own_bdlin_value(stored):
    doc, rows = stored
    o = T.terms(T.bd_values(doc), rows)["flap"]
    assert o["lin_pct_bdlin"] == pytest.approx(100 * (o["shell"] - o["BDlin"]) / o["BDlin"])


@pytest.mark.parametrize(
    "pct,label",
    [(-7.56, "beyond 4 %: the cap area is not the cause"), (-4.0, "between 2 % and 4 %: partly the cause, not alone"), (-4.01, "beyond 4 %: the cap area is not the cause"),
     (-2.0, "within 2 %: as pre-set"), (-2.01, "between 2 % and 4 %: partly the cause, not alone"), (1.5, "within 2 %: as pre-set"), (3.9, "between 2 % and 4 %: partly the cause, not alone")],
)
def test_flap_linear_term_classification_edges(pct, label):
    assert T.classify_flap_linear(pct) == label


def test_classification_text_of_the_two_outer_bands_is_the_pre_set_sentence():
    assert T.classify_flap_linear(-1.0) == "within 2 %: as pre-set"
    assert T.classify_flap_linear(-5.0) == "beyond 4 %: the cap area is not the cause"
    assert T.classify_flap_linear(-3.0) == "between 2 % and 4 %: partly the cause, not alone"


def test_preset_lines_on_the_unchanged_blade_say_nothing_moved(stored):
    doc, rows = stored
    r = T.preset_reading(T.terms(T.bd_values(doc), rows), rows)
    assert r["F1_linear_class"] == "beyond 4 %: the cap area is not the cause"
    assert r["dF1_lin_pp"] == pytest.approx(0.0, abs=1e-9) and r["dE1_lin_pp"] == pytest.approx(0.0, abs=1e-9)
    assert r["E1_moves_less_than_F1"] is False  # 0 < 0 is false: an unchanged blade does not satisfy "moves less"
    assert r["nl_F1_within_0p3pp"] is True and r["nl_E1_within_0p3pp"] is True


def test_gate_b1_compares_profiles_of_the_same_blade_to_the_stored_ones(stored):
    doc, _ = stored
    g = T.gate_b1(doc, doc)
    assert g["max_rel"] == 0.0 and g["ok"] is True
    bad = json.loads(json.dumps(doc))
    bad["cases"]["t64_all_nl"]["profile"]["flap"][-1] *= 1.001
    assert T.gate_b1(bad, doc)["ok"] is False
