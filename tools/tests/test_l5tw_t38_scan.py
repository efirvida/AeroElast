"""Pure functions of the L5 T38 OLAF regularisation scan (tools/l5tw_t38_fluid_term.py): the case table and the pre-set decision rule.

Nothing here reads SCRATCH, a run directory or a product of logs/l5_twoway/t38: the numbers are the ones of the T38 README section 12 (L116) or synthetic.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t38_fluid_term as T  # noqa: E402

NEW_KEYS = ["w6s060040", "w6s070060", "w6s060025", "w6s060150", "w6s025060"]


def line_of(text: str, key: str) -> str:
    return next(ln for ln in text.splitlines() if key in ln)


# ---------------------------------------------------------------------------------------------------------------
# case table
# ---------------------------------------------------------------------------------------------------------------
def test_scan_points_are_the_two_cited_sets_plus_five_probes_at_6_d():
    pts = T.scan_points()
    assert [p["key"] for p in pts] == ["w6", "w6z", *NEW_KEYS]
    assert [(p["wing"], p["wake"]) for p in pts] == [(0.6, 0.6), (0.7, 0.4), (0.6, 0.4), (0.7, 0.6), (0.6, 0.25), (0.6, 1.5), (0.25, 0.6)]
    assert [p["cited"] for p in pts] == [True, True, False, False, False, False, False]
    assert [p["existing"] for p in pts] == [True, True, False, False, False, False, False]
    assert len({p["key"] for p in pts}) == 7
    assert all(0.25 <= p["wing"] <= 3.0 and 0.25 <= p["wake"] <= 3.0 for p in pts)  # the guideline range of RunningOLAF.rst
    pairs = {(p["wing"], p["wake"]) for p in pts}
    assert {(0.6, 0.6), (0.7, 0.4), (0.6, 0.4), (0.7, 0.6)} <= pairs  # complete 2 x 2 of the two cited sets


def test_scan_cases_are_ten_new_ed_cases_with_the_6_d_settings():
    assert T.scan_case_names() == [f"{kind}_{k}" for k in NEW_KEYS for kind in ("rigid_ed", "twin")]
    table = T.case_table()
    for k in NEW_KEYS:
        assert table[f"rigid_ed_{k}"] == {"structure": "ed", "wake": k, "gravity": False, "family": "coarse"}
        assert table[f"twin_{k}"] == {"structure": "ed", "wake": k, "gravity": False, "family": "coarse", "twin_from": "flex_bem_lc"}
        assert T.tmax_of(k, "coarse") == T.tmax_of("w6", "coarse") == 246.0
        assert T.olaf_of(k, "coarse") == T.olaf_of("w6", "coarse")  # same wake, panels, free wake, step as the existing 6 D rows


def test_scan_deck_differs_from_the_guideline_deck_only_in_the_regularisation_factors():
    base = T.olaf_deck("w6", "coarse").splitlines()
    for key, (wing, wake) in {"w6s060040": (0.6, 0.4), "w6s070060": (0.7, 0.6), "w6s060025": (0.6, 0.25), "w6s060150": (0.6, 1.5), "w6s025060": (0.25, 0.6)}.items():
        deck = T.olaf_deck(key, "coarse")
        assert line_of(deck, "WakeRegFactor").split()[0] == str(wake)
        assert line_of(deck, "WingRegFactor").split()[0] == str(wing)
        diff = [i for i, (a, b) in enumerate(zip(base, deck.splitlines(), strict=True)) if a != b]
        assert len(deck.splitlines()) == len(base)
        assert all("RegFactor" in base[i] for i in diff)  # RegDeterMethod 3, WakeRegMethod 3, CoreSpreadEddyVisc 1000, DTfvw, panels: untouched


def test_existing_wake_keys_keep_their_regularisation_and_deck():
    assert [T.reg_of(w) for w in ("w1", "w6", "w8", "w6z", "w8z", "w1z", "wz")] == [(0.6, 0.6)] * 3 + [(0.7, 0.4)] * 4
    assert T.olaf_deck("w6", "coarse") == T.olaf_file(T.olaf_of("w6", "coarse"))
    assert T.olaf_deck("w8z", "coarse") == T.olaf_file(T.olaf_of("w8z", "coarse"), 0.7, 0.4)
    assert T.olaf_deck("wz", "coarse") == T.olaf_file(T.olaf_of("wz", "coarse"), 0.7, 0.4)
    assert [T.olaf_of(w, "coarse")["nNWPanels"] for w in ("w6", "w8", "w8z", "wz")] == [1619, 2158, 2158, 720]  # README section 12.1
    assert "rigid_ed_w6z" in T.case_table() and "twin_w8" in T.case_table() and "twinc_w2" in T.case_table()


# ---------------------------------------------------------------------------------------------------------------
# effects and gaps (sign convention: positive = BEM -> OLAF moves ours toward Zhou)
# ---------------------------------------------------------------------------------------------------------------
def test_effects_and_gaps_reproduce_the_l116_signs():
    assert T.effect_rigid(2.53823 * 1.01748, 2.53823) == pytest.approx(-1.748)  # guideline 6 D rigid thrust: OLAF above BEM, wrong direction
    assert T.effect_rigid(16.4164 * 0.97438, 16.4164) == pytest.approx(2.562)  # Zhou's set 6 D rigid power: OLAF below BEM, explaining direction
    assert T.effect_flap(13.6123, 13.4881) == pytest.approx(-0.1242)  # guideline 6 D tip flap: OLAF raises the flap, wrong direction
    assert T.effect_flap(13.1519, 13.4881) == pytest.approx(0.3362)
    gaps = T.scan_gaps()
    assert gaps["rigid_thrust"] == pytest.approx(0.573, abs=5e-4)
    assert gaps["rigid_power"] == pytest.approx(1.773, abs=5e-4)
    assert gaps["tip_flap"] == pytest.approx(0.0652, abs=5e-5)


def test_wake_allowance_is_the_largest_measured_6_to_8_d_step():
    assert T.wake_allowance([-0.130, -0.104]) == pytest.approx(0.130)
    assert T.wake_allowance([0.0105, -0.0078]) == pytest.approx(0.0105)


# ---------------------------------------------------------------------------------------------------------------
# the decision rule (pre-set; gap g > 0 in the explaining direction, allowance w, no other tolerance)
# ---------------------------------------------------------------------------------------------------------------
def effects(**kw):
    base = {"w6": -1.75, "w6z": 2.56, "w6s060040": 0.5, "w6s070060": -1.4, "w6s060025": 3.5, "w6s060150": -3.0, "w6s025060": -1.0}
    return base | kw


G, W = 1.773, 0.355


def test_spread_larger_than_the_gap_without_plateau_is_not_decided_and_the_spread_is_the_result():
    v = T.scan_verdict(G, effects(), W)  # the L116 situation: the two cited sets on opposite sides of the gap
    assert v["verdict"] == "NOT DECIDED"
    assert v["spread"] == pytest.approx(6.5)
    assert v["spread_over_gap"] == pytest.approx(6.5 / G)
    assert v["plateau"] is False and v["e_star"] is None
    assert v["within"] == []


def test_both_cited_sets_reproducing_the_gap_is_does_and_the_boundary_is_inclusive():
    e = effects(w6=G + W, w6z=G - W)
    v = T.scan_verdict(G, e, W)
    assert v["verdict"] == "DOES"
    assert set(v["within"]) >= {"w6", "w6z"}
    assert T.scan_verdict(G, effects(w6=G + W + 1e-6, w6z=G), W)["verdict"] == "NOT DECIDED"  # one cited set outside by more than w: not DOES


def test_no_scanned_point_reaching_the_gap_is_does_not():
    e = {k: G - W - 0.01 - 0.3 * i for i, k in enumerate(effects())}
    v = T.scan_verdict(G, e, W)
    assert v["verdict"] == "DOES NOT"
    assert max(e.values()) + W < G
    e["w6s060040"] = G - W  # one point reaches the gap within w: no longer DOES NOT
    assert T.scan_verdict(G, e, W)["verdict"] == "NOT DECIDED"


def test_a_free_parameter_crossing_the_gap_at_a_non_cited_point_is_not_does():
    e = effects(w6s060040=G)  # the 0.4 probe equals the gap exactly; the cited sets do not
    v = T.scan_verdict(G, e, W)
    assert v["verdict"] == "NOT DECIDED"
    assert v["within"] == ["w6s060040"]


def test_a_plateau_at_the_small_core_end_gives_the_preferred_value():
    # wake factor 0.25 and 0.4 (wing 0.6) differ by <= w: the small-core limit is converged in the regularisation
    on = T.scan_verdict(G, effects(w6s060025=G + 0.1, w6s060040=G - 0.1), W)
    assert on["plateau"] is True and on["e_star"] == pytest.approx(G) and on["verdict"] == "DOES"
    below = T.scan_verdict(G, effects(w6s060025=0.2, w6s060040=0.3), W)
    assert below["plateau"] is True and below["e_star"] == pytest.approx(0.25) and below["verdict"] == "DOES NOT"
    over = T.scan_verdict(G, effects(w6s060025=4.0, w6s060040=4.1), W)
    assert over["plateau"] is True and over["verdict"] == "NOT DECIDED"
    assert T.scan_verdict(G, effects(w6s060025=G, w6s060040=G + W + 0.01), W)["plateau"] is False  # more than w apart: no plateau


def test_a_plateau_that_contradicts_the_cited_sets_is_not_decided():
    e = effects(w6=G, w6z=G, w6s060025=0.2, w6s060040=0.3)
    v = T.scan_verdict(G, e, W)
    assert v["verdict"] == "NOT DECIDED"
    assert "conflict" in v["reason"]


def test_a_missing_point_gives_incomplete_and_no_verdict():
    e = effects()
    e["w6s060150"] = None
    v = T.scan_verdict(G, e, W)
    assert v["verdict"] == "INCOMPLETE"
    assert v["missing"] == ["w6s060150"]
    assert T.scan_verdict(G, {k: v for k, v in effects().items() if k != "w6s025060"}, W)["missing"] == ["w6s025060"]


def test_factorial_split_and_crossing():
    e = effects(w6=-1.75, w6z=2.56, w6s060040=0.5, w6s070060=-1.4)
    f = T.factorial_split(e)
    assert f["wake_only"] == pytest.approx(0.5 + 1.75)
    assert f["wing_only"] == pytest.approx(-1.4 + 1.75)
    assert f["interaction"] == pytest.approx(2.56 + 1.75 - f["wake_only"] - f["wing_only"])
    assert f["wake_only"] + f["wing_only"] + f["interaction"] == pytest.approx(e["w6z"] - e["w6"])
    # crossing along the wake factor at wing 0.6: points (0.25, 3.5), (0.4, 0.5), (0.6, -1.75), (1.5, -3.0)
    assert T.crossing(e, 1.773) == pytest.approx(0.25 + (3.5 - 1.773) / (3.5 - 0.5) * 0.15)
    assert T.crossing(effects(w6s060025=9.0, w6s060040=8.0, w6=7.0, w6s060150=6.0), 1.773) is None  # no sign change inside the scanned factors: nothing is extrapolated
