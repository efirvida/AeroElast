"""T130 addendum 1 (``tools/l5tw_t130_addendum.py``): RULE 5 clause by clause, the prediction arithmetic, the kernel estimate of the style-2 residual and the json comparison.

Pure functions only; no job, no solver.  The stored-product tests read ``logs/l5_twoway/t130/result.json`` (verified, L291) and skip if it is absent."""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t130_addendum as A  # noqa: E402

RESULT = REPO / "logs/l5_twoway/t130/result.json"


def term(name, kind, value, tier="M"):
    return {"name": name, "kind": kind, "tier": tier, "value": value}


def test_formulation_limit_needs_every_condition():
    cl = A.clauses(1.0, 0.2, [term("F-nl: x", "F", 0.9), term("U-clo: x", "U", 0.1)], split=True)
    assert cl["class"] == "FORMULATION LIMIT" and cl["clause"] == "1"
    cl = A.clauses(1.0, 0.2, [term("F-nl: x", "F", 0.9), term("U-lin: x", "U", 0.4), term("I-read: x", "I", -0.3)], split=True)
    assert A.failed(cl, "1") == ["no hidden non-F term", "no cancelling pair"]  # |g - c| = 0.1 <= eps holds, the row still is not a limit
    assert cl["class"] == "PARTLY"


def test_open_defect_implementation_is_the_first_clause_when_an_I_term_of_the_gap_sign_dominates():
    cl = A.clauses(-0.3, 0.2, [term("I-dir: x", "I", -1.9), term("F-ax: x", "F", 0.4), term("U: x", "U", 1.2)], split=False, f_candidates=["c"])
    assert cl["class"] == "OPEN DEFECT (implementation)" and cl["istar_term"] == "I-dir" and cl["c_same"] == 0.0


def test_reading_s_does_not_count_pair_members_and_falls_to_4b_when_a_piece_is_not_split():
    terms = [term("I-dir: x", "I", -1.9), term("F-ax: x", "F", 0.4), term("U: x", "U", 1.2)]
    cl = A.clauses(-0.3, 0.2, terms, split=False, f_candidates=["c"], strict=True)
    assert cl["not_counted"] == ["I-dir", "F-ax", "U"] and cl["istar"] == 0.0 and cl["c"] == 0
    assert cl["class"] == "NOT DECIDABLE FROM STORED DATA" and cl["clause"] == "4b"
    assert "none is F" in A.failed(cl, "4a")


def test_no_clause_fits_when_every_piece_is_measured_an_F_term_exists_and_it_is_in_a_pair():
    # the W2 shape: 4a asks that "none is F" of the pieces (the rule's words), 4b that a piece is not measured
    terms = [term("I-read: x", "I", -0.12), term("U-lin: x", "U", 0.37), term("F-nl: x", "F", 0.36), term("U-clo: x", "U", -0.02)]
    cl = A.clauses(0.59, 0.057, terms, split=True, strict=True)
    assert cl["class"] == "no clause fits" and cl["clause"] is None
    assert A.failed(cl, "4a") == ["none is F"] and A.failed(cl, "4b") == ["a piece is measurable only by a measurement not stored"]
    assert A.clauses(0.59, 0.057, terms, split=True)["class"] == "PARTLY"


def test_pairs_need_both_members_above_eps():
    assert A.pairs([term("a: x", "I", -0.19), term("b: x", "F", 1.0)], 0.2) == []
    assert A.pairs([term("a: x", "I", -0.21), term("b: x", "F", 1.0)], 0.2) == [("a: x", "b: x")]


@pytest.mark.skipif(not RESULT.exists(), reason="stored T130 products absent")
def test_stored_rows_reproduce_the_verified_hand_classes_and_the_driver_except_the_named_artefact():
    rd = A.build_readings(json.loads(RESULT.read_text()))
    for tag in ("n20", "n30"):
        m = rd["meshes"][tag]
        assert (m["W2"]["D"]["class"], m["W2"]["S"]["class"]) == ("PARTLY", "no clause fits")
        assert m["W2"]["S"]["stored_driver_output"] == "OPEN DEFECT (remainder)"  # the artefact RESULT.md section 3 statement 2 names; not a class
        for case in ("D1 = D2 (F-ax as recorded)", "D1 = D2 (F-ax missing)"):
            assert (m[case]["D"]["class"], m[case]["S"]["class"]) == ("OPEN DEFECT (implementation)", "NOT DECIDABLE FROM STORED DATA")
        assert (m["D3 without the twins"]["D"]["class"], m["D3 without the twins"]["S"]["class"]) == ("NOT DECIDABLE FROM STORED DATA",) * 2
        assert (m["D3 with the twins"]["D"]["class"], m["D3 with the twins"]["S"]["class"]) == ("PARTLY", "NOT DECIDABLE FROM STORED DATA")
        for case, rec in m.items():
            for key in ("D", "S"):
                if (case, key) != ("W2", "S"):
                    assert rec[key]["class"] == rec[key]["stored_driver_output"], (tag, case, key)
    n20, n30 = (rd["meshes"][t]["D3 with the twins"]["D"] for t in ("n20", "n30"))
    assert n30["abs_g_minus_c"] == pytest.approx(0.153, abs=5e-4) and n30["conditions"]["1"]["|g - c| <= eps"]  # L291
    assert A.failed(n30, "1") == ["no hidden non-F term", "no cancelling pair"]
    assert n20["abs_g_minus_c"] == pytest.approx(0.233, abs=5e-4) and "|g - c| <= eps" in A.failed(n20, "1")


def test_prediction_arithmetic():
    p = A.predict_d3_vc({"twist": -2.4, "Va": 1.85, "Vb": -1.86}, {"U-rest": 2.28})
    assert p["dD3_Vc_pp"] == pytest.approx(-0.54) and p["U_lin_D3_pp"] == pytest.approx(2.39) and p["U_rest_minus_U_lin_pp"] == pytest.approx(-0.11)
    q = A.predict_d1_replay({"U": 0.76, "F-ax": 0.41}, axis_step=-0.56)
    assert q["I_mp_pp"] == pytest.approx(0.56) and q["U_after_pp"] == pytest.approx(0.20) and q["follower_minus_AeroDyn_stored_pp"] == pytest.approx(1.17)


def test_kernel_fit_recovers_a_linear_kernel_and_applies_it():
    z = np.linspace(0.0, 100.0, 51)
    k = 0.02 - 0.1 * z / 100.0
    w = A.trapz_weights(z)
    assert w.sum() == pytest.approx(100.0)
    p1, p2 = np.sin(z / 40.0), (z / 100.0) ** 2
    coef = A.fit_kernel(z, [p1, p2], [np.sum(w * k * p1), np.sum(w * k * p2)], 1)
    assert coef == pytest.approx([0.02, -0.1])
    e = 0.05 * np.ones_like(z)
    assert A.apply_kernel(z, coef, e) == pytest.approx(float(np.sum(w * k * e)))
    assert A.kernel_abs_integral(z, coef) == pytest.approx(float(np.sum(w * np.abs(k))))


def test_the_residual_moves_the_split_and_not_the_sum():
    m = A.moved_terms(-0.3)
    assert m["U-inst"] == -0.3 and m["U-rest"] == 0.3 and m["U-inst + U-rest"] == 0.0
    assert m["gap"] == m["F-nl (V-b)"] == m["I-read (V-a)"] == 0.0


def test_compare_reports_the_largest_relative_difference_and_structure_changes():
    a = {"x": [1.0, 2.0, {"y": 4.0}], "s": "a", "n": 3}
    b = {"x": [1.0, 2.0 + 2e-12, {"y": 4.0 + 4e-13}], "s": "b", "n": 3}
    c = A.compare(a, b)
    assert c["numbers_compared"] == 4 and c["numbers_differing"] == 2
    assert c["largest_relative_difference"] == pytest.approx(1e-12, rel=1e-3) and c["at"] == "/x[1]"
    assert c["non_numeric_differences"] == [("/s", "value", ["a", "b"])]
    assert A.compare(a, a)["largest_relative_difference"] == 0.0
    assert A.compare({"x": [1.0]}, {"x": [1.0, 2.0]})["non_numeric_differences"][0][1] == "len"
