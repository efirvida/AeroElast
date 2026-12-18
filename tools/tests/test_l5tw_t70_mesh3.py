"""L5 T70 (odd/tasks/l5-two-way.md S5 S6 S11; README logs/l5_twoway/t70/README.md section 2.3): the three-mesh reading N15 / N20 / N30 of the S5 rows.

Everything here is synthetic: the three sides are built in ``tmp_path`` from the stored N20 files (logs/l5_twoway/t64 and t65) with edited values and run labels.  No N15 or N30 result is read.
Pure helpers of ``tools/l5tw_t70_mesh3.py``: ``g(p)`` and its exact values, the bisection, the four classes, the guard on p, ``u``, the strict ``|G| > 2 u`` test; then the guards of every side (health read first,
runs, distinctness, mesh counts, CCBlade column, nodal gates), the row-set refusals, the D rows under S5 as rewritten by L185 (1), the stale-output removal."""

import copy
import json
import math
from fractions import Fraction
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t68_inventory as INV  # noqa: E402
import l5tw_t70_mesh3 as T  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
N20_REBASE, N20_NODAL = REPO / "logs/l5_twoway/t64/long/rebase/table.json", REPO / "logs/l5_twoway/t65/table.json"
DEF, NOD, DIAG = "T64 table definition", "nodal at X+U (reported)", "CCBlade integral (diagnostic)"
D_NAMES = ("D1", "D2", "D3")
RUNS = {"n15": "/synthetic/n15-1", "n20": "/synthetic/n20-2", "n30": "/synthetic/n30-3"}
N20_HEALTH_REF = "/synthetic/n11-0"   # the N20 health file is read against another run than the N20 one that N15 / N30 use (logs/l5_twoway/t64/health60.json: run 11786724)
# README 2.3-A (i), (iii): the texts of the amendment
NOT_SHOWN = "NOT SHOWN: the three meshes do not bound the discretisation error (non-converging by README 2.3, or order <= 1 with equal steps in 1/N)"
CAVEAT = "three meshes, asymptotic range not proven, time-averaging noise of the 54-60 s means not in u"
STEP_LABEL = "step size, not an error bound"


# ------------------------------------------------------------------------------------------------------------
# README 2.3 steps 1-4: the arithmetic of one row
# ------------------------------------------------------------------------------------------------------------
def _manufactured(p, C=1.0, q_inf=7.0):
    """``q_N = q_inf + C N^-p`` on N = 15, 20, 30."""
    return tuple(q_inf + C * n**-p for n in (15, 20, 30))


def test_the_constants_are_the_pre_set_ones_and_taken_once():
    assert T.MESHES == (15, 20, 30) and T.H == (1 / 15, 1 / 20, 1 / 30)
    assert T.SAFETY == 1.25 and T.P_RANGE == (0.5, 4.0) and T.RESOLVED_FACTOR == 2.0 and T.R_FINE == 1.5 and T.RESOLUTION_PP == 0.2
    assert T.COUNTS == {"n15": (19803, 19843), "n20": (33091, 33138), "n30": (70681, 70756)}


def test_g_has_the_exact_values_of_the_readme():
    assert T.g(1) == pytest.approx(1.0, rel=1e-14) and T.g(2) == pytest.approx(1.4, rel=1e-14) and T.g(0.5) == pytest.approx(0.8430, abs=5e-5)
    assert T.g(0.0 + 1e-9) == pytest.approx(math.log(4 / 3) / math.log(3 / 2), rel=1e-6)   # g(0+) = 0.7095
    assert T.G_UPPER == Fraction(35, 13) and T.g(4, T.H_EXACT) == Fraction(35, 13)          # exact rational


@pytest.mark.parametrize("p", [1.5, 2.0, 3.0])
@pytest.mark.parametrize("C, q_inf", [(1.0, 7.0), (-3.0, 7.0), (40.0, -250.0)])
def test_a_manufactured_sequence_returns_its_order_and_its_limit(p, C, q_inf):
    q15, q20, q30 = _manufactured(p, C, q_inf)
    e = T.three_mesh(q15, q20, q30)
    assert e["class"] == "CONVERGING" and e["extrapolation"] == "SHOWN"
    assert e["p"] == pytest.approx(p, rel=1e-9)
    assert e["q_inf"] == pytest.approx(q_inf, abs=1e-9 * max(1.0, abs(q_inf)))
    assert e["u"] == pytest.approx(1.25 * abs(C) * 30**-p, rel=1e-7)      # 1.25 |q30 - q_inf|
    assert e["d1"] == q20 - q15 and e["d2"] == q30 - q20 and e["d1_over_d2"] == e["d1"] / e["d2"]


def test_the_readme_example_d1_1_4_d2_1_gives_p_2_and_u_equal_to_d2():
    e = T.three_mesh(0.0, 1.4, 2.4)
    assert e["p"] == pytest.approx(2.0, rel=1e-9) and e["q_inf"] == pytest.approx(2.4 + 1 / 1.25, rel=1e-9) and e["u"] == pytest.approx(1.0, rel=1e-9)


def test_the_guard_on_p_is_tested_on_the_ratio_at_exactly_35_over_13():
    on = T.three_mesh(0.0, 35.0, 48.0)                                    # d1 / d2 = 35 / 13 exactly: p = 4, inside
    assert on["extrapolation"] == "SHOWN" and on["p"] == pytest.approx(4.0, rel=1e-12) and on["u"] == pytest.approx(1.25 * 13 / (1.5**4 - 1), rel=1e-9)
    above = T.three_mesh(0.0, math.nextafter(35.0, math.inf), math.nextafter(35.0, math.inf) + 13.0)   # one ulp above 35 / 13
    assert above["class"] == "CONVERGING" and above["p"] is None and above["q_inf"] is None and above["extrapolation"].startswith("NOT SHOWN")
    assert above["u"] == max(abs(above["d1"]), abs(above["d2"]))
    below = T.three_mesh(0.0, 34.0, 47.0)
    assert below["extrapolation"] == "SHOWN" and 3.8 < below["p"] < 4.0


def test_a_converging_row_just_above_ratio_one_is_inside_the_guard_and_has_p_just_above_one():
    e = T.three_mesh(0.0, 1.01, 2.01)       # d1 / d2 = 1.01: g(1) = 1 (the lower limit 0.5 cannot trigger for a converging row)
    assert e["extrapolation"] == "SHOWN" and 1.0 < e["p"] < 1.1


def test_the_bisection_asserts_its_residual():
    with pytest.raises(RuntimeError, match="residual"):
        T.observed_order(3.0)                # g(4) = 2.69: not bracketed
    assert T.g(T.observed_order(1.9)) == pytest.approx(1.9, rel=1e-12)


@pytest.mark.parametrize("q", [(0.0, 3.0, 1.0), (5.0, 2.0, 3.0)])      # d1 * d2 < 0 both ways
def test_a_sign_reversal_is_oscillating_without_p_and_with_u_the_larger_step(q):
    e = T.three_mesh(*q)
    assert e["class"] == "OSCILLATING" and e["p"] is None and e["q_inf"] is None and e["u"] == max(abs(e["d1"]), abs(e["d2"])) == 3.0


@pytest.mark.parametrize("q", [(0.0, 1.0, 3.0), (0.0, 1.0, 2.0), (3.0, 2.0, 0.0), (3.0, 2.0, 1.0)])   # |d2| > |d1| and |d2| = |d1|, both directions
def test_a_monotone_row_whose_second_step_is_not_smaller_is_diverging(q):
    e = T.three_mesh(*q)
    assert e["class"] == "DIVERGING" and e["p"] is None and e["q_inf"] is None and e["u"] == max(abs(e["d1"]), abs(e["d2"]))


@pytest.mark.parametrize("q, u, ratio", [((1.0, 1.0, 5.0), 4.0, 0.0), ((1.0, 5.0, 5.0), 4.0, None), ((2.0, 2.0, 2.0), 0.0, None)])
def test_a_zero_step_has_no_class_beyond_it_no_extrapolation_and_u_as_for_non_converging_rows(q, u, ratio):
    e = T.three_mesh(*q)
    assert e["class"] == "ZERO STEP" and e["p"] is None and e["q_inf"] is None and e["u"] == u and e["d1_over_d2"] == ratio


def test_a_decreasing_monotone_converging_sequence_is_converging():
    assert T.three_mesh(*_manufactured(2.0, -1.0, 7.0))["class"] == "CONVERGING"
    assert T.three_mesh(10.0, 6.0, 5.0)["class"] == "CONVERGING"


def test_steps_whose_product_underflows_are_still_classified_by_their_signs():
    e = T.three_mesh(0.0, 1e-200, 1.5e-200)      # d1 * d2 underflows to 0.0, the steps are not zero
    assert e["class"] == "CONVERGING" and e["extrapolation"] == "SHOWN" and e["p"] > 1.0


@pytest.mark.parametrize("q", [(math.nan, 1.0, 2.0), (0.0, math.inf, 2.0), (0.0, 1.0, -math.inf)])
def test_a_non_finite_input_raises(q):
    with pytest.raises(ValueError, match="non-finite"):
        T.three_mesh(*q)


# ------------------------------------------------------------------------------------------------------------
# rows: pairing, step 5, the D rows under L185 (1)
# ------------------------------------------------------------------------------------------------------------
def _row(rid, ours, q0, stored=None, definition=DEF, unit="u"):
    stored = q0 if stored is None else stored
    d = {"id": rid, "name": rid, "unit": unit, "definition": definition, "ours": ours, "stored": stored, "q0": q0, "loose": q0}
    for k, ref in (("stored", stored), ("q0", q0), ("loose", q0)):
        rel = C5.pct(ours, ref)
        d[f"rel_{k}"], d[f"verdict_{k}"], d[f"gap_{k}"] = rel, C5.verdict(rel), ours - ref
    return d


def _rows3(rid, q15, q20, q30, q0, **kw):
    return [[_row(rid, q, q0, **kw)] for q in (q15, q20, q30)]


def test_an_oscillating_gap_is_resolved_iff_it_is_strictly_more_than_twice_u():
    # OSCILLATING row (README 2.3-A ii keeps the test): d1 = -1, d2 = +1, u = 1; q20 = 10 against q0 = 9 is RED (11 %)
    exact = T.build(*_rows3("F1", 11.0, 10.0, 11.0, 9.0))[0]          # G = q30 - q0 = 2 = 2u
    assert exact["class"] == "OSCILLATING" and exact["u"] == 1.0 and exact["statement"]["G"] == 2.0 and exact["statement"]["two_u"] == 2.0
    assert exact["statement"]["resolved"] is False and exact["statement"]["text"] == "NOT RESOLVED AGAINST MESH"
    more = T.build(*_rows3("F1", 11.0, 10.0, 11.0, 8.9))[0]           # G = 2.1
    assert more["statement"]["resolved"] is True and more["statement"]["text"] == "RESOLVED AGAINST MESH"
    below = T.build(*_rows3("F1", 11.0, 10.0, 11.0, 9.1))[0]          # G = 1.9
    assert below["statement"]["text"] == "NOT RESOLVED AGAINST MESH"


def test_a_converging_row_uses_the_extrapolation_uncertainty_for_the_statement():
    q15, q20, q30 = _manufactured(2.0, 5e4, 100.0)                    # u = 1.25 * 5e4 * 30^-2; q0 = q30 - 2.05 u stays far enough from q20 to be RED
    u = 1.25 * 5e4 * 30**-2
    q0 = q30 - 2.05 * u
    row = T.build(*_rows3("F1", q15, q20, q30, q0))[0]
    assert row["class"] == "CONVERGING" and row["u"] == pytest.approx(u, rel=1e-8) and row["statement"]["resolved"] is True
    q0 = q30 - 1.95 * u
    assert T.build(*_rows3("F1", q15, q20, q30, q0))[0]["statement"]["resolved"] is False


def test_only_the_red_reported_rows_get_a_statement_and_the_sub_flags():
    r15 = [_row("F1", 94.0, 100.0), _row("P1", 99.0, 100.0), _row("D1", -3.9, -4.0, definition=DIAG), _row("D1", -4.5, -4.0, definition=NOD)]
    r20 = [_row("F1", 94.0, 100.0), _row("P1", 99.0, 100.0), _row("D1", -3.9, -4.0, definition=DIAG), _row("D1", -4.5, -4.0, definition=NOD)]
    r30 = [_row("F1", 96.0, 100.0), _row("P1", 99.5, 100.0), _row("D1", -3.95, -4.0, definition=DIAG), _row("D1", -4.4, -4.0, definition=NOD)]
    out = {(r["id"], r["definition"]): r for r in T.build(r15, r20, r30)}
    assert [k for k, r in out.items() if r["statement"]] == [("F1", DEF), ("D1", NOD)]
    f1 = out[("F1", DEF)]["statement"]
    assert f1["G"] == pytest.approx(-4.0) and f1["sign"] == "-" and f1["q30_vs_q20"] == "TOWARD"        # q20 - q0 = -6, d2 = +2
    assert f1["s6_n20_n30"]["unit"] == "%" and f1["s6_n20_n30"]["inside"] is False
    d1 = out[("D1", NOD)]["statement"]
    assert d1["sign"] == "-" and d1["q30_vs_q20"] == "TOWARD" and d1["s6_n20_n30"]["unit"] == "pp" and d1["s6_n20_n30"]["change"] == pytest.approx(0.1) and d1["s6_n20_n30"]["inside"] is True
    p1 = out[("P1", DEF)]
    assert p1["statement"] is None and p1["class"] == "ZERO STEP" and p1["u"] == pytest.approx(0.5) and p1["in_red_set"] is False    # the arithmetic is printed for every row
    assert out[("D1", DIAG)]["statement"] is None and out[("D1", DIAG)]["in_red_set"] is False


def test_away_from_q0_and_a_positive_gap():
    row = T.build(*_rows3("E1", 100.0, 100.0, 103.0, 90.0))[0]       # q20 - q0 = +10, d2 = +3: away; G = +13
    assert row["statement"]["q30_vs_q20"] == "AWAY" and row["statement"]["sign"] == "+"


def test_the_d_rows_print_the_gap_in_pp_at_each_mesh_and_whether_it_is_above_the_resolution():
    out = T.build(*_rows3("D1", -4.0 - 0.25, -4.0 - 0.125, -4.0 + 0.0, -4.0, definition=NOD, unit="pp"))[0]   # gaps -0.25, -0.125, 0
    d = out["d_gaps"]
    assert d["gap"] == {"n15": -0.25, "n20": -0.125, "n30": 0.0} and d["unit"] == "pp" and d["resolution_pp"] == 0.2
    assert d["above_resolution"] == {"n15": True, "n20": False, "n30": False}
    assert T.build(*_rows3("F1", 94.0, 95.0, 96.0, 100.0))[0]["d_gaps"] is None


# ------------------------------------------------------------------------------------------------------------
# README 2.3-A (amendment, review F1): what three meshes with equal steps in 1/N can and cannot bound
# ------------------------------------------------------------------------------------------------------------
def test_a_diverging_row_with_a_large_gap_is_not_shown_and_the_old_statement_is_kept_as_superseded():
    row = T.build(*_rows3("F1", 10.0, 10.1, 10.3, 9.59))[0]            # d1 = 0.1, d2 = 0.2, G = 0.71, 2u = 0.4: README 2.3 step 5 said RESOLVED
    assert row["class"] == "DIVERGING" and row["u"] == pytest.approx(0.2) and row["u_label"] == STEP_LABEL
    st = row["statement"]
    assert st["text"] == NOT_SHOWN and st["resolved"] is None and st["two_u"] is None and st["G"] == pytest.approx(0.71)
    assert "caveat" not in st or st["caveat"] is None
    old = row["statement_2_3_superseded"]
    assert old["resolved"] is True and old["text"] == "RESOLVED AGAINST MESH" and old["two_u"] == pytest.approx(0.4)


def test_an_exact_first_order_sequence_is_classed_as_before_and_gets_no_resolved_statement():
    # q_N = q_inf + 60 / N is exact in doubles: q15 = 11, q20 = 10, q30 = 9 (q_inf = 7): d1 = d2 = -1, true error at N30 = 2 = 2u
    row = T.build(*_rows3("F1", 11.0, 10.0, 9.0, 6.5))[0]               # G = 2.5 > 2u = 2: the old statement was RESOLVED
    assert row["class"] == "DIVERGING" and row["d1"] == row["d2"] == -1.0 and row["u"] == 1.0
    assert row["statement"]["text"] == NOT_SHOWN and row["statement_2_3_superseded"]["text"] == "RESOLVED AGAINST MESH"


def test_an_order_just_below_one_is_not_shown_and_just_above_one_keeps_a_proper_resolved_test():
    for p, cls in ((0.999, "DIVERGING"), (1.001, "CONVERGING")):
        q15, q20, q30 = _manufactured(p, 600.0, 7.0)
        err = abs(q30 - 7.0)
        row = T.build(*_rows3("F1", q15, q20, q30, q30 - 5.0 * err))[0]
        assert row["class"] == cls
        if cls == "DIVERGING":
            assert row["statement"]["text"] == NOT_SHOWN
        else:
            assert row["u"] == pytest.approx(1.25 * err, rel=1e-3) and row["statement"]["text"] == "RESOLVED AGAINST MESH"      # the GCI bound, 1.25 x the true error


def test_a_zero_step_row_is_not_shown_even_with_u_zero_and_a_gap():
    for q in ((10.0, 10.0, 10.0), (10.0, 10.0, 11.0), (10.0, 11.0, 11.0)):
        row = T.build(*_rows3("F1", *q, 8.0))[0]
        assert row["class"] == "ZERO STEP" and row["statement"]["text"] == NOT_SHOWN and row["u_label"] == STEP_LABEL
        assert row["statement_2_3_superseded"]["resolved"] is True


def test_the_u_label_of_each_class_says_what_u_is():
    labels = {}
    for cls, q in (("OSCILLATING", (11.0, 10.0, 11.0)), ("CONVERGING", _manufactured(2.0, 50.0, 100.0)), ("DIVERGING", (10.0, 10.1, 10.3)), ("ZERO STEP", (10.0, 10.0, 10.0))):
        row = T.build(*_rows3("F1", *q, 1.0))[0]
        assert row["class"] == cls
        labels[cls] = row["u_label"]
    assert labels["DIVERGING"] == labels["ZERO STEP"] == STEP_LABEL
    assert "half-range" in labels["OSCILLATING"] and "GCI" in labels["CONVERGING"] and STEP_LABEL not in (labels["OSCILLATING"], labels["CONVERGING"])
    assert "NOT SHOWN" in T.build(*_rows3("F1", 0.0, 4.0, 5.0, 1.0))[0]["u_label"]       # CONVERGING with the extrapolation not shown: a step, not the GCI


def test_every_resolved_statement_carries_the_caveat_and_no_other_statement_does():
    q15, q20, q30 = _manufactured(2.0, 5e4, 100.0)
    u = 1.25 * 5e4 * 30**-2
    resolved_conv = T.build(*_rows3("F1", q15, q20, q30, q30 - 2.05 * u))[0]["statement"]
    not_resolved = T.build(*_rows3("F1", q15, q20, q30, q30 - 1.95 * u))[0]["statement"]
    resolved_osc = T.build(*_rows3("F1", 11.0, 10.0, 11.0, 8.9))[0]["statement"]
    for st in (resolved_conv, resolved_osc):
        assert st["resolved"] is True and st["caveat"] == CAVEAT
    assert not_resolved["resolved"] is False and not_resolved.get("caveat") is None


def test_the_rendered_table_prints_the_caveat_beside_resolved_and_the_not_shown_text_and_never_the_superseded_statement(tmp_path):
    p, C = 2.0, 50.0
    d15 = {"F1": C * (15**-p - 20**-p), "W1": -0.01}
    d30 = {"F1": C * (30**-p - 20**-p), "W1": 0.05}
    argv, out, _ = _case(tmp_path, d15, d30)
    assert T.main(argv) == 0
    md = (out / "mesh3_table.md").read_text()
    lines = {line.split("|")[1].strip(): line for line in md.split("## Rows RED")[1].split("## D1-D3")[0].splitlines() if line.startswith("| ") and "---" not in line}
    assert f"RESOLVED AGAINST MESH ({CAVEAT})" in lines["F1"]
    assert lines["W1"].count(NOT_SHOWN) == 1 and "RESOLVED AGAINST MESH" not in lines["W1"]
    assert "superseded" not in md and STEP_LABEL in md
    doc = json.loads((out / "mesh3_table.json").read_text())
    assert "statement_2_3_superseded" in next(r for r in doc["rows"] if r["id"] == "W1")


def test_a_render_failure_leaves_neither_file(tmp_path, monkeypatch):
    argv, out, _ = _case(tmp_path)

    def boom(*a, **k):
        raise RuntimeError("render failed")

    monkeypatch.setattr(T, "render", boom)
    with pytest.raises(RuntimeError, match="render failed"):
        T.main(argv)
    _nothing_written(out)


def test_a_row_missing_from_one_table_or_a_pair_in_only_some_is_an_error_naming_the_row():
    base = [_row("F1", 94.0, 100.0), _row("P1", 99.0, 100.0)]
    for missing in range(3):
        tables = [copy.deepcopy(base) for _ in range(3)]
        tables[missing] = tables[missing][:1]
        with pytest.raises(T.RowSetRefusal, match="P1"):
            T.build(*tables)
    tables = [copy.deepcopy(base) for _ in range(3)]
    tables[0] = [_row("F1", 94.0, 100.0), _row("P1", 99.0, 100.0, definition=NOD)]
    with pytest.raises(T.RowSetRefusal, match="different rows"):
        T.build(*tables)


@pytest.mark.parametrize("side", [0, 1, 2])
def test_a_duplicate_row_in_any_table_is_an_error(side):
    tables = [[_row("F1", 94.0, 100.0)] for _ in range(3)]
    tables[side] = [_row("F1", 94.0, 100.0), _row("F1", 94.0, 100.0)]
    with pytest.raises(T.RowSetRefusal, match="duplicate"):
        T.build(*tables)


@pytest.mark.parametrize("shifted, label", [(0, "N15"), (1, "N20"), (2, "N30")])
@pytest.mark.parametrize("ref", ["q0", "stored", "loose"])
def test_a_reference_that_differs_in_any_table_is_an_error_naming_the_table(shifted, label, ref):
    tables = [[_row("F1", 94.0, 100.0)] for _ in range(3)]
    tables[shifted][0][ref] = 100.0 * (1 + 1e-7)
    with pytest.raises(T.RowSetRefusal, match=f"{ref} reference differs.*{label}"):
        T.build(*tables)


def test_the_reference_tolerance_is_checked_between_every_pair_not_only_the_neighbours():
    tables = [[_row("F1", 94.0, 100.0)] for _ in range(3)]
    tables[1][0]["q0"] = 100.0 * (1 + 0.6e-9)
    tables[2][0]["q0"] = 100.0 * (1 + 1.2e-9)        # N15 - N20 and N20 - N30 are inside 1e-9, N15 - N30 is not
    with pytest.raises(T.RowSetRefusal, match="N15 and N30"):
        T.build(*tables)


def test_a_reference_within_the_t69_tolerance_is_accepted_and_a_non_finite_value_raises():
    ok = [[_row("F1", 94.0, 100.0)] for _ in range(3)]
    ok[2][0]["q0"] = 100.0 * (1 + 1e-12)
    assert len(T.build(*ok)) == 1
    bad = [[_row("F1", 94.0, 100.0)] for _ in range(3)]
    bad[0][0]["ours"] = math.nan
    with pytest.raises(ValueError, match="non-finite") as e:
        T.build(*bad)
    assert not isinstance(e.value, T.RowSetRefusal)
    nan_ref = [[_row("F1", 94.0, 100.0)] for _ in range(3)]
    nan_ref[1][0]["q0"] = math.nan
    with pytest.raises(ValueError, match="non-finite"):
        T.build(*nan_ref)


def test_the_rows_keep_the_order_of_the_n20_table():
    r20 = [_row("W1", 1.0, 1.0), _row("F1", 94.0, 100.0), _row("P1", 99.0, 100.0)]
    r15, r30 = copy.deepcopy(r20[::-1]), copy.deepcopy(r20)
    assert [r["id"] for r in T.build(r15, r20, r30)] == ["W1", "F1", "P1"]


# ------------------------------------------------------------------------------------------------------------
# the three sides in tmp_path, from the stored N20 files
# ------------------------------------------------------------------------------------------------------------
def _set(row, ours):
    row["ours"] = ours
    for s in INV.SETS:
        row[f"rel_{s}"] = C5.pct(ours, row[s])
        row[f"verdict_{s}"] = C5.verdict(row[f"rel_{s}"])
    row["gap_stored"], row["gap_q0"] = ours - row["stored"], ours - row["q0"]


def _strip(max_rel):
    return {"max_rel": max_rel, "limit": 1e-6, "pass": max_rel <= 1e-6, "preset_limit": 1e-9, "preset_pass": max_rel <= 1e-9}


def _stored20():
    rb, nd = json.loads(N20_REBASE.read_text()), json.loads(N20_NODAL.read_text())
    q20 = {r["id"]: r["ours"] for r in rb["rows"] if r["id"] not in D_NAMES} | {k: nd["rows"]["nodal"][k]["ours"] for k in D_NAMES}
    return rb, nd, q20


_RB20, _ND20, Q20 = _stored20()


def _side(tmp_path, side, delta=None, run=None, long_run=None, ccb_off=0.0, gates=None, no_gates_key=False, rigid=None, health=None, h_new=None, h_ref=None):
    """One side's files from the stored N20 tables: ``delta`` = {id: step} added to the stored N20 value of the row (D rows: the nodal row); ``ccb_off`` breaks the CCBlade column of the nodal table by that relative amount."""
    rb, nd = copy.deepcopy(_RB20), copy.deepcopy(_ND20)
    run = run or RUNS[side]
    for rid, step in (delta or {}).items():
        row = nd["rows"]["nodal"][rid] if rid in D_NAMES else next(r for r in rb["rows"] if r["id"] == rid)
        _set(row, row["ours"] + step)
    for rid in D_NAMES:
        nd["rows"]["ccb"][rid]["ours"] *= 1.0 + ccb_off
    nd["run"] = run
    if gates is not None:
        nd["gates"] = gates
    if no_gates_key:
        del nd["gates"]
    p = {"rb": tmp_path / f"long_{side}" / "rebase" / "table.json", "nd": tmp_path / f"nodal_{side}.json", "rigid": tmp_path / f"rigid_{side}.json", "health": tmp_path / f"health_{side}.json"}
    p["rb"].parent.mkdir(parents=True)
    p["rb"].write_text(json.dumps(rb))
    (tmp_path / f"long_{side}" / "report.json").write_text(json.dumps({"base": {"runs": {"n20": {"run_dir": long_run or run}}}}))
    p["nd"].write_text(json.dumps(nd))
    n, e = rigid or T.COUNTS[side]
    p["rigid"].write_text(json.dumps({"nodes": n, "elements": e}))
    ref = N20_HEALTH_REF if side == "n20" else RUNS["n20"]
    p["health"].write_text(json.dumps(health or {"windows_expected": 6000, "verdict": {"healthy": True}, "new": {"run": h_new or run}, "ref": {"run": h_ref or ref}}))
    return p


def _case(tmp_path, d15=None, d30=None, **kw):
    """Argv, out dir and the file paths of the three sides.  ``d15`` / ``d30`` = {id: change} against the stored N20 value (so q15 = q20 + d15 and q30 = q20 + d30); per-side keyword overrides ``<side>=dict`` go to :func:`_side`."""
    p = {"n15": _side(tmp_path, "n15", d15, **kw.pop("n15", {})), "n20": _side(tmp_path, "n20", **kw.pop("n20", {})), "n30": _side(tmp_path, "n30", d30, **kw.pop("n30", {}))}
    assert not kw
    out = tmp_path / "out"
    argv = ["--out", str(out)]
    for s in ("n15", "n20", "n30"):
        argv += [f"--{s}-rebase", str(p[s]["rb"]), f"--{s}-nodal", str(p[s]["nd"]), f"--{s}-rigid", str(p[s]["rigid"])]
    for s in ("n15", "n20", "n30"):
        argv += [f"--{s}-health", str(p[s]["health"])]
    return argv, out, p


def _nothing_written(out):
    assert not (out / "mesh3_table.md").exists() and not (out / "mesh3_table.json").exists()


def _rows(out):
    return {(r["id"], r["definition"]): r for r in json.loads((out / "mesh3_table.json").read_text())["rows"]}


def test_the_stored_n20_files_have_the_red_set_the_synthetic_cases_rely_on():
    rows = {(r["id"], r["definition"]): r for r in INV.build(_RB20["rows"], _ND20)}
    assert {k[0] for k, r in rows.items() if r["verdict_q0"] == "RED" and k[1] != DIAG} == {"D1", "D2", "D3", "F1", "E1", "W1", "W2", "W3"}


# ------------------------------------------------------------------------------------------------------------
# a healthy, distinct, gated read: classes, statements, D rows, header
# ------------------------------------------------------------------------------------------------------------
def test_the_end_to_end_read_gives_the_class_and_the_statement_of_each_row(tmp_path):
    p, C = 2.0, 50.0                                           # F1: q_N = q_inf + C N^-p around the stored N20 value
    d15 = {"F1": C * (15**-p - 20**-p), "E1": 0.04, "W1": -0.01, "W3": -0.40, "D1": -0.06, "P1": 0.001}
    d30 = {"F1": C * (30**-p - 20**-p), "E1": 0.02, "W1": 0.05, "W3": 0.10, "D1": 0.05, "P1": 0.001}
    argv, out, _ = _case(tmp_path, d15, d30)
    assert T.main(argv) == 0
    rows = _rows(out)
    f1, q0_f1 = rows[("F1", DEF)], next(r for r in _RB20["rows"] if r["id"] == "F1")["q0"]
    assert f1["class"] == "CONVERGING" and f1["p"] == pytest.approx(p, rel=1e-6) and f1["q_inf"] == pytest.approx(Q20["F1"] - C * 20**-p, rel=1e-9)
    assert f1["statement"]["G"] == pytest.approx(Q20["F1"] + d30["F1"] - q0_f1) and f1["statement"]["text"] == "RESOLVED AGAINST MESH"
    assert rows[("E1", DEF)]["class"] == "OSCILLATING" and rows[("W1", DEF)]["class"] == "DIVERGING" and rows[("W2", DEF)]["class"] == "ZERO STEP"
    assert rows[("W1", DEF)]["statement"]["text"] == NOT_SHOWN and rows[("W2", DEF)]["statement"]["text"] == NOT_SHOWN        # README 2.3-A (i)
    assert rows[("E1", DEF)]["statement"]["text"] in ("RESOLVED AGAINST MESH", "NOT RESOLVED AGAINST MESH")                 # README 2.3-A (ii)
    w3 = rows[("W3", DEF)]                                     # d1 = 0.40, d2 = 0.10: ratio 4 > 35/13
    assert w3["class"] == "CONVERGING" and w3["p"] is None and w3["u"] == pytest.approx(0.40)
    d1 = rows[("D1", NOD)]                                     # d1 = 0.06, d2 = 0.05
    assert d1["class"] == "CONVERGING" and 1.0 < d1["p"] < 2.0 and d1["statement"] is not None
    assert rows[("P1", DEF)]["class"] == "OSCILLATING" and rows[("P1", DEF)]["statement"] is None   # PASS row: the arithmetic and no statement
    assert {k for k, r in rows.items() if r["statement"]} == {(i, NOD if i in D_NAMES else DEF) for i in ("D1", "D2", "D3", "F1", "E1", "W1", "W2", "W3")}
    assert all(r["statement"] is None for k, r in rows.items() if k[1] == DIAG)


def test_a_ratio_above_35_over_13_is_not_shown_in_the_table_and_u_is_the_larger_step(tmp_path):
    argv, out, _ = _case(tmp_path, {"F1": -0.40}, {"F1": 0.10})     # q15 = q20 - 0.40: d1 = 0.40, d2 = 0.10: ratio 4 > 35/13
    assert T.main(argv) == 0
    f1 = _rows(out)[("F1", DEF)]
    assert f1["class"] == "CONVERGING" and f1["p"] is None and f1["q_inf"] is None and f1["u"] == pytest.approx(0.40) and f1["extrapolation"].startswith("NOT SHOWN")
    md = (out / "mesh3_table.md").read_text()
    assert "F1 (T64 table definition) NOT SHOWN" in md


def test_three_equal_values_are_a_zero_step_with_u_zero_and_no_statement_against_the_mesh(tmp_path):
    argv, out, _ = _case(tmp_path)
    assert T.main(argv) == 0
    rows = _rows(out).values()
    assert {r["class"] for r in rows} == {"ZERO STEP"} and {r["u"] for r in rows} == {0.0}
    assert {r["statement"]["text"] for r in rows if r["statement"]} == {NOT_SHOWN} and {r["u_label"] for r in rows} == {STEP_LABEL}   # README 2.3-A (i): u = 0 is a step size


def test_the_d_rows_have_the_gap_in_pp_at_each_mesh_and_no_verdict_colour_outside_the_diagnostic_column(tmp_path):
    argv, out, _ = _case(tmp_path, {"D1": -0.10, "D3": 0.5}, {"D1": 0.2, "D3": -0.5})
    assert T.main(argv) == 0
    md = (out / "mesh3_table.md").read_text()
    q0 = {i: _ND20["rows"]["nodal"][i]["q0"] for i in D_NAMES}
    gap = _rows(out)[("D1", NOD)]["d_gaps"]
    assert gap["gap"]["n20"] == pytest.approx(Q20["D1"] - q0["D1"]) and gap["gap"]["n15"] == pytest.approx(Q20["D1"] - 0.10 - q0["D1"]) and gap["gap"]["n30"] == pytest.approx(Q20["D1"] + 0.2 - q0["D1"])
    assert gap["above_resolution"] == {"n15": True, "n20": True, "n30": False}                 # N15 0.47, N20 0.37, N30 0.17 pp
    d_lines = [line for line in md.split("## D1-D3")[1].splitlines() if line.startswith("| D")]
    assert len(d_lines) == 6 and all(" pp |" in line and "PASS" not in line and "RED" not in line for line in d_lines)    # nodal and CCBlade rows of D1-D3, no colour
    assert next(line for line in d_lines if line.startswith("| D1 | nodal")).endswith(f"| yes / yes / no | {NOT_SHOWN} |")     # d1 = 0.10, d2 = 0.20: DIVERGING, README 2.3-A (i)
    statement_lines = [line for line in md.split("## Rows RED")[1].split("## D1-D3")[0].splitlines() if line.startswith("| ")]
    assert statement_lines and all("PASS" not in line and " RED " not in line for line in statement_lines)    # the statement table prints no colour
    head = next(line for line in md.splitlines() if line.startswith("| id | definition | q15"))
    assert head.endswith("N20 5 % colour vs q0 (diagnostic) |")
    assert "no PASS / RED verdict" in md and "0.2 pp" in md


def test_the_header_states_the_reading_the_runs_and_the_reported_gates(tmp_path):
    gates15 = {"G1prime_flexible": {"pass": True}, "strip_torque_nodal_weights": _strip(2.0e-6), "omega_rigid": 0.0, "flex_power_over_omega_blades_torque": 8.0004e-06}
    argv, out, _ = _case(tmp_path, n15={"gates": gates15})
    assert T.main(argv) == 0
    md = (out / "mesh3_table.md").read_text()
    head = md.split("## Arithmetic")[0]
    for must in ("Three meshes", "h = 1/N", "asymptotic range is NOT proven", "N15 is a convergence point only", "never a reported value", "T69's rho rule", "unchanged", "tools/l5tw_t69_mesh.py", "1.25", "35/13"):
        assert must in head
    for run in RUNS.values():
        assert run in head
    assert head.count("/synthetic/n15-1") == 3 and head.count("/synthetic/n30-3") == 3 and head.count("/synthetic/n20-2") == 5     # N15 / N30: health new, nodal, long; N20: both health refs, health new, nodal, long
    line = next(l for l in head.splitlines() if "Strip identity" in l and "N15" in l)
    assert "FAILED against the pre-set 1e-9" in line and "2.000e-06" in line and "recorded, not pre-set" in line
    line = next(l for l in head.splitlines() if "omega" in l and "N15" in l)
    assert "recorded, no pre-set limit" in line and "8.000e-06" in line
    for side in ("N20", "N30"):
        assert any("Strip identity" in l and side in l for l in head.splitlines()) and any("omega" in l and side in l for l in head.splitlines())
    doc = json.loads((out / "mesh3_table.json").read_text())
    assert doc["reported_gates"]["n15"]["strip_torque_nodal_weights"]["max_rel"] == 2.0e-6 and doc["rule"]["n15"] == "convergence point only" and set(doc["runs"]) >= {"n15_nodal", "n20_long", "n30_long", "health_n15_new", "health_n30_ref"}
    assert doc["gates"]["nodal_failed_gates"] == {"n15": [], "n20": [], "n30": []}


# ------------------------------------------------------------------------------------------------------------
# exit 3: a run NOT HEALTHY (read FIRST, before any table), N15, N20 and N30 alike (README 2.3-A iv)
# ------------------------------------------------------------------------------------------------------------
UNHEALTHY = [{"windows_expected": 6000, "verdict": {"healthy": False, "converged": 10}, "new": {"run": "x"}, "ref": {"run": "y"}}, {"windows_expected": 1000, "verdict": {"healthy": True}}, {"verdict": {"healthy": True}}]


@pytest.mark.parametrize("side", ["n15", "n20", "n30"])
@pytest.mark.parametrize("health", UNHEALTHY)
def test_a_not_healthy_run_exits_3_names_its_side_and_writes_nothing(tmp_path, side, health, capsys):
    argv, out, _ = _case(tmp_path, **{side: {"health": health}})
    out.mkdir()
    (out / "mesh3_table.md").write_text("stale")
    (out / "mesh3_table.json").write_text("{}")
    assert T.main(argv) == 3
    err = capsys.readouterr().err
    assert "NOT HEALTHY" in err and side.upper() in err and "three-mesh" in err
    _nothing_written(out)


@pytest.mark.parametrize("side", ["n15", "n20", "n30"])
def test_the_health_check_runs_before_any_table_is_loaded_and_an_absent_health_file_is_exit_3(tmp_path, side, capsys):
    argv, out, p = _case(tmp_path)
    for s in ("n15", "n20", "n30"):
        p[s]["rb"].unlink()
        p[s]["nd"].unlink()
    p[side]["health"].unlink()
    assert T.main(argv) == 3
    err = capsys.readouterr().err
    assert "NOT HEALTHY" in err and "cannot be read" in err and side.upper() in err
    _nothing_written(out)


def test_an_unhealthy_n15_refuses_the_whole_table_even_if_n30_and_the_tables_are_fine(tmp_path):
    argv, out, _ = _case(tmp_path, n15={"health": UNHEALTHY[0]})
    assert T.main(argv) == 3
    _nothing_written(out)


@pytest.mark.parametrize("side", ["n15", "n20", "n30"])
@pytest.mark.parametrize("drop", ["new", "ref"])
def test_a_health_file_without_its_run_exits_3_before_the_tables_are_loaded(tmp_path, side, drop, capsys):
    argv, out, p = _case(tmp_path)
    d = json.loads(p[side]["health"].read_text())
    del d[drop]["run"]
    p[side]["health"].write_text(json.dumps(d))
    for s in ("n15", "n20", "n30"):
        p[s]["nd"].unlink()
    assert T.main(argv) == 3
    assert f"{drop}.run" in capsys.readouterr().err
    _nothing_written(out)


@pytest.mark.parametrize("side", ["n15", "n20", "n30"])
def test_a_health_run_that_is_not_the_tables_run_exits_3(tmp_path, side, capsys):
    argv, out, _ = _case(tmp_path, **{side: {"h_new": "/synthetic/other-9"}})
    assert T.main(argv) == 3
    err = capsys.readouterr().err
    assert "/synthetic/other-9" in err and side.upper() in err
    _nothing_written(out)


@pytest.mark.parametrize("side", ["n15", "n30"])
def test_the_health_reference_of_n15_and_n30_must_be_the_n20_run_of_the_tables(tmp_path, side, capsys):
    argv, out, _ = _case(tmp_path, **{side: {"h_ref": "/synthetic/other-9"}})
    assert T.main(argv) == 3
    err = capsys.readouterr().err
    assert "/synthetic/other-9" in err and side.upper() in err and "ref.run" in err
    _nothing_written(out)


def test_the_n20_health_reference_is_recorded_and_is_not_required_to_be_the_n20_run(tmp_path):
    argv, out, _ = _case(tmp_path, n20={"h_ref": "/synthetic/other-9"})       # the N20 run is itself the reference of the other two: its own reference is another run
    assert T.main(argv) == 0
    runs = json.loads((out / "mesh3_table.json").read_text())["runs"]
    assert runs["health_n20_new"] == RUNS["n20"] and runs["health_n20_ref"] == "/synthetic/other-9" and runs["health_n15_ref"] == RUNS["n20"]
    gates = json.loads((out / "mesh3_table.json").read_text())["gates"]
    assert set(gates["health"]) == {"n15", "n20", "n30"}
    line = next(x for x in (out / "mesh3_table.md").read_text().splitlines() if x.startswith("* N20: health"))
    assert "/synthetic/other-9" in line and "N15 / N30" in line and "reference" in line


def test_an_unhealthy_n20_refuses_the_whole_table_even_if_n15_n30_and_the_tables_are_fine(tmp_path):
    argv, out, _ = _case(tmp_path, n20={"health": UNHEALTHY[0]})
    assert T.main(argv) == 3
    _nothing_written(out)


# ------------------------------------------------------------------------------------------------------------
# exit 4: gates of EACH side, runs and files, row sets
# ------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("side", ["n15", "n20", "n30"])
def test_a_wrong_mesh_count_on_any_side_exits_4_and_writes_nothing(tmp_path, side, capsys):
    other = {"n15": (33091, 33138), "n20": (19803, 19843), "n30": (33091, 33138)}[side]
    argv, out, _ = _case(tmp_path, **{side: {"rigid": other}})
    out.mkdir()
    (out / "mesh3_table.md").write_text("stale")
    assert T.main(argv) == 4
    assert "gate failed" in capsys.readouterr().err
    _nothing_written(out)


@pytest.mark.parametrize("side", ["n15", "n20", "n30"])
def test_an_absent_rigid_file_fails_the_mesh_gate(tmp_path, side):
    argv, out, p = _case(tmp_path)
    p[side]["rigid"].unlink()
    assert T.main(argv) == 4
    _nothing_written(out)


@pytest.mark.parametrize("side", ["n15", "n20", "n30"])
def test_a_ccblade_column_that_differs_from_the_long_read_on_any_side_exits_4(tmp_path, side):
    argv, out, _ = _case(tmp_path, **{side: {"ccb_off": 1e-6}})
    assert T.main(argv) == 4
    _nothing_written(out)


@pytest.mark.parametrize("side", ["n15", "n20", "n30"])
def test_a_failed_nodal_gate_on_any_side_exits_4(tmp_path, side, capsys):
    argv, out, _ = _case(tmp_path, **{side: {"gates": {"G1prime_flexible": {"pass": False}}}})
    assert T.main(argv) == 4
    assert "G1prime_flexible" in capsys.readouterr().err
    _nothing_written(out)


@pytest.mark.parametrize("side", ["n15", "n20", "n30"])
def test_a_nodal_table_with_no_gates_on_any_side_exits_4(tmp_path, side, capsys):
    argv, out, _ = _case(tmp_path, **{side: {"no_gates_key": True}})
    assert T.main(argv) == 4
    assert "gates absent" in capsys.readouterr().err
    _nothing_written(out)


@pytest.mark.parametrize("side", ["n15", "n20", "n30"])
def test_a_strip_identity_failure_is_reported_and_does_not_refuse(tmp_path, side):
    gates = {"G1prime_flexible": {"pass": True}, "strip_torque_nodal_weights": _strip(2.0e-6), "omega_rigid": 0.0, "flex_power_over_omega_blades_torque": 8.0e-6}
    argv, out, _ = _case(tmp_path, **{side: {"gates": gates}})
    assert T.main(argv) == 0
    line = next(l for l in (out / "mesh3_table.md").read_text().splitlines() if "Strip identity" in l and side.upper() in l)
    assert "FAILED against the pre-set 1e-9" in line
    assert json.loads((out / "mesh3_table.json").read_text())["gates"]["nodal_failed_gates"][side] == []


@pytest.mark.parametrize("side", ["n15", "n20", "n30"])
def test_a_long_read_of_another_run_than_the_nodal_table_exits_4(tmp_path, side, capsys):
    argv, out, _ = _case(tmp_path, **{side: {"long_run": "/synthetic/other-9"}})
    assert T.main(argv) == 4
    err = capsys.readouterr().err
    assert "/synthetic/other-9" in err and RUNS[side] in err
    _nothing_written(out)


@pytest.mark.parametrize("side", ["n15", "n20", "n30"])
def test_a_long_read_or_nodal_table_that_records_no_run_exits_4(tmp_path, side):
    argv, out, p = _case(tmp_path)
    p[side]["rb"].parent.parent.joinpath("report.json").unlink()
    assert T.main(argv) == 4
    _nothing_written(out)
    d = json.loads(p[side]["nd"].read_text())
    (p[side]["rb"].parent.parent / "report.json").write_text(json.dumps({"base": {"runs": {"n20": {"run_dir": RUNS[side]}}}}))
    del d["run"]
    p[side]["nd"].write_text(json.dumps(d))
    assert T.main(argv) == 4
    _nothing_written(out)


@pytest.mark.parametrize("victim, copied", [("n15", "n20"), ("n30", "n15"), ("n30", "n20")])
def test_two_sides_that_are_the_same_run_exit_4_naming_it(tmp_path, victim, copied, capsys):
    argv, out, _ = _case(tmp_path, **{victim: {"run": RUNS[copied]}})     # long read and health follow the table: every other check agrees
    assert T.main(argv) == 4
    err = capsys.readouterr().err
    assert "same run" in err and RUNS[copied] in err
    _nothing_written(out)


@pytest.mark.parametrize("a, b", [("n15", "n20"), ("n15", "n30"), ("n20", "n30")])
def test_two_sides_reading_the_same_table_file_exit_4(tmp_path, a, b):
    argv, out, p = _case(tmp_path)
    argv[argv.index(f"--{b}-rebase") + 1] = str(p[a]["rb"])
    assert T.main(argv) == 4
    _nothing_written(out)


@pytest.mark.parametrize("side", ["n15", "n20", "n30"])
def test_an_absent_table_exits_4(tmp_path, side):
    argv, out, p = _case(tmp_path)
    p[side]["nd"].unlink()
    assert T.main(argv) == 4
    _nothing_written(out)


@pytest.mark.parametrize("side", ["n15", "n20", "n30"])
def test_a_row_missing_from_one_table_exits_4_with_the_row_and_writes_nothing(tmp_path, side, capsys):
    argv, out, p = _case(tmp_path)
    d = json.loads(p[side]["rb"].read_text())
    d["rows"] = [r for r in d["rows"] if r["id"] != "F1"]
    p[side]["rb"].write_text(json.dumps(d))
    assert T.main(argv) == 4
    assert "F1" in capsys.readouterr().err
    _nothing_written(out)


def test_a_reference_that_differs_between_the_tables_exits_4(tmp_path, capsys):
    argv, out, p = _case(tmp_path)
    d = json.loads(p["n15"]["rb"].read_text())
    row = next(r for r in d["rows"] if r["id"] == "F1")
    row["q0"] *= 1.001
    p["n15"]["rb"].write_text(json.dumps(d))
    assert T.main(argv) == 4
    assert "q0 reference differs" in capsys.readouterr().err
    _nothing_written(out)


def test_the_defaults_are_the_readme_paths():
    L5 = REPO / "logs/l5_twoway"
    assert vars(T.parser().parse_args([])) == {
        "n15_rebase": L5 / "t70/long/rebase/table.json", "n15_nodal": L5 / "t70/nodal/table.json", "n15_health": L5 / "t70/health.json", "n15_rigid": L5 / "t70/rigid_cone_N15_t70.json",
        "n20_rebase": L5 / "t64/long/rebase/table.json", "n20_nodal": L5 / "t65/table.json", "n20_health": L5 / "t64/health60.json", "n20_rigid": L5 / "t23/rigid_cone_N20_t23.json",
        "n30_rebase": L5 / "t69/long/rebase/table.json", "n30_nodal": L5 / "t69/nodal/table.json", "n30_health": L5 / "t69/health.json", "n30_rigid": L5 / "t69/rigid_cone_N30_t69.json",
        "out": L5 / "t70"}
