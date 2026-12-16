"""L5 two-way T53: the builders of ``tools/l5tw_t53_table.py`` (README A.3 - A.5) on synthetic inputs; the files of the real run are read only by ``cmd_table``."""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t53_table as T  # noqa: E402


def test_hw3a_judges_every_read_against_the_f2_of_its_own_field_and_confirms_only_when_all_are_inside():
    reads = {"a": {"box": -3.30, "te": -3.20}, "b": {"box": -3.33, "te": -3.22}}
    f2 = {"a": -3.32, "b": -3.34}
    out = T.hw3a(reads, f2, 0.04)
    assert (
        out["box"]["a"]["inside"] and out["box"]["b"]["inside"] and out["box"]["confirmed"] is True
    )
    assert out["te"]["a"]["D"] == pytest.approx(0.12) and not out["te"]["a"]["inside"]
    assert out["te"]["confirmed"] is False


def test_hw3a_nan_read_is_not_confirmed():
    out = T.hw3a({"a": {"x": float("nan")}}, {"a": -3.3}, 0.04)
    assert out["x"]["confirmed"] is False


def test_chain_with_phase_closes_to_the_s5_gap_exactly():
    out = T.chain_with_phase(
        production_s5=-4.2889,
        production_reread=-4.2878,
        read=-3.3086,
        f2=-3.3413,
        f3=-3.7880,
        f3_ad=-3.7567,
        q0=-3.6706,
    )
    gap = -4.2889 - (-3.6706)
    assert out["gap_s5"] == pytest.approx(gap)
    assert sum(out["terms"].values()) == pytest.approx(gap, abs=1e-12)
    assert out["terms"]["phase"] == pytest.approx(-4.2889 + 4.2878)
    assert out["terms"]["read"] == pytest.approx(-4.2878 + 3.3086)
    assert out["terms"]["nonlinearity"] == pytest.approx(-3.3413 + 3.7880)
    assert out["terms"]["closure"] == pytest.approx(-3.7567 + 3.6706)
    assert out["sum_check"] == pytest.approx(0.0, abs=1e-12)
    assert out["pct_of_ref"]["nonlinearity"] == pytest.approx(100 * 0.4467 / 3.6706)


def test_s5_rows_use_the_table_sign_convention_and_the_5_percent_band():
    rows = T.s5_rows({"production": -4.28891, "box": -3.30856, "near": -3.60}, {"q0": -3.67061})
    assert rows["production"]["q0"]["err_pct"] == pytest.approx(16.845, abs=1e-3)
    assert rows["production"]["q0"]["verdict"] == "RED"
    assert rows["box"]["q0"]["err_pct"] == pytest.approx(-9.86, abs=0.01)
    assert rows["box"]["q0"]["verdict"] == "RED"
    assert rows["near"]["q0"]["verdict"] == "PASS"


def test_nl_block_differences_and_share_in_both_definitions():
    cases = {
        "f_all_nl": {"stations": {"0.95": {"rdzr": -3.78, "tangent": -3.88}}},
        "f_all_lin": {"stations": {"0.95": {"rdzr": -3.33, "tangent": -3.44}}},
    }
    out = T.nl_block(cases, "f")
    assert out["D_rdzr"] == pytest.approx(-0.45)
    assert out["D_tangent"] == pytest.approx(-0.44)
    assert out["share"] == pytest.approx(0.44 / 0.45)
    assert out["share_class"] == "own_axis"
    assert out["reading"]["status"] == "model_difference"
    assert out["context_rdzr_minus_tangent_nl"] == pytest.approx(0.10)


def test_sweep_block_recovers_the_exponent_of_a_known_law():
    s = [1.0, 0.75, 0.5, 0.25]
    lin = -3.3
    cases = {
        "f_all_lin": {"stations": {"0.95": {"rdzr": lin, "tangent": lin}}},
        "f_all_nl": {"stations": {"0.95": {"rdzr": lin - 0.5, "tangent": lin - 0.5}}},
    }
    for x in s[1:]:
        cases[f"f_all_nl_s{x:g}"] = {
            "stations": {"0.95": {"rdzr": lin - 0.5 * x, "tangent": lin - 0.5 * x}}
        }
    out = T.sweep_block(cases, "f")
    assert out["exponent_rdzr"] == pytest.approx(1.0)
    assert out["class_rdzr"] == "quadratic"
    assert out["D_rdzr"][0.5] == pytest.approx(-0.25)


def test_component_matrix_lists_singles_pairs_and_the_remainder():
    names = {1: "Fx", 2: "Fy"}
    cases = {}
    d = {(1,): -0.2, (2,): -0.1, (1, 2): -0.6}
    for cols, v in d.items():
        key = "c" + "".join(map(str, cols))
        cases[f"f_{key}_nl"] = {"stations": {"0.95": {"rdzr": -3.0 + v, "tangent": 0.0}}}
        cases[f"f_{key}_lin"] = {"stations": {"0.95": {"rdzr": -3.0, "tangent": 0.0}}}
    out = T.component_block(cases, "f", -0.9, names)
    assert out["single"]["Fx"] == pytest.approx(-0.2)
    assert out["pair"]["Fx+Fy"]["D"] == pytest.approx(-0.6)
    assert out["pair"]["Fx+Fy"]["interaction"] == pytest.approx(-0.3)
    assert out["sum_singles"] == pytest.approx(-0.3)
    assert out["sum_pair_interactions"] == pytest.approx(-0.3)
    assert out["remainder"] == pytest.approx(-0.9 + 0.3 + 0.3)
    assert out["largest_interaction"] == "Fx+Fy"


def test_group_block_uses_the_nl_minus_lin_of_each_group_and_the_cross_term():
    cases = {}
    for g, v in {"flap": 0.37, "edge": 0.0, "rest": 0.0}.items():
        cases[f"f_{g}_nl"] = {"stations": {"0.95": {"rdzr": -2.0 + v, "tangent": 0.0}}}
        cases[f"f_{g}_lin"] = {"stations": {"0.95": {"rdzr": -2.0, "tangent": 0.0}}}
    out = T.group_block(cases, "f", -0.45)
    assert out["D"]["flap"] == pytest.approx(0.37)
    assert out["split"]["cross"] == pytest.approx(-0.82)
    assert out["split"]["interaction"] is True


def test_build_block_reports_heights_for_both_definitions():
    z = np.array([0.0, 50.0, 100.0, 117.0])
    prof_nl = {
        "rdzr": np.array([0.0, -1.0, -3.0, -4.0]),
        "tangent": np.array([0.0, -1.0, -3.0, -4.0]),
    }
    prof_lin = {
        "rdzr": np.array([0.0, -1.0, -2.0, -2.5]),
        "tangent": np.array([0.0, -1.0, -2.0, -2.5]),
    }
    out = T.build_block(z, prof_nl, prof_lin, 100.0)
    assert out["rdzr"][0.5] == pytest.approx(75.0)
    assert math.isfinite(out["tangent"][0.9])
