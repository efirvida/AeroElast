"""L5 T63 follow-up: helpers of ``tools/l5tw_t63_rigid.py`` (CCBlade rule split ds / dr / end rule, the four delta tables, rigid-twin means)."""

import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t63_rigid as K  # noqa: E402


def _blade(n=12, slope=0.0, precone_deg=0.0, rhub=3.0, length=60.0):
    r = np.linspace(rhub + 1.0, rhub + length - 1.0, n)
    rtip = rhub + length
    curve = slope * (r - rhub)
    return {"r": r, "precurve": curve, "presweep": np.zeros(n), "precone": np.radians(precone_deg), "rhub": rhub, "rtip": rtip, "precurvetip": slope * (rtip - rhub), "presweeptip": 0.0}


def test_rule_set_without_curvature_the_length_part_vanishes_and_the_midpoint_rule_differs_only_at_the_ends():
    b = _blade()
    Np, Tp = np.full(12, 100.0), np.full(12, 30.0)
    dr = np.full(12, b["r"][1] - b["r"][0])
    rs = K.rule_set(Np, Tp, b, dr)
    for q in ("T", "Q", "M"):
        assert rs["B"][q] == pytest.approx(rs["A"][q], rel=1e-12)  # ds == dr on a straight blade: B is A
    split = K.rule_split(rs)
    assert split["T"]["pure_length"] == pytest.approx(0.0, abs=1e-12)
    assert split["T"]["end_rule"] == pytest.approx(rs["C"]["T"] / rs["B"]["T"] - 1.0)  # only the end rule is left


def test_rule_set_uniform_slope_gives_the_length_factor_one_over_sqrt_1_plus_slope_squared():
    c = 0.1
    b = _blade(slope=c)
    Np, Tp = np.full(12, 100.0), np.full(12, 30.0)
    dr = np.full(12, b["r"][1] - b["r"][0])
    rs = K.rule_set(Np, Tp, b, dr)
    for q in ("T", "Q", "M"):
        assert rs["B"][q] / rs["A"][q] == pytest.approx(1.0 / np.sqrt(1.0 + c * c), rel=1e-12)
    assert K.rule_split(rs)["T"]["pure_length"] == pytest.approx(1.0 - 1.0 / np.sqrt(1.0 + c * c), rel=1e-12)


def test_rule_split_arithmetic():
    rs = {"A": {"T": 100.0, "Q": 10.0, "M": 5.0}, "B": {"T": 99.0, "Q": 9.9, "M": 4.95}, "C": {"T": 99.5, "Q": 9.89, "M": 4.9}}
    s = K.rule_split(rs)
    assert s["T"]["pure_length"] == pytest.approx(0.01) and s["T"]["end_rule"] == pytest.approx(99.5 / 99.0 - 1.0) and s["T"]["net"] == pytest.approx(-0.005)
    assert s["Q"]["net"] == pytest.approx(-0.011)


def test_delta_pp_is_percent_of_the_rigid_value():
    assert K.delta_pp(97.0, 100.0) == pytest.approx(-3.0)
    assert K.delta_pp(2.2262, 2.488962) == pytest.approx(100 * (2.2262 - 2.488962) / 2.488962)


def test_verdict_row_relative_gap_and_colour_against_the_three_references():
    r = K.verdict_row(ours=-3.667, stored=-2.717, q0=-3.96, loose=-3.961)
    assert r["rel_stored"] == pytest.approx(100 * (-3.667 / -2.717 - 1.0)) and r["verdict_stored"] == "RED"
    assert r["rel_q0"] == pytest.approx(100 * (-3.667 / -3.96 - 1.0)) and r["verdict_q0"] == "RED"  # -7.4 %
    assert r["gap_stored"] == pytest.approx(-0.95) and r["gap_q0"] == pytest.approx(0.293)
    ok = K.verdict_row(ours=-3.9, stored=-3.96, q0=-3.96, loose=-3.96)
    assert ok["verdict_stored"] == "PASS" and ok["verdict_q0"] == "PASS"  # -1.5 %


def test_four_tables_build_each_definition_from_its_own_flexible_and_rigid_values():
    flex = {"ccb": {"torque": 19.2, "thrust": 2.22}, "nodal": {"torque": 18.9, "thrust": 2.21}}
    rigid = {"ccb": {"torque": 20.0, "thrust": 2.49}, "nodal": {"torque": 19.9, "thrust": 2.48}}
    ref = {"delta_power": {"stored": -2.7, "q0": -3.9, "loose": -3.9}, "delta_torque": {"stored": -2.7, "q0": -3.9, "loose": -3.9}, "delta_thrust": {"stored": -11.7, "q0": -12.2, "loose": -12.2}}
    t = K.delta_tables(flex, rigid, ref)
    assert t["ccb"]["D2"]["ours"] == pytest.approx(100 * (19.2 - 20.0) / 20.0)
    assert t["nodal"]["D2"]["ours"] == pytest.approx(100 * (18.9 - 19.9) / 19.9)
    assert t["nodal"]["D3"]["ours"] == pytest.approx(100 * (2.21 - 2.48) / 2.48)
    assert t["ccb"]["D1"]["ours"] == t["ccb"]["D2"]["ours"]  # power = torque x the same omega


def test_azimuth_mean_times_blades_for_the_rotor_equivalent():
    per_az = [{"torque": 10.0, "thrust": 1.0}, {"torque": 20.0, "thrust": 3.0}]
    m = K.rotor_equivalent(per_az, n_blades=3)
    assert m["torque"] == pytest.approx(45.0) and m["thrust"] == pytest.approx(6.0)
