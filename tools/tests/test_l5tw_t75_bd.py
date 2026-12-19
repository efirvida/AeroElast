"""L5 T75 (logs/l5_twoway/t75/README.md 0.1, 1): the BeamDyn case plan and the scale-safe wrench gate of ``tools/l5tw_t75_bd.py`` (the BeamDyn runs themselves are verified by G-R1, G-L2, G-N1, G-F1)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t75_bd as T  # noqa: E402


def test_plan_covers_the_production_scales_the_components_and_the_unit_loads_in_both_states():
    plan = T.plan()
    labels = [p["label"] for p in plan]
    assert len(labels) == len(set(labels)) == 20
    prod = {p["scale"] for p in plan if p["state"] == "rot" and p["field"] == "prod"}
    assert prod == {0.005, 0.01, 1.0, -1.0, -0.5, 0.5, 1.5}
    assert [p["scale"] for p in plan if p["field"] != "prod"] == [0.01] * 12
    assert {(p["state"], p["field"]) for p in plan if p["field"] in ("gx", "gy", "gz", "uflap", "uedge", "utors")} == {(s, f) for s in ("rot", "parked") for f in ("gx", "gy", "gz", "uflap", "uedge", "utors")}
    assert ("parked", "prod", 0.01) in {(p["state"], p["field"], p["scale"]) for p in plan}
    assert "rot/prod/s-0.5" in labels and "parked/uedge/s0.01" in labels


def test_case_name_is_a_safe_directory_name():
    assert T.case_name("rot/prod/s-0.5") == "rot_prod_sm0p5"
    assert T.case_name("parked/uedge/s0.01") == "parked_uedge_s0p01"


def test_wrench_gate_scales_by_the_larger_of_force_and_moment_over_the_lever():
    f, m = np.array([1.0e5, 0.0, 0.0]), np.array([0.0, 1.0e7, 0.0])
    ok = T.wrench_gate(f + np.array([1e-5, 0.0, 0.0]), m + np.array([0.0, 1.0, 0.0]), f, m, lever=117.0)
    assert ok["pass"] is True
    # a pure torque has no force to be relative to: the force error is relative to |M| / lever
    torque = np.array([0.0, 0.0, 1.0e6])
    ok2 = T.wrench_gate(np.array([1e-6, 0.0, 0.0]), torque, np.zeros(3), torque, lever=117.0)
    assert ok2["pass"] is True and ok2["force_rel"] == pytest.approx(1e-6 / (1.0e6 / 117.0))
    bad = T.wrench_gate(np.array([1.0, 0.0, 0.0]), torque, np.zeros(3), torque, lever=117.0)
    assert bad["pass"] is False
    bad_m = T.wrench_gate(f, m * 1.01, f, m, lever=117.0)
    assert bad_m["pass"] is False  # 1 % of the moment against the 5e-3 limit


def test_total_signed_is_t53s_total_for_positive_scales_and_extends_to_negative_ones():
    import l5tw_t53_bd as B

    base = {"flap": np.array([0.0, 1.0, 1.1]), "edge": np.array([0.0, -0.05, -0.06])}
    loaded = {"flap": np.array([0.0, 1.5, 2.0]), "edge": np.array([0.0, -0.1, -0.2])}
    for s in (0.01, 0.5, 1.5):
        got = T.total_signed(base, loaded, s)
        ref = B.total(base, loaded, s)
        assert all(np.array_equal(got[k], ref[k]) for k in base)
    neg = T.total_signed(base, loaded, -1.0)
    assert neg["flap"] == pytest.approx(base["flap"] - (loaded["flap"] - base["flap"]))  # the response to the reversed load, per unit of the reversed load
    with pytest.raises(ValueError, match="zero"):
        T.total_signed(base, loaded, 0.0)
