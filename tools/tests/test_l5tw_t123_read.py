"""T123 read stage: profile assembly, verdict aggregation, mode picking, floor words."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t123 as T
import l5tw_t123_read as R


def test_height_set_is_the_preset_one():
    ref_r = np.r_[np.linspace(5, 118.582, 49), 119.2, 119.8, 120.4, 120.97]
    ref_r[36:48] = 89.929 + 2.3877 * np.arange(12)
    H = R.heights(ref_r)
    assert len(H["grid"]) == 57 and H["grid"][0] == 85.0 and H["grid"][-1] == 113.0
    assert list(H["strips"]) == list(range(36, 48))


def test_profile_takes_the_increment_from_its_own_reference():
    ref_r = np.linspace(4, 120.97, 53)
    strips = 0.1 * ref_r
    p = R.profile(ref_r, strips, np.array([90.0]), np.array([0.1 * (90.0 + 3.97)]), [40])
    z0 = 0.25 * 117.0
    assert p["values"][0] == pytest.approx(0.1 * (90.0 - z0))
    assert p["values"][1] == pytest.approx(0.1 * (ref_r[40] - 3.97 - z0))
    assert p["names"][-3:] == ["0.6 R", "0.8 R", "0.95 R"] and p["values"][-2] == pytest.approx(0.1 * (0.8 * 120.97 - 3.97 - z0))


def test_cell_takes_the_worst_height_and_the_unbroken_part():
    names = ["85.0", "85.5", "86.0", "strip 40", "0.6 R", "0.8 R", "0.95 R"]
    v = {m: np.full(7, -2.0) for m in T.MESHES}
    v["N15_S30"] = v["N15_S30"] + 0.2
    v["N40_S30"] = v["N40_S30"].copy()
    v["N40_S30"][2] = -2.3
    c = R.cell(names, np.array([85.0, 85.5, 86.0, 95.5, 68.6, 92.8, 110.9]), 3, v)
    e = c["engineering"]
    assert e["verdict"] == "NOT CONVERGED" and e["counts"] == {"ALL MESHES": 0, "FOUR FINEST": 6, "NOT CONVERGED": 1, "NOT EVALUABLE": 0}
    assert e["converged_part_m"] == [(85.0, 85.5)] and e["fails_at"] == ["86.0"]
    assert c["worst"]["name"] == "86.0" and c["max_spread_finest"] == pytest.approx(0.3)


def test_step_rule_for_mu():
    ok = R.mu_rule({"N15_S30": 0.40, "N20_S15": 0.37, "N20_S20": 0.36, "N20_S25": 0.352, "N20_S30": 0.35, "N30_S30": 0.33, "N40_S30": 0.326})
    assert ok["word"] == "CONVERGES"
    bad = R.mu_rule({"N15_S30": 0.40, "N20_S15": 0.37, "N20_S20": 0.36, "N20_S25": 0.352, "N20_S30": 0.35, "N30_S30": 0.33, "N40_S30": 0.30})
    assert bad["word"] == "DOES NOT CONVERGE" and bad["last_chord_pct"] == pytest.approx(-9.0909, abs=1e-3)


def test_pick_mode():
    modes = [{"nu": -1.2, "z_peak_m": 112.2, "region": "web"}, {"nu": -0.75, "z_peak_m": 113.1, "region": "te"}, {"nu": -0.66, "z_peak_m": 95.3, "region": "te"}, {"nu": -0.6, "z_peak_m": 95.4, "region": "te"}]
    assert R.pick(modes, 94, 97, ("te",)) == [2, 3] and R.pick(modes, 112.3, 118, ("te", "noweb"))[:1] == [1]


def test_replacement_rule():
    a = {"labels": ["FOUR FINEST"] * 3, "max": 0.04}
    assert R.can_replace({"labels": ["FOUR FINEST"] * 3, "max": 0.049}, a) and not R.can_replace({"labels": ["FOUR FINEST"] * 3, "max": 0.051}, a)
    assert not R.can_replace({"labels": ["FOUR FINEST", "NOT CONVERGED", "FOUR FINEST"], "max": 0.04}, a)
