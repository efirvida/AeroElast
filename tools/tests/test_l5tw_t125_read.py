"""T125 read stage: the unbroken range, the pre-set cell, the mode rule."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t123 as T
import l5tw_t125_read as R

Z = np.array([85.0, 85.5, 86.0, 86.5])


def test_unbroken_range_ends_at_the_first_failure():
    r = R.unbroken(Z, [0.01, 0.05, 0.06, 0.01], 0.05)
    assert r == {"to": 85.5, "first_fail": 86.0, "n_pass": 3, "n": 4}


def test_unbroken_range_none_all_and_nan():
    assert R.unbroken(Z, [0.2, 0.0, 0.0, 0.0], 0.05)["to"] is None
    assert R.unbroken(Z, [0.0] * 4, 0.05) == {"to": 86.5, "first_fail": None, "n_pass": 4, "n": 4}
    assert R.unbroken(Z, [0.0, np.nan, 0.0, 0.0], 0.05)["first_fail"] == 85.5  # no read is not a pass


def test_unbroken_range_takes_a_band_per_height_and_sorts():
    assert R.unbroken(Z[::-1], [0.01, 0.03, 0.02, 0.02], np.array([0.01, 0.01, 0.02, 0.02]))["to"] == 85.5  # 86.0 fails its own band


def names_z():
    return ["85.0", "85.5", "86.0", "strip 40", "0.6 R", "0.8 R", "0.95 R"], np.array([85.0, 85.5, 86.0, 85.7, 68.6, 92.8, 110.9])


def test_cell_reports_both_mesh_sets_both_bands_and_strips():
    names, z = names_z()
    v = {m: np.full(7, -2.0) for m in T.MESHES}
    v["N15_S30"] = v["N15_S30"] + np.array([0, 0.2, 0, 0, 0, 0, 0])  # breaks only the seven-mesh range
    v["N40_S30"] = v["N40_S30"] - np.array([0, 0, 0.03, 0.06, 0, 0, 0])  # 0.03: strict fails, engineering passes; strip fails both
    c = R.cell(names, z, 3, v)
    r = c["range"]
    assert r["engineering"]["seven"]["to"] == 85.0 and r["engineering"]["four"]["to"] == 86.0
    assert r["strict"]["four"]["to"] == 85.5 and r["strict"]["seven"]["to"] == 85.0
    assert r["engineering"]["four_with_strips"]["to"] == 85.5 and r["engineering"]["four_with_strips"]["first_fail"] == 85.7
    assert c["worst_four"]["name"] == "strip 40" and c["worst_four"]["value"] == pytest.approx(0.06)
    assert c["engineering"]["verdict"] == "NOT CONVERGED"


def test_cell_with_a_height_without_read():
    names, z = names_z()
    v = {m: np.full(7, -2.0) for m in T.MESHES}
    v["N15_S30"] = v["N15_S30"].copy()
    v["N15_S30"][2] = np.nan
    c = R.cell(names, z, 3, v)
    assert c["engineering"]["labels"][2] == "NOT EVALUABLE" and c["range"]["engineering"]["seven"]["to"] == 85.5
    assert c["range"]["engineering"]["four"]["to"] == 86.0  # the four finest all have a value there
    assert c["worst_four"]["value"] == 0.0 and np.isfinite(c["worst_seven"]["value"])


def test_panel_mode_word():
    m = [{"nu": -1.2, "z_peak_m": 112.2, "region": "web"}, {"nu": -0.6, "z_peak_m": 103.0, "region": "te"}, {"nu": -0.5, "z_peak_m": 95.3, "region": "te"}]
    assert R.panel_mode(m) == {"word": "PRESENT", "mu": 0.5, "z": 95.3, "highest_mu_computed": 0.5}
    assert R.panel_mode(m[:2]) == {"word": "GONE", "mu": None, "z": None, "highest_mu_computed": 0.4}


def test_largest_part_names_the_wall_with_the_largest_spread():
    s = {m: {"box": 0.0, "cap": 0.0, "te_suction": 0.0, "te_pressure": 0.0, "le": 0.0, "total": 0.0} for m in T.MESHES}
    s["N40_S30"]["te_suction"], s["N40_S30"]["total"] = 0.3, 0.3
    s["N15_S30"]["le"] = 0.5
    p = R.part_spread(s)
    assert p["four"]["largest"] == "te_suction" and p["four"]["te_suction"] == pytest.approx(0.3) and p["seven"]["largest"] == "le"
