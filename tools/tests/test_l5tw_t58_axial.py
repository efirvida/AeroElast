"""L5 T58: pure helpers of ``tools/l5tw_t58_axial.py`` (pre-set reading of the follower axial resultant, the key-off bookkeeping gate, the strip-level direction check, node matching)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t58_axial as K  # noqa: E402

OF = {"Fxr": 724.01, "Fyr": -98.50, "Fzr": -83.65}  # kN, OpenFAST RootApplied R0
OFF = {"Fxr": 738.12, "Fyr": -96.72, "Fzr": 36.42}


def test_reading_met_when_axial_within_10_kN_of_openfast_and_flap_edge_within_1_percent_of_key_off():
    on = {"Fxr": 735.0, "Fyr": -96.0, "Fzr": -79.1}
    r = K.reading(OFF, on, OF)
    assert r["met"] is True and r["axial_in_band"] and r["fxr_ok"] and r["fyr_ok"]


@pytest.mark.parametrize("fzr", [-93.7, -73.5, 36.0])  # outside OpenFAST -83.65 +- 10 kN
def test_reading_missed_outside_the_axial_band_edges_included_in_the_band_only(fzr):
    r = K.reading(OFF, {"Fxr": 738.0, "Fyr": -96.7, "Fzr": fzr}, OF)
    assert r["met"] is False and r["axial_in_band"] is False


def test_reading_band_edges_are_inside():
    for fzr in (OF["Fzr"] - 10.0 + 1e-9, OF["Fzr"] + 10.0 - 1e-9):  # OpenFAST's stored -83.65 kN; the README's "-83.6" is the same number rounded
        assert K.reading(OFF, {"Fxr": 738.0, "Fyr": -96.7, "Fzr": fzr}, OF)["axial_in_band"] is True


def test_reading_missed_when_flap_or_edge_moves_more_than_1_percent_of_key_off():
    base = {"Fxr": 738.12, "Fyr": -96.72, "Fzr": -83.0}
    assert K.reading(OFF, {**base, "Fxr": 738.12 * 1.0101}, OF)["met"] is False
    assert K.reading(OFF, {**base, "Fyr": -96.72 * 1.0101}, OF)["met"] is False
    assert K.reading(OFF, {**base, "Fxr": 738.12 * 1.0099}, OF)["met"] is True


def test_gate_off_compares_the_offline_key_off_resultant_with_the_stored_one():
    assert K.gate_off(OFF, OFF)["pass"] is True
    assert K.gate_off({**OFF, "Fzr": 36.42 + 3.1}, OFF)["pass"] is False
    assert K.gate_off({**OFF, "Fxr": 738.12 * 1.011}, OFF)["pass"] is False
    assert K.gate_off({**OFF, "Fyr": -96.72 * 1.011}, OFF)["pass"] is False


def test_strip_angle_check_is_the_deviation_of_atan2_minus_fz_fx_from_the_strip_angle():
    a = np.radians([-2.0, 0.0, 3.0, 5.0])
    fx = np.array([1000.0, 900.0, 800.0, 10.0])  # the last strip is below 5 % of the largest: not judged
    fz = -fx * np.tan(a)
    ok = K.strip_angle_check(fx, fz, a)
    assert ok["n_judged"] == 3 and ok["max_deg"] < 1e-12 and ok["pass"] is True
    bad = K.strip_angle_check(fx, fz + np.array([0.0, 0.0, 800.0 * np.tan(np.radians(0.2)), 0.0]), a)
    assert bad["max_deg"] == pytest.approx(0.2, abs=1e-3) and bad["pass"] is False


def test_match_nodes_returns_the_index_of_each_participant_node_and_refuses_a_far_one():
    X = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 3.0]])
    part = X[[2, 0, 3]]
    np.testing.assert_array_equal(K.match_nodes(part, X, 1e-9), [2, 0, 3])
    with pytest.raises(SystemExit):
        K.match_nodes(part + np.array([0.0, 0.0, 1e-3]), X, 1e-9)


def test_scatter_puts_the_participant_rows_on_the_matched_nodes_and_zero_elsewhere():
    F = np.arange(9.0).reshape(3, 3)
    out = K.scatter(F, np.array([2, 0, 3]), 5)
    np.testing.assert_array_equal(out[[2, 0, 3]], F)
    assert not out[[1, 4]].any()
