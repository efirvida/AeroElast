"""L5 T68 (odd/tasks/l5-two-way.md S5 S11): B2 of logs/l5_twoway/t68/README.md, the spanwise profiles of ours against OpenFAST on stations of r/R (hub datum).

Pure helpers of ``tools/l5tw_t68_profiles.py``: the station read of a strip series with undefined strips, the gap summary (first station above half of the tip gap, largest increment), and the gate G-B0a."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t68_profiles as K  # noqa: E402


def test_station_values_interpolate_on_the_defined_strips_only():
    r = np.array([10.0, 20.0, 30.0, 40.0])
    v = np.array([np.nan, 2.0, np.nan, 4.0])
    out = K.station_values(r, v, (20.0, 30.0, 40.0), r_ref=10.0)  # stations are given as r / r_ref
    # r/r_ref = 20 -> r = 200: outside the defined strips (20 .. 40): not extrapolated
    assert np.isnan(out).all()
    out = K.station_values(r, v, (2.0, 3.0, 4.0), r_ref=10.0)
    assert out[0] == pytest.approx(2.0) and out[1] == pytest.approx(3.0) and out[2] == pytest.approx(4.0)


def test_station_values_refuse_unsorted_radii():
    with pytest.raises(ValueError, match="increasing"):
        K.station_values(np.array([2.0, 1.0]), np.array([1.0, 2.0]), (1.5,), r_ref=1.0)


def test_gap_summary_names_the_first_station_above_half_of_the_tip_gap_and_the_largest_step():
    st = (0.4, 0.6, 0.8, 0.95)
    ours = np.array([0.0, -0.2, -1.5, -2.0])
    of = np.array([0.0, 0.0, -0.1, -0.5])
    g = K.gap_summary(st, ours, of)
    assert g["gap"] == pytest.approx([0.0, -0.2, -1.4, -1.5])
    assert g["first_above_half_tip_gap"] == 0.8
    assert g["largest_increment_at"] == 0.8
    assert g["tip_gap"] == pytest.approx(-1.5)


def test_gap_summary_skips_undefined_stations():
    g = K.gap_summary((0.4, 0.6, 0.95), np.array([np.nan, -1.5, -2.0]), np.array([0.0, 0.0, 0.0]))
    assert g["first_above_half_tip_gap"] == 0.6 and np.isnan(g["gap"][0])


def test_gate_b0a_limits_are_the_preset_ones():
    ok = K.gate_b0a({"reread_minus_csv_station": 0.0049, "max_abs_reread_minus_csv_strips_ge_0.5R": 0.0199})
    assert ok["pass"] is True
    bad = K.gate_b0a({"reread_minus_csv_station": 0.0051, "max_abs_reread_minus_csv_strips_ge_0.5R": 0.01})
    assert bad["pass"] is False
    bad2 = K.gate_b0a({"reread_minus_csv_station": -0.001, "max_abs_reread_minus_csv_strips_ge_0.5R": 0.0201})
    assert bad2["pass"] is False


def test_gate_b0b_compares_the_profile_tip_with_the_table_row_within_two_centimetres():
    assert K.gate_b0b(14.1195, 14.1295)["pass"] is True
    assert K.gate_b0b(14.1195, 14.1396)["pass"] is False
    assert K.gate_b0b(-1.4255, -1.4254)["max_abs"] == pytest.approx(1e-4)
