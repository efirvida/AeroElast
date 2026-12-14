"""L5 two-way T42 part 2: pure helpers of ``tools/l5tw_t42_frame_checks.py`` (harmonics, mirror differences, radial matching)."""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t42_frame_checks as K  # noqa: E402

PSI = np.arange(0.0, 360.0, 5.0)


def test_harmonic_1p_recovers_mean_amplitude_and_phase():
    x = 3.0 + 2.0 * np.cos(np.radians(PSI - 40.0))
    a0, amp, phase = K.harmonic_1p(PSI, x)
    assert a0 == pytest.approx(3.0) and amp == pytest.approx(2.0) and phase == pytest.approx(40.0)


def test_harmonic_1p_ignores_higher_harmonics_and_is_linear():
    x = 1.0 + 0.5 * np.sin(np.radians(PSI)) + 0.3 * np.cos(np.radians(2 * PSI))
    a0, amp, phase = K.harmonic_1p(PSI, x)
    assert a0 == pytest.approx(1.0) and amp == pytest.approx(0.5) and phase == pytest.approx(90.0)


def test_harmonic_1p_needs_three_samples():
    with pytest.raises(ValueError):
        K.harmonic_1p([0.0, 90.0], [1.0, 2.0])


def test_mirror_index_maps_psi_to_minus_psi():
    psi = [0.0, 45.0, 90.0, 180.0, 270.0, 315.0]
    assert K.mirror_index(psi) == [0, 5, 4, 3, 2, 1]


def test_mirror_index_rejects_a_set_not_closed_under_negation():
    with pytest.raises(ValueError):
        K.mirror_index([0.0, 45.0, 90.0])


def test_max_abs_diff_returns_value_and_location():
    a = np.zeros((3, 4))
    b = np.zeros((3, 4))
    b[2, 1] = -0.7
    v, (i, j) = K.max_abs_diff(a, b)
    assert v == pytest.approx(0.7) and (i, j) == (2, 1)


def test_max_abs_diff_rejects_shape_mismatch():
    with pytest.raises(ValueError):
        K.max_abs_diff(np.zeros((2, 2)), np.zeros((2, 3)))


def test_relative_to_mean_uses_the_strip_mean_over_azimuth():
    loads = np.array([[10.0, 1.0], [30.0, 3.0]])  # psi x strip
    err = np.array([[1.0, 0.0], [-1.0, 0.0]])
    rel = K.relative_to_mean(err, loads)
    assert rel[0, 0] == pytest.approx(1.0 / 20.0) and rel[1, 0] == pytest.approx(-1.0 / 20.0)
    assert rel[0, 1] == 0.0


def test_unconed_span_coordinate_undoes_the_cone_rotation():
    c = math.radians(-4.0)
    a = -c
    R = np.array([[1, 0, 0], [0, math.cos(a), -math.sin(a)], [0, math.sin(a), math.cos(a)]])
    x0 = np.array([0.0, 0.0, -3.97])
    z_u = np.array([0.0, 10.0, 100.0])
    unconed = np.column_stack([np.zeros(3), np.array([0.0, -1.0, -4.0]), z_u])
    coned = x0 + (unconed - x0) @ R.T
    zb = K.unconed_span_coordinate(coned, x0, R)
    assert zb == pytest.approx(z_u + 3.97)


def test_strip_offsets_residual_is_mean_zb_minus_station():
    r = np.array([10.0, 20.0])
    zb = {0: np.array([9.0, 11.0]), 1: np.array([19.5, 20.5, 21.0])}
    rows = K.strip_offsets(r, zb)
    assert rows[0]["zmin"] == 9.0 and rows[0]["zmax"] == 11.0 and rows[0]["resid"] == pytest.approx(0.0)
    assert rows[1]["zmean"] == pytest.approx(61.0 / 3.0) and rows[1]["resid"] == pytest.approx(61.0 / 3.0 - 20.0)


def test_strip_offsets_marks_empty_strips():
    rows = K.strip_offsets(np.array([1.0, 2.0]), {0: np.array([1.0])})
    assert math.isnan(rows[1]["resid"]) and rows[1]["n"] == 0


def test_centroid_radius_weighted_mean():
    assert K.centroid_radius([1.0, 3.0], [10.0, 20.0]) == pytest.approx((10 + 60) / 4.0)
    with pytest.raises(ValueError):
        K.centroid_radius([0.0, 0.0], [1.0, 2.0])


def test_slope_of_residual_is_zero_for_a_constant_offset_and_one_for_a_trend():
    k = np.linspace(0.0, 100.0, 11)
    assert K.slope(k, np.full_like(k, 0.3)) == pytest.approx(0.0, abs=1e-12)
    assert K.slope(k, 0.01 * k) == pytest.approx(0.01)


def test_offset_to_degrees_multiplies_by_the_gradient():
    assert K.offset_to_degrees(3.97, -0.02) == pytest.approx(-0.0794)
    assert K.offset_to_degrees(0.0, 5.0) == 0.0


def test_station_span_position_is_rR_times_R_minus_hub():
    assert K.station_z(0.95, 120.97, 3.97) == pytest.approx(0.95 * 120.97 - 3.97)
    assert K.station_r(0.95, 120.97) == pytest.approx(0.95 * 120.97)
