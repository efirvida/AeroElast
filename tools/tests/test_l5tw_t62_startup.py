"""L5 T62: the pure helpers of ``tools/l5tw_t62_startup.py`` (synthetic start-up states from the stored flap shape and the tip kinematics of ``bem_report.csv``, the per-strip threshold separation of README addendum A1,
the window-by-window gate G3 and the predicted line count)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t62_startup as S  # noqa: E402


def test_tip_kinematics_returns_the_value_and_the_central_difference_at_the_requested_times():
    t = np.arange(1, 8) * 0.01
    y = 3.0 * t**2  # dy/dt = 6 t
    k = S.tip_kinematics(t, y, [0.03, 0.05])
    assert k["y"] == pytest.approx([3.0 * 0.03**2, 3.0 * 0.05**2])
    assert k["v"] == pytest.approx([6 * 0.03, 6 * 0.05])


def test_scaled_state_is_the_shape_times_the_tip_displacement_and_velocity_and_does_not_mutate_it():
    shape = np.array([[0.0, 0.0, 0.0], [0.0, 0.5, 0.0], [0.0, 1.0, 0.0]])
    u, v = S.scaled_state(shape, y_tip=4.0, v_tip=10.0)
    assert u[2, 1] == 4.0 and u[1, 1] == 2.0 and v[2, 1] == 10.0 and v[1, 1] == 5.0
    assert shape[2, 1] == 1.0


def test_unit_shape_normalises_the_tip_flap_to_one_and_refuses_a_zero_tip():
    U = np.array([[0.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 4.0, 1.0]])
    sh = S.unit_shape(U, tip_node=2, flap_axis=1)
    assert sh[2, 1] == 1.0 and sh[1, 1] == 0.5 and sh[2, 2] == 0.25
    with pytest.raises(ValueError):
        S.unit_shape(np.zeros((3, 3)), tip_node=2, flap_axis=1)


def test_separation_is_per_strip_and_reports_overlap():
    failing = {52: [0.3, 0.6], 51: [0.8, 1.4]}
    healthy = {52: [0.9, 5.0], 51: [1.2, 3.0]}
    r = S.separation(failing, healthy)
    assert r[52]["separable"] is True and r[52]["vc_low"] == 0.6 and r[52]["vc_high"] == 0.9
    assert r[51]["separable"] is False and r[51]["overlap"] == [1.2, 1.4]


def test_separation_reports_the_failing_range_and_how_many_healthy_values_fall_inside_it():
    failing = {52: [-0.2, 0.1, 0.4]}
    healthy = {52: [-3.0, -0.1, 0.0, 0.5, 9.0]}
    r = S.separation(failing, healthy)[52]
    assert r["failing_min"] == -0.2 and r["failing_max"] == 0.4
    assert r["n_healthy_inside_failing_range"] == 2  # -0.1 and 0.0: the failure is a band, not a threshold, when this is > 0
    assert r["separable"] is False


def test_separation_with_no_failures_or_no_healthy_values_is_not_a_claim():
    r = S.separation({52: []}, {52: [1.0]})
    assert r[52]["separable"] is None
    r = S.separation({52: [0.1]}, {52: []})
    assert r[52]["separable"] is None


def test_match_windows_counts_agree_and_names_the_mismatches():
    pred = {0.14: {52}, 0.15: {52}, 0.16: set(), 0.17: {51}}
    stored = {0.14: {52}, 0.15: set(), 0.16: set(), 0.17: {51, 52}}
    m = S.match_windows(pred, stored)
    assert m["n_judged"] == 3  # windows with a stored OR a predicted hit
    assert m["n_equal"] == 1 and m["mismatches"] == [0.15, 0.17]


def test_predicted_lines_multiplies_the_events_of_a_window_by_its_iterations():
    assert S.predicted_lines({1: 3, 2: 0, 3: 2}, {1: 12, 2: 13, 3: 10}) == 3 * 12 + 2 * 10
    with pytest.raises(KeyError):
        S.predicted_lines({4: 1}, {1: 12})
