"""L5 T62: ``tools/l5tw_t62_report.py`` -- tip-velocity statistics per time class (the structural-velocity channel that makes the start-up fail) and the verdict text of the M1 reading."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t62_report as P  # noqa: E402


def test_tip_velocity_stats_per_class_uses_the_central_difference_of_the_tip_flap():
    t = np.round(np.arange(1, 6001) * 0.01, 2)
    y = np.where(t <= 0.7, 14.3 * t, 10.0 + 0.0 * t)  # 14.3 m/s slope in the first 0.7 s, then standing still
    r = P.tip_velocity_stats(t, y, vx_tip=10.5)
    assert r["startup"]["max_abs_v"] == pytest.approx(14.3, rel=1e-6)
    assert r["read"]["max_abs_v"] == 0.0 and r["settled"]["max_abs_v"] == 0.0
    assert r["startup"]["n_windows_ge_vx"] > 0 and r["read"]["n_windows_ge_vx"] == 0
    assert r["read"]["max_abs_v_over_vx"] == 0.0


def test_tip_velocity_stats_names_the_last_window_within_ten_percent_of_the_axial_wind():
    t = np.round(np.arange(1, 6001) * 0.01, 2)
    y = np.where(t <= 0.7, 14.3 * t, 10.0 + 0.0 * t)
    r = P.tip_velocity_stats(t, y, vx_tip=10.5)
    assert r["first_0.7s"]["last_t_ge_0p9_vx"] == pytest.approx(0.69, abs=0.011)  # the central difference at 0.70 averages the slope with the flat part
    assert r["read"]["last_t_ge_0p9_vx"] is None


def test_read_window_verdict_follows_the_preset_reading_and_never_turns_missing_data_into_zero():
    assert P.m1_verdict(real_azimuth_hits_read=0, replay_events_read=0, replay_states_read=4)["contaminated"] is False
    assert P.m1_verdict(real_azimuth_hits_read=3, replay_events_read=0, replay_states_read=4)["contaminated"] is True
    assert P.m1_verdict(real_azimuth_hits_read=0, replay_events_read=2, replay_states_read=4)["contaminated"] is True
    v = P.m1_verdict(real_azimuth_hits_read=0, replay_events_read=0, replay_states_read=0)
    assert v["contaminated"] is None and "no replayed state" in v["note"]


def test_predicted_per_strip_weights_the_window_events_by_the_window_iterations():
    windows = {"0.01": {"summary": {"events_per_strip": {"52": 3, "51": 1}}}, "0.02": {"summary": {"events_per_strip": {"52": 2}}}, "0.03": {"summary": {"events_per_strip": {}}}}
    r = P.predicted_per_strip(windows, {1: 10, 2: 12, 3: 13})
    assert r == {52: 3 * 10 + 2 * 12, 51: 10}
    with pytest.raises(KeyError):
        P.predicted_per_strip({"0.04": {"summary": {"events_per_strip": {"1": 1}}}}, {1: 10})


def test_neighbour_fill_takes_the_mean_of_the_nearest_unflagged_window_on_each_side():
    vals = np.array([[1.0], [0.0], [0.0], [4.0], [0.0]])
    flags = np.array([[False], [True], [True], [False], [True]])
    out = P.neighbour_fill(vals, flags)
    assert out[:, 0].tolist() == [1.0, 2.5, 2.5, 4.0, 4.0]  # interior: mean of 1.0 and 4.0; at the end: the one side that exists
    assert vals[1, 0] == 0.0  # input untouched
    all_flagged = P.neighbour_fill(np.zeros((2, 1)), np.ones((2, 1), bool))
    assert np.isnan(all_flagged).all()  # nothing to borrow from: no estimate, never a silent zero


def test_load_share_is_the_restored_strip_integral_over_the_restored_total():
    Np = np.array([100.0, 100.0, 0.0])  # strip 2 zeroed
    Tp = np.array([10.0, 10.0, 0.0])
    r = np.array([10.0, 20.0, 30.0])
    dr = np.array([1.0, 1.0, 1.0])
    s = P.load_share(Np, Tp, r, dr, np.array([False, False, True]), est_np=np.array([0.0, 0.0, 100.0]), est_tp=np.array([0.0, 0.0, 10.0]))
    assert s["thrust"] == pytest.approx(100.0 / 300.0)
    assert s["torque"] == pytest.approx(300.0 / (100.0 + 200.0 + 300.0))
