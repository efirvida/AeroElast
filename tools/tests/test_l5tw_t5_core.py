"""Pure helpers of the L5 two-way T5 analysis (tools/l5tw_t5_core.py): no mesh, no solver."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5_core as C  # noqa: E402


def test_rev_windows_are_whole_revolutions_and_disjoint():
    t = np.arange(0.01, 20.0 + 1e-9, 0.01)
    last = C.rev_mask(t, 20.0, 5.0, 0)
    prev = C.rev_mask(t, 20.0, 5.0, 1)
    assert last.sum() == prev.sum() == 500
    assert not np.any(last & prev)
    assert t[last][0] == pytest.approx(15.01) and t[last][-1] == pytest.approx(20.0)
    assert t[prev][-1] == pytest.approx(15.0)


def test_rev_mean_of_a_periodic_signal_is_its_offset_and_drift_sees_a_ramp():
    t = np.arange(0.01, 40.0 + 1e-9, 0.01)
    y = 3.0 + np.sin(2 * np.pi * t / 8.0)
    assert C.rev_mean(t, y, 40.0, 8.0) == pytest.approx(3.0, abs=1e-9)
    assert C.drift_pct(t, y, 40.0, 8.0) == pytest.approx(0.0, abs=1e-9)
    ramp = 100.0 + t
    # last rev mean 100 + 36.0 .. exact: mean over (32, 40] = 100 + 36.005 ; previous 100 + 28.005
    assert C.drift_pct(t, ramp, 40.0, 8.0) == pytest.approx(100.0 * (136.005 / 128.005 - 1.0), rel=1e-9)


def test_empty_window_raises():
    with pytest.raises(ValueError, match="empty revolution"):
        C.rev_mean([1.0, 2.0], [1.0, 1.0], 100.0, 8.0)


def test_pct_delta_and_zero_reference():
    assert C.pct(105.0, 100.0) == pytest.approx(5.0)
    assert C.delta_pct(15.311, 15.74) == pytest.approx(-2.7253, abs=1e-3)  # L3 SONATA power delta
    with pytest.raises(ZeroDivisionError):
        C.pct(1.0, 0.0)


def test_verdict_uses_the_s5_band_and_does_not_widen():
    assert C.verdict(4.99) == "PASS" and C.verdict(-5.0) == "PASS"
    assert C.verdict(5.01) == "RED" and C.verdict(-5.2) == "RED"
    assert C.verdict(5.2, band=5.0) == "RED"


def test_mesh_band_s6():
    d, s = C.mesh_band(100.5, 100.0)
    assert d == pytest.approx(0.5) and s == "CONVERGED"
    d, s = C.mesh_band(98.0, 100.0)
    assert d == pytest.approx(-2.0) and s == "NOT CONVERGED"
    d, s = C.delta_band(-2.80, -2.65)
    assert d == pytest.approx(-0.15) and s == "CONVERGED"
    assert C.delta_band(-2.9, -2.65)[1] == "NOT CONVERGED"


def test_wm_angle_small_and_large_parameter():
    assert C.wm_angle_deg(0.0) == 0.0
    c = np.tan(np.radians(2.0) / 4.0) * 4.0  # c = 4 tan(theta/4) -> theta = 2 deg
    assert float(C.wm_angle_deg(c)) == pytest.approx(2.0, rel=1e-12)
    assert float(C.wm_angle_deg(-c)) == pytest.approx(-2.0, rel=1e-12)


def test_elastic_twist_inverts_the_participant_feed():
    ref = np.array([10.0, 5.0, 1.0])
    omega = np.array([0.0, -2.0, -3.5])
    for sense in (1.0, -1.0):
        twist_def = ref + sense * omega  # _compute_deformed_geometry
        np.testing.assert_allclose(C.elastic_twist_mesh_deg(twist_def, ref, sense), omega, atol=1e-14)
    with pytest.raises(ValueError):
        C.elastic_twist_mesh_deg(ref, ref, 0.5)


def test_at_rR_interpolates_on_hub_datum_radius_and_refuses_outside():
    r = np.linspace(10.0, 120.0, 111)
    v = 2.0 * r
    assert C.at_rR(r, v, 0.95) == pytest.approx(2.0 * 0.95 * 120.97)
    with pytest.raises(ValueError, match="outside"):
        C.at_rR(r, v, 0.05)
    with pytest.raises(ValueError, match="increasing"):
        C.at_rR(r[::-1], v, 0.5)


def test_csv_columns_and_window_dir_name(tmp_path):
    p = tmp_path / "bem_report.csv"
    p.write_text("Time [s],Step,Thrust [N]\n0.01,1,2.0e6\n0.02,2,2.1e6\n")
    c = C.read_csv_columns(p)
    np.testing.assert_allclose(c["Thrust [N]"], [2.0e6, 2.1e6])
    one = tmp_path / "one.csv"
    one.write_text("a,b\n1,2\n")
    assert C.read_csv_columns(one)["b"].tolist() == [2.0]
    assert C.window_dir_name(12.34) == "12.34" and C.window_dir_name(0.01) == "0.01" and C.window_dir_name(100.0) == "100"


# ---- report assembly on a synthetic run directory -------------------------------------------------------------
import l5tw_t5_report as R  # noqa: E402


def _fake_run(tmp_path, rigid, n_rev=2):
    root = tmp_path / "bem_fsi_results"
    root.mkdir()
    n = int(round(n_rev * R.T_REV / 0.01))
    times = np.round(np.arange(1, n + 1) * 0.01, 6)
    rows = ["Time [s],Step,Thrust [N],Torque [N.m],Power [W],CT,CQ,CP,Mb [N.m],Max Disp [m],Tip Disp X [m],Tip Disp Y [m],Tip Disp Z [m],Tip Disp Mag [m],Max Nodal Force [N]"]
    for i, t in enumerate(times):
        osc = np.sin(2 * np.pi * t / R.T_REV)
        rows.append(f"{t},{i + 1},{2.2e6 + 1e4 * osc},{19.3e6 + 1e5 * osc},{15.3e6 + 1e5 * osc},0,0,0,0,0,1.5,15.0,-0.5,15.1,0")
    (root / "bem_report.csv").write_text("\n".join(rows) + "\n")
    r = np.asarray(rigid["r_m"])
    sense = rigid["twist_mesh_to_bem"]
    omega = -4.0 * (r / r[-1]) ** 2  # mesh sense, deg
    twist_def = np.asarray(rigid["twist_ref_deg"]) + sense * omega
    for t in times:
        d = root / C.window_dir_name(float(t))
        d.mkdir()
        np.savetxt(d / "bem_sectional.csv", np.column_stack([r, twist_def]), delimiter=",", header="r[m],twist[deg]", comments="")
    return tmp_path, omega, times


@pytest.fixture()
def rigid():
    r = np.linspace(8.0, 120.0, 57)
    return {"r_m": r.tolist(), "twist_ref_deg": (10.0 - 0.08 * r).tolist(), "twist_mesh_to_bem": -1.0}


def test_run_means_recovers_means_drift_and_elastic_twist(tmp_path, rigid):
    run, omega, times = _fake_run(tmp_path, rigid)
    out = R.run_means(run, rigid, every=50)
    assert out["thrust_MN"] == pytest.approx(2.2, abs=1e-4)
    assert out["torque_MNm"] == pytest.approx(19.3, abs=1e-3)
    assert out["power_MW"] == pytest.approx(15.3, abs=1e-3)
    assert abs(out["power_MW_drift_pct"]) < 0.01
    assert out["tip_flap_m"] == pytest.approx(15.0) and out["tip_edge_m"] == pytest.approx(1.5)
    r = np.asarray(rigid["r_m"])
    for x in R.RR:
        want = float(np.interp(x * C.R_ROTOR, r, omega))
        assert out["twist"]["at_rR"][str(x)] == pytest.approx(want, abs=1e-9)
    assert out["twist"]["last_strip"] == pytest.approx(omega[-1])
    assert out["twist_prev"] is not None


def test_compare_deltas_and_verdicts(rigid):
    flex = {"power_MW": 15.3, "thrust_MN": 2.2, "torque_MNm": 19.3, "tip_flap_m": 15.0, "tip_edge_m": 1.5,
            "twist": {"at_rR": {"0.6": -1.0, "0.8": -2.0, "0.95": -3.0}, "last_strip": -3.5}}
    rig = {"power_W": 15.74e6, "thrust_N": 2.476e6, "torque_Nm": 19.88e6}
    ref = {"flex": {"power_MW": 15.311, "thrust_MN": 2.1843, "torque_MNm": 19.34, "tip_flap_m": 15.035, "tip_edge_m": -1.5665, "tip_rot_deg": -3.99},
           "rigid": {"power_MW": 15.74, "thrust_MN": 2.476, "torque_MNm": 19.88},
           "delta_pct": {"power_MW": -2.73, "thrust_MN": -11.78, "torque_MNm": -2.72}}
    reft = {"at_rR": {"0.6": -1.0, "0.8": -2.0, "0.95": -2.0}}
    v = R.compare(flex, rig, ref, reft)
    assert v["flex_vs_of_flex"]["power_MW"]["verdict"] == "PASS"
    assert v["delta_pct"]["power_MW"] == pytest.approx(C.delta_pct(15.3, 15.74))
    assert v["twist"]["0.95"]["verdict"] == "RED" and v["twist"]["0.6"]["verdict"] == "PASS"
    assert v["tip_edge_m"]["rel_pct_abs"] == pytest.approx(C.pct(1.5, 1.5665))  # magnitudes: the frames differ in sign
    assert v["rigid_vs_of_rigid_pct"]["thrust_MN"] == pytest.approx(0.0)


def test_window_times_only_returns_existing_directories(tmp_path):
    for t in (9.99, 10.0):
        (tmp_path / C.window_dir_name(t)).mkdir()
        (tmp_path / C.window_dir_name(t) / "bem_sectional.csv").write_text("a\n1\n")
    assert R.window_times(tmp_path, 10.0, 0.05, 1) == [9.99, 10.0]


def test_run_means_truncates_a_run_that_diverged_late(tmp_path, rigid):
    run, omega, times = _fake_run(tmp_path, rigid, n_rev=3)
    rep = run / "bem_fsi_results" / "bem_report.csv"
    lines = rep.read_text().splitlines()
    lines[-1] = lines[-1].replace(",15.0,", ",150.0,")  # a blown-up last window
    lines[-1] = ",".join(lines[-1].split(",")[:2] + ["1e3"] * 3 + lines[-1].split(",")[5:])
    rep.write_text("\n".join(lines) + "\n")
    bad = R.run_means(run, rigid, every=50)
    assert bad["power_MW"] != pytest.approx(15.3, abs=1e-3) or bad["thrust_MN"] != pytest.approx(2.2, abs=1e-4)
    cut = R.run_means(run, rigid, every=50, t_end=float(times[-2]))
    assert cut["truncated"] is True and cut["t_end_s"] == pytest.approx(float(times[-2]))
    assert cut["thrust_MN"] == pytest.approx(2.2, abs=2e-4)
    assert R.run_means(run, rigid, every=50)["truncated"] is False
    with pytest.raises(ValueError, match="no window"):
        R.run_means(run, rigid, t_end=-1.0)
