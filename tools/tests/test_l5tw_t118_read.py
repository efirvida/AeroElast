"""L5 T118 (S20): the reading of the Step B runs, ``tools/l5tw_t118_read.py``.

Pure functions on synthetic data and closed forms; the stored products of the repository are read only to PIN the constants against the files the pre-set quotes (skipped when a file is absent).
Nothing of a Step B run is read: the reading is rehearsed on a stored RATED run elsewhere (``STEP_B_STATUS.md``).
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t118_read as R  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
STEP_B = REPO / "logs/l5_twoway/trigaux/step_b"


# ---------------------------------------------------------------------------------------------------------------
# the constants are the pre-set's
# ---------------------------------------------------------------------------------------------------------------
def test_operating_point_and_windows_of_the_preset():
    assert R.RPM == 6.45 and R.WIND == 9.0 and R.TILT_DEG == -6.0 and R.CONE_DEG == -4.0 and R.HUB_RADIUS == 3.97 and R.RHO == 1.225
    assert R.OMEGA == pytest.approx(0.6754424205218056, rel=1e-15) and R.T_REV == pytest.approx(9.302325581395349, rel=1e-14)
    assert R.N_REV == 4 and R.T_END == 60.0 and R.BLADES == 3
    assert R.V_SHAFT == pytest.approx(8.9507, abs=5e-5)  # OpenFAST's RtVAvgxh at 9 m/s, tilt -6
    assert R.FRACTION == 0.05 and R.MESH_BAND_PCT == 1.0 and R.MESH_BAND_PP == 0.2 and R.DELTA_RES_PP == 0.2 and R.DRIFT_LIMIT == 1e-4


def test_snapshots_are_the_last_eight_multiples_of_2p33_s():
    assert R.WRITE_INTERVAL == 2.33 and R.N_SNAPSHOTS == 8
    assert R.snapshot_times() == [41.94, 44.27, 46.6, 48.93, 51.26, 53.59, 55.92, 58.25]
    with pytest.raises(ValueError):
        R.snapshot_times(t_end=10.0)


def test_the_quarter_turn_cadence_cancels_the_first_harmonic_and_the_rated_cadence_does_not():
    def residual(times):
        ph = R.OMEGA * np.asarray(times)
        return abs(np.mean(np.cos(ph))) + abs(np.mean(np.sin(ph)))

    assert residual(R.snapshot_times()) < 0.004  # preset section 7: 0.2 % of the 1P amplitude
    assert residual(R.snapshot_times(interval=2.0, n=5)) > 0.05  # the 2.0 s cadence: 7.3 % with five snapshots


def test_bands_of_the_preset_table():
    assert [round(R.band_0r(r), 4) for r in ("TG1", "TG2", "TG3", "TG6", "TG7")] == [0.5561, 0.0555, 0.1593, 0.0403, 0.0244]
    assert [round(R.band_paper_5pct(r), 4) for r in ("TG1", "TG2", "TG3", "TG6", "TG7")] == [0.588, 0.051, 0.1415, 0.0402, 0.0244]
    assert [round(R.band_paper_floor(r), 4) for r in ("TG1", "TG2", "TG3", "TG6", "TG7")] == [1.8783, 0.3107, 0.4093, 0.0973, 0.0244]
    assert R.resolution_paper("TG4") == 0.2 and R.resolution_paper("TG5") == 0.21
    assert R.FLOOR_N1_PP == {"TG4": 1.970104244155646, "TG5": 5.238851436920766}


def test_paper_values_and_deltas():
    assert (R.PAPER["TG1"], R.PAPER["TG2"], R.PAPER["TG3"], R.PAPER["TG6"], R.PAPER["TG7"]) == (11.76, -1.02, -2.83, 0.804, 0.488)
    assert R.PAPER["TG4"] == pytest.approx(-8.9552, abs=5e-5) and R.PAPER["TG5"] == pytest.approx(-1.8443, abs=5e-5)


@pytest.mark.skipif(not (STEP_B / "ref0r.json").exists(), reason="stored OpenFAST 0R pair absent")
def test_openfast_0r_constants_equal_the_stored_pair():
    rep = json.loads((STEP_B / "ref0r.json").read_text())
    rows = rep["rows"]
    assert R.OF_0R == {"TG1": rows["flap"], "TG2": rows["edge"], "TG3": rows["torsion"], "TG6": rows["ct_rigid"], "TG7": rows["cp_rigid"], "TG4": rows["d_ct_n1"], "TG5": rows["d_cp_n1"]}
    assert R.OF_0R_DIMENSIONAL == {"TG4": rows["d_ct"], "TG5": rows["d_cp"]}
    assert R.FLOOR_N1_PP == {"TG4": rep["step_a_n1_floors"]["d_ct_n1"]["floor"], "TG5": rep["step_a_n1_floors"]["d_cp_n1"]["floor"]}


@pytest.mark.skipif(not (REPO / "logs/l5_twoway/trigaux/step_a/report.json").exists(), reason="stored Step A report absent")
def test_step_a_floors_equal_the_stored_report():
    v = json.loads((REPO / "logs/l5_twoway/trigaux/step_a/report.json").read_text())["verdict"]
    assert R.FLOOR_ABSOLUTE == {"TG1": v["flap"]["floor"], "TG2": v["edge"]["floor"], "TG3": v["torsion"]["floor"], "TG6": v["ct_rigid"]["floor"], "TG7": v["cp_rigid"]["floor"]}


# ---------------------------------------------------------------------------------------------------------------
# windows, areas, coefficients, deltas
# ---------------------------------------------------------------------------------------------------------------
def test_window_mean_is_the_last_four_whole_revolutions():
    t = np.round(np.arange(1, 6001) * 0.01, 6)
    m = R.window_mask(t, 60.0, 4 * R.T_REV)
    assert t[m][0] == 22.8 and t[m][-1] == 60.0 and m.sum() == 3721  # (22.7907, 60]: 37.2093 s on the 0.01 s grid
    assert R.window_mean(t, t, 60.0, 4 * R.T_REV) == pytest.approx(41.4, abs=1e-6)  # the mean of 22.8 ... 60.0
    with pytest.raises(ValueError):
        R.window_mean(t, t, 1000.0, 1.0)


def test_drift_is_last_revolution_against_the_previous_one():
    t = np.round(np.arange(1, 6001) * 0.01, 6)
    y = 10.0 + 1e-4 * t / 60.0
    d = R.drift_relative(t, y, 60.0, R.T_REV)
    assert d == pytest.approx(R.T_REV * 1e-4 / 60.0 / (10.0 + 1e-4 * (60.0 - 0.5 * R.T_REV) / 60.0), rel=2e-3)


def test_r_max_is_the_largest_in_plane_distance_from_the_axis_through_the_hub():
    p = np.array([[0.0, 5.0, 0.0], [3.0, -9.0, 4.0], [0.0, 0.0, 116.0]])  # (x, y, z): y is the shaft axis and does not count
    assert R.r_max(p) == pytest.approx(math.hypot(0.0, 116.0 + 3.97))
    assert R.r_max(p[:2]) == pytest.approx(math.hypot(3.0, 4.0 + 3.97))
    assert R.area(2.0) == pytest.approx(4 * math.pi)


def test_coefficients_are_the_openfast_form():
    ct, cp = R.coefficients(1.0e6, 5.0e6, 4.5e4)
    assert ct == pytest.approx(1.0e6 / (0.5 * 1.225 * 4.5e4 * R.V_SHAFT**2), rel=1e-14)
    assert cp == pytest.approx(5.0e6 / (0.5 * 1.225 * 4.5e4 * R.V_SHAFT**3), rel=1e-14)


def test_delta_rows_n1_is_the_dimensional_delta_plus_the_area_term():
    flex = {"thrust": 1.6e6, "power": 9.6e6}
    rigid = {"thrust": 1.8e6, "power": 9.75e6}
    d = R.delta_rows(flex, rigid, a_flex=1.02 * 45540.0, a_rigid=45540.0)
    assert d["TG4"]["dimensional"] == pytest.approx(100 * (1.6 / 1.8 - 1), rel=1e-12)
    assert d["TG4"]["n1"] == pytest.approx(100 * (1.6 / 1.8 / 1.02 - 1), rel=1e-12)
    assert d["TG4"]["area_term"] == pytest.approx(d["TG4"]["n1"] - d["TG4"]["dimensional"], rel=1e-12) and d["TG4"]["area_term"] < 0.0
    assert d["TG5"]["n1"] == pytest.approx(100 * (9.6 / 9.75 / 1.02 - 1), rel=1e-12)
    # with the rigid area the two definitions coincide
    same = R.delta_rows(flex, rigid, 45540.0, 45540.0)
    assert same["TG4"]["n1"] == pytest.approx(same["TG4"]["dimensional"], rel=1e-14)


def test_rows_from_parts_assembles_tg1_to_tg7():
    rows = R.rows_from_parts(tip={"flap": 11.5, "edge": -1.1, "axial_tip": 0.1}, twist={"last_strip": -3.9, "at_rR": {"0.95": -3.6, "0.8": -2.0}}, flex={"thrust": 1.65e6, "power": 9.6e6},
                             rigid_nodal={"thrust": 1.8e6, "power": 9.75e6}, rigid_ccb={"thrust": 1.8e6, "power": 9.75e6}, flex_ccb={"thrust": 1.64e6, "power": 9.58e6}, a_flex=46000.0, a_rigid=45540.0)
    assert [rows[r]["value"] for r in ("TG1", "TG2", "TG3")] == [11.5, -1.1, -3.9]
    ct, cp = R.coefficients(1.8e6, 9.75e6, 45540.0)
    assert rows["TG6"]["value"] == pytest.approx(ct, rel=1e-14) and rows["TG7"]["value"] == pytest.approx(cp, rel=1e-14)
    assert rows["TG4"]["diagnostic"]["dimensional"] == pytest.approx(100 * (1.65 / 1.8 - 1), rel=1e-12) and rows["TG4"]["diagnostic"]["ccblade_integral"] == pytest.approx(100 * (1.64 / 1.8 - 1), rel=1e-12)
    assert rows["area"]["ratio"] == pytest.approx(46000.0 / 45540.0)
    assert rows["TG3"]["diagnostic"]["at_0.95R_ring"] == -3.6


# ---------------------------------------------------------------------------------------------------------------
# classes
# ---------------------------------------------------------------------------------------------------------------
def test_absolute_class_boundaries_are_inclusive_and_use_the_right_band():
    b = R.band_0r("TG1")
    assert R.row_against("TG1", R.OF_0R["TG1"] + b, "0R")["class"] == "PASS"
    assert R.row_against("TG1", R.OF_0R["TG1"] + b * 1.001, "0R")["class"] == "RED"
    p = R.row_against("TG1", R.PAPER["TG1"] + 1.5, "paper")  # inside the floor-widened band 1.878 m, outside the 5 % band 0.588 m
    assert p["class"] == "PASS" and p["class_5pct_only"] == "RED" and p["band"] == pytest.approx(1.8782560735406744)


def test_delta_class_is_resolved_or_not_and_never_a_percentage_verdict():
    assert R.row_against("TG4", R.OF_0R["TG4"] + 0.2, "0R")["class"] == "NOT RESOLVED"
    assert R.row_against("TG4", R.OF_0R["TG4"] - 0.2001, "0R")["class"] == "RESOLVED GAP"
    p = R.row_against("TG5", R.PAPER["TG5"] + 0.3, "paper")
    assert p["class"] == "RESOLVED GAP" and p["class_floor_widened"] == "NOT RESOLVED" and p["resolution"] == 0.21


def test_acceptance_class_needs_both_references():
    ok0, okp = {"class": "PASS"}, {"class": "PASS"}
    assert R.acceptance_class("TG1", ok0, okp) == {"class": "PASS", "against": "both"}
    assert R.acceptance_class("TG1", ok0, {"class": "RED"}) == {"class": "RED", "against": "paper"}
    assert R.acceptance_class("TG1", {"class": "RED"}, {"class": "RED"}) == {"class": "RED", "against": "OpenFAST 0R and paper"}
    assert R.acceptance_class("TG4", {"class": "NOT RESOLVED"}, {"class": "NOT RESOLVED"})["class"] == "NOT RESOLVED"
    assert R.acceptance_class("TG4", {"class": "RESOLVED GAP"}, {"class": "NOT RESOLVED"}) == {"class": "RESOLVED GAP", "against": "OpenFAST 0R"}


def test_mesh_gate_one_percent_and_point_two_pp():
    assert R.mesh_gate("TG1", 10.09, 10.0)["converged"] and not R.mesh_gate("TG1", 10.11, 10.0)["converged"]
    assert R.mesh_gate("TG4", -9.0, -9.2)["converged"] and not R.mesh_gate("TG4", -9.0, -9.21)["converged"]
    assert R.mesh_gate("TG2", -1.1, -1.0)["difference_pct"] == pytest.approx(-10.0)  # relative to q(N30), sign kept


def test_verdict_table_withholds_a_row_that_is_not_mesh_converged_and_judges_the_n30_value():
    n20 = {r: {"value": v} for r, v in zip(R.ROWS, (11.2, -1.11, -3.5, -9.5, -2.0, 0.8055, 0.4874), strict=True)}
    n30 = {r: {"value": v} for r, v in zip(R.ROWS, (11.15, -1.11, -3.9, -9.5, -2.0, 0.8055, 0.4874), strict=True)}
    t = R.verdict_table(n20, n30)
    assert t["TG1"]["mesh_gate"]["converged"] and t["TG1"]["acceptance"]["class"] == "PASS"
    assert t["TG1"]["vs_0R_n30"]["gap"] == pytest.approx(11.15 - R.OF_0R["TG1"])
    assert not t["TG3"]["mesh_gate"]["converged"] and t["TG3"]["acceptance"]["class"] == "NOT CONVERGED: no verdict"
    assert t["TG6"]["acceptance"]["class"] == "PASS" and t["TG4"]["acceptance"]["class"] == "RESOLVED GAP"  # -9.5 against the 0R -9.65 is inside 0.2 pp but the paper -8.96 is 0.54 pp away


# ---------------------------------------------------------------------------------------------------------------
# the tip read: closed forms (the sign / frame proof of OUR reads, section 4 (a))
# ---------------------------------------------------------------------------------------------------------------
def _coned_blade(cone_deg: float, n_z: int = 1200):
    """A straight blade in its own frame (span z 0..117, chord x in {-0.5, 0, 0.5}, thickness y in {-0.1, 0.1}) carried to the coned mesh frame about the hub; returns (X_mesh, to_mesh)."""
    import l5tw_t5d_core as C

    c = np.array(R.CENTER)
    z = np.linspace(0.0, 117.0, n_z)
    pts = np.array([[x, y, zz] for zz in z for x in (-0.5, 0.0, 0.5) for y in (-0.1, 0.1)])
    rot = C.cone_rotation(cone_deg)
    return c + (pts - c) @ rot.T, lambda v: np.asarray(v, float) @ rot.T


KP = np.zeros((50, 4))
KP[:, 2] = np.linspace(0.0, 117.0, 50)


def test_flap_is_the_blade_frame_displacement_along_the_normal_and_the_cone_is_removed():
    X, to_mesh = _coned_blade(R.CONE_DEG)
    U = np.tile(to_mesh([0.0, 2.5, 0.0]), (len(X), 1))  # 2.5 m along the coned blade's normal (flap, downwind)
    r = R.tip_rows(X, U, kp=KP)
    assert r["flap"] == pytest.approx(2.5, abs=1e-9) and r["edge"] == pytest.approx(0.0, abs=1e-9)
    # the same vector read WITHOUT removing the cone would not be 2.5: the cone matters (4 deg: cos 4 deg * 2.5 on the mesh Y)
    assert abs(float(np.mean(U[:, 1])) - 2.5) > 1e-3


def test_edge_is_positive_toward_the_trailing_edge_which_is_mesh_minus_x():
    X, to_mesh = _coned_blade(R.CONE_DEG)
    r = R.tip_rows(X, np.tile(to_mesh([-0.4, 0.0, 0.0]), (len(X), 1)), kp=KP)
    assert r["edge"] == pytest.approx(0.4, abs=1e-9) and r["flap"] == pytest.approx(0.0, abs=1e-9)
    r2 = R.tip_rows(X, np.tile(to_mesh([0.4, 0.0, 0.0]), (len(X), 1)), kp=KP)
    assert r2["edge"] == pytest.approx(-0.4, abs=1e-9)


def test_axial_tip_is_reported_and_the_web_nodes_without_displacement_are_ignored():
    X, to_mesh = _coned_blade(R.CONE_DEG)
    U = np.tile(to_mesh([0.0, 1.0, 0.3]), (len(X), 1))
    U[::7] = 0.0  # nodes that carry no displacement (web nodes read zero)
    r = R.tip_rows(X, U, kp=KP)
    assert r["flap"] == pytest.approx(1.0, abs=1e-9) and r["axial_tip"] == pytest.approx(0.3, abs=1e-9)


# ---------------------------------------------------------------------------------------------------------------
# run reads on synthetic directories
# ---------------------------------------------------------------------------------------------------------------
def test_twist_rows_use_the_elastic_twist_of_the_sectional_csv_and_the_rigid_record(tmp_path):
    n = 5
    r = np.linspace(10.0, 120.0, n)
    ref = np.linspace(10.0, 0.0, n)
    sense = -1.0
    rigid = {"record": {"r_m": r.tolist(), "twist_ref_deg": ref.tolist(), "twist_mesh_to_bem": sense}}
    root = tmp_path / "bem_fsi_results"
    t_end, t_rev = 60.0, R.T_REV
    elastic = np.array([0.0, -0.1, -0.5, -1.0, -3.9])  # mesh sense
    dt = 0.01
    hi = round(t_end / dt)
    for k in range(int(round(4 * t_rev / dt))):
        t = round((hi - k) * dt, 6)
        d = root / C5name(t)
        d.mkdir(parents=True, exist_ok=True)
        twist_def = ref + sense * elastic
        (d / "bem_sectional.csv").write_text("r[m],twist[deg]\n" + "\n".join(f"{ri},{ti}" for ri, ti in zip(r, twist_def, strict=True)) + "\n")
    out = R.twist_rows(tmp_path, rigid, t_end, t_rev)
    assert out["last_strip"] == pytest.approx(-3.9, abs=1e-12) and out["n_windows"] > 900
    assert out["at_rR"]["0.95"] == pytest.approx(np.interp(0.95 * 120.97, r, elastic), abs=1e-9)


def C5name(t: float) -> str:
    import l5tw_t5_core as C5

    return C5.window_dir_name(t)


def test_sampling_gate_passes_when_the_snapshot_mean_matches_the_window_mean_and_fails_on_a_1p_residual():
    t = np.round(np.arange(1, 6001) * 0.01, 6)
    ph = R.OMEGA * t
    good = {"Time [s]": t, "Tip Disp Y [m]": 11.0 + 0.6 * np.cos(ph), "Tip Disp X [m]": 1.0 + 1.2 * np.sin(ph)}
    assert R.sampling_gate(good, R.snapshot_times(), 60.0, 4 * R.T_REV)["pass"]
    bad = R.sampling_gate(good, R.snapshot_times(interval=2.0, n=5), 60.0, 4 * R.T_REV)  # the rated cadence at this rpm leaves the 1P content in
    assert not bad["pass"] and not bad["edge"]["pass"]


def test_rotor_means_are_three_blades_and_power_is_omega_times_torque():
    t = np.round(np.arange(1, 6001) * 0.01, 6)
    n = len(t)
    perf = {"Time [s]": t, "Blade Count [-]": np.full(n, 3.0), "Aero Thrust [N]": np.full(n, 5.0e5), "Aero Torque [Nm]": np.full(n, 3.0e6), "Omega [rad/s]": np.full(n, R.OMEGA),
            "Aero Power Rotor Equivalent [W]": np.full(n, 3 * 3.0e6 * R.OMEGA)}
    m = R.rotor_means(perf, 60.0, 4 * R.T_REV)
    assert m["thrust"] == pytest.approx(1.5e6) and m["torque"] == pytest.approx(9.0e6) and m["power"] == pytest.approx(9.0e6 * R.OMEGA) and abs(m["power_identity"]) < 1e-12
    perf["Blade Count [-]"] = np.full(n, 2.0)
    with pytest.raises(ValueError):
        R.rotor_means(perf, 60.0, 4 * R.T_REV)


def test_rehearsal_constants_are_the_rated_ones_and_never_the_step_b_ones():
    k = R.run_constants(True)
    assert k["rehearsal"] and k["t_rev"] == pytest.approx(60.0 / 7.56) and k["snap_times"] == [54.0, 56.0, 58.0, 60.0]
    k2 = R.run_constants(False)
    assert not k2["rehearsal"] and k2["t_rev"] == R.T_REV and k2["snap_times"] == R.snapshot_times() and k2["n_rev"] == 4
