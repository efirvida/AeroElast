"""L5 two-way T112: the pure parts of ``tools/l5tw_t112.py`` (pre-set ``logs/l5_twoway/t112/README.md``, sha256 in ``preset_sha256.txt``; amendments in its section 7).

Every test goes through the tool's public functions.  The three probe tests of STUDY 9.7 that apply to C1-R (the c_sc gate, the band / class partition, the W1 / W3 examples) are
``test_csc_*``, ``test_size_band_*`` and ``test_wrow_*``; the split test (1) belongs to C1-X, which is not run (README amendment A12).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t112 as T  # noqa: E402

T64_MEANS = REPO / "logs/l5_twoway/t64/long/means.npz"
BLADE_0R = REPO / "logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat"
BOX_C = REPO / "logs/l5_twoway/t105/shell_C_taper.json"
T105_REPORT = REPO / "logs/l5_twoway/t105/report.json"
T100_PRISM = REPO / "logs/l5_twoway/t100/sweep_e050_n20_P_free.json"


# ---------------------------------------------------------------------------------------------------------------- radii, stations
def test_radius_maps_are_the_t100_convention():
    assert T.z_of_frac(0.6) == pytest.approx(0.6 * 120.97 - 3.97)
    assert T.eta_of_frac(0.6) == pytest.approx(0.5864, abs=1e-4)
    assert T.eta_of_frac(0.8) == pytest.approx(0.7932, abs=1e-4)
    assert T.eta_of_frac(0.95) == pytest.approx(0.9483, abs=1e-4)
    assert T.z_of_eta(0.25) == pytest.approx(29.25)


def test_the_prism_stations_are_the_preset_list_with_the_amended_station():
    """README section 1 line 2 lists 0.25 - 0.80 step 0.05, 0.90, 0.95; addendum 2 (A18) replaces 0.75, which the mesher's quality gate rejects, by 0.76."""
    assert T.ETAS == pytest.approx([0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.76, 0.80, 0.90, 0.95])
    assert T.stations_for(0.5864) == pytest.approx([0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60])  # up to the first station at or beyond eta_r
    assert T.stations_for(0.9483)[-1] == pytest.approx(0.95)
    assert T.stations_for(0.80)[-1] == pytest.approx(0.80) and 0.76 in T.stations_for(0.80) and 0.75 not in T.stations_for(0.80)


# ---------------------------------------------------------------------------------------------------------------- bands and classes (probe test 3)
def test_size_band_edges_and_examples():
    assert T.size_band(0.30) == "LOW"
    assert T.size_band(0.33) == "BETWEEN"
    assert [T.size_band(a) for a in (0.1649, 0.165, 0.305, 0.3051, 0.3899, 0.39, 0.54)] == ["BELOW", "LOW", "LOW", "BETWEEN", "BETWEEN", "HIGH", "HIGH"]
    assert T.size_band(-0.2) == "BELOW"


def test_size_band_returns_exactly_one_class_on_the_grid():
    grid = np.arange(-1000, 2001) / 1000.0
    classes = [T.size_band(float(a)) for a in grid]
    assert all(c in ("BELOW", "LOW", "BETWEEN", "HIGH") for c in classes)
    order = ["BELOW", "LOW", "BETWEEN", "HIGH"]
    idx = [order.index(c) for c in classes]
    assert idx == sorted(idx)  # a partition of the axis into four consecutive intervals: no overlap, no hole


def test_wrow_examples_of_the_verifier():
    w1 = T.wrow_class("W1", 0.30)
    assert w1["class"] == "EXPLAINED" and not w1["fragile"]
    w3 = T.wrow_class("W3", 0.33)
    assert w3["class"] == "PARTLY" and w3["fragile"]


def test_wrow_edges_and_partition():
    edges = {"W1": (0.2864, 0.3314), "W2": (0.3674, 0.6250), "W3": (0.3734, 0.7762)}
    for row, (t, u) in edges.items():
        assert T.wrow_class(row, t)["class"] == "EXPLAINED" and T.wrow_class(row, u)["class"] == "EXPLAINED"
        assert T.wrow_class(row, u + 1e-4)["class"] == "OVERSHOOT"
        assert T.wrow_class(row, t - 1e-4)["class"] == "PARTLY"
        assert T.wrow_class(row, 0.5 * t)["class"] == "PARTLY"
        assert T.wrow_class(row, 0.5 * t - 1e-4)["class"] == "CONTRADICTED"
        grid = np.arange(-1000, 2001) / 1000.0
        order = ["CONTRADICTED", "PARTLY", "EXPLAINED", "OVERSHOOT"]
        idx = [order.index(T.wrow_class(row, float(a))["class"]) for a in grid]
        assert idx == sorted(idx)
    assert T.wrow_class("W3", 0.287)["fragile"] and not T.wrow_class("W3", 0.2869)["fragile"]
    assert T.wrow_class("W3", 0.3733)["fragile"] and not T.wrow_class("W3", 0.3734)["fragile"]
    assert not T.wrow_class("W2", 0.33)["fragile"]  # the flag exists for W3 only


def test_replication_and_range_check():
    assert T.replication(0.165) == "REPLICATED" and T.replication(0.305) == "REPLICATED"
    assert T.replication(0.1649) == "NOT REPLICATED" and T.replication(0.3051) == "NOT REPLICATED"
    assert T.in_range_check(0.0) and T.in_range_check(0.65) and not T.in_range_check(-0.001) and not T.in_range_check(0.651)
    assert T.closure_ratio(0.1173, 0.2346) == pytest.approx(0.5)


# ---------------------------------------------------------------------------------------------------------------- the c_sc gate (probe test 2)
def test_csc_tolerance_thresholds_are_the_preset_ones():
    assert T.csc_tolerance(0.25) == 0.003 and T.csc_tolerance(0.65) == 0.003
    assert T.csc_tolerance(0.70) == 0.002 and T.csc_tolerance(0.95) == 0.002


def test_csc_gate_fails_at_0p02_and_passes_at_0p002():
    etas = T.ETAS
    assert not T.csc_gate(dict.fromkeys(etas, 0.02))["pass"]
    assert T.csc_gate(dict.fromkeys(etas, 0.002))["pass"]
    assert T.csc_gate({e: 0.003 for e in etas if e <= 0.65})["pass"]
    assert not T.csc_gate({**{e: 0.003 for e in etas if e <= 0.65}, 0.70: 0.003})["pass"]  # outboard of 0.65 the bound is 0.002
    g = T.csc_gate({0.25: 0.001, 0.30: -0.004})
    assert not g["pass"] and g["failed"] == [0.30]  # the sign of a difference does not matter, its size does
    assert T.csc_gate({})["pass"] is False  # no evidence is not a pass


def test_csc_twist_error_of_a_constant_offset_is_the_integral_of_v_delta_over_gj():
    z = np.linspace(0.0, 10.0, 11)
    err = T.csc_twist_error_deg(z, np.full(11, 1000.0), np.full(11, 1.0e6), 0.01, 0.0, 10.0)
    assert err == pytest.approx(np.degrees(1000.0 * 0.01 * 10.0 / 1.0e6), rel=1e-12)


@pytest.mark.skipif(not (T64_MEANS.exists() and BLADE_0R.exists()), reason="stored t64 means / 0R table not present")
def test_csc_error_of_0p02_m_exceeds_the_preset_margin_on_the_stored_loads():
    """STUDY 9.7 (2): 0.02 m -> about 0.200 deg at 0.8 R (tolerance 0.1 deg), above the 0.10 deg margin, so the gate must fail for it; K66 of the 0R table, V = sum of the transverse (h) force outboard."""
    got = T.csc_error_on_stored_loads(0.02, (0.6, 0.8, 0.95))
    assert got[0.8] == pytest.approx(0.200, abs=0.1) and got[0.8] > 0.10
    assert got[0.6] == pytest.approx(0.082, abs=0.1)
    assert got[0.95] == pytest.approx(0.321, abs=0.1)
    small = T.csc_error_on_stored_loads(0.002, (0.8,))
    assert small[0.8] < 0.10  # 0.002 m is inside the margin


# ---------------------------------------------------------------------------------------------------------------- frames and the torque
def test_sc_point_of_an_untwisted_section_follows_the_mesher_axes():
    p = T.sc_point(np.array([1.0, 2.0]), 0.0, -0.1, 0.05)  # c toward the TE = -x, h toward the suction side = +y
    assert p == pytest.approx([1.0 + 0.1, 2.0 + 0.05])
    q = T.sc_point(np.array([0.0, 0.0]), 90.0, 0.2, 0.0)
    assert np.hypot(*q) == pytest.approx(0.2)


def test_ext_torque_is_the_z_torque_of_the_outboard_load_about_the_line():
    X = np.array([[-0.5, 0.0, 5.0], [0.0, 1.0, 8.0], [3.0, 3.0, 2.0]])
    F = np.array([[0.0, 10.0, 0.0], [3.0, 0.0, 0.0], [100.0, 100.0, 0.0]])
    cuts = np.array([1.0, 4.0, 6.0, 9.0])
    sc = np.zeros((4, 2))
    Tz = T.ext_torque(X, F, cuts, sc)
    # node 0: (x - xsc) Fy - (y - ysc) Fx = -0.5 * 10 = -5 ; node 1: -(1) * 3 = -3 ; node 2 (z = 2) only outboard of the cut at z = 1
    assert Tz == pytest.approx([-5.0 - 3.0 + (3.0 * 100.0 - 3.0 * 100.0), -5.0 - 3.0, -3.0, 0.0])
    Tz2 = T.ext_torque(X, F, cuts, np.tile([0.2, 0.0], (4, 1)))
    assert Tz2[1] == pytest.approx((-0.5 - 0.2) * 10.0 - 3.0)  # the line moves with the cut
    assert T.ext_torque(X, F, cuts, np.stack([np.zeros(4), np.linspace(0, 1, 4)], axis=1))[2] == pytest.approx(-3.0 * (1.0 - 2.0 / 3.0))


def test_a_cut_at_the_height_of_a_node_does_not_carry_that_node():
    X = np.array([[1.0, 0.0, 5.0]])
    F = np.array([[0.0, 7.0, 0.0]])
    assert T.ext_torque(X, F, np.array([5.0]), np.zeros((1, 2)))[0] == 0.0
    assert T.ext_torque(X, F, np.array([4.999]), np.zeros((1, 2)))[0] == pytest.approx(7.0)


# ---------------------------------------------------------------------------------------------------------------- the integral and the net coupling
def test_integrate_twist_of_a_constant_rate():
    z = np.linspace(0.0, 20.0, 41)
    T_, gj = np.full_like(z, 100.0), np.full_like(z, 1.0e4)
    assert T.integrate_twist_deg(z, T_, gj, 5.0, 15.0) == pytest.approx(np.degrees(0.1), rel=1e-12)
    assert T.integrate_twist_deg(z, T_, gj, 5.0, 5.0) == 0.0


def test_net_coupling_is_the_measured_increment_minus_the_prismatic_one():
    z = np.linspace(0.0, 20.0, 201)
    T_, gj = 50.0 * np.ones_like(z), 1.0e4 * np.ones_like(z)
    prism = np.degrees(50.0 / 1.0e4 * 12.0)
    assert T.net_coupling_deg(0.1, 0.1 + prism + 0.3, z, T_, gj, 3.0, 15.0) == pytest.approx(0.3)
    assert T.net_coupling_deg(0.1, 0.1 + prism, z, T_, gj, 3.0, 15.0) == pytest.approx(0.0, abs=1e-12)


def test_a_k_at_radius_recovers_a_planted_coupling():
    """Synthetic blade: a straight untwisted blade, a constant prism (c_sc, h_sc, GJ), a load whose torque about the line is known; the shell twist is the prism's plus 0.3 deg at the radius."""
    HUB = T.HUB
    nodes_z = np.linspace(0.5, 116.5, 233)
    X = np.column_stack([np.full_like(nodes_z, -0.3), np.zeros_like(nodes_z), nodes_z])  # x = -0.3: load 0.3 m toward the TE of the reference axis
    F = np.column_stack([np.zeros_like(nodes_z), np.full_like(nodes_z, 100.0), np.zeros_like(nodes_z)])
    c_sc, h_sc, gj = -0.1, 0.0, 1.0e8
    prisms = {e: {"c_sc": c_sc, "h_sc": h_sc, "GJ": gj} for e in T.ETAS}
    axis = T.Axis(ref_xy=lambda eta: np.zeros(2), twist_deg=lambda eta: 0.0, slope_xy=lambda eta: np.zeros(2))
    ref_r = np.linspace(HUB, 120.97, 53)
    z_strip = ref_r - HUB
    frac = 0.6
    z0, zr = T.z_of_eta(0.25), T.z_of_frac(frac)
    zf = np.linspace(0.2, 116.8, 6001)
    Tz = T.ext_torque(X, F, zf, np.stack([np.zeros_like(zf) + 0.1, np.zeros_like(zf)], axis=1))  # c_sc = -0.1 with c toward -x: x_sc = +0.1
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (Tz[1:] + Tz[:-1]) * np.diff(zf))]) / gj
    cum = np.degrees(cum - np.interp(z0, zf, cum))  # the prismatic twist measured from z0, smooth through z0
    theta_f = cum + 0.3 * (zf - z0) / (zr - z0)  # a smooth theta whose increment exceeds the prismatic one by exactly 0.3 deg between z0 and zr
    theta = np.interp(z_strip, zf, theta_f)
    res = T.a_k_at_radius(frac, ref_r, theta, X, F, prisms, axis)
    assert res["A_K"] == pytest.approx(0.3, abs=2e-3)  # linear interpolation of theta between strips, the grid: well inside 0.01 deg
    assert res["stations"][0] == pytest.approx(0.25) and res["stations"][-1] >= T.eta_of_frac(frac)
    assert res["A_K_h_sc_zero"] == pytest.approx(res["A_K"])  # h_sc is zero here


# ---------------------------------------------------------------------------------------------------------------- the gates on the data
def test_mesh_gate_is_inclusive_at_0p05():
    assert T.mesh_gate(0.30, 0.25)["pass"] and not T.mesh_gate(0.30, 0.2499)["pass"]
    assert T.mesh_gate(0.30, 0.25)["dA"] == pytest.approx(0.05)


def test_sign_gate_needs_a_positive_slope_of_the_rate_on_the_torque():
    p = np.array([-0.3, -0.2, -0.12, -0.06, 0.0, 0.06, 0.12])
    torque = -1.0e3 * (p - (-0.1))  # c toward -x, force along +y at x = -p: torque = -F (p - c_sc)
    ok = T.sign_gate(torque, torque / 2.0e8, 2.0e8)
    assert ok["pass"] and ok["ratio"] == pytest.approx(1.0)
    bad = T.sign_gate(torque, -torque / 2.0e8, 2.0e8)
    assert not bad["pass"] and bad["ratio"] == pytest.approx(-1.0)


@pytest.mark.skipif(not T100_PRISM.exists(), reason="stored T100 prism sweep not present")
def test_tip_force_torque_has_the_sign_of_the_stored_prism_rates():
    """The same torque function and frames as T_ext, applied to the stored T100 N20 prism sweep at eta 0.5, agree in sign with the stored rates (the check G-T of amendment A5, on a product that exists)."""
    d = json.loads(T100_PRISM.read_text())
    got = T.prism_sign_gate(d)
    assert got["pass"], got
    assert 0.5 < got["ratio"] < 2.0


@pytest.mark.skipif(not (BOX_C.exists() and T105_REPORT.exists()), reason="stored T105 box fields not present")
def test_g_box_replay_reproduces_the_stored_moment_case_net_coupling():
    """Amendment A1: the tool's estimator on the stored M1 level-C moment case over T105's M4 prediction equals the stored ``dphiM_over_m4`` to 1e-6."""
    got = T.g_box_replay(BOX_C)
    ref = json.loads(T105_REPORT.read_text())["dphiM_over_m4"]["M1_C"]
    assert got["ratio"] == pytest.approx(ref, rel=1e-6)
    assert got["pass"]
    assert got["position_fraction_stored"] == pytest.approx([0.9761275878779712, 0.8789608064853908, 0.8026959398234003])


# ---------------------------------------------------------------------------------------------------------------- the axis from the yaml
@pytest.mark.skipif(not T100_PRISM.exists(), reason="stored T100 prism sweep not present")
def test_yaml_axis_agrees_with_the_constant_section_source_of_t100():
    d = json.loads(T100_PRISM.read_text())["config"]
    axis = T.yaml_axis()
    assert axis.ref_xy(0.5) == pytest.approx(d["ref_xy"], abs=1e-9)
    assert axis.twist_deg(0.5) == pytest.approx(d["twist_deg"], abs=1e-9)



# ---------------------------------------------------------------------------------------------------------------- the c_sc differences as a twist error (information, not the gate)
def test_profile_error_of_a_constant_difference_is_the_constant_offset_error():
    z = np.linspace(0.0, 117.0, 2341)
    v, gj = np.full_like(z, 1000.0), np.full_like(z, 1.0e6)
    etas = [0.25, 0.30, 0.35]
    got = T.csc_profile_error_deg(z, v, gj, dict.fromkeys(etas, -0.01), 0.25 * 117.0, 0.35 * 117.0)
    assert got == pytest.approx(T.csc_twist_error_deg(z, v, gj, 0.01, 0.25 * 117.0, 0.35 * 117.0), rel=1e-9)


def test_profile_error_of_one_station_outlier_is_a_triangle():
    z = np.linspace(0.0, 117.0, 4681)
    v, gj = np.full_like(z, 1000.0), np.full_like(z, 1.0e6)
    got = T.csc_profile_error_deg(z, v, gj, {0.25: 0.0, 0.30: 0.012, 0.35: 0.0}, 0.25 * 117.0, 0.35 * 117.0)
    assert got == pytest.approx(np.degrees(1000.0 * 0.5 * 0.1 * 117.0 * 0.012 / 1.0e6), rel=1e-6)  # base 11.7 m, height 0.012 m
    assert T.csc_profile_error_deg(z, v, gj, {0.25: 0.0, 0.30: 0.012, 0.35: 0.0}, 0.25 * 117.0, 0.30 * 117.0) == pytest.approx(0.5 * got, rel=1e-6)


# ================================================================================================================ addendum 3 (verifier's blocking finding): the torque frame, the read axis, G-box-F, pins
T100_BLADE_K = REPO / "logs/l5_twoway/t100/blade_K.json"
RESULT_COMMITTED = REPO / "logs/l5_twoway/t112/result.json"
SHELL_CASES = {20: REPO / "logs/l5_twoway/t112/shell_N20_K_t14.json", 30: REPO / "logs/l5_twoway/t112/shell_N30_K_t14.json"}


def _prebent_axis(s_y: float) -> "T.Axis":
    return T.Axis(ref_xy=lambda eta: np.array([0.0, s_y * eta * T.L_BLADE]), twist_deg=lambda eta: 0.0, slope_xy=lambda eta: np.array([0.0, s_y]))


def _brute_tangent_torque(X, F, z, sc_xy, s):
    """M = sum (r_i - p) x F_i over z_i > z, p = (x_sc, y_sc, z); T = M . t, t = (s_x, s_y, 1) / norm: the definition of addendum 3 A19, written node by node."""
    sel = X[:, 2] > z
    p = np.array([sc_xy[0], sc_xy[1], z])
    M = np.cross(X[sel] - p, F[sel]).sum(axis=0)
    t = np.array([s[0], s[1], 1.0])
    return float(M @ t / np.linalg.norm(t))


def test_tangent_torque_of_a_prebent_axis_is_mz_plus_sy_my():
    """(i) A synthetic axis with s_y = 0.03 and F_x loads at a lever: T = M_z + s_y M_y (over the normalisation), node by node and through ``ext_torque``."""
    s_y = 0.03
    nz = np.linspace(40.0, 100.0, 61)
    X = np.column_stack([np.full_like(nz, -0.3), np.full_like(nz, 0.05), nz])
    F = np.column_stack([np.full_like(nz, 200.0), np.full_like(nz, 100.0), np.full_like(nz, 20.0)])
    cuts = np.array([30.0, 45.5, 70.2])
    sc = np.column_stack([np.full(3, 0.1), np.full(3, 0.01 + s_y * cuts)])
    got = T.ext_torque(X, F, cuts, sc, slope_xy=np.tile([0.0, s_y], (3, 1)))
    for k, z in enumerate(cuts):
        assert got[k] == pytest.approx(_brute_tangent_torque(X, F, z, sc[k], (0.0, s_y)), rel=1e-12)
    mz = T.ext_torque(X, F, cuts, sc)  # no slope: the old M_z-only torque
    sel = X[:, 2] > cuts[1]
    my = float(np.sum((X[sel, 2] - cuts[1]) * F[sel, 0] - (X[sel, 0] - sc[1, 0]) * F[sel, 2]))
    assert my > 1.0e5  # the lever of the F_x loads is large: the slope term is not small
    assert got[1] == pytest.approx((mz[1] + s_y * my) / np.hypot(1.0, s_y), rel=1e-12)
    assert abs(got[1] - mz[1]) > 1.0e3  # and it changes the torque


def test_a_k_with_the_tangent_torque_recovers_zero_for_a_twist_built_from_that_torque():
    s_y = 0.03
    axis = _prebent_axis(s_y)
    nz = np.linspace(0.5, 116.5, 233)
    X = np.column_stack([np.full_like(nz, -0.3), np.zeros_like(nz), nz])
    F = np.column_stack([np.full_like(nz, 150.0), np.full_like(nz, 100.0), np.zeros_like(nz)])
    c_sc, h_sc, gj = -0.1, 0.02, 1.0e8
    prisms = {e: {"c_sc": c_sc, "h_sc": h_sc, "GJ": gj} for e in T.ETAS}
    zf = np.linspace(0.2, 116.8, 6001)
    sc = np.array([T.sc_point(axis.ref_xy(z / T.L_BLADE), 0.0, c_sc, h_sc) for z in zf])
    Tt = T.ext_torque(X, F, zf, sc, slope_xy=np.tile(axis.slope_xy(0.5), (len(zf), 1)))
    Tz = T.ext_torque(X, F, zf, sc)

    def theta_of(torque):
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (torque[1:] + torque[:-1]) * np.diff(zf))]) / gj
        return np.degrees(cum - np.interp(T.z_of_eta(0.25), zf, cum))

    ref_r = np.linspace(T.HUB, 120.97, 53)
    theta = np.interp(ref_r - T.HUB, zf, theta_of(Tt))
    tan = T.a_k_at_radius(0.6, ref_r, theta, X, F, prisms, axis)  # tangent is the default
    assert tan["A_K"] == pytest.approx(0.0, abs=2e-3)
    zonly = T.a_k_at_radius(0.6, ref_r, theta, X, F, prisms, axis, torque_frame="z")
    assert abs(zonly["A_K"]) > 5e-2  # the old frame misreads the same twist as a coupling
    assert abs(zonly["A_K"] - (-(np.degrees(np.trapezoid((Tz - Tt)[(zf > T.z_of_eta(0.25)) & (zf < T.z_of_frac(0.6))] / gj, zf[(zf > T.z_of_eta(0.25)) & (zf < T.z_of_frac(0.6))]))))) < 5e-2


def test_the_yaml_slopes_are_the_prebend_slopes():
    ax = T.yaml_axis()
    assert ax.slope_xy(T.eta_of_frac(0.6)) == pytest.approx([0.0, -0.0471], abs=2e-3)
    assert ax.slope_xy(T.eta_of_frac(0.8)) == pytest.approx([0.0, -0.0744], abs=2e-3)
    assert abs(ax.slope_xy(0.3)[0]) < 1e-12


# ---------------------------------------------------------------------------------------------------------------- (ii) the twist sign of the axes, (iii) the cone sign
@pytest.mark.skipif(not T100_PRISM.exists(), reason="stored T100 prism sweep not present")
def test_sc_point_axes_match_the_stored_prism_axes_at_the_stored_twist():
    cfg = json.loads(T100_PRISM.read_text())["config"]
    ref = np.array(cfg["ref_xy"])
    assert T.sc_point(ref, cfg["twist_deg"], 1.0, 0.0) - ref == pytest.approx(cfg["c_hat"][:2], abs=1e-12)
    assert T.sc_point(ref, cfg["twist_deg"], 0.0, 1.0) - ref == pytest.approx(cfg["h_hat"][:2], abs=1e-12)
    assert abs(cfg["twist_deg"]) > 1.0  # a twist large enough for the sign to matter


@pytest.mark.skipif(not (T64_MEANS.exists() and (REPO / "logs/l5_twoway/t69/long/means.npz").exists()), reason="stored means not present")
def test_stored_loads_in_the_blade_frame_have_the_resultants_of_result_md():
    """(iii) The cone rotation applied to the loads has the right sign: the blade-frame sums are those of RESULT.md section 3 (kN, 0.05 kN)."""
    for n, want in ((20, (97.10, 741.40, 36.62)), (30, (97.10, 741.04, 36.58))):
        _x, f = T._stored_loads_blade(n)
        assert f.sum(axis=0) / 1e3 == pytest.approx(want, abs=0.05)
    mz = np.load(T.MEANS[20])
    assert abs(mz["F"].sum(axis=0)[1] - T._stored_loads_blade(20)[1].sum(axis=0)[1]) > 1.0e3  # the rotation is not a no-op (the wrong sign would give another sum)


# ---------------------------------------------------------------------------------------------------------------- (iv) the G-sc table
@pytest.mark.skipif(not (REPO / "logs/l5_twoway/t112/prism/N14_e040.json").exists(), reason="stored prism jsons not present")
def test_gsc_table_is_pinned_to_the_stored_prism_jsons():
    pr = {n: T.load_prisms(REPO / "logs/l5_twoway/t112/prism", n) for n in (14, 20, 30)}
    assert pr[20][0.40]["c_sc"] - pr[14][0.40]["c_sc"] == pytest.approx(-0.01193, abs=1e-5)
    assert pr[30][0.40]["c_sc"] - pr[20][0.40]["c_sc"] == pytest.approx(-0.00063, abs=2e-5)
    assert pr[30][0.25]["c_sc"] - pr[20][0.25]["c_sc"] == pytest.approx(-0.00444, abs=2e-5)
    assert pr[20][0.25]["c_sc"] - pr[14][0.25]["c_sc"] == pytest.approx(-0.00277, abs=2e-5)
    g = T.csc_gate({e: pr[20][e]["c_sc"] - pr[14][e]["c_sc"] for e in T.ETAS if e in pr[20] and e in pr[14]})
    assert not g["pass"] and g["failed"] == [0.40]


# ---------------------------------------------------------------------------------------------------------------- the committed numbers stay recomputable
@pytest.mark.skipif(not (RESULT_COMMITTED.exists() and SHELL_CASES[20].exists()), reason="stored T112 products not present")
def test_the_old_mz_only_a_k_is_still_reproducible_and_differs_from_the_tangent_one():
    old = json.loads(RESULT_COMMITTED.read_text())["A_K"]["N20_t14"]
    axis, prisms = T.yaml_axis(), T.load_prisms(REPO / "logs/l5_twoway/t112/prism", 20)
    sh = json.loads(SHELL_CASES[20].read_text())
    X, F = T._stored_loads_blade(20)
    got = T.a_k_at_radius(0.6, sh["ref_r"], sh["box_strip_deg"], X, F, prisms, axis, torque_frame="z")
    assert got["A_K"] == pytest.approx(old["0.6"]["A_K"], abs=1e-9)
    tan = T.a_k_at_radius(0.6, sh["ref_r"], sh["box_strip_deg"], X, F, prisms, axis)
    assert tan["A_K"] != got["A_K"] and tan["A_K"] > 0.1  # the verifier's post hoc probe: about +0.20


# ---------------------------------------------------------------------------------------------------------------- the box_skin rotation axis (addendum 3 A20)
def test_the_box_skin_estimator_reads_the_span_component_of_the_rotation_vector():
    """A rigid rotation of a ring of a prebent blade: tau about the tangent plus an edgewise bending rotation about the in-plane axis e2.  The production estimator (span axis, ``bending``, ``tangent``)
    returns theta . e_z = (tau - s theta_e) / N, not the torsion tau about the tangent: the difference is the term of A20."""
    from aeroelast.solvers.bem import section_contour as SCN

    s = 0.03
    n = np.hypot(1.0, s)
    t = np.array([0.0, s, 1.0]) / n
    e1, e2 = np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, -s]) / n
    phi = np.linspace(0.0, 2.0 * np.pi, 64, endpoint=False)
    c0 = np.array([0.2, 1.0, 50.0])
    pts = c0 + 1.2 * np.cos(phi)[:, None] * e1 + 0.3 * np.sin(phi)[:, None] * e2
    tau, th_e = 1.0e-3, 2.0e-2
    theta = tau * t + th_e * e2
    disp = np.cross(theta, pts - pts.mean(axis=0)) + np.array([1e-3, -2e-3, 5e-4])
    read = SCN.ring_section_rotation(pts, disp, np.array([0.0, 0.0, 1.0]), weights=None, bending=th_e * e2, tangent=t)
    assert read == pytest.approx(theta[2], abs=1e-9)
    assert abs(read - tau) > 5.0e-4  # not the torsion about the tangent: the term is 60 % of tau here
    assert T.torsion_from_read_rad(read, 0.0, s, th_e * 1.0, 0.0) == pytest.approx(tau, abs=2e-6)  # u_x' = th_e: the correction restores tau to O(s^2)


def test_torsion_from_read_is_the_inverse_of_the_committed_small_slope_kinematics_under_the_explicit_option():
    """The form of T112 / T113 (committed results): ``theta_z = (tau + s_x u_y' - s_y u_x') / N`` with ``u'`` taken as the derivative along the arclength.  Kept reproducible by ``arclength=False``."""
    s_x, s_y, ux, uy, tau = 0.01, -0.05, 0.02, -0.01, 2.0e-3
    n = np.sqrt(1 + s_x**2 + s_y**2)
    read = tau / n + (s_x * uy - s_y * ux) / n  # theta_b z-component of t x u' with u' = (ux, uy, 0), /N
    assert T.torsion_from_read_rad(read, s_x, s_y, ux, uy, arclength=False) == pytest.approx(tau, rel=1e-9)


def test_torsion_from_read_carries_the_arclength_factor_of_the_slope_correction():
    """T115 (the verifier's advisory of T113, L247): ``u'`` is ``d u / d z`` (``edge_slopes``), the slope of the beam kinematics ``theta = tau t + t x d u / d s`` is ``d u / d s = u' / N``, so the correction
    term carries one more ``1 / N``: ``tau = N read + (s_y u_x' - s_x u_y') / N``.  The default is this form; the committed one is ``arclength=False``."""
    s_x, s_y, ux, uy, tau = 0.01, -0.05, 0.02, -0.01, 2.0e-3
    n = np.sqrt(1 + s_x**2 + s_y**2)
    t = np.array([s_x, s_y, 1.0]) / n
    theta = tau * t + np.cross(t, np.array([ux, uy, 0.0]) / n)  # d u / d s = u' / N
    assert T.torsion_from_read_rad(theta[2], s_x, s_y, ux, uy) == pytest.approx(tau, rel=1e-12)
    legacy = T.torsion_from_read_rad(theta[2], s_x, s_y, ux, uy, arclength=False)
    assert legacy != pytest.approx(tau, rel=1e-12)
    assert legacy - tau == pytest.approx((s_y * ux - s_x * uy) * (1.0 - 1.0 / n), rel=1e-6)  # the omitted factor is the whole difference
    assert T.torsion_from_read_rad(0.0, 0.0, 0.0, 0.5, -0.5) == 0.0  # a straight axis has no correction


def test_the_integral_of_a_k_at_radius_never_leaves_its_last_station():
    """T115 (the verifier's second advisory: the 0.95 R radius interpolating with the 0.95 prism held constant).  ``np.interp`` holds the last prism constant beyond the last station, so an integral that
    ends beyond it would silently do that: the 0.95 R of the tool is at eta 0.9483, inside [0.90, 0.95], and every radius ends at or before the last station of its own list (both lists)."""
    from l5tw_t113 import ETAS as ETAS_T113

    for etas in (T.ETAS, ETAS_T113):
        for frac in T.RADII_READ:
            st = T.stations_for(T.eta_of_frac(frac), etas=etas)
            assert T.z_of_frac(frac) / T.L_BLADE <= st[-1] + 1e-12, (frac, etas)
            assert st[-1] - T.eta_of_frac(frac) < 0.1 and (len(st) == 1 or st[-2] < T.eta_of_frac(frac)), (frac, etas)
    assert T.eta_of_frac(0.95) == pytest.approx(0.94830, abs=1e-5)


# ---------------------------------------------------------------------------------------------------------------- G-box-F (addendum 3 A21)
@pytest.mark.skipif(not (BOX_C.exists() and BOX_C.with_name("shell_C_twin.json").exists() and T105_REPORT.exists()), reason="stored T105 box fields not present")
def test_g_box_f_runs_the_tools_pipeline_on_the_tapered_box_force_cases():
    got = T.g_box_force()
    assert len(got["fraction"]) == 3 and all(np.isfinite(got["fraction"]))
    assert got["pass"] == all(0.80 <= f <= 0.98 for f in got["fraction"])
    assert got["fraction"][0] > 0.0  # the sign of the coupling is the closed form's
    assert got["stored_position_fraction"] == pytest.approx([0.9761275878779712, 0.8789608064853908, 0.8026959398234003])
    assert all(sp < 0.10 * abs(m) for sp, m in zip(got["spread_over_p"], got["A_M4_deg"], strict=True))  # A_win hardly depends on the force position (the theory says not at all); 10 % set after seeing 1 / 3 / 6 % (a pin of this test, not a gate)


@pytest.mark.skipif(not (BOX_C.exists() and BOX_C.with_name("shell_C_twin.json").exists()), reason="stored T105 box fields not present")
def test_g_box_f_fails_for_a_flipped_torque_sign():
    assert not T.g_box_force(sign=-1.0)["pass"]  # the mutant the verifier found: a wrong sign of T_ext must not pass


# ---------------------------------------------------------------------------------------------------------------- the tip-force reconciliation (addendum 3 A22)
@pytest.mark.skipif(not (T100_BLADE_K.exists() and (REPO / "logs/l5_twoway/t112/prism/N20_e050.json").exists() and SHELL_CASES[20].exists()), reason="stored T100 sweeps / T112 products not present")
def test_tip_force_segment_net_and_the_reconciliation_with_the_production_segment():
    doc = json.loads(T100_BLADE_K.read_text())
    prisms, axis = T.load_prisms(REPO / "logs/l5_twoway/t112/prism", 20), T.yaml_axis()
    z = T.tip_force_segment_net(doc, "zL100", prisms, axis, 0.5, 0.6, "z")
    t = T.tip_force_segment_net(doc, "zL100", prisms, axis, 0.5, 0.6, "tangent")
    assert z == pytest.approx(0.0067, abs=0.002) and t == pytest.approx(0.0047, abs=0.002)  # per 1e4 N sweep, deg: small, both positive
    sh = json.loads(SHELL_CASES[20].read_text())
    X, F = T._stored_loads_blade(20)
    rec = T.reconcile_segment(sh, X, F, prisms, axis, doc)
    assert 20.0 < rec["tangent"]["zL100"]["flap_moment_ratio"] < 50.0
    # one frame is consistent between the two load sets (the tip forces' prediction scaled to the production load agrees with the production segment), the other is not
    assert abs(rec["tangent"]["production_segment_A"] - rec["tangent"]["zL100"]["scaled_to_production"]) < 0.03
    assert abs(rec["z"]["production_segment_A"] - rec["z"]["zL100"]["scaled_to_production"]) > 0.1
    assert rec["tangent"]["production_segment_A"] == pytest.approx(0.147, abs=0.03)  # the verifier's value


# ---------------------------------------------------------------------------------------------------------------- T113: what the unit needs of this tool (an explicit station list, the stored field, edge slopes from arrays)
def test_stations_for_takes_an_explicit_station_list_and_the_default_is_unchanged():
    st = [0.25, 0.30, 0.38, 0.42, 0.50, 0.60, 0.70]
    assert T.stations_for(0.5864, etas=st) == pytest.approx([0.25, 0.30, 0.38, 0.42, 0.50, 0.60])
    assert T.stations_for(0.5864) == T.stations_for(0.5864, etas=T.ETAS)


def test_a_k_at_radius_uses_the_station_list_it_is_given():
    """The planted case of ``test_a_k_at_radius_recovers_a_planted_coupling`` with a station list that has 0.38 and 0.42 (T113) and no 0.35 / 0.45: the same 0.3 deg is recovered and the stations are the list's."""
    nodes_z = np.linspace(0.5, 116.5, 233)
    X = np.column_stack([np.full_like(nodes_z, -0.3), np.zeros_like(nodes_z), nodes_z])
    F = np.column_stack([np.zeros_like(nodes_z), np.full_like(nodes_z, 100.0), np.zeros_like(nodes_z)])
    c_sc, h_sc, gj = -0.1, 0.0, 1.0e8
    st = [0.25, 0.30, 0.38, 0.42, 0.50, 0.55, 0.60, 0.65, 0.70]
    prisms = {e: {"c_sc": c_sc, "h_sc": h_sc, "GJ": gj} for e in st}
    axis = T.Axis(ref_xy=lambda eta: np.zeros(2), twist_deg=lambda eta: 0.0, slope_xy=lambda eta: np.zeros(2))
    ref_r = np.linspace(T.HUB, 120.97, 53)
    z0, zr = T.z_of_eta(0.25), T.z_of_frac(0.6)
    zf = np.linspace(0.2, 116.8, 6001)
    Tz = T.ext_torque(X, F, zf, np.stack([np.zeros_like(zf) + 0.1, np.zeros_like(zf)], axis=1))
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (Tz[1:] + Tz[:-1]) * np.diff(zf))]) / gj
    cum = np.degrees(cum - np.interp(z0, zf, cum))
    theta = np.interp(ref_r - T.HUB, zf, cum + 0.3 * (zf - z0) / (zr - z0))
    res = T.a_k_at_radius(0.6, ref_r, theta, X, F, prisms, axis, etas=st)
    assert res["A_K"] == pytest.approx(0.3, abs=2e-3)
    assert res["stations"] == pytest.approx([0.25, 0.30, 0.38, 0.42, 0.50, 0.55, 0.60])


def test_field_arrays_keep_translations_rotations_loads_and_the_coupling_mask():
    n, dpn = 5, 6
    u, f = np.arange(n * dpn, dtype=float), np.zeros(n * dpn)
    f[0::dpn] = np.arange(n)
    f[3::dpn] = 99.0  # rotational slots are not forces of the aero / centrifugal field
    Xc = np.arange(n * 3, dtype=float).reshape(n, 3)
    sup = np.array([True, False, True, True, False])
    out = T.field_arrays(Xc, sup, u, f, dpn)
    assert out["u"].shape == (n, dpn) and np.array_equal(out["u"], u.reshape(n, dpn))
    assert out["F"].shape == (n, 3) and np.array_equal(out["F"][:, 0], np.arange(n)) and not np.any(out["F"][:, 1:])
    assert np.array_equal(out["X"], Xc) and out["sup"].dtype == bool and np.array_equal(out["sup"], sup)


DECK_DIR = REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"


@pytest.mark.skipif(not ((REPO / "logs/l5_twoway/t36/var_n20k.npz").exists() and DECK_DIR.exists()), reason="stored T36 field or the deck not present")
def test_edge_slopes_from_arrays_equal_the_file_reader_of_t36():
    import os

    os.environ.setdefault("IEA15_DECK_DIR", str(DECK_DIR))  # the tools read the BeamDyn keypoints of the deck (the sbatch scripts set the same variable)
    path = REPO / "logs/l5_twoway/t36/var_n20k.npz"
    mz = np.load(path)
    a, b = T.edge_slopes(path), T.edge_slopes_from_arrays(mz["X"], mz["U"])
    for zq in (29.25, 66.6, 90.0):
        assert a(zq) == pytest.approx(b(zq), abs=1e-15)


def test_relative_residual_of_the_stored_solution_is_zero_for_the_exact_solve_and_not_for_a_perturbed_one():
    import scipy.sparse as sp

    rng = np.random.default_rng(3)
    A = sp.csr_matrix(rng.normal(size=(12, 12)) + 12.0 * np.eye(12))
    free = np.array([1, 2, 4, 5, 7, 8, 10, 11])
    f = rng.normal(size=12)
    u = np.zeros(12)
    u[free] = np.linalg.solve(A[free][:, free].toarray(), f[free])
    assert T.relative_residual(A, free, u, f) < 1e-12
    u2 = u.copy()
    u2[free[0]] += 1e-3
    assert T.relative_residual(A, free, u2, f) > 1e-5


# ---------------------------------------------------------------------------------------------------------------- T115: the normwise backward error of the stored solution, and the means file of a run
def test_backward_error_is_the_rigal_gaches_ratio_in_the_infinity_norm_on_the_free_dofs():
    """eta = ||r|| / (||K_ff|| ||u_f|| + ||f_f||), all in the infinity norm (the matrix norm is the maximum absolute row sum), r = K_ff u_f - f_f; the dofs outside ``free`` (a clamped row with a large entry and a
    value in ``u``) do not enter any of the four norms."""
    import scipy.sparse as sp

    K = sp.csr_matrix(np.array([[1.0e12, 5.0e11, 0.0], [0.0, 2.0, 1.0], [0.0, 1.0, 4.0]]))  # dof 0 is clamped: its row and column are not part of K_ff
    free = np.array([1, 2])
    f = np.array([9.9e9, 2.0, 4.0])
    u = np.array([123.0, 1.1, 1.0])  # K_ff u_f = [2 * 1.1 + 1, 1.1 + 4] = [3.2, 5.1], r = [1.2, 1.1]
    be = T.backward_error(K, free, u, f)
    assert be["k_norm"] == pytest.approx(5.0) and be["u_norm"] == pytest.approx(1.1) and be["f_norm"] == pytest.approx(4.0)
    assert be["resid_norm"] == pytest.approx(1.2) and be["eta"] == pytest.approx(1.2 / (5.0 * 1.1 + 4.0), rel=1e-12) and be["norm"] == "inf"


def test_backward_error_of_an_exact_solve_is_at_round_off_and_of_a_perturbed_one_is_not():
    import scipy.sparse as sp

    rng = np.random.default_rng(5)
    A = sp.csr_matrix(rng.normal(size=(40, 40)) + 40.0 * np.eye(40))
    free = np.arange(2, 40)
    f = rng.normal(size=40)
    u = np.zeros(40)
    u[free] = np.linalg.solve(A[free][:, free].toarray(), f[free])
    assert T.backward_error(A, free, u, f)["eta"] < 1e-14
    u[free[3]] += 1e-6
    assert T.backward_error(A, free, u, f)["eta"] > 1e-9


def test_the_means_file_of_a_run_is_the_stored_one_unless_the_driver_names_another():
    from types import SimpleNamespace

    assert T.means_for(SimpleNamespace(n=20)) == T.MEANS[20]
    assert T.means_for(SimpleNamespace(n=30, means=None)) == T.MEANS[30]
    assert T.means_for(SimpleNamespace(n=40, means="/x/proxy_n40s.npz")) == Path("/x/proxy_n40s.npz")
    with pytest.raises(SystemExit):
        T.means_for(SimpleNamespace(n=40))  # N40 has no coupled run of its own: the load field must be named
