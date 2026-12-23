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
    axis = T.Axis(ref_xy=lambda eta: np.zeros(2), twist_deg=lambda eta: 0.0)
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
