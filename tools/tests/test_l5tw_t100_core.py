"""L5 T100 (logs/l5_twoway/t100/README.md section 6): the building blocks of ``tools/l5tw_t100_core.py``.

Written BEFORE ``tools/l5tw_t100_core.py`` existed (RED first).  References are closed forms or invariants, never the module's own output:

* the constant-section source: every grid of the blade becomes a constant, the interpolation kind of each field is the one the loader uses (PCHIP for chord / twist / rthick /
  section offset / reference axis, linear for every other grid of the structure), the reference-axis z grid becomes the prism length;
* the section axes of the mesher's frame at a twist (``geometry.py:_build_windio2_frames``: chord toward the TE is ``-x`` at zero twist, suction is ``+y``);
* the rigid-body tip: a rigid body motion of the group is inside the constrained space, a point force at P is the wrench (F, (P - X_m) x F) on the master (equal work);
* the sweep fit and the wrench arithmetic;
* the procedure on thin-walled prisms with closed-form answers, through the SAME shell element: a circular tube (shear centre at the centre, GJ = 2 pi R^3 t G) and a
  single-cell box with unequal walls (``ref_box_single`` of the T97 tests: cut-and-close closed form).
"""

import sys
from pathlib import Path

import numpy as np
import pytest



TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(TOOLS / "tests"))
import l5tw_t100_core as C  # noqa: E402

DPN = 6


# ------------------------------------------------------------------------------------------------ the constant-section source
def mini_source():
    return {"components": {"blade": {
        "reference_axis": {"x": {"grid": [0.0, 0.5, 1.0], "values": [0.0, -1.0, -4.0]}, "y": {"grid": [0.0, 1.0], "values": [0.0, 0.0]}, "z": {"grid": [0.0, 0.5, 1.0], "values": [0.0, 60.0, 120.0]}},
        "outer_shape": {"chord": {"grid": [0.0, 0.5, 1.0], "values": [4.0, 3.0, 2.0]}, "twist": {"grid": [0.0, 1.0], "values": [0.2, 0.0]},
                        "section_offset_y": {"grid": [0.0, 1.0], "values": [0.5, 0.5]}, "rthick": {"grid": [0.0, 0.5, 1.0], "values": [0.4, 0.3, 0.2]},
                        "airfoils": [{"name": "a", "spanwise_position": 0.0}]},
        "structure": {"layers": [{"name": "L", "thickness": {"grid": [0.0, 1.0], "values": [0.01, 0.03]}, "start_nd_arc": {"grid": [0.0, 1.0], "values": [0.1, 0.3]}, "material": "m"}],
                      "anchors": [{"name": "TE", "start_nd_arc": {"grid": [0.0, 0.25, 1.0], "values": [0.0, 0.1, 0.4]}}]}}}, "materials": [{"name": "m"}]}


def test_every_grid_of_the_blade_becomes_a_constant_and_the_axis_z_becomes_the_length():
    out = C.constant_section_source(mini_source(), 0.5, 40.0)
    b = out["components"]["blade"]
    assert b["reference_axis"]["z"] == {"grid": [0.0, 1.0], "values": [0.0, 40.0]}
    assert b["structure"]["layers"][0]["thickness"] == {"grid": [0.0, 1.0], "values": [pytest.approx(0.02)] * 2}  # linear: 0.01 + 0.5 (0.03 - 0.01)
    assert b["structure"]["layers"][0]["start_nd_arc"]["values"] == [pytest.approx(0.2)] * 2
    assert b["structure"]["anchors"][0]["start_nd_arc"]["values"] == [pytest.approx(0.1 + (0.5 - 0.25) / 0.75 * 0.3)] * 2  # linear on its own grid
    assert b["structure"]["layers"][0]["material"] == "m" and b["structure"]["layers"][0]["name"] == "L"  # what is not a grid is kept
    assert out["materials"] == [{"name": "m"}]


def test_chord_twist_rthick_and_the_axis_use_pchip_not_linear():
    from scipy.interpolate import PchipInterpolator

    src = mini_source()
    src["components"]["blade"]["outer_shape"]["chord"] = {"grid": [0.0, 0.2, 1.0], "values": [4.0, 3.9, 2.0]}
    out = C.constant_section_source(src, 0.5, 40.0)["components"]["blade"]
    want = float(PchipInterpolator([0.0, 0.2, 1.0], [4.0, 3.9, 2.0])(0.5))
    assert out["outer_shape"]["chord"]["values"] == [pytest.approx(want)] * 2
    assert abs(want - np.interp(0.5, [0.0, 0.2, 1.0], [4.0, 3.9, 2.0])) > 1e-3  # the two kinds differ here: the test can tell them apart
    xa = PchipInterpolator([0.0, 0.5, 1.0], [0.0, -1.0, -4.0])(0.5)
    assert out["reference_axis"]["x"]["values"] == [pytest.approx(float(xa))] * 2
    assert src["components"]["blade"]["outer_shape"]["chord"]["values"] == [4.0, 3.9, 2.0]  # the input is not modified


# ------------------------------------------------------------------------------------------------ the section axes
def test_section_axes_at_zero_twist_are_minus_x_toward_the_trailing_edge_and_plus_y_toward_the_suction_side():
    c, h = C.axes_from_twist(0.0)
    assert np.allclose(c, [-1.0, 0.0, 0.0]) and np.allclose(h, [0.0, 1.0, 0.0])


def test_section_axes_rotate_with_the_twist_as_in_the_mesher_frame():
    t = np.radians(10.0)
    c, h = C.axes_from_twist(10.0)
    assert np.allclose(c, [-np.cos(t), np.sin(t), 0.0]) and np.allclose(h, [np.sin(t), np.cos(t), 0.0])  # angle = -twist in Rz, then (x, y) -> (-y, x)
    assert abs(c @ h) < 1e-15


def test_reference_point_is_the_axis_xy_mapped_to_the_mesher_frame():
    src = {"components": {"blade": {"reference_axis": {"x": {"grid": [0, 1], "values": [-2.0, -2.0]}, "y": {"grid": [0, 1], "values": [0.3, 0.3]}, "z": {"grid": [0, 1], "values": [0, 40.0]}}}}}
    assert np.allclose(C.reference_xy(src), [-0.3, -2.0])  # NuMAD x = -windIO y, NuMAD y = windIO x


# ------------------------------------------------------------------------------------------------ rigid-body tip and the wrench
def ring(n=16, radius=0.5, z=3.0):
    a = 2.0 * np.pi * np.arange(n) / n
    return np.column_stack([radius * np.cos(a), 0.7 * radius * np.sin(a), np.full(n, z)])


def test_a_rigid_body_motion_of_the_group_is_inside_the_constrained_space_and_a_deformation_is_not():
    X = ring()
    N = len(X)
    T, active = C.rigid_body_transform(X, np.arange(N), 0, DPN * N)
    assert int(active.sum()) == 6
    rng = np.random.default_rng(2)
    um, th = rng.normal(size=3), rng.normal(size=3) * 0.01
    u = um + np.cross(th, X - X[0])
    full = np.zeros(DPN * N)
    full[0::DPN], full[1::DPN], full[2::DPN] = u[:, 0], u[:, 1], u[:, 2]
    full[3::DPN], full[4::DPN], full[5::DPN] = th[0], th[1], th[2]
    A = T[:, np.flatnonzero(active)].toarray()
    sol, *_ = np.linalg.lstsq(A, full, rcond=None)
    assert np.linalg.norm(A @ sol - full) < 1e-12 * np.linalg.norm(full)
    bad = full.copy()
    bad[DPN * 3] += 0.05
    sol, *_ = np.linalg.lstsq(A, bad, rcond=None)
    assert np.linalg.norm(A @ sol - bad) > 1e-3


def test_a_point_force_is_the_wrench_on_the_master_with_the_same_work_on_any_rigid_motion():
    xm = np.array([0.1, -0.2, 3.0])
    P = np.array([0.4, 0.3, 3.0])
    F = np.array([0.0, 2.0e4, 5.0])
    force, moment = C.wrench_at_master(F, P, xm)
    assert np.allclose(force, F) and np.allclose(moment, np.cross(P - xm, F))
    rng = np.random.default_rng(5)
    um, th = rng.normal(size=3), rng.normal(size=3)
    u_at_P = um + np.cross(th, P - xm)  # the displacement of the rigid body at the point of application
    assert F @ u_at_P == pytest.approx(force @ um + moment @ th, rel=1e-12)


# ------------------------------------------------------------------------------------------------ the sweep fit and the wrenches
def test_sweep_fit_returns_the_zero_the_slope_and_the_residual_of_a_line():
    p = np.array([-0.3, -0.2, -0.1, 0.0, 0.1, 0.2])
    out = C.fit_sweep(p, 2.5 * (p + 0.07))
    assert out["p0"] == pytest.approx(-0.07, abs=1e-12) and out["slope"] == pytest.approx(2.5) and out["max_residual"] < 1e-12
    noisy = C.fit_sweep(p, 2.5 * (p + 0.07) + np.array([0, 1e-3, 0, -1e-3, 0, 0]))
    assert noisy["max_residual"] == pytest.approx(1e-3, rel=0.2)


def test_strip_wrench_is_the_force_sum_and_the_moment_about_the_point():
    X = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.5]])
    f = np.array([[0.0, 2.0, 0.0], [3.0, 0.0, 1.0]])
    r0 = np.array([0.0, 0.0, 0.25])
    F, M = C.strip_wrench(X, f, r0)
    assert np.allclose(F, [3.0, 2.0, 1.0])
    assert np.allclose(M, np.cross(X[0] - r0, f[0]) + np.cross(X[1] - r0, f[1]))


def test_slope_over_a_window_is_the_least_squares_rate():
    z = np.linspace(0.0, 10.0, 41)
    assert C.slope_over(z, 0.3 * z + 0.1, 2.0, 8.0) == pytest.approx(0.3, abs=1e-12)


# ------------------------------------------------------------------------------------------------ the procedure on prisms with closed-form answers
@pytest.fixture(scope="module")
def tube_result():
    corners = np.array([[0.5 * np.cos(a), 0.5 * np.sin(a)] for a in 2.0 * np.pi * np.arange(40) / 40])
    pr = C.thin_wall_prism(corners, thickness=[0.005] * 40, n_per_wall=1, length=10.0, n_z=100, E=70.0e9, nu=0.3)
    return C.sweep_prism(pr, c_hat=np.array([1.0, 0.0, 0.0]), h_hat=np.array([0.0, 1.0, 0.0]), ref_xy=np.array([0.0, 0.0]), positions_c=[-0.2, -0.1, 0.0, 0.1, 0.2], positions_h=[-0.2, -0.1, 0.0, 0.1, 0.2])


def test_V1_circular_tube_has_its_shear_centre_at_the_centre_and_GJ_of_Bredt(tube_result):
    G = 70.0e9 / (2 * 1.3)
    gj_ref = 2.0 * np.pi * 0.5**3 * 0.005 * G  # thin circle (the polygon's radius is the mid-line): 2 pi R^3 t G
    assert abs(tube_result["c_sc"]) < 0.01 * 0.5 and abs(tube_result["h_sc"]) < 0.01 * 0.5  # 1 % of the radius
    assert tube_result["GJ_from_sweep"] == pytest.approx(gj_ref, rel=0.05)  # polygon of 40 sides: its Bredt area and length are 0.5 % below the circle's
    assert tube_result["linearity_c"] < 1e-9 and tube_result["linearity_h"] < 1e-9  # the response is linear in the position (relative to the swept range)


def box_prism():
    b, a, tl, tr, tf = 1.0, 0.5, 0.008, 0.002, 0.004
    nb, na = 20, 10
    pts, thk = [], []
    for i in range(nb):  # bottom, left to right (c from -b/2 to +b/2, h = -a/2)
        pts.append([-b / 2 + b * i / nb, -a / 2])
        thk.append(tf)
    for i in range(na):  # right wall, bottom to top
        pts.append([b / 2, -a / 2 + a * i / na])
        thk.append(tr)
    for i in range(nb):  # top, right to left
        pts.append([b / 2 - b * i / nb, a / 2])
        thk.append(tf)
    for i in range(na):  # left wall, top to bottom
        pts.append([-b / 2, a / 2 - a * i / na])
        thk.append(tl)
    return C.thin_wall_prism(np.array(pts), thickness=thk, n_per_wall=1, length=10.0, n_z=100, E=70.0e9, nu=0.3)


@pytest.fixture(scope="module")
def box_results():
    pr = box_prism()
    args = {"c_hat": np.array([1.0, 0.0, 0.0]), "h_hat": np.array([0.0, 1.0, 0.0]), "ref_xy": np.array([0.0, 0.0]), "positions_c": [-0.3, -0.2, -0.1, 0.0, 0.1], "positions_h": [-0.1, -0.05, 0.0, 0.05, 0.1]}
    free = C.sweep_prism(pr, **args)
    rings = pr["rings"]
    rigid = C.sweep_prism(pr, **args, inplane_rigid_groups=[rings[k] for k in range(1, len(rings) - 1)])
    return free, rigid


def test_V2_single_cell_box_with_unequal_walls_has_the_closed_form_shear_centre_when_its_rings_are_rigid_in_plane(box_results):
    """The closed form is the rigid-section (cut-and-close) thin-wall solution: the procedure is verified against it with the in-plane rigid rings of ``l5tw_t98_core`` (the
    constraint the thin-wall theory assumes) and the same shell element.  Tolerance 2 % of the box width, written before the run; the tool reports the actual error as the resolution."""
    from test_l5tw_t97_shear_centre import ref_box_single

    ref = ref_box_single(1.0, 0.5, 0.008, 0.002, 0.004)
    assert ref < -0.05  # the case is not symmetric: the reference is not near zero
    assert box_results[1]["c_sc"] == pytest.approx(ref, abs=0.02)
    assert abs(box_results[1]["h_sc"]) < 0.02  # symmetric about h = 0 (equal flanges)


def test_V2b_the_free_unribbed_box_moves_its_shear_centre_away_from_the_rigid_section_value(box_results):
    """The first expectation of this test file (free shell within 2 % of the closed form) was WRONG and is kept as the record: a thin rectangular box without ribs distorts under shear and its
    shear centre moves by more than 3 % of the width toward the stiffer wall's side (observed: 0.06 m)."""
    from test_l5tw_t97_shear_centre import ref_box_single

    ref = ref_box_single(1.0, 0.5, 0.008, 0.002, 0.004)
    assert abs(box_results[0]["c_sc"] - ref) > 0.03
    assert abs(box_results[0]["c_sc"] - box_results[1]["c_sc"]) > 0.03


# ------------------------------------------------------------------------------------------------ lever dependence (added before the sweep learned it; RED first)
def test_extrapolation_of_the_zero_position_to_zero_lever_is_the_line_through_two_windows():
    # p0(lever) = e - kappa * lever: two windows at levers 30 and 20 m with kappa = 0.002 m / m and e = -0.07 m
    e, kappa = -0.07, 0.002
    out = C.extrapolate_to_zero_lever(e - kappa * 30.0, 30.0, e - kappa * 20.0, 20.0)
    assert out["p0_lever0"] == pytest.approx(e, abs=1e-12) and out["kappa"] == pytest.approx(kappa, abs=1e-12)
    flat = C.extrapolate_to_zero_lever(-0.07, 30.0, -0.07, 20.0)
    assert flat["kappa"] == pytest.approx(0.0, abs=1e-15) and flat["p0_lever0"] == pytest.approx(-0.07)


def test_prisms_without_bend_twist_coupling_have_the_same_zero_in_both_windows_and_a_vanishing_coupling_to_pure_bending(box_results, tube_result):
    for res in (box_results[1], tube_result):
        assert abs(res["kappa"]) < 0.005  # m of zero position per m of lever: the cut-and-close thin-wall box and the tube have no bending-torsion coupling
        assert abs(res["c_sc"] - res["c_sc_mid"]) < 0.01
        assert abs(res["bend_twist_c"]) < 0.01 and abs(res["bend_twist_h"]) < 0.01  # twist rate per bending moment, relative to the rate of the same moment applied as a torque


# ------------------------------------------------------------------------------------------------ section axes of a blade ring, the BeamDyn line, segment arithmetic (RED first)
def airfoil_ring(twist_deg=5.0, chord=4.0, n=60):
    """A closed elliptic outline (the LE and the TE are its ends) in the mesher's section frame at ``twist_deg``: the point ``(c, h)`` is ``c c_hat + h h_hat``; z = 30 m."""
    s = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    u = 0.5 * chord * (1.0 - np.cos(s))  # 0 (LE, s = 0) .. chord (TE, s = pi)
    c_local, h_local = u - 0.3 * chord, 0.06 * chord * np.sin(s)
    c_hat, h_hat = C.axes_from_twist(twist_deg)
    xy = c_local[:, None] * c_hat[None, :2] + h_local[:, None] * h_hat[None, :2]
    return np.column_stack([xy, np.full(n, 30.0)]), twist_deg


def test_ring_axes_find_the_chord_direction_toward_the_trailing_edge_and_the_suction_side():
    ring, twist = airfoil_ring(5.0)
    c_hat, h_hat, chord = C.ring_axes(ring)
    c_ref, h_ref = C.axes_from_twist(twist)
    assert chord == pytest.approx(4.0, rel=1e-3)
    assert np.allclose(c_hat, c_ref, atol=2e-3) and np.allclose(h_hat, h_ref, atol=2e-3)
    assert abs(c_hat @ h_hat) < 1e-12 and c_hat[0] < 0.0  # the trailing edge is at the smaller x
    assert np.allclose(np.cross(np.append(c_hat[:2], 0.0), np.append(h_hat[:2], 0.0)), [0.0, 0.0, -1.0])  # (c, h, z) is left-handed in the mesh frame: c x h = -z


def test_the_beamdyn_line_is_the_linear_combination_of_the_stored_unit_responses():
    unit = {"Fx": 0.20, "Fy": -0.10, "Mz": 0.30}  # twist per 2e4 N, 2e4 N, 3e4 N m
    F = np.array([1.0e4, 2.0e4, 0.0])
    d = np.array([-0.2, 0.05, 0.0])  # P - r0
    mz = d[0] * F[1] - d[1] * F[0]
    want = 0.5 * 0.20 + 1.0 * (-0.10) + mz / 3.0e4 * 0.30
    assert C.bd_line(unit, F, d) == pytest.approx(want, rel=1e-12)


def test_the_gj_weighted_mean_of_a_station_profile_over_a_segment():
    eta = np.array([0.4, 0.5, 0.6])
    assert C.gj_weighted_mean(eta, np.full(3, -0.05), np.array([3.0, 2.0, 1.0]), 0.4, 0.6) == pytest.approx(-0.05)
    c = np.array([-0.08, -0.07, -0.06])
    m = C.gj_weighted_mean(eta, c, np.array([1.0, 1.0, 1.0]), 0.4, 0.6)  # equal GJ: the plain mean of the piecewise-linear c
    assert m == pytest.approx(-0.07, abs=1e-6)
    soft_end = C.gj_weighted_mean(eta, c, np.array([10.0, 1.0, 1.0]), 0.4, 0.6)  # the stiff (high GJ) inboard end weighs less: the mean moves toward the outboard value
    assert -0.07 < soft_end < -0.06


def test_a_segment_zero_is_the_zero_of_the_difference_of_two_lines():
    p = np.array([-0.3, -0.2, -0.1, 0.0, 0.1, 0.2])
    th_a = 1.0 * (p + 0.10) + 0.5
    th_b = 3.0 * (p + 0.08) + 0.5 + 0.7
    out = C.segment_zero(p, th_a, th_b)  # th_b - th_a = 2 p + 0.24 - 0.10 + 0.7 = 2 p + 0.84
    assert out["p0"] == pytest.approx(-0.42, abs=1e-12) and out["slope"] == pytest.approx(2.0)


# ------------------------------------------------------------------------------------------------ the sign of the second direction (added after the first N = 6 smoke gave h_sc of the opposite sign to T99's)
def test_V3_box_with_unequal_flanges_has_its_h_shear_centre_toward_the_thicker_flange_with_the_closed_form_value():
    """Same closed form turned by 90 degrees: the shear centre coordinate is h, the walls normal to h are the flanges (bottom 0.002 at h = -a/2, top 0.008 at h = +a/2) and the equal
    walls are the webs (0.004).  Checks the sign and the axes of the h sweep (force along c_hat swept in h_hat) that the first blade smoke put in question."""
    from test_l5tw_t97_shear_centre import ref_box_single

    b, a, t_bot, t_top, t_web = 1.0, 0.5, 0.002, 0.008, 0.004
    nb, na = 20, 10
    pts, thk = [], []
    for i in range(nb):  # bottom flange, c from -b/2 to +b/2 at h = -a/2
        pts.append([-b / 2 + b * i / nb, -a / 2])
        thk.append(t_bot)
    for i in range(na):  # right web
        pts.append([b / 2, -a / 2 + a * i / na])
        thk.append(t_web)
    for i in range(nb):  # top flange
        pts.append([b / 2 - b * i / nb, a / 2])
        thk.append(t_top)
    for i in range(na):  # left web
        pts.append([-b / 2, a / 2 - a * i / na])
        thk.append(t_web)
    pr = C.thin_wall_prism(np.array(pts), thickness=thk, n_per_wall=1, length=10.0, n_z=100, E=70.0e9, nu=0.3)
    rings = pr["rings"]
    res = C.sweep_prism(pr, np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]), np.zeros(2), [-0.1, 0.0, 0.1], [-0.2, -0.1, 0.0, 0.1, 0.2], inplane_rigid_groups=[rings[k] for k in range(1, len(rings) - 1)])
    ref = ref_box_single(a, b, t_bot, t_top, t_web)
    assert ref > 0.05  # toward the thicker (top, +h) flange
    assert res["h_sc"] == pytest.approx(ref, abs=0.01)
    assert abs(res["c_sc"]) < 0.01  # symmetric about c = 0


# ------------------------------------------------------------------------------------------------ taper and the lever sweep (added after job 1 / 2; written BEFORE the implementation, RED first)
def test_the_constant_section_source_can_taper_the_chord_linearly_about_the_station_value():
    src = mini_source()
    out = C.constant_section_source(src, 0.5, 40.0, chord_slope=-0.05)["components"]["blade"]
    c0 = 3.0  # the mini source's chord at eta 0.5
    assert out["outer_shape"]["chord"]["grid"] == [0.0, 1.0]
    assert out["outer_shape"]["chord"]["values"] == [pytest.approx(c0 + 0.05 * 20.0), pytest.approx(c0 - 0.05 * 20.0)]  # chord(z) = c0 + s (z - L / 2), s = -0.05 m / m, L = 40 m
    assert out["outer_shape"]["twist"]["values"][0] == out["outer_shape"]["twist"]["values"][1]  # nothing else tapers
    both = C.constant_section_source(src, 0.5, 40.0, chord_slope=-0.05, rthick_slope=-0.002)["components"]["blade"]["outer_shape"]
    r0 = 0.3  # the mini source's rthick at eta 0.5
    assert both["rthick"]["values"] == [pytest.approx(r0 + 0.002 * 20.0), pytest.approx(r0 - 0.002 * 20.0)]
    assert both["chord"]["values"] == out["outer_shape"]["chord"]["values"]


def test_a_lever_sweep_on_a_prism_without_bend_twist_coupling_has_the_same_zero_at_every_lever():
    from test_l5tw_t97_shear_centre import ref_box_single

    pr = box_prism()
    rings = pr["rings"]
    n = len(rings) - 1
    res = C.lever_sweep_prism(pr, np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]), np.zeros(2), [-0.4, -0.3, -0.2, -0.1, 0.0], load_levels=[int(0.65 * n), int(0.8 * n), n], window=(0.30, 0.45),
                              inplane_rigid_groups=[rings[k] for k in range(1, len(rings) - 1)])  # the groups that touch a loaded ring are dropped for that level
    ref = ref_box_single(1.0, 0.5, 0.008, 0.002, 0.004)
    for lv in res["levels"]:
        assert lv["p0"] == pytest.approx(ref, abs=0.02)
    assert [lv["lever"] for lv in res["levels"]] == sorted(lv["lever"] for lv in res["levels"])
    assert abs(res["kappa"]) < 0.002  # m of zero position per m of lever
    assert res["e0"] == pytest.approx(ref, abs=0.02)


def test_the_constant_section_source_can_twist_and_scale_the_offset_with_the_chord():
    src = mini_source()
    out = C.constant_section_source(src, 0.5, 40.0, chord_slope=-0.05, twist_slope=-0.02, offset_slope=-0.0083)["components"]["blade"]["outer_shape"]
    tw0 = 0.2 + (0.0 - 0.2) * 0.5  # the mini source's twist at eta 0.5 (PCHIP of two points = linear)
    assert out["twist"]["values"] == [pytest.approx(tw0 + 0.02 * 20.0), pytest.approx(tw0 - 0.02 * 20.0)]  # twist(z) = tw0 + s (z - L / 2), s = -0.02 deg / m
    assert out["section_offset_y"]["values"] == [pytest.approx(0.5 + 0.0083 * 20.0), pytest.approx(0.5 - 0.0083 * 20.0)]
    assert out["chord"]["values"] == [pytest.approx(3.0 + 0.05 * 20.0), pytest.approx(3.0 - 0.05 * 20.0)]
