"""L5 T103 (odd/tasks/l5-two-way.md T93 -> T103; README logs/l5_twoway/t103/README.md): definition C = AeroDyn's torque / thrust definition applied to any per-length strip load.

Pure helpers of ``tools/l5tw_t103_def.py``: the BEM_Mod 1 load transformation of ``AeroDyn.f90:4097-4132`` (``Np`` normal to the axis rotated by ``kappa``, ``Tp`` along the root-frame tangential,
no radial coefficient, the pitching moment about the rotated axis), the lumping and hub transfer of ``Lump_Line2_to_Point`` / ``Transfer_Loads_Point_to_Point`` (through the T80 rebuild functions) and the
strip-weight evaluation of ours, each checked against a closed form.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t103_def as K  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
REBUILD = REPO / "logs/l5_twoway/t80/rebuild.json"
RUNS = Path(__import__("os").environ.get("SCRATCH", "/nonexistent")) / "l5_twoway/t80"


def straight(n=21, length=100.0, hub=4.0):
    """A straight unconed blade along +z of the p system, nodes from ``hub`` to ``hub + length``."""
    z = np.linspace(hub, hub + length, n)
    return np.column_stack([np.zeros(n), np.zeros(n), z])


# ---- the load transformation of BEM_Mod 1 -----------------------------------------------------------------------------
def test_p_loads_at_theta_zero_are_the_annulus_loads_with_the_tangential_sign_of_aerodyn():
    f, m = K.p_loads(np.array([10.0]), np.array([2.0]), np.array([-0.5]), np.zeros(1), np.zeros(1))
    assert np.allclose(f, [[10.0, -2.0, 0.0]])  # Fx = Cx q c, Fy = -Cy q c, Fz = Cz q c = 0 (AeroDyn.f90:4121-4123)
    assert np.allclose(m, [[0.0, 0.0, -0.5]])  # moment(3) = Cm q c^2 along the blade axis


def test_normal_load_is_perpendicular_to_the_axis_and_follows_theta_downwind_positive():
    th = np.radians(np.array([-9.7, 0.0, 12.4]))
    f, _ = K.p_loads(np.full(3, 7.0), np.zeros(3), np.zeros(3), th, th)
    axis = np.column_stack([np.sin(th), np.zeros(3), np.cos(th)])  # theta positive downwind (+x)
    assert np.allclose((f * axis).sum(axis=1), 0.0, atol=1e-12)
    assert np.allclose(np.linalg.norm(f, axis=1), 7.0)
    assert f[0, 2] > 0.0 > f[2, 2]  # upwind cone: the radial component is outward, downwind deflection: inward


def test_tangential_load_never_follows_the_axis_angle():
    th = np.radians(np.array([-9.7, 12.4]))
    f, _ = K.p_loads(np.zeros(2), np.array([3.0, 3.0]), np.zeros(2), th, th)
    assert np.allclose(f, [[0.0, -3.0, 0.0]] * 2)


def test_direction_and_moment_axis_angles_are_independent_arguments():
    f0, m0 = K.p_loads(np.array([5.0]), np.array([0.0]), np.array([2.0]), np.array([0.1]), np.array([-0.2]))
    f1, m1 = K.p_loads(np.array([5.0]), np.array([0.0]), np.array([2.0]), np.array([0.1]), np.array([0.3]))
    assert np.allclose(f0, f1) and not np.allclose(m0, m1)
    assert np.allclose(m0[0], 2.0 * np.array([np.sin(-0.2), 0.0, np.cos(-0.2)]))


# ---- lumping and hub transfer ------------------------------------------------------------------------------------------
def test_tangential_load_torque_is_the_first_moment_of_the_load_about_the_shaft():
    pos = straight()
    n = len(pos)
    f, m = K.p_loads(np.zeros(n), np.full(n, 3.0), np.zeros(n), np.zeros(n), np.zeros(n))
    q = K.definition_c(pos, f, m)
    z0, z1 = pos[0, 2], pos[-1, 2]
    assert q["torque_force"] == pytest.approx(3.0 * 0.5 * (z1**2 - z0**2))  # exact: the trapezoid is exact for a linear lever
    assert q["thrust"] == pytest.approx(0.0, abs=1e-9)


def test_radial_force_times_tangential_offset_enters_the_torque_with_the_offset_sign():
    pos = straight()
    pos[:, 1] = -1.5  # the blade sits 1.5 m to the -y side (edge deflection): y F_z with F_z > 0 gives a negative torque
    n = len(pos)
    th = np.full(n, np.radians(-8.0))  # upwind: the normal load has an outward radial component Np sin(8 deg)
    f, m = K.p_loads(np.full(n, 10.0), np.zeros(n), np.zeros(n), th, th)
    q = K.definition_c(pos, f, m)
    length = pos[-1, 2] - pos[0, 2]
    assert q["torque_force"] == pytest.approx(-1.5 * 10.0 * np.sin(np.radians(8.0)) * length, rel=1e-9)


def test_pitching_moment_torque_is_mp_times_sin_theta_of_the_axis_argument():
    pos = straight()
    n = len(pos)
    length = pos[-1, 2] - pos[0, 2]
    th = np.radians(-6.0)
    f, m = K.p_loads(np.zeros(n), np.zeros(n), np.full(n, -0.4), np.zeros(n), np.full(n, th))
    q = K.definition_c(pos, f, m)
    assert q["torque_full"] - q["torque_force"] == pytest.approx(-0.4 * np.sin(th) * length, rel=1e-9)
    f2, m2 = K.p_loads(np.zeros(n), np.zeros(n), np.full(n, -0.4), np.zeros(n), np.zeros(n))
    q2 = K.definition_c(pos, f2, m2)
    assert q2["torque_full"] == pytest.approx(q2["torque_force"], abs=1e-9)  # the axis along z: no shaft component


def test_reference_lengths_are_the_ones_passed_not_the_ones_of_the_positions():
    pos = straight()
    n = len(pos)
    f, m = K.p_loads(np.zeros(n), np.full(n, 3.0), np.zeros(n), np.zeros(n), np.zeros(n))
    a = K.definition_c(pos, f, m)
    b = K.definition_c(pos, f, m, L=1.01 * K.element_lengths(pos))
    assert b["torque_force"] == pytest.approx(1.01 * a["torque_force"], rel=1e-12)  # weights scale the load, the arms stay


# ---- ours: strip weights without lumping ----------------------------------------------------------------------------------
def test_strip_weights_resultants_equal_the_lumped_ones_for_a_uniform_load_and_uniform_weights():
    pos = straight(n=21)
    n = len(pos)
    h = pos[1, 2] - pos[0, 2]
    w = np.full(n, h)
    w[0] = w[-1] = 0.5 * h  # trapezoid weights of a uniform grid: the same sums as the consistent lumping of a uniform load
    f, m = K.p_loads(np.full(n, 4.0), np.full(n, 1.0), np.full(n, -0.2), np.radians(np.full(n, -5.0)), np.radians(np.full(n, -5.0)))
    a = K.definition_c(pos, f, m)
    b = K.strip_resultants(pos, f, m, w)
    for k in ("thrust", "torque_force", "torque_full"):
        assert b[k] == pytest.approx(a[k], rel=1e-12)


def test_strip_resultants_use_the_weight_of_each_strip():
    pos = straight(n=5)
    f, m = K.p_loads(np.zeros(5), np.ones(5), np.zeros(5), np.zeros(5), np.zeros(5))
    w = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    q = K.strip_resultants(pos, f, m, w)
    assert q["torque_force"] == pytest.approx(float((pos[:, 2] * w).sum()))  # -z F_y with F_y = -Tp w


# ---- the root axial force -----------------------------------------------------------------------------------------------------
def test_root_axial_force_changes_sign_with_the_direction_the_load_is_applied_along():
    np_, w = np.full(4, 100.0), np.full(4, 2.0)
    dead = K.root_axial_force(np_, w, np.radians(np.full(4, -9.0)))
    follow = K.root_axial_force(np_, w, np.radians(np.full(4, +8.0)))
    assert dead == pytest.approx(800.0 * np.sin(np.radians(9.0))) and dead > 0.0
    assert follow == pytest.approx(-800.0 * np.sin(np.radians(8.0))) and follow < 0.0


# ---- bookkeeping --------------------------------------------------------------------------------------------------------------
def test_d_pp_is_flexible_over_rigid_minus_one_in_percent_of_each_channel():
    d = K.d_pp({"torque": 19.0, "thrust": 2.0}, {"torque": 20.0, "thrust": 2.5})
    assert d["D2"] == pytest.approx(-5.0) and d["D3"] == pytest.approx(-20.0)


def test_resample_is_pchip_clamped_and_exact_on_nodes():
    z = np.linspace(0, 10, 6)
    v = z**2
    out = K.resample(z, v, np.array([-1.0, 0.0, 4.0, 11.0]))
    assert out[0] == pytest.approx(0.0) and out[2] == pytest.approx(16.0) and out[3] == pytest.approx(100.0)


def test_theta_is_precone_plus_cant_in_radians():
    assert K.theta(-4.0, np.array([-5.74, 12.42])) == pytest.approx(np.radians([-9.74, 8.42]))


# ---- end-to-end control on the stored AeroDyn twins (skipped without the stored run outputs) --------------------------------
@pytest.mark.skipif(not (REBUILD.exists() and (RUNS / "flex/run.out").exists()), reason="stored T80 twin outputs not available")
def test_definition_c_applied_to_aerodyns_own_node_loads_reproduces_the_stored_rebuild():
    d = K.aerodyn_node_loads(RUNS)
    stored = json.load(open(REBUILD))
    for case in ("flex", "rigid"):
        got = K.definition_c(d[case]["pos"], d[case]["f"], d[case]["m"])
        want = stored["values"]["rebuilt_full"][case]["torque"] / 3.0
        assert got["torque_full"] == pytest.approx(want, rel=2e-3)  # mean-of-loads vs mean-of-products (windows), the stored rebuild is per sample
    dd = K.d_pp({"torque": K.definition_c(d["flex"]["pos"], d["flex"]["f"], d["flex"]["m"])["torque_full"], "thrust": 1.0}, {"torque": K.definition_c(d["rigid"]["pos"], d["rigid"]["f"], d["rigid"]["m"])["torque_full"], "thrust": 1.0})
    assert dd["D2"] == pytest.approx(stored["D_rebuilt_full"]["D2"], abs=0.02)
