"""L5 two-way T109: the pure parts of ``tools/l5tw_t109.py`` (pre-set ``logs/l5_twoway/t109/README.md``, sha256 in ``preset_sha256.txt``)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t14_core as K14  # noqa: E402
import l5tw_t100_core as C100  # noqa: E402
import l5tw_t101_tb as TB  # noqa: E402
import l5tw_t109 as T9  # noqa: E402


# ---------------------------------------------------------------------------------------------------------------- the blade file
def _blade_text(n=3, k36=False):
    rng = np.random.default_rng(7)
    eta = np.linspace(0.0, 1.0, n)
    K = rng.uniform(1.0, 2.0, (n, 6, 6))
    K = 0.5 * (K + K.transpose(0, 2, 1))
    if not k36:
        K[:, 2:5, 5] = 0.0
        K[:, 5, 2:5] = 0.0
    M = rng.uniform(1.0, 2.0, (n, 6, 6))
    return K14.format_blade(["header", f"{K14.MARK}"], eta, K, M)


def test_count_axial_bend_twist_entries_counts_k36_k46_k56_and_transposes_only():
    assert T9.count_axial_bend_twist_entries(_blade_text(n=3)) == 0  # K16, K26, K66 and the rest are non-zero but are not counted
    assert T9.count_axial_bend_twist_entries(_blade_text(n=3, k36=True)) == 3 * 6  # 3 entries and their transposes at each of 3 stations


def test_the_stored_0r_blade_has_no_axial_or_bend_twist_coupling():
    """README addendum 1: the table the whole of L225 / T101b calls 'BeamDyn with K36 = K46 = K56 = 0' is exactly that."""
    assert T9.count_axial_bend_twist_entries(T9.BLADE_0R.read_text()) == 0
    K = K14.parse_blade(T9.BLADE_0R.read_text())[2]
    assert np.count_nonzero(K[:, :2, 5]) > 0  # the shear-twist couplings K16, K26 ARE there


# ---------------------------------------------------------------------------------------------------------------- BeamDyn runs: odd / even parts
def test_odd_even_parts_of_a_plus_minus_pair():
    odd, even = T9.odd_even(0.30, -0.26)
    assert odd == pytest.approx(0.28) and even == pytest.approx(0.02)
    assert T9.nonlinearity_ratio(0.30, -0.26) == pytest.approx(0.04 / 0.56)
    assert T9.nonlinearity_ratio(0.1, -0.1) == 0.0
    assert T9.nonlinearity_ratio(0.0, 0.0) == 0.0  # no response, no nonlinearity to report


# ---------------------------------------------------------------------------------------------------------------- production moments and the bend part
def test_section_moment_is_the_moment_of_the_outboard_forces_about_the_reference_point():
    X = np.array([[0.0, 0.0, 10.0], [1.0, 0.0, 20.0], [5.0, 5.0, 2.0]])
    F = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 2.0], [100.0, 100.0, 100.0]])  # the third is inboard of z0 = 5
    r_ref = np.array([0.0, 0.0, 5.0])
    M = T9.section_moment(X, F, r_ref, 5.0)
    # (0,0,5) x (0,1,0) = (-5, 0, 0);  (1,0,15) x (0,0,2) = (0*2-15*0, 15*0-1*2, 0) = (0, -2, 0)
    assert M == pytest.approx(np.array([-5.0, -2.0, 0.0]))


def test_simpson_weights_are_one_four_one_over_six():
    vals = {1.0: np.array([6.0, 0.0]), 2.0: np.array([0.0, 6.0]), 3.0: np.array([0.0, 0.0])}
    assert T9.simpson(lambda z: vals[z], 1.0, 2.0, 3.0) == pytest.approx(np.array([1.0, 4.0]))
    # exact for a quadratic: int_0^2 z^2 dz / 2 = 4/3
    assert T9.simpson(lambda z: np.array([z * z]), 0.0, 1.0, 2.0) == pytest.approx(np.array([4.0 / 3.0]))


def test_p_bt_is_the_moment_weighted_sum_of_the_unit_differences():
    D = np.array([-0.0452, -0.0082])  # deg per M0 about x, y
    M = np.array([6.0e5, -3.0e5])  # N m, M0 = 3e5 -> weights 2, -1
    assert T9.p_bt(D, M, 3.0e5) == pytest.approx(2 * -0.0452 + 1 * 0.0082)


def test_axis_split_projects_on_the_axes_of_the_force_sweep_and_adds_up():
    h = np.array([-0.0288791323952086, 0.9995829108743807, 0.0])
    D, M = np.array([0.4, -0.2]), np.array([1.0e6, 2.0e6])
    p1, p2 = T9.axis_split(D, M, h, 3.0e5)
    assert p1 + p2 == pytest.approx(T9.p_bt(D, M, 3.0e5))  # the two axes are an orthonormal basis of the transverse plane
    u1 = np.cross([0.0, 0.0, 1.0], h)  # the moment axis of a force along h at a positive lever
    assert p1 == pytest.approx(float(D @ u1[:2]) * float(M @ u1[:2]) / 3.0e5)


def test_segment_increment_and_cumulative_sum():
    theta = {"0.4": 0.1, "0.5": 0.3, "0.6": 0.7}
    assert T9.seg_increment(theta, 0.4, 0.5) == pytest.approx(0.2)
    assert T9.seg_increment(theta, 0.5, 0.6) == pytest.approx(0.4)
    assert T9.cumulative({"0.4-0.5": 0.1, "0.5-0.6": -0.3, "0.6-0.7": 0.2}, upto=0.7) == pytest.approx(0.0)
    assert T9.cumulative({"0.4-0.5": 0.1, "0.5-0.6": -0.3, "0.6-0.7": 0.2}, upto=0.6) == pytest.approx(-0.2)


# ---------------------------------------------------------------------------------------------------------------- the classes of README section 5
EPS8, EPS95, REST8, REST95 = 0.1288, 0.2014, 0.4962, 0.5748


def test_explained_inside_p_rest_plus_minus_eps_inclusive():
    r = T9.classify_row(A=REST8 - EPS8, p_rest=REST8, eps=EPS8)
    assert r["class"] == "EXPLAINED" and r["overshoot"] is False and r["U"] == pytest.approx(EPS8)
    assert T9.classify_row(A=REST8, p_rest=REST8, eps=EPS8)["class"] == "EXPLAINED"
    assert T9.classify_row(A=REST8 + EPS8, p_rest=REST8, eps=EPS8)["class"] == "EXPLAINED"
    assert T9.classify_row(A=REST8 - EPS8 - 1e-4, p_rest=REST8, eps=EPS8)["class"] == "PARTLY"  # a hair outside


def test_partly_when_a_measurable_positive_part_falls_short():
    r = T9.classify_row(A=0.20, p_rest=REST8, eps=EPS8)
    assert r["class"] == "PARTLY" and r["overshoot"] is False and r["U"] == pytest.approx(REST8 - 0.20)


def test_overshoot_is_partly_and_flagged_never_explained():
    r = T9.classify_row(A=REST8 + EPS8 + 0.05, p_rest=REST8, eps=EPS8)
    assert r["class"] == "PARTLY" and r["overshoot"] is True and r["U"] < -EPS8


def test_contradicted_when_a_is_below_the_tolerance_including_negative_and_the_implied_remainder_is_reported():
    neg = T9.classify_row(A=-0.568, p_rest=REST8, eps=EPS8)
    assert neg["class"] == "CONTRADICTED" and neg["U"] == pytest.approx(REST8 + 0.568)
    assert T9.classify_row(A=0.0299, p_rest=REST8, eps=EPS8)["class"] == "CONTRADICTED"
    assert T9.classify_row(A=0.03, p_rest=REST8, eps=EPS8)["class"] == "PARTLY"  # exactly TOL counts


def test_w3_cannot_exceed_partly_when_the_unmeasured_tip_segment_is_not_bounded():
    inside = T9.classify_row(A=REST95, p_rest=REST95, eps=EPS95, tip_bound=0.10)
    assert inside["class"] == "EXPLAINED"  # bound exactly 0.10 allowed
    capped = T9.classify_row(A=REST95, p_rest=REST95, eps=EPS95, tip_bound=0.1001)
    assert capped["class"] == "PARTLY" and capped["capped_by_tip_bound"] is True
    assert T9.classify_row(A=-0.2, p_rest=REST95, eps=EPS95, tip_bound=0.5)["class"] == "CONTRADICTED"  # the cap never raises or lowers a lower class


def test_less_favourable_of_two_states():
    assert T9.less_favourable("EXPLAINED", "PARTLY") == "PARTLY"
    assert T9.less_favourable("CONTRADICTED", "EXPLAINED") == "CONTRADICTED"
    assert T9.less_favourable("PARTLY", "PARTLY") == "PARTLY"


def test_carry_class_of_the_quoted_prediction_segment():
    assert T9.carry_class(0.042) == "CARRIES"
    assert T9.carry_class(0.012) == "CARRIES" and T9.carry_class(0.072) == "CARRIES"  # closed at |p - 0.042| <= 0.03
    assert T9.carry_class(0.0719) == "CARRIES" and T9.carry_class(0.0721) == "OVERSHOOT"
    assert T9.carry_class(0.0119) == "NOT CARRIED" and T9.carry_class(-0.39) == "NOT CARRIED"


def test_tip_bound_uses_the_largest_unit_difference_of_the_segment_inboard():
    b = T9.tip_bound(D_inboard=np.array([-0.3, 0.1]), M_tip=np.array([2.0e5, -6.0e5]), m0=3.0e5)
    assert b == pytest.approx(0.3 * (2.0e5 / 3.0e5) + 0.1 * (6.0e5 / 3.0e5))


def test_cm_z_lever_independence_rule():
    assert T9.cm_z_ok(0.20, 0.215) is True  # 0.015 <= max(0.03, 0.02)
    assert T9.cm_z_ok(0.50, 0.56) is False  # 0.06 > max(0.03, 0.05)
    assert T9.cm_z_ok(0.50, 0.55) is True  # 0.05 <= 0.05
    assert T9.cm_z_ok(0.01, 0.039) is True  # the 0.03 floor


# ---------------------------------------------------------------------------------------------------------------- controls
def test_max_abs_difference_over_nested_readings():
    a = {"theta": {"skin": [{"0.4": 1.0, "0.5": 2.0}], "all": [{"0.4": 1.5, "0.5": 2.5}]}}
    b = {"theta": {"skin": [{"0.4": 1.0, "0.5": 2.0 + 3e-7}], "all": [{"0.4": 1.5, "0.5": 2.5}]}}
    assert T9.max_reading_difference(a, b) == pytest.approx(3e-7)
    with pytest.raises(KeyError):
        T9.max_reading_difference(a, {"theta": {"skin": [{"0.4": 1.0}], "all": [{"0.4": 1.5}]}})  # a stored radius missing: never silently skipped


def test_max_relative_difference_of_runs():
    new = {"a": {"0.4": 1.0, "0.5": 2.0}, "b": {"0.4": -4.0}}
    ref = {"a": {"0.4": 1.0, "0.5": 2.0 * (1 + 2e-7)}, "b": {"0.4": -4.0}}
    assert T9.max_relative_difference(new, ref) == pytest.approx(2e-7 / (1 + 2e-7), rel=1e-6)
    with pytest.raises(KeyError):
        T9.max_relative_difference({"a": {"0.4": 1.0}}, {"a": {"0.4": 1.0}, "c": {"0.4": 1.0}})


def test_t98_comparison_sign_and_ratio_rules():
    # sign wherever the stored magnitude exceeds 0.003; ratio window only where asked
    ok = T9.t98_shell_check(new={"0.5": -0.0035, "0.6": -0.0090, "0.7": -0.0200}, stored={"0.5": -0.0040, "0.6": -0.0084, "0.7": -0.0184}, ratio_at=())
    assert ok["pass"] is True
    wrong_sign = T9.t98_shell_check(new={"0.5": 0.0035, "0.6": -0.0090, "0.7": -0.0200}, stored={"0.5": -0.0040, "0.6": -0.0084, "0.7": -0.0184}, ratio_at=())
    assert wrong_sign["pass"] is False
    small = T9.t98_shell_check(new={"0.5": 0.001}, stored={"0.5": -0.002}, ratio_at=())  # |stored| <= 0.003: no sign test
    assert small["pass"] is True
    ratio = T9.t98_shell_check(new={"0.6": -0.0700, "0.7": -0.2400}, stored={"0.6": -0.0603, "0.7": -0.1788}, ratio_at=("0.6", "0.7"))
    assert ratio["pass"] is False and ratio["ratios"]["0.7"] == pytest.approx(0.2400 / 0.1788)  # 1.342 > 1.33
    assert T9.t98_shell_check(new={"0.7": -0.2300}, stored={"0.7": -0.1788}, ratio_at=("0.7",))["pass"] is True  # 1.286 inside [0.75, 1.33]


# ---------------------------------------------------------------------------------------------------------------- the moment through the composed operator (physical check)
@pytest.fixture(scope="module")
def prism():
    corners = np.array([[-0.5, -0.3], [0.5, -0.3], [0.5, 0.3], [-0.5, 0.3]])
    pr = C100.thin_wall_prism(corners, thickness=[0.01] * 4, n_per_wall=3, length=6.0, n_z=12, E=70.0e9, nu=0.3)
    n = pr["K"].shape[0]
    free = np.ones(n, bool)
    for i in pr["rings"][0]:
        free[6 * i:6 * i + 6] = False
    return pr, free


def test_moment_load_vector_puts_the_moment_on_the_master_rotation_dofs_and_nothing_else():
    R = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])  # 90 deg about z
    f = T9.moment_load_vector(n_dof=24, dpn=6, master=2, m_blade=np.array([3.0e5, 0.0, 0.0]), rotation=R)
    assert f[12:15].tolist() == [0.0, 0.0, 0.0]  # no force
    assert f[15:18] == pytest.approx(np.array([0.0, 3.0e5, 0.0]))  # the rotor-frame vector is R m
    assert np.count_nonzero(np.delete(f, np.arange(15, 18))) == 0


@pytest.mark.parametrize("axis, force_axis, sign", [(0, 1, -1.0), (1, 0, +1.0)])
def test_a_pure_moment_agrees_with_the_force_path_by_cantilever_reciprocity_in_the_applied_sense(prism, axis, force_axis, sign):
    """The same operator, two load types: a force F at the rigid load ring (T101b's validated wrench path) and a pure moment M.  For a cantilever the rotation of the loaded section is ``F L^2 / (2 E I)`` under the
    force and ``M L / (E I)`` under the moment, so ``theta(F) / theta(M) = sign F L / (2 M)`` whatever E I is (the sign: a force along y at height z loads the span with ``M_x = -z F``, along x with ``M_y = +z F``);
    prior 3 % (rotation of a section, independent of shear).  The absolute E I of this discrete prism is NOT used: its bending stiffness is 1.2x the hand thin-wall value, which a pure axial check
    (N L / E A to 1e-11) shows is not an E or thickness error."""
    pr, free = prism
    groups = [np.asarray(g) for g in pr["rings"][1:]]
    ring = pr["rings"][9]
    op = TB.compose_operator(pr["X"], pr["K"], free, ring, groups, span_dir=(0.0, 0.0, 1.0))
    solver = C100.scipy_solver(op["KB"], op["free_B"])
    n, m = pr["K"].shape[0], int(ring[0])
    L = float(pr["X"][m, 2] - pr["X"][pr["rings"][0][0], 2])
    cen = np.array([0.0, 0.0, pr["X"][m, 2]])  # the load acts on the section centroid: no torque
    fvec = np.zeros(3)
    fvec[force_axis] = 1.0e4
    F, M = C100.wrench_at_master(fvec, cen, pr["X"][m])
    f_force = np.zeros(n)
    f_force[6 * m:6 * m + 3], f_force[6 * m + 3:6 * m + 6] = F, M
    mom = np.zeros(3)
    mom[axis] = 1.0e4
    f_mom = T9.moment_load_vector(n, 6, m, mom, np.eye(3))
    th = {}
    for name, f in (("force", f_force), ("moment", f_mom)):
        u = op["T"] @ solver(op["T"].T @ f)
        th[name] = np.column_stack([u[3::6], u[4::6], u[5::6]])[m]
    assert th["moment"][axis] > 0.0  # the rotation has the sense of the applied moment
    assert th["force"][axis] / th["moment"][axis] == pytest.approx(sign * 1.0e4 * L / (2.0 * 1.0e4), rel=0.03)
    other = [i for i in range(3) if i != axis]
    assert np.abs(th["moment"][other]).max() <= 1e-6 * th["moment"][axis]  # no cross rotation for a doubly symmetric section


# ---------------------------------------------------------------------------------------------------------------- the BeamDyn plan
def test_bd_plan_has_the_runs_of_the_readme_and_no_duplicates():
    plan = T9.bd_plan()
    assert len(plan) == 30 and len(set(plan)) == 30
    assert len({T9.run_key(*p) for p in plan}) == 30
    for om in ("on", "off"):
        for z in (108.0, 113.0):
            for n in ("Mxp", "Mxm", "Myp", "Mym"):
                assert (om, "full", z, n) in plan  # the pair at +- M0, both preload states, both levels
            for n in ("Fx", "Fy", "Mz"):
                assert (om, "full", z, n) in plan  # T101b's force loads, the reproduction control CR2
    assert ("on", "full", 100.0, "Mxp") in plan and ("on", "full", 100.0, "Myp") in plan  # CBD against the T98 tip pipeline
    assert {p[1] for p in plan} == {"full"}  # one blade: the 0R table has nothing to zero


def test_bd_loads_are_the_t101b_forces_and_plus_minus_m0_moments():
    F, M = T9.bd_load("Fy")
    assert F.tolist() == [0.0, 2.0e4, 0.0] and not M.any()
    assert T9.bd_load("Mz")[1].tolist() == [0.0, 0.0, 3.0e4]
    assert T9.bd_load("Mxp")[1].tolist() == [3.0e5, 0.0, 0.0] and T9.bd_load("Mym")[1].tolist() == [0.0, -3.0e5, 0.0]
    assert not T9.bd_load("Mxm")[0].any()  # a pure moment carries no force
