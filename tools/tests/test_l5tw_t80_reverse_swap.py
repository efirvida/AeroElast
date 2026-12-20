"""L5 T80 (odd/tasks/l5-two-way.md T78 -> T80, S5 S11; spec odd/tasks/l5-causal-study.md H.2 test 2): AeroDyn on OUR mean deformed geometry.

Pure helpers of ``tools/l5tw_t80_reverse_swap.py``: the geometry the participant hands the BEM -> the AeroDyn blade-file field, the AeroDyn node positions in the rotor-plane (p) system, the Line2 -> Point load
lumping of ``ModMesh_Mapping.f90`` (``Lump_Line2_to_Point`` + ``Transfer_Loads_Point_to_Point``), the rebuild of ``RtAeroMxh`` / ``RtAeroFxh`` from node outputs, the gate, D in pp, the pre-set reading of H.2 test 2.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t80_reverse_swap as K  # noqa: E402


# ---- geometry in the p system -------------------------------------------------------------------------------------
def test_p_frame_positions_precone_up_wind_tilts_the_tip_toward_negative_x():
    """AeroDyn reference position = root + (BlCrvAC, BlSwpAC, BlSpn) in the blade-root system (AeroDyn.f90:1319-1321), root at HubRad along the coned axis; precone -4 deg (upwind): the tip has x_p < 0.
    Hand case: node (crv 10, swp 1, span 100), HubRad 4: x_p = 10 cos(-4) + 104 sin(-4) = 2.720965, y_p = 1, z_p = -10 sin(-4) + 104 cos(-4) = 104.444231."""
    pos = K.p_frame_positions(np.array([0.0, 100.0]), np.array([0.0, 10.0]), np.array([0.0, 1.0]), 4.0, -4.0)
    assert pos.shape == (2, 3)
    assert pos[1] == pytest.approx([2.720965, 1.0, 104.444231], abs=1e-5)
    assert pos[0] == pytest.approx([4.0 * np.sin(np.radians(-4.0)), 0.0, 4.0 * np.cos(np.radians(-4.0))], abs=1e-12)
    assert pos[0, 0] < 0.0


def test_element_lengths_are_the_distances_between_consecutive_nodes_not_the_span_steps():
    """``det_jac = |p2 - p1| / 2`` (ModMesh.f90:2233): a node pair 3 m out of plane and 4 m along the span is 5 m long, not 4."""
    pos = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 4.0], [3.0, 0.0, 14.0]])
    assert K.element_lengths(pos) == pytest.approx([5.0, 10.0])


# ---- Line2 -> Point lumping ---------------------------------------------------------------------------------------
def test_lump_consistent_uniform_and_linear_loads():
    """``Lump_Line2_to_Point``: F1 = L (2 f1 + f2) / 6, F2 = L (f1 + 2 f2) / 6 per element, summed on shared nodes.  Uniform f over L = 2: each node 1 f L / 2.  Linear 0 -> 3 over L = 6: (3, 6), sum 9 = L (f1 + f2) / 2."""
    assert K.lump_consistent(np.array([2.0]), np.array([[1.0], [1.0]])).ravel() == pytest.approx([1.0, 1.0])
    assert K.lump_consistent(np.array([6.0]), np.array([[0.0], [3.0]])).ravel() == pytest.approx([3.0, 6.0])
    two = K.lump_consistent(np.array([2.0, 4.0]), np.array([[1.0], [1.0], [1.0]])).ravel()
    assert two == pytest.approx([1.0, 3.0, 2.0])  # the middle node carries half of each element


def test_lump_consistent_acts_on_the_node_axis_of_batched_vectors():
    f = np.zeros((5, 3, 3, 3))  # (samples, blades, nodes, components)
    f[..., 0] = 2.0
    out = K.lump_consistent(np.array([4.0, 4.0]), f)
    assert out.shape == (5, 3, 3, 3)
    assert out[0, 0, :, 0] == pytest.approx([4.0, 8.0, 4.0])


def test_rebuild_blade_two_nodes_hand_case():
    """Nodes on the p z axis at z = 10 and 20 (length 10), tangential line load f_y = -2 N/m (driving), f_x = 5 N/m, moment m_x = 1 N m/m.
    Lumped F = (-10, -10) in y, (25, 25) in x, M_x = (5, 5).  torque (force only) = -z F_y = 10 * 10 + 20 * 10 = 300; with the moments +10; thrust 50."""
    pos = np.array([[0.0, 0.0, 10.0], [0.0, 0.0, 20.0]])
    L = K.element_lengths(pos)
    f = np.zeros((1, 2, 3))
    f[..., 0], f[..., 1] = 5.0, -2.0
    m = np.zeros((1, 2, 3))
    m[..., 0] = 1.0
    r = K.rebuild_blade(pos, L, f, m)
    assert r["torque_force"] == pytest.approx([300.0])
    assert r["torque_full"] == pytest.approx([310.0])
    assert r["thrust"] == pytest.approx([50.0])


def test_rebuild_blade_radial_force_has_a_lever_in_the_tangential_offset():
    """A radial force (f_z) at the tangential offset y gives torque + y F_z: node at (0, 2, 10) and (0, 2, 20), f_z = 3 N/m over L = 10 -> F_z = 15 each -> torque 2 * 30 = 60."""
    pos = np.array([[0.0, 2.0, 10.0], [0.0, 2.0, 20.0]])
    f = np.zeros((1, 2, 3))
    f[..., 2] = 3.0
    r = K.rebuild_blade(pos, K.element_lengths(pos), f, np.zeros_like(f))
    assert r["torque_force"] == pytest.approx([60.0])


def test_rotor_rebuild_sums_the_blades_per_sample():
    pos = np.array([[0.0, 0.0, 10.0], [0.0, 0.0, 20.0]])
    f = np.zeros((4, 3, 2, 3))
    f[..., 0] = 5.0
    f[:, 1, :, 0] = 10.0  # blade 2 loaded twice as much
    r = K.rebuild_rotor(pos, K.element_lengths(pos), f, np.zeros_like(f))
    assert r["thrust"] == pytest.approx(np.full(4, 50.0 + 100.0 + 50.0))


# ---- reading the output file --------------------------------------------------------------------------------------
def test_node_channel_reads_blade_node_columns_in_order():
    names = ["Time", "AB1N001Fxp", "AB1N002Fxp", "AB2N001Fxp", "AB2N002Fxp", "AB1N001Fyp"]
    data = np.array([[0.0, 1.0, 2.0, 3.0, 4.0, 9.0], [0.1, 5.0, 6.0, 7.0, 8.0, 9.0]])
    out = K.node_channel(names, data, "Fxp", 2, 2)
    assert out.shape == (2, 2, 2)
    assert out[0].tolist() == [[1.0, 2.0], [3.0, 4.0]]
    assert out[1].tolist() == [[5.0, 6.0], [7.0, 8.0]]
    with pytest.raises(KeyError):
        K.node_channel(names, data, "Fzp", 2, 2)


def test_last_rev_mask_is_the_whole_revolution_ending_at_tmax():
    t = np.arange(0.0, 60.0 + 1e-9, 0.01)
    m = K.last_rev_mask(t)
    assert t[m][-1] == pytest.approx(60.0)
    assert m.sum() == 794  # (60 - 7.9365, 60] on a 0.01 grid, the window of the T65 / T3 reads


# ---- D, gate, reading ---------------------------------------------------------------------------------------------
def test_d_pp_is_flexible_minus_rigid_in_percent_of_rigid():
    d = K.d_pp({"torque": 98.0, "thrust": 90.0, "power": 49.0}, {"torque": 100.0, "thrust": 100.0, "power": 50.0})
    assert d == {"D1": pytest.approx(-2.0), "D2": pytest.approx(-2.0), "D3": pytest.approx(-10.0)}


def test_rebuild_gate_passes_on_equal_values_and_fails_when_d_misses_by_more_than_0p05_pp():
    chan = {"flex": {"torque": 98.0, "thrust": 90.0}, "rigid": {"torque": 100.0, "thrust": 100.0}}
    ok = K.rebuild_gate(chan, chan)
    assert ok["pass"] is True and ok["max_abs_pct"] == 0.0 and ok["max_D_pp"] == 0.0
    bad = {"flex": {"torque": 98.0 * 1.0006, "thrust": 90.0}, "rigid": {"torque": 100.0, "thrust": 100.0}}
    g = K.rebuild_gate(bad, chan)
    assert g["pass"] is False
    assert g["max_D_pp"] == pytest.approx(0.0006 * 98.0, rel=1e-6)  # D1/D2 moved by 0.0588 pp (> 0.05)
    small = {"flex": {"torque": 98.0 * 1.0003, "thrust": 90.0}, "rigid": {"torque": 100.0, "thrust": 100.0}}
    assert K.rebuild_gate(small, chan)["pass"] is True  # 0.03 % and 0.029 pp


def test_rebuild_gate_also_limits_the_absolute_miss_of_each_value():
    """Both rebuilt values 0.06 % high: D unchanged, but the rebuilt RtAeroMxh itself is off by more than 0.05 %: the gate fails."""
    chan = {"flex": {"torque": 98.0, "thrust": 90.0}, "rigid": {"torque": 100.0, "thrust": 100.0}}
    rb = {"flex": {"torque": 98.0 * 1.0006, "thrust": 90.0}, "rigid": {"torque": 100.0 * 1.0006, "thrust": 100.0}}
    g = K.rebuild_gate(rb, chan)
    assert g["max_D_pp"] < 0.01 and g["max_abs_pct"] == pytest.approx(0.06, abs=1e-9)
    assert g["pass"] is False


@pytest.mark.parametrize(
    "d1, d3, branch",
    [(-3.26, -11.25, "AERO_OR_DEFINITION"), (-3.0099, -11.25, "UNRESOLVED"), (-3.51, -11.25, "AERO_OR_DEFINITION"), (-3.5101, -11.25, "UNRESOLVED"), (-4.36, -11.15, "HANDOFF_ARTEFACT"),
     (-4.16, -11.15, "HANDOFF_ARTEFACT"), (-4.1599, -11.15, "UNRESOLVED"), (-4.5601, -11.15, "UNRESOLVED"), (-3.9, -11.15, "UNRESOLVED")],
)
def test_classify_reading_h2_test2_windows_exactly_as_written(d1, d3, branch):
    """H.2 test 2: D1 within 0.25 of -3.26 -> aero response / definition; within 0.2 of -4.36 -> hand-off artefact (audit the instrument); else unresolved."""
    assert K.classify_reading(d1, d3)["branch"] == branch


def test_classify_reading_reports_the_d3_window_next_to_the_branch():
    assert K.classify_reading(-3.26, -11.25)["D3_in_aero_window"] is True
    assert K.classify_reading(-3.26, -11.46)["D3_in_aero_window"] is False
    assert K.classify_reading(-3.26, -11.45)["D3_in_aero_window"] is True


def test_artefact_check_is_the_t44_lag_ratio_and_vanishes_below_0p05():
    """lambda = median over r/R >= 0.3 of (STVz / -STVy) / (Omega DT / 2); tight coupling gives ~1, loose ~0 (T44 section 20)."""
    omega, dt = 0.7917, 0.01
    rr = np.array([0.1, 0.4, 0.6, 0.9])
    stvy = np.array([-10.0, -30.0, -50.0, -70.0])
    tight = K.artefact_check(0.99 * (omega * dt / 2.0) * -stvy, stvy, rr, omega, dt)
    assert tight["lambda"] == pytest.approx(0.99) and tight["vanishes"] is False
    loose = K.artefact_check(-0.003 * (omega * dt / 2.0) * -stvy, stvy, rr, omega, dt)
    assert loose["vanishes"] is True


# ---- the field our BEM receives -> AeroDyn blade-file field -------------------------------------------------------
class _Station:
    def __init__(self, prebend, sweep):
        self.prebend, self.sweep = prebend, sweep


class _BladeAero:
    stations = [_Station(-1.0, 0.1), _Station(-2.0, 0.2), _Station(-3.0, 0.3)]


class _Part:
    """Stub with the five members ``fed_channels`` reads; the arrays are what the production participant would return for a field."""

    _ref_r = np.array([10.0 + 3.97, 50.0 + 3.97, 100.0 + 3.97])
    _ref_twist = np.radians([5.0, 2.0, 0.0])
    _blade_aero = _BladeAero()

    def _compute_deformed_geometry(self, up):
        return self._ref_r + np.array([0.0, -0.5, -1.5]), self._ref_twist + np.radians([0.0, -0.4, -1.0])

    def _compute_deformed_prebend(self, up):
        return np.array([-1.0, -2.0 + 3.0, -3.0 + 14.0])

    def _compute_deformed_presweep(self, up):
        return np.array([0.1, 0.2 - 0.3, 0.3 - 1.2])


def test_fed_channels_are_the_increments_the_bem_receives_over_the_reference_per_strip():
    f = K.fed_channels(_Part(), None, hub=3.97)
    assert f["z"] == pytest.approx([10.0, 50.0, 100.0])
    assert f["axial"] == pytest.approx([0.0, -0.5, -1.5])  # r_def - r_ref (second-order shortening included, the deformed point of the axis)
    assert f["flap"] == pytest.approx([0.0, 3.0, 14.0])  # fed prebend - reference prebend
    assert f["edge"] == pytest.approx([0.0, -0.3, -1.2])  # fed presweep - reference sweep, +TE (AeroDyn BlSwpAC sense)
    assert f["tw_ad"] == pytest.approx([0.0, -0.4, -1.0])  # BEM twist sense = AeroDyn Theta - BlTwist sense (T30 / T31), degrees


def test_fed_channels_refuses_a_participant_with_the_edge_or_flap_channel_off():
    class Off(_Part):
        def _compute_deformed_prebend(self, up):
            return None

    with pytest.raises(ValueError, match="deformed_precurve"):
        K.fed_channels(Off(), None, hub=3.97)


def test_strips_to_ad_field_reproduces_the_strip_values_at_the_strip_heights_and_clamps_the_ends():
    strips = {"z": np.array([10.0, 50.0, 100.0]), "flap": np.array([0.0, 3.0, 14.0]), "edge": np.array([0.0, -0.3, -1.2]), "axial": np.array([0.0, -0.5, -1.5]), "tw_ad": np.array([0.0, -0.4, -1.0])}
    z_ad = np.array([0.0, 10.0, 50.0, 100.0, 117.0])
    f = K.strips_to_ad_field(z_ad, strips)
    assert f["z"].tolist() == z_ad.tolist()
    assert f["flap"][1:4] == pytest.approx([0.0, 3.0, 14.0])
    assert f["flap"][0] == pytest.approx(0.0) and f["flap"][4] == pytest.approx(14.0)  # clamped like T31's ``shape_at``
    assert f["axial"][2] == pytest.approx(-0.5) and f["tw_ad"][3] == pytest.approx(-1.0) and f["edge"][2] == pytest.approx(-0.3)


# ---- deck edits ---------------------------------------------------------------------------------------------------
AD_TEXT = """a header
1                      BldNd_BladesOut     - Number of blades to output all node information at.  Up to number of blades on turbine. (-)
   "All"          BldNd_BlOutNd       - Future feature will allow selecting a portion of the nodes to output.  Not implemented yet. (-)
                  OutList             - The next line(s) contains a list of output parameters.  (-)
Vrel
Fx
END (the word "END" must appear in the first 3 columns of this last OutList line in the optional nodal output section)
"""


def test_add_node_outputs_sets_three_blades_and_adds_the_p_system_channels_once():
    out = K.add_node_outputs(AD_TEXT, ["Fxp", "Fyp"])
    lines = out.splitlines()
    assert lines[1].split()[:2] == ["3", "BldNd_BladesOut"]
    assert lines[4:8] == ["Vrel", "Fx", "Fxp", "Fyp"] and lines[8].startswith("END (the word")
    with pytest.raises(ValueError):
        K.add_node_outputs(out, ["Fxp"])
    # nothing else changed: the diff against the input is the blade count line and the two inserted channels
    assert [ln for ln in lines if ln not in AD_TEXT.splitlines()] == [lines[1], "Fxp", "Fyp"]


BLADE_TEXT = """header
   2   NumBlNds   - Number of blade nodes (-)
        BlSpn        BlCrvAC        BlSwpAC      BlCrvAng       BlTwist        BlChord      BlAFID
         (m)           (m)            (m)         (deg)         (deg)            (m)         (-)
 0.0  0.0  -0.1  0.0  15.5  5.2  1
 117.0  -14.0  -0.2  -3.0  0.5  2.0  30
"""


def test_ad_blade_nodes_reads_the_five_geometry_columns():
    n = K.ad_blade_nodes(BLADE_TEXT)
    assert n["z"].tolist() == [0.0, 117.0] and n["crv"].tolist() == [0.0, -14.0] and n["swp"].tolist() == [-0.1, -0.2]
    assert n["ang"].tolist() == [0.0, -3.0] and n["twist"].tolist() == [15.5, 0.5]


def test_ed_value_reads_one_keyed_line_and_refuses_a_missing_or_repeated_key():
    ed = "7.56  RotSpeed - x\n3.97  HubRad - y\n-4.0  PreCone(1) - z\n"
    assert K.ed_value(ed, "HubRad") == 3.97 and K.ed_value(ed, "PreCone(1)") == -4.0
    with pytest.raises(ValueError):
        K.ed_value(ed, "ShftTilt")
    with pytest.raises(ValueError):
        K.ed_value(ed + "1.0  HubRad - again\n", "HubRad")


def test_control_against_the_loose_reference_passes_within_1e_4_and_names_the_worst_channel():
    """The rigid twin equals T44's loose-coupled rigid reference (same deck, ModCoupling 1) to 0.01 %: a failure says the twin build, not the field, differs."""
    ref = {"thrust": 2.48382e6, "torque": 20.06e6, "power": 15.884e6}
    same = K.control_vs_reference(dict(ref), ref)
    assert same["pass"] is True and same["max_abs_pct"] == 0.0
    off = K.control_vs_reference({**ref, "power": ref["power"] * 1.0002}, ref)
    assert off["pass"] is False and off["worst"] == "power" and off["max_abs_pct"] == pytest.approx(0.02, abs=1e-9)


def test_strips_to_ad_field_clamps_the_root_node_to_zero_as_beamdyn_requires():
    """BeamDyn refuses a first key point that is not 0 (``BD_ValidateInputData``: kp_xr / kp_yr / kp_zr): the first run attempt died on the 0.4 mm that the root strip carries.  The node at z = 0 takes 0 in every channel."""
    strips = {"z": np.array([0.0, 10.0, 100.0]), "flap": np.array([0.0004, 0.5, 14.0]), "edge": np.array([-1e-5, -0.3, -1.2]), "axial": np.array([2e-5, -0.01, -1.5]), "tw_ad": np.array([0.01, 0.2, 1.0])}
    f = K.strips_to_ad_field(np.array([0.0, 10.0, 100.0]), strips)
    assert [f[k][0] for k in ("flap", "edge", "axial", "tw_ad")] == [0.0, 0.0, 0.0, 0.0]
    assert f["flap"][1] == pytest.approx(0.5) and f["tw_ad"][2] == pytest.approx(1.0)  # only the root node is touched


# ---- post hoc: the lag ratio net of the rigid-body kinematics of a swept blade (README 5.2) -------------------------
def test_node_cone_deg_is_the_slope_angle_of_the_node_path_toward_the_shaft_axis():
    """c = atan2(dx, dz) of the node path in the p system: a straight blade along z has 0; a path tilted 4 deg toward -x has -4 (precone -4, upwind)."""
    z = np.linspace(10.0, 100.0, 5)
    assert K.node_cone_deg(np.column_stack([np.zeros(5), np.zeros(5), z])) == pytest.approx(np.zeros(5))
    t = np.tan(np.radians(-4.0))
    assert K.node_cone_deg(np.column_stack([t * z, np.zeros(5), z])) == pytest.approx(np.full(5, -4.0))


def test_kinematic_lag_ratio_is_the_sweep_term_omega_y_cos_c_over_omega_z():
    """A node at y = -1 m, z = 100 m, c = 0 moving rigidly with the rotor: STVy = -Omega z, STVz = Omega y cos c, so STVz / -STVy = y cos(c) / z = -0.01, in units of Omega DT / 2: -0.01 / 0.0039585 = -2.5262."""
    pos = np.array([[0.0, -1.0, 100.0], [0.0, -1.0, 100.0]])
    r = K.kinematic_lag_ratio(pos, np.zeros(2), omega=0.7917, dt=0.01)
    assert r == pytest.approx(np.full(2, -0.01 / (0.7917 * 0.01 / 2.0)))


def test_artefact_check_kinematic_removes_the_sweep_term_and_keeps_the_half_step_lag():
    """Measured STVz = kinematic + 0.99 (Omega DT / 2) (-STVy): net lambda 0.99 (tight coupling); measured = kinematic only: net 0 (loose coupling) although the raw lambda is -2.5."""
    omega, dt = 0.7917, 0.01
    pos = np.array([[0.0, -1.0, 40.0], [0.0, -1.0, 70.0], [0.0, -1.0, 100.0]])
    stvy = -omega * pos[:, 2]
    kin = omega * pos[:, 1]  # Omega y cos(0)
    rr = pos[:, 2] / 117.0
    loose = K.artefact_check_kinematic(kin, stvy, pos, rr, omega, dt)
    assert loose["lambda_net"] == pytest.approx(0.0, abs=1e-12) and loose["vanishes"] is True and loose["lambda_raw"] < -1.0
    tight = K.artefact_check_kinematic(kin + 0.99 * (omega * dt / 2.0) * -stvy, stvy, pos, rr, omega, dt)
    assert tight["lambda_net"] == pytest.approx(0.99) and tight["vanishes"] is False


def test_field_imposed_check_compares_the_node_theta_change_with_the_imposed_twist_increment():
    """After the run: AeroDyn's own node twist ``Theta`` of the flexible twin minus the rigid twin's must equal the imposed ``tw_ad`` (T31: ``tw_ad = Theta - BlTwist``); the result is the largest miss in degrees (information, README 5.1)."""
    tw = np.array([0.0, 0.5, 2.0, 4.0])
    r = K.field_imposed_check(np.array([1.0, 1.5, 3.0, 5.002]), np.array([1.0, 1.0, 1.0, 1.0]), tw)
    assert r["max_abs_deg"] == pytest.approx(0.002) and r["worst_node"] == 3


# ---- T80b: ours {dead, follower} x {forces + moment, forces only} against AeroDyn on the same field (README 8) ----------
import dataclasses  # noqa: E402


@dataclasses.dataclass
class _Res:
    Np: float
    Mp: object


def test_without_pitching_moment_hands_the_projector_the_same_result_with_mp_none_and_keeps_the_rest():
    seen = []

    def project(res, strip_lengths=None, prebend_cone=None):
        seen.append((res, strip_lengths, prebend_cone))
        return "forces"

    wrapped = K.without_pitching_moment(project)
    res = _Res(Np=3.0, Mp=[1.0, 2.0])
    assert wrapped(res, strip_lengths="L", prebend_cone="a") == "forces"
    assert seen[0][0].Mp is None and seen[0][0].Np == 3.0 and seen[0][1:] == ("L", "a")
    assert res.Mp == [1.0, 2.0]  # the caller's result is not changed


def test_t80b_table_is_d_of_flexible_minus_rigid_in_the_same_definition_per_cell():
    v = {"dead": {"mp": {"rigid": {"torque": 100.0, "thrust": 100.0}, "flex": {"torque": 96.0, "thrust": 89.0}}, "no_mp": {"rigid": {"torque": 99.0, "thrust": 100.0}, "flex": {"torque": 96.0, "thrust": 89.0}}}}
    t = K.t80b_table(v)
    assert t["dead"]["mp"] == {"D1": pytest.approx(-4.0), "D3": pytest.approx(-11.0)}
    assert t["dead"]["no_mp"]["D1"] == pytest.approx(100.0 * (96.0 / 99.0 - 1.0))
    assert t["dead"]["no_mp"]["D3"] == pytest.approx(-11.0)


def test_moment_share_is_torque_with_mp_over_torque_without_in_percent():
    assert K.moment_share(100.45, 100.0) == pytest.approx(0.45)
    assert K.moment_share(99.0, 100.0) == pytest.approx(-1.0)


B1, B2, B3 = -3.5811, -3.0349, -10.6135


@pytest.mark.parametrize(
    "a1d1, a1d3, a2d1, branch",
    [
        (B1 + 0.2, B3 - 0.2, B2 + 0.2, "P1_P2_EXPLAIN"),  # all three on the boundary: inclusive
        (B1 + 0.2001, B3, B2, "ONE_D1_CELL"),  # A1 out, A2 in
        (B1, B3, B2 - 0.2001, "ONE_D1_CELL"),  # A1 in, A2 out
        (B1 + 1.1, B3, B2 + 0.5, "NOT_EXPLAINED"),  # both D1 cells out
        (B1, B3 + 0.2001, B2, "P1_P2_DO_NOT_EXPLAIN_D3"),  # D1 cells in, D3 out
    ],
)
def test_reading_t80b_follows_the_pre_set_rule(a1d1, a1d3, a2d1, branch):
    r = K.reading_t80b(a1d1, a1d3, a2d1, B1, B2, B3)
    assert r["branch"] == branch


def test_reading_t80b_reports_the_remainders_with_sign_ours_minus_aerodyn():
    r = K.reading_t80b(-2.4626, -10.6714, -2.0, B1, B2, B3)
    assert r["remainder_A1_D1"] == pytest.approx(-2.4626 - B1) and r["remainder_A2_D1"] == pytest.approx(-2.0 - B2) and r["remainder_D3"] == pytest.approx(-10.6714 - B3)
    assert r["A1_D3_in"] is True and r["A1_D1_in"] is False


def test_replay_gates_identity_switch_and_couples_have_no_resultant_force():
    stored = {"rigid": {"power": 15.0e6, "torque": 20.0e6, "thrust": 2.5e6}, "D_dead": {"D1": -4.3574, "D3": -11.1513}, "D_follow": {"D1": -2.4626, "D3": -10.6714}}
    meas = {"rigid_on": {"power": 15.0e6, "torque": 20.0e6, "thrust": 2.5e6}, "D_dead_on": {"D1": -4.3574, "D3": -11.1513}, "D_follow_on": {"D1": -2.4626, "D3": -10.6714},
            "thrust_on_vs_off_rel": {"rigid": 0.0, "dead": 1e-13, "follow": 0.0}, "torque_rigid_on_vs_off_rel": 4.5e-3}
    g = K.replay_gates(meas, stored)
    assert g["G-R1"]["pass"] and g["G-R2"]["pass"]
    bad = {**meas, "D_follow_on": {"D1": -2.4626 + 2e-6, "D3": -10.6714}}
    assert K.replay_gates(bad, stored)["G-R1"]["pass"] is False
    inert = {**meas, "torque_rigid_on_vs_off_rel": 0.0}
    assert K.replay_gates(inert, stored)["G-R2"]["pass"] is False  # the switch did nothing
    force = {**meas, "thrust_on_vs_off_rel": {"rigid": 0.0, "dead": 1e-6, "follow": 0.0}}
    assert K.replay_gates(force, stored)["G-R2"]["pass"] is False  # a couple must not change the resultant force


def test_build_t80b_on_the_stored_t68_cells_passes_the_identity_gate_and_reads_the_known_follower_cell():
    """With the replay cells set to the STORED T68 values (Mp as produced) and the Mp-None cells equal to them with the torque 0.4 % lower and the thrust unchanged (a made-up switch effect), G-R1 / G-R2 pass and the A1 cell is the stored V0f: D1 -2.4626, D3 -10.6714."""
    import json

    inst, fol = json.load(open(K.T68_INSTRUMENT)), json.load(open(K.T68_FOLLOW))

    def off(c):
        return {**c, "torque": c["torque"] * 0.996}

    v = {"dead": {"mp": {"rigid": inst["rigid"]["fed"], "flex": inst["V0"]["fed"]}}, "follow": {"mp": {"rigid": fol["rigid"]["fed"], "flex": fol["V0"]["fed"]}}}
    for m in v:
        v[m]["no_mp"] = {"rigid": off(v[m]["mp"]["rigid"]), "flex": {**off(v[m]["mp"]["flex"])}}
    rebuild = {"D_channel": {"D1": B1, "D3": B3}, "D_rebuilt_force_only_nodal": {"D1": B2}, "values": {"rebuilt_full": {"rigid": {"torque": 100.45}, "flex": {"torque": 99.888}}, "rebuilt_force_only": {"rigid": {"torque": 100.0}, "flex": {"torque": 100.0}}}}
    doc = K.build_t80b({"values": v}, rebuild)
    assert doc["gates"]["G-R1"]["pass"] is True
    assert doc["gates"]["G-R2"]["pass"] is True  # thrust unchanged by the (made-up) switch, rigid torque changed by 0.4 %
    assert doc["ours"]["follow"]["mp"]["D1"] == pytest.approx(-2.4626, abs=5e-5) and doc["ours"]["follow"]["mp"]["D3"] == pytest.approx(-10.6714, abs=5e-5)
    assert doc["reading"]["A1_D1_in"] is False and doc["reading"]["A1_D3_in"] is True
    assert doc["moment_share_pct_of_torque"]["AeroDyn"]["rigid"] == pytest.approx(0.45) and doc["moment_share_pct_of_torque"]["ours"]["dead"]["rigid"] == pytest.approx(100.0 * (1 / 0.996 - 1.0))
