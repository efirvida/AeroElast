"""``bem.deformed_load_direction`` (L5 two-way T58, S5 S11): the strip load normal follows the DEFORMED blade axis.

Until this key the BEM received the deformed axis (``deformed_precurve``) and computed ``Np`` normal to it, but the projector applied
that ``Np`` on the normal of the REFERENCE blade (``cos(a_k) n0 - sin(a_k) span``, ``a_k`` from the undeformed prebend): at ~15 m of flap
a 6.7 deg difference, an applied root axial force of +36 kN against OpenFAST's -83.6 kN (``logs/l5_twoway/t57axial``).  With the key on,
``a_k`` is replaced (not added to) by the same quantity evaluated on the deformed arrays the rebuilt BEM was handed,
``ccblade_prebend_cone(deformed r, deformed prebend, Rhub, Rtip)``.  The fixed precone is in ``span`` / ``n0`` (the coned structure) and in
no angle; the reference prebend slope is inside the deformed one.  Only the direction changes: the projector is not rebuilt.  Flap plane
only: CCBlade's cone (``bem.f90::defineCurvature``) is built from ``x_az, z_az``; ``presweep`` never enters it.

Pinned here (test-first, observed RED before the key existed):

1. rigid body: a blade rigidly rotated about the root in the flap plane by ``b`` turns every strip's load normal by ``b`` (exactly at the
   projector, to ``O(b^2)`` through the participant's first-order field), and the key-off direction misses it by ``b``;
2. closed form: a parabolic flap deflection ``u = c z^2`` gives the secant slope of the deformed path CCBlade forms;
3. key absent / false: the very same call as before the key (bit for bit), a projector that only accepts ``project(bem_result)`` still works;
4. signs in CCBlade's own frame (T45 precedent): the strip's net ``Np`` force is perpendicular to the tangent CCBlade's own
   ``definecurvature`` returns for the DEFORMED rotor, and a downwind deflection turns the load toward the root.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

from aeroelast.core.config import BEMConfig  # noqa: E402
from aeroelast.core.mesh.cone import cone_directions, cone_mesh  # noqa: E402
from aeroelast.models.blade.aerodynamics import BladeAero  # noqa: E402
from aeroelast.solvers.bem import fsi_participant as fp  # noqa: E402
from aeroelast.solvers.bem.engine import BEMSolver  # noqa: E402
from aeroelast.solvers.bem.force_projection import ForceProjector, ccblade_prebend_cone  # noqa: E402
from tests.validation.bem import test_deformed_precurve as pc  # noqa: E402
from tests.validation.bem.test_force_projection import (  # noqa: E402
    _make_rectangular_mesh,
    _make_uniform_bem_result,
)
from tests.validation.bem.test_load_frame_local_tangent import (  # noqa: E402
    PRECONE_DEG,
    PREBEND_TIP,
    SPAN,
    _ccblade_cone,
    _ccblade_lengths,
    _prebent_blade,
    _strip_forces,
)

CFG_ON = {**pc.BASE_CFG, "deformed_precurve": True, "deformed_load_direction": True}


class _RecordingProjector:
    """Accepts what the participant hands it; ``project`` records the keyword arguments."""

    def __init__(self):
        self.calls = []

    def project(self, bem_result, **kwargs):
        self.calls.append(kwargs)
        return np.zeros((1, 3))


class _LegacyProjector:
    """The signature of HEAD before T58: no ``prebend_cone`` (since T64 the participant always hands ``strip_lengths``)."""

    def project(self, bem_result, strip_lengths=None):
        return np.zeros((1, 3))


def _stub(cfg, straight=False, projector=None):
    p = pc._stub(cfg)
    if straight:
        ba = p._blade_aero
        stations = [dataclasses.replace(st, prebend=0.0) for st in ba.stations]
        p._blade_aero = BladeAero(
            airfoils=ba.airfoils,
            stations=stations,
            blade_length=ba.blade_length,
            hub_radius=ba.hub_radius,
            rotor_radius=ba.rotor_radius,
            n_blades=ba.n_blades,
        )
        p._bem_solver = BEMSolver(p._blade_aero, **pc.BEM_KWARGS)
        n = len(stations)
        z = p._blade_aero.r - p._blade_aero.hub_radius
        p._ref_coords = np.vstack([np.column_stack([np.zeros(n), np.zeros(n), z]), [0.0, 0.0, pc.ROOT_Z]])
    if projector is not None:
        p._projector = projector
    return p


def _deformed_load_cone(p, u):
    r_def, twist_def = p._compute_deformed_geometry(u)
    pre = p._compute_deformed_prebend(u)
    _, deformed_aero = p._rebuild_bem_solver(r_def, twist_def, prebend=pre)
    return p._compute_deformed_load_cone(deformed_aero), deformed_aero


# --------------------------------------------------------------------------------------------------
# config
# --------------------------------------------------------------------------------------------------
def test_config_key_exists_and_defaults_off():
    assert BEMConfig.__dataclass_fields__["deformed_load_direction"].default is False
    assert BEMConfig(deformed_load_direction=True).deformed_load_direction is True


def test_moment_axis_key_is_declared_defaults_off_and_reads_the_same_through_both_paths():
    """T107: ``bem.deformed_moment_axis`` sits beside its sibling; the participant reads the same value from a ``BEMConfig`` and from the plain dict."""
    assert BEMConfig.__dataclass_fields__["deformed_moment_axis"].default is False
    assert BEMConfig().deformed_moment_axis is False
    assert BEMConfig(**{"deformed_moment_axis": True}).deformed_moment_axis is True  # the yaml path of ``SimulationConfig`` (``BEMConfig(**bem_data)``)
    assert fp.follower_moment_axis_enabled(dataclasses.asdict(BEMConfig())) is fp.follower_moment_axis_enabled({}) is False
    for value in (False, True):
        via_config = fp.follower_moment_axis_enabled(dataclasses.asdict(BEMConfig(deformed_moment_axis=value)))
        assert via_config is fp.follower_moment_axis_enabled({"deformed_moment_axis": value}) is value


def test_key_without_the_deformed_precurve_is_refused():
    with pytest.raises(ValueError, match="deformed_precurve"):
        fp.follower_load_direction_enabled({"deformed_load_direction": True})
    with pytest.raises(ValueError, match="deformed_precurve"):
        fp.follower_load_direction_enabled({"deformed_load_direction": True, "deformed_precurve": False})
    assert fp.follower_load_direction_enabled({"deformed_load_direction": True, "deformed_precurve": True}) is True
    assert fp.follower_load_direction_enabled({"deformed_precurve": True}) is False
    assert fp.follower_load_direction_enabled({"deformed_load_direction": False}) is False
    assert fp.follower_load_direction_enabled({}) is False


# --------------------------------------------------------------------------------------------------
# 1. rigid body
# --------------------------------------------------------------------------------------------------
def _rotation_about(axis, angle):
    axis = np.asarray(axis, float) / np.linalg.norm(axis)
    k = np.array([[0.0, -axis[2], axis[1]], [axis[2], 0.0, -axis[0]], [-axis[1], axis[0], 0.0]])
    return np.eye(3) + np.sin(angle) * k + (1.0 - np.cos(angle)) * (k @ k)


def test_rigid_flap_rotation_turns_every_strip_load_by_exactly_that_angle_at_the_projector():
    """The projector turns ``n_k`` about the tangential (edge) axis by ``a_def - a_ref``: loads rotate by ``b`` exactly."""
    blade = _prebent_blade(PREBEND_TIP)
    mesh, _ = _make_rectangular_mesh(n_span=41, n_chord=5, span_length=SPAN, chord_length=1.0)
    span, normal = cone_directions(PRECONE_DEG)
    cone_mesh(mesh, PRECONE_DEG, (0.0, 0.0, 0.0))
    projector = ForceProjector(mesh, blade, span_direction=span, normal_direction=normal)
    bem = _make_uniform_bem_result(blade, Np_val=1000.0, Tp_val=0.0)
    ref = _strip_forces(projector, projector.project(bem))
    b = 0.07
    got = _strip_forces(projector, projector.project(bem, prebend_cone=np.asarray(projector._strip_prebend_cone) + b))
    # rotation about the edge axis (the tangential direction): the blade rigidly turned in the flap plane
    rot = _rotation_about(projector._rotor_tangential_dir, -b)  # a positive cone leans the tangent toward n0: n_k turns toward -span
    np.testing.assert_allclose(got, ref @ rot.T, rtol=0, atol=1e-8 * np.abs(ref).max())
    # and the key-off direction (reference angle) is a different direction by b
    cosang = np.einsum("ij,ij->i", got, ref) / (np.linalg.norm(got, axis=1) * np.linalg.norm(ref, axis=1))
    np.testing.assert_allclose(np.arccos(np.clip(cosang, -1, 1)), b, atol=1e-9)


def test_rigid_flap_rotation_through_the_participant_adds_b_to_every_interior_strip_angle():
    beta = 0.02
    p = _stub(CFG_ON)
    u = pc._coning_field(p, beta)
    cone_def, _ = _deformed_load_cone(p, u)
    cone_ref = ccblade_prebend_cone(p._blade_aero.r, p._blade_aero.prebend, p._blade_aero.hub_radius, p._blade_aero.tip_radius)
    inner = slice(2, -3)  # the hub / tip segments of the path carry the pivot and the tip-radius rule (cf. test_deformed_precurve)
    err = np.abs((cone_def - cone_ref)[inner] - beta)
    # the first-order field plus the shortening reproduces the rotation of the prebent axis to second order (cf. test_deformed_precurve);
    # measured 1.7e-5 rad (0.043 b^2) at b = 0.02, 500 times smaller than the b the key-off direction misses
    assert err.max() < 0.1 * beta**2, f"interior strips: max |a_def - a_ref - b| = {err.max():.3e} rad (b = {beta})"
    # the key-off direction (the reference angle) misses the rotation by b itself
    assert abs(np.mean((cone_def - cone_ref)[inner]) - beta) < 0.05 * beta


# --------------------------------------------------------------------------------------------------
# 2. closed form on a prescribed parabolic flap deflection
# --------------------------------------------------------------------------------------------------
def test_parabolic_flap_deflection_gives_the_secant_slope_of_the_deformed_path():
    """Straight blade, ``u_n = c z^2`` (flap, downwind): the strip angle is the mean of the two adjacent secants of the path
    ``[Rhub, r_def, Rtip]`` with the fed ``precurve = c z^2`` and ``r_def = z - (2/3) c^2 z^3`` (the second-order shortening of the same field)."""
    c = 2.0e-4
    p = _stub(CFG_ON, straight=True)
    n = len(p._blade_aero.stations)
    z = p._blade_aero.r - p._blade_aero.hub_radius
    u = np.zeros_like(p._ref_coords)
    u[:n, 1] = c * z**2
    got, deformed = _deformed_load_cone(p, u)
    # closed form of the same path, written independently of the participant's arrays
    r_def = p._blade_aero.hub_radius + z - (2.0 / 3.0) * c**2 * z**3
    path_r = np.concatenate(([p._blade_aero.hub_radius], r_def, [max(p._blade_aero.tip_radius, r_def.max())]))
    path_y = np.concatenate(([0.0], c * z**2, [c * z[-1] ** 2]))
    seg = np.arctan2(np.diff(path_y), np.diff(path_r))
    expected = 0.5 * (seg[:-1] + seg[1:])
    inner = slice(2, -3)
    np.testing.assert_allclose(got[inner], expected[inner], rtol=2e-3, atol=2e-5)
    # and it is the slope of the parabola, not the reference (zero) one: tangent 2 c z at an interior strip
    k = n // 2
    assert got[k] == pytest.approx(np.arctan(2.0 * c * z[k]), rel=0.03)
    assert got[k] > 1e-3


# --------------------------------------------------------------------------------------------------
# 3. key absent / false: the call of HEAD
# --------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("cfg", [dict(pc.BASE_CFG, deformed_precurve=True), {**pc.BASE_CFG, "deformed_precurve": True, "deformed_load_direction": False}])
def test_key_off_or_absent_calls_the_projector_exactly_as_before(cfg):
    p = _stub(cfg, projector=_LegacyProjector())  # a projector without ``prebend_cone`` (T64 corrected: it takes ``strip_lengths``, always handed)
    u = pc._coning_field(p, 0.02)
    forces, res = p._compute_forces(u)  # a ``prebend_cone`` keyword to the legacy projector would raise TypeError
    assert forces.shape == (1, 3)
    r_def, twist_def = p._compute_deformed_geometry(u)
    solver, deformed = p._rebuild_bem_solver(r_def, twist_def, prebend=p._compute_deformed_prebend(u))
    rpm = p._current_omega * 60.0 / (2.0 * np.pi)  # the conversion _compute_forces makes (RPM_RATED differs in the last digit)
    ref = solver.compute(pc.V_RATED, rpm, 0.0, azimuth=0.0)
    for name in ("Np", "Tp", "thrust", "torque", "power"):
        np.testing.assert_array_equal(getattr(res, name), getattr(ref, name))
    assert p._compute_deformed_load_cone(deformed) is None


def test_projector_default_equals_the_reference_angles_bit_for_bit():
    blade = _prebent_blade(PREBEND_TIP)
    mesh, _ = _make_rectangular_mesh(n_span=41, n_chord=5, span_length=SPAN, chord_length=1.0)
    span, normal = cone_directions(PRECONE_DEG)
    cone_mesh(mesh, PRECONE_DEG, (0.0, 0.0, 0.0))
    projector = ForceProjector(mesh, blade, span_direction=span, normal_direction=normal)
    bem = _make_uniform_bem_result(blade, Np_val=1000.0, Tp_val=300.0)
    base = projector.project(bem)
    np.testing.assert_array_equal(projector.project(bem, prebend_cone=None), base)
    np.testing.assert_array_equal(projector.project(bem, prebend_cone=projector._strip_prebend_cone.copy()), base)


def test_key_on_hands_the_projector_the_deformed_angles_and_zero_displacement_does_not():
    rec = _RecordingProjector()
    p = _stub(CFG_ON, projector=rec)
    u = pc._coning_field(p, 0.02)
    p._compute_forces(u)
    assert set(rec.calls[-1]) == {"prebend_cone", "strip_lengths"}  # T64: the integration length is always handed (it was ``{"prebend_cone"}``)
    expected, _ = _deformed_load_cone(p, u)
    np.testing.assert_array_equal(rec.calls[-1]["prebend_cone"], expected)
    p._compute_forces(np.zeros_like(u))  # the zero-displacement branch is the reference one
    assert set(rec.calls[-1]) == {"strip_lengths"}  # no ``prebend_cone`` (it was ``{}``)


# --------------------------------------------------------------------------------------------------
# 4. signs in CCBlade's own frame
# --------------------------------------------------------------------------------------------------
def test_deformed_angles_equal_ccblades_own_cone_of_the_deformed_rotor():
    p = _stub(CFG_ON)
    u = pc._coning_field(p, 0.03)
    got, deformed = _deformed_load_cone(p, u)
    oracle = _ccblade_cone(deformed, 0.0)  # CCBlade's own definecurvature on the rotor the rebuilt BEM holds, shell sign, no precone
    np.testing.assert_allclose(got, oracle, rtol=0, atol=1e-12)


def test_np_of_the_deformed_blade_is_perpendicular_to_ccblades_deformed_tangent_and_turns_toward_the_root():
    blade = _prebent_blade(PREBEND_TIP)
    mesh, _ = _make_rectangular_mesh(n_span=41, n_chord=5, span_length=SPAN, chord_length=1.0)
    span, normal = cone_directions(PRECONE_DEG)
    cone_mesh(mesh, PRECONE_DEG, (0.0, 0.0, 0.0))
    projector = ForceProjector(mesh, blade, span_direction=span, normal_direction=normal)
    bem = _make_uniform_bem_result(blade, Np_val=1000.0, Tp_val=0.0)
    ref = _strip_forces(projector, projector.project(bem))
    # downwind flap deflection: precurve (prebend, + downwind) grows quadratically toward the tip
    stations = [dataclasses.replace(st, prebend=st.prebend + 0.05 * (st.r - blade.hub_radius) ** 2 / SPAN) for st in blade.stations]
    deformed = BladeAero(
        airfoils=blade.airfoils,
        stations=stations,
        blade_length=blade.blade_length,
        hub_radius=blade.hub_radius,
        rotor_radius=blade.rotor_radius,
        n_blades=blade.n_blades,
    )
    load_cone = _ccblade_cone(deformed, 0.0)
    total_cone = _ccblade_cone(deformed, PRECONE_DEG)  # CCBlade's total cone: the precone part is in the structure's span
    np.testing.assert_allclose(total_cone, load_cone + np.radians(PRECONE_DEG), atol=1e-12)
    assert np.ptp(load_cone - projector._strip_prebend_cone) > np.radians(1.0)
    got = _strip_forces(projector, projector.project(bem, prebend_cone=load_cone))
    dr = _ccblade_lengths(blade, PRECONE_DEG)  # CCBlade's own integration length of the reference blade (the default of ``project``, T64)
    tangent = np.stack([np.zeros_like(total_cone), np.sin(total_cone), np.cos(total_cone)], axis=1)
    np.testing.assert_allclose(np.einsum("ij,ij->i", got, tangent), 0.0, atol=1e-8 * 1000.0 * dr.max())
    np.testing.assert_allclose(np.linalg.norm(got, axis=1), 1000.0 * dr, rtol=1e-9)
    # downwind deflection raises the cone angle: the load turns toward the root (span component more negative than the reference's)
    along_span = got @ np.asarray(projector._span_dir)
    ref_span = ref @ np.asarray(projector._span_dir)
    assert np.all(along_span[2:-2] < ref_span[2:-2])
