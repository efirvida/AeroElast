"""``bem.deformed_moment_axis`` (L5 two-way T107, S5 S7 S10; follows T103): the pitching moment ``Mp`` acts about the section's own axis.

AeroDyn (BEM_Mod 1) applies ``Np`` along the normal of the node's axis and ``Mp`` about that axis (``AeroDyn.f90:3839-3890``, ``4097-4132``;
``logs/l5_twoway/t103/README.md`` section 1.1): both ride the same angle ``kappa`` of the (deformed) axis from the coned span.  The projector
already had that for ``Np`` (``bem.deformed_load_direction``, T58: ``cos(a_k) n0 - sin(a_k) span``); ``Mp`` stayed on the constant coned
span axis (``force_projection.py`` ``M_ac``), which is -0.562 pp of the flexible-minus-rigid torque delta on the N20 field (T103).  The key
adds the missing half, and ONLY it: ``project(..., moment_axis_follows_load=True)`` turns the ``Mp`` axis about the tangential direction by the
SAME ``a_k`` the normal rides (``cos(a_k) span + sin(a_k) n0``, the tangent of the axis, perpendicular to ``n_k``): the reference ``a_k``
when no ``prebend_cone`` is handed, the deformed one when ``deformed_load_direction`` hands it.  The angle is the slope of the axis from the
strip-mean displacements (the rigid part of the section's flap-plane rotation), not the ring fit of ``twist_estimator``.

Pinned here (test-first, RED before the keyword existed):

1. default and ``False`` are the same call, bit for bit, and the axis is the constant coned span (every existing result);
2. option on, no deformation: the moment is about the tangent of the REFERENCE axis, exactly ``cos(a_ref) span + sin(a_ref) n0``; on a
   straight blade (``a_ref = 0``) the option changes nothing, bitwise;
3. a rigid flap rotation by ``b`` rotates the applied ``Np`` force AND the ``Mp`` axis by exactly that rotation (the same one);
4. the participant hands the keyword only with the key on, in both branches (zero and nonzero displacement), together with ``prebend_cone``
   only when ``deformed_load_direction`` is on;
5. S10: the option on with no ``Mp`` to rotate is refused, not silently ignored;
6. provenance: with the key on the sectional csv ends with the two applied angles; with it off no column is added.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

from aeroelast.core.mesh.cone import cone_directions, cone_mesh  # noqa: E402
from aeroelast.solvers.bem import fsi_participant as fp  # noqa: E402
from aeroelast.solvers.bem.force_projection import ForceProjector  # noqa: E402
from tests.validation.bem import test_deformed_precurve as pc  # noqa: E402
from tests.validation.bem.test_deformed_load_direction import (  # noqa: E402
    _RecordingProjector,
    _deformed_load_cone,
    _rotation_about,
    _stub,
)
from tests.validation.bem.test_force_projection import (  # noqa: E402
    _make_rectangular_mesh,
    _make_uniform_bem_result,
)
from tests.validation.bem.test_load_frame_local_tangent import (  # noqa: E402
    PRECONE_DEG,
    PREBEND_TIP,
    SPAN,
    _prebent_blade,
    _strip_forces,
)

MP = -800.0  # N m / m, the sign of a cambered section's nose-down moment
CFG_AXIS = {**pc.BASE_CFG, "deformed_precurve": True, "deformed_moment_axis": True}
CFG_BOTH = {**CFG_AXIS, "deformed_load_direction": True}


def _projector(prebend_tip: float = PREBEND_TIP):
    blade = _prebent_blade(prebend_tip)
    mesh, _ = _make_rectangular_mesh(n_span=41, n_chord=5, span_length=SPAN, chord_length=1.0)
    span, normal = cone_directions(PRECONE_DEG)
    cone_mesh(mesh, PRECONE_DEG, (0.0, 0.0, 0.0))
    return ForceProjector(mesh, blade, span_direction=span, normal_direction=normal), blade


def _bem(blade, np_val: float, tp_val: float, mp_val: float):
    return dataclasses.replace(_make_uniform_bem_result(blade, Np_val=np_val, Tp_val=tp_val), Mp=np.full(len(blade.stations), mp_val))


def _strip_moments(projector: ForceProjector, forces: np.ndarray) -> np.ndarray:
    """Moment of the nodal forces of every strip about the strip centroid (the realised ``M_strip``)."""
    return np.array([np.cross(s.offsets, forces[s.node_indices]).sum(axis=0) for s in projector._strips])


def _expected_axis(projector: ForceProjector, a: np.ndarray) -> np.ndarray:
    """``-sign * (cos a span + sin a n0)`` per strip, written from the frame vectors, not from the projector's helper."""
    span = np.asarray(projector._span_dir, float)
    n0 = np.asarray(projector._rotor_normal_dir, float)
    sign = np.asarray(projector._strip_moment_axis_sign, float)
    return -sign[:, None] * (np.cos(a)[:, None] * span[None, :] + np.sin(a)[:, None] * n0[None, :])


# --------------------------------------------------------------------------------------------------
# 1. default: the constant coned span axis, bit for bit
# --------------------------------------------------------------------------------------------------
def test_default_and_false_are_the_same_call_and_the_axis_is_the_coned_span():
    projector, blade = _projector()
    bem = _bem(blade, 1000.0, 300.0, MP)
    base = projector.project(bem)
    np.testing.assert_array_equal(projector.project(bem, moment_axis_follows_load=False), base)
    np.testing.assert_array_equal(projector.project(bem, prebend_cone=projector._strip_prebend_cone.copy(), moment_axis_follows_load=False), projector.project(bem, prebend_cone=projector._strip_prebend_cone.copy()))
    # the moment of the nodal forces: the polar term only (no force), about the constant coned span axis
    pure = _bem(blade, 0.0, 0.0, MP)
    length = projector.integration_lengths(pure)
    expected = MP * length[:, None] * _expected_axis(projector, np.zeros(len(length)))
    np.testing.assert_allclose(_strip_moments(projector, projector.project(pure)), expected, rtol=0, atol=1e-8 * np.abs(expected).max())


# --------------------------------------------------------------------------------------------------
# 2. option on, no deformation: the reference axis tilts the axis by a_ref and nothing else
# --------------------------------------------------------------------------------------------------
def test_option_on_without_deformation_turns_the_axis_to_the_tangent_of_the_reference_axis():
    projector, blade = _projector()
    a_ref = np.asarray(projector._strip_prebend_cone, float)
    assert np.ptp(a_ref) > np.radians(1.0), "the prebent test blade must have a slope that matters"
    pure = _bem(blade, 0.0, 0.0, MP)
    length = projector.integration_lengths(pure)
    got = _strip_moments(projector, projector.project(pure, moment_axis_follows_load=True))
    expected = MP * length[:, None] * _expected_axis(projector, a_ref)
    np.testing.assert_allclose(got, expected, rtol=0, atol=1e-8 * np.abs(expected).max())
    # it IS a different moment than the default one, by exactly the reference slope
    default = _strip_moments(projector, projector.project(pure))
    cosang = np.einsum("ij,ij->i", got, default) / (np.linalg.norm(got, axis=1) * np.linalg.norm(default, axis=1))
    np.testing.assert_allclose(np.arccos(np.clip(cosang, -1.0, 1.0)), np.abs(a_ref), atol=1e-7)
    # the force is untouched (the moment is realised as zero-resultant couples)
    both = _bem(blade, 1000.0, 300.0, MP)
    np.testing.assert_allclose(
        _strip_forces(projector, projector.project(both, moment_axis_follows_load=True)),
        _strip_forces(projector, projector.project(both)),
        rtol=0,
        atol=1e-8 * 1000.0 * length.max(),
    )


def test_option_on_changes_nothing_on_a_straight_blade_bitwise():
    projector, blade = _projector(prebend_tip=0.0)
    assert not np.any(projector._strip_prebend_cone)
    bem = _bem(blade, 1000.0, 300.0, MP)
    np.testing.assert_array_equal(projector.project(bem, moment_axis_follows_load=True), projector.project(bem))
    # and the reference angle handed back (zero deformation through the participant) is the same call as handing nothing
    np.testing.assert_array_equal(
        projector.project(bem, prebend_cone=projector._strip_prebend_cone.copy(), moment_axis_follows_load=True),
        projector.project(bem, moment_axis_follows_load=True),
    )


def test_option_on_with_the_reference_angle_handed_equals_not_handing_it_on_a_prebent_blade():
    projector, blade = _projector()
    bem = _bem(blade, 1000.0, 300.0, MP)
    np.testing.assert_array_equal(
        projector.project(bem, prebend_cone=projector._strip_prebend_cone.copy(), moment_axis_follows_load=True),
        projector.project(bem, moment_axis_follows_load=True),
    )


# --------------------------------------------------------------------------------------------------
# 3. rigid rotation of the section: the force and the moment axis turn together, by exactly that rotation
# --------------------------------------------------------------------------------------------------
def test_a_rigid_flap_rotation_rotates_the_np_force_and_the_mp_axis_by_exactly_that_rotation():
    projector, blade = _projector()
    a_ref = np.asarray(projector._strip_prebend_cone, float)
    b = 0.07
    rot = _rotation_about(projector._rotor_tangential_dir, -b)  # a positive cone turns the normal toward -span, the tangent toward n0
    # force: Np only
    np_only = _bem(blade, 1000.0, 0.0, 0.0)
    f0 = _strip_forces(projector, projector.project(np_only, moment_axis_follows_load=True))
    fb = _strip_forces(projector, projector.project(np_only, prebend_cone=a_ref + b, moment_axis_follows_load=True))
    np.testing.assert_allclose(fb, f0 @ rot.T, rtol=0, atol=1e-8 * np.abs(f0).max())
    # moment: Mp only (no force, so the arm couple of the aerodynamic centre does not enter)
    mp_only = _bem(blade, 0.0, 0.0, MP)
    m0 = _strip_moments(projector, projector.project(mp_only, moment_axis_follows_load=True))
    mb = _strip_moments(projector, projector.project(mp_only, prebend_cone=a_ref + b, moment_axis_follows_load=True))
    np.testing.assert_allclose(mb, m0 @ rot.T, rtol=0, atol=1e-8 * np.abs(m0).max())
    cosang = np.einsum("ij,ij->i", mb, m0) / (np.linalg.norm(mb, axis=1) * np.linalg.norm(m0, axis=1))
    np.testing.assert_allclose(np.arccos(np.clip(cosang, -1.0, 1.0)), b, atol=1e-7)
    # the axis stays perpendicular to the force direction of the same strip: both ride one angle
    n_k = np.array([projector._strip_load_normal(k, a_ref + b) for k in range(len(a_ref))])
    np.testing.assert_allclose(np.einsum("ij,ij->i", mb, n_k), 0.0, atol=1e-8 * np.abs(m0).max())
    # the option off keeps the axis where it was while the force turns (the omission T103 measured)
    m_off = _strip_moments(projector, projector.project(mp_only, prebend_cone=a_ref + b))
    np.testing.assert_allclose(m_off, _strip_moments(projector, projector.project(mp_only)), rtol=0, atol=1e-12 * np.abs(m0).max())


# --------------------------------------------------------------------------------------------------
# 4. the participant: the keyword only with the key on, in both branches
# --------------------------------------------------------------------------------------------------
class _ProjectorOfT64:
    """The signature of HEAD before this key: ``prebend_cone`` and ``strip_lengths``, no ``moment_axis_follows_load``."""

    def project(self, bem_result, prebend_cone=None, strip_lengths=None):
        return np.zeros((1, 3))


@pytest.mark.parametrize("cfg", [dict(pc.BASE_CFG, deformed_precurve=True), {**pc.BASE_CFG, "deformed_precurve": True, "deformed_load_direction": True, "deformed_moment_axis": False}])
def test_key_off_or_absent_calls_the_projector_exactly_as_before(cfg):
    p = _stub(cfg, projector=_ProjectorOfT64())  # a projector without the keyword must still work
    u = pc._coning_field(p, 0.02)
    forces, _res = p._compute_forces(u)
    assert forces.shape == (1, 3)
    p._compute_forces(np.zeros_like(u))


@pytest.mark.parametrize("follow", [False, True])
def test_key_on_hands_the_projector_the_keyword_in_both_branches(follow):
    rec = _RecordingProjector()
    cfg = CFG_BOTH if follow else CFG_AXIS
    p = _stub(cfg, projector=rec)
    u = pc._coning_field(p, 0.02)
    p._compute_forces(u)
    deformed_call = set(rec.calls[-1])
    p._compute_forces(np.zeros_like(u))
    zero_call = set(rec.calls[-1])
    assert rec.calls[-1]["moment_axis_follows_load"] is True
    assert zero_call == {"strip_lengths", "moment_axis_follows_load"}
    assert deformed_call == ({"prebend_cone", "strip_lengths", "moment_axis_follows_load"} if follow else {"strip_lengths", "moment_axis_follows_load"})
    if follow:
        expected, _ = _deformed_load_cone(p, u)
        p._compute_forces(u)
        np.testing.assert_array_equal(rec.calls[-1]["prebend_cone"], expected)


def test_follower_moment_axis_enabled_reads_the_key_and_defaults_off():
    assert fp.follower_moment_axis_enabled({}) is False
    assert fp.follower_moment_axis_enabled({"deformed_moment_axis": False}) is False
    assert fp.follower_moment_axis_enabled({"deformed_moment_axis": True}) is True


# --------------------------------------------------------------------------------------------------
# 5. S10: the option with nothing to act on is refused
# --------------------------------------------------------------------------------------------------
def test_option_on_without_a_pitching_moment_is_refused_not_ignored():
    projector, blade = _projector()
    no_mp = dataclasses.replace(_make_uniform_bem_result(blade, Np_val=1000.0, Tp_val=300.0), Mp=None)
    with pytest.raises(ValueError, match="deformed_moment_axis"):
        projector.project(no_mp, moment_axis_follows_load=True)
    projector.project(no_mp)  # key off: the call of before, no moment, no refusal


# --------------------------------------------------------------------------------------------------
# 6. provenance in the run outputs
# --------------------------------------------------------------------------------------------------
def _sectional(tmp_path, cfg, deformed: bool):
    from tests.validation.bem.test_load_integration_length import _official_participant

    p, u = _official_participant(cfg)
    if not deformed:
        u = np.zeros_like(u)
    _span, normal = cone_directions(pc.PRECONE_DEG)
    p._normal_dir = np.asarray(normal, dtype=float)
    p._tangential_dir = np.array([1.0, 0.0, 0.0])
    _forces, res = p._compute_forces(u)
    p._write_sectional_csv(res, tmp_path)
    with open(tmp_path / "bem_sectional.csv") as fh:
        names = fh.readline().strip().split(",")
    return p, names, np.loadtxt(tmp_path / "bem_sectional.csv", delimiter=",", skiprows=1)


def test_sectional_csv_gets_no_column_with_the_key_off(tmp_path):
    _p, names, table = _sectional(tmp_path, {**pc.BASE_CFG, "deformed_precurve": True, "deformed_load_direction": True}, deformed=True)
    assert names[-1] == "L_applied[m]"
    assert "load_cone[deg]" not in names and "moment_axis_cone[deg]" not in names
    assert table.shape[1] == len(names)


@pytest.mark.parametrize("deformed", [True, False])
@pytest.mark.parametrize("direction", [True, False])
def test_sectional_csv_ends_with_the_applied_angles_when_the_key_is_on(tmp_path, direction, deformed):
    cfg = {**CFG_AXIS, "deformed_load_direction": direction}
    p, names, table = _sectional(tmp_path, cfg, deformed)
    assert names[-3:] == ["L_applied[m]", "load_cone[deg]", "moment_axis_cone[deg]"]
    assert table.shape[1] == len(names)
    a_ref = np.degrees(np.asarray(p._projector._strip_prebend_cone, float))
    load_cone, axis_cone = table[:, -2], table[:, -1]
    np.testing.assert_allclose(axis_cone, load_cone, rtol=0, atol=1e-12)  # one angle for the normal and the moment axis
    if direction and deformed:
        assert np.max(np.abs(load_cone - a_ref)) > 5.0  # the deformed slope (14 m of flap), not the reference one
    else:
        np.testing.assert_allclose(load_cone, a_ref, rtol=0, atol=1e-12)
