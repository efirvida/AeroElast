"""A prebend that cannot be read is an error, never a silent straight blade (S53 a, T77, L129 advisory R3-silent-zero-prebend-fallback).

``ccblade_prebend_cone`` returned zeros when the prebend array did not have the shape of the stations, and
``ForceProjector.__init__`` read ``getattr(blade_aero, "prebend", zeros)``: a blade object without a ``prebend`` attribute
took the single-frame (straight blade) path without a word.  On the IEA 15 MW blade that is the L37 bug class (thrust
-1.1 %, torque -1.9 % at rated, ``odd/tasks/l5-one-way.md``), invisible in the loads.  What is pinned here:

1. ``ccblade_prebend_cone`` raises ``PrebendShapeError`` (a ``ValueError``) naming both shapes when ``prebend.shape != r.shape``,
   all-zero or not;
2. ``ForceProjector`` raises ``MissingPrebendError`` (a ``ValueError``) when the blade object has no ``prebend`` attribute, and
   so does ``BEMFSIParticipant`` (the production path builds its projector through it);
3. the explicit routes stay: ``prebend=None`` is the declared straight blade (the cone is zero and the loads are those of a
   blade whose stations carry zero prebend), ``prebend=<array>`` supplies the distribution for an object that has none and
   gives the loads of the same blade carrying it; a blade WITH prebend and the default argument is unchanged;
4. on the real IEA 15 MW production coupling mesh (gmsh chord-scaled N20 AR 1 mid-surface, 33091 nodes, ``V2_BLADE_MESHER=gmsh``,
   ``V2_BLADE_CHORD_DIVISIONS=20``: the mesh the L5 config builds) the prebend lies on the side the projector assumes: the
   ring centroids' offset from the straight pitch axis (the root ring's centroid, along the span) projected on the
   projector's own ``normal_direction`` has the sign and size of the windIO ``BlCrvAC`` that the projector consumes
   (``blade_aero.prebend``, signed along ``+normal``, negative = upwind), read from the mesh geometry and not from
   ``_strip_prebend_cone``.  A mirrored sense would put the tip 2 x 3.96 m away from that.
"""

from __future__ import annotations

import os
from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")

from aeroelast.solvers.bem import fsi_participant as fp  # noqa: E402
from aeroelast.solvers.bem.force_projection import ForceProjector, ccblade_prebend_cone  # noqa: E402
from tests.validation.bem.test_force_projection import (  # noqa: E402
    _make_rectangular_mesh,
    _make_uniform_bem_result,
)
from tests.validation.bem.test_load_frame_local_tangent import SPAN, _prebent_blade  # noqa: E402


class _NoPrebend:
    """A blade object exactly like ``blade`` but with no ``prebend`` attribute at all."""

    def __init__(self, blade):
        self._blade = blade

    def __getattr__(self, name):  # only called when the normal lookup fails
        if name == "prebend":
            raise AttributeError("prebend")
        return getattr(self._blade, name)


def _error_name(excinfo) -> str:
    return excinfo.type.__name__


# ---------------------------------------------------------------------------------------------------------------
# 1. ccblade_prebend_cone
# ---------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("n_prebend", [10, 12, 1])
@pytest.mark.parametrize("zeros", [False, True])
def test_prebend_cone_shape_mismatch_raises_a_named_error(n_prebend, zeros):
    blade = _prebent_blade(-1.5)
    r = blade.r
    prebend = np.zeros(n_prebend) if zeros else np.linspace(0.0, -1.5, n_prebend)
    with pytest.raises(ValueError, match=r"prebend.*shape") as excinfo:
        ccblade_prebend_cone(r, prebend, blade.hub_radius, blade.tip_radius)
    assert _error_name(excinfo) == "PrebendShapeError"
    assert str(r.shape) in str(excinfo.value) and str(prebend.shape) in str(excinfo.value)


def test_prebend_cone_scalar_prebend_raises_a_named_error():
    blade = _prebent_blade(-1.5)
    with pytest.raises(ValueError, match=r"prebend.*shape") as excinfo:
        ccblade_prebend_cone(blade.r, -1.5, blade.hub_radius, blade.tip_radius)
    assert _error_name(excinfo) == "PrebendShapeError"


def test_prebend_cone_matching_shape_is_unchanged():
    """PRESERVE: a zero prebend of the right shape is a zero cone; a real one is the CCBlade cone (not an error)."""
    straight = _prebent_blade(0.0)
    np.testing.assert_array_equal(
        ccblade_prebend_cone(straight.r, straight.prebend, straight.hub_radius, straight.tip_radius),
        np.zeros(len(straight.r)),
    )
    bent = _prebent_blade(-1.5)
    cone = ccblade_prebend_cone(bent.r, bent.prebend, bent.hub_radius, bent.tip_radius)
    assert cone.shape == bent.r.shape and np.all(cone[1:-1] < 0.0)  # upwind prebend: tangent turned toward -normal


# ---------------------------------------------------------------------------------------------------------------
# 2. ForceProjector / BEMFSIParticipant
# ---------------------------------------------------------------------------------------------------------------
def _mesh():
    mesh, _ = _make_rectangular_mesh(n_span=41, n_chord=5, span_length=SPAN, chord_length=1.0)
    return mesh


def test_projector_without_a_prebend_attribute_raises_a_named_error():
    blade = _NoPrebend(_prebent_blade(-1.5))
    with pytest.raises(ValueError, match=r"prebend") as excinfo:
        ForceProjector(_mesh(), blade, span_direction=[0, 0, 1])
    assert _error_name(excinfo) == "MissingPrebendError"
    assert "prebend=None" in str(excinfo.value)  # the message names the explicit route


def test_projector_with_a_mismatched_blade_prebend_raises():
    blade = _prebent_blade(-1.5)
    blade.stations.pop()  # r has 10 entries, then a prebend of 11 is handed in explicitly below
    with pytest.raises(ValueError, match=r"prebend.*shape") as excinfo:
        ForceProjector(_mesh(), blade, span_direction=[0, 0, 1], prebend=np.linspace(0.0, -1.5, 11))
    assert _error_name(excinfo) == "PrebendShapeError"


def test_explicit_no_prebend_is_the_straight_blade():
    """The declared straight blade: zero cone, loads equal to those of a blade whose stations carry zero prebend."""
    mesh_a, mesh_b = _mesh(), _mesh()
    straight = _prebent_blade(0.0)
    declared = ForceProjector(mesh_a, _NoPrebend(straight), span_direction=[0, 0, 1], prebend=None)
    reference = ForceProjector(mesh_b, straight, span_direction=[0, 0, 1])
    np.testing.assert_array_equal(declared._strip_prebend_cone, np.zeros(len(straight.r)))
    result = _make_uniform_bem_result(straight, 1000.0, 300.0)
    np.testing.assert_array_equal(declared.project(result), reference.project(result))


def test_explicit_prebend_array_supplies_the_distribution():
    """An object with no ``prebend`` and ``prebend=<array>``: the same projector as the blade that carries it."""
    bent = _prebent_blade(-1.5)
    explicit = ForceProjector(_mesh(), _NoPrebend(bent), span_direction=[0, 0, 1], prebend=bent.prebend)
    carried = ForceProjector(_mesh(), bent, span_direction=[0, 0, 1])
    assert np.any(carried._strip_prebend_cone != 0.0)
    np.testing.assert_array_equal(explicit._strip_prebend_cone, carried._strip_prebend_cone)
    result = _make_uniform_bem_result(bent, 1000.0, 300.0)
    np.testing.assert_array_equal(explicit.project(result), carried.project(result))


def test_a_blade_with_prebend_and_the_default_argument_is_unchanged():
    """PRESERVE: default argument = read ``blade_aero.prebend`` = the cone CCBlade's ``defineCurvature`` gives."""
    bent = _prebent_blade(-1.5)
    projector = ForceProjector(_mesh(), bent, span_direction=[0, 0, 1])
    np.testing.assert_array_equal(
        projector._strip_prebend_cone,
        ccblade_prebend_cone(bent.r, bent.prebend, bent.hub_radius, bent.tip_radius),
    )


class _StubBEMSolver:
    """The participant needs a solver object only to hold; the projector is what is under test."""

    def __init__(self, *args, **kwargs):
        pass


BEM_CONFIG = {"wind_speed": 10.0, "omega": 0.8, "pitch": 0.0, "azimuth": 0.0}


def test_participant_without_a_prebend_attribute_raises(monkeypatch):
    monkeypatch.setattr(fp, "BEMSolver", _StubBEMSolver)
    blade = _prebent_blade(-1.5)
    control = fp.BEMFSIParticipant(_mesh(), blade, dict(BEM_CONFIG))  # the stub alone does not fail the build
    assert np.any(control._projector._strip_prebend_cone != 0.0)
    with pytest.raises(ValueError, match=r"prebend") as excinfo:
        fp.BEMFSIParticipant(_mesh(), _NoPrebend(blade), dict(BEM_CONFIG))
    assert _error_name(excinfo) == "MissingPrebendError"


def test_participant_with_the_real_solver_and_no_prebend_does_not_build():
    """The unpatched production path: CCBlade's own read of ``blade_aero.prebend`` also refuses (nothing is built straight)."""
    with pytest.raises((ValueError, AttributeError)):
        fp.BEMFSIParticipant(_mesh(), _NoPrebend(_prebent_blade(-1.5)), dict(BEM_CONFIG))


# ---------------------------------------------------------------------------------------------------------------
# 4. the production coupling mesh: which side the prebend lies on
# ---------------------------------------------------------------------------------------------------------------
N_COUPLING_NODES = 33091
N_OUTBOARD_FROM_Z = 60.0  # m from the root: the reference axis is more than 0.2 m off the pitch axis from here on
PREBEND_AGREEMENT_M = 0.1  # measured |centroid offset - BlCrvAC| 0.02-0.05 m outboard of z 60 (airfoil centroid vs pitch axis)
MIN_TIP_PREBEND_M = 3.0  # the IEA 15 MW prebend is -4 m at the tip


def prebend_offsets_on_normal(rings, coords, normal, span, z_root_ref):
    """``(z, offset)`` per ring: the ring centroid's offset from the straight pitch axis, on ``normal``.

    The straight pitch axis is the root ring's centroid carried along ``span``: its distance from the axis is the
    centroid minus the root centroid with the span component removed, projected on ``normal``.
    """
    normal = np.asarray(normal, float) / np.linalg.norm(normal)
    span = np.asarray(span, float) / np.linalg.norm(span)
    centroids = np.array([coords[ring].mean(axis=0) for ring in rings])
    rel = centroids - z_root_ref
    rel = rel - np.outer(rel @ span, span)
    return centroids @ span, rel @ normal


@pytest.fixture(scope="module")
def production_prebend_geometry():
    """The production coupling mesh and participant exactly as ``run_bem_fsi`` builds them (N20, mid, AR 1, gmsh)."""
    import sys
    from pathlib import Path

    tools = str(Path(__file__).resolve().parents[3] / "tools")
    sys.path.insert(0, tools)
    saved = {key: os.environ.get(key) for key in ("V2_BLADE_MESHER", "V2_BLADE_CHORD_DIVISIONS")}
    os.environ["V2_BLADE_MESHER"] = "gmsh"
    os.environ["V2_BLADE_CHORD_DIVISIONS"] = "20"
    try:
        import l7a_common as c

        from tests.support.production_rings import mesh_rings

        cfg, cmesh, viz, _ = c.load_coupling()
        assert len(cmesh.nodes) == N_COUPLING_NODES, f"not the production coupling mesh: {len(cmesh.nodes)} nodes"
        participant = c.make_participant(cfg, cmesh, viz, None)
        rings = mesh_rings(cmesh, min_nodes=20)
        yield SimpleNamespace(
            mesh=cmesh,
            coords=np.asarray(cmesh.coords_array, float),
            rings=rings,
            projector=participant._projector,
            blade_aero=participant._blade_aero,
        )
    finally:
        for key, value in saved.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
        sys.path.remove(tools)


def prebend_side_report(z, offset, station_z, prebend):
    """``(same_side, worst_gap, mirrored_gap)`` outboard of ``N_OUTBOARD_FROM_Z``: the mesh offset vs the station prebend.

    ``same_side``: the tip ring and every ring with |prebend| > 0.5 m sit on the side the prebend's own sign says;
    ``worst_gap``: max |offset - prebend|; ``mirrored_gap``: max |offset + prebend| (what a mirrored sense would give).
    """
    outboard = z >= N_OUTBOARD_FROM_Z
    expected = np.interp(z[outboard], station_z, prebend)
    beyond = np.abs(expected) > 0.5
    same_side = bool(offset[-1] * prebend[-1] > 0.0 and np.all(offset[outboard][beyond] * expected[beyond] > 0.0))
    return same_side, float(np.max(np.abs(offset[outboard] - expected))), float(np.max(np.abs(offset[outboard] + expected)))


@pytest.mark.parametrize("mirrored", [False, True])
def test_the_side_check_tells_a_mirrored_prebend_from_the_right_one(mirrored):
    """The assertion below is not vacuous: on a synthetic blade the same report separates the two senses."""
    station_z = np.linspace(0.0, 117.0, 50)
    prebend = -4.0 * (station_z / 117.0) ** 2
    z = np.linspace(0.0, 117.0, 300)
    offset = np.interp(z, station_z, prebend) + 0.03  # the centroid-vs-pitch-axis spread
    same_side, gap, mirrored_gap = prebend_side_report(z, -offset if mirrored else offset, station_z, prebend)
    assert same_side is (not mirrored)
    assert (gap > PREBEND_AGREEMENT_M) is mirrored


def test_production_mesh_prebend_lies_on_the_side_the_projector_assumes(production_prebend_geometry):
    g = production_prebend_geometry
    normal, span = g.projector._normal_dir, g.projector._span_dir
    root_centroid = g.coords[g.rings[0]].mean(axis=0)  # the straight pitch axis: this point carried along the span
    z, offset = prebend_offsets_on_normal(g.rings, g.coords, normal, span, root_centroid)

    station_z = np.asarray(g.blade_aero.r, float) - float(g.blade_aero.hub_radius)  # hub datum -> root datum
    prebend = np.asarray(g.blade_aero.prebend, float)  # BlCrvAC, signed along +normal_direction (the data, not the cone)
    assert (z >= N_OUTBOARD_FROM_Z).sum() > 100
    assert prebend[-1] < -MIN_TIP_PREBEND_M, "the IEA 15 MW prebend must be upwind (negative along the downwind normal)"

    same_side, worst_gap, mirrored_gap = prebend_side_report(z, offset, station_z, prebend)
    # sign: the tip ring and the whole outboard run sit on the side the projector assumes
    assert same_side, f"tip ring offset {offset[-1]:+.3f} m on +normal vs BlCrvAC {prebend[-1]:+.3f} m: opposite sides"
    # size: within the airfoil-centroid-vs-pitch-axis spread; a mirrored sense would be about 2 x |BlCrvAC| away
    assert worst_gap < PREBEND_AGREEMENT_M, f"max |ring offset - BlCrvAC| = {worst_gap:.3f} m"
    assert mirrored_gap > 2.0 * MIN_TIP_PREBEND_M * 0.9
