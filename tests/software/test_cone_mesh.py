"""The coned structure (L3 v2 closure S39 / T60, L98-L99): ``core/mesh/cone.py``.

Three groups, each with the reference it is checked against:

1. **precone 0 is the identity, bit for bit** (the contract that S-4, the v2 L3 tests and Zhou-secondary stay unchanged):
   coordinates ``np.array_equal`` before and after, span exactly ``[0, 0, 1]``, normal exactly ``[0, 1, 0]``; also
   ``bem.cone_structure: false`` with ``bem.precone = -4`` (precone for the aerodynamics only; the key defaults to true
   since 2026-12-28, before that an absent key meant false).
2. **geometry**: the cone is a rigid rotation about the hub (hub point fixed, lengths kept) that takes the blade tip to
   **-y** (upwind, the side the windIO prebend lies on: tip y = -3.98 m on the official yaml, so +y is downwind and the
   rotor axis) for ``precone = -4`` (ElastoDyn sign), with ``R z = (0, sin c, cos c)``.
3. **the centrifugal flap moment of the coned production blade** (the sign by the physics, not by eye): the Rust nodal
   centrifugal load (``assemble_centrifugal_load``, omega 7.56 rpm about +y through ``(0, 0, -3.97)``) on the gmsh N20 AR 1
   mid-surface blade (``build_v2_blade(0.25, "mid", mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=20)``), moment
   about the root centroid, positive when it pushes the tip downwind (**adds to the thrust moment**).

   Reference for the cone-minus-straight difference (what the cone adds): L95 (``odd/tasks/l3-v2-closure.md``,
   ``logs/l3v2/p7c/cone_beamdyn.json``) gives BeamDyn precone -4 minus 0 **4.341 MN m** and the point-mass analytic on the
   deck key points ``5.037 - 0.469 = 4.568`` MN m, band **4.34-4.57**.  Those are the *deck* mass distribution; the shell
   carries its own (mass +0.16 %, excess at eta 0.4-0.8, L94), so the band is scaled by the measured ratio of the
   point-mass analytic on the **shell's own nodal masses** (lumped from the assembled ``M``, an independent code path from
   the Rust centrifugal load) to the deck analytic.  One assertion besides the sign: the Rust load reproduces the
   shell's own point-mass analytic to 1 % (the lumping of ``M`` rows against the consistent centrifugal load).  The
   scaled L95 band is **printed, not asserted** (user decision D2, L102): its upper edge *is* the shell analytic (the
   deck analytic times the ratio), so as an assertion it only repeated the 1 % check with no margin; it failed at
   4.6437 vs 4.6436 MN m and a 1 % widening added after that result was reverted (rule 2).
"""

from __future__ import annotations

import copy

import numpy as np
import pytest

from aeroelast.core.mesh.cone import (
    cone_pivot,
    cone_directions,
    cone_mesh,
    cone_rotation,
    resolve_precone,
    structure_precone,
)

HUB = np.array([0.0, 0.0, -3.97])
OMEGA = 0.7916813487046279  # 7.56 rpm
AXIS = np.array([0.0, 1.0, 0.0])

L95_BAND_MNM = (4.341, 4.568)  # BeamDyn delta, deck point-mass analytic delta (logs/l3v2/p7c/cone_beamdyn.json)
L95_DECK_ANALYTIC_MNM = 5.037042107187394 - 0.4689103130387977  # exact point mass on the deck key points, cone minus straight


def _points():
    rng = np.random.default_rng(7)
    return rng.normal(size=(40, 3)) * [3.0, 1.0, 60.0]


class _Node:
    def __init__(self, xyz):
        self.coords = np.asarray(xyz, float)
        self.x, self.y, self.z = self.coords


class _Mesh:
    """The two members ``cone_mesh`` touches: ``coords_array`` (getter/setter)."""

    def __init__(self, xyz):
        self.nodes = [_Node(p) for p in xyz]

    @property
    def coords_array(self):
        return np.array([n.coords for n in self.nodes])

    @coords_array.setter
    def coords_array(self, value):
        for n, v in zip(self.nodes, value, strict=True):
            n.coords, (n.x, n.y, n.z) = v, v


# ---------------------------------------------------------------------------------------------------------------
# (3 of the spec) precone 0: bit-identical
# ---------------------------------------------------------------------------------------------------------------
def test_precone_zero_leaves_coords_and_span_bit_identical():
    mesh = _Mesh(_points())
    before = mesh.coords_array.copy()
    assert cone_mesh(mesh, 0.0, HUB) is mesh
    assert np.array_equal(mesh.coords_array, before)  # bit-for-bit, not allclose
    span, normal = cone_directions(0.0)
    assert np.array_equal(span, [0.0, 0.0, 1.0]) and np.array_equal(normal, [0.0, 1.0, 0.0])
    assert np.array_equal(cone_rotation(0.0), np.eye(3))
    # the structure side asks for 0 whenever the cone is switched off, whatever precone says
    for bem in ({}, {"precone": -4.0, "cone_structure": False}, {"precone": 0.0, "cone_structure": True}):
        assert structure_precone(bem) == 0.0, bem


def test_precone_nonzero_with_the_cone_off_is_not_applied():
    """A case that states ``bem.precone`` for the aerodynamics only says ``cone_structure: false``: the structure stays straight."""
    mesh = _Mesh(_points())
    before = mesh.coords_array.copy()
    cone_mesh(mesh, structure_precone({"precone": -4.0, "cone_structure": False}), HUB)
    assert np.array_equal(mesh.coords_array, before)


# ---------------------------------------------------------------------------------------------------------------
# geometry
# ---------------------------------------------------------------------------------------------------------------
def test_cone_is_a_rigid_rotation_about_the_hub_with_upwind_tip_for_negative_precone():
    X = _points()
    mesh = _Mesh(X)
    cone_mesh(mesh, -4.0, HUB)
    Y = mesh.coords_array
    assert np.allclose(np.linalg.norm(Y - HUB, axis=1), np.linalg.norm(X - HUB, axis=1), rtol=0, atol=1e-12)
    assert np.allclose(Y[:, 0], X[:, 0], atol=1e-12)  # rotation about the tangential axis +x
    # a point on the blade axis a distance L above the hub: y = L sin(c) < 0 (upwind), z = L cos(c)
    mesh = _Mesh([HUB + [0.0, 0.0, 100.0], HUB])
    cone_mesh(mesh, -4.0, HUB)
    tip, hub = mesh.coords_array
    assert np.allclose(hub, HUB, atol=1e-15)
    assert tip[1] == pytest.approx(-100.0 * np.sin(np.radians(4.0)), abs=1e-12) and tip[1] < 0.0
    assert tip[2] - HUB[2] == pytest.approx(100.0 * np.cos(np.radians(4.0)), abs=1e-12)
    span, normal = cone_directions(-4.0)
    assert np.allclose(span, [0.0, -np.sin(np.radians(4.0)), np.cos(np.radians(4.0))], atol=1e-15)
    assert abs(span @ normal) < 1e-15 and np.linalg.norm(normal) == pytest.approx(1.0, abs=1e-15)


def test_precone_has_one_source_and_disagreement_is_an_error():
    assert resolve_precone(-4.0) == -4.0 and resolve_precone(-4.0, -4.0) == -4.0
    with pytest.raises(ValueError, match="precone disagrees"):
        resolve_precone(-4.0, 0.0)
    assert structure_precone({"precone": -4.0, "cone_structure": True}) == -4.0
    with pytest.raises(ValueError, match="precone disagrees"):
        structure_precone({"precone": -4.0, "cone_structure": True}, 4.0)


# ---------------------------------------------------------------------------------------------------------------
# (2 of the spec) the coned centrifugal root flap moment on the production blade
# ---------------------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def blade():
    pytest.importorskip("petsc4py", reason="PETSc not available")
    from tests.support.v2_blade import build_v2_blade

    return build_v2_blade(0.25, skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=20)


def _centrifugal_flap(blade, precone):
    """``(flap MN m, analytic on the nodal masses MN m)``: + pushes the tip downwind (+y), about the root centroid."""
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily

    mesh0, props = blade
    mesh = copy.deepcopy(mesh0)  # build_v2_blade memoises: never cone the shared mesh
    cone_mesh(mesh, precone, HUB)
    span, _ = cone_directions(precone)
    asm = MeshAssembler(
        mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": tuple(span), "properties": props}}
    )
    f = np.asarray(asm.assemble_centrifugal_load(OMEGA, AXIS, HUB)).reshape(-1, 6)[:, :3]
    X = mesh.coords_array
    idx = [mesh.node_id_to_index[n] for n in mesh.get_node_set("RootNodes").nodes]
    d = X - X[idx].mean(axis=0)
    flap = -np.cross(d, f)[:, 0].sum() / 1e6  # (d x f)_x = d_y f_z - d_z f_y; downwind push is -x

    from scipy.sparse import coo_matrix

    rows, cols, vals = asm._rust.assemble_m()
    n_dof = asm.dofs_count
    M = coo_matrix((np.asarray(vals), (np.asarray(rows), np.asarray(cols))), shape=(n_dof, n_dof)).tocsr()
    m = np.array([M.getrow(i * 6).sum() for i in range(len(X))])
    p = X - HUB
    rho = p - np.outer(p @ AXIS, AXIS)
    f_point = OMEGA**2 * m[:, None] * rho
    analytic = -np.cross(d, f_point)[:, 0].sum() / 1e6
    return float(flap), float(analytic)


def test_cone_pivot_is_the_hub_and_a_disagreeing_rotation_centre_is_an_error():
    """S39 "about the hub": the pivot is ``(0, 0, -bem.hub_radius)``; the structure's ``solver.rotor.rotation_center``
    must agree (verifier T61: the default ``[0, 0, 0]`` would cone a forgotten case about the blade root, silently)."""
    assert cone_pivot(3.97) == (0.0, 0.0, -3.97)
    assert cone_pivot(3.97, (0.0, 0.0, -3.97)) == (0.0, 0.0, -3.97)
    with pytest.raises(ValueError, match="rotation_center"):
        cone_pivot(3.97, (0.0, 0.0, 0.0))
    with pytest.raises(ValueError, match="hub_radius"):
        cone_pivot(0.0)


def test_coned_centrifugal_flap_moment_adds_to_thrust_and_matches_l95(blade):
    straight, straight_pm = _centrifugal_flap(blade, 0.0)
    coned, coned_pm = _centrifugal_flap(blade, -4.0)
    delta, delta_pm = coned - straight, coned_pm - straight_pm
    ratio = delta_pm / L95_DECK_ANALYTIC_MNM
    lo, hi = L95_BAND_MNM[0] * ratio, L95_BAND_MNM[1] * ratio
    print(
        f"\n[centrifugal root flap moment, 7.56 rpm, N20 AR 1 mid blade; + = tip downwind = adds to thrust moment]\n"
        f"  straight {straight:.4f}  coned {coned:.4f}  cone-minus-straight {delta:.4f} MN m "
        f"(point mass on the shell's nodal masses: {delta_pm:.4f}; deck analytic {L95_DECK_ANALYTIC_MNM:.4f}; "
        f"shell/deck ratio {ratio:.4f})\n"
        f"  L95 band {L95_BAND_MNM[0]}-{L95_BAND_MNM[1]} MN m raw; scaled by the shell mass distribution: {lo:.4f}-{hi:.4f}"
    )
    assert delta > 0.0 and coned > straight > 0.0, "the upwind cone must ADD to the thrust moment (L95), not relieve it"
    assert delta == pytest.approx(delta_pm, rel=0.01), "the Rust centrifugal load vs the point mass on the nodal masses"
