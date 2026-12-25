"""``bem.twist_estimator: flat_cut`` (L5 two-way T126): the opt-in flat-cut section-rotation estimator of the twist the BEM receives.

``flat_cut`` is the read whose mesh convergence T125 measured (``odd/tasks/l5-two-way.md`` L273 / L274; ``cut_operator`` of
``tools/l5tw_t123.py``): the skin elements are cut by the plane ``X . span = z_k`` at the strip centre, the displacement is
interpolated linearly along the cut element edges, every cut segment gives half its length to each of its two end points, and the
section rotation is the antisymmetric part of the weighted in-plane affine fit of those points.  The plane is perpendicular to the
span, so no bending rotation can alias into the read and no centroid-line table is needed; the read does not depend on which nodes a
mesh ring holds, which is where the production ring read fails at 0.8 R (L274).

Part A tests the pure operator (``section_contour.flat_cut_rotation_operator``) on a tapered, prebent tube whose node rings are NOT
planar; part B the participant wiring on the synthetic blade of ``test_twist_estimator_box_skin``.  Tolerances are arithmetic
exactness (``1e-12`` rad), not physical bounds:

(A1) any rigid motion (rotation vector about any axis, any centre, any translation) reads ``theta . span`` exactly;
(A2) any affine field ``u = A x + t`` reads ``(A_vu - A_uv) / 2``: in-plane strain and span gradients read zero;
(A3) on a planar node ring the cut at the ring's height IS ``ring_section_rotation`` with the skin tributary lengths (the
     production estimator), for a non-affine field: one estimator family, two supports;
(A4) the read is a linear functional of the nodal displacements of the cut elements only; triangles are cut like quads;
(A5) a height no element crosses, or that only grazes the mesh, gives ``None``;
(B1) the key: ``flat_cut`` is accepted, needs ``deformed_twist``, the default stays ``ring`` and builds nothing;
(B2) a rigid section rotation is returned exactly through ``_compute_deformed_geometry``;
(B3) the cut is taken at the strip CENTRE, not at the read ring: a linear twist rate reads ``rate * centre``;
(B4) the web elements are not cut (skin only), on the full mesh with webs;
(B5) a strip whose centre no skin element crosses is listed and reads the ring exactly; a mesh without elements raises.
"""

from __future__ import annotations

import numpy as np
import pytest

from aeroelast.solvers.bem import section_contour as sc

ABS_TOL = 1e-12
SPAN = np.array([0.0, 0.0, 1.0])


# ---------------------------------------------------------------------------------------------------------------
# Part A: the pure operator
# ---------------------------------------------------------------------------------------------------------------
def _tube(n_phi: int = 24, n_z: int = 9, wobble: float = 0.12, triangles: bool = False, planar_ring: int | None = None):
    """Tapered elliptical tube along z with a prebend in x; ring ``k`` sits at ``z = k`` plus a wobble in phi (non-planar rings).

    ``(coords (n, 3), corners (E, 4) with -1 in the fourth column of a triangle)``.  ``planar_ring`` keeps that ring flat.
    """
    phi = 2.0 * np.pi * np.arange(n_phi) / n_phi
    coords = []
    for k in range(n_z):
        scale = 1.0 - 0.05 * k
        dz = np.zeros(n_phi) if k == planar_ring else wobble * np.sin(2.0 * phi + 0.3 * k)
        coords.append(np.column_stack([scale * np.cos(phi) + 0.02 * k**2, 0.4 * scale * np.sin(phi), k + dz]))
    coords = np.vstack(coords)
    corners = []
    for k in range(n_z - 1):
        for j in range(n_phi):
            m = (j + 1) % n_phi
            a, b, c, d = k * n_phi + j, k * n_phi + m, (k + 1) * n_phi + m, (k + 1) * n_phi + j
            if triangles and (j + k) % 3 == 0:
                corners += [[a, b, c, -1], [a, c, d, -1]]
            else:
                corners.append([a, b, c, d])
    return coords, np.array(corners, dtype=np.intp)


def _read(op, u) -> float:
    nodes, gains = op
    return float(np.sum(gains * u[nodes]))


@pytest.mark.parametrize("triangles", [False, True])
@pytest.mark.parametrize("height", [0.5, 3.37, 6.9])
def test_rigid_motion_reads_the_span_component_of_the_rotation(height, triangles):
    coords, corners = _tube(triangles=triangles)
    theta = np.array([0.011, -0.023, 0.017])
    u = np.cross(theta, coords - np.array([0.3, -0.2, 4.0])) + np.array([0.5, -0.1, 0.2])
    op = sc.flat_cut_rotation_operator(coords, corners, SPAN, height)
    assert abs(_read(op, u) - theta[2]) < ABS_TOL


def test_affine_field_reads_its_antisymmetric_in_plane_part():
    coords, corners = _tube(triangles=True)
    rng = np.random.default_rng(126)
    a = 1e-2 * rng.standard_normal((3, 3))
    u = coords @ a.T + np.array([0.1, 0.2, 0.3])
    e1, e2 = sc.section_plane_axes(SPAN)
    expected = 0.5 * (e2 @ a @ e1 - e1 @ a @ e2)
    assert abs(_read(sc.flat_cut_rotation_operator(coords, corners, SPAN, 4.4), u) - expected) < ABS_TOL
    sym = a + a.T  # pure strain: no rotation
    assert abs(_read(sc.flat_cut_rotation_operator(coords, corners, SPAN, 4.4), coords @ sym.T)) < ABS_TOL


def test_cut_on_a_planar_ring_is_the_production_ring_estimator():
    ring_k, n_phi = 4, 24
    coords, corners = _tube(n_phi=n_phi, planar_ring=ring_k)
    u = 1e-2 * np.column_stack([np.sin(3.0 * coords[:, 1] + coords[:, 2]), np.cos(2.0 * coords[:, 0]), coords[:, 0] * coords[:, 1]])  # non-affine
    ring = np.arange(ring_k * n_phi, (ring_k + 1) * n_phi)
    edges = np.column_stack([ring, np.roll(ring, -1)])
    edges = np.sort(edges, axis=1)
    weights = sc.ring_tributary_lengths(ring, edges, coords)
    expected = sc.ring_section_rotation(coords[ring], u[ring], SPAN, weights=weights)
    op = sc.flat_cut_rotation_operator(coords, corners, SPAN, float(ring_k))
    assert set(op[0][np.abs(op[1]).max(axis=1) > 0.0]) == set(ring)  # only the ring's own nodes carry the read (the row below has zero gain)
    assert abs(_read(op, u) - expected) < ABS_TOL
    assert abs(expected) > 1e-4  # the comparison is not 0 == 0


def test_operator_is_linear_and_local():
    coords, corners = _tube(triangles=True)
    height = 3.37
    nodes, gains = sc.flat_cut_rotation_operator(coords, corners, SPAN, height)
    assert gains.shape == (len(nodes), 3)
    assert len(np.unique(nodes)) == len(nodes)
    z = coords[:, 2]
    cut = corners[[(z[c[c >= 0]].min() < height) and (z[c[c >= 0]].max() >= height) for c in corners]]
    assert set(nodes) <= set(cut[cut >= 0])  # nothing outside the cut elements is read
    assert np.abs(gains @ SPAN).max() < ABS_TOL  # the span-wise displacement is not read
    rng = np.random.default_rng(7)
    u, v = rng.standard_normal(coords.shape), rng.standard_normal(coords.shape)
    op = (nodes, gains)
    assert abs(_read(op, 2.0 * u - 3.0 * v) - (2.0 * _read(op, u) - 3.0 * _read(op, v))) < 1e-10


def test_height_outside_the_mesh_gives_none():
    coords, corners = _tube()
    assert sc.flat_cut_rotation_operator(coords, corners, SPAN, 50.0) is None
    assert sc.flat_cut_rotation_operator(coords, corners, SPAN, -3.0) is None
    assert sc.flat_cut_rotation_operator(coords, np.empty((0, 4), dtype=np.intp), SPAN, 3.0) is None


def test_plane_that_only_grazes_the_mesh_gives_none():
    """T126 finding (N20 strip 0): the lowest node of a non-flat root ring is cut by round-off only; that is not a section."""
    coords, corners = _tube()
    lowest = float(coords[:, 2].min())
    for height in (lowest + 1e-12, lowest + 1e-6):
        assert sc.flat_cut_rotation_operator(coords, corners, SPAN, height) is None
    assert sc.flat_cut_rotation_operator(coords, corners, SPAN, lowest + 0.3) is not None  # a real cut of the wobbling root ring


# ---------------------------------------------------------------------------------------------------------------
# Part B: the participant
# ---------------------------------------------------------------------------------------------------------------
pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

from aeroelast.solvers.bem import fsi_participant as fp  # noqa: E402
from tests.validation.bem.test_twist_estimator_box_skin import (  # noqa: E402
    N_RING_NODES,
    SPACING,
    THETA,
    _blade,
    _rigid_rotation,
    _stub,
)

RATE = 0.01  # rad / m, a linear twist rate about the z axis
OFFSET = 0.25  # m, the strip centres sit this far above their read ring (strictly between two rings)


def _cut_stub(cfg, n_rings: int = 7, offset: float = OFFSET):
    p = _stub(cfg, n_rings)
    p._strip_centres = p._strip_span + offset
    return p


def _twist_rate(p):
    """Rotation ``RATE * z`` about the z axis of every node: linear in z, so linear along the (vertical) spanwise edges."""
    c = p._ref_coords
    return np.column_stack([-RATE * c[:, 2] * c[:, 1], RATE * c[:, 2] * c[:, 0], np.zeros(len(c))])


def test_key_values_and_refusals():
    from aeroelast.core.config import BEMConfig

    assert BEMConfig.__dataclass_fields__["twist_estimator"].default == "ring"
    assert "flat_cut" in fp.TWIST_ESTIMATORS
    assert fp.twist_estimator_mode({"twist_estimator": "flat_cut"}) == "flat_cut"
    assert fp.twist_estimator_mode({}) == "ring"
    with pytest.raises(ValueError, match="deformed_twist"):
        fp.twist_estimator_mode({"twist_estimator": "flat_cut", "deformed_twist": False})


@pytest.mark.parametrize("cfg", [{}, {"twist_estimator": "ring"}, {"twist_estimator": "box_skin"}])
def test_other_estimators_build_no_cut(cfg):
    p = _cut_stub(cfg)
    p._init_twist_estimator()
    assert p._strip_cut_operators is None
    assert p.flat_cut_fallback_strips == ()


def test_rigid_section_rotation_is_returned_exactly():
    p = _cut_stub({"twist_estimator": "flat_cut"}, offset=0.0)  # cut on the rings: every strip has a section
    p._init_twist_estimator()
    assert p.flat_cut_fallback_strips == (0,)  # the root ring: nothing below it is cut (the half-open rule), it reads the ring
    assert p._strip_box_indices is None
    _, twist = p._compute_deformed_geometry(_rigid_rotation(p))
    assert np.abs(twist - (p._ref_twist - THETA)).max() < ABS_TOL


def test_cut_is_taken_at_the_strip_centre_not_at_the_ring():
    p = _cut_stub({"twist_estimator": "flat_cut"})
    p._init_twist_estimator()
    assert p.flat_cut_fallback_strips == (6,)  # the last centre is above the tip ring
    u = _twist_rate(p)
    table = p._section_kinematics_table(u)
    cut = np.array([p._strip_rotation(u, k, table) for k in range(6)])
    ring = np.array([p._section_rotation(u, p._strip_ring_indices[k], table) for k in range(6)])
    assert np.abs(cut - RATE * p._strip_centres[:6]).max() < ABS_TOL
    assert np.abs(ring - RATE * p._strip_span[:6]).max() < ABS_TOL
    assert np.abs(cut - ring - RATE * OFFSET).max() < ABS_TOL


def test_fallback_strip_is_listed_and_reads_the_ring_exactly():
    p = _cut_stub({"twist_estimator": "flat_cut"})
    p._init_twist_estimator()
    u = _twist_rate(p) + 1e-3 * np.sin(7.0 * p._ref_coords)
    table = p._section_kinematics_table(u)
    assert p._strip_cut_operators[6] is None
    assert p._strip_rotation(u, 6, table) == p._section_rotation(u, p._strip_ring_indices[6], table)


def test_webs_are_not_cut():
    full, coupling = _blade()
    skin = fp.skin_corner_rows(full)
    assert len(skin) == (7 - 1) * N_RING_NODES  # the 6 x 16 skin quads; the 6 x 2 x 3 web quads are left out
    assert len(fp.skin_corner_rows(coupling)) == len(skin)  # the coupling mesh keeps exactly the skin elements
    height = 2.5 * SPACING
    nodes, _ = sc.flat_cut_rotation_operator(full.coords_array, skin, SPAN, height)
    on_skin = np.zeros(len(full.nodes), dtype=bool)
    on_skin[[full.node_id_to_index[n.id] for n in coupling.nodes]] = True
    assert on_skin[nodes].all()


def test_mesh_without_elements_raises():
    p = _cut_stub({"twist_estimator": "flat_cut"})
    p._mesh = p._mesh.subset_to_nodes([n.id for n in p._mesh.nodes[:N_RING_NODES]])  # one ring: no element survives
    with pytest.raises(ValueError, match="skin element"):
        p._init_twist_estimator()
