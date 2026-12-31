"""``bem.twist_estimator: flat_cut`` (L5 two-way T126; the default since T127, L281): the flat-cut section-rotation estimator of the twist the BEM receives.

``flat_cut`` is the read whose mesh convergence T125 measured (``odd/tasks/l5-two-way.md`` L273 / L274; ``cut_operator`` of
``tools/l5tw_t123.py``): the skin elements are cut by the plane ``X . span = z_k`` at the strip centre, the displacement is
interpolated linearly along the cut element edges, every cut segment gives half its length to each of its two end points, and the
section rotation is the antisymmetric part of the weighted in-plane affine fit of those points.  The plane is perpendicular to the
span, so no bending rotation can alias into the read and no centroid-line table is needed; the read does not depend on which nodes a
mesh ring holds, which is where the ring read fails at 0.8 R (L274).

Part A tests the pure operator (``section_contour.flat_cut_rotation_operator``) on a tapered, prebent tube whose node rings are NOT
planar; part B the participant wiring on the synthetic blade of ``test_twist_estimator_box_skin``.  Tolerances are arithmetic
exactness (``1e-12`` rad), not physical bounds:

(A1) any rigid motion (rotation vector about any axis, any centre, any translation) reads ``theta . span`` exactly;
(A2) any affine field ``u = A x + t`` reads ``(A_vu - A_uv) / 2``: in-plane strain and span gradients read zero;
(A3) on a planar node ring the cut at the ring's height IS ``ring_section_rotation`` with the skin tributary lengths (the
     ``ring`` estimator), for a non-affine field: one estimator family, two supports;
(A4) the read is a linear functional of the nodal displacements of the cut elements only; triangles are cut like quads;
(A5) a height no element crosses, or that only grazes the mesh, gives ``None``;
(B1) the key: ``flat_cut`` is accepted and is the default; asked for explicitly it needs ``deformed_twist``; the others build no cut;
(B2) a rigid section rotation is returned exactly through ``_compute_deformed_geometry``;
(B3) the cut is taken at the strip CENTRE, not at the read ring: a linear twist rate reads ``rate * centre``;
(B4) the web elements are not cut (skin only), on the full mesh with webs;
(B5) a strip whose centre no skin element crosses is listed and reads the ring exactly; a mesh without elements raises when the key is explicit.

Part C (T127): the key ABSENT.  (C1) it is the explicit ``flat_cut``, bit for bit; (C2) on a mesh without skin elements it reads the ring
through a named fallback with one WARNING; (C3) with ``deformed_twist: false`` nothing is built and nothing raises; (C4) the estimator in
effect is an attribute, a file of the run's output folder and a block of ``tools/l5tw_t61_health.py``.
"""

from __future__ import annotations

import logging
import sys
import types
from pathlib import Path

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

    assert BEMConfig.__dataclass_fields__["twist_estimator"].default == "box_cut"
    assert "flat_cut" in fp.TWIST_ESTIMATORS
    assert fp.twist_estimator_mode({"twist_estimator": "flat_cut"}) == "flat_cut"
    assert fp.twist_estimator_mode({}) == "box_cut"
    assert fp.twist_estimator_mode({"deformed_twist": False}) == "box_cut"  # legal: no estimator acts
    with pytest.raises(ValueError, match="deformed_twist"):
        fp.twist_estimator_mode({"twist_estimator": "flat_cut", "deformed_twist": False})


@pytest.mark.parametrize("cfg", [{"twist_estimator": "ring"}, {"twist_estimator": "box_skin"}])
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


# ---------------------------------------------------------------------------------------------------------------
# Part C: the key absent (T127). This stub has no shear web, so the default box_cut falls back to flat_cut by name.
# ---------------------------------------------------------------------------------------------------------------
LOGGER = "aeroelast.solvers.bem.fsi_participant"


def _nodes_only(p):
    """Give the stub a coupling mesh without elements: what a nodes-only mesh or a direct caller hands the participant."""
    p._mesh = types.SimpleNamespace(nodes=p._mesh.nodes, elements=[], element_sets={}, node_id_to_index=p._mesh.node_id_to_index)
    return p


def _field(p):
    return _twist_rate(p) + 1e-3 * np.sin(7.0 * p._ref_coords)


def test_absent_key_is_the_explicit_flat_cut_bit_for_bit():
    absent, explicit = _cut_stub({}), _cut_stub({"twist_estimator": "flat_cut"})
    absent._init_twist_estimator()
    explicit._init_twist_estimator()
    assert absent.twist_estimator_effective == explicit.twist_estimator_effective == "flat_cut"
    assert absent.flat_cut_fallback_strips == explicit.flat_cut_fallback_strips == (6,)
    for a, b in zip(absent._strip_cut_operators, explicit._strip_cut_operators, strict=True):
        assert (a is None) == (b is None)
        if a is not None:
            np.testing.assert_array_equal(a[0], b[0])
            np.testing.assert_array_equal(a[1], b[1])
    u = _field(absent)
    np.testing.assert_array_equal(absent._compute_deformed_geometry(u)[1], explicit._compute_deformed_geometry(u)[1])
    ring = _cut_stub({"twist_estimator": "ring"})
    ring._init_twist_estimator()
    assert np.abs(ring._compute_deformed_geometry(u)[1] - absent._compute_deformed_geometry(u)[1]).max() > 1e-4  # the default does act


def test_absent_key_without_skin_elements_reads_the_ring_by_name(caplog):
    p = _nodes_only(_cut_stub({}))
    with caplog.at_level(logging.INFO, logger=LOGGER):
        p._init_twist_estimator()
    assert p.twist_estimator_effective == "ring"
    assert p.twist_estimator_reason == fp.TWIST_ESTIMATOR_REASON_NO_SKIN_ELEMENTS
    assert p._strip_cut_operators is None
    warnings = [r.getMessage() for r in caplog.records if r.levelno >= logging.WARNING]
    assert len(warnings) == 1 and fp.TWIST_ESTIMATOR_REASON_NO_SKIN_ELEMENTS in warnings[0]
    ring = _cut_stub({"twist_estimator": "ring"})
    ring._init_twist_estimator()
    u = _field(p)
    np.testing.assert_array_equal(p._compute_deformed_geometry(u)[1], ring._compute_deformed_geometry(u)[1])


@pytest.mark.parametrize("cfg", [{}, {"twist_estimator": "flat_cut"}])
def test_a_mesh_no_strip_centre_cuts_is_named_ring_not_flat_cut(cfg, caplog):
    """Elements exist but every strip falls back: the strip rule is unchanged (no exception), the estimator in effect is the ring."""
    p = _cut_stub(cfg, offset=1.0e3)
    with caplog.at_level(logging.INFO, logger=LOGGER):
        p._init_twist_estimator()
    assert p.flat_cut_fallback_strips == tuple(range(7))
    assert (p.twist_estimator_effective, p.twist_estimator_reason) == ("ring", fp.TWIST_ESTIMATOR_REASON_NO_STRIP_CUT)
    named = [r.getMessage() for r in caplog.records if r.levelno >= logging.WARNING]
    assert len(named) == (1 if cfg else 2)  # the strip rule's own; with the key absent also "no box on this mesh"
    ring = _cut_stub({"twist_estimator": "ring"}, offset=1.0e3)
    ring._init_twist_estimator()
    u = _field(p)
    np.testing.assert_array_equal(p._compute_deformed_geometry(u)[1], ring._compute_deformed_geometry(u)[1])


def test_explicit_flat_cut_without_skin_elements_raises():
    with pytest.raises(ValueError, match="skin element"):
        _nodes_only(_cut_stub({"twist_estimator": "flat_cut"}))._init_twist_estimator()


@pytest.mark.parametrize("nodes_only", [False, True])
def test_absent_key_without_deformed_twist_builds_nothing(nodes_only, caplog):
    p = _cut_stub({"deformed_twist": False})
    if nodes_only:
        _nodes_only(p)
    with caplog.at_level(logging.INFO, logger=LOGGER):
        p._init_twist_estimator()
    assert p._strip_cut_operators is None and p._strip_box_indices is None
    assert p.flat_cut_fallback_strips == ()
    assert p.twist_estimator_effective == "none"
    assert p.twist_estimator_reason == fp.TWIST_ESTIMATOR_REASON_NOT_FED
    assert not [r for r in caplog.records if r.levelno >= logging.WARNING]
    np.testing.assert_array_equal(p._compute_deformed_geometry(_field(p))[1], p._ref_twist)


@pytest.mark.parametrize("key", [None, "ring"])
def test_twist_enabled_after_construction_reads_the_ring_and_says_so(key):
    """T127 D2: built with ``deformed_twist: false`` (no cut), switched on afterwards (``case3_helpers.read_twist``, ``l7a_common``).

    The read is the ring, bit for bit, and the report names what is read at the moment it is asked, not what was built.
    """
    cfg = {"deformed_twist": False} if key is None else {"deformed_twist": False, "twist_estimator": key}
    p = _cut_stub(cfg)
    p._init_twist_estimator()
    assert (p.twist_estimator_effective, p.twist_estimator_reason) == ("none", fp.TWIST_ESTIMATOR_REASON_NOT_FED)
    u = _field(p)
    np.testing.assert_array_equal(p._compute_deformed_geometry(u)[1], p._ref_twist)
    p._bem_cfg["deformed_twist"] = True
    reason = fp.TWIST_ESTIMATOR_REASON_ENABLED_AFTER_CONSTRUCTION if key is None else fp.TWIST_ESTIMATOR_REASON_KEY
    assert (p.twist_estimator_effective, p.twist_estimator_reason) == ("ring", reason)
    assert p._strip_cut_operators is None and p._strip_box_indices is None
    ring = _cut_stub({"twist_estimator": "ring"})
    ring._init_twist_estimator()
    twist = p._compute_deformed_geometry(u)[1]
    np.testing.assert_array_equal(twist, ring._compute_deformed_geometry(u)[1])
    assert np.abs(twist - p._ref_twist).max() > 1e-4  # the read does act
    p._bem_cfg["deformed_twist"] = False
    assert (p.twist_estimator_effective, p.twist_estimator_reason) == ("none", fp.TWIST_ESTIMATOR_REASON_NOT_FED)


def test_twist_disabled_after_construction_is_named_none():
    """The converse of D2: a built flat cut whose feedback is switched off feeds the reference twist, and the report says so."""
    p = _cut_stub({})
    p._init_twist_estimator()
    assert p.twist_estimator_effective == "flat_cut"
    p._bem_cfg["deformed_twist"] = False
    assert (p.twist_estimator_effective, p.twist_estimator_reason) == ("none", fp.TWIST_ESTIMATOR_REASON_NOT_FED)
    np.testing.assert_array_equal(p._compute_deformed_geometry(_field(p))[1], p._ref_twist)
    p._bem_cfg["deformed_twist"] = True
    assert (p.twist_estimator_effective, p.twist_estimator_reason) == ("flat_cut", fp.TWIST_ESTIMATOR_REASON_NO_BOX)


@pytest.mark.parametrize("mode", ["ring", "box_skin", "flat_cut"])
def test_explicit_key_is_the_estimator_in_effect(mode):
    p = _cut_stub({"twist_estimator": mode})
    p._init_twist_estimator()
    assert (p.twist_estimator_effective, p.twist_estimator_reason) == (mode, fp.TWIST_ESTIMATOR_REASON_KEY)


def test_participant_that_never_ran_the_init_names_the_ring():
    p = _cut_stub({})
    assert (p.twist_estimator_effective, p.twist_estimator_reason) == ("ring", fp.TWIST_ESTIMATOR_REASON_NOT_INITIALISED)


def test_estimator_in_effect_is_written_and_read_by_the_health_tool(tmp_path):
    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
    import l5tw_t61_health as health

    run = tmp_path / "run"
    out = run / "bem_fsi_results"
    out.mkdir(parents=True)
    assert health.twist_estimator_record(run)["status"] == "not recorded"  # never a silent "ring"
    (run / "fluid.log").write_text(
        "10:32:19 [INFO] BEM twist estimator flat_cut: 52 of 53 strips read the flat cut at their centre\n"
        "10:32:19 [WARNING] BEM twist estimator flat_cut: no skin element is cut at the centre of strips [0]; they read the ring (production) estimator\n"
    )
    old = health.twist_estimator_record(run)  # a run written before T127 (11800099): its log names the cut
    assert (old["status"], old["effective"], old["fallback_strips"]) == ("from fluid.log", "flat_cut", [0])
    p = _cut_stub({})
    p._output_folder = out
    p._init_twist_estimator()
    p._write_twist_estimator_record()
    new = health.twist_estimator_record(run)
    assert new["status"] == "recorded"
    assert new["key"] is None  # absent in the case file
    assert (new["effective"], new["reason"]) == ("flat_cut", fp.TWIST_ESTIMATOR_REASON_NO_BOX)
    assert (new["fallback_strips"], new["n_strips"]) == ([6], 7)
