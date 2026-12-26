"""``bem.twist_estimator`` (L5 two-way T61, S5 S11): the opt-in ``box_skin`` section-rotation estimator of the twist the BEM receives.

``ring`` (default, absent key) is the production estimator; ``box_skin`` is the T53 ``skin_between_arc`` read: the same
``ring_section_rotation`` on the skin nodes of the strip's read ring that lie between the outer shear-web junctions (both caps and
the two junction columns, without the nose and without the trailing-edge panel), with the production skin tributary weights.  The
shear-web interior nodes are not coupling nodes, so the BEM never receives their displacement: this is NOT the T53 ``box`` read
(``logs/l5_twoway/t61/README.md`` section 1).  The junction window is read once, on the reference geometry, from ``viz_mesh``.

The synthetic blade is a closed 16-node section (trailing edge x = -1, leading edge x = +1, two webs at x = -0.2 and x = +0.4 with two
interior nodes each) repeated at several spans; the *coupling* mesh keeps only the skin nodes, as ``allOuterShellNods`` does.

Tolerances are arithmetic exactness (``1e-12`` rad for an exact rigid rotation), not physical bounds:

(1) a rigid rotation of every section by a known angle is returned by both estimators;
(2) rigid rotation of the box + an added local rotation of the trailing-edge panel only: ``box_skin`` returns the box angle, ``ring`` does not;
(3) key absent or ``ring``: the pre-key arithmetic, ``array_equal``, and no box indices;
(4) the fallback rule: a ring with no web borrows the window of a ring within 1.0 m, with none within 1.0 m the strip is listed and
    reads exactly like ``ring``; a box that cannot define a section falls back at run time and is counted; bad values raise.
"""

from __future__ import annotations

import types

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node  # noqa: E402
from aeroelast.core.mesh.model import MeshModel  # noqa: E402
from aeroelast.solvers.bem import fsi_participant as fp  # noqa: E402

THETA = 0.03  # rad, the rigid rotation about +z
PHI = 0.05  # rad, the extra rotation of the trailing-edge panel
SPACING = 0.6  # m between rings: a ring 0.6 m from a web ring borrows its window, 1.2 m does not (limit 1.0 m)
N_RING_NODES = 16
UPPER_X = [-0.8, -0.5, -0.2, 0.0, 0.2, 0.4, 0.7]
WEB_X = (-0.2, 0.4)
BOX_IN_RING = [3, 4, 5, 6, 10, 11, 12, 13]  # x in [-0.2, 0.4], upper then lower (lower node of upper node i is 16 - i)
TE_PANEL_IN_RING = [0, 1, 2, 14, 15]  # x < -0.2: the trailing-edge panel
ABS_TOL = 1e-12


def _h(x: float) -> float:
    return 0.3 * np.sqrt(max(1.0 - x * x, 0.0))


def _blade(n_rings: int = 7, web_rings: int | None = None):
    """``(full_mesh, coupling_mesh)``: closed 16-node sections at ``z = k SPACING``; webs on rings ``0 .. web_rings - 1``."""
    web_rings = n_rings if web_rings is None else web_rings
    skin, web_interior = [], []
    for k in range(n_rings):
        z = k * SPACING
        ring = [Node([-1.0, 0.0, z])]
        ring += [Node([x, _h(x), z]) for x in UPPER_X]
        ring += [Node([1.0, 0.0, z])]
        ring += [Node([x, -_h(x), z]) for x in reversed(UPPER_X)]
        skin.append(ring)
        interior = []
        if k < web_rings:
            for x in WEB_X:
                interior.append([Node([x, _h(x) / 3.0, z]), Node([x, -_h(x) / 3.0, z])])
        web_interior.append(interior)
    skin_els, web_els = [], []
    for k in range(n_rings - 1):
        lo, hi = skin[k], skin[k + 1]
        for j in range(N_RING_NODES):
            m = (j + 1) % N_RING_NODES
            skin_els.append(MeshElement([lo[j], lo[m], hi[m], hi[j]], ElementType.quad))
        if k + 1 < web_rings:
            for (up_i, lo_i), inner_lo, inner_hi in zip(((3, 13), (6, 10)), web_interior[k], web_interior[k + 1], strict=True):
                chain_lo = [lo[up_i], *inner_lo, lo[lo_i]]
                chain_hi = [hi[up_i], *inner_hi, hi[lo_i]]
                for a in range(3):
                    web_els.append(MeshElement([chain_lo[a], chain_lo[a + 1], chain_hi[a + 1], chain_hi[a]], ElementType.quad))
    nodes = [n for ring, interior in zip(skin, web_interior, strict=True) for n in [*ring, *[m for pair in interior for m in pair]]]
    full = MeshModel(nodes=nodes, elements=skin_els + web_els)
    full.add_element_set(ElementSet(name="shell", elements=set(skin_els)))
    if web_els:
        full.add_element_set(ElementSet(name="allWebEls", elements=set(web_els)))
    coupling = full.subset_to_nodes([n.id for ring in skin for n in ring])
    return full, coupling


def _stub(cfg, n_rings: int = 7, web_rings: int | None = None):
    """The state ``_compute_deformed_geometry`` and ``_init_twist_estimator`` read: one strip per ring, the ring is the strip's read ring."""
    full, coupling = _blade(n_rings, web_rings)
    p = object.__new__(fp.BEMFSIParticipant)
    p._bem_cfg = dict(cfg)
    p._mesh, p._viz_mesh = coupling, full
    p._ref_coords = coupling.coords_array.copy()
    p._span_dir = np.array([0.0, 0.0, 1.0])
    p._mesh_span = p._ref_coords @ p._span_dir
    idx = [np.arange(N_RING_NODES * k, N_RING_NODES * (k + 1)) for k in range(n_rings)]
    p._strip_node_indices = idx
    p._strip_ring_indices = idx
    p._projector = types.SimpleNamespace(_strip_ring_groups=[[np.arange(N_RING_NODES)] for _ in range(n_rings)])
    p._ref_r = np.linspace(5.0, 60.0, n_rings)
    p._ref_twist = np.linspace(0.20, 0.01, n_rings)
    p._twist_mesh_to_bem = -1.0
    p._strip_span = np.array([p._mesh_span[i].mean() for i in idx])
    p._root_span = -1.0  # below the first ring: the shortening integral needs a root abscissa distinct from the first strip
    p._skin_edges = fp.skin_wall_edges(coupling)
    p._ring_weight_cache = {}
    return p


def _rigid_rotation(p, angle=THETA):
    """Exact rigid rotation by ``angle`` about +z of every section about its own centroid."""
    c = p._ref_coords
    u = np.zeros_like(c)
    for idx in p._strip_ring_indices:
        xy = c[idx, :2] - c[idx, :2].mean(axis=0)
        u[idx, 0] = -angle * xy[:, 1]
        u[idx, 1] = angle * xy[:, 0]
    return u


def _te_panel_rotation(p, angle=PHI):
    """Extra rotation by ``angle`` about the panel's own centre (x = -0.6) of the trailing-edge panel nodes only."""
    c = p._ref_coords
    u = np.zeros_like(c)
    for idx in p._strip_ring_indices:
        te = idx[TE_PANEL_IN_RING]
        u[te, 0] = -angle * c[te, 1]
        u[te, 1] = angle * (c[te, 0] + 0.6)
    return u


def _reads(p, u):
    table = p._section_kinematics_table(u)
    ring = np.array([p._section_rotation(u, r, table) for r in p._strip_ring_indices])
    strip = np.array([p._strip_rotation(u, k, table) for k in range(len(p._strip_ring_indices))])
    return ring, strip


# ---------------------------------------------------------------------------------------------------------------
# (1) a rigid rotation is returned exactly by both estimators
# ---------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("estimator", ["ring", "box_skin"])
def test_rigid_section_rotation_is_returned_exactly(estimator):
    p = _stub({"twist_estimator": estimator})
    p._init_twist_estimator()
    _, twist = p._compute_deformed_geometry(_rigid_rotation(p))
    # a +z rotation is nose-up and lowers theta: _twist_mesh_to_bem = -1
    assert np.abs(twist - (p._ref_twist - THETA)).max() < ABS_TOL


# ---------------------------------------------------------------------------------------------------------------
# (2) the box ignores the trailing-edge panel, the ring does not
# ---------------------------------------------------------------------------------------------------------------
def test_box_skin_returns_the_box_angle_and_ring_does_not():
    u = None
    out = {}
    for estimator in ("ring", "box_skin"):
        p = _stub({"twist_estimator": estimator})
        p._init_twist_estimator()
        u = _rigid_rotation(p) + _te_panel_rotation(p)
        _, twist = p._compute_deformed_geometry(u)
        out[estimator] = twist - p._ref_twist  # = -omega read
    assert np.abs(out["box_skin"] + THETA).max() < ABS_TOL
    assert np.abs(out["ring"] + THETA).min() > 0.05 * PHI  # every strip's ring read is pulled by the local panel rotation


def test_box_nodes_are_the_skin_between_the_outer_junctions():
    p = _stub({"twist_estimator": "box_skin"})
    p._init_twist_estimator()
    assert p.box_skin_fallback_strips == ()
    for k, box in enumerate(p._strip_box_indices):
        assert np.array_equal(np.sort(box), N_RING_NODES * k + np.array(sorted(BOX_IN_RING)))


# ---------------------------------------------------------------------------------------------------------------
# (3) ``ring`` asked for: the pre-key behaviour, bit for bit (the key absent is ``flat_cut`` since T127)
# ---------------------------------------------------------------------------------------------------------------
def test_ring_is_the_pre_key_arithmetic():
    p = _stub({"twist_estimator": "ring"})
    p._init_twist_estimator()
    assert p._strip_box_indices is None
    assert p.box_skin_fallback_strips == ()
    u = _rigid_rotation(p) + _te_panel_rotation(p) + 1e-3 * np.sin(7.0 * p._ref_coords)
    _, twist = p._compute_deformed_geometry(u)
    table = p._section_kinematics_table(u)
    expected = np.array(
        [p._ref_twist[k] + 1.0 * (p._twist_mesh_to_bem * p._section_rotation(u, p._strip_ring_indices[k], table)) for k in range(len(twist))]
    )
    np.testing.assert_array_equal(twist, expected)


def test_config_key_values():
    assert fp.twist_estimator_mode({"twist_estimator": "ring"}) == "ring"
    assert fp.twist_estimator_mode({"twist_estimator": "box_skin"}) == "box_skin"


# ---------------------------------------------------------------------------------------------------------------
# (4) the fallback rule and the refusals
# ---------------------------------------------------------------------------------------------------------------
def test_ring_without_a_web_borrows_within_one_metre_and_falls_back_beyond():
    p = _stub({"twist_estimator": "box_skin"}, n_rings=7, web_rings=5)  # webs on rings 0-4; ring 5 is 0.6 m from ring 4, ring 6 is 1.2 m
    p._init_twist_estimator()
    assert p.box_skin_fallback_strips == (6,)
    assert p._strip_box_indices[6] is None
    assert np.array_equal(np.sort(p._strip_box_indices[5]), N_RING_NODES * 5 + np.array(sorted(BOX_IN_RING)))  # the borrowed window
    u = _rigid_rotation(p) + _te_panel_rotation(p)
    ring, strip = _reads(p, u)
    assert np.abs(strip[:6] - THETA).max() < ABS_TOL  # box strips, the borrowed one included
    assert strip[6] == ring[6]  # the fallback strip IS the ring read, exactly
    assert abs(ring[6] - THETA) > 0.05 * PHI  # and the ring read there carries the panel rotation


def test_box_skin_with_every_strip_on_the_ring_is_named_ring():
    """T127 D1: ``box_skin`` asked for, no strip has a box (every one reads the ring): the estimator in effect is the ring, by name."""
    p = _stub({"twist_estimator": "box_skin"}, n_rings=7, web_rings=2)  # webs on rings 0-1 only
    keep = slice(3, 7)  # strips on rings 3-6: the nearest window (ring 1) is 1.2 m or more away, beyond the 1.0 m borrow limit
    ring = _stub({"twist_estimator": "ring"}, n_rings=7, web_rings=2)
    for q in (p, ring):
        q._strip_node_indices = q._strip_node_indices[keep]
        q._strip_ring_indices = q._strip_ring_indices[keep]
        q._projector = types.SimpleNamespace(_strip_ring_groups=q._projector._strip_ring_groups[keep])
        q._ref_r, q._ref_twist, q._strip_span = q._ref_r[keep], q._ref_twist[keep], q._strip_span[keep]
        q._init_twist_estimator()
    assert p.box_skin_fallback_strips == (0, 1, 2, 3)
    assert (p.twist_estimator_key, p.twist_estimator_effective) == ("box_skin", "ring")
    assert p.twist_estimator_reason == fp.TWIST_ESTIMATOR_REASON_NO_STRIP_BOX
    u = _rigid_rotation(p) + _te_panel_rotation(p) + 1e-3 * np.sin(7.0 * p._ref_coords)
    np.testing.assert_array_equal(p._compute_deformed_geometry(u)[1], ring._compute_deformed_geometry(u)[1])
    # a partial fallback keeps the name: most strips do read the box
    partial = _stub({"twist_estimator": "box_skin"}, n_rings=7, web_rings=5)
    partial._init_twist_estimator()
    assert partial.box_skin_fallback_strips == (6,)
    assert (partial.twist_estimator_effective, partial.twist_estimator_reason) == ("box_skin", fp.TWIST_ESTIMATOR_REASON_KEY)


def test_runtime_box_that_cannot_define_a_section_falls_back_and_is_counted():
    p = _stub({"twist_estimator": "box_skin"})
    p._init_twist_estimator()
    p._strip_box_indices[2] = p._strip_box_indices[2][:2]  # two nodes: no 2-D section
    u = _rigid_rotation(p) + _te_panel_rotation(p)
    table = p._section_kinematics_table(u)
    assert p._strip_rotation(u, 2, table) == p._section_rotation(u, p._strip_ring_indices[2], table)
    assert p.last_box_skin_runtime_fallbacks == 1


def test_bad_values_and_no_op_configurations_raise():
    with pytest.raises(ValueError, match="twist_estimator"):
        fp.twist_estimator_mode({"twist_estimator": "box"})
    with pytest.raises(ValueError, match="deformed_twist"):
        fp.twist_estimator_mode({"twist_estimator": "box_skin", "deformed_twist": False})
    assert fp.twist_estimator_mode({"twist_estimator": "ring", "deformed_twist": False}) == "ring"
    p = _stub({"twist_estimator": "box_skin"})
    p._viz_mesh = p._mesh  # a mesh with no shear-web element set: no junction can exist
    with pytest.raises(ValueError, match="web"):
        p._init_twist_estimator()
