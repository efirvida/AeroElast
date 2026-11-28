"""The silent strip paths of the BEM -> shell coupling are counted and reported (S25, T42).

Four paths used to change what the shell receives without leaving a trace:

* an empty strip (no mesh node) is skipped by ``ForceProjector.project``;
* a strip whose wall-flow realisation falls back to the minimum-norm ``_distribute`` (no ring
  sections, no realisable ring, several rings without per-ring sections, an unusable contour);
* an unrealisable ring of an otherwise usable strip, skipped by the multi-cell branch;
* a strip whose twist ring gives ``None`` (``BEMFSIParticipant._section_rotation``), which keeps its
  reference twist.

Each is now a counter on ``ForceProjector.last_projection_diagnostics`` /
``BEMFSIParticipant.last_twist_diagnostics`` plus one WARNING per call when a counter is nonzero.
No number produced changes: the forces and the twists are compared bit for bit.

The twist counter is exercised on a participant built with ``object.__new__`` and only the
attributes ``_compute_deformed_geometry`` reads: a real participant needs a CCBlade solver and a
preCICE-less blade deck that this test does not need.
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import numpy as np
import pytest

from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node
from aeroelast.core.mesh.model import MeshModel
from aeroelast.solvers.bem import fsi_participant as fp
from aeroelast.solvers.bem.force_projection import ForceProjector, realise_section_load

from tests.validation.bem.test_force_projection import (
    _make_simple_blade_aero,
    _make_uniform_bem_result,
)

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT / "tools"))

SPAN = np.array([0.0, 0.0, 1.0])
MARKER = "BEM->shell projection strip diagnostics"
PROPS = {"shell": {"type": "isotropic", "e": 7.0e10, "nu": 0.3, "rho": 2700.0, "thickness": 0.01}}
N_RING = 8


def _tube(z_levels, with_set=True):
    """Elliptical closed rings at ``z_levels`` joined by quads, every quad in the ``shell`` set."""
    nodes = []
    for z in z_levels:
        for i in range(N_RING):
            angle = 2 * np.pi * i / N_RING
            nodes.append(Node([0.2 * np.cos(angle), 0.1 * np.sin(angle), z]))
    elements = []
    for ring in range(len(z_levels) - 1):
        for i in range(N_RING):
            j = (i + 1) % N_RING
            elements.append(
                MeshElement(
                    [
                        nodes[ring * N_RING + i],
                        nodes[ring * N_RING + j],
                        nodes[(ring + 1) * N_RING + j],
                        nodes[(ring + 1) * N_RING + i],
                    ],
                    ElementType.quad,
                )
            )
    mesh = MeshModel(nodes=nodes, elements=elements)
    if with_set:
        mesh.add_element_set(ElementSet(name="shell", elements=set(elements)))
    return mesh


def _bem(aero, normal=100.0, tangential=20.0):
    return _make_uniform_bem_result(aero, Np_val=normal, Tp_val=tangential)


def _records(caplog):
    return [r for r in caplog.records if MARKER in r.getMessage()]


# ---------------------------------------------------------------------------
# ForceProjector.project
# ---------------------------------------------------------------------------


def test_a_normal_projection_reports_every_counter_zero_and_does_not_warn(caplog):
    # stations 0 and 2 -> bands [-1, 1) and [1, 3]: two rings per strip, all realisable
    mesh = _tube((0.0, 0.5, 1.5, 2.0, 2.5, 3.0))
    aero = _make_simple_blade_aero(n_stations=2, hub_radius=3.0, span_length=2.0)
    projector = ForceProjector(mesh, aero, element_properties=PROPS)
    with caplog.at_level(logging.DEBUG, logger="aeroelast.solvers.bem.force_projection"):
        projector.project(_bem(aero))
    diag = projector.last_projection_diagnostics
    assert (diag.empty_strips, diag.distribute_fallbacks, diag.skipped_rings) == (0, 0, 0)
    assert not diag.any()
    assert _records(caplog) == []
    assert not [r for r in caplog.records if r.levelno >= logging.WARNING]


def test_a_projector_without_element_properties_counts_every_strip_and_warns_once(caplog):
    mesh = _tube((0.0, 0.5, 1.5, 2.0, 2.5, 3.0))
    aero = _make_simple_blade_aero(n_stations=2, hub_radius=3.0, span_length=2.0)
    projector = ForceProjector(mesh, aero)  # no property map: no ring is realisable
    with caplog.at_level(logging.WARNING, logger="aeroelast.solvers.bem.force_projection"):
        projector.project(_bem(aero))
    diag = projector.last_projection_diagnostics
    assert diag.distribute_fallbacks == 2
    assert diag.empty_strips == 0
    records = _records(caplog)
    assert len(records) == 1
    assert records[0].levelno == logging.WARNING
    assert "distribute_fallbacks=2" in records[0].getMessage()
    assert "empty_strips=0" in records[0].getMessage()


def test_the_counters_are_per_call_not_cumulative(caplog):
    mesh = _tube((0.0, 0.5, 1.5, 2.0, 2.5, 3.0))
    aero = _make_simple_blade_aero(n_stations=2, hub_radius=3.0, span_length=2.0)
    projector = ForceProjector(mesh, aero)
    projector.project(_bem(aero))
    projector.project(_bem(aero))
    assert projector.last_projection_diagnostics.distribute_fallbacks == 2


def test_an_empty_strip_is_counted_and_gets_no_force(caplog):
    # stations 0, 1.5, 3 -> bands [-.75,.75), [.75,2.25), [2.25,3.75]; no ring in the middle band
    mesh = _tube((0.0, 0.5, 2.5, 3.0))
    aero = _make_simple_blade_aero(n_stations=3, hub_radius=3.0, span_length=3.0)
    projector = ForceProjector(mesh, aero, element_properties=PROPS)
    assert [len(s.node_indices) for s in projector._strips][1] == 0
    with caplog.at_level(logging.WARNING, logger="aeroelast.solvers.bem.force_projection"):
        forces = projector.project(_bem(aero))
    diag = projector.last_projection_diagnostics
    assert diag.empty_strips == 1
    assert diag.distribute_fallbacks == 0
    records = _records(caplog)
    assert len(records) == 1 and "empty_strips=1" in records[0].getMessage()
    assert forces.shape == (len(mesh.nodes), 3)
    assert np.any(forces != 0.0)


def test_project_returns_the_same_forces_each_time_diagnostics_are_collected():
    mesh = _tube((0.0, 0.5, 1.5, 2.0, 2.5, 3.0))
    aero = _make_simple_blade_aero(n_stations=2, hub_radius=3.0, span_length=2.0)
    projector = ForceProjector(mesh, aero, element_properties=PROPS)
    first = projector.project(_bem(aero))
    second = projector.project(_bem(aero))
    np.testing.assert_array_equal(first, second)


# ---------------------------------------------------------------------------
# realise_section_load: backward compatible, optional collector
# ---------------------------------------------------------------------------


def _strip_and_sections():
    mesh = _tube((0.0, 0.5, 1.5, 2.0, 2.5, 3.0))
    aero = _make_simple_blade_aero(n_stations=2, hub_radius=3.0, span_length=2.0)
    projector = ForceProjector(mesh, aero, element_properties=PROPS)
    return projector, 0


LOAD_F = np.array([10.0, -40.0, 3.0])
LOAD_M = np.array([1.5, -0.5, 7.0])


def test_realise_section_load_forces_are_bit_identical_with_and_without_a_collector():
    from aeroelast.solvers.bem.force_projection import ProjectionDiagnostics  # noqa: PLC0415

    projector, k = _strip_and_sections()
    strip = projector._strips[k]
    groups = projector._strip_ring_groups[k]
    sections = projector._strip_wall_flow_sections[k]
    # every branch: wall flow, one unrealisable ring skipped, all-unrealisable fallback, no sections
    cases = [
        {"ring_groups": groups, "ring_sections": sections},
        {"ring_groups": groups, "ring_sections": [sections[0], None]},
        {"ring_groups": groups, "ring_sections": [None, None]},
        {"ring_groups": groups, "ring_sections": None},
        {},
    ]
    for kwargs in cases:
        plain = realise_section_load(strip, LOAD_F, LOAD_M, SPAN, **kwargs)
        collector = ProjectionDiagnostics()
        counted = realise_section_load(strip, LOAD_F, LOAD_M, SPAN, diagnostics=collector, **kwargs)
        np.testing.assert_array_equal(plain, counted)


def test_realise_section_load_counts_a_skipped_ring_without_a_fallback():
    from aeroelast.solvers.bem.force_projection import ProjectionDiagnostics  # noqa: PLC0415

    projector, k = _strip_and_sections()
    strip = projector._strips[k]
    groups = projector._strip_ring_groups[k]
    sections = projector._strip_wall_flow_sections[k]
    assert len(sections) == 2 and all(s is not None for s in sections)
    diag = ProjectionDiagnostics()
    realise_section_load(
        strip, LOAD_F, LOAD_M, SPAN, ring_groups=groups, ring_sections=[sections[0], None], diagnostics=diag
    )
    assert (diag.skipped_rings, diag.distribute_fallbacks, diag.empty_strips) == (1, 0, 0)


def test_realise_section_load_counts_each_fallback_branch():
    from aeroelast.solvers.bem.force_projection import ProjectionDiagnostics  # noqa: PLC0415

    projector, k = _strip_and_sections()
    strip = projector._strips[k]
    groups = projector._strip_ring_groups[k]
    sections = projector._strip_wall_flow_sections[k]

    # no realisable ring in the list
    diag = ProjectionDiagnostics()
    realise_section_load(strip, LOAD_F, LOAD_M, SPAN, ring_groups=groups, ring_sections=[None, None], diagnostics=diag)
    assert (diag.distribute_fallbacks, diag.skipped_rings) == (1, 0)

    # an empty section list
    diag = ProjectionDiagnostics()
    realise_section_load(strip, LOAD_F, LOAD_M, SPAN, ring_groups=groups, ring_sections=[], diagnostics=diag)
    assert diag.distribute_fallbacks == 1

    # no ring_sections and two rings in the band: the single-cell branch refuses it
    diag = ProjectionDiagnostics()
    realise_section_load(strip, LOAD_F, LOAD_M, SPAN, ring_groups=groups, ring_sections=None, diagnostics=diag)
    assert len(groups) == 2 and diag.distribute_fallbacks == 1

    # the realisable strip counts nothing
    diag = ProjectionDiagnostics()
    realise_section_load(strip, LOAD_F, LOAD_M, SPAN, ring_groups=groups, ring_sections=sections, diagnostics=diag)
    assert not diag.any()


def test_realise_section_load_without_a_collector_keeps_working():
    projector, k = _strip_and_sections()
    out = realise_section_load(projector._strips[k], LOAD_F, LOAD_M, SPAN)
    assert out.shape == (len(projector._strips[k].node_indices), 3)


# ---------------------------------------------------------------------------
# BEMFSIParticipant: the twist read
# ---------------------------------------------------------------------------


def _bare_participant():
    """A participant with the attributes ``_compute_deformed_geometry`` reads and nothing else.

    Strip 0 holds a 4-node square ring (a measurable rotation), strip 1 a 2-node "ring" (``None``
    rotation, keeps the reference twist), strip 2 no node at all.
    """
    ref_coords = np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, -1.0, 0.0],
            [1.0, 0.0, 1.0],
            [-1.0, 0.0, 1.0],
        ]
    )
    p = object.__new__(fp.BEMFSIParticipant)
    p._bem_cfg = {}
    p._span_dir = SPAN.copy()
    p._ref_coords = ref_coords
    p._strip_node_indices = [np.arange(0, 4), np.arange(4, 6), np.array([], dtype=int)]
    p._strip_ring_indices = [np.arange(0, 4), np.arange(4, 6), np.array([], dtype=int)]
    p._ref_r = np.array([0.0, 1.0, 2.0])
    p._ref_twist = np.array([0.10, 0.20, 0.30])
    p._twist_mesh_to_bem = -1.0
    p._strip_span = np.array([0.0, 1.0, np.nan])
    p._root_span = -1.0
    return p


def _rotation_about_span(coords, angle):
    x, y = coords[:, 0], coords[:, 1]
    return np.column_stack([-angle * y, angle * x, np.zeros(len(coords))])


def test_the_twist_read_counts_none_rings_and_empty_strips_and_warns_once(caplog):
    p = _bare_participant()
    theta = 1.0e-3
    u = _rotation_about_span(p._ref_coords, theta)
    with caplog.at_level(logging.WARNING, logger="aeroelast.solvers.bem.fsi_participant"):
        _, twist = p._compute_deformed_geometry(u)
    diag = p.last_twist_diagnostics
    assert (diag.twist_none, diag.empty_strips) == (1, 1)
    assert diag.any()
    records = [r for r in caplog.records if "BEM twist read diagnostics" in r.getMessage()]
    assert len(records) == 1
    assert "twist_none=1" in records[0].getMessage() and "empty_strips=1" in records[0].getMessage()
    # the values are unchanged: strip 0 measures theta, the others keep their reference twist
    assert twist[0] == pytest.approx(0.10 - theta, abs=1e-12)
    assert twist[1] == 0.20
    assert twist[2] == 0.30


def test_the_twist_read_is_silent_when_every_strip_has_a_ring(caplog):
    p = _bare_participant()
    p._strip_node_indices = p._strip_node_indices[:1]
    p._strip_ring_indices = p._strip_ring_indices[:1]
    p._ref_r, p._ref_twist, p._strip_span = p._ref_r[:1], p._ref_twist[:1], p._strip_span[:1]
    u = _rotation_about_span(p._ref_coords, 1.0e-3)
    with caplog.at_level(logging.DEBUG, logger="aeroelast.solvers.bem.fsi_participant"):
        p._compute_deformed_geometry(u)
    diag = p.last_twist_diagnostics
    assert (diag.twist_none, diag.empty_strips) == (0, 0)
    assert not [r for r in caplog.records if r.levelno >= logging.WARNING]


def test_the_twist_counters_do_not_change_the_twist_values():
    p = _bare_participant()
    u = _rotation_about_span(p._ref_coords, 2.0e-3)
    _, first = p._compute_deformed_geometry(u)
    _, second = p._compute_deformed_geometry(u)
    np.testing.assert_array_equal(first, second)


def test_an_unchanged_projection_condition_warns_once_then_logs_at_debug(caplog):
    """The strip structure is fixed at construction, so a nonzero count repeats every sub-iteration:
    one WARNING when it first appears, DEBUG while it is unchanged (L71)."""
    mesh = _tube((0.0, 0.5, 1.5, 2.0, 2.5, 3.0))
    aero = _make_simple_blade_aero(n_stations=2, hub_radius=3.0, span_length=2.0)
    projector = ForceProjector(mesh, aero)
    with caplog.at_level(logging.DEBUG, logger="aeroelast.solvers.bem.force_projection"):
        for _ in range(3):
            projector.project(_bem(aero))
    levels = [r.levelno for r in _records(caplog)]
    assert levels == [logging.WARNING, logging.DEBUG, logging.DEBUG]
    assert projector.last_projection_diagnostics.distribute_fallbacks == 2


def test_an_unchanged_twist_condition_warns_once_then_logs_at_debug(caplog):
    p = _bare_participant()
    u = _rotation_about_span(p._ref_coords, 1.0e-3)
    with caplog.at_level(logging.DEBUG, logger="aeroelast.solvers.bem.fsi_participant"):
        for _ in range(3):
            p._compute_deformed_geometry(u)
    levels = [r.levelno for r in caplog.records if "BEM twist read diagnostics" in r.getMessage()]
    assert levels == [logging.WARNING, logging.DEBUG, logging.DEBUG]


# ---------------------------------------------------------------------------
# S38 refined (L99, T59): every skipped ring is named, on the production coupling mesh
# ---------------------------------------------------------------------------

CONDITIONS = {
    "no_section",  # a ``None`` entry whose cause was not recorded (a hand-built section list)
    "no_closed_cell",  # ``ring_section`` raised: the ring's walls bound no closed cell on this mesh
    "sliver_cell",  # a cell of round-off area (``_cells_have_usable_area``)
    "projection_crossing",  # a closed ring whose drawing in the section plane crosses itself (S41, ``_drawing_has_crossing``)
    "no_element_properties",  # section built without the property map (uniform S = 1.0)
    "no_cells",  # the ring bounds no cell
    "nonpositive_wall_stiffness",  # a wall with S = G t <= 0
}


def test_a_skipped_ring_of_a_tube_is_named_with_strip_ring_z_and_condition(caplog):
    mesh = _tube((0.0, 0.5, 1.5, 2.0, 2.5, 3.0))
    aero = _make_simple_blade_aero(n_stations=2, hub_radius=3.0, span_length=2.0)
    projector = ForceProjector(mesh, aero, element_properties=PROPS)
    k = 1
    groups = projector._strip_ring_groups[k]
    assert len(groups) >= 2
    projector._strip_wall_flow_sections[k][1] = None  # one unrealisable ring in an otherwise usable strip
    strip = projector._strips[k]
    expected_z = float((strip.centroid + strip.offsets[groups[1]]).mean(axis=0) @ SPAN)
    with caplog.at_level(logging.WARNING, logger="aeroelast.solvers.bem.force_projection"):
        projector.project(_bem(aero))
    diag = projector.last_projection_diagnostics
    assert (diag.empty_strips, diag.distribute_fallbacks, diag.skipped_rings) == (0, 0, 1)
    assert len(diag.skipped_ring_details) == 1
    ring = diag.skipped_ring_details[0]
    assert ring.strip == k and ring.condition == "no_section"
    assert ring.z == pytest.approx(expected_z, abs=1e-12)
    message = _records(caplog)[0].getMessage()
    assert "skipped_rings=1 (rings" in message and f"strip {k} z={expected_z:.3f} no_section" in message


@pytest.fixture(scope="module")
def production_diagnostics():
    """The production Fluid participant with the generator's wall-flow property map (as ``l7a_run`` builds the
    wall-flow realisation): gmsh chord-scaled N20 AR 1 coupling mesh, 53 strips, one load evaluation."""
    import l7a_common as c

    cfg, cmesh, viz, ep = c.load_coupling()
    props = c.restrict_props(ep, cmesh)
    prod = c.make_participant(cfg, cmesh, viz, props)
    u = np.zeros((len(prod._ref_coords), 3))
    u[:, 0] = 1e-6
    records = []

    class _Capture(logging.Handler):
        def emit(self, record):
            records.append(record)

    logger = logging.getLogger("aeroelast.solvers.bem.force_projection")
    handler = _Capture(level=logging.DEBUG)
    logger.addHandler(handler)
    old = logger.level
    logger.setLevel(logging.DEBUG)
    try:
        prod._compute_forces(u)
    finally:
        logger.removeHandler(handler)
        logger.setLevel(old)
    return prod._projector, [r for r in records if MARKER in r.getMessage()]


def test_every_skipped_ring_of_the_production_coupling_mesh_is_named(production_diagnostics):
    projector, records = production_diagnostics
    diag = projector.last_projection_diagnostics
    n_strips = len(projector._strips)
    print(
        f"\n[production coupling mesh, {n_strips} strips] skipped_rings={diag.skipped_rings} "
        f"distribute_fallbacks={diag.distribute_fallbacks} empty_strips={diag.empty_strips}"
    )
    for ring in diag.skipped_ring_details:
        print(f"  strip {ring.strip:2d}  z = {ring.z:8.3f} m  {ring.condition}")
    assert len(diag.skipped_ring_details) == diag.skipped_rings
    keys = {(ring.strip, round(ring.z, 6)) for ring in diag.skipped_ring_details}
    assert len(keys) == diag.skipped_rings, "a ring is named twice"
    for ring in diag.skipped_ring_details:
        assert 0 <= ring.strip < n_strips
        strip = projector._strips[ring.strip]
        z = (strip.centroid + strip.offsets) @ projector._span_dir
        assert z.min() - 1e-9 <= ring.z <= z.max() + 1e-9, "ring z is outside its strip"
        assert ring.condition in CONDITIONS, ring.condition


def test_the_production_log_and_counter_say_rings_not_strips(production_diagnostics):
    projector, records = production_diagnostics
    diag = projector.last_projection_diagnostics
    assert records, "a nonzero counter must log"
    message = records[0].getMessage()
    n = diag.skipped_rings
    assert f"skipped_rings={n} (rings" in message
    assert f"skipped_rings={n} (of" not in message, "a ring count must not be read as a strip count"
    for ring in diag.skipped_ring_details:
        assert f"strip {ring.strip} z={ring.z:.3f} {ring.condition}" in message
