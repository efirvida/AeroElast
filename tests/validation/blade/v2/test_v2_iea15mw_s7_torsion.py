"""S-7 on the windIO v2 blade: shell global torsion vs the BeamDyn K[5,5] profile (group 34).

**Configuration, stated because rule 9 of AGENTS.md requires it** (``odd/tasks/l3-v2-closure.md`` S8-S9, Log L14):

* **Load**: a 1000 N.m Saint-Venant wall shear flow on the tip ring, about the **ring's own plane normal** oriented along
  the local span tangent -- the same construction and the same axis as the S-1 GJ extraction
  (``tools/run_s1_sectional.py:216-232``).  It used to be applied about the global z axis, which on a pre-bent blade is a
  *different load case* from S-1's, so S-7 and S-1 were not reading the same physics (L14).
* **Estimator**: ``section_contour.ring_section_rotation`` on the rings production reads -- one per BEM strip,
  ``tests.support.production_rings.production_stations`` (>= 3 nodes, so the partial gmsh fragments are never fitted) --
  weighted by **skin wall length with the web edges excluded** (``skin_wall_edges``), the blade guards' weighting: equal
  nodal weights step where the ring node count changes, and a skin+web fit steps where a web enters (AGENTS.md "section
  rotation (twist)").  The rotation is read **about each ring's local tangent** (the ring-centroid path), and the
  reference is the twist about that same axis, M int (n.t)/GJ dz, with n the tip-ring normal the torque acts about (n.t
  >= 0.995 on this blade; L42 of odd/tasks/l3-v2-closure.md).  It used to be a third estimator of its own -- 40 equal-z
  slices, equal weights over skin *and* web nodes, rotation about global z -- and then, for one revision, every physical
  ring including fragments, read about global z.
  This is a structural anchor; it deliberately does **not** touch ``BEMFSIParticipant._section_rotation``, whose equal
  nodal weights stay until L5 decides them (l3-closure S8, user L31).
* **Metric**: the mean ``theta_shell / theta_beam`` over **0.2-0.85 of the tip z**, the same band as S-1, taken from the
  mesh's own z range.  The old band (0.3-0.9 of a hard-coded 117.0 m) reached into the region outboard of eta 0.85 where
  the FE static-torsion GJ is 7-9 pp softer than an independent thin-wall Bredt evaluation (L6), i.e. it mixed the model
  difference it wants to report with an extraction artefact.  The old band is printed for continuity, never asserted.
* **Reference**: the BeamDyn deck of the official IEA 15 MW reference turbine (v1.1),
  ``IEA-15-240-RWT_BeamDyn_blade.dat``, K[5,5] per station, integrated as ``theta(z) = M * int dz / GJ``
  (``beam_twist_profile_deg``).
* **Tolerance**: ``_RATIO_TOL = 0.05``, the L3 ceiling. Never widened to make a run pass (AGENTS.md physics discipline 2).

The stored row for this group carries pre-repair text (0.909073 "on the OML skin", "+-30 %", "force couples"); it is
re-derived from a real run by T17 of the closure, never hand-edited.
"""

from __future__ import annotations

import sys

import numpy as np
import pytest

pytest.importorskip("petsc4py", reason="PETSc not available")

from tests.support.assertions import assert_relative_error  # noqa: E402
from tests.support.paths import REPO_ROOT  # noqa: E402
from tests.support.v2_blade import build_v2_blade, mesh_identity  # noqa: E402

sys.path.insert(0, str(REPO_ROOT / "tools"))

from run_s7_torsion import beam_twist_profile_deg  # noqa: E402

MOMENT_NM = 1000.0
ELEMENT_SIZE = 0.25
#: L3 ceiling: band [0.95, 1.05] around exact agreement.
_RATIO_TOL = 0.05
SKIN_REFERENCE = "mid"
#: asserted band, in fractions of the tip z; identical to S-1's mid-span band (S9).
_BAND = (0.2, 0.85)
#: the pre-repair band, printed for continuity only.
_BAND_LEGACY = (0.3, 0.9)
#: the tip-ring normal of the last solve, so the reference projects the torque on the same axis the load used
_LAST_NORMAL: dict = {}


def _tip_ring_normal(coords: np.ndarray, ring: np.ndarray, span_hint: np.ndarray) -> np.ndarray:
    """The ring's own plane normal (smallest singular direction), oriented along ``span_hint`` -- as S-1 does."""
    ring_xyz = coords[ring]
    normal = np.linalg.svd(ring_xyz - ring_xyz.mean(axis=0))[2][-1]
    return -normal if float(normal @ span_hint) < 0.0 else normal


def run_torsion_case_v2(mesh, properties, torque: float) -> np.ndarray:
    """Clamped-root linear static solve under a pure tip torque about the tip ring's own normal (S9).

    The tip ring is the ``TipNodes`` set: the v2 tip section is not planar in z (its nodes spread over ~1 cm because of
    pre-bend, sweep and the mid-surface inset), so a ``z >= z.max() - eps`` mask would select a single node.
    """
    from aeroelast.core.bc import DirichletCondition, NodalLoad
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.bem.force_projection import section_torque_wall_forces
    from aeroelast.solvers.elasticity.static_linear import StaticLinearSolver

    cfg = {
        "solver": {},
        "elements": {
            "element_family": ElementFamily.SHELL,
            "span_direction": (0.0, 0.0, 1.0),
            "properties": properties,
        },
    }
    solver = StaticLinearSolver(mesh, cfg)
    dpn = solver.domain.dofs_per_node
    idx_of = mesh.node_id_to_index
    root_ids = sorted(mesh.get_node_set("RootNodes").nodes.keys())
    root_dofs = sorted(idx_of[nid] * dpn + d for nid in root_ids for d in range(dpn))
    solver.add_dirichlet_conditions([DirichletCondition(root_dofs, 0.0)])

    coords = np.asarray(mesh.coords_array, float)
    tip = np.asarray(
        sorted(idx_of[nid] for nid in mesh.get_node_set("TipNodes").nodes), dtype=np.intp
    )
    root = np.asarray(sorted(idx_of[nid] for nid in mesh.get_node_set("RootNodes").nodes), dtype=np.intp)
    # local span tangent at the tip, to orient the ring normal outboard (S-1 uses the station tangent)
    span_hint = coords[tip].mean(axis=0) - coords[root].mean(axis=0)
    normal = _tip_ring_normal(coords, tip, span_hint)
    _LAST_NORMAL["n"] = normal
    tip_nodes, f_tip = section_torque_wall_forces(
        mesh, tip, normal, properties, torque, coords=coords
    )
    m_delivered = np.cross(coords[tip_nodes] - coords[tip_nodes].mean(axis=0), f_tip).sum(axis=0)
    print(
        f"S-7 v2 load: ring normal {np.round(normal, 6).tolist()} (global z would be [0,0,1]); "
        f"delivered moment about the normal {float(m_delivered @ normal):.3f} N.m of {torque:.0f} requested, "
        f"|M| {float(np.linalg.norm(m_delivered)):.3f}",
        flush=True,
    )
    dofs, vals = [], []
    for t, f in zip(tip_nodes, f_tip, strict=True):
        for d in range(3):
            dofs.append(int(t) * dpn + d)
            vals.append(float(f[d]))
    solver.add_nodal_loads([NodalLoad(dofs, vals)])
    return solver.solve()


def ring_twists_deg(mesh, u: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(ring z, rotation about the ring's local tangent [deg], tangent)`` on the sections production reads (S9).

    Rings: ``tests.support.production_rings.production_stations`` -- the ring every BEM strip reads
    (``BEMFSIParticipant._find_strip_rings``), at least 3 nodes, so the partial gmsh fragments (1-25 nodes at z 19.3 and
    27.4-27.8 m) that are not sections never enter (L42).  Weights: skin wall length with the web edges excluded
    (``skin_wall_edges``), the blade guards' weighting.  Axis: the local tangent of the ring-centroid path, so the reading
    is the twist about the beam axis the reference integrates; a ring whose weighted nodes cannot define a section gives
    NaN, and NaN rings are counted and reported, never filled.
    """
    from aeroelast.solvers.bem.section_contour import ring_section_rotation, ring_tributary_lengths

    from tests.support.production_rings import production_stations, skin_wall_edges

    coords = np.asarray(mesh.coords_array, float)
    disp = np.asarray(u, float).reshape(coords.shape[0], -1)[:, :3]
    stations, rings = production_stations(mesh)
    zs = np.array(sorted(stations))
    ring_list = [np.asarray(rings[s]) for s in sorted(stations)]
    cen = np.array([coords[r].mean(axis=0) for r in ring_list])
    tang = np.gradient(cen, axis=0)
    tang /= np.linalg.norm(tang, axis=1, keepdims=True)
    edges = skin_wall_edges(mesh)
    thetas = []
    for ring, t_k in zip(ring_list, tang, strict=True):
        w = ring_tributary_lengths(ring, edges, coords)
        theta = ring_section_rotation(coords[ring], disp[ring], t_k, weights=w)
        thetas.append(np.nan if theta is None else np.rad2deg(theta))
    return zs, np.asarray(thetas, float), tang


def beam_twist_about_tangent_deg(zs: np.ndarray, tang: np.ndarray, normal: np.ndarray) -> np.ndarray:
    """BeamDyn twist about the local beam tangent under the tip torque about ``normal``: M int (n.t)/GJ dz (L42).

    The torque component about the local axis is M (n.t); the rest bends the blade and does not twist it.  On this blade
    n.t >= 0.992, so the correction is below 0.8 %, but it is the same quantity the shell reading measures.  The twist
    rate integrates over arc length, ds = dz / t_z (< 0.4 % here).  The production root ring sits slightly below z = 0
    (mid-surface inset) at some N, inboard of the first BeamDyn station; the clamped root has zero beam twist there, so
    the query is clamped at z = 0 (L19, L46: without it N15 and N30 raise IndexError).
    """
    base = beam_twist_profile_deg(MOMENT_NM, np.maximum(zs, 0.0))
    proj = (tang @ np.asarray(normal, float)) / tang[:, 2]
    inc = np.diff(np.concatenate([[0.0], base]))
    w = np.concatenate([[proj[0]], 0.5 * (proj[1:] + proj[:-1])])
    return np.cumsum(inc * w)


def _band_ratio(zs: np.ndarray, theta_s: np.ndarray, theta_beam: np.ndarray, band) -> tuple[float, int, int]:
    """``(mean shell/beam ratio, rings used, NaN rings in the band)`` over ``band`` (fractions of the tip z)."""
    lo, hi = band
    z_tip = float(zs.max())
    in_band = (zs >= lo * z_tip) & (zs <= hi * z_tip)
    ok = in_band & np.isfinite(theta_s) & (np.abs(theta_beam) > 0.0)
    return float(np.mean(theta_s[ok] / theta_beam[ok])), int(ok.sum()), int((in_band & ~np.isfinite(theta_s)).sum())


@pytest.mark.slow
def test_v2_s7_global_torsion_ratio_within_band():
    mesh, properties = build_v2_blade(ELEMENT_SIZE, skin_reference=SKIN_REFERENCE)
    print(mesh_identity(mesh), flush=True)  # S8: a number that cannot be traced to a mesh is not evidence
    u = run_torsion_case_v2(mesh, properties, MOMENT_NM)
    u_arr = np.asarray(u, dtype=np.float64)

    zs, theta_s, tang = ring_twists_deg(mesh, u_arr)
    theta_beam = beam_twist_about_tangent_deg(zs, tang, _LAST_NORMAL["n"])
    ratio_mean, n_band, nan_band = _band_ratio(zs, theta_s, theta_beam, _BAND)
    ratio_legacy, n_legacy, _ = _band_ratio(zs, theta_s, theta_beam, _BAND_LEGACY)

    print(
        f"S-7 v2 torsion ratio (production strip rings, skin wall-length weights, rotation about the local tangent, "
        f"tip torque about the ring normal, reference M int (n.t)/GJ): {ratio_mean:.6f} over {_BAND[0]:.2f}-"
        f"{_BAND[1]:.2f} z_tip ({n_band} rings, {nan_band} NaN rings in the band, bound {_RATIO_TOL:.2%}); legacy band "
        f"{_BAND_LEGACY[0]:.2f}-{_BAND_LEGACY[1]:.2f}: {ratio_legacy:.6f} ({n_legacy} rings, printed only); "
        f"rings {len(zs)}, NaN rings {int(np.isnan(theta_s).sum())}, min n.t {float(np.min(tang @ _LAST_NORMAL['n'])):.5f}",
        flush=True,
    )

    assert_relative_error(
        ratio_mean,
        1.0,
        tol=_RATIO_TOL,
        kind="code",
        reference_name=(
            "BeamDyn blade deck of the official IEA 15 MW reference turbine "
            "(IEA-15-240-RWT_BeamDyn_blade.dat, K[5,5] per station), integrated "
            "as a Timoshenko torsion beam"
        ),
        what=(
            f"shell/beam twist ratio over the {_BAND[0]:.2f}-{_BAND[1]:.2f} z_tip band, production rings with skin "
            "wall-length weights, tip torque about the ring normal (windIO v2 mesh)"
        ),
    )
