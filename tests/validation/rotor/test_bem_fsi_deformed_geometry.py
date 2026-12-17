"""Production guards for the BEM-FSI participant's deformed-geometry feedback.

Two confirmed defects in ``src/aeroelast/solvers/bem/fsi_participant.py``
(``BEMFSIParticipant``) live on the one-way de-loading path, which nothing in the suite
exercised through the production class:

**P6 - mixed datums.** ``_ref_r`` is hub-referenced (3.97 .. 120.97 m) while the deformed
radii were averaged from the mesh's span coordinate, blade-root-referenced (0 .. 117 m)
for a single-blade mesh; the comparison was minus the hub radius and the radii handed to
CCBlade started at ~0, so the deformed BEM ran on a corrupted annulus.

**P7 - the twist came from a node cloud that is not one section.** A strip spans
``dr ~ 2.39 m`` against ~0.63 m mesh stations at element_size 1.0 (the tip strip holds ~16-35 rings of the 0.25 m mesh), so a strip contains several rings; on a blade
bent 16 m the PCA chord direction of the whole cloud follows the deformed arc.

A third defect on the same path is the *projection* geometry (issue #19): the participant
rebuilt the ``ForceProjector`` on the deformed mesh every implicit sub-iteration, so the
node-to-strip grid, the aerodynamic-centre arm and the pitching-moment axis moved with the
deformation while the loads did.  That deformation-dependent gain takes the partitioned
coupling above its contraction threshold; the projection now stays on the reference mesh
while the BEM loads still follow the deformation.

The tests drive the production class on the real IEA-15MW blade mesh, the real AeroDyn
``BladeAero`` and the rated point (V = 10.59 m/s, 7.56 rpm, pitch 0), with the structural
response solved by the repo's own shell under the participant's own projected loads.
Reported, never asserted: the magnitude against Zhou et al. 2025 Table 6, and the shell's
nodal drilling rotation (measured, it is not the section rotation on this shell).
"""

from __future__ import annotations


import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

from _aeroelast import PyMeshAssembler  # noqa: E402
from scipy.sparse import coo_matrix  # noqa: E402
from scipy.sparse.linalg import spsolve  # noqa: E402

from aeroelast.core.mesh.entities import ElementType, MeshElement, Node  # noqa: E402
from aeroelast.models.blade.model import Blade  # noqa: E402
from aeroelast.solvers.bem.engine import BEMSolver  # noqa: E402
from aeroelast.solvers.bem.fsi_participant import BEMFSIParticipant  # noqa: E402

import tests.validation.blade.test_blade_iea15mw_validation as blade_validation  # noqa: E402
from tests.support.openfast_bem import build_blade_aero_from_aerodyn  # noqa: E402
from tests.support.production_rings import strip_station_rings  # noqa: E402

from tests.support.paths import DATA_DIR, V2_BLADE_YAML  # noqa: E402

YAML = V2_BLADE_YAML  # windIO 2.x official file (gmsh-official-mesher T14)
AD_PRIMARY = DATA_DIR / "reference" / "iea15mw_openfast" / "case" / "IEA-15-240-RWT_AeroDyn15.dat"

#: Rated point.  ``bem_config["omega"]`` is rad/s and ``_compute_forces`` converts back to
#: RPM, so the exact conversion is used: the rounded 0.79168 rad/s is 7.5599871 rpm
#: (-1.7e-6 relative), which is not invariance-scale.
V_RATED = 10.59
RPM_RATED = 7.56
OMEGA_RATED_RADS = RPM_RATED * 2.0 * np.pi / 60.0
PITCH_RATED = 0.0
BEM_CONFIG = {
    "wind_speed": V_RATED,
    "omega": OMEGA_RATED_RADS,
    "pitch": PITCH_RATED,
    "azimuth": 0.0,
    "air_density": 1.225,
    "dynamic_viscosity": 1.81206e-5,
    "hub_height": 150.0,
    "shear_exp": 0.0,
}

#: Zhou et al. 2025, *Energy* 336:138488, Table 6, flexible vs rigid.  Reported only.
ZHOU_FLEX_THRUST_DELTA = -0.1304
ZHOU_FLEX_POWER_DELTA = -0.0838

#: Physical order-of-magnitude bounds, justified in the test docstrings.
DATUM_SHIFT_MAX_M = 2.0
HUB_PROTECTION_FRACTION = 0.5
TWIST_AGREEMENT_DEG = 1e-6
OUTER_SPAN_FRACTION = 0.75

#: The frame the production case YAMLs used to carry as ``bem.tangential_direction =
#: [-1, 0, 0]``.  That sense is reversed (``Tp`` must point toward the leading edge at
#: ``+x``) and the projector now refuses it, so the production frame is the explicit
#: leading-edge side.  It must still not decide the twist sense.
PRODUCTION_FRAME = {"tangential_direction": [1.0, 0.0, 0.0]}

#: Magnitude of a rigid nose-down section rotation (negative about +span on this frame),
#: applied to the section as a whole.
RIGID_ROTATION_DEG = 2.0


@pytest.fixture(scope="module")
def fsi():
    """Mesh + participant + one shell solve under the participant's projected loads.

    Built as the blade tests build it: ``Blade(..., element_size=0.25)``,
    ``PyMeshAssembler.from_model`` over ``_to_rust_mesh``, the root ring clamped in all
    6 DOF, and one ``spsolve``.
    """
    if not AD_PRIMARY.exists():
        pytest.skip(f"AeroDyn reference not present: {AD_PRIMARY}")

    Node._id_counter = 0
    MeshElement._id_counter = 0
    model = Blade(str(YAML), element_size=0.25)
    model.generate_mesh()
    mesh = model.mesh
    assert mesh is not None, "the blade mesh failed to generate"
    props = model.get_element_properties()

    assembler = PyMeshAssembler.from_model(
        blade_validation._to_rust_mesh(mesh, props),
        props,
        list(blade_validation.SPAN_DIRECTION),
        None,
    )
    n = assembler.dofs_count
    rows, cols, vals = assembler.assemble_k()
    K = coo_matrix((np.asarray(vals), (np.asarray(rows), np.asarray(cols))), shape=(n, n)).tocsr()
    root = {mesh.node_id_to_index[nid] for nid in mesh.get_node_set("RootNodes").node_ids}
    free = np.array(
        [i for i in range(n) if i not in {6 * r + d for r in root for d in range(6)}],
        dtype=np.int64,
    )
    coords = np.array([[nd.x, nd.y, nd.z] for nd in mesh.nodes], dtype=float)

    blade_aero = build_blade_aero_from_aerodyn(AD_PRIMARY)
    participant = BEMFSIParticipant(mesh, blade_aero, BEM_CONFIG)
    participant_prod = BEMFSIParticipant(mesh, blade_aero, {**BEM_CONFIG, **PRODUCTION_FRAME})
    forces_rigid, bem_rigid = participant._compute_forces(np.zeros((len(coords), 3)))

    load = np.zeros(n)
    for dof in range(3):
        load[dof::6] = forces_rigid[:, dof]
    u = np.zeros(n)
    u[free] = np.asarray(spsolve(K[np.ix_(free, free)], load[free]))

    # gmsh-official-mesher T14: the ring a strip's twist is measured on is the production physical ring at the strip centre
    # (ForceProjector._strip_ring_groups, as BEMFSIParticipant._find_strip_rings picks it), not a z-bucket merge: a gmsh mesh has
    # no constant-z rings, so a z strip is a different node set than the one production fits.  Built here from its own projector.
    strip_rings = strip_station_rings(mesh, blade_aero)
    return {
        "participant": participant,
        "participant_prod": participant_prod,
        "blade_aero": blade_aero,
        "coords": coords,
        "u": u,
        "displacements": np.column_stack([u[0::6], u[1::6], u[2::6]]),
        "bem_rigid": bem_rigid,
        "strip_rings": strip_rings,
        "mesh": mesh,
    }


def _nearest_station(stations: list[float], target: float) -> float:
    """The merged physical station closest to ``target`` (both on the mesh datum)."""
    arr = np.asarray(stations, dtype=float)
    return float(arr[int(np.argmin(np.abs(arr - target)))])


def _rigid_section_rotation(coords: np.ndarray, span: np.ndarray, angle_rad: float) -> np.ndarray:
    """Displacement field of a rigid rotation of the whole blade about ``+span``.

    The span axis is invariant under the rotation and every ring's in-plane field is
    exactly a section rotation, so ``_section_rotation`` must return ``+angle_rad`` and
    the deformed radii must be unchanged.  Applying it by hand is what makes the twist
    sense an *input* to the test instead of an output of the solve.
    """
    axis = np.asarray(span, dtype=float)
    axis = axis / np.linalg.norm(axis)
    return angle_rad * np.cross(np.broadcast_to(axis, coords.shape), coords)


def _plain_fit_rotation(pts: np.ndarray, disp: np.ndarray, weights: np.ndarray | None = None) -> float:
    """Affine fit ``u = A (x, y) + t`` of an in-plane field on global ``x, y``; returns ``0.5 (a21 - a12)`` [rad].

    ``weights=None`` is the plain (pre-S42, equal nodal weights) definition; with ``weights`` it is the weighted least
    squares over the nodes of positive weight (rows scaled by ``sqrt(w)``, the others dropped), the building block of the
    S42/S46 reference below.  The span is ``+z`` on this mesh (``blade_validation.SPAN_DIRECTION``), so the section frame is
    ``(ex, ey)``.
    """
    w = np.ones(len(pts)) if weights is None else np.asarray(weights, dtype=float)
    keep = w > 0.0
    root = np.sqrt(w[keep])[:, None]
    design = np.column_stack([pts[keep, 0], pts[keep, 1], np.ones(int(keep.sum()))]) * root
    a12 = np.linalg.lstsq(design, disp[keep, 0] * root[:, 0], rcond=None)[0][1]
    a21 = np.linalg.lstsq(design, disp[keep, 1] * root[:, 0], rcond=None)[0][0]
    return float(0.5 * (a21 - a12))


def _skin_arc_weights(mesh, coords: np.ndarray, rings: list[np.ndarray]) -> list[np.ndarray]:
    """Tributary skin wall length [m] of every node of every ring, restated here from the mesh topology (S46).

    The criterion, written from its definition and not through ``fsi_participant.skin_wall_edges`` /
    ``section_contour.ring_tributary_lengths``: the walls are the corner edges of the shell elements (the corner cycle of
    triangle / quad families only, each undirected edge once) **except** the edges of the web elements (the sets
    ``allWebEls`` and ``*_SW``); a wall with both end nodes in the same strip ring puts half its straight length on each end
    node, so the weights of a ring sum to its skin wall length and do not follow the node density.
    """
    index = mesh.node_id_to_index

    def corner_edges(elements) -> set[tuple[int, int]]:
        edges: set[tuple[int, int]] = set()
        for element in elements:
            if element.element_type in (ElementType.triangle, ElementType.triangle6):
                count = 3
            elif element.element_type in (ElementType.quad, ElementType.quad8, ElementType.quad9):
                count = 4
            else:
                continue
            corners = [index[node_id] for node_id in element.node_ids[:count]]
            for a, b in zip(corners, corners[1:] + corners[:1], strict=True):
                if a != b:
                    edges.add((min(a, b), max(a, b)))
        return edges

    web_elements = [
        e for name, members in mesh.element_sets.items() if name == "allWebEls" or name.endswith("_SW") for e in members.elements
    ]
    skin = corner_edges(mesh.elements) - corner_edges(web_elements)
    ring_of: dict[int, tuple[int, int]] = {}
    for k, ring in enumerate(rings):
        for position, node in enumerate(ring):
            assert int(node) not in ring_of, f"node {node} belongs to two strip rings"
            ring_of[int(node)] = (k, position)
    weights = [np.zeros(len(ring)) for ring in rings]
    for a, b in skin:
        ka, kb = ring_of.get(a), ring_of.get(b)
        if ka is None or kb is None or ka[0] != kb[0]:
            continue
        half = 0.5 * float(np.linalg.norm(coords[a] - coords[b]))
        weights[ka[0]][ka[1]] += half
        weights[kb[0]][kb[1]] += half
    return weights


def _ring_section_rotation(coords: np.ndarray, disp: np.ndarray, ring: np.ndarray) -> float:
    """Independent plain affine fit of one ring's in-plane field (the pre-S42 definition); returns its rotation [rad]."""
    return _plain_fit_rotation(coords[ring], disp[ring])


def _ls_slope(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Slope of the least-squares line of each column of ``y`` against ``x`` (closed form, no ``polyfit``)."""
    xc = x - x.mean()
    return xc @ (y - y.mean(axis=0)) / (xc @ xc)


def _s42_reference_rotations(
    coords: np.ndarray,
    disp: np.ndarray,
    rings: list[np.ndarray],
    span: np.ndarray,
    window: int = 5,
    weights: list[np.ndarray] | None = None,
) -> list[float | None]:
    r"""S42 section rotation of every strip's ring [rad, mesh sense about ``+span``], built here and nowhere else (S44, S46).

    The definition, restated from the physics and not imported: a rigid section moves as ``u = t + theta x (X - Xc)``.
    With ``t_vec = dXc/ds`` the tangent of the ring-centroid line per unit span coordinate ``s = X . span`` (``t = t_vec /
    |t_vec|``), the centroid displacement has ``du/ds = theta x t_vec``, so the part of ``theta`` perpendicular to the
    local tangent is ``theta_perp = (t x du/ds) / |t_vec|``.  Both slopes are least-squares lines through the ``window``
    nearest rings (ordered by centroid span, clipped at the ends).  Only rings of at least three nodes take part and the
    others read ``None`` (production keeps their reference twist).  The ring's rotation about the span is then the affine
    fit of ``u - (theta_perp + tau t)_xy x (X - Xc)`` by weighted least squares with the per-ring ``weights`` (the skin
    tributary lengths, S46; ``None`` = equal nodal weights; a ring with fewer than three positively weighted nodes reads
    ``None``, as in production) and ``Xc`` the weighted centroid of the ring; the unobserved ``tau`` (the part of ``theta`` along the
    tangent) is fixed by requiring that fit to equal ``theta . span = theta_perp . span + tau t . span``.  The fit is affine in
    ``tau``, so two evaluations solve it exactly.
    """
    s = np.asarray(span, dtype=float)
    s = s / np.linalg.norm(s)
    read = [k for k, ring in enumerate(rings) if len(ring) >= 3]
    cen = np.array([coords[rings[k]].mean(axis=0) for k in read])
    dis = np.array([disp[rings[k]].mean(axis=0) for k in read])
    pos = cen @ s
    order = np.argsort(pos, kind="stable")
    half = window // 2
    out: list[float | None] = [None] * len(rings)
    for rank, i in enumerate(order):
        sel = order[max(0, rank - half) : rank + half + 1]
        t_vec = _ls_slope(pos[sel], cen[sel])
        du_ds = _ls_slope(pos[sel], dis[sel])
        norm = float(np.linalg.norm(t_vec))
        t = t_vec / norm
        b = np.cross(t, du_ds) / norm

        pts = coords[rings[read[i]]]
        d = disp[rings[read[i]]]
        w = None if weights is None else np.asarray(weights[read[i]], dtype=float)
        if w is not None and int((w > 0.0).sum()) < 3:
            continue  # out[read[i]] stays None
        centroid = pts.mean(axis=0) if w is None else (w @ pts) / w.sum()
        rel = pts - centroid

        def xy(v: np.ndarray) -> np.ndarray:
            return v - (v @ s) * s

        t0 = _plain_fit_rotation(pts, d - np.cross(xy(b), rel), w)
        t1 = _plain_fit_rotation(pts, d - np.cross(xy(b + t), rel), w)
        b_span, t_span = float(b @ s), float(t @ s)
        denom = t_span - (t1 - t0)
        tau = (t0 - b_span) / denom
        out[read[i]] = b_span + tau * t_span
    return out


def test_rigid_path_matches_the_standalone_bem(fsi):
    """Zero displacement must reproduce the standalone BEM exactly.

    The short-circuit is an invariance of the code path, not a model, so the 1e-9
    relative bound is float64 accumulation across two CCBlade evaluations of the same
    rotor - not a fitted tolerance.
    """
    participant = fsi["participant"]
    _, bem = participant._compute_forces(np.zeros_like(fsi["displacements"]))
    reference = BEMSolver(
        fsi["blade_aero"], rho=1.225, mu=1.81206e-5, hub_height=150.0, shear_exp=0.0
    ).compute(V_RATED, RPM_RATED, PITCH_RATED)

    thrust_rel = abs(bem.thrust - reference.thrust) / abs(reference.thrust)
    power_rel = abs(bem.power - reference.power) / abs(reference.power)
    print(
        f"\nrigid participant vs standalone BEM: thrust {bem.thrust / 1e6:.6f} MN "
        f"(rel {thrust_rel:.3e}), power {bem.power / 1e6:.6f} MW (rel {power_rel:.3e})"
    )
    assert thrust_rel < 1e-9
    assert power_rel < 1e-9


def test_deformed_radii_stay_on_the_reference_datum(fsi):
    """The deformed radii must be an *elastic* change of the reference radii (P6).

    Both bounds are order-of-magnitude statements about a 117 m blade whose measured
    axial (span projection) change is +1.06 m at the tip and whose geometric shortening
    from a 16.4 m flapwise deflection is ``delta^2 / (2 r) ~ 1.1 m``; 2 m of elastic span
    change is already generous.  No hub-anchored station may end up inside
    ``0.5 * Rhub``.  A datum mismatch of minus the hub radius (-3.0 .. -4.2 m measured
    before the fix) is a rigid offset, not an elastic change, and fails both bounds.
    """
    participant = fsi["participant"]
    blade_aero = fsi["blade_aero"]
    r_def, _ = participant._compute_deformed_geometry(fsi["displacements"])
    shift = r_def - participant._ref_r

    print(
        f"\nP6 datum: r_ref {participant._ref_r.min():.4f} .. {participant._ref_r.max():.4f} m"
        f" | r_def {r_def.min():.4f} .. {r_def.max():.4f} m"
        f" | r_def - r_ref {shift.min():+.4f} .. {shift.max():+.4f} m"
        f" | max|shift| {np.max(np.abs(shift)):.4f} m (bound {DATUM_SHIFT_MAX_M})"
    )
    assert float(np.max(np.abs(shift))) < DATUM_SHIFT_MAX_M, (
        f"the deformed radii are a rigid {shift.mean():+.4f} m off the reference datum "
        f"(max |r_def - r_ref| = {np.max(np.abs(shift)):.4f} m, bound {DATUM_SHIFT_MAX_M} m)"
    )
    assert float(r_def.min()) > HUB_PROTECTION_FRACTION * blade_aero.hub_radius, (
        f"the innermost deformed station is at {r_def.min():.4f} m, inside "
        f"{HUB_PROTECTION_FRACTION} * Rhub = "
        f"{HUB_PROTECTION_FRACTION * blade_aero.hub_radius:.4f} m"
    )


def test_elastic_twist_matches_the_nodal_section_rotation(fsi):
    """The elastic twist must be the section's rotation, not the strip cloud's (P7).

    The production twist is compared against an independent computation of the same
    physical quantity: the S42 section rotation of the strip's own centre ring, weighted by its tributary skin wall length
    (S46, ``_s42_reference_rotations`` with ``_skin_arc_weights``: the weighted in-plane affine fit with the rigid bending
    ``theta_perp x (X - Xc)`` removed, ``theta_perp`` perpendicular to the local tangent of the
    ring-centroid line, the along-tangent part closed exactly), written in this file from the
    definition and not through ``span_section_kinematics``, ``skin_wall_edges``, ``ring_tributary_lengths`` or any other
    production helper.  The
    1e-6 deg bound is kept because the reference restates production's definition exactly (same
    rings, the same 5-ring least-squares window of the centroid line ordered by span and clipped at
    the ends, same tangent, the same exact along-tangent closure, the same skin wall-length weights: the
    corner edges of the shell elements minus the web elements, half of each in-ring wall on each end node): the two
    differ only by float64 rounding, so it is an exact invariance of the estimator, not a physical
    tolerance, and it fails the moment the twist is taken from another node cloud, another window
    or another slope definition (measured before P7 was fixed: +2.3764 deg at the tip against the
    plain ring fit's -1.5112).  Until T65 the reference was that plain fit, the pre-S42
    definition; S42 deliberately moves it (rated field 0.03-0.12 deg, L109), so that comparison
    is reported in the table, not asserted.

    Also asserted from physics: the outer-span section rotation is nose-down.  Nose-down is a
    **negative** rotation about +span on this frame, fixed by the deck's own geometry - the
    leading edge sits at +x, the load frame puts downwind (thrust) at +y, so a +z rotation
    carries the leading edge downwind, toward stall, and RAISES the angle of attack (the same
    statement ``tests/validation/blade/test_blade_deloading_vs_reference.py`` declares;
    OpenFAST v5 AeroDyn+BeamDyn twists the rated tip 3.40 deg toward feather).  This
    assertion read ``> 0`` from commit 1146265 until L3 T5, which had inverted the
    convention together with the pitching-moment axis and ``_twist_mesh_to_bem``.

    **Reported, not asserted:** the shell's mean nodal drilling rotation ``theta_z`` -
    measured, it is not the section rotation here (the tip ring reaches -3.8558 deg while
    its in-plane section rotation is -1.5112 deg, the same 2.34 deg gap sections 20 and
    22.4 record).  No translation-only estimator reaches -3.86 deg (rigid-rotation fit
    +0.325, chord-line rotation +0.381, Kabsch fit +0.451), so a bound between the two
    quantities would be fitted to that gap.
    """
    participant = fsi["participant"]
    blade_aero = fsi["blade_aero"]
    u = fsi["u"]
    _, twist_def = participant._compute_deformed_geometry(fsi["displacements"])
    # Back into the mesh's rotation sense about +span: the BEM twist angle and the mesh
    # rotation are opposite-sensed on this frame (participant._twist_mesh_to_bem = -1).
    section = participant._twist_mesh_to_bem * (twist_def - participant._ref_twist)

    # The BEM stations are hub-referenced; the mesh's blade-root datum starts at 0.  This
    # only localises the ring - it is not the P6 guard.
    mesh_station = participant._ref_r - blade_aero.hub_radius
    outer = np.where(mesh_station >= OUTER_SPAN_FRACTION * blade_aero.blade_length)[0]

    arc = _skin_arc_weights(fsi["mesh"], fsi["coords"], fsi["strip_rings"])
    s42 = _s42_reference_rotations(
        fsi["coords"], fsi["displacements"], fsi["strip_rings"], participant._span_dir, weights=arc
    )
    # reported only: the same S42 estimator with equal nodal weights (the pre-S46 production definition)
    s42_equal = _s42_reference_rotations(
        fsi["coords"], fsi["displacements"], fsi["strip_rings"], participant._span_dir
    )
    rows = []
    for k in outer:
        ring = fsi["strip_rings"][k]
        assert s42[k] is not None, f"strip {k}: the centre ring has fewer than 3 nodes"
        rows.append(
            (
                k,
                participant._ref_r[k],
                len(ring),
                float(np.rad2deg(section[k])),
                float(np.rad2deg(s42[k])),
                float(
                    np.rad2deg(_ring_section_rotation(fsi["coords"], fsi["displacements"], ring))
                ),
                float(np.rad2deg(s42_equal[k])),
                float(np.rad2deg(np.mean(u[6 * ring + 5]))),
            )
        )

    print("\nP7 twist, outer quarter of the span (degrees about +span):")
    print(
        f"  {'strip':>5} {'r_ref[m]':>9} {'nodes':>6} {'production':>11} "
        f"{'S42 skin':>10} {'plain ring':>11} {'S42 equal':>10} {'nodal theta_z':>14}"
    )
    for k, r_ref, count, prod, reference, plain, equal, nodal in rows:
        print(
            f"  {k:>5} {r_ref:>9.2f} {count:>6} {prod:>11.4f} {reference:>10.4f} "
            f"{plain:>11.4f} {equal:>10.4f} {nodal:>14.4f}"
        )
    gap = np.array([abs(row[3] - row[4]) for row in rows])
    plain_gap = np.array([abs(row[3] - row[5]) for row in rows])
    equal_gap = np.array([abs(row[3] - row[6]) for row in rows])
    nodal_gap = np.array([abs(row[3] - row[7]) for row in rows])
    print(
        f"  production vs the S42 skin-weighted reference: max {gap.max():.3e} deg; vs the plain ring fit "
        f"(pre-S42, reported): max {plain_gap.max():.4f} deg; vs S42 with equal weights (pre-S46, reported): "
        f"max {equal_gap.max():.4f} deg; vs the nodal drilling rotation: max {nodal_gap.max():.4f} deg (reported)"
    )
    assert participant.section_weights_mode == "skin_arc", "the guard must read production in its skin-arc mode, not the fallback"

    assert float(gap.max()) < TWIST_AGREEMENT_DEG, (
        f"the production elastic twist misses the centre ring's own S42 section rotation by "
        f"{gap.max():.3e} deg: it is not the section's rotation"
    )
    assert all(row[3] < 0.0 for row in rows), (
        "an outer-span section rotates nose-up (+z) under the rated nose-down section torque"
    )


def test_a_rigid_bending_field_reads_zero_twist_where_the_plain_fit_leaks(fsi):
    """A rigid bending rotation of the whole blade (``theta_z = 0``) must read no twist: production 0, plain fit = the leak (S44).

    On a ring that is not planar-normal to the span, ``z`` is correlated with ``x, y``: regressing ``z`` on ``(x, y, 1)``
    over the ring gives ``z ~ a x + b y + c``, and the rigid field ``u = theta x X`` (``u_x = theta_y z - ...``,
    ``u_y = -theta_x z + ...``) puts ``a12 = theta_y b`` and ``a21 = -theta_x a`` into the plain affine fit, a spurious twist
    ``leak = -(theta_x a + theta_y b) / 2`` that is exact for any ring because the fit is linear in the data.  ``leak`` is
    computed here from the ring's own geometry, not from any estimator.  Production removes the section's rigid bending,
    so ``production - plain = -leak`` and production reads 0 (float64 rounding only: 1e-9 rad).  The test is not vacuous: the
    largest leak on the outer span is required to exceed the bound by an order of magnitude.
    """
    participant = fsi["participant"]
    blade_aero = fsi["blade_aero"]
    coords = fsi["coords"]
    theta = np.array([0.02, -0.01, 0.0])  # rad about x and y; no rotation about the span
    rigid = np.cross(theta, coords)
    _, twist = participant._compute_deformed_geometry(rigid)
    production = participant._twist_mesh_to_bem * (twist - participant._ref_twist)

    mesh_station = participant._ref_r - blade_aero.hub_radius
    outer = np.where(mesh_station >= OUTER_SPAN_FRACTION * blade_aero.blade_length)[0]
    bound = 1e-9
    leaks, plains = [], []
    for k in outer:
        ring = fsi["strip_rings"][k]
        pts = coords[ring]
        design = np.column_stack([pts[:, 0], pts[:, 1], np.ones(len(ring))])
        a, b, _ = np.linalg.lstsq(design, pts[:, 2], rcond=None)[0]
        leak = -0.5 * (theta[0] * a + theta[1] * b)
        plain = _ring_section_rotation(coords, rigid, ring)
        leaks.append(leak)
        plains.append(plain)
        assert plain == pytest.approx(leak, abs=bound), f"strip {k}: the plain fit is not the predicted leak"
        assert abs(production[k]) < bound, f"strip {k}: production reads {production[k]:.3e} rad on a rigid bending field"
        assert production[k] - plain == pytest.approx(-leak, abs=bound), f"strip {k}: production - plain != -leak"
    leaks = np.array(leaks)
    print(
        f"\nrigid bending (theta = {theta.tolist()} rad), outer span: plain-fit leak max {np.rad2deg(np.abs(leaks).max()):.4f} deg, "
        f"production max {np.rad2deg(np.abs(production[outer]).max()):.2e} deg"
    )
    assert float(np.abs(leaks).max()) > 10.0 * bound, "the rings carry no tilt: the test proves nothing"


def test_twist_sense_does_not_follow_the_tangential_force_reference(fsi):
    """The twist sense must come from the leading edge, not from ``Tp``'s sense (P8).

    ``tangential_direction`` configures which way the tangential **force** ``Tp`` points;
    the participant also used it to decide which way a section rotation reaches CCBlade's
    ``theta``, and the production YAMLs used to set it to ``-x``, so ``span x tangential = -normal``
    and the derived factor flipped.  The static fixtures never pass the key, which is what
    kept the two frames apart: group 27's table (twist-only -26.01% thrust) is measured in
    the default frame, while every coupled run maps Solid->Fluid through the production one.

    Arbitrated by the deck, not by preference: the leading edge sits at ``+x`` and the load
    frame puts downwind at ``+y``, so a **positive** rotation about ``+span`` moves the
    leading edge downwind - nose-UP, toward stall - and ``alpha = phi - theta`` requires
    ``theta`` to FALL.  The factor is therefore ``-1`` in both frames, and a rigid
    nose-down rotation (negative about ``+span``) must de-load in both.  The
    frame-independence was measured in the 2026-10-07 fix, where one frame derived the
    opposite factor and re-loaded the rotor at ``+10.63%`` against ``-13.05%``.

    This is the coupling-side face of the defect that diverged the coupled rotor at
    ``t ~ 1.9 s`` (``odd/tasks/coupled-divergence.md``).
    """
    span = fsi["participant"]._span_dir
    coords = fsi["coords"]
    rigid = _rigid_section_rotation(coords, span, -np.deg2rad(RIGID_ROTATION_DEG))

    print(f"\nP8 twist sense, a rigid {RIGID_ROTATION_DEG} deg nose-down section rotation:")
    print(f"  {'frame':>10} {'factor':>7} {'dtwist [deg]':>13} {'d thrust':>10}")
    deltas = []
    for label, participant in (
        ("default", fsi["participant"]),
        ("production", fsi["participant_prod"]),
    ):
        r_def, twist_def = participant._compute_deformed_geometry(rigid)
        base, _ = participant._rebuild_bem_solver(participant._ref_r, participant._ref_twist)
        deformed, _ = participant._rebuild_bem_solver(r_def, twist_def)
        bem_base = base.compute(V_RATED, RPM_RATED, PITCH_RATED)
        bem_deformed = deformed.compute(V_RATED, RPM_RATED, PITCH_RATED)
        d_thrust = bem_deformed.thrust / bem_base.thrust - 1.0
        deltas.append(d_thrust)
        print(
            f"  {label:>10} {participant._twist_mesh_to_bem:>+7.0f} "
            f"{np.rad2deg(twist_def.max() - participant._ref_twist.max()):>13.4f} "
            f"{d_thrust:>+9.2%}"
        )
        assert participant._twist_mesh_to_bem == pytest.approx(-1.0), (
            f"the {label} frame derives twist_mesh_to_bem = "
            f"{participant._twist_mesh_to_bem:+.0f}: a positive rotation about +span is "
            f"nose-up on this mesh (leading edge at +x, downwind at +y) and CCBlade's "
            f"theta must FALL"
        )
        assert d_thrust < 0.0, (
            f"the {label} frame does not de-load a rigid nose-down rotation "
            f"({d_thrust:+.2%}): the twist feedback is inverted"
        )

    assert deltas[0] == pytest.approx(deltas[1], rel=1e-12), (
        "the twist sense depends on tangential_direction, which configures the "
        "tangential force and not the section frame"
    )


def test_one_way_de_loading_reduces_thrust_and_power(fsi):
    """The elastic twist must de-load the rotor (sign invariance).

    Asserted: with the elastic twist as the *only* feedback (reference station radii, same
    solver construction) both thrust and power fall - before the fix the inverted twist
    sense turned that into a re-loading.  On the full production path, thrust falls.

    **Reported, never asserted:** the magnitudes against Zhou et al. 2025 Table 6
    (-13.04% / -8.38%), and the production net **power**, which rises: the deformed radii
    grow by up to +0.93 m of span projection, adding +0.85% of power against the twist's
    -0.81%.  A one-way application of rigid-blade loads against a coupled solution has no
    defensible bound.
    """
    participant = fsi["participant"]
    _, bem_rigid = participant._compute_forces(np.zeros_like(fsi["displacements"]))
    _, bem_def = participant._compute_forces(fsi["displacements"])
    _, twist_def = participant._compute_deformed_geometry(fsi["displacements"])

    base_solver, _ = participant._rebuild_bem_solver(participant._ref_r, participant._ref_twist)
    twist_solver, _ = participant._rebuild_bem_solver(participant._ref_r, twist_def)
    bem_base = base_solver.compute(V_RATED, RPM_RATED, PITCH_RATED)
    bem_twist = twist_solver.compute(V_RATED, RPM_RATED, PITCH_RATED)

    net_thrust = bem_def.thrust / bem_rigid.thrust - 1.0
    net_power = bem_def.power / bem_rigid.power - 1.0
    twist_thrust = bem_twist.thrust / bem_base.thrust - 1.0
    twist_power = bem_twist.power / bem_base.power - 1.0
    print(
        f"\none-way de-loading (Zhou et al. Table 6 flexible vs rigid: "
        f"{ZHOU_FLEX_THRUST_DELTA:+.2%} thrust, {ZHOU_FLEX_POWER_DELTA:+.2%} power)"
    )
    print(
        f"  elastic twist alone (reference radii): thrust {twist_thrust:+.2%}, "
        f"power {twist_power:+.2%}"
    )
    print(
        f"  full production path (deformed radii): thrust {net_thrust:+.2%}, "
        f"power {net_power:+.2%} (reported)"
    )

    assert twist_thrust < 0.0, "the elastic twist must reduce thrust"
    assert twist_power < 0.0, "the elastic twist must reduce power"
    assert net_thrust < 0.0, (
        f"the deformed blade does not de-load in thrust on the production path ({net_thrust:+.2%})"
    )


def test_force_projection_geometry_stays_on_the_reference(fsi):
    """The applied distribution must not follow the deformation (issue #19).

    The participant rebuilds the *BEM* on the deformed annulus and twist, so the loads do
    follow the deformation; the surface they are laid out on must not.  Rebuilding the
    ``ForceProjector`` on the deformed mesh every implicit sub-iteration re-derives the
    strip grid, the aerodynamic-centre arm and the pitching-moment axis from the current
    displacement, which adds a deformation-dependent gain to the coupled interface: on the
    campaign's own case at ``max-time 5.0`` HEAD converged 39 of 500 windows with that
    rebuild and 500 of 500 without it (``odd/tasks/coupled-divergence.md``).  No single
    re-derived output is the lever on its own - pinning the moment-axis sign, the AC arm,
    the strip grid or the ring sections one at a time leaves the contraction broken - so
    the guard is on the whole distribution: for the *same* BEM result, the nodal forces
    must be the reference projector's.
    """
    participant = fsi["participant"]
    displacements = fsi["displacements"]
    assert float(np.max(np.linalg.norm(displacements, axis=1))) > 1e-2, (
        "this guard needs a real deformation to mean anything"
    )

    forces, bem = participant._compute_forces(displacements)

    # The loads do follow the deformation: the deformed BEM is not the rigid one.
    assert not np.allclose(bem.Np, fsi["bem_rigid"].Np, rtol=1e-6), (
        "the deformed BEM returned the rigid loads, so the feedback this guard "
        "complements is not running"
    )
    # ... but the distribution is the reference projector's, for those loads.  L5 T64: the loads are integrated over the path length of the deformed BEM
    # the participant hands the projector (``strip_lengths``: CCBlade's own trapezoid weights on the deformed arrays, the tip node moving with the tip
    # station); this expectation used to call ``project(bem)`` and get the radial widths of ``bem.r``, which is the rule T64 replaced.  The lengths are
    # rebuilt here from the deformed BEM's own rotor, not read back from the participant's forces.
    _solver, aero = _rebuild_deformed(participant, displacements)
    expected = participant._projector.project(bem, strip_lengths=_ccblade_weights(_solver.rotor))
    np.testing.assert_allclose(forces, expected, rtol=1e-12, atol=1e-9)


def _rebuild_deformed(participant, displacements):
    """The deformed BEM solver and ``BladeAero`` the participant builds for ``displacements`` (its own geometry methods, as ``_compute_forces``)."""
    r_def, twist_def = participant._compute_deformed_geometry(displacements)
    kw = {}
    prebend = participant._compute_deformed_prebend(displacements)
    presweep = participant._compute_deformed_presweep(displacements)
    if prebend is not None:
        kw["prebend"] = prebend
    if presweep is not None:
        kw["presweep"] = presweep
    return participant._rebuild_bem_solver(r_def, twist_def, **kw)


def _ccblade_weights(rotor) -> np.ndarray:
    """The weight CCBlade's own trapezoid gives each station (``bem.f90::thrustTorque``): ``(s_{k+1} - s_{k-1}) / 2`` of ``definecurvature`` on the arrays ``rotor`` holds."""
    from ccblade import _bem

    zeros = np.zeros(len(rotor.r))
    curve = zeros if rotor.precurve is None else np.asarray(rotor.precurve, dtype=float)
    sweep = zeros if rotor.presweep is None else np.asarray(rotor.presweep, dtype=float)
    r = np.concatenate(([rotor.Rhub], rotor.r, [rotor.Rtip]))
    s = np.asarray(_bem.definecurvature(r, np.concatenate(([0.0], curve, [rotor.precurveTip])), np.concatenate(([0.0], sweep, [rotor.presweepTip])), rotor.precone)[4])
    return 0.5 * (s[2:] - s[:-2])


def _strip_rule_widths(r: np.ndarray) -> np.ndarray:
    """Strip widths on stations ``r``: midpoint edges plus mirrored end half-cells.

    Written out here, independently of the projector, so the expectation is not the
    code under test.  The widths do not depend on the span datum of ``r``.
    """
    r = np.asarray(r, dtype=float)
    r_mid = 0.5 * (r[:-1] + r[1:])
    edges = np.concatenate([[2.0 * r[0] - r_mid[0]], r_mid, [2.0 * r[-1] - r_mid[-1]]])
    return np.diff(edges)


def test_frozen_projection_conserves_the_deformed_strip_load(fsi):
    """The frozen projector must integrate the deformed BEM over the deformed widths.

    Metric: the summed rotor-normal nodal force ``sum_i F_i . n_rotor`` of the
    participant's projected forces on the deformed fixture.  Reference: the strip-rule
    integral on the stations the deformed BEM ran on, ``sum_k Np_k * dr_rule(bem.r)_k``
    - exactly what a projector rebuilt on ``r_def`` delivers (its widths equal the rule
    on ``r_def`` to 7e-15 m).  Tolerance: rel 1e-9, the distribution itself conserves
    the strip force to 1e-10 N, and ``Tp`` has no rotor-normal component.

    Measured before the fix: 624.3 kN against 617.7 kN (+1.077 %), because ``Np`` on
    the shortened deformed span was integrated over the *reference* strip widths.  The
    projector stays frozen on the reference (grid, AC arm, moment axis - see
    ``test_force_projection_geometry_stays_on_the_reference``); only the width follows
    the BEM stations.  The end half-cell bias of the strip rule itself (bias E, +0.15 %
    deformed / +0.47 % rigid) is deliberately not covered here: the reference uses the
    same rule.

    S40 (L102 D1, AeroDyn/CCBlade convention): ``Np`` rides the normal to the local undeformed
    tangent (cone + prebend), so its rotor-normal share is ``Np_k cos(a_k)`` with
    ``a_k = projector._strip_prebend_cone``; before S40 the reference was ``sum Np_k dr_k``
    (applied 759151.42 N vs 760459.85 N, -0.172 %, after the frame change).
    """
    participant = fsi["participant"]
    forces, bem = participant._compute_forces(fsi["displacements"])

    # L5 T64: the reference is CCBlade's own trapezoid weight of each station on the deformed rotor (the rotor the BEM result came from), not the
    # radial strip rule ``_strip_rule_widths`` (midpoint edges, mirrored end half cells), which is what the projector integrated over until T64
    # and what this test encoded as its expectation (applied 763.4254 kN against 769.0003 kN of that rule = -0.725 % on the new projector).
    solver, _aero = _rebuild_deformed(participant, fsi["displacements"])
    lengths = _ccblade_weights(solver.rotor)
    widths = _strip_rule_widths(bem.r)
    ref_lengths = _ccblade_weights(participant._bem_solver.rotor)
    assert not np.allclose(lengths, ref_lengths, rtol=1e-6), (
        "the deformed stations carry the reference lengths, so this guard measures nothing"
    )

    n_rotor = participant._projector._rotor_normal_dir
    applied = float((forces @ n_rotor).sum())
    cone = np.asarray(participant._projector._strip_prebend_cone, dtype=float)
    np_ = np.asarray(bem.Np, dtype=float)
    expected = float(np.sum(np_ * lengths * np.cos(cone)))
    # where the old -0.725 % comes from (printed): the same Np, cos(cone) with (A) CCBlade's path weights, (B) the trapezoid over the radii of the same
    # path (no ds / dr factor), (C) the old radial strip widths: pure length = 1 - B / A, end rule = C / B - 1, net = C / A - 1
    radial = _ccblade_weights(type("R", (), {"r": solver.rotor.r, "precurve": None, "presweep": None, "Rhub": solver.rotor.Rhub, "Rtip": solver.rotor.Rtip,
                                              "precurveTip": 0.0, "presweepTip": 0.0, "precone": 0.0})())
    a, b, c = (float(np.sum(np_ * w * np.cos(cone))) for w in (lengths, radial, widths))
    print(f"\n[T64 attribution of the old strip-rule expectation] pure length (ds vs dr) {1.0 - b / a:+.4%}, end rule (mirrored half cells vs the trapezoid to the unloaded hub / tip nodes) {c / b - 1.0:+.4%}, net {c / a - 1.0:+.4%}")
    assert applied == pytest.approx(expected, rel=1e-9), (
        f"applied normal force {applied / 1e3:.4f} kN vs the CCBlade-weight integral on the "
        f"deformed stations {expected / 1e3:.4f} kN ({100.0 * (applied / expected - 1.0):+.3f} %)"
    )


def test_reversed_tangential_direction_is_refused(fsi):
    """The retired production sense ``-x`` contradicts the measured leading edge (T7c)."""
    with pytest.raises(ValueError, match="tangential_direction"):
        BEMFSIParticipant(
            fsi["participant"]._mesh,
            fsi["participant"]._blade_aero,
            {**BEM_CONFIG, "tangential_direction": [-1.0, 0.0, 0.0]},
        )


# --- one-way toggles (L5 T6): `deformed_twist` / `deformed_radius`, default True --------------------------------------------

def _geometry_with(participant, monkeypatch, displacements, **toggles):
    base = getattr(participant, "_test_base_cfg", None)
    if base is None:  # the module-scoped participant keeps its original config across tests
        base = participant._test_base_cfg = dict(participant._bem_cfg)
    cfg = {**base, **toggles}
    monkeypatch.setattr(participant, "_bem_cfg", cfg)
    return participant._compute_deformed_geometry(displacements)


def test_toggles_false_return_the_reference_radius_and_twist(fsi, monkeypatch):
    p = fsi["participant"]
    r_def, twist_def = _geometry_with(p, monkeypatch, fsi["displacements"], deformed_twist=False, deformed_radius=False)
    np.testing.assert_array_equal(r_def, p._ref_r)
    np.testing.assert_array_equal(twist_def, p._ref_twist)


def test_each_toggle_switches_only_its_own_feedback(fsi, monkeypatch):
    p = fsi["participant"]
    u = fsi["displacements"]
    r_full, t_full = p._compute_deformed_geometry(u)
    assert not np.array_equal(r_full, p._ref_r) and not np.array_equal(t_full, p._ref_twist)  # the loaded blade moves both
    r_a, t_a = _geometry_with(p, monkeypatch, u, deformed_twist=False)
    np.testing.assert_array_equal(r_a, r_full)
    np.testing.assert_array_equal(t_a, p._ref_twist)
    r_b, t_b = _geometry_with(p, monkeypatch, u, deformed_radius=False)
    np.testing.assert_array_equal(r_b, p._ref_r)
    np.testing.assert_array_equal(t_b, t_full)


def test_toggles_default_true_leave_the_deformed_geometry_unchanged(fsi, monkeypatch):
    p = fsi["participant"]
    u = fsi["displacements"]
    assert "deformed_twist" not in p._bem_cfg and "deformed_radius" not in p._bem_cfg  # absent = default
    r0, t0 = p._compute_deformed_geometry(u)
    r1, t1 = _geometry_with(p, monkeypatch, u, deformed_twist=True, deformed_radius=True)
    np.testing.assert_array_equal(r1, r0)
    np.testing.assert_array_equal(t1, t0)
