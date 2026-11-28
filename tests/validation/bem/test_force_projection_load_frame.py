"""Guard: the BEM loads must ride the **rotor plane**, not the section (issue #26).

``Np``/``Tp`` come from ``ccblade.rotor.distributedAeroLoads``, which decomposes
the section force in the rotor plane::

    cn = cl * cos(phi) + cd * sin(phi)
    ct = cl * sin(phi) - cd * cos(phi)

with ``phi`` the inflow angle measured **from the rotor plane**.  So ``Np`` rides
the rotor-axis normal and ``Tp`` the in-plane tangential, one frame for the whole
blade - *not* the local section's axes.  Measured on this tree's own
``BEMSolver`` output the rotor-plane identity holds to ``max |residual| =
1.4e-14 deg`` over the 50 stations, while the section reading is off by the local
twist, up to ``15.6 deg`` at the root
(``tools/diagnose_zhou_tp_frame.py``).

Before the fix ``ForceProjector`` mounted the pair on each strip's **own**
section axes (``_strip_normal_dirs``/``_strip_chord_dirs``, the principal
in-plane axis of the station ring, made continuous spanwise).  That is the rotor
frame **rotated by the local twist**, so every applied blade load was the
physical vector rotated by ``theta`` - the defect this module pins.  On this
mesh the ring's chord runs along ``x`` (the tip ring's x extent is 0.500 m =
the tip chord, its y extent 0.080 m = the airfoil thickness) and ``y`` is the
out-of-plane/flapwise axis (the tip ring's mean ``y`` ~ -4 m is the documented
prebend ``BlCrvAC``); the rotor normal is ``+y``.

The section frame is still re-derived here from the ring outline only
(principal in-plane axes of the merged ring, oriented leading-to-trailing with
the blunt-end rule) and never from the projector's ``normal_dir`` /
``tangential_dir``, but now it is used the other way around: it is the witness
that the **applied** direction does *not* follow it.  The projector's own
section frames remain the datum for the aerodynamic centre and the
pitching-moment axis, which are genuine section quantities.

The absolute *end* identity (which chordwise end is the leading edge, and
therefore which way around ``c_hat``/``f_hat`` point) is deliberately **not**
asserted by the axis invariants: no source in this tree (papers, ``docs/``, the
deck headers) fixes it, so they use ``|dot|`` and only test the axis.  The
blade-wide *load* sense - which of the two opposite rotor-plane directions
``Np`` / ``Tp`` push along - is a separate question and **is** pinned, on the
same real mesh and AeroDyn ``BladeAero``, by
``test_load_sense_is_downwind_and_driving``: with the production defaults the
summed rated load must point downwind (``F.y > 0``), match the per-blade BEM
thrust, and deliver positive mechanical power for the declared rotation sense
``Omega = +omega * y``.

The 1 % rotor-axis bound, the 10 deg outline-angle bound and the 5 % chord-extent
bound are the task's bounds; they are not fitted to the measurement.
"""

from __future__ import annotations


import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

from aeroelast.core.mesh.entities import MeshElement, Node  # noqa: E402
from aeroelast.models.blade.model import Blade  # noqa: E402
from aeroelast.solvers.bem.engine import BEMResult, BEMSolver  # noqa: E402
from aeroelast.solvers.bem.force_projection import ForceProjector  # noqa: E402

from tests.support.openfast_bem import build_blade_aero_from_aerodyn  # noqa: E402

from tests.support.paths import DATA_DIR, V2_BLADE_YAML  # noqa: E402

YAML = V2_BLADE_YAML  # windIO 2.x official file (gmsh-official-mesher T14)
AD_PRIMARY = DATA_DIR / "reference" / "iea15mw_openfast" / "case" / "IEA-15-240-RWT_AeroDyn15.dat"

#: Production defaults of the standalone / FSI projectors, after the P5
#: sense fix.  They are *sense references* for the per-strip axes, not the
#: axes themselves: the section/flapwise normal sense reference is ``+Y``
#: (the fluid/downwind direction) and the chordwise/tangential sense
#: reference is ``+X``.  Each reference must stay (nearly) parallel to the
#: axis whose sense it decides, otherwise ``dot(axis, reference)`` is ~0 and
#: the sign becomes a round-off decision (the defect this module pins).
SPAN_DIR = np.array([0.0, 0.0, 1.0])
NORMAL_DIR = np.array([0.0, 1.0, 0.0])
TANGENTIAL_DIR = np.array([1.0, 0.0, 0.0])

#: Span fractions, root-to-tip, covering the twisted airfoil region and the tip.
STATION_FRACTIONS = (0.03, 0.15, 0.25, 0.50, 0.75, 0.90, 1.00)

AXIS_TOL = 0.05  # 5 % of |F| on any one axis
MAJOR_AXIS_ANGLE_DEG = 10.0  # c_hat vs the ring's max-extent direction
CHORD_EXTENT_TOL = 0.05  # extent along c_hat vs the local aerodynamic chord
MIN_TWIST_DEG = 5.0  # the chosen stations must have a measurable twist
TWIST_ANGLE_TOL = 10.0  # |angle(F, station f_hat)| for a per-section load

Z_MERGE_TOL = 0.02  # merge a prebent ring's z spread (see test_blade_rated_twist)
END_SLAB = 0.25  # outer quarter of the chord, per end
THICKNESS_TIE_REL = 0.10  # <=10 % thickness difference is a tie
#: Domain of the circular n-gon error model in the axis-resolution check (min/max
#: extent).  Not a tolerance: on both measured trees (T34) every value in
#: (0.51, 0.96) gives the same verdicts on the seven stations (the frac 0.03 root
#: ring, 0.967, is in; the frac 0.15 airfoil, 0.507, and everything outboard are
#: out).
NEAR_ROUND_ASPECT = 0.90
Np_TEST = 1000.0  # N/m, uniform per-station magnitude
Tp_TEST = 1000.0  # N/m

#: The rotor-plane frame the BEM pair is defined in, taken from the configured
#: pair (the projector builds it with ``_load_frame``): ``Np`` rides ``+y`` and
#: ``Tp`` ``+x`` on this deck.
ROTOR_NORMAL = NORMAL_DIR
ROTOR_TANGENTIAL = TANGENTIAL_DIR

#: Applied direction must ride the rotor frame: after the fix the share on the
#: rotor axes is exact, so 1 % is loose and still catches the section frame
#: (whose transverse share is ``sin(twist)``, ~26 % at the root).
ROTOR_AXIS_TOL = 0.01

#: Rated operating point (matches the P5 measurement and the campaign runs).
RATED_V = 10.59  # m/s
RATED_OMEGA_RPM = 7.56  # rpm
N_BLADES = 3
SENSE_THRUST_TOL = 0.02  # |F| vs bem.thrust / n_blades
SENSE_CHORD_SHARE_MAX = 0.20  # chordwise share |F.x|/|F| (dominance guard)
SENSE_SPAN_SHARE_MAX = 0.05  # spanwise share |F.z|/|F|
SENSE_DOT_MIN = 0.90  # configured reference vs the axis whose sense it decides


def _physical_stations(coords, gap_tolerance=Z_MERGE_TOL):
    """Merge the raw unique-z buckets into physical spanwise stations.

    The blade is prebent, so a physical ring's nodes span ~1e-3 m in z and the
    raw ``unique(z)`` set splits each ring into near-duplicate buckets; values
    closer than ``gap_tolerance`` are one station (mirrors
    ``tests/test_blade_rated_twist.py::_physical_stations``).
    """
    raw = np.unique(np.round(coords[:, 2], 9))
    groups: list[list[float]] = []
    for value in raw:
        if groups and value - groups[-1][-1] <= gap_tolerance:
            groups[-1].append(float(value))
        else:
            groups.append([float(value)])
    return [float(np.mean(group)) for group in groups]


def _plane_basis(span_dir):
    """An orthonormal basis ``(e1, e2)`` of the plane normal to ``span_dir``."""
    span = span_dir / np.linalg.norm(span_dir)
    helper = np.array([1.0, 0.0, 0.0])
    if abs(float(helper @ span)) > 0.9:
        helper = np.array([0.0, 1.0, 0.0])
    e1 = np.cross(span, helper)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(span, e1)
    return e1, e2


def _max_extent_direction(pts, n_scan=1800):
    """The in-plane direction along which the ring outline is longest.

    A brute-force angular scan of the point set only - it never touches the
    projector's reference axes - so it is an independent witness of the ring's
    major axis.
    """
    e1, e2 = _plane_basis(SPAN_DIR)
    a = pts @ e1
    b = pts @ e2
    best_extent = -np.inf
    best_theta = 0.0
    for theta in np.linspace(0.0, np.pi, n_scan, endpoint=False):
        extent = float(np.ptp(np.cos(theta) * a + np.sin(theta) * b))
        if extent > best_extent:
            best_extent = extent
            best_theta = float(theta)
    d = np.cos(best_theta) * e1 + np.sin(best_theta) * e2
    return d / np.linalg.norm(d), best_extent


def _orient_leading_to_trailing(pts, chord_dir, span_dir):
    """Point ``chord_dir`` from the leading to the trailing edge.

    The blunt end (the larger in-plane spread inside the outer quarter of the
    chord) is the leading edge; a tie falls back to the ``+chord_dir`` end.
    Only the *orientation* is decided here - the assertions below use the axis,
    so a wrong tie-break cannot make the guard pass or fail spuriously.
    """
    p = pts @ chord_dir
    lo, hi = float(p.min()), float(p.max())
    chord = hi - lo
    w = np.cross(span_dir, chord_dir)
    w_norm = float(np.linalg.norm(w))
    if chord <= 1e-12 or w_norm <= 1e-12:
        return chord_dir
    w = w / w_norm
    slab = END_SLAB * chord
    q_lo = pts[p <= lo + slab] @ w
    q_hi = pts[p >= hi - slab] @ w
    t_lo = float(np.ptp(q_lo)) if q_lo.size else 0.0
    t_hi = float(np.ptp(q_hi)) if q_hi.size else 0.0
    # Blunt at +chord_dir, or an (effectively) symmetric section: keep +chord_dir.
    le_at_hi = not (t_lo > t_hi and (t_lo - t_hi) > THICKNESS_TIE_REL * max(t_lo, t_hi))
    return chord_dir if le_at_hi else -chord_dir


def _angle_deg(a, b):
    """Unsigned angle between two axes (sign is deliberately ignored)."""
    cos = abs(float(a @ b)) / (float(np.linalg.norm(a)) * float(np.linalg.norm(b)))
    return float(np.rad2deg(np.arccos(np.clip(cos, 0.0, 1.0))))


def _section_frame(pts, z, aero, s_span):
    """Section frame and geometry numbers derived from the ring outline alone."""
    off = pts - pts.mean(axis=0)
    off_plane = off - np.outer(off @ SPAN_DIR, SPAN_DIR)
    _, _, vt = np.linalg.svd(off_plane, full_matrices=False)
    c_dir = vt[0] / np.linalg.norm(vt[0])
    c_hat = _orient_leading_to_trailing(pts, c_dir, SPAN_DIR)
    f_hat = np.cross(SPAN_DIR, c_hat)
    f_hat /= np.linalg.norm(f_hat)

    p = pts @ c_hat
    extent_c = float(np.ptp(p))
    d_max, extent_max = _max_extent_direction(pts)
    chord_local = float(np.interp(z, s_span, aero.chord))
    # Does a near-round outline resolve its major axis at the guard's own bound?
    # Turning MAJOR_AXIS_ANGLE_DEG off d_max must shorten the extent by more than
    # a circular n-gon's extent error 1 - cos(pi / n); on the near-round root ring
    # it does not, and both c_hat and d_max then follow node placement, not the
    # section.  The circle error model only holds for a near-round ring: on an
    # airfoil the extent ends are the LE/TE keypoint nodes and it overstates the
    # error by orders of magnitude (tip ring, 16 nodes: 1.9e-2 vs a 0.2 deg angle).
    e1, e2 = _plane_basis(SPAN_DIR)
    scan = np.linspace(0.0, np.pi, 1800, endpoint=False)
    extents = np.ptp(np.outer(np.cos(scan), pts @ e1) + np.outer(np.sin(scan), pts @ e2), axis=1)
    aspect = float(extents.min() / extents.max())
    turn = np.deg2rad(MAJOR_AXIS_ANGLE_DEG)
    d_perp = np.cross(SPAN_DIR, d_max)
    extent_turned = max(
        float(np.ptp(pts @ (np.cos(turn) * d_max + s * np.sin(turn) * d_perp))) for s in (-1.0, 1.0)
    )
    axis_drop = 1.0 - extent_turned / extent_max
    axis_resolution = 1.0 - float(np.cos(np.pi / pts.shape[0]))
    return {
        "z": float(z),
        "n": int(pts.shape[0]),
        "c_hat": c_hat,
        "f_hat": f_hat,
        "max_extent_dir": d_max,
        "extent_c": extent_c,
        "extent_max": extent_max,
        "chord_local": chord_local,
        "x_extent": float(np.ptp(pts[:, 0])),
        "y_extent": float(np.ptp(pts[:, 1])),
        "y_mean": float(pts[:, 1].mean()),
        "axis_drop": axis_drop,
        "axis_resolution": axis_resolution,
        "aspect": aspect,
        "axis_resolved": aspect < NEAR_ROUND_ASPECT or axis_drop > axis_resolution,
    }


def _assert_chord_runs_along_major_axis(frame):
    """The aerodynamic chord must be the ring's principal in-plane axis.

    The extent check holds on every ring.  The angle check only where the
    outline resolves a major axis (``axis_resolved``): on the near-round root
    ring (T34, z 3.58 m, min/max extent 0.967) the measured angle moved
    6.9 -> 19.9 deg between two meshes of the same outline, i.e. it measured
    node placement.
    """
    angle = _angle_deg(frame["c_hat"], frame["max_extent_dir"])
    rel = frame["extent_c"] / frame["chord_local"] - 1.0
    assert abs(rel) <= CHORD_EXTENT_TOL, (
        f"z={frame['z']:.3f} m: extent along c_hat is {frame['extent_c']:.4f} m "
        f"but the local chord is {frame['chord_local']:.4f} m ({rel:+.4%})"
    )
    if not frame["axis_resolved"]:
        print(
            f"    z={frame['z']:.3f} m: major axis not resolved (extent drop at "
            f"{MAJOR_AXIS_ANGLE_DEG} deg {frame['axis_drop']:.2e} <= n-gon error "
            f"{frame['axis_resolution']:.2e}); angle {angle:.3f} deg not asserted"
        )
        return
    assert angle <= MAJOR_AXIS_ANGLE_DEG, (
        f"z={frame['z']:.3f} m: c_hat is {angle:.3f} deg off the ring's "
        f"max-extent direction (bound {MAJOR_AXIS_ANGLE_DEG})"
    )


def _single_strip_result(aero, k, Np=0.0, Tp=0.0):
    """A BEMResult with all-zero Mp and exactly one live force component."""
    n = len(aero.stations)
    np_arr = np.zeros(n)
    tp_arr = np.zeros(n)
    np_arr[k] = Np
    tp_arr[k] = Tp
    return BEMResult(
        r=aero.r.copy(),
        Np=np_arr,
        Tp=tp_arr,
        alpha=np.zeros(n),
        cl=np.zeros(n),
        cd=np.zeros(n),
        a=np.zeros(n),
        ap=np.zeros(n),
        thrust=0.0,
        torque=0.0,
        power=0.0,
        cm=None,
        Mp=np.zeros(n),
    )


@pytest.fixture(scope="module")
def blade_case():
    """The real IEA-15MW blade mesh, AeroDyn aero, projector and section frames."""
    if not AD_PRIMARY.exists():
        pytest.skip(f"AeroDyn reference not present: {AD_PRIMARY}")
    Node._id_counter = 0
    MeshElement._id_counter = 0
    model = Blade(str(YAML), element_size=0.25)
    model.generate_mesh()
    mesh = model.mesh
    assert mesh is not None, "Blade.generate_mesh() produced no mesh"
    coords = mesh.coords_array
    blade_aero = build_blade_aero_from_aerodyn(AD_PRIMARY)
    projector = ForceProjector(
        mesh,
        blade_aero,
        span_direction=SPAN_DIR,
        normal_direction=NORMAL_DIR,
        tangential_direction=TANGENTIAL_DIR,
    )

    # gmsh-official-mesher T14: the stations are the production physical rings (physical_ring_labels), not exact-z buckets:
    # the gmsh mesh has no constant-z rings.  Rings of < 3 nodes cannot bound a section and are not stations.
    from tests.support.production_rings import mesh_rings

    rings = mesh_rings(mesh, SPAN_DIR, min_nodes=3)
    stations = [float((coords[g] @ SPAN_DIR).mean()) for g in rings]
    span_min = float((coords @ SPAN_DIR).min())
    s_span = blade_aero.r - blade_aero.r[0] + span_min
    z0, z1 = stations[0], stations[-1]

    rows = []
    for frac in STATION_FRACTIONS:
        target = z0 + frac * (z1 - z0)
        i_ring = int(np.argmin([abs(s - target) for s in stations]))
        z, ring = stations[i_ring], rings[i_ring]
        # The strip that owns most of this ring's nodes: that is the strip a
        # single-station load reaches.
        overlap = [
            int(len(np.intersect1d(ring, strip.node_indices))) for strip in projector._strips
        ]
        k = int(np.argmax(overlap))
        frame = _section_frame(coords[ring], z, blade_aero, s_span)
        frame.update(
            frac=frac,
            k=k,
            strip_r=float(projector._strips[k].r_center),
            dr=float(projector._strips[k].dr),
            strip_overlap=overlap[k],
        )
        rows.append(frame)
    return mesh, coords, blade_aero, projector, rows


def _frame_and_projection(aero, projector, frame, Np=0.0, Tp=0.0):
    """Project a single-station load and return ``(F, |F.c_hat|/|F|, |F.f_hat|/|F|)``."""
    forces = projector.project(_single_strip_result(aero, frame["k"], Np=Np, Tp=Tp))
    F = forces.sum(axis=0)
    norm = float(np.linalg.norm(F))
    along = abs(float(F @ frame["c_hat"])) / norm
    across = abs(float(F @ frame["f_hat"])) / norm
    return F, along, across


def _print_frame(frame):
    print(
        f"\n  z={frame['z']:8.3f} m (frac {frame['frac']:.2f}, strip {frame['k']}, "
        f"dr={frame['dr']:.3f} m, n={frame['n']})\n"
        f"    c_hat={np.array2string(frame['c_hat'], precision=5)} "
        f"angle(c,[1,0,0])={_angle_deg(frame['c_hat'], NORMAL_DIR):6.3f} deg\n"
        f"    f_hat={np.array2string(frame['f_hat'], precision=5)} "
        f"angle(f,[0,1,0])={_angle_deg(frame['f_hat'], TANGENTIAL_DIR):6.3f} deg\n"
        f"    chord={frame['chord_local']:7.4f} m, extent(c_hat)={frame['extent_c']:7.4f} m, "
        f"max extent={frame['extent_max']:7.4f} m, "
        f"angle(c,max)= {_angle_deg(frame['c_hat'], frame['max_extent_dir']):5.3f} deg\n"
        f"    ring x extent={frame['x_extent']:7.4f} m, y extent={frame['y_extent']:7.4f} m, "
        f"y mean={frame['y_mean']:+8.3f} m"
    )


def test_normal_load_rides_the_rotor_plane_normal(blade_case):
    """``Np`` must be carried by the rotor-plane normal, not the section normal.

    ``ccblade`` resolves ``Np`` against the rotor plane, so the applied
    direction is ``z_rotor`` for every station regardless of its twist.  A
    section-frame implementation mounts it on ``f_hat``, which is ``z_rotor``
    rotated by the local twist - ``sin(15.6 deg) = 26 %`` of ``|F|`` onto the
    tangential at the root.  The station twist is printed as the witness that
    this mesh can discriminate the two readings.
    """
    _, _, aero, projector, rows = blade_case
    print("\n[normal load: |F.z_rotor|/|F| >= 99 %, |F.t_rotor|/|F| <= 1 %]")
    worst_along, worst_across, worst_twist = 2.0, -1.0, -1.0
    for frame in rows:
        _assert_chord_runs_along_major_axis(frame)
        _print_frame(frame)
        F, _, _ = _frame_and_projection(aero, projector, frame, Np=Np_TEST)
        norm = float(np.linalg.norm(F))
        along = abs(float(F @ ROTOR_NORMAL)) / norm
        across = abs(float(F @ ROTOR_TANGENTIAL)) / norm
        twist = _angle_deg(frame["f_hat"], ROTOR_NORMAL)
        worst_along = min(worst_along, along)
        worst_across = max(worst_across, across)
        if frame["axis_resolved"]:  # an unresolved ring's f_hat is not a section normal
            worst_twist = max(worst_twist, twist)
        print(
            f"    Np={Np_TEST:.0f}: |F.z_rotor|/|F|={along:.4f}  "
            f"|F.t_rotor|/|F|={across:.4f}  angle(f_hat, z_rotor)={twist:6.3f} deg"
        )
    assert worst_twist >= MIN_TWIST_DEG, (
        f"no station twists enough to discriminate the two readings: worst "
        f"angle(f_hat, z_rotor) = {worst_twist:.3f} deg (need >= {MIN_TWIST_DEG})"
    )
    assert worst_across <= ROTOR_AXIS_TOL, (
        f"the normal load does not ride the rotor plane: worst |F.t_rotor|/|F| = "
        f"{worst_across:.4f} (bound {ROTOR_AXIS_TOL}); a section-frame mount puts "
        f"sin(twist) here"
    )
    assert worst_along >= 1.0 - ROTOR_AXIS_TOL, (
        f"the normal load is not carried by the rotor normal: worst "
        f"|F.z_rotor|/|F| = {worst_along:.4f} (bound {1.0 - ROTOR_AXIS_TOL})"
    )


def test_tangential_load_rides_the_rotor_plane_tangential(blade_case):
    """``Tp`` must be carried by the rotor-plane tangential, not the chord.

    Symmetric to the normal case: the section-frame mount puts ``sin(twist)``
    onto the rotor normal, which at the root is ~26 % of ``|F|``.
    """
    _, _, aero, projector, rows = blade_case
    print("\n[tangential load: |F.t_rotor|/|F| >= 99 %, |F.z_rotor|/|F| <= 1 %]")
    worst_along, worst_across = 2.0, -1.0
    for frame in rows:
        _assert_chord_runs_along_major_axis(frame)
        _print_frame(frame)
        F, _, _ = _frame_and_projection(aero, projector, frame, Tp=Tp_TEST)
        norm = float(np.linalg.norm(F))
        along = abs(float(F @ ROTOR_TANGENTIAL)) / norm
        across = abs(float(F @ ROTOR_NORMAL)) / norm
        worst_along = min(worst_along, along)
        worst_across = max(worst_across, across)
        print(f"    Tp={Tp_TEST:.0f}: |F.t_rotor|/|F|={along:.4f}  |F.z_rotor|/|F|={across:.4f}")
    assert worst_across <= ROTOR_AXIS_TOL, (
        f"the tangential load does not ride the rotor plane: worst "
        f"|F.z_rotor|/|F| = {worst_across:.4f} (bound {ROTOR_AXIS_TOL}); a "
        f"section-frame mount puts sin(twist) here"
    )
    assert worst_along >= 1.0 - ROTOR_AXIS_TOL, (
        f"the tangential load is not carried by the rotor tangential: worst "
        f"|F.t_rotor|/|F| = {worst_along:.4f} (bound {1.0 - ROTOR_AXIS_TOL})"
    )


def test_load_direction_does_not_follow_the_section_twist(blade_case):
    """The applied direction must be one frame, not the stations' own sections.

    The stations are chosen so their section frames differ by more than
    ``MIN_TWIST_DEG``, so a load that follows the section cannot also be a
    single frame.  Both readings are measured: the applied direction must be
    within ``TWIST_ANGLE_TOL`` of the rotor normal at **every** station, and
    the section-frame spread really has to be large enough that no single frame
    can pass.  The pre-fix code fails the first assertion by the local twist.
    """
    _, _, aero, projector, rows = blade_case
    print("\n[applied direction: one rotor frame at every station]")
    worst = -1.0
    worst_frac = None
    for frame in rows:
        _assert_chord_runs_along_major_axis(frame)
        _print_frame(frame)
        F, _, _ = _frame_and_projection(aero, projector, frame, Np=Np_TEST)
        angle = _angle_deg(F, ROTOR_NORMAL)
        if angle > worst:
            worst, worst_frac = angle, frame["frac"]
        print(
            f"    Np={Np_TEST:.0f}: F={np.array2string(F, precision=4, suppress_small=True)} "
            f"angle(F, z_rotor)={angle:6.3f} deg, "
            f"angle(F, f_hat)={_angle_deg(F, frame['f_hat']):6.3f} deg"
        )

    # The section-frame spread between the chosen stations: the discrimination
    # witness.  (0.0, 0.0) is a sentinel - the assertion below fails with the
    # measured angle if no pair ever separated.
    best_angle, best_pair = 0.0, (0.0, 0.0)
    resolved = [frame for frame in rows if frame["axis_resolved"]]
    for i in range(len(resolved)):
        for j in range(i + 1, len(resolved)):
            angle = _angle_deg(resolved[i]["f_hat"], resolved[j]["f_hat"])
            if angle > best_angle:
                best_angle = angle
                best_pair = (float(resolved[i]["frac"]), float(resolved[j]["frac"]))
    print(
        f"\n    inter-station section-normal angle: {best_angle:.3f} deg "
        f"between frac {best_pair[0]:.2f} and {best_pair[1]:.2f} "
        f"(need >= {MIN_TWIST_DEG} deg to discriminate)"
    )
    assert best_angle >= MIN_TWIST_DEG, (
        f"the chosen stations' sections differ by only {best_angle:.3f} deg; "
        f"pick more separated stations (need >= {MIN_TWIST_DEG})"
    )
    assert worst <= TWIST_ANGLE_TOL, (
        f"the projected force follows the section instead of the rotor frame: worst "
        f"angle(F, z_rotor) = {worst:.3f} deg at frac {worst_frac:.2f} "
        f"(bound {TWIST_ANGLE_TOL})"
    )


def test_unresolved_major_axis_only_at_the_round_root(blade_case):
    """The axis-resolution skip may only fire on the round root transition.

    Every airfoil station (frac >= 0.15) must resolve its major axis, so the
    skip in ``_assert_chord_runs_along_major_axis`` cannot hide a real section
    whose chord left the principal axis.
    """
    rows = blade_case[4]
    for frame in rows:
        print(
            f"    frac={frame['frac']:.2f} z={frame['z']:8.3f} m: aspect {frame['aspect']:.4f} "
            f"drop {frame['axis_drop']:.2e} vs n-gon {frame['axis_resolution']:.2e} "
            f"-> resolved={frame['axis_resolved']}"
        )
    airfoil_unresolved = [
        round(frame["frac"], 2)
        for frame in rows
        if frame["frac"] >= 0.15 and not frame["axis_resolved"]
    ]
    assert not airfoil_unresolved, (
        f"airfoil stations whose outline does not resolve a major axis at "
        f"{MAJOR_AXIS_ANGLE_DEG} deg: frac {airfoil_unresolved}"
    )


def test_uniform_normal_load_recovers_the_integrated_magnitude(blade_case):
    """A uniform ``Np`` must recover the full integrated normal magnitude.

    The expectation is independent of the projector's frame: each strip
    carries ``F_k = Np_k * dr_k * normal_hat_k`` with ``normal_hat_k`` a unit
    vector, so ``|F| = |sum_k Np_k dr_k normal_hat_k| <= sum_k Np_k dr_k``
    (triangle inequality).  Riding the rotor plane makes every ``normal_hat_k``
    the *same* unit vector, so the equality is now exact and the 5 % bound only
    absorbs float noise and the strip-discretisation; it still catches a frame
    that is not unit-norm, a dropped strip, or a duplicated one.
    """
    _, _, aero, projector, _ = blade_case
    n = len(aero.stations)
    bem_result = BEMResult(
        r=aero.r.copy(),
        Np=np.full(n, Np_TEST),
        Tp=np.zeros(n),
        alpha=np.zeros(n),
        cl=np.zeros(n),
        cd=np.zeros(n),
        a=np.zeros(n),
        ap=np.zeros(n),
        thrust=0.0,
        torque=0.0,
        power=0.0,
        cm=None,
        Mp=np.zeros(n),
    )
    forces = projector.project(bem_result)
    F = forces.sum(axis=0)
    expected = sum(
        float(bem_result.Np[k]) * float(projector._strips[k].dr)
        for k in range(n)
        if len(projector._strips[k].node_indices) > 0
    )
    mag = float(np.linalg.norm(F))
    rel = abs(mag - expected) / expected
    print(
        f"\n[uniform Np: |F| = {mag:.4f} N vs sum_k Np dr = {expected:.4f} N, "
        f"relative = {rel:.4%} (bound {AXIS_TOL:.0%})]"
    )
    assert rel <= AXIS_TOL, (
        f"each strip carries a unit normal, so |F| = {mag:.4f} N must stay within "
        f"{AXIS_TOL:.0%} of sum_k Np dr = {expected:.4f} N (relative {rel:.4%})"
    )


@pytest.fixture(scope="module")
def rated_bem(blade_case):
    """The rated operating point on the real AeroDyn ``BladeAero``.

    ``rho=1.225``, ``mu=1.81206e-5``, ``hub_height=150``, ``shear_exp=0``,
    ``V=10.59`` m/s, ``Omega=7.56`` rpm, ``pitch=0`` - the same point the P5
    measurement and the one-way / FSI campaign runs use.
    """
    _, _, blade_aero, _, _ = blade_case
    solver = BEMSolver(blade_aero, rho=1.225, mu=1.81206e-5, hub_height=150.0, shear_exp=0.0)
    return solver.compute(RATED_V, RATED_OMEGA_RPM, 0.0)


def test_load_sense_is_downwind_and_driving(blade_case, rated_bem):
    """The production load sense must be downwind and driving, not braking.

    Declared convention (model owner): the fluid travels along ``+Y`` and the
    blade rotates clockwise viewed from behind, i.e. ``Omega = +omega * y``;
    the section/flapwise normal *sense reference* is ``+Y`` and the
    chordwise/tangential one is ``+X``.  On this mesh the axes were
    **measured**: a ring's ``x`` extent is the section chord and its ``y``
    extent the thickness, and the tip ring's mean ``y`` is the documented
    prebend ``BlCrvAC``.

    With the **production defaults** (no direction arguments) the summed
    rated load must then satisfy:

    1. ``F.y > 0`` - the thrust points downwind - with a small chordwise
       share and a vanishing spanwise share, and ``|F|`` within 2 % of the
       per-blade BEM thrust ``bem.thrust / n_blades``;
    2. ``P = sum_j f_j . (Omega x r_j) > 0`` for ``Omega = +omega * y`` -
       the projected loads *drive* the rotor; the ratio
       ``P / (bem.power / n_blades)`` is reported, not bounded;
    3. each configured reference direction is (nearly) parallel to the axis
       whose sense it decides (``|dot| > 0.9``), so the sign is never a
       round-off decision.

    Open, un-attributed residual - reported, not absorbed by any tolerance:
    the projected power is **-3.4 %** of the per-blade BEM power with the
    full rotor-centre lever arm (``+5.256 MW`` vs ``5.442 MW``) and
    **-10.2 %** with the blade-root lever arm only (``+4.885 MW``).  The
    sign is now right; the few-percent magnitude gap is a discretisation /
    frame-transfer residual that this task neither explains nor tunes away,
    so no magnitude bound is asserted.

    Regression guard: before this fix the defaults were the **transposed**
    pair, so ``normal_direction`` was (nearly) *perpendicular* to the
    section normal; its sign, taken from ``dot(axis, direction)``, was then
    decided by round-off and flipped the whole load upwind and braking.
    """
    mesh, coords, blade_aero, _, _ = blade_case
    # Production defaults: no normal_direction / tangential_direction passed.
    projector = ForceProjector(mesh, blade_aero, span_direction=SPAN_DIR)
    forces = projector.project(rated_bem)
    F = forces.sum(axis=0)

    n_f = float(np.linalg.norm(F))
    thrust_per_blade = float(rated_bem.thrust) / N_BLADES
    thrust_rel = abs(n_f - thrust_per_blade) / thrust_per_blade
    print(
        f"\n[sense: F = {np.array2string(F, precision=4)} N, |F| = {n_f:.4f} N\n"
        f"   |F| vs bem.thrust/{N_BLADES} = {thrust_per_blade:.4f} N -> "
        f"relative = {thrust_rel:.4%} (bound {SENSE_THRUST_TOL:.0%})\n"
        f"   F.x/|F| = {F[0] / n_f:+.4f}  F.y/|F| = {F[1] / n_f:+.4f}  "
        f"F.z/|F| = {F[2] / n_f:+.2e}]"
    )
    assert F[1] > 0.0, f"the thrust is upwind: F.y = {F[1]:.4e} N <= 0 (fluid travels +Y)"
    assert abs(F[0]) <= SENSE_CHORD_SHARE_MAX * n_f, (
        f"the chordwise share |F.x|/|F| = {abs(F[0]) / n_f:.4f} exceeds "
        f"{SENSE_CHORD_SHARE_MAX} (dominance guard)"
    )
    # S40 / D1 (L102): ``Np`` is normal to the LOCAL undeformed tangent, ``t_k = cos(a_k) span + sin(a_k) n0`` with
    # ``a_k`` the prebend part of CCBlade's cone angle, so the blade-wide share along the global span is the
    # load-weighted sine of the prebend slope (5.22e-2 on this blade, it was 0.05-bounded as a proxy of "normal to the
    # blade axis").  The statement itself is per strip and exact; the global share is printed.
    f_strip = np.array([forces[s.node_indices].sum(axis=0) for s in projector._strips])
    a_k = np.asarray(projector._strip_prebend_cone)
    t_k = np.cos(a_k)[:, None] * SPAN_DIR + np.sin(a_k)[:, None] * projector._rotor_normal_dir
    strip_share = float(np.max(np.abs(np.einsum("ij,ij->i", f_strip, t_k)) / np.linalg.norm(f_strip, axis=1)))
    print(f"   global |F.z|/|F| = {abs(F[2]) / n_f:.3e} (load-weighted prebend slope);  max strip |F_k.t_k|/|F_k| = {strip_share:.2e}")
    assert strip_share <= 1e-9, f"the spanwise share along the local tangent, worst strip {strip_share:.2e}"
    assert thrust_rel < SENSE_THRUST_TOL, (
        f"|F| = {n_f:.4f} N is {thrust_rel:.4%} off the per-blade BEM thrust "
        f"{thrust_per_blade:.4f} N (bound {SENSE_THRUST_TOL:.0%})"
    )

    # Mechanical power delivered to the structure, P = sum_j f_j . (Omega x r_j),
    # with r_j the node positions measured from the rotor centre.
    omega = RATED_OMEGA_RPM * 2.0 * np.pi / 60.0
    omega_vec = omega * np.array([0.0, 1.0, 0.0])
    r_from_hub = coords + blade_aero.hub_radius * SPAN_DIR
    power = float((forces * np.cross(omega_vec, r_from_hub)).sum())
    power_per_blade = float(rated_bem.power) / N_BLADES
    # The same integral with the blade-root lever arm only (no hub offset):
    # the hub-less figure quoted in the docstring.
    power_root = float((forces * np.cross(omega_vec, coords)).sum())
    print(
        f"   Omega = {RATED_OMEGA_RPM} rpm = {omega:.4f} rad/s\n"
        f"   P (rotor-centre arm) = {power / 1e6:+.4f} MW vs bem.power/"
        f"{N_BLADES} = {power_per_blade / 1e6:.4f} MW -> ratio "
        f"{power / power_per_blade:+.4f} ({power / power_per_blade - 1.0:+.2%})\n"
        f"   P (blade-root arm)   = {power_root / 1e6:+.4f} MW "
        f"({power_root / power_per_blade - 1.0:+.2%})"
    )
    assert power > 0.0, (
        f"the projected loads brake the rotor: P = {power:.4e} W <= 0 for Omega = +{omega:.4f} * y"
    )

    # The applied frame is the rotor-plane frame built from the configured
    # pair, and the section axes no longer carry the load (issue #26).  An
    # implementation that mounts the pair on the station ring would move the
    # applied direction with the twist, so this is the load-frame guard, not a
    # round-off guard on the sense.
    angle_t = _angle_deg(projector._rotor_tangential_dir, TANGENTIAL_DIR)
    angle_n = _angle_deg(projector._rotor_normal_dir, NORMAL_DIR)
    print(
        f"   angle(rotor_tangential, tangential_direction) = {angle_t:.6f} deg\n"
        f"   angle(rotor_normal, normal_direction)         = {angle_n:.6f} deg "
        f"(both must stay under {SENSE_DOT_MIN * 0 + 10.0:.0f} deg)"
    )
    assert angle_t <= 10.0, (
        f"the applied tangential is not the configured rotor-plane one: angle = {angle_t:.6f} deg"
    )
    assert angle_n <= 10.0, (
        f"the applied normal is not the configured rotor-axis one: angle = {angle_n:.6f} deg"
    )
