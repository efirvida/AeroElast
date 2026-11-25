"""S-1 — sectional property comparison: AeroElast shell vs official beam targets.

Input-chain verification (2026-09-10): the WindIO yaml publishes BOTH
structural representations side by side —
``elastic_properties_mb.six_x_six`` (the beam 6x6 matrices, used verbatim
by the OpenFAST BeamDyn blade file — identical to machine precision) and
``internal_structure_2d_fem`` (the 2D layup the shell is built from).  The
observed shell-vs-beam bands (GJ ~+17%, EI 10-25%, mass +4-8%) are the
disagreement between the yaml's OWN two representations (PreComp/BECAS 6x6
vs the NuMAD 2D layup), not an extraction or solver error: the shell is
CLT-consistent with its layup (cross-checked against an independent
Bredt-Batho closed-section estimate).  The comparisons below are therefore
a consistency check between the two published representations.

Extracts EA/GJ/EI_flap/EI_edge/mass-per-length from a shell blade mesh with
the SectionalExtractor and compares against the official reference tables
(BeamDyn 6x6 section matrices + ElastoDyn distributed properties), which are
the PreComp/VABS/BECAS results published for the IEA 15 MW.

Usage (SDumont):
  module load glu gcc/14.2.0_sequana
  python tools/run_s1_sectional.py [--blade-yaml tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml]
                                   [--element-size 0.25] [--n-slices 26]

Outputs:
  docs/validation_data/generated/s1_sectional_properties.csv
  prints a spanwise comparison table.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import UnivariateSpline  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "tools"))

from tools.beam_reference import load_beamdyn_blade, load_beamdyn_load_case, load_elastodyn_blade  # noqa: E402

REF_DIR = REPO_ROOT / "tests" / "IEA15MW" / "reference"
ELASTODYN_FILE = REF_DIR / "IEA-15-240-RWT_ElastoDyn_blade.dat"
BEAMDYN_FILE = REF_DIR / "IEA-15-240-RWT_BeamDyn_blade.dat"


def _interp(x_src, y_src, x_dst):
    return np.interp(x_dst, x_src, y_src)


def laminate_a_matrix(layup, mats) -> np.ndarray:
    """In-plane extensional stiffness A = sum Qbar_k h_k [N/m] (3x3; 1 = span, 2 = hoop, 6 = shear).

    Plane-stress orthotropic reduced stiffness with the reciprocal Poisson ratio
    nu21 = nu12 E2 / E1: Q11 = E1/D, Q22 = E2/D, Q12 = nu12 E2/D, D = 1 - nu12 nu21. (Before
    2026-10-16 this used D = 1 - nu12**2, which overstates Q11 for E1 > E2 by ~7 % on the
    unidirectional glass and inflated the S-1 EA(CLT) diagnostic.)
    """
    a = np.zeros((3, 3))
    for mat_name, h, ang in layup:
        el = mats[mat_name]["elastic"]
        E_raw = el["E"]
        if isinstance(E_raw, (list, tuple)):
            E1, E2 = float(E_raw[0]), float(E_raw[1])
            nu12 = float(el["nu"][0])
            G12 = float(el["G"][0]) if el.get("G") else E1 / (2 * (1 + nu12))
        else:
            E1 = E2 = float(E_raw)
            nu12 = float(el["nu"])
            G12 = float(el["G"]) if el.get("G") else E1 / (2 * (1 + nu12))
        th = np.deg2rad(ang)
        c, s = np.cos(th), np.sin(th)
        c2, s2 = c * c, s * s
        den = 1.0 - nu12 * nu12 * E2 / E1
        q11, q22, q12, q66 = E1 / den, E2 / den, nu12 * E2 / den, G12
        b11 = q11 * c2 * c2 + 2 * (q12 + 2 * q66) * s2 * c2 + q22 * s2 * s2
        b22 = q11 * s2 * s2 + 2 * (q12 + 2 * q66) * s2 * c2 + q22 * c2 * c2
        b12 = (q11 + q22 - 4 * q66) * s2 * c2 + q12 * (s2 * s2 + c2 * c2)
        b66 = (q11 + q22 - 2 * q12 - 2 * q66) * s2 * c2 + q66 * (s2 * s2 + c2 * c2)
        b16 = (q11 - q12 - 2 * q66) * c2 * c * s - (q22 - q12 - 2 * q66) * c * s2 * s
        b26 = (q11 - q12 - 2 * q66) * c * s2 * s - (q22 - q12 - 2 * q66) * c2 * c * s
        a += float(h) * np.array([[b11, b12, b16], [b12, b22, b26], [b16, b26, b66]])
    return a


def laminate_a11(layup, mats) -> float:
    """Hoop-constrained extensional stiffness A11 = sum Qbar11_k h_k [N/m] (kept for the Steiner tools)."""
    return float(laminate_a_matrix(layup, mats)[0, 0])


def laminate_a11_eff(layup, mats) -> float:
    """Axial stiffness of a beam wall with the hoop stress free: 1/(A^-1)[0,0] [N/m].

    The shell wall carries no hoop constraint in a beam, so sigma_22 = 0 (and, with the
    shear column, N_6 = 0); this is the Schur complement A11 - A1j Ajj^-1 Aj1 over the
    in-plane (hoop, shear) rows, below A11 by nu12 nu21-type terms.
    """
    return float(1.0 / np.linalg.inv(laminate_a_matrix(layup, mats))[0, 0])


def native_bay_centres(yaml_file):
    """Span coordinates of the bay centres of the windIO 2.x reference-axis z grid [m].

    The S-1 stations: centres of the bays between consecutive ``components.blade.reference_axis.z`` points of the v2
    yaml (49 bays, about 2.4 m apart for the IEA 15 MW).  Passing them as ``stations`` makes the extraction independent
    of the number of rings the mesher inserted.
    """
    import yaml

    with open(yaml_file) as fh:
        data = yaml.safe_load(fh)
    z = np.asarray(data["components"]["blade"]["reference_axis"]["z"]["values"], dtype=float)
    return 0.5 * (z[:-1] + z[1:])


def ea_gj_from_static_response(mesh, props, load_ax=1e6, torque=1e6,
                                numad_data=None, stations=None, fit_nodes="all", info=None, solutions=None):
    """Extract EA(r) and GJ(r) from full-mesh static tip-load solves.

    GJ: tip torque about the span (force couple on the tip section) ->
        section twist theta(r) from a best-fit rigid rotation ->
        twist rate -> GJ = T/kappa_t.

    EA (response): tip axial load -> axial strain eps(r) = d/dz of the
        tangent-projected section-mean displacement -> EA = F/eps.  NOTE:
        on the pre-bent blade this channel is contaminated by the bending
        projection and is reported for reference only.

    EA (CLT): the direct laminate section integral — EA(z) = sum over the
        station's elements of A11(layup) * width_span — immune to the
        pre-bend contamination (the same construction as the Bredt GJ).

    ``stations``: reference span coordinates; when given, the spline fits and gradients run only on the
    mesh stations nearest to them (``select_stations``), so the result does not depend on the number of
    stations the mesher inserted. ``None`` keeps every station.

    ``fit_nodes``: ``"all"`` (default, unchanged) fits each station's twist on all its nodes; ``"box"`` on its
    box nodes only (caps SPAR* and webs *_SW, ``sectional.box_node_mask``), which does not read the in-plane
    distortion of the skin / TE panels as twist (core-torsion C3, l3-closure S15). A station with fewer than 6 box
    nodes has no twist: its GJ is NaN and ``info["n_box_nan"]`` (when ``info`` is a dict) counts them.
    ``info`` also receives ``solutions`` ({"axial": u, "torque": u}) and the torque load (``torque_nodes``,
    ``torque_forces``, ``torque_centre``); passing ``solutions`` back (same mesh, properties and loads) skips
    the two solves so the all-node and box readings share them.

    NOTE: the EA extraction currently shows a systematic bias outboard
    (shell ~0.1 GN vs BeamDyn ~3.9 GN at the tip) — documented as an open
    item; use the GJ result only for assertions.
    """
    from aeroelast.core.bc import DirichletCondition, NodalLoad
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.elasticity.static_linear import StaticLinearSolver

    from aeroelast.postprocess.sectional import (
        SectionalExtractor,
        _check_fit_nodes,
        _local_quadratic,
        box_node_mask,
        select_stations,
        station_rigid_rotation,
    )

    _check_fit_nodes(fit_nodes)

    model = {
        "solver": {},
        "elements": {
            "element_family": ElementFamily.SHELL,
            "span_direction": (0.0, 0.0, 1.0),
            "properties": props,
        },
    }
    ext = SectionalExtractor(mesh, props)
    membership = ext.station_membership()
    sts = sorted(membership)
    sts = [sts[i] for i in select_stations([membership[st]["z"] for st in sts], stations)]
    zs = np.array([membership[st]["z"] for st in sts])
    tip_nodes = membership[sts[-1]]["nodes"]
    coords = np.asarray([n.coords for n in mesh.nodes])
    dpn = mesh.dofs_per_node if hasattr(mesh, "dofs_per_node") else 6

    root = sorted(mesh.get_node_set("RootNodes").nodes.keys())
    idx = mesh.node_id_to_index
    rootd = sorted(idx[n] * dpn + d for n in root for d in range(dpn))

    reused = solutions or {}

    def solve_case(tip_dof_vals):
        s = StaticLinearSolver(mesh, model)
        s.add_dirichlet_conditions([DirichletCondition(rootd, 0.0)])
        for t, vals in tip_dof_vals.items():
            s.add_nodal_loads([NodalLoad([int(t) * dpn + d], [v])
                               for d, v in enumerate(vals)])
        return s.solve()

    # EA: tip axial load, displacements projected onto each station's local
    # tangent (the pre-bent reference line) — removes the bending-induced
    # axial contamination that biased the raw global-u_z derivative.
    u_ax = reused["axial"] if "axial" in reused else solve_case(
        {t: [0.0, 0.0, load_ax / len(tip_nodes)] for t in tip_nodes})
    # station tangents from the centroid line of the pre-bent geometry
    cents = np.array([coords[membership[st]["nodes"]].mean(axis=0) for st in sts])
    tangs = np.gradient(cents, zs, axis=0)
    tangs /= np.linalg.norm(tangs, axis=1)[:, None]
    u_mean = np.array([
        [u_ax[membership[st]["nodes"] * dpn + d].mean() for d in range(3)]
        for st in sts])
    u_t = (u_mean * tangs).sum(axis=1)
    sp_u = UnivariateSpline(zs, u_t, s=1e-1)
    eps_z = sp_u.derivative(1)(zs)
    ea_static = np.where(np.abs(eps_z) > 1e-12, load_ax / np.abs(eps_z), np.nan)

    # GJ: the tip torque is applied as the Saint-Venant wall shear flow of the end ring (multi-cell
    # Bredt on the walls' own G t; blade-input-audit T39/T40) about the ring's OWN plane normal, so
    # the delivered moment is the requested one whatever the tilt of the pre-bent tangent (T40b).
    # Twist is read as the EI path reads curvature: the 6-DOF rigid-fit rotation vector of each
    # station projected on the station tangent, differentiated by the local quadratic and taken per
    # arc length (x t_z); GJ_i = (M_delivered . t_i) / theta'_s,i.  The end ring is the last
    # station's nodes not shared with the station before it in the whole mesh.
    from aeroelast.solvers.bem.force_projection import section_torque_wall_forces

    all_sts = sorted(membership)
    prev_nodes = set(membership[all_sts[all_sts.index(sts[-1]) - 1]]["nodes"].tolist())
    end_ring = np.array([n for n in tip_nodes.tolist() if n not in prev_nodes], dtype=np.intp)
    ring_xyz = coords[end_ring]
    ring_c = ring_xyz.mean(axis=0)
    normal = np.linalg.svd(ring_xyz - ring_c)[2][-1]
    if normal @ tangs[-1] < 0.0:
        normal = -normal
    ring, f_ring = section_torque_wall_forces(mesh, end_ring, normal, props, torque, coords=coords)
    m_delivered = np.cross(coords[ring] - ring_c, f_ring).sum(axis=0)
    tip_f = {int(t): [float(f[0]), float(f[1]), float(f[2])] for t, f in zip(ring, f_ring, strict=True)}
    u_t = reused["torque"] if "torque" in reused else solve_case(tip_f)
    if info is not None:
        info.update(solutions={"axial": u_ax, "torque": u_t}, torque_nodes=np.asarray(ring),
                    torque_forces=np.asarray(f_ring), torque_centre=ring_c)
    theta = []
    box_mask = box_node_mask(mesh) if fit_nodes == "box" else None
    u_xyz = u_t.reshape(-1, dpn)[:, :3]
    for i, st in enumerate(sts):
        rot = station_rigid_rotation(coords, membership[st]["nodes"], u_xyz, fit_nodes, box_mask)
        theta.append(float(rot @ tangs[i]))
    theta = np.asarray(theta)
    if info is not None:
        info["n_box_nan"] = int(np.isnan(theta).sum())
    # Signed: a non-positive rate about the applied torque has no GJ.
    twist_rate = _local_quadratic(zs, theta, 2.0 * float(np.median(np.diff(zs))), True) * tangs[:, 2]
    m_t = tangs @ m_delivered
    gj_static = np.where(
        twist_rate * m_t > 1e-12, m_t / np.where(twist_rate == 0.0, np.nan, twist_rate), np.nan
    )

    # EA via the direct CLT section integral (immune to the pre-bend
    # bending contamination that biases the global-response extraction):
    #   EA(z) = sum over the station's elements of A11(layup) * width_span
    # where A11_eff = 1/(A^-1)[0,0] (the laminate's hoop-free axial stiffness)
    # and width_span = element area / station slice length.
    if numad_data is None:
        ea_clt = np.full(len(sts), np.nan)
        return zs, ea_static, gj_static, ea_clt

    mats = {m["name"]: m for m in numad_data["materials"]}
    sections = {s2["elementSet"]: s2 for s2 in numad_data["sections"]}

    def layup_a11(layup):
        return laminate_a11_eff(layup, mats)

    # element -> set name (the DETAILED set wins; the aggregate sets like
    # allOuterShellEls come later in the iteration and must not override)
    elem_to_set = {}
    for ename, eset in mesh.element_sets.items():
        for e in eset.elements:
            elem_to_set.setdefault(e.id, ename)
    elem_set_a11 = {}
    for eid, ename in elem_to_set.items():
        if ename in sections:
            elem_set_a11[eid] = layup_a11(sections[ename]["layup"])

    nid_to_idx = mesh.node_id_to_index
    elem_areas = np.zeros(len(mesh.elements))
    for i, e in enumerate(mesh.elements):
        c = coords[[nid_to_idx[n] for n in e.node_ids]]
        elem_areas[i] = (0.5 * np.linalg.norm(np.cross(c[2] - c[0], c[3] - c[1]))
                         if len(c) == 4 else
                         0.5 * np.linalg.norm(np.cross(c[1] - c[0], c[2] - c[0])))

    node_set = {st: set(membership[st]["nodes"].tolist()) for st in sts}
    ea_clt = np.zeros(len(sts))
    for i, st in enumerate(sts):
        zprev = membership[st - 1]["z"] if st - 1 in membership else membership[st]["z"]
        dz = max(membership[st]["z"] - zprev, 1e-9)
        total = 0.0
        ns = node_set[st]
        for e in mesh.elements:
            a11 = elem_set_a11.get(e.id)
            if a11 is None or any(nid_to_idx[nid] not in ns for nid in e.node_ids):
                continue
            total += a11 * elem_areas[e.id]
        ea_clt[i] = total / dz
    return zs, ea_static, gj_static, ea_clt


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--blade-yaml", default=str(REPO_ROOT / "tests" / "IEA15MW" / "reference" / "upstream" / "IEA-15-240-RWT.yaml"))
    ap.add_argument("--element-size", type=float, default=None, help="uniform size [m]; default: reference mesh chord_divisions 20, span_aspect 1")
    ap.add_argument("--n-slices", type=int, default=26)
    args = ap.parse_args()

    from aeroelast.core.mesh.gmsh_blade import GmshBladeMesh
    from aeroelast.models.blade.model import build_rust_properties
    from aeroelast.postprocess.sectional import SectionalExtractor

    ed = load_elastodyn_blade(ELASTODYN_FILE)
    bd = load_beamdyn_blade(BEAMDYN_FILE)

    # reference mesh (AGENTS rule 9): gmsh chord-scaled N20, span aspect 1, skin on the mid surface;
    # --element-size switches to the uniform-size path instead
    sizing = {"element_size": args.element_size} if args.element_size else {"chord_divisions": 20, "span_aspect": 1}
    generator = GmshBladeMesh(yaml_file=args.blade_yaml, skin_reference="mid", **sizing)
    mesh = generator.generate(renumber="rcm")
    props = build_rust_properties(generator.numad_mesh_data)
    ext = SectionalExtractor(mesh, props)
    # evaluate on the v2 reference-axis bay centres whatever rings the mesher inserted
    stations = native_bay_centres(args.blade_yaml)
    print("[S1] extracting EI(r) via static tip-load curvature...")
    sec = ext.extract(n_slices=args.n_slices, stations=stations)
    z_static, ei_flap_static, ei_edge_static = ext.ei_from_static_response(
        props, stations=stations)

    ei_flap_bd = _interp(bd.z, bd.ei_flap, z_static)
    ei_edge_bd = _interp(bd.z, bd.ei_edge, z_static)
    ei_flap_ed = _interp(ed.z, ed.ei_flap, z_static)
    ei_edge_ed = _interp(ed.z, ed.ei_edge, z_static)
    m_shell_at_static = _interp(sec.z, sec.mass_dens, z_static)

    print(f"\n{'z [m]':>7s} | {'EI_flap shell/BD/ED [GNm²]':>26s} | "
          f"{'EI_edge shell/BD/ED [GNm²]':>26s} | {'m shell/BD [kg/m]':>16s}")
    rows = []
    for i, z in enumerate(z_static):
        print(f"{z:7.1f} | {ei_flap_static[i]/1e9:8.2f} {ei_flap_bd[i]/1e9:8.2f} "
              f"{ei_flap_ed[i]/1e9:8.2f} | {ei_edge_static[i]/1e9:8.2f} "
              f"{ei_edge_bd[i]/1e9:8.2f} {ei_edge_ed[i]/1e9:8.2f} | "
              f"{m_shell_at_static[i]:7.1f} {_interp(bd.z, bd.mass_dens, [z])[0]:7.1f}")
        rows.append((z, ei_flap_static[i], ei_edge_static[i],
                     ei_flap_bd[i], ei_edge_bd[i]))

    mid = (z_static > 0.2 * z_static.max()) & (z_static < 0.85 * z_static.max())
    if mid.any():
        print(f"\nmid-span mean |rel err| (0.2–0.85R): "
              f"EI_flap={np.nanmean(np.abs(ei_flap_static[mid]/ei_flap_bd[mid]-1)):.2%}  "
              f"EI_edge={np.nanmean(np.abs(ei_edge_static[mid]/ei_edge_bd[mid]-1)):.2%}")

    # ------------------------------------------------------------------
    # V-05 closure: EA + GJ spanwise vs BeamDyn
    # ------------------------------------------------------------------
    zs, ea_static, gj_static, ea_clt = ea_gj_from_static_response(
        mesh, props, numad_data=generator.numad_mesh_data, stations=stations)

    ea_bd = _interp(bd.z, bd.ea, zs)
    gj_bd = _interp(bd.z, bd.gj, zs)
    print(f"\n{'z [m]':>7s} | {'EA_CLT/BD [GN]':>15s} | {'GJ shell/BD [GNm²]':>18s}")
    for i in range(len(zs)):
        print(f"{zs[i]:7.1f} | {ea_clt[i]/1e9:8.2f} {ea_bd[i]/1e9:8.2f} | "
              f"{gj_static[i]/1e9:8.2f} {gj_bd[i]/1e9:8.2f}")
    mid2 = (zs > 0.2 * zs.max()) & (zs < 0.85 * zs.max())
    if mid2.any():
        ea_err = np.nanmean(np.abs(ea_clt[mid2] / ea_bd[mid2] - 1))
        gj_err = np.nanmean(np.abs(gj_static[mid2] / gj_bd[mid2] - 1))
        print(f"\nmid-span mean |rel err| (0.2–0.85R): EA_CLT={ea_err:.2%}  GJ={gj_err:.2%}")

    # S28 (T48a): the deck stiffness of the SAME load case the shell applies, from the full 6x6 (additive: the lines
    # above keep the raw K / principal-EI reference); raw K44/K55/K66 stay beside the asserted value.
    lc = load_beamdyn_load_case(BEAMDYN_FILE)
    ref = {"EI_flap": (z_static, ei_flap_static, _interp(lc.z, lc.k55, z_static), _interp(lc.z, lc.ei_flap_moment, z_static), mid),
           "EI_edge": (z_static, ei_edge_static, _interp(lc.z, lc.k44, z_static), _interp(lc.z, lc.ei_edge_moment, z_static), mid),
           "GJ": (zs, gj_static, _interp(lc.z, lc.k66, zs), _interp(lc.z, lc.gj_torque, zs), mid2),
           "EA_CLT": (zs, ea_clt, _interp(lc.z, lc.k33, zs), _interp(lc.z, lc.ea_strain, zs), mid2)}
    for name, (_z, shell, raw, lcd, m) in ref.items():
        if m.any():
            print(f"[S1 S28] {name}: raw deck {np.nanmean(raw[m])/1e9:.3f} | load-case deck {np.nanmean(lcd[m])/1e9:.3f} | "
                  f"shell {np.nanmean(shell[m])/1e9:.3f} GN(m2) ; mean|rel| vs raw {np.nanmean(np.abs(shell[m]/raw[m]-1)):.2%}, "
                  f"vs load case {np.nanmean(np.abs(shell[m]/lcd[m]-1)):.2%}")

    out_csv = REPO_ROOT / "docs" / "validation_data" / "generated" / "s1_sectional_properties.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w") as f:
        f.write("z_m,EA_CLT_shell,EA_beamdyn,GJ_shell,GJ_beamdyn,EI_flap_shell,"
                "EI_flap_beamdyn,EI_edge_shell,EI_edge_beamdyn,m_shell,m_beamdyn\n")
        for i, z in enumerate(zs):
            f.write(f"{z:.6e},{ea_clt[i]:.6e},{ea_bd[i]:.6e},{gj_static[i]:.6e},"
                    f"{gj_bd[i]:.6e},"
                    f"{_interp(z_static, ei_flap_static, [z])[0]:.6e},"
                    f"{_interp(bd.z, bd.ei_flap, [z])[0]:.6e},"
                    f"{_interp(z_static, ei_edge_static, [z])[0]:.6e},"
                    f"{_interp(bd.z, bd.ei_edge, [z])[0]:.6e},"
                    f"{_interp(sec.z, sec.mass_dens, [z])[0]:.6e},"
                    f"{_interp(bd.z, bd.mass_dens, [z])[0]:.6e}\n")
    print(f"\n[S1] wrote {out_csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
