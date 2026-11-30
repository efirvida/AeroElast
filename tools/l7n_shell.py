"""T71 / S48 (2) copy of tools/l7l_shell.py (T67) with the chord division N as argument (N15/N20/N30: S8 weights mesh convergence); original docstring follows.

T67 / S47 (3) shell side: the T66 production rated solves (``tools/l7k_shell.py``) on HEAD 2c248d1, twist read two ways, edge read two ways.

Same configuration as ``tools/l7k_shell.py`` (N20 AR 1 gmsh chord-scaled mid-surface, ``tests.support.v2_blade.build_v2_blade(0.25, skin_reference=mid,
mesher=gmsh, es_range=(0.05, 0.25), chord_divisions=20)``, rated 7.56 rpm about +y through (0, 0, -3.97), gravity off, production BEM load, 36-azimuth mean,
S40 frame), one precone (0 straight, -4 coned with ``cone_structure``).  Solves: K0 (non-rotating) and K2 = K + K_G + K_SP (the production K_eff), each
with the min-norm (``mn``, production default) and the wall-flow (``wf``, S45 primary) load realisation, plus the centrifugal load ``cf`` on K2.

Reads of every solve (per strip ring of the production coupling mesh):
  twist ``eq``    the production estimator of the frozen HEAD: ``BEMFSIParticipant._section_rotation`` (S42 tilt-aware, EQUAL nodal weights, S8 pending);
  twist ``skin``  the same estimator with SKIN wall-length weights (``ring_tributary_lengths`` over ``skin_wall_edges``, the blade-guard criterion S46 adopts),
                  identical bending / tangent table: only ``weights`` differs;
  flap/edge ``mean``  mean nodal displacement of the ring (what ``l7k_shell`` reports at the tip: TipNodes mean);
  flap/edge ``axis``  displacement of the BeamDyn reference-axis point of the section (affine fit of the ring's in-plane displacement evaluated at the axis
                  point, ``l5_oneway_bd_parity.shell_sections`` convention; precone 0 only), the quantity BeamDyn reports.
BEM sensitivity (``bem_*``): thrust / torque / power of the production BEM with the elastic twist profile scaled by s (twist-only feedback) for both twist
reads, and with the in-plane (edge) / flap displacement scaled (radius feedback), on the total state (aero + centrifugal), both realisations.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l7n_shell.py <N> <0|-4> <out.json> <loads.npz>
"""
from __future__ import annotations

import json
import logging
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7a_common as c  # noqa: E402
import l7d_run as D  # noqa: E402
import l7k_shell as S  # noqa: E402
import twist_p1 as tp  # noqa: E402

bp = c.bp
REPO = c.REPO


def ring_weights(prod, mesh, idx):
    """Skin wall-length weights of every strip ring (``ring_tributary_lengths`` over ``skin_wall_edges`` of the FULL shell mesh, rings mapped through ``idx``).

    The full mesh is where the guards of ``tests/validation/blade`` take their skin edges (webs are the ``allWebEls`` elements); the coupling mesh has no web nodes,
    so a coupling-ring node set equals the skin nodes of the physical ring and the weights are the guard's."""
    from aeroelast.solvers.bem.section_contour import ring_tributary_lengths
    from l7l_rings import skin_wall_edges

    edges = skin_wall_edges(mesh)
    Xf = np.asarray(mesh.coords_array, float)
    return [ring_tributary_lengths(idx[np.asarray(r)], edges, Xf) if len(r) else np.zeros(0) for r in prod._strip_ring_indices]


def twist_reads(prod, Uc, wskin):
    """Per-strip section rotation [rad] about the span, ``(eq, skin)``: same table, equal vs skin weights."""
    from aeroelast.solvers.bem.section_contour import ring_section_rotation

    table = prod._section_kinematics_table(Uc)
    eq = np.full(len(prod._strip_ring_indices), np.nan)
    sk = np.full(len(prod._strip_ring_indices), np.nan)
    for k, ring in enumerate(prod._strip_ring_indices):
        ring = np.asarray(ring)
        if len(ring) < 3:
            continue
        v = prod._section_rotation(Uc, ring, table)
        eq[k] = np.nan if v is None else v
        b, t = prod._ring_bending_rotation(ring, table)
        v = ring_section_rotation(prod._ref_coords[ring], Uc[ring], prod._span_dir, weights=wskin[k], bending=b, tangent=t)
        sk[k] = np.nan if v is None else v
    return eq, sk


def axis_reads(prod, Uc, kp_bd):
    """Per ring: displacement (x edge, y flap) of the BD reference-axis point from the affine in-plane fit, ring-mean for the span component."""
    X = np.asarray(prod._ref_coords, float)
    out = np.full((len(prod._strip_ring_indices), 3), np.nan)
    for k, ring in enumerate(prod._strip_ring_indices):
        ring = np.asarray(ring)
        if len(ring) < 4:
            continue
        z = float(X[ring, 2].mean())
        cen = X[ring, :2].mean(0)
        A = np.column_stack([X[ring, :2] - cen, np.ones(len(ring))])
        coef, *_ = np.linalg.lstsq(A, Uc[ring, :2], rcond=None)
        r0 = bp.ref_axis_mesh(kp_bd, z)[0]
        out[k, :2] = np.array([*(r0[:2] - cen), 1.0]) @ coef
        out[k, 2] = Uc[ring, 2].mean()
    return out


def metrics(name, u, prod, idx, tipset, normal, wskin, kp_bd, cone):
    U = np.column_stack([u[d::6] for d in range(3)])
    Uc = U[idx]
    ut = U[tipset].mean(0)
    eq, sk = twist_reads(prod, Uc, wskin)
    z = np.array([float(prod._ref_coords[np.asarray(r), 2].mean()) for r in prod._strip_ring_indices])
    d = np.rad2deg
    last = lambda a: float(d(a[-1]))  # noqa: E731
    out = {"name": name, "tip_flap_m": float(ut @ normal), "tip_edge_m": float(ut[0]), "tip_axial_m": float(ut[2]),
           "tip_twist_eq_deg": last(eq), "tip_twist_skin_deg": last(sk),
           "profile": {"z": z.tolist(), "eq_deg": d(eq).tolist(), "skin_deg": d(sk).tolist()}}
    if not cone:
        ax = axis_reads(prod, Uc, kp_bd)
        out["tip_flap_axis_m"], out["tip_edge_axis_m"] = float(ax[-1, 1]), float(ax[-1, 0])
        out["profile"]["flap_axis_m"], out["profile"]["edge_axis_m"] = ax[:, 1].tolist(), ax[:, 0].tolist()
    return out


def bem_sens(prod, u_total, idx, wskin, scales=(0.0, 0.5, 0.8, 1.0, 1.25)):
    """Production BEM thrust/torque/power: rigid, elastic twist scaled (eq and skin read), edge (x) and flap (y) displacement scaled in the radius feedback."""
    Uc = np.column_stack([u_total[d::6] for d in range(3)])[idx]
    c.enable_feedback(prod)
    eq, sk = twist_reads(prod, Uc, wskin)
    tw_ref, r_ref = prod._ref_twist, prod._ref_r
    rigid = c.bem_eval(prod, r_ref, tw_ref)
    out = {"rigid": rigid}
    for nm, th in (("eq", eq), ("skin", sk)):
        tw_def = c.twist_to_bem(prod, th)
        for s in scales:
            out[f"twist_{nm}_x{s:g}"] = c.bem_eval(prod, r_ref, tw_ref + s * (tw_def - tw_ref))
    tw_def_eq = c.twist_to_bem(prod, eq)
    for ax, nm in ((0, "edge"), (1, "flap")):
        for s in (0.0, 0.8, 1.0, 1.25):
            U2 = Uc.copy()
            U2[:, ax] *= s
            r_def, _ = prod._compute_deformed_geometry(U2)
            out[f"radius_{nm}_x{s:g}"] = c.bem_eval(prod, r_def, tw_ref)
    out["rel_to_rigid"] = {k: {m: v[m] / rigid[m] - 1.0 for m in rigid} for k, v in out.items() if k != "rigid" and not k.startswith("rel")}
    return out


def main():
    c.CHORD_DIVISIONS = float(sys.argv[1])  # D.build_shell reads it
    precone = float(sys.argv[2])
    out_path, loads_path = Path(sys.argv[3]), Path(sys.argv[4])
    cone = precone != 0.0
    t0 = time.time()
    stamp = lambda msg: print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)  # noqa: E731
    logging.getLogger().setLevel(logging.ERROR)
    import aeroelast
    from aeroelast.cli.run_bem_fsi import _build_mesh
    from tests.support.v2_blade import mesh_identity

    stamp(f"aeroelast.__file__ = {aeroelast.__file__}")
    mesh, props, asm, span, normal = D.build_shell(precone if cone else 0.0)
    ident = mesh_identity(mesh)
    stamp(f"shell mesh identity: {ident}; nodes {mesh.node_count}; chord_divisions {c.CHORD_DIVISIONS}")
    cfg = bp.production_cfg()
    cfg["bem"]["cone_structure"] = bool(cone)
    cfg["mesh"]["generator"]["params"]["chord_divisions"] = int(c.CHORD_DIVISIONS)  # the config builds its own coupling mesh: same N as the shell mesh
    cmesh, viz, ep_avail = _build_mesh(cfg, bp.FLUID_YAML)
    prod = c.make_participant(cfg, cmesh, viz, None)
    idx = c.coupling_index(prod, mesh)
    ep = ep_avail or c.restrict_props(props, cmesh)
    prod_wf = c.make_participant(cfg, cmesh, viz, ep)
    wskin = ring_weights(prod, mesh, idx)
    nz = [(len(r), int((w > 0).sum()), float(w.sum())) for r, w in zip(prod._strip_ring_indices, wskin) if len(r)]
    dmax = float("nan")
    try:  # the same weights on the coupling mesh's own edges (no web elements there): must agree
        from aeroelast.solvers.bem.force_projection import mesh_corner_edges
        from aeroelast.solvers.bem.section_contour import ring_tributary_lengths

        ec = mesh_corner_edges(cmesh)
        Xc = np.asarray(prod._ref_coords, float)
        dmax = max(float(np.abs(ring_tributary_lengths(np.asarray(r), ec, Xc) - w).max()) for r, w in zip(prod._strip_ring_indices, wskin) if len(r))
    except Exception as e:  # noqa: BLE001
        stamp(f"coupling-mesh skin-weight cross-check not available: {type(e).__name__}: {e}")
    stamp(f"coupling mesh {len(cmesh.nodes)} nodes, strips {len(prod._strip_ring_indices)}; skin weights full-mesh vs coupling-mesh edges max diff {dmax:.3e} m; "
          f"rings with zero-weight nodes: {sum(1 for n, m, _ in nz if m < n)} of {len(nz)}; skin length per ring {min(t for *_, t in nz):.2f}..{max(t for *_, t in nz):.2f} m")

    f_mn_c, _ = c.mean_load(prod)
    f_wf_c, _ = c.mean_load(prod_wf)
    old = REPO / f"logs/l3v2/p7k66/loads_{'pm4' if cone else 'p0'}.npz"
    if old.exists() and c.CHORD_DIVISIONS == 20.0:
        z = np.load(old)
        stamp(f"production load vs T66 ({old.name}): max |dF| {np.abs(c.to_full(f_mn_c, idx, mesh.node_count) - z['f_prod']).max():.3e} N")
    X = np.asarray(mesh.coords_array, float)
    n_full = mesh.node_count

    def vec(f_c):
        f3 = c.to_full(f_c, idx, n_full)
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::6] = f3[:, d]
        return f

    loads = {"mn": vec(f_mn_c), "wf": vec(f_wf_c)}
    np.savez(loads_path, X=X, f_prod=c.to_full(f_mn_c, idx, n_full), f_wf=c.to_full(f_wf_c, idx, n_full), idx=idx)
    f_cf = np.asarray(asm.assemble_centrifugal_load(bp.OMEGA, bp.AXIS, D.HUB))
    tipset = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]

    K, Kg, Ksp, free = S.stiffness_pieces(asm, mesh, bp.OMEGA, float(bp.tp.HUB_RADIUS))
    stamp(f"stiffness pieces assembled; free dofs {len(free)}")
    doc = {"precone_deg": precone, "cone_structure": cone, "mesh_identity": str(ident), "revision": "frozen snapshot 88a1771 (src only, == 2c248d1 src); working tree " + tp.revision(REPO), "aeroelast_file": aeroelast.__file__,
           "jobid": os.environ.get("SLURM_JOB_ID"), "n_coupling_nodes": len(cmesh.nodes), "n_nodes": int(n_full), "chord_divisions": c.CHORD_DIVISIONS,
           "skin_weight_check_max_diff_m": dmax, "solves": {}}
    mats = {"K0": (K, ("mn", "wf")), "K2": ((K + Kg + Ksp).tocsr(), ("mn", "wf", "cf"))}
    sols = {}
    for kn, (mat, rhs) in mats.items():
        st = S.Static(asm, mat, free)
        stamp(f"{kn} factorised")
        for rn in rhs:
            u = st.solve(f_cf if rn == "cf" else loads[rn])
            sols[(kn, rn)] = u
            m = metrics(f"{kn}/{rn}", u, prod, idx, tipset, normal, wskin, kp_bd, cone)
            doc["solves"][f"{kn}/{rn}"] = m
            stamp(f"{kn}/{rn}: flap {m['tip_flap_m']:.5f} edge {m['tip_edge_m']:.5f} twist eq {m['tip_twist_eq_deg']:+.4f} skin {m['tip_twist_skin_deg']:+.4f}"
                  + (f" | axis flap {m['tip_flap_axis_m']:.5f} edge {m['tip_edge_axis_m']:.5f}" if not cone else ""))
        del st
    for rn in ("mn", "wf"):
        u_tot = sols[("K2", rn)] + sols[("K2", "cf")]
        doc["solves"][f"K2/total_{rn}"] = metrics(f"K2/total_{rn}", u_tot, prod, idx, tipset, normal, wskin, kp_bd, cone)
        doc[f"bem_sensitivity_total_{rn}"] = bem_sens(prod, u_tot, idx, wskin)
    doc["elapsed_s"] = time.time() - t0
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc) + "\n")
    stamp(f"written {out_path}")


if __name__ == "__main__":
    main()
