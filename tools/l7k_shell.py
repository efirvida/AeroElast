"""T66 / S43 shell side: one precone (0 = straight shell, -4 = coned shell, cone_structure on), the production rated load of L106.

Same configuration as ``tools/l7d_run.py`` (N20 AR 1 gmsh chord-scaled mid-surface via ``tests.support.v2_blade``, rated 7.56 rpm
about +y through (0, 0, -3.97), gravity off, production BEM load, 36-azimuth mean, S40 frame), but with the stiffness assembled in
its three pieces and the load realised and split so that each term of the gap to LINEARISED BeamDyn can be measured:

* stiffness K0 = K (non-rotating), K1 = K + K_G, K2 = K + K_G + K_SP (= ``bp.rotating_keff``, the production K_eff);
* loads: ``mn`` the production min-norm realisation, ``wf`` the wall-flow realisation (property map handed to the projector),
  ``cf`` the centrifugal load, and the min-norm load split into ``F`` (strip force at the strip centroid), ``arm`` (couple
  ``-ac_offset x F``, the aerodynamic-centre arm), ``Mp`` (aerodynamic pitching moment about the global span, as in HEAD) and
  ``dMp`` (the change if Mp acted about the local undeformed tangent instead): F + arm + Mp reproduces ``mn`` (checked);
* tip end-load probes on K0 (precone 0 only): unit tip force along flap / edge and a tip torque, applied at the BD reference-axis
  point of the tip through the same min-norm rule, to compare the 3x3 tip compliance with BeamDyn's at ``omega = 0``;
* twist read three ways at every strip ring and at the tip: the production estimator (HEAD, pre-T65 ``_section_rotation``),
  the mean nodal rotation DOF about the local undeformed tangent, and the small-rotation rigid fit of the ring nodes in 3D
  (``u_i = d + phi x X_i``; ``phi . t``), neither of which uses the affine ring fit.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l7k_shell.py <0|-4> <out.json> <loads.npz>
"""
from __future__ import annotations

import json
import logging
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
os.environ["V2_BLADE_CHORD_DIVISIONS"] = "20"

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7a_common as c  # noqa: E402
import l7d_run as D  # noqa: E402
import twist_p1 as tp  # noqa: E402

bp = c.bp
REPO = c.REPO
HUB = D.HUB


class Static:
    """K_red factorised once (MUMPS LU), many right-hand sides (the ``run_s5_oneway.solve_static`` recipe with a kept KSP)."""

    def __init__(self, asm, K_csr, free):
        from petsc4py import PETSc

        self.n, self.free = asm.dofs_count, free
        coo = K_csr.tocoo()
        Kp = asm._coo_to_petsc(np.asarray(coo.row, dtype=np.int64), np.asarray(coo.col, dtype=np.int64), np.asarray(coo.data, dtype=np.float64))
        is_free = PETSc.IS().createGeneral(free.astype(PETSc.IntType), comm=asm.comm)
        self.Kred = Kp.createSubMatrix(is_free, is_free)
        self.ksp = PETSc.KSP().create(asm.comm)
        self.ksp.setOperators(self.Kred)
        self.ksp.setType("preonly")
        pc = self.ksp.getPC()
        pc.setType("lu")
        pc.setFactorSolverType("mumps")
        self.ksp.setFromOptions()
        self.PETSc = PETSc

    def solve(self, f):
        u_red = self.PETSc.Vec().createSeq(len(self.free), comm=self.Kred.getComm())
        f_red = self.PETSc.Vec().createSeq(len(self.free), comm=self.Kred.getComm())
        f_red.setArray(np.asarray(f)[self.free])
        self.ksp.solve(f_red, u_red)
        u = np.zeros(self.n)
        u[self.free] = u_red.getArray()
        return u


def stiffness_pieces(asm, mesh, omega, hub):
    """``(K, Kg, Ksp, free)`` exactly as ``bp.rotating_keff`` builds them (copied; its sum is the production K_eff)."""
    from scipy.sparse import coo_matrix, csr_matrix

    n_dof, dpn = asm.dofs_count, asm.dofs_per_node
    r, cc, v = asm._rust.assemble_k()
    K = coo_matrix((np.asarray(v), (np.asarray(r), np.asarray(cc))), shape=(n_dof, n_dof)).tocsr()
    root = {mesh.node_id_to_index[n] for n in mesh.get_node_set("RootNodes").node_ids}
    free = np.array(sorted(set(range(n_dof)) - {i * dpn + d for i in root for d in range(dpn)}), dtype=np.int64)
    kg = asm.assemble_geometric_stiffness(omega=omega, rotation_axis=bp.AXIS, rotation_center=np.array([0.0, 0.0, -hub]), free_dofs=free)
    ai, aj, av = kg.getValuesCSR()
    Kg = csr_matrix((av, aj, ai), shape=(n_dof, n_dof))
    mr, _, mv = asm._rust.assemble_m()
    nodal_m = np.zeros(mesh.node_count)
    for row, val in zip(np.asarray(mr), np.asarray(mv), strict=True):
        if row % dpn < 3:
            nodal_m[row // dpn] += val / 3.0
    blk = -omega**2 * (np.eye(3) - np.outer(bp.AXIS, bp.AXIS))
    idx = np.arange(mesh.node_count) * dpn
    rows = np.concatenate([idx + a for a in range(3) for b in range(3)])
    cols = np.concatenate([idx + b for a in range(3) for b in range(3)])
    vals = np.concatenate([nodal_m * blk[a, b] for a in range(3) for b in range(3)])
    Ksp = coo_matrix((vals, (rows, cols)), shape=(n_dof, n_dof)).tocsr()
    return K, Kg, Ksp, free


def min_norm(offsets, F, M):
    """Minimum-norm nodal forces with sum f = F and sum d x f = M (``ForceProjector._distribute`` for any node set)."""
    n = len(offsets)
    A = np.zeros((6, 3 * n))
    for j in range(n):
        cj = 3 * j
        A[0, cj] = A[1, cj + 1] = A[2, cj + 2] = 1.0
        dx, dy, dz = offsets[j]
        A[3, cj + 1] += -dz; A[3, cj + 2] += dy
        A[4, cj] += dz; A[4, cj + 2] += -dx
        A[5, cj] += -dy; A[5, cj + 1] += dx
    lam = np.linalg.lstsq(A @ A.T, np.concatenate([F, M]), rcond=None)[0]
    return (A.T @ lam).reshape(n, 3)


def load_split(prod, results):
    """Azimuth-mean nodal loads on the coupling nodes split into F, arm, Mp, dMp (see the module docstring)."""
    from aeroelast.solvers.bem.force_projection import ForceProjector as FP

    pj = prod._projector
    n = len(prod._ref_coords)
    out = {k: np.zeros((n, 3)) for k in ("F", "arm", "Mp", "dMp")}
    span, n0, tdir = pj._span_dir, pj._rotor_normal_dir, pj._rotor_tangential_dir
    for res in results:
        dr = pj.strip_widths(res)
        for k, strip in enumerate(pj._strips):
            if len(strip.node_indices) == 0:
                continue
            Fs = float(res.Np[k]) * dr[k] * pj._strip_load_normal(k) + float(res.Tp[k]) * dr[k] * tdir
            sgn = -pj._strip_moment_axis_sign[k]
            mp = float(res.Mp[k]) * dr[k] if res.Mp is not None else 0.0
            a = float(pj._strip_prebend_cone[k])
            t_loc = np.cos(a) * span + np.sin(a) * n0
            z3 = np.zeros(3)
            out["F"][strip.node_indices] += FP._distribute(strip, Fs, z3) / len(results)
            out["arm"][strip.node_indices] += FP._distribute(strip, z3, -np.cross(pj._strip_ac_offsets[k], Fs)) / len(results)
            out["Mp"][strip.node_indices] += FP._distribute(strip, z3, mp * sgn * span) / len(results)
            out["dMp"][strip.node_indices] += FP._distribute(strip, z3, mp * sgn * (t_loc - span)) / len(results)
    return out


def local_tangents(prod):
    pj = prod._projector
    a = np.asarray(pj._strip_prebend_cone, float)
    return np.cos(a)[:, None] * pj._span_dir[None, :] + np.sin(a)[:, None] * pj._rotor_normal_dir[None, :]


def ring_reads(prod, mesh, idx, u_full, tang):
    """Per strip ring: z, production twist [rad], mean rotation DOF . t_k, 3D rigid-fit phi . t_k (all [rad], + about t_k)."""
    dpn = 6
    U = np.column_stack([u_full[d::dpn] for d in range(3)])
    TH = np.column_stack([u_full[3 + d::dpn] for d in range(3)])
    Uc, THc = U[idx], TH[idx]
    X = np.asarray(prod._ref_coords, float)
    z, pr, dof, rig = [], [], [], []
    for k, ring in enumerate(prod._strip_ring_indices):
        ring = np.asarray(ring)
        z.append(float(X[ring, 2].mean()))
        v = prod._section_rotation(Uc, ring)
        pr.append(np.nan if v is None else v)
        dof.append(float((THc[ring].mean(0)) @ tang[k]))
        if len(ring) < 4:
            rig.append(np.nan)
            continue
        d = X[ring] - X[ring].mean(0)
        A = np.zeros((3 * len(ring), 6))
        for j, dj in enumerate(d):
            A[3 * j:3 * j + 3, :3] = np.eye(3)
            A[3 * j:3 * j + 3, 3:] = np.array([[0, dj[2], -dj[1]], [-dj[2], 0, dj[0]], [dj[1], -dj[0], 0]])  # u = D + phi x d = D - [d]x phi
        sol = np.linalg.lstsq(A, Uc[ring].reshape(-1), rcond=None)[0]
        rig.append(float(sol[3:] @ tang[k]))
    return np.array(z), np.array(pr), np.array(dof), np.array(rig)


def metrics(name, u, prod, mesh, idx, span, normal, tang, tipset):
    dpn = 6
    U = np.column_stack([u[d::dpn] for d in range(3)])
    TH = np.column_stack([u[3 + d::dpn] for d in range(3)])
    ut = U[tipset].mean(0)
    z, pr, dof, rig = ring_reads(prod, mesh, idx, u, tang)
    k = len(z) - 1
    while np.isnan(pr[k]) and k > 0:
        k -= 1
    d = np.rad2deg
    return {"name": name, "tip_flap_m": float(ut @ normal), "tip_edge_m": float(ut[0]), "tip_axial_m": float(ut @ span),
            "tip_twist_prod_deg": float(d(pr[-1])), "tip_twist_prod_lastvalid_deg": float(d(pr[k])), "tip_twist_dof_local_deg": float(d(dof[-1])),
            "tip_twist_dof_span_tipnodes_deg": float(d(TH[tipset].mean(0) @ span)),
            "tip_twist_dof_local_tipnodes_deg": float(d(TH[tipset].mean(0) @ tang[-1])), "tip_twist_rigid3d_deg": float(d(rig[-1])),
            "profile": {"z": z.tolist(), "prod_deg": d(pr).tolist(), "dof_local_deg": d(dof).tolist(), "rigid3d_deg": d(rig).tolist()}}


def bem_sensitivity(prod, u_total, idx, scales=(0.0, 0.8, 1.0, 1.25)):
    """Thrust/torque/power of the production BEM, rigid and with the elastic twist of ``u_total`` scaled (twist-only feedback)."""
    Uc = np.column_stack([u_total[d::6] for d in range(3)])[idx]
    c.enable_feedback(prod)
    th = c.production_twist(prod, Uc)
    tw_ref = prod._ref_twist
    tw_def = c.twist_to_bem(prod, th)
    rigid = c.bem_eval(prod, prod._ref_r, tw_ref)
    out = {"rigid": rigid}
    for s in scales:
        out[f"twist_x{s:g}"] = c.bem_eval(prod, prod._ref_r, tw_ref + s * (tw_def - tw_ref))
    out["rel_to_rigid"] = {k: {m: v[m] / rigid[m] - 1.0 for m in rigid} for k, v in out.items() if k.startswith("twist")}
    return out


def main():
    precone = float(sys.argv[1])
    out_path, loads_path = Path(sys.argv[2]), Path(sys.argv[3])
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
    stamp(f"shell mesh identity: {ident}; nodes {mesh.node_count}; span {np.round(span, 5).tolist()} normal {np.round(normal, 5).tolist()}")
    cfg = bp.production_cfg()
    cfg["bem"]["cone_structure"] = bool(cone)
    cmesh, viz, ep_avail = _build_mesh(cfg, bp.FLUID_YAML)
    prod = c.make_participant(cfg, cmesh, viz, None)
    idx = c.coupling_index(prod, mesh)
    assert np.allclose(prod._span_dir, span, atol=1e-15)
    ep = ep_avail or c.restrict_props(props, cmesh)
    prod_wf = c.make_participant(cfg, cmesh, viz, ep)
    stamp(f"coupling mesh {len(cmesh.nodes)} nodes, strips {len(prod._strip_ring_indices)}; cfg chord_divisions {c.CHORD_DIVISIONS}")

    f_mn_c, res_mn = c.mean_load(prod)
    f_wf_c, res_wf = c.mean_load(prod_wf)
    split = load_split(prod, res_mn)
    chk = np.abs(split["F"] + split["arm"] + split["Mp"] - f_mn_c).max() / np.abs(f_mn_c).max()
    stamp(f"loads: mn {f_mn_c.sum(0).round(1).tolist()} wf {f_wf_c.sum(0).round(1).tolist()}; split F+arm+Mp vs mn max rel {chk:.3e}")
    X = np.asarray(mesh.coords_array, float)
    n_full = mesh.node_count

    def full3(f_c):
        return c.to_full(f_c, idx, n_full)

    def vec(f3):
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::6] = f3[:, d]
        return f

    f_cf = np.asarray(asm.assemble_centrifugal_load(bp.OMEGA, bp.AXIS, HUB))
    loads3 = {"mn": full3(f_mn_c), "wf": full3(f_wf_c), **{k: full3(v) for k, v in split.items()}}
    loads = {k: vec(v) for k, v in loads3.items()}
    np.savez(loads_path, X=X, f_prod=loads3["mn"], f_wf=loads3["wf"], f_F=loads3["F"], f_arm=loads3["arm"], f_Mp=loads3["Mp"], f_dMp=loads3["dMp"], idx=idx)
    stamp(f"loads saved {loads_path}")

    tang = local_tangents(prod)
    tipset = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    z_tip = float(X[tipset, 2].mean())

    # tip end-load probes (precone 0 only): F at the BD reference-axis point of the tip, through the min-norm rule on the TipNodes
    probes = {}
    if not cone:
        kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
        r0 = bp.ref_axis_mesh(kp_bd, z_tip)[0]
        d_tip = X[tipset] - r0
        for nm, F, M in (("F_flap", [0, 1e4, 0], [0, 0, 0]), ("F_edge", [1e4, 0, 0], [0, 0, 0]), ("M_z", [0, 0, 0], [0, 0, 1e5])):
            f3 = np.zeros((n_full, 3))
            f3[tipset] = min_norm(d_tip, np.array(F, float), np.array(M, float))
            probes[nm] = vec(f3)
        stamp(f"tip probes built at r0 = {np.round(r0, 4).tolist()} ({len(tipset)} tip nodes, z {z_tip:.3f})")

    omega = bp.OMEGA
    K, Kg, Ksp, free = stiffness_pieces(asm, mesh, omega, float(bp.tp.HUB_RADIUS))
    stamp(f"stiffness pieces assembled; free dofs {len(free)}")
    doc = {"precone_deg": precone, "cone_structure": cone, "mesh_identity": str(ident), "revision": tp.revision(REPO), "aeroelast_file": aeroelast.__file__,
           "jobid": os.environ.get("SLURM_JOB_ID"), "n_coupling_nodes": len(cmesh.nodes), "n_nodes": int(n_full),
           "chord_divisions": c.CHORD_DIVISIONS, "span": span.tolist(), "normal": normal.tolist(), "z_tip": z_tip,
           "loads_resultant_N": {k: v.sum(0).tolist() for k, v in loads3.items()}, "split_check_max_rel": float(chk),
           "wf_vs_mn_resultant_N": (f_wf_c.sum(0) - f_mn_c.sum(0)).tolist(), "solves": {}}
    rhs = {"K0": ["mn", "wf"] + (list(probes) if probes else []), "K1": ["mn"], "K2": ["mn", "wf", "cf", "F", "arm", "Mp", "dMp"]}
    mats = {"K0": K, "K1": (K + Kg).tocsr(), "K2": (K + Kg + Ksp).tocsr()}
    sols = {}
    for kn in ("K0", "K1", "K2"):
        st = Static(asm, mats[kn], free)
        stamp(f"{kn} factorised")
        for rn in rhs[kn]:
            f = f_cf if rn == "cf" else probes[rn] if rn in probes else loads[rn]
            u = st.solve(f)
            sols[(kn, rn)] = u
            m = metrics(f"{kn}/{rn}", u, prod, mesh, idx, span, normal, tang, tipset)
            doc["solves"][f"{kn}/{rn}"] = m
            stamp(f"{kn}/{rn}: flap {m['tip_flap_m']:.5f} edge {m['tip_edge_m']:.5f} twist prod {m['tip_twist_prod_deg']:+.4f} dof {m['tip_twist_dof_local_deg']:+.4f} "
                  f"rigid3d {m['tip_twist_rigid3d_deg']:+.4f} deg")
        del st
    u_tot = sols[("K2", "mn")] + sols[("K2", "cf")]
    doc["solves"]["K2/total_mn"] = metrics("K2/total_mn", u_tot, prod, mesh, idx, span, normal, tang, tipset)
    doc["solves"]["K2/total_wf"] = metrics("K2/total_wf", sols[("K2", "wf")] + sols[("K2", "cf")], prod, mesh, idx, span, normal, tang, tipset)
    doc["bem_twist_sensitivity_total_mn"] = bem_sensitivity(prod, u_tot, idx)
    doc["elapsed_s"] = time.time() - t0
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc) + "\n")
    stamp(f"written {out_path}")


if __name__ == "__main__":
    main()
