"""T21 replay (odd/tasks/l5-two-way.md T21, S9): re-integrate the T18 r1 rotor stepper from a saved snapshot and swap K_G at the rebuild step.

usage (through scripts/aeroenv.sh, PYTHONPATH = the frozen T17 snapshot src of the T18 runs):
    python tools/diag_kg_rebuild_replay.py <case/solid.yaml> <workdir> <run_dir> <out.json> \
        --t-start 12 --t-swap 13.91 --t-end 14.5 --variants none,ubar:13.91,ubar:13.91*0.5 [--eta-k 7.9457e-3 --eta-m 0.11109]

The stepper is rebuilt the way crates/aeroelast-solvers/src/petsc/elasticity/dynamic_newmark.rs builds it (beta 1/4, gamma 1/2, dt 0.01):
    K_eff = A + a0 M_l + a1 (C + G),  A = K + K_G + K_SP,  C = eta_k A + eta_m M_l   (C is rebuilt from the CURRENT A, refresh_damping_values),
    rhs   = f + M_l (a0 u + a2 v + a3 a) + (C + G)(a1 u + a4 v + a5 a),
with M_l the signed row-sum lumped mass, G the Coriolis matrix 2 m Omega~ of build_coriolis_matrix (rotor_physics.rs:531) and f = f_aero + f_cf(X0)
held CONSTANT over the replay (one-way run: the aerodynamic load does not depend on the structure; checked as the dynamic residual of the snapshot).
Start state (u, v, a) = results/<t_start>/state.npz of the run; f_aero = F_AERO of results/<t_start>/fields.vtu.  The K_G before the swap is K_G(X0)
(the run's earlier rebuilds changed ||K_G||_F by < 0.5 %); at t_swap the variants install K_G(X0 + u_state) from a displacement state of
tools/diag_kg_rebuild.py (``ubar:<t>``, ``raw:<t>``, ``x0``, ``none`` = no swap, control), exactly the Rust path (diag_kg_rebuild.py docstring).
Per step the script records max |v|, max |a|, max |u| (translations, nodes) to compare with results/structural_report.csv of the run.
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "logs" / "l5_twoway" / "t15" / "diag"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import diag_keff as DK  # noqa: E402
import diag_kg_rebuild as KR  # noqa: E402


def main() -> int:  # noqa: PLR0915
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("solid_yaml", type=Path)
    ap.add_argument("workdir", type=Path)
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--t-start", type=float, required=True)
    ap.add_argument("--t-swap", type=float, required=True)
    ap.add_argument("--t-end", type=float, required=True)
    ap.add_argument("--variants", required=True, help="comma list of K_G states installed at t_swap: none | x0 | ubar:<t> | raw:<t>, each optionally *<scale>")
    ap.add_argument("--last-good", type=float, default=20.0)
    ap.add_argument("--eta-k", type=float, default=7.9457e-3)
    ap.add_argument("--eta-m", type=float, default=0.11109)
    ap.add_argument("--dt", type=float, default=0.01)
    ap.add_argument("--force", choices=("aero+cfprod", "aero+cf", "total_vtu"), default="aero+cfprod",
                    help="aero+cfprod: F_AERO + rotor_physics::compute_centrifugal_force(X0, nodal masses) = the loop's f_ext (rotor_fsi.rs:932); aero+cf: with the per-area prestress load; total_vtu: F_TOTAL of the vtu")
    ap.add_argument("--kg-prev", default="x0", help="K_G state in force before the swap: x0 | ubar:<t> | raw:<t> (each optionally *<scale>); the run's last rebuild before t_swap")
    ap.add_argument("--static", action="store_true", help="after the setup solve the STATIC equilibrium A u = f (no inertia) for every variant K_G (t-start force) and stop; PD states only")
    ap.add_argument("--residual-only", action="store_true", help="print the snapshot dynamic residual of every force option and stop")
    a = ap.parse_args()
    logging.getLogger().setLevel(logging.WARNING)

    import aeroelast  # noqa: PLC0415
    import meshio  # noqa: PLC0415
    from aeroelast.solvers.fsi.runner import FSIRunner  # noqa: PLC0415
    from petsc4py import PETSc  # noqa: PLC0415

    DK.stamp(f"aeroelast from {aeroelast.__file__}; replay {a.t_start} -> {a.t_end} s, swap at {a.t_swap}, variants {a.variants}")
    a.workdir.mkdir(parents=True, exist_ok=True)
    runner = FSIRunner(str(a.solid_yaml), working_dir=str(a.workdir))
    mesh = runner._setup_mesh()
    runner.mesh = mesh
    runner._material = runner._create_material()
    runner.solver = runner._create_solver(runner._build_model_config())
    runner._apply_boundary_conditions()
    s = runner.solver
    s._damping_enabled = False
    omega = float(s._resolve_restart_omega_state(None, float(s.solver_params.get("start_time", 0.0)))["assembly_omega"])
    (K_p, M_p), bc, KG_p = s._assemble_system_matrices(omega)
    free = np.asarray(bc.free_dofs, dtype=np.int64)
    n_full = K_p.getSize()[0]
    dpn = s.domain.dofs_per_node
    n_nodes = n_full // dpn
    K, M, KG0 = DK.to_csr(K_p), DK.to_csr(M_p), DK.to_csr(KG_p)
    rust = s.domain._rust
    axis = np.asarray(s._coord_transforms.axis, float)
    center = np.asarray(s._coord_transforms.center, float)
    X0 = np.asarray(mesh.coords_array, float)
    DK.stamp(f"assembled; n_free {len(free)}")

    m_abs = np.asarray(abs(M).sum(axis=1)).ravel()
    P = np.eye(3) - np.outer(axis, axis)
    rows, cols, vals = [], [], []
    for a_ in range(3):
        for b_ in range(3):
            if P[a_, b_] != 0.0:
                r = np.arange(n_nodes) * dpn + a_
                rows.append(r)
                cols.append(np.arange(n_nodes) * dpn + b_)
                vals.append(-(omega**2) * m_abs[r] * P[a_, b_])
    KSP = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n_full, n_full))
    sub = lambda X: X[free][:, free].tocsr()  # noqa: E731
    Kf, KGf0, KSPf, Mf = sub(K), sub(KG0), sub(KSP), sub(M)
    m_lump = np.asarray(Mf.sum(axis=1)).ravel()
    Ml = sp.diags(m_lump).tocsr()

    # Coriolis (rotor_physics.rs:531): node mass = first translational row sum of the consistent M (rotor._per_node_translational_masses)
    m_node = np.asarray(M.sum(axis=1)).ravel()[0::dpn][:n_nodes]
    wv = omega * axis
    blk = np.array([[0.0, -wv[2], wv[1]], [wv[2], 0.0, -wv[0]], [-wv[1], wv[0], 0.0]])
    gr, gc, gv = [], [], []
    for i in range(3):
        for j in range(3):
            if blk[i, j] != 0.0:
                gr.append(np.arange(n_nodes) * dpn + i)
                gc.append(np.arange(n_nodes) * dpn + j)
                gv.append(2.0 * m_node * blk[i, j])
    Gf = sub(sp.csr_matrix((np.concatenate(gv), (np.concatenate(gr), np.concatenate(gc))), shape=(n_full, n_full)))

    # prestress and K_G(X0 + u) exactly as diag_kg_rebuild.py
    Kp = DK.petsc_aij(Kf)
    ksp0 = PETSc.KSP().create(PETSc.COMM_SELF)
    ksp0.setOperators(Kp)
    ksp0.setType("preonly")
    ksp0.getPC().setType("lu")
    ksp0.getPC().setFactorSolverType("mumps")
    ksp0.setUp()
    f_cf_full = np.asarray(rust.centrifugal_load(omega, axis.tolist(), center.tolist(), np.asarray(rust.mass_per_area(), float)), float)
    b0, x0v = Kp.createVecRight(), Kp.createVecRight()
    b0.setArray(f_cf_full[free])
    ksp0.solve(b0, x0v)
    u_pre = np.zeros(n_full)
    u_pre[free] = np.array(x0v.getArray(), float)
    sigma = np.asarray(rust.compute_prestress_field(u_pre), float)
    ksp0.destroy()

    def kg_free(u_full):
        if u_full is not None:
            rust.update_node_coordinates(X0 + u_full.reshape(-1, dpn)[:, :3])
        r, c, v = rust.assemble_geometric_k(sigma)
        if u_full is not None:
            rust.update_node_coordinates(X0)
        return sub(sp.coo_matrix((np.asarray(v, float), (np.asarray(r), np.asarray(c))), shape=(n_full, n_full)).tocsr())

    KGx0 = kg_free(None)
    DK.stamp(f"K_G(X0) vs production: rel diff {np.sqrt(((KGx0 - KGf0).multiply(KGx0 - KGf0)).sum()) / np.sqrt(KGf0.multiply(KGf0).sum()):.2e}")

    # start state and force
    t0 = a.t_start
    tag = str(int(t0)) if float(t0).is_integer() else str(t0)
    with np.load(a.run_dir / "results" / tag / "state.npz") as z:
        u, v, acc = np.array(z["u_red"], float), np.array(z["v_red"], float), np.array(z["a_red"], float)
        step0 = int(z["time_step"]) if "time_step" in z.files else int(round(t0 / a.dt))
        t_state = float(z["t"])
    DK.stamp(f"snapshot t={t_state:.4f} step {step0}: max|u_red| {np.abs(u).max():.4e} max|v_red| {np.abs(v).max():.4e} max|a_red| {np.abs(acc).max():.4e}")
    vtu = meshio.read(str(a.run_dir / "results" / tag / "fields.vtu"))
    f_aero_full = np.zeros(n_full)
    f_aero_full.reshape(-1, dpn)[:, :3] = vtu.point_data["F_AERO"]
    f_tot_full = np.zeros(n_full)
    f_tot_full.reshape(-1, dpn)[:, :3] = vtu.point_data["F_TOTAL"]
    # the loop's centrifugal load: rotor_physics.rs:171 compute_centrifugal_force(X0, nodal masses, axis, center, omega) on the translations
    r_ = X0 - center
    r_perp = r_ - np.outer(r_ @ axis, axis)
    f_cfprod_full = np.zeros(n_full)
    f_cfprod_full.reshape(-1, dpn)[:, :3] = (m_node * omega**2)[:, None] * r_perp
    forces = {"aero+cfprod": (f_aero_full + f_cfprod_full)[free], "aero+cf": (f_aero_full + f_cf_full)[free], "total_vtu": f_tot_full[free]}
    f = forces[a.force]

    sym_ = lambda X: ((X + X.T) * 0.5).tocsr()  # noqa: E731

    def trans_nodes(vec_red):
        full = np.zeros(n_full)
        full[free] = vec_red
        return full.reshape(-1, dpn)[:, :3]

    bt, gm, dt = 0.25, 0.5, a.dt
    a0, a1, a2, a3, a4, a5 = 1 / (bt * dt * dt), gm / (bt * dt), 1 / (bt * dt), 1 / (2 * bt) - 1, gm / bt - 1, dt * (gm / (2 * bt) - 1)
    a6, a7 = dt * (1 - gm), gm * dt

    class Op:
        def __init__(self, KG):
            self.A = (Kf + KG + KSPf).tocsr()
            self.C = (a.eta_k * self.A + a.eta_m * Ml).tocsr()
            self.CG = (self.C + Gf).tocsr()
            Keff = (self.A + a0 * Ml + a1 * self.CG).tocsr()
            self.Kp = DK.petsc_aij(Keff)
            self.ksp = PETSc.KSP().create(PETSc.COMM_SELF)
            self.ksp.setOperators(self.Kp)
            self.ksp.setType("preonly")
            pc = self.ksp.getPC()
            pc.setType("lu")
            pc.setFactorSolverType("mumps")
            self.ksp.setUp()
            self.b, self.x = self.Kp.createVecRight(), self.Kp.createVecRight()

        def step(self, st):
            u_, v_, a_ = st
            self.b.setArray(f + m_lump * (a0 * u_ + a2 * v_ + a3 * a_) + self.CG @ (a1 * u_ + a4 * v_ + a5 * a_))
            self.ksp.solve(self.b, self.x)
            un = np.array(self.x.getArray(), float)
            an = a0 * (un - u_) - a2 * v_ - a3 * a_
            vn = v_ + a6 * a_ + a7 * an
            return un, vn, an

        def residual(self, st):
            u_, v_, a_ = st
            return f - (m_lump * a_ + self.CG @ v_ + self.A @ u_)

        def free(self):
            self.ksp.destroy()
            self.Kp.destroy()

    def rec_of(st, k):
        u_, v_, a_ = st
        vn = np.linalg.norm(trans_nodes(v_), axis=1)
        an = np.linalg.norm(trans_nodes(a_), axis=1)
        un = np.linalg.norm(trans_nodes(u_), axis=1)
        return {"step": k, "t": round(k * dt, 6), "max_u": float(un.max()), "max_v": float(vn.max()), "max_a": float(an.max()), "node_max_v": int(vn.argmax()),
                "node_max_u": int(un.argmax()), "u20_y": float(trans_nodes(u_)[20, 1])}

    # structural_report.csv of the run (record)
    record = {}
    with open(a.run_dir / "results" / "structural_report.csv") as fh:
        rd = csv.reader(fh)
        next(rd)
        for row in rd:
            record[int(row[1])] = {"max_u": float(row[2]), "max_v": float(row[8]), "max_a": float(row[9])}

    doc: dict = {"t_start": t0, "t_swap": a.t_swap, "t_end": a.t_end, "step0": step0, "eta_k": a.eta_k, "eta_m": a.eta_m, "force": a.force, "kg_prev": a.kg_prev, "omega": omega, "variants": {}}
    out: Path = a.out
    out.parent.mkdir(parents=True, exist_ok=True)

    # ---- pre-swap leg with K_G(X0) ----
    if a.kg_prev == "x0":
        KGprev = KGx0
    else:
        nm, _, sc = a.kg_prev.partition("*")
        kd, _, tt = nm.partition(":")
        urp = KR.load_snapshot(a.run_dir, float(tt)) if kd == "raw" else KR.ubar_at(a.run_dir, float(tt), omega, a.last_good)
        ufp = np.zeros(n_full)
        ufp[free] = (float(sc) if sc else 1.0) * urp
        KGprev = kg_free(ufp)
        doc["kg_prev"] = {"spec": a.kg_prev, "def_ratio": KR.def_ratio(ufp, X0, axis, center, dpn)}
    op0 = Op(KGprev)
    st = (u, v, acc)
    doc["snapshot_dynamic_residual"] = {}
    for fname, fv in forces.items():
        res = fv - (m_lump * acc + op0.CG @ v + op0.A @ u)
        doc["snapshot_dynamic_residual"][fname] = {"rel_to_f": float(np.linalg.norm(res) / np.linalg.norm(fv)), "rel_to_Au": float(np.linalg.norm(res) / np.linalg.norm(op0.A @ u)),
                                                    "max_abs_residual_over_max_abs_f": float(np.abs(res).max() / np.abs(fv).max())}
        DK.stamp(f"snapshot dynamic residual [{fname}] |f - (M a + (C+G) v + A u)| / |f| = {doc['snapshot_dynamic_residual'][fname]['rel_to_f']:.3e}; / |A u| = {doc['snapshot_dynamic_residual'][fname]['rel_to_Au']:.3e}")
    res_main = f - (m_lump * acc + op0.CG @ v + op0.A @ u)
    rfull = np.zeros(n_full)
    rfull[free] = res_main
    R6 = rfull.reshape(-1, dpn)
    node_res = np.linalg.norm(R6[:, :3], axis=1)
    top = np.argsort(-node_res)[:6]
    doc["snapshot_residual_breakdown"] = {"norm_translations": float(np.linalg.norm(R6[:, :3])), "norm_rotations": float(np.linalg.norm(R6[:, 3:])), "norm_f": float(np.linalg.norm(f)),
                                          "top_nodes": [{"node": int(i), "res_trans_norm": float(node_res[i]), "X0": X0[i].round(2).tolist()} for i in top]}
    DK.stamp(f"residual breakdown {json.dumps(doc['snapshot_residual_breakdown'])[:600]}")
    if a.static:
        doc["static"] = {}
        for spec in [t.strip() for t in a.variants.split(",") if t.strip()]:
            name, _, scale_s = spec.partition("*")
            scale = float(scale_s) if scale_s else 1.0
            kind, _, t_s = name.partition(":")
            if kind in ("none", "x0"):
                KGv = KGx0
            else:
                ur = KR.load_snapshot(a.run_dir, float(t_s)) if kind == "raw" else KR.ubar_at(a.run_dir, float(t_s), omega, a.last_good)
                uf = np.zeros(n_full)
                uf[free] = scale * ur
                KGv = kg_free(uf)
            Av = sym_((Kf + KGv + KSPf))
            inert = DK.inertia(Av)
            # static solve with the same MUMPS LU through a fresh KSP on A (preonly)
            Ap = DK.petsc_aij(Av)
            kq = PETSc.KSP().create(PETSc.COMM_SELF)
            kq.setOperators(Ap)
            kq.setType("preonly")
            kq.getPC().setType("lu")
            kq.getPC().setFactorSolverType("mumps")
            kq.setUp()
            bq, xq = Ap.createVecRight(), Ap.createVecRight()
            bq.setArray(f)
            kq.solve(bq, xq)
            us = np.array(xq.getArray(), float)
            full = np.zeros(n_full)
            full[free] = us
            U6 = full.reshape(-1, dpn)
            tr = np.linalg.norm(U6[:, :3], axis=1)
            rt = np.linalg.norm(U6[:, 3:], axis=1)
            band = (X0[:, 2] >= 112.0) & (X0[:, 2] <= 114.2)
            doc["static"][spec] = {"inertia_negative": inert["negative"], "tip_node20_u": U6[20, :3].round(3).tolist(), "max_translation": float(tr.max()), "node_max_translation": int(tr.argmax()),
                                   "max_rotation": float(rt.max()), "node_max_rotation": int(rt.argmax()), "z0_node_max_rotation": float(X0[rt.argmax(), 2]),
                                   "max_rotation_in_band_112_114.2": float(rt[band].max()), "max_translation_in_band_112_114.2": float(tr[band].max())}
            DK.stamp(f"[static {spec}] negative {inert['negative']}; {json.dumps(doc['static'][spec])}")
            kq.destroy()
        out.write_text(json.dumps(doc, indent=1) + "\n")
        return 0
    if a.residual_only:
        out.write_text(json.dumps(doc, indent=1) + "\n")
        return 0
    n_swap = int(round(a.t_swap / dt))
    n_end = int(round(a.t_end / dt))
    pre = [rec_of(st, step0)]
    k = step0
    while k < n_swap:
        st = op0.step(st)
        k += 1
        pre.append(rec_of(st, k))
    for r in pre:
        rr = record.get(r["step"])
        if rr:
            r["record_max_u"], r["record_max_v"], r["record_max_a"] = rr["max_u"], rr["max_v"], rr["max_a"]
    doc["pre_swap"] = pre[:: max(1, len(pre) // 40)] + [pre[-1]]
    DK.stamp(f"pre-swap leg done at step {k}: replay max_u {pre[-1]['max_u']:.4g} max_v {pre[-1]['max_v']:.4g} max_a {pre[-1]['max_a']:.4g} | record {record.get(k)}")
    st_swap = st
    op0.free()

    for spec in [t.strip() for t in a.variants.split(",") if t.strip()]:
        name, _, scale_s = spec.partition("*")
        scale = float(scale_s) if scale_s else 1.0
        kind, _, t_s = name.partition(":")
        vrec: dict = {"spec": spec}
        if kind == "none":
            KGv = KGx0
        elif kind == "x0":
            KGv = KGx0
        else:
            tq = float(t_s)
            ur = KR.load_snapshot(a.run_dir, tq) if kind == "raw" else KR.ubar_at(a.run_dir, tq, omega, a.last_good)
            uf = np.zeros(n_full)
            uf[free] = scale * ur
            KGv = kg_free(uf)
            vrec["def_ratio"] = KR.def_ratio(uf, X0, axis, center, dpn)
            vrec["KG_norm"] = float(np.sqrt(KGv.multiply(KGv).sum()))
            vrec["KG_rel_change_vs_X0"] = float(np.sqrt(((KGv - KGx0).multiply(KGv - KGx0)).sum()) / np.sqrt(KGx0.multiply(KGx0).sum()))
        t_op = time.time()
        opv = Op(KGv)
        stv = st_swap
        # the force step the swap applies to the carried state: residual of the new operator at the swap state
        r_new = opv.residual(stv)
        vrec["residual_after_swap_norm"] = float(np.linalg.norm(r_new))
        steps = [rec_of(stv, n_swap)]
        kk = n_swap
        while kk < n_end:
            stv = opv.step(stv)
            kk += 1
            steps.append(rec_of(stv, kk))
            if not np.isfinite(steps[-1]["max_u"]) or steps[-1]["max_u"] > 1e9:
                break
        for r in steps:
            rr = record.get(r["step"])
            if rr:
                r["record_max_u"], r["record_max_v"], r["record_max_a"] = rr["max_u"], rr["max_v"], rr["max_a"]
        vrec["steps"] = steps
        vrec["growth_per_step_last10"] = float(np.exp(np.polyfit(np.arange(min(10, len(steps))), np.log(np.maximum([r["max_v"] for r in steps[-min(10, len(steps)):]], 1e-300)), 1)[0]))
        doc["variants"][spec] = vrec
        DK.stamp(f"[{spec}] ({time.time() - t_op:.0f}s) max_v / max_a / max_u at +1,+2,+5 steps and end: "
                 + "; ".join(f"{steps[i]['step']}: v {steps[i]['max_v']:.4g} a {steps[i]['max_a']:.4g} u {steps[i]['max_u']:.4g}" for i in (1, 2, 5, len(steps) - 1) if i < len(steps))
                 + f" | record at +1,+2: {[record.get(n_swap + j) for j in (1, 2)]}")
        opv.free()
        out.write_text(json.dumps(doc, indent=1) + "\n")
    DK.stamp(f"written {out}")
    return 0


if __name__ == "__main__":
    rc = main()
    sys.stdout.flush()
    import os

    os._exit(rc)  # the process hung at interpreter exit after the PETSc/MUMPS objects (job 11778158 ran to its time limit after "written")
