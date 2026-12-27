"""T15d part 2: the homogeneous Newmark iteration of the production rotor stepper on the assembled matrices (no BEM, no preCICE).

usage: python diag_newmark.py <case/solid.yaml> <workdir> <out.json> [--steps 150] [--eta-k X --eta-m Y]

Builds what `run_rotor_fsi_solver` hands the stepper (crates/aeroelast-py/src/fsi.rs:644-700, rotor_physics.rs, dynamic_newmark.rs refactorize):
    A     = K + K_G + K_SP                      (free DOFs; K_G from the static centrifugal prestress at X0, K_SP = build_ksp_vals)
    D     = diag(m_diag),  m_diag[i] = |i-th entry of the reduced consistent-M COO|, i < n_free     (fsi.rs:648-653: `(0..).zip(mv_red.iter())`)
    C     = eta_k A + eta_m D                   (tangent-consistent Rayleigh, dynamic_newmark.rs:802-822)
    K_eff = A + a0 D + a1 (C + G_cor),  a0 = 1/(beta dt^2), a1 = gamma/(beta dt),  G_cor = build_coriolis_matrix(per-node translational mass of the true M)
and iterates u_{n+1} from K_eff u_{n+1} = M(a0 u + a2 v + a3 a) + (C + G)(a1 u + a4 v + a5 a) with a random 1e-6 m initial displacement (v = a = 0).  The same is run with the
true row-sum lumped mass D_true = rowsum|M| in place of m_diag ("control": what the stepper would do with the physical mass).  Reports the growth rate of max|v| over
the last third of the steps, the node carrying max|u|, and the inertia of K_eff (symmetric part).
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import diag_keff as DK  # noqa: E402


def coriolis(masses: np.ndarray, axis: np.ndarray, omega: float, free: np.ndarray, dpn: int, n_full: int) -> sp.csr_matrix:
    wx, wy, wz = omega * axis
    ent = [(0, 1, -wz), (0, 2, wy), (1, 0, wz), (1, 2, -wx), (2, 0, -wy), (2, 1, wx)]
    rows, cols, vals = [], [], []
    nodes = np.arange(len(masses))
    for r, c, w in ent:
        rows.append(nodes * dpn + r)
        cols.append(nodes * dpn + c)
        vals.append(2.0 * masses * w)
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n_full, n_full))[free][:, free].tocsr()


def run_newmark(A, D, G, eta_k, eta_m, dt, beta, gamma, steps, u0, label):
    from petsc4py import PETSc  # noqa: PLC0415

    a0, a1 = 1 / (beta * dt * dt), gamma / (beta * dt)
    a2, a3, a4, a5 = 1 / (beta * dt), 1 / (2 * beta) - 1, gamma / beta - 1, dt * (gamma / (2 * beta) - 1)
    C = (eta_k * A + eta_m * D).tocsr()
    CG = (C + G).tocsr()
    Keff = (A + a0 * D + a1 * CG).tocsr()
    sym = ((Keff + Keff.T) * 0.5).tocsr()
    inert = DK.inertia(sym)
    DK.stamp(f"[{label}] inertia of the symmetric part of K_eff: {inert}")
    Kp = DK.petsc_aij(Keff)
    ksp = PETSc.KSP().create(PETSc.COMM_SELF)
    ksp.setOperators(Kp)
    ksp.setType("preonly")
    pc = ksp.getPC()
    pc.setType("lu")
    pc.setFactorSolverType("mumps")
    ksp.setUp()
    n = A.shape[0]
    u, v, acc = u0.copy(), np.zeros(n), np.zeros(n)
    b, x = Kp.createVecRight(), Kp.createVecRight()
    hist = []
    for k in range(1, steps + 1):
        rhs = D @ (a0 * u + a2 * v + a3 * acc) + CG @ (a1 * u + a4 * v + a5 * acc)
        b.setArray(rhs)
        ksp.solve(b, x)
        un = np.array(x.getArray(), float)
        an = a0 * (un - u) - a2 * v - a3 * acc
        vn = a1 * (un - u) - a4 * v - a5 * acc
        u, v, acc = un, vn, an
        if k % 5 == 0 or k <= 10:
            hist.append((k, float(np.abs(v).max()), float(np.abs(u).max()), int(np.argmax(np.abs(u)))))
        if not np.isfinite(u).all() or np.abs(u).max() > 1e12:
            break
    t = np.array([h[0] for h in hist]) * dt
    mv = np.array([h[1] for h in hist])
    sel = t >= t[-1] * 2 / 3
    rate = float(np.polyfit(t[sel], np.log(np.maximum(mv[sel], 1e-300)), 1)[0]) if sel.sum() >= 3 else float("nan")
    ksp.destroy()
    Kp.destroy()
    return {"label": label, "inertia_Keff_sym": inert, "steps_done": int(k), "max_abs_v_history": [(h[0], h[1]) for h in hist], "max_abs_u_last": hist[-1][2], "node_dof_of_max_u_last": hist[-1][3],
            "growth_rate_per_s_last_third": rate}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("solid_yaml", type=Path)
    ap.add_argument("workdir", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--steps", type=int, default=150)
    ap.add_argument("--eta-k", type=float, default=None)
    ap.add_argument("--eta-m", type=float, default=None)
    ap.add_argument("--dt", type=float, default=0.01)
    a = ap.parse_args()
    logging.getLogger().setLevel(logging.WARNING)
    import aeroelast  # noqa: PLC0415
    from aeroelast.solvers.fsi.rotor import _per_node_translational_masses  # noqa: PLC0415
    from aeroelast.solvers.fsi.runner import FSIRunner  # noqa: PLC0415

    DK.stamp(f"aeroelast from {aeroelast.__file__}")
    a.workdir.mkdir(parents=True, exist_ok=True)
    runner = FSIRunner(str(a.solid_yaml), working_dir=str(a.workdir))
    mesh = runner._setup_mesh()
    runner.mesh = mesh
    describe = runner._mesh_generator.describe()
    DK.stamp(f"{describe} -> nodes={mesh.node_count} elements={mesh.elements_count}")
    runner._material = runner._create_material()
    runner.solver = runner._create_solver(runner._build_model_config())
    runner._apply_boundary_conditions()
    s = runner.solver
    if a.eta_k is not None:
        s._damping_enabled = False  # skip the Rayleigh auto solve; the etas are given
    omega = float(s._resolve_restart_omega_state(None, float(s.solver_params.get("start_time", 0.0)))["assembly_omega"])
    (K_p, M_p), bc, KG_p = s._assemble_system_matrices(omega)
    eta_k, eta_m = (a.eta_k, a.eta_m) if a.eta_k is not None else (float(s._eta_k), float(s._eta_m))
    DK.stamp(f"assembled; eta_k {eta_k:.6e} eta_m {eta_m:.6e}")
    free = np.asarray(bc.free_dofs, dtype=np.int64)
    n_full = K_p.getSize()[0]
    dpn = s.domain.dofs_per_node
    n_nodes = n_full // dpn
    # production M COO as handed to Rust (self.M after the BC pass), reduced like setup::reduce_coo
    ai, aj, av = M_p.getValuesCSR()
    mrows = np.repeat(np.arange(len(ai) - 1), np.diff(ai))
    dof_map = -np.ones(n_full, np.int64)
    dof_map[free] = np.arange(len(free))
    ok = (dof_map[mrows] >= 0) & (dof_map[aj] >= 0)
    mv_red = av[ok]
    n_free = len(free)
    m_diag = np.zeros(n_free)
    m_diag[: min(n_free, len(mv_red))] = np.abs(mv_red[:n_free])
    Mcsr = DK.to_csr(M_p)
    m_lump_full = np.asarray(abs(Mcsr).sum(axis=1)).ravel()
    D_prod = sp.diags(m_diag).tocsr()
    D_true = sp.diags(m_lump_full[free]).tocsr()
    # K, K_G, K_SP exactly as diag_keff.py
    K, KG = DK.to_csr(K_p), DK.to_csr(KG_p)
    axis = np.asarray(s._coord_transforms.axis, float)
    P = np.eye(3) - np.outer(axis, axis)
    rows, cols, vals = [], [], []
    for a_ in range(3):
        for b_ in range(3):
            if P[a_, b_] != 0.0:
                r = np.arange(n_nodes) * dpn + a_
                rows.append(r)
                cols.append(np.arange(n_nodes) * dpn + b_)
                vals.append(-(omega**2) * m_lump_full[r] * P[a_, b_])
    KSP = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n_full, n_full))
    A = (K[free][:, free] + KG[free][:, free] + KSP[free][:, free]).tocsr()
    A = ((A + A.T) * 0.5).tocsr()
    mr, mc, mv = s.domain._rust.assemble_m()
    node_m = _per_node_translational_masses(np.asarray(mr), np.asarray(mv), dpn, n_nodes, n_full)
    G = coriolis(node_m, axis, omega, free, dpn, n_full)
    doc = {"describe": describe, "nodes": int(mesh.node_count), "elements": int(mesh.elements_count), "n_free": int(n_free), "eta_k": eta_k, "eta_m": eta_m, "omega": omega, "dt": a.dt,
           "mass": {"true_translational_total_kg": float(m_lump_full[::dpn].sum()), "m_diag_prod_translational_total_kg": float(m_diag[(free % dpn) < 3].sum()),
                    "m_diag_prod_zero_dofs": int((m_diag == 0).sum()), "m_diag_prod_zero_rotational_dofs": int(((m_diag == 0) & ((free % dpn) >= 3)).sum()), "n_rotational_free_dofs": int(((free % dpn) >= 3).sum()),
                    "m_diag_prod_median": float(np.median(m_diag)), "true_rowsum_median": float(np.median(m_lump_full[free]))}}
    DK.stamp(f"mass check: {doc['mass']}")
    rng = np.random.default_rng(1)
    u0 = 1e-6 * rng.standard_normal(n_free)
    doc["runs"] = [run_newmark(A, D_prod, G, eta_k, eta_m, a.dt, 0.25, 0.5, a.steps, u0, "production m_diag"),
                   run_newmark(A, D_true, G, eta_k, eta_m, a.dt, 0.25, 0.5, a.steps, u0, "control: true row-sum lumped mass")]
    for r in doc["runs"]:
        node = r["node_dof_of_max_u_last"]
        r["node_of_max_u_last"] = int(free[node] // dpn)
        r["max_abs_v_history"] = r["max_abs_v_history"][::3]
        DK.stamp(f"[{r['label']}] growth rate of max|v| over the last third: {r['growth_rate_per_s_last_third']:.4g} /s; max|u| at step {r['steps_done']}: {r['max_abs_u_last']:.3g} at node {r['node_of_max_u_last']}")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    DK.stamp(f"written {a.out}")
    sys.stdout.flush()
    os._exit(0)


if __name__ == "__main__":
    sys.exit(main())
