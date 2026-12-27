"""T21 diagnostic (odd/tasks/l5-two-way.md T21, S9): the K_G(u) rebuild blow-up of the T18 r1 run.

usage (through scripts/aeroenv.sh, PYTHONPATH = the frozen T17 snapshot src of the T18 runs):
    python tools/diag_kg_rebuild.py <case/solid.yaml> <workdir> <run_dir> <out.json> --states ubar:13.91,raw:12,... [--scales ...]

What it does (no preCICE, no time loop; N15 production mesh path as ``logs/l5_twoway/t15/diag/diag_variant.py --variant P``):
  1. builds K, M, K_G(X0), K_SP of the production rotor operator and the stepper's lumped mass (signed row sum on the free DOFs);
  2. re-implements ``CentrifugalPrestress::geometric_k`` (crates/aeroelast-solvers/src/petsc/elasticity/prestress.rs) from the Python bindings of
     the same Rust assembler: ``K u = f_cf`` on the free DOFs -> ``compute_prestress_field`` (at X0) -> ``update_node_coordinates(X0 + u_trans)``
     -> ``assemble_geometric_k``; checked against the production K_G(X0) (``||K_G||_F`` must read 1.670e8 as in the run log, step 1);
  3. for each requested displacement state ``u`` builds K_G(X0 + u) and reports: ||K_G||_F, ||K_G(u) - K_G(X0)||_F / ||K_G(X0)||_F, the
     inertia (negative / zero / positive pivots) of A = K + K_G(u) + K_SP on the free DOFs, the lowest eigenpairs of A x = lambda M_lumped x,
     where each negative eigenvector lives, the deformed-element geometry (area ratio, edge stretch, fold) of the state, and the production
     trigger metric ``max_radial_deflection_ratio`` (rotor_physics.rs:1343) of the state.
States: ``raw:<t>``  the nodal state ``u_red`` of ``<run_dir>/results/<t>/state.npz`` (t even, 2 s apart);
        ``ubar:<t>`` the production revolution-mean low-pass (rotor_fsi.rs ``update_mean_displacement``, tau = 2 pi / omega) of the
        piecewise-linear history of those snapshots, evaluated at time t (sample-and-hold beyond the last good snapshot) - an approximation of the
        in-run mean: the run keeps only the 2 s snapshots (the 0.54 Hz oscillation is undersampled), so the proxy is validated against the logged
        ``def_ratio`` of every rebuild before it is trusted;
        ``<state>*<s>`` scales the displacement (critical-scale scan), e.g. ``ubar:13.91*2.0``.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import kgdiag_keff as DK  # noqa: E402  (read-only reuse: stamp, to_csr, inertia, eigs_near)

# production values of the run (case/solid.yaml of the T18 runs)
LOGGED_DEF_RATIO = {6.63: 1.0004e-2}  # N20 run 11780238 solid.log, "K_G rebuilt at step 663" (copy adapted for T24 kgdiag; was N15 T18 r1)
LOGGED_KG_NORM = {0.0: 1.994e8, 6.63: 1.991e8}  # N20 run 11780238 step 1 / step 663


def snapshot_times(run_dir: Path) -> list[float]:
    ts = []
    for p in (run_dir / "results").iterdir():
        if p.is_dir() and (p / "state.npz").exists():
            try:
                ts.append(float(p.name))
            except ValueError:
                pass
    return sorted(ts)


def load_snapshot(run_dir: Path, t: float) -> np.ndarray:
    with np.load(run_dir / "results" / (str(int(t)) if float(t).is_integer() else str(t)) / "state.npz") as z:
        return np.asarray(z["u_red"], float)


def ubar_at(run_dir: Path, t_query: float, omega: float, last_good: float) -> np.ndarray:
    """Exact first-order low-pass (tau = 2 pi/omega) of the piecewise-linear snapshot history, evaluated at t_query (u(0) = 0)."""
    tau = 2.0 * np.pi / abs(omega)
    ts = [0.0] + [t for t in snapshot_times(run_dir) if 0.0 < t <= last_good]
    first = load_snapshot(run_dir, ts[1])
    us = {0.0: np.zeros_like(first)}
    for t in ts[1:]:
        us[t] = load_snapshot(run_dir, t)
    ub = us[0.0].copy()
    for k in range(len(ts)):
        t0 = ts[k]
        t1 = ts[k + 1] if k + 1 < len(ts) else None
        if t_query <= t0:
            break
        if t1 is None:  # sample-and-hold after the last good snapshot
            s = t_query - t0
            e = np.exp(-s / tau)
            ub = e * ub + (1.0 - e) * us[t0]
            break
        h = t1 - t0
        s = min(h, t_query - t0)
        m = (us[t1] - us[t0]) / h
        e = np.exp(-s / tau)
        ub = us[t0] + m * (s - tau) + (ub - us[t0] + m * tau) * e
        if t_query <= t1:
            break
    return ub


def def_ratio(u_full: np.ndarray, X0: np.ndarray, axis: np.ndarray, center: np.ndarray, dpn: int) -> float:
    """rotor_physics.rs:1343 max_radial_deflection_ratio: sqrt(max|u_perp|^2 / max|r_perp|^2)."""
    U = u_full.reshape(-1, dpn)[:, :3]
    u_perp = U - np.outer(U @ axis, axis)
    r = X0 - center
    r_perp = r - np.outer(r @ axis, axis)
    return float(np.sqrt((u_perp**2).sum(1).max() / (r_perp**2).sum(1).max()))


def element_geometry(X0: np.ndarray, X: np.ndarray, conn: list[np.ndarray]) -> dict:
    """Area ratio, edge stretch and fold of the deformed shell elements relative to the reference ones."""
    ratio = np.empty(len(conn))
    stretch = np.empty(len(conn))
    fold = np.empty(len(conn))
    for k, c in enumerate(conn):
        def area(P):
            if len(c) == 4:
                return 0.5 * np.cross(P[c[2]] - P[c[0]], P[c[3]] - P[c[1]])
            return 0.5 * np.cross(P[c[1]] - P[c[0]], P[c[2]] - P[c[0]])

        a0, a1 = area(X0), area(X)
        ratio[k] = np.linalg.norm(a1) / max(np.linalg.norm(a0), 1e-300)
        e0 = np.linalg.norm(X0[np.roll(c, -1)] - X0[c], axis=1)
        e1 = np.linalg.norm(X[np.roll(c, -1)] - X[c], axis=1)
        stretch[k] = float((e1 / np.maximum(e0, 1e-300)).max())
        fold[k] = float(a1 @ a0 / max(np.linalg.norm(a1) * np.linalg.norm(a0), 1e-300))  # cos of the normal rotation
    worst = np.argsort(-stretch)[:5]
    return {
        "area_ratio_min_max": [float(ratio.min()), float(ratio.max())],
        "edge_stretch_max": float(stretch.max()),
        "n_elements_stretch_gt_2": int((stretch > 2).sum()),
        "normal_cos_min": float(fold.min()),
        "n_elements_normal_rot_gt_60deg": int((fold < 0.5).sum()),
        "worst_stretch_elements": [{"elem": int(i), "stretch": float(stretch[i]), "X0_centroid": X0[conn[i]].mean(0).round(3).tolist()} for i in worst],
    }


def main() -> int:  # noqa: PLR0915
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("solid_yaml", type=Path)
    ap.add_argument("workdir", type=Path)
    ap.add_argument("run_dir", type=Path, help="T18 run directory holding results/<t>/state.npz")
    ap.add_argument("out", type=Path)
    ap.add_argument("--states", required=True, help="comma list, e.g. ubar:4.5,ubar:13.91,raw:12,ubar:13.91*2.0 ('x0' = no displacement)")
    ap.add_argument("--last-good", type=float, default=20.0, help="last snapshot time before the blow-up (r1: 20)")
    ap.add_argument("--no-eigs", action="store_true", help="inertia only")
    ap.add_argument("--nev", type=int, default=6)
    a = ap.parse_args()
    logging.getLogger().setLevel(logging.WARNING)

    import aeroelast  # noqa: PLC0415
    from aeroelast.solvers.fsi.runner import FSIRunner  # noqa: PLC0415

    DK.stamp(f"aeroelast from {aeroelast.__file__}; states {a.states}")
    a.workdir.mkdir(parents=True, exist_ok=True)
    runner = FSIRunner(str(a.solid_yaml), working_dir=str(a.workdir))
    mesh = runner._setup_mesh()
    runner.mesh = mesh
    gen = runner._mesh_generator
    DK.stamp(f"{gen.describe()} -> nodes={mesh.node_count} elements={mesh.elements_count} renumber {runner.config.mesh.renumber}")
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
    DK.stamp(f"assembled; omega {omega:.6f}; n_free {len(free)}; axis {axis}; center {center}")

    # K_SP exactly as rotor_physics::build_ksp_vals (row sum of |M|, translational 3x3 block of every node)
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
    sym = lambda X: ((X + X.T) * 0.5).tocsr()  # noqa: E731
    Kf, KGf0, KSPf = sub(K), sub(KG0), sub(KSP)
    Mf = sub(M)
    m_lump = np.asarray(Mf.sum(axis=1)).ravel()  # stepper lumped mass: signed row sum over the free columns (setup.rs lump_reduced_mass_diag)
    DK.stamp(f"lumped mass: min {m_lump.min():.4e} max {m_lump.max():.4e} n_nonpositive {(m_lump <= 0).sum()}; total x {m_lump.reshape(-1, dpn)[:, 0].sum() if len(free) % dpn == 0 else float('nan'):.3f}")
    Ml = sp.diags(m_lump).tocsr()

    # K u = f_cf on the free DOFs (prestress.rs displacement), factorized once
    from petsc4py import PETSc  # noqa: PLC0415

    Kp = DK.petsc_aij(Kf)
    ksp = PETSc.KSP().create(PETSc.COMM_SELF)
    ksp.setOperators(Kp)
    ksp.setType("preonly")
    ksp.getPC().setType("lu")
    ksp.getPC().setFactorSolverType("mumps")
    ksp.setUp()
    f_full = np.asarray(rust.centrifugal_load(omega, axis.tolist(), center.tolist(), np.asarray(rust.mass_per_area(), float)), float)
    b, x = Kp.createVecRight(), Kp.createVecRight()
    b.setArray(f_full[free])
    ksp.solve(b, x)
    u_pre = np.zeros(n_full)
    u_pre[free] = np.array(x.getArray(), float)
    sigma = np.asarray(rust.compute_prestress_field(u_pre), float)
    DK.stamp(f"prestress: max |u_pre| {np.abs(u_pre).max():.4e}; sigma (Pa) abs max {np.abs(sigma).max():.4e}")

    def kg_free(u_full: np.ndarray | None) -> sp.csr_matrix:
        if u_full is not None:
            Xd = X0 + u_full.reshape(-1, dpn)[:, :3]
            rust.update_node_coordinates(Xd)
        r, c, v = rust.assemble_geometric_k(sigma)
        if u_full is not None:
            rust.update_node_coordinates(X0)
        KG = sp.coo_matrix((np.asarray(v, float), (np.asarray(r), np.asarray(c))), shape=(n_full, n_full)).tocsr()
        return sub(KG)

    KGx0 = kg_free(None)
    nrm0 = float(np.sqrt((KGx0.multiply(KGx0)).sum()))
    d0 = float(np.sqrt(((KGx0 - KGf0).multiply(KGx0 - KGf0)).sum())) / float(np.sqrt((KGf0.multiply(KGf0)).sum()))
    DK.stamp(f"CHECK K_G(X0): reconstruction ||K_G||_F {nrm0:.4e} (run log step 1: 1.994e8); relative difference to the production K_G {d0:.3e}")

    conn = [np.array([n.id for n in e.nodes], int) for e in mesh.elements]
    n_cap = np.zeros(n_nodes, int)
    n_web = np.zeros(n_nodes, int)
    n_skin = np.zeros(n_nodes, int)
    for name, es in mesh.element_sets.items():
        ids = np.array(sorted(es.element_ids), int)
        if name == "TipCapEls":
            for k in ids:
                n_cap[conn[k]] += 1
        elif name.startswith("web") or name == "allWebEls":
            pass
    try:
        web_ids = set()
        for name, es in mesh.element_sets.items():
            if name.startswith("web"):
                web_ids |= set(int(i) for i in es.element_ids)
        for k, c in enumerate(conn):
            (n_web if k in web_ids else n_skin)[c] += 1
    except Exception:  # classification is informative only
        pass

    doc: dict = {"omega": omega, "n_free": int(len(free)), "n_nodes": int(n_nodes), "KG_X0_norm": nrm0, "KG_X0_rel_diff_to_production": d0,
                 "lumped_mass_min": float(m_lump.min()), "states": {}}
    out_path: Path = a.out
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # sign of the membrane prestress the K_G is built from (compute_prestress_field, element-local [sxx, syy, sxy] in Pa): tension / compression by span band
    cz = np.array([X0[c, 2].mean() for c in conn])
    sm = 0.5 * (sigma[:, 0] + sigma[:, 1])
    sr = np.sqrt((0.5 * (sigma[:, 0] - sigma[:, 1])) ** 2 + sigma[:, 2] ** 2)
    smin, smax = sm - sr, sm + sr
    bands = {"all": np.ones(len(cz), bool), "z<100": cz < 100, "100<=z<112": (cz >= 100) & (cz < 112), "112<=z<114.2": (cz >= 112) & (cz < 114.2), "z>=114.2": cz >= 114.2}
    doc["prestress_sign_by_span_band"] = {k: {"n_elements": int(m.sum()), "min_principal_Pa_min": float(smin[m].min()), "min_principal_Pa_median": float(np.median(smin[m])),
                                              "max_principal_Pa_max": float(smax[m].max()), "n_elements_min_principal_negative": int((smin[m] < 0).sum())} for k, m in bands.items() if m.any()}
    DK.stamp(f"prestress sign by span band: {json.dumps(doc['prestress_sign_by_span_band'])[:900]}")

    def locate(lam, vec, KGu=None):
        recs = []
        for l, phi in zip(lam, vec, strict=True):
            full = np.zeros(n_full)
            full[free] = phi
            P6 = full.reshape(-1, dpn)
            w = (P6**2).sum(1)
            order = np.argsort(-w)
            cum = np.cumsum(w[order]) / w.sum()
            k90 = int(np.searchsorted(cum, 0.9)) + 1
            top = int(order[0])
            recs.append({"lambda_lumped": float(l), "top_node": top, "top_node_share": float(w[top] / w.sum()), "top_node_X0": X0[top].round(3).tolist(),
                         "node_class": "cap_ring" if n_cap[top] else "web_only" if n_web[top] and not n_skin[top] else "web_skin_joint" if n_web[top] else "skin",
                         "n_support_nodes_90": k90, "support_z_min_max": [float(X0[order[:k90], 2].min()), float(X0[order[:k90], 2].max())],
                         "rotation_fraction": float((P6[:, 3:] ** 2).sum() / (P6**2).sum()),
                         "rayleigh_per_unit_lumped_mass": ({"K": float(phi @ (Kf @ phi)), "K_G(u)": float(phi @ (KGu @ phi)), "K_G(X0)": float(phi @ (KGx0 @ phi)), "K_SP": float(phi @ (KSPf @ phi)),
                                                           "M": float(phi @ (Ml @ phi))} if KGu is not None else None)})
        return recs

    for spec in [t.strip() for t in a.states.split(",") if t.strip()]:
        name, _, scale_s = spec.partition("*")
        scale = float(scale_s) if scale_s else 1.0
        kind, _, t_s = name.partition(":")
        if kind == "x0":
            u_full = np.zeros(n_full)
            t_q = 0.0
        else:
            t_q = float(t_s)
            if kind == "raw":
                u_red = load_snapshot(a.run_dir, t_q)
            elif kind == "ubar":
                u_red = ubar_at(a.run_dir, t_q, omega, a.last_good)
            else:
                raise SystemExit(f"unknown state kind {kind!r}")
            u_full = np.zeros(n_full)
            u_full[free] = scale * u_red
        rec: dict = {"spec": spec, "scale": scale, "t": t_q}
        rec["def_ratio"] = def_ratio(u_full, X0, axis, center, dpn)
        for tl, dl in LOGGED_DEF_RATIO.items():
            if abs(tl - t_q) < 0.2 and kind == "ubar" and scale == 1.0:
                rec["logged_def_ratio_at_rebuild"] = dl
        Utr = u_full.reshape(-1, dpn)[:, :3]
        mag = np.linalg.norm(Utr, axis=1)
        rec["max_translation"] = float(mag.max())
        rec["max_rotation_component"] = float(np.abs(u_full.reshape(-1, dpn)[:, 3:]).max())
        rec["tip_node20_u"] = Utr[20].round(3).tolist()
        rec["element_geometry"] = element_geometry(X0, X0 + Utr, conn)
        KGu = kg_free(u_full if kind != "x0" else None)
        nrm = float(np.sqrt((KGu.multiply(KGu)).sum()))
        rec["KG_norm"] = nrm
        rec["KG_rel_change_vs_X0"] = float(np.sqrt(((KGu - KGx0).multiply(KGu - KGx0)).sum())) / nrm0
        # the force step the rebuild applies at the current state: (K_G(u) - K_G(X0)) u
        dF = (KGu - KGx0) @ (u_full[free])
        rec["rebuild_force_step_norm"] = float(np.linalg.norm(dF))
        rec["rebuild_energy_half_u_dK_u"] = float(0.5 * u_full[free] @ dF)
        A = sym(Kf + KGu + KSPf)
        inert = DK.inertia(A)
        rec["inertia"] = inert
        DK.stamp(f"[{spec}] def_ratio {rec['def_ratio']:.4e} (logged {rec.get('logged_def_ratio_at_rebuild')}); ||K_G||_F {nrm:.4e}; inertia {inert}; geometry {json.dumps(rec['element_geometry'])[:300]}")
        if not a.no_eigs:
            if inert["negative"]:
                lam_all, vec_all = np.zeros(0), np.zeros((0, A.shape[0]))
                for tgt in (-1.0, -1e2, -1e3, -1e4, -1e5, -1e6, -1e7, -1e8):
                    if len(lam_all) >= inert["negative"]:
                        break
                    lam, vec, _ = DK.eigs_near(A, Ml, min(inert["negative"] - len(lam_all) + 2, a.nev), target=tgt, tol=1e-8, max_it=300)
                    for l, v in zip(lam, vec, strict=True):
                        if l < 0 and not np.any(np.isclose(lam_all, l, rtol=1e-6)):
                            lam_all, vec_all = np.append(lam_all, l), np.vstack([vec_all, v])
                o = np.argsort(lam_all)
                rec["negative_found_of_count"] = [int(len(lam_all)), int(inert["negative"])]
                rec["negative_eigenvalues_lumped"] = lam_all[o].tolist()
                rec["negative_modes"] = locate(lam_all[o][: a.nev], vec_all[o][: a.nev], KGu)
            lam, vec, err = DK.eigs_near(A, Ml, a.nev, target=0.0, tol=1e-9, max_it=600)
            rec["eigenvalues_nearest_zero_lumped"] = lam.tolist()
            rec["eigenvalues_nearest_zero_modes"] = locate(lam[:3], vec[:3], KGu)
            DK.stamp(f"[{spec}] lowest eigenvalues (A x = lambda M_lumped x): {np.array2string(lam, precision=5)}; negative count {inert['negative']}")
        doc["states"][spec] = rec
        out_path.write_text(json.dumps(doc, indent=1) + "\n")
    ksp.destroy()
    DK.stamp(f"written {out_path}")
    return 0


if __name__ == "__main__":
    rc = main()
    sys.stdout.flush()
    import os

    os._exit(rc)  # the process hung at interpreter exit after the PETSc/MUMPS objects (job 11778158 ran to its time limit after "written")
