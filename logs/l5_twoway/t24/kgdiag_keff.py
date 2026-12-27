"""T15d diagnostic: is the effective stiffness of the production rotor solver indefinite on a given mesh configuration?

usage (through scripts/aeroenv.sh, PYTHONPATH = the frozen snapshot src of the pilot):
    python diag_keff.py <case/solid.yaml> <workdir> <out.json> [--nev-extra 6] [--max-nev 60] [--node 5639] [--save-modes <npz>]

What it builds is what ``FSIRunner.run`` builds up to the solver (mesh -> composite properties -> MeshAssembler -> Dirichlet RootNodes) and what
``LinearDynamicFSIRotorCorotationalSolver._assemble_system_matrices(omega)`` assembles (K, consistent M, K_G from the static centrifugal prestress on
the free DOFs; Rayleigh etas from the production auto routine).  K_SP is rebuilt here exactly as ``rotor_physics::build_ksp_vals`` does
(-omega^2 m_lumped[row] (I - n n^T) on the translational 3x3 block of each node, m_lumped = row sum of |M|).  No preCICE, no time loop.

Outputs: the inertia (negative, zero, positive pivots) of A = K + K_G + K_SP on the free DOFs (MUMPS LDL^T), of A - sigma M for a few sigma, of M;
the lowest eigenpairs of A x = lambda M x (SLEPc shift-invert at 0, MUMPS LU); for every negative eigenvector: where it lives (node classes, z range,
the nodes carrying 90 % of sum phi^2, element sets), its Rayleigh terms (phi'K phi, phi'K_G phi, phi'K_SP phi, phi'M phi), the growth rate sqrt(-lambda)
and the Rayleigh-damped growth rate of the production damping; the mesh facts of the suspect regions (tip cap, last web rows) and the M diagonal checks.
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

T0 = time.time()


def stamp(msg: str) -> None:
    print(f"[{time.time() - T0:7.0f}s] {msg}", flush=True)


def to_csr(mat) -> sp.csr_matrix:
    ai, aj, av = mat.getValuesCSR()
    return sp.csr_matrix((av, aj, ai), shape=mat.getSize())


def petsc_aij(A: sp.csr_matrix):
    from petsc4py import PETSc  # noqa: PLC0415

    A = A.tocsr()
    A.sort_indices()
    return PETSc.Mat().createAIJ(size=A.shape, csr=(A.indptr.astype(PETSc.IntType), A.indices.astype(PETSc.IntType), np.asarray(A.data, float)), comm=PETSc.COMM_SELF)


def inertia(A: sp.csr_matrix) -> dict:
    """(n_negative, n_zero, n_positive) pivots of the symmetric A (MUMPS LDL^T, null-pivot detection on)."""
    from petsc4py import PETSc  # noqa: PLC0415

    Ap = petsc_aij(A)
    Ap.setOption(PETSc.Mat.Option.SYMMETRIC, True)
    ksp = PETSc.KSP().create(PETSc.COMM_SELF)
    ksp.setOperators(Ap)
    ksp.setType("preonly")
    pc = ksp.getPC()
    pc.setType("cholesky")
    pc.setFactorSolverType("mumps")
    pc.setFactorSetUpSolverType()
    F = pc.getFactorMatrix()
    F.setMumpsIcntl(13, 1)
    F.setMumpsIcntl(24, 1)
    ksp.setUp()
    neg, zero, pos = F.getInertia()
    ksp.destroy()
    Ap.destroy()
    return {"negative": int(neg), "zero": int(zero), "positive": int(pos)}


def eigs_near(A: sp.csr_matrix, M: sp.csr_matrix, nev: int, target: float = 0.0, tol: float = 1e-9, max_it: int = 600):
    """The ``nev`` eigenpairs of A x = lambda M x closest to ``target`` (SLEPc Krylov-Schur, shift-invert at the target, MUMPS LU); returns (lambdas, vectors (nev, n), errors)."""
    from petsc4py import PETSc  # noqa: PLC0415
    from slepc4py import SLEPc  # noqa: PLC0415

    Ap, Mp = petsc_aij(A), petsc_aij(M)
    eps = SLEPc.EPS().create(PETSc.COMM_SELF)
    eps.setOperators(Ap, Mp)
    eps.setProblemType(SLEPc.EPS.ProblemType.GHEP)
    eps.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_MAGNITUDE if target == 0.0 else SLEPc.EPS.Which.TARGET_REAL)
    eps.setTarget(float(target))
    st = eps.getST()
    st.setType(SLEPc.ST.Type.SINVERT)
    ksp = st.getKSP()
    ksp.setType("preonly")
    ksp.getPC().setType("lu")
    ksp.getPC().setFactorSolverType("mumps")
    eps.setDimensions(nev, max(2 * nev + 10, 30))
    eps.setTolerances(tol, max_it)
    eps.solve()
    nc = min(eps.getConverged(), nev)
    vr = Ap.createVecRight()
    lam, vec, err = [], [], []
    for i in range(nc):
        lam.append(float(np.real(eps.getEigenpair(i, vr))))
        vec.append(np.array(vr.getArray(), float))
        err.append(float(eps.computeError(i)))
    order = np.argsort(lam)
    return np.array(lam)[order], (np.array(vec)[order] if vec else np.zeros((0, A.shape[0]))), np.array(err)[order]


def te_distance(X: np.ndarray, nodes: np.ndarray, half_width: float = 0.3, end_frac: float = 0.1) -> np.ndarray:
    """Chordwise distance of ``nodes`` from the trailing edge in chords of their own span slice (0 = TE, 1 = nose); orientation free (tools/nlrb_core.te_distance)."""
    out = np.empty(len(nodes))
    cache: dict = {}
    for n, k in enumerate(nodes):
        key = round(float(X[k, 2]), 6)
        if key not in cache:
            sl = np.nonzero(np.abs(X[:, 2] - X[k, 2]) < half_width)[0]
            P = X[sl, :2] - X[sl, :2].mean(0)
            _, _, vt = np.linalg.svd(P, full_matrices=False)
            t, s = P @ vt[0], P @ vt[1]
            t0, t1 = float(t.min()), float(t.max())
            chord = t1 - t0
            lo, hi = t <= t0 + end_frac * chord, t >= t1 - end_frac * chord
            spread_lo = float(np.ptp(s[lo])) if lo.any() else float("inf")
            spread_hi = float(np.ptp(s[hi])) if hi.any() else float("inf")
            cache[key] = (X[sl, :2].mean(0), vt, t0, t1, spread_lo < spread_hi)
        ctr, vt, t0, t1, te_at_lo = cache[key]
        tk = float((X[k, :2] - ctr) @ vt[0])
        out[n] = ((tk - t0) if te_at_lo else (t1 - tk)) / (t1 - t0)
    return out


def main() -> int:  # noqa: PLR0915
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("solid_yaml", type=Path)
    ap.add_argument("workdir", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--nev-extra", type=int, default=6)
    ap.add_argument("--max-nev", type=int, default=60)
    ap.add_argument("--node", type=int, default=5639)
    ap.add_argument("--sigmas", type=float, nargs="*", default=[-25.0, -400.0, -1e4, -1e6, -1e8, -1e10, -1e12], help="inertia of A - sigma M (number of eigenvalues below sigma), stops at the first sigma with none")
    ap.add_argument("--no-rayleigh", action="store_true")
    ap.add_argument("--save-modes", type=Path, default=None, help="npz of the negative modes (full-DOF vectors) outside the repo")
    a = ap.parse_args()
    logging.getLogger().setLevel(logging.WARNING)

    import aeroelast  # noqa: PLC0415
    from aeroelast.core.mesh.cone import cone_rotation  # noqa: PLC0415
    from aeroelast.solvers.fsi.runner import FSIRunner  # noqa: PLC0415

    stamp(f"aeroelast from {aeroelast.__file__}")
    a.workdir.mkdir(parents=True, exist_ok=True)
    runner = FSIRunner(str(a.solid_yaml), working_dir=str(a.workdir))
    mesh = runner._setup_mesh()
    runner.mesh = mesh
    gen = runner._mesh_generator
    describe = gen.describe()
    stamp(f"{describe} -> nodes={mesh.node_count} elements={mesh.elements_count}")
    runner._material = runner._create_material()
    model_config = runner._build_model_config()
    runner.solver = runner._create_solver(model_config)
    runner._apply_boundary_conditions()
    solver = runner.solver
    if a.no_rayleigh:
        solver._damping_enabled = False
    omega = float(solver._resolve_restart_omega_state(None, float(solver.solver_params.get("start_time", 0.0)))["assembly_omega"])
    stamp(f"omega_initial {omega:.6f} rad/s, axis {np.asarray(solver._coord_transforms.axis)}, center {np.asarray(solver._coord_transforms.center)}")
    (K_p, M_p), bc, KG_p = solver._assemble_system_matrices(omega)
    stamp(f"assembled K, M, K_G (include_geometric_stiffness {solver._include_geometric_stiffness}); eta_k {solver._eta_k:.4e} eta_m {solver._eta_m:.4e}")
    free = np.asarray(bc.free_dofs, dtype=np.int64)
    n_full = K_p.getSize()[0]
    dpn = solver.domain.dofs_per_node
    K, M, KG = to_csr(K_p), to_csr(M_p), to_csr(KG_p)
    # K_SP = build_ksp_vals: -omega^2 m_lumped[row] P[a, b] on the translational block of each node, m_lumped = row sum of |M|
    m_lump = np.asarray(abs(M).sum(axis=1)).ravel()
    axis = np.asarray(solver._coord_transforms.axis, float)
    P = np.eye(3) - np.outer(axis, axis)
    n_nodes = n_full // dpn
    rows, cols, vals = [], [], []
    for a_ in range(3):
        for b_ in range(3):
            if P[a_, b_] == 0.0:
                continue
            r = np.arange(n_nodes) * dpn + a_
            rows.append(r)
            cols.append(np.arange(n_nodes) * dpn + b_)
            vals.append(-(omega**2) * m_lump[r] * P[a_, b_])
    KSP = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n_full, n_full))
    sub = lambda X: X[free][:, free].tocsr()  # noqa: E731
    Kf, Mf, KGf, KSPf = sub(K), sub(M), sub(KG), sub(KSP)
    A_raw = Kf + KGf + KSPf
    asym = float(abs(A_raw - A_raw.T).max() / abs(A_raw).max())
    asym_kg = float(abs(KGf - KGf.T).max() / max(abs(KGf).max(), 1e-300))
    A = ((A_raw + A_raw.T) * 0.5).tocsr()
    stamp(f"free DOFs {len(free)}; |K_G|max {abs(KGf).max():.3e}; asymmetry of A (max|A-A'|/max|A|) {asym:.2e}, of K_G {asym_kg:.2e}")

    doc: dict = {"yaml": str(a.solid_yaml), "describe": describe, "nodes": int(mesh.node_count), "elements": int(mesh.elements_count), "omega": omega,
                 "eta_k": float(solver._eta_k), "eta_m": float(solver._eta_m), "n_free_dofs": int(len(free)), "asymmetry_A": asym, "asymmetry_KG": asym_kg}

    # ---- mesh bookkeeping -------------------------------------------------------------------------------------------------------------------------
    Xc = np.asarray(mesh.coords_array, float)
    cone_deg = runner._structure_precone()
    from aeroelast.core.mesh.cone import cone_pivot  # noqa: PLC0415

    center = np.asarray(cone_pivot(runner.config.bem.hub_radius, solver._coord_transforms.center), float) if cone_deg else np.zeros(3)
    Xb = center + (Xc - center) @ cone_rotation(cone_deg) if cone_deg else Xc.copy()  # blade frame (cone undone)
    elems = list(mesh.elements)
    ne = len(elems)
    conn = [np.array([n.id for n in e.nodes], int) for e in elems]
    eset: dict[str, np.ndarray] = {}
    for name, es in mesh.element_sets.items():
        ids = np.array(sorted(es.element_ids), int)
        eset[name] = ids
    surf = np.array(["skin"] * ne, dtype=object)
    for name, ids in eset.items():
        if name == "TipCapEls":
            surf[ids] = "tip_cap"
        elif name not in ("allOuterShellEls", "allWebEls") and not name.startswith("SEC"):
            surf[ids] = name  # web0, web1, ...
    sections = {s["elementSet"]: s["layup"] for s in gen.numad_mesh_data["sections"]}
    elem_layup = np.full(ne, "", dtype=object)
    for name, ids in eset.items():
        if name.startswith("SEC"):
            elem_layup[ids] = name
    thick = np.array([sum(t for _, t, _ in sections[elem_layup[k]]) for k in range(ne)])

    def elem_metrics(k: int) -> dict:
        x = Xb[conn[k]]
        nv = len(x)
        edges = np.array([np.linalg.norm(x[(j + 1) % nv] - x[j]) for j in range(nv)])
        if nv == 4:
            area = 0.5 * np.linalg.norm(np.cross(x[2] - x[0], x[3] - x[1]))
        else:
            area = 0.5 * np.linalg.norm(np.cross(x[1] - x[0], x[2] - x[0]))
        return {"area_m2": float(area), "edge_min_m": float(edges.min()), "edge_max_m": float(edges.max()), "aspect_edge": float(edges.max() / max(edges.min(), 1e-300))}

    attach: list[list[int]] = [[] for _ in range(len(Xc))]
    for k, c in enumerate(conn):
        for i in c:
            attach[i].append(k)
    n_skin = np.array([sum(surf[k] == "skin" for k in attach[i]) for i in range(len(Xc))])
    n_web = np.array([sum(str(surf[k]).startswith("web") for k in attach[i]) for i in range(len(Xc))])
    n_cap = np.array([sum(surf[k] == "tip_cap" for k in attach[i]) for i in range(len(Xc))])
    node_class = np.where(n_cap > 0, "cap_ring", np.where((n_web > 0) & (n_skin == 0), "web_only", np.where((n_web > 0) & (n_skin > 0), "web_skin_joint", "skin")))
    stamp("mesh bookkeeping done")

    # ---- suspect regions: tip cap and last web rows ------------------------------------------------------------------------------------------------
    cap_ids = eset.get("TipCapEls", np.zeros(0, int))
    mesh_facts: dict = {"surfaces": {s: int((surf == s).sum()) for s in sorted(set(surf))}, "z_blade_max_node": float(Xb[:, 2].max())}
    if len(cap_ids):
        recs = [elem_metrics(k) for k in cap_ids]
        mesh_facts["tip_cap"] = {"n_elements": int(len(cap_ids)), "n_triangles": int(sum(len(conn[k]) == 3 for k in cap_ids)), "area_m2_min_max": [min(r["area_m2"] for r in recs), max(r["area_m2"] for r in recs)],
                                 "aspect_edge_max": max(r["aspect_edge"] for r in recs), "edge_min_m": min(r["edge_min_m"] for r in recs), "thickness_mm_min_max": [float(thick[cap_ids].min() * 1e3), float(thick[cap_ids].max() * 1e3)],
                                 "layup_sets": sorted({str(elem_layup[k]) for k in cap_ids}), "z_range": [float(Xb[np.unique(np.concatenate([conn[k] for k in cap_ids])), 2].min()), float(Xb[np.unique(np.concatenate([conn[k] for k in cap_ids])), 2].max())]}
    web_last_row_nodes: set[int] = set()
    web_end_nodes: set[int] = set()
    webs = sorted(s for s in set(surf) if str(s).startswith("web"))
    mesh_facts["webs"] = {}
    for w in webs:
        ids = np.nonzero(surf == w)[0]
        wn = np.unique(np.concatenate([conn[k] for k in ids]))
        zmax = float(Xb[wn, 2].max())
        wo = wn[n_skin[wn] == 0]  # web-only nodes: the nodes the inset moves by interpolation, the free end among them
        zwo = float(Xb[wo, 2].max()) if len(wo) else zmax
        end_nodes = wo[Xb[wo, 2] >= zwo - 0.02]
        zs = np.array([Xb[conn[k], 2].max() for k in ids])
        zmin_el = np.array([Xb[conn[k], 2].min() for k in ids])
        rows_z = np.unique(np.round(zs, 4))[-6:]
        endset = set(int(i) for i in end_nodes)
        last = np.array([k for k in ids if endset & set(int(i) for i in conn[k])], int)
        for k in last:
            web_last_row_nodes.update(int(i) for i in conn[k])
        web_end_nodes.update(endset)
        mesh_facts["webs"][w] = {"n_elements": int(len(ids)), "z_end_any_node": zmax, "z_end_web_only_nodes": zwo, "last_rows_z_top": rows_z.tolist(), "n_last_row_elements": int(len(last)),
                                 "last_row_thickness_mm_min_max": [float(thick[last].min() * 1e3), float(thick[last].max() * 1e3)] if len(last) else None,
                                 "n_elements_thinner_than_1mm": int((thick[ids] < 1e-3).sum()), "free_end_nodes": sorted(endset),
                                 "last_row_elements": [{"id": int(k), "area_m2": elem_metrics(k)["area_m2"], "aspect_edge": elem_metrics(k)["aspect_edge"], "z_min": float(Xb[conn[k], 2].min()), "z_max": float(Xb[conn[k], 2].max()),
                                                        "thickness_mm": float(thick[k] * 1e3), "layers": [[m, round(t * 1e3, 4), ang] for m, t, ang in sections[elem_layup[k]]]} for k in last[:8]]}
    doc["mesh_facts"] = mesh_facts

    # ---- M diagonal checks ----------------------------------------------------------------------------------------------------------------------------
    dM = M.diagonal()
    dMt, dMr = dM.reshape(-1, dpn)[:, :3], dM.reshape(-1, dpn)[:, 3:]
    cap_nodes = np.nonzero(n_cap > 0)[0]
    wl = np.array(sorted(web_last_row_nodes), int)

    def dstat(idx: np.ndarray) -> dict:
        if not len(idx):
            return {"n_nodes": 0}
        return {"n_nodes": int(len(idx)), "diag_trans_min": float(dMt[idx].min()), "diag_rot_min": float(dMr[idx].min()), "n_nonpositive_diag": int((dM.reshape(-1, dpn)[idx] <= 0).sum()),
                "lumped_abs_rowsum_trans_min": float(m_lump.reshape(-1, dpn)[idx, :3].min())}

    doc["M_checks"] = {"all_nodes": dstat(np.arange(n_nodes)), "cap_ring_nodes": dstat(cap_nodes), "web_last_row_nodes": dstat(wl), "web_free_end_nodes": dstat(np.array(sorted(web_end_nodes), int)),
                       "n_negative_offdiag_rowsum_rows": int((np.asarray(M.sum(axis=1)).ravel()[: n_nodes * dpn].reshape(-1, dpn)[:, :3] <= 0).sum())}
    stamp("M checks done")
    doc["inertia_M"] = inertia(Mf)
    stamp(f"inertia M {doc['inertia_M']}")

    # ---- inertia of A and shifted ----------------------------------------------------------------------------------------------------------------------
    doc["inertia_A"] = inertia(A)
    stamp(f"inertia A = K + K_G + K_SP: {doc['inertia_A']}")
    doc["inertia_shifted"] = {}
    for sig in a.sigmas:
        doc["inertia_shifted"][str(sig)] = inertia((A - sig * Mf).tocsr())
        stamp(f"inertia A - ({sig}) M: {doc['inertia_shifted'][str(sig)]}")
        if doc["inertia_shifted"][str(sig)]["negative"] == 0:
            break
    n_neg = doc["inertia_A"]["negative"]
    counts = {0.0: n_neg}  # N(sigma) = number of eigenvalues below sigma (inertia of A - sigma M)
    counts.update({float(k): v["negative"] for k, v in doc["inertia_shifted"].items()})

    def count_below(sig: float) -> int:
        if sig not in counts:
            counts[sig] = inertia((A - sig * Mf).tocsr())["negative"]
            doc["inertia_shifted"][str(sig)] = {"negative": counts[sig]}
            stamp(f"  bisection: N({sig:.5g}) = {counts[sig]}")
        return counts[sig]

    # bracket every negative eigenvalue lambda_k (k = 1..n_neg, ascending): N(sig_a) < k <= N(sig_b), refine until |sig_a| / |sig_b| <= 1.25 or the bracket reaches 0
    brackets = []
    for k in range(1, n_neg + 1):
        grid = sorted(counts)
        sig_b = min(g for g in grid if counts[g] >= k)
        sig_a = max((g for g in grid if counts[g] < k and g < sig_b), default=None)
        if sig_a is None:
            continue
        while sig_b < 0.0 and sig_b / sig_a < 1.0 and abs(sig_a) / abs(sig_b) > 1.25:
            mid = -float(np.sqrt(abs(sig_a) * abs(sig_b)))
            if count_below(mid) >= k:
                sig_b = mid
            else:
                sig_a = mid
        brackets.append((k, sig_a, sig_b))
    doc["eigenvalue_brackets"] = [{"k": k, "lo": lo, "hi": hi} for k, lo, hi in brackets]
    stamp(f"negative eigenvalue brackets (k, lo, hi): {brackets}")

    # ---- eigenpairs ----------------------------------------------------------------------------------------------------------------------------------------
    nev = int(min(max(8, a.nev_extra + 2), a.max_nev))
    lam, vec, err = eigs_near(A, Mf, nev)
    stamp(f"eigenpairs near 0: converged {len(lam)} of {nev}; negative among them {(lam < 0).sum()} (inertia says {n_neg})")
    todo = [(k, lo, hi) for k, lo, hi in brackets if hi < 0.0 and not any(lo < l < hi for l in lam)]
    done_targets = []
    for k, lo, hi in todo:
        if any(abs(t - (lo + hi) / 2) < 1e-9 for t in done_targets):
            continue
        n_in = sum(1 for k2, lo2, hi2 in brackets if lo2 == lo and hi2 == hi)
        tgt = -float(np.sqrt(abs(lo) * abs(hi)))
        done_targets.append((lo + hi) / 2)
        lam2, vec2, err2 = eigs_near(A, Mf, min(n_in + 1, 4), target=tgt, tol=1e-8, max_it=300)
        stamp(f"eigenpairs near {tgt:.5g} (bracket {lo:.5g}..{hi:.5g}): {lam2.tolist()}")
        keep = [i for i, l in enumerate(lam2) if l < 0 and not np.any(np.isclose(lam, l, rtol=1e-6))]
        lam = np.concatenate([lam, lam2[keep]])
        vec = np.vstack([vec, vec2[keep]])
        err = np.concatenate([err, err2[keep]])
        order = np.argsort(lam)
        lam, vec, err = lam[order], vec[order], err[order]
    doc["eigs"] = {"nev_requested": nev, "lambda_omega2": lam.tolist(), "rel_error": err.tolist(), "freq_hz_positive": [float(np.sqrt(v) / (2 * np.pi)) if v > 0 else None for v in lam]}
    eta_k, eta_m = float(solver._eta_k), float(solver._eta_m)
    node_of_dof = free // dpn
    comp_of_dof = free % dpn
    zf = Xb[:, 2]
    modes = []
    saved = {}
    for i, l in enumerate(lam):
        if l >= 0 and i >= int((lam < 0).sum()) + 3:
            break
        phi = vec[i]
        full = np.zeros(n_full)
        full[free] = phi
        P6 = full.reshape(-1, dpn)
        w = (P6**2).sum(1)
        order = np.argsort(-w)
        cum = np.cumsum(w[order]) / w.sum()
        k90 = int(np.searchsorted(cum, 0.9)) + 1
        sup = order[:k90]
        qM = float(phi @ (Mf @ phi))
        qK, qG, qS = (float(phi @ (X @ phi)) for X in (Kf, KGf, KSPf))
        kappa = qK / qM
        rec: dict = {"index": i, "omega2": float(l), "rayleigh": {"K": qK / qM, "K_G": qG / qM, "K_SP": qS / qM, "sum": (qK + qG + qS) / qM}}
        if l < 0:
            g = float(np.sqrt(-l))
            c = eta_k * kappa + eta_m
            rec["growth_rate_undamped_per_s"] = g
            rec["efold_s_undamped"] = 1.0 / g
            rec["modal_damping_c_per_s"] = c
            rec["growth_rate_rayleigh_per_s"] = float((-c + np.sqrt(c * c - 4.0 * l)) / 2.0)
        else:
            rec["freq_hz"] = float(np.sqrt(l) / (2 * np.pi))
        cls_w = {c_: float(w[node_class == c_].sum() / w.sum()) for c_ in ("skin", "cap_ring", "web_only", "web_skin_joint")}
        rec.update({"n_support_nodes_90pct": k90, "z_support_min_max": [float(zf[sup].min()), float(zf[sup].max())], "z_weighted_mean": float((w * zf).sum() / w.sum()),
                    "weight_share_by_node_class": cls_w, "support_node_class_counts": {c_: int((node_class[sup] == c_).sum()) for c_ in ("skin", "cap_ring", "web_only", "web_skin_joint")},
                    "weight_share_on_web_free_end_nodes": float(w[sorted(web_end_nodes)].sum() / w.sum()) if web_end_nodes else 0.0, "weight_share_on_web_last_row_nodes": float(w[wl].sum() / w.sum()) if len(wl) else 0.0,
                    "weight_share_on_cap_ring_nodes": float(w[cap_nodes].sum() / w.sum()) if len(cap_nodes) else 0.0,
                    "dof_family_share": {"translation": float((P6[:, :3] ** 2).sum() / (P6**2).sum()), "rotation": float((P6[:, 3:] ** 2).sum() / (P6**2).sum())},
                    "probe_node": {"id": a.node, "weight_share": float(w[a.node] / w.sum()), "rank": int((w > w[a.node]).sum()), "in_support_90pct": bool(a.node in set(int(s) for s in sup)),
                                   "z_blade": float(zf[a.node]), "class": str(node_class[a.node])}})
        sup_te = te_distance(Xb, sup[: min(len(sup), 400)])
        rec["te_distance_median_support"] = float(np.median(sup_te))
        elem_w = np.zeros(ne)
        for k, c in enumerate(conn):
            elem_w[k] = w[c].sum() / len(c)
        topn = order[:8]
        top = []
        for nid in topn:
            top.append({"node": int(nid), "weight_share": float(w[nid] / w.sum()), "z_blade": float(zf[nid]), "xyz_blade": Xb[nid].round(5).tolist(), "class": str(node_class[nid]),
                        "te_distance": float(te_distance(Xb, np.array([nid]))[0]),
                        "dof_amp_rel": (P6[nid] / np.abs(P6[nid]).max()).round(4).tolist(),
                        "elements": [{"id": int(k), "surface": str(surf[k]), "n_nodes": len(conn[k]), "thickness_mm": float(thick[k] * 1e3), "layup_set": str(elem_layup[k]),
                                      "layers_mat_mm_deg": [[m, round(t * 1e3, 4), ang] for m, t, ang in sections[elem_layup[k]]], **elem_metrics(k)} for k in attach[nid]]})
        rec["top_nodes"] = top
        top_el = np.argsort(-elem_w)[:8]
        rec["top_elements_by_mean_node_weight"] = [{"id": int(k), "surface": str(surf[k]), "thickness_mm": float(thick[k] * 1e3), **elem_metrics(k)} for k in top_el]
        modes.append(rec)
        if l < 0:
            saved[f"phi_{i}"] = full
    doc["modes"] = modes
    doc["negative_modes"] = int((lam < 0).sum())
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"written {a.out}")
    if a.save_modes is not None and saved:
        saved["free"] = free
        saved["X_blade"] = Xb
        np.savez(a.save_modes, **saved)
        stamp(f"modes saved {a.save_modes}")
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(0)  # the N8 test finished its work and then hung in interpreter / MPI finalisation


if __name__ == "__main__":
    sys.exit(main())
