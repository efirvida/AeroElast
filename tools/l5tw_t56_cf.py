"""L5 two-way T56 follow-up F3 (README F.3): the centrifugal TL ramp with saved states, the lowest eigenvalues of its tangent, and where the Newton residual of the failing step concentrates.

Same problem and tools as ``tools/l5tw_t56_nl.py`` (total-Lagrangian ``f_int`` / ``K_T`` of the Rust assembler, production ``f_cf0`` and ``K_SP``, ``mu = omega^2 / omega_rated^2`` scales both, full Newton of ``l5tw_t8_core``, MUMPS LU of
``l5tw_t8_run.TangentSolver``, tolerances as R.4) on the N20 mesh of the T51 run (``build_shell_from_run_case``; the aero load is not needed here).  Stages in one job:

1. the ramp ``mu`` = 0.1, 0.25, 0.5, 0.625, 0.65625 (``--targets``), every converged state saved (``$WORK/u_mu*.npy``);
2. at each of ``--eig-mus`` the ``--nev`` lowest eigenvalues ``nu`` of ``K_T(u) + mu K_SP`` against ``D = |diag K_T(0)|`` (dimensionless ``K x = nu D x``, SLEPc shift-invert at 0) and where each eigenvector lives
   (``l5tw_t56_kg.mode_summary``: span range, te / cap / le / web-junction / beyond-the-web-end shares);
3. the failing step ``--fail-mu`` (0.6875) from the last state with ``--fail-its`` Newton iterations: the per-node residual at its start and at its largest iterate (node, z, region, share of |R|^2 within +-1 m, translational vs
   rotational DOF share).

    scripts/aeroenv.sh python -u tools/l5tw_t56_cf.py run --run <T51 run dir> --snap <snap> --workdir <dir>

Writes ``logs/l5_twoway/t56/cf/cf_n20.json`` (a partial file after every stage).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t33_twist_diag as T33  # noqa: E402
import l5tw_t39_prestress as T39P  # noqa: E402
import l5tw_t56_core as C  # noqa: E402
import l5tw_t56_kg as KG  # noqa: E402
import l5tw_t8_core as C8  # noqa: E402
import l5tw_t8_run as R8  # noqa: E402

OUT = REPO / "logs/l5_twoway/t56/cf"
TARGETS = (0.1, 0.25, 0.5, 0.625, 0.65625)


def tangent_modes(asm, u, mu: float, Ksp, d_scale, free, nev: int, summarise) -> dict:
    """Lowest ``nev`` eigenvalues of ``(K_T(u) + mu K_SP) x = nu D x`` on the free DOFs (SLEPc GHEP, shift-invert at 0, LU), with the location of each eigenvector."""
    from petsc4py import PETSc
    from scipy.sparse import coo_matrix, diags
    from slepc4py import SLEPc

    n = asm.dofs_count
    r, c, v = asm._rust.assemble_kt(np.ascontiguousarray(u))
    KT = (coo_matrix((v, (r, c)), shape=(n, n)).tocsr() + mu * Ksp).tocsr()
    A = KT[free][:, free]
    A = ((A + A.T) * 0.5).tocsr()
    B = diags(d_scale[free]).tocsr()
    Ap, Bp = T39P.to_petsc(A), T39P.to_petsc(B)
    eps = SLEPc.EPS().create(PETSc.COMM_SELF)
    eps.setOperators(Ap, Bp)
    eps.setProblemType(SLEPc.EPS.ProblemType.GHEP)
    eps.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_REAL)
    eps.setTarget(0.0)
    eps.setDimensions(nev, max(4 * nev, 24))
    eps.setTolerances(1e-7, 800)
    st = eps.getST()
    st.setType(SLEPc.ST.Type.SINVERT)
    ksp = st.getKSP()
    ksp.setType("preonly")
    ksp.getPC().setType("lu")
    ksp.getPC().setFactorSolverType("mumps")
    eps.setFromOptions()
    eps.solve()
    vec = Ap.createVecs()[0]
    modes = []
    for i in range(eps.getConverged()):
        eps.getEigenvector(i, vec)
        full = np.zeros(n)
        full[free] = vec.getArray()
        modes.append({"nu": float(eps.getEigenvalue(i).real), **summarise(full)})
    modes.sort(key=lambda m: m["nu"])
    return {"n_converged": len(modes), "modes": modes}


def cmd_run(a) -> int:
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    T33.use_snapshot(a.snap)
    KG.widen_t39()
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    import l5tw_t5f_cross as X5F
    from aeroelast.core.mesh.cone import cone_directions
    from scipy.sparse import coo_matrix

    mesh, asm, info = X5F.build_shell_from_run_case(a.run / "case/solid.yaml", X5F.CONE)
    dpn, n_dof, n_node = asm.dofs_per_node, asm.dofs_count, mesh.node_count
    Xc = np.asarray(mesh.coords_array, float)
    span = np.asarray(cone_directions(X5F.CONE, (0.0, 0.0, 1.0))[0], float)
    lc = T39P.light_case(mesh, asm, Xc, span)
    _K_eff, free, f_cf0 = X5.rotating_system(asm, mesh, bp)
    mr, _, mv = asm._rust.assemble_m()
    nodal_m = C8.lumped_translational_mass(np.asarray(mr), np.asarray(mv), dpn, n_node)
    ksp = tuple(np.asarray(v) for v in C8.ksp_coo(nodal_m, dpn, bp.AXIS, X5.OMEGA))
    Ksp = coo_matrix((ksp[2], (ksp[0], ksp[1])), shape=(n_dof, n_dof)).tocsr()
    fint = lambda u: np.asarray(asm._rust.assemble_fint(np.ascontiguousarray(u), True), float)  # noqa: E731
    solver = R8.TangentSolver(asm, ksp)
    fnorm = float(np.linalg.norm(f_cf0[free]))
    outer = np.unique([mesh.node_id_to_index[n] for e in mesh.element_sets["allOuterShellEls"].elements for n in e.node_ids])
    zn = Xc @ span
    frames = T39P.slab_frames(lc, outer, zn[outer])
    te_nodes, te_pos = T39P.te_node_set(lc, outer, zn, frames)
    summarise = lambda full: KG.mode_summary(full, dpn, lc, frames, outer, zn, te_nodes, te_pos)  # noqa: E731
    r0, c0, v0 = asm._rust.assemble_kt(np.zeros(n_dof))
    d_scale = np.abs(coo_matrix((v0, (r0, c0)), shape=(n_dof, n_dof)).diagonal())
    d_scale[d_scale == 0] = 1.0
    stamp(f"{info['describe']} -> shell nodes {n_node}; {len(free)} free DOFs; |f_cf0| {fnorm:.3e}")
    a.workdir.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    doc = {"mesh": info, "aeroelast": sys.modules["aeroelast"].__file__, "targets": list(a.targets), "rtol": 1e-8, "etol": R8.ETOL, "max_it": R8.MAX_IT, "steps": [], "eig": {}}

    def save():
        doc["elapsed_s"] = time.time() - t0
        (OUT / "cf_n20.json").write_text(json.dumps(doc, indent=1) + "\n")

    state = {"u": np.zeros(n_dof), "mu": 0.0}

    def corrector(u_start, mu, max_it):
        solver.ksp_triplets = (ksp[0], ksp[1], mu * ksp[2])
        out = C8.newton(u_start, lambda u: fint(u) - mu * f_cf0 + mu * (Ksp @ u), solver, free, ref_norm=mu * fnorm, rtol=1e-8, etol=R8.ETOL, max_it=max_it, stall_rel=1e-6,
                        log=lambda it, r, e: stamp(f"  mu={mu:g} it {it} |R|/(mu|f|) {r}") if r is not None else None)
        doc["steps"].append({"mu": float(mu), "from_mu": state["mu"], "converged": bool(out["converged"]), "iterations": out["iterations"], "rel_history": [h / (mu * fnorm) for h in out["history"]]})
        if out["converged"]:
            state["u"], state["mu"] = out["u"], float(mu)
            np.save(a.workdir / f"u_mu{mu:.5f}.npy", out["u"])
        save()
        return out

    march = C8.march(corrector, np.zeros(n_dof), 0.0, list(a.targets), max_it=R8.MAX_IT, max_halvings=8)
    doc["march"] = {"converged": bool(march["converged"]), "mu": march["lam"], "halvings": march["halvings"]}
    stamp(f"ramp: {doc['march']}")
    save()
    # F.3 (2): tangent eigenvalues along the saved states
    for mu in a.eig_mus:
        p = a.workdir / f"u_mu{mu:.5f}.npy"
        if not p.exists():
            continue
        res = tangent_modes(asm, np.load(p), mu, Ksp, d_scale, free, a.nev, summarise)
        doc["eig"][f"{mu:.5f}"] = res
        stamp(f"tangent eigenvalues at mu={mu:g}: nu {np.round([m['nu'] for m in res['modes']], 5).tolist()}; z of largest node {[round(m['z_of_largest_node'], 1) for m in res['modes']]}")
        save()
    # F.3 (3): the failing step from the last converged state
    u_last, mu_last = state["u"], state["mu"]
    mu = float(a.fail_mu)
    solver.ksp_triplets = (ksp[0], ksp[1], mu * ksp[2])
    seen = []

    def residual(u):
        R = fint(u) - mu * f_cf0 + mu * (Ksp @ u)
        seen.append((float(np.linalg.norm(R[free])), R.copy()))
        return R

    out = C8.newton(u_last, residual, solver, free, ref_norm=mu * fnorm, rtol=1e-8, etol=R8.ETOL, max_it=a.fail_its, stall_rel=1e-6, log=lambda it, r, e: stamp(f"  fail mu={mu:g} it {it} |R|/(mu|f|) {r}") if r is not None else None)
    norms = [s[0] for s in seen]
    k_big = int(np.argmax(norms))
    loc = {}
    for tag, R in (("start", seen[0][1]), ("largest_iterate", seen[k_big][1])):
        Rf = np.zeros_like(R)
        Rf[free] = R[free]
        per_node = np.linalg.norm(Rf.reshape(-1, dpn), axis=1)
        trans = float((Rf.reshape(-1, dpn)[:, :3] ** 2).sum() / max((Rf**2).sum(), 1e-300))
        sm = summarise(Rf)
        loc[tag] = {**C.residual_localisation(per_node, zn), "translational_dof_share": trans, "iterate": 0 if tag == "start" else k_big, "norm_over_mu_fnorm": (norms[0] if tag == "start" else norms[k_big]) / (mu * fnorm),
                    "region_energy_share": sm["energy_share_by_region"], "z_range_90pct": sm["z_range_90pct_energy"]}
    doc["failing_step"] = {"mu": mu, "from_mu": mu_last, "converged": bool(out["converged"]), "iterations": out["iterations"], "rel_history": [h / (mu * fnorm) for h in norms], "localisation": loc}
    stamp(f"failing step localisation: {json.dumps({k: {x: v[x] for x in ('node', 'z', 'share_within')} for k, v in loc.items()})}")
    save()
    return 0


def cmd_restricted(a) -> int:
    """README F.3b (post hoc): the lowest ``nu`` of the tangent restricted to the DOFs of the nodes at blade z >= ``--zmin`` (rest held), at the saved states of ``--states-dir`` (written by ``run``)."""
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    T33.use_snapshot(a.snap)
    KG.widen_t39()
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    import l5tw_t5f_cross as X5F
    from aeroelast.core.mesh.cone import cone_directions
    from scipy.sparse import coo_matrix

    mesh, asm, info = X5F.build_shell_from_run_case(a.run / "case/solid.yaml", X5F.CONE)
    dpn, n_dof, n_node = asm.dofs_per_node, asm.dofs_count, mesh.node_count
    Xc = np.asarray(mesh.coords_array, float)
    span = np.asarray(cone_directions(X5F.CONE, (0.0, 0.0, 1.0))[0], float)
    lc = T39P.light_case(mesh, asm, Xc, span)
    _K_eff, free, _f_cf0 = X5.rotating_system(asm, mesh, bp)
    mr, _, mv = asm._rust.assemble_m()
    nodal_m = C8.lumped_translational_mass(np.asarray(mr), np.asarray(mv), dpn, n_node)
    ksp = tuple(np.asarray(v) for v in C8.ksp_coo(nodal_m, dpn, bp.AXIS, X5.OMEGA))
    Ksp = coo_matrix((ksp[2], (ksp[0], ksp[1])), shape=(n_dof, n_dof)).tocsr()
    outer = np.unique([mesh.node_id_to_index[n] for e in mesh.element_sets["allOuterShellEls"].elements for n in e.node_ids])
    zn = Xc @ span
    frames = T39P.slab_frames(lc, outer, zn[outer])
    te_nodes, te_pos = T39P.te_node_set(lc, outer, zn, frames)
    summarise = lambda full: KG.mode_summary(full, dpn, lc, frames, outer, zn, te_nodes, te_pos)  # noqa: E731
    r0, c0, v0 = asm._rust.assemble_kt(np.zeros(n_dof))
    d_scale = np.abs(coo_matrix((v0, (r0, c0)), shape=(n_dof, n_dof)).diagonal())
    d_scale[d_scale == 0] = 1.0
    node_of = np.arange(n_dof) // dpn
    sub = np.intersect1d(free, np.flatnonzero((zn[node_of] >= a.zmin) & (zn[node_of] <= a.zmax)))
    stamp(f"{info['describe']}; restricted to z in [{a.zmin}, {a.zmax}] m: {len(sub)} of {len(free)} free DOFs")
    doc = {"zmin": a.zmin, "zmax": a.zmax, "dofs": int(len(sub)), "eig": {}}
    mus = []
    for mu in a.eig_mus:
        p = a.states_dir / f"u_mu{mu:.5f}.npy"
        res = tangent_modes(asm, np.load(p), mu, Ksp, d_scale, sub, a.nev, summarise)
        doc["eig"][f"{mu:.5f}"] = res
        mus.append(mu)
        stamp(f"restricted tangent eigenvalues at mu={mu:g}: nu {[f'{m['nu']:.4e}' for m in res['modes']]}; z of largest node {[round(m['z_of_largest_node'], 1) for m in res['modes']]}")
        (OUT / f"cf_n20_restricted_{a.zmin:g}_{a.zmax:g}.json").write_text(json.dumps(doc, indent=1) + "\n")
    doc["trend"] = C.nu_trend(mus, [doc["eig"][f"{m:.5f}"]["modes"][0]["nu"] for m in mus])
    stamp(f"trend: {doc['trend']}")
    (OUT / f"cf_n20_restricted_{a.zmin:g}_{a.zmax:g}.json").write_text(json.dumps(doc, indent=1) + "\n")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--run", type=Path, required=True)
    r.add_argument("--snap", type=Path, required=True)
    r.add_argument("--workdir", type=Path, required=True)
    r.add_argument("--targets", nargs="+", type=float, default=list(TARGETS))
    r.add_argument("--eig-mus", nargs="+", type=float, default=[0.1, 0.5, 0.625, 0.65625])
    r.add_argument("--nev", type=int, default=4)
    r.add_argument("--fail-mu", type=float, default=0.6875)
    r.add_argument("--fail-its", type=int, default=9)
    r.set_defaults(fn=cmd_run)
    q = sub.add_parser("restricted", help="F.3b: the tangent restricted to the tip zone at the saved states")
    q.add_argument("--run", type=Path, required=True)
    q.add_argument("--snap", type=Path, required=True)
    q.add_argument("--states-dir", type=Path, required=True)
    q.add_argument("--zmin", type=float, default=105.0)
    q.add_argument("--zmax", type=float, default=1e9)
    q.add_argument("--eig-mus", nargs="+", type=float, default=[0.1, 0.5, 0.625, 0.65625])
    q.add_argument("--nev", type=int, default=4)
    q.set_defaults(fn=cmd_restricted)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
