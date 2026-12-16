"""L5 two-way T56 Part B (README B.1 / B.2): the total-Lagrangian static march of the rotating blade on the SAME clamped, coned N20 mesh and the SAME frozen T51 loads as the static twin.

Problem (``tools/l5tw_t8_core`` docstring): ``R(u, lam) = f_int(u) - f_cf0 + K_SP u - lam f_aero = 0`` on the free DOFs, ``f_int`` / ``K_T`` the total-Lagrangian internal force and tangent of the Rust assembler, ``f_cf0`` the production
centrifugal load, ``K_SP`` the production spin-softening block, ``f_aero`` a fixed-direction (dead) nodal field: ``o`` = the stored T51 nodal mean (production), ``oc`` = its cap-only redistribution (A.4 ii).  Full Newton, one
MUMPS LU per iteration (``l5tw_t8_run.TangentSolver``), load targets ``--targets`` (a failing step is halved up to 8 times).  The centrifugal state ``u0`` (lam = 0) is solved first.  Every converged state is saved in ``$WORK`` and
logged; at a failure the node / z of the largest residual of the failing step is recorded.  Fields for the reads (``tools/l5tw_t56_reads.py``): ``nl_n20_<label>_lam<L>.npz`` = ``u0 + (u(L) - u0) / L`` (the state rescaled to unit
aero load: ``L = 1`` is the nonlinear field itself, ``L = 0.01`` is BeamDyn's "linear"), in the node order of the T51 means; ``nl_n20_<label>_u0.npz`` the centrifugal state.

    scripts/aeroenv.sh python -u tools/l5tw_t56_nl.py march --run <T51 run dir> --like logs/l5_twoway/t51/means.npz --snap <snap> --loads o|oc --label <name> --targets 0.01 0.05 ... 1.0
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
import l5tw_t35_static_proxy as T35P  # noqa: E402
import l5tw_t36_te_mode as T36M  # noqa: E402
import l5tw_t56_core as C  # noqa: E402
import l5tw_t56_twin as TW  # noqa: E402
import l5tw_t8_core as C8  # noqa: E402
import l5tw_t8_run as R8  # noqa: E402
import l5tw_t9_core as C9  # noqa: E402

OUT = REPO / "logs/l5_twoway/t56/nl"
DEFAULT_TARGETS = (0.01, 0.02, 0.03, 0.04, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
CF_TARGETS = (0.1, 0.25, 0.5, 0.75, 1.0)
EPS = 0.01  # README B.1: BeamDyn's "linear" scale


def make_newton(kind: str):
    """``C8.newton`` (full Newton, the pre-set) or the T9 Newton with backtracking line search (``l5tw_t9_core.newton_ls``) with the same signature and result."""
    if kind == "full":
        return C8.newton

    def ls(u0, residual, solve, free, ref_norm, rtol=1e-6, etol=1e-12, max_it=20, blow_up=1e6, stall_rel=0.0, log=None):
        hook = None if log is None else (lambda it, u, R, r: log(it, r / ref_norm if ref_norm else float("nan"), None))
        return C9.newton_ls(u0, residual, solve, free, ref_norm, rtol=rtol, etol=etol, max_it=max_it, blow_up=blow_up, stall_rel=stall_rel, line_search=True, on_iter=hook)

    return ls


def cmd_march(a) -> int:
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    newton = make_newton(a.newton)
    case = T35P.build_case(a, stamp)
    mesh, asm, Xc, order = case.mesh, case.asm, case.Xc, case.order
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    from aeroelast.solvers.bem.force_projection import mesh_corner_edges

    like = np.load(a.like)
    f_o = np.zeros((mesh.node_count, 3))
    f_o[order] = like["F"]
    if a.loads == "oc":
        web_elements = [e for name, m in mesh.element_sets.items() if name.endswith("_SW") or name == "allWebEls" for e in m.elements]
        case.web_nodes = np.unique(mesh_corner_edges(mesh, web_elements))
        regs = T36M.strip_regions(case)
        f3 = TW.variant_loads(case, regs, f_o, with_q=False)[0]["c"]
    else:
        f3 = f_o
    dpn, n_dof, n_node = asm.dofs_per_node, asm.dofs_count, mesh.node_count
    K_eff, free, f_cf0 = X5.rotating_system(asm, mesh, bp)
    mr, _, mv = asm._rust.assemble_m()
    nodal_m = C8.lumped_translational_mass(np.asarray(mr), np.asarray(mv), dpn, n_node)
    ksp = tuple(np.asarray(v) for v in C8.ksp_coo(nodal_m, dpn, bp.AXIS, X5.OMEGA))
    from scipy.sparse import coo_matrix

    Ksp = coo_matrix((ksp[2], (ksp[0], ksp[1])), shape=(n_dof, n_dof)).tocsr()
    centre = np.array([0.0, 0.0, -X5.HUB])
    f_prod = np.asarray(asm.assemble_centrifugal_load(X5.OMEGA, bp.AXIS, centre), float)
    xc = np.zeros(n_dof)
    for d in range(3):
        xc[d::dpn] = Xc[:, d] - centre[d]
    consistency = float(np.linalg.norm(f_cf0 + Ksp @ xc) / np.linalg.norm(f_cf0))
    stamp(f"K_eff assembled ({n_dof} dofs, {len(free)} free); |f_cf0 + K_SP (x - c)| / |f_cf0| = {consistency:.2e}; production assemble_centrifugal_load vs f_cf0: {np.linalg.norm(f_prod - f_cf0) / np.linalg.norm(f_cf0):.2e}")
    f_aero = T36M.dof_vector(asm, f3)
    fnorm = float(np.linalg.norm(f_aero[free]))
    solver = R8.TangentSolver(asm, ksp)
    fint = lambda u: np.asarray(asm._rust.assemble_fint(np.ascontiguousarray(u), True), float)  # noqa: E731
    res = C8.make_residual(fint, f_cf0, lambda u: Ksp @ u, f_aero)
    work = a.workdir
    work.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    doc = {"label": a.label, "loads": a.loads, "run": str(a.run), "mesh": case.info, "aeroelast": case.su.aeroelast_file, "targets": list(a.targets), "rtol": R8.RTOL, "etol": R8.ETOL, "stall_rel": R8.STALL,
           "max_it": a.max_it, "newton": a.newton, "f_cf0_vs_ksp_rel": consistency, "f_aero_norm_free_N": fnorm, "steps": [], "stop": None}

    def dump():
        doc["elapsed_s"] = time.time() - t0
        doc["factorisations"], doc["factor_s"] = solver.n_factor, solver.t_factor
        (OUT / f"nl_{a.label}.json").write_text(json.dumps(doc, indent=1) + "\n")

    def save_field(path: Path, u: np.ndarray) -> None:
        np.savez(path, X=Xc[order], U=T36M.node_field(asm, u)[order], F=f3[order], strips=like["strips"], strip_cols=like["strip_cols"], times=like["times"])

    # centrifugal state: a single full-load Newton step from zero DIVERGES on this mesh (attempt 1, nl_o_attempt1_centrifugal_single_step.json), so the rotor speed is ramped:
    # mu = omega^2 / omega_rated^2 scales both f_cf0 and K_SP (R = f_int - mu f_cf0 + mu K_SP u), Newton per step, a failing step is halved.
    cf_steps = []
    cf_state = {"u": np.zeros(n_dof), "mu": 0.0}

    def cf_corrector(u_start, mu, max_it):
        solver.ksp_triplets = (ksp[0], ksp[1], mu * ksp[2])
        out = newton(u_start, lambda u: fint(u) - mu * f_cf0 + mu * (Ksp @ u), solver, free, ref_norm=mu * float(np.linalg.norm(f_cf0[free])), rtol=1e-8, etol=R8.ETOL, max_it=max_it,
                        stall_rel=1e-6, log=lambda it, r, e: stamp(f"  cf mu={mu:g} it {it} |R|/(mu|f_cf|) {r}  energy {e}") if r is not None else None)
        cf_steps.append({"mu": float(mu), "from_mu": cf_state["mu"], "converged": bool(out["converged"]), "iterations": out["iterations"],
                         "rel_history": [h / (mu * float(np.linalg.norm(f_cf0[free]))) for h in out["history"]]})
        if out["converged"]:
            cf_state["u"], cf_state["mu"] = out["u"], float(mu)
        doc["cf_steps"] = cf_steps
        dump()
        return out

    if a.cache_u0 is not None and a.cache_u0.exists():
        cfm = {"converged": True, "u": np.load(a.cache_u0), "halvings": 0}
        cf_state["mu"] = 1.0
        stamp(f"centrifugal state read from {a.cache_u0} (a state converged by a previous job; its equilibrium is checked below)")
        r_chk = float(np.linalg.norm((fint(cfm["u"]) - f_cf0 + Ksp @ cfm["u"])[free]) / np.linalg.norm(f_cf0[free]))
        doc["cache_u0_residual"] = r_chk
        stamp(f"|R(u0)| / |f_cf| = {r_chk:.2e}")
        if not r_chk < 1e-6:
            raise RuntimeError("cached centrifugal state is not an equilibrium")
    else:
        cfm = C8.march(cf_corrector, np.zeros(n_dof), 0.0, list(a.cf_targets), max_it=a.max_it, max_halvings=8)
    solver.ksp_triplets = ksp
    out0 = {"converged": bool(cfm["converged"]), "iterations": sum(s_["iterations"] for s_ in cf_steps), "history": [s_["rel_history"][-1] for s_ in cf_steps if s_["converged"]], "u": cfm["u"]}
    doc["centrifugal"] = {"converged": out0["converged"], "iterations": out0["iterations"], "march_mu_reached": cf_state["mu"], "halvings": cfm["halvings"]}
    stamp(f"centrifugal state converged={out0['converged']} mu reached {cf_state['mu']:g} its={out0['iterations']} (factorisations {solver.n_factor}, {solver.t_factor:.0f} s)")
    dump()
    if not out0["converged"]:
        doc["stop"] = {"where": "centrifugal state", "mu_reached": cf_state["mu"]}
        dump()
        return 4
    u0 = out0["u"]
    save_field(OUT / f"nl_n20_{a.label}_u0.npz", u0)
    np.save(work / "u0.npy", u0)
    if a.cache_u0 is not None and not a.cache_u0.exists():
        a.cache_u0.parent.mkdir(parents=True, exist_ok=True)
        np.save(a.cache_u0, u0)
    state = {"u": u0, "lam": 0.0}

    def corrector(u_start, lam, max_it):
        hist = []
        stamp(f"  corrector to lam={lam:g}")
        out = newton(u_start, lambda u: res(u, lam), solver, free, ref_norm=lam * fnorm, rtol=R8.RTOL, etol=R8.ETOL, max_it=max_it, stall_rel=R8.STALL,
                        log=lambda it, r, e: (hist.append((it, r)) if r is not None else None, stamp(f"    it {it} |R|/(lam|f|) {r}  energy {e}")))
        doc["steps"].append({"lam": float(lam), "from_lam": float(state["lam"]), "converged": bool(out["converged"]), "iterations": out["iterations"], "rel_history": [h / (lam * fnorm) for h in out["history"]],
                             "stalled": bool(out.get("stalled")), "t_s": time.time() - t0})
        if out["converged"]:
            state["u"], state["lam"] = out["u"], float(lam)
            np.save(work / f"u_lam{lam:.5f}.npy", out["u"])
        dump()
        if time.time() - t0 > a.budget_s:
            raise TimeoutError(f"time budget {a.budget_s} s reached after lam {state['lam']}")
        return out

    try:
        march = C8.march(corrector, u0, 0.0, list(a.targets), max_it=a.max_it, max_halvings=8)
        doc["march"] = {"converged": bool(march["converged"]), "halvings": march["halvings"], "attempts": march["attempts"], "lam": march["lam"]}
    except TimeoutError as exc:
        doc["march"] = {"converged": False, "budget": str(exc), "lam": state["lam"]}
    stop = C.march_stop([{"lam": s["lam"], "converged": s["converged"]} for s in doc["steps"]])
    doc["stop"] = stop
    stamp(f"march: {doc['march']}; reached lam {stop['reached_lam']:g}, failed lam {stop['failed_lam']}")
    if stop["failed_lam"] is not None:
        lam_f = stop["failed_lam"]
        R = res(state["u"], lam_f)
        per_node = np.abs(R).reshape(-1, dpn).max(axis=1)
        k = int(np.argmax(per_node))
        Xb, _ = T33.F.blade_frame_fields(Xc, np.zeros_like(Xc), T33.PRECONE)
        doc["residual_at_failure_start"] = {"node": k, "z_blade_m": float(Xb[k, 2]), "loaded": bool(np.any(f3[k] != 0.0)), "max_abs": float(per_node[k])}
        stamp(f"largest residual at the start of the failing step: {doc['residual_at_failure_start']}")
    # fields for the reads: every saved state rescaled to unit aero load (lam = 1 is the field itself)
    ok = [s["lam"] for s in doc["steps"] if s["converged"]]
    doc["fields"] = []
    for lam in sorted(set(round(v, 6) for v in ok)):
        p = work / f"u_lam{lam:.5f}.npy"
        if not p.exists():
            continue
        if lam in (EPS, 1.0) or lam == max(ok) or a.save_all:
            save_field(OUT / f"nl_n20_{a.label}_lam{lam:g}.npz", C.lin_field(u0, np.load(p), lam))
            doc["fields"].append(lam)
    dump()
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("march", help="SLURM stage: centrifugal state and aero load march")
    m.add_argument("--run", type=Path, required=True)
    m.add_argument("--like", type=Path, required=True)
    m.add_argument("--strips-from", type=Path, default=None)
    m.add_argument("--snap", type=Path, required=True)
    m.add_argument("--loads", choices=("o", "oc"), required=True)
    m.add_argument("--label", required=True)
    m.add_argument("--targets", nargs="+", type=float, default=list(DEFAULT_TARGETS))
    m.add_argument("--cf-targets", nargs="+", type=float, default=list(CF_TARGETS), help="rotor-speed ramp mu = omega^2 / omega_rated^2")
    m.add_argument("--workdir", type=Path, required=True)
    m.add_argument("--budget-s", type=float, default=6.5 * 3600)
    m.add_argument("--save-all", action="store_true")
    m.add_argument("--newton", choices=("full", "ls"), default="full", help="full Newton (pre-set, README B.1) or Newton with backtracking line search (the T9 variant)")
    m.add_argument("--max-it", type=int, default=R8.MAX_IT, help="Newton iterations per step (pre-set: 25)")
    m.add_argument("--cache-u0", type=Path, default=None, help="centrifugal state (.npy, converged by a previous job) to start from; written there when absent")
    m.set_defaults(fn=cmd_march)
    a = ap.parse_args(argv)
    if a.strips_from is None:
        a.strips_from = a.like
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
