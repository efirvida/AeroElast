"""L5 two-way T8 (S2 S5, user L12): the existing total-Lagrangian static path driven on the rotating IEA-15 shell blade under the min-norm rated load.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l5tw_t8_run.py <N> <out.json> --sonata <blade.dat> \
        [--states parked rot] [--channels full a] [--scales 0.001 0.01 0.25 0.5 1] [--no-bd]

Reads no ``src/`` it does not import; it only calls APIs that exist (``MeshAssembler._rust.assemble_fint(u, True)`` / ``assemble_kt(u)``,
``assemble_centrifugal_load``, ``assemble_m``), through ``tools/l5tw_t8_core.newton`` (full Newton, one MUMPS factorisation per iteration).
Problem (blade frame, clamped root, ``tools/l5tw_t8_core`` docstring): ``f_int(u) - f_cf0 + K_SP u = lam f_aero`` with the production
centrifugal load and spin-softening block at the rated speed (``--states rot``; ``parked`` = omega 0, no centrifugal), the aero load a FIXED-
direction (dead) nodal load, the same convention as BeamDyn's point loads (global = root frame at the quasi-static initialisation).
Loads: ``full`` = the min-norm production load, ``a`` = its strip force at the BeamDyn reference axis (the force channel of L11, no moment).

Per (state, channel): the centrifugal state ``u0`` (lam = 0), then a continuation through the scales; every result is the aero increment
``du = u(lam) - u0`` read on the actual field (twist on the 0.5 m strips by the production read, tip flap / edge at the TipNodes) and divided by
``lam`` (BeamDyn's ``(x(s) - x0) / s``).  The linear references of the same run: ``K_eff = K + K_G + K_SP`` (rot) and ``K`` (parked) one-solve.
BeamDyn (SONATA blade, the T2/T3 construction) at the same scales and states from the same station rows.
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import l5tw_t8_core as C  # noqa: E402

DEFAULT_SCALES = [0.01, 0.05, 0.1, 0.25, 0.5, 1.0]  # BeamDyn and initial-stress update; the Newton path marches in fixed steps up to --tl-max
RTOL = 1e-6  # relative to lam |f_aero|: the residual of an aero increment, not of the centrifugal state
ETOL = 1e-10  # production StaticNonlinearSolver energy criterion
STALL = 1e-4  # round-off floor accepted below this residual (flagged "stalled")
MAX_IT = 25


class TangentSolver:
    """``solve(u, rhs, free)``: factorise ``K_T(u) + K_SP`` on the free DOFs (MUMPS LU, as ``l5tw_t2c_run.Factorized``) and solve once."""

    def __init__(self, asm, ksp_triplets):
        from petsc4py import PETSc

        self.asm, self.ksp_triplets, self.PETSc = asm, ksp_triplets, PETSc
        self.n_factor = 0
        self.t_factor = 0.0
        self.check = False  # diagnostics: relative residual |K du - rhs| / |rhs| of every solve into ``lin_resid``
        self.lin_resid: list[float] = []

    def __call__(self, u, rhs, free):
        PETSc, asm = self.PETSc, self.asm
        t0 = time.time()
        r, c, v = asm._rust.assemble_kt(np.ascontiguousarray(u))
        r = np.concatenate([np.asarray(r, np.int64), self.ksp_triplets[0]])
        c = np.concatenate([np.asarray(c, np.int64), self.ksp_triplets[1]])
        v = np.concatenate([np.asarray(v, float), self.ksp_triplets[2]])
        Kp = asm._coo_to_petsc(r, c, v)
        is_free = PETSc.IS().createGeneral(np.asarray(free).astype(PETSc.IntType), comm=asm.comm)
        K_red = Kp.createSubMatrix(is_free, is_free)
        Kp.destroy()
        ksp = PETSc.KSP().create(asm.comm)
        ksp.setOperators(K_red)
        ksp.setType("preonly")
        pc = ksp.getPC()
        pc.setType("lu")
        pc.setFactorSolverType("mumps")
        ksp.setFromOptions()
        x = PETSc.Vec().createSeq(len(free), comm=asm.comm)
        b = PETSc.Vec().createSeq(len(free), comm=asm.comm)
        b.setArray(np.asarray(rhs)[free])
        ksp.solve(b, x)
        if self.check:
            ax = K_red.createVecLeft()
            K_red.mult(x, ax)
            ax.axpy(-1.0, b)
            self.lin_resid.append(float(ax.norm() / max(b.norm(), 1e-300)))
            ax.destroy()
        du = np.zeros(asm.dofs_count)
        du[free] = x.getArray()
        for o in (x, b, ksp, K_red, is_free):
            o.destroy()
        self.n_factor += 1
        self.t_factor += time.time() - t0
        return du


def diagnose(asm, free, f, X, idx, stamp, doc, dump, d_lam=0.01, lam_max=0.12, max_it=12):
    """Why does the Newton path stall on the blade?  Parked force channel, fixed steps ``d_lam``; at the last good and the first failing state: the
    relative residual of the linear solves, the finite-difference check of ``K_T`` against ``f_int`` and the smallest scaled eigenvalue of ``K_T``."""
    n = asm.dofs_count
    empty = (np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0))
    solver = TangentSolver(asm, empty)
    solver.check = True
    fint = lambda u: np.asarray(asm._rust.assemble_fint(np.ascontiguousarray(u), True), float)  # noqa: E731
    res = C.make_residual(fint, np.zeros(n), lambda u: np.zeros(n), f)
    fn = float(np.linalg.norm(f[free]))
    u, lam, log = np.zeros(n), 0.0, []
    fail = None
    while lam < lam_max - 1e-12:
        trial = lam + d_lam
        hist = []
        solver.lin_resid.clear()
        out = C.newton(u, lambda x: res(x, trial), solver, free, ref_norm=trial * fn, rtol=1e-6, etol=1e-10, max_it=max_it, stall_rel=1e-4,
                       log=lambda it, r, e: hist.append((it, r)))
        rec = {"lam": trial, "converged": out["converged"], "iterations": out["iterations"], "history": [h for h in out["history"]],
               "lin_solve_resid": list(solver.lin_resid), "stalled": bool(out.get("stalled"))}
        log.append(rec)
        stamp(f"diag lam={trial:.3f} converged={out['converged']} its={out['iterations']} |R|/(lam|f|) {[f'{h / (trial * fn):.1e}' for h in out['history']]} "
              f"lin-solve resid {[f'{v:.1e}' for v in solver.lin_resid]}")
        if not out["converged"]:
            fail = (trial, out)
            break
        u, lam = out["u"], trial
    doc["diag"] = {"d_lam": d_lam, "steps": log, "last_good_lam": lam}
    dump()
    # FD consistency of K_T at the last good state, along random and along the load-step directions
    rows, cols, vals = asm._rust.assemble_kt(np.ascontiguousarray(u))
    from scipy.sparse import coo_matrix

    KT = coo_matrix((vals, (rows, cols)), shape=(n, n)).tocsr()
    rng = np.random.default_rng(1)
    v = np.zeros(n)
    v[free] = rng.standard_normal(len(free))
    v *= np.linalg.norm(u[free]) / np.linalg.norm(v[free]) if np.any(u) else 1.0
    fd = {}
    for eps in (1e-2, 1e-4, 1e-6):
        d = (fint(u + eps * v) - fint(u - eps * v)) / (2 * eps)
        fd[f"{eps:g}"] = float(np.linalg.norm((d - KT @ v)[free]) / np.linalg.norm((KT @ v)[free]))
    stamp(f"diag FD |dfint - K_T v| / |K_T v| at lam={lam:g}: {fd}")
    doc["diag"]["fd_rel"] = fd
    # smallest scaled eigenvalue of K_T(u*) and of K_T(0): inverse power iteration on D^-1/2 K D^-1/2 (D = diag K)
    def lam_min(u_state, its=6):
        rr, cc, vv = asm._rust.assemble_kt(np.ascontiguousarray(u_state))
        Kc = coo_matrix((vv, (rr, cc)), shape=(n, n)).tocsr()
        dg = np.sqrt(np.abs(Kc.diagonal()))
        dg[dg == 0] = 1.0
        x = np.zeros(n)
        x[free] = np.random.default_rng(2).standard_normal(len(free))
        mu = float("nan")
        for _ in range(its):
            x /= np.linalg.norm(x[free])
            y = solver(u_state, x / dg, free) / dg  # (D^-1/2 K D^-1/2)^-1 x  with the solver's K_T(u_state)
            mu = float(x[free] @ y[free])
            x = y
        return 1.0 / mu
    doc["diag"]["lam_min_scaled"] = {"K_T(0)": lam_min(np.zeros(n)), f"K_T(u*)": lam_min(u)}
    stamp(f"diag smallest scaled eigenvalue: {doc['diag']['lam_min_scaled']}")
    if fail is not None:
        trial, _out = fail
        R = res(u, trial)
        loaded = np.zeros(n, bool)
        loaded[np.nonzero(f)[0]] = True
        node = np.abs(R).reshape(-1, asm.dofs_per_node).max(1)
        k = int(np.argmax(node))
        doc["diag"]["residual_at_failure_start"] = {"max_node_z": float(X[k, 2]), "max_node_is_loaded": bool(loaded.reshape(-1, asm.dofs_per_node)[k].any())}
        stamp(f"diag residual of the failing step at its start: node {k} z={X[k, 2]:.2f} loaded={doc['diag']['residual_at_failure_start']['max_node_is_loaded']}")
    dump()


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("N")
    ap.add_argument("out", type=Path)
    ap.add_argument("--sonata", type=Path, required=True)
    ap.add_argument("--states", nargs="+", default=["parked", "rot"], choices=["parked", "rot"])
    ap.add_argument("--channels", nargs="+", default=["full", "a"], choices=["full", "a"])
    ap.add_argument("--scales", nargs="+", type=float, default=DEFAULT_SCALES)
    ap.add_argument("--no-bd", action="store_true", help="same as dropping bd from --modes")
    ap.add_argument("--modes", nargs="+", default=["tl", "kg", "bd"], choices=["tl", "kg", "bd"],
                    help="tl = total-Lagrangian Newton (fixed steps), kg = initial-stress (K_G) fixed-point update, bd = BeamDyn")
    ap.add_argument("--tl-max", type=float, default=0.1, help="largest load scale of the Newton march")
    ap.add_argument("--tl-step", type=float, default=0.01, help="load step of the Newton march (a failing step is halved)")
    ap.add_argument("--diag", action="store_true", help="convergence diagnostic of the parked force channel (fixed small steps, FD tangent check, smallest mode) and exit")
    args = ap.parse_args()
    sonata_text = args.sonata.read_text()
    sys.argv = [sys.argv[0], args.N]  # l7r_run pops the chord division
    import l7r_run as R  # noqa: PLC0415

    A = R.R
    c, tp = A.c, A.tp
    bp = c.bp
    import l5tw_t2_run as T2  # noqa: PLC0415
    import l5tw_t2c_core as K  # noqa: PLC0415
    import l5tw_t2c_run as T2C  # noqa: PLC0415

    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)

    mesh, props, asm = A.build_structure("base")
    from tests.support.v2_blade import mesh_identity  # noqa: PLC0415

    ident = mesh_identity(mesh)
    stamp(f"shell mesh {ident}")
    cfg, cmesh, viz, _ep_avail = c.load_coupling()
    hub, omega = tp.HUB_RADIUS, bp.OMEGA
    assert abs(hub - float(cfg["bem"]["hub_radius"])) < 1e-9
    n_node, dpn, n_dof = mesh.node_count, asm.dofs_per_node, asm.dofs_count
    X = np.asarray(mesh.coords_array, float)
    scales = sorted(set(args.scales))
    assert all(s > 0 for s in scales)

    # stiffness references of the production one-way solve and the spin-softening block
    K_rot, free = bp.rotating_keff(asm, mesh, omega, hub)
    K_par = T2C.parked_k(asm)
    mr, _, mv = asm._rust.assemble_m()
    nodal_m = C.lumped_translational_mass(np.asarray(mr), np.asarray(mv), dpn, n_node)
    ksp_rot = tuple(np.asarray(a) for a in C.ksp_coo(nodal_m, dpn, bp.AXIS, omega))
    from scipy.sparse import coo_matrix  # noqa: PLC0415

    Ksp_csr = coo_matrix((ksp_rot[2], (ksp_rot[0], ksp_rot[1])), shape=(n_dof, n_dof)).tocsr()
    centre = np.array([0.0, 0.0, -hub])
    f_cf0 = np.asarray(asm.assemble_centrifugal_load(omega, bp.AXIS, centre), float)
    # consistency of the production centrifugal load with the K_SP block: f_cf0 = -K_SP (x - c) on the translations
    xc = np.zeros(n_dof)
    for d in range(3):
        xc[d::dpn] = X[:, d] - centre[d]
    f_from_ksp = -(Ksp_csr @ xc)
    cf_consistency = float(np.linalg.norm(f_cf0 - f_from_ksp) / np.linalg.norm(f_cf0))
    stamp(f"K_eff / K / K_SP assembled; |f_cf0 + K_SP (x-c)| / |f_cf0| = {cf_consistency:.3e}")
    lin = {"rot": T2C.Factorized(asm, K_rot, free), "parked": T2C.Factorized(asm, K_par, free)}

    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    tip = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    r0_of_z = lambda z: bp.ref_axis_mesh(kp_bd, np.array([z]))[0]  # noqa: E731

    def to_dof(f3):
        f = np.zeros(n_dof)
        for d in range(3):
            f[d::dpn] = f3[:, d]
        return f

    prod = c.make_participant(cfg, cmesh, viz, None)  # min-norm: the production default (L12)
    idx = c.coupling_index(prod, mesh)
    f_cpl, _ = c.mean_load(prod)
    f3 = c.to_full(f_cpl, idx, n_node)
    support = np.zeros(n_node, bool)
    support[idx] = True
    fa, _fb, _fc, _info = K.split_loads(X, f3, support, r0_of_z)
    loads = {"full": f3, "a": fa}
    rows, F_rows, M_rows, z_rows = bp.bin_rows(X, f3, kp_bd)
    weights = K.rigid_read_weights(X, r0_of_z, support)
    z_ring = c.ring_z(prod)
    stamp(f"min-norm load F = {f_cpl.sum(0)}, {len(rows)} strips; |f_a|/|f| {np.linalg.norm(fa) / np.linalg.norm(f3):.3f}")

    def reads(du3):
        """Twist reads and tip displacements of the ACTUAL aero increment field ``du3`` (n_node, 3)."""
        Uc = du3[idx]
        zb, thb = K.rigid_read(weights, du3)
        return {"tip_flap_y_m": float(du3[tip, 1].mean()), "tip_edge_x_m": float(du3[tip, 0].mean()), "tip_axial_z_m": float(du3[tip, 2].mean()),
                "production_deg": np.rad2deg(c.production_twist(prod, Uc)).tolist(), "rigid_bin": {"z": zb.tolist(), "deg": np.rad2deg(thb).tolist()}}

    doc = {"N": int(args.N), "mesh": ident, "n_nodes": int(n_node), "rpm": bp.RPM_RATED, "omega_rad_s": omega, "hub_radius": hub,
           "scales": scales, "rtol": RTOL, "etol": ETOL, "stall_rel": STALL, "f_cf_vs_ksp_rel": cf_consistency, "load_F_total": f_cpl.sum(0).tolist(),
           "strips": {"z": z_ring.tolist(), "r": np.asarray(prod._ref_r).tolist()}, "sonata_blade": str(args.sonata),
           "linear": {}, "nl": {}, "kg": {}, "cf": {}, "bd": {}}

    def dump():
        doc["elapsed_s"] = time.time() - t0
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(doc) + "\n")

    def U3(u):
        return np.column_stack([u[d::dpn] for d in range(3)])

    # linear references (one solve per state and channel)
    for state in args.states:
        doc["linear"][state] = {}
        for ch in args.channels:
            u = lin[state].solve(to_dof(loads[ch]))
            doc["linear"][state][ch] = {**reads(U3(u)), "W_half_fu_J": 0.5 * float(to_dof(loads[ch]) @ u)}
        stamp(f"{state}: linear solves done")
    dump()
    if args.diag:
        diagnose(asm, free, to_dof(loads["a"]), X, idx, stamp, doc, dump)
        return

    tl_targets = [round(k * args.tl_step, 9) for k in range(1, int(round(args.tl_max / args.tl_step)) + 1)]
    doc["tl_targets"] = tl_targets

    # initial-stress update: (K_base + K_G(w)) w = lam f, fixed point from the linear solve (per unit load = w / lam)
    if "kg" in args.modes:
        from scipy.sparse import coo_matrix as _coo  # noqa: PLC0415

        for state in args.states:
            Kbase = K_rot if state == "rot" else K_par
            doc["kg"][state] = {}
            for ch in args.channels:
                fch = to_dof(loads[ch])
                u_lin = lin[state].solve(fch)
                entry, ts = {}, time.time()
                for lam in scales:
                    w = lam * u_lin
                    hist = []
                    for it in range(6):
                        rr, cc, vv = asm._rust.assemble_geometric_k_from_disp(np.ascontiguousarray(w))
                        Kit = Kbase + _coo((vv, (rr, cc)), shape=(n_dof, n_dof)).tocsr()
                        w_new = T2C.Factorized(asm, Kit, free).solve(lam * fch)
                        change = float(np.linalg.norm((w_new - w)[free]) / np.linalg.norm(w_new[free]))
                        hist.append(change)
                        w = w_new
                        if change < 1e-6:
                            break
                    rd = reads(U3(w))
                    entry[f"{lam:g}"] = {"tip_flap_y_m": rd["tip_flap_y_m"] / lam, "tip_edge_x_m": rd["tip_edge_x_m"] / lam, "tip_axial_z_m": rd["tip_axial_z_m"] / lam,
                                         "production_deg": [None if v is None or not np.isfinite(v) else v / lam for v in rd["production_deg"]],
                                         "rigid_bin": {"z": rd["rigid_bin"]["z"], "deg": [v / lam for v in rd["rigid_bin"]["deg"]]},
                                         "iterations": len(hist), "residual": hist[-1], "fixed_point_change": hist}
                    stamp(f"kg {state}/{ch} lam={lam:g}: {len(hist)} its, last change {hist[-1]:.1e}, tip flap/lam {rd['tip_flap_y_m'] / lam:.4f}")
                doc["kg"][state][ch] = {"converged": all(e["residual"] < 1e-4 for e in entry.values()), "halvings": 0, "scales": entry}
                stamp(f"kg {state}/{ch} done ({time.time() - ts:.0f} s)")
                dump()

    # nonlinear: centrifugal state, then the scales
    for state in (args.states if "tl" in args.modes else []):
        rot = state == "rot"
        solver = TangentSolver(asm, ksp_rot if rot else (np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0)))
        f_c0 = f_cf0 if rot else np.zeros(n_dof)
        ksp_apply = (lambda u: Ksp_csr @ u) if rot else (lambda u: np.zeros(n_dof))  # noqa: E731
        fint = lambda u: np.asarray(asm._rust.assemble_fint(np.ascontiguousarray(u), True), float)  # noqa: E731
        doc["nl"][state] = {}
        # centrifugal (or zero) reference state
        zero_f = np.zeros(n_dof)
        res_cf = C.make_residual(fint, f_c0, ksp_apply, zero_f)
        if rot:
            out0 = C.newton(np.zeros(n_dof), lambda u: res_cf(u, 0.0), solver, free, ref_norm=float(np.linalg.norm(f_c0[free])), rtol=1e-9, etol=ETOL, max_it=MAX_IT,
                            stall_rel=1e-6, log=lambda it, r, e: stamp(f"  cf it {it} |R|/|f_cf| {r}  energy {e}"))
            stamp(f"{state}: centrifugal state converged={out0['converged']} its={out0['iterations']} |R|={out0['residual']:.3e} "
                  f"(factorisations {solver.n_factor}, {solver.t_factor:.0f} s)")
            if not out0["converged"]:
                doc["cf"][state] = {"converged": False, "history": out0["history"]}
                dump()
                continue
            u0 = out0["u"]
            U0 = U3(u0)
            ulin = lin["parked"].solve(f_cf0)
            doc["cf"][state] = {"converged": True, "iterations": out0["iterations"], "tip_flap_nl_m": float(U0[tip, 1].mean()), "tip_edge_nl_m": float(U0[tip, 0].mean()),
                                "tip_axial_nl_m": float(U0[tip, 2].mean()), "tip_flap_lin_m": float(U3(ulin)[tip, 1].mean()),
                                "tip_edge_lin_m": float(U3(ulin)[tip, 0].mean()), "tip_axial_lin_m": float(U3(ulin)[tip, 2].mean()),
                                "max_abs_u_nl_m": float(np.abs(U0).max())}
        else:
            u0 = np.zeros(n_dof)
        for ch in args.channels:
            fch = to_dof(loads[ch])
            res = C.make_residual(fint, f_c0, ksp_apply, fch)
            fnorm = float(np.linalg.norm(fch[free]))

            def corrector(u_start, lam, max_it, res=res, fnorm=fnorm, ch=ch):
                stamp(f"  {state}/{ch} corrector to lam={lam:g}")
                return C.newton(u_start, lambda u: res(u, lam), solver, free, ref_norm=lam * fnorm, rtol=RTOL, etol=ETOL, max_it=max_it, stall_rel=STALL,
                                log=lambda it, r, e: stamp(f"    it {it} |R|/(lam|f|) {r}  energy {e}"))

            ts = time.time()
            march = C.march(corrector, u0, 0.0, tl_targets, max_it=MAX_IT, max_halvings=8)
            stamp(f"{state}/{ch}: march converged={march['converged']} halvings={march['halvings']} states={len(march['states'])}/{len(tl_targets)} "
                  f"({time.time() - ts:.0f} s, factorisations {solver.n_factor})")
            entry = {}
            for st in march["states"]:
                lam = st["lam"]
                du = st["u"] - u0
                rd = reads(U3(du))  # actual increment field
                per = {"tip_flap_y_m": rd["tip_flap_y_m"] / lam, "tip_edge_x_m": rd["tip_edge_x_m"] / lam, "tip_axial_z_m": rd["tip_axial_z_m"] / lam,
                       "production_deg": [None if v is None or not np.isfinite(v) else v / lam for v in rd["production_deg"]],
                       "rigid_bin": {"z": rd["rigid_bin"]["z"], "deg": [v / lam for v in rd["rigid_bin"]["deg"]]},
                       "W_over_lam2_J": 0.5 * float(fch @ du) / lam**2,  # linear limit: 1/2 f . u_lin (the linear W of the same load)
                       "iterations": st["iterations"], "residual": st["residual"], "rel_residual": st["residual"] / (lam * fnorm), "max_abs_u_m": float(np.abs(U3(st["u"])).max())}
                entry[f"{lam:g}"] = per
            doc["nl"][state][ch] = {"converged": march["converged"], "halvings": march["halvings"], "scales": entry}
            dump()
    stamp("shell done")

    # BeamDyn (SONATA) at the same scales
    if "bd" in args.modes and not args.no_bd:
        rows_case = {"full": rows, "a": rows.copy()}
        rows_case["a"][:, 4:7] = 0.0
        for state in args.states:
            om = omega if state == "rot" else 0.0
            doc["bd"][state] = {}
            for ch in args.channels:
                work = Path(tempfile.gettempdir()) / f"bd_t8_{args.out.stem}_{state}_{ch}"
                work.mkdir(parents=True, exist_ok=True)
                bd, _h = T2.run_beamdyn_sonata(bp, work, rows_case[ch], hub, scales, om, sonata_text)
                doc["bd"][state][ch] = {"z": np.asarray(bd["z"]).tolist(), **{
                    f"{s:g}": {"u": np.asarray(bd[s]["u"]).tolist(), "twist_deg": np.rad2deg(np.asarray(bd[s]["twist"])).tolist()} for s in scales}}
            stamp(f"{state}: BeamDyn done")
    dump()
    stamp(f"written {args.out}")


if __name__ == "__main__":
    main()
