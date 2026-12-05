"""L5 two-way T9 (S8.1 S2): diagnostic cycle on the T8 total-Lagrangian static path, same mesh and loads as T8 (min-norm rated load, channel a).

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l5tw_t9_run.py <N> <out.json> --items 1 2 3 4 [--states parked rot]

Items (user L14 / odd/tasks/l5-two-way.md T9):
  1  parked: K_T(u=0) (``assemble_kt``) vs the production linear K (``assemble_k``): norm of the difference on the free DOFs, element routes, and the
     response of both to channel a (tip flap / edge, twist r/R 0.6 / 0.8 / 0.95 by the production strip read);
  2  rot: the TL centrifugal state u0 and K_T(u0) + K_SP vs the production K + K_G + K_SP, plus the intermediate operators that split the difference
     (state vs tangent): response to channel a of each;
  3  NL at lam = 0.001 .. 0.02 with a tight Newton tolerance (rtol 1e-10, energy criterion off) and at 0.01 with the T8 tolerance: twist per unit
     load against the load, fitted ``y0 + s lam`` (constant = model difference, slope = nonlinearity);
  4  the lam 0.05 failure (parked, channel a): which DOFs are clamped / loaded, the residual peak over the FREE DOFs per iteration, a smaller-step
     continuation and a backtracking line search from lam 0.04.

Reuses ``l5tw_t8_run.TangentSolver``, ``l5tw_t8_core`` (residual, ``at_fractions``, ``march``) and the T8 set-up chain (``l7r_run``, ``l5tw_t2c_*``);
the set-up below is the body of ``l5tw_t8_run.main`` up to the loads, which is not importable as a function.
"""

from __future__ import annotations

import argparse
import collections
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import l5tw_t8_core as C8  # noqa: E402
import l5tw_t8_run as T8  # noqa: E402
import l5tw_t9_core as C9  # noqa: E402

FRACTIONS = (0.6, 0.8, 0.95)
T8_RTOL, T8_ETOL, T8_STALL, T8_MAX_IT = T8.RTOL, T8.ETOL, T8.STALL, T8.MAX_IT  # the T8 criteria, for the comparison run
# energy criterion off (it fires at r/r0 ~ 1e-5, a loose bound on a differential); rtol 1e-10 is the target, ``stall_rel`` accepts the round-off floor of f_int
# (the centrifugal residual stops halving at ~2e-7 |f_cf|, measured in the first T9 attempt, 11773540) and the result reports the floor it reached
TIGHT = {"rtol": 1e-10, "etol": 1e-30, "stall_rel": 1e-3, "max_it": 25}
T0 = time.time()


def stamp(msg):
    print(f"[{time.time() - T0:6.0f}s] {msg}", flush=True)


class Setup:
    """Everything the items share (the T8 ``main`` set-up chain, channel a only)."""

    def __init__(self, N: str):
        sys.argv = [sys.argv[0], N]  # l7r_run pops the chord division
        import l7r_run as R  # noqa: PLC0415

        A = R.R
        c, tp = A.c, A.tp
        bp = c.bp
        import l5tw_t2c_core as K  # noqa: PLC0415
        import l5tw_t2c_run as T2C  # noqa: PLC0415
        from scipy.sparse import coo_matrix  # noqa: PLC0415

        self.c, self.bp, self.T2C, self.coo = c, bp, T2C, coo_matrix
        mesh, _props, asm = A.build_structure("base")
        from tests.support.v2_blade import mesh_identity  # noqa: PLC0415

        self.mesh, self.asm, self.ident = mesh, asm, mesh_identity(mesh)
        stamp(f"shell mesh {self.ident}")
        cfg, cmesh, viz, _ = c.load_coupling()
        self.hub, self.omega = tp.HUB_RADIUS, bp.OMEGA
        self.n_node, self.dpn, self.n_dof = mesh.node_count, asm.dofs_per_node, asm.dofs_count
        n_node, dpn, n_dof = self.n_node, self.dpn, self.n_dof
        self.X = np.asarray(mesh.coords_array, float)
        X = self.X
        self.K_rot, self.free = bp.rotating_keff(asm, mesh, self.omega, self.hub)
        self.K_par = T2C.parked_k(asm)
        mr, _, mv = asm._rust.assemble_m()
        nodal_m = C8.lumped_translational_mass(np.asarray(mr), np.asarray(mv), dpn, n_node)
        self.ksp_rot = tuple(np.asarray(a) for a in C8.ksp_coo(nodal_m, dpn, bp.AXIS, self.omega))
        self.Ksp = coo_matrix((self.ksp_rot[2], (self.ksp_rot[0], self.ksp_rot[1])), shape=(n_dof, n_dof)).tocsr()
        self.f_cf0 = np.asarray(asm.assemble_centrifugal_load(self.omega, bp.AXIS, np.array([0.0, 0.0, -self.hub])), float)
        self.root = np.array(sorted(mesh.node_id_to_index[i] for i in mesh.get_node_set("RootNodes").node_ids))
        self.empty = (np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0))
        self.tip = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
        kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
        r0_of_z = lambda z: bp.ref_axis_mesh(kp_bd, np.array([z]))[0]  # noqa: E731
        prod = c.make_participant(cfg, cmesh, viz, None)  # min-norm: the production default (L12)
        self.prod = prod
        self.idx = c.coupling_index(prod, mesh)
        f_cpl, _ = c.mean_load(prod)
        f3 = c.to_full(f_cpl, self.idx, n_node)
        support = np.zeros(n_node, bool)
        support[self.idx] = True
        fa, _fb, _fc, _info = K.split_loads(X, f3, support, r0_of_z)
        self.fa = self.to_dof(fa)
        self.f_full = self.to_dof(f3)
        self.strip_r = np.asarray(prod._ref_r, float)
        self.strip_z = np.asarray(c.ring_z(prod), float)
        stamp(f"min-norm load F = {f_cpl.sum(0)}; |f_a|/|f| {np.linalg.norm(fa) / np.linalg.norm(f3):.3f}")

    def to_dof(self, f3):
        f = np.zeros(self.n_dof)
        for d in range(3):
            f[d :: self.dpn] = f3[:, d]
        return f

    def U3(self, u):
        return np.column_stack([u[d :: self.dpn] for d in range(3)])

    def summ(self, du, per: float = 1.0) -> dict:
        """Reads of an aero increment field ``du`` (n_dof), divided by ``per``: tip flap / edge / axial, twist deg at r/R 0.6 / 0.8 / 0.95 (production read)."""
        U = self.U3(du)
        deg = np.rad2deg(self.c.production_twist(self.prod, U[self.idx])) / per
        return {"tip_flap_y_m": float(U[self.tip, 1].mean()) / per, "tip_edge_x_m": float(U[self.tip, 0].mean()) / per, "tip_axial_z_m": float(U[self.tip, 2].mean()) / per,
                "twist_deg": {f"{k:g}": v for k, v in C8.at_fractions(self.strip_r, deg, FRACTIONS).items()}}

    def kt_csr(self, u):
        r, c, v = self.asm._rust.assemble_kt(np.ascontiguousarray(u))
        return self.coo((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(self.n_dof, self.n_dof)).tocsr()

    def kg_csr(self, w):
        r, c, v = self.asm._rust.assemble_geometric_k_from_disp(np.ascontiguousarray(w))
        return self.coo((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(self.n_dof, self.n_dof)).tocsr()

    def solve_csr(self, Kcsr, f):
        F = self.T2C.Factorized(self.asm, Kcsr, self.free)
        u = F.solve(f)
        F.ksp.destroy()
        F.K_red.destroy()
        return u

    def fint(self, u):
        return np.asarray(self.asm._rust.assemble_fint(np.ascontiguousarray(u), True), float)

    def rot_max(self, u):
        th = np.column_stack([u[d :: self.dpn] for d in (3, 4, 5)])
        n = np.linalg.norm(th, axis=1)
        k = int(np.argmax(n))
        return float(n[k]), k

    def centrifugal_state(self, tol=None):
        """TL centrifugal state ``f_int(u) + K_SP u = f_cf0`` (T8 construction), converged much tighter than T8 so it is not a differential error."""
        if getattr(self, "_cf", None) is not None:
            return self._cf
        solver = T8.TangentSolver(self.asm, self.ksp_rot)
        res = C8.make_residual(self.fint, self.f_cf0, lambda u: self.Ksp @ u, np.zeros(self.n_dof))
        fn = float(np.linalg.norm(self.f_cf0[self.free]))
        out = C9.newton_ls(np.zeros(self.n_dof), lambda u: res(u, 0.0), solver, self.free, ref_norm=fn, rtol=1e-9, etol=1e-30, stall_rel=1e-6, max_it=30,
                           on_iter=lambda it, u, R, r: stamp(f"  cf it {it} |R|/|f_cf| {r / fn:.2e}"))
        stamp(f"centrifugal state converged={out['converged']} its={out['iterations']} |R|/|f_cf|={out['residual'] / fn:.2e} stalled={bool(out.get('stalled'))}")
        self._cf = (out, solver)
        return self._cf


def element_routes(S) -> dict:
    els = S.mesh.elements
    els = els.values() if isinstance(els, dict) else els
    cnt = collections.Counter(len(e.nodes) for e in els)
    return {"n_nodes_per_element": {str(k): int(v) for k, v in cnt.items()},
            "assemble_k": "assembler.rs:366 -> mitc4::compute_ke_global (quads, mitc4.rs:1498) / mitc3::compute_ke_global (tris, mitc3.rs:930)",
            "assemble_kt": "assembler.rs:890 -> mitc4::compute_kt_global = n_gamma_kt_global (mitc4.rs:1772, 2909) / mitc3::compute_kt_global (mitc3.rs:1345)",
            "assemble_fint(nonlinear=True)": "assembler.rs:955 -> mitc4::n_gamma_fint_global (mitc4.rs:1752, 2888) / mitc3::compute_fint_global (mitc3.rs:1444)"}


def item1(S, doc, dump):
    """Parked: K_T(0) vs K."""
    n, free = S.n_dof, S.free
    K0 = S.kt_csr(np.zeros(n))
    diff = C9.matrix_diff(K0, S.K_par, free)
    diff_all = C9.matrix_diff(K0, S.K_par, np.arange(n))
    stamp(f"item 1: K_T(0) vs K on free DOFs {diff}")
    # where the difference sits, if any
    D = (K0 - S.K_par).tocsr()
    row_abs = np.asarray(abs(D).sum(axis=1)).ravel()
    top = np.argsort(-row_abs)[:5]
    where = [{"dof": int(i), "node": int(i // S.dpn), "dof_in_node": int(i % S.dpn), "z": float(S.X[i // S.dpn, 2]), "row_abs_sum": float(row_abs[i])} for i in top]
    out = {"elements": element_routes(S), "diff_free": diff, "diff_all_dofs": diff_all, "worst_rows": where}
    # share of |K_T(0) - K|_F^2 by (row, col) DOF class (translation / rotation) and on the rows of nodes touching a triangle (MITC3) element
    Dc = D.tocoo()
    e2 = Dc.data**2
    cls = lambda d: np.where(d % S.dpn < 3, 0, 1)  # noqa: E731
    rc, cc = cls(Dc.row), cls(Dc.col)
    tot = float(e2.sum())
    out["diff_energy_share"] = {"trans_trans": float(e2[(rc == 0) & (cc == 0)].sum() / tot), "trans_rot": float(e2[rc != cc].sum() / tot), "rot_rot": float(e2[(rc == 1) & (cc == 1)].sum() / tot)}
    els = S.mesh.elements
    els = els.values() if isinstance(els, dict) else els
    tri_nodes = np.array(sorted({S.mesh.node_id_to_index[nd if not hasattr(nd, 'id') else nd.id] for e in els if len(e.nodes) == 3 for nd in e.nodes}), dtype=np.int64)
    on_tri = np.isin(Dc.row // S.dpn, tri_nodes)
    out["diff_energy_share"]["rows_on_nodes_touching_a_tri"] = float(e2[on_tri].sum() / tot)
    out["diff_energy_share"]["n_nodes_touching_a_tri"] = int(len(tri_nodes))
    t0 = time.time()
    u_lin = S.solve_csr(S.K_par, S.fa)
    out["response_K"] = S.summ(u_lin)
    stamp(f"item 1: K response {out['response_K']} ({time.time() - t0:.0f} s)")
    solver = T8.TangentSolver(S.asm, S.empty)
    u_t0 = solver(np.zeros(n), S.fa, free)
    out["response_KT0"] = S.summ(u_t0)
    out["u_rel_diff_free"] = float(np.linalg.norm((u_t0 - u_lin)[free]) / np.linalg.norm(u_lin[free]))
    out["W_half_fu_J"] = {"K": 0.5 * float(S.fa @ u_lin), "KT0": 0.5 * float(S.fa @ u_t0)}
    stamp(f"item 1: K_T(0) response {out['response_KT0']}; |u_KT0 - u_K|/|u_K| = {out['u_rel_diff_free']:.2e}")
    doc["item1"] = out
    dump()


def item2(S, doc, dump):
    """Rotating: TL centrifugal state and K_T(u0) + K_SP vs K + K_G + K_SP."""
    n, free, Ksp = S.n_dof, S.free, S.Ksp
    out = {}
    cf, _solver = S.centrifugal_state()
    if not cf["converged"]:
        doc["item2"] = {"cf_converged": False}
        dump()
        return
    u0 = cf["u"]
    u_lin = S.solve_csr(S.K_par, S.f_cf0)  # the production static state (K u = f_cf, free DOFs, no K_SP): what assemble_geometric_stiffness solves for
    rot_tl, k_tl = S.rot_max(u0)
    rot_ln, k_ln = S.rot_max(u_lin)
    out["state"] = {"tl": {"tip_flap_y_m": float(S.U3(u0)[S.tip, 1].mean()), "tip_edge_x_m": float(S.U3(u0)[S.tip, 0].mean()), "tip_axial_z_m": float(S.U3(u0)[S.tip, 2].mean()),
                           "max_abs_u_m": float(np.abs(S.U3(u0)).max()), "max_rot_rad": rot_tl, "iterations": cf["iterations"]},
                    "prod_lin_K_only": {"tip_flap_y_m": float(S.U3(u_lin)[S.tip, 1].mean()), "tip_edge_x_m": float(S.U3(u_lin)[S.tip, 0].mean()),
                                        "tip_axial_z_m": float(S.U3(u_lin)[S.tip, 2].mean()), "max_abs_u_m": float(np.abs(S.U3(u_lin)).max()), "max_rot_rad": rot_ln},
                    "rel_diff_u_free": float(np.linalg.norm((u0 - u_lin)[free]) / np.linalg.norm(u_lin[free]))}
    stamp(f"item 2: states {out['state']}")
    # operators
    Kg_prod = (S.K_rot - S.K_par - Ksp).tocsr()
    Kg_lin = S.kg_csr(u_lin)
    Kg_tl = S.kg_csr(u0)
    KT0 = S.kt_csr(np.zeros(n))
    KT_tl = S.kt_csr(u0)
    KT_ln = S.kt_csr(u_lin)
    ops = {"P_prod_K+KG+KSP": S.K_rot,
           "A_KT(u0_TL)+KSP": (KT_tl + Ksp).tocsr(),
           "B_KT(u_lin)+KSP": (KT_ln + Ksp).tocsr(),
           "D_K+KG(u0_TL, from_disp)+KSP": (S.K_par + Kg_tl + Ksp).tocsr(),
           "E_K+KG(u_lin, from_disp)+KSP": (S.K_par + Kg_lin + Ksp).tocsr(),
           "F_K+KSP": (S.K_par + Ksp).tocsr()}
    out["operator_diff_vs_P"] = {k: C9.matrix_diff(v, S.K_rot, free) for k, v in ops.items() if not k.startswith("P_")}
    out["Kg_diff_vs_prod"] = {"KG(u_lin, from_disp)": C9.matrix_diff(Kg_lin, Kg_prod, free), "KG(u0_TL, from_disp)": C9.matrix_diff(Kg_tl, Kg_prod, free),
                              "KT(u0_TL)-K": C9.matrix_diff(KT_tl, S.K_par + Kg_prod, free), "KT(u_lin)-K": C9.matrix_diff(KT_ln, S.K_par + Kg_prod, free)}
    out["KT0_vs_K_free"] = C9.matrix_diff(KT0, S.K_par, free)
    out["Kg_prod_norm_vs_K"] = float(np.sqrt(Kg_prod.multiply(Kg_prod).sum()) / np.sqrt(S.K_par.multiply(S.K_par).sum()))
    stamp(f"item 2: operator diffs vs P {{k: frob}} {[(k, round(v['frob'], 6)) for k, v in out['operator_diff_vs_P'].items()]}; KG diffs "
          f"{[(k, round(v['frob'], 6)) for k, v in out['Kg_diff_vs_prod'].items()]}")
    doc["item2"] = out
    dump()
    out["response"] = {}
    for k, op in ops.items():
        if k.startswith("E_"):
            continue  # its operator is compared above; the factorisation is spent on the others
        t0 = time.time()
        u = S.solve_csr(op, S.fa)
        out["response"][k] = S.summ(u)
        stamp(f"item 2: response {k}: {out['response'][k]} ({time.time() - t0:.0f} s)")
        dump()
    del ops


def run_lams(S, state, u0, lams_tol, solver, doc_state, dump, label):
    res = C8.make_residual(S.fint, S.f_cf0 if state == "rot" else np.zeros(S.n_dof), (lambda u: S.Ksp @ u) if state == "rot" else (lambda u: np.zeros(S.n_dof)), S.fa)
    fnorm = float(np.linalg.norm(S.fa[S.free]))
    for lam, tag in lams_tol:
        crit = TIGHT if tag == "tight" else {"rtol": T8_RTOL, "etol": T8_ETOL, "stall_rel": T8_STALL, "max_it": T8_MAX_IT}
        t0 = time.time()
        out = C9.newton_ls(u0, lambda u: res(u, lam), solver, S.free, ref_norm=lam * fnorm, **crit,
                           on_iter=lambda it, u, R, r, lam=lam: stamp(f"    {label} lam={lam:g} it {it} |R|/(lam|f_a|) {r / (lam * fnorm):.2e}"))
        rec = {"lam": lam, "tol": tag, "criteria": crit, "converged": out["converged"], "iterations": out["iterations"], "stalled": bool(out.get("stalled")),
               "rel_history": [h / (lam * fnorm) for h in out["history"]], "rel_residual": out["residual"] / (lam * fnorm)}
        if out["converged"]:
            du = out["u"] - u0
            rec["per_unit"] = S.summ(du, per=lam)
            rec["W_over_lam2_J"] = 0.5 * float(S.fa @ du) / lam**2
        doc_state.setdefault("nl", []).append(rec)
        stamp(f"item 3 {label} lam={lam:g} {tag}: converged={rec['converged']} its={rec['iterations']} rel residual {rec['rel_residual']:.1e} "
              f"per-unit {rec.get('per_unit', {}).get('twist_deg')} ({time.time() - t0:.0f} s)")
        dump()


def item3(S, doc, dump, states, lams_override=None):
    out = doc.setdefault("item3", {})
    for state in states:
        rot = state == "rot"
        ds = out.setdefault(state, {})
        if rot:
            cf, solver = S.centrifugal_state()
            if not cf["converged"]:
                ds["cf_converged"] = False
                dump()
                continue
            u0 = cf["u"]
            lams = [(0.001, "tight"), (0.01, "tight"), (0.01, "t8")]
            lams = lams if lams_override is None else [(x, "tight") for x in lams_override]
        else:
            solver = T8.TangentSolver(S.asm, S.empty)
            u0 = np.zeros(S.n_dof)
            lams = [(0.001, "tight"), (0.005, "tight"), (0.01, "tight"), (0.02, "tight"), (0.01, "t8")]
            lams = lams if lams_override is None else [(x, "tight") for x in lams_override]
        # the lam -> 0 references of the same state: the production linear solve and the tangent at the reference state
        ds["lin_prod"] = S.summ(S.solve_csr(S.K_rot if rot else S.K_par, S.fa))
        ds["lin_tangent_at_ref_state"] = S.summ(solver(u0, S.fa, S.free))
        stamp(f"item 3 {state}: production linear {ds['lin_prod']['twist_deg']}; tangent at the reference state {ds['lin_tangent_at_ref_state']['twist_deg']}")
        dump()
        run_lams(S, state, u0, lams, solver, ds, dump, state)
        tight = [r for r in ds["nl"] if r["tol"] == "tight" and r["converged"]]
        if len(tight) >= 2:
            ds["fit_tight"] = {}
            for q in ("0.6", "0.8", "0.95"):
                ds["fit_tight"][f"twist_{q}"] = C9.fit_offset_slope([r["lam"] for r in tight], [r["per_unit"]["twist_deg"][q] for r in tight])
            ds["fit_tight"]["tip_flap"] = C9.fit_offset_slope([r["lam"] for r in tight], [r["per_unit"]["tip_flap_y_m"] for r in tight])
            stamp(f"item 3 {state}: fit y0 + s lam (twist 0.95) {ds['fit_tight']['twist_0.95']}")
        dump()


def item4(S, doc, dump, u04_path: Path):
    n, free, dpn = S.n_dof, S.free, S.dpn
    out = doc.setdefault("item4", {})
    clamped = np.setdiff1d(np.arange(n), free)
    loaded_nodes = np.unique(np.nonzero(S.fa)[0] // dpn)
    root_set = set(S.root.tolist())
    out["placement"] = {"n_root_nodes": int(len(S.root)), "root_z_range": [float(S.X[S.root, 2].min()), float(S.X[S.root, 2].max())],
                        "n_clamped_dofs": int(len(clamped)), "n_loaded_nodes": int(len(loaded_nodes)),
                        "loaded_nodes_in_root": int(sum(1 for k in loaded_nodes if int(k) in root_set)),
                        "load_norm_on_clamped_dofs": float(np.linalg.norm(S.fa[clamped])), "load_norm_total": float(np.linalg.norm(S.fa)),
                        "load_z_min_max": [float(S.X[loaded_nodes, 2].min()), float(S.X[loaded_nodes, 2].max())],
                        "T8_diag_peak_node_11076_is_root": 11076 in root_set, "T8_diag_peak_node_11076_z": float(S.X[11076, 2])}
    stamp(f"item 4: placement {out['placement']}")
    solver = T8.TangentSolver(S.asm, S.empty)
    res = C8.make_residual(S.fint, np.zeros(n), lambda u: np.zeros(n), S.fa)
    fnorm = float(np.linalg.norm(S.fa[free]))
    attempts = out.setdefault("attempts", [])

    def corrector_factory(tag, **kw):
        def corrector(u_start, lam, max_it):
            t0 = time.time()
            o = C9.newton_ls(u_start, lambda u: res(u, lam), solver, free, ref_norm=lam * fnorm, rtol=T8_RTOL, etol=T8_ETOL, stall_rel=T8_STALL, max_it=max_it, **kw)
            rec = {"tag": tag, "lam": lam, "converged": o["converged"], "iterations": o["iterations"], "rel_history": [h / (lam * fnorm) for h in o["history"]],
                   "steps": o["steps"]}
            if o["converged"]:
                rot, k = S.rot_max(o["u"])
                rec.update({"max_rot_rad": rot, "max_rot_node_z": float(S.X[k, 2]), "max_abs_u_m": float(np.abs(S.U3(o["u"])).max()), "per_unit": S.summ(o["u"], per=lam)})
            attempts.append(rec)
            stamp(f"item 4 {tag} -> lam={lam:g}: converged={o['converged']} its={o['iterations']} rel {[f'{h / (lam * fnorm):.1e}' for h in o['history']]} ({time.time() - t0:.0f} s)")
            dump()
            return o

        return corrector

    # u(0.04), the last good state of L13
    if u04_path.exists():
        u04 = np.load(u04_path)["u"]
        stamp(f"item 4: u(0.04) loaded from {u04_path}")
    else:
        m = C8.march(corrector_factory("to0.04"), np.zeros(n), 0.0, [0.02, 0.04], max_it=T8_MAX_IT, max_halvings=4, max_attempts=10)
        if not m["converged"]:
            out["u04"] = "march to 0.04 did not converge"
            dump()
            return
        u04 = m["u"]
        u04_path.parent.mkdir(parents=True, exist_ok=True)
        np.savez(u04_path, u=u04)
    out["u04"] = {"max_abs_u_m": float(np.abs(S.U3(u04)).max()), "max_rot_rad": S.rot_max(u04)[0], "per_unit": S.summ(u04, per=0.04)}
    dump()

    # (0) plain Newton 0.04 -> 0.05 again, with the residual peak over the FREE DOFs at every iteration
    lam = 0.05
    peaks = []

    def on_iter(it, u, R, r):
        p = C9.peak_node_free(R, free, dpn)
        k = p["node"]
        rot, kr = S.rot_max(u)
        p.update({"it": it, "rel": r / (lam * fnorm), "node_z": float(S.X[k, 2]), "node_in_root": k in root_set, "node_is_loaded": bool(S.fa[k * dpn : (k + 1) * dpn].any()),
                  "all_dofs_node_in_root": p["all_dofs_node"] in root_set, "max_rot_rad": rot, "max_rot_node_z": float(S.X[kr, 2]), "max_abs_u_m": float(np.abs(S.U3(u)).max())})
        peaks.append(p)

    t0 = time.time()
    o = C9.newton_ls(u04, lambda u: res(u, lam), solver, free, ref_norm=lam * fnorm, rtol=T8_RTOL, etol=T8_ETOL, stall_rel=T8_STALL, max_it=12, on_iter=on_iter)
    out["plain_0.05"] = {"converged": o["converged"], "iterations": o["iterations"], "rel_history": [h / (lam * fnorm) for h in o["history"]], "peaks": peaks}
    stamp(f"item 4 plain Newton 0.04 -> 0.05: converged={o['converged']} rel {[f'{h / (lam * fnorm):.1e}' for h in o['history']]} ({time.time() - t0:.0f} s)")
    stamp("item 4 peaks (free DOFs) " + str([(p['it'], p['node'], round(p['node_z'], 2), p['node_in_root'], p['node_is_loaded'], p['dof_in_node']) for p in peaks]))
    dump()

    # (ii) backtracking line search, same step
    t0 = time.time()
    steps_log = []
    o2 = C9.newton_ls(u04, lambda u: res(u, lam), solver, free, ref_norm=lam * fnorm, rtol=T8_RTOL, etol=T8_ETOL, stall_rel=T8_STALL, max_it=25, line_search=True)
    steps_log = o2["steps"]
    out["line_search_0.05"] = {"converged": o2["converged"], "iterations": o2["iterations"], "rel_history": [h / (lam * fnorm) for h in o2["history"]], "steps": steps_log}
    if o2["converged"]:
        out["line_search_0.05"]["per_unit"] = S.summ(o2["u"], per=lam)
    stamp(f"item 4 line search 0.04 -> 0.05: converged={o2['converged']} its={o2['iterations']} steps {steps_log} rel {[f'{h / (lam * fnorm):.1e}' for h in o2['history']]} ({time.time() - t0:.0f} s)")
    dump()

    # (i) smaller steps from 0.04 through 0.05 and a little beyond (halving on failure)
    targets = [0.0425, 0.045, 0.0475, 0.05, 0.0525, 0.055, 0.0575, 0.06]
    t0 = time.time()
    m = C8.march(corrector_factory("small_step"), u04, 0.04, targets, max_it=T8_MAX_IT, max_halvings=6, max_attempts=24)
    out["small_step"] = {"reached": [s["lam"] for s in m["states"]], "converged_all": m["converged"], "halvings": m["halvings"], "attempts": m["attempts"], "last_lam": m["lam"]}
    stamp(f"item 4 small-step march: reached {out['small_step']['reached']} halvings={m['halvings']} attempts={m['attempts']} ({time.time() - t0:.0f} s)")
    dump()


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("N")
    ap.add_argument("out", type=Path)
    ap.add_argument("--items", nargs="+", type=int, default=[1, 2, 3, 4], choices=[1, 2, 3, 4])
    ap.add_argument("--states", nargs="+", default=["parked", "rot"], choices=["parked", "rot"], help="item 3 states")
    ap.add_argument("--lams", nargs="+", type=float, default=None, help="item 3: override the tight load list (test runs)")
    ap.add_argument("--u04", type=Path, default=None, help="item 4: npz with u(0.04) (written when absent)")
    args = ap.parse_args()
    S = Setup(args.N)
    doc = {"N": int(args.N), "mesh": S.ident, "n_nodes": int(S.n_node), "n_dofs": int(S.n_dof), "n_free_dofs": int(len(S.free)), "rpm": S.bp.RPM_RATED, "omega_rad_s": S.omega,
           "hub_radius": S.hub, "channel": "a (strip force at the BeamDyn axis, min-norm production load)", "items": args.items, "t8_criteria": {"rtol": T8_RTOL, "etol": T8_ETOL, "stall": T8_STALL, "max_it": T8_MAX_IT},
           "tight_criteria": TIGHT, "strips_r": S.strip_r.tolist(), "strips_z": S.strip_z.tolist(), "f_a_norm": float(np.linalg.norm(S.fa))}

    def dump():
        doc["elapsed_s"] = time.time() - T0
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(doc) + "\n")

    dump()
    import traceback  # noqa: PLC0415

    runners = {1: lambda: item1(S, doc, dump), 2: lambda: item2(S, doc, dump), 3: lambda: item3(S, doc, dump, args.states, args.lams),
               4: lambda: item4(S, doc, dump, args.u04 or args.out.with_name(f"{args.out.stem}_u04.npz"))}
    for k in sorted(args.items):
        try:
            runners[k]()
        except Exception:  # noqa: BLE001 - one failing item must not take the others down; the traceback goes to the log and the JSON
            tb = traceback.format_exc()
            print(tb, flush=True)
            doc.setdefault("errors", {})[str(k)] = tb
            dump()
    stamp(f"written {args.out}")


if __name__ == "__main__":
    main()
