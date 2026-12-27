"""T24 / L82 K_G(u) mechanism diagnostic (odd/tasks/l5-two-way.md T21 / T24, S5 S9): why the step-663 K_G(X0+u_mean) rebuild moves the two-way means.

Offline (no preCICE).  Run through scripts/aeroenv.sh with PYTHONPATH = the frozen T22 snapshot src.  Uses the copies kgdiag_keff.py / kgdiag_kr.py of the
T21 tools (N20 logged values), builds the production K, M, K_SP, K_G(X0) of the N20 case exactly as tools/diag_kg_rebuild_replay.py (same Python bindings of
the Rust assembler), and answers steps 1-6 of the L82 request.  Output: kgdiag_result.json + stdout.

usage: kgdiag_run.py <case/solid.yaml> <workdir> <run_true> <run_false> <means_true.npz> <means_false.npz> <out.json>
"""

from __future__ import annotations

import json
import logging
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import kgdiag_keff as DK  # noqa: E402
import kgdiag_kr as KR  # noqa: E402

LOG_DEF, LOG_KG, LOG_KG0 = 1.0004e-2, 1.991e8, 1.994e8
T_REB = 6.63
PRECONE = -4.0
R_ROTOR, R_HUB = 120.97, 3.97
ETA_K, ETA_M = 7.9411e-3, 1.1117e-1  # solid.log "Rayleigh auto" of run 11780238
BANDS = [(0, 20), (20, 40), (40, 60), (60, 80), (80, 100), (100, 112), (112, 114), (114, 117.5)]


def cone_rot(deg):
    a = np.radians(-deg)
    c, s = np.cos(a), np.sin(a)
    return np.array([[1.0, 0, 0], [0, c, -s], [0, s, c]])


def fro(X):
    return float(np.sqrt(X.multiply(X).sum()))


def main() -> int:  # noqa: PLR0915
    solid_yaml, workdir, run_t, run_f, mt, mf, out = (Path(x) for x in sys.argv[1:8])
    logging.getLogger().setLevel(logging.WARNING)
    import aeroelast  # noqa: PLC0415
    from aeroelast.solvers.bem.force_projection import RING_GAP_FRACTION, physical_ring_labels  # noqa: PLC0415
    from aeroelast.solvers.bem.fsi_participant import skin_wall_edges  # noqa: PLC0415
    from aeroelast.solvers.bem.section_contour import ring_section_rotation, ring_tributary_lengths, span_section_kinematics  # noqa: PLC0415
    from aeroelast.solvers.fsi.runner import FSIRunner  # noqa: PLC0415
    from petsc4py import PETSc  # noqa: PLC0415

    DK.stamp(f"aeroelast from {aeroelast.__file__}")
    workdir.mkdir(parents=True, exist_ok=True)
    runner = FSIRunner(str(solid_yaml), working_dir=str(workdir))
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
    K, M, KG0p = DK.to_csr(K_p), DK.to_csr(M_p), DK.to_csr(KG_p)
    rust = s.domain._rust
    axis = np.asarray(s._coord_transforms.axis, float)
    center = np.asarray(s._coord_transforms.center, float)
    X0 = np.asarray(mesh.coords_array, float)
    DK.stamp(f"mesh nodes {n_nodes} elements {mesh.elements_count}; omega {omega:.6f}; n_free {len(free)}; axis {axis}; center {center}")

    m_abs = np.asarray(abs(M).sum(axis=1)).ravel()
    P = np.eye(3) - np.outer(axis, axis)
    rows, cols, vals = [], [], []
    for a_ in range(3):
        for b_ in range(3):
            if P[a_, b_] != 0.0:
                r = np.arange(n_nodes) * dpn + a_
                rows.append(r), cols.append(np.arange(n_nodes) * dpn + b_), vals.append(-(omega**2) * m_abs[r] * P[a_, b_])
    KSP = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n_full, n_full))
    sub = lambda X: X[free][:, free].tocsr()  # noqa: E731
    sym = lambda X: ((X + X.T) * 0.5).tocsr()  # noqa: E731
    Kf, KGf0p, KSPf, Mf = sub(K), sub(KG0p), sub(KSP), sub(M)
    m_lump = np.asarray(Mf.sum(axis=1)).ravel()
    Ml = sp.diags(m_lump).tocsr()
    m_node = np.asarray(M.sum(axis=1)).ravel()[0::dpn][:n_nodes]

    Kp = DK.petsc_aij(Kf)
    ksp0 = PETSc.KSP().create(PETSc.COMM_SELF)
    ksp0.setOperators(Kp), ksp0.setType("preonly")
    ksp0.getPC().setType("lu"), ksp0.getPC().setFactorSolverType("mumps")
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

    KG0 = kg_free(None)
    n0 = fro(KG0)
    DK.stamp(f"CHECK K_G(X0): ||K_G||_F {n0:.4e} (logged step 1: {LOG_KG0:.3e}); rel diff to production {fro(KG0 - KGf0p) / fro(KGf0p):.2e}")
    doc: dict = {"KG_X0_norm": n0, "KG_X0_vs_production": fro(KG0 - KGf0p) / fro(KGf0p), "n_free": int(len(free)), "n_nodes": int(n_nodes)}

    # ------------------------------------------------------------------ step 1: proxies
    def full_from_red(ur, scale=1.0):
        u = np.zeros(n_full)
        u[free] = scale * ur
        return u

    ub = KR.ubar_at(run_t, T_REB, omega, 60.0)
    raw6, raw8 = KR.load_snapshot(run_t, 6), KR.load_snapshot(run_t, 8)
    dr = lambda u: KR.def_ratio(u, X0, axis, center, dpn)  # noqa: E731
    cands = {"ubar:6.63": full_from_red(ub)}
    for nm, ur in (("raw:6", raw6), ("raw:8", raw8)):
        u1 = full_from_red(ur)
        cands[f"{nm}*{LOG_DEF / dr(u1):.4f}(def_ratio-matched)"] = full_from_red(ur, LOG_DEF / dr(u1))
        cands[f"{nm}*1"] = u1
    # exact filter of the watch-point node (tip vertex) from precice-Solid-watchpoint-tip.log (100 Hz): the in-run revolution mean of that node
    wp = np.loadtxt(run_t / "precice-Solid-watchpoint-tip.log", skiprows=1)
    wnode = int(np.argmin(np.linalg.norm(X0 - wp[0, 1:4], axis=1)))
    DK.stamp(f"watchpoint vertex {wp[0, 1:4]} -> node {wnode} X0 {X0[wnode]} (dist {np.linalg.norm(X0[wnode] - wp[0, 1:4]):.2e})")
    th = omega * wp[:, 0]
    cth, sth = np.cos(th), np.sin(th)
    uw = np.column_stack([cth * wp[:, 7] - sth * wp[:, 9], wp[:, 8], sth * wp[:, 7] + cth * wp[:, 9]])  # inertial -> rotor frame (rotation about +y by omega t; checked against the t = 6 snapshot)
    t6 = int(round(6.0 / 0.01))
    raw6_node = full_from_red(raw6).reshape(-1, dpn)[wnode, :3]
    DK.stamp(f"frame check: snapshot raw:6 node {wnode} {raw6_node.round(5)} vs watch log rotated to the rotor frame at t=6.00 {uw[t6].round(5)}")
    alpha = 1.0 - np.exp(-0.01 / (2 * np.pi / omega))
    m_ = np.zeros(3)
    for k in range(1, int(round(T_REB / 0.01)) + 1):
        m_ = m_ + alpha * (uw[k] - m_)
    ex = m_
    doc["watch"] = {"node": wnode, "X0": X0[wnode].tolist(), "snap6_vs_log6": [raw6_node.tolist(), uw[t6].tolist()], "exact_ubar_663": ex.tolist()}
    # in-plane / axial split per component (axis = rotor axis y)
    ax_i = int(np.argmax(np.abs(axis)))
    ub_n = full_from_red(ub).reshape(-1, dpn)[wnode, :3]
    ratio_c = np.where(np.abs(ub_n) > 1e-6, ex / np.where(np.abs(ub_n) > 1e-6, ub_n, 1.0), 1.0)
    ratio_ax, ratio_pl = float(ratio_c[ax_i]), float(ratio_c[[i for i in range(3) if i != ax_i][0]])
    doc["watch"]["proxy_ubar_node"] = ub_n.tolist()
    doc["watch"]["ratio_exact_over_proxy_xyz"] = ratio_c.tolist()
    uc = full_from_red(ub).reshape(-1, dpn).copy()
    uc[:, :3] *= ratio_c
    cands[f"ubar:6.63 corrected(x,y,z * {np.array2string(ratio_c, precision=3)} from the watch node)"] = uc.reshape(-1)
    DK.stamp(f"exact in-run mean of node {wnode} at step 663 {ex.round(4)}; proxy ubar {ub_n.round(4)}; ratios x,y,z {ratio_c.round(3)}")

    KGs, prox = {}, []
    for nm, u in cands.items():
        KGu = kg_free(u)
        KGs[nm] = KGu
        n1 = fro(KGu)
        rec = {"proxy": nm, "def_ratio": dr(u), "def_ratio_vs_logged_pct": 100 * (dr(u) / LOG_DEF - 1), "KG_norm": n1, "KG_norm_vs_logged_pct": 100 * (n1 / LOG_KG - 1),
               "KG_norm_change_vs_X0_pct": 100 * (n1 / n0 - 1), "dK_rel": fro(KGu - KG0) / n0, "tip_node_u": u.reshape(-1, dpn)[wnode, :3].tolist(),
               "max_trans": float(np.linalg.norm(u.reshape(-1, dpn)[:, :3], axis=1).max())}
        prox.append(rec)
        DK.stamp(f"[proxy {nm}] def_ratio {rec['def_ratio']:.4e} ({rec['def_ratio_vs_logged_pct']:+.1f} % vs logged); ||K_G||_F {n1:.4e} ({rec['KG_norm_vs_logged_pct']:+.3f} % vs logged 1.991e8; "
                 f"{rec['KG_norm_change_vs_X0_pct']:+.3f} % vs X0); ||dK||/||K_G0|| {rec['dK_rel']:.4e}")
    doc["proxies"] = prox
    # best proxy: the one whose norm change vs X0 is closest to the logged -0.15 % (logged norm has 4 digits: 1.994e8 -> 1.991e8 = -0.150 % +- 0.03) among those with def_ratio within 20 %
    cand_ok = [r for r in prox if abs(r["def_ratio_vs_logged_pct"]) <= 5.0] or prox
    best = min(cand_ok, key=lambda r: abs(r["KG_norm_change_vs_X0_pct"] - 100 * (LOG_KG / LOG_KG0 - 1)))["proxy"]
    doc["best_proxy"] = best
    DK.stamp(f"best proxy by ||K_G|| change: {best}")
    ubest = cands[best]
    dK = (KGs[best] - KG0).tocsr()

    # ------------------------------------------------------------------ metrics (blade frame) -- tip flap/edge, production-estimator twist
    Rc = cone_rot(PRECONE)
    Xb = center + (X0 - center) @ Rc
    zb = Xb[:, 2]
    with np.load(mt) as z:
        Ut_mean, Ft_mean = np.asarray(z["U"], float), np.asarray(z["F"], float)
        Xm_t = np.asarray(z["X"], float)
    with np.load(mf) as z:
        Uf_mean, Ff_mean = np.asarray(z["U"], float), np.asarray(z["F"], float)
    DK.stamp(f"means X vs mesh X0 max |diff| {np.abs(Xm_t - X0).max():.2e}; shapes U {Ut_mean.shape}")
    sup = np.linalg.norm(Ut_mean, axis=1) > 0.0
    labels = physical_ring_labels(mesh, zb, RING_GAP_FRACTION * float(zb.max() - zb.min()))
    edges = skin_wall_edges(mesh)
    rings = []
    for lab in np.unique(labels):
        g = np.flatnonzero((labels == lab) & sup)
        if len(g) >= 3:
            rings.append(g)
    sizes = np.array([len(g) for g in rings])
    rings = [g for g in rings if len(g) >= 0.5 * np.median(sizes)]
    rings.sort(key=lambda g: float(zb[g].mean()))
    z_all = np.array([zb[g].mean() for g in rings])
    with np.load(mt) as z:
        stp, stc = np.asarray(z["strips"], float), [str(c) for c in z["strip_cols"]]
    z_strip = stp[:, stc.index("r[m]")] - R_HUB  # BEM strip centres (bem_sectional.csv of the run), blade frame z
    pick = np.array([int(np.argmin(np.abs(z_all - zc))) for zc in z_strip])
    uniq = sorted(set(pick.tolist()))
    rings = [rings[i] for i in uniq]
    remap = {i: k for k, i in enumerate(uniq)}
    pick = np.array([remap[i] for i in pick])
    z_ring = np.array([zb[g].mean() for g in rings])
    W = [ring_tributary_lengths(g, edges, Xb) for g in rings]
    cen = np.array([Xb[g].mean(0) for g in rings])
    DK.stamp(f"strip rings: {len(rings)} unique of {len(z_strip)} strips (ring nodes min {min(len(g) for g in rings)} med {np.median([len(g) for g in rings]):.0f} max {max(len(g) for g in rings)}); "
             f"strip z {z_strip.min():.2f}..{z_strip.max():.2f}; max |ring z - strip z| {np.abs(z_ring[pick] - z_strip).max():.3f} m")
    st_z = {x: x * R_ROTOR - R_HUB for x in (0.6, 0.8, 0.95)}
    span = np.array([0.0, 0.0, 1.0])
    tipsel = zb >= 116.99 if (zb >= 116.99).any() else zb >= zb.max() - 0.02
    sup_all = sup

    def tw_strip(U_full_nodes):  # production-style twist [deg] per BEM strip from a rotor-frame nodal displacement
        Ub = U_full_nodes @ Rc
        dis = np.array([Ub[g].mean(0) for g in rings])
        theta, tang = span_section_kinematics(cen, dis, span)
        tw = []
        for g, w, c_i in zip(rings, W, range(len(rings)), strict=True):
            v = ring_section_rotation(Xb[g], Ub[g], span, weights=w, bending=theta[c_i], tangent=tang[c_i])
            tw.append(np.nan if v is None else np.degrees(v))
        return np.array(tw)[pick]

    def metrics(U_full_nodes):  # U in rotor frame, (n_nodes, 3)
        Ub = U_full_nodes @ Rc
        tw = tw_strip(U_full_nodes)
        ok = np.isfinite(tw)
        t_ = Ub[tipsel & sup_all].mean(0) if (tipsel & sup_all).any() else Ub[tipsel].mean(0)
        o = {"tip_flap": float(abs(t_[1])), "tip_edge": float(abs(t_[0]))}  # BD: flap = blade-frame y, edge = -x (|.| used)
        for x, zq in st_z.items():
            o[f"twist_{x}"] = float(np.interp(zq, z_strip[ok], tw[ok]))
        return o

    def trans(u_red_full):
        return u_red_full.reshape(-1, dpn)[:, :3]

    mt_ = metrics(Ut_mean)
    mf_ = metrics(Uf_mean)
    pctd = lambda a, b: {k: 100 * (a[k] - b[k]) / abs(b[k]) for k in a}  # noqa: E731
    doc["dynamic_means_metrics_true"], doc["dynamic_means_metrics_false"] = mt_, mf_
    doc["dynamic_delta_pct_true_vs_false_from_means"] = pctd(mt_, mf_)
    DK.stamp(f"estimator check on the dynamic mean fields (last revolution): true {json.dumps({k: round(v, 4) for k, v in mt_.items()})}")
    DK.stamp(f"                                                      false {json.dumps({k: round(v, 4) for k, v in mf_.items()})}")
    DK.stamp(f"                  true-false %: {json.dumps({k: round(v, 3) for k, v in doc['dynamic_delta_pct_true_vs_false_from_means'].items()})}  (L81: flap -0.728, edge -0.848, twist -2.20/-1.72/-0.86)")

    # ------------------------------------------------------------------ step 3: static equilibria (same A = K + K_G + K_SP, f = F_aero + f_cf(X0))
    f_cf = np.zeros(n_full)
    r_ = X0 - center
    r_perp = r_ - np.outer(r_ @ axis, axis)
    f_cf.reshape(-1, dpn)[:, :3] = (m_node * omega**2)[:, None] * r_perp
    def load(Fm):
        f = np.zeros(n_full)
        f.reshape(-1, dpn)[:, :3] = Fm
        return (f + f_cf)[free]
    f_true, f_false = load(Ft_mean), load(Ff_mean)

    def factor(KGv):
        Av = sym(Kf + KGv + KSPf)
        Ap = DK.petsc_aij(Av)
        kq = PETSc.KSP().create(PETSc.COMM_SELF)
        kq.setOperators(Ap), kq.setType("preonly")
        kq.getPC().setType("lu"), kq.getPC().setFactorSolverType("mumps")
        kq.setUp()
        return Av, Ap, kq

    def solve(kq, Ap, rhs):
        b_, x_ = Ap.createVecRight(), Ap.createVecRight()
        b_.setArray(rhs)
        kq.solve(b_, x_)
        return np.array(x_.getArray(), float)

    def mets_red(ured):
        return metrics(trans(full_from_red(ured)))

    A0, Ap0, kq0 = factor(KG0)
    u_a = solve(kq0, Ap0, f_false)  # K_G(X0), mean load of the key-false run  (-> key false mean)
    u_c = solve(kq0, Ap0, f_true)  # K_G(X0), mean load of the key-true run   (load effect only)
    Av, Apb, kqb = factor(KGs[best])
    u_b = solve(kqb, Apb, f_false)  # K_G(X0+u), load of false (direct K_G effect at fixed load)
    u_d = solve(kqb, Apb, f_true)  # K_G(X0+u), load of true (-> key true mean)
    res = {"a_KG0_Ffalse": mets_red(u_a), "b_KGu_Ffalse": mets_red(u_b), "c_KG0_Ftrue": mets_red(u_c), "d_KGu_Ftrue": mets_red(u_d)}
    doc["static"] = {"metrics": res}
    # static model validity: static solution vs the dynamic mean of the same run (a vs false, d vs true)
    def valid(u_s, Um):
        us = trans(full_from_red(u_s))
        d_ = us - Um
        return {"max_nodal_diff_m": float(np.linalg.norm(d_, axis=1).max()), "rel_norm_diff": float(np.linalg.norm(d_[sup]) / np.linalg.norm(Um[sup]))}
    doc["static"]["validity_vs_dynamic_mean"] = {"a_vs_false_mean": valid(u_a, Uf_mean), "d_vs_true_mean": valid(u_d, Ut_mean),
                                                  "metrics_a_vs_false_mean_pct": pctd(res["a_KG0_Ffalse"], mf_), "metrics_d_vs_true_mean_pct": pctd(res["d_KGu_Ftrue"], mt_)}
    doc["static"]["delta_pct"] = {"direct_dKG_b_vs_a": pctd(res["b_KGu_Ffalse"], res["a_KG0_Ffalse"]), "load_only_c_vs_a": pctd(res["c_KG0_Ftrue"], res["a_KG0_Ffalse"]),
                                  "total_d_vs_a": pctd(res["d_KGu_Ftrue"], res["a_KG0_Ffalse"]), "dynamic_true_vs_false_from_means": doc["dynamic_delta_pct_true_vs_false_from_means"]}
    for k, v in doc["static"]["delta_pct"].items():
        DK.stamp(f"[static delta %] {k}: {json.dumps({q: round(x, 3) for q, x in v.items()})}")
    DK.stamp(f"[static validity] {json.dumps(doc['static']['validity_vs_dynamic_mean'])[:700]}")
    DK.stamp(f"[static metrics] {json.dumps({k: {q: round(x, 4) for q, x in v.items()} for k, v in res.items()})}")

    import os  # noqa: PLC0415
    if os.environ.get("KGDIAG_MODE") == "profile":
        us_ = {"a": u_a, "b": u_b, "c": u_c, "d": u_d}
        tws = {k: tw_strip(trans(full_from_red(v))) for k, v in us_.items()}
        tws["dyn_true"], tws["dyn_false"] = tw_strip(Ut_mean), tw_strip(Uf_mean)
        with np.load(mt) as z1, np.load(mf) as z2:
            cn = [str(x) for x in z1["strip_cols"]]
            bem_dtw = z1["strips"][:, cn.index("twist[deg]")] - z2["strips"][:, cn.index("twist[deg]")]
            dnp = z1["strips"][:, cn.index("Np[N/m]")] / z2["strips"][:, cn.index("Np[N/m]")] - 1
        doc["profile"] = {"z_strip": z_strip.tolist(), "r_over_R": ((z_strip + R_HUB) / R_ROTOR).tolist(), "twist_deg": {k: v.tolist() for k, v in tws.items()},
                          "bem_twist_col_true_minus_false": bem_dtw.tolist(), "dNp_over_Np_true_over_false": dnp.tolist()}
        DK.stamp("per-strip twist deltas [deg] (every 3rd strip): r/R | dyn true-false (mean fields) | static total d-a | static direct b-a | static load-only c-a | BEM twist col true-false | dNp/Np %")
        for i in range(0, len(z_strip), 3):
            DK.stamp(f"  {(z_strip[i] + R_HUB) / R_ROTOR:6.3f} z {z_strip[i]:7.2f} | {tws['dyn_true'][i] - tws['dyn_false'][i]:+9.5f} | {tws['d'][i] - tws['a'][i]:+9.5f} | {tws['b'][i] - tws['a'][i]:+9.5f} | {tws['c'][i] - tws['a'][i]:+9.5f} | {bem_dtw[i]:+9.5f} | {100 * dnp[i]:+8.4f}")
        # modes with locations, matched by MAC between the two K_G variants
        def locate(phi):
            full = np.zeros(n_full)
            full[free] = phi
            P6 = full.reshape(-1, dpn)
            w_ = (P6**2).sum(1)
            o = np.argsort(-w_)
            k90 = int(np.searchsorted(np.cumsum(w_[o]) / w_.sum(), 0.9)) + 1
            zz = zb[o[:k90]]
            return {"top_node_z": float(zb[o[0]]), "top_share": float(w_[o[0]] / w_.sum()), "z90_min_max": [float(zz.min()), float(zz.max())], "n90": k90,
                    "rotation_fraction": float((P6[:, 3:] ** 2).sum() / (P6**2).sum()), "x0_top": X0[o[0]].round(3).tolist()}
        modes = {}
        for nm, KGv in (("X0", KG0), ("u", KGs[best])):
            A_ = sym(Kf + KGv + KSPf)
            lam, vec, err = DK.eigs_near(A_, Ml, 12, target=0.0, tol=1e-9, max_it=800)
            modes[nm] = (lam, vec / np.sqrt(np.einsum("ij,ij->i", vec, (Ml @ vec.T).T))[:, None])
        l0_, v0_ = modes["X0"]
        l1_, v1_ = modes["u"]
        G = np.abs(v0_ @ (Ml @ v1_.T))  # M-orthonormal vectors -> |<phi_i, psi_j>_M| (the MAC of M-normalised modes)
        rec = []
        for i in range(len(l0_)):
            j = int(np.argmax(G[i]))
            rec.append({"mode_X0": i + 1, "lambda_X0": float(l0_[i]), "f_X0_Hz": float(np.sqrt(l0_[i]) / 2 / np.pi), "matched_mode_u": j + 1, "overlap": float(G[i, j]), "lambda_u": float(l1_[j]),
                        "shift_pct": float(100 * (l1_[j] / l0_[i] - 1)), "first_order_dlambda": float(v0_[i] @ (dK @ v0_[i])), "loc": locate(v0_[i]),
                        "rayleigh_per_M": {"K": float(v0_[i] @ (Kf @ v0_[i])), "K_G(X0)": float(v0_[i] @ (KG0 @ v0_[i])), "K_G(u)": float(v0_[i] @ (KGs[best] @ v0_[i])), "K_SP": float(v0_[i] @ (KSPf @ v0_[i]))}})
            DK.stamp(f"[mode {i + 1}] lam_X0 {l0_[i]:.4f} ({rec[-1]['f_X0_Hz']:.4f} Hz) -> u-mode {j + 1} overlap {G[i, j]:.4f} lam {l1_[j]:.4f} shift {rec[-1]['shift_pct']:+.4f} %; first-order {rec[-1]['first_order_dlambda']:+.4e} vs exact {l1_[j] - l0_[i]:+.4e}; "
                     f"top node z {rec[-1]['loc']['top_node_z']:.2f} share {rec[-1]['loc']['top_share']:.3f}; 90 % support z {rec[-1]['loc']['z90_min_max'][0]:.1f}..{rec[-1]['loc']['z90_min_max'][1]:.1f} ({rec[-1]['loc']['n90']} nodes); rot frac {rec[-1]['loc']['rotation_fraction']:.3f}; per unit M: K {rec[-1]['rayleigh_per_M']['K']:.2f} K_G0 {rec[-1]['rayleigh_per_M']['K_G(X0)']:.2f} K_Gu {rec[-1]['rayleigh_per_M']['K_G(u)']:.2f} K_SP {rec[-1]['rayleigh_per_M']['K_SP']:.2f}")
        doc["modes"] = rec
        pj = out.with_name("kgdiag_profile.json")
        pj.write_text(json.dumps(doc, indent=1, default=float) + "\n")
        DK.stamp(f"written {pj}")
        return 0

    # sensitivity of the direct effect to the proxy (scale of u, and the other proxies)
    sens = {}
    for nm in prox:
        n_ = nm["proxy"]
        if n_ == best or n_.endswith("*1"):
            continue
        Ax, Apx, kqx = factor(KGs[n_])
        ux = solve(kqx, Apx, f_false)
        sens[n_] = {"dK_rel": nm["dK_rel"], "direct_delta_pct": pctd(mets_red(ux), res["a_KG0_Ffalse"])}
        DK.stamp(f"[static direct delta % | proxy {n_}] {json.dumps({q: round(x, 3) for q, x in sens[n_]['direct_delta_pct'].items()})}")
        kqx.destroy()
    for sc in (0.5, 1.5):
        us_ = ubest * sc
        KGx = kg_free(us_)
        Ax, Apx, kqx = factor(KGx)
        ux = solve(kqx, Apx, f_false)
        sens[f"best*{sc}"] = {"dK_rel": fro(KGx - KG0) / n0, "KG_norm_change_vs_X0_pct": 100 * (fro(KGx) / n0 - 1), "direct_delta_pct": pctd(mets_red(ux), res["a_KG0_Ffalse"])}
        DK.stamp(f"[static direct delta % | best*{sc}] {json.dumps({q: round(x, 3) for q, x in sens[f'best*{sc}']['direct_delta_pct'].items()})}")
        kqx.destroy()
    doc["static"]["sensitivity_direct"] = sens
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(doc, indent=1, default=float) + "\n")

    # ------------------------------------------------------------------ step 2/4: structure and decomposition of dK_G
    dKn = fro(dK)
    doc["dK"] = {"rel_fro": dKn / n0, "KG_norm_change_pct": 100 * (fro(KGs[best]) / n0 - 1)}
    node_of = free // dpn
    comp = free % dpn
    is_tr = comp < 3
    zn = zb[node_of]
    coo = dK.tocoo()
    c0 = KG0.tocoo()
    def blocks(coo_m):
        tr_r, tr_c = is_tr[coo_m.row], is_tr[coo_m.col]
        v2 = coo_m.data**2
        return {"tt": float(v2[tr_r & tr_c].sum()), "tr+rt": float(v2[tr_r ^ tr_c].sum()), "rr": float(v2[~tr_r & ~tr_c].sum())}
    bd_, b0_ = blocks(coo), blocks(c0)
    doc["dK"]["fro2_share_by_dof_block"] = {k: v / sum(bd_.values()) for k, v in bd_.items()}
    doc["dK"]["K_G0_fro2_share_by_dof_block"] = {k: v / sum(b0_.values()) for k, v in b0_.items()}
    doc["dK"]["fro2_dK_over_fro2_KG0_by_block"] = {k: (bd_[k] / b0_[k] if b0_[k] else None) for k in bd_}
    by_band = {}
    for lo, hi in BANDS:
        m = (zn >= lo) & (zn < hi)
        rm = m[coo.row]
        r0m = m[c0.row]
        by_band[f"{lo}-{hi}"] = {"dK_row_fro2_share": float((coo.data[rm] ** 2).sum() / (coo.data**2).sum()), "KG0_row_fro2_share": float((c0.data[r0m] ** 2).sum() / (c0.data**2).sum()),
                                 "local_dK_over_KG0_rel": float(np.sqrt((coo.data[rm] ** 2).sum() / max((c0.data[r0m] ** 2).sum(), 1e-300)))}
    doc["dK"]["by_band"] = by_band
    DK.stamp(f"dK_G: ||dK||_F/||K_G0||_F {dKn / n0:.4e}; ||K_G|| change {doc['dK']['KG_norm_change_pct']:+.3f} %; fro^2 shares by DOF block {json.dumps({k: round(v, 4) for k, v in doc['dK']['fro2_share_by_dof_block'].items()})}")
    DK.stamp(f"  K_G0 shares {json.dumps({k: round(v, 4) for k, v in doc['dK']['K_G0_fro2_share_by_dof_block'].items()})}; dK^2/K_G0^2 by block {json.dumps({k: (None if v is None else round(v, 5)) for k, v in doc['dK']['fro2_dK_over_fro2_KG0_by_block'].items()})}")
    for k, v in by_band.items():
        DK.stamp(f"  band z {k}: dK row share {v['dK_row_fro2_share']:.4f} (K_G0 row share {v['KG0_row_fro2_share']:.4f}); local ||dK||/||K_G0|| {v['local_dK_over_KG0_rel']:.4e}")
    # force step on the static solution and its first-order effect on the response, by band and row DOF type (additive: linear metrics)
    dF = dK @ u_a
    tot_first = -solve(kq0, Ap0, dF)
    m_a = res["a_KG0_Ffalse"]
    m_first = mets_red(tot_first)  # metrics are linear in U except abs(): evaluate delta via signed difference below
    def signed(ured):
        o = metrics(trans(full_from_red(ured)))  # abs applied for flap/edge; recompute sign relative to a
        return o
    # additive delta of every metric: metric(u_a + du) - metric(u_a) for each piece (linear in du up to the abs, which does not flip)
    def dmet(du):
        o1 = metrics(trans(full_from_red(u_a + du)))
        return {k: o1[k] - m_a[k] for k in o1}
    exact = {k: res["b_KGu_Ffalse"][k] - m_a[k] for k in m_a}
    first = dmet(tot_first)
    doc["decomposition"] = {"total_first_order_delta": first, "total_exact_delta_b_minus_a": exact, "dF_norm_over_f_norm": float(np.linalg.norm(dF) / np.linalg.norm(f_false)),
                            "u_dK_u_over_u_A_u": float(u_a @ dF / (u_a @ (A0 @ u_a))), "pieces": {}}
    DK.stamp(f"first-order delta of metrics vs exact: first {json.dumps({k: round(v, 5) for k, v in first.items()})}; exact {json.dumps({k: round(v, 5) for k, v in exact.items()})}; ||dK u||/||f|| {doc['decomposition']['dF_norm_over_f_norm']:.3e}; u.dK.u/u.A.u {doc['decomposition']['u_dK_u_over_u_A_u']:.3e}")
    for lo, hi in BANDS:
        for typ, tm in (("trans-rows", is_tr), ("rot-rows", ~is_tr)):
            m = ((zn >= lo) & (zn < hi)) & tm
            if not m.any():
                continue
            dFm = np.where(m, dF, 0.0)
            if not dFm.any():
                continue
            du = -solve(kq0, Ap0, dFm)
            dm = dmet(du)
            doc["decomposition"]["pieces"][f"z{lo}-{hi}|{typ}"] = {"dF_norm": float(np.linalg.norm(dFm)), "u_dot_dF": float(u_a[m] @ dFm[m]), "dmetric_first_order": dm,
                                                                  "share_of_tip_flap_delta": float(dm["tip_flap"] / first["tip_flap"]) if first["tip_flap"] else None}
    for k, v in doc["decomposition"]["pieces"].items():
        DK.stamp(f"  piece {k}: |dF| {v['dF_norm']:.3e} u.dF {v['u_dot_dF']:+.3e}; d tip_flap {v['dmetric_first_order']['tip_flap']:+.5f} m ({v['share_of_tip_flap_delta'] if v['share_of_tip_flap_delta'] is None else round(v['share_of_tip_flap_delta'], 3)} of total); d twist 0.8 {v['dmetric_first_order']['twist_0.8']:+.5f} deg")
    kq0.destroy(), kqb.destroy()

    # ------------------------------------------------------------------ step 5: eigen, inertia
    eig = {}
    for nm, KGv in (("K_G(X0)", KG0), ("K_G(X0+u)", KGs[best])):
        A_ = sym(Kf + KGv + KSPf)
        inert = DK.inertia(A_)
        lam, vec, err = DK.eigs_near(A_, Ml, 6, target=0.0, tol=1e-9, max_it=600)
        eig[nm] = {"inertia": inert, "lambda": lam.tolist(), "freq_Hz": (np.sqrt(np.maximum(lam, 0)) / (2 * np.pi)).tolist(), "eig_err": err.tolist()}
        if nm == "K_G(X0)":
            phis = vec
        DK.stamp(f"[eig {nm}] inertia {inert}; lambda {np.array2string(lam, precision=6)}; f Hz {np.array2string(np.sqrt(np.maximum(lam, 0)) / (2 * np.pi), precision=5)}")
    l0, l1 = np.array(eig["K_G(X0)"]["lambda"]), np.array(eig["K_G(X0+u)"]["lambda"])
    eig["shift_pct"] = (100 * (l1 / l0 - 1)).tolist()
    fo = []
    for phi in phis:
        phi_n = phi / np.sqrt(phi @ (Ml @ phi))
        fo.append(float(phi_n @ (dK @ phi_n)))
    eig["first_order_dlambda_phi_dK_phi"] = fo
    eig["exact_dlambda"] = (l1 - l0).tolist()
    # Rayleigh C = eta_k A + eta_m M_l : relative change at the refactorization; and the damping ratio of the lowest modes
    dC = fro(ETA_K * dK) / fro(ETA_K * (Kf + KG0 + KSPf) + ETA_M * Ml)
    om0, om1 = np.sqrt(np.maximum(l0, 0)), np.sqrt(np.maximum(l1, 0))
    zeta = lambda om: 0.5 * (ETA_K * om + ETA_M / om)  # noqa: E731  (A-orthogonal modes: C_ii = eta_k lambda + eta_m)
    eig["rayleigh"] = {"rel_fro_change_C": dC, "zeta_old": zeta(om0).tolist(), "zeta_new_same_eta": zeta(om1).tolist(), "zeta_change_pct": (100 * (zeta(om1) / zeta(om0) - 1)).tolist()}
    DK.stamp(f"[eig] shift % {np.array2string(np.array(eig['shift_pct']), precision=4)}; first-order dlambda {np.array2string(np.array(fo), precision=4)} vs exact {np.array2string(l1 - l0, precision=4)}; Rayleigh ||dC||/||C|| {dC:.3e}; zeta change % {np.array2string(100 * (zeta(om1) / zeta(om0) - 1), precision=4)}")
    doc["eig"] = eig
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(doc, indent=1, default=float) + "\n")
    DK.stamp(f"written {out}")
    return 0


if __name__ == "__main__":
    rc = main()
    sys.stdout.flush()
    import os

    os._exit(rc)
