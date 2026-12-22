"""L5 two-way T100: T-b (a tip force swept in the chord through a rigid ring of the blade) and the V1 decomposition (README section 3).

Pure parts first (tested): ``nearest_ring``, ``load_in_rotor_frame``, ``shear_components``.  The drivers are added below them.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t14_core as K14  # noqa: E402

WEB_MIN_NODES = 8  # l5tw_t98_run.WEB_MIN_NODES: the web realisation of a strip needs this many web-only nodes in the strip's 0.5 m bin
COMPONENTS = ("Fx", "Fy", "Fz", "Mx", "My", "Mz")


def nearest_ring(z_mean, z_target: float) -> int:
    """Index of the ring whose mean blade z is nearest ``z_target``."""
    return int(np.argmin(np.abs(np.asarray(z_mean, float) - z_target)))


def load_in_rotor_frame(r0, c_hat, h_hat, p: float, force: float, rotation, center) -> tuple[np.ndarray, np.ndarray]:
    """``(P, F)`` in the coned (rotor) frame of the load of T-b: the force ``force`` along ``h_hat`` at ``r0 + p c_hat`` (blade-frame vectors), the point rotated about ``center`` by
    ``rotation`` (the cone about the hub), the vector rotated only."""
    center = np.asarray(center, float)
    P_blade = np.asarray(r0, float) + p * np.asarray(c_hat, float)
    return center + np.asarray(rotation, float) @ (P_blade - center), force * (np.asarray(rotation, float) @ np.asarray(h_hat, float))


def shear_components(bp, Xb, f_blade, kp_bd, support, coupling) -> tuple[dict, dict]:
    """The T14 ``shear`` group of every strip split into its six wrench columns (``Fx, Fy, Fz`` about nothing, ``Mx, My, Mz`` about the strip's reference-axis point), each realised
    minimum-norm through the skin nodes of the strip and through its web-only nodes (strips without enough web nodes, or a rank-deficient set, fall back to the skin, as in
    ``l5tw_t98_run.state_loads``).  Returns ``({name: {"skin": f, "web": f}}, meta)``; the components add up to the T98 ``shear`` and ``shear_web`` fields."""
    rows, F_all, M_all, z_all = bp.bin_rows(Xb, f_blade, kp_bd)

    def ref_axis(z):
        return bp.ref_axis_mesh(kp_bd, z)

    r_all, r_root = ref_axis(z_all), ref_axis(0.0)[0]
    z_mid = 0.5 * (np.concatenate([[0.0], z_all[:-1]]) + z_all)
    groups = K14.wrench_groups(r_all, F_all, M_all, K14.axis_tangent(ref_axis, z_mid), r_root)
    k_strip = np.floor(Xb[:, 2] / bp.STRIP_M).astype(int)
    loaded = np.zeros(len(Xb), bool)
    loaded[support] = True
    bins = [b for b in np.unique(k_strip) if np.any(f_blade[k_strip == b])]
    if len(bins) != len(z_all):
        raise RuntimeError(f"{len(bins)} loaded bins against {len(z_all)} strips")
    out = {name: {"skin": np.zeros_like(f_blade), "web": np.zeros_like(f_blade)} for name in COMPONENTS}
    fallback = []
    for i, b in enumerate(bins):
        m = np.flatnonzero((k_strip == b) & loaded)
        mw = np.flatnonzero((k_strip == b) & ~coupling)
        r0 = ref_axis(z_all[i])[0]
        web_ok = False
        if len(mw) >= WEB_MIN_NODES:
            try:
                K14.distribute_wrench(Xb[mw], r0, groups["shear"][i, :3], groups["shear"][i, 3:])
                web_ok = True
            except ValueError:
                web_ok = False
        if not web_ok:
            fallback.append(int(i))
        for j, name in enumerate(COMPONENTS):
            w = np.zeros(6)
            w[j] = groups["shear"][i, j]
            out[name]["skin"][m] += K14.distribute_wrench(Xb[m], r0, w[:3], w[3:])
            if web_ok:
                out[name]["web"][mw] += K14.distribute_wrench(Xb[mw], r0, w[:3], w[3:])
            else:
                out[name]["web"][m] += K14.distribute_wrench(Xb[m], r0, w[:3], w[3:])
    meta = {"n_strips": int(len(z_all)), "z_strips": z_all.tolist(), "shear_wrench": groups["shear"].tolist(), "web_realisation_fallback_strips": fallback,
            "n_web_realised": int(len(z_all) - len(fallback))}
    return out, meta


# ---------------------------------------------------------------------------------------------------------------
# the driver: one operator per invocation
# ---------------------------------------------------------------------------------------------------------------
import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import os  # noqa: E402
import time  # noqa: E402

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
os.environ.setdefault("V2_BLADE_CHORD_DIVISIONS", "20")

REPO = Path(__file__).resolve().parents[1]
T100 = REPO / "logs/l5_twoway/t100"
SCRATCH = Path(os.environ.get("SCRATCH", ""))
T5F_MEANS = SCRATCH / "l5_twoway/t5f/n20_means.npz"
T64_MEANS = REPO / "logs/l5_twoway/t64/long/means.npz"
PRESETS = [(T100 / "README.md", T100 / "preset_sha256.txt")]
FORCE = 1.0e4
POSITIONS = (-0.30, -0.20, -0.10, 0.0, 0.10, 0.20)
READ_FRACS = (0.4, 0.5, 0.6, 0.7)
LOAD_Z = (100.0, 85.0)
TORQUE = 3.0e4


def check_preset() -> str:
    """The pre-set and every addendum listed in ``PRESETS`` must match their hashes (exit 3 otherwise)."""
    for p in sorted(T100.glob("README_addendum*.md")):
        n = p.stem.split("addendum")[-1]
        if (p, T100 / f"addendum{n}_sha256.txt") not in PRESETS:
            PRESETS.append((p, T100 / f"addendum{n}_sha256.txt"))
    for doc, h in PRESETS:
        if hashlib.sha256(doc.read_bytes()).hexdigest() != h.read_text().split()[0]:
            print(f"{doc.name} of T100 does not match its hash: refusing to run", file=sys.stderr)
            raise SystemExit(3)
    return hashlib.sha256(PRESETS[0][0].read_bytes()).hexdigest()


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--op", choices=("K", "Keff", "KG", "KSP"), required=True, help="K = elastic, Keff = K + K_G + K_SP (production), KG = K + K_G, KSP = K + K_SP (the two preload terms apart)")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--t5f", type=Path, default=T5F_MEANS)
    ap.add_argument("--t64", type=Path, default=T64_MEANS)
    ap.add_argument("--load-z", type=float, nargs="+", default=None, help="loaded stations [m] (default: 100 and 85)")
    ap.add_argument("--no-v1", action="store_true", help="T-b only: skip the t64 control, the V1 decomposition and the audit")
    ap.add_argument("--smoke", action="store_true", help="one loaded station, two positions, two V1 components: timing and code path only")
    a = ap.parse_args(argv)
    positions, load_z, components = (POSITIONS, LOAD_Z, COMPONENTS) if not a.smoke else ((-0.1, 0.1), (100.0,), ("Fy", "Mz"))
    if a.load_z:
        load_z = tuple(a.load_z)
    sys.path.insert(0, str(REPO))
    preset = check_preset()
    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)

    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    import l5tw_t5d_core as C
    import l5tw_t5d_defs as D
    import l5tw_t14_run as R14
    import l5tw_t33_twist_diag as T33
    import l5tw_t83_section_read as T83
    import l5tw_t98_core as C98
    import l5tw_t98_run as R98
    import l5tw_t100_audit as AU
    import l5tw_t100_core as C100
    import scipy.sparse as sp
    import twist_p1 as tp
    from scipy.spatial import cKDTree

    cone, hub = R14.CONE, R14.HUB
    run_X = np.asarray(np.load(a.t64)["X"], float)
    mesh, asm, moved = R98.build_shell_run(cone, 20.0, run_X)
    Xc = np.asarray(mesh.coords_array, float)
    n_dof, dpn = asm.dofs_count, asm.dofs_per_node
    Xb = C.to_blade_frame_points(Xc, cone, (0.0, 0.0, -hub))
    Rc = C.cone_rotation(cone)
    center = np.array([0.0, 0.0, -hub])
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    m = T33.Mesh("n20")
    coupling = np.asarray(m.coupling, bool)
    gate_g0 = {"max_dist_run_m": float(np.abs(m.X - Xc).max()), "n_nodes_moved_to_run": int(moved.sum())}
    stamp(f"mesh {len(Xc)} nodes; structure mesh vs this mesh max {gate_g0['max_dist_run_m']:.2e}")
    K_eff, free, f_cf = X5.rotating_system(asm, mesh, bp)
    r, c, v = asm._rust.assemble_k()
    K_el = sp.coo_matrix((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(n_dof, n_dof)).tocsr()
    # the spin-softening block as ``l5_oneway_bd_parity.rotating_keff`` builds it; K_G = K_eff - K - K_SP.  Gate: K_G annihilates a rigid translation (K_SP does not).
    mr, _, mv = asm._rust.assemble_m()
    nodal_m = np.zeros(mesh.node_count)
    for row, val in zip(np.asarray(mr), np.asarray(mv), strict=True):
        if row % dpn < 3:
            nodal_m[row // dpn] += val / 3.0
    blk = -R14.OMEGA**2 * (np.eye(3) - np.outer(bp.AXIS, bp.AXIS))
    node0 = np.arange(mesh.node_count) * dpn
    K_sp = sp.coo_matrix((np.concatenate([nodal_m * blk[i, j] for i in range(3) for j in range(3)]), (np.concatenate([node0 + i for i in range(3) for j in range(3)]), np.concatenate([node0 + j for i in range(3) for j in range(3)]))),
                         shape=(n_dof, n_dof)).tocsr()
    K_g = (K_eff - K_el - K_sp).tocsr()
    t_x = np.zeros(n_dof)
    t_x[0::dpn] = 1.0
    gate_g0["K_G_translation_residual_rel"] = float(np.linalg.norm(K_g @ t_x) / max(np.linalg.norm(K_sp @ t_x), 1e-300))
    gate_g0["K_G_asymmetry_rel"] = float(abs(K_g - K_g.T).max() / max(abs(K_g).max(), 1e-300))
    K = {"K": K_el, "Keff": K_eff, "KG": (K_el + K_g).tocsr(), "KSP": (K_el + K_sp).tocsr()}[a.op]
    free_mask = np.zeros(n_dof, bool)
    free_mask[free] = True
    stamp(f"operator {a.op} assembled")
    rings = T83.physical_rings(m.st["ring_label"])
    z_mean = np.array([Xb[g, 2].mean() for g in rings])
    sup = coupling
    doc: dict = {"config": {"op": a.op, "preset_sha256": preset, "force_N": FORCE, "positions": list(positions), "read_fracs": list(READ_FRACS), "load_z": list(load_z), "smoke": bool(a.smoke), "aeroelast": sys.modules["aeroelast"].__file__,
                            "env": {k: v for k, v in sorted(os.environ.items()) if k.startswith(("V2_BLADE", "IEA15", "OMP_"))}}, "gates": {"G0": gate_g0}, "sweeps": {}, "timing": {}}

    def save(tag):
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc) + "\n")
        stamp(f"saved after {tag}")

    def reads(Ur):
        Ub = Ur @ Rc
        out = {}
        for name, mask in (("skin", sup), ("all", np.ones(len(Xc), bool))):
            pr = D.ours_profiles(Xb[mask], Ub[mask], kp_bd)
            out[name] = {str(x): float(K14.at_fracs(pr["z"], pr["rot_deg"], (x,))[str(x)]) for x in READ_FRACS}
        return out

    # ---- T-b: a force swept in the chord through ONE rigid ring ---------------------------------------------------------
    for zl in load_z:
        ir = nearest_ring(z_mean, zl)
        ring = m.full_ring(rings[ir])
        c_hat, h_hat, chord = C100.ring_axes(Xb[ring])
        z_ring = float(Xb[ring, 2].mean())
        r0 = bp.ref_axis_mesh(kp_bd, z_ring)[0]
        T, active = C100.rigid_body_transform(Xc, ring, 0, n_dof)
        KB, _f0, free_B = C98.reduce_system(K, np.zeros(n_dof), T, active, free_mask)
        solver = C98.FactoredSolver(asm, KB, free_B)
        stamp(f"z_L {zl}: ring {ir} ({len(ring)} nodes, mean z {z_ring:.3f}), chord {chord:.3f}, c_hat {np.round(c_hat[:2], 4)}; factorised")
        xm = Xc[ring[0]]
        rec: dict = {"ring": int(ir), "n_ring_nodes": int(len(ring)), "z_ring": z_ring, "chord": chord, "c_hat": c_hat.tolist(), "h_hat": h_hat.tolist(), "r0_blade": r0.tolist(), "theta": {"skin": [], "all": []}}
        for p in positions:
            P, Fv = load_in_rotor_frame(r0, c_hat, h_hat, p, FORCE, Rc, center)
            F, M = C100.wrench_at_master(Fv, P, xm)
            f = np.zeros(n_dof)
            f[dpn * ring[0]:dpn * ring[0] + 3], f[dpn * ring[0] + 3:dpn * ring[0] + 6] = F, M
            u = T @ solver.solve(T.T @ f)
            rd = reads(np.column_stack([u[d::dpn] for d in range(3)]))
            for nm in ("skin", "all"):
                rec["theta"][nm].append(rd[nm])
        f = np.zeros(n_dof)
        f[dpn * ring[0] + 3:dpn * ring[0] + 6] = TORQUE * (Rc @ np.array([0.0, 0.0, 1.0]))
        u = T @ solver.solve(T.T @ f)
        rec["theta_torque"] = reads(np.column_stack([u[d::dpn] for d in range(3)]))
        doc["sweeps"][f"zL{int(zl)}"] = rec
        save(f"sweep z_L {zl}")

    if a.op == "Keff" and not a.no_v1:
        # ---- C-A1b: the stack reproduces T98's A on the stored t64 loads ------------------------------------------------
        solver = C98.FactoredSolver(asm, K_eff, free)

        def means_field(path):
            mz = np.load(path)
            Fm = np.asarray(mz["F"], float)
            sel = np.flatnonzero(np.linalg.norm(Fm, axis=1) > 0.0)
            dist, j = cKDTree(Xc).query(np.asarray(mz["X"], float)[sel])
            if dist.max() > 1e-6 or len(np.unique(j)) != len(sel):
                raise RuntimeError(f"{path}: loaded nodes not on the mesh")
            f3 = np.zeros((len(Xc), 3))
            f3[j] = Fm[sel]
            return f3

        def dof(f3):
            f = np.zeros(n_dof)
            for d in range(3):
                f[d::dpn] = f3[:, d]
            return f

        def solve_field(f3, extra=None):
            f = dof(f3) + (0.0 if extra is None else extra)
            u = solver.solve(f)
            return np.column_stack([u[d::dpn] for d in range(3)])

        full_fracs = R14.FRACS

        def slab_full(Ur):
            Ub = Ur @ Rc
            pr = D.ours_profiles(Xb[sup], Ub[sup], kp_bd)
            return {str(x): float(K14.at_fracs(pr["z"], pr["rot_deg"], (x,))[str(x)]) for x in full_fracs}

        t64 = slab_full(solve_field(means_field(a.t64), f_cf))
        doc["t64_total_slab"] = t64
        stamp(f"t64 total slab 0.6R {t64['0.6']:+.4f}")
        # ---- V1 decomposition ---------------------------------------------------------------------------------------------
        f5 = means_field(a.t5f)
        f_blade = C.to_blade_frame_vectors(f5, cone)
        support = np.flatnonzero(np.linalg.norm(f5, axis=1) > 0.0)
        loads, meta = R98.state_loads(bp, Xb, f_blade, kp_bd, support, coupling)
        comps, cmeta = shear_components(bp, Xb, f_blade, kp_bd, support, coupling)
        doc["v1"] = {"fracs": list(full_fracs), "meta": {"n_web_realised": cmeta["n_web_realised"], "fallback": cmeta["web_realisation_fallback_strips"], "n_strips": cmeta["n_strips"]},
                     "total": {"skin": slab_full(solve_field(loads["shear"] @ Rc.T)), "web": slab_full(solve_field(loads["shear_web"] @ Rc.T))}, "components": {}}
        doc["v1"]["fields_gate"] = {"skin": float(np.abs(sum(c_["skin"] for c_ in comps.values()) - loads["shear"]).max()), "web": float(np.abs(sum(c_["web"] for c_ in comps.values()) - loads["shear_web"]).max())}
        for name in components:
            doc["v1"]["components"][name] = {"skin": slab_full(solve_field(comps[name]["skin"] @ Rc.T)), "web": slab_full(solve_field(comps[name]["web"] @ Rc.T))}
            stamp(f"V1 component {name}: web - skin at 0.6R {doc['v1']['components'][name]['web']['0.6'] - doc['v1']['components'][name]['skin']['0.6']:+.4f}")
        # ---- wrench audit (no solve) ---------------------------------------------------------------------------------------
        doc["audit"] = {"shear_skin_vs_web": AU.audit_realisations(Xb, loads["shear"], loads["shear_web"], kp_bd, meta["z_strips"], bp)}
        for name in components:
            doc["audit"][name] = AU.audit_realisations(Xb, comps[name]["skin"], comps[name]["web"], kp_bd, meta["z_strips"], bp)
            for key, fld in (("skin", comps[name]["skin"]), ("web", comps[name]["web"])):
                doc["audit"][f"{name}_{key}_axial_share"] = float(np.linalg.norm(fld[:, 2]) / max(np.linalg.norm(fld), 1e-300))
        save("v1 and audit")
    doc["timing"]["elapsed_s"] = time.time() - t0
    save("all")
    return 0


if __name__ == "__main__":
    sys.exit(main())
