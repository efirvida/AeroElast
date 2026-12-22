"""L5 two-way T101b (pre-set ``logs/l5_twoway/t101/README_b.md``, sha256 in ``preset_b_sha256.txt``): the shear-centre offset of the shell blade against the 0R 6x6 outboard of 0.7 R, with every ring of the
shell rigid in its plane (T98 ``B_all``) and a rigid load ring (T100 T-b), preload ON (K_eff / BeamDyn at 7.56 rpm) and OFF (K / BeamDyn stopped).

Pure parts first (tested in ``tools/tests/test_l5tw_t101_tb.py``): station heights, the 6 m usability rule, the zero positions and ``De = p0_shell - p0_BD``, the lever line, the effective lever of a load
set, the twist conversion, the outcome classes O1 / O2 / O3 and the remainder rule of the README; ``compose_operator`` (the T100 rigid load ring composed with the T98 ring constraint, exact elimination).
Drivers below them, one invocation per factorisation::

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t101_tb.py shell --op Keff|K --constraint all|none --z-load 100 --out <json>
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t101_tb.py bd --work <dir> --out <json>
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t101_tb.py control|report ...

Existing tools are imported, never edited.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
os.environ.setdefault("V2_BLADE_CHORD_DIVISIONS", "20")
os.environ.setdefault("IEA15_DECK_DIR", str(REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"))
import l5tw_t98_core as C98  # noqa: E402
import l5tw_t100_core as C100  # noqa: E402

LOGS = REPO / "logs/l5_twoway"
OUT = LOGS / "t101"
R_ROTOR, HUB = 120.97, 3.97
FRACS = (0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
SEGMENTS = ((0.4, 0.5), (0.5, 0.6), (0.7, 0.8), (0.8, 0.9), (0.9, 0.95))
POSITIONS = (-0.30, -0.20, -0.10, 0.0, 0.10, 0.20)  # T100
FORCE = 1.0e4
MARGIN_M = 6.0
TOL_INC = 0.03  # README_b 4: deg
BLADE_0R = LOGS / "t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat"
BLADE_NOK = LOGS / "t98/blade_r0_noK1626.dat"
T5F_MEANS = Path(os.environ.get("SCRATCH", "")) / "l5_twoway/t5f/n20_means.npz"
T64_MEANS = LOGS / "t64/long/means.npz"
PRESETS = ((OUT / "README_b.md", OUT / "preset_b_sha256.txt"),)


# ---------------------------------------------------------------------------------------------------------------- pure parts
def z_of(frac: float) -> float:
    """Height [m] of the reading radius ``frac`` r/R (``x R - hub``, as T100 / T101)."""
    return frac * R_ROTOR - HUB


def usable(z_ring: float, z_hi: float, margin: float = MARGIN_M) -> bool:
    """README_b 1: a (level, segment) pair is usable iff the loaded ring is at least ``margin`` above the upper reading radius of the segment."""
    return bool(z_ring - z_hi >= margin - 1e-9)


def segment_offsets_tb(p, shell, bd, nok) -> dict:
    """README_b 1.  Each of ``shell``, ``bd``, ``nok`` is ``(theta_a, theta_b)`` over the positions ``p``: ``p0`` = the zero of ``theta_b - theta_a``.
    ``e_bd = p0_bd - p0_noK``, ``e_shell = p0_shell - p0_noK`` and ``De = e_shell - e_bd = p0_shell - p0_bd`` (the geometry baseline ``p0_noK`` cancels in ``De``)."""
    p0 = {k: C100.segment_zero(p, *v)["p0"] for k, v in (("p0_shell", shell), ("p0_bd", bd), ("p0_noK", nok))}
    return {**p0, "e_bd": p0["p0_bd"] - p0["p0_noK"], "e_shell": p0["p0_shell"] - p0["p0_noK"], "De": p0["p0_shell"] - p0["p0_bd"]}


def lever_line(levers, values) -> dict:
    """``De`` against the lever of the load: a straight line over two or more usable levels; ``value_at(l)`` evaluates it; ``slope`` is None for a single level (reported as it is, ``n == 1``)."""
    lv, vv = np.asarray(levers, float), np.asarray(values, float)
    if len(lv) < 2:
        v0 = float(vv[0])
        return {"n": 1, "slope": None, "intercept": v0, "value_at": lambda _l: v0, "max_residual": 0.0}
    slope, icpt = np.polyfit(lv, vv, 1)
    res = float(np.abs(vv - (slope * lv + icpt)).max())
    return {"n": int(len(lv)), "slope": float(slope), "intercept": float(icpt), "value_at": lambda l: float(slope * l + icpt), "max_residual": res}


def effective_lever(z, F, z0: float) -> float:
    """``|sum (z_i - z0) F_i| / |sum F_i|`` over the transverse nodal forces ``F`` (n, 2) at heights ``z`` above ``z0``: the lever of the resultant of everything outboard of ``z0``."""
    z, F = np.asarray(z, float), np.asarray(F, float)
    m = z > z0
    if not m.any():
        raise ValueError("no load outboard of the height")
    return float(np.linalg.norm(((z[m] - z0)[:, None] * F[m]).sum(axis=0)) / np.linalg.norm(F[m].sum(axis=0)))


def twist_increment(de: float, e_bd: float, dE_bd: float) -> float:
    """README_b 4: ``De / (-e_bd) * |dE_bd|`` [deg]: the fraction of the beam's local shear-twist coupling the shell misses, times the beam's own coupling increment over the segment."""
    if abs(e_bd) < 1e-9:
        raise ValueError("zero beam offset")
    return float(de / (-e_bd) * abs(dE_bd))


def outcome(pred_keff: float, pred_k: float, stored_inc: float, pre_inc: float, tol: float = TOL_INC) -> dict:
    """README_b 4, O1 / O2 / O3 for one segment."""
    miss_keff, miss_k = pred_keff - stored_inc, pred_k - (stored_inc - pre_inc)
    cls = "O3" if abs(miss_keff) > tol + 1e-12 else ("O1" if abs(miss_k) <= tol + 1e-12 else "O2")
    return {"class": cls, "miss_keff": miss_keff, "miss_k": miss_k, "tol": tol}


def remainder(p_rest: float, attributed_increments) -> float:
    """README_b 4: ``U = P_rest - sum of the attributed increments``."""
    return float(p_rest - sum(attributed_increments))


def pair_attributed(u: float, eps: float) -> bool:
    return bool(abs(u) <= eps + 1e-12)


def within(a: float, b: float, tol: float) -> bool:
    return bool(abs(a - b) <= tol + 1e-12)


def compose_operator(X, K, free_mask, loaded_ring, groups, span_dir) -> dict:
    """The T100 rigid load ring composed with the T98 in-plane-rigid stations (``T = T_ring @ T_rb``, as ``l5tw_t100_core.lever_sweep_prism``): groups that share a node with the loaded ring are dropped;
    ``K_B = T^t K T`` and the free unknowns.  ``ValueError`` (T98 ``reduce_system``) if a kept group holds a clamped node."""
    n_dof = K.shape[0]
    loaded = set(map(int, loaded_ring))
    kept = [np.asarray(g) for g in groups if not (set(map(int, g)) & loaded)]
    T, active = C100.rigid_body_transform(X, loaded_ring, 0, n_dof)
    if kept:
        T_ring, active_ring, _info = C98.build_transform(X, kept, span_dir, n_dof)
        T, active = T_ring @ T, active & active_ring
    KB, _f0, free_B = C98.reduce_system(K, np.zeros(n_dof), T, active, free_mask)
    return {"T": T, "active": active, "KB": KB, "free_B": free_B, "n_groups": len(kept), "n_dropped": len(groups) - len(kept)}


# ---------------------------------------------------------------------------------------------------------------- drivers
def check_preset() -> str:
    """README_b and every ``README_b_addendum*`` must match their hashes (exit 3 otherwise)."""
    pairs = list(PRESETS) + [(p, OUT / f"b_addendum{p.stem.split('addendum')[-1]}_sha256.txt") for p in sorted(OUT.glob("README_b_addendum*.md"))]
    for doc, h in pairs:
        if hashlib.sha256(doc.read_bytes()).hexdigest() != h.read_text().split()[0]:
            print(f"{doc.name} of T101b does not match its hash: refusing to run", file=sys.stderr)
            raise SystemExit(3)
    return hashlib.sha256(PRESETS[0][0].read_bytes()).hexdigest()


def _jl(path) -> dict:
    return json.loads(Path(path).read_text())


def assemble_operators(ctx, X5, bp, R14, sp):
    """T100's assembly of ``K`` and ``K_eff = K + K_G + K_SP`` (with its gates) on the shell of ``ctx``; returns ``({"K": csr, "Keff": csr}, free_mask, gates)``."""
    asm, mesh, n_dof, dpn = ctx.asm, ctx.mesh, ctx.n_dof, ctx.dpn
    K_eff, free, _f_cf = X5.rotating_system(asm, mesh, bp)
    r, c, v = asm._rust.assemble_k()
    K_el = sp.coo_matrix((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(n_dof, n_dof)).tocsr()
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
    gates = {"K_G_translation_residual_rel": float(np.linalg.norm(K_g @ t_x) / max(np.linalg.norm(K_sp @ t_x), 1e-300)), "K_G_asymmetry_rel": float(abs(K_g - K_g.T).max() / max(abs(K_g).max(), 1e-300))}
    free_mask = np.zeros(n_dof, bool)
    free_mask[free] = True
    return {"K": K_el, "Keff": K_eff}, free_mask, gates


def cmd_shell(a) -> int:
    preset = check_preset()
    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)

    sys.path.insert(0, str(REPO))
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    import l5tw_t14_core as K14
    import l5tw_t14_run as R14
    import l5tw_t83_section_read as T83
    import l5tw_t98_run as R98
    import l5tw_t100_blade as B100
    import scipy.sparse as sp

    ctx = R98.Context("run", T64_MEANS)
    D = ctx.D
    ops, free_mask, gates = assemble_operators(ctx, X5, bp, R14, sp)
    K = ops[a.op]
    stamp(f"{ctx.mesh.node_count} nodes; operator {a.op}; K_G translation residual {gates['K_G_translation_residual_rel']:.2e}")
    if gates["K_G_translation_residual_rel"] > 1e-6:
        print("K_G gate failed", file=sys.stderr)
        return 4
    Xc, Xb, Rc, dpn, n_dof = ctx.Xc, ctx.Xb, ctx.R_cone, ctx.dpn, ctx.n_dof
    center = np.array([0.0, 0.0, -R14.HUB])
    m = ctx.T33.Mesh("n20")
    rings = T83.physical_rings(m.st["ring_label"])
    z_mean = np.array([Xb[g, 2].mean() for g in rings])
    ir = B100.nearest_ring(z_mean, a.z_load)
    loaded = m.full_ring(rings[ir])
    groups, ginfo = [], {}
    if a.constraint == "all":
        groups, ginfo = ctx.stations(0.0, free_mask)
    op = compose_operator(Xc, K, free_mask, loaded, groups, tuple(float(v) for v in ctx.span))
    if a.dry:
        stamp(f"dry: ring {ir} z {float(Xb[loaded, 2].mean()):.3f} nodes {len(loaded)}; groups kept {op['n_groups']} dropped {op['n_dropped']}; K_B {op['KB'].shape}, free unknowns {len(op['free_B'])}")
        return 0
    solver = C98.FactoredSolver(ctx.asm, op["KB"], op["free_B"])
    c_hat, h_hat, chord = C100.ring_axes(Xb[loaded])
    z_ring = float(Xb[loaded, 2].mean())
    r0 = bp.ref_axis_mesh(ctx.kp_bd, z_ring)[0]
    stamp(f"z_L {a.z_load}: ring {ir} ({len(loaded)} nodes, z {z_ring:.3f}), chord {chord:.3f}; groups kept {op['n_groups']} dropped {op['n_dropped']}; factorised")
    xm = Xc[loaded[0]]
    rec: dict = {"ring": int(ir), "n_ring_nodes": int(len(loaded)), "z_ring": z_ring, "chord": chord, "c_hat": c_hat.tolist(), "h_hat": h_hat.tolist(), "r0_blade": r0.tolist(), "theta": {"skin": [], "all": []},
                 "n_groups": op["n_groups"], "n_dropped": op["n_dropped"], "stations": ginfo}

    def reads(Ur):
        Ub = Ur @ Rc
        out = {}
        for name, mask in (("skin", ctx.sup), ("all", np.ones(len(Xc), bool))):
            pr = D.ours_profiles(Xb[mask], Ub[mask], ctx.kp_bd)
            out[name] = {str(x): float(K14.at_fracs(pr["z"], pr["rot_deg"], (x,))[str(x)]) for x in FRACS}
        return out

    worst_rigid = 0.0
    for p in POSITIONS:
        P, Fv = B100.load_in_rotor_frame(r0, c_hat, h_hat, p, FORCE, Rc, center)
        F, M = C100.wrench_at_master(Fv, P, xm)
        f = np.zeros(n_dof)
        f[dpn * loaded[0]:dpn * loaded[0] + 3], f[dpn * loaded[0] + 3:dpn * loaded[0] + 6] = F, M
        u = op["T"] @ solver.solve(op["T"].T @ f)
        U = np.column_stack([u[d::dpn] for d in range(3)])
        th = np.column_stack([u[d::dpn] for d in range(3, 6)])
        d = Xc[loaded] - xm
        worst_rigid = max(worst_rigid, float(np.abs(U[loaded] - (U[loaded[0]] + np.cross(th[loaded[0]], d))).max() / max(np.abs(U).max(), 1e-300)))
        rd = reads(U)
        for nm in ("skin", "all"):
            rec["theta"][nm].append(rd[nm])
    rec["gate_loaded_ring_rigid_rel"] = worst_rigid
    doc = {"config": {"op": a.op, "constraint": a.constraint, "z_load": a.z_load, "preset_b_sha256": preset, "force_N": FORCE, "positions": list(POSITIONS), "fracs": list(FRACS), "aeroelast": sys.modules["aeroelast"].__file__,
                      "elapsed_s": time.time() - t0}, "gates": {"G0": gates, "loaded_ring_rigid_rel": worst_rigid}, "sweep": rec}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc) + "\n")
    stamp(f"saved {a.out}; loaded ring rigid to {worst_rigid:.1e}")
    return 0 if worst_rigid < 1e-9 else 4


def cmd_bd(a) -> int:
    preset = check_preset()
    sys.path.insert(0, str(REPO))
    import l5_oneway_bd_parity as bp
    import l5tw_t2_run as T2
    import l5tw_t5d_cross as X5
    import l5tw_t14_core as K14
    import l7c_cone_beamdyn as L7C
    import twist_p1 as tp

    t0 = time.time()
    MB = tp.MESH_TO_BD
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp_bd, axis=0), axis=1))])
    arc = arc / arc[-1]
    loads = {"Mz": (np.zeros(3), np.array([0, 0, 3.0e4])), "Fx": (np.array([2.0e4, 0, 0.0]), np.zeros(3)), "Fy": (np.array([0, 2.0e4, 0.0]), np.zeros(3))}  # T14 TIP_LOADS
    texts = {"full": BLADE_0R.read_text(), "noK": BLADE_NOK.read_text()}
    omega_on = X5.OMEGA
    doc: dict = {"preset_b_sha256": preset, "z_loads": list(a.z_loads), "fracs": list(FRACS), "omega_on": omega_on, "runs": {}, "failed": {},
                 "blade_sha256": {"full": hashlib.sha256(BLADE_0R.read_bytes()).hexdigest(), "noK": hashlib.sha256(BLADE_NOK.read_bytes()).hexdigest()}}
    a.work.mkdir(parents=True, exist_ok=True)
    for om_tag, om in (("on", omega_on), ("off", 0.0)):
        X5.OMEGA = om
        try:
            for bl, text in texts.items():
                base = X5.bd_run(bp, tp, L7C, T2, a.work, f"{om_tag}_{bl}_noload", 4.0, None, text)
                for z_l in a.z_loads:
                    tip_eta = float(np.interp(z_l, kp_bd[:, 2], arc))
                    for name, (Fv, Mv) in loads.items():
                        key = f"{om_tag}/{bl}/z{z_l:g}/{name}"
                        try:
                            rows = np.array([[tip_eta, *(Fv @ MB.T), *(Mv @ MB.T)]])
                            res = X5.bd_run(bp, tp, L7C, T2, a.work, f"{om_tag}_{bl}_z{z_l:g}_{name}", 4.0, L7C.rows_to_driver(rows, 4.0), text)
                            inc = res["twist_deg"] - base["twist_deg"]
                            doc["runs"][key] = {str(x): float(K14.at_fracs(res["z"], inc, (x,))[str(x)]) for x in FRACS}
                        except Exception as e:  # a BeamDyn run that does not converge is reported, not retried
                            doc["failed"][key] = f"{type(e).__name__}: {str(e)[:300]}"
                            print(f"[{time.time() - t0:6.0f}s] {key} FAILED {type(e).__name__}", flush=True)
        finally:
            X5.OMEGA = omega_on
    doc["elapsed_s"] = time.time() - t0
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(f"[{doc['elapsed_s']:6.0f}s] BeamDyn runs {len(doc['runs'])}, failed {len(doc['failed'])}", flush=True)
    return 0


# ---------------------------------------------------------------------------------------------------------------- control and report (login node)
OPS = ("K", "Keff")


def _shell(a, op, constraint, z):
    f = a.dir / f"shell_{op}_{constraint}_z{z:g}.json"
    return _jl(f) if f.exists() else None


def _thetas(rec, rd="skin"):
    """theta[frac] -> array over the positions."""
    keys = list(rec["theta"][rd][0].keys())  # the readings stored: T100's file has 0.4-0.7 only
    return {k: np.array([r[k] for r in rec["theta"][rd]]) for k in keys}


def _bd_lines(bd, om, blade, z, rec):
    """BeamDyn lines over the positions at every reading radius, from the stored tip responses of this load station (T100 ``bd_line``)."""
    c_hat, h_hat, p = np.array(rec["c_hat"]), np.array(rec["h_hat"]), np.array(POSITIONS)
    out = {}
    for x in FRACS:
        unit = {n: bd["runs"][f"{om}/{blade}/z{z:g}/{n}"][str(x)] for n in ("Fx", "Fy", "Mz")}
        out[str(x)] = np.array([C100.bd_line(unit, FORCE * h_hat, pp * c_hat) for pp in p])
    return out


def seg_rows(a, bd) -> list[dict]:
    """Every (op, z_L, segment) with the three zero positions: the shell ALL sweep against BeamDyn with the same preload state (ON for K_eff, OFF for K)."""
    p = np.array(POSITIONS)
    rows = []
    for op in OPS:
        om = "on" if op == "Keff" else "off"
        for z in (100.0, 108.0, 113.0):
            sh = _shell(a, op, "all", z)
            if sh is None:
                continue
            rec = sh["sweep"]
            th = _thetas(rec)
            try:
                lf, ln = _bd_lines(bd, om, "full", z, rec), _bd_lines(bd, om, "noK", z, rec)
            except KeyError:
                continue
            for lo, hi in SEGMENTS:
                k0, k1 = f"{lo:g}", f"{hi:g}"
                r = segment_offsets_tb(p, (th[k0], th[k1]), (lf[k0], lf[k1]), (ln[k0], ln[k1]))
                rows.append({"op": op, "z_L": z, "z_ring": rec["z_ring"], "seg": f"{lo:g}-{hi:g}", "lever": rec["z_ring"] - 0.5 * (z_of(lo) + z_of(hi)), "usable": usable(rec["z_ring"], z_of(hi)), **r})
    return rows


def cmd_control(a) -> int:
    preset = check_preset()
    doc: dict = {"preset_b_sha256": preset}
    bd = _jl(a.dir / "bd.json")
    p = np.array(POSITIONS)
    ok = True
    # C0 implementation: free shell + rigid load ring == T100's stored K_eff sweep
    s0 = _shell(a, "Keff", "none", 100.0)
    t100 = _jl(LOGS / "t100/blade_Keff.json")["sweeps"]["zL100"]
    d0 = max(abs(r1[str(x)] - r2[str(x)]) for rd in ("skin", "all") for r1, r2 in zip(s0["sweep"]["theta"][rd], t100["theta"][rd], strict=True) for x in (0.4, 0.5, 0.6, 0.7))
    doc["C0"] = {"max_abs_diff_deg": float(d0), "limit": 1e-4, "pass": bool(d0 <= 1e-4)}
    # C1 the constraint at T100's stations (shell only)
    doc["C1"] = {}
    for op, f in (("K", "blade_K.json"), ("Keff", "blade_Keff.json")):
        sh = _shell(a, op, "all", 100.0)
        th, th_t = _thetas(sh["sweep"]), _thetas(_jl(LOGS / f"t100/{f}")["sweeps"]["zL100"])
        for lo, hi in ((0.4, 0.5), (0.5, 0.6)):
            k0, k1 = f"{lo:g}", f"{hi:g}"
            p_all = C100.segment_zero(p, th[k0], th[k1])["p0"]
            p_free = C100.segment_zero(p, th_t[k0], th_t[k1])["p0"]
            doc["C1"][f"{op}/{k0}-{k1}"] = {"p0_all": p_all, "p0_free_T100": p_free, "diff_m": p_all - p_free, "limit": 0.0315, "G_prior": 0.015, "pass": bool(abs(p_all - p_free) <= 0.0315), "inside_G_prior": bool(abs(p_all - p_free) <= 0.015)}
    # C2 BeamDyn against the stored tip runs of T98 / T14
    st = {"full": _jl(LOGS / "t98/bd_r0_tip.json")["bd"]["tip"], "noK": _jl(LOGS / "t98/bd_r0nok_tip.json")["bd"]["tip"]}
    worst = 0.0
    for bl in ("full", "noK"):
        for n in ("Fx", "Fy", "Mz"):
            for x in (0.4, 0.5, 0.6, 0.7, 0.8, 0.95):
                ref, new = st[bl][n]["inc"][str(x)], bd["runs"][f"on/{bl}/z100/{n}"][str(x)]
                worst = max(worst, abs(new - ref) / max(abs(ref), 1e-300))
    doc["C2"] = {"max_rel": float(worst), "limit": 1e-6, "pass": bool(worst <= 1e-6), "failed_bd_runs": bd["failed"]}
    # job gates
    doc["gates"] = {f"{op}/{c}": {"K_G_residual": s["gates"]["G0"]["K_G_translation_residual_rel"], "loaded_ring_rigid_rel": s["gates"]["loaded_ring_rigid_rel"], "n_groups": s["sweep"]["n_groups"], "n_dropped": s["sweep"]["n_dropped"],
                                  "z_ring": s["sweep"]["z_ring"], "elapsed_s": s["config"]["elapsed_s"]} for op, c in (("Keff", "none"), ("Keff", "all"), ("K", "all")) if (s := _shell(a, op, c, 100.0)) is not None}
    rows = [r for r in seg_rows(a, bd) if r["z_L"] == 100.0 and r["seg"] in ("0.4-0.5", "0.5-0.6", "0.6-0.7", "0.7-0.8")]
    doc["z100_offsets"] = rows
    (a.dir / "control_b.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    for k in ("C0", "C1", "C2"):
        print(k, json.dumps(doc[k], default=float)[:600])
    for r in rows:
        print(f"z100 {r['op']:4s} {r['seg']}: p0_shell {r['p0_shell']:+.4f} p0_BD {r['p0_bd']:+.4f} e_BD {r['e_bd']:+.4f} De {r['De']:+.4f} usable {r['usable']}")
    ok = doc["C0"]["pass"] and doc["C2"]["pass"] and all(g["K_G_residual"] <= 1e-6 and g["loaded_ring_rigid_rel"] < 1e-9 for g in doc["gates"].values())
    c1 = all(v["pass"] for v in doc["C1"].values())
    print("C0/C2/gates pass:", ok, "| C1 pass:", c1)
    return 0 if ok and c1 else (5 if ok else 4)


def cmd_report(a) -> int:
    from l5tw_t101_bd import check_interval  # noqa: E402

    check_preset()
    bd = _jl(a.dir / "bd.json")
    rows = seg_rows(a, bd)
    arith, res = _jl(OUT / "arith.json"), _jl(OUT / "result_numbers.json")
    seg = arith["segments"]
    radii = seg["radii"]
    pair_gap = dict(zip((f"{r:g}" for r in radii), seg["pair_gap_B_all"], strict=True))
    effect = dict(zip((f"{r:g}" for r in radii), seg["bd_K1626_effect"], strict=True))
    pre = {r: res["pair_split"][r]["pre"] for r in ("0.6", "0.8", "0.95")}
    pre["0.7"] = 0.5 * (pre["0.6"] + pre["0.8"])
    rest = {r: res["pair_split"][r]["rest"] for r in ("0.6", "0.8", "0.95")}
    # the effective lever of the production loads (T5f means of the T98 states), per segment
    sys.path.insert(0, str(REPO))
    import l5tw_t5d_core as C

    mz = np.load(T5F_MEANS)
    Xb = C.to_blade_frame_points(np.asarray(mz["X"], float), -4.0, (0.0, 0.0, -HUB))
    Fb = C.to_blade_frame_vectors(np.asarray(mz["F"], float), -4.0)
    l_eff = {f"{lo:g}-{hi:g}": effective_lever(Xb[:, 2], Fb[:, :2], 0.5 * (z_of(lo) + z_of(hi))) for lo, hi in SEGMENTS}
    doc: dict = {"rows": rows, "l_eff_production_m": l_eff, "segments": {}}
    for op in OPS:
        for lo, hi in SEGMENTS:
            key = f"{lo:g}-{hi:g}"
            use = [r for r in rows if r["op"] == op and r["seg"] == key and r["usable"]]
            if not use:
                continue
            ll = lever_line([r["lever"] for r in use], [r["De"] for r in use])
            eb = [r["e_bd"] for r in use]
            doc["segments"].setdefault(key, {})[op] = {"levels": [r["z_L"] for r in use], "levers": [r["lever"] for r in use], "De": [r["De"] for r in use], "e_bd": eb, "e_bd_spread": float(max(eb) - min(eb)), "n": ll["n"],
                                                      "slope": ll["slope"], "max_residual": ll["max_residual"], "De_at_l_eff": ll["value_at"](l_eff[key]), "e_bd_mean": float(np.mean(eb))}
    # conversion and outcomes (README_b 4); stored references: T98 pair increments, T101 P_pre, 0.8-0.9 mapped on 0.8-0.95 R
    mapping = {"0.7-0.8": ("0.7", "0.8", "0.7-0.8"), "0.8-0.9": ("0.8", "0.95", "0.8-0.95 (De of 0.8-0.9 used for the whole)")}
    attributed, doc["outcomes"] = {}, {}
    for key, (r0_, r1_, note) in mapping.items():
        s = doc["segments"].get(key)
        if not s or "Keff" not in s or "K" not in s:
            continue
        stored = pair_gap[r1_] - pair_gap[r0_]
        dE = effect[r1_] - effect[r0_]
        pre_inc = pre[r1_] - pre[r0_]
        pk = twist_increment(s["Keff"]["De_at_l_eff"], s["Keff"]["e_bd_mean"], dE)
        pko = twist_increment(s["K"]["De_at_l_eff"], s["K"]["e_bd_mean"], dE)
        oc = outcome(pk, pko, stored, pre_inc)
        if s["Keff"]["n"] == 1:  # sensitivity (assumption: the lever slope of the segment inboard of it, 0.7-0.8 R, ON, applies): the single level is moved to the production lever
            sl = doc["segments"]["0.7-0.8"]["Keff"]["slope"]
            slk = doc["segments"]["0.7-0.8"]["K"]["slope"]
            pk_t = twist_increment(s["Keff"]["De"][0] + sl * (l_eff[key] - s["Keff"]["levers"][0]), s["Keff"]["e_bd_mean"], dE)
            pko_t = twist_increment(s["K"]["De"][0] + slk * (l_eff[key] - s["K"]["levers"][0]), s["K"]["e_bd_mean"], dE)
            oc["lever_transfer_sensitivity"] = {"slope_used_ON": sl, "slope_used_OFF": slk, "pred_keff": pk_t, "pred_k": pko_t, **{"class": outcome(pk_t, pko_t, stored, pre_inc)["class"]}}
        doc["outcomes"][key] = {"mapped_on": note, "stored_pair_increment": stored, "dE_bd": dE, "pre_increment": pre_inc, "pred_keff": pk, "pred_k": pko, **oc,
                                "p_rest_increment_if_attributed": stored - pre_inc, "single_level": bool(s["Keff"]["n"] == 1)}
        if oc["class"] in ("O1", "O2"):
            attributed[key] = stored - pre_inc
    doc["remainder"] = {"P_rest": rest, "attributed_outboard_increments": attributed, "U_0.8": remainder(rest["0.8"], [attributed.get("0.7-0.8", 0.0)]),
                        "U_0.95": remainder(rest["0.95"], list(attributed.values())), "eps": {"0.8": 0.1288, "0.95": 0.2014}}
    doc["remainder"]["pair_attributed_0.8"] = pair_attributed(doc["remainder"]["U_0.8"], 0.1288)
    doc["remainder"]["pair_attributed_0.95"] = pair_attributed(doc["remainder"]["U_0.95"], 0.2014)
    # predicted against measured
    pm = []
    g = lambda op, key: doc["segments"].get(key, {}).get(op)  # noqa: E731
    if g("Keff", "0.7-0.8"):
        e = g("Keff", "0.7-0.8")
        pm += [{"id": "P1 e_BD 0.7-0.8 (ON)", **check_interval(e["e_bd_mean"], -0.21, -0.13)}] + [{"id": f"P2 De_Keff 0.7-0.8 at z_L {z:g}", **check_interval(d, 0.0, 0.08)} for z, d in zip(e["levels"], e["De"], strict=True)]
        if e["slope"] is not None:
            pm.append({"id": "P3 d De / d lever 0.7-0.8 (ON)", **check_interval(e["slope"], -0.0005, 0.002)})
    if g("Keff", "0.8-0.9"):
        e = g("Keff", "0.8-0.9")
        pm += [{"id": "P1 e_BD 0.8-0.9 (ON)", **check_interval(e["e_bd_mean"], -0.19, -0.09)}, {"id": "P4 De_Keff 0.8-0.9 at z_L 113", **check_interval(e["De"][0], -0.02, 0.05)}]
    for key in ("0.7-0.8", "0.8-0.9"):
        if g("Keff", key) and g("K", key):
            pm.append({"id": f"P5 preload part De_Keff - De_K {key} at l_eff", **check_interval(g("Keff", key)["De_at_l_eff"] - g("K", key)["De_at_l_eff"], -0.005, 0.02)})
    if "0.7-0.8" in doc["outcomes"]:
        pm.append({"id": "P6 pred_keff - stored increment 0.7-0.8", **check_interval(doc["outcomes"]["0.7-0.8"]["miss_keff"], -0.03, 0.03)})
    doc["predicted_vs_measured"] = pm
    (a.dir / "report_b.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    (a.dir / "report_b.md").write_text(render_report(doc))
    print(render_report(doc))
    return 0


def render_report(doc: dict) -> str:
    f = lambda x, nd=4: "nan" if x is None else f"{x:+.{nd}f}"  # noqa: E731
    L = ["# L5 T101b numbers (generated by `tools/l5tw_t101_tb.py report`)", "", "## Zero positions and De per (operator, load station, segment); De = p0_shell - p0_BD (m); usable = loaded ring >= 6 m above the upper reading radius", "",
         "| op | z_L | z_ring | segment | lever | usable | p0_shell | p0_BD | p0_noK | e_BD | e_shell | De |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in doc["rows"]:
        L.append(f"| {r['op']} | {r['z_L']:g} | {r['z_ring']:.3f} | {r['seg']} | {r['lever']:.1f} | {r['usable']} | {f(r['p0_shell'])} | {f(r['p0_bd'])} | {f(r['p0_noK'])} | {f(r['e_bd'])} | {f(r['e_shell'])} | {f(r['De'])} |")
    L += ["", f"Effective lever of the production loads (T5f means, transverse forces outboard of the segment mid) [m]: {({k: round(v, 2) for k, v in doc['l_eff_production_m'].items()})}", "",
          "## Usable levels: lever line of De and its value at the production lever", "", "| segment | op | levels z_L | levers | De | slope [m/m] | max residual | De at l_eff | e_BD mean | e_BD spread |", "|---|---|---|---|---|---|---|---|---|---|"]
    for key, d in doc["segments"].items():
        for op, s in d.items():
            L.append(f"| {key} | {op} | {s['levels']} | {[round(x, 1) for x in s['levers']]} | {[round(x, 4) for x in s['De']]} | {f(s['slope'], 5) if s['slope'] is not None else 'single level'} | {s['max_residual']:.4f} | {f(s['De_at_l_eff'])} | {f(s['e_bd_mean'])} | {s['e_bd_spread']:.4f} |")
    L += ["", "## Conversion to twist and outcome (README_b 4)", "", "| segment | mapped on | stored pair increment | P_pre increment | pred (K_eff) | pred (K) | miss K_eff | miss K | class |", "|---|---|---|---|---|---|---|---|---|"]
    for key, o in doc["outcomes"].items():
        L.append(f"| {key} | {o['mapped_on']} | {f(o['stored_pair_increment'])} | {f(o['pre_increment'])} | {f(o['pred_keff'])} | {f(o['pred_k'])} | {f(o['miss_keff'])} | {f(o['miss_k'])} | {o['class']} |")
        if "lever_transfer_sensitivity" in o:
            t = o["lever_transfer_sensitivity"]
            L.append(f"| {key} (single level moved to l_eff with the slope of 0.7-0.8: {t['slope_used_ON']:+.4f} / {t['slope_used_OFF']:+.4f} m/m) | sensitivity | | | {f(t['pred_keff'])} | {f(t['pred_k'])} | | | {t['class']} |")
    r = doc["remainder"]
    L += ["", f"P_rest (T101): {({k: round(v, 4) for k, v in r['P_rest'].items()})}; attributed outboard increments {({k: round(v, 4) for k, v in r['attributed_outboard_increments'].items()})}; U(0.8) {f(r['U_0.8'])} (eps 0.1288, pair attributed: {r['pair_attributed_0.8']}); U(0.95) {f(r['U_0.95'])} (eps 0.2014, pair attributed: {r['pair_attributed_0.95']})",
          "", "## Predicted against measured", "", "| id | interval | measured | hit | excess |", "|---|---|---|---|---|"]
    for p in doc["predicted_vs_measured"]:
        L.append(f"| {p['id']} | [{p['lo']:+.4f}, {p['hi']:+.4f}] | {p['value']:+.4f} | {p['hit']} | {p['excess']:+.4f} |")
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("shell", help="one factorisation: one operator, one constraint, one load station (a job process)")
    s.add_argument("--op", choices=("K", "Keff"), required=True)
    s.add_argument("--constraint", choices=("all", "none"), required=True)
    s.add_argument("--z-load", type=float, required=True)
    s.add_argument("--out", type=Path, required=True)
    s.add_argument("--dry", action="store_true", help="assemble and compose the operator, stop before the factorisation (smoke)")
    s.set_defaults(fn=cmd_shell)
    b = sub.add_parser("bd", help="BeamDyn tip responses, preload on / off, full / no-K blade (a job process)")
    b.add_argument("--work", type=Path, required=True)
    b.add_argument("--out", type=Path, required=True)
    b.add_argument("--z-loads", type=float, nargs="+", default=[100.0, 108.0, 113.0])
    b.set_defaults(fn=cmd_bd)
    for name, fn in (("control", cmd_control), ("report", cmd_report)):
        r = sub.add_parser(name, help="login node, stored products and the job JSONs")
        r.add_argument("--dir", type=Path, default=OUT / "tb")
        r.set_defaults(fn=fn)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
