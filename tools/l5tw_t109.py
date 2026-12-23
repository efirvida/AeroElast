"""L5 two-way T109 (pre-set ``logs/l5_twoway/t109/README.md``, sha256 in ``preset_sha256.txt``): the pure-moment sweep on T101b's rigid-ring operator against BeamDyn with K36 = K46 = K56 = 0.

T101b's operator and BeamDyn recipe are imported, never edited (``l5tw_t101_tb``: ``assemble_operators``, ``compose_operator``, the BeamDyn loop of ``cmd_bd``).  What is new here is the load (a pure moment at the master of the rigid
load ring instead of a force) and the arithmetic of README section 2 and 5 (production section moments, ``P_bt``, the classes).  The 0R BeamDyn table already has K36 = K46 = K56 = 0 in every station (README addendum 1), so
no modified blade exists.  Pure parts first (tested in
``tools/tests/test_l5tw_t109.py``); drivers below them, one invocation per factorisation / process::

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t109.py shell --op Keff|K --z-load 108|113 --out <json> [--dry]
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t109.py bd --work <dir> --out <json>
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t109.py control|report [--dir <dir>]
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
import l5tw_t14_core as K14  # noqa: E402
import l5tw_t100_core as C100  # noqa: E402
import l5tw_t101_tb as TB  # noqa: E402  (sets the mesher / deck environment defaults, as T101b)

LOGS = TB.LOGS
OUT = LOGS / "t109"
T101_TB = LOGS / "t101/tb"
M0 = 3.0e5  # N m, the T14 / T98 tip-moment value
TOL = 0.03  # deg, T101b TOL_INC
EPS = {"0.8": 0.1288, "0.95": 0.2014}
TIP_BOUND_MAX = 0.10
FRACS = TB.FRACS
SEGMENTS = ((0.4, 0.5), (0.5, 0.6), (0.6, 0.7), (0.7, 0.8), (0.8, 0.9), (0.9, 0.95))
Z_LOADS = (108.0, 113.0)
Z_PRIMARY = 113.0
BLADE_0R = TB.BLADE_0R
CLASS_RANK = {"CONTRADICTED": 1, "PARTLY": 2, "EXPLAINED": 3}


# ---------------------------------------------------------------------------------------------------------------- blade file
def count_axial_bend_twist_entries(text: str) -> int:
    """Number of non-zero K36, K46, K56 (and K63, K64, K65) entries of a BeamDyn blade file: 0 for the 0R table (README addendum 1)."""
    _h, _e, K, _M = K14.parse_blade(text)
    return int(np.count_nonzero(K[:, 2:5, 5]) + np.count_nonzero(K[:, 5, 2:5]))


# ---------------------------------------------------------------------------------------------------------------- BeamDyn plan and loads
def odd_even(plus: float, minus: float) -> tuple[float, float]:
    """The part of the response odd in the load, ``(plus - minus) / 2`` (the linear surrogate), and the even part ``(plus + minus) / 2``."""
    return 0.5 * (plus - minus), 0.5 * (plus + minus)


def nonlinearity_ratio(plus: float, minus: float) -> float:
    """``|plus + minus| / |plus - minus|``: how much of a +- pair is even in the load (0 for no response at all)."""
    den = abs(plus - minus)
    return 0.0 if den == 0.0 else float(abs(plus + minus) / den)


def bd_load(name: str) -> tuple[np.ndarray, np.ndarray]:
    """``(force, moment)`` in the blade frame of a named BeamDyn load: T101b's Fx, Fy (2e4 N), Mz (3e4 N m) and the moments Mx / My at +- M0 (``p`` / ``m``)."""
    z3 = np.zeros(3)
    table = {"Fx": (np.array([2.0e4, 0, 0.0]), z3), "Fy": (np.array([0, 2.0e4, 0.0]), z3), "Mz": (z3, np.array([0, 0, 3.0e4])),
             "Mxp": (z3, np.array([M0, 0, 0.0])), "Mxm": (z3, np.array([-M0, 0, 0.0])), "Myp": (z3, np.array([0, M0, 0.0])), "Mym": (z3, np.array([0, -M0, 0.0]))}
    return table[name]


def bd_plan(z_loads=Z_LOADS) -> list[tuple[str, str, float, str]]:
    """Every BeamDyn run of the job as ``(preload, blade, z, load)``, all on the full 0R blade: the moments at +- M0 at both preload states and both load stations; T101b's force loads (reproduction control CR2);
    the z = 100 moments of the T98 tip pipeline (CBD)."""
    plan = []
    for om in ("on", "off"):
        for z in z_loads:
            plan += [(om, "full", float(z), n) for n in ("Mxp", "Mxm", "Myp", "Mym")]
        plan += [(om, "full", float(z), n) for z in z_loads for n in ("Fx", "Fy", "Mz")]
    plan += [("on", "full", 100.0, "Mxp"), ("on", "full", 100.0, "Myp")]
    return plan


def run_key(om: str, blade: str, z: float, name: str) -> str:
    return f"{om}/{blade}/z{z:g}/{name}"


# ---------------------------------------------------------------------------------------------------------------- production moments and the bend part
def seg_increment(theta: dict, lo: float, hi: float) -> float:
    """Twist accumulated between the readings ``lo`` and ``hi`` (keys ``f"{x:g}"``)."""
    return float(theta[f"{hi:g}"] - theta[f"{lo:g}"])


def seg_key(lo: float, hi: float) -> str:
    return f"{lo:g}-{hi:g}"


def cumulative(p_seg: dict, upto: float) -> float:
    """Sum of the segment values whose upper radius is <= ``upto`` (keys ``"lo-hi"``)."""
    return float(sum(v for k, v in p_seg.items() if float(k.split("-")[1]) <= upto + 1e-9))


def section_moment(X, F, r_ref, z0: float) -> np.ndarray:
    """Moment about the point ``r_ref`` of the nodal forces ``F`` at ``X`` that sit above the height ``z0`` (all three components)."""
    X, F = np.asarray(X, float), np.asarray(F, float)
    m = X[:, 2] > z0
    return np.cross(X[m] - np.asarray(r_ref, float), F[m]).sum(axis=0)


def simpson(fn, z_lo: float, z_mid: float, z_hi: float):
    """README section 2: ``(f(lo) + 4 f(mid) + f(hi)) / 6``."""
    return (np.asarray(fn(z_lo), float) + 4.0 * np.asarray(fn(z_mid), float) + np.asarray(fn(z_hi), float)) / 6.0


def p_bt(D, M, m0: float = M0) -> float:
    """``sum_j D_j M_j / M0``: the shell-minus-beam bend-twist difference per ``M0`` weighted by the production section moment (x, y components)."""
    return float(np.sum(np.asarray(D, float) * np.asarray(M, float)) / m0)


def axis_split(D, M, h_hat, m0: float = M0) -> tuple[float, float]:
    """``(P_u1, P_u2)``: ``p_bt`` split on the axes of T101b's force sweep, ``u1 = z_hat x h_hat`` (the moment axis of a force along ``h_hat`` at a positive lever) and ``u2 = z_hat x u1``."""
    z = np.array([0.0, 0.0, 1.0])
    u1 = np.cross(z, np.asarray(h_hat, float))[:2]
    u2 = np.cross(z, np.append(u1, 0.0))[:2]
    D, M = np.asarray(D, float), np.asarray(M, float)
    return float((D @ u1) * (M @ u1) / m0), float((D @ u2) * (M @ u2) / m0)


def tip_bound(D_inboard, M_tip, m0: float = M0) -> float:
    """README section 5: the bound of the unmeasured last segment, ``sum_j |D_j| |M_j| / M0`` (``D_inboard`` the unit difference of the segment inboard of it)."""
    return float(np.sum(np.abs(np.asarray(D_inboard, float)) * np.abs(np.asarray(M_tip, float))) / m0)


# ---------------------------------------------------------------------------------------------------------------- classes (README section 5)
def classify_row(A: float, p_rest: float, eps: float, tol: float = TOL, tip_bound: float | None = None) -> dict:
    """CONTRADICTED iff ``A < tol``; EXPLAINED iff ``|p_rest - A| <= eps`` (and, if given, ``tip_bound <= 0.10``, else capped at PARTLY); PARTLY otherwise (under-attribution or OVERSHOOT, flagged).
    ``U = p_rest - A`` is the remainder the bend part leaves, the implied shear-type carrier."""
    U = float(p_rest - A)
    out = {"A": float(A), "U": U, "overshoot": bool(U < -eps - 1e-12), "capped_by_tip_bound": False}
    if A < tol - 1e-12:
        out["class"] = "CONTRADICTED"
    elif abs(U) <= eps + 1e-12:
        if tip_bound is not None and tip_bound > TIP_BOUND_MAX + 1e-12:
            out["class"], out["capped_by_tip_bound"] = "PARTLY", True
        else:
            out["class"] = "EXPLAINED"
    else:
        out["class"] = "PARTLY"
    return out


def less_favourable(a: str, b: str) -> str:
    return a if CLASS_RANK[a] <= CLASS_RANK[b] else b


def carry_class(p: float, target: float = 0.042, tol: float = TOL) -> str:
    """README section 5, segment 0.7-0.8: CARRIES iff ``|p - target| <= tol``; OVERSHOOT above, NOT CARRIED below."""
    if abs(p - target) <= tol + 1e-12:
        return "CARRIES"
    return "OVERSHOOT" if p > target else "NOT CARRIED"


def cm_z_ok(p_primary: float, p_second: float, tol: float = TOL, rel: float = 0.10) -> bool:
    """README section 3, CM-z: ``|P_bt(113) - P_bt(108)| <= max(0.03, 0.10 |P_bt(113)|)``."""
    return bool(abs(p_primary - p_second) <= max(tol, rel * abs(p_primary)) + 1e-12)


# ---------------------------------------------------------------------------------------------------------------- controls
def max_reading_difference(a: dict, b: dict) -> float:
    """Largest ``|a - b|`` over ``theta[skin|all][position][radius]`` of two sweeps; a radius or position the stored sweep has and ``a`` lacks (or the reverse) is a KeyError / ValueError, never skipped."""
    worst = 0.0
    for rd in ("skin", "all"):
        for ra, rb in zip(a["theta"][rd], b["theta"][rd], strict=True):
            for k in rb:
                worst = max(worst, abs(ra[k] - rb[k]))
            for k in ra:
                _ = rb[k]
    return float(worst)


def max_relative_difference(new: dict, ref: dict) -> float:
    """Largest ``|new - ref| / |ref|`` over ``ref[name][radius]``; every reference entry must exist in ``new`` (KeyError otherwise)."""
    worst = 0.0
    for name, per in ref.items():
        for k, v in per.items():
            worst = max(worst, abs(new[name][k] - v) / max(abs(v), 1e-300))
    return float(worst)


def t98_shell_check(new: dict, stored: dict, ratio_at=(), sign_floor: float = 0.003, window=(0.75, 1.33)) -> dict:
    """README section 3, CT98: same sign as the stored tip value wherever ``|stored| > 0.003``; and ``new / stored`` inside ``[0.75, 1.33]`` at the radii in ``ratio_at``."""
    bad_sign = [k for k, s in stored.items() if k in new and abs(s) > sign_floor and np.sign(new[k]) != np.sign(s)]
    ratios = {k: float(new[k] / stored[k]) for k in ratio_at}
    bad_ratio = [k for k, r in ratios.items() if not (window[0] - 1e-12 <= r <= window[1] + 1e-12)]
    return {"pass": bool(not bad_sign and not bad_ratio), "bad_sign": bad_sign, "bad_ratio": bad_ratio, "ratios": ratios}


# ---------------------------------------------------------------------------------------------------------------- the moment load
def moment_load_vector(n_dof: int, dpn: int, master: int, m_blade, rotation) -> np.ndarray:
    """A pure moment on the master node of the rigid load ring: zero force, the rotor-frame vector ``rotation @ m_blade`` on its three rotation dofs."""
    f = np.zeros(n_dof)
    f[dpn * master + 3:dpn * master + 6] = np.asarray(rotation, float) @ np.asarray(m_blade, float)
    return f


# ---------------------------------------------------------------------------------------------------------------- drivers
def check_preset() -> str:
    """README and every ``README_addendum<N>`` of T109 (and T101b's hashed pre-set, whose operator is reused) must match their hashes (exit 3 otherwise)."""
    TB.check_preset()
    pairs = [(OUT / "README.md", OUT / "preset_sha256.txt")] + [(p, OUT / f"addendum{p.stem.split('addendum')[-1]}_sha256.txt") for p in sorted(OUT.glob("README_addendum*.md"))]
    for doc, h in pairs:
        if hashlib.sha256(doc.read_bytes()).hexdigest() != h.read_text().split()[0]:
            print(f"{doc.name} of T109 does not match its hash: refusing to run", file=sys.stderr)
            raise SystemExit(3)
    return hashlib.sha256((OUT / "README.md").read_bytes()).hexdigest()


def _jl(path) -> dict:
    return json.loads(Path(path).read_text())


class _StubSolver:
    """``--dry`` only: a deterministic stand-in for the factorisation, to exercise the load, solve and read code path without the 5 min of MUMPS (its output is never a result)."""

    def __init__(self, n):
        self._n = n

    def solve(self, f):
        return 1e-9 * np.sin(np.arange(self._n) * 0.37)


def cmd_shell(a) -> int:
    preset = check_preset()
    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)

    sys.path.insert(0, str(REPO))
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    import l5tw_t14_run as R14
    import l5tw_t83_section_read as T83
    import l5tw_t98_core as C98
    import l5tw_t98_run as R98
    import l5tw_t100_blade as B100
    import scipy.sparse as sp

    ctx = R98.Context("run", TB.T64_MEANS)
    D = ctx.D
    ops, free_mask, gates = TB.assemble_operators(ctx, X5, bp, R14, sp)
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
    groups, ginfo = ctx.stations(0.0, free_mask)
    op = TB.compose_operator(Xc, K, free_mask, loaded, groups, tuple(float(v) for v in ctx.span))
    stamp(f"z_L {a.z_load}: ring {ir} z {float(Xb[loaded, 2].mean()):.3f} nodes {len(loaded)}; groups kept {op['n_groups']} dropped {op['n_dropped']}; K_B {op['KB'].shape}, free unknowns {len(op['free_B'])}")
    solver = _StubSolver(op["T"].shape[0]) if a.dry else C98.FactoredSolver(ctx.asm, op["KB"], op["free_B"])
    c_hat, h_hat, chord = C100.ring_axes(Xb[loaded])
    z_ring = float(Xb[loaded, 2].mean())
    r0 = bp.ref_axis_mesh(ctx.kp_bd, z_ring)[0]
    xm = Xc[loaded[0]]
    master = int(loaded[0])
    rec: dict = {"ring": int(ir), "n_ring_nodes": int(len(loaded)), "z_ring": z_ring, "chord": chord, "c_hat": c_hat.tolist(), "h_hat": h_hat.tolist(), "r0_blade": r0.tolist(), "theta": {"skin": [], "all": []},
                 "moment": {}, "n_groups": op["n_groups"], "n_dropped": op["n_dropped"], "stations": ginfo}

    def reads(Ur):
        Ub = Ur @ Rc
        out = {}
        for name, mask in (("skin", ctx.sup), ("all", np.ones(len(Xc), bool))):
            pr = D.ours_profiles(Xb[mask], Ub[mask], ctx.kp_bd)
            out[name] = {str(x): float(K14.at_fracs(pr["z"], pr["rot_deg"], (x,))[str(x)]) for x in FRACS}
        return out

    worst_rigid = 0.0

    def solve_and_check(f):
        nonlocal worst_rigid
        u = op["T"] @ solver.solve(op["T"].T @ f)
        U = np.column_stack([u[d::dpn] for d in range(3)])
        th = np.column_stack([u[d::dpn] for d in range(3, 6)])
        d = Xc[loaded] - xm
        worst_rigid = max(worst_rigid, float(np.abs(U[loaded] - (U[loaded[0]] + np.cross(th[loaded[0]], d))).max() / max(np.abs(U).max(), 1e-300)))
        return U

    # (ii) the force sweep of T101b, for the reproduction control CR1
    for p in TB.POSITIONS:
        P, Fv = B100.load_in_rotor_frame(r0, c_hat, h_hat, p, TB.FORCE, Rc, center)
        F, M = C100.wrench_at_master(Fv, P, xm)
        f = np.zeros(n_dof)
        f[dpn * master:dpn * master + 3], f[dpn * master + 3:dpn * master + 6] = F, M
        rd = reads(solve_and_check(f))
        for nm in ("skin", "all"):
            rec["theta"][nm].append(rd[nm])
    stamp("force sweep done")
    # (i) the pure moments about the blade-frame axes x and y
    for name, mb in (("Mx", np.array([M0, 0.0, 0.0])), ("My", np.array([0.0, M0, 0.0]))):
        rec["moment"][name] = reads(solve_and_check(moment_load_vector(n_dof, dpn, master, mb, Rc)))
    stamp("moment loads done")
    rec["gate_loaded_ring_rigid_rel"] = worst_rigid
    doc = {"config": {"op": a.op, "constraint": "all", "z_load": a.z_load, "dry": bool(a.dry), "preset_sha256": preset, "M0": M0, "force_N": TB.FORCE, "positions": list(TB.POSITIONS), "fracs": list(FRACS),
                      "nodes": int(ctx.mesh.node_count), "env": {k: os.environ.get(k) for k in ("V2_BLADE_MESHER", "V2_BLADE_CHORD_DIVISIONS", "IEA15_DECK_DIR")}, "aeroelast": sys.modules["aeroelast"].__file__,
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
    import l7c_cone_beamdyn as L7C
    import twist_p1 as tp

    t0 = time.time()
    MB = tp.MESH_TO_BD
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp_bd, axis=0), axis=1))])
    arc = arc / arc[-1]
    full = BLADE_0R.read_text()
    texts = {"full": full}
    n_kbt = count_axial_bend_twist_entries(full)
    if n_kbt:  # the premise of the README (addendum 1): the 0R table carries no K36 / K46 / K56
        print(f"the 0R table has {n_kbt} non-zero K36 / K46 / K56 entries: refusing to run", file=sys.stderr)
        return 4
    omega_on = X5.OMEGA
    doc: dict = {"preset_sha256": preset, "fracs": list(FRACS), "M0": M0, "omega_on": omega_on, "runs": {}, "failed": {}, "blade_sha256": {k: hashlib.sha256(v.encode()).hexdigest() for k, v in texts.items()},
                 "n_nonzero_K36_K46_K56": n_kbt}
    a.work.mkdir(parents=True, exist_ok=True)
    plan = bd_plan()
    for om_tag, om in (("on", omega_on), ("off", 0.0)):
        X5.OMEGA = om
        try:
            bases = {}
            for blade in sorted({b for o, b, _z, _n in plan if o == om_tag}):
                bases[blade] = X5.bd_run(bp, tp, L7C, T2, a.work, f"{om_tag}_{blade}_noload", 4.0, None, texts[blade])
            for o, blade, z_l, name in plan:
                if o != om_tag:
                    continue
                key = run_key(o, blade, z_l, name)
                try:
                    Fv, Mv = bd_load(name)
                    rows = np.array([[float(np.interp(z_l, kp_bd[:, 2], arc)), *(Fv @ MB.T), *(Mv @ MB.T)]])
                    res = X5.bd_run(bp, tp, L7C, T2, a.work, f"{o}_{blade}_z{z_l:g}_{name}", 4.0, L7C.rows_to_driver(rows, 4.0), texts[blade])
                    inc = res["twist_deg"] - bases[blade]["twist_deg"]
                    doc["runs"][key] = {str(x): float(K14.at_fracs(res["z"], inc, (x,))[str(x)]) for x in FRACS}
                except Exception as e:  # a BeamDyn run that does not converge is reported, not retried
                    doc["failed"][key] = f"{type(e).__name__}: {str(e)[:300]}"
                    print(f"[{time.time() - t0:6.0f}s] {key} FAILED {type(e).__name__}", flush=True)
        finally:
            X5.OMEGA = omega_on
    doc["elapsed_s"] = time.time() - t0
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(f"[{doc['elapsed_s']:6.0f}s] BeamDyn runs {len(doc['runs'])} of {len(plan)}, failed {len(doc['failed'])}", flush=True)
    return 0


# ---------------------------------------------------------------------------------------------------------------- control and report (login node)
def _shell(d: Path, op: str, z: float):
    f = d / f"shell_{op}_all_z{z:g}.json"
    return _jl(f) if f.exists() else None


def cmd_control(a) -> int:
    check_preset()
    doc: dict = {}
    bd = _jl(a.dir / "bd.json")
    st98 = _jl(LOGS / "t98/result.json")
    # G0 gates
    doc["G0"] = {}
    for op in TB.OPS:
        for z in Z_LOADS:
            s = _shell(a.dir, op, z)
            if s is None:
                doc["G0"][f"{op}/{z:g}"] = {"pass": False, "missing": True}
                continue
            g = {"K_G_residual": s["gates"]["G0"]["K_G_translation_residual_rel"], "loaded_ring_rigid_rel": s["gates"]["loaded_ring_rigid_rel"], "nodes": s["config"]["nodes"], "z_ring": s["sweep"]["z_ring"],
                 "n_groups": s["sweep"]["n_groups"], "n_dropped": s["sweep"]["n_dropped"], "dry": s["config"]["dry"], "env": s["config"]["env"], "elapsed_s": s["config"]["elapsed_s"]}
            g["pass"] = bool(g["K_G_residual"] <= 1e-6 and g["loaded_ring_rigid_rel"] < 1e-9 and not g["dry"])
            doc["G0"][f"{op}/{z:g}"] = g
    # CR1 shell reproduction of T101b's stored force sweeps
    doc["CR1"] = {}
    for op in TB.OPS:
        for z in Z_LOADS:
            s, ref = _shell(a.dir, op, z), _jl(T101_TB / f"shell_{op}_all_z{z:g}.json")
            if s is None:
                doc["CR1"][f"{op}/{z:g}"] = {"pass": False, "missing": True}
                continue
            d = max_reading_difference(s["sweep"], ref["sweep"])
            doc["CR1"][f"{op}/{z:g}"] = {"max_abs_diff_deg": d, "limit": 1e-6, "pass": bool(d <= 1e-6)}
    # CR2 BeamDyn reproduction of T101b's stored runs (full blade, z 108 / 113, ON and OFF, Fx Fy Mz)
    ref_bd = _jl(T101_TB / "bd.json")["runs"]
    sub = {k: v for k, v in ref_bd.items() if "/full/" in k and any(f"/z{z:g}/" in k for z in Z_LOADS)}
    missing = [k for k in sub if k not in bd["runs"]]
    worst = max_relative_difference(bd["runs"], sub) if not missing else float("inf")
    doc["CR2"] = {"max_rel": worst, "limit": 1e-6, "n_compared": len(sub), "missing": missing, "pass": bool(worst <= 1e-6), "failed_bd_runs": bd["failed"]}
    # CBD: the moment recipe against the T98 tip pipeline (z = 100, ON, full blade, +M0)
    t98_bd = _jl(LOGS / "t98/bd_r0_tip.json")["bd"]["tip"]
    fr = ("0.4", "0.5", "0.6", "0.7", "0.8", "0.95")
    try:
        new = {n: {k: bd["runs"][run_key("on", "full", 100.0, n + "p")][k] for k in fr} for n in ("Mx", "My")}
        ref = {n: {k: t98_bd[n]["inc"][k] for k in fr} for n in ("Mx", "My")}
        w = max_relative_difference(new, ref)
        doc["CBD"] = {"max_rel": w, "limit": 1e-6, "pass": bool(w <= 1e-6)}
    except KeyError as e:
        doc["CBD"] = {"pass": False, "missing": str(e)}
    # CK: the 0R table carries no K36 / K46 / K56 (README addendum 1)
    doc["CK"] = {"n_nonzero_K36_K46_K56": bd["n_nonzero_K36_K46_K56"], "blade_sha256": bd["blade_sha256"], "pass": bool(bd["n_nonzero_K36_K46_K56"] == 0)}
    # CT98: the shell against the stored tip pipeline (K_eff, z_L 113)
    s = _shell(a.dir, "Keff", Z_PRIMARY)
    doc["CT98"] = {}
    for n in ("Mx", "My"):
        if s is None:
            doc["CT98"][n] = {"pass": False, "missing": True}
            continue
        newv = {k: s["sweep"]["moment"][n]["skin"][k] for k in ("0.5", "0.6", "0.7")}
        stv = {k: st98["tips"][n][k]["B_all"] for k in ("0.5", "0.6", "0.7")}
        doc["CT98"][n] = t98_shell_check(newv, stv, ratio_at=("0.6", "0.7") if n == "My" else ()) | {"new": newv, "stored": stv}
    gates = {k: all(v.get("pass") for v in doc[k].values()) if k in ("G0", "CR1", "CT98") else bool(doc[k]["pass"]) for k in ("G0", "CR1", "CR2", "CBD", "CK", "CT98")}
    doc["gates"], doc["issued"] = gates, bool(all(gates.values()))
    (a.dir / "control.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    for k, v in gates.items():
        print(f"{k}: {'PASS' if v else 'FAIL'}")
    for k in ("CR1", "CR2", "CBD", "CK"):
        print(k, json.dumps(doc[k], default=float)[:400])
    print("CT98", json.dumps({n: {kk: vv for kk, vv in v.items() if kk in ("pass", "ratios", "bad_sign", "bad_ratio")} for n, v in doc["CT98"].items()}, default=float)[:400])
    print("issued:", doc["issued"])
    return 0 if doc["issued"] else 5


def production_moment_fn():
    """``M(z)``: the section moment (3 components, blade frame) of the T5f mean nodal forces about the BeamDyn reference-axis point at ``z`` (README section 2)."""
    sys.path.insert(0, str(REPO))
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_core as C
    import twist_p1 as tp

    mz = np.load(TB.T5F_MEANS)
    Xb = C.to_blade_frame_points(np.asarray(mz["X"], float), -4.0, (0.0, 0.0, -TB.HUB))
    Fb = C.to_blade_frame_vectors(np.asarray(mz["F"], float), -4.0)
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]

    def fn(z):
        return section_moment(Xb, Fb, bp.ref_axis_mesh(kp_bd, float(z))[0], float(z))

    return fn


def segment_moment(Mfn, lo: float, hi: float) -> np.ndarray:
    za, zb = TB.z_of(lo), TB.z_of(hi)
    return simpson(Mfn, za, 0.5 * (za + zb), zb)[:2]


def cmd_report(a) -> int:
    from l5tw_t101_bd import check_interval

    check_preset()
    ctl = _jl(a.dir / "control.json")
    bd = _jl(a.dir / "bd.json")
    rn = _jl(LOGS / "t101/result_numbers.json")
    st98 = _jl(LOGS / "t98/result.json")
    p_rest = {"0.8": rn["pair_split"]["0.8"]["rest"], "0.95": rn["pair_split"]["0.95"]["rest"]}
    Mfn = production_moment_fn()
    seg_M = {seg_key(lo, hi): segment_moment(Mfn, lo, hi) for lo, hi in SEGMENTS}

    def bd_seg(om, blade, z, name, lo, hi):
        pl, mi = bd["runs"][run_key(om, blade, z, name + "p")], bd["runs"][run_key(om, blade, z, name + "m")]
        odd = {k: odd_even(pl[k], mi[k])[0] for k in pl}
        return seg_increment(odd, lo, hi)

    rows, nonlin = [], []
    for op in TB.OPS:
        om = "on" if op == "Keff" else "off"
        for z in Z_LOADS:
            sh = _shell(a.dir, op, z)
            hh = np.array(sh["sweep"]["h_hat"])
            for lo, hi in SEGMENTS:
                key = seg_key(lo, hi)
                usable = TB.usable(sh["sweep"]["z_ring"], TB.z_of(hi))
                D, tsh, tbd = [], [], []
                try:
                    for n in ("Mx", "My"):
                        t_s = seg_increment(sh["sweep"]["moment"][n]["skin"], lo, hi)
                        t_b = bd_seg(om, "full", z, n, lo, hi)
                        tsh.append(t_s), tbd.append(t_b), D.append(t_s - t_b)
                        pl, mi = bd["runs"][run_key(om, "full", z, n + "p")], bd["runs"][run_key(om, "full", z, n + "m")]
                        nonlin += [{"op": op, "z": z, "name": n, "frac": k, "ratio": nonlinearity_ratio(pl[k], mi[k])} for k in pl if lo - 1e-9 <= float(k) <= hi + 1e-9 and usable]
                except KeyError:
                    rows.append({"op": op, "z_L": z, "seg": key, "usable": usable, "missing_bd": True})
                    continue
                Mseg = seg_M[key]
                p1, p2 = axis_split(D, Mseg, hh)
                rows.append({"op": op, "z_L": z, "z_ring": sh["sweep"]["z_ring"], "seg": key, "usable": usable, "t_shell": tsh, "t_bd": tbd, "D": D, "M_prod": Mseg.tolist(), "P_bt": p_bt(D, Mseg),
                             "P_u1": p1, "P_u2": p2, "h_hat": hh.tolist()})
    P = {(r["op"], r["z_L"], r["seg"]): r for r in rows if "P_bt" in r}

    def pseg(op, z, upto):
        return {seg_key(lo, hi): P[(op, z, seg_key(lo, hi))]["P_bt"] for lo, hi in SEGMENTS if hi <= upto + 1e-9 and (op, z, seg_key(lo, hi)) in P and P[(op, z, seg_key(lo, hi))]["usable"]}

    doc: dict = {"controls": {"issued": ctl["issued"], "gates": ctl["gates"]}, "rows": rows, "P_rest": p_rest, "seg_M_prod": {k: v.tolist() for k, v in seg_M.items()}, "classes": {}, "cmz": {}}
    cls = {}
    for tag, upto, eps, restk in (("W2", 0.8, EPS["0.8"], "0.8"), ("W3", 0.9, EPS["0.95"], "0.95")):
        per_state = {}
        expected = {seg_key(lo, hi) for lo, hi in SEGMENTS if hi <= upto + 1e-9}
        for op in TB.OPS:
            base = pseg(op, Z_PRIMARY, upto)
            if set(base) != expected:  # a segment without its runs must never shorten the sum silently
                raise SystemExit(f"{tag} {op}: segments {sorted(expected - set(base))} are missing or not usable at z_L {Z_PRIMARY:g}")
            second = pseg(op, Z_LOADS[0], upto)
            failing = {k: [base[k], second[k]] for k in base if k in second and not cm_z_ok(base[k], second[k])}
            doc["cmz"][f"{tag}/{op}"] = {k: {"P113": base[k], "P108": second.get(k), "ok": k not in failing} for k in base}
            variants = {"primary": dict(base)}
            if failing:  # README section 3, CM-z: a failing segment is carried as the interval over the two levels, the class takes the less favourable end
                variants["lo"] = {k: (min(failing[k]) if k in failing else base[k]) for k in base}
                variants["hi"] = {k: (max(failing[k]) if k in failing else base[k]) for k in base}
            tb = None
            if tag == "W3":
                Dtip = np.abs(np.array(P[(op, Z_PRIMARY, "0.8-0.9")]["D"]))
                tb = tip_bound(Dtip, seg_M["0.9-0.95"])
            res = {v: classify_row(cumulative(p, upto), p_rest[restk], eps, tip_bound=tb) for v, p in variants.items()}
            worst = min(res.values(), key=lambda r: CLASS_RANK[r["class"]])["class"]
            per_state[op] = {"variants": res, "class": worst, "tip_bound": tb, "segments": dict(variants["primary"])}
        final = less_favourable(per_state["Keff"]["class"], per_state["K"]["class"])
        cls[tag] = {"final": final if ctl["issued"] else "NOT ISSUED", "would_be": final, "ON(K_eff)": per_state["Keff"], "OFF(K)": per_state["K"]}
    doc["classes"] = cls
    # the 0.7-0.8 segment and the predictions
    pON, pOFF = P[("Keff", Z_PRIMARY, "0.7-0.8")], P[("K", Z_PRIMARY, "0.7-0.8")]
    doc["segment_0.7-0.8"] = {"P_bt_ON": pON["P_bt"], "P_bt_OFF": pOFF["P_bt"], "carry_class_ON": carry_class(pON["P_bt"]), "carry_class_OFF": carry_class(pOFF["P_bt"])}
    stored_b = {r: st98["states"][r]["shell"]["B_all"]["b"] for r in ("0.4", "0.7", "0.8", "0.95")}
    A_on8 = cumulative(pseg("Keff", Z_PRIMARY, 0.8), 0.8)
    maxnl = max((n["ratio"] for n in nonlin), default=0.0)
    pm = [{"id": "P1 (L230 quoted) P_bt ON 0.7-0.8", **check_interval(pON["P_bt"], 0.03, 0.06)}, {"id": "P2 P_bt ON 0.7-0.8 (T98 b step -0.394 +-50%)", **check_interval(pON["P_bt"], -0.59, -0.20)},
          {"id": "P2 A ON (0.8) (T98 b(0.8) -0.568 +-50%)", **check_interval(A_on8, -0.85, -0.28)}, {"id": "P3 flap-axis part P_u1 ON 0.7-0.8 (lever slope)", **check_interval(pON["P_u1"], 0.12, 0.30)},
          {"id": "P4 BeamDyn odd/even ratio max (<= 0.05)", **check_interval(maxnl, 0.0, 0.05)}, {"id": "P5 |P_bt ON - OFF| 0.7-0.8 (<= 0.03)", **check_interval(abs(pON["P_bt"] - pOFF["P_bt"]), 0.0, 0.03)}]
    doc["predicted_vs_measured"] = pm
    doc["stored_T98_b"] = {"b": stored_b, "step_0.7_0.8": stored_b["0.8"] - stored_b["0.7"], "step_0.4_0.7": stored_b["0.7"] - stored_b["0.4"], "P_bt_ON_0.4_0.7": cumulative(pseg("Keff", Z_PRIMARY, 0.7), 0.7)}
    doc["bd_nonlinearity_max_ratio"] = maxnl
    (a.dir / "report.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    (a.dir / "report.md").write_text(render_report(doc))
    print(render_report(doc))
    return 0


def render_report(doc: dict) -> str:
    f = lambda x, nd=4: "nan" if x is None else f"{x:+.{nd}f}"  # noqa: E731
    L = ["# L5 T109 numbers (generated by `tools/l5tw_t109.py report`)", "", f"Controls issued: {doc['controls']['issued']}  gates: {doc['controls']['gates']}", "",
         "## Per operator, load station and segment (deg per M0 = 3e5 N m for t / D / E / G; P in deg at the production moment)", "", "| op | z_L | seg | usable | t_shell x,y | t_BD x,y | D_x | D_y | M_prod x,y [MN m] | P_bt | P_u1 | P_u2 |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in doc["rows"]:
        if "P_bt" not in r:
            L.append(f"| {r['op']} | {r['z_L']:g} | {r['seg']} | {r['usable']} | missing BeamDyn run | | | | | | | |")
            continue
        L.append(f"| {r['op']} | {r['z_L']:g} | {r['seg']} | {r['usable']} | {f(r['t_shell'][0])}, {f(r['t_shell'][1])} | {f(r['t_bd'][0])}, {f(r['t_bd'][1])} | {f(r['D'][0])} | {f(r['D'][1])} | {r['M_prod'][0] / 1e6:+.3f}, {r['M_prod'][1] / 1e6:+.3f} | {f(r['P_bt'])} | {f(r['P_u1'])} | {f(r['P_u2'])} |")
    L += ["", f"P_rest (T101): {doc['P_rest']}", "", "## Classes (README section 5)", ""]
    for tag, c in doc["classes"].items():
        L.append(f"* **{tag}: {c['final']}** (would be {c['would_be']}); ON {c['ON(K_eff)']['class']} A = {f(c['ON(K_eff)']['variants']['primary']['A'])} U = {f(c['ON(K_eff)']['variants']['primary']['U'])}; "
                 f"OFF {c['OFF(K)']['class']} A = {f(c['OFF(K)']['variants']['primary']['A'])} U = {f(c['OFF(K)']['variants']['primary']['U'])}; tip bound {c['ON(K_eff)']['tip_bound']}")
    L += ["", f"Segment 0.7-0.8: {doc['segment_0.7-0.8']}", "", f"T98 stored b: {doc['stored_T98_b']}", "", "## Predicted against measured", "", "| id | interval | measured | hit | excess |", "|---|---|---|---|---|"]
    for p in doc["predicted_vs_measured"]:
        L.append(f"| {p['id']} | [{p['lo']:+.4f}, {p['hi']:+.4f}] | {p['value']:+.4f} | {p['hit']} | {p['excess']:+.4f} |")
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("shell", help="one factorisation: one operator, one load station (a job process)")
    s.add_argument("--op", choices=("K", "Keff"), required=True)
    s.add_argument("--z-load", type=float, required=True)
    s.add_argument("--out", type=Path, required=True)
    s.add_argument("--dry", action="store_true", help="a stub instead of the factorisation (smoke of the code path; never a result)")
    s.set_defaults(fn=cmd_shell)
    d = sub.add_parser("bd", help="BeamDyn runs of the plan (a job process)")
    d.add_argument("--work", type=Path, required=True)
    d.add_argument("--out", type=Path, required=True)
    d.set_defaults(fn=cmd_bd)
    for name, fn in (("control", cmd_control), ("report", cmd_report)):
        r = sub.add_parser(name, help="login node, the job JSONs and the stored products")
        r.add_argument("--dir", type=Path, default=OUT / "tb")
        r.set_defaults(fn=fn)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
