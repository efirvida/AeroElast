"""L5 T74 (odd/tasks/l5-two-way.md S5 S11): the non-mesh uncertainty budget of every S5 row on the stored N20 runs (production 11790528 and the three T68 runs).

    scripts/aeroenv.sh python tools/l5tw_t74_budget.py read   --label production|box|follow|both|pair_a|pair_b [--out logs/l5_twoway/t74]
    scripts/aeroenv.sh python tools/l5tw_t74_budget.py budget [--out logs/l5_twoway/t74]
        -> OUT/series_<label>.npz (read), OUT/budget.json and OUT/budget.md (budget)

The rule, K, the transient cut and the combination are fixed in ``logs/l5_twoway/t74/README.md`` (PRE-SET part) before any number of this tool was computed; they are constants here.  Nothing in this
file changes a verdict, a band or a tolerance of the S5 table: it prints the error bar the closing table carries.

Terms (each in the unit of the row, each separately): (a) stationarity over the last ``K_REV`` whole revolutions, (b) the periodic content the one-revolution mean does not remove (794 windows against a
period of 793.65), (c) the sensitivity to the averaging window (1, 2, 3 revolutions), (d) the coupling-convergence residual of preCICE propagated, (e) the repeatability of two runs of the same
configuration (stored pair), (f) the uncertainty already recorded for the reference (T44 Richardson).  ``combine`` and ``resolution`` are the stated rule.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
SCRATCH = Path("/scratch/leahk/eduardo.donestevez/l5_twoway")

# ---- constants fixed before the first number (README 2) ---------------------------------------------------------
T_REV = 60.0 / 7.56  # s: the revolution of every existing table tool
F_1P = 7.56 / 60.0  # Hz
DT = 0.01  # s, the window of the runs
T_END = 60.0
K_REV = 5  # whole revolutions ending at T_END
TRANSIENT_CUT = T_END - K_REV * T_REV  # s: everything before it is start-up and is not read
GROUP_SNAPS, SNAP_STEP = 4, 2.0  # a F1 / E1 value is the mean of 4 solid snapshots 2 s apart (the T5f read)
GROUP_SPAN = 8.0  # s between the ends of consecutive snapshot groups (tiles the axis; one revolution is 7.9365 s)
HARMONICS = (1, 2, 3)
AVERAGING_REVS = (1, 2, 3)
STRIDE = 4  # the stored W rows read every 4th window of the revolution (l5tw_t5_report.window_times)
RR = (0.6, 0.8, 0.95)
CONE_DEG = -4.0
TIP_Z = 117.0
COVERAGE = 2.0  # |gap| / u_row >= 2: the gap is resolved against the error bar
RESOLUTION_PP = 0.2  # S5 (L185 (1)): a D gap <= 0.2 pp is declared not resolved
GATE_REL = 1e-9  # reproduction of the stored S5 values (same arithmetic on the same files)
BLADES = 3
CENTER = np.array([0.0, 0.0, -3.97])
PAIR_T_END = 10.0  # the stored pair (10 s run, 60 s run) is compared on the revolution ending here

DEF_CCB, DEF_NODAL, DEF_DIAG = "T64 table definition", "nodal at X+U (reported)", "CCBlade integral (diagnostic)"
RUNS = {
    "production": SCRATCH / "t64/n20_sv_tight60_t64_kgu_false-11790528",
    "box": SCRATCH / "t68/n20_sv_tight60_t68_box_kgu_false-11791379",
    "follow": SCRATCH / "t68/n20_sv_tight60_t68_follow_kgu_false-11791380",
    "both": SCRATCH / "t68/n20_sv_tight60_t68_both_kgu_false-11791401",
    "pair_a": SCRATCH / "t64/n20_sv_tight10_t64_kgu_false-11789731",
}
PATHS = {
    "coupled": REPO / "logs/l5_twoway/t68/coupled.json",
    "t65": REPO / "logs/l5_twoway/t65/table.json",
    "rigid": REPO / "logs/l5_twoway/t23/rigid_cone_N20_t23.json",
    "refs": REPO / "logs/l5_twoway/t44/dt_refs5.json",
    "replay_before": REPO / "logs/l5_twoway/t66/replay_before.npz",
    "replay_after": REPO / "logs/l5_twoway/t66/replay_after.npz",
    "bit_identity": REPO / "logs/l5_twoway/t66/bit_identity.json",
}
REF_KEY = {"P1": "power_MW/flex", "P2": "torque_MNm/flex", "P3": "thrust_MN/flex", "D1": "delta_power", "D2": "delta_torque", "D3": "delta_thrust", "F1": "tip_flap_m/flex",
           "E1": "tip_edge_m/flex", "W1": "twist_0.6/flex", "W2": "twist_0.8/flex", "W3": "twist_0.95/flex", "R1": "power_MW/rigid", "R2": "torque_MNm/rigid", "R3": "thrust_MN/rigid"}
# the row each one is made of: (id, definition) -> (kind, channel)
ROWS = (("P1", DEF_CCB, "rep", "power"), ("P2", DEF_CCB, "rep", "torque"), ("P3", DEF_CCB, "rep", "thrust"),
        ("D1", DEF_NODAL, "dnodal", "power"), ("D1", DEF_DIAG, "dccb", "power"), ("D2", DEF_NODAL, "dnodal", "torque"), ("D2", DEF_DIAG, "dccb", "torque"),
        ("D3", DEF_NODAL, "dnodal", "thrust"), ("D3", DEF_DIAG, "dccb", "thrust"), ("F1", DEF_CCB, "snap", "flap"), ("E1", DEF_CCB, "snap", "edge"),
        ("W1", DEF_CCB, "twist", 0), ("W2", DEF_CCB, "twist", 1), ("W3", DEF_CCB, "twist", 2), ("R1", DEF_CCB, "rigid", "power"), ("R2", DEF_CCB, "rigid", "torque"), ("R3", DEF_CCB, "rigid", "thrust"))


# ---------------------------------------------------------------------------------------------------------------
# pure helpers: terms
# ---------------------------------------------------------------------------------------------------------------
def _rev_sel(t, t_end: float, t_rev: float, back: int, every: int = 1) -> np.ndarray:
    idx = np.flatnonzero(C5.rev_mask(t, t_end, t_rev, back))
    if idx.size == 0:
        raise ValueError(f"empty revolution window (t_end {t_end}, back {back})")
    return idx[::every]


def rev_means(t, y, t_end: float, t_rev: float, k: int, every: int = 1) -> np.ndarray:
    """Means over the ``k`` whole revolutions ending at ``t_end`` (newest first); ``every = 1`` is ``l5tw_t5_core.rev_mean`` itself, ``every > 1`` the stored W read (every n-th window of the revolution)."""
    y = np.asarray(y, float)
    if every == 1:
        return np.array([C5.rev_mean(t, y, t_end, t_rev, b) for b in range(k)])
    return np.array([float(y[_rev_sel(t, t_end, t_rev, b, every)].mean()) for b in range(k)])


def drift_last_prev(m) -> float:
    """Last revolution mean minus the previous one (``m`` newest first)."""
    return float(m[0] - m[1])


def trend(m) -> dict:
    """OLS line of the revolution means against the revolution index (oldest first): slope per revolution and its standard error (n - 2 degrees of freedom)."""
    m = np.asarray(m, float)
    n = len(m)
    if n < 3:
        raise ValueError("a trend needs at least 3 revolutions")
    x = np.arange(n, dtype=float)
    y = m[::-1]
    slope, icpt = np.polyfit(x, y, 1)
    resid = y - (slope * x + icpt)
    se = math.sqrt(float((resid**2).sum()) / (n - 2) / float(((x - x.mean()) ** 2).sum()))
    return {"slope_per_rev": float(slope), "se": se, "n": n}


def window_means(t, y, t_end: float, t_rev: float, ns=AVERAGING_REVS, every: int = 1) -> dict:
    """Mean over the ``n`` whole revolutions ending at ``t_end`` for each ``n``; ``n = 1`` equals :func:`rev_means` [0]."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    out = {}
    for n in ns:
        idx = np.flatnonzero((t > t_end - n * t_rev + 1e-9) & (t <= t_end + 1e-9))[::every]
        if idx.size == 0:
            raise ValueError(f"empty window of {n} revolutions")
        out[n] = float(y[idx].mean())
    return out


def exact_revolution_mean(t, y, t_end: float, t_rev: float, back: int = 0) -> float:
    """The mean over the continuous interval of one period ``(hi - T, hi]``, ``hi = t_end - back T``: the integral of the linear interpolation of the samples / ``T`` (what one revolution is, with no integer-window error)."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    hi = t_end - back * t_rev
    lo = hi - t_rev
    if lo < t[0] - 1e-9 or hi > t[-1] + 1e-9:
        raise ValueError("the revolution is not covered by the samples")
    xs = np.concatenate([[lo], t[(t > lo) & (t < hi)], [hi]])
    return float(np.trapezoid(np.interp(xs, t, y), xs) / t_rev)


def leakage(t, y, t_end: float, t_rev: float, back: int = 0, every: int = 1) -> float:
    """The row's own one-revolution mean (the stored definition) minus the exact revolution mean of the same signal."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    own = float(y[_rev_sel(t, t_end, t_rev, back, every)].mean())
    return own - exact_revolution_mean(t, y, t_end, t_rev, back)


def leak_bound(amps: dict, n_windows: float, t_rev: float, dt: float = DT) -> dict:
    """Analytic bound of the leakage of a window of ``n_windows`` samples of ``dt`` over a period ``t_rev``: ``A_h |sin(pi h L)| / (pi h L)``, ``L`` = the window length in periods, per harmonic and their sum."""
    L = n_windows * dt / t_rev
    out = {h: abs(a) * abs(math.sin(math.pi * h * L)) / (math.pi * h * L) for h, a in amps.items()}
    out["sum"] = float(sum(out.values()))
    return out


def harmonic_fit(t, y, f1: float, orders=HARMONICS) -> dict:
    """Least-squares ``mean + sum_h (a_h cos + b_h sin)(2 pi h f1 t)`` over the samples given: amplitudes, mean and the rms of what is left (the non-harmonic content)."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    cols = [np.ones_like(t)]
    for h in orders:
        w = 2.0 * math.pi * h * f1 * t
        cols += [np.cos(w), np.sin(w)]
    A = np.column_stack(cols)
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    amp = {h: float(math.hypot(coef[1 + 2 * i], coef[2 + 2 * i])) for i, h in enumerate(orders)}
    return {"mean": float(coef[0]), "amp": amp, "resid_rms": float(np.sqrt(np.mean((y - A @ coef) ** 2))), "n": int(len(t))}


def group_times(t_end: float, k: int, n: int = GROUP_SNAPS, step: float = SNAP_STEP, span: float = GROUP_SPAN) -> list[float]:
    """Snapshot times of group ``k`` (0 = the group of the stored F1 / E1 rows, ending at ``t_end``): ``n`` snapshots ``step`` apart, group ends ``span`` apart."""
    top = t_end - span * k
    ts = [round(top - step * (n - 1 - j), 6) for j in range(n)]
    if ts[0] < 0:
        raise ValueError(f"group {k} ending at {top} s starts before t = 0")
    return ts


def group_means(values: dict, t_end: float, k: int) -> np.ndarray:
    """Mean of the snapshot values of each of the ``k`` groups (newest first); ``KeyError`` when a snapshot is missing."""
    return np.array([float(np.mean([values[t] for t in group_times(t_end, g)])) for g in range(k)])


def sampling_leak(t, y, snap_times, t_end_group: float, t_rev: float) -> float:
    """Mean of the dense signal ``y`` at the snapshot times minus its exact revolution mean: what a 4-snapshot mean does to the periodic content (the F1 / E1 sampling)."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    idx = []
    for s in snap_times:
        i = int(np.argmin(np.abs(t - s)))
        if abs(t[i] - s) > 1e-6:
            raise ValueError(f"no sample at t = {s}")
        idx.append(i)
    return float(y[idx].mean()) - exact_revolution_mean(t, y, t_end_group, t_rev, 0)


# ---- (d) coupling convergence ------------------------------------------------------------------------------------
def levers(X, U, center=CENTER):
    """Lever vectors of the nodal resultants ``Q = sum ell_q . F`` (``ell_q = (z', 0, -x')``, ``z' = X_z + U_z - c_z``) and ``T = sum ell_t . F`` (``ell_t = (0, 1, 0)``), the content of ``l5tw_t64_ladder.nodal_terms``."""
    X, U = np.asarray(X, float), np.asarray(U, float)
    ell_q = np.zeros_like(X)
    ell_q[:, 0] = X[:, 2] + U[:, 2] - float(center[2])
    ell_q[:, 2] = -(X[:, 0] + U[:, 0] - float(center[0]))
    ell_t = np.zeros_like(X)
    ell_t[:, 1] = 1.0
    return ell_q, ell_t


def kappa_norms(norm_ell: float, norm_f: float, value: float) -> float:
    """Cauchy-Schwarz amplification of a relative L2 change of the nodal force vector into the relative change of a linear functional: ``|d value| <= ||ell|| ||dF||``, so ``|d value| / |value| <= kappa ResRel``, ``kappa = ||ell|| ||F|| / |value|``."""
    if value == 0.0:
        raise ZeroDivisionError("functional value is zero")
    return float(norm_ell) * float(norm_f) / abs(float(value))


def kappa(ell, F) -> float:
    ell, F = np.asarray(ell, float), np.asarray(F, float)
    return kappa_norms(float(np.linalg.norm(ell)), float(np.linalg.norm(F)), float((ell * F).sum()))


def convergence_term(res_rel: float, kappa_value: float, value: float) -> float:
    """Change of a row between the last two preCICE sub-iterations of a window: ``res_rel`` (the relative convergence measure at the last iteration) x ``kappa`` x ``|value|``."""
    return float(res_rel) * float(kappa_value) * abs(float(value))


def delta_pp_change(delta_pct: float, rel_flex: float) -> float:
    """pp change of ``D = 100 (flex / rigid - 1)`` for a relative change ``rel_flex`` of the flexible value."""
    return 100.0 * (1.0 + float(delta_pct) / 100.0) * float(rel_flex)


def final_residuals(text: str) -> dict:
    """Last iteration of each time window of a preCICE convergence log (columns: window, iteration, ResRel displacement, ResRel force)."""
    last: dict[int, tuple[int, float, float]] = {}
    for line in text.splitlines()[1:]:
        p = line.split()
        if len(p) < 4:
            continue
        last[int(p[0])] = (int(p[1]), float(p[2]), float(p[3]))
    w = sorted(last)
    return {"window": np.array(w), "n_iter": np.array([last[i][0] for i in w]), "res_disp": np.array([last[i][1] for i in w]), "res_force": np.array([last[i][2] for i in w])}


def replay_effect(F_before, F_after, ell_q, ell_t) -> dict:
    """Cross-process difference of the nodal force field (T66, L179) between two builds, read two ways.  INDEX-wise (node i against node i): the largest node difference, ``||dF|| / ||F||`` and the resultants ``sum ell . dF`` (meaningful only when
    both builds number the nodes alike).  ORDER-FREE: the force vectors sorted lexicographically (a relabelling of the nodes leaves this difference at round-off), its largest entry, and the bound it puts on the change of the torque if the
    values themselves differed, ``sum(|z'| + |x'|) x max difference``.  ``relabelled``: index-wise different, order-free equal to 1e-9 N."""
    F0, F1 = np.asarray(F_before, float), np.asarray(F_after, float)
    d = F1 - F0
    r0, r1 = F0[np.lexsort(F0.T[::-1])], F1[np.lexsort(F1.T[::-1])]
    srt = float(np.abs(r1 - r0).max())
    t0, q0 = float((ell_t * F0).sum()), float((ell_q * F0).sum())
    lever_l1 = float(np.abs(ell_q).sum())
    return {"max_node_N": float(np.abs(d).max()), "n_nodes_differing": int((np.abs(d).max(axis=1) > 1e-9).sum()), "rel_l2": float(np.linalg.norm(d) / np.linalg.norm(F0)), "dT_N": float((ell_t * d).sum()),
            "rel_T": float((ell_t * d).sum()) / t0, "dQ_index_wise_Nm": float((ell_q * d).sum()), "rel_Q_index_wise": float((ell_q * d).sum()) / q0, "sorted_rows_max_diff_N": srt,
            "dQ_bound_if_values_differ_Nm": srt * lever_l1, "rel_Q_bound_if_values_differ": srt * lever_l1 / abs(q0), "relabelled": bool(np.abs(d).max() > 1e-9 and srt <= 1e-9)}


# ---- (e) repeatability, combination, resolution ------------------------------------------------------------------
def repeatability(a: float, b: float) -> float:
    """Standard deviation of one run from one pair of identical-configuration runs: ``|a - b| / sqrt(2)`` (one pair, one degree of freedom)."""
    return abs(float(a) - float(b)) / math.sqrt(2.0)


def combine(terms: dict) -> dict:
    """The rule (README 2.6): ``u_W = max(u_a, u_b, u_c)`` (three estimates of the same window choice), ``u_row = sqrt(u_W^2 + u_d^2 + u_e^2)``; a term that is None is listed in ``missing``, never read as zero."""
    win = [terms[k] for k in ("a", "b", "c") if terms.get(k) is not None]
    u_w = max(win) if win else None
    parts = [v for v in (u_w, terms.get("d"), terms.get("e")) if v is not None]
    u_row = math.sqrt(sum(v * v for v in parts)) if parts else None
    missing = [k for k in ("a", "b", "c", "d", "e") if terms.get(k) is None]
    return {"u_W": u_w, "u_row": u_row, "missing": missing, "complete": not missing}


def resolution(gap: float, u: float, k: float = COVERAGE) -> dict:
    """``gap / u`` and whether ``|gap / u| >= k`` (the gap to the reference is resolved against the error bar)."""
    if u == 0.0:
        raise ZeroDivisionError("u_row is zero")
    r = float(gap) / float(u)
    return {"ratio": r, "resolved": abs(r) >= k}


def gate_reproduce(ours: float, stored: float, limit: float = GATE_REL) -> dict:
    rel = abs(float(ours) / float(stored) - 1.0)
    return {"ours": float(ours), "stored": float(stored), "rel": rel, "limit": limit, "pass": rel <= limit}


# ---------------------------------------------------------------------------------------------------------------
# row definitions (the stored ones)
# ---------------------------------------------------------------------------------------------------------------
def decimated_times(t_all, t_end: float, t_rev: float, every: int = STRIDE) -> np.ndarray:
    """Window times of the stored W read for the revolution ending at ``t_end``: every ``every``-th window of the whole revolution, first one included (``l5tw_t5_report.window_times``)."""
    t_all = np.asarray(t_all, float)
    return t_all[_rev_sel(t_all, t_end, t_rev, 0, every)]


def twist_window_times(t, t_end: float, k_rev: int, t_rev: float = T_REV, dt: float = DT) -> np.ndarray:
    """Window times whose sectional files are read: the ``k_rev`` revolutions ending at ``t_end`` plus the two windows before them, so the exact (continuous) mean of the oldest revolution is covered by samples."""
    t = np.asarray(t, float)
    return t[np.flatnonzero((t > t_end - k_rev * t_rev - 2 * dt) & (t <= t_end + 1e-9))]


def twist_rows_one_window(root: Path, t: float, rigid: dict, rr=RR) -> np.ndarray:
    """Production-estimator twist at ``rr`` R of one window (the stored W rows: ``(twist_def - twist_ref) / sense`` of the sectional csv, linear at r = rR R)."""
    s = C5.read_csv_columns(Path(root) / C5.window_dir_name(t) / "bem_sectional.csv")
    r_ref = np.asarray(rigid["r_m"], float)
    if len(s["r[m]"]) != len(r_ref):
        raise ValueError(f"{len(s['r[m]'])} strips against a rigid record of {len(r_ref)}")
    prof = C5.elastic_twist_mesh_deg(s["twist[deg]"], np.asarray(rigid["twist_ref_deg"], float), float(rigid["twist_mesh_to_bem"]))
    return np.array([C5.at_rR(r_ref, prof, x) for x in rr])


def nodal_flex_series(perf: dict) -> dict:
    """Per-window rotor values of the run's own ``rotor_performance.csv`` (the nodal definition of T65): ``BLADES x`` the single-blade torque and thrust, the rotor-equivalent power."""
    if not np.all(np.asarray(perf["Blade Count [-]"], float) == BLADES):
        raise ValueError(f"blade count is not {BLADES}: the rotor value is {BLADES} x the single blade")
    return {"torque": BLADES * np.asarray(perf["Aero Torque [Nm]"], float), "thrust": BLADES * np.asarray(perf["Aero Thrust [N]"], float), "power": np.asarray(perf["Aero Power Rotor Equivalent [W]"], float)}


def delta_series(flex, rigid: float):
    """``D = 100 (flex / rigid - 1)`` (percent of the rigid value of the same channel and definition)."""
    return 100.0 * (np.asarray(flex, float) / float(rigid) - 1.0)


def reference_uncertainty(path: Path | None = None) -> dict:
    """The uncertainty already recorded for each row's q0 reference: the T44 Richardson ``uncertainty`` (difference of the last two extrapolations), by row id; unit of the row (pp for D)."""
    doc = json.loads(Path(path or PATHS["refs"]).read_text())["table"]
    return {rid: float(doc[key]["richardson"]["uncertainty"]) for rid, key in REF_KEY.items()}


# ---------------------------------------------------------------------------------------------------------------
# readers (files of a run)
# ---------------------------------------------------------------------------------------------------------------
def _kp():
    import l5tw_t4_run as T4
    import l5tw_t5d_defs as D

    kp, _, _ = T4.kp_rows(D.BD_MAIN.read_text())
    return np.array(kp)


def snapshot_tip(run_dir: Path, t: float, kp, cone_deg: float = CONE_DEG) -> dict:
    """Axis tip flap / edge at z = 117 m of ONE solid snapshot: the read of ``l5tw_t5f_report.common_ours`` (blade frame, rigid-slab profile, linear continuation) on a single field instead of the mean of four."""
    import meshio

    import l5tw_t5d_core as C
    import l5tw_t5d_defs as D
    import l5tw_t5f_core as F5

    m = meshio.read(Path(run_dir) / "results" / C5.window_dir_name(t) / "fields.vtu")
    U = np.asarray(m.point_data["U"], float)
    X = np.asarray(m.points, float) - U
    sup = np.linalg.norm(U, axis=1) > 0.0
    Xb, Ub = F5.blade_frame_fields(X[sup], U[sup], cone_deg)
    pr = D.ours_profiles(Xb, Ub, kp)
    return {"flap": C.extrapolate_to(pr["z"], pr["flap"], TIP_Z), "edge": C.extrapolate_to(pr["z"], pr["edge"], TIP_Z)}


def snapshot_norms(run_dir: Path, t: float) -> dict:
    """Norms of one snapshot over the COUPLING nodes (the nodes carrying a force, 33091 of 38485; the preCICE residuals are measured on them): ``||F||``, ``||U||``, their number and the norms of the two lever vectors."""
    import meshio

    m = meshio.read(Path(run_dir) / "results" / C5.window_dir_name(t) / "fields.vtu")
    U = np.asarray(m.point_data["U"], float)
    F = np.asarray(m.point_data["F_AERO"], float)
    sup = np.linalg.norm(F, axis=1) > 0.0
    X = np.asarray(m.points, float) - U
    ell_q, ell_t = levers(X[sup], U[sup])
    return {"norm_F": float(np.linalg.norm(F[sup])), "norm_U": float(np.linalg.norm(U[sup])), "n_nodes": int(sup.sum()), "norm_ell_q": float(np.linalg.norm(ell_q)), "norm_ell_t": float(np.linalg.norm(ell_t)),
            "X_ref": X[sup]}


def collect(run_dir: Path, t_end: float, k_rev: int, rigid: dict, cone_deg: float = CONE_DEG) -> dict:
    """Every series the budget needs from one run for the ``k_rev`` revolutions ending at ``t_end`` (arrays only, ready for ``np.savez``)."""
    run_dir = Path(run_dir)
    rep = C5.read_csv_columns(run_dir / "bem_fsi_results" / "bem_report.csv")
    perf = C5.read_csv_columns(run_dir / "results" / "rotor_performance.csv")
    nodal = nodal_flex_series(perf)
    conv = final_residuals((run_dir / "precice-Solid-convergence.log").read_text())
    t = rep["Time [s]"]
    w_t = twist_window_times(t, t_end, k_rev)
    w_vals = np.array([twist_rows_one_window(run_dir / "bem_fsi_results", float(tt), rigid) for tt in w_t])
    kp = _kp()
    snaps = sorted({s for g in range(k_rev) for s in group_times(t_end, g)})
    tips = [snapshot_tip(run_dir, s, kp, cone_deg) for s in snaps]
    nrm = snapshot_norms(run_dir, snaps[-1])
    i_s = int(np.argmin(np.abs(perf["Time [s]"] - snaps[-1])))
    return {"t_end": np.array(t_end), "k_rev": np.array(k_rev), "run_dir": np.array(str(run_dir)),
            "rep_t": t, "rep_thrust": rep["Thrust [N]"], "rep_torque": rep["Torque [N.m]"], "rep_power": rep["Power [W]"], "rep_tip_edge": rep["Tip Disp X [m]"], "rep_tip_flap": rep["Tip Disp Y [m]"],
            "perf_t": perf["Time [s]"], "perf_rpm": perf["Speed [RPM]"], "nodal_torque": nodal["torque"], "nodal_thrust": nodal["thrust"], "nodal_power": nodal["power"],
            "conv_window": conv["window"], "conv_res_disp": conv["res_disp"], "conv_res_force": conv["res_force"], "conv_n_iter": conv["n_iter"],
            "w_t": w_t, "w_vals": w_vals, "snap_t": np.array(snaps), "snap_flap": np.array([x["flap"] for x in tips]), "snap_edge": np.array([x["edge"] for x in tips]),
            "kn_norm_F": np.array(nrm["norm_F"]), "kn_norm_U": np.array(nrm["norm_U"]), "kn_n_nodes": np.array(nrm["n_nodes"]), "kn_norm_ell_q": np.array(nrm["norm_ell_q"]),
            "kn_norm_ell_t": np.array(nrm["norm_ell_t"]), "kn_t": np.array(snaps[-1]), "kn_torque_blade": np.array(float(perf["Aero Torque [Nm]"][i_s])), "kn_thrust_blade": np.array(float(perf["Aero Thrust [N]"][i_s])),
            "X_ref": nrm["X_ref"]}


# ---------------------------------------------------------------------------------------------------------------
# the budget
# ---------------------------------------------------------------------------------------------------------------
def rigid_values() -> dict:
    v = json.loads(PATHS["t65"].read_text())["values"]["rigid"]
    return {"nodal": v["nodal"], "ccb": v["ccb"]}


def _series(ser: dict, kind: str, ch) -> tuple[np.ndarray, np.ndarray, int]:
    """``(t, y, every)`` of the row's own per-window signal (the unit of the stored row); snapshot rows are handled apart."""
    rig = rigid_values()
    if kind == "rep":
        scale = 1e-6
        return ser["rep_t"], ser[f"rep_{ch}"] * scale, 1
    if kind == "dnodal":
        return ser["perf_t"], delta_series(ser[f"nodal_{ch}"], rig["nodal"][ch]), 1
    if kind == "dccb":
        return ser["rep_t"], delta_series(ser[f"rep_{ch}"], rig["ccb"][ch]), 1
    if kind == "twist":
        return ser["w_t"], ser["w_vals"][:, ch], STRIDE
    raise ValueError(kind)


def values_at(ser: dict, t_end: float) -> dict:
    """The row values of the revolution ending at ``t_end`` in the stored definition (window rows: ``rev_mean``; W: every 4th window; F1 / E1: the group of four snapshots ending at ``t_end``)."""
    out = {}
    for rid, dfn, kind, ch in ROWS:
        if kind == "rigid":
            continue
        if kind == "snap":
            vals = {float(s): float(v) for s, v in zip(ser["snap_t"], ser["snap_flap" if ch == "flap" else "snap_edge"], strict=True)}
            out[(rid, dfn)] = float(group_means(vals, t_end, 1)[0])
            continue
        t, y, every = _series(ser, kind, ch)
        out[(rid, dfn)] = float(rev_means(t, y, t_end, T_REV, 1, every)[0])
    return out


def _f1p(ser: dict) -> float:
    rpm = np.asarray(ser["perf_rpm"], float)
    if np.ptp(rpm) > 1e-3:
        raise ValueError("rotor speed is not constant: 1P is not a fixed frequency")
    return float(rpm[0]) / 60.0


def row_terms(ser: dict, rid: str, dfn: str, kind: str, ch, value: float) -> dict:
    """Terms (a), (b), (c), (d-inputs) of one non-constant row from the ``K_REV`` revolutions of ``ser``; (e) and (f) are attached by the caller."""
    t_end, k = float(ser["t_end"]), int(ser["k_rev"])
    out: dict = {"id": rid, "definition": dfn, "kind": kind}
    f1 = _f1p(ser)
    if kind == "snap":
        vals = {float(s): float(v) for s, v in zip(ser["snap_t"], ser["snap_flap" if ch == "flap" else "snap_edge"], strict=True)}
        m = group_means(vals, t_end, k)
        proxy_t, proxy_y = ser["rep_t"], ser["rep_tip_flap" if ch == "flap" else "rep_tip_edge"]
        scale = float(value) / float(C5.rev_mean(proxy_t, proxy_y, t_end, T_REV, 0))
        y = np.asarray(proxy_y, float) * scale
        w = {n: float(np.mean([vals[s] for g in range(n) for s in group_times(t_end, g)])) for n in AVERAGING_REVS if n <= k}
        leaks = [sampling_leak(proxy_t, y, group_times(t_end, g), t_end - GROUP_SPAN * g, T_REV) for g in range(k)]
        u_b = max(abs(x) for x in leaks)
        out["proxy"] = {"series": "bem_report Tip Disp " + ("Y" if ch == "flap" else "X") + f" scaled by row / proxy = {scale:.6f}", "scale": scale}
        out["sampling_leak_per_group"] = [float(x) for x in leaks]
        fit_sel = (proxy_t > t_end - k * T_REV + 1e-9) & (proxy_t <= t_end + 1e-9)
        fit = harmonic_fit(proxy_t[fit_sel], y[fit_sel], f1)
        out["leakage_per_rev"] = None
    else:
        t, y, every = _series(ser, kind, ch)
        m = rev_means(t, y, t_end, T_REV, k, every)
        w = window_means(t, y, t_end, T_REV, [n for n in AVERAGING_REVS if n <= k], every)
        leaks_own = [leakage(t, y, t_end, T_REV, b, every) for b in range(k)]
        leaks_all = [leakage(t, y, t_end, T_REV, b, 1) for b in range(k)]
        u_b = max(abs(x) for x in leaks_own)
        fit_sel = (t > t_end - k * T_REV + 1e-9) & (t <= t_end + 1e-9)
        fit = harmonic_fit(np.asarray(t)[fit_sel], np.asarray(y)[fit_sel], f1)
        out["leakage_per_rev"] = [float(x) for x in leaks_own]
        out["leakage_all_windows_per_rev"] = [float(x) for x in leaks_all]
        out["n_windows_rev0"] = int(_rev_sel(t, t_end, T_REV, 0).size)
    tr = trend(m)
    u_a = max(abs(drift_last_prev(m)), tr["se"])
    u_c = max(abs(w[n] - w[1]) for n in w if n != 1)
    n_win = float(out.get("n_windows_rev0", 794))
    out.update({"rev_means": [float(x) for x in m], "drift_last_prev": drift_last_prev(m), "slope_per_rev": tr["slope_per_rev"], "slope_se": tr["se"], "slope_significant": abs(tr["slope_per_rev"]) > COVERAGE * tr["se"],
                "window_means": {int(n): v for n, v in w.items()}, "harmonic_amp": {int(h): a for h, a in fit["amp"].items()}, "resid_rms_after_1_2_3P": fit["resid_rms"],
                "leak_bound": {str(h): v for h, v in leak_bound(fit["amp"], n_win, T_REV).items()}, "u_a": u_a, "u_b": u_b, "u_c": u_c})
    return out


def convergence_inputs(ser: dict) -> dict:
    """Largest last-iteration relative residuals over the windows of the ``K_REV`` revolutions, and the amplification factors of the snapshot at ``t_end``."""
    t_end, k = float(ser["t_end"]), int(ser["k_rev"])
    w0 = int(round((t_end - k * T_REV) / DT)) + 1
    w1 = int(round(t_end / DT))
    sel = (ser["conv_window"] >= w0) & (ser["conv_window"] <= w1)
    kq = kappa_norms(float(ser["kn_norm_ell_q"]), float(ser["kn_norm_F"]), float(ser["kn_torque_blade"]))
    kt = kappa_norms(float(ser["kn_norm_ell_t"]), float(ser["kn_norm_F"]), float(ser["kn_thrust_blade"]))
    return {"windows": [w0, w1], "res_force_max": float(ser["conv_res_force"][sel].max()), "res_force_median": float(np.median(ser["conv_res_force"][sel])), "res_disp_max": float(ser["conv_res_disp"][sel].max()),
            "res_disp_median": float(np.median(ser["conv_res_disp"][sel])), "kappa_torque": kq, "kappa_thrust": kt, "norm_U": float(ser["kn_norm_U"]), "norm_F": float(ser["kn_norm_F"]), "n_nodes": int(ser["kn_n_nodes"]),
            "n_iter_mean": float(np.mean(ser["conv_n_iter"][sel]))}


def u_convergence(row: dict, value: float, ci: dict) -> tuple[float | None, float | None, str]:
    """(d): ``(u_d, bound, how)``.  Load rows: ``res_force_max x kappa x |value|`` (a Cauchy-Schwarz bound).  Displacement rows: ``res_disp_max x |value|`` (the shape-preserving estimate, NOT a bound; F1 / E1 also carry the L2 bound ``res_disp_max x ||U||``)."""
    kind, ch = row["kind"], row.get("channel")
    if kind in ("rep", "dnodal", "dccb"):
        kap = ci["kappa_thrust"] if ch == "thrust" else ci["kappa_torque"]
        rel = ci["res_force_max"] * kap
        if kind == "rep":
            return abs(value) * rel, abs(value) * rel, "res_force_max x kappa x |value| (Cauchy-Schwarz bound)"
        d = delta_pp_change(value, rel)
        return d, d, "res_force_max x kappa, propagated into D = 100 (flex / rigid - 1) (bound)"
    if kind == "snap":
        return ci["res_disp_max"] * abs(value), ci["res_disp_max"] * ci["norm_U"], "res_disp_max x |value| (shape-preserving estimate); bound res_disp_max x ||U||_2"
    if kind == "twist":
        return ci["res_disp_max"] * abs(value), None, "res_disp_max x |value| (shape-preserving estimate); bound NOT AVAILABLE (gradient of the ring read not stored)"
    return None, None, "not applicable"


def build_budget(series: dict, pair: dict | None, coupled_rows: dict, refs_u: dict, rigid_gate: dict) -> dict:
    """The budget of every row of every run.  ``series[label]`` = ``collect`` arrays; ``pair`` = ``{"a": ser, "b": ser}`` on the revolution ending at ``PAIR_T_END``; ``coupled_rows`` = ``coupled.json`` rows."""
    out: dict = {"rows": {}, "gates": {}}
    pair_vals = None
    if pair is not None:
        va, vb = values_at(pair["a"], PAIR_T_END), values_at(pair["b"], PAIR_T_END)
        pair_vals = {k: {"a": va[k], "b": vb[k], "u_e": repeatability(va[k], vb[k])} for k in va}
    for label, ser in series.items():
        stored = {(r["id"], r["definition"]): r for r in coupled_rows[label]}
        vals = values_at(ser, float(ser["t_end"]))
        ci = convergence_inputs(ser)
        rows, gate = [], {}
        for rid, dfn, kind, ch in ROWS:
            st = stored[(rid, dfn)]
            row: dict = {"id": rid, "definition": dfn, "kind": kind, "channel": ch if isinstance(ch, str) else None, "unit": st["unit"], "stored": st["ours"], "q0": st["q0"], "gap_q0": st["gap_q0"],
                         "verdict_q0": st["verdict_q0"], "u_ref": refs_u[rid]}
            if kind == "rigid":
                row.update({"value": st["ours"], "u_a": None, "u_b": None, "u_c": None, "u_d": None, "u_d_how": "not applicable: steady rigid computation, no time series",
                            "u_e": rigid_gate[rid], "u_e_how": "gate R of T65: the rigid CCBlade value against the stored twin, relative difference x value"})
            else:
                gate[f"{rid}|{dfn}"] = gate_reproduce(vals[(rid, dfn)], st["ours"])
                row.update(row_terms(ser, rid, dfn, kind, ch, vals[(rid, dfn)]))
                row["value"] = vals[(rid, dfn)]
                row["channel"] = ch if isinstance(ch, str) else None
                u_d, bound, how = u_convergence(row, vals[(rid, dfn)], ci)
                row.update({"u_d": u_d, "u_d_bound": bound, "u_d_how": how})
                if pair_vals is not None:
                    row["u_e"] = pair_vals[(rid, dfn)]["u_e"]
                    row["pair"] = {"a_10s_run": pair_vals[(rid, dfn)]["a"], "b_60s_run_same_window": pair_vals[(rid, dfn)]["b"]}
                    row["u_e_how"] = "stored identical-configuration pair 11789731 / 11790528 on the revolution ending at 10 s: |a - b| / sqrt(2) (start-up transient only; one pair)"
                else:
                    row["u_e"] = None
                    row["u_e_how"] = "NOT AVAILABLE"
            row.update(combine({"a": row.get("u_a"), "b": row.get("u_b"), "c": row.get("u_c"), "d": row.get("u_d"), "e": row.get("u_e")}))
            row["u_comb_with_ref"] = math.sqrt((row["u_row"] or 0.0) ** 2 + refs_u[rid] ** 2)
            row["resolution_with_ref"] = resolution(st["gap_q0"], row["u_comb_with_ref"])
            if kind == "rigid":
                row["note"] = "deterministic constant (round-off only): gap / u_row is not meaningful, the reference's own uncertainty is the error bar (resolution_with_ref)"
            elif row["u_row"]:
                row["resolution"] = resolution(st["gap_q0"], row["u_row"])
                if rid in ("D1", "D2", "D3"):
                    row["u_row_over_0p2pp"] = row["u_row"] / RESOLUTION_PP
            rows.append(row)
        out["rows"][label] = rows
        out["gates"][label] = gate
        out.setdefault("convergence_inputs", {})[label] = ci
    return out


# ---------------------------------------------------------------------------------------------------------------
# rendering
# ---------------------------------------------------------------------------------------------------------------
def _g(x, nd=3):
    if x is None:
        return "n/a"
    if x == 0:
        return "0"
    return f"{x:.{nd}g}"


def render_main(rows: list[dict]) -> str:
    """The table the task asks for: row | value | drift | 1P amp | window sens. | repeatability | u_row | gap to q0 | gap / u_row (units of the row; D in pp)."""
    L = ["| row | definition | unit | value | drift (last - prev rev) | 1P amp | window sens. (1-2-3 rev) | repeatability u_e | u_row | gap to q0 | gap / u_row | u_row / 0.2 pp (D) | verdict q0 |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        res = r.get("resolution")
        ratio = "n/a (constant)" if res is None else f"{res['ratio']:+.2f} {'RESOLVED' if res['resolved'] else 'NOT RESOLVED'}"
        amp1 = (r.get("harmonic_amp") or {}).get(1)
        L.append(f"| {r['id']} | {r['definition']} | {r['unit']} | {_g(r['value'], 6)} | {_g(r.get('drift_last_prev'))} | {_g(amp1)} | {_g(r.get('u_c'))} | {_g(r.get('u_e'))} | {_g(r.get('u_row'))} | {r['gap_q0']:+.4g} | {ratio} | {_g(r.get('u_row_over_0p2pp'))} | {r['verdict_q0']} |")
    return "\n".join(L) + "\n"


def render_detail(rows: list[dict]) -> str:
    L = ["| row | definition | u_a (drift, se) | slope +- se per rev | 1P / 2P / 3P amp | rms after 1-3P | u_b (leak, own def.) | leak bound | u_c | u_d | u_e | u_W | u_row | u_ref (q0) | gap / sqrt(u_row^2 + u_ref^2) |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        amp = r.get("harmonic_amp") or {}
        lb = (r.get("leak_bound") or {}).get("sum")
        sl = "n/a" if r.get("slope_per_rev") is None else f"{r['slope_per_rev']:+.2g} +- {r['slope_se']:.2g}{' (TREND)' if r.get('slope_significant') else ''}"
        rw = r.get("resolution_with_ref")
        L.append(f"| {r['id']} | {r['definition']} | {_g(r.get('u_a'))} | {sl} | {' / '.join(_g(amp.get(h)) for h in HARMONICS) if amp else 'n/a'} | {_g(r.get('resid_rms_after_1_2_3P'))} | {_g(r.get('u_b'))} | {_g(lb)} | "
                 f"{_g(r.get('u_c'))} | {_g(r.get('u_d'))} | {_g(r.get('u_e'))} | {_g(r.get('u_W'))} | {_g(r.get('u_row'))} | {_g(r['u_ref'])} | {'n/a' if rw is None else f'{rw['ratio']:+.2f}'} |")
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------------------------------------------------------
# commands
# ---------------------------------------------------------------------------------------------------------------
def _rigid_record() -> dict:
    return json.loads(PATHS["rigid"].read_text())


def cmd_read(a) -> int:
    run = RUNS["production"] if a.label in ("production_10", "pair_b") else RUNS[a.label]
    t_end, k = (PAIR_T_END, 1) if a.label in ("pair_a", "pair_b") else (T_END, K_REV)
    ser = collect(run, t_end, k, _rigid_record())
    a.out.mkdir(parents=True, exist_ok=True)
    np.savez(a.out / f"series_{a.label}.npz", **ser)
    print(f"read {a.label}: {run} t_end {t_end} K {k}: {len(ser['rep_t'])} windows, {len(ser['w_t'])} twist windows, {len(ser['snap_t'])} snapshots -> series_{a.label}.npz")
    return 0


def _load(out: Path, label: str) -> dict:
    z = np.load(out / f"series_{label}.npz")
    return {k: z[k] for k in z.files}


def cmd_budget(a) -> int:
    out = a.out
    coupled = json.loads(PATHS["coupled"].read_text())
    series = {lab: _load(out, lab) for lab in ("production", "box", "follow", "both")}
    pair = {"a": _load(out, "pair_a"), "b": _load(out, "pair_b")}
    t65 = json.loads(PATHS["t65"].read_text())
    rig = rigid_values()["ccb"]
    gr = t65["gates"]["R_rigid_ccblade_vs_stored_twin"]
    rigid_gate = {"R1": abs(gr["torque_rel"]) * rig["power"] * 1e-6, "R2": abs(gr["torque_rel"]) * rig["torque"] * 1e-6, "R3": abs(gr["thrust_rel"]) * rig["thrust"] * 1e-6}
    doc = build_budget(series, pair, coupled["rows"], reference_uncertainty(), rigid_gate)
    doc["config"] = {"K_REV": K_REV, "T_REV": T_REV, "T_END": T_END, "TRANSIENT_CUT": TRANSIENT_CUT, "GROUP_SNAPS": GROUP_SNAPS, "GROUP_SPAN": GROUP_SPAN, "COVERAGE": COVERAGE, "RESOLUTION_PP": RESOLUTION_PP, "GATE_REL": GATE_REL,
                     "PAIR_T_END": PAIR_T_END, "runs": {k: str(v) for k, v in RUNS.items()}}
    doc["replay"] = replay_report(series["production"], PATHS["replay_before"], PATHS["replay_after"], PATHS["bit_identity"])
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "budget.json").write_text(json.dumps(doc, indent=1, default=float))
    md = ["# L5 T74: non-mesh uncertainty budget of the S5 rows (N20, one mesh)", ""]
    for lab, rows in doc["rows"].items():
        md += [f"## {lab}", "", render_main(rows), "", render_detail(rows), ""]
    (a.out / "budget.md").write_text("\n".join(md))
    bad = [f"{lab}:{k}" for lab, g in doc["gates"].items() for k, v in g.items() if not v["pass"]]
    print("\n".join(md))
    print("reproduction gate failures:", bad or "none")
    return 6 if bad else 0


def replay_report(ser: dict, before: Path, after: Path, bit_identity: Path, tol: float = 0.05) -> dict:
    """The cross-process difference of T66 (two builds, the same stored states) read index-wise and order-free (:func:`replay_effect`), reference positions of the production snapshot's coupling nodes.  The node order of the ``before`` build
    (the HEAD source copy, the run's own) is CHECKED against the snapshot, not assumed: its ``sum ell . F`` at the stored 60 s state must be within ``tol`` of the snapshot's single-blade torque and thrust (the replay states belong to another
    run, so the limit is loose).  The ``after`` build's index-wise torque is reported beside it: if it differs while the order-free difference vanishes, the two builds number the nodes differently."""
    if not (Path(before).exists() and Path(after).exists()):
        return {"status": "NOT AVAILABLE: replay files missing"}
    b, a = np.load(before, allow_pickle=True), np.load(after, allow_pickle=True)
    X = np.asarray(ser["X_ref"], float)
    ell_q, ell_t = levers(X, np.zeros_like(X))
    res = {}
    for key in sorted({k.split("/")[0] for k in b.files} & {k.split("/")[0] for k in a.files}):
        F0, F1 = b[f"{key}/forces"], a[f"{key}/forces"]
        if F0.shape != ell_q.shape:
            return {"status": f"NOT AVAILABLE: {F0.shape[0]} replay nodes against {ell_q.shape[0]} coupling nodes of the production snapshot"}
        res[key] = replay_effect(F0, F1, ell_q, ell_t) | {"before_sum_Fy_N": float((ell_t * F0).sum()), "before_sum_ell_F_Nm": float((ell_q * F0).sum()), "after_sum_ell_F_Nm": float((ell_q * F1).sum())}
    ref = res.get("stored_t60")
    if ref is None:
        return {"status": "NOT AVAILABLE: no stored_t60 state to check the node order"}
    chk = {"torque": ref["before_sum_ell_F_Nm"] / float(ser["kn_torque_blade"]) - 1.0, "thrust": ref["before_sum_Fy_N"] / float(ser["kn_thrust_blade"]) - 1.0}
    if max(abs(v) for v in chk.values()) > tol:
        return {"status": f"NOT AVAILABLE: the node order is not the snapshot's (stored_t60 torque / thrust off by {chk['torque']:+.3f} / {chk['thrust']:+.3f} against the production snapshot, limit {tol})"}
    bit = json.loads(Path(bit_identity).read_text())
    return {"status": "ok", "order_check_before_build": chk, "states": res,
            "bit_identity_max_abs_diff": {c: {f: v for f, v in d["max_abs_diff"].items() if f in ("thrust", "torque", "power", "Np", "forces")} for c, d in bit["cases"].items()}}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("read")
    r.add_argument("--label", required=True, choices=["production", "box", "follow", "both", "pair_a", "pair_b"])
    r.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t74")
    r.set_defaults(fn=cmd_read)
    b = sub.add_parser("budget")
    b.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t74")
    b.set_defaults(fn=cmd_budget)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    raise SystemExit(main())
