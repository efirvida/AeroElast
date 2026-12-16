"""L5 two-way T56 (odd/tasks/l5-two-way.md T56; S5 S15 S16, S8 respected): pure helpers of the TE-panel / nonlinearity diagnosis of the W3 red (0.95 R twist).

Every rule here is written in ``logs/l5_twoway/t56/README.md`` Part A / B before any number of the task was computed; tests: ``tools/tests/test_l5tw_t56_core.py``.  Numpy only; the S5 error / verdict and the
gap-table identity are those of ``tools/l5tw_t53_core.py`` (imported, not re-implemented).  Angles in degrees, MESH sense (nose-down negative).
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t53_core as C53  # noqa: E402

GATE_READ_DEG = 0.003  # A.2: twin vs the run's own mean reads at 0.95 R (T53 gate G1)
GATE_REL_L2_U = 1e-4  # A.2: twin displacement vs the stored mean displacement
CONSERVATION_TOL = 1e-9  # A.4: strip force / moment of a load variant vs the production field
HALF = 0.5  # A.4
A2_TOL = 0.05  # A.5
A3_GATE_DEG = 0.1  # A.6
A3_TOL = 0.2  # A.6
B_BAND = 0.2  # B.2
EPS_LIN = 0.01  # B.1: the scale of BeamDyn's "linear"
Q0_DEG = -3.67061  # artefact-free OpenFAST value (T47)


def te_rot(production: float, box: float) -> float:
    """``TE_rot`` (A.3): production read minus box read at the same station: what the TE-panel nodes add to the ring estimator."""
    return float(production) - float(box)


def te_rot2(production: float, skin_noTE_arc: float) -> float:
    """``TE_rot2`` (A.3): production read minus the skin read without the TE panel (same weights)."""
    return float(production) - float(skin_noTE_arc)


def twin_gate(twin: dict, run: dict, rel_l2_u: float, tol_deg: float = GATE_READ_DEG, tol_l2: float = GATE_REL_L2_U) -> dict:
    """A.2: the twin reproduces the run's mean reads (``dev = twin - run`` per read, deg) and its displacement field; NaN never passes."""
    dev = {k: float(twin[k]) - float(run[k]) for k in run}
    ok = all(math.isfinite(v) and abs(v) <= tol_deg for v in dev.values()) and math.isfinite(rel_l2_u) and rel_l2_u <= tol_l2
    return {"passed": bool(ok), "dev_deg": dev, "rel_l2_u": float(rel_l2_u), "tol_deg": tol_deg, "tol_l2": tol_l2}


def rel_change(value: float, base: float) -> float:
    """``|value - base| / |base|`` (A.4 ``rel``); NaN for a zero base."""
    return float("nan") if base == 0.0 else abs(float(value) - float(base)) / abs(float(base))


def a1_class(rel_ii: float, rel_iii: float, rel_iv: float | None = None) -> dict:
    """A.4 fixed reading: ``load_application`` (both changes > 0.5), ``requires_panel_load`` (only (ii) > 0.5), ``structural`` (neither), ``mixed`` (only (iii) > 0.5); ``production_path`` against the pressure law (iv)."""
    a, b = rel_ii > HALF, rel_iii > HALF
    cls = "load_application" if a and b else "requires_panel_load" if a else "mixed" if b else "structural"
    if rel_iv is None:
        path = "not_judged"
    else:
        path = "within_half_of_pressure_law" if rel_iv <= HALF else "not_the_physical_one"
    return {"class": cls, "production_path": path, "rel_ii": float(rel_ii), "rel_iii": float(rel_iii), "rel_iv": None if rel_iv is None else float(rel_iv)}


def conservation_ok(d_force: float, d_moment: float, tol: float = CONSERVATION_TOL) -> bool:
    """A.4 gate: relative deviation of the strip force and moment of a variant against the production field, both finite and <= tol."""
    return bool(math.isfinite(d_force) and math.isfinite(d_moment) and d_force <= tol and d_moment <= tol)


def resultant_deviation(offsets_a, f_a, offsets_b, f_b) -> tuple[float, float]:
    """Relative deviation of force and moment of field ``b`` (nodes at ``offsets_b``) against field ``a`` (``offsets_a``), both moments about the same point: ``|F_b - F_a| / |F_a|``, ``|M_b - M_a| / |M_a|``."""
    fa, fb = np.asarray(f_a, float), np.asarray(f_b, float)
    Fa, Fb = fa.sum(axis=0), fb.sum(axis=0)
    Ma = np.cross(np.asarray(offsets_a, float), fa).sum(axis=0)
    Mb = np.cross(np.asarray(offsets_b, float), fb).sum(axis=0)
    return float(np.linalg.norm(Fb - Fa) / np.linalg.norm(Fa)), float(np.linalg.norm(Mb - Ma) / np.linalg.norm(Ma))


def a2_class(te_n20: float, te_n30: float, tol: float = A2_TOL) -> dict:
    """A.5 fixed reading: ``|TE_rot(N30) - TE_rot(N20)| / |TE_rot(N20)| < 5 %`` => ``converged``, otherwise ``mesh_effect``."""
    ch = rel_change(te_n30, te_n20)
    return {"class": "converged" if math.isfinite(ch) and round(ch, 12) < tol else "mesh_effect", "change": ch, "signed_change_deg": float(te_n30) - float(te_n20)}


def a3_gate(ccx_production: float, ours_production: float, tol: float = A3_GATE_DEG) -> bool:
    """A.6 gate: the ccx production read at 0.95 R equals ours within ``tol`` deg on the parked case."""
    d = abs(float(ccx_production) - float(ours_production))
    return bool(math.isfinite(d) and d <= tol)


def a3_class(te_ccx: float, te_ours: float, tol: float = A3_TOL) -> dict:
    """A.6 fixed reading: ``|TE_rot(ccx) - TE_rot(ours)| <= 20 % |TE_rot(ours)|`` => ``code_independent``, else ``disagree``."""
    ch = rel_change(te_ccx, te_ours)
    return {"class": "code_independent" if math.isfinite(ch) and ch <= tol else "disagree", "difference": ch}


def lin_field(u0, u_eps, eps: float):
    """B.1 ``lin``: the aero increment of the small-scale solve rescaled to unit load about the centrifugal state, ``u0 + (u(eps) - u0) / eps`` (BeamDyn's scale-0.01 rescaled)."""
    if not eps > 0.0:
        raise ValueError("eps must be positive")
    u0 = np.asarray(u0, float)
    return u0 + (np.asarray(u_eps, float) - u0) / float(eps)


def d_shell(nl: dict, lin: dict) -> dict:
    """B.1: ``read(nl) - read(lin)`` per read (deg)."""
    return {k: float(nl[k]) - float(lin[k]) for k in nl}


def b_reading(d: dict, d_bd: float, lam_reached: float = 1.0, band: float = B_BAND, require_full: bool = True) -> dict:
    """B.2 fixed reading: a read is INSIDE iff ``d`` is within ``band`` (20 %) of ``d_bd`` AND has its sign; ``confirmed`` (all reads inside), ``partly`` (some), ``not_confirmed`` (none or a wrong sign),
    ``not_evaluated`` when the march did not reach lam = 1 (``require_full``; the lower-load fallback passes ``require_full=False``) or a read is not finite."""
    lo, hi = sorted((d_bd * (1.0 - band), d_bd * (1.0 + band)))
    out = {"band": [lo, hi], "d_bd": float(d_bd), "lam_reached": float(lam_reached), "d": {k: float(v) for k, v in d.items()}}
    if (require_full and lam_reached < 1.0 - 1e-12) or not all(math.isfinite(v) for v in d.values()):
        return {**out, "status": "not_evaluated", "inside": {k: False for k in d}}
    inside = {k: bool(lo <= v <= hi and v * d_bd > 0.0) for k, v in d.items()}
    n = sum(inside.values())
    return {**out, "status": "confirmed" if n == len(inside) else "partly" if n else "not_confirmed", "inside": inside}


def march_stop(steps: list[dict]) -> dict:
    """Where a load march ended: the largest converged ``lam`` (0 when none) and, when the LAST attempt failed (a failure that a halved step recovered from is not a stop), the ``lam`` of that attempt."""
    reached = max((float(s["lam"]) for s in steps if s["converged"]), default=0.0)
    failed = float(steps[-1]["lam"]) if steps and not steps[-1]["converged"] else None
    return {"reached_lam": reached, "failed_lam": failed, "stopped": failed is not None}


GAP_ROWS = ("phase", "read", "structure", "nonlinearity", "loads", "closure")


def gap_chain(terms: dict, nonlinearity: float | None = None, q0: float = Q0_DEG) -> dict:
    """A.7: the L148 chain with the nonlinearity row replaced (``None`` keeps it); ``sum`` = gap by construction (an arithmetic identity), ``gap_pct_of_q0`` in % of |q0|."""
    t = {k: float(terms[k]) for k in GAP_ROWS}
    if nonlinearity is not None:
        t["nonlinearity"] = float(nonlinearity)
    t["sum"] = float(sum(t[k] for k in GAP_ROWS))
    t["gap_pct_of_q0"] = 100.0 * t["sum"] / abs(q0)
    return t


def s5_rows(values: dict, q0: float = Q0_DEG, d_term: float | None = None) -> dict:
    """A.7: S5 verdict per candidate definition, error ``(value - q0) / q0`` in % (the sign of the project tables), 5 % tolerance; ``with`` = ``value + d_term`` (additivity ASSUMED, arithmetic
    not a measurement; ``d_term`` = the nl - lin term, nose-down negative) or ``None``."""

    def row(v: float) -> dict:
        e = C53.s5_error_pct(v, q0)
        return {"value": float(v), "error_pct": e, "verdict": C53.s5_verdict(e)}

    return {k: {"without": row(v), "with": None if d_term is None else row(float(v) + float(d_term))} for k, v in values.items()}


def max_strip_deviation(offsets: list, nodes: list, f_a, f_b) -> tuple[float, float]:
    """Worst relative deviation over the strips of the force and of the moment about the strip centroid (``offsets[k]`` the node offsets of strip ``k``, ``nodes[k]`` its node rows in ``f``) of field ``b`` against ``a``."""
    worst_f = worst_m = 0.0
    for off, idx in zip(offsets, nodes, strict=True):
        dF, dM = resultant_deviation(off, np.asarray(f_a)[idx], off, np.asarray(f_b)[idx])
        worst_f, worst_m = max(worst_f, dF), max(worst_m, dM)
    return worst_f, worst_m


def restore_unclassified(f_var, f_base, nodes: list, classified: list) -> np.ndarray:
    """Copy of ``f_var`` where the nodes of every strip that is NOT classified (a strip without two webs: the tip strips) carry the production loads ``f_base`` (A.4: those strips keep the production loads in every variant)."""
    out = np.array(f_var, float)
    for idx, ok in zip(nodes, classified, strict=True):
        if not ok:
            out[idx] = np.asarray(f_base)[idx]
    return out


def bracket(ref_r, r_station: float) -> tuple[int, int, float]:
    """Indices of the two strips bracketing ``r_station`` and the linear weight of the upper one (``l5tw_t53_core.station_value`` rule)."""
    r = np.asarray(ref_r, float)
    hi = int(np.clip(np.searchsorted(r, r_station, side="left"), 1, len(r) - 1))
    lo = hi - 1
    return lo, hi, float((r_station - r[lo]) / (r[hi] - r[lo]))


def rel_l2(a, b) -> float:
    """``|a - b|_F / |b|_F`` (NaN for a zero ``b``): the A.2 displacement gate."""
    b = np.asarray(b, float)
    n = float(np.linalg.norm(b))
    return float("nan") if n == 0.0 else float(np.linalg.norm(np.asarray(a, float) - b) / n)


# ------------------------------------------------------------------ follow-up F (README F.1-F.4)
F1_TOL = 0.05  # F.1: max |dN| / peak
F4_WINDOW = (3.2, 7.2)  # F.4: within a factor 1.5 of the measured 4.8
STRIP_ZONE_Z = (109.0, 114.0)  # F.2 (c): blade-axis z of the two strips bracketing 0.95 R is 109.8 / 112.2 m
O2_LAMBDA = (0.60, 0.80)  # F.2 (b)
NU_COLLAPSE = 0.25  # F.3
NU_ZERO_WINDOW = (0.60, 0.80)  # F.3


def principal_min(s_ss, s_cc, s_sc):
    """Smaller principal value of the in-surface tensor ``[[s_ss, s_sc], [s_sc, s_cc]]`` (negative = compressive)."""
    s_ss, s_cc, s_sc = (np.asarray(v, float) for v in (s_ss, s_cc, s_sc))
    return 0.5 * (s_ss + s_cc) - np.sqrt((0.5 * (s_ss - s_cc)) ** 2 + s_sc**2)


def compare_prestress(ours: dict, ccx: dict, mask) -> dict:
    """F.1 per component (``N_ss`` / ``N_cc`` / ``N_sc`` [N/m], one value per element): peak = max |N| of both codes over ``mask``, ``d = |ours - ccx| / peak`` (max, 99th percentile), the median of ``ours - ccx``."""
    mask = np.asarray(mask, bool)
    out = {}
    for k in ("N_ss", "N_cc", "N_sc"):
        a, b = np.asarray(ours[k], float)[mask], np.asarray(ccx[k], float)[mask]
        if a.size == 0:
            out[k] = {"n": 0, "peak": float("nan"), "max_d": float("nan"), "p99_d": float("nan"), "median_signed_diff": float("nan")}
            continue
        peak = float(max(np.abs(a).max(), np.abs(b).max()))
        d = np.abs(a - b) / peak if peak > 0 else np.zeros_like(a)
        out[k] = {"n": int(a.size), "peak": peak, "max_d": float(d.max()), "p99_d": float(np.percentile(d, 99)), "median_signed_diff": float(np.median(a - b))}
    return out


def f1_verdict(all_elements: dict, compressive: dict, tol: float = F1_TOL) -> str:
    """F.1 fixed reading: ``AGREE`` iff max d <= 5 % for every component on all elements AND on the compressive subset; NaN never agrees."""
    ok = lambda s: all(math.isfinite(s[k]["max_d"]) and s[k]["max_d"] <= tol for k in ("N_ss", "N_cc", "N_sc"))  # noqa: E731
    return "AGREE" if ok(all_elements) and ok(compressive) else "PRE-STRESS DIFFERS"


def amplification(lam: float) -> float:
    """``1 / (1 - 1 / lambda)``: amplification of a linear response by the stress stiffening at ``lambda`` times the rated pre-stress (negative beyond lambda < 1)."""
    return float("inf") if lam == 1.0 else 1.0 / (1.0 - 1.0 / float(lam))


def amp_ratio(lam_ours: float, lam_ccx: float) -> float:
    """F.4 single-mode prediction of the ccx / ours amplification ratio: ``(1 - 1/lam_ours) / (1 - 1/lam_ccx)``."""
    return amplification(lam_ccx) / amplification(lam_ours)


def f4_follows(pred: float) -> bool:
    return bool(math.isfinite(pred) and F4_WINDOW[0] <= pred <= F4_WINDOW[1])


def s_star(lam_ours: float, lam_ccx: float) -> float:
    """K_G scale at which our lowest strip-zone lambda equals ccx's (lambda scales as 1 / s)."""
    if not lam_ccx > 0.0:
        raise ValueError("lambda must be positive")
    return float(lam_ours) / float(lam_ccx)


def f2_class(modes: list[dict]) -> dict:
    """F.2 fixed reading on ``modes`` = ``[{lambda, z}]``: ``a_unstable`` (any lambda < 1), ``c_amplifying_in_strip_zone`` (lowest lambda in [1, 1.5] at z in 109-114 m), else ``d_not_near_critical``;
    ``o2_match`` = some lambda in [0.60, 0.80] (the O2 range; the thin-panel location is read from the mode report)."""
    lam_min = min(modes, key=lambda m: m["lambda"])
    o2 = any(O2_LAMBDA[0] <= m["lambda"] <= O2_LAMBDA[1] for m in modes)
    if lam_min["lambda"] < 1.0:
        cls = "a_unstable"
    elif lam_min["lambda"] <= 1.5 and STRIP_ZONE_Z[0] <= lam_min["z"] <= STRIP_ZONE_Z[1]:
        cls = "c_amplifying_in_strip_zone"
    else:
        cls = "d_not_near_critical"
    return {"class": cls, "o2_match": bool(o2), "lambda_min": float(lam_min["lambda"]), "z_of_lambda_min": float(lam_min["z"])}


def nu_trend(mus, nus) -> dict:
    """F.3 fixed reading: ``tl_instability`` iff some ``nu_min <= 0`` or (``nu(last) <= 0.25 nu(first)`` and the zero of the line through the last two points lies in mu 0.60-0.80); the zero is reported."""
    mus, nus = np.asarray(mus, float), np.asarray(nus, float)
    zero = None
    if len(mus) >= 2 and nus[-1] < nus[-2]:
        slope = (nus[-1] - nus[-2]) / (mus[-1] - mus[-2])
        zero = float(mus[-1] - nus[-1] / slope)
    inst = bool((nus <= 0).any() or (nus[-1] <= NU_COLLAPSE * nus[0] and zero is not None and NU_ZERO_WINDOW[0] <= zero <= NU_ZERO_WINDOW[1]))
    return {"verdict": "tl_instability" if inst else "not_an_instability", "zero_crossing": zero, "nu_min": nus.tolist(), "mu": mus.tolist()}


def residual_localisation(r_node, z, half_window: float = 1.0) -> dict:
    """Where the residual concentrates: the node of the largest per-node residual norm, its z, and the share of the total |R|^2 within ``half_window`` of that z."""
    r2 = np.asarray(r_node, float) ** 2
    z = np.asarray(z, float)
    k = int(np.argmax(r2))
    return {"node": k, "z": float(z[k]), "share_within": float(r2[np.abs(z - z[k]) <= half_window].sum() / r2.sum()), "max_norm": float(np.sqrt(r2[k]))}


def scan_reading(te_scan: float, te_ccx: float, tol: float = 0.30) -> dict:
    """F.4 direct test: TE_rot of our ``K + s* K_G`` solve within 30 % of the ccx perturbation value => ``reproduces`` (the near-buckling mechanism inside our own model), else ``does_not_reproduce``."""
    d = rel_change(te_scan, te_ccx)
    return {"class": "reproduces" if math.isfinite(d) and d <= tol else "does_not_reproduce", "difference": d}


def equivalent_scale(scales, te_rots, target: float):
    """Linear interpolation (in ``s``) of the K_G scale at which TE_rot equals ``target``; ``None`` outside the scanned range.  ``te_rots`` must be monotone in ``scales`` (they are: |TE_rot| grows towards the pole)."""
    s, t = np.asarray(scales, float), np.asarray(te_rots, float)
    order = np.argsort(s)
    s, t = s[order], t[order]
    for k in range(len(s) - 1):
        a, b = t[k], t[k + 1]
        if (a - target) * (b - target) <= 0 and a != b:
            return float(s[k] + (target - a) * (s[k + 1] - s[k]) / (b - a))
    return None
