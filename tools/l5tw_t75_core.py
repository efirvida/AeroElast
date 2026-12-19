"""L5 T75 (odd/tasks/l5-two-way.md S5 S11; README logs/l5_twoway/t75/README.md): the pure helpers of the cause diagnosis of E1 (tip edge), W1 (twist 0.6 R) and the inner term of D1 / D2.

Tested in ``tools/tests/test_l5tw_t75_core.py``.  The thresholds are the pre-set ones of README 0.3 / 0.4 (written before any number of this task).  The class rule of T68 (``l5tw_t68_span.row_verdict``, 0.8 / 0.5) is REUSED, not
re-implemented; :func:`statement` adds the "MIXED CAUSE, EVERY TERM MEASURED" form of README 0.4 on top of it.  Measurement only; nothing under ``src/`` is touched.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5d_core as C5D  # noqa: E402
import l5tw_t68_span as SP  # noqa: E402

SHARE_MECHANISM = SP.SHARE_MEASURED  # 0.8: a load group is "the mechanism" of a term at the T68 share
SCALING_RESIDUAL_FRACTION = 0.05  # G-N1
ADDITIVITY_PP = 0.2  # G-D2
CLOSURE_TOL_M = 0.003  # G-C1
STATEMENT_TOL = 1e-3  # README 0.4: the terms add up to the gap to this (m or deg)
DRIVEN_MIN, PART_MIN = 0.8, 0.2
SHARE_EPS = 1e-9
MARK = "DISTRIBUTED PROPERTIES"


# ------------------------------------------------------------------------------------------------------------
# loads
# ------------------------------------------------------------------------------------------------------------
def wrench_forces(x, r0, force, moment) -> np.ndarray:
    """The minimum-norm nodal forces ``f`` (n, 3) with ``sum f = force`` and ``sum (x_i - r0) x f_i = moment``: a pure force at ``r0`` (``moment`` = 0) or a pure moment (``force`` = 0).  Raises if the nodes cannot carry a wrench
    (rank of the 6 x 3n equilibrium matrix below 6, e.g. collinear nodes)."""
    x = np.asarray(x, float)
    d = x - np.asarray(r0, float)
    n = len(x)
    a = np.zeros((6, 3 * n))
    for i in range(n):
        a[0:3, 3 * i : 3 * i + 3] = np.eye(3)
        dx, dy, dz = d[i]
        a[3:6, 3 * i : 3 * i + 3] = np.array([[0.0, -dz, dy], [dz, 0.0, -dx], [-dy, dx, 0.0]])
    if np.linalg.matrix_rank(a) < 6:
        raise ValueError(f"the {n} nodes cannot carry a wrench: rank {np.linalg.matrix_rank(a)} < 6")
    b = np.concatenate([np.asarray(force, float), np.asarray(moment, float)])
    y = np.linalg.solve(a @ a.T, b)
    return (a.T @ y).reshape(n, 3)


def bd_to_mesh_vectors(v) -> np.ndarray:
    """BeamDyn blade-frame components (flap, edge, span) -> straight-blade mesh components: the inverse of ``l5tw_t5d_core.mesh_to_bd`` ``(x, y, z) -> (y, -x, z)``, i.e. ``(a, b, c) -> (-b, a, c)``."""
    v = np.asarray(v, float)
    return np.column_stack([-v[..., 1], v[..., 0], v[..., 2]])


def blade_to_rotor_vectors(v, precone_deg: float) -> np.ndarray:
    """Straight-blade-frame vectors (rows) -> coned rotor-frame components: the inverse of ``l5tw_t5d_core.to_blade_frame_vectors`` (``R^T`` is orthogonal)."""
    return np.asarray(v, float) @ C5D.cone_rotation(precone_deg).T


def component_fields(f_mesh) -> dict:
    """A nodal field of the straight blade frame split by BeamDyn axis: ``gx`` = BD x (flap, mesh y), ``gy`` = BD y (edge, mesh -x), ``gz`` = span.  The three add up to the field exactly and every node keeps its lever arm."""
    f = np.asarray(f_mesh, float)
    out = {k: np.zeros_like(f) for k in ("gx", "gy", "gz")}
    out["gx"][:, 1] = f[:, 1]
    out["gy"][:, 0] = f[:, 0]
    out["gz"][:, 2] = f[:, 2]
    return out


# ------------------------------------------------------------------------------------------------------------
# readings
# ------------------------------------------------------------------------------------------------------------
def lin0(lin_a: float, s_a: float, lin_b: float, s_b: float) -> float:
    """The zero-load limit of two linear-case totals at load scales ``s_a`` and ``s_b`` (the totals are ``a + s b``): ``(s_b lin_a - s_a lin_b) / (s_b - s_a)``."""
    return (s_b * lin_a - s_a * lin_b) / (s_b - s_a)


def scaling_fit(s, d) -> dict:
    """Least-squares ``d = b s + c s^2 + e s^3`` through the origin (``d(s)`` = the normalised nonlinear total minus the zero-load limit); ``max_residual`` is absolute."""
    s, d = np.asarray(s, float), np.asarray(d, float)
    a = np.column_stack([s, s**2, s**3])
    coef, *_ = np.linalg.lstsq(a, d, rcond=None)
    return {"b": float(coef[0]), "c": float(coef[1]), "e": float(coef[2]), "max_residual": float(np.max(np.abs(a @ coef - d))), "fitted": (a @ coef).tolist()}


def scaling_gate(s, d, expected_term_sign: float) -> dict:
    """G-N1: the polynomial fit leaves <= 5 % of ``|d(1)|`` and the stored term ``lin - nl = -d(1)`` has the expected sign."""
    s, d = np.asarray(s, float), np.asarray(d, float)
    i1 = np.flatnonzero(np.isclose(s, 1.0))
    if len(i1) != 1:
        raise ValueError("the load scale set must contain s = 1 exactly once (the stored nonlinear case)")
    d1 = float(d[i1[0]])
    fit = scaling_fit(s, d)
    residual_ok = bool(fit["max_residual"] <= SCALING_RESIDUAL_FRACTION * abs(d1))
    sign_ok = bool(np.sign(-d1) == np.sign(expected_term_sign))
    return {**fit, "d1": d1, "residual_limit": SCALING_RESIDUAL_FRACTION * abs(d1), "residual_ok": residual_ok, "sign_ok": sign_ok, "pass": bool(residual_ok and sign_ok),
            "odd_part": float(fit["b"] + fit["e"]), "even_part": float(fit["c"])}


def additivity(parts, whole, rel_limit: float) -> dict:
    """The parts add up to the whole: ``max |sum parts - whole| / max |whole|`` against ``rel_limit``."""
    whole = np.asarray(whole, float)
    total = np.zeros_like(whole)
    for p in parts:
        p = np.asarray(p, float)
        if p.shape != whole.shape:
            raise ValueError(f"shape {p.shape} against {whole.shape}")
        total = total + p
    rel = float(np.max(np.abs(total - whole)) / np.max(np.abs(whole)))
    return {"max_rel": rel, "limit": rel_limit, "pass": bool(rel <= rel_limit)}


def group_terms(shell: dict, bd: dict) -> dict:
    """The linear term (shell - BeamDyn) by load group, its total and the share of each group; ``mechanism`` = the group with share >= 0.8, else ``None``."""
    if set(shell) != set(bd):
        raise ValueError(f"the groups differ: {sorted(shell)} against {sorted(bd)}")
    terms = {k: float(shell[k] - bd[k]) for k in shell}
    total = float(sum(terms.values()))
    if abs(total) < 1e-300:
        return {"terms": terms, "total": total, "shares": {}, "mechanism": None}
    shares = {k: v / total for k, v in terms.items()}
    best = max(shares, key=lambda k: shares[k])
    return {"terms": terms, "total": total, "shares": shares, "mechanism": best if shares[best] >= SHARE_MECHANISM - SHARE_EPS else None}


def compliance_ratio(shell: float, beam: float) -> float:
    """The shell response over the BeamDyn response under the same load: above 1 the shell is the softer."""
    if beam == 0.0:
        raise ValueError("the beam response is zero")
    return float(shell / beam)


def driven_fraction(delta: float, gap: float) -> float:
    """The part of a gap moved by a perturbation: ``delta / gap``."""
    if gap == 0.0:
        raise ValueError("no gap")
    return float(delta / gap)


def driven_class(phi: float) -> str:
    """DRIVEN iff phi >= 0.8, PART iff 0.2 <= phi < 0.8, NOT otherwise (including the other sign)."""
    if phi >= DRIVEN_MIN - SHARE_EPS:
        return "DRIVEN"
    if phi >= PART_MIN - SHARE_EPS:
        return "PART"
    return "NOT"


# ------------------------------------------------------------------------------------------------------------
# the EI perturbation, the calibration, the hand calculation
# ------------------------------------------------------------------------------------------------------------
def scale_flap_stiffness(text: str, f: float, mode: str) -> str:
    """The BeamDyn blade text with the flap bending stiffness ``K[4, 4]`` (BD x = flap, rotation about y, row 5 of the 6 x 6) of every station multiplied by ``f``.  ``diag``: only that entry.  ``sym``: ``S K S`` with
    ``S = diag(1, 1, 1, 1, sqrt f, 1)`` (the row and the column by ``sqrt f``, the diagonal by ``f``).  Every untouched number keeps its original text; the mass blocks are not touched."""
    if mode not in ("diag", "sym"):
        raise ValueError(f"mode {mode!r}: expected 'diag' or 'sym'")
    if not f > 0.0:
        raise ValueError(f"factor {f}: must be positive")
    lines = text.split("\n")
    try:
        k0 = next(i for i, ln in enumerate(lines) if MARK in ln) + 1
    except StopIteration:
        raise ValueError(f"no '{MARK}' line in the blade text") from None
    root = float(np.sqrt(f))
    i = k0
    stations = 0
    while i < len(lines):
        if len(lines[i].split()) != 1:
            i += 1
            continue
        stations += 1
        for r in range(6):
            tok = lines[i + 1 + r].split()
            if len(tok) != 6:
                raise ValueError(f"line {i + 2 + r}: expected 6 numbers, found {len(tok)}")
            changed = False
            for c in range(6):
                if r == 4 and c == 4:
                    fac = f
                elif mode == "sym" and (r == 4 or c == 4):
                    fac = root
                else:
                    continue
                tok[c] = f"{float(tok[c]) * fac:.16e}"
                changed = True
            if changed:
                lines[i + 1 + r] = "\t " + " \t ".join(tok)
        i += 1 + 6 + 1 + 6 + 1
    if stations == 0:
        raise ValueError(f"no station block after '{MARK}'")
    return "\n".join(lines)


def calibrate(fn, target: float, f0: float, f1: float, rel_tol: float, max_iter: int) -> dict:
    """Secant iteration on ``fn(f) = target`` from ``f0`` and ``f1`` (G-F1).  ``converged`` is ``False`` (the last factor and value are still reported) if the relative error stays above ``rel_tol`` after ``max_iter`` evaluations
    or the secant is flat."""
    hist = []
    fa, fb = float(f0), float(f1)
    va, vb = float(fn(fa)), float(fn(fb))
    hist += [(fa, va), (fb, vb)]
    for _ in range(max_iter):
        if abs(vb / target - 1.0) <= rel_tol:
            return {"converged": True, "f": fb, "value": vb, "history": hist}
        if vb == va:
            break
        fc = fb - (vb - target) * (fb - fa) / (vb - va)
        fa, va = fb, vb
        fb = fc
        vb = float(fn(fb))
        hist.append((fb, vb))
    return {"converged": bool(abs(vb / target - 1.0) <= rel_tol), "f": fb, "value": vb, "history": hist}


def tip_compliance_integral(z, ei) -> float:
    """Euler-Bernoulli tip compliance of a cantilever of length ``z[-1]`` under a unit tip force: ``integral (L - z)^2 / EI dz`` (trapezoid)."""
    z, ei = np.asarray(z, float), np.asarray(ei, float)
    g = (z[-1] - z) ** 2 / ei
    return float(np.sum(0.5 * (g[1:] + g[:-1]) * np.diff(z)))


def ei_edge_schur(k6) -> float:
    """Edge bending stiffness (BD frame: rotation about x, ``K[3, 3]``) with the axial row eliminated, ``K44 - K34^2 / K33`` (the elastic-centre value of L3's ``ei_edge_ec`` up to the small K45 coupling)."""
    k6 = np.asarray(k6, float)
    return float(k6[3, 3] - k6[2, 3] ** 2 / k6[2, 2])


def ei_flap_schur(k6) -> float:
    """Flap bending stiffness (``K[4, 4]``) with the axial row eliminated, ``K55 - K35^2 / K33``."""
    k6 = np.asarray(k6, float)
    return float(k6[4, 4] - k6[2, 4] ** 2 / k6[2, 2])


# ------------------------------------------------------------------------------------------------------------
# E1 closure split and the statement forms
# ------------------------------------------------------------------------------------------------------------
def closure_split(bd_nl_ours: float, of_cfo: float, a_t52: float, p_t52: float, tol: float = CLOSURE_TOL_M) -> dict:
    """``BDnl(ours) - OF = (BDnl(ours) - A) + (A - P) + (P - OF)``: ``loads`` (our loads against AeroDyn's on the same BeamDyn; ``A`` = BeamDyn nonlinear static under AeroDyn's mean loads), ``closure`` (that static state against
    OpenFAST's own BeamDyn profile ``P``, T52's ``t3``) and ``reference_mismatch`` (T52's OpenFAST run against T68's ``carrier_fo``).  G-C1: ``|P - OF| <= tol``."""
    return {"loads": float(bd_nl_ours - a_t52), "closure": float(a_t52 - p_t52), "reference_mismatch": float(p_t52 - of_cfo), "gate_pass": bool(abs(p_t52 - of_cfo) <= tol), "tol": tol}


def statement(terms: dict, gap: float, gates_ok: bool, tol: float = STATEMENT_TOL) -> dict:
    """README 0.4: CAUSE MEASURED (T68's rule, gates passed, one term >= 0.8 of the gap), MIXED CAUSE, EVERY TERM MEASURED (gates passed, the terms add up to the gap within ``tol``, no term at 0.8), else UNKNOWN.
    The class of T68 (``row_verdict``) is computed by the reused function; a non-finite term or a zero gap raises there."""
    v = SP.row_verdict(terms, gap, gates_ok)
    shares = v["shares"]
    resid = float(sum(terms.values()) - gap)
    base = {"shares": shares, "sum_minus_gap": resid, "t68_class": v["class"], "overshoot": v["overshoot"]}
    if not gates_ok:
        return {"form": "UNKNOWN", "reason": "a gate of the decomposition failed", **base}
    if abs(resid) > tol:
        return {"form": "UNKNOWN", "reason": f"the terms miss the gap by {resid:+.4g} (limit {tol})", **base}
    if v["class"] == "CAUSE MEASURED":
        return {"form": "CAUSE MEASURED", "term": v["term"], "share": v["share"], **base}
    return {"form": "MIXED CAUSE, EVERY TERM MEASURED", "carriers": [k for k, s in shares.items() if s > 0.0], "compensations": [k for k, s in shares.items() if s <= 0.0], **base}


# ------------------------------------------------------------------------------------------------------------
# D-M2 and D-M1
# ------------------------------------------------------------------------------------------------------------
def thrust_follow(fx, s, cone_deg: float, slope, lam: float, blades: int = 3) -> float:
    """Rotor thrust ``blades sum Fx w cos(lam phi - gamma)`` from the node loads normal to the blade: ``gamma`` = the precone (upwind, ``cone_deg``), ``phi`` = the flap slope of the deformed blade (downwind positive), ``lam`` = 0 the
    reference projection of T68's B4 (``cos gamma``), 1 the projection with the deformed blade's net angle."""
    w = SP.trapezoid_weights(s)
    ang = lam * np.asarray(slope, float) - np.radians(cone_deg)
    return float(blades * np.sum(np.asarray(fx, float) * w * np.cos(ang)))


def telescoping(d_v5_fixed: float, d_v5_follow: float, q0: float) -> dict:
    """The residual ``D(V5, lambda = 0) - q0`` split exactly into the load-direction convention ``D(V5, 0) - D(V5, 1)`` and the residual of the matched convention ``D(V5, 1) - q0``."""
    return {"total": float(d_v5_fixed - q0), "convention": float(d_v5_fixed - d_v5_follow), "matched_residual": float(d_v5_follow - q0)}


def five_switch_additivity(d: dict) -> dict:
    """G-D2: the joint effect of the four deformation switches (twist, flap, edge, axial lever) and the load direction against the sum of the single effects.  ``d[(variant, lambda)]`` holds ``fed`` (and ``axial``) values; variants
    ``V0`` (ours), ``V1`` / ``V2`` / ``V3`` (twist / flap / edge replaced), ``V5`` (all three); the axial lever is the ``axial`` value of the same evaluation."""
    base = d[("V0", 0)]["fed"]
    singles = {"twist": d[("V1", 0)]["fed"] - base, "flap": d[("V2", 0)]["fed"] - base, "edge": d[("V3", 0)]["fed"] - base, "axial": d[("V0", 0)]["axial"] - base, "direction": d[("V0", 1)]["fed"] - base}
    total = d[("V5", 1)]["axial"] - base
    resid = float(total - sum(singles.values()))
    return {"total": float(total), "singles": {k: float(v) for k, v in singles.items()}, "residual": resid, "limit": ADDITIVITY_PP, "pass": bool(abs(resid) <= ADDITIVITY_PP)}


def leave_one_out(d: dict, lam: int) -> dict:
    """The effect of each channel at OpenFAST's deformation: ``D(V5) - D(V5 without the channel)`` (twist, flap, edge) and the axial lever ``axial - fed`` of V5, all at the load direction ``lam``."""
    v5 = d[("V5", lam)]
    return {"twist": v5["fed"] - d[("V5-T", lam)]["fed"], "flap": v5["fed"] - d[("V5-F", lam)]["fed"], "edge": v5["fed"] - d[("V5-E", lam)]["fed"], "axial": v5["axial"] - v5["fed"]}
