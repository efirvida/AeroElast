"""L5 two-way T53 (odd/tasks/l5-two-way.md T53; S5 S15 S16, S8 as a constraint): pure helpers of the W3 (0.95 R twist) diagnosis.

Every rule here is written in ``logs/l5_twoway/t53/README.md`` Part A before any number of the task was computed; tests: ``tools/tests/test_l5tw_t53_core.py``.  Numpy only (``twist_p1`` and ``l5tw_t41_twist_table``
are imported for the rotation algebra and the residual chain, which exist and are not re-implemented).  Angles in degrees, MESH sense (nose-down negative) unless the name says otherwise.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t41_twist_table as T41  # noqa: E402
import twist_p1 as TP  # noqa: E402

TOL_F2_DEG = 0.04  # user's pre-set: a read is INSIDE BeamDyn F2 iff |read - F2| <= 0.04 deg
S5_TOL_PCT = 5.0  # S5 / thesis plan step 5
MESH_BAND_PCT = 1.0  # S6: |q(N) - q(N30)| <= 1 %
NL_MIN_DEG = 0.4  # user's pre-set: the nonlinearity term is a model difference iff |nl - lin| >= 0.4 deg with the sign of the term
SHARE_LOW, SHARE_HIGH = 0.25, 0.75  # M1
ORDER_QUADRATIC, ORDER_CUBIC = (0.7, 1.3), (1.7, 2.3)  # M2
GROUP_NAMED_SHARE, INTERACTION_SHARE = 0.7, 0.5  # M3
GROUPS = {
    "flap": (1,),
    "edge": (2,),
    "rest": (3, 4, 5, 6),
}  # BeamDyn load-row columns after ``eta``: Fx Fy Fz Mx My Mz -> columns 1..6


def station_value(ref_r, deg, r_station: float) -> tuple[float, int, int]:
    """Own-ring station read: linear between the two production strips bracketing ``r_station``; NaN when either has no read.  Returns ``(value, i_lo, i_hi)``."""
    r = np.asarray(ref_r, float)
    v = np.asarray(deg, float)
    if not (r[0] <= r_station <= r[-1]):
        raise ValueError(f"r = {r_station} outside the strips [{r[0]}, {r[-1]}]")
    hi = int(np.clip(np.searchsorted(r, r_station, side="left"), 1, len(r) - 1))
    lo = hi - 1
    if not (np.isfinite(v[lo]) and np.isfinite(v[hi])):
        return float("nan"), lo, hi
    return float(np.interp(r_station, r[[lo, hi]], v[[lo, hi]])), lo, hi


def te_keep_mask(f, window) -> np.ndarray | None:
    """Nodes kept after removing the TE panel: chord fraction ``f`` (0 trailing edge) at or ahead of the trailing outer web junction ``window[3]`` (``l5tw_t33_twist_diag.junction_window``); ``None`` without a window."""
    if window is None:
        return None
    return np.asarray(f, float) >= window[3] - 1e-9


def inside_f2(read: float, ref: float, tol: float = TOL_F2_DEG) -> dict:
    """INSIDE iff ``|read - ref| <= tol`` (``l5tw_t41_twist_table.verdict``); a NaN read is never inside."""
    if not math.isfinite(read):
        return {"D": float("nan"), "pct_of_ref": float("nan"), "tolerance": tol, "inside": False}
    return T41.verdict(read, ref, tol)


def h3a_confirmed(insides) -> bool:
    """H-W3a is confirmed for a read variant iff it is INSIDE at every field / mesh (and at least one was judged)."""
    insides = list(insides)
    return bool(insides) and all(insides)


def s5_error_pct(value: float, ref: float) -> float:
    """S5 relative error in % with the sign convention of the stored verdict tables: ``100 (value - ref) / ref`` (both nose-down negative: a larger magnitude is positive)."""
    return 100.0 * (float(value) - float(ref)) / float(ref)


def s5_verdict(err_pct: float, tol_pct: float = S5_TOL_PCT) -> str:
    """``PASS`` iff ``|error| <= tol``, ``RED`` otherwise, ``NOT READ`` for a NaN."""
    if not math.isfinite(err_pct):
        return "NOT READ"
    return "PASS" if abs(err_pct) <= tol_pct else "RED"


def mesh_band_inside(a: float, b: float, ref: float) -> bool:
    """S6 form: ``|a - b| <= 1 %`` of ``|ref|`` (a = N20 value, b = N30 value of the same read)."""
    return bool(abs(a - b) <= MESH_BAND_PCT / 100.0 * abs(ref))


def nl_reading(d_nl: float) -> dict:
    """The user's pre-set reading of ``D_nl`` = nl - lin at 0.95 R (RDzr, mesh sense): MODEL DIFFERENCE iff ``|D_nl| >= 0.4 deg`` with the sign of the term (nl more nose-down, ``D_nl < 0``); else unexplained, size reported."""
    ok = bool(d_nl <= -NL_MIN_DEG)
    return {"status": "model_difference" if ok else "unexplained", "size_deg": abs(float(d_nl))}


def rescaled_total(base, loaded, scale: float):
    """Total state at full load of a BeamDyn run at load ``scale``: ``base + (loaded - base) / scale`` (``l5tw_t5d_cross.bd_total``)."""
    if scale <= 0.0:
        raise ValueError("scale must be positive")
    base = np.asarray(base, float)
    return base + (np.asarray(loaded, float) - base) / scale


def definition_share(d_tangent: float, d_ref: float) -> float:
    """M1: ``D_nl(tangent) / D_nl(RDzr)``; NaN for a zero denominator."""
    return float("nan") if d_ref == 0.0 else float(d_tangent) / float(d_ref)


def share_class(s: float) -> str:
    """M1 classes: ``definition`` (s < 0.25), ``mixed`` (0.25 <= s <= 0.75), ``own_axis`` (s > 0.75)."""
    if not math.isfinite(s):
        return "not_defined"
    return "definition" if s < SHARE_LOW else "own_axis" if s > SHARE_HIGH else "mixed"


def order_exponent(scales, deltas) -> float:
    """M2: least-squares slope of ``log |D|`` against ``log scale`` over the points with a finite non-zero ``D``; NaN with fewer than two."""
    s = np.asarray(scales, float)
    d = np.asarray(deltas, float)
    ok = np.isfinite(d) & (d != 0.0) & (s > 0.0)
    if ok.sum() < 2 or len(np.unique(s[ok])) < 2:
        return float("nan")
    return float(np.polyfit(np.log(s[ok]), np.log(np.abs(d[ok])), 1)[0])


def order_class(n: float) -> str:
    """M2 classes: ``quadratic`` (n in [0.7, 1.3]: a quadratic-in-load response), ``cubic`` ([1.7, 2.3]), ``mixed`` otherwise."""
    if not math.isfinite(n):
        return "not_defined"
    if ORDER_QUADRATIC[0] <= n <= ORDER_QUADRATIC[1]:
        return "quadratic"
    if ORDER_CUBIC[0] <= n <= ORDER_CUBIC[1]:
        return "cubic"
    return "mixed"


def group_rows(rows, group: str) -> np.ndarray:
    """Copy of the BeamDyn load rows ``(eta, Fx, Fy, Fz, Mx, My, Mz)`` with every force / moment column outside ``group`` zeroed (``flap`` = Fx, ``edge`` = Fy, ``rest`` = Fz and the moments)."""
    if group not in GROUPS:
        raise ValueError(f"unknown load group {group!r}")
    rows = np.array(rows, float)
    keep = np.zeros(rows.shape[1], bool)
    keep[0] = True
    keep[list(GROUPS[group])] = True
    rows[:, ~keep] = 0.0
    return rows


COMPONENT_NAMES = {
    1: "Fx",
    2: "Fy",
    3: "Fz",
    4: "Mx",
    5: "My",
    6: "Mz",
}  # BeamDyn load-row columns (blade frame; x = flap direction, y = edge direction, z = span)


def component_rows(rows, columns) -> np.ndarray:
    """Copy of the BeamDyn load rows with only the force / moment columns in ``columns`` (1..6) kept (POST HOC of T53: the interaction matrix of the load components, README Part B)."""
    columns = sorted({int(c) for c in columns})
    if not columns or columns[0] < 1 or columns[-1] > 6:
        raise ValueError("columns must be a non-empty subset of 1..6")
    rows = np.array(rows, float)
    keep = np.zeros(rows.shape[1], bool)
    keep[0] = True
    keep[columns] = True
    rows[:, ~keep] = 0.0
    return rows


def interaction(d_pair: float, d_i: float, d_j: float) -> float:
    """Second-order interaction of two load components: ``D(i + j) - D(i) - D(j)`` (zero for a response additive in the loads)."""
    return float(d_pair) - float(d_i) - float(d_j)


def group_split(d_all: float, d_groups: dict) -> dict:
    """M3: shares of the groups in ``D_all``, the cross term ``D_all - sum(groups)``, the group carrying >= 70 % (or ``None``) and whether ``|cross| >= 50 % |D_all|`` (an interaction of load groups)."""
    total = float(sum(d_groups.values()))
    cross = float(d_all) - total
    if d_all == 0.0:
        return {
            "cross": cross,
            "shares": {k: float("nan") for k in d_groups},
            "named": None,
            "interaction": False,
        }
    shares = {k: float(v) / float(d_all) for k, v in d_groups.items()}
    named = next((k for k, s in shares.items() if s >= GROUP_NAMED_SHARE), None)
    return {
        "cross": cross,
        "shares": shares,
        "named": named,
        "interaction": bool(abs(cross) >= INTERACTION_SHARE * abs(d_all)),
    }


def build_height(z, delta, z_station: float, fractions=(0.5, 0.9)) -> dict:
    """M4: the first ``z`` at or below the station where ``|delta(z)|`` reaches each fraction of ``|delta(z_station)|`` (linear between samples); NaN for a zero value."""
    z = np.asarray(z, float)
    d = np.abs(np.asarray(delta, float))
    top = float(np.interp(z_station, z, d))
    out = {}
    for f in fractions:
        if top == 0.0:
            out[f] = float("nan")
            continue
        target = f * top
        sel = np.flatnonzero((d >= target) & (z <= z_station))
        if sel.size == 0:
            out[f] = float("nan")
            continue
        k = int(sel[0])
        out[f] = (
            float(z[0]) if k == 0 else float(np.interp(target, [d[k - 1], d[k]], [z[k - 1], z[k]]))
        )
    return out


def _check_wm(c, tangent=None) -> np.ndarray:
    c = np.asarray(c, float)
    if (
        c.ndim != 2
        or c.shape[1] != 3
        or (tangent is not None and np.asarray(tangent).shape != c.shape)
    ):
        raise ValueError("WM parameters and tangents must be (n, 3) arrays of the same shape")
    return c


def rdzr_deg(c) -> np.ndarray:
    """OpenFAST ``RDzr`` definition: ``4 atan(c_z / 4)`` of the z Wiener-Milenkovic component [deg]: rotation about the reference axis (``twist_p1.wm_z_angle``)."""
    c = _check_wm(c)
    return np.degrees(TP.wm_z_angle(c[:, 2]))


def tangent_twist_deg(c, tangent) -> np.ndarray:
    """Twist about the DEFORMED tangent of the swing-twist split (``twist_p1.swing_twist``, the P1 secondary definition) of the rotation with WM parameter ``c`` [deg]; ``tangent`` = undeformed tangents."""
    c = _check_wm(c, tangent)
    t = np.asarray(tangent, float)
    return np.degrees(
        [TP.swing_twist(TP.wm_to_matrix(ci), ti)[0] for ci, ti in zip(c, t, strict=True)]
    )
