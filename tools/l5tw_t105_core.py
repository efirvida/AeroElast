"""L5 two-way T105 (pre-set ``logs/l5_twoway/t105/README.md`` and ``README_addendum1.md``): the pure core of the canonical tapered-box arbiter.

A straight cantilever (L = 20 m) of a single-cell rectangular box (mid-line rectangle 1.0 x 0.4 m at the root; walls LE 0.060, TE 0.015, flanges 0.020 m; isotropic) whose whole
section (positions and thicknesses) scales about the reference axis with ``s(z) = 1 - z / 40`` (2:1 over 20 root chords), and its untapered twin.  This module holds:

* the geometry constants, the taper law and the graded rows (``dz`` proportional to ``s``);
* the section theory (thin wall: closed form of the cut-and-close solution and Bredt, optionally the T97 wall-network solver) -> ``c_sc0``, ``GJ0``;
* M3 (stepwise-prismatic beam: ``GJ w' = F (p - c_sc(z))``, no bend-twist coupling) and M4 (the taper correction derived in README section 2:
  ``GJ w' = F [p - c_sc(z) (1 + l s'/s)]`` with the force, ``GJ w' = -M (s'/s) c_sc(z)`` with the pure moment) and their window integrals;
* the estimators shared by the shell and the solid model (planar rigid twist of a section plane, window rotation increment, straight-line fit of the zero-twist position);
* the control and the decision rule of README section 5.
"""

from __future__ import annotations

import numpy as np

LENGTH = 20.0
TAPER_LEN = 40.0  # s(z) = 1 - z / TAPER_LEN: s(L) = 1/2
B_MID, A_MID = 1.0, 0.4  # mid-line rectangle: width (c, x) and height (h, y) at the root
T_LE, T_TE, T_FL = 0.060, 0.015, 0.020
E, NU = 70.0e9, 0.3
WINDOWS = {"a": (0.20, 0.35), "b": (0.40, 0.55), "c": (0.60, 0.75)}  # fractions of L
LEVELS = {
    "Z": {"n_z": 30, "shell": (5, 2), "solid": (2, 2, 2), "h_in": 0.150},  # addendum 2: coarser third level (not part of the verdict)  # addendum 1 section 2: rows, shell elements per wall (c, h), solid through-thickness elements (LE, TE, flanges), solid interior in-plane size [root units]
    "A": {"n_z": 60, "shell": (10, 4), "solid": (3, 2, 2), "h_in": 0.100},
    "B": {"n_z": 120, "shell": (20, 8), "solid": (4, 2, 3), "h_in": 0.050},
    "C": {"n_z": 180, "shell": (30, 12), "solid": (6, 3, 4), "h_in": 0.033},
}
P_POS = (-0.10, 0.0, 0.10)  # force positions at the tip [m]
FORCE, MOMENT = 1.0e4, 1.0e4


def scale(z, tapered: bool = True):
    """Section scale ``s(z)`` (1 for the twin)."""
    z = np.asarray(z, float)
    return 1.0 - z / TAPER_LEN if tapered else np.ones_like(z)


def dscale(tapered: bool = True) -> float:
    return -1.0 / TAPER_LEN if tapered else 0.0


def graded_rows(n_z: int, tapered: bool = True) -> np.ndarray:
    """Row coordinates ``z_0 .. z_n`` (n + 1 values): uniform in ``ln s`` (``dz`` proportional to ``s``) for the tapered beam, uniform for the twin."""
    if not tapered:
        return np.linspace(0.0, LENGTH, n_z + 1)
    s_tip = 1.0 - LENGTH / TAPER_LEN
    s = np.exp(np.log(s_tip) * np.arange(n_z + 1) / n_z)
    return TAPER_LEN * (1.0 - s)


# ---------------------------------------------------------------------------------------------------------------- section theory
def section_theory(use_network: bool = False) -> dict:
    """``c_sc0`` (m, from the centre of the mid-line rectangle, force along +y) and ``GJ0`` of the root section: closed form (``use_network=False``) or the T97 network solver."""
    G = E / (2.0 * (1.0 + NU))
    b, a = B_MID, A_MID
    ds = 2.0 * b / T_FL + a / T_LE + a / T_TE
    gj = 4.0 * (b * a) ** 2 * G / ds
    if not use_network:
        q0 = -a * b * (b + T_FL * a / T_TE) / (2.0 * (2.0 * b / T_FL + a / T_TE + a / T_LE))
        m = a * b * (2.0 * q0 + T_FL * a * b / 2.0) + a**3 * b * (T_TE - T_LE) / 24.0
        phi = a**2 * b * T_FL / 2.0 + a**3 * (T_LE + T_TE) / 12.0
        return {"c_sc0": float(m / phi), "GJ0": float(gj)}
    import l5tw_t97_shear_centre as SC

    pts = [(-b / 2, -a / 2), (b / 2, -a / 2), (b / 2, a / 2), (-b / 2, a / 2), (-b / 2, -a / 2)]
    ts = [T_FL, T_TE, T_FL, T_LE]
    br = [SC.polyline_branch([pts[i], pts[i + 1]], [E * ts[i]], [G * ts[i]], 200, i, (i + 1) % 4) for i in range(4)]
    sol = SC.solve(SC.Network(4, br))
    return {"c_sc0": float(sol.c_sc), "GJ0": float(gj), "checks": sol.checks}


# ---------------------------------------------------------------------------------------------------------------- M3 / M4
def p0_m3(z, c_sc0: float, tapered: bool = True):
    """Zero-twist force position of the stepwise-prismatic beam: the shear centre of the local section."""
    return c_sc0 * scale(z, tapered)


def p0_m4(z, c_sc0: float, tapered: bool = True):
    """M4: ``c_sc (1 + l s'/s)`` with ``l = L - z``; for the homothetic taper this is ``c_sc0 s(L)`` (the shear centre of the tip section) at every z."""
    z = np.asarray(z, float)
    s = scale(z, tapered)
    return c_sc0 * (s + (LENGTH - z) * dscale(tapered))


def window_predictions(c_sc0: float, gj0: float, tapered: bool = True, n: int = 4001) -> dict:
    """Per window: ``p0_m3``, ``p0_m4`` (zero of the window's rotation increment under the tip force), ``slope`` = d(dphi)/dp per N (M3 = M4), ``dphiM_m3`` (0) and ``dphiM_m4`` per N m."""
    out = {}
    sp_ = dscale(tapered)
    for k, (lo, hi) in WINDOWS.items():
        z = np.linspace(lo * LENGTH, hi * LENGTH, n)
        s = scale(z, tapered)
        w = 1.0 / (gj0 * s**4)
        c = c_sc0 * s
        out[k] = {"p0_m3": float(np.trapezoid(c * w, z) / np.trapezoid(w, z)), "p0_m4": float(np.trapezoid(p0_m4(z, c_sc0, tapered) * w, z) / np.trapezoid(w, z)),
                  "slope": float(np.trapezoid(w, z)), "dphiM_m3": 0.0, "dphiM_m4": float(np.trapezoid(-(sp_ / s) * c * w, z))}
    return out


# ---------------------------------------------------------------------------------------------------------------- estimators
def planar_twist(X, U) -> float:
    """Rotation about z of the rigid in-plane motion ``u = t + w z_hat x r`` that best fits the in-plane displacements of the nodes of ONE section plane (least squares)."""
    X, U = np.asarray(X, float), np.asarray(U, float)
    n = len(X)
    A = np.zeros((2 * n, 3))
    A[0::2, 0], A[1::2, 1] = 1.0, 1.0
    A[0::2, 2], A[1::2, 2] = -X[:, 1], X[:, 0]
    rhs = np.empty(2 * n)
    rhs[0::2], rhs[1::2] = U[:, 0], U[:, 1]
    return float(np.linalg.lstsq(A, rhs, rcond=None)[0][2])


def window_rotation(z, w, lo: float, hi: float) -> float:
    """``w(hi) - w(lo)`` with ``w`` linearly interpolated on the rows ``z``."""
    return float(np.interp(hi, z, w) - np.interp(lo, z, w))


def fit_p0(p, d) -> dict:
    """Straight line ``d = slope (p - p0)`` through the rotation increments of the force positions: ``p0``, ``slope`` and the largest residual."""
    p, d = np.asarray(p, float), np.asarray(d, float)
    slope, icpt = np.polyfit(p, d, 1)
    return {"p0": float(-icpt / slope), "slope": float(slope), "max_residual": float(np.abs(d - (slope * p + icpt)).max())}


# ---------------------------------------------------------------------------------------------------------------- control and decision
def control_ok(c: dict) -> dict:
    """README section 5 control on the untapered twin (``c``: ``p0_twin`` / ``slope_twin`` / ``dphiM_twin`` per model M1, M2, ``network_vs_closed`` relative)."""
    sec = section_theory()
    pr = window_predictions(sec["c_sc0"], sec["GJ0"])
    bred = 3.0 / sec["GJ0"]
    p1, p2 = c["p0_twin"]["M1"], c["p0_twin"]["M2"]
    checks = {
        "p0_within_15pct": all(abs(p - sec["c_sc0"]) <= 0.15 * abs(sec["c_sc0"]) for p in (p1, p2)),
        "p0_models_within_10pct": abs(p1 - p2) <= 0.10 * abs(sec["c_sc0"]),
        "slope_within_12pct": all(abs(c["slope_twin"][m] - bred) <= 0.12 * bred for m in ("M1", "M2")),
        "moment_twin_small": all(abs(c["dphiM_twin"][m]) <= 0.1 * abs(pr["b"]["dphiM_m4"]) for m in ("M1", "M2")),
        "network_vs_closed_1pct": abs(c["network_vs_closed"]) <= 0.01,
    }
    return {"ok": all(checks.values()), "checks": checks}


def _shell_like(R, dM, dM4) -> bool:
    R, dM = np.asarray(R, float), np.asarray(dM, float)
    return bool(np.all(np.abs(R - 0.5) <= 0.08) and np.all((dM / dM4 >= 0.70) & (dM / dM4 <= 1.30)))


def _beam_like(R, dM, R3, dM4) -> bool:
    R, dM = np.asarray(R, float), np.asarray(dM, float)
    return bool(np.sum(np.abs(R - R3) <= 0.08) >= 2 and np.sum(np.abs(dM) <= 0.3 * np.abs(dM4)) >= 2)


def decide(control: dict, R: dict, dM: dict, R3, dM4) -> dict:
    """SHELL RIGHT / BEAM RIGHT / NOT DECIDED (README section 5); ``R[model]`` = ``p0 / c_sc0(own twin)`` per window, ``dM[model]`` = moment-case increments per N m."""
    if not control["ok"]:
        return {"class": "NOT DECIDED", "reason": "control on the untapered twin failed: the comparison is void"}
    dM4 = np.asarray(dM4, float)
    s1, s2 = _shell_like(R["M1"], dM["M1"], dM4), _shell_like(R["M2"], dM["M2"], dM4)
    if s1 and s2:
        return {"class": "SHELL RIGHT", "reason": "M1 and M2 both reproduce the taper-corrected values"}
    if s2:
        return {"class": "NOT DECIDED", "reason": "M2 follows M4 but the shell (M1) does not: the shell is not declared right"}
    if _beam_like(R["M2"], dM["M2"], np.asarray(R3, float), dM4):
        return {"class": "BEAM RIGHT", "reason": "M2 follows the stepwise-prismatic beam" + ("" if _beam_like(R["M1"], dM["M1"], np.asarray(R3, float), dM4) else "; the shell (M1) disagrees with M2: flagged")}
    return {"class": "NOT DECIDED", "reason": "M2 follows neither the taper-corrected nor the prismatic prediction"}


def converged(R_fine, R_prev, tol: float = 0.03) -> bool:
    """README section 5: the ratios change by at most ``tol`` (absolute) between the two finest meshes."""
    return bool(np.max(np.abs(np.asarray(R_fine, float) - np.asarray(R_prev, float))) <= tol)
