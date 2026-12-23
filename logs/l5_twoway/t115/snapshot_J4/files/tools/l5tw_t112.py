"""L5 two-way T112 (odd/tasks/l5-two-way.md S5 S6 S12; pre-set ``logs/l5_twoway/t112/README.md``, sha256 in ``preset_sha256.txt``, amendments in its section 7): C1-R, the NET taper-type coupling A_K(r) of the
production free shell blade, N20 and N30, K only, box_skin read, the shell's own prism c_sc / h_sc / GJ.

    A_K(r) = [theta_box(z_r) - theta_box(z(eta 0.25))] - (180 / pi) integral_{z(0.25)}^{z_r} T_ext(z) / GJ_prism(z) dz           [deg; + = less nose-down, the sign of S]

``T_ext(z)`` = the torque about +z of the outboard (blade-frame z_i > z) load about the shear-centre line of the prisms (README section 5).  Pure parts first (tested in ``tools/tests/test_l5tw_t112.py``):
radii and stations, the size band and the W-row class functions (one class per value), the c_sc gate, the torque, the integral, the net coupling, the gates G-sc / G-mesh / G-T / G-box (replay).  Drivers::

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t112.py prism-one --eta 0.5 --n 20 --out <json>       # one free prism (T100's arrays + sweep, called, not copied)
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t112.py shell --n 20|30 --op K|Keff --out <json>      # the shell blade under the production field (T98 ``Context``)
    scripts/aeroenv.sh python tools/l5tw_t112.py gbox --out <json>                                                    # G-box replay on the stored T105 box
    scripts/aeroenv.sh python tools/l5tw_t112.py read --out logs/l5_twoway/t112                                      # gates, A_K, bands, tables

Existing tools are imported, never edited.  Every driver checks the README hash (exit 3 on a mismatch).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
from typing import Callable

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
T112 = REPO / "logs/l5_twoway/t112"
SRC_YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
BLADE_0R = REPO / "logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat"
MEANS = {20: REPO / "logs/l5_twoway/t64/long/means.npz", 30: REPO / "logs/l5_twoway/t69/long/means.npz"}
BOX_C = REPO / "logs/l5_twoway/t105/shell_C_taper.json"
T105_REPORT = REPO / "logs/l5_twoway/t105/report.json"
T98_SHELL_A = REPO / "logs/l5_twoway/t98/shell_A.json"
T100_BLADE_K = REPO / "logs/l5_twoway/t100/blade_K.json"

HUB, R_ROTOR, L_BLADE, CONE = 3.97, 120.97, 117.0, -4.0
RADII = (0.6, 0.8, 0.95)
RADII_READ = (0.5, 0.6, 0.8, 0.95)  # addendum 3: 0.5 R is the start of the reconciliation segment
ETA0 = 0.25
ETAS = [0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.76, 0.80, 0.90, 0.95]  # README line 2 with 0.75 -> 0.76 (addendum 2, A18)
PRISM_NS = (14, 20, 30)
# README section 1 lines 5 - 8 (single-valued; edges from stored numbers)
REPLICATION = (0.165, 0.305)
BAND_HIGH = 0.39
RANGE_CHECK = (0.0, 0.65)
MESH_TOL = 0.05
W_ROWS = {"W1": {"T": 0.2864, "U": 0.3314}, "W2": {"T": 0.3674, "U": 0.6250}, "W3": {"T": 0.3734, "U": 0.7762}}
FRAGILE_W3 = 0.287  # L230 (a): the lower end of the fragile attribution of W3 (its upper end is T of the row)
DIST = {0.6: -0.0904, 0.8: -0.2615, 0.95: -0.4487}  # [R101:13-15], box(free) - box(rigid)
L0_RANGE_06 = (0.004, 0.030)  # [R102], measured at 0.5 - 0.6 R only
G_K = {0.6: 0.2346, 0.8: 0.2743, 0.95: 0.1908}  # [R101:21], the stored K-only gap
S_SLAB, S_BOX = 0.3175, 0.2671


# ---------------------------------------------------------------------------------------------------------------- radii and stations
def z_of_frac(frac: float) -> float:
    """Blade-axis height [m] of the reading radius ``frac`` r/R (``x R - hub``, T100 / T101)."""
    return frac * R_ROTOR - HUB


def z_of_eta(eta: float) -> float:
    return eta * L_BLADE


def eta_of_frac(frac: float) -> float:
    return z_of_frac(frac) / L_BLADE


def stations_for(eta_r: float, etas: list[float] | None = None) -> list[float]:
    """The prism stations an integral up to ``eta_r`` uses: from eta 0.25 up to the first station at or beyond ``eta_r`` (A10).  ``etas``: another station list (T113), default ``ETAS``."""
    out = []
    for e in ETAS if etas is None else etas:
        out.append(e)
        if e >= eta_r - 1e-12:
            break
    return out


# ---------------------------------------------------------------------------------------------------------------- bands and classes (README section 1 lines 5, 7, 8)
def size_band(a: float) -> str:
    """BELOW A < 0.165; LOW 0.165 <= A <= 0.305; BETWEEN 0.305 < A < 0.39; HIGH A >= 0.39."""
    if a < REPLICATION[0]:
        return "BELOW"
    if a <= REPLICATION[1]:
        return "LOW"
    return "BETWEEN" if a < BAND_HIGH else "HIGH"


def replication(a: float) -> str:
    """P-2 (a fit, A2): A_K(0.6 R) in [0.165, 0.305]."""
    return "REPLICATED" if REPLICATION[0] <= a <= REPLICATION[1] else "NOT REPLICATED"


def in_range_check(a: float) -> bool:
    return RANGE_CHECK[0] <= a <= RANGE_CHECK[1]


def closure_ratio(a: float, g_k: float) -> float:
    return a / g_k


def wrow_class(row: str, a_p: float) -> dict:
    """CONTRADICTED A_P < 0.5 T; PARTLY 0.5 T <= A_P < T; EXPLAINED T <= A_P <= U; OVERSHOOT A_P > U (T = P_rest - eps, U = P_rest + eps); ``fragile`` for W3 with 0.287 <= A_P < T (L230 (a))."""
    t, u = W_ROWS[row]["T"], W_ROWS[row]["U"]
    cls = "CONTRADICTED" if a_p < 0.5 * t else "PARTLY" if a_p < t else "EXPLAINED" if a_p <= u else "OVERSHOOT"
    return {"class": cls, "fragile": bool(row == "W3" and FRAGILE_W3 <= a_p < t)}


# ---------------------------------------------------------------------------------------------------------------- the c_sc gate (README section 1 line 4)
def csc_tolerance(eta: float) -> float:
    """0.003 m at eta <= 0.65, 0.002 m at eta >= 0.70."""
    return 0.003 if eta <= 0.65 + 1e-9 else 0.002


def csc_gate(deltas: dict) -> dict:
    """``deltas``: eta -> c_sc(N20 prism) - c_sc(N14 prism) [m].  Passes iff there is evidence and every ``|delta|`` is within the tolerance of its station (a NaN fails)."""
    per = {e: {"delta": d, "tol": csc_tolerance(e), "ok": bool(np.isfinite(d) and abs(d) <= csc_tolerance(e) + 1e-12)} for e, d in sorted(deltas.items())}
    failed = [e for e, v in per.items() if not v["ok"]]
    return {"pass": bool(per) and not failed, "failed": failed, "per_station": per}


def integrate_twist_deg(z, t, gj, z0: float, z1: float) -> float:
    """``deg(integral_{z0}^{z1} t / gj dz)``, trapezoid on the grid ``z`` with the end points interpolated."""
    if z1 <= z0:
        return 0.0
    z = np.asarray(z, float)
    f = np.asarray(t, float) / np.asarray(gj, float)
    zz = np.concatenate([[z0], z[(z > z0) & (z < z1)], [z1]])
    return float(np.degrees(np.trapezoid(np.interp(zz, z, f), zz)))


def csc_twist_error_deg(z, v, gj, delta: float, z0: float, z1: float) -> float:
    """The twist error [deg] of a constant c_sc offset ``delta``: ``deg(integral |V| delta / GJ dz)`` (STUDY 9.2 C-3)."""
    return integrate_twist_deg(z, np.abs(np.asarray(v, float)) * abs(delta), gj, z0, z1)


def csc_profile_error_deg(z, v, gj, deltas: dict, z0: float, z1: float) -> float:
    """INFORMATION, not the gate: the twist error [deg] of the measured c_sc differences ``deltas`` (eta -> N20 - N14), ``|delta|`` linear in eta between stations: ``deg(integral |V| |delta(z)| / GJ dz)``."""
    etas = sorted(deltas)
    z = np.asarray(z, float)
    d = np.interp(z / L_BLADE, etas, [abs(deltas[e]) for e in etas])
    return integrate_twist_deg(z, np.abs(np.asarray(v, float)) * d, gj, z0, z1)


def _stored_loads_blade(n: int = 20):
    import l5tw_t5d_core as C5

    mz = np.load(MEANS[n])
    return C5.to_blade_frame_points(mz["X"], CONE, (0.0, 0.0, -HUB)), C5.to_blade_frame_vectors(mz["F"], CONE)


def csc_error_on_stored_loads(delta: float, fracs=RADII, n: int = 20) -> dict:
    """``{frac: error [deg]}`` of a constant offset ``delta`` on the stored production loads of mesh ``n`` with GJ = K66 of the 0R table (the arithmetic of STUDY 9.2 C-3)."""
    import l5tw_t102_arith as A102

    Xb, Fb = _stored_loads_blade(n)
    tb = A102.table_0r(BLADE_0R)
    order = np.argsort(Xb[:, 2])
    zs, fy = Xb[order, 2], Fb[order, 1]
    z = np.arange(z_of_eta(ETA0), z_of_frac(max(fracs)) + 0.05, 0.1)
    suffix = np.concatenate([np.cumsum(fy[::-1])[::-1], [0.0]])
    v = suffix[np.searchsorted(zs, z, side="right")]
    gj = np.interp(z, tb["z"], tb["gj"])
    return {f: csc_twist_error_deg(z, v, gj, delta, z_of_eta(ETA0), z_of_frac(f)) for f in fracs}


# ---------------------------------------------------------------------------------------------------------------- frames and the torque
@dataclass
class Axis:
    """The reference axis and the structural twist of the blade as functions of eta: ``ref_xy(eta)`` (mesher frame), ``twist_deg(eta)`` and ``slope_xy(eta)`` = (s_x, s_y) = d(x_ref, y_ref) / dz, the slope of the
    tangent of the prebent axis (addendum 3, A19; ``None`` for a straight axis)."""

    ref_xy: Callable[[float], np.ndarray]
    twist_deg: Callable[[float], float]
    slope_xy: Callable[[float], np.ndarray] | None = None


def yaml_axis(path: Path = SRC_YAML) -> Axis:
    """PCHIP of the yaml reference axis and twist, the kinds ``l5tw_t100_core.constant_section_source`` evaluates; ``reference_xy`` maps windIO (x, y) to the mesher's (-y, x); the slopes are the PCHIP
    derivatives with respect to the yaml's own z (linear in eta, 0 - 117 m)."""
    import yaml
    from scipy.interpolate import PchipInterpolator

    blade = yaml.load(Path(path).read_bytes(), Loader=yaml.Loader)["components"]["blade"]
    ax, tw = blade["reference_axis"], blade["outer_shape"]["twist"]
    px, py, pz = (PchipInterpolator(ax[c]["grid"], ax[c]["values"]) for c in "xyz")
    pt = PchipInterpolator(tw["grid"], tw["values"])
    slope = lambda eta: np.array([-float(py.derivative()(eta)) / float(pz.derivative()(eta)), float(px.derivative()(eta)) / float(pz.derivative()(eta))])  # noqa: E731
    return Axis(lambda eta: np.array([-float(py(eta)), float(px(eta))]), lambda eta: float(pt(eta)), slope)


def sc_point(ref_xy, twist_deg: float, c_sc: float, h_sc: float) -> np.ndarray:
    """The shear-centre point in the mesher's plane: ``ref + c_sc c_hat + h_sc h_hat`` with the axes of ``l5tw_t100_core.axes_from_twist``."""
    import l5tw_t100_core as C100

    c_hat, h_hat = C100.axes_from_twist(twist_deg)
    return np.asarray(ref_xy, float) + c_sc * c_hat[:2] + h_sc * h_hat[:2]


def ext_torque(X, F, z_cuts, sc_xy, slope_xy=None) -> np.ndarray:
    """``T_ext`` at every cut (strict ``z_i > cut``).  Without ``slope_xy``: the torque about +z of the outboard load about the point ``sc_xy[k]`` of cut ``k``,
    ``sum [(x_i - x_sc) F_y,i - (y_i - y_sc) F_x,i]`` (the old, M_z-only frame, ``torque_frame="z"``).  With ``slope_xy`` (n, 2) = (s_x, s_y) of the reference axis at the cuts: the torsion about the tangent
    ``t = (s_x, s_y, 1) / norm``, ``M . t`` with ``M = sum (r_i - p) x F_i``, ``p = (x_sc, y_sc, cut)`` (addendum 3, A19): ``(M_z + s_x M_x + s_y M_y) / norm``."""
    X, F = np.asarray(X, float), np.asarray(F, float)
    cuts, sc = np.asarray(z_cuts, float), np.asarray(sc_xy, float)
    o = np.argsort(X[:, 2])
    x, y, zn = X[o, 0], X[o, 1], X[o, 2]
    fx, fy, fz = F[o, 0], F[o, 1], F[o, 2]

    def suffix(a):
        return np.concatenate([np.cumsum(a[::-1])[::-1], [0.0]])

    k = np.searchsorted(zn, cuts, side="right")
    s_fx, s_fy = suffix(fx)[k], suffix(fy)[k]
    m_z = suffix(x * fy - y * fx)[k] - sc[:, 0] * s_fy + sc[:, 1] * s_fx
    if slope_xy is None:
        return m_z
    s = np.asarray(slope_xy, float)
    s_fz = suffix(fz)[k]
    m_x = (suffix(y * fz)[k] - sc[:, 1] * s_fz) - (suffix(zn * fy)[k] - cuts * s_fy)
    m_y = (suffix(zn * fx)[k] - cuts * s_fx) - (suffix(x * fz)[k] - sc[:, 0] * s_fz)
    return (m_z + s[:, 0] * m_x + s[:, 1] * m_y) / np.sqrt(1.0 + s[:, 0] ** 2 + s[:, 1] ** 2)


def net_coupling_deg(theta0: float, theta1: float, z, t, gj, z0: float, z1: float) -> float:
    """``(theta1 - theta0) - deg(integral t / gj dz)`` [deg]: the measured increment minus the prismatic one (the thetas in deg)."""
    return float((theta1 - theta0) - integrate_twist_deg(z, t, gj, z0, z1))


def theta_at_z(ref_r, deg, z: float) -> float:
    """``box_strip_deg`` between the production strips at the height ``z`` (strip radius - hub; T98's ``station_value``)."""
    from l5tw_t53_core import station_value

    return station_value(ref_r, deg, z + HUB)[0]


TORQUE_FRAMES = ("tangent", "z")


def torsion_from_read_rad(read_rad: float, s_x: float, s_y: float, ux_p: float, uy_p: float, arclength: bool = True) -> float:
    """The torsion tau about the tangent from the production read (the span component of the rigid rotation vector, addendum 3 A20): ``tau = N read + (s_y u_x' - s_x u_y') / N`` with ``N = sqrt(1 + s^2)`` and
    ``u' = d u / d z`` the slope of the centroid line: the beam kinematics ``theta = tau t + t x d u / d s`` has ``d u / d s = u' / N`` (T115, the verifier's advisory of T113).  ``arclength=False`` is the form
    of T112 / T113, without that factor (``tau = N read + s_y u_x' - s_x u_y'``), kept so that the committed results stay recomputable."""
    n = float(np.sqrt(1.0 + s_x**2 + s_y**2))
    corr = s_y * ux_p - s_x * uy_p
    return float(n * read_rad + (corr / n if arclength else corr))


def a_k_at_radius(frac: float, ref_r, theta_deg, X, F, prisms: dict, axis: Axis, dz: float = 0.1, torque_frame: str = "tangent", etas: list[float] | None = None) -> dict:
    """A_K at the radius ``frac`` r/R (README section 5).  ``prisms``: eta -> ``{c_sc, h_sc, GJ}``; ``X``, ``F`` the blade-frame loaded nodes; ``theta_deg`` the ``box_strip_deg`` at ``ref_r``.
    ``torque_frame``: ``"tangent"`` (addendum 3 A19, the default) or ``"z"`` (the committed M_z-only quantity of RESULT.md, kept reproducible)."""
    if torque_frame not in TORQUE_FRAMES:
        raise ValueError(f"torque_frame {torque_frame!r} not in {TORQUE_FRAMES}")
    if torque_frame == "tangent" and axis.slope_xy is None:
        raise ValueError("the tangent torque needs the slope of the reference axis (Axis.slope_xy)")
    st = stations_for(eta_of_frac(frac), etas)
    z0, zr = z_of_eta(ETA0), z_of_frac(frac)
    z = np.unique(np.append(np.arange(z0, zr, dz), zr))
    eta_z = z / L_BLADE
    interp = lambda key: np.interp(eta_z, st, [prisms[e][key] for e in st])  # noqa: E731
    c, h = interp("c_sc"), interp("h_sc")
    gj = np.exp(np.interp(eta_z, st, [math.log(prisms[e]["GJ"]) for e in st]))
    th0, thr = theta_at_z(ref_r, theta_deg, z0), theta_at_z(ref_r, theta_deg, zr)
    out: dict = {"frac": frac, "stations": st, "theta_0": th0, "theta_r": thr, "torque_frame": torque_frame}
    for tag, hs in (("", h), ("_h_sc_zero", np.zeros_like(h))):
        sc = np.array([sc_point(axis.ref_xy(e), axis.twist_deg(e), ci, hi) for e, ci, hi in zip(eta_z, c, hs, strict=True)])
        slope = np.array([axis.slope_xy(e) for e in eta_z]) if torque_frame == "tangent" else None
        t = ext_torque(X, F, z, sc, slope_xy=slope)
        out[f"A_K{tag}"] = net_coupling_deg(th0, thr, z, t, gj, z0, zr)
        if tag == "":
            out["integral_deg"] = integrate_twist_deg(z, t, gj, z0, zr)
            out["T_ext_z0_Nm"], out["T_ext_zr_Nm"] = float(t[0]), float(t[-1])
    return out


# ---------------------------------------------------------------------------------------------------------------- the gates on data
def mesh_gate(a20: float, a30: float, tol: float = MESH_TOL) -> dict:
    d = abs(a20 - a30)
    return {"dA": d, "tol": tol, "pass": bool(np.isfinite(d) and d <= tol + 1e-12)}


def sign_gate(t_mine, rates, gj: float) -> dict:
    """A5 (G-T): the least-squares slope of the measured rate on ``T_mine`` is positive; ``ratio`` = slope x GJ (reported, not gated)."""
    slope = float(np.polyfit(np.asarray(t_mine, float), np.asarray(rates, float), 1)[0])
    return {"pass": bool(slope > 0.0), "slope": slope, "ratio": slope * gj}


def prism_sign_gate(doc: dict, force: float = 1.0e3) -> dict:
    """G-T on one prism sweep file (T100 ``sweep`` json): the tip force of the c sweep (along h_hat at ref + p c_hat) and of the h sweep (along c_hat at ref + p h_hat), their torque about the prism's own
    (c_sc, h_sc) by ``ext_torque``, against the measured mid-window rates (primary read ``all``)."""
    cfg, res = doc["config"], doc["result"]
    c_hat, h_hat, ref = np.array(cfg["c_hat"])[:2], np.array(cfg["h_hat"])[:2], np.array(cfg["ref_xy"])
    sc = (ref + res["c_sc"] * c_hat + res["h_sc"] * h_hat)[None, :]
    out = {}
    for tag, pos, dirv, axis_v in (("c", res["positions_c"], h_hat, c_hat), ("h", res["positions_h"], c_hat, h_hat)):
        rates = doc["result"]["reads"]["all"][f"rates_{tag}"]
        t = [float(ext_torque(np.array([[*(ref + p * axis_v), 1.0]]), np.array([[*(force * dirv), 0.0]]), np.array([0.0]), sc)[0]) for p in pos]
        out[tag] = sign_gate(t, rates, res["GJ_torque"])
    return {"pass": bool(out["c"]["pass"] and out["h"]["pass"]), "ratio": out["c"]["ratio"], "ratio_h": out["h"]["ratio"], "c": out["c"], "h": out["h"]}


def g_box_replay(box_path: Path = BOX_C, report_path: Path = T105_REPORT) -> dict:
    """TOOL REPLAY (addendum 1 A1, renamed by addendum 3 A21: it is NOT a validation and cannot fail): the estimator ``net_coupling_deg`` with ``T_ext = 0`` on the stored M1 level-C moment case, over T105's M4
    prediction, reproduces the stored ``dphiM_over_m4[M1_C]`` to 1e-6 relative."""
    import l5tw_t105_core as C

    d = json.loads(Path(box_path).read_text())
    rep = json.loads(Path(report_path).read_text())
    z, w, m = np.asarray(d["z"], float), np.asarray(d["w"]["M"], float), float(d["moment"])
    sec = C.section_theory()
    pred = C.window_predictions(sec["c_sc0"], sec["GJ0"])
    ratio = []
    for k in "abc":
        lo, hi = C.WINDOWS[k][0] * C.LENGTH, C.WINDOWS[k][1] * C.LENGTH
        th0, th1 = np.degrees(np.interp([lo, hi], z, w))
        a = net_coupling_deg(th0, th1, z, np.zeros_like(z), np.ones_like(z), lo, hi)
        ratio.append(a / math.degrees(pred[k]["dphiM_m4"] * m))
    ref = rep["dphiM_over_m4"]["M1_C"]
    return {"ratio": ratio, "stored_ratio": ref, "pass": bool(np.allclose(ratio, ref, rtol=1e-6, atol=0.0)), "position_fraction_stored": rep["fraction_of_m4_shift"]["M1_C"],
            "pre_set_band": [0.80, 0.98], "windows": "a b c"}


BOX_TWIN = BOX_C.with_name("shell_C_twin.json")


def g_box_force(box_path: Path = BOX_C, twin_path: Path = BOX_TWIN, report_path: Path = T105_REPORT, sign: float = 1.0) -> dict:
    """G-box-F (addendum 3 A21): the tool's pipeline on the stored T105 M1 level-C box shells under the tip-force cases.  The twin gives the prism (``c_sc0`` = mean of the window zeros, ``GJ0`` = mean of window
    length / slope); the taper's prism is its homothetic scaling (``c_sc0 s``, ``GJ0 s^4``, ``s = 1 - z / 40``); per window ``A_win(p) = increment of the taper's planar twist - integral T_ext / GJ`` with
    ``T_ext`` = ``ext_torque`` of the tip force about the section's shear centre, averaged over the force positions p, against T105's closed-form M4 coupling ``F c_sc0 (L - z) / 40 / (GJ0 s^4)``.
    Pass: the fraction ``A_win / A_M4`` in [0.80, 0.98] in every window.  ``sign`` multiplies ``T_ext`` (the mutant of a wrong torque sign)."""
    import l5tw_t105_core as C

    taper = json.loads(Path(box_path).read_text())
    twin = json.loads(Path(twin_path).read_text())
    rep = json.loads(Path(report_path).read_text())
    L = C.LENGTH
    z, force = np.asarray(taper["z"], float), float(taper["force"])
    names = [f"F{p:+.2f}" for p in C.P_POS]

    def window(k):
        return C.WINDOWS[k][0] * L, C.WINDOWS[k][1] * L

    p0, gj = [], []
    for k in "abc":
        lo, hi = window(k)
        d = [C.window_rotation(np.asarray(twin["z"], float), np.asarray(twin["w"][nm], float), lo, hi) / float(twin["force"]) for nm in names]
        fit = C.fit_p0(C.P_POS, d)
        p0.append(fit["p0"])
        gj.append((hi - lo) / fit["slope"])
    c_sc0, gj0 = float(np.mean(p0)), float(np.mean(gj))
    frac, a_win, a_m4, spread = [], [], [], []
    for k in "abc":
        lo, hi = window(k)
        zg = np.linspace(lo, hi, 601)
        s = C.scale(zg)
        gjz = gj0 * s**4
        a_p = []
        for p, nm in zip(C.P_POS, names, strict=True):
            tq = sign * ext_torque(np.array([[p, 0.0, L]]), np.array([[0.0, force, 0.0]]), zg, np.column_stack([c_sc0 * s, np.zeros_like(zg)]))
            dw = math.degrees(C.window_rotation(z, np.asarray(taper["w"][nm], float), lo, hi))
            a_p.append(net_coupling_deg(0.0, dw, zg, tq, gjz, lo, hi))
        m4 = integrate_twist_deg(zg, force * c_sc0 * (L - zg) / 40.0, gjz, lo, hi)
        a_win.append(float(np.mean(a_p)))
        a_m4.append(m4)
        spread.append(float(np.max(np.abs(np.asarray(a_p) - np.mean(a_p)))))
        frac.append(a_win[-1] / m4)
    return {"fraction": frac, "A_win_deg": a_win, "A_M4_deg": a_m4, "spread_over_p": spread, "c_sc0": c_sc0, "GJ0": gj0, "pass": bool(all(0.80 <= f <= 0.98 for f in frac)),
            "stored_position_fraction": rep["fraction_of_m4_shift"]["M1_C"], "band": [0.80, 0.98], "sign": sign}


def tip_force_segment_net(doc: dict, zl: str, prisms: dict, axis: Axis, f1: float, f2: float, torque_frame: str) -> float:
    """Addendum 3 A22: T100's stored tip-force sweep ``doc["sweeps"][zl]`` (blade_K.json; K only, force along the section's h axis at ``p`` along c, rigid-slab read ``all``) through T112's arithmetic for the
    segment ``f1`` - ``f2`` r/R: mean over the positions of (measured increment - integral of the tip force's torque about the prisms' shear-centre line / GJ_prism) [deg]."""
    cfg, sw = doc["config"], doc["sweeps"][zl]
    fr = cfg["read_fracs"]
    chat, hhat, r0 = np.array(sw["c_hat"])[:2], np.array(sw["h_hat"])[:2], np.array(sw["r0_blade"])
    z1, z2 = z_of_frac(f1), z_of_frac(f2)
    zz = np.arange(z1, z2 + 1e-9, 0.05)
    eta = zz / L_BLADE
    st = stations_for(eta_of_frac(f2))
    cs, hs = (np.interp(eta, st, [prisms[e][k] for e in st]) for k in ("c_sc", "h_sc"))
    gj = np.exp(np.interp(eta, st, [math.log(prisms[e]["GJ"]) for e in st]))
    sc = np.array([sc_point(axis.ref_xy(e), axis.twist_deg(e), c, h) for e, c, h in zip(eta, cs, hs, strict=True)])
    slope = np.array([axis.slope_xy(e) for e in eta]) if torque_frame == "tangent" else None
    out = []
    for p, row in zip(cfg["positions"], sw["theta"]["all"], strict=True):
        pt = np.array([[*(r0[:2] + p * chat), r0[2]]])
        f = np.array([[*(cfg["force_N"] * hhat), 0.0]])
        tq = ext_torque(pt, f, zz, sc, slope_xy=slope)
        out.append(float(row[str(f2)]) - float(row[str(f1)]) - integrate_twist_deg(zz, tq, gj, z1, z2))
    assert fr  # the read fractions are part of the stored sweep
    return float(np.mean(out))


def flap_moment_ratio(X, F, doc: dict, zl: str, prisms: dict, f1: float, f2: float) -> float:
    """GJ-weighted mean flap (F_y) bending moment of the production loads over the segment divided by that of the stored tip force of the sweep ``zl``: the factor that scales the tip-force coupling to the
    production load (the coupling is assumed proportional to the flap moment: an assumption, addendum 3 A22)."""
    sw, cfg = doc["sweeps"][zl], doc["config"]
    zz = np.arange(z_of_frac(f1), z_of_frac(f2) + 1e-9, 0.1)
    st = stations_for(eta_of_frac(f2))
    w = 1.0 / np.exp(np.interp(zz / L_BLADE, st, [math.log(prisms[e]["GJ"]) for e in st]))
    X, F = np.asarray(X, float), np.asarray(F, float)
    o = np.argsort(X[:, 2])
    zs, fy = X[o, 2], F[o, 1]
    k = np.searchsorted(zs, zz, side="right")
    s0 = np.concatenate([np.cumsum(fy[::-1])[::-1], [0.0]])[k]
    s1 = np.concatenate([np.cumsum((fy * zs)[::-1])[::-1], [0.0]])[k]
    prod = np.abs(s1 - zz * s0)
    tip = np.abs(cfg["force_N"] * np.array(sw["h_hat"])[1] * (sw["r0_blade"][2] - zz))
    return float(np.sum(prod * w) / np.sum(tip * w))


def reconcile_segment(sh: dict, X, F, prisms: dict, axis: Axis, doc: dict, f1: float = 0.5, f2: float = 0.6) -> dict:
    """Addendum 3 A22 (information): per torque frame, the production segment A (``sh`` = the shell K json, box read; A_K(f2) - A_K(f1), the shared integral from eta 0.25 cancels) against the stored tip-force
    sweeps' segment net (per sweep ``zL100`` / ``zL85``) scaled by the flap-moment ratio."""
    out: dict = {"segment": [f1, f2]}
    for frame in TORQUE_FRAMES:
        a2 = a_k_at_radius(f2, sh["ref_r"], sh["box_strip_deg"], X, F, prisms, axis, torque_frame=frame)["A_K"]
        a1 = a_k_at_radius(f1, sh["ref_r"], sh["box_strip_deg"], X, F, prisms, axis, torque_frame=frame)["A_K"]
        row = {"production_segment_A": a2 - a1}
        for zl in doc["sweeps"]:
            raw = tip_force_segment_net(doc, zl, prisms, axis, f1, f2, frame)
            ratio = flap_moment_ratio(X, F, doc, zl, prisms, f1, f2)
            row[zl] = {"tip_force_net_deg": raw, "flap_moment_ratio": ratio, "scaled_to_production": raw * ratio}
        out[frame] = row
    return out


def edge_slopes(var_npz: Path, half_window_m: float = 3.0):
    """INFORMATION (addendum 3 A20): ``z -> (u_x', u_y')`` of the stored K-only aero field ``var_npz`` (T36 ``var_n<N>k.npz``: the coupling nodes' ``U``, rotor frame): the 0.5 m slab translations of the axis point
    (``l5tw_t5d_defs.ours_profiles``; BD flap = mesher y, BD edge = -mesher x) differentiated over +-``half_window_m``."""
    mz = np.load(var_npz)
    return edge_slopes_from_arrays(mz["X"], mz["U"], half_window_m)


def edge_slopes_from_arrays(X, U, half_window_m: float = 3.0):
    """``edge_slopes`` of the coupling nodes' coordinates ``X`` and translations ``U`` (rotor frame; the nodes with ``U = 0``, the clamped root, are left out as the file reader does).  T113 passes the coupling
    nodes of its own stored field."""
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_core as C5
    import l5tw_t5d_defs as D
    import twist_p1 as tp

    X, U = np.asarray(X, float), np.asarray(U, float)
    sup = np.linalg.norm(U, axis=1) > 0.0
    Xb = C5.to_blade_frame_points(X[sup], CONE, (0.0, 0.0, -HUB))
    Ub = C5.to_blade_frame_vectors(U[sup], CONE)
    kp = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    pr = D.ours_profiles(Xb, Ub, kp)
    z, ux, uy = pr["z"], -pr["edge"], pr["flap"]

    def at(zq):
        d = lambda u: (np.interp(zq + half_window_m, z, u) - np.interp(zq - half_window_m, z, u)) / (2.0 * half_window_m)  # noqa: E731
        return float(d(ux)), float(d(uy))

    return at


# ---------------------------------------------------------------------------------------------------------------- drivers
def check_preset() -> str:
    """The README and every ``README_addendum*`` must match their hashes (exit 3 otherwise); returns the README hash."""
    pairs = [(T112 / "README.md", T112 / "preset_sha256.txt")]
    pairs += [(p, T112 / f"addendum{p.stem.split('addendum')[-1]}_sha256.txt") for p in sorted(T112.glob("README_addendum*.md"))]
    for doc, h in pairs:
        if hashlib.sha256(doc.read_bytes()).hexdigest() != h.read_text().split()[0]:
            print(f"{doc.name} of T112 does not match its hash: refusing to run", file=sys.stderr)
            raise SystemExit(3)
    return hashlib.sha256(pairs[0][0].read_bytes()).hexdigest()


def sha256_of(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def relative_residual(K, free, u, f) -> float:
    """``|K_ff u_f - f_f| / |f_f|`` on the free dofs: the stored solution against the system that was factored."""
    import scipy.sparse as sp

    free = np.asarray(free)
    return float(np.linalg.norm(sp.csr_matrix(K)[free][:, free] @ u[free] - f[free]) / np.linalg.norm(f[free]))


def backward_error(K, free, u, f) -> dict:
    """The normwise backward error of the stored solution of the system that was factored (Rigal-Gaches, T115): ``eta = ||r|| / (||K_ff|| ||u_f|| + ||f_f||)`` with ``r = K_ff u_f - f_f`` on the free dofs, every
    norm the INFINITY norm (the matrix norm is the maximum absolute row sum of ``K_ff``, computed from the assembled matrix; the vectors mix translations [m] and rotations [rad] as the solve does).  ``eta`` is the
    relative size of the smallest perturbation of ``K_ff`` (and ``f_f``) for which ``u_f`` is the exact solution."""
    import scipy.sparse as sp

    free = np.asarray(free)
    kff = sp.csr_matrix(K)[free][:, free]
    uf, ff = np.asarray(u, float)[free], np.asarray(f, float)[free]
    k_norm = float(abs(kff).sum(axis=1).max())
    u_norm, f_norm = float(np.linalg.norm(uf, np.inf)), float(np.linalg.norm(ff, np.inf))
    resid = float(np.linalg.norm(kff @ uf - ff, np.inf))
    return {"norm": "inf", "k_norm": k_norm, "u_norm": u_norm, "f_norm": f_norm, "resid_norm": resid, "eta": resid / (k_norm * u_norm + f_norm)}


def means_for(a) -> Path:
    """The nodal load field of a shell run: the stored means of the run's own coupled run (``MEANS``, N20 / N30) unless the driver names one (``a.means``; N40 has no coupled run of its own, T115)."""
    named = getattr(a, "means", None)
    if named:
        return Path(named)
    if a.n not in MEANS:
        raise SystemExit(f"N{a.n} has no coupled run of its own: name the load field (means)")
    return MEANS[a.n]


def field_arrays(Xc, sup, u, f, dpn: int) -> dict:
    """What a stored displacement field keeps (T113): the nodes' coordinates ``X`` (n, 3; the coned mesh, rotor frame), the coupling mask ``sup``, the full displacement ``u`` (n, dpn: three translations and the
    rotations) and the translational part ``F`` (n, 3) of the load the solve applied (aero field, plus the centrifugal load for K_eff)."""
    n = len(Xc)
    return {"X": np.asarray(Xc, float), "sup": np.asarray(sup, bool), "u": np.asarray(u, float).reshape(n, dpn), "F": np.asarray(f, float).reshape(n, dpn)[:, :3]}


def cmd_prism_one(a) -> int:
    """One free prism: T100's ``arrays`` then ``sweep`` (``--inset P --variant free``), with its station tables extended and its work directory redirected in this process."""
    from scipy.interpolate import PchipInterpolator

    sys.path.insert(0, str(REPO))
    preset = check_preset()
    import l5tw_t100_prism as P
    import yaml

    chord = yaml.load(SRC_YAML.read_bytes(), Loader=yaml.Loader)["components"]["blade"]["outer_shape"]["chord"]
    length = round(10.0 * float(PchipInterpolator(chord["grid"], chord["values"])(a.eta)), 1)  # 10 chords of the section, as T100
    work = Path(os.environ["SCRATCH"]) / "l5_twoway/t112" / f"prism_n{a.n}_e{int(round(a.eta * 100)):03d}"
    work.mkdir(parents=True, exist_ok=True)
    P.ETA_LENGTH[a.eta] = length
    P.SOLID[a.eta] = {"c_sc": float("nan"), "h_sc": float("nan"), "GJ": float("nan")}
    P.WORK = work
    arrays = work / "arrays.npz"
    t0 = time.time()
    P.cmd_arrays(SimpleNamespace(eta=a.eta, n=a.n, source_variant=None, out=arrays))
    P.cmd_sweep(SimpleNamespace(arrays=arrays, eta=a.eta, inset="P", variant="free", source_variant=None, lever=False, out=a.out))
    doc = json.loads(a.out.read_text())
    doc["t112"] = {"eta": a.eta, "n": a.n, "length_m": length, "preset_sha256": preset, "elapsed_s": time.time() - t0, "T112_tool_sha256": sha256_of(Path(__file__)),
                   "describe": json.loads(arrays.with_suffix(".json").read_text()).get("describe"), "G_T": prism_sign_gate(doc), "env": {k: v for k, v in sorted(os.environ.items()) if k.startswith(("V2_BLADE", "OMP_", "SLURM_JOB_ID"))}}
    a.out.write_text(json.dumps(doc) + "\n")
    print(f"prism N{a.n} eta {a.eta}: c_sc {doc['result']['c_sc']:+.5f} h_sc {doc['result']['h_sc']:+.5f} GJ {doc['result']['GJ_torque']:.5e} G-T {doc['t112']['G_T']['pass']} ({time.time() - t0:.0f} s)", flush=True)
    return 0


def free_dofs_clamped_root(asm, mesh) -> np.ndarray:
    """The clamped-root free DOFs, as ``l5_oneway_bd_parity.rotating_keff`` builds them."""
    root = {mesh.node_id_to_index[n] for n in mesh.get_node_set("RootNodes").node_ids}
    dpn = asm.dofs_per_node
    return np.array(sorted(set(range(asm.dofs_count)) - {i * dpn + d for i in root for d in range(dpn)}), dtype=np.int64)


def cmd_shell(a) -> int:
    """The N``n`` shell under the stored production field of its own run: K only (aero load alone) or K_eff + centrifugal (the control), box_skin read through the T98 ``Context``."""
    preset = getattr(a, "preset_fn", check_preset)()  # T113 passes its own pre-set check; the default is T112's
    os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
    os.environ["V2_BLADE_CHORD_DIVISIONS"] = str(a.n)
    sys.path.insert(0, str(REPO))
    means = means_for(a)
    if a.kind == "run" and a.n != 20:
        raise SystemExit("kind run needs the stored field in the shell's node order: N20 only (README addendum 2)")
    import l5tw_t33_twist_diag as T33
    import l5tw_t36_te_mode as T36M
    import l5tw_t98_core as C98
    import l5tw_t98_run as R98

    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    structure_path = T33.structure_path
    T33.structure_path = lambda _m: structure_path(f"n{a.n}")  # the T98 Context hard-codes the n20 structure
    try:
        cx = R98.Context(a.kind, means, chord_divisions=float(a.n))
    finally:
        T33.structure_path = structure_path
    ref_r_part = np.asarray(cx.prod._ref_r, float)
    stamp(f"N{a.n}: {len(cx.Xc)} nodes, {cx.n_dof} dofs, {len(cx.prod._strip_ring_indices)} strips; structure ref_r == participant ref_r: {bool(np.allclose(cx.ref_r, ref_r_part, atol=1e-9))}")
    f64 = cx.means_field(means)
    if a.op == "Keff":
        K, free, f_cf = cx.X5.rotating_system(cx.asm, cx.mesh, cx.bp)
        f = cx.dof(f64) + f_cf
    else:
        K, free = T36M.stiffness_only(cx.asm), free_dofs_clamped_root(cx.asm, cx.mesh)
        f = cx.dof(f64)
    stamp(f"operator {a.op} assembled, {len(free)} free dofs")
    if a.smoke:  # no factorisation: exercises the build, the load match, the operator, the read and the writer
        solver = SimpleNamespace(solve=lambda rhs: np.zeros_like(rhs))
    else:
        solver = C98.FactoredSolver(cx.asm, K, free)
    t_fact = time.time() - t0
    stamp("factorised" if not a.smoke else "smoke: factorisation skipped")
    u = solver.solve(f)
    resid, bwd = None, None
    fields = getattr(a, "fields", None)
    if fields is not None:  # T113: the displacement field itself is stored, with the residual of the stored solution of the system that was factored
        if not a.smoke:
            resid = relative_residual(K, free, u, f)
            bwd = backward_error(K, free, u, f)  # T115: with the norm of K_ff measured in this run
        Path(fields).parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(fields, **field_arrays(cx.Xc, cx.sup, u, f, cx.dpn))
    Ur = np.column_stack([u[d::cx.dpn] for d in range(3)])
    rec = cx.read(Ur, f, u, profile=True)
    doc = {"config": {"n": a.n, "op": a.op, "means": str(means), "means_sha256": sha256_of(means), "preset_sha256": preset, "node_count": int(len(cx.Xc)), "n_dof": int(cx.n_dof), "n_free": int(len(free)), "cone_deg": CONE,
                      "env": {k: v for k, v in sorted(os.environ.items()) if k.startswith(("V2_BLADE", "IEA15", "OMP_", "SLURM_JOB_ID"))}, "aeroelast": sys.modules["aeroelast"].__file__,
                      "box_fallback_strips": list(cx.box_fallback), "mesh_kind": a.kind, "n_nodes_moved_to_run_coordinates": None if cx.moved_nodes is None else int(cx.moved_nodes.sum()), "structure_ref_r_equals_participant": bool(np.allclose(cx.ref_r, ref_r_part, atol=1e-9)),
                      "T112_tool_sha256": sha256_of(Path(__file__)), "smoke": bool(a.smoke),
                      "fields_file": None if fields is None else str(fields), "fields_sha256": None if fields is None else sha256_of(Path(fields)), "residual_rel": resid, "backward_error": bwd},
           "ref_r": cx.ref_r.tolist(), "box_strip_deg": rec["box_strip_deg"], "ring_strip_deg": rec["ring_strip_deg"], "box": rec["box"], "slab": rec["slab"], "work_J": rec["work_J"],
           "load_resultant_rotor_frame_N": f64.sum(axis=0).tolist(), "timing": {"factored_s": t_fact, "elapsed_s": time.time() - t0}}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc) + "\n")
    stamp(f"saved {a.out}; box 0.6R {rec['box']['0.6']:+.5f} deg, slab 0.6R {rec['slab']['0.6']:+.5f} deg")
    return 0


def cmd_gbox(a) -> int:
    doc = g_box_replay()
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("ratio", "stored_ratio", "pass", "position_fraction_stored")}))
    return 0 if doc["pass"] else 1


def load_prisms(directory: Path, n: int) -> dict:
    """eta -> prism summary of the N``n`` sweeps in ``directory`` (``N<n>_e<NNN>.json``); a missing or unreadable file is simply absent."""
    out = {}
    for e in ETAS:
        p = directory / f"N{n}_e{int(round(e * 100)):03d}.json"
        if p.exists():
            d = json.loads(p.read_text())
            r = d["result"]
            out[e] = {"c_sc": r["c_sc"], "h_sc": r["h_sc"], "GJ": r["GJ_torque"], "c_sc_box": r["reads"]["box"]["c_sc"], "h_sc_box": r["reads"]["box"]["h_sc"], "GJ_box": r["reads"]["box"]["GJ_torque"],
                  "G_T": prism_sign_gate(d), "gates": d["gates"], "doc": p.name}
    return out


VARIANTS = {"N20_run": (20, "run"), "N20_t14": (20, "t14"), "N30_t14": (30, "t14")}  # (mesh N, T98 mesh kind); the G-mesh pair is N20_t14 / N30_t14 (README addendum 2)
FILES = {("K", "run", 20): "shell_N20_K.json", ("K", "t14", 20): "shell_N20_K_t14.json", ("K", "t14", 30): "shell_N30_K_t14.json", ("Keff", "run", 20): "shell_N20_Keff.json"}


def table_prisms() -> dict:
    """INFORMATION: the 0R BeamDyn table (c_sc, h_sc, K66) at the prism stations in the same dictionary form; the table's h axis is the opposite of the mesher's (T100 ``H_SIGN``), so h_sc is negated."""
    import l5tw_t102_arith as A102

    tb = A102.table_0r(BLADE_0R)
    return {e: {"c_sc": float(np.interp(e, tb["eta"], tb["c_sc"])), "h_sc": -float(np.interp(e, tb["eta"], tb["h_sc"])), "GJ": float(np.interp(e, tb["eta"], tb["gj"]))} for e in ETAS}


def cmd_read(a) -> int:  # noqa: PLR0915
    """Gates, A_K, bands and the tables (RESULT.md quotes them): every gate evaluated and reported, a failed one withholds the number it affects."""
    preset = check_preset()
    frame = a.torque_frame
    axis = yaml_axis()
    pr = {n: load_prisms(a.out / "prism", n) for n in PRISM_NS}
    shell = {k: json.loads((a.out / f).read_text()) for k, f in FILES.items() if (a.out / f).exists()}
    res: dict = {"preset_sha256": preset, "tool_sha256": sha256_of(Path(__file__)), "torque_frame": frame, "gates": {}, "A_K": {}, "context": {"S_slab": S_SLAB, "S_box": S_BOX, "G_K": G_K, "dist": DIST}}
    # G-sc (N20 - N14), the N30 - N20 difference as information
    d2014 = {e: pr[20][e]["c_sc"] - pr[14][e]["c_sc"] for e in ETAS if e in pr[20] and e in pr[14]}
    res["gates"]["G-sc"] = {"all": csc_gate(d2014), "N30_minus_N20_info": {e: pr[30][e]["c_sc"] - pr[20][e]["c_sc"] for e in ETAS if e in pr[30] and e in pr[20]},
                            "per_radius": {str(f): csc_gate({e: d2014.get(e, float("nan")) for e in stations_for(eta_of_frac(f))}) for f in RADII_READ}}
    Xb20, Fb20 = _stored_loads_blade(20)  # information: the measured c_sc differences as a twist error on the stored N20 loads and the N20 prism GJ
    o = np.argsort(Xb20[:, 2])
    zz = np.arange(z_of_eta(ETA0), z_of_frac(max(RADII_READ)) + 0.05, 0.1)
    vv = np.concatenate([np.cumsum(Fb20[o, 1][::-1])[::-1], [0.0]])[np.searchsorted(Xb20[o, 2], zz, side="right")]
    if pr[20]:
        gj_z = np.exp(np.interp(zz / L_BLADE, sorted(pr[20]), [math.log(pr[20][e]["GJ"]) for e in sorted(pr[20])]))
        for f in RADII_READ:
            st = [e for e in stations_for(eta_of_frac(f)) if e in d2014]
            res["gates"]["G-sc"]["per_radius"][str(f)]["info_integral_twist_error_deg"] = csc_profile_error_deg(zz, vv, gj_z, {e: d2014[e] for e in st}, z_of_eta(ETA0), z_of_frac(f)) if len(st) > 1 else None
    d3020 = {e: pr[30][e]["c_sc"] - pr[20][e]["c_sc"] for e in ETAS if e in pr[30] and e in pr[20]}
    for f in RADII_READ:
        st = [e for e in stations_for(eta_of_frac(f)) if e in d3020]
        res["gates"]["G-sc"]["per_radius"][str(f)]["info_N30_minus_N20_integral_twist_error_deg"] = csc_profile_error_deg(zz, vv, gj_z, {e: d3020[e] for e in st}, z_of_eta(ETA0), z_of_frac(f)) if (pr[20] and len(st) > 1) else None
    existing = [v["G_T"]["pass"] for n in PRISM_NS for v in pr[n].values()]
    res["gates"]["G-T"] = {"pass": bool(existing) and all(existing),  # A15: fails on a prism that exists and has a non-positive slope; a missing prism is withheld per radius
                           "missing": {f"N{n}": [e for e in ETAS if e not in pr[n]] for n in PRISM_NS}, "ratios": {f"N{n}": {str(e): round(v["G_T"]["ratio"], 4) for e, v in pr[n].items()} for n in PRISM_NS}}
    res["gates"]["tool_replay"] = g_box_replay()  # addendum 3 A21: renamed, not a validation (it cannot fail)
    res["gates"]["G-box-F"] = g_box_force()
    # G-ctl: N20 K_eff + centrifugal against the stored T98 shell_A.json t64_total
    if ("Keff", "run", 20) in shell and T98_SHELL_A.exists():
        new = np.array(shell[("Keff", "run", 20)]["box_strip_deg"], float)
        old = np.array(json.loads(T98_SHELL_A.read_text())["cases"]["t64_total"]["box_strip_deg"], float)
        same_nan = bool(np.array_equal(np.isnan(new), np.isnan(old)))
        d = float(np.nanmax(np.abs(new - old))) if same_nan else float("nan")
        res["gates"]["G-ctl"] = {"max_abs_diff_deg": d, "n_strips": int(len(old)), "nan_pattern_equal": same_nan, "pass": bool(same_nan and d <= 1e-9)}
    else:
        res["gates"]["G-ctl"] = {"pass": False, "reason": "N20 K_eff control not run or stored T98 file missing"}
    global_ok = all(res["gates"][g]["pass"] for g in ("G-T", "G-box-F", "G-ctl"))
    loads = {}
    for n in (20, 30):
        Xb, Fb = _stored_loads_blade(n)
        z0 = z_of_frac(0.6)
        m = Xb[:, 2] > z0
        loads[n] = (Xb, Fb)
        res["context"][f"N{n}_load"] = {"sum_F_blade_N": Fb.sum(axis=0).tolist(), "M_h_0.6R_MNm": float(abs(np.sum(Fb[m, 1] * (Xb[m, 2] - z0))) / 1e6)}
    # INFORMATION: the root region eta < 0.25, which A_K does not cover (README line 3): the shell's box twist at eta 0.25 (clamped root: theta = 0 at z = 0) against the 0R-table beam prediction over the same region
    zroot = np.arange(0.0, z_of_eta(ETA0) + 1e-9, 0.1)
    import l5tw_t102_arith as A102

    tb = A102.table_0r(BLADE_0R)
    for name, (n, kind) in VARIANTS.items():
        if ("K", kind, n) in shell:
            sc_root = np.array([sc_point(axis.ref_xy(e), axis.twist_deg(e), float(np.interp(e, tb["eta"], tb["c_sc"])), -float(np.interp(e, tb["eta"], tb["h_sc"]))) for e in zroot / L_BLADE])
            t_root = ext_torque(loads[n][0], loads[n][1], zroot, sc_root, slope_xy=np.array([axis.slope_xy(e) for e in zroot / L_BLADE]) if frame == "tangent" else None)
            pred = integrate_twist_deg(zroot, t_root, np.interp(zroot / L_BLADE, tb["eta"], tb["gj"]), 0.0, z_of_eta(ETA0))
            th0 = theta_at_z(shell[("K", kind, n)]["ref_r"], shell[("K", kind, n)]["box_strip_deg"], z_of_eta(ETA0))
            res["context"][f"root_region_info_{name}"] = {"theta_box_eta0.25_deg": th0, "table_beam_prediction_0_to_eta0.25_deg": pred, "shell_minus_table_deg": th0 - pred}
    edge_slopes_of = {n: edge_slopes(REPO / f"logs/l5_twoway/t36/var_n{n}k.npz") for n in (20, 30)} if frame == "tangent" else {}
    for name, (n, kind) in VARIANTS.items():
        if ("K", kind, n) not in shell or not pr[n]:
            res["A_K"][name] = {"reason": f"shell K ({kind}) or prisms N{n} missing"}
            continue
        sh = shell[("K", kind, n)]
        out = {}
        for f in RADII_READ:
            prisms_ok = all(e in pr[n] for e in stations_for(eta_of_frac(f)))
            r = a_k_at_radius(f, sh["ref_r"], sh["box_strip_deg"], loads[n][0], loads[n][1], pr[n], axis, torque_frame=frame) if prisms_ok else {"A_K": float("nan")}
            if prisms_ok:  # INFORMATION (sensitivities, not results): the prism read over the box nodes instead of all nodes; and the 0R table in place of the shell's prisms (the comparator the stored K-only gap G_K is made against)
                pb = {e: {"c_sc": pr[n][e]["c_sc_box"], "h_sc": pr[n][e]["h_sc_box"], "GJ": pr[n][e]["GJ_box"]} for e in pr[n]}
                r["info_A_K_box_mask_prism"] = a_k_at_radius(f, sh["ref_r"], sh["box_strip_deg"], loads[n][0], loads[n][1], pb, axis, torque_frame=frame)["A_K"]
            r["info_A_K_table_0R"] = a_k_at_radius(f, sh["ref_r"], sh["box_strip_deg"], loads[n][0], loads[n][1], table_prisms(), axis, torque_frame=frame)["A_K"]
            if prisms_ok and np.isfinite(r["A_K"]) and frame == "tangent":  # INFORMATION (A20): the torsion about the tangent from the read, with the edgewise slope of the stored K-only aero field
                z0_, zr_ = z_of_eta(ETA0), z_of_frac(f)
                dtau = []
                for zq in (z0_, zr_):
                    s_ = axis.slope_xy(zq / L_BLADE)
                    ux, uy = edge_slopes_of[n](zq)
                    rd = math.radians(theta_at_z(sh["ref_r"], sh["box_strip_deg"], zq))
                    dtau.append(math.degrees(torsion_from_read_rad(rd, s_[0], s_[1], ux, uy, arclength=False) - rd))
                r["info_A_K_torsion_about_tangent"] = r["A_K"] + dtau[1] - dtau[0]
                r["info_read_axis_term_deg"] = {"at_eta0.25": dtau[0], "at_radius": dtau[1]}
            r["G-sc"] = res["gates"]["G-sc"]["per_radius"][str(f)]["pass"]
            r["decided_on_gates"] = bool(global_ok and r["G-sc"] and prisms_ok and np.isfinite(r["A_K"]))
            out[str(f)] = r
        res["A_K"][name] = out
    for f in RADII_READ:  # G-mesh: the same builder at both meshes (addendum 2)
        k = str(f)
        pair = [res["A_K"].get(v, {}).get(k) for v in ("N20_t14", "N30_t14")]
        if all(isinstance(x, dict) and "A_K" in x for x in pair):
            gm = mesh_gate(pair[0]["A_K"], pair[1]["A_K"])
            res["gates"].setdefault("G-mesh", {})[k] = gm
            for name in VARIANTS:
                r = res["A_K"].get(name, {}).get(k)
                if isinstance(r, dict) and "A_K" in r:
                    r["G-mesh"] = gm["pass"]
                    r["reported_as_result"] = bool(r["decided_on_gates"] and gm["pass"])
    rows = {"0.6": "W1", "0.8": "W2", "0.95": "W3"}
    for name in VARIANTS:
        for f in RADII_READ:
            r = res["A_K"].get(name, {}).get(str(f))
            if not isinstance(r, dict) or "A_K" not in r or not np.isfinite(r["A_K"]):
                continue
            if f not in G_K:  # 0.5 R carries no stored row
                continue
            r["closure_ratio_vs_G_K"] = closure_ratio(r["A_K"], G_K[f])
            r["range_check_0_0.65"] = in_range_check(r["A_K"])
            if f == 0.6:
                r["size_band"], r["P-2"] = size_band(r["A_K"]), replication(r["A_K"])
            ap = r["A_K"] + abs(DIST[f])
            lo, hi = L0_RANGE_06 if f == 0.6 else (0.0, 0.0)
            row = rows[str(f)]
            r["W_row_edges"] = {row: {"A_P_L0_low": ap + lo, "A_P_L0_high": ap + hi, "class_low": wrow_class(row, ap + lo), "class_high": wrow_class(row, ap + hi)}}
    if ("K", "t14", 20) in shell and T100_BLADE_K.exists() and pr[20]:  # INFORMATION (A22): consistency of two load sets on one shell
        res["context"]["reconciliation_N20_t14_0.5_0.6R"] = reconcile_segment(shell[("K", "t14", 20)], loads[20][0], loads[20][1], pr[20], axis, json.loads(T100_BLADE_K.read_text()))
    name = a.result or ("result_rev1.json" if frame == "tangent" else "result_z_check.json")
    (a.out / name).write_text(json.dumps(res, indent=1, default=float) + "\n")
    if frame == "z" and (a.out / "result.json").exists():  # the committed M_z-only quantity must be recomputable
        old = json.loads((a.out / "result.json").read_text())["A_K"]
        dmax = max(abs(res["A_K"][v][k]["A_K"] - old[v][k]["A_K"]) for v in VARIANTS for k in map(str, RADII) if isinstance(res["A_K"].get(v, {}).get(k), dict) and np.isfinite(old[v][k]["A_K"]))
        res["context"]["max_abs_diff_vs_committed_result_json_deg"] = dmax
        (a.out / name).write_text(json.dumps(res, indent=1, default=float) + "\n")
        print(f"M_z-only frame vs committed result.json: max |dA_K| = {dmax:.3e} deg")
    short = {n: {k: (round(v["A_K"], 4), v.get("reported_as_result")) for k, v in d.items() if isinstance(v, dict) and "A_K" in v} for n, d in res["A_K"].items()}
    print(json.dumps({"gates": {g: (v.get("pass") if isinstance(v, dict) else v) for g, v in res["gates"].items() if g != "G-mesh"}, "G-mesh": {k: v["pass"] for k, v in res["gates"].get("G-mesh", {}).items()}, "A_K": short}, default=str))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("prism-one")
    s.add_argument("--eta", type=float, required=True)
    s.add_argument("--n", type=int, required=True)
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_prism_one)
    s = sub.add_parser("shell")
    s.add_argument("--n", type=int, choices=(20, 30), required=True)
    s.add_argument("--op", choices=("K", "Keff"), required=True)
    s.add_argument("--kind", choices=("run", "t14"), default="run", help="T98 mesh kind: run = test-support mesh with the run's stored coordinates (N20 only: the stored N30 field is in another node order), t14 = the test-support builder's own coordinates")
    s.add_argument("--out", type=Path, required=True)
    s.add_argument("--smoke", action="store_true", help="skip the factorisation (zero displacement): build / load match / operator / read / writer only")
    s.set_defaults(fn=cmd_shell)
    s = sub.add_parser("gbox")
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_gbox)
    s = sub.add_parser("read")
    s.add_argument("--out", type=Path, default=T112)
    s.add_argument("--torque-frame", choices=TORQUE_FRAMES, default="tangent", help="tangent (addendum 3 A19, default: writes result_rev1.json) or z (the committed M_z-only quantity: writes result_z_check.json)")
    s.add_argument("--result", default=None, help="name of the json written under --out")
    s.set_defaults(fn=cmd_read)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
