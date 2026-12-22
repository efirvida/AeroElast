"""L5 two-way T106 (pre-set ``logs/l5_twoway/t106/README.md``): the pure core of the BeamDyn test of the taper term.

* ``box_station(s)``: the 6x6 (BeamDyn axes: x toward the suction side = -h, y toward the trailing edge = c) and the diagonal mass matrix of the T105 box scaled by ``s``, from the
  T105 thin-wall closed forms (``c_sc0``, ``GJ0``) and the wall areas; ``K16 = -K11 y_sc``, ``K66 = GJ + K16^2 / K11``; the bending stiffnesses are about the elastic centre
  (``K34 = K35 = 0``: the tip loads carry no axial force).
* ``tilt_correction(K, x', y')``: the symmetric pair of entries that makes the 6x6 twist about the TANGENT of the shear-centre axis (README section 2):
  ``dK[5,3] = dK[3,5] = -(K33 x' + K34 y')``, ``dK[5,4] = dK[4,5] = -(K43 x' + K44 y')`` (0-based).
* ``shift_reference``: the 6x6 / mass matrix about another reference point of the section, ``K_P = S^T K S``.
* locus helpers: ``locus_from_K``, ``locus_slope`` (central / local linear / smoothing spline), ``helical_slopes``.
* deck helpers (``blade_text``, ``set_keypoints``) and ``equalised_twist`` (planar rigid twist with thickness-equalised weights: the read the verifier used on the solid).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t105_core as C5  # noqa: E402

RHO = 2700.0


def box_station(s: float) -> dict:
    """The T105 box scaled by ``s`` (positions and thicknesses): 6x6 stiffness, mass, GJ, c_sc (T105 closed forms)."""
    sec = C5.section_theory()
    G = C5.E / (2.0 * (1.0 + C5.NU))
    b, a, tl, tr, tf = C5.B_MID, C5.A_MID, C5.T_LE, C5.T_TE, C5.T_FL
    area = 2.0 * tf * b + (tl + tr) * a
    ec = ((tr - tl) * a * b / 2.0) / area  # elastic centre along c (flanges centred at 0)
    i_flap = 2.0 * tf * b * (a / 2.0) ** 2 + (tl + tr) * a**3 / 12.0
    i_edge = 2.0 * tf * b**3 / 12.0 + 2.0 * tf * b * ec**2 + tl * a * (-b / 2.0 - ec) ** 2 + tr * a * (b / 2.0 - ec) ** 2
    c_sc = s * sec["c_sc0"]
    gj = s**4 * sec["GJ0"]
    k11 = G * (tl + tr) * a * s**2
    k22 = G * 2.0 * tf * b * s**2
    k16 = -k11 * c_sc
    K = np.zeros((6, 6))
    K[0, 0], K[1, 1], K[2, 2] = k11, k22, C5.E * area * s**2
    K[3, 3], K[4, 4] = C5.E * i_edge * s**4, C5.E * i_flap * s**4
    K[5, 5] = gj + k16**2 / k11
    K[0, 5] = K[5, 0] = k16
    m = RHO * area * s**2
    M = np.diag([m, m, m, RHO * i_edge * s**4, RHO * i_flap * s**4, RHO * (i_edge + i_flap) * s**4])
    return {"K": K, "M": M, "GJ": gj, "c_sc": c_sc, "x_sc": 0.0, "y_sc": c_sc, "s": float(s)}


def tilt_correction(K, x_slope: float, y_slope: float) -> np.ndarray:
    """Symmetric correction ``dK`` (zero except the two bend-twist pairs) for a shear-centre axis tilted by ``(x_slope, y_slope)`` = ``(d x_sc / dz, d y_sc / dz)`` in the section axes."""
    K = np.asarray(K, float)
    dK = np.zeros((6, 6))
    dK[5, 3] = dK[3, 5] = -(K[3, 3] * x_slope + K[3, 4] * y_slope)
    dK[5, 4] = dK[4, 5] = -(K[4, 3] * x_slope + K[4, 4] * y_slope)
    return dK


def shift_reference(K, M, x: float, y: float):
    """``(S^T K S, S^T M S)`` with ``S = [[I, r~], [0, I]]``, ``r = (x, y, 0)``: the section properties about the point displaced by ``(x, y)`` from the old reference point."""
    S = np.eye(6)
    S[0:3, 3:6] = np.array([[0.0, 0.0, y], [0.0, 0.0, -x], [-y, x, 0.0]])
    return S.T @ np.asarray(K, float) @ S, S.T @ np.asarray(M, float) @ S


def locus_from_K(K) -> tuple[float, float]:
    """``(x_sc, y_sc)`` of a 6x6 in BeamDyn axes: T97's ``(c_sc, h_sc)`` with ``x = -h``, ``y = c``."""
    import l5tw_t97_shear_centre as SC

    c_sc, h_sc = SC.shear_centre_from_6x6(np.asarray(K, float))
    return -h_sc, c_sc


def locus_slope(z, v, method: str, half_window: float = 3.0, smoothing: float | None = None) -> np.ndarray:
    """Derivative of the locus coordinate ``v(z)`` at the stations: ``central`` (``np.gradient``), ``local_linear`` (least-squares line over ``|z - z_i| <= half_window``, widened to 3 points),
    ``spline`` (derivative of a smoothing cubic spline, ``smoothing`` = sum of squared residuals, default ``N 0.01^2``)."""
    z, v = np.asarray(z, float), np.asarray(v, float)
    if method == "central":
        return np.gradient(v, z)
    if method == "local_linear":
        out = np.empty_like(v)
        for i, zi in enumerate(z):
            m = np.abs(z - zi) <= half_window
            if m.sum() < 3:
                m = np.zeros(len(z), bool)
                m[np.argsort(np.abs(z - zi))[:3]] = True
            out[i] = np.polyfit(z[m], v[m], 1)[0]
        return out
    if method == "spline":
        from scipy.interpolate import UnivariateSpline

        sp = UnivariateSpline(z, v, k=3, s=len(z) * 0.01**2 if smoothing is None else smoothing)
        return sp.derivative()(z)
    raise ValueError(f"unknown method {method!r}")


def helical_slopes(x_sc: float, y_sc: float, x_slope: float, y_slope: float, phi_slope: float) -> tuple[float, float]:
    """Slopes of the locus in the ROTATING section frame: the local derivative plus the rotation of the offset with the section (``phi_slope`` = d frame angle / dz [rad / m])."""
    return x_slope - phi_slope * y_sc, y_slope + phi_slope * x_sc


def blade_text(head: list[str], eta, Ks, Ms) -> str:
    import l5tw_t14_core as K14

    return K14.format_blade(head, np.asarray(eta, float), np.asarray(Ks, float), np.asarray(Ms, float))


def set_keypoints(text: str, kp) -> str:
    """The primary file with the key-point block replaced by ``kp`` (rows ``x y z [twist]``; the count must equal ``kp_total``)."""
    kp = np.asarray(kp, float)
    if kp.shape[1] == 3:
        kp = np.column_stack([kp, np.zeros(len(kp))])
    lines = text.splitlines()
    ih = next((i for i, ln in enumerate(lines) if "kp_xr" in ln), None)
    it = next((i for i, ln in enumerate(lines) if "kp_total" in ln), None)
    if ih is None or it is None:
        raise ValueError("no 'kp_xr' / 'kp_total' line in the primary file")
    n = int(lines[it].split()[0])
    if len(kp) != n:
        raise ValueError(f"{len(kp)} key points against kp_total {n}")
    for i in range(n):
        lines[ih + 2 + i] = "\t " + " \t ".join(f"{v:.12e}" for v in kp[i]) + " "
    return "\n".join(lines) + ("\n" if text.endswith("\n") else "")


def equalised_twist(X, U, keys) -> float:
    """Rotation about z of the in-plane rigid motion fitted with weights ``1 / (nodes of the same wall line)``: one vote per position through the wall thickness."""
    X, U, keys = np.asarray(X, float), np.asarray(U, float), np.asarray(keys)
    cnt = {k: int(np.sum(keys == k)) for k in np.unique(keys)}
    w = np.sqrt(np.array([1.0 / cnt[k] for k in keys]))
    n = len(X)
    A = np.zeros((2 * n, 3))
    A[0::2, 0], A[1::2, 1] = 1.0, 1.0
    A[0::2, 2], A[1::2, 2] = -X[:, 1], X[:, 0]
    rhs = np.empty(2 * n)
    rhs[0::2], rhs[1::2] = U[:, 0], U[:, 1]
    ww = np.repeat(w, 2)
    return float(np.linalg.lstsq(A * ww[:, None], rhs * ww, rcond=None)[0][2])
