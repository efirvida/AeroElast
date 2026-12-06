"""L5 two-way T11c (S8 S2): pure helpers for the Sze et al. (2004) cantilever strip under end shear (no ``aeroelast`` import).

The benchmark (Sze, Liu & Lo 2004, Finite Elem. Anal. Des. 40, "Popular benchmark problems for geometric nonlinear analysis of shells"):
cantilever strip L = 10, b = 1, h = 0.1, E = 1.2e6, nu = 0, dead end shear force P = 0..4.  With nu = 0 there is no anticlastic / Ashwell
effect, the plate is the Euler-Bernoulli beam, and its reference is the exact elastica (Bisshopp & Drucker 1945).  EI = E b h^3 / 12 = 100 and
alpha = P L^2 / EI = P, so P_max = 4 is alpha = 4.

``elastica_tip(alpha)`` integrates theta'' = -alpha cos(theta), theta(0) = 0, theta'(1) = 0 (arc length in units of L) by shooting and returns the tip
(w/L, u/L, theta_tip).  ``PUBLISHED`` holds the tabulated values of Bisshopp & Drucker as printed by Bathe & Bolourchi (1979)
(tests/support/strip_cantilever.py:ELASTICA, alpha = 1, 2); the shooting solution is checked against them in the tests.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

L, B, H, E, NU = 10.0, 1.0, 0.1, 1.2e6, 0.0
EI = E * B * H**3 / 12.0
#: (w/L, u/L) of the elastica, Bisshopp & Drucker (1945) via Bathe & Bolourchi (1979); same literals as tests/support/strip_cantilever.py:ELASTICA.
PUBLISHED = {1.0: (0.30172, -0.05643), 2.0: (0.49346, -0.16064)}


def _shoot(c: float, alpha: float):
    sol = solve_ivp(lambda s, y: [y[1], -alpha * np.cos(y[0]), np.cos(y[0]), np.sin(y[0])], (0.0, 1.0), [0.0, c, 0.0, 0.0],
                    rtol=1e-12, atol=1e-13)
    return sol.y[:, -1]


def elastica_tip(alpha: float) -> dict:
    """Exact dead-tip-load cantilever: ``{"w": w/L, "u": u/L (negative), "theta": tip slope (rad)}``."""
    if alpha <= 0.0:
        return {"w": 0.0, "u": 0.0, "theta": 0.0}
    c = brentq(lambda c: _shoot(c, alpha)[1], 0.5 * alpha, 2.0 * alpha + 1.0, xtol=1e-14, rtol=1e-14)
    th, _, x, y = _shoot(c, alpha)
    return {"w": float(y), "u": float(x - 1.0), "theta": float(th)}


def edge_weights(n_nodes: int, quadratic: bool) -> np.ndarray:
    """Consistent nodal shares (sum 1) of a uniform line load on an edge with ``n_nodes`` nodes: trapezoid (linear edge) or 1-4-2-4-..-1 (quadratic)."""
    if quadratic:
        w = np.array([1.0 if j in (0, n_nodes - 1) else (4.0 if j % 2 else 2.0) for j in range(n_nodes)])
    else:
        w = np.array([0.5 if j in (0, n_nodes - 1) else 1.0 for j in range(n_nodes)])
    return w / w.sum()


def rel_err(x: float, ref: float) -> float:
    """Relative error ``(x - ref) / |ref|`` in percent (``nan`` for a zero reference)."""
    return float("nan") if ref == 0.0 else 100.0 * (x - ref) / abs(ref)


def error_table(rows: list[dict]) -> list[dict]:
    """Add the error to the exact elastica to each row ``{"alpha", "w", "u", ...}`` (w = |tip deflection| / L, u = tip axial / L): ``phi`` (rad), ``ew``, ``eu`` (percent)."""
    out = []
    for r in rows:
        ref = elastica_tip(r["alpha"])
        out.append({**r, "phi": ref["theta"], "w_ref": ref["w"], "u_ref": ref["u"], "ew": rel_err(r["w"], ref["w"]), "eu": rel_err(r["u"], ref["u"])})
    return out


def first_exceeding(rows: list[dict], key: str, tol_pct: float) -> float | None:
    """Smallest tip rotation ``phi`` whose ``|row[key]|`` exceeds ``tol_pct`` (``None`` if none does); rows sorted by ``phi``."""
    for r in sorted(rows, key=lambda r: r["phi"]):
        if abs(r[key]) > tol_pct:
            return r["phi"]
    return None
