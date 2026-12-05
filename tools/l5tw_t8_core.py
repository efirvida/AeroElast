"""L5 two-way T8 (S2 S5): Newton driver and read helpers for the geometrically nonlinear rotating static blade (pure logic, no ``aeroelast`` import).

The problem solved by ``tools/l5tw_t8_run.py`` is, on the free DOFs of the clamped blade,

    R(u, lam) = f_int(u) - f_cf0 + K_SP u - lam f_aero = 0 ,    dR/du = K_T(u) + K_SP ,

with ``f_int`` / ``K_T`` the total-Lagrangian internal force and tangent of the existing Rust assembler (``assemble_fint(u, True)``,
``assemble_kt(u)``), ``f_cf0`` the production centrifugal load at the reference geometry, ``K_SP = -w^2 M_perp`` the production spin-softening
block (so the centrifugal load follows the radius, ``f_cf(u) = f_cf0 - K_SP u``) and ``f_aero`` the fixed-direction (dead) aero load in the
blade frame, scaled by ``lam``.  The geometric stiffness is NOT assembled separately: the total-Lagrangian tangent carries the membrane
pre-stress of the current state.  Everything here is generic in ``f_int`` and the linear solve, so closed forms test it
(``tools/tests/test_l5tw_t8_core.py``).
"""

from __future__ import annotations

from typing import Callable

import numpy as np


def make_residual(fint: Callable, f_cf0: np.ndarray, ksp_apply: Callable, f_aero: np.ndarray) -> Callable:
    """``res(u, lam) = f_int(u) - f_cf0 + K_SP u - lam f_aero`` (centrifugal load ``f_cf0 - K_SP u``, dead aero load ``lam f_aero``)."""
    f_cf0, f_aero = np.asarray(f_cf0, float), np.asarray(f_aero, float)

    def res(u, lam):
        return np.asarray(fint(u), float) - f_cf0 + np.asarray(ksp_apply(u), float) - lam * f_aero

    return res


def newton(u0, residual, solve, free, ref_norm, rtol: float = 1e-6, etol: float = 1e-12, max_it: int = 20, blow_up: float = 1e6,
           stall_rel: float = 0.0, log: Callable | None = None) -> dict:
    """Full Newton ``T(u) du = -R(u)`` on the DOFs ``free``.

    ``residual(u) -> R`` (full length), ``solve(u, rhs, free) -> du`` solves the tangent at ``u`` for ``rhs = -R`` (zero off ``free``).
    Converged when ``|R_free| <= rtol ref_norm`` or the energy ``|du . R|`` fell below ``etol`` times its first value (the production
    ``StaticNonlinearSolver`` pair of criteria).  A non-finite state or a residual ``blow_up`` times the first one stops as not converged;
    the starting ``u0`` is returned then, never a half-solved state.  ``stall_rel > 0`` accepts a residual that is below ``stall_rel ref_norm`` and
    no longer halves between two iterations (the round-off floor of ``f_int`` on a stiffness spanning twelve orders of magnitude; the result carries
    ``stalled = True``).  ``log(it, residual / ref_norm, energy)`` is called every iteration.
    """
    u = np.array(u0, float)
    free = np.asarray(free)
    hist: list[float] = []
    e_ref = None
    res0 = None
    for it in range(max_it):
        R = residual(u)
        r = float(np.linalg.norm(R[free]))
        hist.append(r)
        res0 = r if res0 is None else res0
        if log is not None:
            log(it, r / ref_norm if ref_norm else float("nan"), None)
        if r <= rtol * ref_norm:
            return {"u": u, "converged": True, "iterations": it, "residual": r, "history": hist}
        if stall_rel > 0.0 and it >= 1 and r <= stall_rel * ref_norm and r > 0.5 * hist[-2]:
            return {"u": u, "converged": True, "iterations": it, "residual": r, "history": hist, "stalled": True}
        if not np.isfinite(r) or r > blow_up * max(res0, 1e-300):
            return {"u": np.array(u0, float), "converged": False, "iterations": it, "residual": r, "history": hist}
        du = solve(u, -R, free)
        if not np.all(np.isfinite(du)):
            return {"u": np.array(u0, float), "converged": False, "iterations": it, "residual": r, "history": hist}
        e = abs(float(du[free] @ R[free]))
        e_ref = e if e_ref is None else e_ref
        if log is not None:
            log(it, None, e / e_ref if e_ref else float("nan"))
        u = u + du
        if e_ref > 0.0 and e <= etol * e_ref:
            R = residual(u)
            r = float(np.linalg.norm(R[free]))
            hist.append(r)
            return {"u": u, "converged": True, "iterations": it + 1, "residual": r, "history": hist}
    R = residual(u)
    r = float(np.linalg.norm(R[free]))
    hist.append(r)
    ok = r <= rtol * ref_norm
    return {"u": u if ok else np.array(u0, float), "converged": bool(ok), "iterations": max_it, "residual": r, "history": hist}


def march(corrector: Callable, u0, lam0: float, targets, max_it: int = 20, max_halvings: int = 8, max_attempts: int = 200) -> dict:
    """Load continuation through ``targets`` (ascending scales); a failed corrector halves the step.

    ``corrector(u_start, lam, max_it) -> newton() dict``.  ``states`` holds one entry per reached target; ``converged`` is True only when every
    target was reached.  A step that fails ``max_halvings`` times in a row (or ``max_attempts`` attempts in all) stops the march.
    """
    u, lam = np.array(u0, float), float(lam0)
    states, halvings, attempts = [], 0, 0
    ok_all = True
    for target in targets:
        target = float(target)
        step = target - lam
        fails = 0
        while lam < target - 1e-14:
            attempts += 1
            if attempts > max_attempts or fails > max_halvings:
                ok_all = False
                break
            trial = min(lam + step, target)
            out = corrector(u, trial, max_it)
            if out["converged"]:
                u, lam, fails = out["u"], trial, 0
                step = min(2.0 * step, target - lam) if target > lam else step
                if lam >= target - 1e-14:
                    lam = target
                    states.append({"lam": lam, "u": u.copy(), "converged": True, "iterations": out["iterations"], "residual": out["residual"]})
            else:
                fails += 1
                halvings += 1
                step *= 0.5
        if not ok_all:
            break
    return {"converged": ok_all and len(states) == len(list(targets)), "lam": lam, "u": u, "halvings": halvings, "states": states, "attempts": attempts}


def per_unit(u, u_ref, lam: float) -> np.ndarray:
    """Aero response per unit load, ``(u(lam) - u(0)) / lam`` (BeamDyn's ``(td - td0) / s``)."""
    if not lam > 0.0:
        raise ValueError("load scale must be positive")
    return (np.asarray(u, float) - np.asarray(u_ref, float)) / float(lam)


def nl_minus_lin(nl, lin) -> np.ndarray:
    """Nonlinear (scale 1) minus linear (small scale), per unit load."""
    return np.asarray(nl, float) - np.asarray(lin, float)


def at_fractions(r, y, fractions=(0.6, 0.8, 0.95)) -> dict:
    """``y`` of the strip profile ``y(r)`` at ``r = frac * r[-1]`` (linear interpolation, non-finite samples dropped)."""
    r, y = np.asarray(r, float), np.asarray(y, float)
    ok = np.isfinite(r) & np.isfinite(y)
    return {f: float(np.interp(f * float(r[-1]), r[ok], y[ok])) for f in fractions}


def lumped_translational_mass(rows, vals, dpn: int, n_node: int) -> np.ndarray:
    """Nodal mass of ``l5_oneway_bd_parity.rotating_keff``: the translational rows of the consistent mass COO summed per node, over three."""
    m = np.zeros(n_node)
    rows, vals = np.asarray(rows), np.asarray(vals, float)
    sel = (rows % dpn) < 3
    np.add.at(m, rows[sel] // dpn, vals[sel] / 3.0)
    return m


def ksp_coo(nodal_m, dpn: int, axis, omega: float):
    """Spin-softening COO ``K_SP = -w^2 m (I - a a^T)`` on the three translations of each node (``rotating_keff``'s block, same sign)."""
    a = np.asarray(axis, float)
    a = a / np.linalg.norm(a)
    blk = -(omega**2) * (np.eye(3) - np.outer(a, a))
    idx = np.arange(len(nodal_m)) * dpn
    m = np.asarray(nodal_m, float)
    rows = np.concatenate([idx + i for i in range(3) for _ in range(3)])
    cols = np.concatenate([idx + j for _ in range(3) for j in range(3)])
    vals = np.concatenate([m * blk[i, j] for i in range(3) for j in range(3)])
    return rows, cols, vals
