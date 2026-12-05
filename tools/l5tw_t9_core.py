"""L5 two-way T9 (S8.1 S2): pure helpers of the TL-path diagnostic cycle (numpy / scipy only, no ``aeroelast`` import).

    * ``matrix_diff``      relative Frobenius / infinity / max-entry norm of ``A - B`` restricted to the free DOFs;
    * ``peak_node_free``   node holding the largest residual component over the FREE DOFs only (the clamped DOFs carry the reaction, not an
                           equilibrium error: the T8 ``diag`` peak "root node z -0.01" was read over all DOFs);
    * ``newton_ls``        the ``tools/l5tw_t8_core.newton`` pair of criteria with an optional backtracking line search on ``|R_free|`` and a per-
                           iteration callback (``line_search = False`` is the plain full Newton);
    * ``fit_offset_slope`` least-squares ``y(lam) = y0 + s lam`` to tell a constant offset (model difference) from a departure proportional to the
                           load (nonlinearity).
"""

from __future__ import annotations

from typing import Callable

import numpy as np


def matrix_diff(A, B, free) -> dict:
    """Relative size of ``A - B`` on ``free x free`` (scipy sparse inputs): ``frob = |A-B|_F / |B|_F``, ``inf = |A-B|_inf / |B|_inf`` (max abs row
    sum), ``max_entry = max|A-B| / max|B|``, and ``nnz_diff`` = entries whose difference exceeds ``1e-12 max|B|``."""
    free = np.asarray(free)
    Af = A.tocsr()[free][:, free]
    Bf = B.tocsr()[free][:, free]
    D = (Af - Bf).tocsr()
    nb_f = float(np.sqrt(Bf.multiply(Bf).sum()))
    nd_f = float(np.sqrt(D.multiply(D).sum()))
    nb_i = float(abs(Bf).sum(axis=1).max())
    nd_i = float(abs(D).sum(axis=1).max()) if D.nnz else 0.0
    mb = float(abs(Bf).max())
    md = float(abs(D).max()) if D.nnz else 0.0
    nnz = int((np.abs(D.data) > 1e-12 * mb).sum()) if D.nnz else 0
    return {"frob": nd_f / nb_f, "inf": nd_i / nb_i, "max_entry": md / mb, "nnz_diff": nnz, "frob_abs": nd_f, "ref_frob": nb_f}


def peak_node_free(R, free, dpn: int) -> dict:
    """Largest ``|R|`` over the free DOFs only: ``{node, dof_in_node, value, all_dofs_node, all_dofs_value}`` (the last two over every DOF, to show
    how much a clamped reaction would have misled)."""
    R = np.asarray(R, float)
    masked = np.zeros_like(R)
    masked[np.asarray(free)] = R[np.asarray(free)]
    k = int(np.argmax(np.abs(masked)))
    ka = int(np.argmax(np.abs(R)))
    return {"node": k // dpn, "dof_in_node": k % dpn, "value": float(abs(masked[k])), "all_dofs_node": ka // dpn, "all_dofs_value": float(abs(R[ka]))}


def newton_ls(u0, residual, solve, free, ref_norm, rtol: float = 1e-6, etol: float = 1e-12, max_it: int = 20, blow_up: float = 1e6, stall_rel: float = 0.0,
              line_search: bool = False, ls_max: int = 12, ls_c: float = 1e-4, on_iter: Callable | None = None) -> dict:
    """Newton ``T(u) du = -R(u)`` on ``free``, the criteria of ``l5tw_t8_core.newton``; with ``line_search`` the step ``s du`` is halved (up to
    ``ls_max`` times) until ``|R_free(u + s du)| <= (1 - ls_c s) |R_free(u)|``, and the smallest trial is taken when none qualifies.

    ``on_iter(it, u, R, r)`` is called with the state, its residual and ``|R_free|`` at the start of every iteration.  The result carries
    ``steps`` (the accepted step length per iteration; 1.0 without line search) next to ``u / converged / iterations / residual / history``.
    A non-converged result returns ``u0``.
    """
    u = np.array(u0, float)
    free = np.asarray(free)
    hist: list[float] = []
    steps: list[float] = []
    e_ref = None
    res0 = None
    for it in range(max_it):
        R = residual(u)
        r = float(np.linalg.norm(R[free]))
        hist.append(r)
        res0 = r if res0 is None else res0
        if on_iter is not None:
            on_iter(it, u, R, r)
        if r <= rtol * ref_norm:
            return {"u": u, "converged": True, "iterations": it, "residual": r, "history": hist, "steps": steps}
        if stall_rel > 0.0 and it >= 1 and r <= stall_rel * ref_norm and r > 0.5 * hist[-2]:
            return {"u": u, "converged": True, "iterations": it, "residual": r, "history": hist, "steps": steps, "stalled": True}
        if not np.isfinite(r) or r > blow_up * max(res0, 1e-300):
            return {"u": np.array(u0, float), "converged": False, "iterations": it, "residual": r, "history": hist, "steps": steps}
        du = solve(u, -R, free)
        if not np.all(np.isfinite(du)):
            return {"u": np.array(u0, float), "converged": False, "iterations": it, "residual": r, "history": hist, "steps": steps}
        e = abs(float(du[free] @ R[free]))
        e_ref = e if e_ref is None else e_ref
        s = 1.0
        if line_search:
            tried = []
            for _ in range(ls_max + 1):
                rn = float(np.linalg.norm(residual(u + s * du)[free]))
                tried.append(s)
                if np.isfinite(rn) and rn <= (1.0 - ls_c * s) * r:
                    break
                s *= 0.5
            else:
                s = tried[-1]  # nothing qualified: the smallest step that was evaluated
        steps.append(s)
        u = u + s * du
        if e_ref > 0.0 and e <= etol * e_ref:
            R = residual(u)
            r = float(np.linalg.norm(R[free]))
            hist.append(r)
            return {"u": u, "converged": True, "iterations": it + 1, "residual": r, "history": hist, "steps": steps}
    R = residual(u)
    r = float(np.linalg.norm(R[free]))
    hist.append(r)
    ok = r <= rtol * ref_norm
    return {"u": u if ok else np.array(u0, float), "converged": bool(ok), "iterations": max_it, "residual": r, "history": hist, "steps": steps}


def fit_offset_slope(lams, y) -> dict:
    """Least squares ``y = y0 + s lam`` (at least two distinct loads): ``y0`` is the load-independent part, ``s`` the departure per unit load, and
    ``resid`` the largest fit residual (``0`` for two points)."""
    lams, y = np.asarray(lams, float), np.asarray(y, float)
    if len(lams) < 2 or len(np.unique(lams)) < 2:
        raise ValueError("need two distinct loads")
    A = np.column_stack([np.ones_like(lams), lams])
    (y0, s), *_ = np.linalg.lstsq(A, y, rcond=None)
    return {"y0": float(y0), "slope": float(s), "resid": float(np.abs(A @ np.array([y0, s]) - y).max())}
