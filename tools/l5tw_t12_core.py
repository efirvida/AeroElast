"""L5 two-way T12 (S8.1): pure helpers of the tip-cap comparison (numpy only, no ``aeroelast`` import).

    * ``rel_change``       ``a / b - 1`` (NaN-safe), the figure of every "False vs True" / "snapshot vs our src" row;
    * ``modes_slice``      modes ``lo..hi`` (1-based, inclusive) of an ascending eigenvalue list;
    * ``rotation_core``    maximum nodal rotation, its z and the extent of the core ``|theta| >= frac max`` (the L16 definition, frac 0.5);
    * ``map_dof_field``    a nodal DOF field moved from one mesh to another by node coordinates (only the loaded nodes must match);
    * ``barrier_summary``  last load reached and first load that failed in a continuation log;
    * ``md_table``         GitHub-flavoured markdown table from rows of equal length.
"""

from __future__ import annotations

import math

import numpy as np


def rel_change(a, b) -> float:
    """``a / b - 1``; NaN when either is not finite or ``b`` is zero."""
    try:
        a, b = float(a), float(b)
    except (TypeError, ValueError):
        return float("nan")
    if not (math.isfinite(a) and math.isfinite(b)) or b == 0.0:
        return float("nan")
    return a / b - 1.0


def modes_slice(values, lo: int = 5, hi: int = 8) -> list[float]:
    """Entries ``lo..hi`` (1-based, inclusive) of ``values``; shorter lists give what exists."""
    if lo < 1 or hi < lo:
        raise ValueError("need 1 <= lo <= hi")
    return [float(v) for v in list(values)[lo - 1 : hi]]


def rotation_core(rot, z, frac: float = 0.5) -> dict:
    """``rot`` nodal rotation magnitudes, ``z`` nodal span coordinate: ``{max_rot, z_at_max, node, core_n, core_z_min, core_z_max, core_threshold}``
    with the core = nodes with ``rot >= frac max_rot`` (L16: 0.5)."""
    rot, z = np.asarray(rot, float), np.asarray(z, float)
    if rot.shape != z.shape or rot.ndim != 1 or not len(rot):
        raise ValueError("rot and z must be 1-D of equal, non-zero length")
    if not 0.0 < frac <= 1.0:
        raise ValueError("frac must be in (0, 1]")
    k = int(np.argmax(rot))
    thr = frac * float(rot[k])
    core = np.nonzero(rot >= thr)[0]
    return {"max_rot": float(rot[k]), "z_at_max": float(z[k]), "node": k, "core_n": int(len(core)), "core_z_min": float(z[core].min()),
            "core_z_max": float(z[core].max()), "core_threshold": thr}


def map_dof_field(X_src, f_src, X_dst, dpn: int = 6, tol: float = 1e-6) -> np.ndarray:
    """``f_src`` (``len(X_src) * dpn``) on the ``X_dst`` mesh: every source node with a non-zero block goes to its nearest destination node, which must be
    within ``tol`` and used once (a ``ValueError`` otherwise); every other destination DOF is zero.  Node numbering and the extra nodes of either mesh do not matter."""
    from scipy.spatial import cKDTree  # noqa: PLC0415

    X_src, X_dst, f_src = np.asarray(X_src, float), np.asarray(X_dst, float), np.asarray(f_src, float)
    if f_src.size != len(X_src) * dpn:
        raise ValueError("f_src length is not len(X_src) * dpn")
    blocks = f_src.reshape(len(X_src), dpn)
    nz = np.nonzero(np.any(blocks != 0.0, axis=1))[0]
    dist, idx = cKDTree(X_dst).query(X_src[nz])
    if len(nz) and dist.max() > tol:
        raise ValueError(f"a loaded source node has no destination node within {tol:g} m (max distance {dist.max():.3e})")
    if len(np.unique(idx)) != len(idx):
        raise ValueError("two loaded source nodes map to the same destination node")
    out = np.zeros((len(X_dst), dpn))
    out[idx] = blocks[nz]
    return out.ravel()


def barrier_summary(attempts) -> dict:
    """``attempts``: dicts ``{"lam": float, "converged": bool}`` (optionally ``"budget_exhausted": True`` for a corrector that never ran) in the order they were
    tried.  The barrier bracket is ``(last_converged, first_failed_above)``: the largest converged load and the smallest load above it at which Newton genuinely
    failed (budget-exhausted attempts are counted in ``n_budget_exhausted`` and never bound the bracket); ``None`` when absent."""
    attempts = list(attempts)
    ran = [a for a in attempts if not a.get("budget_exhausted")]
    ok = [float(a["lam"]) for a in ran if a["converged"]]
    last = max(ok) if ok else None
    bad = [float(a["lam"]) for a in ran if not a["converged"] and (last is None or float(a["lam"]) > last)]
    return {"last_converged": last, "first_failed_above": min(bad) if bad else None, "n_attempts": len(ran), "n_failed": sum(1 for a in ran if not a["converged"]),
            "n_budget_exhausted": len(attempts) - len(ran)}


def md_table(header, rows) -> str:
    """Markdown table; every row must have ``len(header)`` cells (floats are not formatted here)."""
    header = [str(h) for h in header]
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    for r in rows:
        if len(r) != len(header):
            raise ValueError(f"row has {len(r)} cells, header {len(header)}")
        lines.append("| " + " | ".join(str(c) for c in r) + " |")
    return "\n".join(lines)
