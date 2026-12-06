"""L5 two-way T5d (odd/tasks/l5-two-way.md S5 S2, L27): pure helpers of the flap / edge / twist diagnosis.

No PETSc, no preCICE, no mesh generation.  The definitions are fixed here, before any result is read.

**Common definition of the section quantities** (both codes, one definition):

* *flap* / *edge* at span ``z``: displacement of the BeamDyn reference-axis point of the section, in the blade frame (BeamDyn
  ``x`` = flap, positive downwind; BeamDyn ``y`` = edge; mesh ``(x, y)`` -> BeamDyn ``(y, -x)``), **relative to the undeformed blade**.
  OpenFAST: ``B1N###_TDxr`` / ``_TDyr`` (``B1TipTDxr`` / ``_TDyr`` at the tip node).  Ours: the section's rigid-section fit of the nodal
  displacement evaluated at the reference-axis point (:func:`axis_displacement`), not the displacement of one surface node.
* *twist* at span ``z``: rotation of the section about the blade span axis, mesh sense (OpenFAST ``B1N###_RDzr`` as ``4 atan(c/4)``;
  ours the production section rotation of the strip ring, ``(twist_def - twist_ref) / sense``).
* *load* per unit blade length: CCBlade ``Np`` (normal to the coned blade axis) = AeroDyn ``Fx``, ``Tp`` = ``Fy``, ``Mp`` = ``Mm`` (about the
  aerodynamic centre); ``Fx`` integrates to the rotor thrust as ``T = sum Fx cos(cone) ds`` (checked against ``RtAeroFxh`` to 3e-5).

**Telescoping split** (:func:`telescope`): the reported gap OpenFAST - ours of a quantity is the exact sum of the steps of the chain
OpenFAST -> BeamDyn(AeroDyn loads) -> BeamDyn(our loads) -> shell(our loads) -> ours (the same chain through the shell loads is built by
:func:`telescope_via_shell`); each step changes ONE ingredient (closure of the reference, load, structure, closure of ours).
"""

from __future__ import annotations

import numpy as np

# ---------------------------------------------------------------------------------------------------------------
# windows and means
# ---------------------------------------------------------------------------------------------------------------


def last_rev_times(t_end: float, t_rev: float, dt: float = 0.01) -> list[float]:
    """Window times of the whole revolution ``(t_end - t_rev, t_end]`` on the ``dt`` grid, ascending (the grid of the participant output dirs)."""
    hi = int(round(t_end / dt))
    n = int(round(t_rev / dt))
    if n <= 0 or hi - n < 0:
        raise ValueError(f"revolution of {n} windows does not fit before t_end {t_end}")
    return [round((hi - k) * dt, 6) for k in range(n)][::-1]


class RunningMean:
    """Streaming mean of equally weighted arrays (one revolution of window fields never sits in memory at once)."""

    def __init__(self):
        self.n = 0
        self.sum = None

    def add(self, a) -> None:
        a = np.asarray(a, float)
        self.sum = a.copy() if self.sum is None else self.sum + a
        self.n += 1

    def mean(self) -> np.ndarray:
        if self.n == 0:
            raise ValueError("empty mean")
        return self.sum / self.n


# ---------------------------------------------------------------------------------------------------------------
# section kinematics on the mesh
# ---------------------------------------------------------------------------------------------------------------


def ring_groups(z, tol: float = 1e-5, min_nodes: int = 8) -> list[tuple[float, np.ndarray]]:
    """Node index groups of equal span coordinate ``z`` (planar sections of the gmsh blade): ``[(z_mean, idx)]`` ascending, groups below ``min_nodes`` dropped."""
    z = np.asarray(z, float)
    order = np.argsort(z, kind="stable")
    out, start = [], 0
    zs = z[order]
    for k in range(1, len(z) + 1):
        if k == len(z) or zs[k] - zs[k - 1] > tol:
            idx = order[start:k]
            if len(idx) >= min_nodes:
                out.append((float(z[idx].mean()), np.sort(idx)))
            start = k
    return out


def affine_fit_xy(X, U) -> tuple[np.ndarray, np.ndarray]:
    """Least-squares ``U_xy ~ [dx, dy, 1] @ coef`` over a section (``dx = x - cx``); returns ``(coef (3, 2), centroid (2,))``."""
    X = np.asarray(X, float)
    U = np.asarray(U, float)
    c = X[:, :2].mean(0)
    A = np.column_stack([X[:, :2] - c, np.ones(len(X))])
    coef, *_ = np.linalg.lstsq(A, U[:, :2], rcond=None)
    return coef, c


def axis_displacement(X, U, r0_xy) -> np.ndarray:
    """In-plane displacement ``(ux, uy)`` of the section's reference-axis point ``r0_xy`` by the rigid-section (affine) fit of the nodal displacement."""
    coef, c = affine_fit_xy(X, U)
    return np.array([*(np.asarray(r0_xy, float) - c), 1.0]) @ coef


def section_rotation_z(X, U) -> float:
    """Equal-weight in-plane rotation about ``+z`` of the section [rad]: ``(d uy/dx - d ux/dy) / 2`` of the affine fit (exact for a rigid rotation)."""
    coef, _ = affine_fit_xy(X, U)
    return float(0.5 * (coef[0, 1] - coef[1, 0]))


def rigid_slab_fit(X, U, r0) -> tuple[np.ndarray, np.ndarray]:
    """Least-squares rigid motion ``u_i = t + w x (x_i - r0)`` of a slab of nodes: returns ``(t (3,), w (3,))``, ``t`` = displacement of the point ``r0``.

    Exact for any small rigid motion of the slab (bending slope included), so ``w_z`` is the section twist without bending leakage; the slab
    needs non-collinear nodes in 3D (rank 6).
    """
    X = np.asarray(X, float)
    U = np.asarray(U, float)
    d = X - np.asarray(r0, float)
    n = len(X)
    A = np.zeros((3 * n, 6))
    for k in range(3):
        A[k::3, k] = 1.0
    # u = t + w x d  ->  rows: (w x d)_x = w_y d_z - w_z d_y, _y = w_z d_x - w_x d_z, _z = w_x d_y - w_y d_x
    A[0::3, 4], A[0::3, 5] = d[:, 2], -d[:, 1]
    A[1::3, 5], A[1::3, 3] = d[:, 0], -d[:, 2]
    A[2::3, 3], A[2::3, 4] = d[:, 1], -d[:, 0]
    if np.linalg.matrix_rank(A) < 6:
        raise ValueError("slab cannot define a rigid motion (rank < 6)")
    sol, *_ = np.linalg.lstsq(A, U.reshape(-1), rcond=None)
    return sol[:3], sol[3:]


def slab_groups(z, width: float = 0.5, min_nodes: int = 24) -> list[tuple[float, np.ndarray]]:
    """Node index groups ``floor(z / width)`` ascending (the 0.5 m BeamDyn point-load strips): ``[(z_mean, idx)]``, groups below ``min_nodes`` dropped."""
    z = np.asarray(z, float)
    k = np.floor(z / width).astype(int)
    return [(float(z[k == b].mean()), np.flatnonzero(k == b)) for b in np.unique(k) if (k == b).sum() >= min_nodes]


def interp_profile(z, values, zq) -> np.ndarray:
    """Linear interpolation of a section profile at ``zq`` (``z`` strictly increasing; outside the range raises: no silent clamping)."""
    z = np.asarray(z, float)
    zq = np.atleast_1d(np.asarray(zq, float))
    if np.any(np.diff(z) <= 0):
        raise ValueError("z must be strictly increasing")
    if zq.min() < z[0] - 1e-9 or zq.max() > z[-1] + 1e-9:
        raise ValueError(f"query [{zq.min():.3f}, {zq.max():.3f}] outside the profile [{z[0]:.3f}, {z[-1]:.3f}]")
    return np.interp(zq, z, np.asarray(values, float))


def extrapolate_to(z, values, zq: float) -> float:
    """Value of a profile at ``zq`` slightly beyond the last section: linear continuation of its last two points (the 0.5 m tip cap region)."""
    z = np.asarray(z, float)
    v = np.asarray(values, float)
    if zq <= z[-1]:
        return float(interp_profile(z, v, zq)[0])
    return float(v[-1] + (zq - z[-1]) * (v[-1] - v[-2]) / (z[-1] - z[-2]))


# ---------------------------------------------------------------------------------------------------------------
# frames
# ---------------------------------------------------------------------------------------------------------------


def cone_rotation(precone_deg: float) -> np.ndarray:
    """``aeroelast.core.mesh.cone.cone_rotation`` re-stated (``R_x(-precone)``; deck sign, negative = tip upwind = -y); the test pins both."""
    c = float(precone_deg)
    if c == 0.0:
        return np.eye(3)
    a = np.radians(-c)
    ca, sa = np.cos(a), np.sin(a)
    return np.array([[1.0, 0.0, 0.0], [0.0, ca, -sa], [0.0, sa, ca]])


def to_blade_frame_vectors(v, precone_deg: float) -> np.ndarray:
    """Rotor-frame vectors (rows) as blade-frame components of the coned blade: ``R^T v``."""
    return np.asarray(v, float) @ cone_rotation(precone_deg)


def to_blade_frame_points(X, precone_deg: float, center) -> np.ndarray:
    """Coned-mesh points (rows) in the straight blade frame: ``center + R^T (X - center)``."""
    c = np.asarray(center, float)
    return c + (np.asarray(X, float) - c) @ cone_rotation(precone_deg)


def mesh_to_bd(v) -> np.ndarray:
    """Mesh components (rows) -> BeamDyn blade-frame components (``twist_p1.MESH_TO_BD``): ``(x, y, z) -> (y, -x, z)``."""
    v = np.asarray(v, float)
    return np.column_stack([v[..., 1], -v[..., 0], v[..., 2]])


# ---------------------------------------------------------------------------------------------------------------
# loads
# ---------------------------------------------------------------------------------------------------------------


def cum_from_tip(r, q, dr) -> np.ndarray:
    """Cumulative integral ``sum_{r_j >= r_i} q_j dr_j`` from the tip inward (strip values times strip widths)."""
    return np.cumsum((np.asarray(q, float) * np.asarray(dr, float))[::-1])[::-1]


def ad_to_strips(r_strip, r_ad, *series) -> list[np.ndarray]:
    """AeroDyn node series (at hub-datum radii ``r_ad``) linearly interpolated to the BEM strip radii ``r_strip``; outside the node range raises."""
    r_strip = np.asarray(r_strip, float)
    r_ad = np.asarray(r_ad, float)
    if r_strip.min() < r_ad.min() - 1e-9 or r_strip.max() > r_ad.max() + 1e-9:
        raise ValueError(f"strips [{r_strip.min():.3f}, {r_strip.max():.3f}] outside the AeroDyn nodes [{r_ad.min():.3f}, {r_ad.max():.3f}]")
    return [np.interp(r_strip, r_ad, np.asarray(s, float)) for s in series]


def thrust_from_blade_normal(fx, ds, cone_deg: float, n_blades: int = 3) -> float:
    """Rotor thrust of per-length blade-normal loads: ``n_b sum fx cos(cone) ds`` (CCBlade / AeroDyn convention)."""
    return float(n_blades * np.sum(np.asarray(fx, float) * np.asarray(ds, float)) * np.cos(np.radians(cone_deg)))


# ---------------------------------------------------------------------------------------------------------------
# percentages and the telescoping split
# ---------------------------------------------------------------------------------------------------------------


def pct(x: float, ref: float) -> float:
    """``100 (x / ref - 1)``."""
    if ref == 0.0:
        raise ZeroDivisionError("reference is zero")
    return 100.0 * (x / ref - 1.0)


def telescope(of: float, bd_ad: float, bd_ours: float, sh_ours: float, ours: float) -> dict:
    """Exact split of ``of - ours`` along OpenFAST -> BeamDyn(AeroDyn loads) -> BeamDyn(our loads) -> shell(our loads) -> ours.

    ``of`` / ``ours``: the two reported (coupled) values in the common definition; ``bd_ad`` / ``bd_ours``: BeamDyn under the AeroDyn / our mean
    loads; ``sh_ours``: our shell under our mean loads.  The four steps add to ``of - ours`` identically.

    * ``ref_closure``  = of - bd_ad       what a static BeamDyn under the AeroDyn mean loads does not reproduce of the OpenFAST coupled value;
    * ``load``         = bd_ad - bd_ours  the load difference, on one structure;
    * ``structure``    = bd_ours - sh_ours the structure difference, under one load;
    * ``ours_closure`` = sh_ours - ours   what the static shell under our mean loads does not reproduce of our coupled value.
    """
    steps = {"ref_closure": of - bd_ad, "load": bd_ad - bd_ours, "structure": bd_ours - sh_ours, "ours_closure": sh_ours - ours}
    total = of - ours
    if abs(sum(steps.values()) - total) > 1e-9 * max(1.0, abs(total), abs(of), abs(ours)):
        raise AssertionError("telescoping steps do not add up")  # pragma: no cover - identity
    return {"total": total, **steps}


def telescope_via_shell(of: float, bd_ad: float, sh_ad: float, sh_ours: float, ours: float) -> dict:
    """The same split through the shell: OpenFAST -> BeamDyn(AD) -> shell(AD) -> shell(ours) -> ours (structure first, then load)."""
    steps = {"ref_closure": of - bd_ad, "structure": bd_ad - sh_ad, "load": sh_ad - sh_ours, "ours_closure": sh_ours - ours}
    return {"total": of - ours, **steps}


def shares(split: dict, keys=("ref_closure", "load", "structure", "ours_closure")) -> dict[str, float]:
    """Each step as a fraction of the total gap (sums to 1); ``nan`` when the total is zero."""
    t = split["total"]
    return {k: (split[k] / t if t != 0.0 else float("nan")) for k in keys}


def definition_shift(reported: float, common: float) -> float:
    """What the definition changes in one code's number: ``common - reported``."""
    return common - reported


def rel_dict(case: dict, ref: dict) -> dict:
    """Percent change of every shared key of ``case`` relative to ``ref`` (thrust / torque / power of a BEM evaluation vs the rigid blade)."""
    return {k: pct(case[k], ref[k]) for k in ref if k in case}


def channel_swap_effects(base: dict, swapped: dict[str, dict]) -> dict[str, dict]:
    """Change in percentage points of each quantity when ONE channel of ``base`` (a flexible-minus-rigid delta dict, %) is replaced: ``swapped[ch] - base``."""
    return {ch: {k: swapped[ch][k] - base[k] for k in base} for ch in swapped}


def chain_split(names, values) -> dict:
    """Exact split of ``values[0] - values[-1]`` along a chain of evaluations: step ``names[i] = values[i] - values[i + 1]`` (one ingredient changes per step).

    ``names`` has ``len(values) - 1`` entries; the result carries ``total`` and every step, and the steps add up to the total identically.
    """
    values = [float(v) for v in values]
    if len(names) != len(values) - 1:
        raise ValueError(f"{len(names)} names for {len(values)} chain values")
    out = {n: values[i] - values[i + 1] for i, n in enumerate(names)}
    out["total"] = values[0] - values[-1]
    return out
