"""L5 two-way T2 cause (odd/tasks/l5-two-way.md S2 S5 S6, user L10): pure logic of the load-channel split and the twist reads.

No ``aeroelast`` import.  ``tools/l5tw_t2c_run.py`` runs the shell and BeamDyn, ``tools/l5tw_t2c_report.py`` turns the stored fields into
the tables; the definitions are fixed here, before any result is read.

**Channel split (per 0.5 m strip, the BeamDyn point-load station of ``l5_oneway_bd_parity.bin_rows``).**  The nodal production load ``f``
(coupling nodes only) of a bin ``k`` has the resultant ``F_k = sum f_i`` and the moment about the BeamDyn reference axis point
``r0_k`` (the key-point curve at the bin's mean z) ``M_k = sum (x_i - r0_k) x f_i``; ``bin_rows`` hands exactly ``(F_k, M_k)`` to BeamDyn.
With ``A_k`` the 6 x 3n matrix ``f -> (sum f_i, sum d_i x f_i)``, ``d_i = x_i - r0_k``, over the bin's coupling nodes:

* ``f_a = A+ (F_k, 0)``   force channel: the minimum-norm nodal load with resultant ``F_k`` at the reference axis and NO moment about it;
* ``f_b = A+ (0, M_k)``   moment channel: the minimum-norm pure couple (zero net force) with the moment ``M_k`` (pitching moment + the
  moment of the force about the axis, all three components; the span component is the torque);
* ``f_c = f - f_a - f_b`` residual: zero force and zero moment about the axis in every bin, i.e. everything BeamDyn cannot see
  (how the load sits on the section).

``f_a``, ``f_b`` depend only on the strip resultants, so two load realisations with equal ``(F_k, M_k)`` differ in ``f_c`` alone.  Static
linear response is additive: ``u(f) = u(f_a) + u(f_b) + u(f_c)`` exactly.

**Reads.**  ``chord_rotation``: in-plane rotation of the LE -> TE chord of a ring (end-region means, no fit); ``rigid_read_weights`` /
``rigid_read``: the equal-weight rigid-rotation read of a bin, exact for any rigid motion (bending included, tilted bins included).
"""

from __future__ import annotations

import numpy as np

STRIP_M = 0.5  # BeamDyn point-load strip [m] (l5_oneway_bd_parity.STRIP_M)


def _skew(d: np.ndarray) -> np.ndarray:
    """``skew(d) @ f == cross(d, f)``."""
    x, y, z = d
    return np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])


def bin_groups(X: np.ndarray, strip_m: float = STRIP_M) -> list[np.ndarray]:
    """Node index arrays per strip, ``floor(z / strip_m)`` ascending: the grouping of ``l5_oneway_bd_parity.bin_rows``."""
    k = np.floor(np.asarray(X, float)[:, 2] / strip_m).astype(int)
    return [np.flatnonzero(k == b) for b in np.unique(k)]


def bin_resultants(X, f3, r0_of_z, strip_m: float = STRIP_M):
    """``(z, F, M)`` per strip with a non-zero load, as ``bin_rows``: z = mean z of every node of the strip, M about ``r0_of_z(z)``."""
    X, f3 = np.asarray(X, float), np.asarray(f3, float)
    zs, Fs, Ms = [], [], []
    for m in bin_groups(X, strip_m):
        if not np.any(f3[m]):
            continue
        z = float(X[m, 2].mean())
        r0 = np.asarray(r0_of_z(z), float)
        zs.append(z)
        Fs.append(f3[m].sum(0))
        Ms.append(np.cross(X[m] - r0, f3[m]).sum(0))
    return np.array(zs), np.array(Fs), np.array(Ms)


def _constraint_matrix(d: np.ndarray) -> np.ndarray:
    """A (6, 3n): ``f (3n) -> (sum f_i, sum d_i x f_i)``."""
    n = len(d)
    A = np.zeros((6, 3 * n))
    for i in range(n):
        A[:3, 3 * i:3 * i + 3] = np.eye(3)
        A[3:, 3 * i:3 * i + 3] = _skew(d[i])
    return A


def split_loads(X, f3, support, r0_of_z, strip_m: float = STRIP_M):
    """``(f_a, f_b, f_c, info)``; every array (n, 3) on the full mesh, ``info`` the per-strip ``z, F, M`` (lists, loaded strips only).

    ``support`` is the boolean mask of the nodes that may carry load (the coupling nodes).  Raises when a loaded node is outside it or
    when a loaded strip cannot carry an arbitrary (force, moment) pair on its support nodes (``rank(A) < 6``): a split that does not
    reproduce the strip resultant would be a different load.
    """
    X, f3, support = np.asarray(X, float), np.asarray(f3, float), np.asarray(support, bool)
    if np.any(f3[~support]):
        raise ValueError("load on a node outside the support")
    fa, fb = np.zeros_like(f3), np.zeros_like(f3)
    zs, Fs, Ms = [], [], []
    for m in bin_groups(X, strip_m):
        if not np.any(f3[m]):
            continue
        z = float(X[m, 2].mean())
        r0 = np.asarray(r0_of_z(z), float)
        s = m[support[m]]
        d = X[s] - r0
        A = _constraint_matrix(d)
        if np.linalg.matrix_rank(A) < 6:
            raise ValueError(f"strip at z={z:.3f}: {len(s)} support nodes cannot carry an arbitrary force and moment")
        F = f3[m].sum(0)
        M = np.cross(X[m] - r0, f3[m]).sum(0)
        for target, rhs in ((fa, np.concatenate([F, np.zeros(3)])), (fb, np.concatenate([np.zeros(3), M]))):
            target[s] = np.linalg.lstsq(A, rhs, rcond=None)[0].reshape(-1, 3)
        zs.append(z), Fs.append(F), Ms.append(M)
    info = {"z": zs, "F": [f.tolist() for f in Fs], "M": [mm.tolist() for mm in Ms]}
    return fa, fb, f3 - fa - fb, info


def rigid_read_weights(X, r0_of_z, support, strip_m: float = STRIP_M):
    """Per strip ``(z, nodes, g)``: ``g (n, 3) = A+ (0, e_z)``; ``sum g_i . u_i`` is the equal-weight rigid-rotation read about ``+z``.

    Exact for any rigid motion ``u = t + w x (x - r0)`` (``sum g_i = 0``, ``sum d_i x g_i = e_z``  =>  ``sum g_i . u_i = w_z``), so
    a rigid bending rotation of a tilted strip reads zero and a rigid rotation about ``z`` reads itself.
    """
    X, support = np.asarray(X, float), np.asarray(support, bool)
    out = []
    for m in bin_groups(X, strip_m):
        s = m[support[m]]
        if len(s) < 4:
            continue
        z = float(X[m, 2].mean())
        d = X[s] - np.asarray(r0_of_z(z), float)
        A = _constraint_matrix(d)
        if np.linalg.matrix_rank(A) < 6:
            continue
        g = np.linalg.lstsq(A, np.array([0, 0, 0, 0, 0, 1.0]), rcond=None)[0].reshape(-1, 3)
        out.append((z, s, g))
    return out


def rigid_read(weights, U) -> tuple[np.ndarray, np.ndarray]:
    """``(z, theta)`` per strip of ``rigid_read_weights``: ``theta = sum g_i . u_i`` [rad]."""
    return (np.array([w[0] for w in weights]), np.array([float(np.sum(g * U[s])) for _, s, g in weights]))


def chord_rotation(X_ring, U_ring, frac: float = 0.02) -> float | None:
    """In-plane (xy) rotation [rad, about +z] of the ring's chord vector, end-region means of the two extremes along the principal axis.

    LE and TE are the means of the ring nodes within ``frac`` of the ring's extent of the two extremes of the projection on the
    principal in-plane axis (SVD of the centred xy coordinates); the vector between them is rotated by
    ``atan2((c0 x c)_z, c0 . c)`` with ``c = c0 + u_TE - u_LE`` projected on xy.  No least-squares fit, no weights.  A rigid bending
    rotation moves it only through the ring's own LE-TE z difference (``-theta_x dz``), reported by ``chord_dz_over_chord``.
    """
    X = np.asarray(X_ring, float)
    if len(X) < 4:
        return None
    xy = X[:, :2] - X[:, :2].mean(0)
    e1 = np.linalg.svd(xy, full_matrices=False)[2][0]
    p = xy @ e1
    ext = p.max() - p.min()
    if ext <= 0:
        return None
    a, b = p >= p.max() - frac * ext, p <= p.min() + frac * ext
    c0 = (X[a].mean(0) - X[b].mean(0))[:2]
    dc = (np.asarray(U_ring, float)[a].mean(0) - np.asarray(U_ring, float)[b].mean(0))[:2]
    c1 = c0 + dc
    return float(np.arctan2(c0[0] * c1[1] - c0[1] * c1[0], c0 @ c1))


def chord_dz_over_chord(X_ring, frac: float = 0.02) -> float | None:
    """``|z_TE - z_LE| / chord`` of the ring (the factor that turns a bending slope into the chord read's tilt leak)."""
    X = np.asarray(X_ring, float)
    if len(X) < 4:
        return None
    xy = X[:, :2] - X[:, :2].mean(0)
    e1 = np.linalg.svd(xy, full_matrices=False)[2][0]
    p = xy @ e1
    ext = p.max() - p.min()
    if ext <= 0:
        return None
    a, b = p >= p.max() - frac * ext, p <= p.min() + frac * ext
    return float(abs(X[a, 2].mean() - X[b, 2].mean()) / ext)


def closed_form_twist(z_eval, z_rows, t_rows, z_gj, gj, n_grid: int = 4001):
    """phi(z) = int_0^z T(s) / GJ(s) ds with the discrete torque ``T(s) = sum_{z_k > s} t_k`` and GJ interpolated linearly.

    ``z_rows`` / ``t_rows``: strip stations and their torques about the section axis; ``z_gj`` / ``gj`` the stiffness table.  Root clamp at
    z = 0.  Returns phi at ``z_eval`` [rad].
    """
    z_rows, t_rows = np.asarray(z_rows, float), np.asarray(t_rows, float)
    zz = np.linspace(0.0, float(max(np.max(z_eval), z_rows.max())), n_grid)
    T = np.array([t_rows[z_rows > s].sum() for s in zz])
    integrand = T / np.interp(zz, z_gj, gj)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(zz))])
    return np.interp(np.asarray(z_eval, float), zz, cum)


def shares(parts: dict[str, np.ndarray], total: np.ndarray) -> dict[str, float]:
    """Projection share of each additive part on the total: ``<p, total> / <total, total>`` (sums to 1 when ``sum parts = total``)."""
    t = np.asarray(total, float)
    den = float(t @ t)
    return {k: float(np.asarray(v, float) @ t) / den for k, v in parts.items()}
