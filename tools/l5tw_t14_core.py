"""L5 two-way T14 (odd/tasks/l5-two-way.md S5 S2, L32-L33): pure helpers of the 0.6 R linear-structure twist split.

No PETSc, no preCICE, no BeamDyn, no mesh.  The question: under the SAME T5f mean loads and the SAME cone, linear BeamDyn (SONATA 6x6) twists ~0.23 deg more
nose-down at r/R 0.6 than our linear rotating shell.  Both models are linear in the load (BeamDyn at scale 0.01, rescaled), so the load-induced twist is an exact
sum over any split of the load into statically-defined parts, and ``gap = BD - shell`` splits the same way.

**The split of the per-strip wrench (F, M about the BeamDyn reference axis, 0.5 m strips, ``l5_oneway_bd_parity.bin_rows``) by section RESULTANT.**  The section
moment ``M(z) = sum_{outboard} [M_j + (r_j - r(z)) x F_j]`` about the reference-axis point ``r(z)`` carries the lever arms of the transverse forces about the CURVED axis
(prebend 4 m at the tip: an edge force 40 m outboard of a section acts at a 2 m lateral arm, i.e. a torque of the order of the aerodynamic pitching moment), so the
torque is not the strip ``M_z``.  Three states, each a wrench both models can take, adding up to the strip wrench exactly (:func:`wrench_groups`):

* ``torque``  point couples along the axis tangent whose moment resultant is the TORQUE ``M(z) . t(z)`` of every section and whose shear force is zero -> pure torsion ->
              (a) torsional stiffness;
* ``bend``    point couples whose moment resultant is the BENDING part ``M - (M . t) t`` -> the twist under a pure bending state -> (b) bend-twist coupling (including the
              read of the global z-rotation of a bent, prebent blade);
* ``shear``   the strip forces and what remains of the strip moments, ``[F, M - couples]``: zero moment resultant (interval mean, exactly) at every section, only the shear
              and axial force left -> the twist is the shear-twist coupling, where the elastic (shear-centre) axis sits relative to the reference axis (SONATA K16 / K26) ->
              (c) the axis the force acts about.

The SHELL carries the load as nodal forces; the BeamDyn point loads see only the strip resultants.  The shell groups are the minimum-norm nodal realisation of each wrench
(:func:`distribute_wrench`); what the production nodal field carries beyond its own minimum-norm realisation (``intro``: zero net wrench per strip, the load-introduction
distribution of L12) is shell-only.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np

MARK = "DISTRIBUTED PROPERTIES"
GROUPS = ("torque", "bend", "shear")
R_ROTOR = 120.97  # m, hub datum 3.97 + blade 117 (l5-two-way L7)
R_HUB = 3.97


def z_at(rR: float) -> float:
    """Blade span coordinate of rotor fraction ``rR`` (``z = rR R - hub``)."""
    return rR * R_ROTOR - R_HUB


# ---------------------------------------------------------------------------------------------------------------
# BeamDyn blade file (properties block) read / modify / write
# ---------------------------------------------------------------------------------------------------------------


def parse_blade(text: str) -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray]:
    """``(header lines up to and including the marker, eta (n,), K (n,6,6), M (n,6,6))`` of a BeamDyn blade file."""
    lines = text.splitlines()
    k0 = next((i for i, ln in enumerate(lines) if MARK in ln), None)
    if k0 is None:
        raise ValueError(f"no '{MARK}' line in the blade file")
    body = [ln for ln in lines[k0 + 1:] if ln.strip()]
    if len(body) % 13 != 0:
        raise ValueError(f"properties block of {len(body)} non-blank lines is not a multiple of 13 (eta + 6 K + 6 M)")
    eta, K, M = [], [], []
    for s in range(len(body) // 13):
        blk = body[13 * s:13 * (s + 1)]
        if len(blk[0].split()) != 1:
            raise ValueError(f"station {s}: expected a single eta value, got {blk[0]!r}")
        eta.append(float(blk[0]))
        K.append([[float(v) for v in ln.split()] for ln in blk[1:7]])
        M.append([[float(v) for v in ln.split()] for ln in blk[7:13]])
    return lines[: k0 + 1], np.array(eta), np.array(K), np.array(M)


def format_blade(head: list[str], eta, K, M) -> str:
    """The inverse of :func:`parse_blade` in the layout of ``l5tw_t3_blade.write_blade`` (full precision, one blank line after each matrix)."""
    def fmt(A):
        return ["\t " + " \t ".join(f"{v:.16e}" for v in r) for r in A]

    out = list(head)
    for e, k, m in zip(eta, K, M, strict=True):
        out += [f"\t {e:.6f} ", *fmt(k), "", *fmt(m), ""]
    return "\n".join(out) + "\n"


def modify_blade(text: str, fn: Callable[[np.ndarray, np.ndarray, np.ndarray], tuple[np.ndarray, np.ndarray]]) -> str:
    """Blade file text with ``(K, M) = fn(eta, K, M)`` applied to the whole properties block (header kept verbatim)."""
    head, eta, K, M = parse_blade(text)
    K2, M2 = fn(eta, K.copy(), M.copy())
    if K2.shape != K.shape or M2.shape != M.shape:
        raise ValueError("the modifier changed the block shapes")
    return format_blade(head, eta, K2, M2)


def zero_twist_coupling(eta, K, M):
    """K with the torsion row/column off-diagonals (shear-twist K16, K26 and the bend-twist / extension-twist K36, K46, K56) set to zero."""
    K[:, :5, 5] = 0.0
    K[:, 5, :5] = 0.0
    return K, M


def zero_shear_twist(eta, K, M):
    """K with only the shear-twist couplings (K16, K26) zeroed (the reference axis becomes the shear centre)."""
    K[:, :2, 5] = 0.0
    K[:, 5, :2] = 0.0
    return K, M


def scale_shear_twist(factor: float) -> Callable:
    """Modifier scaling the shear-twist couplings K16, K26 (the shear-centre offsets K16/K11, K26/K22) by ``factor``; K11, K22, K66 stay."""
    def fn(eta, K, M):
        K[:, :2, 5] *= factor
        K[:, 5, :2] *= factor
        return K, M

    return fn


def zero_ext_bend(eta, K, M):
    """K with the extension-bending couplings (K34, K35) zeroed (the reference axis becomes the tension centre)."""
    K[:, 2, 3:5] = 0.0
    K[:, 3:5, 2] = 0.0
    return K, M


def diag_only(eta, K, M):
    """K reduced to its diagonal (every coupling off)."""
    return np.stack([np.diag(np.diag(k)) for k in K]), M


def zero_mass_offsets(eta, K, M):
    """M reduced to its diagonal: the centre of mass sits on the reference axis (M16, M26, M34, M35 and the inertia products off)."""
    return K, np.stack([np.diag(np.diag(m)) for m in M])


def scale_torsion(z_stations, z_profile, factor_profile) -> Callable:
    """Modifier scaling K66 ONLY (K16, K26 stay as they are) at the stations by ``factor(z)`` interpolated from the profile."""
    z_stations = np.asarray(z_stations, float)

    def fn(eta, K, M):
        f = np.interp(z_stations, np.asarray(z_profile, float), np.asarray(factor_profile, float))
        K[:, 5, 5] *= f
        return K, M

    return fn


def sonata_offsets(K) -> dict[str, np.ndarray]:
    """Per-station shear-twist and extension-bend offsets implied by the 6x6 [m]: K16/K11, K26/K22 (shear-centre offsets) and K34/K33, K35/K33 (tension-centre offsets)."""
    K = np.asarray(K, float)
    return {"k16_k11": K[:, 0, 5] / K[:, 0, 0], "k26_k22": K[:, 1, 5] / K[:, 1, 1], "k34_k33": K[:, 2, 3] / K[:, 2, 2], "k35_k33": K[:, 2, 4] / K[:, 2, 2]}


# ---------------------------------------------------------------------------------------------------------------
# wrench groups
# ---------------------------------------------------------------------------------------------------------------


def moment_resultants(r, F, M, r_root) -> tuple[np.ndarray, np.ndarray]:
    """Moment resultants of the strip wrenches about the reference-axis point of every station: ``(M_plus, M_minus)``, both ``(n + 1, 3)`` for stations ``0 .. n``
    (station 0 = root point ``r_root``, no load; station i = strip i with axis point ``r[i - 1]``).

    ``M_plus[i] = sum_{j > i} [M_j + (r_j - r_i) x F_j]`` just outboard of station i, ``M_minus[i] = M_plus[i] + M_i`` just inboard of it (the strip moment is applied there; its
    own force has no arm).  Between stations the moment is linear (no load in between), so its mean over the interval ``(i - 1, i)`` is ``(M_plus[i - 1] + M_minus[i]) / 2``.
    """
    r = np.asarray(r, float)
    F = np.asarray(F, float)
    M = np.asarray(M, float)
    n = len(r)
    pts = np.vstack([np.asarray(r_root, float)[None, :], r])
    Mp = np.zeros((n + 1, 3))
    Mm = np.zeros((n + 1, 3))
    for i in range(n + 1):
        sel = np.arange(i, n)  # strips j = i + 1 .. n  ->  0-based rows i .. n - 1
        Mp[i] = (M[sel] + np.cross(r[sel] - pts[i], F[sel])).sum(0) if len(sel) else 0.0
        Mm[i] = Mp[i] + (M[i - 1] if i >= 1 else 0.0)
    return Mp, Mm


def couples_from_mean_moment(Mc) -> np.ndarray:
    """Point couples ``C_b`` (n, 3) at the stations whose moment resultant on interval b is ``Mc_b``: ``sum_{j >= b} C_j = Mc_b``, i.e. ``C_b = Mc_b - Mc_{b+1}``, ``Mc_{n+1} = 0``."""
    Mc = np.asarray(Mc, float)
    return Mc - np.vstack([Mc[1:], np.zeros((1, 3))])


def wrench_groups(r, F, M, t_mid, r_root) -> dict[str, np.ndarray]:
    """The three groups of the per-strip wrench, each ``(n, 6) = [F (3), M (3)]`` in the frame of the inputs; they sum to ``[F, M]`` exactly.

    ``t_mid`` (n, 3): unit axis tangent at the middle of each interval (b - 1, b); the torque of an interval is ``Mc . t_mid``.
    """
    r = np.asarray(r, float)
    Mp, Mm = moment_resultants(r, F, M, r_root)
    Mc = 0.5 * (Mp[:-1] + Mm[1:])
    t_mid = np.asarray(t_mid, float)
    tau = np.einsum("ij,ij->i", Mc, t_mid)
    Mt = tau[:, None] * t_mid
    ct = couples_from_mean_moment(Mt)
    cb = couples_from_mean_moment(Mc - Mt)
    n = len(r)
    g = {k: np.zeros((n, 6)) for k in GROUPS}
    g["torque"][:, 3:6] = ct
    g["bend"][:, 3:6] = cb
    g["shear"][:, 0:3] = np.asarray(F, float)
    g["shear"][:, 3:6] = np.asarray(M, float) - ct - cb
    return g


def distribute_wrench(X, r0, F, M) -> np.ndarray:
    """Minimum-norm nodal forces ``f (n, 3)`` at the points ``X`` with resultant ``F`` and moment ``M`` about ``r0`` (``sum f = F``, ``sum (x - r0) x f = M``)."""
    X = np.asarray(X, float)
    n = len(X)
    d = X - np.asarray(r0, float)
    G = np.zeros((6, 3 * n))
    for k in range(3):
        G[k, k::3] = 1.0
    # (d x f)_x = d_y f_z - d_z f_y ; _y = d_z f_x - d_x f_z ; _z = d_x f_y - d_y f_x
    G[3, 2::3], G[3, 1::3] = d[:, 1], -d[:, 2]
    G[4, 0::3], G[4, 2::3] = d[:, 2], -d[:, 0]
    G[5, 1::3], G[5, 0::3] = d[:, 0], -d[:, 1]
    w = np.concatenate([np.asarray(F, float), np.asarray(M, float)])
    if np.linalg.matrix_rank(G) < 6:
        raise ValueError("the node set cannot realise a general wrench (rank < 6)")
    lam = np.linalg.solve(G @ G.T, w)
    return (G.T @ lam).reshape(n, 3)


def axis_tangent(ref_axis: Callable[[np.ndarray], np.ndarray], z, h: float = 0.25) -> np.ndarray:
    """Unit tangent (n, 3) of the reference axis ``z -> points (n, 3)`` at the spans ``z`` (central difference over ``2 h``)."""
    z = np.asarray(z, float)
    d = ref_axis(z + h) - ref_axis(z - h)
    return d / np.linalg.norm(d, axis=1, keepdims=True)


def section_resultants(ref_axis: Callable[[np.ndarray], np.ndarray], z, F, M, z0: float) -> dict:
    """Resultants just inboard of ``z0`` of the strip wrenches (``F``, ``M`` at the spans ``z``) outboard of it, about the axis point of ``z0``: shear V, moment, torque ``M . t``, bending."""
    z = np.asarray(z, float)
    F = np.asarray(F, float)
    M = np.asarray(M, float)
    sel = z > z0
    r = ref_axis(z)
    r0 = ref_axis(np.array([z0]))[0]
    m = (M[sel] + np.cross(r[sel] - r0, F[sel])).sum(0)
    t0 = axis_tangent(ref_axis, np.array([z0]))[0]
    tau = float(m @ t0)
    return {"V_N": F[sel].sum(0).tolist(), "M_Nm": m.tolist(), "torque_Nm": tau, "bending_Nm": (m - tau * t0).tolist(), "strip_Mz_only_Nm": float(M[sel][:, 2].sum()), "z0": float(z0)}


def at_fracs(z, twist_deg, fracs) -> dict[str, float]:
    """Linear interpolation of a twist profile [deg] at ``z_at(x)`` for the rotor fractions ``x`` (raises outside the profile: no clamping)."""
    z = np.asarray(z, float)
    zq = np.array([z_at(x) for x in fracs])
    if np.any(np.diff(z) <= 0):
        raise ValueError("z must be strictly increasing")
    if zq.min() < z[0] - 1e-9 or zq.max() > z[-1] + 1e-9:
        raise ValueError(f"query [{zq.min():.3f}, {zq.max():.3f}] outside the profile [{z[0]:.3f}, {z[-1]:.3f}]")
    return {str(x): float(np.interp(q, z, np.asarray(twist_deg, float))) for x, q in zip(fracs, zq, strict=True)}


# ---------------------------------------------------------------------------------------------------------------
# reads
# ---------------------------------------------------------------------------------------------------------------


def local_slope(z, y, z0: float, half: float) -> float:
    """Slope of ``y(z)`` by least squares over ``|z - z0| <= half`` (needs >= 3 points)."""
    z = np.asarray(z, float)
    y = np.asarray(y, float)
    m = np.abs(z - z0) <= half
    if m.sum() < 3:
        raise ValueError(f"only {int(m.sum())} points within +-{half} of {z0}")
    return float(np.polyfit(z[m], y[m], 1)[0])


def torsion_stiffness(z, twist_deg, torque: float, z0: float, half: float) -> float:
    """Equivalent GJ [N m^2] at ``z0`` of a uniform-torque response: ``T / (d theta / dz)`` with the twist in degrees."""
    s = local_slope(z, np.radians(np.asarray(twist_deg, float)), z0, half)
    return float(torque / s)


def share_table(gap_parts: dict[str, float], gap_total: float) -> list[tuple[str, float, float]]:
    """``[(name, value, share of gap_total)]`` in the input order; the shares of an exact split add to 1 (``gap_total`` must be nonzero)."""
    if gap_total == 0.0:
        raise ValueError("zero total gap has no shares")
    return [(k, float(v), float(v / gap_total)) for k, v in gap_parts.items()]
