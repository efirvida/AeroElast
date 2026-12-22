"""L5 two-way T98 (odd/tasks/l5-two-way.md S5 S6 S12; pre-set ``logs/l5_twoway/t98/README.md``): the in-plane rigid-section constraint on an assembled shell system.

Hypothesis under test (the parent's, T96 / T97): the shell reproduces only ~14 % of the BeamDyn (SONATA style 0R) shear-twist response because its cross-section
distorts in its own plane (no ribs), while a 6x6 beam and the thin-wall shear-flow theory both assume a section that is rigid in its plane.  This module builds the
constraint; ``tools/l5tw_t98_run.py`` solves with and without it; ``tools/l5tw_t98_report.py`` reads the result.

**The constraint is an exact elimination, not a penalty.**  For every station (a set of section nodes) the in-plane displacements of its nodes are those of a rigid body
motion of the ring: three station parameters ``(a, b, omega)`` -- two translations along ``e1``, ``e2`` (the section plane, normal to the span axis ``n``) and the rotation about
``n`` -- and the ring's rotation ``(phi1, phi2)`` about the two in-plane axes, taken as the MEAN of the nodal rotations of the station (no further unknown):

    u_i = n q_i + e1 (a - omega y_i + phi2 delta_i) + e2 (b + omega x_i - phi1 delta_i),   theta_i = n omega + e1 phi1_i + e2 phi2_i,   (phi1, phi2) = mean_j (phi1_j, phi2_j),

with ``(x_i, y_i, delta_i)`` the coordinates of node ``i`` about the station centroid.  ``delta_i`` runs along the span axis: the rings of the unstructured skin are helices of one
turn (up to 0.6 m in z), so a ring rotated about an in-plane axis moves its nodes in plane by ``delta_i`` times the rotation; leaving that term out ties the ring to zero relative
bending slope and over-stiffens a bent blade by a factor 3 (README addendum 2, unit test on a skewed tube).  ``q_i`` (the displacement along the span axis: warping) and the nodal
rotations ``phi1_i``, ``phi2_i`` stay free at every node; the rotation about the span axis is the ring's own rotation ``omega`` (a ring whose circumferential bending rotation
differed from it would be bending in its plane, i.e. ovalising).  ``T`` maps the active unknowns to the full dof vector and ``K_B = T^t K T`` is the system the constraint leaves.
There is no penalty value to choose and none to vary: the constraint holds to round-off.

The active unknowns live in the SAME dof layout as the full system (the 6 slots of a section node hold ``q, phi1_i, phi2_i`` in slots 0-2 and, on the first node of the station
only, ``a, b, omega`` in slots 3-5; the other slots are inactive), so the project's own solver ``run_s5_oneway.solve_static`` and the factored variant below take ``K_B`` unchanged.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp


def section_basis(span_dir) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(e1, e2, n)`` right-handed (``e1 x e2 = n``), ``n`` the unit span axis, ``e1`` the projection of the global x axis on the section plane."""
    n = np.asarray(span_dir, float)
    n = n / np.linalg.norm(n)
    ref = np.array([1.0, 0.0, 0.0]) if abs(n[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = ref - (ref @ n) * n
    e1 /= np.linalg.norm(e1)
    return e1, np.cross(n, e1), n


def claim_nodes(groups) -> tuple[list[np.ndarray], int]:
    """Every node goes to the FIRST group that names it: ``([unique nodes per group in input order], number of nodes named by an earlier group too)``.

    A web row that ends on the junctions of two station rings is named by both; it must be slaved to one station only.
    """
    seen: set[int] = set()
    out: list[np.ndarray] = []
    conflicts = 0
    for g in groups:
        keep = []
        for i in np.asarray(g, dtype=np.intp):
            if int(i) in seen:
                conflicts += 1
            else:
                seen.add(int(i))
                keep.append(int(i))
        out.append(np.array(keep, dtype=np.intp))
    return out, conflicts


def pick_rings(z_mean, min_gap: float) -> np.ndarray:
    """Indices (of the input order) of a greedy pick of rings by mean span coordinate: the lowest ring, then every next ring at least ``min_gap`` above the last pick.

    ``min_gap <= 0`` takes every ring (in ascending z).
    """
    z = np.asarray(z_mean, float)
    order = np.argsort(z, kind="stable")
    if min_gap <= 0.0:
        return order
    picked = [order[0]]
    for k in order[1:]:
        if z[k] - z[picked[-1]] >= min_gap - 1e-12:
            picked.append(k)
    return np.array(picked, dtype=np.intp)


def rigid_inplane_field(X, centre, a: float, b: float, omega: float, span_dir) -> tuple[np.ndarray, np.ndarray]:
    """``(u (n, 3), theta (n, 3))`` of the rigid in-plane motion ``(a, b, omega)`` of the section about ``centre`` (the field the constraint admits)."""
    e1, e2, n = section_basis(span_dir)
    d = np.asarray(X, float) - np.asarray(centre, float)
    u = a * e1[None, :] + b * e2[None, :] + omega * np.cross(n, d)
    th = np.tile(omega * n, (len(d), 1))
    return u, th


def build_transform(coords, groups, span_dir, n_dof: int, dpn: int = 6) -> tuple[sp.csr_matrix, np.ndarray, dict]:
    """``(T, active, info)``: ``T`` (n_dof x n_dof, csr) maps the active unknowns to the full dof vector, ``active`` (bool, n_dof) marks the unknown slots.

    ``groups``: node-index arrays (disjoint: pass them through :func:`claim_nodes`), one per station, at least three nodes each.  Nodes outside every group map to
    themselves.  ``dpn`` must be 6 (three displacements, three rotations).
    """
    if dpn != 6:
        raise ValueError("the shell dof layout has six slots per node")
    X = np.asarray(coords, float)
    e1, e2, n = section_basis(span_dir)
    active = np.ones(n_dof, bool)
    rows, cols, vals = [], [], []
    slaved = np.zeros(len(X), bool)
    n_stations = 0
    for g in groups:
        g = np.asarray(g, dtype=np.intp)
        if len(g) < 3:
            raise ValueError(f"a station needs at least three nodes, got {len(g)}")
        if slaved[g].any():
            raise ValueError("a node belongs to two stations (use claim_nodes)")
        slaved[g] = True
        d = X[g] - X[g].mean(axis=0)
        x, y, delta = d @ e1, d @ e2, d @ n
        n_g = len(g)
        base = dpn * g
        rep = int(g[0])
        sa, sb, sw = dpn * rep + 3, dpn * rep + 4, dpn * rep + 5
        skewed = bool(np.abs(delta).max() > 1e-9)
        active[(base[:, None] + np.arange(3, 6)[None, :]).ravel()] = False
        for c in range(3):
            # displacement c: n[c] q_i + e1[c] (a - omega y_i + phi2 delta_i) + e2[c] (b + omega x_i - phi1 delta_i), (phi1, phi2) = mean of the nodal rotations
            for col, val in ((base + 0, np.full(n_g, n[c])), (np.full(n_g, sa), np.full(n_g, e1[c])), (np.full(n_g, sb), np.full(n_g, e2[c])), (np.full(n_g, sw), -e1[c] * y + e2[c] * x)):
                rows.append(base + c)
                cols.append(col)
                vals.append(val)
            if skewed:
                rows.append(np.repeat(base + c, n_g))
                cols.append(np.tile(base + 2, n_g))  # phi2_j: the rotation about e2
                vals.append(np.repeat(e1[c] * delta / n_g, n_g))
                rows.append(np.repeat(base + c, n_g))
                cols.append(np.tile(base + 1, n_g))  # phi1_j: the rotation about e1
                vals.append(np.repeat(-e2[c] * delta / n_g, n_g))
            # rotation c: n[c] omega + e1[c] phi1_i + e2[c] phi2_i
            for col, val in ((np.full(n_g, sw), np.full(n_g, n[c])), (base + 1, np.full(n_g, e1[c])), (base + 2, np.full(n_g, e2[c]))):
                rows.append(base + 3 + c)
                cols.append(col)
                vals.append(val)
        active[sa:sa + 3] = True
        n_stations += 1
    free_nodes = np.flatnonzero(~np.repeat(slaved, dpn))
    rows.append(free_nodes)
    cols.append(free_nodes)
    vals.append(np.ones(len(free_nodes)))
    T = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n_dof, n_dof)).tocsr()
    T.sum_duplicates()
    T.eliminate_zeros()
    info = {"n_stations": n_stations, "n_active_station_dofs": 3 * n_stations, "n_nodes_slaved": int(slaved.sum()), "n_active": int(active.sum()), "n_dof": int(n_dof)}
    return T, active, info


def reduce_system(K, f, T, active, free_mask) -> tuple[sp.csr_matrix, np.ndarray, np.ndarray]:
    """``(K_B, f_B, free_B)`` with ``K_B = T^t K T``, ``f_B = T^t f`` and the active unknowns that are free; ``ValueError`` if a slaved node carries a clamped dof."""
    n = T.shape[0]
    moved = np.asarray(abs(T - sp.identity(n, format="csr")).sum(axis=1)).ravel() > 0.0
    if np.any(moved & ~np.asarray(free_mask, bool)):
        raise ValueError("a station contains a clamped node: its in-plane motion is fixed, not rigid-free")
    KB = (T.T @ sp.csr_matrix(K) @ T).tocsr()
    fB = T.T @ np.asarray(f, float)
    free_B = np.flatnonzero(np.asarray(active, bool) & np.asarray(free_mask, bool))
    return KB, fB, free_B


def ring_distortion_deg(X, U, span_dir) -> dict:
    """Departure of the in-plane displacement of a ring from its best rigid body motion (equal node weights): the in-plane part of ``a e1 + b e2 + omega n x r + Phi x r`` with
    ``Phi`` the rotation about the two in-plane axes (it moves a node at height ``delta`` along the span axis in plane by ``delta`` times the rotation; zero for a planar ring).

    ``rms_residual`` [m] is the RMS over the nodes of the length of the residual, ``rms_radius`` [m] the RMS distance of the nodes from the centroid, ``deg`` the
    residual as an equivalent section rotation ``degrees(rms_residual / rms_radius)``; ``omega_deg``, ``phi1_deg``, ``phi2_deg`` the fitted rotations (about ``n``, ``e1``, ``e2``).
    """
    X = np.asarray(X, float)
    U = np.asarray(U, float)
    e1, e2, n = section_basis(span_dir)
    d = X - X.mean(axis=0)
    x, y, delta = d @ e1, d @ e2, d @ n
    u1, u2 = U @ e1, U @ e2
    m = len(X)
    A = np.zeros((2 * m, 5))
    A[0::2, 0], A[0::2, 2], A[0::2, 4] = 1.0, -y, delta  # u1 = a - omega y + phi2 delta
    A[1::2, 1], A[1::2, 2], A[1::2, 3] = 1.0, x, -delta  # u2 = b + omega x - phi1 delta
    rhs = np.empty(2 * m)
    rhs[0::2], rhs[1::2] = u1, u2
    sol, *_ = np.linalg.lstsq(A, rhs, rcond=1e-10)  # min-norm: a planar ring has no delta, its rotations about the in-plane axes are not defined and read 0
    res = rhs - A @ sol
    rms_res = float(np.sqrt(np.sum(res**2) / m))
    rho = float(np.sqrt(np.mean(x**2 + y**2)))
    return {"rms_residual": rms_res, "rms_radius": rho, "deg": float(np.degrees(rms_res / rho)), "omega_deg": float(np.degrees(sol[2])), "phi1_deg": float(np.degrees(sol[3])), "phi2_deg": float(np.degrees(sol[4]))}


class FactoredSolver:
    """The linear solve of ``run_s5_oneway.solve_static`` (reduced system over ``free``, preonly LU through MUMPS) with the factorisation kept for many right-hand sides."""

    def __init__(self, assembler, K_csr, free):
        from petsc4py import PETSc

        self._free = np.asarray(free, dtype=np.int64)
        self._n = assembler.dofs_count
        coo = sp.csr_matrix(K_csr).tocoo()
        Kp = assembler._coo_to_petsc(np.asarray(coo.row, dtype=np.int64), np.asarray(coo.col, dtype=np.int64), np.asarray(coo.data, dtype=np.float64))
        is_free = PETSc.IS().createGeneral(self._free.astype(PETSc.IntType), comm=assembler.comm)
        K_red = Kp.createSubMatrix(is_free, is_free)
        self._u = PETSc.Vec().createSeq(len(self._free), comm=assembler.comm)
        self._f = PETSc.Vec().createSeq(len(self._free), comm=assembler.comm)
        self._ksp = PETSc.KSP().create(assembler.comm)
        self._ksp.setOperators(K_red)
        self._ksp.setType("preonly")
        pc = self._ksp.getPC()
        pc.setType("lu")
        pc.setFactorSolverType("mumps")
        self._ksp.setFromOptions()
        self._ksp.setUp()

    def solve(self, f) -> np.ndarray:
        self._f.setArray(np.asarray(f, float)[self._free])
        self._ksp.solve(self._f, self._u)
        out = np.zeros(self._n)
        out[self._free] = self._u.getArray()
        return out
