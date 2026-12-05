"""L5 two-way T9 (eigen gap): pure geometry / DOF-family helpers to describe where a nodal field or an eigenvector of K_T lives (numpy only).

    * ``nodal_normals``     area-weighted unit shell normals per node from the element connectivity (tris and quads);
    * ``warp_ratio``        out-of-plane distance of a quad's fourth node from the plane of the other three, over the longest diagonal;
    * ``family_split``      per node ``(translation, drilling, bending)`` parts of a 6-DOF field: drilling = ``theta . n``, bending = ``theta - (theta . n) n``;
    * ``family_shares``     shares of ``sum x_i^2`` by DOF family (same split);
    * ``support_nodes``     smallest node set carrying a given fraction of a nodal weight;
    * ``element_footprint`` elements touching / fully inside a node set.
"""

from __future__ import annotations

import numpy as np


def _tri_normal_area(p0, p1, p2):
    c = np.cross(p1 - p0, p2 - p0)
    return c  # |c| = 2 area, direction = normal


def nodal_normals(X, conn) -> np.ndarray:
    """Unit normals per node: sum over the elements of a node of the area-weighted element normal (a quad is split in its two diagonal triangles
    ``(0,1,2)`` and ``(0,2,3)``, a triangle is itself); a node with no element gets ``(0, 0, 0)``.  ``conn`` is a list of node-index sequences of length 3 or 4."""
    X = np.asarray(X, float)
    n = np.zeros_like(X)
    for c in conn:
        tris = [(c[0], c[1], c[2])] if len(c) == 3 else [(c[0], c[1], c[2]), (c[0], c[2], c[3])]
        for a, b, d in tris:
            v = _tri_normal_area(X[a], X[b], X[d])
            for k in (a, b, d):
                n[k] += v
    nrm = np.linalg.norm(n, axis=1)
    out = np.zeros_like(n)
    ok = nrm > 0
    out[ok] = n[ok] / nrm[ok, None]
    return out


def warp_ratio(P) -> float:
    """``P`` (4, 3): distance of node 3 from the plane of nodes 0, 1, 2, over the longer diagonal; 0 for a flat quad."""
    P = np.asarray(P, float)
    nv = np.cross(P[1] - P[0], P[2] - P[0])
    nn = np.linalg.norm(nv)
    if nn == 0.0:
        return float("nan")
    dist = abs(float((P[3] - P[0]) @ nv)) / nn
    diag = max(np.linalg.norm(P[2] - P[0]), np.linalg.norm(P[3] - P[1]))
    return dist / diag


def family_split(vec6, normals):
    """``vec6`` (n_node, 6) = (u, v, w, tx, ty, tz) -> ``(trans (n,3), drilling (n,), bending (n,3))`` with ``drilling = theta . n``."""
    vec6 = np.asarray(vec6, float)
    th = vec6[:, 3:6]
    drill = np.einsum("ij,ij->i", th, normals)
    bend = th - drill[:, None] * normals
    return vec6[:, 0:3], drill, bend


def family_shares(vec6, normals) -> dict:
    """Shares of ``sum x^2`` (all nodes) carried by translations, drilling and bending rotations; they add to 1."""
    t, d, b = family_split(vec6, normals)
    e = {"translation": float((t**2).sum()), "drilling": float((d**2).sum()), "bending_rotation": float((b**2).sum())}
    tot = sum(e.values())
    return {k: v / tot for k, v in e.items()} if tot > 0 else dict.fromkeys(e, float("nan"))


def support_nodes(weight, frac: float = 0.9) -> np.ndarray:
    """Indices (descending weight) of the smallest node set whose weight sum reaches ``frac`` of the total."""
    w = np.asarray(weight, float)
    order = np.argsort(-w)
    c = np.cumsum(w[order])
    k = int(np.searchsorted(c, frac * c[-1] - 1e-15 * abs(c[-1]))) + 1
    return order[:k]


def element_footprint(conn, nodes) -> dict:
    """Elements with at least one node in ``nodes`` (``touching``) and with all their nodes in it (``inside``)."""
    s = {int(i) for i in nodes}
    touching = [e for e, c in enumerate(conn) if any(int(k) in s for k in c)]
    inside = [e for e, c in enumerate(conn) if all(int(k) in s for k in c)]
    return {"touching": touching, "inside": inside}
