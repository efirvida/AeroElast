"""Carry a stable state of the N20 blade to the N30 mesh, as the starting point of `tools/shear_sign_shell.py` (which then finds the equilibrium of N30 itself).

The rigid motion of each section is carried along the span; what is left (small) is interpolated over the 24 nearest nodes, nearness counting position and wall direction, so that opposite skins and webs do not mix.
Usage: shear_state_transfer.py <N20 state .npz> <N30 state .npz to write>
"""
import sys

import numpy as np
from scipy.interpolate import CubicSpline, RBFInterpolator
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

import shear_sign_shell  # noqa: F401  (mesher and paths)
from te_states_shell import SIZING
from tests.support import v2_blade as V

WALL = 0.3  # m that a full change of wall direction counts for


def blade(n):
    mesh, _ = V.build_v2_blade(0.25, skin_reference="mid", chord_divisions=n, **SIZING)
    X = np.asarray(mesh.coords_array, float)
    normal = np.zeros_like(X)
    for e in mesh.elements:
        c = [mesh.node_id_to_index[i] for i in e.node_ids]
        normal[c] += np.cross(X[c[2]] - X[c[0]], X[c[-1]] - X[c[1]])
    return X, normal / np.maximum(np.linalg.norm(normal, axis=1, keepdims=True), 1e-30), np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("RootNodes").node_ids])


(Xa, na, _), (Xb, nb, root) = blade(20), blade(30)
q = np.load(sys.argv[1])
assert len(q["x"]) == len(Xa)


def sections(X, x, R, at):
    """Best rigid motion (rotation vector, reference centre, displacement of the centre) of the slice of blade around each height of ``at``."""
    out = []
    for h in at:
        w = np.exp(-(((X[:, 2] - h) / 0.75) ** 2))
        k = w > 1e-3
        w, P, Q = w[k] / w[k].sum(), X[k], x[k]
        cp, cq = w @ P, w @ Q
        U, _, Vt = np.linalg.svd(((Q - cq) * w[:, None]).T @ (P - cp))
        Rm = U @ np.diag([1, 1, np.linalg.det(U @ Vt)]) @ Vt
        out.append(np.r_[Rotation.from_matrix(Rm).as_rotvec(), cp, cq - cp])
    return np.array(out)


levels = np.linspace(Xa[:, 2].min(), Xa[:, 2].max(), 235)
motion = CubicSpline(levels, sections(Xa, q["x"], q["R"], levels))


def rigid(X):
    m = motion(X[:, 2])
    r = Rotation.from_rotvec(m[:, :3])
    return m[:, 3:6] + m[:, 6:] + r.apply(X - m[:, 3:6]), r


# what is left after the motion of the section: small, so that a bounded interpolation (linear kernel) is enough
base, r = rigid(Xa)
values = np.column_stack([r.inv().apply(q["x"] - base), (r.inv() * Rotation.from_matrix(q["R"])).as_rotvec()])
f = RBFInterpolator(np.column_stack([Xa, WALL * na]), values, neighbors=24, kernel="linear", degree=0)
rest = np.vstack([f(p) for p in np.array_split(np.column_stack([Xb, WALL * nb]), 40)])
base, r = rigid(Xb)
x = base + r.apply(rest[:, :3])
R = (r * Rotation.from_rotvec(rest[:, 3:])).as_matrix()
near = cKDTree(np.column_stack([Xa, WALL * na])).query(np.column_stack([Xb, WALL * nb]))[1]
jump = np.linalg.norm((x - Xb) - (q["x"] - Xa)[near], axis=1)
print(f"N20 {len(Xa)} -> N30 {len(Xb)} nodes; left after the section motion: {np.abs(values[:, :3]).max():.3f} m, {np.degrees(np.abs(values[:, 3:]).max()):.1f} deg; on N30 {np.abs(rest[:, :3]).max():.3f} m, {np.degrees(np.abs(rest[:, 3:]).max()):.1f} deg")
print(f"largest displacement {np.linalg.norm(x - Xb, axis=1).max():.3f} m (N20 {np.linalg.norm(q['x'] - Xa, axis=1).max():.3f}); against the nearest N20 node at most {jump.max():.3f} m, 99.9 % below {np.quantile(jump, 0.999):.3f} m")
if np.abs(rest[:, :3]).max() > 1.5 * np.abs(values[:, :3]).max():
    raise SystemExit("the interpolation overshoots")
print(f"root nodes {len(root)}, displacement there {np.abs(x[root] - Xb[root]).max():.1e} m, set to zero (clamp)")
if np.abs(x[root] - Xb[root]).max() > 5e-3:
    raise SystemExit("the interpolation moves the clamped root")
x[root], R[root] = Xb[root], np.eye(3)
np.savez_compressed(sys.argv[2], x=x, R=R)
