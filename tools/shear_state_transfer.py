"""Carry a stable state of the N20 blade to the N30 mesh, as the starting point of `tools/shear_sign_shell.py` (which then finds the equilibrium of N30 itself).

Displacements and nodal rotation vectors are interpolated with thin-plate splines over the 24 nearest nodes, nearness counting position and wall direction, so that opposite skins and webs do not mix.
Usage: shear_state_transfer.py <N20 state .npz> <N30 state .npz to write>
"""
import sys

import numpy as np
from scipy.interpolate import RBFInterpolator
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
values = np.column_stack([q["x"] - Xa, Rotation.from_matrix(q["R"]).as_rotvec()])
f = RBFInterpolator(np.column_stack([Xa, WALL * na]), values, neighbors=24, kernel="thin_plate_spline", degree=0)
out = np.vstack([f(p) for p in np.array_split(np.column_stack([Xb, WALL * nb]), 40)])
back = np.vstack([f(p) for p in np.array_split(np.column_stack([Xa, WALL * na]), 40)])
tip = Xb[:, 2].argmax()
print(f"N20 {len(Xa)} -> N30 {len(Xb)} nodes; reproduces N20 within {np.abs(back - values).max():.1e}; tip {out[tip, :3].round(3)} against {values[Xa[:, 2].argmax(), :3].round(3)} m; largest displacement {np.linalg.norm(out[:, :3], axis=1).max():.3f} m")
print(f"root nodes {len(root)}, interpolated displacement there {np.abs(out[root, :3]).max():.1e} m, set to zero (clamp)")
if np.abs(out[root, :3]).max() > 1e-3:
    raise SystemExit("the interpolation moves the clamped root")
out[root] = 0.0
np.savez_compressed(sys.argv[2], x=Xb + out[:, :3], R=Rotation.from_rotvec(out[:, 3:]).as_matrix())
