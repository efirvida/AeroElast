"""Carry a stable state of the N20 blade to the N30 mesh, as the starting point of `tools/shear_sign_shell.py` (which then finds the equilibrium of N30 itself).

The rigid motion of each section is carried along the span; what is left (small) is interpolated over the 24 nearest nodes, nearness counting position and wall direction, so that opposite skins and webs do not mix.
Usage: shear_state_transfer.py <N20 state .npz> <N30 state .npz to write> [linear] [k=<neighbours>] [fade=<height, m>] [energy]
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
    mesh, props = V.build_v2_blade(0.25, skin_reference="mid", chord_divisions=n, **SIZING)
    X = np.asarray(mesh.coords_array, float)
    normal = np.zeros_like(X)
    for e in mesh.elements:
        c = [mesh.node_id_to_index[i] for i in e.node_ids]
        normal[c] += np.cross(X[c[2]] - X[c[0]], X[c[-1]] - X[c[1]])
    return X, normal / np.maximum(np.linalg.norm(normal, axis=1, keepdims=True), 1e-30), np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("RootNodes").node_ids]), mesh, props


(Xa, na, _, mesh_a, props_a), (Xb, nb, root, mesh_b, props_b) = blade(20), blade(30)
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


def remainder(k=20):
    """Weighted quadratic fit in the plane of the wall over the ``k`` nearest N20 nodes; kept inside the range of the four nearest, or their weighted mean where the fit is degenerate (web junctions, edges)."""
    d, at = cKDTree(np.column_stack([Xa, WALL * na])).query(np.column_stack([Xb, WALL * nb]), k=k)
    out, poor = np.zeros((len(Xb), 6)), 0
    for part in np.array_split(np.arange(len(Xb)), 60):
        D = Xa[at[part]] - Xb[part, None]
        n = nb[part]
        t = np.cross(n, np.where(np.abs(n[:, 2:]) < 0.9, [[0.0, 0.0, 1.0]], [[1.0, 0.0, 0.0]]))
        t /= np.maximum(np.linalg.norm(t, axis=1, keepdims=True), 1e-30)
        size = d[part, -1][:, None]
        u, v = np.einsum("nkj,nj->nk", D, t) / size, np.einsum("nkj,nj->nk", D, np.cross(n, t)) / size
        w = np.sqrt(np.exp(-4.0 * (d[part] / size) ** 2))
        A = np.stack([np.ones_like(u), u, v, u * u, u * v, v * v], 2) * w[..., None]
        val = values[at[part]]
        c = np.linalg.pinv(A, rcond=1e-3)[:, :1] @ (val * w[..., None])
        fit, sv = c[:, 0], np.linalg.svd(A, compute_uv=False)
        lo, hi = val[:, :4].min(1), val[:, :4].max(1)
        room = 0.25 * (hi - lo)
        g = 1.0 / (d[part, :4] + 1e-9)
        mean = (val[:, :4] * g[..., None]).sum(1) / g.sum(1)[:, None]
        bad = sv[:, -1] < 1e-2 * sv[:, 0]
        poor += int(bad.sum())
        out[part] = np.where(bad[:, None], mean, np.clip(fit, lo - room, hi + room))
    print(f"degenerate fits {poor} of {len(Xb)}")
    return out


if len(sys.argv) > 3 and sys.argv[3] == "linear":
    f = RBFInterpolator(np.column_stack([Xa, WALL * na]), values, neighbors=24, kernel="linear", degree=0)
    rest = np.vstack([f(p) for p in np.array_split(np.column_stack([Xb, WALL * nb]), 40)])
else:
    rest = remainder(next((int(o[2:]) for o in sys.argv[3:] if o.startswith("k=")), 20))
for option in sys.argv[3:]:
    if option.startswith("fade="):  # beyond this height only the section motion is carried (over 5 m), so that the fine mesh forms its own local buckles
        z0 = float(option[5:])
        rest *= np.clip((z0 + 5.0 - Xb[:, 2]) / 5.0, 0.0, 1.0)[:, None]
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

if "energy" in sys.argv[3:]:
    from corotational_shell import CorotationalShell

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily

    for label, mesh, props, X, state in (("N20", mesh_a, props_a, Xa, (q["x"], q["R"])), ("N30 carried", mesh_b, props_b, Xb, (x, R))):
        asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}})
        shell = CorotationalShell(asm, X)
        shell.evaluate(state)
        e, zc, web = [], [], []
        mark = np.zeros(len(X), bool)
        mark[[mesh.node_id_to_index[i] for i in mesh.get_node_set("allWebNods").node_ids]] = True
        for (_, nodes, _, Ke, _), dd in zip(shell.groups, shell.deformation, strict=True):
            e.append(0.5 * np.einsum("ei,eij,ej->e", dd, Ke, dd))
            zc.append(X[nodes, 2].mean(1))
            web.append(mark[nodes].sum(1))
        e, zc, web = np.concatenate(e), np.concatenate(zc), np.concatenate(web)
        top = np.sort(e)[::-1]
        print(f"by span (10 m) kJ {(np.histogram(zc, np.arange(0, 121, 10), weights=e)[0] / 1e3).round(1)}")
        print(f"by number of web nodes in the element kJ {(np.bincount(web, weights=e, minlength=5) / 1e3).round(1)}; largest 100 elements hold {top[:100].sum() / 1e3:.1f} kJ, 1000 {top[:1000].sum() / 1e3:.1f} kJ")
        print(f"elastic energy {label}: {shell.energy:.6e} J, largest local rotation {np.degrees(shell.local_rotation):.1f} deg", flush=True)
