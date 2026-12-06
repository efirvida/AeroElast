"""L5 T5e: local-mode / element-validity diagnostic on the structural fields of a two-way run.

Reads ``<run>/results/<t>/fields.vtu`` (points are the DEFORMED coordinates, ``X0 = points - U``) and reports per
time: the K_G(u) trigger metric (max in-plane |u| over max in-plane radius), the node carrying it, its rotation, and the
shell-element validity of ``X0 + u`` (corner Jacobian sign against the element mean normal, edge stretch, node
displacement difference over element size).  Cause of the T5 N30 divergence: odd/tasks/l5-two-way.md, T5e.

usage: scripts/aeroenv.sh python -I tools/l5tw_t5e_localmode.py <run dir> [--axis 0 1 0] [--center 0 0 -3.97] [--times 2 40 56]
"""
from __future__ import annotations

import argparse
import os

import numpy as np


def corner_cosines(points: np.ndarray, quads: np.ndarray) -> np.ndarray:
    """Per quad, the smallest cosine between a corner normal and the element mean normal.

    A bilinear quad has a positive Jacobian everywhere iff it is positive at the four corners; the sign of
    ``n_corner . n_mean`` is exactly that test in the mean plane.  ``<= 0`` means a folded / inverted element.
    """
    a = points[quads]
    nc = np.stack([np.cross(a[:, (k + 1) % 4] - a[:, k], a[:, (k - 1) % 4] - a[:, k]) for k in range(4)], axis=1)
    nm = nc.sum(axis=1)
    nm = nm / np.linalg.norm(nm, axis=1)[:, None]
    return ((nc * nm[:, None, :]).sum(axis=2) / np.linalg.norm(nc, axis=2)).min(axis=1)


def displacement_over_size(x0: np.ndarray, u: np.ndarray, quads: np.ndarray) -> np.ndarray:
    """Per quad, the largest nodal displacement difference over the longest reference edge."""
    a = x0[quads]
    h = np.linalg.norm(a - np.roll(a, -1, axis=1), axis=2).max(axis=1)
    ua = u[quads]
    du = np.max([np.linalg.norm(ua[:, i] - ua[:, j], axis=1) for i in range(4) for j in range(i + 1, 4)], axis=0)
    return du / h


def perp(v: np.ndarray, axis: np.ndarray) -> np.ndarray:
    return np.linalg.norm(v - (v @ axis)[:, None] * axis, axis=1)


def report(path: str, axis: np.ndarray, center: np.ndarray) -> str:
    import meshio

    m = meshio.read(path)
    d = m.points
    u = np.stack([m.point_data[k] for k in ("UX", "UY", "UZ")], axis=1)
    rot = np.stack([m.point_data[k] for k in ("ROTX", "ROTY", "ROTZ")], axis=1)
    x0 = d - u
    quads = np.vstack([c.data for c in m.cells if c.type == "quad"])
    up = perp(u, axis)
    ratio = up.max() / perp(x0 - center, axis).max()
    i = int(np.argmax(up))
    cos = corner_cosines(d, quads)
    return (
        f"ratio {ratio:.4f} | node {i} z0={x0[i][2]:.2f} |u_perp|={up[i]:.3f} |rot|={np.linalg.norm(rot[i]):.1f} rad"
        f" | folded quads {(cos <= 0).sum()} (min cos {cos.min():.3f}) | max |du|/h {displacement_over_size(x0, u, quads).max():.2f}"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run")
    ap.add_argument("--axis", type=float, nargs=3, default=[0.0, 1.0, 0.0])
    ap.add_argument("--center", type=float, nargs=3, default=[0.0, 0.0, -3.97])
    ap.add_argument("--times", type=float, nargs="*")
    args = ap.parse_args()
    res = os.path.join(args.run, "results")
    times = sorted((t for t in os.listdir(res) if t.replace(".", "", 1).isdigit()), key=float)
    if args.times:
        times = [t for t in times if float(t) in set(args.times)]
    for t in times:
        f = os.path.join(res, t, "fields.vtu")
        if os.path.exists(f):
            print(f"t={t}: {report(f, np.array(args.axis), np.array(args.center))}")


if __name__ == "__main__":
    main()
