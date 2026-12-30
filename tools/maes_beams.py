"""Bend-twist coupled glass beams of the Maes thesis (University of Bristol) with our shell and with thin-walled beam theory (logs/maes_beams/PRESET.md).

    scripts/aeroenv.sh python tools/maes_beams.py D1|D2|D3|D3noweb|D5 ELEMENT_SIZE_MM
"""
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]
E1, E2, G12, G23, NU = 36.5e9, 11.3e9, 4.58e9, 4.28e9, 0.32
T, LENGTH = 2.35e-3, 1.5
PLIES = {"top": [20.0] * 16, "bottom": [-20.0] * 16, "side": [20.0, -20.0, -20.0, 20.0] * 4}


def arc(c, r, a0, a1, n=400):
    a = np.radians(np.linspace(a0, a1, n))
    return np.column_stack([c[0] + r * np.cos(a), c[1] + r * np.sin(a)])


def section(name):
    """Mid-surface branches, metres: [(points, lay-up)], the outer loop counter-clockwise; the web, if any, last."""
    if name == "D1":
        w, h, r = 67.85 / 2, 38.15 / 2, 10.175
        side = lambda s: np.vstack([[[s * 20.0, -s * h]], arc((s * (w - r), -s * (h - r)), r, -90 if s > 0 else 90, 0 if s > 0 else 180), arc((s * (w - r), s * (h - r)), r, 0 if s > 0 else 180, 90 if s > 0 else 270), [[s * 20.0, s * h]]])  # noqa: E731
        loop = [(np.array([[-20.0, -h], [20.0, -h]]), "bottom"), (side(1), "side"), (np.array([[20.0, h], [-20.0, h]]), "top"), (side(-1), "side")]
    elif name == "D2":
        a, b = 35.075, 20.175
        t = np.degrees(np.arccos(30.0 / a))
        el = lambda u, v: arc((0, 0), 1.0, u, v) * [a, b]  # noqa: E731
        loop = [(el(180 + t, 360 - t), "bottom"), (el(-t, t), "side"), (el(t, 180 - t), "top"), (el(180 - t, 180 + t), "side")]
    elif name.startswith("D3"):
        r, half = 18.325, 22.75
        e = np.degrees(np.arcsin(1.75 / r))
        bottom = np.vstack([arc((-half, 0), r, 270 - e, 270), arc((half, 0), r, 270, 270 + e)])
        top = np.vstack([arc((half, 0), r, 90 - e, 90), arc((-half, 0), r, 90, 90 + e)])
        loop = [(bottom, "bottom"), (arc((half, 0), r, -90 + e, 90 - e), "side"), (top, "top"), (arc((-half, 0), r, 90 + e, 270 - e), "side")]
        if name == "D3":
            split = lambda p: [np.vstack([p[p[:, 0] < -1e-9], [[0.0, np.sign(p[:, 1].mean()) * r]]]), np.vstack([[[0.0, np.sign(p[:, 1].mean()) * r]], p[p[:, 0] > 1e-9]])]  # noqa: E731
            bl, br = split(bottom)
            tl, tr = split(top[::-1])
            loop = [(bl, "bottom"), (br, "bottom"), loop[1], (tr[::-1], "top"), (tl[::-1], "top"), loop[3], (np.array([[0.0, -r], [0.0, r]]), "side")]
    elif name == "D5":
        c1, r1, c2, r2 = np.zeros(2), 16.675, np.array([73.5, 10.5]), 6.175
        d = c2 - c1
        L = np.hypot(*d)
        psi = np.arctan2(d[1], d[0]) - np.arccos((r1 - r2) / L)  # direction of the common normal of the lower tangent
        nrm = np.array([np.cos(psi), np.sin(psi)])
        p = np.degrees(psi)
        loop = [(np.array([c1 + r1 * nrm, c2 + r2 * nrm]), "bottom"), (arc(c2, r2, p, 90), "side"), (np.array([[73.5, 16.675], [0.0, 16.675]]), "top"), (arc(c1, r1, 90, 360 + p), "side")]
    return [(np.asarray(p) * 1e-3, lay) for p, lay in loop]


def resample(p, h):
    s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))])
    n = max(2, int(np.ceil(s[-1] / h)))
    t = np.linspace(0.0, s[-1], n + 1)
    return np.column_stack([np.interp(t, s, p[:, i]) for i in (0, 1)])


def theory(branches):
    """Thin-walled closed section: hoop force zero, shear flow constant along each branch. Compliance [[S44, S46], [S46, S66]] of (moment about x, torque)."""
    nu21 = NU * E2 / E1
    Q = np.array([[E1, NU * E2, 0], [NU * E2, E2, 0], [0, 0, G12 * (1 - NU * nu21)]]) / (1 - NU * nu21)
    wall = {}
    for lay, angles in PLIES.items():
        A = np.zeros((3, 3))
        for a in np.radians(angles):
            c, s = np.cos(a), np.sin(a)
            Te = np.array([[c * c, s * s, c * s], [s * s, c * c, -c * s], [-2 * c * s, 2 * c * s, c * c - s * s]])
            A += Te.T @ Q @ Te * T / len(angles)
        wall[lay] = np.linalg.inv(np.linalg.inv(A)[np.ix_([0, 2], [0, 2])])  # axial and shear, hoop force zero
    web = len(branches) == 7
    # unknowns: axial strain, curvatures (x, y), twist rate, shear flow of each cell
    ncell = 2 if web else 1
    M, R = np.zeros((4 + ncell, 4 + ncell)), np.zeros((4 + ncell, 2))
    for k, (p, lay) in enumerate(branches):
        if web:  # cell 0 on the left, cell 1 on the right; the web runs upwards
            cells = [(0, 1.0), (1, -1.0)] if k == 6 else [(int(k in (1, 2, 3)), 1.0)]
        else:
            cells = [(0, 1.0)]
        q = resample(p, 2e-4)
        d = np.diff(q, axis=0)
        ds, (x, y) = np.linalg.norm(d, axis=1), (0.5 * (q[1:] + q[:-1])).T
        area2 = (x * d[:, 1] - y * d[:, 0]).sum()
        C = wall[lay]
        a11, a12 = C[0, 0] - C[0, 1] ** 2 / C[1, 1], C[0, 1] / C[1, 1]  # Nz = a11 e + a12 q ; gamma = (q - C12 e) / C22
        basis = np.vstack([np.ones_like(x), y, -x])
        M[:3, :3] += a11 * (basis * ds) @ basis.T
        for c, sg in cells:
            M[:3, 4 + c] += sg * a12 * basis @ ds
            M[4 + c, :3] += -sg * a12 * basis @ ds
            M[4 + c, 3] -= sg * area2
            M[3, 4 + c] += sg * area2
            for c2, sg2 in cells:
                M[4 + c, 4 + c2] += sg * sg2 * ds.sum() / C[1, 1]
    R[1, 0] = 1.0  # unit moment about x: integral of Nz y
    R[3, 1] = 1.0  # unit torque
    sol = np.linalg.solve(M, R)
    return np.array([[sol[1, 0], sol[1, 1]], [sol[3, 0], sol[3, 1]]])


def shell(branches, h):
    from l7k_shell import Static, min_norm

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node
    from aeroelast.core.mesh.model import MeshModel
    from aeroelast.elements import ElementFamily
    from aeroelast.models.blade.model import build_rust_properties

    pts, conn = [], []
    index = {}
    for p, lay in branches:
        ids = []
        for q in resample(p, h):
            key = tuple(np.round(q, 8))
            if key not in index:
                index[key] = len(pts)
                pts.append(q)
            ids.append(index[key])
        conn += [(a, b, lay) for a, b in zip(ids[:-1], ids[1:])]
    pts, nz = np.array(pts), int(round(LENGTH / (1.5 * h)))
    z = np.linspace(0.0, LENGTH, nz + 1)
    mesh, n = MeshModel(), len(pts)
    for zz in z:
        for q in pts:
            mesh.add_node(Node([q[0], q[1], zz]))
    nodes, sets = list(mesh.nodes), {}
    for k in range(nz):
        for a, b, lay in conn:
            e = MeshElement([nodes[i] for i in (k * n + a, k * n + b, (k + 1) * n + b, (k + 1) * n + a)], ElementType.quad)
            mesh.add_element(e)
            sets.setdefault(lay, set()).add(e)
    for lay, es in sets.items():
        mesh.add_element_set(ElementSet(name=lay, elements=es))
    glass = {"name": "glass", "density": 1900.0, "elastic": {"E": [E1, E2, E2], "nu": [NU] * 3, "G": [G12, G23, G12]}}
    props = build_rust_properties({"materials": [glass], "sections": [{"elementSet": lay, "layup": [["glass", T / len(PLIES[lay]), a] for a in PLIES[lay]]} for lay in sets]})
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}})
    X = np.asarray(mesh.coords_array, float)
    order = np.lexsort((np.arange(len(X)), np.round(X[:, 2] / (LENGTH / nz)).astype(int)))
    layers = order.reshape(nz + 1, n)
    free = np.setdiff1d(np.arange(asm.dofs_count), (layers[0][:, None] * 6 + np.arange(6)).ravel())
    K = asm.assemble_stiffness_matrix()
    if not hasattr(K, "tocoo"):
        import scipy.sparse as sp

        i, j, v = K.getValuesCSR()
        K = sp.csr_matrix((v, j, i), shape=K.getSize())
    solver, S = Static(asm, K, free), np.zeros((2, 2))
    tip = layers[-1]
    for col, m in enumerate(([1.0, 0.0, 0.0], [0.0, 0.0, 1.0])):
        f3 = np.zeros((len(X), 3))
        f3[tip] = min_norm(X[tip] - X[tip].mean(0), np.zeros(3), np.array(m))
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::6] = f3[:, d]
        u = solver.solve(f)
        U = np.column_stack([u[d::6] for d in range(3)])
        rot = []
        for r in layers:
            x = X[r] - X[r].mean(0)
            v = U[r] - U[r].mean(0)
            rot.append(np.linalg.solve(np.einsum("ij,ij", x, x) * np.eye(3) - x.T @ x, np.cross(x, v).sum(0)))
        mid = (z > 0.25 * LENGTH) & (z < 0.75 * LENGTH)
        S[:, col] = np.polyfit(z[mid], np.array(rot)[mid][:, [0, 2]], 1)[0]
    return S, {"nodes": len(X), "elements": nz * len(conn), "around": len(conn), "along": nz}


if __name__ == "__main__":
    name, size = sys.argv[1], float(sys.argv[2])
    branches = section(name)
    th = theory(branches)
    fe, info = shell(branches, size * 1e-3)
    rec = {"beam": name, "element_mm": size, **info, **{f"{who}_{k}": float(m[i] * 1e6) for who, m in (("theory", th), ("shell", fe)) for k, i in (("S44", (0, 0)), ("S66", (1, 1)), ("S46", (0, 1)), ("S64", (1, 0)))}}
    (REPO / f"logs/maes_beams/{name}_{size:g}.json").write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps({k: round(v, 2) if isinstance(v, float) else v for k, v in rec.items()}))
