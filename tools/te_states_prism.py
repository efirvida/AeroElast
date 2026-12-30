"""Torsion of a straight shell segment with the cross-section of the real blade mesh at one span position (logs/te_states/PRESET_prism.md).

    scripts/aeroenv.sh python tools/te_states_prism.py Z_METRES N base|glue [CHORDS]

The far end is rigid, as in the solid; GJ_end compares the rotation of that end at two lengths and needs no fit over the section.
"""
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]

import numpy as np  # noqa: E402


def cut(raw, z0):
    """Points and [(a, b, layup, surface)] of the mesh section at z0; every segment runs so that its direction x span is the element normal."""
    from tests.support.v2_blade import _inset

    x, points, index, segments = _inset(raw), [], {}, []
    for k, el in enumerate(np.asarray(raw["elements"])):
        ids = [int(i) for i in el if i >= 0]
        z = x[ids, 2]
        if z.min() > z0 or z.max() <= z0:
            continue
        ends = []
        for a, b in zip(ids, ids[1:] + ids[:1], strict=True):
            if (x[a, 2] <= z0) != (x[b, 2] <= z0):
                key = (min(a, b), max(a, b))
                if key not in index:
                    t = (z0 - x[key[0], 2]) / (x[key[1], 2] - x[key[0], 2])
                    index[key] = len(points)
                    points.append((x[key[0]] + t * (x[key[1]] - x[key[0]]))[:2])
                ends.append(index[key])
        assert len(ends) == 2, (k, len(ends))
        p = x[ids]
        normal = np.cross(p[1] - p[0], p[-1] - p[0])
        d = points[ends[1]] - points[ends[0]]
        if d[1] * normal[0] - d[0] * normal[1] < 0:  # (d x z) . normal
            ends.reverse()
        segments.append((*ends, int(raw["layup_id"][k]), str(raw["surfaces"][k])))
    return np.array(points), segments


def main(z0, n, state, length):
    from te_states_shell import SIZING, glue_raw
    from tests.support import v2_blade as V

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node
    from aeroelast.core.mesh.model import MeshModel
    from aeroelast.elements import ElementFamily
    from aeroelast.models.blade.model import build_rust_properties

    raw = V.load_raw(0.25, None, (0.0, 1.0), chord_divisions=n, **SIZING)
    if state == "glue":
        raw = glue_raw(raw, 1.0)[0]
    pts, seg = cut(raw, z0)
    chord = float(np.ptp(pts[:, 0]).clip(np.ptp(pts[:, 1])))
    degree = np.bincount(np.array([s[:2] for s in seg]).ravel())
    layers = int(round(length * n))
    z, m = np.linspace(0.0, length * chord, layers + 1), len(pts)
    mesh = MeshModel()
    for zz in z:
        for q in pts:
            mesh.add_node(Node([q[0], q[1], zz]))
    nodes, sets = list(mesh.nodes), {}
    for k in range(layers):
        for a, b, lay, _ in seg:
            e = MeshElement([nodes[i] for i in (k * m + a, k * m + b, (k + 1) * m + b, (k + 1) * m + a)], ElementType.quad)
            mesh.add_element(e)
            sets.setdefault(lay, set()).add(e)
    tables = json.loads(bytes(raw["tables_json"]).decode())
    names = {lay: f"S{lay}" for lay in sets}
    for lay, es in sets.items():
        mesh.add_element_set(ElementSet(name=names[lay], elements=es))
    props = build_rust_properties(V._numad_data({**tables, "layups": [tables["layups"][lay] for lay in sets]}, [names[lay] for lay in sets]))
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}})
    X = np.asarray(mesh.coords_array, float)
    rings = np.lexsort((np.arange(len(X)), np.round(X[:, 2] / z[1]).astype(int))).reshape(layers + 1, m)
    assert np.allclose(X[rings[3], :2], pts)
    free = np.setdiff1d(np.arange(asm.dofs_count), (rings[0][:, None] * 6 + np.arange(6)).ravel())
    import scipy.sparse as sp

    r, c, v = asm._rust.assemble_k()
    K = sp.coo_matrix((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(asm.dofs_count,) * 2).tocsr()
    from scipy.sparse.linalg import splu

    end, n_dof = rings[-1], asm.dofs_count
    inner = np.setdiff1d(free, (end[:, None] * 6 + np.arange(6)).ravel())
    rows, cols, vals = list(inner), list(range(len(inner))), [1.0] * len(inner)
    arm = X[end] - X[end].mean(0)
    for node, a in zip(end, arm, strict=True):  # u = d + phi x a ; rotation = phi
        turn = np.array([[0, a[2], -a[1]], [-a[2], 0, a[0]], [a[1], -a[0], 0]])
        block = np.block([[np.eye(3), turn], [np.zeros((3, 3)), np.eye(3)]])
        for i, j in np.argwhere(block):
            rows.append(node * 6 + i)
            cols.append(len(inner) + j)
            vals.append(block[i, j])
    tie = sp.csr_matrix((vals, (rows, cols)), shape=(n_dof, len(inner) + 6))
    load = np.zeros(len(inner) + 6)
    load[-1] = 1.0
    reduced = splu((tie.T @ K @ tie).tocsc(), permc_spec="MMD_AT_PLUS_A", options={"SymmetricMode": True}, diag_pivot_thresh=0.0).solve(load)
    u = tie @ reduced
    U = np.column_stack([u[d::6] for d in range(3)])
    thick = {lay: sum(p[1] for p in tables["layups"][lay]) for lay in sets}
    mid = (z > z[-1] / 3) & (z < 2 * z[-1] / 3)
    rec = {"z": z0, "chord_divisions": n, "state": state, "chords": length, "chord": chord, "end_rotation": float(reduced[-1]), "segments": len(seg), "loose_ends": int((degree == 1).sum()), "elements": len(seg) * layers}
    for read, keep in (("area", lambda s: s != "te_bond"), ("skin", lambda s: s == "skin"), ("webs", lambda s: s not in ("skin", "te_bond"))):
        w = np.zeros(m)
        for a, b, lay, s in seg:
            if keep(s):
                w[[a, b]] += 0.5 * np.linalg.norm(pts[a] - pts[b]) * (thick[lay] if read == "area" else 1.0)
        if not w.any():
            continue
        q = pts - w @ pts / w.sum()
        J = w @ (q**2).sum(1)
        rot = [float(w @ (q[:, 0] * U[i, 1] - q[:, 1] * U[i, 0]) / J) for i in rings]
        rec[f"GJ_{read}"] = float(1.0 / np.polyfit(z[mid], np.array(rot)[mid], 1)[0])
    out = REPO / f"logs/te_states/prism/z{z0:g}_{state}_n{n:g}_L{length:g}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps(rec), flush=True)


if __name__ == "__main__":
    main(float(sys.argv[1]), float(sys.argv[2]), sys.argv[3], float(sys.argv[4]) if len(sys.argv) > 4 else 8.0)
