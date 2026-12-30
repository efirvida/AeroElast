"""Our linear shell on the segment of tools/tip_panel.py: same supports and loads (gate of logs/tip_panel/PRESET.md).

    scripts/aeroenv.sh python tools/tip_panel_shell.py N base|glue held|free cp|proj
"""
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]

import numpy as np  # noqa: E402


def main(n, state, ends, load, z0=105.3, half=8.455992):
    import scipy.sparse as sp
    from te_states_prism import cut
    from te_states_shell import SIZING, glue_raw
    from tests.support import v2_blade as V
    from tip_panel import CP, PROJ, XC, Q

    from l7k_shell import Static

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node
    from aeroelast.core.mesh.model import MeshModel
    from aeroelast.elements import ElementFamily
    from aeroelast.models.blade.model import build_rust_properties

    raw = V.load_raw(0.25, None, (0.0, 1.0), chord_divisions=n, **SIZING)
    if state == "glue":
        raw = glue_raw(raw, 1.0)[0]
    pts, seg = cut(raw, z0)
    x_te, x_nose = pts[:, 0].min(), pts[:, 0].max()
    chord = x_nose - x_te
    skin = np.array([s[:2] for s in seg if s[3] == "skin"])
    web = np.setdiff1d(np.array([s[:2] for s in seg if s[3] not in ("skin", "te_bond")]).ravel(), [])
    x_web = pts[web, 0].min() - 1e-6
    layers = int(round(half / (chord / n)))
    z, m = np.linspace(0, half, layers + 1), len(pts)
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
    for lay, es in sets.items():
        mesh.add_element_set(ElementSet(name=f"S{lay}", elements=es))
    props = build_rust_properties(V._numad_data({**tables, "layups": [tables["layups"][lay] for lay in sets]}, [f"S{lay}" for lay in sets]))
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}})
    X = np.asarray(mesh.coords_array, float)
    N = len(X)
    fixed = np.zeros((N, 6), bool)
    fixed[X[:, 0] >= x_web] = True
    loose = X[:, 0] < x_web
    fixed[loose & (X[:, 2] < 1e-9)] = True if ends == "held" else [False, False, True, True, True, False]
    fixed[loose & (X[:, 2] > half - 1e-9)] |= np.array([False, False, True, True, True, False])
    f = np.zeros((N, 6))
    centre = pts[skin].mean((0, 1))
    for a, b in skin:
        if max(pts[a, 0], pts[b, 0]) > x_web + 1e-3:
            continue
        d, mid = pts[b] - pts[a], 0.5 * (pts[a] + pts[b])
        nrm = np.array([d[1], -d[0]])  # length = element length
        other = [s for s in skin if (pts[s, 0].min() <= mid[0] <= pts[s, 0].max()) and not ({*s} & {a, b})]
        y_other = np.mean([np.interp(mid[0], *(np.sort(pts[s], axis=0).T if pts[s[0], 0] <= pts[s[1], 0] and pts[s[0], 1] <= pts[s[1], 1] else pts[s][np.argsort(pts[s][:, 0])].T)) for s in other]) if other else centre[1]
        side = "suction" if mid[1] > y_other else "pressure"
        if (nrm[1] > 0) != (side == "suction"):
            nrm = -nrm
        t = -Q * np.interp((x_nose - mid[0]) / chord, XC, CP[side]) * nrm if load == "cp" else np.array([0.0, PROJ * np.hypot(*d)])
        for k in range(layers):
            for i in (k * m + a, k * m + b, (k + 1) * m + a, (k + 1) * m + b):
                f[i, :2] += 0.25 * t * (z[1] - z[0])
    r, c, v = asm._rust.assemble_k()
    K = sp.coo_matrix((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(6 * N,) * 2).tocsr()
    u = Static(asm, K, np.flatnonzero(~fixed.ravel())).solve(f.ravel()).reshape(N, 6)
    ring = np.array([int(np.argmin(np.linalg.norm(X - [*q, half], axis=1))) for q in pts])
    w = np.zeros(m)
    for a, b in skin:
        w[[a, b]] += 0.5 * np.linalg.norm(pts[a] - pts[b])
    q, U = pts - w @ pts / w.sum(), u[ring]
    free = (pts[:, 0] < x_web) & (w > 0)
    k = int(np.argmax(np.abs(U[:, 1]) * free))
    print(f"N{n:g} {state} {ends} {load}: TE {1e3 * U[np.argmin(pts[:, 0]), 1]:+.1f} mm  max {1e3 * U[k, 1]:+.1f} mm at x {pts[k, 0]:.2f}  rotation {np.degrees(w @ (q[:, 0] * U[:, 1] - q[:, 1] * U[:, 0]) / (w @ (q**2).sum(1))):+.3f} deg  load {f[:, 1].sum() / half:.0f} N/m", flush=True)


if __name__ == "__main__":
    main(float(sys.argv[1]), *sys.argv[2:5])
