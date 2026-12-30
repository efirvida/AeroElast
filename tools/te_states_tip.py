"""Why the real blade looks soft in torsion near the tip: the same torque introduced in three ways, the twist read in two ways (odd L55).

    scripts/aeroenv.sh python tools/te_states_tip.py N

spread: over all tip nodes, as in te_states_shell.py; rigid: the tip section moves as a rigid body; webs: on the web nodes of the section at about 110 m.
"energy" is the strain energy per unit of span, which needs no read of the twist: GJ = T^2 / (2 dE/dz). The share of the webs is kept apart.
"""
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]

import numpy as np  # noqa: E402
import scipy.sparse as sp  # noqa: E402


def main(n):
    from l7k_shell import Static, min_norm
    from l7l_rings import mesh_rings, skin_wall_edges
    from te_states_shell import SIZING

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.bem.section_contour import ring_section_rotation, ring_tributary_lengths
    from tests.support import v2_blade as V

    mesh, props = V.build_v2_blade(0.25, skin_reference="mid", chord_divisions=n, **SIZING)
    X = np.asarray(mesh.coords_array, float)
    span = np.array([0.0, 0.0, 1.0])
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": tuple(span), "properties": props}})
    edges = skin_wall_edges(mesh)
    skin = np.unique(edges)
    web = np.array(sorted(mesh.node_id_to_index[i] for i in mesh.get_node_set("allWebNods").node_ids))
    full = [r for r in mesh_rings(mesh) if np.isin(r, skin).sum() >= 8]
    index = lambda name: np.array(sorted(mesh.node_id_to_index[i] for i in mesh.get_node_set(name).node_ids))  # noqa: E731
    root, tip = index("RootNodes"), index("TipNodes")
    n_dof = asm.dofs_count
    free = np.setdiff1d(np.arange(n_dof), (root[:, None] * 6 + np.arange(6)).ravel())
    r, c, v = asm._rust.assemble_k()
    K = sp.coo_matrix((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(n_dof, n_dof)).tocsr()

    def torque(nodes):
        f3 = min_norm(X[nodes] - X[nodes].mean(0), np.zeros(3), span)
        f = np.zeros(n_dof)
        for d in range(3):
            f[nodes * 6 + d] = f3[:, d]
        return f

    conn = [[mesh.node_id_to_index[i] for i in e.node_ids] for e in mesh.elements]
    webs_only = {e.id for e in mesh.get_element_set("allWebEls").elements}
    is_web = np.array([e.id in webs_only for e in mesh.elements])
    size = np.array([(len(k) * 6) ** 2 for k in conn])
    assert size.sum() == len(v), (size.sum(), len(v))  # one dense block per element
    start = np.concatenate([[0], np.cumsum(size)])
    zmid = np.array([X[k, 2].mean() for k in conn])
    assert all(set(np.asarray(r[start[i] : start[i + 1]]) // 6) == set(conn[i]) for i in range(0, len(conn), 997))
    r, c, v = (np.asarray(t) for t in (r, c, v))
    near = min(full, key=lambda q: abs(X[q, 2].mean() - 110.0))
    box = near[np.isin(near, web)]
    arm, dofs = X[tip] - X[tip].mean(0), (tip[:, None] * 6 + np.arange(6)).ravel()
    modes = np.zeros((len(dofs), 6))
    for i, a in enumerate(arm):
        turn = np.array([[0, a[2], -a[1]], [-a[2], 0, a[0]], [a[1], -a[0], 0]])
        modes[6 * i : 6 * i + 6] = np.block([[np.eye(3), turn], [np.zeros((3, 3)), np.eye(3)]])
    q, _ = np.linalg.qr(modes)
    stiff = 1e3 * K.diagonal()[dofs].max() * (np.eye(len(dofs)) - q @ q.T)
    rr, cc = np.meshgrid(dofs, dofs, indexing="ij")
    K_rigid = K + sp.coo_matrix((stiff.ravel(), (rr.ravel(), cc.ravel())), shape=K.shape).tocsr()

    rec = {"chord_divisions": n, "box_z": float(X[near, 2].mean()), "box_nodes": len(box), "z": [float(X[k, 2].mean()) for k in full]}
    free_end = Static(asm, K, free)
    for name, solver, f in (("spread", free_end, torque(tip)), ("webs", free_end, torque(box)), ("rigid", None, torque(tip))):
        u = (solver or Static(asm, K_rigid, free)).solve(f)
        U = np.column_stack([u[d::6] for d in range(3)])
        density = np.add.reduceat(0.5 * u[r] * v * u[c], start[:-1])
        s, b = [], []
        for k in full:
            ks, kb = k[np.isin(k, skin)], k[np.isin(k, web)]
            s.append(float(ring_section_rotation(X[ks], U[ks], span, weights=ring_tributary_lengths(ks, edges, X))))
            b.append(float(ring_section_rotation(X[kb], U[kb], span)) if len(kb) >= 4 else None)
        grid = np.arange(60.0, 116.0, 1.0)
        pick = lambda mask: [float(density[mask & (zmid >= a) & (zmid < a + 1)].sum()) for a in grid]  # noqa: E731
        rec[name] = {"skin": s, "webs": b, "energy_z": (grid + 0.5).tolist(), "energy": pick(np.ones(len(zmid), bool)), "energy_webs": pick(is_web), "work": float(0.5 * f @ u), "energy_total": float(density.sum())}
    (REPO / f"logs/te_states/shell/tip_n{n:g}.txt").write_text(json.dumps(rec) + "\n")


if __name__ == "__main__":
    main(float(sys.argv[1]))
