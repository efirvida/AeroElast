"""L5 two-way T105, M1: the canonical tapered (or untapered) box as OUR shell, through the same assembler, element, property class and solver path as the blade.

``build(level, tapered)``: nodes on the mid-line rectangle (corners at the wall junctions) scaled by ``s(z_j)`` at the graded rows of ``l5tw_t105_core``, bilinear quads, one
``ShellProperty`` per distinct thickness (wall thickness x ``s`` at the row's mid height), the pattern of ``l5tw_t100_core.thin_wall_prism`` generalised to a tapered ring.
``solve(model, force, moment)``: root ring clamped (6 dofs), tip ring ONE rigid body (``l5tw_t100_core.rigid_body_transform``), the tip force at (p, 0, L) as the wrench on the master
(``wrench_at_master``) for the positions of the README, and the pure tip moment (-x_hat M); exact elimination ``K_B = T^t K T`` (``l5tw_t98_core.reduce_system``), sparse LU.
Returns the planar rigid twist ``w_z`` of every row (``l5tw_t105_core.planar_twist``) for every load case.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t105_core as C  # noqa: E402


def _walls():
    b, a = C.B_MID, C.A_MID
    v = [(-b / 2, -a / 2), (b / 2, -a / 2), (b / 2, a / 2), (-b / 2, a / 2)]
    # bottom flange, trailing-edge wall (+x), top flange, leading-edge wall (-x)
    return [(v[0], v[1], C.T_FL, "c"), (v[1], v[2], C.T_TE, "h"), (v[2], v[3], C.T_FL, "c"), (v[3], v[0], C.T_LE, "h")]


def build(level: str, tapered: bool = True) -> dict:
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.material import IsotropicMaterial
    from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node
    from aeroelast.core.mesh.model import MeshModel
    from aeroelast.core.properties import ShellProperty
    from aeroelast.elements import ElementFamily

    lv = C.LEVELS[level]
    n_c, n_h = lv["shell"]
    z = C.graded_rows(lv["n_z"], tapered)
    pts, wall_of = [], []
    for w, (p0, p1, _t, kind) in enumerate(_walls()):
        n = n_c if kind == "c" else n_h
        for k in range(n):
            pts.append(np.array(p0) + (np.array(p1) - np.array(p0)) * k / n)
            wall_of.append(w)
    pts, wall_of = np.array(pts), np.array(wall_of)
    n_ring = len(pts)
    walls = _walls()
    mesh = MeshModel()
    nodes = {}
    for j, zj in enumerate(z):
        sj = float(C.scale(zj, tapered))
        for i, p in enumerate(pts):
            nodes[i, j] = Node([p[0] * sj, p[1] * sj, float(zj)], geometric_node=False)
            mesh.add_node(nodes[i, j])
    sets: dict[float, set] = {}
    volume = 0.0
    for j in range(len(z) - 1):
        s_mid = float(C.scale(0.5 * (z[j] + z[j + 1]), tapered))
        for i in range(n_ring):
            i2 = (i + 1) % n_ring
            e = MeshElement(nodes=[nodes[i, j], nodes[i2, j], nodes[i2, j + 1], nodes[i, j + 1]], element_type=ElementType.quad)
            mesh.add_element(e)
            t = walls[wall_of[i]][2] * s_mid
            sets.setdefault(round(t, 12), set()).add(e)
            c = [np.array(nodes[ii, jj].coords) for ii, jj in ((i, j), (i2, j), (i2, j + 1), (i, j + 1))]
            volume += 0.5 * (np.linalg.norm(np.cross(c[1] - c[0], c[3] - c[0])) + np.linalg.norm(np.cross(c[1] - c[2], c[3] - c[2]))) * t
    material = IsotropicMaterial(name="mat", E=C.E, nu=C.NU, rho=2700.0)
    props = {}
    for t, els in sets.items():
        name = f"T{t:.9g}"
        mesh.add_element_set(ElementSet(name, els))
        props[name] = ShellProperty(material, t)
    asm = MeshAssembler(mesh=mesh, model={"elements": {"span_direction": [0.0, 0.0, 1.0], "element_family": ElementFamily.SHELL, "properties": props}})
    X = np.zeros((len(asm.nodes), 3))
    ids = np.zeros((n_ring, len(z)), dtype=int)
    for (i, j), nd in nodes.items():
        idx = asm.node_id_to_index[nd.id]
        X[idx] = nd.coords
        ids[i, j] = idx
    r, c, v = asm._rust.assemble_k()
    K = sp.coo_matrix((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(asm.dofs_count, asm.dofs_count)).tocsr()
    return {"asm": asm, "mesh": mesh, "X": X, "rings": [ids[:, j] for j in range(len(z))], "K": K, "volume": float(volume), "level": level, "tapered": tapered, "z": z}


def solve(model: dict, force: float = C.FORCE, moment: float = C.MOMENT, positions=C.P_POS) -> dict:
    import l5tw_t100_core as T100
    from l5tw_t98_core import reduce_system

    X, K, rings = model["X"], model["K"], model["rings"]
    n_dof = K.shape[0]
    free_mask = np.ones(n_dof, bool)
    for i in rings[0]:
        free_mask[6 * i:6 * i + 6] = False
    tip = rings[-1]
    T, active = T100.rigid_body_transform(X, tip, 0, n_dof)
    KB, _f0, free_B = reduce_system(K, np.zeros(n_dof), T, active, free_mask)
    solve_B = T100.scipy_solver(KB, free_B)
    xm = X[tip[0]]
    z_tip = float(X[tip, 2].mean())

    def run(F, M):
        f = np.zeros(n_dof)
        f[6 * tip[0]:6 * tip[0] + 3], f[6 * tip[0] + 3:6 * tip[0] + 6] = F, M
        u = T @ solve_B(T.T @ f)
        U = np.column_stack([u[0::6], u[1::6], u[2::6]])
        return np.array([C.planar_twist(X[r], U[r]) for r in rings])

    out = {}
    for p in positions:
        Fv, Mv = T100.wrench_at_master(np.array([0.0, force, 0.0]), np.array([p, 0.0, z_tip]), xm)
        out[f"F{p:+.2f}"] = run(Fv, Mv)
    out["M"] = run(np.zeros(3), np.array([-moment, 0.0, 0.0]))
    out["T"] = run(np.zeros(3), np.array([0.0, 0.0, 1.0e3]))
    z = np.array([X[r, 2].mean() for r in rings])
    return {"z": z, "w": out, "force": force, "moment": moment}
