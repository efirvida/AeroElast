"""L5 T99 addendum 2 (logs/l5_twoway/t99/README_addendum2_opensg.md): our mesh -> an OpenSG SG yaml (msg: solid, 2D, n_model 1, refined 1) -> the Timoshenko 6x6 in the BeamDyn frame.

Runs in ``$SCRATCH/envs/t99_opensg`` (OpenSG 2.4.0 from PyPI, JAX; ``pypardiso`` and ``pyamg`` added for the direct solver: with SciPy SuperLU alone the shipped airfoil tutorial stops with
"superlu: residual 1.0e-08 of |B| above 1e-08", see feasibility.md).  ``opensg`` is imported lazily: the conversion functions need numpy only.

Conventions read from OpenSG's documentation and source (README_addendum2_opensg.md section 2), not recalled:
* a 2D SG lies in the (y2, y3) plane (the first two node columns), the beam axis is x1; Timoshenko order [F1 F2 F3 M1 M2 M3] / [gamma11 2gamma12 2gamma13 kappa1 kappa2 kappa3] with
  Gamma11 = gamma11 + x3 kappa2 - x2 kappa3 (docs/theory/beam.md): M2 = int x3 sigma11, M3 = - int x2 sigma11, M1 = int (x2 sigma13 - x3 sigma12);
* the element frame (``elementOrientations``, 9 numbers per element = e1, e2, e3 with components (y2, y3, axial)): e1 = the fibre; the airfoil tutorial writes e1 = (0, 0, 1), e2 in plane, e3 = e1 x e2.
With (y2, y3) = (x, y) = (-h, c) of ``l5tw_t99_mesh.to_secfem_xy`` the cyclic (x1, x2, x3) = (z, x, y) is right-handed and the BeamDyn order is [F2, F3, F1, M2, M3, M1] of OpenSG: ``OPENSG_TO_BEAMDYN``.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t99_mesh as MS  # noqa: E402

OPENSG_TO_BEAMDYN = np.array([1, 2, 0, 4, 5, 3])


def to_beamdyn(K_os: np.ndarray) -> np.ndarray:
    """K[i, j] of BeamDyn = K_os[P[i], P[j]] with P = [1, 2, 0, 4, 5, 3] (no sign change: the (y2, y3, x1) = (-h, c, z) frame is the BeamDyn frame)."""
    P = OPENSG_TO_BEAMDYN
    K = np.asarray(K_os, float)[np.ix_(P, P)]
    return 0.5 * (K + K.T)


def tri3_to_tri6(nodes: np.ndarray, tris: np.ndarray):
    """Quadratic triangles from linear ones: one new node at the middle of every edge, gmsh order (v0 v1 v2, mid 01, mid 12, mid 20)."""
    nodes = np.asarray(nodes, float)
    tris = np.asarray(tris, int)
    edge_id: dict = {}
    mids = []
    cells = np.zeros((len(tris), 6), int)
    cells[:, :3] = tris
    for k, (a, b, c) in enumerate(tris):
        for j, (p, q) in enumerate(((a, b), (b, c), (c, a))):
            key = (min(p, q), max(p, q))
            if key not in edge_id:
                edge_id[key] = len(nodes) + len(mids)
                mids.append(0.5 * (nodes[p] + nodes[q]))
            cells[k, 3 + j] = edge_id[key]
    return np.vstack([nodes, np.asarray(mids)]), cells


def _frame_rows(normal_ch: np.ndarray) -> np.ndarray:
    """(E, 9): e1 = (0, 0, 1) the fibre (beam axis), e2 = the wall tangent, e3 = e1 x e2 (the inward normal), components (y2, y3, axial), in the (y2, y3) = (-h, c) frame."""
    beta = np.radians(MS.beta_deg_from_normal(normal_ch))
    e1 = np.tile([0.0, 0.0, 1.0], (len(beta), 1))
    e2 = np.stack([-np.sin(beta), np.cos(beta), np.zeros_like(beta)], axis=1)
    e3 = np.cross(e1, e2)
    return np.concatenate([e1, e2, e3], axis=1)


def _fmt_rows(a: np.ndarray, fmt: str) -> str:
    return "\n".join("- [" + ", ".join(fmt % v for v in row) + "]" for row in a)


def opensg_yaml(mesh: MS.Mesh, materials: dict, *, order: int = 6, swap: bool = False, solver: str = "direct") -> str:
    """The SG yaml of ``mesh``.  ``order`` 3 keeps the linear triangles, 6 adds the mid-edge nodes.  ``swap`` rotates the material frame by 90 deg (hoop <-> normal, sensitivity S2)."""
    xy = MS.to_secfem_xy(mesh.nodes)
    if order == 6:
        xy, cells = tri3_to_tri6(xy, mesh.tris)
    elif order == 3:
        cells = mesh.tris
    else:
        raise ValueError("order must be 3 or 6")
    normal = mesh.normal
    if swap:  # beta + 90 deg: rotate the normal by 90 deg in the (c, h) frame -> the tangent takes its place
        normal = np.stack([-mesh.normal[:, 1], mesh.normal[:, 0]], axis=1)
    mats = []
    for n in mesh.material_names:
        m = materials[n]
        if m["kind"] == "iso":
            G = m["E"] / (2.0 * (1.0 + m["nu"]))
            mats.append(f"- name: {n}\n  E: [{m['E']!r}, {m['E']!r}, {m['E']!r}]\n  G: [{G!r}, {G!r}, {G!r}]\n  nu: [{m['nu']!r}, {m['nu']!r}, {m['nu']!r}]\n  rho: {m['rho']!r}")
        else:
            mats.append(f"- name: {n}\n  E: [{m['E1']!r}, {m['E2']!r}, {m['E3']!r}]\n  G: [{m['G12']!r}, {m['G13']!r}, {m['G23']!r}]\n  nu: [{m['nu12']!r}, {m['nu13']!r}, {m['nu23']!r}]\n  rho: {m['rho']!r}")
    parts = ["msg: solid", "refined: 1", "n_model: 1", f"solver: {solver}", "nodes:", _fmt_rows(xy, "%.12g"), "elements:", _fmt_rows(cells + 1, "%d"),
             "mat_id: [" + ", ".join(str(int(k) + 1) for k in mesh.mat) + "]", "elementOrientations:", _fmt_rows(_frame_rows(normal), "%.12g"), "materials:", "\n".join(mats)]
    return "\n".join(parts) + "\n"


def solve_mesh_opensg(mesh: MS.Mesh, materials: dict, workdir, *, order: int = 3, swap: bool = False, solver: str = "direct") -> dict:
    """K (6x6, BeamDyn frame) of ``mesh`` by OpenSG ``msg_homo`` (public API of the README: ``opensg.msg_homo(yaml) -> Result``, ``Result.const_law``)."""
    import opensg

    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    path = workdir / "sg.yaml"
    path.write_text(opensg_yaml(mesh, materials, order=order, swap=swap, solver=solver))
    t0 = time.time()
    res = opensg.msg_homo(str(path))
    K_os = np.asarray(res.const_law, float)
    if K_os.shape != (6, 6):
        raise ValueError(f"OpenSG returned a {K_os.shape} law, expected the 6x6 Timoshenko law")
    return {"K": to_beamdyn(K_os), "K_opensg_order": K_os, "seconds": time.time() - t0, "n_tris": int(len(mesh.tris)), "n_nodes": int(len(mesh.nodes)), "order": order}
