"""L5 two-way T11c (S8 S2): Sze et al. 2004 slit annular plate (bending + twist, rotations about two axes), our TL static path vs CalculiX S8R NLGEOM.

    scripts/aeroenv.sh python -u tools/l5tw_t11c_annulus.py <out.json> --code ours|ccx --meshes 40x4 80x8 [--loads 0.2 0.4 0.6 0.8] [--steps 8]

Ri = 6, Ro = 10, t = 0.03, E = 21e6, nu = 0; one end of the slit clamped (theta = 0), a uniform dead line load P per unit radial length in +z on the other
(theta = 2 pi), P_max = 0.8.  Mesh ``NxM`` = MITC4 ``N`` (hoop) x ``M`` (radial); S8R uses ``N/2 x M/2`` elements (same node spacing).  Tip points A (outer) and B (inner)
of the loaded edge, displacement ``(u, v, w)``.  NO tabulated reference is in the repo or was retrievable: this is a code-vs-code comparison, never a verdict.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import l5tw_t11c_core as C  # noqa: E402

RI, RO, T, E, NU = 6.0, 10.0, 0.03, 21.0e6, 0.0
SLIT = 1e-5  # rad, S8R decks only
T0 = time.time()


def stamp(msg):
    print(f"[{time.time() - T0:6.0f}s] {msg}", flush=True)


def ours(P: float, nt: int, nr: int, steps: int) -> dict:
    from aeroelast.core.bc import DirichletCondition, NodalLoad
    from aeroelast.core.material import IsotropicMaterial
    from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node, NodeSet
    from aeroelast.core.mesh.model import MeshModel
    from aeroelast.core.properties import ShellProperty
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.elasticity.static_nonlinear import StaticNonlinearSolver

    Node._id_counter = 0
    MeshElement._id_counter = 0
    mesh = MeshModel()
    grid = {}
    for j in range(nr + 1):
        r = RI + (RO - RI) * j / nr
        for i in range(nt + 1):
            th = 2.0 * math.pi * i / nt
            nd = Node([r * math.cos(th), r * math.sin(th), 0.0], geometric_node=False)
            mesh.add_node(nd)
            grid[(i, j)] = nd
    for j in range(nr):
        for i in range(nt):
            mesh.add_element(MeshElement(nodes=[grid[(i, j)], grid[(i, j + 1)], grid[(i + 1, j + 1)], grid[(i + 1, j)]], element_type=ElementType.quad))
    mesh.add_node_set(NodeSet("clamped", {grid[(0, j)] for j in range(nr + 1)}))
    mesh.add_node_set(NodeSet("loaded", {grid[(nt, j)] for j in range(nr + 1)}))
    mesh.add_element_set(ElementSet("plate", set(mesh.elements)))
    cfg = {"solver": {"scheme": "newton", "continuation_steps": steps, "continuation_max_steps": 16 * steps},
           "elements": {"element_family": ElementFamily.SHELL,
                        "properties": {"plate": ShellProperty(material=IsotropicMaterial(name="sze", E=E, nu=NU, rho=1.0), thickness=T)},
                        "span_direction": (1.0, 0.0, 0.0)}}
    solver = StaticNonlinearSolver(mesh, cfg)
    dpn = solver.domain.dofs_per_node
    dofs = []
    for j in range(nr + 1):
        i0 = mesh.node_id_to_index[grid[(0, j)].id] * dpn
        dofs.extend(range(i0, i0 + dpn))
    solver.add_dirichlet_conditions([DirichletCondition(dofs, 0.0)])
    wts = C.edge_weights(nr + 1, quadratic=False)
    for j in range(nr + 1):
        i0 = mesh.node_id_to_index[grid[(nt, j)].id] * dpn
        f = [0.0] * dpn
        f[2] = P * (RO - RI) * wts[j]
        solver.add_nodal_loads([NodalLoad(list(range(i0, i0 + dpn)), f)])
    t0 = time.time()
    u = np.asarray(solver.solve(), dtype=np.float64)
    ia, ib = (mesh.node_id_to_index[grid[(nt, j)].id] * dpn for j in (nr, 0))
    return {"P": P, "A": u[ia:ia + 3].tolist(), "B": u[ib:ib + 3].tolist(), "seconds": time.time() - t0}


def ccx(P: float, nt: int, nr: int, steps: int, ccx_bin: str, workdir: Path) -> dict:
    from tests.support.ccx_io import run_ccx
    from tests.support.ccx_surface import node_id, read_dat_displacements, write_s8r_surface_deck

    wts = C.edge_weights(2 * nr + 1, quadratic=True)
    nodes = {j: node_id(2 * nt, j, nt) for j in range(2 * nr + 1)}
    inp = workdir / f"annulus_p{P:g}_{nt}x{nr}.inp"
    # the two ends of the slit are 1e-5 rad apart, so the deck's boundary rule (coordinates only) can tell the clamped end from the loaded one
    def point(u, v):
        th = (2.0 * math.pi - SLIT) * u
        r = RI + (RO - RI) * v
        return (r * math.cos(th), r * math.sin(th), 0.0)

    write_s8r_surface_deck(inp, point, nt, nr,
                           young=E, poisson=NU, thickness=T, boundary=lambda x, y, z: range(1, 7) if abs(y) < 1e-9 and x > 0 else (),
                           nodal_loads={nodes[j]: (3, P * (RO - RI) * wts[j]) for j in range(2 * nr + 1)}, print_nodes=[nodes[0], nodes[2 * nr]], nlgeom=steps)
    t0 = time.time()
    res = run_ccx(inp, ccx_bin)
    if res.returncode != 0:
        raise RuntimeError(f"ccx failed {inp.name}: {res.stdout[-600:]}")
    d = read_dat_displacements(inp.with_suffix(".dat"))
    return {"P": P, "A": [float(x) for x in d[nodes[2 * nr]][:3]], "B": [float(x) for x in d[nodes[0]][:3]], "seconds": time.time() - t0}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out")
    ap.add_argument("--code", choices=["ours", "ccx"], required=True)
    ap.add_argument("--meshes", nargs="+", default=["40x4", "80x8"])
    ap.add_argument("--loads", type=float, nargs="+", default=[0.2, 0.4, 0.6, 0.8])
    ap.add_argument("--steps", type=int, default=8)
    ap.add_argument("--ccx-bin", default=os.environ.get("CCX_BIN", str(HERE.parent / ".venv/bin/ccx_i8")))
    a = ap.parse_args()
    workdir = Path(tempfile.mkdtemp(prefix="l5_t11c_ann_", dir=os.environ.get("TMPDIR")))
    out = {"code": a.code, "Ri": RI, "Ro": RO, "t": T, "E": E, "nu": NU, "meshes": {}}
    for m in a.meshes:
        nt, nr = (int(x) for x in m.split("x"))
        rows = []
        for P in a.loads:
            r = ours(P, nt, nr, a.steps) if a.code == "ours" else ccx(P, nt // 2, nr // 2, a.steps, a.ccx_bin, workdir)
            rows.append(r)
            stamp(f"{a.code} {m} P={P:g}: A (u,v,w) {np.round(r['A'], 4).tolist()}  B {np.round(r['B'], 4).tolist()}  {r['seconds']:.0f}s")
        out["meshes"][m] = rows
        Path(a.out).write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
