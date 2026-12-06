"""L5 two-way T11c (S8 S2): thin circular tube cantilever under a dead tip force (a CURVED closed section, the blade's kind of section), ours vs CalculiX S8R NLGEOM.

    scripts/aeroenv.sh python -u tools/l5tw_t11c_tube.py <out.json> --code ours|ccx --meshes 16x50 32x100 [--alphas 0.5 1 2] [--steps 8]

R = 1, t = 0.1, L = 40, E = 1e6, nu = 0.3, axis x, clamped at x = 0, dead force P in +z shared uniformly over the ring at x = L, alpha = P L^2 / EI with
EI = E pi R^3 t (thin ring).  The reference is the exact elastica of that EI, a SOFT guide only: ovalization (Brazier) and shear soften the tube by a few
percent at kappa R^2 / t = 0.1-0.4 of the Brazier limit 0.33; the arbiter between the two shell codes is their mutual agreement, which no beam reference can
replace.  Tip reading = ring-average displacement of the loaded ring.  Mesh ``NTxNX`` = MITC4 ``NT`` around x ``NX`` along; S8R uses ``NT/2 x NX/2``.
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

R, T, LEN, E, NU = 1.0, 0.1, 40.0, 1.0e6, 0.3
EI = E * math.pi * R**3 * T
T0 = time.time()


def stamp(msg):
    print(f"[{time.time() - T0:6.0f}s] {msg}", flush=True)


def ours(alpha: float, nt: int, nx: int, steps: int) -> dict:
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
    for j in range(nx + 1):
        for i in range(nt):
            th = 2.0 * math.pi * i / nt
            nd = Node([LEN * j / nx, R * math.cos(th), R * math.sin(th)], geometric_node=False)
            mesh.add_node(nd)
            grid[(i, j)] = nd
    for j in range(nx):
        for i in range(nt):
            i2 = (i + 1) % nt
            mesh.add_element(MeshElement(nodes=[grid[(i, j)], grid[(i, j + 1)], grid[(i2, j + 1)], grid[(i2, j)]], element_type=ElementType.quad))
    mesh.add_node_set(NodeSet("clamped", {grid[(i, 0)] for i in range(nt)}))
    mesh.add_node_set(NodeSet("loaded", {grid[(i, nx)] for i in range(nt)}))
    mesh.add_element_set(ElementSet("shell", set(mesh.elements)))
    cfg = {"solver": {"scheme": "newton", "continuation_steps": steps, "continuation_max_steps": 16 * steps},
           "elements": {"element_family": ElementFamily.SHELL,
                        "properties": {"shell": ShellProperty(material=IsotropicMaterial(name="tube", E=E, nu=NU, rho=1.0), thickness=T)},
                        "span_direction": (1.0, 0.0, 0.0)}}
    solver = StaticNonlinearSolver(mesh, cfg)
    dpn = solver.domain.dofs_per_node
    dofs = []
    for i in range(nt):
        i0 = mesh.node_id_to_index[grid[(i, 0)].id] * dpn
        dofs.extend(range(i0, i0 + dpn))
    solver.add_dirichlet_conditions([DirichletCondition(dofs, 0.0)])
    P = alpha * EI / LEN**2
    ring = []
    for i in range(nt):
        i0 = mesh.node_id_to_index[grid[(i, nx)].id] * dpn
        ring.append(i0)
        f = [0.0] * dpn
        f[2] = P / nt
        solver.add_nodal_loads([NodalLoad(list(range(i0, i0 + dpn)), f)])
    t0 = time.time()
    u = np.asarray(solver.solve(), dtype=np.float64)
    return {"alpha": alpha, "w": float(np.mean([u[i0 + 2] for i0 in ring])) / LEN, "u": float(np.mean([u[i0] for i0 in ring])) / LEN, "seconds": time.time() - t0}


def ccx(alpha: float, nt: int, nx: int, steps: int, ccx_bin: str, workdir: Path) -> dict:
    from tests.support.ccx_io import run_ccx
    from tests.support.ccx_surface import node_id, read_dat_displacements, write_s8r_surface_deck

    P = alpha * EI / LEN**2
    ring = [node_id(i, 2 * nx, nt, periodic=True) for i in range(2 * nt)]
    share = np.array([1.0 / 3.0 if i % 2 == 0 else 2.0 / 3.0 for i in range(2 * nt)])
    share /= share.sum()
    inp = workdir / f"tube_a{alpha:g}_{nt}x{nx}.inp"
    write_s8r_surface_deck(inp, lambda u, v: (LEN * v, R * math.cos(2 * math.pi * u), R * math.sin(2 * math.pi * u)), nt, nx, young=E, poisson=NU, thickness=T,
                           boundary=lambda x, y, z: range(1, 7) if abs(x) < 1e-9 else (), periodic_u=True,
                           nodal_loads={nid: (3, P * s) for nid, s in zip(ring, share)}, print_nodes=ring, nlgeom=steps)
    t0 = time.time()
    res = run_ccx(inp, ccx_bin)
    if res.returncode != 0:
        raise RuntimeError(f"ccx failed {inp.name}: {res.stdout[-600:]}")
    d = read_dat_displacements(inp.with_suffix(".dat"))
    # ring-average with the same nodal weights as the load (the S8R ring has vertex + midside nodes)
    w = float(sum(s * d[nid][2] for nid, s in zip(ring, share))) / LEN
    ux = float(sum(s * d[nid][0] for nid, s in zip(ring, share))) / LEN
    return {"alpha": alpha, "w": w, "u": ux, "seconds": time.time() - t0}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out")
    ap.add_argument("--code", choices=["ours", "ccx"], required=True)
    ap.add_argument("--meshes", nargs="+", default=["16x50", "32x100"])
    ap.add_argument("--alphas", type=float, nargs="+", default=[0.5, 1.0, 2.0])
    ap.add_argument("--steps", type=int, default=8)
    ap.add_argument("--ccx-bin", default=os.environ.get("CCX_BIN", str(HERE.parent / ".venv/bin/ccx_i8")))
    a = ap.parse_args()
    workdir = Path(tempfile.mkdtemp(prefix="l5_t11c_tube_", dir=os.environ.get("TMPDIR")))
    out = {"code": a.code, "R": R, "t": T, "L": LEN, "E": E, "nu": NU, "meshes": {}}
    for m in a.meshes:
        nt, nx = (int(x) for x in m.split("x"))
        rows = []
        for al in a.alphas:
            r = ours(al, nt, nx, a.steps) if a.code == "ours" else ccx(al, nt // 2, nx // 2, a.steps, a.ccx_bin, workdir)
            rows.append(r)
            ref = C.elastica_tip(al)
            stamp(f"{a.code} {m} alpha={al:g}: w/L {r['w']:.5f} (elastica {ref['w']:.5f}, {C.rel_err(r['w'], ref['w']):+.2f} %)  u/L {r['u']:.5f} ({ref['u']:.5f})  {r['seconds']:.0f}s")
        out["meshes"][m] = C.error_table(rows)
        Path(a.out).write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
