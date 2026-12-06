"""L5 two-way T11c (S8 S2): Sze et al. 2004 cantilever strip under end shear, our TL static path and CalculiX S8R NLGEOM vs the exact elastica.

    scripts/aeroenv.sh python -u tools/l5tw_t11c_run.py <out.json> --code ours|ccx --meshes 16 32 64 [--alphas 0.5 1 2 3 4] [--steps 8]
        [--ccx-bin .venv/bin/ccx_i8] [--workdir $SCRATCH/tmp/l5_t11c] [--ny 2]

``ours``: ``StaticNonlinearSolver`` (default ``scheme: newton`` = the ``assemble_fint(u, True)`` / ``assemble_kt(u)`` route of the L5 tools), MITC4 ``nx x ny``,
dead consistent nodal tip load, tip = centre of the free edge.  ``ccx``: S8R ``n x ny`` (``write_s8r_surface_deck``, NLGEOM, ``n`` increments of
1/``steps`` of the load), dead CLOAD with the quadratic-edge shares.  One independent solve per load level; mesh = the number of span elements for MITC4
and span element PAIRS of node spacing for S8R, i.e. the same node spacing L/``nx`` (``n = nx / 2`` S8R elements).
"""

from __future__ import annotations

import argparse
import json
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

T0 = time.time()


def stamp(msg):
    print(f"[{time.time() - T0:6.0f}s] {msg}", flush=True)


def ours_tip(alpha: float, nx: int, ny: int, steps: int) -> dict:
    from aeroelast.core.bc import DirichletCondition, NodalLoad
    from aeroelast.core.material import IsotropicMaterial
    from aeroelast.core.properties import ShellProperty
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.elasticity.static_nonlinear import StaticNonlinearSolver
    from tests.support.strip_cantilever import build_cantilever_mesh, get_center_node

    mesh = build_cantilever_mesh(L=C.L, b=C.B, nx=nx, ny=ny)
    cfg = {"solver": {"scheme": "newton", "continuation_steps": steps, "continuation_max_steps": 16 * steps},
           "elements": {"element_family": ElementFamily.SHELL,
                        "properties": {"plate": ShellProperty(material=IsotropicMaterial(name="sze", E=C.E, nu=C.NU, rho=1.0), thickness=C.H)},
                        "span_direction": (1.0, 0.0, 0.0)}}
    solver = StaticNonlinearSolver(mesh, cfg)
    dpn = solver.domain.dofs_per_node
    clamped = []
    for node in mesh.get_node_set("clamped").nodes.values():
        i0 = mesh.node_id_to_index[node.id] * dpn
        clamped.extend(range(i0, i0 + dpn))
    solver.add_dirichlet_conditions([DirichletCondition(clamped, 0.0)])
    nodes = sorted(mesh.get_node_set("free_edge").nodes.values(), key=lambda n: float(n.y))
    wts = C.edge_weights(len(nodes), quadratic=False)
    P = alpha * C.EI / C.L**2
    for node, wt in zip(nodes, wts):
        i0 = mesh.node_id_to_index[node.id] * dpn
        f = [0.0] * dpn
        f[2] = P * wt
        solver.add_nodal_loads([NodalLoad(list(range(i0, i0 + dpn)), f)])
    t0 = time.time()
    u = np.asarray(solver.solve(), dtype=np.float64)
    ic = mesh.node_id_to_index[get_center_node(mesh, C.L, C.B).id]
    return {"alpha": alpha, "w": abs(u[ic * dpn + 2]) / C.L, "u": u[ic * dpn] / C.L, "theta_dof": float(u[ic * dpn + 4]), "seconds": time.time() - t0}


def ccx_tip(alpha: float, n: int, ny: int, steps: int, ccx_bin: str, workdir: Path) -> dict:
    from tests.support.ccx_io import run_ccx
    from tests.support.ccx_surface import node_id, read_dat_displacements, write_s8r_surface_deck

    nv = ny
    P = alpha * C.EI / C.L**2
    wts = C.edge_weights(2 * nv + 1, quadratic=True)
    tip = node_id(2 * n, nv, n)
    inp = workdir / f"sze_a{alpha:g}_n{n}.inp"
    write_s8r_surface_deck(inp, lambda u, v: (C.L * u, C.B * v, 0.0), n, nv, young=C.E, poisson=C.NU, thickness=C.H,
                           boundary=lambda x, y, z: range(1, 7) if abs(x) < 1e-12 else (),
                           nodal_loads={node_id(2 * n, j, n): (3, P * wts[j]) for j in range(2 * nv + 1)}, print_nodes=[tip], nlgeom=steps)
    t0 = time.time()
    res = run_ccx(inp, ccx_bin)
    if res.returncode != 0:
        raise RuntimeError(f"ccx failed {inp.name} rc={res.returncode}: {res.stdout[-800:]}")
    d = read_dat_displacements(inp.with_suffix(".dat"))[tip]
    return {"alpha": alpha, "w": abs(float(d[2])) / C.L, "u": float(d[0]) / C.L, "seconds": time.time() - t0}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out")
    ap.add_argument("--code", choices=["ours", "ccx"], required=True)
    ap.add_argument("--meshes", type=int, nargs="+", default=[16, 32, 64], help="span node spacing L/nx (MITC4 nx); S8R uses nx/2 elements")
    ap.add_argument("--alphas", type=float, nargs="+", default=[0.5, 1.0, 2.0, 3.0, 4.0])
    ap.add_argument("--steps", type=int, default=8)
    ap.add_argument("--ny", type=int, default=2)
    ap.add_argument("--ccx-bin", default=os.environ.get("CCX_BIN", str(HERE.parent / ".venv/bin/ccx_i8")))
    ap.add_argument("--workdir", default=None)
    a = ap.parse_args()
    workdir = Path(a.workdir or tempfile.mkdtemp(prefix="l5_t11c_", dir=os.environ.get("TMPDIR")))
    workdir.mkdir(parents=True, exist_ok=True)
    out = {"code": a.code, "L": C.L, "b": C.B, "h": C.H, "E": C.E, "nu": C.NU, "ny": a.ny, "steps": a.steps, "meshes": {}}
    for nx in a.meshes:
        rows = []
        for al in a.alphas:
            r = ours_tip(al, nx, a.ny, a.steps) if a.code == "ours" else ccx_tip(al, nx // 2, a.ny, a.steps, a.ccx_bin, workdir)
            rows.append(r)
            ref = C.elastica_tip(al)
            stamp(f"{a.code} nx={nx} alpha={al:g}: w/L {r['w']:.5f} (ref {ref['w']:.5f}, {C.rel_err(r['w'], ref['w']):+.2f} %)  u/L {r['u']:.5f} (ref {ref['u']:.5f}, {C.rel_err(r['u'], ref['u']):+.2f} %)  {r['seconds']:.0f}s")
        out["meshes"][str(nx)] = C.error_table(rows)
        Path(a.out).write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
