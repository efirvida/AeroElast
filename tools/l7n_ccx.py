"""T71 / S48 (1): the shell solver vs CalculiX S8R on the SAME mesh and the SAME nodal force vector, for ONE unit tip load (flap force | edge force | torque), non-rotating.

Same-physics reference (mid-surface shells, same layups, clamped root) for the question "is the flap-force -> twist coupling of the shell an artefact of our code?": if the shell
and an independent shell code agree on the twist-rate profile of the unit loads, the coupling is a property of the modelled structure, not of the implementation.  The mesh, the
min-norm tip load (``l7k_shell.min_norm`` on TipNodes at the BeamDyn reference-axis point), the ring reads (``ring_section_rotation`` eq / skin) are those of ``tools/l7n_unit.py``;
the CalculiX run follows ``tools/l3v2_ccx_s7_parity.py`` (``write_ccx_mesh(quadratic=True)``, ``RootNodes`` clamped, ``run_ccx``/``parse_frd_disp`` of ``tests/support/ccx_io``).

    CCX_BIN=<ccx_i8> OMP_NUM_THREADS=16 CCX_NPROC_EQUATION_SOLVER=16 scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l7n_ccx.py <N> <flap|edge|tors> <out.json>
"""
from __future__ import annotations

import json
import logging
import os
import shutil
import sys
import tempfile
import time
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7k_shell as S  # noqa: E402
import l7n_unit as U  # noqa: E402
import twist_p1 as tp  # noqa: E402

bp = S.bp


def main():
    N, load, out_path = float(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
    t0 = time.time()
    stamp = lambda msg: print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)  # noqa: E731
    logging.getLogger().setLevel(logging.ERROR)
    import aeroelast
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.mesh.io.writers import write_ccx_mesh
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.bem.section_contour import ring_section_rotation, ring_tributary_lengths
    from l7l_rings import mesh_rings, skin_wall_edges
    from tests.support.ccx_io import fail_ccx, parse_frd_disp, run_ccx
    from tests.support.v2_blade import build_v2_blade, mesh_identity

    stamp(f"aeroelast.__file__ = {aeroelast.__file__}")
    mesh, props = build_v2_blade(0.25, skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=N)
    stamp(f"shell mesh identity: {mesh_identity(mesh)}; nodes {mesh.node_count}")
    span = np.array([0.0, 0.0, 1.0])
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": tuple(span), "properties": props}})
    X = np.asarray(mesh.coords_array, float)
    n = mesh.node_count
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    tipset = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    r0t = bp.ref_axis_mesh(kp_bd, float(X[tipset, 2].mean()))[0]
    F, M = U.unit(load)
    f3 = np.zeros((n, 3))
    f3[tipset] = S.min_norm(X[tipset] - r0t, F, M)
    f = np.zeros(asm.dofs_count)
    for d in range(3):
        f[d::6] = f3[:, d]
    K, Kg, Ksp, free = S.stiffness_pieces(asm, mesh, bp.OMEGA, float(bp.tp.HUB_RADIUS))
    u_sh = S.Static(asm, K, free).solve(f)
    Ush = np.column_stack([u_sh[d::6] for d in range(3)])
    stamp(f"shell solved: tip mean flap {Ush[tipset, 1].mean():.4e} edge {Ush[tipset, 0].mean():.4e}")

    node_ids = [nd.id for nd in mesh.nodes]
    field = {node_ids[int(t)]: [float(v) for v in f3[t]] for t in tipset}
    ccx = os.environ.get("CCX_BIN") or shutil.which("ccx")
    with tempfile.TemporaryDirectory(prefix="ccx_l7n_", dir=os.environ.get("TMPDIR")) as tmp:
        deck = Path(tmp) / "blade.inp"
        write_ccx_mesh(mesh, str(deck), properties=props, boundary_nodeset="RootNodes", solver_type="LinearStatic", quadratic=True, span_direction=(0.0, 0.0, 1.0), load_field=field)
        stamp(f"ccx deck written; running {ccx}")
        proc = run_ccx(deck, ccx)
        if proc.returncode != 0:
            fail_ccx(proc, deck)
        disp = parse_frd_disp(deck.with_suffix(".frd"), list(range(1, n + 1)))
    Ucx = np.zeros((n, 3))
    miss = 0
    for i in range(n):
        d = disp.get(i + 1)
        if d is None:
            miss += 1
            continue
        Ucx[i] = np.asarray(d, float)[:3]
    stamp(f"ccx done; nodes without displacement {miss}; tip mean flap {Ucx[tipset, 1].mean():.4e} edge {Ucx[tipset, 0].mean():.4e}")

    edges = skin_wall_edges(mesh)
    skin = np.unique(edges)
    rings = [r[np.isin(r, skin)] for r in mesh_rings(mesh)]
    rings = [r for r in rings if len(r) >= 8]
    zb = np.array([X[r, 2].mean() for r in rings])
    doc = {"N": N, "load": load, "z_ring": zb.tolist(), "aeroelast_file": aeroelast.__file__, "jobid": os.environ.get("SLURM_JOB_ID"), "ccx_missing": miss, "profile": {}}
    for name, Uf in (("shell", Ush), ("ccx", Ucx)):
        eq, sk, fl, ed = [], [], [], []
        for r in rings:
            a = ring_section_rotation(X[r], Uf[r], span)
            b = ring_section_rotation(X[r], Uf[r], span, weights=ring_tributary_lengths(r, edges, X))
            eq.append(np.nan if a is None else float(a))
            sk.append(np.nan if b is None else float(b))
            fl.append(float(Uf[r, 1].mean()))
            ed.append(float(Uf[r, 0].mean()))
        doc["profile"][name] = {"twist_eq": eq, "twist_skin": sk, "flap": fl, "edge": ed}
    doc["rel_diff_max_disp"] = float(np.abs(Ush - Ucx).max() / np.abs(Ush).max())
    stamp(f"max |u_shell - u_ccx| / max |u_shell| = {doc['rel_diff_max_disp']:.3e}")
    doc["elapsed_s"] = time.time() - t0
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc) + "\n")
    stamp(f"written {out_path}")


if __name__ == "__main__":
    main()
