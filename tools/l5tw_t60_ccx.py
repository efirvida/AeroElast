"""L5 two-way T60 Q1a (README Part 2 and amendment A3): CalculiX S8R linear buckling under the rated centrifugal pre-stress on one mesh, every mode classified like ours.

The deck is the T40 one (``l5tw_t40_arbiter.ccx_deck``: ``*STATIC`` + CENTRIF, then ``*BUCKLE`` with the same CENTRIF; the model data is the run's own coned shell mesh through ``write_ccx_mesh(quadratic=True,
through_thickness="plane_stress")``), run with ``ccx_i8_pardiso``.  ``--reuse`` reads the ``t40.dat`` / ``t40.frd`` of an earlier run (the stored N20 run of T40) instead of running ccx: the frd is read
streaming (3.2 GB at N20).  Each ccx shape (corner-node DISP of the ``*BUCKLE`` step) goes through the same measures as ours (``l5tw_t60_modes.mode_extras``): family, web-node share, lobe, elements per half-wave.

    scripts/aeroenv.sh python -u tools/l5tw_t60_ccx.py run --tag n15 --chord-divisions 15 --base-case <run>/case/solid.yaml --snap <snap> --workdir <dir> --threads 16 [--reuse]
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t39_prestress as T39P  # noqa: E402
import l5tw_t40_arbiter as T40  # noqa: E402
import l5tw_t56_kg as T56K  # noqa: E402
import l5tw_t60_modes as M60  # noqa: E402

OUT = REPO / "logs/l5_twoway/t60/ccx"
NEV = 20


def check_reused_deck(inp: Path, n_elements: int) -> None:
    """The reused deck must be the one of this mesh: its element set ``T40ALL`` runs over exactly the mesh's elements."""
    m = re.search(r"\*ELSET,ELSET=T40ALL,GENERATE\s*\n\s*1,\s*(\d+),\s*1", inp.read_text(errors="replace"))
    if not m or int(m.group(1)) != n_elements:
        raise RuntimeError(f"{inp}: element set {m.group(1) if m else None} against {n_elements} mesh elements")


def cmd_run(a) -> int:
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    ctx = M60.build_context(a.snap, a.tag, a.chord_divisions, a.base_case, a.web_floor)
    mesh, asm, Xc, span, lc = ctx.mesh, ctx.asm, ctx.Xc, ctx.span, ctx.lc
    stamp(f"{ctx.info['describe']} -> nodes {ctx.info['nodes']} elements {ctx.info['elements']}")
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    from aeroelast.core.mesh.io.writers import write_ccx_mesh
    from aeroelast.models.blade.model import build_rust_properties
    from l5tw_t10_core import cut_before_boundary, frd_disp_blocks

    outer = np.unique([mesh.node_id_to_index[n] for e in mesh.element_sets["allOuterShellEls"].elements for n in e.node_ids])
    zn = Xc @ span
    frames = T39P.slab_frames(lc, outer, zn[outer])
    web_nodes = np.unique([mesh.node_id_to_index[n] for e in mesh.element_sets["allWebEls"].elements for n in e.node_ids])
    geo = M60.Geometry(mesh, asm, Xc, span, frames, outer, zn, web_nodes, lc)
    te_nodes, te_pos = T39P.te_node_set(lc, outer, zn, frames)
    n_el = len(mesh.elements)
    work = a.workdir
    work.mkdir(parents=True, exist_ok=True)
    doc = {"tag": a.tag, "chord_divisions": a.chord_divisions, "mesh": ctx.info, "ccx_bin": a.ccx_bin, "workdir": str(work), "web_floor_override": a.web_floor, "reused": bool(a.reuse), "nev": a.nev}
    if a.reuse:
        check_reused_deck(work / "t40.inp", n_el)
        stamp("ccx results of the previous run reused")
    else:
        deck = work / "model.inp"
        write_ccx_mesh(mesh, str(deck), properties=build_rust_properties(mesh.numad_mesh_data), boundary_nodeset="RootNodes", solver_type="Modal", num_modes=12, quadratic=True,
                       span_direction=tuple(float(v) for v in span), through_thickness="plane_stress")
        (work / "t40.inp").write_text(T40.ccx_deck(cut_before_boundary(deck.read_text()), n_el, bp.OMEGA**2, X5.HUB, a.nev))
        env = {**os.environ, "OMP_NUM_THREADS": str(a.threads), "CCX_NPROC_EQUATION_SOLVER": str(a.threads), "OPENBLAS_NUM_THREADS": "1"}
        stamp(f"deck written ({n_el} elements); ccx {a.ccx_bin}")
        run = subprocess.run([a.ccx_bin, "t40"], cwd=work, env=env, capture_output=True, text=True, check=False)
        (work / "t40.stdout").write_text(run.stdout + run.stderr)
        if run.returncode or "*ERROR" in run.stdout:
            raise RuntimeError(f"ccx rc={run.returncode}; see {work / 't40.stdout'}")
        stamp("ccx finished")
    lam = T40.buckling_factors(work / "t40.dat")
    doc["lambdas"] = lam.tolist()
    stdout = work / "t40.stdout"
    if stdout.exists():
        doc["shift_lines"] = [ln.strip() for ln in stdout.read_text(errors="replace").splitlines() if "sigma=" in ln][:4]
    with (work / "t40.frd").open(errors="replace") as fh:
        blocks = frd_disp_blocks(fh, len(Xc))
    shapes = blocks[-len(lam) :]
    stamp(f"{len(blocks)} DISP blocks, {len(shapes)} buckling shapes; lambda {np.round(lam, 3).tolist()}")
    doc["modes"] = []
    for v, s in zip(lam, shapes, strict=True):
        full = np.zeros((len(Xc), 6))
        full[:, :3] = np.nan_to_num(s)
        full = full.ravel()
        rep = T56K.mode_summary(full, 6, lc, frames, outer, zn, te_nodes, te_pos)
        extra, _lobe = M60.mode_extras(full, 6, geo, None, None, None, rep, zn)
        doc["modes"].append({"lambda": float(v), **rep, **extra})
    doc["elapsed_s"] = time.time() - t0
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"ccx_{a.tag}.json").write_text(json.dumps(doc, indent=1, default=M60.jsonable) + "\n")
    stamp("done: " + ", ".join(f"{m['lambda']:.3f}:{m['family']}" for m in doc["modes"][:8]))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--tag", required=True)
    r.add_argument("--chord-divisions", type=int, required=True)
    r.add_argument("--base-case", type=Path, required=True)
    r.add_argument("--snap", type=Path, required=True)
    r.add_argument("--workdir", type=Path, required=True)
    r.add_argument("--threads", type=int, default=8)
    r.add_argument("--nev", type=int, default=NEV)
    r.add_argument("--ccx-bin", default=T40.CCX_DEFAULT)
    r.add_argument("--reuse", action="store_true")
    r.add_argument("--web-floor", type=float, default=None, help="web_min_thickness override (variant of amendment A7)")
    r.set_defaults(fn=cmd_run)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
