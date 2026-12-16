"""L5 two-way T56 A3 (README A.6): CalculiX S8R on the SAME shell mesh and layup under the T51 stored nodal mean loads, parked linear (P: operator K only) and rotating perturbation (R: centrifugal state, then
the aero increment linearised about it = K + K_G, no K_SP: ccx has none).  Deck pieces are the T10 / T40 ones (``write_ccx_mesh`` S8R plane-stress, ``l5tw_t10_core.case_steps`` / ``frd_disp_blocks`` / ``increments``);
nothing of them is changed.  Output: ``logs/l5_twoway/t56/ccx/ccx_n20_<P|R>.npz`` = a field in the keys of ``means.npz`` (U = the aero increment, node order of the T51 means) read by ``tools/l5tw_t56_reads.py``, and
``ccx_n20.json`` (return codes, wall times, the tail of each ccx stdout).

    scripts/aeroenv.sh python -u tools/l5tw_t56_ccx.py --run <T51 run dir> --like logs/l5_twoway/t51/means.npz --snap <snap> --workdir $SCRATCH/tmp/l5_t56/ccx --threads 16 [--cases P R]
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t33_twist_diag as T33  # noqa: E402

OUT = REPO / "logs/l5_twoway/t56/ccx"
CCX_DEFAULT = "/scratch/leahk/eduardo.donestevez/venv/bin/ccx_i8_pardiso"
STATE = {"P": "parked", "R": "rot"}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--like", type=Path, required=True)
    ap.add_argument("--snap", type=Path, required=True)
    ap.add_argument("--workdir", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--ccx-bin", default=CCX_DEFAULT)
    ap.add_argument("--cases", nargs="+", choices=sorted(STATE), default=["P", "R"])
    ap.add_argument("--reuse", action="store_true", help="read the frd of a previous run instead of running ccx")
    a = ap.parse_args(argv)
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    T33.use_snapshot(a.snap)
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    import l5tw_t5f_cross as X5F
    from aeroelast.core.mesh.cone import cone_directions
    from aeroelast.core.mesh.io.writers import write_ccx_mesh
    from aeroelast.models.blade.model import build_rust_properties
    from l5tw_t10_core import case_steps, cut_before_boundary, frd_disp_blocks, increments
    from scipy.spatial import cKDTree

    mesh, asm, info = X5F.build_shell_from_run_case(a.run / "case/solid.yaml", X5F.CONE)
    Xc = np.asarray(mesh.coords_array, float)
    span = np.asarray(cone_directions(X5F.CONE, (0.0, 0.0, 1.0))[0], float)
    like = np.load(a.like)
    dist, order = cKDTree(Xc).query(like["X"])
    if len(like["X"]) != mesh.node_count or dist.max() > 1e-6 or len(np.unique(order)) != mesh.node_count:
        raise RuntimeError(f"--like is not a permutation of the shell mesh (max distance {dist.max():.2e})")
    f_o = np.zeros((mesh.node_count, 3))
    f_o[order] = like["F"]
    stamp(f"{info['describe']} -> shell nodes {info['nodes']} elements {info['elements']}; stored loads: |F| {np.linalg.norm(f_o.sum(axis=0)):.1f} N")
    a.workdir.mkdir(parents=True, exist_ok=True)
    deck = a.workdir / "model.inp"
    write_ccx_mesh(mesh, str(deck), properties=build_rust_properties(mesh.numad_mesh_data), boundary_nodeset="RootNodes", solver_type="Modal", num_modes=12, quadratic=True,
                   span_direction=tuple(float(v) for v in span), through_thickness="plane_stress")
    prefix = cut_before_boundary(deck.read_text())
    env = {**os.environ, "OMP_NUM_THREADS": str(a.threads), "CCX_NPROC_EQUATION_SOLVER": str(a.threads), "OPENBLAS_NUM_THREADS": "1"}
    OUT.mkdir(parents=True, exist_ok=True)
    doc = {"ccx_bin": a.ccx_bin, "mesh": info, "cases": {}}
    for case in a.cases:
        steps, labels = case_steps(state=STATE[case], kind="lin", lams=[1.0], f3=f_o, omega2=bp.OMEGA**2, point=(0.0, 0.0, -X5.HUB), axis=bp.AXIS)
        name = f"t56{case}"
        (a.workdir / f"{name}.inp").write_text(prefix + "**\n** ===== T56 steps =====\n*BOUNDARY\nNROOTNODES, 1, 6, 0.0\n" + steps)
        rec = {"state": STATE[case], "labels": labels}
        if not a.reuse:
            t1 = time.time()
            run = subprocess.run([a.ccx_bin, name], cwd=a.workdir, env=env, capture_output=True, text=True, check=False)
            (a.workdir / f"{name}.stdout").write_text(run.stdout + run.stderr)
            rec |= {"rc": run.returncode, "wall_s": time.time() - t1, "stdout_tail": (run.stdout + run.stderr).splitlines()[-12:]}
            stamp(f"ccx {name} rc={run.returncode} {rec['wall_s']:.0f} s")
        frd = a.workdir / f"{name}.frd"
        if rec.get("rc", 0) != 0 or not frd.exists():
            rec["error"] = "ccx failed or no frd"
            doc["cases"][case] = rec
            (OUT / "ccx_n20.json").write_text(json.dumps(doc, indent=1) + "\n")
            continue
        with open(frd, errors="replace") as fh:
            blocks = frd_disp_blocks(fh, mesh.node_count)
        du = increments(blocks, labels, rot=STATE[case] == "rot")[1.0]
        rec["nan_nodes"] = int(np.isnan(du).any(axis=1).sum())
        rec["max_abs_du_m"] = float(np.nanmax(np.abs(du)))
        np.savez(OUT / f"ccx_n20_{case}.npz", X=Xc[order], U=du[order], F=f_o[order], strips=like["strips"], strip_cols=like["strip_cols"], times=like["times"])
        doc["cases"][case] = rec
        stamp(f"case {case}: {len(blocks)} DISP blocks, max |du| {rec['max_abs_du_m']:.4f} m, NaN nodes {rec['nan_nodes']}")
        (OUT / "ccx_n20.json").write_text(json.dumps(doc, indent=1) + "\n")
    doc["elapsed_s"] = time.time() - t0
    (OUT / "ccx_n20.json").write_text(json.dumps(doc, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
