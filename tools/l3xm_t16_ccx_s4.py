"""T16 (odd/tasks/l3-cross-model-multiblade.md, S13 b): CalculiX with LINEAR shells (S4 / S3, corner nodes only) on the same N20 mesh and laminates as the S8R / S6 run.

    CCX_BIN=<ccx_i8> OMP_NUM_THREADS=8 CCX_NPROC_EQUATION_SOLVER=8 TMPDIR=$SCRATCH/tmp/<job> \\
        scripts/aeroenv.sh python tools/l3xm_t16_ccx_s4.py --blade iea34 --chord-divisions 20 --out-dir logs/l3xm/iea34/t16/ccx_s4 [LC ...]

Why: the shell (MITC4, linear) and CalculiX S8R (quadratic) differ on IEA-3.4 by +1.77 / +0.52 / +1.52 / +1.30 % (LC1-LC4) and on IEA-22 by <= 0.09 %.  A linear CalculiX shell on the
same nodes separates "element order / discretisation" (S4 close to the shell, S8R apart) from "formulation or section treatment" (S4 close to S8R, both apart from the shell).
Deck, steps, loads, clamped root and tip readings are those of ``l3xm_t3_ccx.py`` (``static_steps`` with the nodal vectors of ``l3xm_t3_common``); only ``write_ccx_mesh(quadratic=False)``
differs.  Writes ``<out-dir>/result.json`` (ring tips, comparison with the stored shell and S8R tips, whole-field and band differences) and the fields to
``$SCRATCH/tmp/l3xm_t16/<blade>/N<N>/ccx_s4_fields.npz``.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import tempfile
import time
from pathlib import Path

import l3xm_blade as B
import l3xm_t3_common as C
import numpy as np


def tip_table(tips_a, tips_b, comp):
    """``{LC: 100 (|a| / |b| - 1)}`` for the dominant component of each case; ``tips_x[LC]`` = ring tip vector."""
    return {lc: 100.0 * (abs(tips_a[lc][comp[lc]]) / abs(tips_b[lc][comp[lc]]) - 1.0) for lc in tips_a}


def deck_prefix_linear(mesh, props, deck: Path) -> str:
    """The model-data part of ``write_ccx_mesh(quadratic=False)`` (S4 / S3 + composite sections), cut before its own ``*BOUNDARY`` like ``l3xm_t3_common.deck_prefix``."""
    from aeroelast.core.mesh.io.writers import write_ccx_mesh

    write_ccx_mesh(mesh, str(deck), properties=props, boundary_nodeset="RootNodes", solver_type="Modal", num_modes=C.N_MODES, quadratic=False, span_direction=(0.0, 0.0, 1.0))
    lines = deck.read_text().splitlines(keepends=True)
    cut = next(i for i, ln in enumerate(lines) if ln.startswith("*BOUNDARY"))
    while cut > 0 and lines[cut - 1].startswith("**"):
        cut -= 1
    return "".join(lines[:cut])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("cases", nargs="*", choices=B.LCS, metavar="LC", help="load cases (default: all four)")
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    cases = a.cases or list(B.LCS)
    ccx = os.environ.get("CCX_BIN") or shutil.which("ccx")
    if not ccx:
        raise SystemExit("set CCX_BIN")
    import l3xm_t3_ccx as T
    from tests.support.ccx_io import run_ccx

    t0 = time.time()
    mesh, props, ident = C.build_mesh(run)
    n = mesh.node_count
    ref = json.loads((run.dir("s2_shell") / "result.json").read_text())
    if ident != ref["mesh"]:
        raise SystemExit(f"mesh identity differs from the stored shell run:\n  built    {ident}\n  recorded {ref['mesh']}")
    s8 = json.loads((run.dir("ccx") / run.blade.key / f"N{run.n}" / "s2_ccx" / "result.json").read_text())
    loads = run.blade.s2_load_specs()
    steps, applied = T.static_steps(mesh, cases, loads)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="t16_ccx_s4_", dir=os.environ.get("TMPDIR")) as tmp:
        deck = Path(tmp) / "blade.inp"
        prefix = deck_prefix_linear(mesh, props, deck)
        labels = C.check_labels(mesh, deck.with_suffix(".msh"))
        types = sorted({ln.split("TYPE=")[1].split(",")[0].strip() for ln in deck.with_suffix(".msh").read_text().splitlines() if ln.startswith("*ELEMENT")})
        deck.write_text(prefix + "**\n** ===== cross-model steps =====\n" + steps)
        t1 = time.time()
        proc = run_ccx(deck, ccx)
        wall = time.time() - t1
        (out / "ccx_stdout_tail.txt").write_text(proc.stdout[-6000:] + "\n--- stderr ---\n" + proc.stderr[-2000:])
        if proc.returncode != 0:
            raise SystemExit(f"ccx failed rc={proc.returncode}; tail in {out}/ccx_stdout_tail.txt")
        blocks = C.parse_frd_disp_blocks(deck.with_suffix(".frd"), n)
    if len(blocks) != len(cases):
        raise SystemExit(f"{len(blocks)} DISP blocks for {len(cases)} cases")
    fields = dict(zip(cases, blocks, strict=True))
    big = Path(os.environ["SCRATCH"]) / "tmp" / "l3xm_t16" / run.blade.key / f"N{run.n}"
    big.mkdir(parents=True, exist_ok=True)
    np.savez(big / "ccx_s4_fields.npz", **fields)
    comp = {lc: B.S2_CASES[lc]["comp"] for lc in B.LCS}
    tips = {lc: C.tip_readings(mesh, fields[lc])["ring"] for lc in cases}
    shell_tips = {lc: ref["cases"][lc]["test"]["ring"] for lc in cases}
    s8_tips = {lc: s8["tip"][lc]["ring"] for lc in cases}
    scratch = Path(os.environ["SCRATCH"]) / "tmp" / "l3xm" / run.blade.key / f"N{run.n}"
    shell_f, s8_f = np.load(scratch / "shell_static_fields.npz"), np.load(scratch / "ccx_static_LC1_LC2_LC3_LC4_fields.npz")

    def fgap(a_, b_):
        d = np.linalg.norm(a_ - b_, axis=1)
        return float(d.max() / np.linalg.norm(b_, axis=1).max())

    doc = {"blade": run.blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "ccx": ccx, "omp": os.environ.get("OMP_NUM_THREADS"),
           "element_types_in_deck": types, "label_check_nodes": labels, "cases": cases, "applied_resultant_N": applied, "ccx_wall_s": wall, "tip_ring": tips,
           "s4_vs_shell_pct": tip_table(tips, shell_tips, comp), "s4_vs_s8r_pct": tip_table(tips, s8_tips, comp), "shell_vs_s8r_pct": tip_table(shell_tips, s8_tips, comp),
           "field_max_over_max": {"s4_vs_shell": {lc: fgap(fields[lc], shell_f[lc]) for lc in cases}, "s4_vs_s8r": {lc: fgap(fields[lc], s8_f[lc]) for lc in cases},
                                  "shell_vs_s8r": {lc: fgap(shell_f[lc], s8_f[lc]) for lc in cases}},
           "elapsed_s": time.time() - t0}
    (out / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("element_types_in_deck", "s4_vs_shell_pct", "s4_vs_s8r_pct", "shell_vs_s8r_pct", "field_max_over_max")}, indent=1))


if __name__ == "__main__":
    main()
