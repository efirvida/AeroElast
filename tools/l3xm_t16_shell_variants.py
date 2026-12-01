"""T16 (odd/tasks/l3-cross-model-multiblade.md, S13 b): does the shell's transverse-shear correction explain the shell-vs-CalculiX S-2 gap of IEA-3.4?

    sbatch ... scripts/aeroenv.sh python tools/l3xm_t16_shell_variants.py --blade iea34 --chord-divisions 20 --variants base scf1 \\
        --out-dir logs/l3xm/iea34/t16/shear

The shell builds every laminate with ``shear_correction_factor`` 5/6 (``build_rust_properties``: ``scf = 5.0 / 6.0``); CalculiX's composite shell
carries no such factor.  This tool rebuilds the properties of the SAME mesh with another factor (``_aeroelast.Laminate`` is wrapped only while
``build_rust_properties`` runs; nothing under ``src/`` or ``crates/`` is changed), solves the four S-2 cases with the nodal vectors of
``l3xm_t3_common`` (the vectors given to CalculiX) and compares each with the stored CalculiX field
(``$SCRATCH/tmp/l3xm/<blade>/N<N>/ccx_static_LC1_LC2_LC3_LC4_fields.npz``): ring tip, whole-field maximum relative difference, per span band
mean of the section-mean deflection.  Variants: ``base`` (5/6, must reproduce the stored shell tips), ``scf1`` (1.0), ``scf_rigid`` (1000, shear
rigid).  Results: ``<out-dir>/result.json``; fields: ``$SCRATCH/tmp/l3xm_t16/<blade>/N<N>/shell_<variant>_fields.npz`` (outside the repository).
"""

from __future__ import annotations

import argparse
import contextlib
import json
import os
import time
from pathlib import Path

import l3xm_blade as B
import l3xm_t3_common as C
import numpy as np

BAND_EDGES = (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1.0)  #: span bands (fractions of the blade length) of the field comparison
VARIANTS = {"base": 5.0 / 6.0, "scf1": 1.0, "scf_rigid": 1000.0}
COMP = {lc: B.S2_CASES[lc]["comp"] for lc in B.LCS}  #: dominant displacement component of each case (0 = x, 1 = y)


# ------------------------------------------------------------------------------------------------ pure functions
def band_mean_ratio(z, a, b, edges=BAND_EDGES, length=None):
    """Per band ``[lo, hi)`` (the last closed) of ``z`` (``edges`` x ``length``, default max z): mean(a) / mean(b) - 1 in percent (NaN where mean(b) is 0 or the band is empty)."""
    z, a, b = (np.asarray(x, float) for x in (z, a, b))
    length = float(z.max()) if length is None else float(length)
    out = []
    for k, (lo, hi) in enumerate(zip(edges[:-1], edges[1:], strict=True)):
        m = (z >= lo * length) & ((z < hi * length) if k < len(edges) - 2 else (z <= hi * length))
        mb = b[m].mean() if m.any() else 0.0
        out.append(float("nan") if mb == 0.0 else float(100.0 * (a[m].mean() / mb - 1.0)))
    return out


def field_gap(u_a, u_b, floor=1e-3):
    """Whole-field comparison of two (n, 3) displacement fields: ``max_over_max`` = max|a-b| / max|b| and ``max_node_rel`` = max over nodes of |a-b| / max(|b|, floor max|b|)."""
    u_a, u_b = np.asarray(u_a, float), np.asarray(u_b, float)
    d = np.linalg.norm(u_a - u_b, axis=1)
    n = np.linalg.norm(u_b, axis=1)
    top = n.max()
    return {"max_over_max": float(d.max() / top), "max_node_rel": float((d / np.maximum(n, floor * top)).max())}


@contextlib.contextmanager
def shear_correction(scf):
    """While active, ``_aeroelast.Laminate(plies, any_factor)`` is built with ``scf`` (``build_rust_properties`` imports the class at call time).  ``None`` changes nothing."""
    import _aeroelast

    orig = _aeroelast.Laminate
    if scf is not None:
        _aeroelast.Laminate = lambda plies, _factor=None, _orig=orig: _orig(plies, float(scf))
    try:
        yield
    finally:
        _aeroelast.Laminate = orig


# ------------------------------------------------------------------------------------------------ solves
def solve_cases(mesh, props, loads):
    """``{LC: (n, 3) translations}`` of the four S-2 cases (root nodes clamped; LC1 body force, LC2-LC4 the nodal vectors of ``l3xm_t3_common``)."""
    from aeroelast.core.bc import BodyForce, DirichletCondition, NodalLoad
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.elasticity.static_linear import StaticLinearSolver

    idx = mesh.node_id_to_index
    out = {}
    for lc in B.LCS:
        cfg = {"solver": {}, "elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}}
        solver = StaticLinearSolver(mesh, cfg)
        dpn = solver.domain.dofs_per_node
        root = sorted(idx[nid] * dpn + d for nid in mesh.get_node_set("RootNodes").nodes for d in range(dpn))
        solver.add_dirichlet_conditions([DirichletCondition(root, 0.0)])
        if lc == "LC1":
            solver.add_body_forces([BodyForce(list(loads[lc]["value"]))])
        else:
            f3 = C.nodal_forces(mesh, lc, loads)
            dofs, vals = [], []
            for i in np.nonzero(np.any(f3 != 0.0, axis=1))[0]:
                for d in range(3):
                    if f3[i, d] != 0.0:
                        dofs.append(int(i) * dpn + d)
                        vals.append(float(f3[i, d]))
            solver.add_nodal_loads([NodalLoad(dofs, vals)])
        out[lc] = np.asarray(solver.solve()).reshape(-1, 6)[:, :3]
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--variants", nargs="+", choices=sorted(VARIANTS), default=["base", "scf1"])
    ap.add_argument("--out-dir", required=True, help="where result.json goes (under logs/l3xm/<blade>/t16/)")
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    t0 = time.time()
    mesh, props0, ident = C.build_mesh(run)
    print(ident, flush=True)
    loads = run.blade.s2_load_specs()
    scratch = Path(os.environ["SCRATCH"]) / "tmp" / "l3xm" / run.blade.key / f"N{run.n}"
    ccx = np.load(scratch / "ccx_static_LC1_LC2_LC3_LC4_fields.npz")
    stored = json.loads((run.dir("s2_shell") / "result.json").read_text())
    ccx_doc = json.loads((run.dir("ccx") / run.blade.key / f"N{run.n}" / "s2_ccx" / "result.json").read_text())
    if stored["mesh"] != ident or ccx_doc["mesh"] != ident:
        raise SystemExit(f"mesh identity differs:\n  now    {ident}\n  shell  {stored['mesh']}\n  ccx    {ccx_doc['mesh']}")
    z = np.asarray(mesh.coords_array, float)[:, 2]
    big = Path(os.environ["SCRATCH"]) / "tmp" / "l3xm_t16" / run.blade.key / f"N{run.n}"
    big.mkdir(parents=True, exist_ok=True)
    out_dir = Path(a.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    doc = {"blade": run.blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "factors": {v: VARIANTS[v] for v in a.variants},
           "ccx_tip_ring": {lc: ccx_doc["tip"][lc]["ring"] for lc in B.LCS}, "variants": {}}
    from aeroelast.models.blade.model import build_rust_properties

    for name in a.variants:
        t1 = time.time()
        with shear_correction(VARIANTS[name]):
            props = props0 if name == "base" else build_rust_properties(mesh.numad_mesh_data)
        u = solve_cases(mesh, props, loads)
        np.savez(big / f"shell_{name}_fields.npz", **u)
        rec = {"scf": VARIANTS[name], "wall_s": time.time() - t1, "cases": {}}
        for lc in B.LCS:
            tip = C.tip_readings(mesh, u[lc])
            k = COMP[lc]
            rec["cases"][lc] = {
                "ring": tip["ring"], "tip_vs_ccx_pct": 100.0 * (tip["ring"][k] / ccx_doc["tip"][lc]["ring"][k] - 1.0),
                "tip_vs_stored_shell_pct": 100.0 * (tip["ring"][k] / stored["cases"][lc]["test"]["ring"][k] - 1.0),
                "field": field_gap(u[lc], ccx[lc]), "band_vs_ccx_pct": band_mean_ratio(z, u[lc][:, k], ccx[lc][:, k], length=run.blade.blade_length_m)}
        doc["variants"][name] = rec
        print(name, {lc: round(rec["cases"][lc]["tip_vs_ccx_pct"], 3) for lc in B.LCS}, f"{time.time() - t1:.0f} s", flush=True)
        doc["elapsed_s"] = time.time() - t0
        (out_dir / "result.json").write_text(json.dumps(doc, indent=1) + "\n")


if __name__ == "__main__":
    main()
