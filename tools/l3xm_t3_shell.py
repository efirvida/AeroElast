"""Shell side of the cross-model runs (odd/tasks/l3-cross-model-multiblade.md, T3 and T6): the shell on the SAME mesh as CalculiX.

    scripts/aeroenv.sh python tools/l3xm_t3_shell.py static [--blade iea15] [--chord-divisions 20]   # S-2 LC1-LC4
    scripts/aeroenv.sh python tools/l3xm_t3_shell.py modal  [--cases parked rated rated_noKSP]         # parked / rated modes

Results: ``logs/l3xm/<blade>/N<N>/s2_shell/result.json`` and ``.../modal_shell/result.json``; fields and modes (npz) go to
``$SCRATCH/tmp/l3xm/<blade>/N<N>/``.

``static`` calls ``tests/validation/blade/v2/test_v2_iea15mw_s2_static_prescribed.py::_run`` (the test's own solve) with the blade's S-2
load specs (``Blade.s2_load_specs``: the IEA-15 nominal loads for iea15, the T7 scaled loads otherwise) and then solves the SAME nodal
force vectors that ``l3xm_t3_ccx.py`` writes into the CCX deck with ``StaticLinearSolver``, asserting that both give the same tip
readings (so CCX receives exactly the load the shell test applies).  ``modal`` uses ``assemble_rotating`` and ``classify_modes`` of
``tools/run_s4_rotating_modal.py`` (12 modes, root clamped), at 0 rpm and at the blade's rated rpm, plus one variant without K_SP because
CalculiX has no spin-softening term.  The mode classifier's thresholds were calibrated on IEA-15 (S-4 docstring): a different blade
re-opens the classification, so the labels are printed with every result.
"""

from __future__ import annotations

import argparse
import json
import os
import time

import l3xm_blade as B
import l3xm_t3_common as C
import numpy as np

T0 = time.time()
MODAL_CASES = ("parked", "rated", "rated_noKSP")


def stamp(msg):
    print(f"[{time.time() - T0:7.0f}s] {msg}", flush=True)


def shell_mass(asm) -> float:
    """Total mass: the x-x translation block of the assembled M (partition of unity, as the V-05 test reads it)."""
    dpn = asm.dofs_per_node
    m_rows, m_cols, m_vals = (np.asarray(a) for a in asm._rust.assemble_m())
    return float(m_vals[(m_rows % dpn == 0) & (m_cols % dpn == 0)].sum())


def merged_modal_doc(path, fresh):
    """``fresh`` with the ``cases`` already recorded in ``path`` kept: a later ``modal --cases ...`` adds to the result instead of replacing it.
    Only a result of the same blade, mesh and rated rpm is merged (anything else is replaced, never mixed)."""
    if not path.exists():
        return fresh
    prev = json.loads(path.read_text())
    if any(prev.get(k) != fresh[k] for k in ("blade", "chord_divisions", "mesh", "rated_rpm")):
        return fresh
    return {**fresh, "cases": {**prev["cases"], **fresh["cases"]}}


def make_assembler(mesh, props):
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily

    return MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}})


def static(run):
    from aeroelast.core.bc import BodyForce, DirichletCondition, NodalLoad
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.elasticity.static_linear import StaticLinearSolver
    from tests.validation.blade.v2 import test_v2_iea15mw_s2_static_prescribed as s2

    loads = run.blade.s2_load_specs()
    mesh, props, ident = C.build_mesh(run)
    stamp(f"{run.blade.key} mesh identity: {ident}")

    def solve_vec(f3=None, gravity=None):
        cfg = {"solver": {}, "elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}}
        solver = StaticLinearSolver(mesh, cfg)
        dpn = solver.domain.dofs_per_node
        idx = mesh.node_id_to_index
        root = sorted(idx[nid] * dpn + d for nid in mesh.get_node_set("RootNodes").nodes for d in range(dpn))
        solver.add_dirichlet_conditions([DirichletCondition(root, 0.0)])
        if gravity is not None:
            solver.add_body_forces([BodyForce(list(gravity))])
        else:
            dofs, vals = [], []
            for i in np.nonzero(np.any(f3 != 0.0, axis=1))[0]:
                for d in range(3):
                    if f3[i, d] != 0.0:
                        dofs.append(int(i) * dpn + d)
                        vals.append(float(f3[i, d]))
            solver.add_nodal_loads([NodalLoad(dofs, vals)])
        return np.asarray(solver.solve()).reshape(-1, 6)[:, :3]

    doc = {"blade": run.blade.key, "chord_divisions": run.n, "mesh": ident, "nodes": mesh.node_count, "elements": C.element_counts(mesh),
           "jobid": os.environ.get("SLURM_JOB_ID"), "loads": {lc: {"value": list(v["value"]), "type": v["type"]} for lc, v in loads.items()},
           "s2_factors": dict(run.blade.s2_factors), "cases": {}}
    fields = {}
    for lc, spec in loads.items():
        name = spec["name"]
        u_test = np.asarray(s2._run(mesh, props, spec)).reshape(-1, 6)[:, :3]  # the S-2 test's own solve of this load
        test = C.tip_readings(mesh, u_test)
        u3 = solve_vec(gravity=spec["value"]) if lc == "LC1" else solve_vec(C.nodal_forces(mesh, lc, loads))
        mine = C.tip_readings(mesh, u3)
        dev = max(abs(a - b) / max(abs(b), 1e-12) for a, b in zip(mine["ring"], test["ring"], strict=True))
        stamp(f"{lc} {name}: test ring {test['ring']}; own-vector ring {mine['ring']}; max rel dev {dev:.2e}")
        assert dev < 1e-8, f"{lc}: the nodal vectors given to CCX do not reproduce the S-2 test ({dev:.3e})"
        doc["cases"][lc] = {"name": name, "comp": spec["comp"], "test": test, "own_vector": mine, "rel_dev_vector_vs_test": dev}
        fields[lc] = u3
    out = run.make("s2_shell")
    run.big(create=True)
    np.savez(run.big() / "shell_static_fields.npz", **fields)
    doc["elapsed_s"] = time.time() - T0
    (out / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"written {out / 'result.json'}")
    B.print_todos(run.blade)


def _trans(mode, free, n, dpn):
    u = np.zeros((n, 3))
    node, comp = free // dpn, free % dpn
    m = comp < 3
    u[node[m], comp[m]] = mode[m]
    return u


def modal(run, cases):
    from run_s4_rotating_modal import assemble_rotating, classify_modes, omega_from_rpm

    mesh, props, ident = C.build_mesh(run)
    stamp(f"{run.blade.key} mesh identity: {ident}")
    asm = make_assembler(mesh, props)
    dpn = asm.dofs_per_node
    mass = shell_mass(asm)
    stamp(f"shell total mass (x-translation block of M) {mass:.1f} kg")
    xyz = np.asarray(mesh.coords_array, float)
    n = len(xyz)
    out = run.make("modal_shell")
    run.big(create=True)
    rated = run.blade.rated_rpm
    doc = {"blade": run.blade.key, "chord_divisions": run.n, "mesh": ident, "nodes": n, "elements": C.element_counts(mesh),
           "jobid": os.environ.get("SLURM_JOB_ID"), "mass_kg": mass, "rated_rpm": rated,
           "rotation": "axis +y through the origin, rotation_center 0 (no hub radius), no precone; modal on K + K_G (+ K_SP), no Coriolis",
           "cases": {}}
    spec = {"parked": (0.0, True), "rated": (rated, True), "rated_noKSP": (rated, False)}
    for name in cases:
        rpm, ksp = spec[name]
        t1 = time.time()
        freqs, modes, free = assemble_rotating(asm, mesh, omega_from_rpm(rpm), C.N_MODES, include_ksp=ksp)
        order = np.argsort(freqs)
        freqs, modes = np.asarray(freqs)[order], np.asarray(modes)[order]
        labels = classify_modes(mesh, modes, free)
        trans = np.stack([_trans(m, free, n, dpn) for m in modes])
        fam = C.pick_families(freqs, labels)
        stamp(f"{name}: {time.time() - t1:.0f} s; freqs {np.round(freqs, 6).tolist()}; labels {labels}")
        doc["cases"][name] = {"rpm": rpm, "include_KSP": ksp, "freqs_hz": [float(f) for f in freqs], "labels": labels, "families": fam,
                              "wall_s": time.time() - t1, "jobid": os.environ.get("SLURM_JOB_ID")}
        np.savez(run.big() / f"shell_modal_{name}_modes.npz", freqs=freqs, trans=trans)
        (out / "result.json").write_text(json.dumps(merged_modal_doc(out / "result.json", doc), indent=1) + "\n")
    doc["elapsed_s"] = time.time() - T0
    (out / "result.json").write_text(json.dumps(merged_modal_doc(out / "result.json", doc), indent=1) + "\n")
    stamp(f"written {out / 'result.json'}")
    B.print_todos(run.blade)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    sub = ap.add_subparsers(dest="action", required=True)
    sub.add_parser("static", help="S-2 LC1-LC4 (shell test solve + the nodal vectors given to CCX)")
    m = sub.add_parser("modal", help="12 modes, K + K_G + K_SP")
    m.add_argument("--cases", nargs="+", choices=MODAL_CASES, default=list(MODAL_CASES))
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    if a.action == "static":
        static(run)
    else:
        modal(run, a.cases)


if __name__ == "__main__":
    main()
