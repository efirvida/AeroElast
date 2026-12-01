"""T3 (odd/tasks/l3-cross-model-multiblade.md, S1 c): the shell side of the CalculiX comparison, on the SAME N20 mesh.

    scripts/aeroenv.sh python tools/l3xm_t3_shell.py static     # S-2 LC1-LC4: the test's own code + a check of the nodal vectors given to CCX
    scripts/aeroenv.sh python tools/l3xm_t3_shell.py modal      # parked, rated (K+K_G+K_SP, the S-4 case), rated without K_SP (CCX-like)

``static`` calls ``tests/validation/blade/v2/test_v2_iea15mw_s2_static_prescribed.py::_tip_results`` (the numbers of row 39) and then
solves the SAME nodal force vectors that ``l3xm_t3_ccx.py`` writes into the CCX deck with ``StaticLinearSolver``, asserting that both give
the same tip readings (so CCX receives exactly the load the shell test applies).  ``modal`` uses ``assemble_rotating`` and
``classify_modes`` of ``tools/run_s4_rotating_modal.py`` (12 modes, root clamped), one more variant without K_SP because CalculiX has no
spin-softening term.  Fields/modes go to $SCRATCH/tmp/l3xm_t3/, numbers to logs/l3xm/t3/shell_<case>.json.
"""

from __future__ import annotations

import json
import os
import sys
import time

import l3xm_t3_common as C
import numpy as np

T0 = time.time()


def stamp(msg):
    print(f"[{time.time() - T0:7.0f}s] {msg}", flush=True)


def static():
    from aeroelast.core.bc import BodyForce, DirichletCondition, NodalLoad
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.elasticity.static_linear import StaticLinearSolver
    from tests.validation.blade.v2 import test_v2_iea15mw_s2_static_prescribed as s2

    mesh, props, ident = C.build_mesh()
    stamp(f"mesh identity: {ident}")
    test_mesh, _ = s2._mesh()
    assert test_mesh is mesh, "the S-2 test and this run built different mesh objects"
    ref = s2._tip_results()  # the test's own numbers (row 39)
    stamp("S-2 test code solved the four cases")

    def solve_vec(f3=None, gravity=False):
        cfg = {"solver": {}, "elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}}
        solver = StaticLinearSolver(mesh, cfg)
        dpn = solver.domain.dofs_per_node
        idx = mesh.node_id_to_index
        root = sorted(idx[nid] * dpn + d for nid in mesh.get_node_set("RootNodes").nodes for d in range(dpn))
        solver.add_dirichlet_conditions([DirichletCondition(root, 0.0)])
        if gravity:
            solver.add_body_forces([BodyForce(list(C.GRAVITY))])
        else:
            dofs, vals = [], []
            for i in np.nonzero(np.any(f3 != 0.0, axis=1))[0]:
                for d in range(3):
                    if f3[i, d] != 0.0:
                        dofs.append(int(i) * dpn + d)
                        vals.append(float(f3[i, d]))
            solver.add_nodal_loads([NodalLoad(dofs, vals)])
        return np.asarray(solver.solve()).reshape(-1, 6)[:, :3]

    doc = {"mesh": ident, "nodes": mesh.node_count, "elements": C.element_counts(mesh), "jobid": os.environ.get("SLURM_JOB_ID"), "cases": {}}
    fields = {}
    for lc, spec in C.LOADS.items():
        name = spec["name"]
        u3 = solve_vec(gravity=True) if lc == "LC1" else solve_vec(C.nodal_forces(mesh, lc))
        mine = C.tip_readings(mesh, u3)
        t = ref[name]
        test_ring, test_node, test_plain = [float(v) for v in t["ring"]], [float(v) for v in t["shell"]], [float(v) for v in t["ring_plain"]]
        dev = max(abs(a - b) / max(abs(b), 1e-12) for a, b in zip(mine["ring"], test_ring, strict=True))
        stamp(f"{lc} {name}: test ring {test_ring}; own-vector ring {mine['ring']}; max rel dev {dev:.2e}")
        assert dev < 1e-8, f"{lc}: the nodal vectors given to CCX do not reproduce the S-2 test ({dev:.3e})"
        doc["cases"][lc] = {"name": name, "comp": spec["comp"], "test": {"ring": test_ring, "node": test_node, "ring_plain": test_plain},
                            "own_vector": mine, "rel_dev_vector_vs_test": dev}
        fields[lc] = u3
    C.OUT_DIR.mkdir(parents=True, exist_ok=True)
    C.BIG_DIR.mkdir(parents=True, exist_ok=True)
    np.savez(C.BIG_DIR / "shell_static_fields.npz", **fields)
    doc["elapsed_s"] = time.time() - T0
    (C.OUT_DIR / "shell_static.json").write_text(json.dumps(doc, indent=1) + "\n")
    stamp("written logs/l3xm/t3/shell_static.json")


def modal():
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily
    from run_s4_rotating_modal import assemble_rotating, classify_modes, omega_from_rpm

    mesh, props, ident = C.build_mesh()
    stamp(f"mesh identity: {ident}")
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}})
    dpn = asm.dofs_per_node
    m_rows, m_cols, m_vals = (np.asarray(a) for a in asm._rust.assemble_m())
    mass = float(m_vals[(m_rows % dpn == 0) & (m_cols % dpn == 0)].sum())  # x-x translation block of M: the total mass
    stamp(f"shell total mass (x-translation block of M) {mass:.1f} kg")
    xyz = np.asarray(mesh.coords_array, float)
    n = len(xyz)
    C.OUT_DIR.mkdir(parents=True, exist_ok=True)
    C.BIG_DIR.mkdir(parents=True, exist_ok=True)
    doc = {"mesh": ident, "nodes": n, "elements": C.element_counts(mesh), "jobid": os.environ.get("SLURM_JOB_ID"), "mass_kg": mass,
           "rotation": "axis +y through the origin, rotation_center 0 (no hub radius), no precone; modal on K + K_G (+ K_SP), no Coriolis",
           "cases": {}}
    for name, rpm, ksp in (("parked", 0.0, True), ("rated", C.RPM_RATED, True), ("rated_noKSP", C.RPM_RATED, False)):
        t1 = time.time()
        freqs, modes, free = assemble_rotating(asm, mesh, omega_from_rpm(rpm), C.N_MODES, include_ksp=ksp)
        order = np.argsort(freqs)
        freqs, modes = np.asarray(freqs)[order], np.asarray(modes)[order]
        labels = classify_modes(mesh, modes, free)
        trans = np.stack([_trans(m, free, n, dpn) for m in modes])
        fam = C.pick_families(freqs, labels)
        stamp(f"{name}: {time.time() - t1:.0f} s; freqs {np.round(freqs, 6).tolist()}; labels {labels}")
        doc["cases"][name] = {"rpm": rpm, "include_KSP": ksp, "freqs_hz": [float(f) for f in freqs], "labels": labels, "families": fam,
                              "wall_s": time.time() - t1}
        np.savez(C.BIG_DIR / f"shell_modal_{name}_modes.npz", freqs=freqs, trans=trans)
        (C.OUT_DIR / "shell_modal.json").write_text(json.dumps(doc, indent=1) + "\n")
    doc["elapsed_s"] = time.time() - T0
    (C.OUT_DIR / "shell_modal.json").write_text(json.dumps(doc, indent=1) + "\n")
    stamp("written logs/l3xm/t3/shell_modal.json")


def _trans(mode, free, n, dpn):
    u = np.zeros((n, 3))
    node, comp = free // dpn, free % dpn
    m = comp < 3
    u[node[m], comp[m]] = mode[m]
    return u


if __name__ == "__main__":
    {"static": static, "modal": modal}[sys.argv[1]]()
