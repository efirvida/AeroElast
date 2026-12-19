"""L5 T76 (logs/l5_twoway/t76/README.md 2-3): the shell side of the flap-stiffness reconciliation, a SLURM job.

    scripts/aeroenv.sh env PYTHONPATH=$SNAP/src IEA15_DECK_DIR=<deck> python -u tools/l5tw_t76_shell.py solve --run <run dir with case/> --snap $SNAP --means logs/l5_twoway/t64/long/means.npz \
        --of logs/l5_twoway/t68/of_sets.json --tag m5 --out logs/l5_twoway/t76/shell_m5.json --fields-dir $SCRATCH/l5_twoway/t76/m5

For ONE mesh (the run's own case, or a scratch copy of it for M3') the job builds the production participant and the shell of the run (``l5tw_t35_static_proxy.build_case``), makes three nodal load fields (README 2:
``a`` a unit tip force on the outermost strip with two webs, ``b`` a uniform line load, ``c`` the run's mean nodal field), factors the three operators (K_eff, K + K_G, K; the clamped root eliminated, MUMPS) and solves
every case with each: parked = K, rotating = K_eff.  The REPRODUCTION GATE runs first (G-R R1: the rotating total of ``c`` against L180's stored shell tip flap, 1e-6; the closure against the run's mean U, 1e-4): on a failure
nothing else is solved and the exit code is 4.  Aero loads are solved as increments (the response to the load), the rotating total of ``c`` only for the gate.  Profiles are read exactly as L180's ``bd_read`` does (slab rigid fits,
``ours_profiles``, tip = axis read at z = 117 m).  The nodal fields go to ``--fields-dir`` (outside the repository) for the BeamDyn job.  Pure arithmetic lives in ``tools/l5tw_t76_core.py``.  Measurement only; nothing under ``src/`` is touched.
"""

from __future__ import annotations

import argparse
import dataclasses
import hashlib
import json
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t76_core as CORE  # noqa: E402

TIP_Z = 117.0
FORCE_TIP_N, LINE_N_PER_M = 1.0e6, 5000.0
STORED_BD_READ = REPO / "logs/l5_twoway/t68/bd_read.json"


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()[:16]


def read_profile(X, U, kp, precone_deg: float) -> dict:
    """The slab profiles of one displacement field as L180's reads: rigid-slab fits in the straight blade frame (nodes with a zero displacement, the clamp, are left out as in ``l5tw_t68_bd.cmd_read``) and the axis read of the tip."""
    import l5tw_t5d_core as C
    import l5tw_t5d_defs as D
    import l5tw_t5f_core as F

    sup = np.linalg.norm(U, axis=1) > 0.0
    xb, ub = F.blade_frame_fields(X[sup], U[sup], precone_deg)
    pr = D.ours_profiles(xb, ub, kp)
    return {"z": pr["z"].tolist(), "flap": pr["flap"].tolist(), "edge": pr["edge"].tolist(), "rot_deg": pr["rot_deg"].tolist(), "axial": pr["axial"].tolist(),
            "tip_flap": float(C.extrapolate_to(pr["z"], pr["flap"], TIP_Z)), "tip_edge": float(C.extrapolate_to(pr["z"], pr["edge"], TIP_Z))}


def stored_shell_tip() -> float:
    """L180's stored shell tip flap (``bd_read.json`` rows['tip flap'].values.shell)."""
    return float(json.load(open(STORED_BD_READ))["rows"]["tip flap"]["values"]["shell"])


def cmd_solve(a) -> int:
    import l5tw_t33_twist_diag as T33
    import l5tw_t35_static_proxy as T35P
    import l5tw_t36_te_mode as T36M
    import l5tw_t39_prestress as T39P
    import l5tw_t68_span as SP

    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    ns = SimpleNamespace(run=a.run, snap=a.snap, strips_from=a.means, like=a.means, tag="n20")
    case = T35P.build_case(ns, stamp)
    mesh, asm, Xc, order, idx, prod, res0, like = case.mesh, case.asm, case.Xc, case.order, case.idx, case.prod, case.res0, case.like
    from aeroelast.solvers.bem.force_projection import mesh_corner_edges

    web_elements = [e for name, m in mesh.element_sets.items() if name.endswith("_SW") or name == "allWebEls" for e in m.elements]
    case.web_nodes = np.unique(mesh_corner_edges(mesh, web_elements))
    regs = T36M.strip_regions(case)
    j_star = CORE.outermost_web_strip(regs)
    proj = prod._projector
    lengths = np.asarray(proj.integration_lengths(res0), float)
    r_ref = np.asarray(prod._ref_r, float)
    kp = np.asarray(json.load(open(a.of))["sets"]["stored"]["flex"]["kp"])
    doc: dict = {"tag": a.tag, "run": str(a.run), "mesh": case.info, "aeroelast": case.su.aeroelast_file, "means": str(a.means), "snap": str(a.snap), "unit": "m, increments unless 'total'",
                 "strips": {"n": int(len(lengths)), "outermost_web_strip": int(j_star), "r_over_R_of_it": float((r_ref[j_star]) / T33.R_ROTOR), "lengths_m": lengths.tolist(), "r_m": r_ref.tolist()},
                 "gates": {}, "cases": {}, "elapsed_s": None}

    def save():
        doc["elapsed_s"] = time.time() - t0
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc, indent=1) + "\n")

    stamp(f"mesh {case.info['describe']} nodes {case.info['nodes']} elements {case.info['elements']}; strips {len(lengths)}; outermost two-web strip {j_star} (r/R {doc['strips']['r_over_R_of_it']:.4f})")
    # ------------------------------------------------------------------------------------------ loads
    f_c = np.zeros((mesh.node_count, 3))
    f_c[order] = like["F"]
    loads = {"c": f_c}
    n_k = [np.asarray(proj._strip_load_normal(k), float) for k in range(len(lengths))]
    zeros = np.zeros_like(lengths)
    for name, np_load in (("a", CORE.synthetic_np("tip", lengths, force_n=FORCE_TIP_N, strip=j_star)), ("b", CORE.synthetic_np("uniform", lengths, line_n_per_m=LINE_N_PER_M))):
        f = np.zeros((mesh.node_count, 3))
        f[idx] = proj.project(dataclasses.replace(res0, Np=np_load, Tp=zeros, Mp=zeros))
        loads[name] = f
        expected = sum(np_load[k] * lengths[k] * n_k[k] for k in range(len(lengths)))
        got = f.sum(0)
        rel = float(np.linalg.norm(got - expected) / np.linalg.norm(expected))
        # flap component in the straight blade frame: the nodal resultant rotated by the precone (BeamDyn x = the mesh y of the straight frame)
        import l5tw_t5d_core as C5D

        rb = C5D.to_blade_frame_vectors(got[None, :], SP.PRECONE_DEG)[0]
        ff = CORE.flap_fraction([rb[1], -rb[0], rb[2]])  # mesh (x, y, z) -> BeamDyn (y, -x, z)
        doc["gates"][f"G-L {name}"] = {"force_rel": rel, "limit": CORE.GATE_LOAD_FORCE_REL, "flap_fraction": ff, "limit_flap_fraction": CORE.GATE_FLAP_FRACTION,
                                       "resultant_N": got.tolist(), "resultant_blade_frame_N": rb.tolist(), "pass": bool(rel <= CORE.GATE_LOAD_FORCE_REL and ff >= CORE.GATE_FLAP_FRACTION)}
        stamp(f"G-L {name}: {doc['gates'][f'G-L {name}']}")
    gl_ok = all(v["pass"] for k, v in doc["gates"].items() if k.startswith("G-L"))
    fields_dir = a.fields_dir
    fields_dir.mkdir(parents=True, exist_ok=True)
    doc["fields"] = {}
    for name, f in loads.items():
        p = fields_dir / f"loadcase_{name}.npz"
        np.savez(p, X=Xc[order], F=f[order])
        doc["fields"][name] = {"path": str(p), "sha256_16": _sha(p), "resultant_N": f.sum(0).tolist()}
    save()
    if not gl_ok:
        stamp("G-L FAILED: nothing solved")
        return 3
    # ------------------------------------------------------------------------------------------ operators and the reproduction gate
    K, Kg, _Ksp, K_eff, free, f_cf = T39P.operators(asm, mesh)
    stamp(f"operators assembled: {asm.dofs_count} dofs, {len(free)} free")
    dof, field = T36M.dof_vector, T36M.node_field

    def prof(U):
        return read_profile(Xc[order], U[order], kp, SP.PRECONE_DEG)

    sol = T36M.Solver(asm, K_eff, free)
    doc["gates"]["G-O K_eff"] = {"negative_pivots": sol.negative_pivots, "pass": sol.negative_pivots == 0}
    u_tot = field(asm, sol.solve(dof(asm, f_c) + f_cf))
    clos = float(np.linalg.norm(u_tot[order] - like["U"]) / np.linalg.norm(like["U"]))
    p_tot = prof(u_tot)
    stored = stored_shell_tip()
    g_r = CORE.repro_gate(p_tot["tip_flap"], stored)
    doc["gates"]["G-R R1 shell total tip flap vs L180"] = g_r
    doc["gates"]["G-R R1 closure rel L2 of U vs the run mean"] = {"value": clos, "limit": CORE.GATE_CLOSURE_REL_L2, "pass": bool(clos <= CORE.GATE_CLOSURE_REL_L2)}
    doc["rotating_total_run_loads"] = p_tot
    stamp(f"G-R R1: tip flap {p_tot['tip_flap']:.9f} vs stored {stored:.9f} (rel {g_r['rel']:.2e}); closure {clos:.2e}")
    save()
    if not (g_r["pass"] and doc["gates"]["G-R R1 closure rel L2 of U vs the run mean"]["pass"] and doc["gates"]["G-O K_eff"]["pass"]):
        stamp("REPRODUCTION GATE FAILED: nothing else is solved")
        return 4
    base = field(asm, sol.solve(f_cf))
    doc["centrifugal_base"] = prof(base)
    for name, f in loads.items():
        doc["cases"].setdefault(name, {})["K_eff"] = prof(field(asm, sol.solve(dof(asm, f))))
    inc_c = np.array(doc["cases"]["c"]["K_eff"]["flap"])
    doc["gates"]["G-R total = base + increment (flap profile)"] = {"max_abs_m": float(np.max(np.abs(np.array(p_tot["flap"]) - np.array(doc["centrifugal_base"]["flap"]) - inc_c))), "limit": 1e-8,
                                                                    "pass": bool(np.max(np.abs(np.array(p_tot["flap"]) - np.array(doc["centrifugal_base"]["flap"]) - inc_c)) <= 1e-8)}
    stamp("K_eff solved: " + ", ".join(f"{k} tip {v['K_eff']['tip_flap']:.6f}" for k, v in doc["cases"].items()))
    save()
    del sol
    for opname, op in (("K+K_G", K + Kg), ("K", K)):
        sol = T36M.Solver(asm, op, free)
        doc["gates"][f"G-O {opname}"] = {"negative_pivots": sol.negative_pivots, "pass": sol.negative_pivots == 0}
        for name, f in loads.items():
            doc["cases"][name][opname] = prof(field(asm, sol.solve(dof(asm, f))))
        stamp(f"{opname} solved: " + ", ".join(f"{k} tip {v[opname]['tip_flap']:.6f}" for k, v in doc["cases"].items()))
        save()
        del sol
    stamp("done")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("solve", help="SLURM stage: loads, gates and the solves of one mesh")
    s.add_argument("--run", type=Path, required=True, help="run dir with case/ (the run, or a scratch copy for M3')")
    s.add_argument("--snap", type=Path, required=True)
    s.add_argument("--means", type=Path, required=True, help="means.npz of the run (node order, strips, mean nodal field and displacement)")
    s.add_argument("--of", type=Path, required=True, help="of_sets.json (the BeamDyn key points)")
    s.add_argument("--tag", required=True)
    s.add_argument("--out", type=Path, required=True)
    s.add_argument("--fields-dir", type=Path, required=True)
    a = ap.parse_args(argv)
    return cmd_solve(a)


if __name__ == "__main__":
    sys.exit(main())
