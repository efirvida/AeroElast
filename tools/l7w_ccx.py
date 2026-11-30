"""T80 / S54 (iii): the S-7 tip torque on an independent shell code, CalculiX S8R, on the SAME mesh, layup, clamp and nodal force vector as the shell solver.

Same construction as ``tools/l3v2_ccx_s7_parity.py`` / ``tools/l7n_ccx.py`` (``write_ccx_mesh(quadratic=True)``, ``RootNodes`` clamped, ``run_ccx`` / ``parse_frd_disp``), but the load,
the mesh and the readings are those of ``tests/validation/blade/v2/test_v2_iea15mw_s7_torsion.py`` (imported, unmodified): 1000 N.m wall shear flow on the tip ring about the ring
normal, twist read by ``ring_twists_deg`` (production rings, skin wall-length weights, rotation about the local tangent) from BOTH displacement fields.  Beside the twist it keeps the
ring-mean flap / edge displacement and the tip-node mean displacement of both codes (bend-twist coupling under the torque).

    CCX_BIN=<ccx_i8> OMP_NUM_THREADS=16 CCX_NPROC_EQUATION_SOLVER=16 scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD V2_BLADE_CHORD_DIVISIONS=20 python -u tools/l7w_ccx.py <out_prefix>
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

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "tools"))


def main():
    out_prefix = Path(sys.argv[1])
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    stamp = lambda msg: print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)  # noqa: E731
    logging.getLogger().setLevel(logging.ERROR)
    import aeroelast
    from aeroelast.core.mesh.io.writers import write_ccx_mesh
    from aeroelast.solvers.bem.force_projection import section_torque_wall_forces
    from tests.support.ccx_io import fail_ccx, parse_frd_disp, run_ccx
    from tests.support.production_rings import production_stations
    from tests.support.v2_blade import mesh_identity
    from tests.validation.blade.v2 import test_v2_iea15mw_s7_torsion as s7

    stamp(f"aeroelast.__file__ = {aeroelast.__file__}  SLURM_JOB_ID={os.environ.get('SLURM_JOB_ID')}")
    mesh, props = s7.build_v2_blade(s7.ELEMENT_SIZE, skin_reference=s7.SKIN_REFERENCE)
    ident = mesh_identity(mesh)
    stamp(ident)
    coords = np.asarray(mesh.coords_array, float)
    n = len(coords)
    M = s7.MOMENT_NM

    u_sh = np.asarray(s7.run_torsion_case_v2(mesh, props, M), float)
    normal = np.asarray(s7._LAST_NORMAL["n"], float)
    stamp("shell solved")

    idx_of = mesh.node_id_to_index
    tip = np.asarray(sorted(idx_of[nid] for nid in mesh.get_node_set("TipNodes").nodes), dtype=np.intp)
    tip_nodes, f_tip = section_torque_wall_forces(mesh, tip, normal, props, M, coords=coords)
    m_del = np.cross(coords[tip_nodes] - coords[tip_nodes].mean(axis=0), f_tip).sum(axis=0)
    net_f = f_tip.sum(axis=0)
    stamp(f"tip ring {len(tip_nodes)} nodes, delivered moment {m_del.round(4).tolist()} (about normal {float(m_del @ normal):.3f}), net force {net_f.round(6).tolist()}")
    node_ids = [nd.id for nd in mesh.nodes]
    field = {node_ids[int(t)]: [float(f[0]), float(f[1]), float(f[2])] for t, f in zip(tip_nodes, f_tip, strict=True)}

    ccx = os.environ.get("CCX_BIN") or shutil.which("ccx")
    if not ccx:
        raise SystemExit("ccx not found (set CCX_BIN)")
    with tempfile.TemporaryDirectory(prefix="ccx_l7w_", dir=os.environ.get("TMPDIR")) as tmp:
        deck = Path(tmp) / "blade.inp"
        write_ccx_mesh(mesh, str(deck), properties=props, boundary_nodeset="RootNodes", solver_type="LinearStatic", quadratic=True, span_direction=(0.0, 0.0, 1.0), load_field=field)
        stamp(f"ccx deck written; running {ccx}")
        proc = run_ccx(deck, ccx)
        if proc.returncode != 0:
            fail_ccx(proc, deck)
        disp = parse_frd_disp(deck.with_suffix(".frd"), list(range(1, n + 1)))
    u_cx = np.zeros(6 * n)
    miss = 0
    for i in range(n):
        d = disp.get(i + 1)
        if d is None:
            miss += 1
            continue
        u_cx[6 * i : 6 * i + 3] = np.asarray(d, float)[:3]
    stamp(f"ccx done; nodes without a displacement: {miss}")

    zs, th_sh, tang = s7.ring_twists_deg(mesh, u_sh)
    _, th_cx, _ = s7.ring_twists_deg(mesh, u_cx)
    th_ref = s7.beam_twist_about_tangent_deg(zs, tang, normal)
    out = {"mesh": ident, "aeroelast_file": aeroelast.__file__, "jobid": os.environ.get("SLURM_JOB_ID"), "ccx_bin": ccx, "N": os.environ.get("V2_BLADE_CHORD_DIVISIONS"),
           "ccx_missing_nodes": miss, "normal": normal.tolist(), "delivered_moment": m_del.tolist(), "net_force": net_f.tolist(), "ratios": {}}
    for name, band in (("0.20-0.85", s7._BAND), ("0.30-0.90", s7._BAND_LEGACY)):
        sb, nb, _ = s7._band_ratio(zs, th_sh, th_ref, band)
        cb, _, _ = s7._band_ratio(zs, th_cx, th_ref, band)
        sc, _, _ = s7._band_ratio(zs, th_sh, th_cx, band)
        out["ratios"][name] = {"shell/beam": sb, "ccx/beam": cb, "shell/ccx": sc, "rings": nb}
        stamp(f"band {name} ({nb} rings): shell/beam {sb:.6f}  ccx/beam {cb:.6f}  shell/ccx {sc:.6f}")
    st, rr = production_stations(mesh)
    ring_list = [np.asarray(rr[s]) for s in sorted(st)]
    dsh = u_sh.reshape(n, -1)[:, :3]
    dcx = u_cx.reshape(n, -1)[:, :3]
    prof = {}
    for nm, d in (("shell", dsh), ("ccx", dcx)):
        prof[nm] = {"edge": [float(d[r, 0].mean()) for r in ring_list], "flap": [float(d[r, 1].mean()) for r in ring_list]}
        out[f"tip_{nm}"] = {"x_edge_m": float(d[tip, 0].mean()), "y_flap_m": float(d[tip, 1].mean()), "z_m": float(d[tip, 2].mean())}
        stamp(f"tip-node mean displacement {nm}: x(edge) {d[tip, 0].mean():+.4e} y(flap) {d[tip, 1].mean():+.4e} z {d[tip, 2].mean():+.4e} m")
    out["rel_diff_max_disp"] = float(np.abs(dsh - dcx).max() / np.abs(dsh).max())
    stamp(f"max |u_shell - u_ccx| / max |u_shell| = {out['rel_diff_max_disp']:.3e}")
    out["elapsed_s"] = time.time() - t0
    out_prefix.with_suffix(".json").write_text(json.dumps(out, indent=1) + "\n")
    np.savez(out_prefix.with_suffix(".npz"), z=zs, tang=tang, normal=normal, th_shell=th_sh, th_ccx=th_cx, th_ref66=th_ref,
             edge_shell=prof["shell"]["edge"], flap_shell=prof["shell"]["flap"], edge_ccx=prof["ccx"]["edge"], flap_ccx=prof["ccx"]["flap"])
    stamp(f"written {out_prefix}.json/.npz")


if __name__ == "__main__":
    main()
