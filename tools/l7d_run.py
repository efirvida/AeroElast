"""L3 v2 closure S39 / T60 (L98-L99): rated one-way run on the production load, coned shell vs straight shell.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l7d_run.py logs/l3v2/p7d/rated.json

Both variants in one invocation (same command, same job, same mesh, same revision), min-norm distribution (the production
default), N20 AR 1 gmsh chord-scaled mid-surface, rated K + K_G + K_SP at 7.56 rpm about +y through (0, 0, -3.97), gravity off:

* ``straight``: the structure and the coupling mesh as before (``bem.cone_structure`` off), the L93 / T55 configuration;
* ``coned``: ``bem.cone_structure: true`` with ``bem.precone = -4``: the generated mesh rotated once about the hub by
  ``core/mesh/cone.cone_mesh`` (the helper ``run_bem_fsi._build_mesh`` calls), the participant span/normal rotated with it,
  the shell assembled with the coned span for the fibre orientation, K_G / K_SP / centrifugal load on the coned blade.

Per variant two displacement fields from the same static solve ``K_eff u = f``: ``aero`` (the production aero load only: what
the L93 harness reported, the load-induced delta from the unloaded blade) and ``total`` (aero + the Rust centrifugal load: what
a coupled run, BeamDyn and OpenFAST report, centrifugal pre-deflection included).  Reported per field: tip flap (along the
blade normal ``R y``, + = downwind), tip edge (x), tip axial (along the blade span), tip twist of the production estimator,
the root flap moment of the aero load, and the rigid / deformed / twist_only / radius_only BEM thrust, torque, power
(production BEM solver, tilt -6 / precone -4, deformed radius and twist fed back as in ``l3_w6_run``).

Reference under the same loads: ``logs/l3v2/p7c/cone_beamdyn.json`` (L95, BeamDyn precone -4 and 0, production load ``prod_x1``),
read into the output so the table is one file.  The straight variant must reproduce ``logs/l3v2/p7a/base.json`` (L93,
min-norm): the difference is written (``straight_vs_l93``), the evidence that precone 0 / flag off is unchanged.
"""

from __future__ import annotations

import copy
import json
import logging
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
os.environ["V2_BLADE_CHORD_DIVISIONS"] = "20"

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7a_common as c  # noqa: E402
import twist_p1 as tp  # noqa: E402

bp = c.bp
REPO = c.REPO
HUB = np.array([0.0, 0.0, -float(bp.tp.HUB_RADIUS)])


def rel(a, b):
    return {k: a[k] / b[k] - 1.0 for k in ("thrust", "torque", "power")}


def build_shell(precone):
    """``(mesh, props, asm, span, normal)``: the v2 blade (deep copy: ``build_v2_blade`` memoises) coned by ``precone``."""
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.mesh.cone import cone_directions, cone_mesh
    from aeroelast.elements import ElementFamily
    from tests.support.v2_blade import build_v2_blade

    mesh0, props = build_v2_blade(0.25, skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25),
                                  chord_divisions=c.CHORD_DIVISIONS)
    mesh = copy.deepcopy(mesh0)
    cone_mesh(mesh, precone, HUB)
    span, normal = cone_directions(precone)
    model = {"elements": {"element_family": ElementFamily.SHELL, "span_direction": tuple(span), "properties": props}}
    return mesh, props, MeshAssembler(mesh, model), span, normal


def analyse(prod, mesh, idx, f_cpl, u_full, span, normal, omega_ref):
    U = np.column_stack([u_full[d::6] for d in range(3)])
    Uc = U[idx]
    tip = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    u_tip = U[tip].mean(axis=0)
    c.enable_feedback(prod)
    r_ref, tw_ref = prod._ref_r, prod._ref_twist
    r_def, tw_def = prod._compute_deformed_geometry(Uc)
    th = c.production_twist(prod, Uc)
    cases = {
        "rigid": c.bem_eval(prod, r_ref, tw_ref),
        "deformed": c.bem_eval(prod, r_def, tw_def),
        "twist_only": c.bem_eval(prod, r_ref, tw_def),
        "radius_only": c.bem_eval(prod, r_def, tw_ref),
    }
    return {
        "tip_flap_blade_m": float(u_tip @ normal), "tip_edge_x_m": float(u_tip[0]), "tip_axial_blade_m": float(u_tip @ span),
        "tip_u_global_m": u_tip.tolist(),
        "tip_twist_mesh_deg": float(np.rad2deg(th[-1])), "tip_twist_bem_deg": float(np.rad2deg((tw_def - tw_ref)[-1])),
        "n_nan_twist": int(np.isnan(th).sum()),
        "cases": cases, "cases_rel_to_rigid": {k: rel(v, cases["rigid"]) for k, v in cases.items()},
        "min_dr_m": float((r_def - r_ref).min()), "max_dr_m": float((r_def - r_ref).max()),
    }


def run_variant(name, precone, cone_structure, stamp):
    from aeroelast.cli.run_bem_fsi import _build_mesh
    from run_s5_oneway import solve_static  # noqa: PLC0415

    mesh, props, asm, span, normal = build_shell(precone if cone_structure else 0.0)
    cfg = bp.production_cfg()
    cfg["bem"]["cone_structure"] = bool(cone_structure)
    assert abs(float(cfg["bem"]["precone"]) - precone) < 1e-12
    cmesh, viz, _ = _build_mesh(cfg, bp.FLUID_YAML)
    prod = c.make_participant(cfg, cmesh, viz, None)
    idx = c.coupling_index(prod, mesh)  # raises unless the coupling mesh is a vertex subset of the (coned) shell mesh
    assert np.allclose(prod._span_dir, span, atol=1e-15), (prod._span_dir, span)
    stamp(f"{name}: shell + coupling mesh built, span {np.round(span, 5).tolist()} normal {np.round(normal, 5).tolist()}")

    omega = bp.OMEGA
    K, free = bp.rotating_keff(asm, mesh, omega, float(bp.tp.HUB_RADIUS))
    f_cpl, results = c.mean_load(prod)
    f3 = c.to_full(f_cpl, idx, mesh.node_count)
    f_aero = np.zeros(asm.dofs_count)
    for d in range(3):
        f_aero[d::asm.dofs_per_node] = f3[:, d]
    f_cf = np.asarray(asm.assemble_centrifugal_load(omega, bp.AXIS, HUB))
    u_aero = solve_static(asm, K, free, f_aero)
    u_cf = solve_static(asm, K, free, f_cf)
    stamp(f"{name}: solved; aero resultant {f_cpl.sum(0).round(1).tolist()} N")

    X = np.asarray(mesh.coords_array, float)
    root = [mesh.node_id_to_index[n] for n in mesh.get_node_set("RootNodes").node_ids]
    d = X - X[root].mean(axis=0)
    Fc = f_cf.reshape(-1, 6)[:, :3]
    # centrifugal and aero root moments about the root centroid, + = tip pushed downwind (-(d x f)_x)
    m_cf = float(-np.cross(d, Fc)[:, 0].sum())
    m_aero = float(-np.cross(d, f3)[:, 0].sum())
    out = {"precone_deg": precone if cone_structure else 0.0, "span": span.tolist(), "normal": normal.tolist(),
           "aero_resultant_N": f_cpl.sum(0).tolist(), "centrifugal_root_flap_Nm": m_cf, "aero_root_flap_Nm": m_aero,
           "total_root_flap_MNm": (m_cf + m_aero) / 1e6, "n_coupling_nodes": len(cmesh.nodes)}
    out["aero"] = analyse(prod, mesh, idx, f_cpl, u_aero, span, normal, omega)
    out["total"] = analyse(prod, mesh, idx, f_cpl, u_aero + u_cf, span, normal, omega)
    out["centrifugal_only"] = analyse(prod, mesh, idx, f_cpl, u_cf, span, normal, omega)
    for k in ("aero", "total"):
        r = out[k]
        stamp(f"{name}/{k}: tip flap {r['tip_flap_blade_m']:.3f} m, edge {r['tip_edge_x_m']:.3f} m, twist "
              f"{r['tip_twist_mesh_deg']:+.3f} deg, deformed/rigid torque {r['cases_rel_to_rigid']['deformed']['torque']:+.4%}")
    return out


def main():
    out_path = Path(sys.argv[1])
    t0 = time.time()
    stamp = lambda msg: print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)  # noqa: E731
    logging.getLogger().setLevel(logging.ERROR)
    doc = {"revision": tp.revision(REPO), "jobid": os.environ.get("SLURM_JOB_ID"), "rpm": bp.RPM_RATED,
           "chord_divisions": c.CHORD_DIVISIONS, "distribution": "min-norm (production default)", "variants": {}}
    for name, cone in (("straight", False), ("coned", True)):
        doc["variants"][name] = run_variant(name, -4.0, cone, stamp)

    # references: BeamDyn under the same loads (L95) and the L93 straight run
    bd = json.loads((REPO / "logs/l3v2/p7c/cone_beamdyn.json").read_text())
    pick = lambda case: {k: bd["cases"][case]["prod_x1"][k] for k in ("tip_flap_m", "tip_edge_m", "tip_axial_m", "tip_twist_deg")}  # noqa: E731
    doc["beamdyn_L95"] = {"up+4 (precone -4)": pick("up+4"), "up+0": pick("up+0"),
                          "root_flap_MNm": {"up+4": bd["cases"]["up+4"]["prod_x1"]["root"]["RootMyr"] / 1e6,
                                            "up+0": bd["cases"]["up+0"]["prod_x1"]["root"]["RootMyr"] / 1e6},
                          "source": "logs/l3v2/p7c/cone_beamdyn.json cases.<up>.prod_x1 (total, centrifugal included)"}
    base = json.loads((REPO / "logs/l3v2/p7a/base.json").read_text())["realisations"]["min_norm"]
    s = doc["variants"]["straight"]["aero"]
    doc["straight_vs_l93"] = {
        "tip_twist_mesh_deg": [s["tip_twist_mesh_deg"], base["tip_twist_mesh_deg"]],
        "tip_flap_y_m": [s["tip_flap_blade_m"], base["tip_flap_y_m"]],
        "tip_edge_x_m": [s["tip_edge_x_m"], base["tip_edge_x_m"]],
        **{f"{k}_{m}": [s["cases"][k][m], base["cases"][k][m]] for k in ("rigid", "deformed") for m in ("thrust", "torque", "power")},
    }
    doc["straight_vs_l93_max_abs_diff"] = max(abs(a - b) for a, b in doc["straight_vs_l93"].values())
    doc["elapsed_s"] = time.time() - t0
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"written {out_path}; straight vs L93 max abs diff {doc['straight_vs_l93_max_abs_diff']:.3e}")


if __name__ == "__main__":
    main()
