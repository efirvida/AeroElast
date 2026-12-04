"""L3 v2 closure S35 a, b, e (T55): the rated one-way run on the L5 production load, both torsion realisations.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l7a_run.py {base,V1} logs/l3v2/p7a/<variant>.json [--bd]

One shell structure per variant, rated rotating K + K_G + K_SP (7.56 rpm about mesh +y through (0, 0, -3.97); gravity off,
no precone in the structure, as the L5 T3 rerun), N20 AR 1 gmsh chord-scaled mid-surface (``tools/l7a_common`` states the
configuration).  For each realisation (min-norm = production default, wall-flow = ``bem.wall_flow_realisation: true``):

(a) the production load (windIO polars, 53 stations, tilt -6 / precone -4, 36-azimuth mean) -> shell u; spanwise elastic
    twist of the production estimator, tip twist, tip flap/edge, and the rigid / deformed / twist_only / radius_only BEM
    thrust, torque, power (production BEM solver); with ``--bd`` also the BeamDyn twist/flap/edge under the same binned
    station resultants (``l5_oneway_bd_parity.bin_rows`` / ``run_beamdyn``, ``beamdyn_driver``, QuasiStaticInit, x1);
(b) ``V1``: ``W6_GJ_REF=load_case`` + ``logs/l3v2/t50/factors.json`` G12 scaling (``l3_w6_scale.make_transform``); the wall-flow
    load is built from the V1 property map (as the ``l3_w6_run`` harness does), the min-norm load does not depend on it;
(e) per realisation: the twist re-read about the local reference and deformed tangent of the strip-centroid line vs the
    production global-z fit, and the BEM thrust/torque/power with each (deformed and twist_only cases).
"""

from __future__ import annotations

import json
import logging
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("W6_GJ_REF", "load_case")
os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
os.environ["V2_BLADE_CHORD_DIVISIONS"] = "20"
os.environ["W6_FACTORS"] = str(Path(__file__).resolve().parents[1] / "logs/l3v2/t50/factors.json")

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7a_common as c  # noqa: E402
import twist_p1 as tp  # noqa: E402

bp = c.bp
REPO = c.REPO


class _Capture(logging.Handler):
    """Keep the projector's strip-diagnostics warnings (wall-flow fallbacks) per participant build."""

    def __init__(self):
        super().__init__(logging.WARNING)
        self.lines = []

    def emit(self, record):
        msg = record.getMessage()
        if "strip diagnostics" in msg or "twist read diagnostics" in msg:
            self.lines.append(msg)


def build_structure(variant):
    """``(mesh, props, asm)``; V1 carries the G12-scaled property map (calibration of T50, ``W6_GJ_REF=load_case``)."""
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily
    from tests.support.v2_blade import build_v2_blade

    mesh, props = build_v2_blade(0.25, skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25),
                                 chord_divisions=c.CHORD_DIVISIONS)
    if variant == "V1":
        import l3_w6_scale as sc

        mesh, props = sc.make_transform(os.environ["W6_FACTORS"], True, False, False)(mesh, props)
    model = {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}}
    return mesh, props, MeshAssembler(mesh, model)


def shell_profile(prod, Uc, kp_bd):
    """Per production strip ring: z, deflection at the BeamDyn reference axis (affine fit, as ``bp.shell_sections``)."""
    X = prod._ref_coords
    rows = []
    for ring in prod._strip_ring_indices:
        ring = np.asarray(ring)
        z = float(X[ring, 2].mean())
        ctr = X[ring, :2].mean(0)
        A = np.column_stack([X[ring, :2] - ctr, np.ones(len(ring))])
        coef, *_ = np.linalg.lstsq(A, Uc[ring, :2], rcond=None)
        r0 = bp.ref_axis_mesh(kp_bd, z)[0]
        rows.append([z, *(np.array([*(r0[:2] - ctr), 1.0]) @ coef), Uc[ring, 2].mean()])
    return np.array(rows)


def rel(a, b):
    return {k: a[k] / b[k] - 1.0 for k in ("thrust", "torque", "power")}


def analyse(tag, prod, mesh, idx, f_cpl, u_full, K_meta, kp_bd, bd, cap_lines):
    """All S35 a/e quantities of one realisation."""
    U = np.column_stack([u_full[d::6] for d in range(3)])
    Uc = U[idx]
    tip = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    c.enable_feedback(prod)
    r_ref, tw_ref = prod._ref_r, prod._ref_twist
    r_def, tw_def = prod._compute_deformed_geometry(Uc)
    z = c.ring_z(prod)
    th_z = c.production_twist(prod, Uc)
    assert np.max(np.abs(tw_def - c.twist_to_bem(prod, th_z))) < 1e-12  # the production read, reproduced
    sense = float(prod._twist_mesh_to_bem)

    cases = {
        "rigid": c.bem_eval(prod, r_ref, tw_ref),
        "deformed": c.bem_eval(prod, r_def, tw_def),
        "twist_only": c.bem_eval(prod, r_ref, tw_def),
        "radius_only": c.bem_eval(prod, r_def, tw_ref),
    }
    # (e) twist about the local tangent of the strip-centroid line (reference / deformed centroids)
    e = {"z_fit": {"theta_deg": np.rad2deg(th_z).tolist()}}
    for name, deformed, window in (("tangent_ref", False, None), ("tangent_def", True, None), ("tangent_def_w5", True, 5)):
        t = c.strip_tangents(prod, Uc, deformed, window)
        th = c.tangent_twist(prod, Uc, t)
        tw = c.twist_to_bem(prod, th)
        e[name] = {
            "theta_deg": np.rad2deg(th).tolist(),
            "tz": t[:, 2].tolist(),
            "d_theta_vs_z_deg": np.rad2deg(th - th_z).tolist(),
            "deformed": c.bem_eval(prod, r_def, tw),
            "twist_only": c.bem_eval(prod, r_ref, tw),
        }
        e[name]["deformed_vs_zfit"] = rel(e[name]["deformed"], cases["deformed"])
        e[name]["twist_only_vs_zfit"] = rel(e[name]["twist_only"], cases["twist_only"])
        e[name]["tip_twist_deg"] = float(np.rad2deg(th[-1]))
    f_nodal = f_cpl.sum(0)
    # bending-slope contamination of the rated field (S35 d applied to the actual deflection): rigid rotation slopes of the
    # reference axis, phi_x = -d(flap)/dz (about ex), phi_y = +d(edge)/dz (about ey), times the ring-plane slopes of (d)
    prof = shell_profile(prod, Uc, kp_bd)
    phi_x, phi_y = -np.gradient(prof[:, 2], prof[:, 0]), np.gradient(prof[:, 1], prof[:, 0])
    slopes = np.array([c.ring_plane_slopes(prod._ref_coords[np.asarray(r)]) for r in prod._strip_ring_indices])
    leak_est = -0.5 * (phi_x * slopes[:, 0] + phi_y * slopes[:, 1])
    out = {
        "tag": tag,
        "load_resultant_N": f_nodal.tolist(),
        "W_shell": float(0.5 * (np.concatenate([f_cpl[:, d] for d in range(3)]) @ np.concatenate([Uc[:, d] for d in range(3)]))),
        "twist_sense_mesh_to_bem": sense,
        "tip_flap_y_m": float(U[tip, 1].mean()), "tip_edge_x_m": float(U[tip, 0].mean()), "tip_z_m": float(U[tip, 2].mean()),
        "tip_twist_mesh_deg": float(np.rad2deg(th_z[-1])),
        "tip_twist_bem_deg": float(np.rad2deg((tw_def - tw_ref)[-1])),
        "min_dr_m": float((r_def - r_ref).min()), "max_dr_m": float((r_def - r_ref).max()),
        "cases": cases,
        "cases_rel_to_rigid": {k: rel(v, cases["rigid"]) for k, v in cases.items()},
        "strips": {"z": z.tolist(), "r": r_ref.tolist(), "twist_mesh_deg": np.rad2deg(th_z).tolist(),
                   "n_nan": int(np.isnan(th_z).sum())},
        "tangent_reads": e,
        "bending_leak_rated": {"phi_x_rad": phi_x.tolist(), "phi_y_rad": phi_y.tolist(), "slope_a": slopes[:, 0].tolist(),
                               "slope_b": slopes[:, 1].tolist(), "leak_deg": np.rad2deg(leak_est).tolist(),
                               "max_abs_leak_deg": float(np.nanmax(np.abs(np.rad2deg(leak_est))))},
        "projector_diagnostics": cap_lines,
    }
    # BeamDyn under the same binned station resultants (S35 a): source l5_oneway_bd_parity.run_beamdyn
    if bd is not None:
        L = float(kp_bd[-1, 2])
        zq = np.array([fr * L for fr in c.SPAN_FRACTIONS])
        zq[-1] = min(zq[-1], prof[:, 0].max(), bd["z"].max())
        b = bd[1.0]
        at = lambda zz, y: np.interp(zq, zz, y)  # noqa: E731
        out["beamdyn_compare"] = {
            "z": zq.tolist(),
            "shell_flap": at(prof[:, 0], prof[:, 2]).tolist(), "bd_flap": at(bd["z"], b["u"][:, 1]).tolist(),
            "shell_edge": at(prof[:, 0], prof[:, 1]).tolist(), "bd_edge": at(bd["z"], b["u"][:, 0]).tolist(),
            "shell_twist_deg": np.rad2deg(at(z, np.nan_to_num(th_z))).tolist(),
            "shell_twist_tangent_def_deg": np.rad2deg(at(z, np.nan_to_num(np.deg2rad(e["tangent_def"]["theta_deg"])))).tolist(),
            "bd_twist_deg": np.rad2deg(at(bd["z"], b["twist"])).tolist(),
            "source": "l5_oneway_bd_parity.run_beamdyn, beamdyn_driver QuasiStaticInit, scale 1 (nonlinear), station "
                      "resultants = bin_rows of this realisation's nodal load; shell twist = production estimator on "
                      "the coupling-mesh rings (skin nodes only)",
        }
    return out


def main():
    variant, out_path = sys.argv[1], Path(sys.argv[2])
    do_bd = "--bd" in sys.argv
    t0 = time.time()
    cap = _Capture()
    logging.getLogger().addHandler(cap)
    stamp = lambda msg: print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)  # noqa: E731

    mesh, props, asm = build_structure(variant)
    from tests.support.v2_blade import mesh_identity  # noqa: PLC0415

    ident = mesh_identity(mesh)
    stamp(f"variant {variant}: shell mesh {ident}")
    cfg, cmesh, viz, ep_avail = c.load_coupling()
    ep_use = c.restrict_props(props, cmesh)
    base_keys, use_keys = set(ep_avail or {}), set(ep_use)
    stamp(f"coupling mesh {len(cmesh.nodes)} nodes; ep from generator {len(base_keys)} sets, "
          f"from build_v2_blade({variant}) {len(use_keys)} sets, same keys {base_keys == use_keys}")

    hub = bp.tp.HUB_RADIUS
    assert abs(hub - float(cfg["bem"]["hub_radius"])) < 1e-9, (hub, cfg["bem"]["hub_radius"])
    omega = bp.OMEGA
    K, free = bp.rotating_keff(asm, mesh, omega, hub)
    stamp("K_eff assembled")
    from run_s5_oneway import solve_static  # noqa: PLC0415

    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    X = np.asarray(mesh.coords_array, float)

    doc = {"variant": variant, "mesh": ident, "chord_divisions": c.CHORD_DIVISIONS, "n_nodes": int(mesh.node_count),
           "n_coupling_nodes": len(cmesh.nodes), "rpm": bp.RPM_RATED, "hub_radius": hub, "tilt": cfg["bem"]["tilt"],
           "precone": cfg["bem"]["precone"], "revision": tp.revision(REPO), "realisations": {},
           "jobid": os.environ.get("SLURM_JOB_ID")}
    for tag, ep in (("min_norm", None), ("wall_flow", ep_use if variant == "V1" else (ep_avail or ep_use))):
        del cap.lines[:]
        prod = c.make_participant(cfg, cmesh, viz, ep)
        idx = c.coupling_index(prod, mesh)
        f_cpl, results = c.mean_load(prod)
        diag = list(cap.lines)[-3:]
        f3 = c.to_full(f_cpl, idx, mesh.node_count)
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::asm.dofs_per_node] = f3[:, d]
        u = solve_static(asm, K, free, f)
        stamp(f"{tag}: shell solved, F = {f_cpl.sum(0)}")
        bd = None
        if do_bd:
            rows, *_ = bp.bin_rows(X, f3, kp_bd)
            work = out_path.parent / f"bd_{variant}_{tag}"
            work.mkdir(parents=True, exist_ok=True)
            bd, hashes = bp.run_beamdyn(work, rows, hub, [1.0], omega)
            stamp(f"{tag}: beamdyn done")
        doc["realisations"][tag] = analyse(tag, prod, mesh, idx, f_cpl, u, None, kp_bd, bd, diag)
        r = doc["realisations"][tag]
        # Global mesh-convergence scalar (AGENTS rule 3): work of the applied aero load on K_eff, W = 1/2 f.u.
        r["work_half_f_u_J"] = 0.5 * float(f @ u)
        stamp(f"{tag}: W = 1/2 f.u = {r['work_half_f_u_J']:.6e} J")
        stamp(f"{tag}: tip twist mesh {r['tip_twist_mesh_deg']:+.3f} deg (bem {r['tip_twist_bem_deg']:+.3f}), "
              f"flap {r['tip_flap_y_m']:.3f} m, edge {r['tip_edge_x_m']:.3f} m, "
              f"torque rigid/deformed {r['cases']['rigid']['torque']:.0f}/{r['cases']['deformed']['torque']:.0f}")
    doc["elapsed_s"] = time.time() - t0
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"written {out_path}")


if __name__ == "__main__":
    main()
