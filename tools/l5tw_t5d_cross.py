"""L5 two-way T5d (3): one-way cross-application of the mean loads of the two codes on the two structures, rotating, N20.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD IEA15_DECK_DIR=<deck> python -u tools/l5tw_t5d_cross.py \
        --means $SCRATCH/l5_twoway/t5d/n20_means.npz --of-run $SCRATCH/l5_twoway/t5d/of_flex/run.out \
        --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat --work $SCRATCH/l5_twoway/t5d/bd --out logs/l5_twoway/t5d/cross.json

Load sets (blade-fixed mean loads of the settled revolution, applied statically):
  ``ours``  the mean nodal coupling Force field of the T5 N20 run (``fields.vtu``, the converged load of every window, mean of 794 windows);
  ``ad``    the AeroDyn mean strip loads Fx, Fy, Mm of the T3-deck SONATA flexible OpenFAST run (rerun with Mm), interpolated to the 53 BEM strips and
            put through the PRODUCTION projector (``ForceProjector.project``: min-norm distribution, aerodynamic-centre arm, pitching moment), i.e. the
            same load model as ours; a control projects OUR mean strip loads the same way and compares with the mean nodal field.
Structures:
  ``shell``  the production linear rotating solve K + K_G + K_SP (7.56 rpm about +y through (0, 0, -3.97), gravity off), total = K_eff^-1 (f_aero + f_cf0)
             (``cone`` 0 = the T5 configuration, straight mesh; ``cone`` -4 = ``cone_mesh`` about the hub as ``bem.cone_structure: true``, span direction rotated);
  ``bd``     BeamDyn (SONATA blade of ``tools/l5tw_t3_blade.py``, the L3 deck settings) from the same station resultants about the reference axis
             (``l5_oneway_bd_parity.bin_rows``), rotating at the rated speed, root coned (``l7c_cone_beamdyn.set_root_orientation``, T70 frame) at ``up`` = 0 / +4;
             scale 1 = geometrically nonlinear, scale 0.01 rescaled = linear.
Rotor-frame loads become blade-frame loads of the coned blade as ``R^T f`` (``l5tw_t5d_core.to_blade_frame_vectors``); the displacement of the coned shell is read in
the blade frame (``U R``).  Quantities in the common definition of ``tools/l5tw_t5d_core.py``.
"""

from __future__ import annotations

import argparse
import copy
import dataclasses
import json
import logging
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
os.environ.setdefault("V2_BLADE_CHORD_DIVISIONS", "20")

import numpy as np  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t5d_core as C  # noqa: E402

RR = (0.6, 0.8, 0.95, 1.0)
R, HUB = C5.R_ROTOR, C5.R_HUB
OMEGA = 7.56 * 2.0 * np.pi / 60.0
PRECONE = -4.0
N_FIT = 0.5


def summarize_profile(z, flap, edge, twist_deg) -> dict:
    """Common-definition scalars of a section profile: tip (z = 117) flap / edge and twist at r/R 0.6 / 0.8 / 0.95 (``z = rR R - hub``)."""
    z = np.asarray(z, float)
    out = {"tip_flap": C.extrapolate_to(z, flap, 117.0), "tip_edge": C.extrapolate_to(z, edge, 117.0)}
    for x in RR[:3]:
        out[f"twist_{x}"] = float(C.interp_profile(z, twist_deg, x * R - HUB)[0])
    return out


# ------------------------------------------------------------------------------------------------------------
# shell
# ------------------------------------------------------------------------------------------------------------
def build_shell(cone_deg: float):
    """``(mesh, asm)`` of the N20 gmsh mid-surface blade; ``cone_deg`` != 0 rotates a COPY of the cached mesh about the hub and rotates the fibre span direction."""
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.mesh.cone import cone_directions, cone_mesh
    from aeroelast.elements import ElementFamily
    from tests.support.v2_blade import build_v2_blade

    mesh, props = build_v2_blade(0.25, skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=20.0)
    span = (0.0, 0.0, 1.0)
    if cone_deg != 0.0:
        mesh = copy.deepcopy(mesh)
        cone_mesh(mesh, cone_deg, (0.0, 0.0, -HUB))
        span = tuple(float(v) for v in cone_directions(cone_deg, span)[0])
    model = {"elements": {"element_family": ElementFamily.SHELL, "span_direction": span, "properties": props}}
    return mesh, MeshAssembler(mesh, model)


def rotating_system(asm, mesh, bp):
    """``(K_eff csr, free, f_cf0 (n_dof,))``: K + K_G + K_SP of ``bp.rotating_keff`` and the centrifugal load at the undeformed (coned) position."""
    K, free = bp.rotating_keff(asm, mesh, OMEGA, HUB)
    dpn = asm.dofs_per_node
    mr, _, mv = asm._rust.assemble_m()
    nodal_m = np.zeros(mesh.node_count)
    for row, val in zip(np.asarray(mr), np.asarray(mv), strict=True):
        if row % dpn < 3:
            nodal_m[row // dpn] += val / 3.0
    rho = np.asarray(mesh.coords_array, float) - np.array([0.0, 0.0, -HUB])
    rho_perp = rho - np.outer(rho @ bp.AXIS, bp.AXIS)
    f3 = OMEGA**2 * nodal_m[:, None] * rho_perp
    f = np.zeros(asm.dofs_count)
    for d in range(3):
        f[d::dpn] = f3[:, d]
    return K, free, f


def shell_reads(prod, idx, X_blade, U_blade, kp_bd, f3, tag, U_prod=None):
    """Common-definition reads of a displacement field (blade frame, full mesh): axis flap/edge profile and rigid-slab twist, production twist, W."""
    sup = np.zeros(len(X_blade), bool)
    sup[idx] = True
    from l5tw_t5d_defs import ours_profiles  # noqa: PLC0415

    pr = ours_profiles(X_blade[sup], U_blade[sup], kp_bd)
    out = summarize_profile(pr["z"], pr["flap"], pr["edge"], pr["rot_deg"])
    Uc = (U_blade if U_prod is None else U_prod)[idx]  # the production read runs in the participant's own frame (rotor frame of a coned mesh)
    zr = np.array([float(prod._ref_coords[np.asarray(rg), 2].mean()) for rg in prod._strip_ring_indices])
    th = np.full(len(zr), np.nan)
    for k, ring in enumerate(prod._strip_ring_indices):
        v = prod._section_rotation(Uc, np.asarray(ring))
        th[k] = np.nan if v is None else np.degrees(v)
    ok = ~np.isnan(th)
    out["production_twist"] = {str(x): float(np.interp(x * R - HUB, zr[ok], th[ok])) for x in RR[:3]}
    tip = X_blade[:, 2] >= 116.99
    out["tip_nodes_mean_flap"] = float(U_blade[tip & sup, 1].mean())
    out["W_J"] = float(0.5 * np.sum(f3 * U_blade))
    out["profile"] = {"z": pr["z"].tolist(), "flap": pr["flap"].tolist(), "edge": pr["edge"].tolist(), "twist_deg": pr["rot_deg"].tolist()}
    return out


# ------------------------------------------------------------------------------------------------------------
# BeamDyn
# ------------------------------------------------------------------------------------------------------------
def bd_run(bp, tp, L7C, T2, work: Path, name: str, up: float, rows, sonata_text: str) -> dict:
    """One BeamDyn dynamic run (QuasiStaticInit, first row) with the SONATA blade and the root coned by ``up``: node fields in the BD frame."""
    import diagnose_radii_beamdyn as dmr

    L7C.CFG["up"] = up
    old = tp.write_driver
    tp.write_driver = L7C._coned_write_driver
    try:
        tp.HUB_RADIUS = HUB
        ctx = {"work": Path(work), "deck_dir": bp.DECK_DIR, "beamdyn": bp.BEAMDYN, "dmr": T2._SonataDeck(dmr, sonata_text), "hashes": {}}
        deck, names, data = tp.run_case(ctx, name, dynamic=True, omega=OMEGA, rows=rows)
    finally:
        tp.write_driver = old
    row = tp.pick_row(data, True)
    td, rd = tp.node_fields(names, row, len(deck.eta))
    col = {h: i for i, h in enumerate(names)}
    return {"z": deck.qp[:, 2].copy(), "td": td, "twist_deg": np.degrees(tp.wm_z_angle(rd[:, 2])), "root": {k: float(row[col[k]]) for k in names if k.startswith("Root")}}


def bd_scalars(res: dict) -> dict:
    return summarize_profile(res["z"], res["td"][:, 0], res["td"][:, 1], res["twist_deg"])


def bd_total(base: dict, loaded: dict, scale: float) -> dict:
    """Total state at full load of a run at ``scale`` (rescaled response added to the no-load state): ``td0 + (td - td0) / scale``."""
    td = base["td"] + (loaded["td"] - base["td"]) / scale
    tw = base["twist_deg"] + (loaded["twist_deg"] - base["twist_deg"]) / scale
    return {"z": base["z"], "td": td, "twist_deg": tw, "root": loaded["root"]}


# ------------------------------------------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--means", type=Path, required=True)
    ap.add_argument("--of-run", type=Path, required=True)
    ap.add_argument("--sonata", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True, help="BeamDyn case directory (outside the repository)")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--skip-bd", action="store_true")
    ap.add_argument("--skip-cone", action="store_true")
    ap.add_argument("--no-shell", action="store_true", help="loads + BeamDyn only (no K_eff, no solve)")
    a = ap.parse_args(argv)
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    logging.getLogger().setLevel(logging.WARNING)

    import l5_oneway_bd_parity as bp
    import l5tw_t2_run as T2
    import l5tw_t5d_defs as D
    import l7a_common as c
    import l7c_cone_beamdyn as L7C
    import twist_p1 as tp
    from scipy.spatial import cKDTree

    sonata_text = a.sonata.read_text()
    mz = np.load(a.means)
    Xv, Fv, strips, cols = mz["X"], mz["F"], mz["strips"], list(mz["strip_cols"])
    sc = {k: strips[:, i] for i, k in enumerate(cols)}
    of = D.of_means(a.of_run)
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    doc: dict = {"config": {"mesh": "gmsh N20 AR 1 mid (build_v2_blade, chord_divisions 20, h_range 0.05-0.25)", "omega_rad_s": OMEGA, "hub_radius": HUB, "precone_deg": PRECONE,
                            "sonata": str(a.sonata), "deck_dir": str(bp.DECK_DIR), "beamdyn": bp.BEAMDYN, "means": str(a.means), "of_run": str(a.of_run)}}

    # ---- mesh, participant, loads ----------------------------------------------------------------------------------
    mesh, asm = build_shell(0.0)
    X = np.asarray(mesh.coords_array, float)
    cfg, cmesh, viz, _ep = c.load_coupling()
    prod = c.make_participant(cfg, cmesh, viz, None)
    idx = c.coupling_index(prod, mesh)
    stamp(f"shell mesh {mesh.node_count} nodes, coupling {len(idx)}, section weights {prod.section_weights_mode}")
    dist, j = cKDTree(X).query(Xv)
    if dist.max() > 1e-6 or len(np.unique(j)) != len(Xv):
        raise RuntimeError(f"run mesh is not the shell mesh: max distance {dist.max():.2e}")
    f_ours = np.zeros((mesh.node_count, 3))
    f_ours[j] = Fv
    # AeroDyn loads through the production projector
    res0 = prod._bem_solver.compute(float(prod._bem_cfg["wind_speed"]), OMEGA * 60.0 / (2 * np.pi), float(prod._bem_cfg.get("pitch", 0.0)), azimuth=0.0)
    r_ref = np.asarray(res0.r, float)
    z_ad = np.array(of["ad"]["BlSpn"])
    zq = np.clip(r_ref - HUB, z_ad.min(), z_ad.max())  # the last strip sits at z = 117, the last AeroDyn node at 116.99993
    fx, fy, mm = C.ad_to_strips(zq, z_ad, of["ad"]["Fx"], of["ad"]["Fy"], of["ad"]["Mm"])
    res_ad = dataclasses.replace(res0, Np=fx, Tp=fy, Mp=mm)
    f_ad = np.zeros((mesh.node_count, 3))
    f_ad[idx] = prod._projector.project(res_ad)
    # control: our own mean strip loads through the same projector vs the mean nodal field
    res_o = dataclasses.replace(res0, Np=sc["Np[N/m]"], Tp=sc["Tp[N/m]"], Mp=sc["Mp[N.m/m]"])
    f_proj_o = np.zeros_like(f_ours)
    f_proj_o[idx] = prod._projector.project(res_o)
    doc["load_control"] = {"strip_r_max_abs_diff_vs_ref_r": float(np.abs(sc["r[m]"] - r_ref).max()),
                           "rel_norm_projected_mean_strips_vs_mean_field": float(np.linalg.norm(f_proj_o - f_ours) / np.linalg.norm(f_ours)),
                           "resultant_N": {"ours_field": f_ours.sum(0).tolist(), "ours_projected": f_proj_o.sum(0).tolist(), "ad_projected": f_ad.sum(0).tolist()},
                           "rel_norm_ad_vs_ours": float(np.linalg.norm(f_ad - f_ours) / np.linalg.norm(f_ours))}
    stamp(f"loads: |proj(our strips) - mean field|/|f| = {doc['load_control']['rel_norm_projected_mean_strips_vs_mean_field']:.3e}; resultant ours {f_ours.sum(0)} AD {f_ad.sum(0)}")
    loads = {"ours": f_ours, "ad": f_ad}
    rows_by = {}
    for lab, f3 in loads.items():
        rows_by[(lab, 0.0)] = bp.bin_rows(X, f3, kp_bd)[0]
        rows_by[(lab, 4.0)] = bp.bin_rows(X, C.to_blade_frame_vectors(f3, PRECONE), kp_bd)[0]
    doc["applied_root_flap_moment_MNm"] = {f"{lab}_up{int(up)}": L7C.applied_root_moment(rows, kp_bd) / 1e6 for (lab, up), rows in rows_by.items()}

    def save(tag):
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc, indent=1) + "\n")
        stamp(f"saved after {tag}: {a.out}")

    # ---- BeamDyn ---------------------------------------------------------------------------------------------------
    doc["bd"] = {}
    if not a.skip_bd:
        a.work.mkdir(parents=True, exist_ok=True)
        for up in ([0.0] if a.skip_cone else [0.0, 4.0]):
            base = bd_run(bp, tp, L7C, T2, a.work, f"up{int(up)}_noload", up, None, sonata_text)
            doc["bd"][f"up{int(up)}_noload"] = bd_scalars(base)
            for lab in loads:
                rows = rows_by[(lab, up)]
                for s in (1.0, 0.01):
                    r = rows.copy()
                    r[:, 1:] *= s
                    res = bd_run(bp, tp, L7C, T2, a.work, f"up{int(up)}_{lab}_x{s:g}", up, L7C.rows_to_driver(r, up), sonata_text)
                    tot = bd_total(base, res, s)
                    key = f"up{int(up)}_{lab}_{'nl' if s == 1.0 else 'lin'}"
                    doc["bd"][key] = bd_scalars(tot)
                    doc["bd"][key]["root_MyMNm"] = res["root"].get("RootMyr", float("nan")) / 1e6
                    doc["bd"][key]["profile"] = {"z": tot["z"].tolist(), "flap": tot["td"][:, 0].tolist(), "edge": tot["td"][:, 1].tolist(), "twist_deg": tot["twist_deg"].tolist()}
                    stamp(f"BD {key}: tip flap {doc['bd'][key]['tip_flap']:.3f} edge {doc['bd'][key]['tip_edge']:.3f} twist " + "/".join(f"{doc['bd'][key][f'twist_{x}']:+.3f}" for x in RR[:3]))

    save("bd")

    # ---- shell solves ----------------------------------------------------------------------------------------------
    from run_s5_oneway import solve_static  # noqa: PLC0415

    cones = [] if a.no_shell else ([0.0] if a.skip_cone else [0.0, PRECONE])
    doc["shell"] = {}
    for cone in cones:
        m_c, asm_c = (mesh, asm) if cone == 0.0 else build_shell(cone)
        K, free, f_cf = rotating_system(asm_c, m_c, bp)
        stamp(f"cone {cone:g}: K_eff assembled")
        dpn = asm_c.dofs_per_node

        def dof(f3):
            f = np.zeros(asm_c.dofs_count)
            for d in range(3):
                f[d::dpn] = f3[:, d]
            return f

        def to_blade(u):
            U = np.column_stack([u[d::dpn] for d in range(3)])
            return U if cone == 0.0 else C.to_blade_frame_vectors(U, cone)

        for lab, f3 in [("none", np.zeros_like(f_ours)), *loads.items()]:
            f = dof(f3) + f_cf
            u = solve_static(asm_c, K, free, f)
            Ub = to_blade(u)
            fb = f3 if cone == 0.0 else f3  # W = 1/2 f.u uses rotor-frame force with the coned (rotor-frame) displacement
            Ur = np.column_stack([u[d::dpn] for d in range(3)])
            r = shell_reads(prod, idx, X, Ub, kp_bd, np.zeros_like(Ur), lab)
            r["W_J"] = float(0.5 * np.sum(fb * Ur))
            doc["shell"][f"cone{cone:g}_{lab}"] = r
            stamp(f"shell cone {cone:g} load {lab}: tip flap {r['tip_flap']:.3f} edge {r['tip_edge']:.3f} twist 0.6/0.8/0.95 "
                  + "/".join(f"{r[f'twist_{x}']:+.3f}" for x in RR[:3]) + f"  W {r['W_J']:.4e}")
        del K
        save(f"shell cone {cone:g}")

    doc["openfast_common"] = {"tip_flap": of["tip"]["TDxr"], "tip_edge": of["tip"]["TDyr"],
                              **{f"twist_{x}": float(np.interp(x * R - HUB, of["z_qp"], of["bd"]["rdzr_deg"])) for x in RR[:3]}}
    doc["elapsed_s"] = time.time() - t0
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"written {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
