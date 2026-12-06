"""L5 two-way T5f: the T5d cross-application on the CONED run (OpenFAST-like structure, ``bem.cone_structure: true``).

    scripts/aeroenv.sh env PYTHONPATH=<snap_fix>/src:$PWD IEA15_DECK_DIR=<deck> python -u tools/l5tw_t5f_cross.py --means <n20_means.npz> \
        --of-run $SCRATCH/l5_twoway/t5d/of_flex/run.out --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat --work <dir> --out logs/l5_twoway/t5f/cross_n20.json

Same load sets, structures and definitions as ``tools/l5tw_t5d_cross.py`` (read its docstring), with the coned run as the end point of the chain: the shell is coned
(``cone_mesh``, fibre span rotated), the BEM-FSI participant that projects the AeroDyn loads is built with ``cone_structure`` too (the production coned projector), the mean
fields come from the coned run (rotor frame, coned coordinates), BeamDyn runs with the root coned 4 deg, the loads reach it as blade-frame vectors ``R^T f``.
The chain is OpenFAST -> BeamDyn nl (AeroDyn loads) -> BeamDyn nl (our loads) -> BeamDyn lin -> shell (our loads) -> ours coupled: no cone step (both are coned).
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import logging
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5d_core as C  # noqa: E402
import l5tw_t5d_cross as X5  # noqa: E402

CONE = -4.0
HUB = X5.HUB


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--means", type=Path, required=True)
    ap.add_argument("--of-run", type=Path, required=True)
    ap.add_argument("--sonata", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--chord-divisions", type=float, default=20.0)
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
    from aeroelast.cli.run_bem_fsi import _build_mesh
    from run_s5_oneway import solve_static
    from scipy.spatial import cKDTree

    if a.chord_divisions != 20.0:
        raise SystemExit("the cross-application is stated for the N20 mesh (the shell build in l5tw_t5d_cross is N20); N30 is read by the common-definition report only")
    sonata_text = a.sonata.read_text()
    mz = np.load(a.means)
    Xv, Fv = mz["X"], mz["F"]
    of = D.of_means(a.of_run)
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    doc: dict = {"config": {"coned": CONE, "means": str(a.means), "of_run": str(a.of_run), "sonata": str(a.sonata), "deck_dir": str(bp.DECK_DIR)}}

    mesh, asm = X5.build_shell(CONE)  # coned shell (the cached mesh is copied, never mutated)
    Xc = np.asarray(mesh.coords_array, float)
    Xb = C.to_blade_frame_points(Xc, CONE, (0.0, 0.0, -HUB))
    cfg = bp.production_cfg()
    cfg["bem"]["cone_structure"] = True
    cmesh, viz, _ep = _build_mesh(cfg, bp.FLUID_YAML)
    prod = c.make_participant(cfg, cmesh, viz, None)
    idx = c.coupling_index(prod, mesh)
    stamp(f"coned shell {mesh.node_count} nodes, coupling {len(idx)}, weights {prod.section_weights_mode}")
    dist, j = cKDTree(Xc).query(Xv)
    if dist.max() > 1e-6 or len(np.unique(j)) != len(Xv):
        raise RuntimeError(f"run mesh is not the coned shell mesh: max distance {dist.max():.2e}")
    f_ours = np.zeros((mesh.node_count, 3))
    f_ours[j] = Fv
    res0 = prod._bem_solver.compute(float(prod._bem_cfg["wind_speed"]), X5.OMEGA * 60.0 / (2 * np.pi), float(prod._bem_cfg.get("pitch", 0.0)), azimuth=0.0)
    z_ad = np.array(of["ad"]["BlSpn"])
    zq = np.clip(np.asarray(res0.r, float) - HUB, z_ad.min(), z_ad.max())
    fx, fy, mm = C.ad_to_strips(zq, z_ad, of["ad"]["Fx"], of["ad"]["Fy"], of["ad"]["Mm"])
    f_ad = np.zeros_like(f_ours)
    f_ad[idx] = prod._projector.project(dataclasses.replace(res0, Np=fx, Tp=fy, Mp=mm))
    doc["load_control"] = {"resultant_rotor_frame_N": {"ours": f_ours.sum(0).tolist(), "ad": f_ad.sum(0).tolist()}, "rel_norm_ad_vs_ours": float(np.linalg.norm(f_ad - f_ours) / np.linalg.norm(f_ours))}
    stamp(f"loads: resultant ours {f_ours.sum(0)} AD {f_ad.sum(0)}")
    loads = {"ours": f_ours, "ad": f_ad}
    rows_by = {lab: bp.bin_rows(Xb, C.to_blade_frame_vectors(f3, CONE), kp_bd)[0] for lab, f3 in loads.items()}
    doc["applied_root_flap_moment_MNm"] = {lab: L7C.applied_root_moment(r, kp_bd) / 1e6 for lab, r in rows_by.items()}

    def save(tag):
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc, indent=1) + "\n")
        stamp(f"saved after {tag}")

    a.work.mkdir(parents=True, exist_ok=True)
    doc["bd"] = {}
    base = X5.bd_run(bp, tp, L7C, T2, a.work, "up4_noload", 4.0, None, sonata_text)
    doc["bd"]["up4_noload"] = X5.bd_scalars(base)
    for lab in loads:
        for s in (1.0, 0.01):
            r = rows_by[lab].copy()
            r[:, 1:] *= s
            res = X5.bd_run(bp, tp, L7C, T2, a.work, f"up4_{lab}_x{s:g}", 4.0, L7C.rows_to_driver(r, 4.0), sonata_text)
            tot = X5.bd_total(base, res, s)
            key = f"up4_{lab}_{'nl' if s == 1.0 else 'lin'}"
            doc["bd"][key] = X5.bd_scalars(tot)
            doc["bd"][key]["profile"] = {"z": tot["z"].tolist(), "flap": tot["td"][:, 0].tolist(), "edge": tot["td"][:, 1].tolist(), "twist_deg": tot["twist_deg"].tolist()}
            stamp(f"BD {key}: tip flap {doc['bd'][key]['tip_flap']:.3f} edge {doc['bd'][key]['tip_edge']:.3f}")
    save("bd")

    K, free, f_cf = X5.rotating_system(asm, mesh, bp)
    dpn = asm.dofs_per_node
    doc["shell"] = {}
    for lab, f3 in [("none", np.zeros_like(f_ours)), *loads.items()]:
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::dpn] = f3[:, d]
        u = solve_static(asm, K, free, f + f_cf)
        Ur = np.column_stack([u[d::dpn] for d in range(3)])
        r = X5.shell_reads(prod, idx, Xb, C.to_blade_frame_vectors(Ur, CONE), kp_bd, np.zeros_like(Ur), lab, U_prod=Ur)
        r["W_J"] = float(0.5 * np.sum(f3 * Ur))
        doc["shell"][f"cone-4_{lab}"] = r
        stamp(f"shell coned load {lab}: tip flap {r['tip_flap']:.3f} edge {r['tip_edge']:.3f} twist " + "/".join(f"{r[f'twist_{x}']:+.3f}" for x in X5.RR[:3]))
    doc["openfast_common"] = {"tip_flap": of["tip"]["TDxr"], "tip_edge": of["tip"]["TDyr"],
                              **{f"twist_{x}": float(np.interp(x * X5.R - HUB, of["z_qp"], of["bd"]["rdzr_deg"])) for x in X5.RR[:3]}}
    doc["elapsed_s"] = time.time() - t0
    save("shell")
    return 0


if __name__ == "__main__":
    sys.exit(main())
