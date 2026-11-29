"""T67 / S47 (4): rated thrust / torque / power of the production BEM for the elastic twist profile of each source, twist-only feedback (radius = reference).

Sources (all total state, aero + centrifugal, as ``tools/l7k_shell.bem_sensitivity``): the shell (``shell_p0.json`` / ``shell_pm4.json`` of ``tools/l7l_shell.py``, K2 = K + K_G + K_SP) with
the wall-flow (primary) and the min-norm realisation, read with equal nodal weights (``eq``) and skin wall-length weights (``skin``); and BeamDyn (``bd_main_o32.json``,
trapezoid order 32 refine 32): the linear total (noload + 100 (x0.01 - noload), about the centrifugal state) and the nonlinear total (loads x1), both at the strip ring z by linear
interpolation of the quadrature-point twist, sign and sense as the shell profile (BD about +z, the BEM sense through ``l7a_common.twist_to_bem``).  This measures directly what the
shell-vs-BeamDyn twist gap (every term of the partition together, profile shape included) is worth in the BEM rated quantities, without the uniform-scaling assumption of
``tools/l7l_partition.py``.  Rings without a reading keep their reference twist.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l7l_bemtwist.py <logs dir> <out.json>
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
os.environ["V2_BLADE_CHORD_DIVISIONS"] = "20"

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7a_common as c  # noqa: E402

bp = c.bp


def bd_profile(case, kind):
    z = np.array(case["rot"]["z_qp"])
    n0, r = np.array(case["noload"]["twist_qp_deg"]), np.array(case["rot"]["twist_qp_deg"])
    if kind == "lin":
        return z, n0 + 100.0 * (r - n0)
    return z, np.array(case["x1"]["twist_qp_deg"])


def main():
    d = Path(sys.argv[1])
    from aeroelast.cli.run_bem_fsi import _build_mesh

    bd = json.loads((d / "bd_main_o32.json").read_text())
    out = {}
    for pc, fn, up in ((0.0, "shell_p0.json", "up+0"), (-4.0, "shell_pm4.json", "up+4")):
        sh = json.loads((d / fn).read_text())
        cfg = bp.production_cfg()
        cfg["bem"]["cone_structure"] = pc != 0.0
        cmesh, viz, _ = _build_mesh(cfg, bp.FLUID_YAML)
        prod = c.make_participant(cfg, cmesh, viz, None)
        c.enable_feedback(prod)
        zr = np.array([float(prod._ref_coords[np.asarray(r), 2].mean()) for r in prod._strip_ring_indices])
        tw_ref, r_ref = prod._ref_twist, prod._ref_r
        rigid = c.bem_eval(prod, r_ref, tw_ref)
        res = {"rigid": rigid}
        prof = {}
        for real in ("wf", "mn"):
            p = sh["solves"][f"K2/total_{real}"]["profile"]
            assert np.allclose(p["z"], zr, atol=1e-9), "strip ring z of the shell run and of this participant differ"
            for est in ("eq", "skin"):
                prof[f"shell_{real}_{est}"] = np.array(p[f"{est}_deg"], float)
        for kind in ("lin", "nonlin"):
            for dk in ("deck",):
                z, tw = bd_profile(bd["cases"][up][dk], kind)
                prof[f"BD_{kind}"] = np.interp(zr, z, tw)
        for nm, deg in prof.items():
            theta = np.deg2rad(deg)
            tw = c.twist_to_bem(prod, theta)
            res[nm] = c.bem_eval(prod, r_ref, tw)
            res[nm]["tip_twist_deg"] = float(deg[-1] if np.isfinite(deg[-1]) else np.nanmax(np.abs(deg)))
            res[nm]["rel_to_rigid_pp"] = {m: 100.0 * (res[nm][m] / rigid[m] - 1.0) for m in rigid}
        # differences vs the BeamDyn references, pp of the rigid value
        diffs = {}
        for nm in prof:
            if nm.startswith("shell"):
                diffs[nm] = {ref: {m: res[nm]["rel_to_rigid_pp"][m] - res[ref]["rel_to_rigid_pp"][m] for m in rigid} for ref in ("BD_lin", "BD_nonlin")}
        out[f"{pc:+g}"] = {"rigid": rigid, "results": res, "shell_minus_BD_pp": diffs, "ring_z": zr.tolist(), "profiles_deg": {k: v.tolist() for k, v in prof.items()}}
        print(f"== precone {pc:+g}: twist-only BEM, rel. to rigid [%] (torque / power / thrust), tip twist [deg]")
        for nm in prof:
            r = res[nm]["rel_to_rigid_pp"]
            print(f"  {nm:14s} {r['torque']:+7.3f} {r['power']:+7.3f} {r['thrust']:+7.3f}   tip {res[nm]['tip_twist_deg']:+.3f}")
        for nm, v in diffs.items():
            print(f"  {nm:14s} - BD_lin    {v['BD_lin']['torque']:+7.3f} {v['BD_lin']['power']:+7.3f} {v['BD_lin']['thrust']:+7.3f} pp | - BD_nonlin {v['BD_nonlin']['torque']:+7.3f} {v['BD_nonlin']['power']:+7.3f} {v['BD_nonlin']['thrust']:+7.3f} pp")
    Path(sys.argv[2]).write_text(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
