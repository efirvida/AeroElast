"""T71 / S48 (3): rated thrust / torque / power of the production BEM (twist-only feedback, radius = reference, as ``tools/l7l_bemtwist.py`` T67) for the elastic twist profile of
the shell (T67 ``shell_p0.json``, N20, wall-flow / min-norm, equal / skin reads) and of BeamDyn (T70 harness, order 32 refine 32, precone 0) with the deck, the SONATA full 6x6 and the
SONATA-without-adhesive 6x6: the worth, in the BEM rated quantities, of the C difference (SONATA yaml vs deck) and of the remaining shell - BD(SONATA) difference.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l7n_bemtwist.py <out.json>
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
    from aeroelast.cli.run_bem_fsi import _build_mesh

    P = Path(__file__).resolve().parents[1] / "logs/l3v2/p7n71"
    bd = json.loads((P / "bd_main.json").read_text())
    bd["cases"]["up+0"].update(json.loads((P / "bd_main_noadh.json").read_text())["cases"]["up+0"])
    out = {}
    for pc, fn, up in ((0.0, "shell_p0.json", "up+0"),):
        sh = json.loads((Path(__file__).resolve().parents[1] / "logs/l3v2/p7l67" / fn).read_text())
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
            for dk in ("deck", "son_full", "noadh_full"):
                if kind == "nonlin" and "x1" not in bd["cases"][up][dk]:
                    continue
                z, tw = bd_profile(bd["cases"][up][dk], kind)
                prof[f"BD_{dk}_{kind}"] = np.interp(zr, z, tw)
        for nm, deg in prof.items():
            theta = np.deg2rad(deg)
            tw = c.twist_to_bem(prod, theta)
            res[nm] = c.bem_eval(prod, r_ref, tw)
            res[nm]["tip_twist_deg"] = float(deg[-1] if np.isfinite(deg[-1]) else np.nanmax(np.abs(deg)))
            res[nm]["rel_to_rigid_pp"] = {m: 100.0 * (res[nm][m] / rigid[m] - 1.0) for m in rigid}
        # differences vs the BeamDyn references, pp of the rigid value
        diffs = {}
        refs = [k for k in prof if k.startswith("BD_") and k.endswith("_lin")]
        for nm in prof:
            if nm.startswith("shell"):
                diffs[nm] = {ref: {m: res[nm]["rel_to_rigid_pp"][m] - res[ref]["rel_to_rigid_pp"][m] for m in rigid} for ref in refs}
        out[f"{pc:+g}"] = {"rigid": rigid, "results": res, "shell_minus_BD_pp": diffs, "ring_z": zr.tolist(), "profiles_deg": {k: v.tolist() for k, v in prof.items()}}
        print(f"== precone {pc:+g}: twist-only BEM, rel. to rigid [%] (torque / power / thrust), last-ring twist [deg]")
        for nm in prof:
            r = res[nm]["rel_to_rigid_pp"]
            print(f"  {nm:22s} {r['torque']:+7.3f} {r['power']:+7.3f} {r['thrust']:+7.3f}   tip {res[nm]['tip_twist_deg']:+.3f}")
        for nm, v in diffs.items():
            print(f"  {nm:22s} minus " + " | ".join(f"{ref} {v[ref]['torque']:+6.2f} {v[ref]['thrust']:+6.2f}" for ref in refs) + "  (pp torque=power, thrust)")
    Path(sys.argv[1]).write_text(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
