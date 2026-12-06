"""L5 two-way T14: one-parameter closure of the shear-state part -- BeamDyn with the shear-twist couplings K16, K26 scaled to the shell's effective elastic-axis offset.

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python tools/l5tw_t14_closure.py --run logs/l5_twoway/t14/run_n20.json --means <nNN_means.npz> \
        --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat --work <dir outside the repo> --out logs/l5_twoway/t14/closure_n20.json

``f = (P_shell - P_BD(K16 = K26 = 0)) / (P_BD - P_BD(K16 = K26 = 0))`` from the run JSON (slab read at r/R 0.6; P = bend-state + shear-state twist, the pair the 6x6 couplings and
the prebend geometry share): the fraction of SONATA's shear-twist coupling the shell shows.  The shear state alone is not used: the shell's bend and shear states each carry a
mesh-dependent root-region twist that cancels in the pair (N20 -> N30: bend -0.075, shear +0.077 deg, pair +0.002).  BeamDyn is then run with K16, K26 scaled by f, alone and with K66 replaced by the shell GJ profile of the run, under the same loads as the run
(the strips of the means file, BeamDyn stage only: its strips are binned from the coupling nodes, so its full-load numbers differ from the run's by < 1e-3 deg, printed).
Question: does the one parameter close the load-induced twist at 0.6 R to the shell's?  No shell solve, no mesh.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5d_core as C  # noqa: E402
import l5tw_t14_core as K14  # noqa: E402

CONE = -4.0
HUB = K14.R_HUB
RR = "0.6"


def effective_factor(run: dict, read: str = "slab", rr: str = RR) -> dict:
    """The fraction of SONATA's K16/K26 effect the shell's bend + shear states show, with its inputs."""
    sh = run["shell"]["groups"]
    bd = run["bd"]["groups"]
    gv = run["bd"]["group_variants"]
    p_shell = sh["bend"][read][rr] + sh["shear"][read][rr]
    p_bd = bd["bend"]["inc"][rr] + bd["shear"]["inc"][rr]
    p_nst = gv["no_shear_twist/bend"]["inc"][rr] + gv["no_shear_twist/shear"]["inc"][rr]
    if abs(p_bd - p_nst) < 1e-9:
        raise ValueError("the bend + shear states have no K16/K26 effect to scale")
    return {"f": (p_shell - p_nst) / (p_bd - p_nst), "shell_bend_plus_shear": p_shell, "bd_bend_plus_shear": p_bd, "bd_bend_plus_shear_no_k16_k26": p_nst}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--means", type=Path, required=True)
    ap.add_argument("--sonata", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)

    import l5_oneway_bd_parity as bp
    import l5tw_t2_run as T2
    import l5tw_t5d_cross as X5
    import l7c_cone_beamdyn as L7C
    import twist_p1 as tp

    run = json.loads(a.run.read_text())
    ef = effective_factor(run)
    mz = np.load(a.means)
    Xb = C.to_blade_frame_points(mz["X"], CONE, (0.0, 0.0, -HUB))
    fb = C.to_blade_frame_vectors(mz["F"], CONE)
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    rows, *_ = bp.bin_rows(Xb, fb, kp_bd)
    text = a.sonata.read_text()
    gj = run["gj"]
    fac = np.array(gj["factor"])
    zk = np.array(gj["z"])
    variants = {"full": text,
                "k16k26_scaled": K14.modify_blade(text, K14.scale_shear_twist(ef["f"])),
                "k16k26_scaled+k66_shell": K14.modify_blade(K14.modify_blade(text, K14.scale_shear_twist(ef["f"])), K14.scale_torsion(zk, zk, fac)),
                "k66_shell": K14.modify_blade(text, K14.scale_torsion(zk, zk, fac)),
                "no_k16k26": K14.modify_blade(text, K14.zero_shear_twist)}
    a.work.mkdir(parents=True, exist_ok=True)
    out = {"factor": ef, "variants": {}}
    for name, txt in variants.items():
        base = X5.bd_run(bp, tp, L7C, T2, a.work, f"c_{name}_noload", 4.0, None, txt)
        r = rows.copy()
        r[:, 1:] *= 0.01
        tot = X5.bd_total(base, X5.bd_run(bp, tp, L7C, T2, a.work, f"c_{name}_x0.01", 4.0, L7C.rows_to_driver(r, 4.0), txt), 0.01)
        inc = tot["twist_deg"] - base["twist_deg"]
        out["variants"][name] = {"inc": K14.at_fracs(tot["z"], inc, (0.4, 0.6, 0.8)), "base": K14.at_fracs(base["z"], base["twist_deg"], (0.6,)), "total": K14.at_fracs(tot["z"], tot["twist_deg"], (0.6,))}
    sh = run["shell"]
    shell_inc = sum(sh["groups"][g]["slab"][RR] for g in ("torque", "bend", "shear", "intro"))
    out["shell"] = {"inc_slab": shell_inc, "base_slab": sh["base"]["slab"][RR], "total_slab": sh["base"]["slab"][RR] + shell_inc}
    out["run_json_full_inc"] = run["bd"]["variants"]["full"]["inc"][RR]
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=1) + "\n")
    print(f"f = {ef['f']:.3f}; shell total {out['shell']['total_slab']:+.4f}; run JSON BD full inc {out['run_json_full_inc']:+.4f} vs here {out['variants']['full']['inc'][RR]:+.4f}")
    for k, v in out["variants"].items():
        print(f"  BD {k:26s} inc 0.6R {v['inc'][RR]:+.4f}  total {v['total'][RR]:+.4f}  (shell inc {shell_inc:+.4f}, total {out['shell']['total_slab']:+.4f})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
