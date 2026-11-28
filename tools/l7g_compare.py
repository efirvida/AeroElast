"""T62 (S40): the coned / straight shell before (L100, ``logs/l3v2/p7d/rated.json``) and after the local-tangent load frame.

Usage: ``python tools/l7g_compare.py <after.json> [<before.json>]``; prints the deltas and the shell vs BeamDyn (L95)
rows, plain text, read-only.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def main():
    after = json.loads(Path(sys.argv[1]).read_text())
    before = json.loads(Path(sys.argv[2] if len(sys.argv) > 2 else REPO / "logs/l3v2/p7d/rated.json").read_text())
    print(f"after rev {after['revision']} job {after['jobid']};  before rev {before['revision']} job {before['jobid']}")
    for name in ("straight", "coned"):
        a, b = after["variants"][name], before["variants"][name]
        print(f"\n[{name}] aero resultant after {[round(x, 1) for x in a['aero_resultant_N']]} before {[round(x, 1) for x in b['aero_resultant_N']]} N")
        for key in ("centrifugal_root_flap_Nm", "aero_root_flap_Nm", "total_root_flap_MNm"):
            print(f"  {key:28s} {b[key]:.6g} -> {a[key]:.6g}  ({a[key] / b[key] - 1:+.3%})")
        for case in ("aero", "total"):
            for key in ("tip_flap_blade_m", "tip_edge_x_m", "tip_twist_mesh_deg"):
                x, y = b[case][key], a[case][key]
                print(f"  {case:5s} {key:20s} {x:+.4f} -> {y:+.4f}  (delta {y - x:+.4f})")
        for case in ("rigid", "deformed"):
            for m in ("thrust", "torque", "power"):
                x, y = b["total"]["cases"][case][m], a["total"]["cases"][case][m]
                print(f"  total BEM {case:8s} {m:7s} {x:.5g} -> {y:.5g} ({y / x - 1:+.3%})")
        for m in ("thrust", "torque"):
            print(f"  total deformed/rigid {m}: before {b['total']['cases_rel_to_rigid']['deformed'][m]:+.3%} after {a['total']['cases_rel_to_rigid']['deformed'][m]:+.3%}")
    bd = after["beamdyn_L95"]["up+4 (precone -4)"]
    c = after["variants"]["coned"]["total"]
    c0 = before["variants"]["coned"]["total"]
    print("\ncone shell (total) vs BeamDyn precone -4 (L95 loads of the OLD frame):")
    for sk, bk in (("tip_flap_blade_m", "tip_flap_m"), ("tip_twist_mesh_deg", "tip_twist_deg")):
        print(f"  {sk}: shell before {c0[sk]:.4f} after {c[sk]:.4f}; BeamDyn {bd[bk]:.4f}; shell/BD -1 before {c0[sk] / bd[bk] - 1:+.3%} after {c[sk] / bd[bk] - 1:+.3%}")
    rb = after["beamdyn_L95"]["root_flap_MNm"]["up+4"]
    print(f"  total root flap MN m: shell before {before['variants']['coned']['total_root_flap_MNm']:.3f} after {after['variants']['coned']['total_root_flap_MNm']:.3f}; BeamDyn {rb:.3f}")


if __name__ == "__main__":
    main()
