"""T67 / S47 (2): converged BeamDyn (trapezoid order 32 refine 32, ``bd_main_o32.json``) tip and z >= 90 profile of twist, flap, edge: linear total (noload + 100 (x0.01 - noload)) and
nonlinear total (loads x1), deck 6x6, up 0 and up 4 (blade-frame rows); plus the defect-corrected linear twist (closed-form omega-0 exact minus BeamDyn omega-0 aero twist added).
    python tools/l7l_bdprofile.py <logs dir> <out.txt>
"""
import json
import sys
from pathlib import Path

import numpy as np

d = Path(sys.argv[1])
lines = []
for fn in ("bd_main_o32.json", "bd_main_o24.json", "bd_main_o40.json"):
    b = json.loads((d / fn).read_text())
    lines.append(f"== {fn} disc {b['disc']}")
    for up in ("up+0", "up+4"):
        c = b["cases"][up]["deck"]
        z = np.array(c["rot"]["z_qp"])
        for kind in ("lin", "nonlin"):
            row = {}
            for k, key in (("flap", "flap_qp"), ("edge", "edge_qp"), ("twist", "twist_qp_deg")):
                n0, r = np.array(c["noload"][key]), np.array(c["rot"][key])
                v = n0 + 100 * (r - n0) if kind == "lin" else np.array(c["x1"][key])
                row[k] = v
            zz = [90.0, 100.0, 110.0, float(z[-1])]
            lines.append(f"  {up} {kind:6s} z " + " ".join(f"{x:8.2f}" for x in zz))
            for k in ("flap", "edge", "twist"):
                lines.append(f"      {k:5s}   " + " ".join(f"{np.interp(x, z, row[k]):8.4f}" for x in zz))
            lines.append(f"      tip (TipTD/TipRD channels) flap {c['rot']['tip_flap_m'] if kind == 'lin' else c['x1']['tip_flap_m']:.4f} (lin: see partition.out)")
Path(sys.argv[2]).write_text("\n".join(lines) + "\n")
print("\n".join(lines[:30]))
