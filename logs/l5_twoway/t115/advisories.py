"""T115 (0): quantify the two advisories of the T113 verifier on the stored T113 products (N20 / N30 `t14` K and K_eff fields, F20 / F30 prisms).
(1) the 1/N factor of the read-axis correction: read-axis term with arclength=True minus the committed form, per variant and radius;
(2) the 0.95 R radius 'at eta 0.9608 with the 0.95 prism held constant': the tool's own eta of 0.95 R, and, as a HYPOTHETICAL size, the A_K change if the integral ended at eta 0.9608 with the 0.95 prism held constant
    (what np.interp does) instead of continued linearly from the 0.90 / 0.95 stations (log-linear GJ)."""
import json
import math
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t112 as T  # noqa: E402
import l5tw_t113_read as R  # noqa: E402

res = json.loads((REPO / "logs/l5_twoway/t113/result.json").read_text())
axis = T.yaml_axis()
print("(1) read-axis term, arclength - committed form [deg] (N20 t14 / N30 t14, K and K_eff; own fields):")
for op in ("K", "Keff"):
    for v, n in (("N20_t14", 20), ("N30_t14", 30)):
        js = json.loads((REPO / f"logs/l5_twoway/t113/shell_N{n}_{op}_t14.json").read_text())
        ar = dict(np.load(REPO / f"logs/l5_twoway/t113/fields/N{n}_{op}_t14.npz"))
        sl = T.edge_slopes_from_arrays(ar["X"][ar["sup"]], ar["u"][ar["sup"], :3])
        row = []
        for f in T.RADII_READ:
            new, _ = R._read_axis_term(sl, js["ref_r"], js["box_strip_deg"], axis, f, True)
            old, _ = R._read_axis_term(sl, js["ref_r"], js["box_strip_deg"], axis, f, False)
            row.append(f"{f} R: {new - old:+.5f} (term {old:+.4f}, {100 * (new - old) / old:+.2f} %)")
        print(f"  {op:4s} {v}: " + "; ".join(row))
print()
print(f"(2) eta of 0.95 R in the tool: {T.eta_of_frac(0.95):.5f}; stations {T.stations_for(T.eta_of_frac(0.95), etas=R.ETAS)[-2:]} (last station 0.95: the integral ends inside [0.90, 0.95])")
frac = (0.9608 * T.L_BLADE + T.HUB) / T.R_ROTOR
print(f"    hypothetical radius at eta 0.9608: r/R = {frac:.5f}, beyond the last station 0.95 by {(0.9608 - 0.95) * T.L_BLADE:.2f} m")
pr = R.load_prism_set(REPO / "logs/l5_twoway/t113")
for n, fam in ((20, "F20"), (30, "F30")):
    base = {e: {"c_sc": pr[e][fam]["c_sc"], "h_sc": pr[e][fam]["h_sc"], "GJ": pr[e][fam]["GJ"]} for e in pr if fam in pr[e]}
    held = dict(base)
    held[0.9608] = dict(base[0.95])
    ext = dict(base)
    t = (0.9608 - 0.90) / (0.95 - 0.90)
    ext[0.9608] = {"c_sc": base[0.90]["c_sc"] + t * (base[0.95]["c_sc"] - base[0.90]["c_sc"]), "h_sc": base[0.90]["h_sc"] + t * (base[0.95]["h_sc"] - base[0.90]["h_sc"]),
                   "GJ": math.exp(math.log(base[0.90]["GJ"]) + t * (math.log(base[0.95]["GJ"]) - math.log(base[0.90]["GJ"])))}
    js = json.loads((REPO / f"logs/l5_twoway/t113/shell_N{n}_K_t14.json").read_text())
    ar = dict(np.load(REPO / f"logs/l5_twoway/t113/fields/N{n}_K_t14.npz"))
    Xb, Fb = R._blade(ar["X"], ar["F"])
    etas = [e for e in R.ETAS if e <= 0.95] + [0.9608]
    a_h = T.a_k_at_radius(frac, js["ref_r"], js["box_strip_deg"], Xb, Fb, held, axis, etas=etas)
    a_e = T.a_k_at_radius(frac, js["ref_r"], js["box_strip_deg"], Xb, Fb, ext, axis, etas=etas)
    print(f"    N{n} t14 K: A_K(held) {a_h['A_K']:+.5f}, A_K(extrapolated) {a_e['A_K']:+.5f}, difference {a_h['A_K'] - a_e['A_K']:+.5f} deg; stations {a_h['stations'][-3:]}")
