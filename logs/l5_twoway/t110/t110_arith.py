"""One-off arithmetic of T110 RESULT.md (stdlib; stored products of logs/l5_twoway/t110 and the T104 numbers quoted in its README); prints what RESULT quotes."""
import json
from pathlib import Path

d = Path(__file__).resolve().parent
rep = json.loads((d / "report.json").read_text())
modal = json.loads((d / "modal.json").read_text())
c = rep["cases"]
print("== M, A, B per case and row (placement)")
for row in ("Z5", "Z6", "Z8", "Z9b"):
    for name in ("s2_g_lc", "s0_g_lc", "s0r_g_lc", "deck_g_lc"):
        e = c[name]["rows"][row]
        print(f"{row:4s} {name:10s} M {e['M']:+.4f}  A {e['A']:+.4f}  B {e['B']:+.4f}  {e['placement']}")
print("== spread of M over the four tables (max - min)")
for row in ("Z5", "Z6", "Z7", "Z8", "Z9b"):
    v = [c[n]["rows"][row]["M"] for n in ("s2_g_lc", "s0_g_lc", "s0r_g_lc", "deck_g_lc")]
    print(f"{row}: {max(v) - min(v):.4f}  (rho {rep['rows'][row]['rho']}; G {c['deck_g_lc']['rows'][row]['G']:+.4f})")
print("== prediction against measurement (deck_g_lc)")
for row in ("Z5", "Z6", "Z7", "Z8", "Z9b"):
    p, m = rep["prediction"][row], c["deck_g_lc"]["rows"][row]["M"]
    print(f"{row}: predicted {p:+.4f} measured {m:+.4f} diff {m - p:+.4f}")
print("== glue step: change of M against DT 0.010 (deck pair)")
for row in ("Z5", "Z6", "Z8", "Z9b"):
    b = c["deck_g_lc"]["rows"][row]["M"]
    print(row, [f"DT {c[n]['dt']}: {c[n]['rows'][row]['M'] - b:+.4f}" for n in ("deck_g_lc_d015", "deck_g_lc_d020")])
print("== Z8 structure factors (OpenFAST, same scheme: loose, gravity on): deck / table edge")
e = {n: c[n]["rows"]["Z8"]["M"] for n in ("s2_g_lc", "s0_g_lc", "s0r_g_lc", "deck_g_lc")}
for t in ("s2_g_lc", "s0_g_lc", "s0r_g_lc"):
    print(f"deck/{t}: {e['deck_g_lc'] / e[t]:.4f}")
loads = -1.3059  # T38 4.3 / T104 section 6: our shell under Zhou's digitised loads, edge [m] (digitised input, +-0.06 m)
for t in ("s0r_g_lc", "s0_g_lc", "s2_g_lc"):
    f = e["deck_g_lc"] / e[t]
    print(f"  [D, conditional, digitised input] loads share x deck/{t}: ours' {loads * f:+.4f}, residual to Zhou {loads * f + 1.22:+.4f} m ({abs(loads * f + 1.22) / 0.05:.2f} rho)")
print("== modal: worst |Zhou/table - 1| of 1T over the eight cases and the torsion bound on a 3.4 deg tip twist [D]")
worst = max(modal["cases"].items(), key=lambda kv: abs(kv[1]["zhou_over_table_minus_1_pct"]["1T"]))
r = worst[1]["zhou_over_table_minus_1_pct"]["1T"]
f = 1 + r / 100
print(f"{worst[0]}: 1T {r:+.2f} % -> |3.4 (1/r^2 - 1)| = {abs(3.4 * (1 / f**2 - 1)):.3f} deg (rho 0.17)")
print("== Zhou rounding flags (T104 arithmetic section 3): thrust delta +-0.369 pp, power delta +-0.059 pp")
for n in ("deck_g_lc", "s2_g_lc"):
    print(n, "Z5 |B| =", round(abs(c[n]["rows"]["Z5"]["B"]), 4), "inside 0.369:", abs(c[n]["rows"]["Z5"]["B"]) <= 0.369, "| Z6 |B| =", round(abs(c[n]["rows"]["Z6"]["B"]), 4), "beyond 0.059:", abs(c[n]["rows"]["Z6"]["B"]) > 0.059)
print("== modal counts", {k: v["n_within_1pct"] for k, v in modal["cases"].items()}, modal["identity"])
