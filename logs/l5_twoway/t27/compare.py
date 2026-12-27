"""L5 T27: twist-feedback-0 run (11781411) minus the reference run 11780239 (same mesh N20, snapshot, K_G key false, 1e-6, structural velocity on, same rigid twin).

    scripts/aeroenv.sh python -I logs/l5_twoway/t27/compare.py [<dir with report.json and health.json>]   (repo root; default logs/l5_twoway/t27; writes sensitivity.md / sensitivity.json there)

Reads report.json of tools/l5tw_t5f_report.py (unchanged) for both runs, the reference one being logs/l5_twoway/t24/tight60_false_report.json.
Convention (as logs/l5_twoway/t24/tight60_compare.py): difference = run MINUS reference; % = of |reference|; pp for the flexible-minus-rigid deltas.
The difference of the integral means and of the deltas is the torque / power / thrust sensitivity of the elastic twist fed to the BEM (twist_feedback_scale 1 -> 0: only the elastic
part of the twist is multiplied, T19). It is a sensitivity, not a verdict; verdicts (S5, 5 %) are the tool's and nothing is widened."""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
D = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "t27"
R = json.loads((D / "report.json").read_text())
F = json.loads((ROOT / "t24" / "tight60_false_report.json").read_text())
H = json.loads((D / "health.json").read_text()) if (D / "health.json").exists() else {}

def sec(d):
    return d["base"]["vs"]["n20"]["sonata"], d["verdict"]["n20"], d["base"]["runs"]["n20"]

def rows(d):
    s, v, b = sec(d)
    out = []
    for q, nm in (("power_MW", "power MW (last rev mean)"), ("torque_MNm", "torque MN m (last rev mean)"), ("thrust_MN", "thrust MN (last rev mean)")):
        out.append((nm, b[q], "rel", s["flex_vs_of_flex"][q]["of"]))
    for q, nm in (("power_MW", "flex-rigid power % of rigid"), ("torque_MNm", "flex-rigid torque %"), ("thrust_MN", "flex-rigid thrust %")):
        out.append((nm, s["delta_vs_of"][q]["ours_pp"], "pp", s["delta_vs_of"][q]["of_pp"]))
    for q, nm in (("tip_flap", "tip flap m, axis read z 117"), ("tip_edge", "tip edge m, axis read z 117 (BD frame, - = toward LE)")):
        out.append((nm, v[q]["ours"], "rel", v[q]["of"]))
    for q, nm in (("tip_flap_m", "tip flap m, tip node (csv, mesh Y)"), ("tip_edge_m", "tip edge m, tip node (csv, mesh X, + = toward LE)")):
        out.append((nm, s[q]["ours"], "rel", s[q]["of"]))
    for x in ("0.6", "0.8", "0.95"):
        out.append((f"twist {x} R production deg", v[f"twist_prod_{x}"]["ours"], "rel", v[f"twist_prod_{x}"]["of"]))
        out.append((f"twist {x} R rigid-slab deg", v[f"twist_{x}"]["ours"], "rel", v[f"twist_{x}"]["of"]))
    ls = b["twist"]["last_strip"]
    out.append(("tip strip (r 120.97) production elastic twist deg", ls, "rel", float("nan")))
    return out

A, B = rows(R), rows(F)
L = ["# L5 T27: twist feedback 0 (11781411) minus reference (11780239)", "",
     "Mesh of every number: merged gmsh N20 (the coupling mesh and shell of the reference; see README), same snapshot, K_G key false, 1e-6, structural velocity on, one rigid twin (`logs/l5_twoway/t23/rigid_cone_N20_t23.json`).",
     "Single change: `bem.twist_feedback_scale` 1 -> 0 (only the elastic section rotation fed to the BEM is scaled). Difference = run MINUS reference; % of |reference|, pp for the deltas.", "",
     "| quantity | run (scale 0) | reference (scale 1) | run - reference | % of ref (pp for deltas) | OpenFAST SONATA |", "|---|---|---|---|---|---|"]
res = []
for (nm, a, kind, of), (_, b, _, _) in zip(A, B):
    d = a - b
    p = d if kind == "pp" else (100.0 * d / abs(b) if b else float("nan"))
    L.append(f"| {nm} | {a:+.5f} | {b:+.5f} | {d:+.5f} | {p:+.3f} {'pp' if kind == 'pp' else '%'} | {of:+.4f} |")
    res.append({"q": nm, "run": a, "ref": b, "diff": d, "pct_or_pp": p, "kind": kind, "openfast": of})
sa, sb = sec(R)[0], sec(F)[0]
L += ["", "## Reading of the sensitivity (the numbers above, nothing else)", ""]
for q, nm in (("power_MW", "power"), ("torque_MNm", "torque"), ("thrust_MN", "thrust")):
    a, b, o = sa["delta_vs_of"][q]["ours_pp"], sb["delta_vs_of"][q]["ours_pp"], sa["delta_vs_of"][q]["of_pp"]
    L.append(f"- flex-rigid {nm}: reference {b:+.3f} %, scale 0 {a:+.3f} %, OpenFAST SONATA {o:+.3f} %; the twist feedback accounts for {b - a:+.3f} pp of the reference delta ({100 * (b - a) / b:.1f} % of it); "
             f"gap to OpenFAST: reference {b - o:+.3f} pp, scale 0 {a - o:+.3f} pp.")
L.append("- Verdicts (S5 5 %, tool's): " + "; ".join(f"{q} {R['base']['vs']['n20']['sonata']['delta_vs_of'][q]['verdict']} (ref {F['base']['vs']['n20']['sonata']['delta_vs_of'][q]['verdict']})" for q in ("power_MW", "torque_MNm", "thrust_MN")) + " for the flex-rigid deltas.")
if H:
    L += ["", "## Health (logs/l5_twoway/t24/health.py)", "", "| | run (scale 0) | reference |", "|---|---|---|"]
    for k in ("windows", "t_end", "nan_or_inf_cells", "maxU_growth_last5s_over_prev5s", "tip_flap_pk_pk_last_rev_m", "power_drift_last_vs_prev_rev", "thrust_drift_last_vs_prev_rev", "torque_drift_last_vs_prev_rev"):
        L.append(f"| {k} | {H['run'][k]:.6g} | {H['ref'][k]:.6g} |")
(D / "sensitivity.md").write_text("\n".join(L) + "\n")
(D / "sensitivity.json").write_text(json.dumps(res, indent=1))
print("\n".join(L))
