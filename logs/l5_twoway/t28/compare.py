"""L5 T28: S6 mesh band N20 (11780239) -> N30 (11781412) of the settled case with kg_use_deformed_coords false, 1e-6, structural velocity on, and the T23 quantities with their S5 verdicts at both meshes.

    scripts/aeroenv.sh python -I logs/l5_twoway/t28/compare.py [<dir with report.json and health.json>]   (repo root; default logs/l5_twoway/t28; writes table.md / table.json there)

Input: report.json of tools/l5tw_t5f_report.py (unchanged; labels n20 = 11780239, n30 = the T28 run), health.json of logs/l5_twoway/t22/health.py (same labels).
Band (S6, nothing is an input of a result): |q(N20) - q(N30)| / |q(N30)| <= 1 % for means, tip displacements and twists; |delta(N20) - delta(N30)| <= 0.2 pp for the flexible-minus-rigid deltas.
A difference within 20 % of its limit (0.8-1.2 %, 0.16-0.24 pp) is also flagged "near the limit" (same convention as logs/l5_twoway/t22/compare.py), never silently turned into PASS or FAIL.
Verdict columns are the tool's S5 verdicts (5 %), the reference the OpenFAST SONATA values it carries; these are the T23 rows. Also prints the check that the N20 and N30 rigid twins are the same numbers."""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
D = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "t28"
R = json.loads((D / "report.json").read_text())
H = json.loads((D / "health.json").read_text()) if (D / "health.json").exists() else {}
BAND, BAND_PP, MARGIN = 1.0, 0.2, 0.2
b, v = R["base"]["vs"], R["verdict"]

def status(diff, limit):
    if abs(abs(diff) - limit) <= MARGIN * limit:
        return "NEAR THE LIMIT"
    return "inside" if abs(diff) < limit else "OUTSIDE"

rows = []   # (name, kind, N20, N30, S5 verdict N20, S5 verdict N30, reference)
def add(name, kind, a, c, va="", vc="", ref=float("nan")):
    rows.append((name, kind, a, c, va, vc, ref))
for q, nm in (("power_MW", "power MW"), ("torque_MNm", "torque MN m"), ("thrust_MN", "thrust MN")):
    f20, f30 = b["n20"]["sonata"]["flex_vs_of_flex"][q], b["n30"]["sonata"]["flex_vs_of_flex"][q]
    add(f"{nm} (last-revolution mean)", "rel", f20["ours"], f30["ours"], f20["verdict"], f30["verdict"], f20["of"])
for q, nm in (("power_MW", "flex-rigid power % of rigid"), ("torque_MNm", "flex-rigid torque %"), ("thrust_MN", "flex-rigid thrust %")):
    d20, d30 = b["n20"]["sonata"]["delta_vs_of"][q], b["n30"]["sonata"]["delta_vs_of"][q]
    add(nm, "pp", d20["ours_pp"], d30["ours_pp"], d20["verdict"], d30["verdict"], d20["of_pp"])
for q, nm in (("tip_flap", "tip flap m, axis read z 117"), ("tip_edge", "tip edge m, axis read z 117 (BD frame, - toward LE)")):
    add(nm, "rel", v["n20"][q]["ours"], v["n30"][q]["ours"], v["n20"][q]["verdict"], v["n30"][q]["verdict"], v["n20"][q]["of"])
for q, nm in (("tip_flap_m", "tip flap m, tip node (csv)"), ("tip_edge_m", "tip edge m, tip node (csv, + toward LE)")):
    s20, s30 = b["n20"]["sonata"][q], b["n30"]["sonata"][q]
    add(nm, "rel", s20["ours"], s30["ours"], s20["verdict"], s30["verdict"], s20["of"])
for x in ("0.6", "0.8", "0.95"):
    for k, nm in ((f"twist_prod_{x}", f"twist {x} R deg, production read"), (f"twist_{x}", f"twist {x} R deg, rigid-slab read")):
        add(nm, "rel", v["n20"][k]["ours"], v["n30"][k]["ours"], v["n20"][k]["verdict"], v["n30"][k]["verdict"], v["n20"][k]["of"])

RD = {k: Path(R["base"]["runs"][k]["run_dir"]).name for k in ("n20", "n30")}   # the run directories the report was made from (names the runs in the output)
L = [f"# L5 T28: S6 band N20 ({RD['n20']}) vs N30 ({RD['n30']}); expected: kg_use_deformed_coords false, 1e-6, structural velocity on, 60 s", "",
     "Meshes: merged gmsh chord_divisions 20 (33091 coupling nodes) and 30 (70681), tip_cap True, web_min_thickness 0.001; ONE configuration otherwise (case diff in README). One run per mesh, one rigid twin (BEM-only, same numbers at both meshes).",
     "Means: per-window csv, last whole revolution; axis tip and rigid-slab twist: 4 snapshots 54/56/58/60 s; production twist: skin-weight strip read of the run. Band difference = (N20 - N30) / |N30| in %, pp for the deltas.", "",
     "| quantity | N20 | N30 | N20 - N30 | difference (% of |N30|, pp for deltas) | S6 band (1 % / 0.2 pp) | S5 verdict N20 / N30 | OpenFAST SONATA |", "|---|---|---|---|---|---|---|---|"]
out = []
for nm, kind, a, c, va, vc, ref in rows:
    d = a - c
    p = d if kind == "pp" else 100.0 * d / abs(c)
    st = status(p, BAND_PP if kind == "pp" else BAND)
    L.append(f"| {nm} | {a:+.5g} | {c:+.5g} | {d:+.5g} | {p:+.3f} {'pp' if kind == 'pp' else '%'} | {st} | {va} / {vc} | {ref:+.4f} |")
    out.append({"q": nm, "n20": a, "n30": c, "diff": d, "pct_or_pp": p, "kind": kind, "band": st, "verdict_n20": va, "verdict_n30": vc, "openfast": ref})
L += ["", "Verdicts are the tool's (S5, 5 %), nothing widened. 'NEAR THE LIMIT' = within 20 % of the S6 limit: one run per mesh cannot decide it.", ""]
n_out = [o["q"] for o in out if o["band"] == "OUTSIDE"]
n_near = [o["q"] for o in out if o["band"] == "NEAR THE LIMIT"]
L.append(f"Outside the band ({len(n_out)}): " + ("; ".join(n_out) or "none"))
L.append(f"Near the limit ({len(n_near)}): " + ("; ".join(n_near) or "none"))
chg = [o["q"] for o in out if o["verdict_n20"] != o["verdict_n30"]]
L.append("S5 verdict changed N20 -> N30: " + ("; ".join(chg) or "none"))
L += ["", "## Rigid twins (flex-rigid deltas use the same rigid numbers at both meshes?)", ""]
ra = json.loads((ROOT / "t23" / "rigid_cone_N20_t23.json").read_text())
rb = json.loads((ROOT / "t22" / "rigid_cone_N30_t22.json").read_text())
for k in ("thrust_N", "torque_Nm", "power_W"):
    L.append(f"- {k}: N20 twin {ra[k]!r}, N30 twin {rb[k]!r}, difference {ra[k] - rb[k]:+.3e}")
L.append(f"- nodes N20 {ra['nodes']}, N30 {rb['nodes']} (the BEM-only rigid record does not depend on them); r_m and twist_ref_deg identical: {ra['r_m'] == rb['r_m'] and ra['twist_ref_deg'] == rb['twist_ref_deg']}")
if H:
    L += ["", "## Health (logs/l5_twoway/t22/health.py)", "", "| | N20 | N30 |", "|---|---|---|"]
    for k in ("windows", "t_end", "nan_or_inf_cells", "maxU_growth_last5s_over_prev5s", "tip_flap_pk_pk_last_rev_m", "power_drift_last_vs_prev_rev", "thrust_drift_last_vs_prev_rev", "torque_drift_last_vs_prev_rev"):
        L.append(f"| {k} | {H['n20'][k]:.6g} | {H['n30'][k]:.6g} |")
L += ["", "K_G rebuilds (tool, solid.log): " + "; ".join(f"{lab} " + ", ".join(f"step {r['step']} def_ratio {r['def_ratio']:.3g}" for r in R['health'][lab]['kg_rebuilds']) for lab in ('n20', 'n30'))]
(D / "table.md").write_text("\n".join(L) + "\n")
(D / "table.json").write_text(json.dumps(out, indent=1))
print("\n".join(L))
