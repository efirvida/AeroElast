"""L5 T34: HEAD reproduction of run 11780239 (N20, kg_use_deformed_coords false, 1e-6, structural velocity on, 60 s).

    scripts/aeroenv.sh python -I logs/l5_twoway/t34/compare.py <OUTDIR with report.json (+ health.json)> [<reference report.json>]
    (repo root; default reference logs/l5_twoway/t24/tight60_false_report.json = run 11780239; writes table.md / table.json into OUTDIR)

Both reports come from tools/l5tw_t5f_report.py (unchanged since f63cf1e1) with ONE run each (label n20), the same rigid twin (logs/l5_twoway/t23/rigid_cone_N20_t23.json, BEM-only).
ACCEPTANCE, fixed before the HEAD run exists (README "Acceptance"): d = (HEAD - reference) / |reference| for means, tips and twists, d in pp for the flexible-minus-rigid deltas.
  IDENTICAL   |d| <= 1e-4 (0.01 pp): same number within solver tolerance (settled run-to-run floor 4e-5, L71; key-false pair 0 / 1e-4, L73)
  SCATTER     1e-4 < |d| <= 1e-3 (0.01 < |d| <= 0.1 pp): inside the start-up scatter of two runs of one case (L71, L73), reported, not PASS
  DIFFERENT   |d| > 1e-3 (0.1 pp): a difference to be named with the commit that explains it
The S5 verdicts (5 %) of the tool are printed for both runs; a verdict that changes is DIFFERENT whatever d is.
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
D = Path(sys.argv[1])
REFREP = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "t24" / "tight60_false_report.json"
H = json.loads((D / "report.json").read_text())
R = json.loads(REFREP.read_text())
A_REL, B_REL, A_PP, B_PP = 1e-4, 1e-3, 0.01, 0.1


def status(d, kind):
    a, b = (A_PP, B_PP) if kind == "pp" else (A_REL, B_REL)
    return "IDENTICAL" if abs(d) <= a else ("SCATTER" if abs(d) <= b else "DIFFERENT")


def rows_of(rep):
    b, v = rep["base"]["vs"]["n20"]["sonata"], rep["verdict"]["n20"]
    out = []   # (name, kind, value, S5 verdict)
    for q, nm in (("power_MW", "power MW (last-revolution mean)"), ("torque_MNm", "torque MN m"), ("thrust_MN", "thrust MN")):
        out.append((nm, "rel", b["flex_vs_of_flex"][q]["ours"], b["flex_vs_of_flex"][q]["verdict"]))
    for q, nm in (("power_MW", "flex-rigid power % of rigid"), ("torque_MNm", "flex-rigid torque %"), ("thrust_MN", "flex-rigid thrust %")):
        out.append((nm, "pp", b["delta_vs_of"][q]["ours_pp"], b["delta_vs_of"][q]["verdict"]))
    for q, nm in (("tip_flap", "tip flap m, axis read z 117"), ("tip_edge", "tip edge m, axis read z 117")):
        out.append((nm, "rel", v[q]["ours"], v[q]["verdict"]))
    for q, nm in (("tip_flap_m", "tip flap m, tip node (csv)"), ("tip_edge_m", "tip edge m, tip node (csv)")):
        out.append((nm, "rel", b[q]["ours"], b[q]["verdict"]))
    for x in ("0.6", "0.8", "0.95"):
        for k, nm in ((f"twist_prod_{x}", f"twist {x} R deg, production read"), (f"twist_{x}", f"twist {x} R deg, rigid-slab read")):
            out.append((nm, "rel", v[k]["ours"], v[k]["verdict"]))
    return out


rh, rr = rows_of(H), rows_of(R)
RD = {"ref": Path(R["base"]["runs"]["n20"]["run_dir"]).name, "head": Path(H["base"]["runs"]["n20"]["run_dir"]).name}
L = [f"# L5 T34: HEAD reproduction {RD['head']} vs reference {RD['ref']} (N20, kg false, 1e-6, structural velocity on, 60 s)", "",
     "Same rigid twin in both (thrust / torque / power of the BEM-only rigid record: "
     f"{H['base']['runs']['n20']['rigid_record']['thrust_N']!r} / {H['base']['runs']['n20']['rigid_record']['torque_Nm']!r} / {H['base']['runs']['n20']['rigid_record']['power_W']!r}; "
     f"reference record equal: {H['base']['runs']['n20']['rigid_record'] == R['base']['runs']['n20']['rigid_record']}).",
     "d = (HEAD - reference) / |reference| in % (pp for the flexible-minus-rigid deltas). IDENTICAL <= 1e-4 (0.01 pp), SCATTER <= 1e-3 (0.1 pp), DIFFERENT above; see the docstring.", "",
     "| quantity | reference | HEAD | HEAD - reference | d | class | S5 verdict ref / HEAD |", "|---|---|---|---|---|---|---|"]
out = []
for (nm, kind, a, va), (_, _, c, vc) in zip(rr, rh):
    diff = c - a
    d = diff if kind == "pp" else 100.0 * diff / abs(a)
    st = "DIFFERENT" if va != vc else status(d / 100.0 if kind == "rel" else d, kind)
    L.append(f"| {nm} | {a:+.8g} | {c:+.8g} | {diff:+.3e} | {d:+.3e} {'pp' if kind == 'pp' else '%'} | {st} | {va} / {vc} |")
    out.append({"q": nm, "ref": a, "head": c, "diff": diff, "d": d, "kind": kind, "class": st, "verdict_ref": va, "verdict_head": vc})
cls = {k: [o["q"] for o in out if o["class"] == k] for k in ("IDENTICAL", "SCATTER", "DIFFERENT")}
L += ["", f"IDENTICAL {len(cls['IDENTICAL'])} / SCATTER {len(cls['SCATTER'])} / DIFFERENT {len(cls['DIFFERENT'])} of {len(out)} quantities"]
for k in ("SCATTER", "DIFFERENT"):
    L.append(f"{k}: " + ("; ".join(cls[k]) or "none"))

# per-window agreement of the two bem_report.csv (windows common to both runs)
def bem(p):
    import csv
    with open(Path(p) / "bem_fsi_results" / "bem_report.csv") as f:
        r = csv.reader(f); h = next(r); rows = [q for q in r if len(q) == len(h)]
    a = np.array([[float(x) for x in q] for q in rows]).reshape(-1, len(h))
    return {c: a[:, i] for i, c in enumerate(h)}

try:
    a, c = bem(R["base"]["runs"]["n20"]["run_dir"]), bem(H["base"]["runs"]["n20"]["run_dir"])
    m = min(len(a["Time [s]"]), len(c["Time [s]"]))
    L += ["", f"## Per-window agreement (bem_report.csv, {m} common windows; relative difference HEAD vs reference)", "",
          "| column | windows bit-identical | first differing window | max abs rel | max abs rel over windows 5001-6000 | last window |", "|---|---|---|---|---|---|"]
    for k in ("Tip Disp Y [m]", "Tip Disp X [m]", "Thrust [N]", "Torque [N.m]", "Power [W]"):
        x, y = c[k][:m], a[k][:m]
        rel = (x - y) / np.abs(y)
        same = x == y
        first = int(np.argmax(~same)) + 1 if (~same).any() else None
        L.append(f"| {k} | {int(same.sum())} / {m} | {first} | {np.abs(rel).max():.3e} | {np.abs(rel[4999:]).max() if m > 5000 else float('nan'):.3e} | {rel[-1]:+.3e} |")
except Exception as e:   # the run dir may be unreadable on a login node: the table above stands without it
    L += ["", f"(per-window comparison not made: {type(e).__name__}: {e})"]

# health, same tool on both runs (logs/l5_twoway/t22/health.py labels ref / head)
hp = D / "health.json"
if hp.exists():
    HJ = json.loads(hp.read_text())
    L += ["", "## Health (logs/l5_twoway/t22/health.py, labels ref / head)", "", "| | reference | HEAD |", "|---|---|---|"]
    for k in ("windows", "t_end", "nan_or_inf_cells", "maxU_growth_last5s_over_prev5s", "tip_flap_pk_pk_last_rev_m", "power_drift_last_vs_prev_rev", "thrust_drift_last_vs_prev_rev", "torque_drift_last_vs_prev_rev"):
        L.append(f"| {k} | {HJ['ref'][k]:.6g} | {HJ['head'][k]:.6g} |")
L += ["", "K_G rebuilds (tool, solid.log): reference " + ", ".join(f"step {r['step']} def_ratio {r['def_ratio']:.3g}" for r in R["health"]["n20"]["kg_rebuilds"])
      + "; HEAD " + ", ".join(f"step {r['step']} def_ratio {r['def_ratio']:.3g}" for r in H["health"]["n20"]["kg_rebuilds"])]
L += ["", "Iterations / cost / early windows: read_t34_main-<job>.out (health_early.py, cost.py, analyze.py)."]
(D / "table.md").write_text("\n".join(L) + "\n")
(D / "table.json").write_text(json.dumps(out, indent=1))
print("\n".join(L))
