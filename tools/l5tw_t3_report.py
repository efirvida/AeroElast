"""L5 two-way T3: means.json (table, deltas) and report.md from ``means_raw.json`` (tools/l5tw_t3_run.py means) and ``sanity.json`` (tools/l5tw_t3_sanity.py).

    python tools/l5tw_t3_report.py logs/l5_twoway/t3
"""
import json
import sys
from pathlib import Path

d = Path(sys.argv[1])
raw = json.loads((d / "means_raw.json").read_text())
san = json.loads((d / "sanity.json").read_text())
CH = {"power_MW": ("RtAeroPwr", 1e-6), "thrust_MN": ("RtAeroFxh", 1e-6), "torque_MNm": ("RtAeroMxh", 1e-6), "tip_flap_m": ("B1TipTDxr", 1.0), "tip_edge_m": ("B1TipTDyr", 1.0), "tip_WM_rz": ("B1TipRDzr", 1.0)}
table = {}
for run, v in raw.items():
    t = {k: v["last"][c][0] * s for k, (c, s) in CH.items()}
    t["tip_rot_deg"] = v["tip_rotation_deg_last"]
    t["drift_last_over_prev_pct"] = {k: v["drift_last_over_prev_pct"][c] for k, (c, _) in CH.items()}
    t["rel_std_last_rev_pct"] = {k: v["rel_std_last_pct"][c] for k, (c, _) in CH.items()}
    t["power_window_std_MW"] = v["power_window_std_MW"]
    table[run] = t
pct = lambda a, b: 100.0 * (a - b) / b  # noqa: E731
deltas = {}
for blade in ("sonata", "deck"):
    f, r = table[f"{blade}_flex"], table[f"{blade}_rigid"]
    deltas[blade] = {k: pct(f[k], r[k]) for k in ("power_MW", "thrust_MN", "torque_MNm")}
vs = {k: pct(table["sonata_flex"][k], table["deck_flex"][k]) for k in ("power_MW", "thrust_MN", "torque_MNm", "tip_flap_m", "tip_edge_m", "tip_WM_rz")}
vs["tip_rot_deg_abs_diff"] = table["sonata_flex"]["tip_rot_deg"] - table["deck_flex"]["tip_rot_deg"]
rig = {k: pct(table["sonata_rigid"][k], table["deck_rigid"][k]) for k in ("power_MW", "thrust_MN", "torque_MNm")}
(d / "means.json").write_text(json.dumps({"window": "last whole revolution (T_rev 7.937 s) ending t = 60 s; drift = last vs previous revolution", "table": table, "flex_minus_rigid_pct": deltas,
                                          "sonata_flex_vs_deck_flex_pct": vs, "sonata_rigid_vs_deck_rigid_pct": rig, "sanity": san}, indent=1) + "\n")
cols = ["power_MW", "thrust_MN", "torque_MNm", "tip_flap_m", "tip_edge_m", "tip_rot_deg", "tip_WM_rz"]
L = ["| run | " + " | ".join(cols) + " |", "|" + "---|" * (len(cols) + 1)]
for run in ("sonata_flex", "deck_flex", "sonata_rigid", "deck_rigid"):
    L.append(f"| {run} | " + " | ".join(f"{table[run][c]:.5g}" for c in cols) + " |")
L += ["", "Drift last/prev rev (%), SONATA flex: " + ", ".join(f"{k} {v:+.4f}" for k, v in table["sonata_flex"]["drift_last_over_prev_pct"].items()),
      "Drift deck flex (%): " + ", ".join(f"{k} {v:+.4f}" for k, v in table["deck_flex"]["drift_last_over_prev_pct"].items()),
      "", "Flexible minus rigid (%): " + "; ".join(f"{b}: " + ", ".join(f"{k} {x:+.2f}" for k, x in dd.items()) for b, dd in deltas.items()),
      "SONATA flex vs deck flex (%): " + ", ".join(f"{k} {x:+.2f}" for k, x in vs.items()),
      "SONATA rigid vs deck rigid (%): " + ", ".join(f"{k} {x:+.3f}" for k, x in rig.items())]
(d / "table.md").write_text("\n".join(L) + "\n")
print("\n".join(L))
