"""L5 two-way T4b: the flap/precurve channel in the coned two-way, ON (T5f N20, deformed_precurve true) vs OFF (T4b, same case, false).

    scripts/aeroenv.sh python tools/l5tw_t4b_report.py --out logs/l5_twoway/t4b/report \
        --on <T5f N20 run dir> --on-means <npz> --on-log <.out> --off <T4b run dir> --off-means <npz> --off-log <.out> \
        --rigid logs/l5_twoway/t5f/rigid_cone_N20.json

Calls ``l5tw_t5f_report.build`` once per run (same means procedure as T5f: integral means = last whole revolution of the per-window csv, nodal reads =
solid snapshots 54/56/58/60 s); nothing of T5f is edited.  Also lists the line diff of the two case directories.
The channel effect is ON - OFF in per cent of the RIGID twin (L4 convention).
"""

from __future__ import annotations

import argparse
import difflib
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5f_report as R  # noqa: E402

L4 = {  # L4 (static / one-way, straight structure), channel effect in % of rigid: (thrust, torque = power)
    "AeroDyn (BlCrvAC + BeamDyn key points)": (2.61, 3.33),
    "our BEM on the OpenFAST field": (2.27, 2.32),
    "our BEM on the shell field": (2.23, 1.91),
}
QUANT = ("power_MW", "thrust_MN", "torque_MNm")
FLAG = re.compile(r"fluid bem flags: (\{.*\})")


def case_diff(a: Path, b: Path) -> dict:
    """Line diff of every file of the two case directories (names must match)."""
    fa, fb = sorted(p.name for p in a.iterdir()), sorted(p.name for p in b.iterdir())
    out: dict = {"files_equal_names": fa == fb, "files": fa, "diffs": {}}
    for n in sorted(set(fa) & set(fb)):
        pa, pb = a / n, b / n
        if pa.is_dir():
            continue
        d = [x for x in difflib.unified_diff(pa.read_text().splitlines(), pb.read_text().splitlines(), lineterm="", n=0) if x[:1] in "+-" and x[:3] not in ("+++", "---")]
        if d:
            out["diffs"][n] = d
    return out


def flags_of(log: Path) -> str | None:
    m = FLAG.search(log.read_text(errors="replace"))
    return m.group(1) if m else None


def one(run: Path, means: Path, rigid: dict) -> dict:
    d = R.build({"n20": str(run)}, {"n20": means}, rigid, -4.0, None)
    return {"run": d["base"]["runs"]["n20"], "vs": d["base"]["vs"]["n20"], "common": d["runs"]["n20"], "verdict": d["verdict"]["n20"], "health": d["health"]["n20"]}


def build(on: dict, off: dict, rigid: dict) -> dict:
    rig = {"power_MW": rigid["power_W"] * 1e-6, "thrust_MN": rigid["thrust_N"] * 1e-6, "torque_MNm": rigid["torque_Nm"] * 1e-6}
    doc: dict = {"rigid": rig, "means": {}, "channel_pct_of_rigid": {}, "settling": {}, "structure": {}, "S5": {}}
    for k in QUANT:
        row = {"ON": on["run"][k], "OFF": off["run"][k], "ON_minus_OFF": on["run"][k] - off["run"][k]}
        for lab, x in (("ON", on), ("OFF", off)):
            row[f"{lab}_delta_pct_of_rigid"] = x["vs"]["sonata"]["delta_pct"][k]
            row[f"{lab}_vs_of_sonata"] = x["vs"]["sonata"]["flex_vs_of_flex"][k]
            row[f"{lab}_vs_of_deck"] = x["vs"]["deck"]["flex_vs_of_flex"][k]
        doc["means"][k] = row
        doc["channel_pct_of_rigid"][k] = 100.0 * (on["run"][k] - off["run"][k]) / rig[k]
    for lab, x in (("ON", on), ("OFF", off)):
        r = x["run"]
        doc["settling"][lab] = {
            "drift_pct_last_vs_prev_rev": {k: r[f"{k}_drift_pct"] for k in (*QUANT, "tip_flap_m", "tip_edge_m", "tip_axial_m")},
            "rev_std": {k: r[f"{k}_rev_std"] for k in (*QUANT, "tip_flap_m")},
            "twist_last_minus_prev_deg": {q: r["twist"]["at_rR"][q] - r["twist_prev"]["at_rR"][q] for q in R.RR},
            "health": x["health"], "t_end_s": r["t_end_s"], "n_windows": r["n_windows"]}
    keys = [*R.QS, *[f"twist_prod_{x}" for x in R.RR]]
    for q in keys:
        doc["structure"][q] = {"ON": on["common"][q], "OFF": off["common"][q], "ON_minus_OFF": on["common"][q] - off["common"][q], "of": on["verdict"][q]["of"]}
    for lab, x in (("ON", on), ("OFF", off)):
        s = {}
        for k in QUANT:
            c = x["vs"]["sonata"]["flex_vs_of_flex"][k]
            s[k] = {"ours": c["ours"], "of": c["of"], "rel_pct": c["rel_pct"], "verdict": c["verdict"]}
        for k in QUANT:
            c = x["vs"]["sonata"]["delta_vs_of"][k]
            s["delta_" + k] = {"ours_pp": c["ours_pp"], "of_pp": c["of_pp"], "rel_pct": c["delta_rel_pct"], "verdict": c["verdict"]}
        for q in keys:
            c = x["verdict"][q]
            s[q] = {"ours": c["ours"], "of": c["of"], "rel_pct": c["rel_pct"], "verdict": c["verdict"]}
        doc["S5"][lab] = s
    doc["L4"] = {k: {"thrust": v[0], "torque_power": v[1]} for k, v in L4.items()}
    return doc


def markdown(doc: dict) -> str:
    cs = doc["cases"]
    L: list[str] = ["# L5 two-way T4b: precurve channel ON (T5f N20) vs OFF, coned two-way; mesh gmsh chord_divisions 20 span_aspect 1 (pre-merge snapshot)", ""]
    L += ["## Case equivalence", "", f"- flags ON : `{cs['flags_on']}`", f"- flags OFF: `{cs['flags_off']}`", f"- case dir diff (ON -> OFF): `{json.dumps(cs['diff']['diffs'])}`; same file names: {cs['diff']['files_equal_names']}", ""]
    L += ["## Integral means (last whole revolution), S5 vs OpenFAST SONATA", "", "| quantity | ON | OFF | ON-OFF | channel % rigid | ON vs OF | OFF vs OF | ON delta % | OFF delta % |", "|---|---|---|---|---|---|---|---|---|"]
    for k, r in doc["means"].items():
        L.append(f"| {k} | {r['ON']:.4f} | {r['OFF']:.4f} | {r['ON_minus_OFF']:+.4f} | {doc['channel_pct_of_rigid'][k]:+.2f} | {r['ON_vs_of_sonata']['rel_pct']:+.2f} {r['ON_vs_of_sonata']['verdict']} | {r['OFF_vs_of_sonata']['rel_pct']:+.2f} {r['OFF_vs_of_sonata']['verdict']} | {r['ON_delta_pct_of_rigid']:+.3f} | {r['OFF_delta_pct_of_rigid']:+.3f} |")
    L += ["", "rigid twin (BEM only, N20 record): " + ", ".join(f"{k} {v:.4f}" for k, v in doc["rigid"].items()), ""]
    L += ["## S5 flexible-minus-rigid delta vs OpenFAST SONATA", "", "| | OpenFAST pp | ON pp | ON vs OF | OFF pp | OFF vs OF |", "|---|---|---|---|---|---|"]
    for k in QUANT:
        a, b = doc["S5"]["ON"]["delta_" + k], doc["S5"]["OFF"]["delta_" + k]
        L.append(f"| {k} | {a['of_pp']:+.3f} | {a['ours_pp']:+.3f} | {a['rel_pct']:+.1f} % {a['verdict']} | {b['ours_pp']:+.3f} | {b['rel_pct']:+.1f} % {b['verdict']} |")
    L += ["", "## Structure and twist (common definitions), S5 vs OpenFAST SONATA", "", "| quantity | OpenFAST | ON | ON vs OF | OFF | OFF vs OF | ON-OFF |", "|---|---|---|---|---|---|---|"]
    for q, r in doc["structure"].items():
        a, b = doc["S5"]["ON"][q], doc["S5"]["OFF"][q]
        L.append(f"| {q} | {r['of']:+.3f} | {r['ON']:+.3f} | {a['rel_pct']:+.1f} % {a['verdict']} | {r['OFF']:+.3f} | {b['rel_pct']:+.1f} % {b['verdict']} | {r['ON_minus_OFF']:+.3f} |")
    L += ["", "## Channel effect vs L4 (% of rigid; L4 static/one-way, straight structure)", "", "| source | thrust | torque = power |", "|---|---|---|"]
    for k, v in doc["L4"].items():
        L.append(f"| L4 {k} | {v['thrust']:+.2f} | {v['torque_power']:+.2f} |")
    c = doc["channel_pct_of_rigid"]
    L.append(f"| **T4b two-way coned, shell (ON - OFF)** | {c['thrust_MN']:+.2f} | {c['torque_MNm']:+.2f} (power {c['power_MW']:+.2f}) |")
    L += ["", "## Settling (last vs previous whole revolution)", ""]
    for lab, s in doc["settling"].items():
        L.append(f"- {lab}: {s['n_windows']} windows to {s['t_end_s']} s; drift % " + ", ".join(f"{k} {v:+.2e}" for k, v in s["drift_pct_last_vs_prev_rev"].items()) + "; twist last-prev deg " + ", ".join(f"{k} {v:+.1e}" for k, v in s["twist_last_minus_prev_deg"].items()) + f"; stability {s['health']['stability']}; K_G rebuilds {s['health']['kg_rebuilds']}")
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--on", type=Path, required=True)
    ap.add_argument("--on-means", type=Path, required=True)
    ap.add_argument("--on-log", type=Path, required=True)
    ap.add_argument("--off", type=Path, required=True)
    ap.add_argument("--off-means", type=Path, required=True)
    ap.add_argument("--off-log", type=Path, required=True)
    ap.add_argument("--rigid", type=Path, required=True)
    a = ap.parse_args(argv)
    rigid = json.loads(a.rigid.read_text())
    on, off = one(a.on, a.on_means, rigid), one(a.off, a.off_means, rigid)
    doc = build(on, off, rigid)
    doc["cases"] = {"flags_on": flags_of(a.on_log), "flags_off": flags_of(a.off_log), "diff": case_diff(a.on / "case", a.off / "case")}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.with_suffix(".json").write_text(json.dumps(doc, indent=1))
    md = markdown(doc)
    a.out.with_suffix(".md").write_text(md)
    print(md)
    return 0


if __name__ == "__main__":
    sys.exit(main())
