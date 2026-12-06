"""L5 two-way T5d: verdict tables from ``defs.json``, ``cross_bd.json`` + ``cross_shell.json`` and ``delta.json`` (all under ``logs/l5_twoway/t5d``).

    scripts/aeroenv.sh python tools/l5tw_t5d_report.py --dir logs/l5_twoway/t5d

For every red quantity the gap OpenFAST - ours (common definition) is split along the chain

    OpenFAST coupled -> BeamDyn nl (AeroDyn mean loads, root coned) -> BeamDyn nl (our mean loads) -> BeamDyn lin (our loads) -> shell, coned (our loads)
    -> shell, straight (our loads, the T5 configuration) -> ours coupled

into ref_closure (what a static BeamDyn on the mean AeroDyn loads does not reproduce of OpenFAST), load, geometric nonlinearity (BeamDyn nl - lin), structure (BeamDyn lin
- our linear shell, same load, same cone), cone (coned minus straight shell: the T5 structure was straight while its BEM was coned, ``bem.cone_structure`` unset) and
ours_closure (the static shell on our mean loads vs our coupled value).  The load is also measured on the shell (shell(AeroDyn loads) - shell(our loads)).  Signs: a step is
``value before - value after`` along the chain, shares are fractions of the total gap.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5d_core as C  # noqa: E402

QS = (("tip_flap", "tip flap [m]"), ("tip_edge", "tip edge [m]"), ("twist_0.6", "twist 0.6 R [deg]"), ("twist_0.8", "twist 0.8 R [deg]"), ("twist_0.95", "twist 0.95 R [deg]"))
STEPS = ("ref_closure", "load", "nonlinearity", "structure", "cone", "ours_closure")


def load(p: Path):
    return json.loads(p.read_text()) if p.exists() else None


def ours_common(defs: dict) -> dict:
    fe, tw = defs["flap_edge"], defs["twist"]["at_rR"]
    out = {"tip_flap": fe["ours_axis_at_117"]["flap"], "tip_edge": fe["ours_axis_at_117"]["edge"]}
    out.update({f"twist_{x}": tw[x]["ours_rigid_slab_deg"] for x in ("0.6", "0.8", "0.95")})
    return out


def reported(defs: dict) -> tuple[dict, dict]:
    fe, tw = defs["flap_edge"], defs["twist"]["at_rR"]
    of = {"tip_flap": fe["of_reported"]["flap"], "tip_edge": fe["of_reported"]["edge"], **{f"twist_{x}": tw[x]["of_RDzr_deg"] for x in ("0.6", "0.8", "0.95")}}
    ours = {"tip_flap": fe["ours_reported"]["flap"], "tip_edge": fe["ours_reported"]["edge"], **{f"twist_{x}": tw[x]["ours_production_strip_deg"] for x in ("0.6", "0.8", "0.95")}}
    return of, ours


def build(d: Path) -> dict:
    defs, delta = load(d / "defs.json"), load(d / "delta.json")
    bd_doc, sh_doc = load(d / "cross_bd.json"), load(d / "cross_shell.json")
    bd = bd_doc["bd"] if bd_doc else {}
    sh = sh_doc["shell"] if sh_doc and sh_doc.get("shell") else {}
    of_rep, ours_rep = reported(defs)
    ours_c = ours_common(defs)
    of_c = dict((bd_doc or {"openfast_common": {}})["openfast_common"])
    doc: dict = {"reported": {"openfast": of_rep, "ours": ours_rep}, "common": {"openfast": of_c, "ours": ours_c}, "chains": {}, "shell_load": {}, "structure_straight": {}}
    for q, _ in QS:
        row: dict = {"openfast_reported": of_rep[q], "ours_reported": ours_rep[q], "gap_reported": of_rep[q] - ours_rep[q]}
        row["openfast_common"], row["ours_common"] = of_c.get(q, of_rep[q]), ours_c[q]
        row["gap_common"] = row["openfast_common"] - row["ours_common"]
        row["definition_shift_ours"] = C.definition_shift(ours_rep[q], ours_c[q])
        try:
            vals = [row["openfast_common"], bd["up4_ad_nl"][q], bd["up4_ours_nl"][q], bd["up4_ours_lin"][q], sh["cone-4_ours"][q], sh["cone0_ours"][q], row["ours_common"]]
        except KeyError:
            vals = None
        if vals is not None:
            row["chain_values"] = dict(zip(("openfast", "bd_ad_nl_cone", "bd_ours_nl_cone", "bd_ours_lin_cone", "shell_ours_cone", "shell_ours_straight", "ours"), vals, strict=True))
            sp = C.chain_split(STEPS, vals)
            row["steps"] = sp
            row["shares"] = {k: (sp[k] / sp["total"] if sp["total"] != 0 else float("nan")) for k in STEPS}
            row["shell_load_ad_minus_ours_cone"] = sh["cone-4_ad"][q] - sh["cone-4_ours"][q]
            row["bd_load_ad_minus_ours_cone"] = bd["up4_ad_nl"][q] - bd["up4_ours_nl"][q]
            row["structure_straight_bd_lin_minus_shell"] = bd["up0_ours_lin"][q] - sh["cone0_ours"][q]
            row["cone_effect_shell"] = sh["cone-4_ours"][q] - sh["cone0_ours"][q]
            row["cone_effect_bd_nl"] = bd["up4_ours_nl"][q] - bd["up0_ours_nl"][q]
        doc["chains"][q] = row
    doc["delta"] = delta
    doc["loads_regions"] = defs["loads"]["regions"]
    doc["applied_root_flap_moment_MNm"] = (bd_doc or {}).get("applied_root_flap_moment_MNm")
    doc["load_control"] = (bd_doc or {}).get("load_control")
    return doc


def markdown(doc: dict) -> str:
    L = ["# L5 two-way T5d: verdict per red quantity (common definition, N20)", ""]
    L += ["## Reported vs common definition", "", "| quantity | OpenFAST reported | ours reported | gap reported | OpenFAST common | ours common | gap common | definition shift of ours |", "|---|---|---|---|---|---|---|---|"]
    for q, name in QS:
        r = doc["chains"][q]
        L.append(f"| {name} | {r['openfast_reported']:+.3f} | {r['ours_reported']:+.3f} | {r['gap_reported']:+.3f} | {r['openfast_common']:+.3f} | {r['ours_common']:+.3f} | {r['gap_common']:+.3f} | {r['definition_shift_ours']:+.3f} |")
    L += ["", "## Telescoping split of the common gap (OpenFAST - ours); a step = value before - value after along the chain", "",
          "| quantity | gap | ref_closure | load | nonlinearity | structure | cone (T5 straight) | ours_closure |", "|---|---|---|---|---|---|---|---|"]
    for q, name in QS:
        r = doc["chains"][q]
        if "steps" not in r:
            L.append(f"| {name} | {r['gap_common']:+.3f} | (shell results missing) | | | | | |")
            continue
        s, sh = r["steps"], r["shares"]
        L.append(f"| {name} | {s['total']:+.3f} | " + " | ".join(f"{s[k]:+.3f} ({100 * sh[k]:+.0f} %)" for k in STEPS) + " |")
    L += ["", "## Chain values", "", "| quantity | " + " | ".join(("OpenFAST", "BD nl AD loads (coned)", "BD nl our loads (coned)", "BD lin our loads (coned)", "shell our loads coned", "shell our loads straight", "ours coupled")) + " |", "|---|---|---|---|---|---|---|---|"]
    for q, name in QS:
        cv = doc["chains"][q].get("chain_values")
        if cv:
            L.append(f"| {name} | " + " | ".join(f"{v:+.3f}" for v in cv.values()) + " |")
    L += ["", "## Cross-checks", "", "| quantity | load on BD (AD - ours, coned) | load on shell (AD - ours, coned) | cone effect shell | cone effect BD nl | structure BD lin - shell, straight |", "|---|---|---|---|---|---|"]
    for q, name in QS:
        r = doc["chains"][q]
        if "steps" in r:
            L.append(f"| {name} | {r['bd_load_ad_minus_ours_cone']:+.3f} | {r['shell_load_ad_minus_ours_cone']:+.3f} | {r['cone_effect_shell']:+.3f} | {r['cone_effect_bd_nl']:+.3f} | {r['structure_straight_bd_lin_minus_shell']:+.3f} |")
    if doc.get("delta"):
        d = doc["delta"]
        L += ["", "## Flexible-minus-rigid delta (our BEM on both fields)", "", f"torque split (pp): {json.dumps({k: round(v, 3) for k, v in d['split_torque_pp'].items()})}",
              f"thrust split (pp): {json.dumps({k: round(v, 3) for k, v in d['split_thrust_pp'].items()})}",
              "channel swaps our -> OpenFAST (pp thrust / torque): " + "; ".join(f"{k.replace('our_field_with_of_', '')} {v['thrust']:+.2f} / {v['torque']:+.2f}" for k, v in d["swap_our_field_with_of_pp"].items())]
        for q, ch in (d.get("chain_delta_pp") or {}).items():
            tot = ch["total"]
            L.append(f"{q} delta chain ours -> OpenFAST (pp, share of the {tot:+.3f} pp): " + "; ".join(f"{k.split(' (')[0]} {v:+.3f} ({100 * v / tot:+.0f} %)" for k, v in ch.items() if k not in ("total", "values")))
    if doc.get("applied_root_flap_moment_MNm"):
        L += ["", "Applied root flap moment [MN m] (BD frame): " + json.dumps({k: round(v, 3) for k, v in doc["applied_root_flap_moment_MNm"].items()})]
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dir", type=Path, default=Path("logs/l5_twoway/t5d"))
    a = ap.parse_args(argv)
    doc = build(a.dir)
    (a.dir / "report.json").write_text(json.dumps(doc, indent=1))
    md = markdown(doc)
    (a.dir / "report.md").write_text(md)
    print(md)
    return 0


if __name__ == "__main__":
    sys.exit(main())
