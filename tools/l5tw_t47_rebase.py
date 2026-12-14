#!/usr/bin/env python3
"""L5 two-way T47 (S5, S18; user decision L137): the T46 rows judged against the artefact-free OpenFAST references of T44, stored references beside.

    scripts/aeroenv.sh python tools/l5tw_t47_rebase.py [--report logs/l5_twoway/t46/report.json] [--refs logs/l5_twoway/t44/dt_refs5.json] [--out logs/l5_twoway/t47]
        -> OUT/table.md and OUT/table.json

"Ours" and the stored OpenFAST reference (t3, DT 0.01) are read from the T5f report of run 11785736 (T46); the artefact-free reference is the Richardson value ``q0_last`` of
``dt_refs5.json`` (t3 flex / rigid at DT 0.005 / 0.0025 / 0.00125, README of T44 section 19), and the loose-coupled (ModCoupling 1) run at DT 0.01 of the same file is its
independent corroboration.  Relative difference ``100 (ours / ref - 1)`` and the S5 band 5 % are those of ``l5tw_t5_core`` (``pct``, ``verdict``); the band is not an input.
The stored verdict of every row is recomputed and must equal the one in the report, else ``ValueError`` (nothing is printed from a tool that disagrees with its source).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402

# id, name, unit, report block, report key, refs key
SPEC = [
    ("P1", "mean power", "MW", ("flex", "power_MW"), "power_MW/flex"),
    ("P2", "mean torque", "MN m", ("flex", "torque_MNm"), "torque_MNm/flex"),
    ("P3", "mean thrust", "MN", ("flex", "thrust_MN"), "thrust_MN/flex"),
    ("D1", "flex-minus-rigid power, % of rigid", "%", ("delta", "power_MW"), "delta_power"),
    ("D2", "flex-minus-rigid torque, %", "%", ("delta", "torque_MNm"), "delta_torque"),
    ("D3", "flex-minus-rigid thrust, %", "%", ("delta", "thrust_MN"), "delta_thrust"),
    ("F1", "tip flap, axis read z 117", "m", ("verdict", "tip_flap"), "tip_flap_m/flex"),
    ("E1", "tip edge, axis read z 117", "m", ("verdict", "tip_edge"), "tip_edge_m/flex"),
    ("W1", "twist 0.6 R, production read", "deg", ("verdict", "twist_prod_0.6"), "twist_0.6/flex"),
    ("W2", "twist 0.8 R, production read", "deg", ("verdict", "twist_prod_0.8"), "twist_0.8/flex"),
    ("W3", "twist 0.95 R, production read", "deg", ("verdict", "twist_prod_0.95"), "twist_0.95/flex"),
]
RIGID = [("R1", "our rigid power vs OpenFAST rigid", "MW", "power_MW", "power_MW/rigid"),
         ("R2", "our rigid torque vs OpenFAST rigid", "MN m", "torque_MNm", "torque_MNm/rigid"),
         ("R3", "our rigid thrust vs OpenFAST rigid", "MN", "thrust_MN", "thrust_MN/rigid")]


def rel_pct(ours: float, ref: float) -> float:
    """``100 (ours / ref - 1)`` (sign kept; the T5 report's relative difference)."""
    return C5.pct(ours, ref)


def _fetch(sonata: dict, ver: dict, block: str, key: str) -> tuple[float, float, str]:
    """``(ours, stored reference, stored verdict)`` of one row from the T5f report."""
    if block == "flex":
        e = sonata["flex_vs_of_flex"][key]
        return e["ours"], e["of"], e["verdict"]
    if block == "delta":
        e = sonata["delta_vs_of"][key]
        return e["ours_pp"], e["of_pp"], e["verdict"]
    e = ver[key]
    return e["ours"], e["of"], e["verdict"]


def _row(rid, name, unit, ours, stored, stored_verdict, ref_row, delta: bool) -> dict:
    q0, unc = ref_row["richardson"]["q0_last"], ref_row["richardson"]["uncertainty"]
    loose = ref_row["loose_values"][0]
    r_s, r_q, r_l = rel_pct(ours, stored), rel_pct(ours, q0), rel_pct(ours, loose)
    if C5.verdict(r_s) != stored_verdict:
        raise ValueError(f"{rid}: the stored verdict recomputed from the report numbers ({C5.verdict(r_s)}) differs from the report's ({stored_verdict})")
    return {"id": rid, "name": name, "unit": unit, "delta": delta, "ours": ours, "stored": stored, "q0": q0, "q0_uncertainty": unc, "loose": loose,
            "rel_stored": r_s, "rel_q0": r_q, "rel_loose": r_l, "verdict_stored": stored_verdict, "verdict_q0": C5.verdict(r_q), "verdict_loose": C5.verdict(r_l),
            "gap_stored": ours - stored, "gap_q0": ours - q0}


def build_rows(report: dict, refs: dict) -> list[dict]:
    """The eleven T46 rows plus the three rigid-vs-rigid rows, each against the stored and the artefact-free reference."""
    sonata, ver = report["base"]["vs"]["n20"]["sonata"], report["verdict"]["n20"]
    table = refs["table"]
    rows = []
    for rid, name, unit, (block, key), rk in SPEC:
        ours, stored, sv = _fetch(sonata, ver, block, key)
        rows.append(_row(rid, name, unit, ours, stored, sv, table[rk], block == "delta"))
    for rid, name, unit, key, rk in RIGID:
        ours = table[rk]["ours"]
        rel_stored = sonata["rigid_vs_of_rigid_pct"][key]
        stored = ours / (1.0 + rel_stored / 100.0)
        rows.append(_row(rid, name, unit, ours, stored, C5.verdict(rel_stored), table[rk], False))
    return rows


def render(rows: list[dict], report_path: str, refs_path: str, ours: str = "run 11785736 (T46, N20)",
           title: str = "# L5 T47: the T46 rows against the artefact-free OpenFAST references of T44 (stored references in the side columns)") -> str:
    L = [title, "",
         (f"ours = {ours} and its stored rigid twin, from `{report_path}`; stored reference = t3 flex / rigid at DT 0.01 (same file); artefact-free reference q0 = Richardson value of the "
          f"DT 0.005 / 0.0025 / 0.00125 runs and loose = ModCoupling 1 at DT 0.01 (corroboration), from `{refs_path}`. rel = 100 (ours / ref - 1), S5 band 5 % (`l5tw_t5_core.verdict`); "
          "gap = ours - reference in the unit of the row (pp for the deltas)."), "",
         "| id | quantity | ours | stored ref | q0 (+- unc.) | loose ref | rel stored | rel q0 | rel loose | gap stored | gap q0 | verdict stored | verdict q0 | verdict loose |", "|" + "---|" * 14]
    for r in rows:
        L.append(f"| {r['id']} | {r['name']} ({r['unit']}) | {r['ours']:+.6g} | {r['stored']:+.6g} | {r['q0']:+.6g} (+- {r['q0_uncertainty']:.2g}) | {r['loose']:+.6g} | {r['rel_stored']:+.3f} % | "
                 f"{r['rel_q0']:+.3f} % | {r['rel_loose']:+.3f} % | {r['gap_stored']:+.5g} | {r['gap_q0']:+.5g} | {r['verdict_stored']} | {r['verdict_q0']} | {r['verdict_loose']} |")
    moved = [r["id"] for r in rows if r["verdict_stored"] != r["verdict_q0"]]
    odd = [r["id"] for r in rows if r["verdict_q0"] != r["verdict_loose"]]
    L += ["", f"Rows whose verdict changes with the re-base: {', '.join(moved) if moved else 'none'}.",
          f"Rows where the loose-coupled reference gives a different verdict than q0: {', '.join(odd) if odd else 'none'}.", ""]
    return "\n".join(L)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--report", type=Path, default=REPO / "logs/l5_twoway/t46/report.json")
    ap.add_argument("--refs", type=Path, default=REPO / "logs/l5_twoway/t44/dt_refs5.json")
    ap.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t47")
    ap.add_argument("--ours", default="run 11785736 (T46, N20)", help="label of the run the report belongs to (T51 passes its own)")
    ap.add_argument("--title", default="# L5 T47: the T46 rows against the artefact-free OpenFAST references of T44 (stored references in the side columns)")
    a = ap.parse_args(argv)
    rows = build_rows(json.loads(a.report.read_text()), json.loads(a.refs.read_text()))
    a.out.mkdir(parents=True, exist_ok=True)
    md = render(rows, str(a.report.relative_to(REPO)) if a.report.is_relative_to(REPO) else str(a.report), str(a.refs.relative_to(REPO)) if a.refs.is_relative_to(REPO) else str(a.refs), a.ours, a.title)
    (a.out / "table.md").write_text(md)
    (a.out / "table.json").write_text(json.dumps({"rows": rows}, indent=1) + "\n")
    print(md)
    return 0


if __name__ == "__main__":
    sys.exit(main())
