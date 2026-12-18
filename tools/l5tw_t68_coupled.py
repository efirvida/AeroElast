"""L5 T68 (odd/tasks/l5-two-way.md S5 S11; README logs/l5_twoway/t68/README.md section 8): the S5 table of the four N20 runs (production 11790528 and the three coupled T68 runs), the colour changes, the readings R1-R3.

    scripts/aeroenv.sh python -I tools/l5tw_t68_coupled.py [--out logs/l5_twoway/t68]
        -> OUT/coupled.md and OUT/coupled.json

Rows of each run are the inventory's (``l5tw_t68_inventory.build``: D1-D3 nodal with the CCBlade diagnostic, the other rows from the re-based table, the verdict recomputed with the S5 band).  Nothing is measured here: every
number comes from ``logs/l5_twoway/t64/long/rebase/table.json`` + ``logs/l5_twoway/t65/table.json`` (production) and ``logs/l5_twoway/t68/{long,nodal}_<v>/`` (the three runs); the bands are those of ``l5tw_t5_core``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t68_inventory as INV  # noqa: E402

RUNS = ("production", "box", "follow", "both")
SETS = INV.SETS
D_IDS = ("D1", "D2", "D3")
LIMIT_PP, LIMIT_PCT = 0.2, 1.0  # README 2.1 A5 (c)
REPLAY_BAND = (0.75, 1.25, 0.5)  # README 8, R1: confirmed iff 0.75 <= r <= 1.25, smaller iff 0.5 <= r < 0.75
CCB_GATE_LIMIT = 1e-9
SHARE_TERM, SHARE_PARTLY = 0.8, 0.5  # README 8.2 R-Qr


def rows_of(rebase: dict, nodal: dict) -> list[dict]:
    """The rows of one run: the inventory's own assembly (no second copy of the D1-D3 rule)."""
    return INV.build(rebase["rows"], nodal)


def _key(r: dict) -> tuple[str, str]:
    return r["id"], r["definition"]


def _by_key(rows: list[dict]) -> dict:
    return {_key(r): r for r in rows}


def colour_changes(base: list[dict], run: list[dict]) -> list[dict]:
    """Rows whose verdict in a reference set differs from the production's, matched by (id, definition)."""
    b, out = _by_key(base), []
    for r in run:
        if _key(r) not in b:
            raise ValueError(f"row {r['id']} ({r['definition']}) of the run is not in the production table")
        for s in SETS:
            if r[f"verdict_{s}"] != b[_key(r)][f"verdict_{s}"]:
                out.append({"id": r["id"], "definition": r["definition"], "set": s, "from": b[_key(r)][f"verdict_{s}"], "to": r[f"verdict_{s}"]})
    missing = set(b) - set(_by_key(run))
    if missing:
        raise ValueError(f"rows of the production table missing from the run: {sorted(missing)}")
    return out


def interaction(prod: list[dict], box: list[dict], follow: list[dict], both: list[dict]) -> list[dict]:
    """I = both - box - follow + production of ``ours``; D rows in pp (limit 0.2), the others in % of the production value (limit 1 %)."""
    p, b, f, c = _by_key(prod), _by_key(box), _by_key(follow), _by_key(both)
    out = []
    for k, r in p.items():
        i = c[k]["ours"] - b[k]["ours"] - f[k]["ours"] + r["ours"]
        if r["id"] in D_IDS:
            out.append({"id": k[0], "definition": k[1], "I": i, "value": i, "unit": "pp", "limit": LIMIT_PP, "ok": abs(i) <= LIMIT_PP})
        else:
            v = 100.0 * i / abs(r["ours"])
            out.append({"id": k[0], "definition": k[1], "I": i, "value": v, "unit": "% of production", "limit": LIMIT_PCT, "ok": abs(v) <= LIMIT_PCT})
    return out


def shift_class(shift: float, replay: float) -> str:
    """README 8 R1: ratio of the coupled shift to the replay shift."""
    r = shift / replay
    lo, hi, small = REPLAY_BAND
    if r < small:
        return "NOT CONFIRMED"
    if r < lo:
        return "SAME SIGN, SMALLER"
    return "CONFIRMED" if r <= hi else "SAME SIGN, LARGER"


def replay_shift(scan: dict, row: str, set_name: str = "carrier_fo") -> float:
    """Value at lambda 1 minus value at lambda 0 of the V0 (our own field) variant of the follower scan."""
    v0 = scan[set_name]["V0"]
    lam = v0["lambdas"]
    if 0.0 not in lam or 1.0 not in lam:
        raise ValueError(f"the scan has no lambda 0 and 1: {lam}")
    return v0[row][lam.index(1.0)] - v0[row][lam.index(0.0)]


def ccblade_gate(rebase_rows: list[dict], nodal: dict) -> float:
    """Largest relative difference of the nodal table's CCBlade column to the same D rows of the long read's re-based table."""
    by_id = {r["id"]: r for r in rebase_rows}
    return max(abs(v["ours"] / by_id[i]["ours"] - 1.0) for i, v in nodal["rows"]["ccb"].items())


def r2_box(prod: list[dict], box: list[dict]) -> dict:
    """README 8 R2: (i) F1 PASS in all three sets, (ii) W3 q0 error changes sign and is not PASS, (iii) nodal D1-D3 farther from q0 than production's and none inside the band."""
    p, b = _by_key(prod), _by_key(box)
    f1 = b[("F1", INV.DEF_CCB)]
    i = all(f1[f"verdict_{s}"] == "PASS" for s in SETS)
    w3p, w3b = p[("W3", INV.DEF_CCB)], b[("W3", INV.DEF_CCB)]
    ii = (w3p["rel_q0"] > 0) != (w3b["rel_q0"] > 0) and w3b["verdict_q0"] != "PASS"
    iii = all(abs(b[(d, INV.DEF_NODAL)]["rel_q0"]) > abs(p[(d, INV.DEF_NODAL)]["rel_q0"]) and b[(d, INV.DEF_NODAL)]["verdict_q0"] == "RED" for d in D_IDS)
    n = sum([i, ii, iii])
    return {"i_F1_pass_all_sets": i, "ii_W3_sign_flip_not_pass": ii, "iii_D_farther_none_inside": iii, "reproduced": "REPRODUCED" if n == 3 else ("NOT REPRODUCED" if n == 0 else "PARTIAL")}


def radial_share(prod_table: dict, run_table: dict) -> dict:
    """README 8.2 R-Qr: change of the nodal-minus-CCBlade definition gap of D2 between production and a run, and the share carried by the change of the radial-force term of the lever blocks
    (each table's own, so the run's ``measure`` step must have been read); >= 0.8 the term, 0.5-0.8 partly, else not shown to be."""
    lp, lr = prod_table["lever"], run_table["lever"]
    dd = lr["definition_gap_D2_pp"] - lp["definition_gap_D2_pp"]
    dr = lr["components"]["radial_force_effect_pp"] - lp["components"]["radial_force_effect_pp"]
    dl = lr["effect_on_D1_D2"]["effect_pp"] - lp["effect_on_D1_D2"]["effect_pp"]
    share = dr / dd if dd else None
    cls = "NOT SHOWN TO BE" if share is None or share < SHARE_PARTLY else ("PARTLY" if share < SHARE_TERM else "THE RADIAL-FORCE TERM")
    return {"delta_definition_gap_pp": dd, "delta_radial_pp": dr, "delta_lever_pp": dl, "share": share, "class": cls}


def key_shifts(prod: list[dict], run: list[dict]) -> list[dict]:
    """Per row: value of the run minus production, error shifts, and the share of the production gap to q0 that the shift represents (gap = ours - q0)."""
    p = _by_key(prod)
    out = []
    for r in run:
        q = p[_key(r)]
        gap, sh = q["ours"] - q["q0"], r["ours"] - q["ours"]
        out.append({"id": r["id"], "definition": r["definition"], "shift": sh, "gap_q0": gap, "share_of_gap": (-sh / gap) if gap else None,
                    "rel_q0_from": q["rel_q0"], "rel_q0_to": r["rel_q0"], "rel_stored_from": q["rel_stored"], "rel_stored_to": r["rel_stored"]})
    return out


def red_everywhere(runs: dict[str, list[dict]], set_name: str = "q0") -> list[str]:
    """Ids of the reported-definition rows RED against ``set_name`` in every run."""
    ids = None
    for rows in runs.values():
        red = {r["id"] for r in rows if r["definition"] != INV.DEF_DIAG and r[f"verdict_{set_name}"] == "RED"}
        ids = red if ids is None else ids & red
    order = [r["id"] for r in next(iter(runs.values())) if r["definition"] != INV.DEF_DIAG]
    return [i for i in dict.fromkeys(order) if i in (ids or set())]


def _cell(r: dict, s: str) -> str:
    return f"{r[f'rel_{s}']:+.2f} % {r[f'verdict_{s}']}"


def render(runs: dict[str, list[dict]]) -> str:
    p = runs["production"]
    lines = ["## Values and errors (error = 100 (ours / ref - 1), band 5 %): ours | error vs q0, verdict | error vs stored, verdict, per run", "",
             "| id | definition | reference q0 / stored | " + " | ".join(RUNS) + " |", "|---|---|---|" + "---|" * len(RUNS)]
    idx = {n: _by_key(rows) for n, rows in runs.items()}
    for r in p:
        k = _key(r)
        cells = [f"{idx[n][k]['ours']:+.5g} / {_cell(idx[n][k], 'q0')} / {_cell(idx[n][k], 'stored')}" for n in RUNS]
        lines.append(f"| {r['id']} | {r['definition']} ({r['unit']}) | {r['q0']:+.5g} / {r['stored']:+.5g} | " + " | ".join(cells) + " |")
    lines += ["", "RED against q0 in every run (reported definition): " + (", ".join(red_everywhere(runs)) or "none"),
              "RED against stored in every run: " + (", ".join(red_everywhere(runs, "stored")) or "none"), ""]
    return "\n".join(lines)


def _load(base: Path, run: str) -> tuple[dict, dict]:
    if run == "production":
        rb, nd = base / "../t64/long/rebase/table.json", base / "../t65/table.json"
    else:
        rb, nd = base / f"long_{run}/rebase/table.json", base / f"nodal_{run}/table.json"
    return json.load(open(rb)), json.load(open(nd))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t68")
    a = ap.parse_args(argv)
    runs, gates, tables = {}, {}, {}
    for n in RUNS:
        rebase, nodal = _load(a.out, n)
        tables[n] = nodal
        runs[n] = rows_of(rebase, nodal)
        gates[n] = {"ccblade_column_vs_long_read": ccblade_gate(rebase["rows"], nodal), "nodal_gates": nodal.get("gates")}
        if gates[n]["ccblade_column_vs_long_read"] > CCB_GATE_LIMIT:
            raise ValueError(f"run {n}: the CCBlade column of the nodal table differs from the long read by {gates[n]['ccblade_column_vs_long_read']:.3g} (limit {CCB_GATE_LIMIT})")
    scan = json.load(open(a.out / "follow_scan.json"))
    prod = runs["production"]
    nod = {n: {r["id"]: r for r in rows if r["definition"] == INV.DEF_NODAL} for n, rows in runs.items()}
    r1 = {}
    for d in ("D1", "D3"):
        sh, rep = nod["follow"][d]["ours"] - nod["production"][d]["ours"], replay_shift(scan, d)
        r1[d] = {"coupled_shift_pp": sh, "replay_shift_pp": rep, "ratio": sh / rep, "class": shift_class(sh, rep)}
    both_inside = {s: all(nod["follow"][d][f"verdict_{s}"] == "PASS" for d in ("D1", "D3")) for s in ("q0", "stored")}
    doc = {"gates": gates, "rows": runs,
           "colour_changes": {n: colour_changes(prod, runs[n]) for n in RUNS[1:]},
           "key_shifts": {n: key_shifts(prod, runs[n]) for n in RUNS[1:]},
           "R1": {"rows": r1, "D1_and_D3_both_inside_band": both_inside},
           "R2": r2_box(prod, runs["box"]),
           "R3": interaction(prod, runs["box"], runs["follow"], runs["both"]),
           "R_Qr": {n: radial_share(tables["production"], tables[n]) for n in RUNS[1:]},
           "red_everywhere": {s: red_everywhere(runs, s) for s in SETS}}
    (a.out / "coupled.json").write_text(json.dumps(doc, indent=1))
    md = render(runs)
    (a.out / "coupled.md").write_text(md)
    print(md)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
