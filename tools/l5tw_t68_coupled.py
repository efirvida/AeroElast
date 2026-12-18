"""L5 T68 (odd/tasks/l5-two-way.md S5 S11; README logs/l5_twoway/t68/README.md section 8): the S5 table of the four N20 runs (production 11790528 and the three coupled T68 runs), the colour changes, the readings R1-R3.

    scripts/aeroenv.sh python -I tools/l5tw_t68_coupled.py [--src logs/l5_twoway/t68] [--out logs/l5_twoway/t68]
        -> OUT/coupled.md and OUT/coupled.json (the inputs are read from SRC, default OUT)

Exit code: 0; ``EXIT_GATE_FAILED`` (3) when a recorded nodal gate of any run has ``pass`` false (G1', R, N, ...), a run has no gates recorded, or a run's nodal table carries a lever block that is not its own (the products are
written first: a failed gate is evidence).  The STRIP IDENTITY (``LEVER_SPLIT_GATE``) is reported, not a refusal (README logs/l5_twoway/t69/README.md section 3, G-N; L181 g "no reading changes class by it"): it guards the split of the lever
terms, not the D1-D3 values; coupled.md prints it as FAILED against the pre-set 1e-9 with the recorded 1e-6 beside it, coupled.json holds it under ``lever_split_guard``; an exception (non-finite input, missing row) is the interpreter's own 1.

Rows of each run are the inventory's (``l5tw_t68_inventory.build``: D1-D3 nodal with the CCBlade diagnostic, the other rows from the re-based table, the verdict recomputed with the S5 band).  Nothing is measured here: every
number comes from ``logs/l5_twoway/t64/long/rebase/table.json`` + ``logs/l5_twoway/t65/table.json`` (production) and ``logs/l5_twoway/t68/{long,nodal}_<v>/`` (the three runs); the bands are those of ``l5tw_t5_core``.
"""

from __future__ import annotations

import argparse
import json
import math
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
EXIT_GATE_FAILED = 3
LEVER_SPLIT_GATE = "strip_torque_nodal_weights"  # reported, not a refusal (README T69 3, G-N): the name the nodal tables record it under
N_BLADES = 3
LEVER_OWN_TOL = 2e-3  # |3 Q_nodal(snapshot-mean lever block) / flexible nodal torque(revolution mean) - 1|: +2.5e-4 .. +2.9e-4 in the four stored tables, -1.1e-2 .. -3.3e-2 in the T65 blocks copied into the T68 tables


def _finite(**values) -> None:
    bad = {k: v for k, v in values.items() if not math.isfinite(v)}
    if bad:
        raise ValueError(f"non-finite input {bad}: there is no class for a non-measurement")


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
    """README 8 R1: ratio of the coupled shift to the replay shift; a non-finite input raises (a NaN ratio would fall through every threshold to "SAME SIGN, LARGER")."""
    _finite(shift=shift, replay=replay)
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
    (each table's own, so the run's ``measure`` step must have been read); >= 0.8 the term, 0.5-0.8 partly, else not shown to be.  The thresholds and class names are the pre-set ones; ``overshoot`` is ``True`` for a share
    above 1 (the term is larger than the change it is a share of: not a meaningful share, README 9.4 box run), and a non-finite input raises."""
    lp, lr = prod_table["lever"], run_table["lever"]
    dd = lr["definition_gap_D2_pp"] - lp["definition_gap_D2_pp"]
    dr = lr["components"]["radial_force_effect_pp"] - lp["components"]["radial_force_effect_pp"]
    dl = lr["effect_on_D1_D2"]["effect_pp"] - lp["effect_on_D1_D2"]["effect_pp"]
    _finite(delta_definition_gap_pp=dd, delta_radial_pp=dr, delta_lever_pp=dl)
    share = dr / dd if dd else None
    cls = "NOT SHOWN TO BE" if share is None or share < SHARE_PARTLY else ("PARTLY" if share < SHARE_TERM else "THE RADIAL-FORCE TERM")
    return {"delta_definition_gap_pp": dd, "delta_radial_pp": dr, "delta_lever_pp": dl, "share": share, "class": cls, "overshoot": bool(share is not None and share > 1.0)}


def _lim(x: float) -> str:
    return f"{x:.0e}".replace("e-0", "e-")


def strip_identity_text(g: dict) -> str:
    """The strip-identity gate as the contract words it (README T69 3, G-N): value against the pre-set limit, the recorded post-hoc limit beside it as not pre-set, reported only; the lever block is not a result when it exceeds the recorded limit."""
    pre = "PASSED" if g["preset_pass"] else "FAILED"
    rec = "PASS" if g["pass"] else "FAILED"
    return (f"max relative {g['max_rel']:.3e} = {pre} against the pre-set {_lim(g['preset_limit'])}; recorded {_lim(g['limit'])} (recorded, not pre-set): {rec}; reported only, not a refusal: it guards the lever split, not D1-D3"
            + ("" if g["pass"] else f"; the lever block is NOT to be read as a result (exceeds the recorded {_lim(g['limit'])})"))


def lever_split_guards(nodal_gates: dict) -> dict:
    """Per run, the recorded strip-identity gate as the table holds it (None when the run has none)."""
    return {run: (gates.get(LEVER_SPLIT_GATE) if isinstance(gates, dict) else None) for run, gates in nodal_gates.items()}


def failed_nodal_gates(nodal_gates: dict) -> dict[str, list[str]]:
    """Per run, the recorded gates whose ``pass`` is False, except the strip identity (``LEVER_SPLIT_GATE``: reported by :func:`lever_split_guards` and rendered, not a refusal); a run with no gates recorded is listed."""
    out = {}
    for run, gates in nodal_gates.items():
        if not isinstance(gates, dict):
            out[run] = ["nodal_gates absent"]
            continue
        failed = [name for name, g in gates.items() if name != LEVER_SPLIT_GATE and isinstance(g, dict) and g.get("pass") is False]
        if failed:
            out[run] = failed
    return out


def exit_code(failed: dict) -> int:
    return EXIT_GATE_FAILED if failed else 0


def foreign_lever_block(table: dict, production: dict, is_production: bool = False) -> list[str]:
    """Reasons why the lever block of a nodal table is not the run's own (empty = own).  The tables record their own run, not the block's: the block is read against what the table holds -- (a) the snapshot-mean nodal torque
    of one blade times the blade count equals the table's flexible nodal torque (revolution mean) to ``LEVER_OWN_TOL``; (b) for another run than production its ``Q_nodal`` and ``Qr`` are not bit-identical to production's (a copy)."""
    lev = table["lever"]["flex_snapshot_means"]
    reasons = []
    rel = N_BLADES * lev["Q_nodal"] / table["values"]["flex"]["nodal"]["torque"] - 1.0
    if not abs(rel) <= LEVER_OWN_TOL:
        reasons.append(f"{N_BLADES} Q_nodal of the lever block is {rel:+.3e} of the table's flexible nodal torque (limit {LEVER_OWN_TOL}): the block belongs to another field")
    if not is_production:
        pl = production["lever"]["flex_snapshot_means"]
        if lev["Q_nodal"] == pl["Q_nodal"] and lev["Qr"] == pl["Qr"]:
            reasons.append(f"Q_nodal {lev['Q_nodal']} and Qr {lev['Qr']} are identical to production's: the lever block is a copy of the T65 one (README 8.2)")
    return reasons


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


def render_gates(nodal_gates: dict, lever_blocks: dict | None = None) -> str:
    """The recorded nodal gates of every run (PASS / FAIL with the values) and, when given, whether the run's lever block is its own."""
    L = ["", "## Nodal gates of each run (as recorded in `nodal_<run>/table.json`; a FAIL is reported, the products are still written, exit code " + str(EXIT_GATE_FAILED) + "; the strip identity is reported only, no exit code)", "", "| run | gate | state | values |", "|---|---|---|---|"]
    for run, gates in nodal_gates.items():
        if not isinstance(gates, dict):
            L.append(f"| {run} | nodal_gates absent | FAIL | no gates recorded in the table |")
            continue
        for name, g in gates.items():
            if name == LEVER_SPLIT_GATE and isinstance(g, dict):
                L.append(f"| {run} | {name} | REPORTED | {strip_identity_text(g)} |")
            elif isinstance(g, dict):
                vals = ", ".join(f"{k} {v:.3g}" if isinstance(v, float) else f"{k} {v}" for k, v in g.items() if k != "pass")
                L.append(f"| {run} | {name} | {'PASS' if g.get('pass') else 'FAIL'} | {vals} |")
            else:
                L.append(f"| {run} | {name} | - | {g:.3g} |")
    if lever_blocks is not None:
        L += ["", "Lever block of each run's table against the table's own fields: " + "; ".join(f"{n}: " + ("own" if not r else "NOT OWN (" + " / ".join(r) + ")") for n, r in lever_blocks.items()), ""]
    return "\n".join(L) + "\n"


def render_radial(r_qr: dict) -> str:
    """R-Qr of the three runs; ``OVERSHOOT`` marks a share above 1 beside the pre-set class (the class is not renamed)."""
    L = ["", "## Radial-force share of the definition-gap change (README 8.2 R-Qr; classes pre-set: >= 0.8 the term, 0.5-0.8 partly, else not shown to be)", "", "| run | change of the definition gap (pp) | change of the radial-force term (pp) | share | class | flag |", "|---|---|---|---|---|---|"]
    for n, r in r_qr.items():
        share = "n/a" if r["share"] is None else f"{r['share']:.3f}"
        L.append(f"| {n} | {r['delta_definition_gap_pp']:+.4f} | {r['delta_radial_pp']:+.4f} | {share} | {r['class']} | " + ("OVERSHOOT: share > 1, not a meaningful share" if r["overshoot"] else "-") + " |")
    return "\n".join(L) + "\n"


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
    ap.add_argument("--src", type=Path, default=None, help="directory the inputs are read from (default: --out)")
    ap.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t68")
    a = ap.parse_args(argv)
    src = a.out if a.src is None else a.src
    runs, gates, tables = {}, {}, {}
    for n in RUNS:
        rebase, nodal = _load(src, n)
        tables[n] = nodal
        runs[n] = rows_of(rebase, nodal)
        gates[n] = {"ccblade_column_vs_long_read": ccblade_gate(rebase["rows"], nodal), "nodal_gates": nodal.get("gates")}
        if gates[n]["ccblade_column_vs_long_read"] > CCB_GATE_LIMIT:
            raise ValueError(f"run {n}: the CCBlade column of the nodal table differs from the long read by {gates[n]['ccblade_column_vs_long_read']:.3g} (limit {CCB_GATE_LIMIT})")
    scan = json.load(open(src / "follow_scan.json"))
    prod = runs["production"]
    nod = {n: {r["id"]: r for r in rows if r["definition"] == INV.DEF_NODAL} for n, rows in runs.items()}
    r1 = {}
    for d in ("D1", "D3"):
        sh, rep = nod["follow"][d]["ours"] - nod["production"][d]["ours"], replay_shift(scan, d)
        r1[d] = {"coupled_shift_pp": sh, "replay_shift_pp": rep, "ratio": sh / rep, "class": shift_class(sh, rep)}
    both_inside = {s: all(nod["follow"][d][f"verdict_{s}"] == "PASS" for d in ("D1", "D3")) for s in ("q0", "stored")}
    lever_blocks = {n: foreign_lever_block(tables[n], tables["production"], is_production=(n == "production")) for n in RUNS}
    failed = failed_nodal_gates({n: g["nodal_gates"] for n, g in gates.items()})
    for n, reasons in lever_blocks.items():
        if reasons:
            failed.setdefault(n, []).append("lever block is not the run's own")
    doc = {"gates": gates, "lever_block_foreign_reasons": lever_blocks, "failed_gates": failed, "lever_split_guard": lever_split_guards({n: g["nodal_gates"] for n, g in gates.items()}), "rows": runs,
           "colour_changes": {n: colour_changes(prod, runs[n]) for n in RUNS[1:]},
           "key_shifts": {n: key_shifts(prod, runs[n]) for n in RUNS[1:]},
           "R1": {"rows": r1, "D1_and_D3_both_inside_band": both_inside},
           "R2": r2_box(prod, runs["box"]),
           "R3": interaction(prod, runs["box"], runs["follow"], runs["both"]),
           "R_Qr": {n: radial_share(tables["production"], tables[n]) for n in RUNS[1:]},
           "red_everywhere": {s: red_everywhere(runs, s) for s in SETS}}
    md = render(runs) + render_radial(doc["R_Qr"]) + render_gates({n: g["nodal_gates"] for n, g in gates.items()}, lever_blocks)
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "coupled.json").write_text(json.dumps(doc, indent=1))
    (a.out / "coupled.md").write_text(md)
    print(md)
    if failed:
        print(f"FAILED GATES (exit {EXIT_GATE_FAILED}): {failed}", file=sys.stderr)
    return exit_code(failed)


if __name__ == "__main__":
    raise SystemExit(main())
