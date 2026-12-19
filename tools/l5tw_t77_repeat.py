"""L5 T77 (odd/tasks/l5-two-way.md S5 S6 S11; README logs/l5_twoway/t77/README.md section 2): the S5 rows of the T77 run (second N20 production run, snapshot HEAD 1d906bfa) against run 11790528 (first N20 production run, snap60).

    scripts/aeroenv.sh python -I tools/l5tw_t77_repeat.py [--ref-rebase logs/l5_twoway/t64/long/rebase/table.json] [--ref-nodal logs/l5_twoway/t65/table.json]
        [--new-rebase logs/l5_twoway/t77/long/rebase/table.json] [--new-nodal logs/l5_twoway/t77/nodal/table.json] [--health logs/l5_twoway/t77/health.json]
        [--rigid logs/l5_twoway/t77/rigid_cone_N20_t77.json] [--out logs/l5_twoway/t77/repeat] [--no-gates]
        -> OUT/repeat_table.md and OUT/repeat_table.json

Nothing is measured here.  Rows are the inventory's (``l5tw_t68_inventory.build``), paired by (id, definition) as in ``l5tw_t69_mesh``; the references (stored, q0, loose) of a row must be the same number in the two tables (``REF_TOL``).
PRE-SET READING (README section 2, fixed before any T77 number): ``delta_r = q_T77 - q_11790528`` in the row's unit (D rows pp); ``B_r`` = the S6 band of the row = 1 % of ``|q_11790528|`` (D rows 0.2 pp), the reference of the band being the 11790528 value
so the test does not move with the T77 value; the assumption "N20 at snap60 and N15 / N30 at HEAD are one code revision" HOLDS for the row iff ``|delta_r| <= 0.1 B_r`` (boundary included), else it is REFUTED for the row.  ``|delta_r|`` is the COMBINED effect of code revision,
allocation and run-to-run scatter: it does not separate them.  ``u_e,r = |delta_r|`` (the term (e) of the T74 budget, without the 1 / sqrt 2 of the one-pair estimator); ``|delta_r| / sqrt 2`` is printed beside as information, not used.
Gates (README 3), read from the files; a gate that fails is reported as failed and the numbers it guards are not read: the health file, read FIRST, must be the 6000-window one and HEALTHY, and its ``new.run`` / ``ref.run`` the new and the reference nodal tables' runs (exit 3);
exit 4 (no table written, an earlier ``repeat_table.*`` in OUT removed at the start) when the node / element counts are not the N20 fluid coupling subset's (33091 / 33138), the CCBlade column differs from the new long read, a gate of either nodal table failed or is not recorded
(the STRIP IDENTITY is reported, not a refusal, as in T69 G-N), the long read and the nodal table of a side record different runs (or none), or the new tables are the reference ones (same run, same files).  ``--no-gates`` reads the tables only and says so in the header.
Exit codes: 0 read (a REFUTED row is a result, not a failure); 3 NOT HEALTHY / wrong health file; 4 a gate failed.  The default OUT is the T77 directory: this tool never writes under ``logs/l5_twoway/t69``.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t68_coupled as K  # noqa: E402
import l5tw_t68_inventory as INV  # noqa: E402
import l5tw_t69_mesh as M69  # noqa: E402

HOLD_SHARE = 0.1  # README 2 (a): HOLDS iff |delta_r| <= 0.1 B_r
D_IDS = M69.D_IDS
SETS = INV.SETS
REF_TOL = M69.REF_TOL
RIGID_COUNTS = (33091, 33138)  # nodes, elements of the N20 fluid coupling subset (README 1.1, G-M)
HEALTH_WINDOWS = M69.HEALTH_WINDOWS
DEFAULT_OUT = REPO / "logs/l5_twoway/t77/repeat"


class NotHealthy(Exception):
    pass


def band(row_id: str, q_ref: float) -> tuple[float, str]:
    """``(B_r, unit)``: 0.2 pp for D1-D3; for the others ``MESH_BAND_PCT`` % of ``|q_11790528|``, in the row's own unit (the returned unit is then "%": how the band is defined, not the unit of B) (``l5tw_t5_core`` S6 bands; the band is that of the reference run's value)."""
    if row_id in D_IDS:
        return C5.MESH_BAND_PP, "pp"
    return C5.MESH_BAND_PCT / 100.0 * abs(q_ref), "%"


def build(rows_ref: list[dict], rows_new: list[dict]) -> list[dict]:
    """One entry per row of the reference table, in its order; the two tables must hold the same rows and the same references."""
    for label, rows in (("reference", rows_ref), ("new", rows_new)):
        keys = [M69._key(r) for r in rows]
        dup = sorted({k for k in keys if keys.count(k) > 1})
        if dup:
            raise ValueError(f"duplicate (id, definition) rows in the {label} table: {dup}")
    by_new = {M69._key(r): r for r in rows_new}
    if set(by_new) != {M69._key(r) for r in rows_ref}:
        missing = sorted(set(by_new) ^ {M69._key(r) for r in rows_ref})
        raise ValueError(f"the reference and the new tables hold different rows: {missing} (row {missing[0][0]})")
    out = []
    for a in rows_ref:
        b = by_new[M69._key(a)]
        for s in SETS:
            if abs(a[s] - b[s]) > REF_TOL * max(abs(a[s]), 1.0):
                raise ValueError(f"row {a['id']} ({a['definition']}): the {s} reference differs between the two tables ({a[s]} against {b[s]})")
        delta = b["ours"] - a["ours"]
        B, unit = band(a["id"], a["ours"])
        out.append({"id": a["id"], "name": a["name"], "unit": a["unit"], "definition": a["definition"], "q_ref": a["ours"], "q_new": b["ours"], "delta": delta, "band": B, "band_unit": unit,
                    "ratio": abs(delta) / B, "verdict": "HOLDS" if abs(delta) <= HOLD_SHARE * B else "REFUTED", "u_e": abs(delta), "u_e_over_sqrt2": abs(delta) / math.sqrt(2.0),
                    "verdict_q0_ref": a["verdict_q0"], "verdict_q0_new": b["verdict_q0"]})
    return out


def summary(rows: list[dict]) -> dict:
    refuted = [[r["id"], r["definition"]] for r in rows if r["verdict"] == "REFUTED"]
    return {"n": len(rows), "holds": sum(r["verdict"] == "HOLDS" for r in rows), "refuted": refuted, "any_refuted": bool(refuted)}


def require_healthy(path: Path) -> dict:
    """The health verdict of the T77 run (``tools/l5tw_t61_health.py --windows 6000 --out``); NOT HEALTHY is refused: its rows are not read (README 3, G-H)."""
    d = json.loads(Path(path).read_text())
    if d.get("windows_expected") != HEALTH_WINDOWS:
        raise NotHealthy(f"NOT HEALTHY ({path}): the health file is for {d.get('windows_expected')} windows, the 60 s read needs {HEALTH_WINDOWS}; the T77 rows are not read")
    v = d["verdict"]
    if not v["healthy"]:
        raise NotHealthy(f"NOT HEALTHY ({path}): {json.dumps(v)}; the T77 rows are not read")
    return v


def input_runs(health_path: Path | None, nd_ref: dict, nd_new: dict, rebase_ref: Path, rebase_new: Path) -> dict:
    h_new, h_ref = M69.health_runs(health_path) if health_path is not None else (None, None)
    return {"health_new": h_new, "health_ref": h_ref, "ref_nodal": nd_ref.get("run"), "ref_long": M69.long_read_run(rebase_ref), "new_nodal": nd_new.get("run"), "new_long": M69.long_read_run(rebase_new)}


def require_table_runs(runs: dict) -> None:
    """Long read and nodal table of each side record a run and the same one (:class:`M69.RunMismatch`)."""
    for side in ("ref", "new"):
        nod, lng = runs[f"{side}_nodal"], runs[f"{side}_long"]
        if nod is None or lng is None:
            raise M69.RunMismatch(f"{side}: the {'nodal table' if nod is None else 'long read (report.json base.runs.n20.run_dir)'} records no run (nodal table run {nod}, long read {lng})")
        if not M69._same(nod, lng):
            raise M69.RunMismatch(f"{side}: the nodal table is of run {nod}, the long read (report.json base.runs.n20.run_dir) of run {lng}")


def require_health_runs(runs: dict) -> None:
    for key, side, what in (("health_new", "new_nodal", "new.run"), ("health_ref", "ref_nodal", "ref.run")):
        if runs[key] is None:
            raise NotHealthy(f"NOT HEALTHY: the health file records no {what}: it cannot be shown to belong to the {side[:3]} tables")
        if not M69._same(runs[key], runs[side]):
            raise NotHealthy(f"NOT HEALTHY: the health file's {what} is {runs[key]}, the {side[:3]} tables are of run {runs[side]}; the health verdict is not that of the run read")


def require_distinct(nd_ref: dict, nd_new: dict, files_ref: tuple[Path, Path], files_new: tuple[Path, Path]) -> None:
    try:
        M69.require_distinct_runs(nd_ref, nd_new, files_ref, files_new)
    except M69.NotDistinct as e:
        raise M69.NotDistinct(str(e).replace("N30", "new").replace("N20", "reference")) from e


def mesh_gate(rigid_json: Path) -> dict:
    """G-M: the participant has the node / element count of the N20 fluid coupling subset."""
    d = json.loads(Path(rigid_json).read_text())
    got = (d["nodes"], d["elements"])
    return {"nodes": got[0], "elements": got[1], "expected": list(RIGID_COUNTS), "pass": got == RIGID_COUNTS}


def render_reported(reported: dict) -> list[str]:
    L = []
    f = lambda v: "not recorded" if v is None else f"{v:.3e}"  # noqa: E731
    for side, label in (("ref", "reference (11790528)"), ("new", "T77")):
        r = reported[side]
        g = r[K.LEVER_SPLIT_GATE]
        L.append(f"Strip identity of the {label} nodal table (lever split guard, reported, not a refusal): " + ("not recorded" if g is None else K.strip_identity_text(g)) + ".")
        L.append(f"Consistency values of the {label} nodal table (recorded, no pre-set limit): rigid-twin omega |P / (Q omega) - 1| = {f(r['omega_rigid'])}; flexible power / (omega x blades x torque) - 1 = {f(r['flex_power_over_omega_blades_torque'])}.")
    return L


def render(rows: list[dict], gates: dict | None, runs: dict, reported: dict) -> str:
    L = []
    if gates is None:
        L += ["**GATES NOT CHECKED (--no-gates): health, mesh counts, nodal gates, CCBlade column and distinctness of the runs were not verified; this is not a result.**", ""]
    L += [(f"# L5 T77: the S5 rows of the T77 run against run 11790528 (both N20, production); PRE-SET reading (README logs/l5_twoway/t77/README.md section 2): delta = T77 - 11790528, B = S6 band of the row (1 % of |11790528 value|, D rows 0.2 pp), "
          f"HOLDS iff |delta| <= {HOLD_SHARE} B, else REFUTED; |delta| is the combined effect of code revision, allocation and run-to-run scatter (not separable)."), "",
          "Runs (as recorded): " + "; ".join(f"{k} {v}" for k, v in runs.items()) + ".", *render_reported(reported), "",
          "| id | definition | 11790528 | T77 | delta | B | unit | abs(delta)/B | verdict | u_e = abs(delta) | abs(delta)/sqrt2 (info) | q0 verdict 11790528 -> T77 |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['id']} | {r['definition']} | {r['q_ref']:+.6g} | {r['q_new']:+.6g} | {r['delta']:+.4g} | {r['band']:.4g} | {r['band_unit'] if r['band_unit'] == 'pp' else r['unit']} | {r['ratio']:.4f} | {r['verdict']} | {r['u_e']:.4g} | {r['u_e_over_sqrt2']:.4g} | "
                 f"{r['verdict_q0_ref']} -> {r['verdict_q0_new']} |")
    s = summary(rows)
    L += ["", f"{s['holds']} of {s['n']} rows HOLD; REFUTED: " + ("none" if not s["refuted"] else "; ".join(f"{i} ({d})" for i, d in s["refuted"]))]
    if gates is not None:
        L += ["", "Gates read from the files: " + json.dumps(gates, default=str)]
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ref-rebase", type=Path, default=REPO / "logs/l5_twoway/t64/long/rebase/table.json")
    ap.add_argument("--ref-nodal", type=Path, default=REPO / "logs/l5_twoway/t65/table.json")
    ap.add_argument("--new-rebase", type=Path, default=REPO / "logs/l5_twoway/t77/long/rebase/table.json")
    ap.add_argument("--new-nodal", type=Path, default=REPO / "logs/l5_twoway/t77/nodal/table.json")
    ap.add_argument("--health", type=Path, default=REPO / "logs/l5_twoway/t77/health.json")
    ap.add_argument("--rigid", type=Path, default=REPO / "logs/l5_twoway/t77/rigid_cone_N20_t77.json")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--no-gates", action="store_true", help="read the tables only (no health, mesh, nodal-gate or CCBlade-column check)")
    a = ap.parse_args(argv)
    for name in ("repeat_table.md", "repeat_table.json"):  # a refusal (or any failure) leaves no table of an earlier invocation behind
        if (a.out / name).exists():
            print(f"removing the earlier {a.out / name}", file=sys.stderr)
            (a.out / name).unlink()
    health = None
    if not a.no_gates:  # first: an unhealthy run has no tables to read
        try:
            health = require_healthy(a.health)
            for what, run in zip(("new.run", "ref.run"), M69.health_runs(a.health), strict=True):
                if run is None:
                    raise NotHealthy(f"NOT HEALTHY ({a.health}): the health file records no {what}: it cannot be shown to be the run of the tables")
        except NotHealthy as e:
            print(e, file=sys.stderr)
            return 3
    rb_ref, nd_ref = json.loads(a.ref_rebase.read_text()), json.loads(a.ref_nodal.read_text())
    rb_new, nd_new = json.loads(a.new_rebase.read_text()), json.loads(a.new_nodal.read_text())
    reported = {"ref": M69.reported_gates(nd_ref), "new": M69.reported_gates(nd_new)}
    runs = input_runs(a.health, nd_ref, nd_new, a.ref_rebase, a.new_rebase)
    gates = None
    if not a.no_gates:
        try:
            require_table_runs(runs)
        except M69.RunMismatch as e:
            print(f"gate failed: {e}; the numbers it guards are not read", file=sys.stderr)
            return 4
        try:
            require_health_runs(runs)
        except NotHealthy as e:
            print(e, file=sys.stderr)
            return 3
        try:
            require_distinct(nd_ref, nd_new, (a.ref_rebase, a.ref_nodal), (a.new_rebase, a.new_nodal))
        except M69.NotDistinct as e:
            print(f"gate failed: {e}; the numbers it guards are not read", file=sys.stderr)
            return 4
        ccb = K.ccblade_gate(rb_new["rows"], nd_new)
        gates = {"health": health, "mesh_new": mesh_gate(a.rigid), "ccblade_column_vs_long_read": ccb, "ccblade_column_limit": K.CCB_GATE_LIMIT, "nodal_gates": nd_new.get("gates"),
                 "nodal_failed_gates": {"ref": M69.nodal_failed_gates(nd_ref), "new": M69.nodal_failed_gates(nd_new)}}
        if not gates["mesh_new"]["pass"] or ccb > K.CCB_GATE_LIMIT or gates["nodal_failed_gates"]["ref"] or gates["nodal_failed_gates"]["new"]:
            print(f"gate failed: {json.dumps({k: gates[k] for k in ('mesh_new', 'ccblade_column_vs_long_read', 'nodal_failed_gates')}, default=str)}; the numbers it guards are not read", file=sys.stderr)
            return 4
    rows = build(INV.build(rb_ref["rows"], nd_ref), INV.build(rb_new["rows"], nd_new))
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "repeat_table.json").write_text(json.dumps({"rule": {"HOLD_SHARE": HOLD_SHARE}, "rows": rows, "summary": summary(rows), "gates": gates, "runs": runs, "reported_gates": reported}, indent=1, default=str))
    (a.out / "repeat_table.md").write_text(render(rows, gates, runs, reported))
    print((a.out / "repeat_table.md").read_text())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
