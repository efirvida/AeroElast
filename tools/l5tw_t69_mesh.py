"""L5 T69 (odd/tasks/l5-two-way.md S5 S6 S11; README logs/l5_twoway/t69/README.md section 2): the S5 rows at N20 (run 11790528) and N30 (the T69 run), the N20-N30 change of each row against the S6 band and against the row's gap to q0.

    scripts/aeroenv.sh python -I tools/l5tw_t69_mesh.py [--n20-rebase logs/l5_twoway/t64/long/rebase/table.json] [--n20-nodal logs/l5_twoway/t65/table.json]
        [--n30-rebase logs/l5_twoway/t69/long/rebase/table.json] [--n30-nodal logs/l5_twoway/t69/nodal/table.json] [--health logs/l5_twoway/t69/health.json]
        [--rigid logs/l5_twoway/t69/rigid_cone_N30_t69.json] [--out logs/l5_twoway/t69] [--no-gates]
        -> OUT/mesh_table.md and OUT/mesh_table.json

Nothing is measured here.  Rows are the inventory's (``l5tw_t68_inventory.build``: D1-D3 nodal with the CCBlade diagnostic, the other rows from the re-based table, verdict recomputed with the S5 band), paired by (id, definition).
PRE-SET RULE (README 2, fixed before the N30 run): change ``c = N30 - N20``, gap ``g = N20 - q0`` (row units, D rows in pp), ``rho = |c| / |g|``; a row RED against q0 at N20 in the reported definition is MESH-DEPENDENT iff
``rho > MESH_X`` (0.25, strict), else NOT MESH-DEPENDENT; direction TOWARD q0 iff ``c * g < 0``; CLOSES iff TOWARD and ``rho >= CLOSE_SHARE`` (0.8).  The S6 band (1 % of the N30 value, D rows 0.2 pp) is printed for every row.
The same arithmetic is printed for every row and every reference set; only the RED reported rows against q0 get a class.  Gates read from the files (README 3: a gate that fails is reported as failed and the numbers it guards are not read as results): the health file, read FIRST, must be the 6000-window one (``windows_expected``) and HEALTHY, else exit 3;
exit 4 (no class emitted, no mesh_table.* left in OUT, an earlier one is removed at the start) when the N30 node / element counts are not the merged mesh's, the CCBlade column differs from the N30 long read, any gate of the N20 or N30
nodal table failed (``pass`` false in ``gates`` or the CCBlade-column gate) or a nodal table records no ``gates`` at all, or the N30 tables are the N20 ones (same run recorded in the nodal tables, or the same files).  The STRIP IDENTITY (K.LEVER_SPLIT_GATE) is NOT a refusal here (README 3, G-N: it guards the lever split, not the D1-D3 values): it is printed in the header as FAILED against the pre-set 1e-9 with the recorded 1e-6
beside it, and recorded in ``mesh_table.json["reported_gates"]``, as are the omega consistency values of each nodal table ("recorded, no pre-set limit").  ``--no-gates`` reads the tables
only and says so in the header of the rendered table.
Every input of a side names the SAME run (paths compared resolved), recorded in ``mesh_table.json["runs"]`` and printed in the header: health ``new.run`` = the N30 nodal table's ``run`` = the N30 long read's run, health ``ref.run`` =
the N20 nodal table's ``run`` = the N20 long read's run.  A long read's run is ``base.runs.n20.run_dir`` of its ``report.json`` (``<long>/report.json``, one level above ``<long>/rebase/table.json``, which records no run; the report
tool's principal label ``n20`` is the run read).  A health file without ``new.run`` / ``ref.run``, or that disagrees with the tables: exit 3 (the missing run before the tables are loaded); a table that disagrees with the table it is
read with, or a long read / nodal table without a run: exit 4 (decided first, so a health file that agrees with the right table is not blamed).
Exit codes: 0 read; 3 NOT HEALTHY / not the 6000-window health file / its runs missing or not the tables'; 4 a gate failed, N30 = N20, or the runs of the tables disagree.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t68_coupled as K  # noqa: E402
import l5tw_t68_inventory as INV  # noqa: E402

MESH_X = 0.25  # README 2: MESH-DEPENDENT iff |N30 - N20| > MESH_X |N20 - q0|
CLOSE_SHARE = 0.8  # README 2: CLOSES iff TOWARD q0 and the change is at least this share of the gap
D_IDS = ("D1", "D2", "D3")
SETS = INV.SETS
N30_COUNTS = (70681, 70756)  # nodes, elements of the merged N30 mesh (logs/l5_twoway/t22/rigid_cone_N30_t22.json)
REF_TOL = 1e-9  # the reference of a row must be the same number in the two tables (relative)
HEALTH_WINDOWS = 6000  # README G-H: the health read of the N30 run is the 60 s one (``l5tw_t61_health.py --windows 6000``); the 1000-window look is the start only


class NotHealthy(Exception):
    pass


class RunMismatch(Exception):
    """The long read and the nodal table of a side do not record the same run, or one records none."""


class NotDistinct(Exception):
    """The N30 tables are not shown to be a run other than the N20 one."""


def classify(gap: float, change: float) -> dict:
    """The pre-set rule on one row: ``rho``, direction (TOWARD / AWAY / NONE), ``closes`` and the class."""
    if gap == 0.0:
        raise ValueError("gap is zero: the rule has no meaning for a row that equals its reference")
    rho = abs(change) / abs(gap)
    direction = "NONE" if change == 0.0 else ("TOWARD" if change * gap < 0.0 else "AWAY")
    return {"rho": rho, "direction": direction, "closes": direction == "TOWARD" and rho >= CLOSE_SHARE,
            "class": "MESH-DEPENDENT" if rho > MESH_X else "NOT MESH-DEPENDENT"}


def s6(row_id: str, q20: float, q30: float) -> tuple[float, str, bool]:
    """``(N30 - N20, unit, inside the S6 band)``: pp and 0.2 pp for D1-D3, % of |N30| and 1 % for the others (``l5tw_t5_core`` bands)."""
    if row_id in D_IDS:
        return q30 - q20, "pp", C5.delta_band(q20, q30)[1] == "CONVERGED"
    return 100.0 * (q30 - q20) / abs(q30), "%", C5.mesh_band(q20, q30)[1] == "CONVERGED"


def _key(r: dict) -> tuple[str, str]:
    return r["id"], r["definition"]


def build(rows20: list[dict], rows30: list[dict]) -> list[dict]:
    """One entry per row of the N20 table, in its order; the two tables must hold the same rows and the same references."""
    for label, rows in (("N20", rows20), ("N30", rows30)):
        keys = [_key(r) for r in rows]
        dup = sorted({k for k in keys if keys.count(k) > 1})
        if dup:
            raise ValueError(f"duplicate (id, definition) rows in the {label} table: {dup}")
    by30 = {_key(r): r for r in rows30}
    if set(by30) != {_key(r) for r in rows20}:
        missing = sorted(set(by30) ^ {_key(r) for r in rows20})
        raise ValueError(f"the N20 and N30 tables hold different rows: {missing} (row {missing[0][0]})")
    out = []
    for a in rows20:
        b = by30[_key(a)]
        for s in SETS:
            if abs(a[s] - b[s]) > REF_TOL * max(abs(a[s]), 1.0):
                raise ValueError(f"row {a['id']} ({a['definition']}): the {s} reference differs between the two tables ({a[s]} against {b[s]})")
        change = b["ours"] - a["ours"]
        pct_or_pp, unit, inside = s6(a["id"], a["ours"], b["ours"])
        sets = {}
        for s in SETS:
            gap = a["ours"] - a[s]
            d = classify(gap, change) if gap != 0.0 else {"rho": None, "direction": None, "closes": None, "class": None}
            sets[s] = {"gap": gap, "rho": d["rho"], "direction": d["direction"], "verdict_n20": a[f"verdict_{s}"], "verdict_n30": b[f"verdict_{s}"],
                       "colour_change": a[f"verdict_{s}"] != b[f"verdict_{s}"], "rel_n20": a[f"rel_{s}"], "rel_n30": b[f"rel_{s}"]}
        q0 = sets["q0"]
        graded = a["definition"] != INV.DEF_DIAG and a["verdict_q0"] == "RED"
        c = classify(q0["gap"], change) if graded else None
        out.append({"id": a["id"], "name": a["name"], "unit": a["unit"], "definition": a["definition"], "ours_n20": a["ours"], "ours_n30": b["ours"], "change": change,
                    "s6_change": pct_or_pp, "s6_unit": unit, "s6_inside": inside, "gap": q0["gap"], "rho": q0["rho"], "direction": q0["direction"], "sets": sets,
                    "class": c["class"] if c else None, "closes": c["closes"] if c else None})
    return out


def colour_changes(rows: list[dict]) -> list[dict]:
    """Rows whose verdict against a reference set differs between N20 and N30."""
    return [{"id": r["id"], "definition": r["definition"], "set": s, "from": r["sets"][s]["verdict_n20"], "to": r["sets"][s]["verdict_n30"]}
            for r in rows for s in SETS if r["sets"][s]["colour_change"]]


def require_healthy(path: Path) -> dict:
    """The health verdict of the N30 run (``tools/l5tw_t61_health.py --out``); NOT HEALTHY is refused: its rows are not read (README 3, G-H)."""
    d = json.loads(Path(path).read_text())
    if d.get("windows_expected") != HEALTH_WINDOWS:
        raise NotHealthy(f"NOT HEALTHY ({path}): the health file is for {d.get('windows_expected')} windows, the 60 s read needs {HEALTH_WINDOWS}; the N30 rows are not used for the mesh reading")
    v = d["verdict"]
    if not v["healthy"]:
        raise NotHealthy(f"NOT HEALTHY ({path}): {json.dumps(v)}; the N30 rows are not used for the mesh reading")
    return v


def nodal_failed_gates(table: dict) -> list[str]:
    """Gates of a nodal table (``l5tw_t65_nodal.py table``) that did not pass: ``gates absent`` when it records none; each dict of ``gates`` without ``pass: true`` except the strip identity (reported, :func:`reported_gates`; the float
    entries are consistency numbers), the CCBlade-column gate, and any name the table lists in ``failed_gates``."""
    if not table.get("gates"):
        return ["gates absent"]
    out = [k for k, g in table["gates"].items() if k != K.LEVER_SPLIT_GATE and isinstance(g, dict) and not g.get("pass", False)]
    if not table.get("gate_ccblade_column_vs_existing_table", {}).get("pass", False):
        out.append("ccblade_column_vs_existing_table")
    return out + [g for g in table.get("failed_gates", []) if g not in out]


def reported_gates(table: dict) -> dict:
    """What a nodal table records that is reported and not judged: the strip identity (as recorded) and the omega consistency values (no pre-set limit); None where absent."""
    g = table.get("gates") or {}
    return {K.LEVER_SPLIT_GATE: g.get(K.LEVER_SPLIT_GATE), "omega_rigid": g.get("omega_rigid"), "flex_power_over_omega_blades_torque": g.get("flex_power_over_omega_blades_torque")}


def render_reported(reported: dict) -> list[str]:
    """Header lines of the reported gates of each side."""
    L = []
    for side in ("n20", "n30"):
        r = reported[side]
        g = r[K.LEVER_SPLIT_GATE]
        L.append(f"Strip identity of the {side.upper()} nodal table (lever split guard, reported, not a refusal): " + ("not recorded" if g is None else K.strip_identity_text(g)) + ".")
        f = lambda v: "not recorded" if v is None else f"{v:.3e}"  # noqa: E731
        L.append(f"Consistency values of the {side.upper()} nodal table (recorded, no pre-set limit): rigid-twin omega |P / (Q omega) - 1| = {f(r['omega_rigid'])}; flexible power / (omega x blades x torque) - 1 = "
                 f"{f(r['flex_power_over_omega_blades_torque'])}.")
    return L


def require_distinct_runs(nd20: dict, nd30: dict, files20: tuple[Path, Path], files30: tuple[Path, Path]) -> None:
    """The nodal tables record their run: N30 must record one, and not the N20 one; the N30 files are not the N20 files (the re-based table records no run)."""
    r20, r30 = nd20.get("run"), nd30.get("run")
    if r20 is None or r30 is None:
        raise NotDistinct(f"a nodal table records no run (N20 {r20}, N30 {r30}): N30 cannot be shown to be another run than N20")
    if Path(r20).resolve() == Path(r30).resolve():
        raise NotDistinct(f"the N30 nodal table records the N20 run {r20}: the N20 and N30 tables are the same run")
    same = [str(b) for a, b in zip(files20, files30, strict=True) if Path(a).resolve() == Path(b).resolve()]
    if same:
        raise NotDistinct(f"the N30 table file is the N20 table file: {same}")


def _same(a: str, b: str) -> bool:
    return Path(a).resolve() == Path(b).resolve()


def health_runs(path: Path) -> tuple[str | None, str | None]:
    """``(new.run, ref.run)`` of the health file (``tools/l5tw_t61_health.py``: the run read and its reference); None for a field that is absent."""
    try:
        d = json.loads(Path(path).read_text())
        return d["new"].get("run"), d["ref"].get("run")
    except (OSError, ValueError, KeyError, AttributeError):
        return None, None


def long_read_run(rebase_table: Path) -> str | None:
    """The run of a long read: ``base.runs.n20.run_dir`` of ``report.json`` next to its ``rebase/`` directory (the re-based table itself records no run); None when the report or the field is absent."""
    try:
        return json.loads((Path(rebase_table).parent.parent / "report.json").read_text())["base"]["runs"]["n20"]["run_dir"]
    except (OSError, ValueError, KeyError, TypeError):
        return None


def input_runs(health_path: Path | None, nd20: dict, nd30: dict, rebase20: Path, rebase30: Path) -> dict:
    """The run recorded by each input (None where absent): health ``new.run`` / ``ref.run``, the nodal tables' ``run``, the long reads' run."""
    h_new, h_ref = health_runs(health_path) if health_path is not None else (None, None)
    return {"health_new": h_new, "health_ref": h_ref, "n20_nodal": nd20.get("run"), "n20_long": long_read_run(rebase20), "n30_nodal": nd30.get("run"), "n30_long": long_read_run(rebase30)}


def require_table_runs(runs: dict) -> None:
    """Long read and nodal table of each side record a run and the same one (:class:`RunMismatch`)."""
    for side in ("n20", "n30"):
        nod, lng = runs[f"{side}_nodal"], runs[f"{side}_long"]
        if nod is None or lng is None:
            raise RunMismatch(f"{side.upper()}: the {'nodal table' if nod is None else 'long read (report.json base.runs.n20.run_dir)'} records no run (nodal table run {nod}, long read {lng})")
        if not _same(nod, lng):
            raise RunMismatch(f"{side.upper()}: the nodal table (run) is of run {nod}, the long read (report.json base.runs.n20.run_dir) of run {lng}")


def require_health_runs(runs: dict) -> None:
    """The health file's run and reference run are the N30 and N20 tables' (:class:`NotHealthy`); the tables agree among themselves when this is called."""
    for key, side, what in (("health_new", "n30_nodal", "new.run"), ("health_ref", "n20_nodal", "ref.run")):
        if runs[key] is None:
            raise NotHealthy(f"NOT HEALTHY: the health file records no {what}: it cannot be shown to belong to the {side[:3].upper()} tables")
        if not _same(runs[key], runs[side]):
            raise NotHealthy(f"NOT HEALTHY: the health file's {what} is {runs[key]}, the {side[:3].upper()} tables are of run {runs[side]}; the health verdict is not that of the run read")


def mesh_gate(rigid_json: Path) -> dict:
    """G-M: the N30 participant has the node / element count of the merged N30 mesh."""
    d = json.loads(Path(rigid_json).read_text())
    got = (d["nodes"], d["elements"])
    return {"nodes": got[0], "elements": got[1], "expected": list(N30_COUNTS), "pass": got == N30_COUNTS}


def render_runs(runs: dict) -> str:
    return ("Runs (as recorded): N30 health new.run " + f"{runs['health_new']}; N30 nodal table {runs['n30_nodal']}; N30 long read {runs['n30_long']}.  "
            f"N20 health ref.run {runs['health_ref']}; N20 nodal table {runs['n20_nodal']}; N20 long read {runs['n20_long']}.")


def render(rows: list[dict], changes: list[dict], gates: dict | None, runs: dict | None = None, reported: dict | None = None) -> str:
    L = []
    if gates is None:
        L += ["**GATES NOT CHECKED (--no-gates): health, mesh counts, nodal gates, CCBlade column and N20 / N30 distinctness were not verified; this is not a result.**", ""]
    L += [f"# L5 T69: N20 (run 11790528) against N30 (T69 run), S5 rows; PRE-SET rule X = {MESH_X} (README logs/l5_twoway/t69/README.md section 2): MESH-DEPENDENT iff |N30 - N20| > {MESH_X} |N20 - q0|, CLOSES iff toward q0 and >= {CLOSE_SHARE}",
         "", *([render_runs(runs), ""] if runs else []), *([*render_reported(reported), ""] if reported else []), "Change = N30 - N20 in the row's unit (D rows pp), gap = N20 - q0, rho = |change| / |gap|; S6 = N20 against N30 inside 1 % of N30 (D rows 0.2 pp).  Class only for the rows RED against q0 at N20 in the reported definition.", "",
         "| id | definition | N20 | N30 | change | S6 change | S6 | gap (q0) | rho | direction | q0 N20 -> N30 | class |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        q = r["sets"]["q0"]
        rho = "-" if r["rho"] is None else f"{r['rho']:.3f}"
        cls = "-" if r["class"] is None else (r["class"] + (" (CLOSES)" if r["closes"] else ""))
        L.append(f"| {r['id']} | {r['definition']} | {r['ours_n20']:+.5g} | {r['ours_n30']:+.5g} | {r['change']:+.4g} | {r['s6_change']:+.3f} {r['s6_unit']} | {'inside' if r['s6_inside'] else 'OUTSIDE'} | "
                 f"{r['gap']:+.4g} | {rho} | {r['direction']} | {q['verdict_n20']} ({q['rel_n20']:+.2f} %) -> {q['verdict_n30']} ({q['rel_n30']:+.2f} %) | {cls} |")
    L += ["", "Colour changes N20 -> N30 (any row, any set): " + ("none" if not changes else "; ".join(f"{c['id']} ({c['definition']}, {c['set']}) {c['from']} -> {c['to']}" for c in changes))]
    L.append("Classes: " + "; ".join(f"{r['id']} {r['class']}" for r in rows if r["class"]))
    if gates is not None:
        L += ["", "Gates read from the files: " + json.dumps(gates, default=str)]
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n20-rebase", type=Path, default=REPO / "logs/l5_twoway/t64/long/rebase/table.json")
    ap.add_argument("--n20-nodal", type=Path, default=REPO / "logs/l5_twoway/t65/table.json")
    ap.add_argument("--n30-rebase", type=Path, default=REPO / "logs/l5_twoway/t69/long/rebase/table.json")
    ap.add_argument("--n30-nodal", type=Path, default=REPO / "logs/l5_twoway/t69/nodal/table.json")
    ap.add_argument("--health", type=Path, default=REPO / "logs/l5_twoway/t69/health.json")
    ap.add_argument("--rigid", type=Path, default=REPO / "logs/l5_twoway/t69/rigid_cone_N30_t69.json")
    ap.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t69")
    ap.add_argument("--no-gates", action="store_true", help="read the tables only (no health, mesh, nodal-gate or CCBlade-column check)")
    a = ap.parse_args(argv)
    for name in ("mesh_table.md", "mesh_table.json"):  # a refusal (or any failure) leaves no table of an earlier invocation behind
        if (a.out / name).exists():
            print(f"removing the earlier {a.out / name}", file=sys.stderr)
            (a.out / name).unlink()
    health = None
    if not a.no_gates:  # first: an unhealthy run has no tables to read
        try:
            health = require_healthy(a.health)
            for what, run in zip(("new.run", "ref.run"), health_runs(a.health), strict=True):
                if run is None:
                    raise NotHealthy(f"NOT HEALTHY ({a.health}): the health file records no {what}: it cannot be shown to be the run of the tables")
        except NotHealthy as e:
            print(e, file=sys.stderr)
            return 3
    rb20, nd20 = json.loads(a.n20_rebase.read_text()), json.loads(a.n20_nodal.read_text())
    rb30, nd30 = json.loads(a.n30_rebase.read_text()), json.loads(a.n30_nodal.read_text())
    reported = {"n20": reported_gates(nd20), "n30": reported_gates(nd30)}
    runs = input_runs(a.health, nd20, nd30, a.n20_rebase, a.n30_rebase)
    gates = None
    if not a.no_gates:
        try:
            require_table_runs(runs)
        except RunMismatch as e:
            print(f"gate failed: {e}; the numbers it guards are not read", file=sys.stderr)
            return 4
        try:
            require_health_runs(runs)
        except NotHealthy as e:
            print(e, file=sys.stderr)
            return 3
        try:
            require_distinct_runs(nd20, nd30, (a.n20_rebase, a.n20_nodal), (a.n30_rebase, a.n30_nodal))
        except NotDistinct as e:
            print(f"gate failed: {e}; the numbers it guards are not read", file=sys.stderr)
            return 4
        ccb = K.ccblade_gate(rb30["rows"], nd30)
        gates = {"health": health, "mesh_n30": mesh_gate(a.rigid), "ccblade_column_vs_long_read": ccb, "ccblade_column_limit": K.CCB_GATE_LIMIT, "nodal_gates": nd30.get("gates"),
                 "nodal_failed_gates": {"n20": nodal_failed_gates(nd20), "n30": nodal_failed_gates(nd30)}}
        if not gates["mesh_n30"]["pass"] or ccb > K.CCB_GATE_LIMIT or gates["nodal_failed_gates"]["n20"] or gates["nodal_failed_gates"]["n30"]:
            print(f"gate failed: {json.dumps({k: gates[k] for k in ('mesh_n30', 'ccblade_column_vs_long_read', 'nodal_failed_gates')}, default=str)}; the numbers it guards are not read", file=sys.stderr)
            return 4
    rows = build(INV.build(rb20["rows"], nd20), INV.build(rb30["rows"], nd30))
    changes = colour_changes(rows)
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "mesh_table.json").write_text(json.dumps({"rule": {"MESH_X": MESH_X, "CLOSE_SHARE": CLOSE_SHARE}, "rows": rows, "colour_changes": changes, "gates": gates, "runs": runs, "reported_gates": reported}, indent=1, default=str))
    (a.out / "mesh_table.md").write_text(render(rows, changes, gates, runs, reported))
    print((a.out / "mesh_table.md").read_text())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
