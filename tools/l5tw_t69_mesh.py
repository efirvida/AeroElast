"""L5 T69 (odd/tasks/l5-two-way.md S5 S6 S11; README logs/l5_twoway/t69/README.md section 2): the S5 rows at N20 (run 11790528) and N30 (the T69 run), the N20-N30 change of each row against the S6 band and against the row's gap to q0.

    scripts/aeroenv.sh python -I tools/l5tw_t69_mesh.py [--n20-rebase logs/l5_twoway/t64/long/rebase/table.json] [--n20-nodal logs/l5_twoway/t65/table.json]
        [--n30-rebase logs/l5_twoway/t69/long/rebase/table.json] [--n30-nodal logs/l5_twoway/t69/nodal/table.json] [--health logs/l5_twoway/t69/health.json]
        [--rigid logs/l5_twoway/t69/rigid_cone_N30_t69.json] [--out logs/l5_twoway/t69] [--no-gates]
        -> OUT/mesh_table.md and OUT/mesh_table.json

Nothing is measured here.  Rows are the inventory's (``l5tw_t68_inventory.build``: D1-D3 nodal with the CCBlade diagnostic, the other rows from the re-based table, verdict recomputed with the S5 band), paired by (id, definition).
PRE-SET RULE (README 2, fixed before the N30 run): change ``c = N30 - N20``, gap ``g = N20 - q0`` (row units, D rows in pp), ``rho = |c| / |g|``; a row RED against q0 at N20 in the reported definition is MESH-DEPENDENT iff
``rho > MESH_X`` (0.25, strict), else NOT MESH-DEPENDENT; direction TOWARD q0 iff ``c * g < 0``; CLOSES iff TOWARD and ``rho >= CLOSE_SHARE`` (0.8).  The S6 band (1 % of the N30 value, D rows 0.2 pp) is printed for every row.
The same arithmetic is printed for every row and every reference set; only the RED reported rows against q0 get a class.  Gates read from the files: the health verdict (a run NOT HEALTHY is refused, exit 3), the nodal gates of the N30 table, the
CCBlade column against the N30 long read, the N30 node / element counts.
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


class NotHealthy(Exception):
    pass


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
    v = json.loads(Path(path).read_text())["verdict"]
    if not v["healthy"]:
        raise NotHealthy(f"NOT HEALTHY ({path}): {json.dumps(v)}; the N30 rows are not used for the mesh reading")
    return v


def mesh_gate(rigid_json: Path) -> dict:
    """G-M: the N30 participant has the node / element count of the merged N30 mesh."""
    d = json.loads(Path(rigid_json).read_text())
    got = (d["nodes"], d["elements"])
    return {"nodes": got[0], "elements": got[1], "expected": list(N30_COUNTS), "pass": got == N30_COUNTS}


def render(rows: list[dict], changes: list[dict], gates: dict | None) -> str:
    L = [f"# L5 T69: N20 (run 11790528) against N30 (T69 run), S5 rows; PRE-SET rule X = {MESH_X} (README logs/l5_twoway/t69/README.md section 2): MESH-DEPENDENT iff |N30 - N20| > {MESH_X} |N20 - q0|, CLOSES iff toward q0 and >= {CLOSE_SHARE}",
         "", "Change = N30 - N20 in the row's unit (D rows pp), gap = N20 - q0, rho = |change| / |gap|; S6 = N20 against N30 inside 1 % of N30 (D rows 0.2 pp).  Class only for the rows RED against q0 at N20 in the reported definition.", "",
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
    rb20, nd20 = json.loads(a.n20_rebase.read_text()), json.loads(a.n20_nodal.read_text())
    rb30, nd30 = json.loads(a.n30_rebase.read_text()), json.loads(a.n30_nodal.read_text())
    gates = None
    if not a.no_gates:
        try:
            health = require_healthy(a.health)
        except NotHealthy as e:
            print(e, file=sys.stderr)
            return 3
        ccb = K.ccblade_gate(rb30["rows"], nd30)
        gates = {"health": health, "mesh_n30": mesh_gate(a.rigid), "ccblade_column_vs_long_read": ccb, "ccblade_column_limit": K.CCB_GATE_LIMIT, "nodal_gates": nd30.get("gates")}
        if not gates["mesh_n30"]["pass"] or ccb > K.CCB_GATE_LIMIT:
            print(f"gate failed: {json.dumps({k: gates[k] for k in ('mesh_n30', 'ccblade_column_vs_long_read')}, default=str)}; the numbers it guards are not read", file=sys.stderr)
            return 4
    rows = build(INV.build(rb20["rows"], nd20), INV.build(rb30["rows"], nd30))
    changes = colour_changes(rows)
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "mesh_table.json").write_text(json.dumps({"rule": {"MESH_X": MESH_X, "CLOSE_SHARE": CLOSE_SHARE}, "rows": rows, "colour_changes": changes, "gates": gates}, indent=1, default=str))
    (a.out / "mesh_table.md").write_text(render(rows, changes, gates))
    print((a.out / "mesh_table.md").read_text())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
