"""L5 T68 (odd/tasks/l5-two-way.md S5 S11): the inventory of the S5 rows on run 11790528 (step 1 of T68), assembled from the stored tables, nothing re-measured.

    scripts/aeroenv.sh python tools/l5tw_t68_inventory.py [--rebase logs/l5_twoway/t64/long/rebase/table.json] [--nodal logs/l5_twoway/t65/table.json] [--out logs/l5_twoway/t68]
        -> OUT/inventory.md and OUT/inventory.json

D1-D3 are the NODAL resultants at the deformed positions (user decision L169 b, T65 / L176) with CCBlade's integral kept as a diagnostic row; every other row is the re-based row of T64 (ours against
the stored OpenFAST set, the artefact-free q0 set of T44 and the loose-coupled corroboration).  The verdict of every row is recomputed with ``l5tw_t5_core.verdict`` (the S5 band, an input of nothing here)
and must equal the stored one, else ``ValueError``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402

SETS = ("stored", "q0", "loose")
DEF_CCB, DEF_NODAL, DEF_DIAG = "T64 table definition", "nodal at X+U (reported)", "CCBlade integral (diagnostic)"
KEYS = ("ours", "stored", "q0", "loose", "rel_stored", "rel_q0", "rel_loose", "verdict_stored", "verdict_q0", "verdict_loose", "gap_stored", "gap_q0")


def _check(row: dict) -> None:
    for s in SETS:
        v = C5.verdict(C5.pct(row["ours"], row[s]))
        if v != row[f"verdict_{s}"]:
            raise ValueError(f"row {row['id']} ({row['definition']}): stored verdict {row[f'verdict_{s}']} against the {s} set, recomputed {v} with the S5 band")


def build(rebase_rows: list[dict], t65_table: dict) -> list[dict]:
    """The inventory rows in the order of the re-based table; each D row is followed by its CCBlade diagnostic."""
    nodal, ccb = t65_table["rows"]["nodal"], t65_table["rows"]["ccb"]
    out = []
    for r in rebase_rows:
        base = {"id": r["id"], "name": r["name"], "unit": r["unit"]}
        if r["id"] in nodal:
            out.append(base | {"definition": DEF_NODAL} | {k: nodal[r["id"]][k] for k in KEYS})
            out.append(base | {"definition": DEF_DIAG} | {k: ccb[r["id"]][k] for k in KEYS})
        else:
            out.append(base | {"definition": DEF_CCB} | {k: r[k] for k in KEYS})
    for row in out:
        _check(row)
    return out


def red_ids(rows: list[dict]) -> dict[str, list[str]]:
    """Ids of the rows RED in each reference set (first occurrence order, no duplicates)."""
    out = {}
    for s in SETS:
        ids = []
        for r in rows:
            if r[f"verdict_{s}"] == "RED" and r["id"] not in ids:
                ids.append(r["id"])
        out[s] = ids
    return out


def render(rows: list[dict]) -> str:
    lines = ["| id | quantity | definition | ours | stored ref | q0 ref | error stored | verdict | error q0 | verdict | error loose | verdict |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['id']} | {r['name']} ({r['unit']}) | {r['definition']} | {r['ours']:+.5g} | {r['stored']:+.5g} | {r['q0']:+.5g} | {r['rel_stored']:+.3f} % | {r['verdict_stored']} | {r['rel_q0']:+.3f} % | "
                     f"{r['verdict_q0']} | {r['rel_loose']:+.3f} % | {r['verdict_loose']} |")
    red = red_ids([r for r in rows if r["definition"] != DEF_DIAG])
    lines += ["", "RED rows (reported definition): " + "; ".join(f"{s}: {', '.join(v) if v else 'none'}" for s, v in red.items())]
    return "\n".join(lines) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--rebase", type=Path, default=REPO / "logs/l5_twoway/t64/long/rebase/table.json")
    ap.add_argument("--nodal", type=Path, default=REPO / "logs/l5_twoway/t65/table.json")
    ap.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t68")
    a = ap.parse_args(argv)
    rows = build(json.load(open(a.rebase))["rows"], json.load(open(a.nodal)))
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "inventory.json").write_text(json.dumps(rows, indent=1))
    (a.out / "inventory.md").write_text(render(rows))
    print(render(rows))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
