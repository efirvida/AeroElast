"""L5 T118 (odd/tasks/l5-two-way.md S20): the OpenFAST 0R reference pair at the Trigaux point (9 m/s, 6.45 rpm, tilt -6, cone -4, gravity on).

Step A (T114, ``logs/l5_twoway/trigaux/STEP_A_RESULT.md``) ran the L5 q0 blade table (SONATA style 0R) FLEXIBLE only (case ``table0r_flex``); its rigid reference was the nominal rigid twin by the Step A
pre-set (a structural-only switch).  The user's decision (S20) is to judge our shell against "Paper y OpenFAST 0R, ambos", so the 0R reference needs its own rigid twin: this tool writes it
(``table0r_rigid`` = the 0R table with every BeamDyn stiffness matrix x1e3, masses unchanged, the recipe of ``tools/l5_twoway_openfast_deck.py``; everything else is the Step A nominal deck) and
reads the pair with Step A's own readers (``tools/l5tw_t114_trigaux_stepa``, imported, unchanged).

    scripts/aeroenv.sh python tools/l5tw_t118_ref0r.py decks     # writes $SCRATCH/l5_twoway/t118/ref0r/table0r_rigid (+ manifest in logs/l5_twoway/trigaux/step_b/)
    sbatch scripts/slurm/l5_t118_ref0r.sbatch                     # one OpenFAST case, sequana_cpu_dev
    scripts/aeroenv.sh python tools/l5tw_t118_ref0r.py means     # reads the pair -> logs/l5_twoway/trigaux/step_b/ref0r.json / .md
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5_twoway_openfast_deck as D  # noqa: E402
import l5tw_t114_trigaux_stepa as S  # noqa: E402

SCRATCH = S.SCRATCH
RUNS = SCRATCH / "l5_twoway/t118/ref0r"
STEP_A_RUNS = S.RUNS  # $SCRATCH/l5_twoway/t114: table0r_flex and nom_rigid live there
OUT = REPO / "logs/l5_twoway/trigaux/step_b"
CASE = "table0r_rigid"
RIGID_SCALE = 1.0e3  # tools/l5_twoway_openfast_deck.py --rigid-scale default
ROWS = ("flap", "edge", "torsion", "d_ct", "d_cp", "ct_rigid", "cp_rigid")


def write_table0r_rigid(base: Path = S.BASE, runs: Path = RUNS, tables: dict | None = None) -> dict:
    """Write ``runs/table0r_rigid``: the Step A nominal rigid deck with the blade table replaced by the 0R table x1e3 stiffness.  Returns the manifest record."""
    tables = S.TABLES if tables is None else tables
    rec = S.write_case(CASE, {"structure": "rigid", "switch": "table0r", "kind": "run"}, base=base, runs=runs, tables=tables)
    blade = runs / CASE / S.BLADE
    blade.write_text(D.scale_bd_stiffness(Path(tables["s0r"]).read_text(), RIGID_SCALE))
    rec["sha256"][S.BLADE] = S.sha256_file(blade)
    rec["blade_vs_base"] = f"the 0R table ({S.sha256_file(Path(tables['s0r']))}) with every stiffness matrix x{RIGID_SCALE:g}"
    return rec


def pair_report(flex: dict, rigid: dict, nom_rigid: dict, tmax: float = S.TMAX) -> dict:
    """Rows and gates of the 0R pair from ``S.read_case``-style records (flexible 0R, rigid 0R, and the Step A nominal rigid twin for comparison).

    Rows: tip flap, edge, torsion of the flexible run; delta CT / CP = the dimensional thrust and power ratios of the PAIR (Step A's definition); rigid CT / CP = OpenFAST's own channels of the 0R rigid twin.
    Gates as Step A's: G1 both runs complete, G2 every row settled (last four against previous four rotations within one fifth of its band), G3 the x1e3 blade deflects at most 0.1 m."""
    rows = {**S.row_values(flex, rigid), "ct_rigid": rigid["last"]["ct"], "cp_rigid": rigid["last"]["cp"]}
    prev = {**S.row_values(flex, rigid, "prev"), "ct_rigid": rigid["prev"]["ct"], "cp_rigid": rigid["prev"]["cp"]}
    g2 = {r: S.settled_gate(r, rows[r], prev[r]) for r in ROWS}
    complete = all(bool(x["terminated_normally"]) and x["t_end"] >= tmax - 1e-6 for x in (flex, rigid))
    vs_nom = {k: rigid["last"][k] / nom_rigid["last"][k] - 1.0 for k in ("thrust_N", "power_W", "ct", "cp")}
    return {
        "rows": rows,
        "rows_against_nominal_rigid": {**S.row_values(flex, nom_rigid), "ct_rigid": nom_rigid["last"]["ct"], "cp_rigid": nom_rigid["last"]["cp"]},
        "gates": {"G1_complete": complete, "G2_settled": {"ok": all(v["ok"] for v in g2.values()), "rows": g2}, "G3_rigid_residual": S.rigid_residual_gate(rigid["last"]["flap"])},
        "rigid_vs_nominal_rigid": vs_nom,
    }


def _read(name: str, runs: Path) -> dict:
    out = runs / name / "run.out"
    rec = S.read_case(out)
    rec["terminated_normally"] = S.terminated_normally(runs / name / "run.log")
    return rec


def cmd_decks(a) -> int:
    rec = write_table0r_rigid()
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "ref0r_deck_manifest.json").write_text(json.dumps({CASE: rec}, indent=1, sort_keys=True))
    print(f"deck {RUNS / CASE}; manifest {OUT / 'ref0r_deck_manifest.json'}")
    return 0


def cmd_means(a) -> int:
    flex, rigid, nom = _read("table0r_flex", STEP_A_RUNS), _read(CASE, RUNS), _read("nom_rigid", STEP_A_RUNS)
    rep = pair_report(flex, rigid, nom)
    stored = json.loads((REPO / "logs/l5_twoway/trigaux/step_a/means.json").read_text())["table0r_flex"]["last"]
    rep["flex_reread_vs_step_a_means"] = {k: flex["last"][k] - stored[k] for k in ("flap", "edge", "torsion", "thrust_N", "power_W")}
    rep["paper_BEM"] = {r: S.paper_value(r) for r in ROWS}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "ref0r.json").write_text(json.dumps(rep, indent=1))
    lines = ["# OpenFAST 0R pair at the Trigaux point (T118 reference side)", "", f"G1 {rep['gates']['G1_complete']}, G2 {rep['gates']['G2_settled']['ok']}, G3 {rep['gates']['G3_rigid_residual']}", "",
             "| row | 0R pair | 0R flexible against the NOMINAL rigid twin (Step A's treatment) | paper BEM [P] |", "|---|---:|---:|---:|"]
    for r in ROWS:
        lines.append(f"| {r} | {rep['rows'][r]:.6g} | {rep['rows_against_nominal_rigid'][r]:.6g} | {rep['paper_BEM'][r]:.6g} |")
    lines += ["", "0R rigid twin against the nominal rigid twin (relative): " + ", ".join(f"{k} {v:+.2e}" for k, v in rep["rigid_vs_nominal_rigid"].items()),
              "0R flexible re-read minus Step A means.json: " + ", ".join(f"{k} {v:+.1e}" for k, v in rep["flex_reread_vs_step_a_means"].items())]
    (OUT / "ref0r.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("decks").set_defaults(fn=cmd_decks)
    sub.add_parser("means").set_defaults(fn=cmd_means)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    sys.exit(main())
