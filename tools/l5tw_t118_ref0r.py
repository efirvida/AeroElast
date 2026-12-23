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
ROWS = ("flap", "edge", "torsion", "d_ct", "d_cp", "ct_rigid", "cp_rigid", "d_ct_n1", "d_cp_n1")  # d_*_n1: delta of the ratio of OpenFAST's own CT / CP channels


def write_table0r_rigid(base: Path = S.BASE, runs: Path = RUNS, tables: dict | None = None) -> dict:
    """Write ``runs/table0r_rigid``: the Step A nominal rigid deck with the blade table replaced by the 0R table x1e3 stiffness.  Returns the manifest record."""
    tables = S.TABLES if tables is None else tables
    rec = S.write_case(CASE, {"structure": "rigid", "switch": "table0r", "kind": "run"}, base=base, runs=runs, tables=tables)
    blade = runs / CASE / S.BLADE
    blade.write_text(D.scale_bd_stiffness(Path(tables["s0r"]).read_text(), RIGID_SCALE))
    rec["sha256"][S.BLADE] = S.sha256_file(blade)
    rec["blade_vs_base"] = f"the 0R table ({S.sha256_file(Path(tables['s0r']))}) with every stiffness matrix x{RIGID_SCALE:g}"
    return rec


def n1_deltas(flex: dict, rigid: dict, window: str = "last") -> dict[str, float]:
    """Flexible over rigid of OpenFAST's own ``RtAeroCt`` / ``RtAeroCp`` channels, % of rigid: their area is ``pi r_max^2`` of the INSTANTANEOUS blade, so it follows the deflected (and coned) blade and does not drop out
    (STEP_A_RESULT.md section 6: the definition in which the paper's deltas sit within 0.28 / 0.10 pp)."""
    f, r = flex[window], rigid[window]
    return {"d_ct_n1": 100.0 * (f["ct"] / r["ct"] - 1.0), "d_cp_n1": 100.0 * (f["cp"] / r["cp"] - 1.0)}


def n1_floors(means: dict) -> dict:
    """The Step A reproduction floor (draft section 2A: ``max(|nominal - paper|, bracket range)``) of the two N1 delta rows, from the stored Step A window means (``step_a/means.json``).

    The bracket cases are Step A's own (pairing as its pre-set: an aerodynamic switch has its own rigid twin, a structural one reuses the nominal rigid twin).  Step A computed this floor for the dimensional deltas only."""
    nom = n1_deltas(means["nom_flex"], means["nom_rigid"])
    cases: dict[str, dict] = {}
    for sw, spec in S.SWITCHES.items():
        if f"{sw}_flex" not in means or (spec["paired"] and f"{sw}_rigid" not in means):
            continue
        cases[sw] = n1_deltas(means[f"{sw}_flex"], means[f"{sw}_rigid" if spec["paired"] else "nom_rigid"])
    out = {}
    for row in ("d_ct_n1", "d_cp_n1"):
        vals = [nom[row]] + [c[row] for c in cases.values()]
        paper = S.paper_delta(row[2:4])
        out[row] = {"nominal": nom[row], "paper": paper, "spread": max(vals) - min(vals), "floor": max(abs(nom[row] - paper), max(vals) - min(vals)), "cases": {k: v[row] for k, v in cases.items()}}
    return out


def pair_report(flex: dict, rigid: dict, nom_rigid: dict, tmax: float = S.TMAX) -> dict:
    """Rows and gates of the 0R pair from ``S.read_case``-style records (flexible 0R, rigid 0R, and the Step A nominal rigid twin for comparison).

    Rows: tip flap, edge, torsion of the flexible run; delta CT / CP = the dimensional thrust and power ratios of the PAIR (Step A's definition); rigid CT / CP = OpenFAST's own channels of the 0R rigid twin.
    Gates as Step A's: G1 both runs complete, G2 every row settled (last four against previous four rotations within one fifth of its band), G3 the x1e3 blade deflects at most 0.1 m."""
    rows = {**S.row_values(flex, rigid), "ct_rigid": rigid["last"]["ct"], "cp_rigid": rigid["last"]["cp"], **n1_deltas(flex, rigid)}
    prev = {**S.row_values(flex, rigid, "prev"), "ct_rigid": rigid["prev"]["ct"], "cp_rigid": rigid["prev"]["cp"], **n1_deltas(flex, rigid, "prev")}
    g2 = {r: S.settled_gate(r, rows[r], prev[r]) for r in ROWS}
    complete = all(bool(x["terminated_normally"]) and x["t_end"] >= tmax - 1e-6 for x in (flex, rigid))
    vs_nom = {k: rigid["last"][k] / nom_rigid["last"][k] - 1.0 for k in ("thrust_N", "power_W", "ct", "cp")}
    return {
        "rows": rows,
        "rows_against_nominal_rigid": {**S.row_values(flex, nom_rigid), "ct_rigid": nom_rigid["last"]["ct"], "cp_rigid": nom_rigid["last"]["cp"], **n1_deltas(flex, nom_rigid)},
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
    rep["paper_BEM"] = {r: S.paper_value(r.removesuffix("_n1")) for r in ROWS}
    rep["step_a_n1_floors"] = n1_floors(json.loads((REPO / "logs/l5_twoway/trigaux/step_a/means.json").read_text()))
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
