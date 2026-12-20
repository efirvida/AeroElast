"""L5 T84 step 3(b): the OpenFAST q0 reference on the corrected blade: decks, the DT ladder read, the Richardson q0, and the S5 rows beside q0 / ours.

    # decks: copies of the four q0 flexible decks with ONLY the blade file replaced (gate G-C2), under $SCRATCH/l5_twoway/t84/<tag>/ref_dt*/flex
    scripts/aeroenv.sh python tools/l5tw_t84_of.py decks --blade <blade.dat> --tag style0
    # job (scripts/slurm/l5_t84_of.sbatch): the four runs; then, on the login node:
    scripts/aeroenv.sh env SCRATCH=$SCRATCH python tools/l5tw_t84_of.py read --tag style0 --out logs/l5_twoway/t84/of_style0     # q0 table + rows beside q0 and ours
    scripts/aeroenv.sh env SCRATCH=$SCRATCH python tools/l5tw_t84_of.py gate-c1 --out logs/l5_twoway/t84/gate_c1.json            # the reader on the STORED q0 runs reproduces dt_refs5.json

The run table, the reads (``ref_reads``), the Richardson (``richardson_pairs``) and the S5 rule (``l5tw_t5_core``) are those of ``l5tw_t44_steady_twin`` / ``l5tw_t47_rebase``, imported, never edited.
Rigid runs: the stored q0 rigid runs (the rigid blade has no BeamDyn).  Definitions and gates: logs/l5_twoway/t84/README.md sections 3 and 8.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
Q0_RUNS = SCRATCH / "l5_twoway/t44"
DT_DIRS = {0.01: "ref_dt010", 0.005: "ref_dt005", 0.0025: "ref_dt0025", 0.00125: "ref_dt00125"}
INPUTS = ("AeroDyn15.dat", "BeamDyn.dat", "ElastoDyn.dat", "IEA-15-240-RWT_BeamDyn_blade.dat", "run.fst")
BLADE = "IEA-15-240-RWT_BeamDyn_blade.dat"
VARIANTS = ("production", "box", "follow", "both")
GATE_C1_ABS = 1e-9


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def copy_deck(src: Path, dst: Path, blade: Path) -> None:
    """The five input files of the case ``src`` into the NEW directory ``dst`` with the blade file replaced by ``blade``; outputs are never copied; an existing ``dst`` is refused."""
    dst = Path(dst)
    dst.mkdir(parents=True, exist_ok=False)
    for f in INPUTS:
        shutil.copy2(blade if f == BLADE else Path(src) / f, dst / f)


def file_diff(src: Path, dst: Path) -> list[str]:
    """Names of the input files whose bytes differ between two case directories."""
    return [f for f in INPUTS if _sha(Path(src) / f) != _sha(Path(dst) / f)]


# ------------------------------------------------------------------------------------------------------------
# q0 table from the ladder
# ------------------------------------------------------------------------------------------------------------
def _getters():
    g = {}
    for q in ("power_MW", "thrust_MN", "torque_MNm", "tip_flap_m", "tip_edge_m"):
        for case in ("flex", "rigid"):
            g[f"{q}/{case}"] = (lambda f, r, q=q, case=case: (f if case == "flex" else r)[q])
    for x in ("0.6", "0.8", "0.95"):
        g[f"twist_{x}/flex"] = lambda f, r, x=x: f["twist_deg"][x]
    g["tip_rot_deg/flex"] = lambda f, r: f["tip_rot_deg"]
    return g


def q0_table(flex: dict, rigid: dict) -> dict:
    """``{row: {values (DT 0.01 .. 0.00125), richardson}}`` with the keys of ``dt_refs5.json``; ``flex`` / ``rigid`` map DT -> ``ref_reads`` dict."""
    import l5tw_t44_steady_twin as T44

    dts = sorted(flex, reverse=True)
    if len(dts) != 4:
        raise ValueError("the ladder needs four DT values")
    getters = _getters()
    for q, k in (("power_MW", "delta_power"), ("thrust_MN", "delta_thrust"), ("torque_MNm", "delta_torque")):
        getters[k] = lambda f, r, q=q: T44.pct(f[q], r[q])
    out = {}
    for name, get in getters.items():
        vals = [get(flex[dt], rigid[dt]) for dt in dts]
        out[name] = {"values": vals, "richardson": T44.richardson_pairs(vals)}
    return out


def read_runs(flex_dirs: dict, rigid_dirs: dict) -> tuple[dict, dict]:
    """``ref_reads`` of every run exactly as ``refscan5`` (same z_qp, hub, R)."""
    import l5tw_t44_steady_twin as T44
    import l5tw_t5d_defs as D

    S = T44.t31().S
    kp, _, _ = T44.t31().T4.kp_rows(D.BD_MAIN.read_text())
    z_qp = S.arc_to_z(kp[:, 0], kp[:, 2], T44.t31().T4.qp_arcs())
    out = []
    for dirs in (flex_dirs, rigid_dirs):
        res = {}
        for dt, d in dirs.items():
            names, data = S.read_fast_out(Path(d) / "run.out")
            res[dt] = T44.ref_reads(names, data, z_qp, hub=D.HUB, R=D.R)
        out.append(res)
    return out[0], out[1]


# ------------------------------------------------------------------------------------------------------------
# the S5 rows beside q0 and ours
# ------------------------------------------------------------------------------------------------------------
ROW_KEY = {"P1": "power_MW/flex", "P2": "torque_MNm/flex", "P3": "thrust_MN/flex", "D1": "delta_power", "D2": "delta_torque", "D3": "delta_thrust",
           "F1": "tip_flap_m/flex", "E1": "tip_edge_m/flex", "W1": "twist_0.6/flex", "W2": "twist_0.8/flex", "W3": "twist_0.95/flex"}


def rows_beside(q0_new: dict, coupled: dict) -> list[dict]:
    """Per S5 row (and per definition of the D rows): our values of the four stored runs (production 11790528, box_skin 11791379, follower 11791380, both 11791401, as STORED in
    ``coupled.json``), the stored q0 and the corrected q0, and the relative difference ``100 (ours / q0 - 1)`` with the S5 verdict for both."""
    import l5tw_t5_core as C5

    out = []
    for s in coupled["rows"]["production"]:
        if s["id"] not in ROW_KEY:
            continue
        q_new = q0_new[ROW_KEY[s["id"]]]
        row = {"id": s["id"], "name": s["name"], "unit": s["unit"], "definition": s["definition"], "q0_old": s["q0"], "q0_new": q_new, "variants": {}}
        for v in VARIANTS:
            r = next(x for x in coupled["rows"][v] if x["id"] == s["id"] and x["definition"] == s["definition"])
            rel_new = C5.pct(r["ours"], q_new)
            row["variants"][v] = {"ours": r["ours"], "rel_old": r["rel_q0"], "verdict_old": r["verdict_q0"], "rel_new": rel_new, "verdict_new": C5.verdict(rel_new)}
        out.append(row)
    return out


def render(rows: list[dict], q0tab: dict, tag: str) -> str:
    L = [f"# L5 T84 3(b): OpenFAST q0 on blade `{tag}` (same decks, DT ladder and Richardson as q0; rigid = stored q0 rigid) beside the stored q0 and our N20 values (stored, not re-read)\n",
         "| row | definition | q0 old | q0 corrected | change % | production rel old -> new | box_skin | follower | both |", "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        ch = 100.0 * (r["q0_new"] / r["q0_old"] - 1.0)
        cells = [f"{r['variants'][v]['rel_old']:+.2f} -> {r['variants'][v]['rel_new']:+.2f} {r['variants'][v]['verdict_new']}" for v in VARIANTS]
        L.append(f"| {r['id']} | {r['definition']} | {r['q0_old']:.5f} | {r['q0_new']:.5f} | {ch:+.2f} | " + " | ".join(cells) + " |")
    L += ["", "## Ladder (DT 0.01, 0.005, 0.0025, 0.00125), Richardson (observed order of the last triple)", ""]
    for k, t in q0tab.items():
        rp = t["richardson"]
        L.append(f"* {k}: {[round(v, 5) for v in t['values']]} q0_last {rp['q0_last']:.5f} order {rp['order_last']} unc {rp['uncertainty']:.5f}")
    return "\n".join(L) + "\n"


# ------------------------------------------------------------------------------------------------------------
# commands
# ------------------------------------------------------------------------------------------------------------
def cmd_decks(a) -> int:
    root = SCRATCH / "l5_twoway/t84" / a.tag
    report = {}
    for dt, name in DT_DIRS.items():
        src = Q0_RUNS / name / "flex"
        dst = root / name / "flex"
        copy_deck(src, dst, a.blade)
        link = root / name / "common"
        if not link.exists():
            link.symlink_to((Q0_RUNS / name / "common").resolve())
        report[name] = file_diff(src, dst)
        print(name, "files differing from q0:", report[name], flush=True)
    bad = {k: v for k, v in report.items() if v != [BLADE]}
    if bad:
        print("G-C2 FAILED:", bad)
        return 1
    print("G-C2 met: only the blade differs in all four decks")
    return 0


def cmd_read(a) -> int:
    root = SCRATCH / "l5_twoway/t84" / a.tag
    flex = {dt: root / n / "flex" for dt, n in DT_DIRS.items()}
    rigid = {dt: Q0_RUNS / n / "rigid" for dt, n in DT_DIRS.items()}
    fr, rr = read_runs(flex, rigid)
    tab = q0_table(fr, rr)
    q0 = {k: v["richardson"]["q0_last"] for k, v in tab.items()}
    rows = rows_beside(q0, json.loads((REPO / "logs/l5_twoway/t68/coupled.json").read_text()))
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "q0_table.json").write_text(json.dumps({"tag": a.tag, "table": tab, "rows": rows}, indent=1) + "\n")
    (a.out / "table.md").write_text(render(rows, tab, a.tag))
    print((a.out / "table.md").read_text())
    return 0


def cmd_gate_c1(a) -> int:
    flex = {dt: Q0_RUNS / n / "flex" for dt, n in DT_DIRS.items()}
    rigid = {dt: Q0_RUNS / n / "rigid" for dt, n in DT_DIRS.items()}
    fr, rr = read_runs(flex, rigid)
    tab = q0_table(fr, rr)
    stored = json.loads((REPO / "logs/l5_twoway/t44/dt_refs5.json").read_text())["table"]
    worst, where = 0.0, ""
    for k, t in tab.items():
        d = abs(t["richardson"]["q0_last"] - stored[k]["richardson"]["q0_last"])
        if d > worst:
            worst, where = d, k
    res = {"max_abs_diff": worst, "where": where, "limit": GATE_C1_ABS, "ok": bool(worst <= GATE_C1_ABS), "rows": len(tab)}
    a.out.write_text(json.dumps(res, indent=1) + "\n")
    print("G-C1:", res)
    return 0 if res["ok"] else 1


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("decks")
    d.add_argument("--blade", type=Path, required=True)
    d.add_argument("--tag", required=True)
    r = sub.add_parser("read")
    r.add_argument("--tag", required=True)
    r.add_argument("--out", type=Path, required=True)
    g = sub.add_parser("gate-c1")
    g.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    return {"decks": cmd_decks, "read": cmd_read, "gate-c1": cmd_gate_c1}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
