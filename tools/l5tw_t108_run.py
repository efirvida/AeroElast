"""L5 T108 driver (README ``logs/l5_twoway/t108/README.md``): build the decks of the seven cases, run one twin, read the cases, run the ours-side replay with a CCBlade option forced, and join the table.

One-off plumbing over the tested functions of ``tools/l5tw_t108_core.py`` and the existing tools: T80 (``case_data`` / ``build_rebuild`` read an OpenFAST twin and rebuild its node loads), T103 (``run_replay`` and the
table of the C family), T44 (``set_switch``).  Nothing here re-implements them.

    scripts/aeroenv.sh python tools/l5tw_t108_run.py decks                      # $SCRATCH/l5_twoway/t108/<S0..S6>/{flex,rigid} from the T80 decks; logs/l5_twoway/t108/decks.json
    scripts/aeroenv.sh python tools/l5tw_t108_run.py run S3 flex                # one OpenFAST run (sbatch: scripts/slurm/l5_t108_openfast.sbatch)
    scripts/aeroenv.sh python tools/l5tw_t108_run.py read                       # AeroDyn side: logs/l5_twoway/t108/read.json
    scripts/slurm/l5_t108_ours.sbatch                                           # ours side: replay with the CCBlade option forced (one process per switch)
    scripts/aeroenv.sh python tools/l5tw_t108_run.py ours-table                 # C2 of every replay: logs/l5_twoway/t108/ours_table.json
    scripts/aeroenv.sh python tools/l5tw_t108_run.py report                     # join, gates, classes: logs/l5_twoway/t108/report.json and table.md
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t108_core as K  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
SCRATCH = Path(os.environ.get("SCRATCH", ""))
SRC = SCRATCH / "l5_twoway" / "t80"
DST = SCRATCH / "l5_twoway" / "t108"
OUT = REPO / "logs/l5_twoway/t108"
T103 = REPO / "logs/l5_twoway/t103"
CASES = tuple(K.SWITCHES)


def cmd_decks(a) -> int:
    rep = {sid: K.build_case(sid, SRC, DST) for sid in CASES}
    bad = [f"{sid}/{st}" for sid, r in rep.items() for st, v in r.items() if not (v["aerodyn"]["pass"] and v["other_files_identical"])]
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "decks.json").write_text(json.dumps(rep, indent=1) + "\n")
    for sid, r in rep.items():
        print(sid, K.SWITCHES[sid]["label"], {st: v["aerodyn"]["keys_changed"] for st, v in r.items()})
    print("G-V1", "PASS" if not bad else f"FAILED {bad}")
    return 0 if not bad else 3


def cmd_run(a) -> int:
    import l5tw_t80_reverse_swap as T80

    d = DST / a.switch / a.state
    t0 = time.time()
    subprocess.run(["bash", "-c", f"ulimit -t 3600; nice {T80._t31().OPENFAST} run.fst > run.log 2>&1"], cwd=d, check=False)
    tail = (d / "run.log").read_text().strip().splitlines()[-2:] if (d / "run.log").exists() else ["no log"]
    print(a.switch, a.state, f"{time.time() - t0:.0f}s", " | ".join(t.strip() for t in tail))
    return 0


def read_case(sid: str) -> dict:
    import l5tw_t44_steady_twin as T44
    import l5tw_t80_reverse_swap as T80

    flex, rigid = T80.case_data("flex", DST / sid), T80.case_data("rigid", DST / sid)
    doc = T80.build_rebuild(flex, rigid)
    ch = doc["values"]["channel"]
    steady = {st: {c: {**s, "ok": bool(T44.steady_ok(s))} for c, s in d["steady"].items()} for st, d in (("flex", flex), ("rigid", rigid))}
    return {"D": doc["D_channel"], "D_rebuilt_full": doc["D_rebuilt_full"], "channel": ch, "gate_rebuild": doc["gate_rebuild"], "steady": steady, "lag_posthoc_kinematic": doc["gate_lag_posthoc_kinematic"],
            "n_window": {"flex": flex["n_window"], "rigid": rigid["n_window"]}}


def cmd_read(a) -> int:
    doc = {sid: read_case(sid) for sid in a.cases}
    (OUT / "read.json").write_text(json.dumps(doc, indent=1) + "\n")
    for sid, d in doc.items():
        print(sid, f"D1 {d['D']['D1']:.4f} D3 {d['D']['D3']:.4f} | G-reb {'PASS' if d['gate_rebuild']['pass'] else 'FAIL'} max_abs {d['gate_rebuild']['max_abs_pct']:.2e} % | steady {all(c['ok'] for s in d['steady'].values() for c in s.values())}")
    return 0


def cmd_ours(a) -> int:
    """The T103 replay of the run's own case with the CCBlade options of the switch forced; the import proof is printed by ``run_replay`` (exit 5 as T103 if the snapshot is not the one imported)."""
    import l5tw_t103_replay as R103

    class NS:
        run, means, snap_src = a.run, a.means, a.snap_src

    stamp = R103._stamper()
    import ccblade.ccblade as CC  # noqa: E402

    ov = K.ccblade_overrides(a.switch)
    stamp(f"switch {a.switch}: CCBlade overrides {ov}")
    with K.patched_ccblade(CC.CCBlade, ov):
        doc = R103.run_replay(NS, stamp)
    doc["config"]["t108_switch"] = a.switch
    doc["config"]["t108_ccblade_overrides"] = ov
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"wrote {a.out}")
    return 0


def cmd_ours_table(a) -> int:
    import l5tw_t103_table as T103T

    res = {}
    for sid in a.cases:
        rp = OUT / f"ours_replay_{sid}.json"
        if not rp.exists():
            res[sid] = None
            continue
        out = OUT / f"ours_table_{sid}.json"
        rc = T103T.main(["--replay", str(rp), "--out", str(out)])
        t = json.load(open(out))
        rig = json.load(open(rp))["cells"]["rigid"]["follow"]
        res[sid] = {"rc": rc, "C2_D1": t["cells"]["C2"]["D"], "C2_D3": t["cells"]["C2"]["D3"], "rigid_follow_torque": rig["torque"], "rigid_follow_thrust": rig["thrust"], "gates_same": t["gates"]["G-same"]}
    (OUT / "ours_table.json").write_text(json.dumps(res, indent=1) + "\n")
    for sid, v in res.items():
        print(sid, None if v is None else f"C2 D1 {v['C2_D1']:.6f} D3 {v['C2_D3']:.6f}")
    return 0


def cmd_report(a) -> int:
    rd = json.load(open(OUT / "read.json"))
    ot = json.load(open(OUT / "ours_table.json"))
    t103 = json.load(open(T103 / "table_n20.json"))
    stored80 = json.load(open(REPO / "logs/l5_twoway/t80/rebuild.json"))
    r_ad = -t103["budget"]["aero_residual_pp(AD(C)-C3)"]
    r_own = t103["cells"]["C2"]["D"] - t103["aerodyn_on_own_grid"]["D"]
    gates: dict = {}
    # G-ctrl on S0, against the stored T80 channels
    s0 = rd["S0"]
    gates["G-ctrl"] = K.gate_ctrl(s0["D"], stored80["D_channel"], {c: s0["channel"][c] for c in K.STATES}, {c: stored80["values"]["channel"][c] for c in K.STATES})
    # G-ours-ctrl: the no-op replay reproduces the stored C2
    if ot.get("S0"):
        gates["G-ours-ctrl"] = {"D1_miss": ot["S0"]["C2_D1"] - t103["cells"]["C2"]["D"], "D3_miss": ot["S0"]["C2_D3"] - t103["cells"]["C2"]["D3"]}
        gates["G-ours-ctrl"]["pass"] = bool(max(abs(v) for v in gates["G-ours-ctrl"].values()) <= 1e-9)
    gates["G-V1"] = {"decks_json": str(OUT / "decks.json")}
    gates["per_case"] = {}
    for sid in K.SWITCHES:
        d = rd[sid]
        g = {"G-reb": d["gate_rebuild"]["pass"], "G-steady": all(c["ok"] for s in d["steady"].values() for c in s.values()), "G-eff": K.gate_eff(d["channel"]["rigid"], s0["channel"]["rigid"]) if sid != "S0" else None, "G-sign": K.gate_sign(sid, d["channel"]["rigid"], s0["channel"]["rigid"])}
        if sid != "S0" and K.has_counterpart(sid) and ot.get(sid):
            base_rig = ot["S0"]
            g["G-eff-ours"] = K.gate_eff({"torque": ot[sid]["rigid_follow_torque"], "thrust": ot[sid]["rigid_follow_thrust"]}, {"torque": base_rig["rigid_follow_torque"], "thrust": base_rig["rigid_follow_thrust"]})
        gates["per_case"][sid] = g
    da = {sid: rd[sid]["D"]["D1"] - s0["D"]["D1"] for sid in K.SWITCHES if sid != "S0"}
    do = {sid: ot[sid]["C2_D1"] - ot["S0"]["C2_D1"] for sid in K.SWITCHES if sid not in ("S0",) and K.has_counterpart(sid) and ot.get(sid)}
    da3 = {sid: rd[sid]["D"]["D3"] - s0["D"]["D3"] for sid in K.SWITCHES if sid != "S0"}
    do3 = {sid: ot[sid]["C2_D3"] - ot["S0"]["C2_D3"] for sid in do}
    rows = K.table_rows(da, do, r_ad)
    for r in rows:
        r["status"] = K.read_status(gates["per_case"][r["id"]])
        if r["status"].startswith("NOT READ"):
            r["class"] = "NOT READ"
        elif r["status"].startswith("NO EFFECT"):
            r["class"] = "NOT A CONTRIBUTOR"
    used = {r["id"]: (0.0 if r["status"].startswith(("NOT READ", "NO EFFECT")) else r["c"]) for r in rows}  # a case the gates do not allow reading adds no credit
    row = K.classify_row(used, r_ad)
    row_own = K.classify_row(used, r_own)
    d3 = {sid: {"Da3": da3[sid], "Do3": do3.get(sid, 0.0), "c3": da3[sid] - do3.get(sid, 0.0)} for sid in da3}
    doc = {"R_AeroDyn_grid": r_ad, "R_own_grid": r_own, "gates": gates, "rows_D1": rows, "row_class_AeroDyn_grid": row, "row_class_own_grid_sensitivity": row_own, "D3_reported_not_classified": d3,
           "S0": {"D": s0["D"], "stored_T80_D": stored80["D_channel"]}, "ours_base_C2": ot["S0"] if ot.get("S0") else None}
    (OUT / "report.json").write_text(json.dumps(doc, indent=1) + "\n")
    lines = ["| id | switch | Da | Do | c = Da - Do | predicted c (band) | hit Da / Do / c | status | class |", "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        p = r["predicted"]
        lines.append(f"| {r['id']} | {r['label']} | {r['Da']:+.4f} | {r['Do']:+.4f} | {r['c']:+.4f} | {p['c_point']:+.4f} ({p['c'][0]:+.3f} .. {p['c'][1]:+.3f}) | {r['hit']['Da']} / {r['hit']['Do']} / {r['hit']['c']} | {r['status']} | {r['class']} |")
    lines.append("")
    lines.append(f"R (AeroDyn grid) = {r_ad:+.4f} pp, R (own grid) = {r_own:+.4f} pp; S = {row['S']:+.4f}, remainder {row['remainder']:+.4f}, row class **{row['class']}** (own-grid R: {row_own['class']}).")
    (OUT / "table.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(json.dumps({"G-ctrl": gates["G-ctrl"]["pass"], "G-ours-ctrl": gates.get("G-ours-ctrl", {}).get("pass")}))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("decks")
    r = sub.add_parser("run")
    r.add_argument("switch", choices=CASES)
    r.add_argument("state", choices=K.STATES)
    rd = sub.add_parser("read")
    rd.add_argument("--cases", nargs="+", default=list(CASES), choices=CASES)
    o = sub.add_parser("ours")
    o.add_argument("switch", choices=CASES)
    o.add_argument("--run", type=Path, required=True)
    o.add_argument("--means", type=Path, default=REPO / "logs/l5_twoway/t64/long/means.npz")
    o.add_argument("--snap-src", required=True)
    o.add_argument("--out", type=Path, required=True)
    ot = sub.add_parser("ours-table")
    ot.add_argument("--cases", nargs="+", default=["S0", "S3", "S4", "S5", "S6"], choices=CASES)
    sub.add_parser("report")
    a = ap.parse_args(argv)
    return {"decks": cmd_decks, "run": cmd_run, "read": cmd_read, "ours": cmd_ours, "ours-table": cmd_ours_table, "report": cmd_report}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
