"""T138 item 3: single-precision minus double-precision OpenFAST on the style-0R reference.

(a) [M, job of this task] the DT 0.01 rung of the 0R ladder, flexible and rigid deck, byte copies
    of $SCRATCH/l5_twoway/t92/runs/{flex_dt010/flex,rig_dt010/rigid}, run with the dp binary
    ($SCRATCH/tmp/l5_t138/dp); read with the SAME reader as the closing table
    (tools/l5tw_t84_of.read_runs -> l5tw_t44_steady_twin.ref_reads) beside the stored sp run.
(b) [S] the stored rigid twins of T44 (UA_Mod 0, cases r0 / r2), sp against dp, and UA 0 against
    UA 3 on the sp binary, from the tracked logs/l5_twoway/t44/means.json.
Run: scripts/aeroenv.sh env SCRATCH=$SCRATCH python logs/l5_twoway/t138/sp_dp.py
Writes sp_dp.json / sp_dp.md beside this file. Reads only; no reference value is replaced.
"""
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "tools"))
SCRATCH = Path(os.environ["SCRATCH"])
SP = SCRATCH / "l5_twoway/t92/runs"
DP = SCRATCH / "tmp/l5_t138/dp"

ROWS = [("P1", "power_MW/flex"), ("P2", "torque_MNm/flex"), ("P3", "thrust_MN/flex"),
        ("F1", "tip_flap_m/flex"), ("E1", "tip_edge_m/flex"), ("W1", "twist_0.6/flex"),
        ("W2", "twist_0.8/flex"), ("W3", "twist_0.95/flex"), ("R1", "power_MW/rigid"),
        ("R2", "torque_MNm/rigid"), ("R3", "thrust_MN/rigid")]


def get(flex, rigid, key):
    q, case = key.split("/")
    src = flex if case == "flex" else rigid
    return src["twist_deg"][q.split("_")[1]] if q.startswith("twist_") else src[q]


def log_facts(d):
    t = (d / "run.log").read_text(errors="replace")
    prec = [ln.strip() for ln in t.splitlines() if "Precision" in ln][:1]
    return {"precision": prec[0] if prec else None, "terminated_normally": "terminated normally" in t}


def main():
    import l5tw_t84_of as T84

    closing = json.loads((ROOT / "logs/l5_twoway/t92/closing_table.json").read_text())
    stored = json.loads((ROOT / "logs/l5_twoway/t92/reads.json").read_text())
    unc = {(r["id"], r["key"]): (r["q0"]["style0R"], r["unc"]["style0R"]) for r in closing["rows"]}
    f_sp, r_sp = T84.read_runs({"0.01": SP / "flex_dt010/flex"}, {"0.01": SP / "rig_dt010/rigid"})
    f_dp, r_dp = T84.read_runs({"0.01": DP / "flex_dt010/flex"}, {"0.01": DP / "rig_dt010/rigid"})
    fs, rs, fd, rd = f_sp["0.01"], r_sp["0.01"], f_dp["0.01"], r_dp["0.01"]
    # reader control: the sp run read here equals the stored T92 read of the same run
    ctl = max(abs(get(fs, rs, k) - get(stored["ladder_flex"]["0.01"], stored["ladder_rigid"]["0.01"], k))
              for _, k in ROWS)
    rows = []
    for rid, key in ROWS:
        a, b = get(fs, rs, key), get(fd, rd, key)
        q0, u = unc[(rid, key)]
        rows.append({"id": rid, "key": key, "sp_dt010": a, "dp_dt010": b, "sp_minus_dp": a - b,
                     "rel": (a - b) / abs(b), "q0_style0R": q0, "unc_q0": u,
                     "abs_diff_over_unc": abs(a - b) / u,
                     "dt010_minus_q0": a - q0})
    # D rows: 100 (flex / rigid - 1) at DT 0.01, in pp
    for rid, q in (("D1", "power_MW"), ("D2", "torque_MNm"), ("D3", "thrust_MN")):
        a = 100.0 * (fs[q] / rs[q] - 1.0)
        b = 100.0 * (fd[q] / rd[q] - 1.0)
        q0, u = next(v for (i, _), v in unc.items() if i == rid)
        rows.append({"id": rid, "key": "delta_" + q + " [pp]", "sp_dt010": a, "dp_dt010": b, "sp_minus_dp": a - b,
                     "rel": None, "q0_style0R": q0, "unc_q0": u, "abs_diff_over_unc": abs(a - b) / u,
                     "dt010_minus_q0": a - q0})
    diag = {k: {"sp_flex": fs[k], "dp_flex": fd[k], "sp_rigid": rs[k], "dp_rigid": rd[k]}
            for k in ("drift_pct", "rel_std_pct", "n_samples")}
    # (b) stored twins
    m = json.loads((ROOT / "logs/l5_twoway/t44/means.json").read_text())
    tw = []
    for case in ("r0", "r2"):
        for ch in ("RtAeroFxh", "RtAeroMxh", "RtAeroPwr"):
            sp0, dp0 = m["ua0"][case][ch]["mean_last"], m["ua0_dp"][case][ch]["mean_last"]
            sp3 = m["ua3_rep"][case][ch]["mean_last"]
            tw.append({"case": case, "channel": ch, "sp_ua0": sp0, "dp_ua0": dp0, "sp_ua3": sp3,
                       "sp_minus_dp_rel": (sp0 - dp0) / dp0, "ua0_minus_ua3_rel_sp": (sp0 - sp3) / sp3})
    dl = {}
    for ch in ("RtAeroFxh", "RtAeroPwr"):
        d = {v: 100.0 * (m[v]["r2"][ch]["mean_last"] / m[v]["r0"][ch]["mean_last"] - 1.0)
             for v in ("ua0", "ua0_dp", "ua3_rep")}
        dl[ch] = {**d, "sp_minus_dp_pp": d["ua0"] - d["ua0_dp"], "ua0_minus_ua3_pp": d["ua0"] - d["ua3_rep"]}
    out = {"reader_control_max_abs_vs_stored_t92_reads": ctl, "rows_dt010": rows, "diagnostics": diag,
           "logs": {"sp_flex": log_facts(SP / "flex_dt010/flex"), "dp_flex": log_facts(DP / "flex_dt010/flex"),
                    "sp_rigid": log_facts(SP / "rig_dt010/rigid"), "dp_rigid": log_facts(DP / "rig_dt010/rigid")},
           "stored_twins_t44": tw, "stored_twins_delta_r2_vs_r0_pct": dl}
    (HERE / "sp_dp.json").write_text(json.dumps(out, indent=1))
    L = ["# sp minus dp, 0R reference deck at DT 0.01 (last-revolution means, reader of the closing table)", "",
         "reader control (sp run re-read here vs stored `t92/reads.json`): max abs %.3g" % ctl, "",
         "| row | key | sp | dp | sp - dp | relative | unc of q0 (closing table) | abs(sp - dp) / unc | DT 0.01 - q0 (sp) |",
         "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append("| %s | %s | %.7g | %.7g | %+.3e | %s | %.3e | %.2f | %+.3e |" % (
            r["id"], r["key"], r["sp_dt010"], r["dp_dt010"], r["sp_minus_dp"],
            "%+.2e" % r["rel"] if r["rel"] is not None else "(pp)", r["unc_q0"], r["abs_diff_over_unc"],
            r["dt010_minus_q0"]))
    L += ["", "## Stored rigid twins of T44 (UA_Mod 0; `logs/l5_twoway/t44/means.json`)", "",
          "| case | channel | sp UA 0 | dp UA 0 | (sp - dp) / dp | sp UA 3 | (UA 0 - UA 3) / UA 3, sp |", "|---|---|---|---|---|---|---|"]
    for t in tw:
        L.append("| %s | %s | %.9g | %.9g | %+.2e | %.9g | %+.2e |" % (
            t["case"], t["channel"], t["sp_ua0"], t["dp_ua0"], t["sp_minus_dp_rel"], t["sp_ua3"], t["ua0_minus_ua3_rel_sp"]))
    L += ["", "delta of the deformed twin r2 against r0 (%), sp UA 0 / dp UA 0 / sp UA 3:"]
    for ch, d in dl.items():
        L.append("- %s: %.5f / %.5f / %.5f; sp - dp %+.5f pp; UA 0 - UA 3 %+.5f pp" % (
            ch, d["ua0"], d["ua0_dp"], d["ua3_rep"], d["sp_minus_dp_pp"], d["ua0_minus_ua3_pp"]))
    (HERE / "sp_dp.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))
    print(json.dumps(out["logs"]))
    print(json.dumps(diag)[:1500])


if __name__ == "__main__":
    main()
