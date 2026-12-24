"""L5 two-way T121 read stage (pre-set ``logs/l5_twoway/t121/README.md`` sections 4, 5): T119's stored spanwise levels extended by the OUT-OF-GATE points S35 / S40, the outcome per radius, the locality check.  INFORMATION ONLY:
no verdict of record; every out-of-gate number is stamped.  Nothing here recomputes a solve.

    scripts/aeroenv.sh python tools/l5tw_t121_read.py            # result.json, tables.md, profile.csv in logs/l5_twoway/t121
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
import l5tw_t119_read as R119  # noqa: E402
import l5tw_t121 as M  # noqa: E402

D = M.D
OOG = "OUT-OF-GATE"
SEQ = {20: ("N20_S15", "N20_S20", "N20_S25", "N20_S30", "N20_S35", "N20_S40"), 30: ("N30_S30", "N30_S35", "N30_S40")}
TAGS = ("ring", "box")
LEFT_OUT_TOL_DEG = 0.01


def name(mesh: str) -> str:
    return f"{mesh} [{OOG}]" if mesh in M.OUT_OF_GATE else mesh


def load(t119: Path = M.T119, t121: Path = M.T121) -> tuple[dict, dict]:
    a = {(m, op): json.loads((t119 / f"shell_{m}_base_{op}.json").read_text()) for m in D.MESHES for op in M.OPS}
    b = {(m, op): json.loads((t121 / M.product_name(m, op)).read_text()) for m in (*M.OUT_OF_GATE, M.CONTROL_MESH) for op in M.OPS if (t121 / M.product_name(m, op)).exists()}
    return a, b


# ---------------------------------------------------------------------------------------------------------------- gates
def _run_failures(d: dict | None, mesh: str, op: str) -> list[str]:
    if d is None:
        return [f"no run ({op})"]
    c, v, bad = d["config"], dict(d["gate_report"]["violations"]), []
    if not R119.store_gate(d)["pass"]:
        bad.append("G-store-BE")
    if not d["load"]["conserve"]["pass"]:
        bad.append("G-conserve")
    if not c["strips_equal_t119"]:
        bad.append("G-strips")
    if not c["participant_subset"]:
        bad.append("G-subset")
    if v.pop("ar_above_limit") != M.EXPECTED_AR[mesh] or any(v.values()):
        bad.append("G-report")
    return [f"{b} ({op})" for b in bad]


def gates(a: dict, b: dict) -> dict:
    """The control (all rows) and the per-mesh gates; ``withheld``: mesh -> what failed on its path."""
    ctl: dict = {"pass": True, "ops": {}}
    for op in M.OPS:
        mine = b.get((M.CONTROL_MESH, op))
        r = {"pass": False, "max_abs_deg": float("nan")} if mine is None else R119.control_t115(mine, a[(M.CONTROL_MESH, op)])  # T119's comparison (1e-9 deg, same NaN pattern), against T119's own N20_S30
        r["failures"] = _run_failures(mine, M.CONTROL_MESH, op)
        ctl["ops"][op] = r
        ctl["pass"] = bool(ctl["pass"] and r["pass"] and not r["failures"])
    withheld = {}
    for m in M.OUT_OF_GATE:
        bad = [f for op in M.OPS for f in _run_failures(b.get((m, op)), m, op)] + ([] if ctl["pass"] else ["G-ctl-T119"])
        if bad:
            withheld[m] = bad
    return {"control": ctl, "withheld": withheld,
            "runs": {f"{m}|{op}": {"eta": d["config"]["backward_error"]["eta"] if d["config"]["backward_error"] else None, "force_rel": d["load"]["conserve"]["force_rel"], "moment_rel": d["load"]["conserve"]["moment_rel"],
                                   "gate_violations": d["gate_report"]["violations"]} for (m, op), d in b.items()}}


# ---------------------------------------------------------------------------------------------------------------- the rows
def outcome_rows(a: dict, b: dict, withheld: dict) -> list[dict]:
    rows = []
    runs = {**{k: v for k, v in b.items() if k[0] in M.OUT_OF_GATE}, **a}
    for n, seq in SEQ.items():
        for op in M.OPS:
            for tag in TAGS:
                for f in M.FRACS:
                    q = {m: float(runs[(m, op)]["summary"][f"{tag}_increment_at"][f]) if (m, op) in runs else float("nan") for m in seq}
                    s30, s35, s40 = seq[-3:]
                    flag = "CLEAR"
                    for m in (s35, s40):
                        d = runs.get((m, op))
                        if d is not None:
                            fl = M.radius_flag(d["ref_r"], d["strip_flags"], float(f) * M.T112.R_ROTOR, M.T112.z_of_eta(D.ETA_REF) + D.HUB)
                            flag = max(flag, fl, key=M.RANK_FLAG.index)
                    out = M.outcome(q[s30], q[s35], q[s40], flag)
                    if s35 in withheld or s40 in withheld:
                        out["label"] = "WITHHELD"
                    v = D.verdict(list(q.values()), [1.0 / D.mesh_spec(m)["s"] for m in seq])
                    vals = [q[m] for m in seq[:-2]]
                    rows.append({"n": n, "op": op, "tag": tag, "radius": f, "values": q, "outcome": out, "t119_criterion_information": v["label"], "spread_gate_passing_deg": float(max(vals) - min(vals)) if len(vals) > 1 else None,
                                 "spread_with_out_of_gate_deg": float(np.max(list(q.values())) - np.min(list(q.values())))})
    return rows


def radius_summary(rows: list[dict]) -> dict:
    out: dict = {}
    for tag in TAGS:
        out[tag] = {}
        for f in M.FRACS:
            cells = [r for r in rows if r["tag"] == tag and r["radius"] == f]
            out[tag][f] = {"all_within": all(r["outcome"]["label"] == M.WITHIN for r in cells), "outside": [f"N{r['n']} {r['op']}" for r in cells if r["outcome"]["label"] == M.OUTSIDE],
                           "other": [f"N{r['n']} {r['op']}: {r['outcome']['label']}" for r in cells if r["outcome"]["label"] not in (M.WITHIN, M.OUTSIDE)]}
    return out


def locality(a: dict, b: dict) -> dict:
    """Per out-of-gate run: the flagged strips, the left-out-nodes ring read, the root-zone and eta-0.25 changes of the absolute rotation against S30 of the same N."""
    out = {}
    for (m, op), d in b.items():
        if m not in M.OUT_OF_GATE:
            continue
        s30 = a[(f"N{D.mesh_spec(m)['n']}_S30", op)]
        fl = {str(k): f for k, f in enumerate(d["strip_flags"]) if f != "CLEAR"}
        idx = [int(k) for k in fl]
        lo = {}
        for k, r in d["ring_without_offending"].items():
            ok = r["ring_deg"] is not None and r["ring_without_deg"] is not None
            mv = r["ring_without_deg"] - r["ring_deg"] if ok else float("nan")
            lo[k] = {**r, "moves_deg": mv, "affected": bool(not ok or abs(mv) > LEFT_OUT_TOL_DEG)}
        diff = {t: (np.asarray(d[f"{t}_strip_deg"], float) - np.asarray(s30[f"{t}_strip_deg"], float)) for t in TAGS}
        out[f"{m}|{op}"] = {"flagged_strips": fl, "left_out": lo, "flagged_strip_minus_s30_deg": {t: {k: float(diff[t][int(k)]) for k in fl} for t in TAGS},
                            "max_abs_flagged_deg": {t: float(np.nanmax(np.abs(diff[t][idx]))) if idx else 0.0 for t in TAGS},
                            "eta025_minus_s30_deg": {t: float(d["summary"][f"{t}_at_eta025"] - s30["summary"][f"{t}_at_eta025"]) for t in TAGS}}
    return out


def profile(a: dict, b: dict) -> dict:
    """Per N, operator and read: the strip increments of S30, S35, S40, the strips inside T119's band of S30 at both levels, the largest departure."""
    out = {}
    for n in SEQ:
        m30, m35, m40 = SEQ[n][-3:]
        for op in M.OPS:
            if (m35, op) not in b or (m40, op) not in b:
                continue
            for tag in TAGS:
                q = [np.asarray(d["summary"][f"{tag}_increment_strip_deg"], float) for d in (a[(m30, op)], b[(m35, op)], b[(m40, op)])]
                bnd = np.array([D.band(v) for v in q[0]])
                d35, d40 = np.abs(q[1] - q[0]), np.abs(q[2] - q[0])
                big = np.fmax(d35, d40)
                k = int(np.nanargmax(big))
                sel = np.array([24 <= i for i in range(len(big))]) & (np.asarray(a[(m30, op)]["ring_z_blade_m"], float) <= 111.0)
                inner = np.where(sel, big, np.nan)
                out[f"N{n}|{op}|{tag}"] = {"s30": q[0].tolist(), "s35": q[1].tolist(), "s40": q[2].tolist(), "band": bnd.tolist(), "n_strips": len(bnd), "n_both_within": int(np.sum((d35 <= bnd) & (d40 <= bnd))), "max_departure_deg": float(big[k]), "strip_of_max": k,
                                           "max_departure_strip24_to_z111_deg": float(np.nanmax(inner)) if np.isfinite(inner).any() else float("nan")}
    return out


def build(a: dict, b: dict) -> dict:
    g = gates(a, b)
    rows = outcome_rows(a, b, g["withheld"])
    ctl = {f"{m}|{op}": {"tip_flap_m": d["tip_flap_m"], "tip_edge_m": d["tip_edge_m"]} for (m, op), d in {**a, **{k: v for k, v in b.items() if k[0] in M.OUT_OF_GATE}}.items()}
    return {"status": "INFORMATION ONLY; S35 and S40 are OUT-OF-GATE meshes", "gates": g, "rows": rows, "summary": radius_summary(rows), "locality": locality(a, b), "profile": profile(a, b), "tips": ctl}


def _g(x, nd=4) -> str:
    return "n/a" if x is None or not np.isfinite(x) else f"{x:+.{nd}f}"


def render(res: dict) -> str:
    L = [f"# T121 tables: INFORMATION ONLY. Every S35 / S40 mesh is {OOG} (rejected by the final quality gate)\n", "## Gates\n"]
    c = res["gates"]["control"]
    L.append(f"Control N20_S30 against T119's stored reads: {'PASS' if c['pass'] else 'FAIL'}; " + "; ".join(f"{op}: max {r['max_abs_deg']:.2e} deg" for op, r in c["ops"].items()))
    L.append(f"Withheld: {({name(m): v for m, v in res['gates']['withheld'].items()}) or 'none'}\n")
    L += ["| run | backward error | force rel | moment rel | gate violations |", "|---|---|---|---|---|"]
    for k, r in res["gates"]["runs"].items():
        m, op = k.split("|")
        L.append(f"| {name(m)} {op} | {r['eta']:.1e} | {r['force_rel']:.1e} | {r['moment_rel']:.1e} | {r['gate_violations']} |")
    for tag in TAGS:
        for op in M.OPS:
            L.append(f"\n## {tag} read, {op}: twist increment from eta 0.25 (deg)\n")
            for n, seq in SEQ.items():
                L += [f"\n**N{n}**\n", "| mesh | 0.6 R | 0.8 R | 0.95 R |", "|---|---|---|---|"]
                rr = {r["radius"]: r for r in res["rows"] if (r["n"], r["op"], r["tag"]) == (n, op, tag)}
                for m in seq:
                    L.append(f"| {name(m)} | " + " | ".join(_g(rr[f]["values"][m]) for f in M.FRACS) + " |")
                L.append(f"| S35 - S30 [{OOG}] | " + " | ".join(_g(rr[f]["outcome"]["d35_deg"]) for f in M.FRACS) + " |")
                L.append(f"| S40 - S30 [{OOG}] | " + " | ".join(_g(rr[f]["outcome"]["d40_deg"]) for f in M.FRACS) + " |")
                L.append(f"| S40 - S35 [{OOG}] | " + " | ".join(_g(rr[f]["outcome"]["d35_40_deg"]) for f in M.FRACS) + " |")
                L.append("| band at S30 | " + " | ".join(f"{rr[f]['outcome']['band_deg']:.4f}" for f in M.FRACS) + " |")
                L.append(f"| outcome [{OOG}] | " + " | ".join(f"{rr[f]['outcome']['label']} ({rr[f]['outcome']['pattern']})" for f in M.FRACS) + " |")
                L.append(f"| T119's criterion, nominal h, INFORMATION [{OOG}] | " + " | ".join(rr[f]["t119_criterion_information"] for f in M.FRACS) + " |")
                L.append("| spread of the gate-passing levels | " + " | ".join(_g(rr[f]["spread_gate_passing_deg"]) for f in M.FRACS) + " |")
                L.append(f"| spread with S35, S40 [{OOG}] | " + " | ".join(_g(rr[f]["spread_with_out_of_gate_deg"]) for f in M.FRACS) + " |")
    L += [f"\n## Summary per radius (all four cells N20 / N30, K / K_eff) [{OOG}]\n", "| read | radius | all within | outside |", "|---|---|---|---|"]
    for tag, d in res["summary"].items():
        for f, s in d.items():
            L.append(f"| {tag} | {f} R | {s['all_within']} | {', '.join(s['outside']) or '-'} {'; '.join(s['other'])} |")
    L += [f"\n## Profile [{OOG}]\n", "| N, op, read | strips with both levels within the band of S30 | largest departure (deg) at strip | largest departure, strip 24 to z 111 m |", "|---|---|---|---|"]
    for k, p in res["profile"].items():
        L.append(f"| {k.replace('|', ' ')} | {p['n_both_within']} of {p['n_strips']} | {p['max_departure_deg']:.4f} at {p['strip_of_max']} | {p['max_departure_strip24_to_z111_deg']:.4f} |")
    L += ["\n## Locality\n", "| run | flagged strips | ring read with the offending nodes left out: move (deg) | largest abs change of a flagged strip vs S30, ring / box (deg) | rotation at eta 0.25 vs S30, ring / box (deg) |", "|---|---|---|---|---|"]
    for k, r in res["locality"].items():
        m, op = k.split("|")
        lo = "; ".join(f"strip {s}: {_g(v['moves_deg'], 5)} ({v['n_removed']} of {v['n_ring']} nodes){' AFFECTED' if v['affected'] else ''}" for s, v in r["left_out"].items()) or "no strip ring contains one"
        L.append(f"| {name(m)} {op} | {r['flagged_strips']} | {lo} | {r['max_abs_flagged_deg']['ring']:.4f} / {r['max_abs_flagged_deg']['box']:.4f} | {_g(r['eta025_minus_s30_deg']['ring'], 5)} / {_g(r['eta025_minus_s30_deg']['box'], 5)} |")
    L += ["\n## Tips (m)\n", "| run | flap | edge |", "|---|---|---|"]
    for k, t in res["tips"].items():
        m, op = k.split("|")
        L.append(f"| {name(m)} {op} | {t['tip_flap_m']:.4f} | {t['tip_edge_m']:.4f} |")
    return "\n".join(L) + "\n"


def write_profile_csv(res: dict, path: Path) -> None:
    out = [f"n_op_read,strip,inc_S30,inc_S35 [{OOG}],inc_S40 [{OOG}],band_S30"]
    for k, p in res["profile"].items():
        out += [f"{k.replace('|', '_')},{i}," + ",".join(f"{p[c][i]:.6f}" for c in ("s30", "s35", "s40", "band")) for i in range(p["n_strips"])]
    path.write_text("\n".join(out) + "\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dir", type=Path, default=M.T121)
    a = ap.parse_args(argv)
    M.check_preset()
    res = build(*load(t121=a.dir))
    (a.dir / "result.json").write_text(json.dumps(res) + "\n")
    (a.dir / "tables.md").write_text(render(res))
    write_profile_csv(res, a.dir / "profile.csv")
    print(f"read: control pass {res['gates']['control']['pass']}, withheld {res['gates']['withheld']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
