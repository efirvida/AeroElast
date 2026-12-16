"""L5 two-way T56 (S5 S15 S16, S8 respected): the readings of README Part A / B and the closed gap table, from the reads of ``tools/l5tw_t56_reads.py`` and the jsons of the twin / ccx / nl stages.

Login-sized (json + numpy).  Every reading is a function of ``tools/l5tw_t56_core.py`` (fixed in the README before any number was computed); this file only assembles.  Writes ``table.json`` and ``table.md`` next
to ``--out``.  A missing input is reported as ``not_run``, never replaced.

    scripts/aeroenv.sh python tools/l5tw_t56_table.py --out logs/l5_twoway/t56/table.md
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t56_core as C  # noqa: E402

T56 = REPO / "logs/l5_twoway/t56"
T53J = REPO / "logs/l5_twoway/t53/table.json"
READS = ("skin_arc", "box", "skin_noTE_arc")
D_BD_DEG = -0.446711673945309  # T53 table.json hw3b.fields.t51.D_rdzr (read from the file by ``main``; this is the default of the tests)


def val(reads: dict, name: str, key: str) -> float:
    return float(reads[name]["station"][key]["value"])


def te_pair(reads: dict, name: str) -> tuple[float, float]:
    return C.te_rot(val(reads, name, "skin_arc"), val(reads, name, "box")), C.te_rot2(val(reads, name, "skin_arc"), val(reads, name, "skin_noTE_arc"))


def a1_block(reads: dict, twin: dict) -> dict:
    """A.4: ``o`` (i), ``c`` (ii), ``w`` (iii), ``q`` (iv, context): the reads, ``TE_rot`` / ``TE_rot2``, the change relative to (i) and the TE-panel force share at the strips bracketing 0.95 R."""
    names = {"o": "n20o", "c": "n20oc", "w": "n20ow", "q": "n20oq"}
    base = te_pair(reads, names["o"])
    out = {}
    for v, n in names.items():
        if n not in reads:
            continue
        te, te2 = te_pair(reads, n)
        sh = (twin.get("te_shares", {}).get(v if v == "o" else f"o{v}", {}) or {}).get("bracketing")
        out[v] = {"field": n, **{k: val(reads, n, k) for k in READS}, "te_rot": te, "te_rot2": te2, "rel": C.rel_change(te, base[0]), "rel2": C.rel_change(te2, base[1]),
                  "te_force_share_bracketing": None if not sh else [None if s is None else s["te_force_share"] for s in sh]}
    cls = C.a1_class(out["c"]["rel"], out["w"]["rel"], out["q"]["rel"] if "q" in out else None)
    cls2 = C.a1_class(out["c"]["rel2"], out["w"]["rel2"], out["q"]["rel2"] if "q" in out else None)
    return {"variants": out, "class": cls, "class_te_rot2": cls2, "agree": cls["class"] == cls2["class"]}


def a2_block(reads: dict) -> dict:
    """A.5: ``TE_rot`` of the common T51 strip loads on N20 and N30, set ``s`` (production path) and ``sc`` (cap-only)."""
    out = {}
    for k in ("s", "sc"):
        if f"n20{k}" not in reads or f"n30{k}" not in reads:
            continue
        te20, te30 = te_pair(reads, f"n20{k}"), te_pair(reads, f"n30{k}")
        out[k] = {"te_rot": {"n20": te20[0], "n30": te30[0]}, "te_rot2": {"n20": te20[1], "n30": te30[1]}, "class": C.a2_class(te20[0], te30[0]), "class_te_rot2": C.a2_class(te20[1], te30[1]),
                  "reads": {k2: {"n20": val(reads, f"n20{k}", k2), "n30": val(reads, f"n30{k}", k2)} for k2 in READS}}
    return out


def a3_block(reads: dict) -> dict:
    """A.6: ccx S8R (P parked linear vs ours K only ``n20ok``; R rotating perturbation vs ours K + K_G ``n20og``).  Gate on the parked production read; nothing is read when it fails."""
    pairs = {"P": ("ccx_n20_P", "n20ok"), "R": ("ccx_n20_R", "n20og")}
    if not all(a in reads and b in reads for a, b in pairs.values()):
        return {"status": "not_run"}
    gate = C.a3_gate(val(reads, pairs["P"][0], "skin_arc"), val(reads, pairs["P"][1], "skin_arc"))
    out = {"status": "run"}
    for k, (cx, ours) in pairs.items():
        te_c, te_o = te_pair(reads, cx), te_pair(reads, ours)
        out[k] = {"gate": gate, "gate_note": None if k == "P" else "the gate of the parked case applies to both", "ccx": {r: val(reads, cx, r) for r in READS}, "ours": {r: val(reads, ours, r) for r in READS},
                  "te_rot": {"ccx": te_c[0], "ours": te_o[0]}, "te_rot2": {"ccx": te_c[1], "ours": te_o[1]}, "class": C.a3_class(te_c[0], te_o[0]) if gate else None,
                  "class_te_rot2": C.a3_class(te_c[1], te_o[1]) if gate else None, "production_diff_deg": val(reads, cx, "skin_arc") - val(reads, ours, "skin_arc")}
    return out


def b_block(reads: dict, label: str, d_bd: float, lam_reached: float, lam_nl: float = 1.0, require_full: bool = True) -> dict:
    """B.2: ``D_shell = read(nl) - read(lin)`` for the production and box reads from the fields ``nl_n20_<label>_lam<lam_nl>`` and ``..._lam0.01`` and the fixed reading against ``d_bd``."""
    a, b = f"nl_n20_{label}_lam{lam_nl:g}", f"nl_n20_{label}_lam{C.EPS_LIN:g}"
    if a not in reads or b not in reads:
        return {"status": "not_evaluated", "reason": f"field {a} or {b} absent", "lam_reached": lam_reached}
    keys = ("skin_arc", "box")
    d = C.d_shell({k: val(reads, a, k) for k in keys}, {k: val(reads, b, k) for k in keys})
    out = C.b_reading(d, d_bd, lam_reached=lam_reached, require_full=require_full)
    out["reads"] = {"nl": {k: val(reads, a, k) for k in keys}, "lin": {k: val(reads, b, k) for k in keys}, "lam_nl": lam_nl}
    return out


def load_json(p: Path):
    return json.loads(p.read_text()) if p.exists() else None


def load_reads() -> dict:
    return {p.stem[len("reads_") :]: json.loads(p.read_text()) for p in sorted((T56 / "reads").glob("reads_*.json"))}


def g(x, nd: int = 4) -> str:
    return "n/a" if x is None or x != x else f"{x:+.{nd}f}"


def md(rows, head) -> list[str]:
    return ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + ["| " + " | ".join(str(c) for c in r) + " |" for r in rows] + [""]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=T56 / "table.md")
    a = ap.parse_args(argv)
    reads, t53 = load_reads(), json.loads(T53J.read_text())
    d_bd = t53["hw3b"]["fields"]["t51"]["D_rdzr"]
    twin = {t: load_json(T56 / "twin" / f"twin_{t}.json") or {} for t in ("n20", "n30")}
    doc: dict = {"d_bd": d_bd, "fields_read": sorted(reads)}
    out = ["# L5 T56: TE-panel rotation and the nonlinearity in isolation (tools/l5tw_t56_table.py; readings fixed in README Part A / B)", ""]
    # A.2 gate
    if "n20o" in reads:
        run = t53["reads"]["t51"]
        gate = C.twin_gate({k: val(reads, "n20o", k) for k in READS}, {k: run[k] for k in READS}, (twin["n20"].get("gate_displacement") or {}).get("rel_L2_U_vs_run_mean", float("nan")))
        doc["gate"] = gate
        out += ["## A.2 Gate of the twin (n20o vs the run's own mean reads, tolerance 0.003 deg per read and 1e-4 relative L2 of U)", ""]
        out += md([[k, g(run[k], 5), g(val(reads, "n20o", k), 5), g(gate["dev_deg"][k], 5)] for k in READS], ["read at 0.95 R", "T53 (run mean field)", "twin", "twin - run"])
        out += [f"relative L2 of U against the stored mean displacement: {gate['rel_l2_u']:.3e}; **GATE {'PASSED' if gate['passed'] else 'FAILED'}**", ""]
    cons = (twin["n20"].get("conservation") or {}) | {f"n30:{k}": v for k, v in (twin["n30"].get("conservation") or {}).items()}
    if cons:
        out += ["Conservation of the strip force / moment against the base field (max over strips, gate 1e-9): " + "; ".join(f"{k} {v['max_rel_dev_force']:.1e} / {v['max_rel_dev_moment']:.1e}" for k, v in cons.items()), ""]
    # A1
    if all(k in reads for k in ("n20o", "n20oc", "n20ow")):
        a1 = a1_block(reads, twin["n20"])
        doc["A1"] = a1
        out += ["## A.4 A1: load application (T51 stored loads, N20, 0.95 R, deg)", ""]
        rows = [[v, d["field"], g(d["skin_arc"]), g(d["box"]), g(d["skin_noTE_arc"]), g(d["te_rot"]), f"{d['rel']:.3f}", g(d["te_rot2"]), f"{d['rel2']:.3f}",
                 "n/a" if not d["te_force_share_bracketing"] else " / ".join(g(s, 3) for s in d["te_force_share_bracketing"])] for v, d in a1["variants"].items()]
        out += md(rows, ["variant", "field", "production", "box", "skin_noTE_arc", "TE_rot", "rel", "TE_rot2", "rel2", "TE force share at the 2 strips"])
        out += [f"class ({a1['class']['class']}; TE_rot2: {a1['class_te_rot2']['class']}; agree {a1['agree']}); production path vs the pressure law: {a1['class']['production_path']}", ""]
    a2 = a2_block(reads)
    if a2:
        doc["A2"] = a2
        out += ["## A.5 A2: mesh trend (T51 strips through the production projector of each mesh)", ""]
        rows = []
        for k, d in a2.items():
            for r in READS:
                rows.append([k, r, g(d["reads"][r]["n20"]), g(d["reads"][r]["n30"]), g(d["reads"][r]["n30"] - d["reads"][r]["n20"])])
            rows.append([k, "TE_rot", g(d["te_rot"]["n20"]), g(d["te_rot"]["n30"]), f"{d['class']['change']:.3f} -> {d['class']['class']}"])
            rows.append([k, "TE_rot2", g(d["te_rot2"]["n20"]), g(d["te_rot2"]["n30"]), f"{d['class_te_rot2']['change']:.3f} -> {d['class_te_rot2']['class']}"])
        out += md(rows, ["set", "quantity", "N20", "N30", "N30 - N20 / relative change -> class"])
    a3 = a3_block(reads)
    doc["A3"] = a3
    if a3.get("status") == "run":
        out += ["## A.6 A3: CalculiX S8R vs ours, same mesh and loads (aero increments, 0.95 R, deg)", ""]
        rows = [[k, "ccx / ours", " / ".join(g(a3[k]["ccx"][r]) + " " + g(a3[k]["ours"][r]) for r in READS), g(a3[k]["te_rot"]["ccx"]) + " / " + g(a3[k]["te_rot"]["ours"]),
                 (a3[k]["class"] or {}).get("class", "gate failed"), g(a3[k]["production_diff_deg"])] for k in ("P", "R")]
        out += md(rows, ["case", "", "production, box, noTE (ccx ours)", "TE_rot ccx / ours", "class", "production ccx - ours"])
    else:
        out += ["## A.6 A3: not run (no ccx fields)", ""]
    # B
    docs = {lab: load_json(T56 / "nl" / f"nl_{lab}.json") for lab in ("o", "oc", "o_fine", "oc_fine")}
    doc["B"] = {}
    for lab, d in docs.items():
        if not d:
            continue
        stop = d.get("stop") or {}
        base = lab.split("_")[0]
        reached = stop.get("reached_lam", 0.0)
        blk = b_block(reads, lab, d_bd, reached, lam_nl=1.0)
        if blk["status"] == "not_evaluated" and reached >= 0.02:
            blk["fallback_lower_load"] = {"lam": reached, "note": "needs BeamDyn at this scale: see README results"}
        doc["B"][lab] = {"stop": stop, "cf_steps": d.get("cf_steps"), "centrifugal": d.get("centrifugal"), "march": d.get("march"), "steps": d["steps"], "reading": blk, "residual_at_failure_start": d.get("residual_at_failure_start"), "factorisations": d.get("factorisations")}
        out += [f"## B: TL march `{lab}` (loads {d['loads']}, Newton {d.get('newton', 'full')}, max {d.get('max_it')} iterations per step)", "", f"centrifugal state: {d.get('centrifugal')}; aero march: {d.get('march')}; stop: {stop}", ""]
        out += md([[s["mu"], s["from_mu"], s["converged"], s["iterations"], " ".join(f"{h:.1e}" for h in s["rel_history"])] for s in d.get("cf_steps", [])], ["mu (omega^2 / rated)", "from", "converged", "its", "|R|/(mu|f_cf|) per iteration"])
        out += md([[s["lam"], s["from_lam"], s["converged"], s["iterations"], " ".join(f"{h:.1e}" for h in s["rel_history"])] for s in d["steps"]], ["lam", "from", "converged", "its", "|R|/(lam|f|) per iteration"])
        out += [f"reading: {blk['status']}  {json.dumps({k: v for k, v in blk.items() if k in ('d', 'band', 'inside', 'reads')})}", ""]
    # closed gap table
    ch = t53["chains"]
    out += ["## A.7 Closed gap table (T51, N20, deg): L148 rows; the nonlinearity row with the shell value where evaluated", ""]
    rows = []
    for r in ("box", "skin_noTE_arc"):
        t = ch[r]["terms"]
        terms = {"phase": t["phase"], "read": t["read"], "structure": t["structure_linear"], "nonlinearity": t["nonlinearity"], "loads": t["load"], "closure": t["closure"]}
        row = [r, *[g(terms[k]) for k in C.GAP_ROWS], g(C.gap_chain(terms)["sum"])]
        rows.append(row)
        for lab, bd in doc["B"].items():
            rd = bd["reading"]
            if rd.get("status") in ("confirmed", "partly", "not_confirmed"):
                shell = -(rd["d"]["box"] if r == "box" else rd["d"]["skin_arc"])
                ch2 = C.gap_chain(terms, nonlinearity=shell)
                rows.append([f"{r}, shell nl ({lab})", *[g(ch2[k]) for k in C.GAP_ROWS], g(ch2["sum"])])
    out += md(rows, ["R", *C.GAP_ROWS, "sum (arithmetic)"])
    vals = {"production, as is (S5 row)": t53["inputs"]["production_s5_t51"], "box": t53["reads"]["t51"]["box"], "skin_noTE_arc": t53["reads"]["t51"]["skin_noTE_arc"], "skin_noTE_equal": t53["reads"]["t51"]["skin_noTE_equal"]}
    terms_d = {"BeamDyn (T53)": d_bd}
    for lab, bd in doc["B"].items():
        rd = bd["reading"]
        if rd.get("status") in ("confirmed", "partly", "not_confirmed"):
            terms_d[f"shell {lab} (box)"] = rd["d"]["box"]
    doc["S5"] = {name: C.s5_rows(vals, q0=t53["inputs"]["q0"], d_term=d) for name, d in (("without", None), *terms_d.items())}
    rows = []
    for k in vals:
        w0 = doc["S5"]["without"][k]["without"]
        rows.append([k, g(w0["value"]), f"{w0['error_pct']:+.2f} % {w0['verdict']}", *[f"{g(doc['S5'][n][k]['with']['value'])} {doc['S5'][n][k]['with']['error_pct']:+.2f} % {doc['S5'][n][k]['with']['verdict']}" for n in terms_d]])
    out += ["S5 row under each candidate definition, 5 % tolerance, error (value - q0) / q0, `with` = value + D (additivity ASSUMED: arithmetic, not a measurement). NOTHING IS CHOSEN.", ""]
    out += md(rows, ["definition", "without the term", "", *[f"with D = {n}" for n in terms_d]])
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text("\n".join(out) + "\n")
    a.out.with_suffix(".json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    print(f"written {a.out} ({len(out)} lines)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
