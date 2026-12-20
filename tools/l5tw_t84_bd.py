"""L5 T84 step 3(a): BeamDyn standalone under the stored N20 loads (T68 chain) on a chosen SONATA blade file, and the same-load terms against the stored shell twin.

    # BeamDyn (a job, scripts/slurm/l5_t84_bd.sbatch): T68's recipe unchanged (field t64 = run 11790528 means, 7.56 rpm, root coned 4 deg, q0's discretisation), only the blade file differs
    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python -u tools/l5tw_t84_bd.py run --blade <blade.dat> --work $SCRATCH/l5_twoway/t84/bd_<tag> --out logs/l5_twoway/t84/bd_<tag>.json
    # the reading (login node): terms on both rulers, the pre-set classification, gate G-B1 against the stored T68 profiles when the old blade was run
    scripts/aeroenv.sh python tools/l5tw_t84_bd.py read --bd logs/l5_twoway/t84/bd_new.json --out logs/l5_twoway/t84/terms

``run`` sets ``l5tw_t53_bd.SONATA`` (the blade the chain splices into the converted deck) and calls ``l5tw_t68_bd.cmd_run``; nothing of the T53 / T68 files is edited.  The shell values, q0 and the stored
terms are those of ``logs/l5_twoway/t68/bd_read.json`` (the shell twin is not re-run: its field does not change with the blade).  Definitions: README section 4 of ``logs/l5_twoway/t84/README.md``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
T68_DIR = REPO / "logs/l5_twoway/t68"
OLD_BLADE = REPO / "logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat"
GATE_B1_REL = 1e-6
STATIONS = ("0.6", "0.8", "0.95")
ROW_OF = {"flap": "tip flap", "edge": "tip edge", "twist_0.6": "twist 0.6 R (rigid-slab read)", "twist_0.8": "twist 0.8 R (rigid-slab read)", "twist_0.95": "twist 0.95 R (rigid-slab read)"}
BAND_IN, BAND_OUT = 2.0, 4.0  # README 4 (pre-set): within +-2 %, beyond +-4 %
NL_TOL_PP = 0.3


def bd_values(doc: dict, field: str = "t64") -> dict:
    """``{quantity: {BDlin, BDnl}}``: tip flap and edge (last node, z = 117 m) and RDzr at r/R 0.6 / 0.8 / 0.95, totals (base + (loaded - base) / s as T53)."""
    nl, lin = doc["cases"][f"{field}_all_nl"], doc["cases"][f"{field}_all_lin"]
    out = {
        "flap": {"BDlin": lin["profile"]["flap"][-1], "BDnl": nl["profile"]["flap"][-1]},
        "edge": {"BDlin": lin["profile"]["edge"][-1], "BDnl": nl["profile"]["edge"][-1]},
    }
    for st in STATIONS:
        out[f"twist_{st}"] = {"BDlin": lin["stations"][st]["rdzr"], "BDnl": nl["stations"][st]["rdzr"]}
    return out


def terms(values: dict, rows: dict) -> dict:
    """``gap = (shell - BDlin) + (BDlin - BDnl) + (BDnl - q0)`` per row (T68 7.2); shell and q0 (OpenFAST carrier_fo, the OLD blade) are the stored ones.  Rulers: % of the OLD q0 value (T68's "% of OF")
    and % of the corrected BDlin value of the row (tip rows only)."""
    out = {}
    for key, row in ROW_OF.items():
        v = rows[row]["values"]
        shell, q0, lin, nl = v["shell"], v["OpenFAST"], values[key]["BDlin"], values[key]["BDnl"]
        t = {"shell": shell, "q0_old": q0, "BDlin": lin, "BDnl": nl, "lin": shell - lin, "nl": lin - nl, "clo": nl - q0}
        if key in ("flap", "edge"):
            t.update({f"{k}_pct_q0": 100.0 * t[k] / q0 for k in ("lin", "nl", "clo")})
            t["lin_pct_bdlin"] = 100.0 * t["lin"] / lin
            t["nl_pct_bdlin"] = 100.0 * t["nl"] / lin
        out[key] = t
    return out


def classify_flap_linear(pct: float) -> str:
    a = abs(pct)
    if a <= BAND_IN:
        return "within 2 %: as pre-set"
    if a <= BAND_OUT:
        return "between 2 % and 4 %: partly the cause, not alone"
    return "beyond 4 %: the cap area is not the cause"


def preset_reading(t: dict, rows: dict) -> dict:
    """README 4: the F1 linear term on the two rulers, E1's linear term moving less than the flap one, the nonlinear terms within 0.3 pp of their stored values (all on the old-q0 ruler of T68)."""
    st = {k: rows[row]["relative_to_OF_pct"] for k, row in (("flap", "tip flap"), ("edge", "tip edge"))}
    lin0 = {k: st[k]["linear stiffness (shell - BDlin)"] for k in st}
    nl0 = {k: st[k]["nonlinearity (BDlin - BDnl)"] for k in st}
    d_f, d_e = t["flap"]["lin_pct_q0"] - lin0["flap"], t["edge"]["lin_pct_q0"] - lin0["edge"]
    c1, c2 = classify_flap_linear(t["flap"]["lin_pct_q0"]), classify_flap_linear(t["flap"]["lin_pct_bdlin"])
    return {
        "F1_linear_pct_q0": t["flap"]["lin_pct_q0"],
        "F1_linear_pct_bdlin": t["flap"]["lin_pct_bdlin"],
        "F1_linear_class": c1,
        "F1_linear_class_bdlin_ruler": c2,
        "rulers_agree": c1 == c2,
        "F1_linear_stored_pct": lin0["flap"],
        "E1_linear_pct_q0": t["edge"]["lin_pct_q0"],
        "E1_linear_stored_pct": lin0["edge"],
        "dF1_lin_pp": d_f,
        "dE1_lin_pp": d_e,
        "E1_moves_less_than_F1": bool(abs(d_e) < abs(d_f)),
        "nl_F1_pct": t["flap"]["nl_pct_q0"],
        "nl_F1_stored_pct": nl0["flap"],
        "nl_F1_within_0p3pp": bool(abs(t["flap"]["nl_pct_q0"] - nl0["flap"]) <= NL_TOL_PP),
        "nl_E1_pct": t["edge"]["nl_pct_q0"],
        "nl_E1_stored_pct": nl0["edge"],
        "nl_E1_within_0p3pp": bool(abs(t["edge"]["nl_pct_q0"] - nl0["edge"]) <= NL_TOL_PP),
    }


def gate_b1(new: dict, stored: dict, field: str = "t64") -> dict:
    """The same tool on the OLD blade reproduces the stored T68 profiles (flap, edge, rdzr, axial of the nonlinear and linear cases and z): max difference relative to the profile scale."""
    worst, where = 0.0, ""
    for case in (f"{field}_all_nl", f"{field}_all_lin"):
        for q in ("flap", "edge", "rdzr", "axial"):
            a, b = np.asarray(new["cases"][case]["profile"][q], float), np.asarray(stored["cases"][case]["profile"][q], float)
            r = float(np.max(np.abs(a - b)) / max(float(np.max(np.abs(b))), 1e-300))
            if r > worst:
                worst, where = r, f"{case}/{q}"
    a, b = np.asarray(new["z"], float), np.asarray(stored["z"], float)
    rz = float(np.max(np.abs(a - b)) / float(np.max(np.abs(b))))
    if rz > worst:
        worst, where = rz, "z"
    return {"max_rel": worst, "where": where, "limit": GATE_B1_REL, "ok": bool(worst <= GATE_B1_REL)}


def cmd_run(a) -> int:
    import l5tw_t53_bd as B
    import l5tw_t68_bd as T68

    B.SONATA = Path(a.blade).resolve()
    print("blade:", B.SONATA, flush=True)
    return T68.cmd_run(argparse.Namespace(work=a.work, out=a.out))


def render(t: dict, pre: dict, tag: str) -> str:
    L = [f"# L5 T84 3(a): same-load terms, blade `{tag}`, field t64 (N20, run 11790528), q0 = OLD OpenFAST carrier_fo\n",
         "| row | shell | BDlin | BDnl | q0 old | lin = shell-BDlin | nl = BDlin-BDnl | clo = BDnl-q0 | lin % q0 | nl % q0 | lin % BDlin |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for k, v in t.items():
        f = lambda x: f"{x:+.4f}"  # noqa: E731
        pc = (f"{v['lin_pct_q0']:+.2f} | {v['nl_pct_q0']:+.2f} | {v['lin_pct_bdlin']:+.2f}") if "lin_pct_q0" in v else "- | - | -"
        L.append(f"| {k} | {f(v['shell'])} | {f(v['BDlin'])} | {f(v['BDnl'])} | {f(v['q0_old'])} | {f(v['lin'])} | {f(v['nl'])} | {f(v['clo'])} | {pc} |")
    L += ["", "## Pre-set reading (README 4)", ""] + [f"* {k}: {v}" for k, v in pre.items()]
    return "\n".join(L) + "\n"


def cmd_read(a) -> int:
    doc = json.loads(Path(a.bd).read_text())
    rows = json.loads((T68_DIR / "bd_read.json").read_text())["rows"]
    t = terms(bd_values(doc), rows)
    pre = preset_reading(t, rows)
    Path(a.out).mkdir(parents=True, exist_ok=True)
    res = {"bd": str(a.bd), "terms": t, "preset": pre}
    if a.control:
        res["gate_B1"] = gate_b1(doc, json.loads((T68_DIR / "bd_t64.json").read_text()))
    Path(a.out, "terms.json").write_text(json.dumps(res, indent=1) + "\n")
    Path(a.out, "terms.md").write_text(render(t, pre, str(a.tag)) + (f"\nG-B1: {res['gate_B1']}\n" if a.control else ""))
    print(Path(a.out, "terms.md").read_text())
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--blade", type=Path, default=OLD_BLADE)
    r.add_argument("--work", type=Path, required=True)
    r.add_argument("--out", type=Path, required=True)
    q = sub.add_parser("read")
    q.add_argument("--bd", type=Path, required=True)
    q.add_argument("--out", type=Path, required=True)
    q.add_argument("--tag", default="corrected")
    q.add_argument("--control", action="store_true", help="the bd json is the OLD blade through this tool: also evaluate gate G-B1 against the stored T68 profiles")
    a = ap.parse_args(argv)
    return cmd_run(a) if a.cmd == "run" else cmd_read(a)


if __name__ == "__main__":
    raise SystemExit(main())
