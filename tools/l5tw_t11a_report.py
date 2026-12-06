"""L5 two-way T11a (S8 S2): tables of our total-Lagrangian path vs CalculiX NLGEOM on the T10 proxy.

    scripts/aeroenv.sh python tools/l5tw_t11a_report.py --ours logs/l5_twoway/t11a/run/t11a_ours_N8_lam.json --t10 logs/l5_twoway/t10/run/t10_N8.json \
        [--ccx-rot logs/l5_twoway/t11a/run/t11a_ccx_N8.json] [--t10-npz <work>/uni_parked_nl_a_fields.npz] --out logs/l5_twoway/t11a/tables.md

Rule of comparison (``tools/l5tw_t11a_core`` docstring): floor of a quantity = |ours_lin - ccx_lin|, agreement on an increment ``D = q(lam) - q_lin`` when
``|D_ours - D_ccx| <= max(floor, 5 % |D_ccx|)``.  Parked, two realisations of ours: ``A`` = the proxy modulus of the T10 json (the specification), ``B`` = the modulus scaled
so that OUR linear tip flap equals ccx's (exact from the A march by ``scale_reading``, the ratio ``s`` is in the ours json); the rotating case is A only.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import l5tw_t10_core as K10  # noqa: E402
import l5tw_t11a_core as C  # noqa: E402

LAMS = (0.01, 0.1, 0.5, 1.0)


def nearest(d: dict, lam: float, rtol: float = 1e-8):
    """The value of the float-keyed dict ``d`` at the key within ``rtol`` (relative) of ``lam`` (None if absent)."""
    for k in d:
        if abs(float(k) - lam) <= rtol * max(1.0, abs(lam)):
            return d[k]
    return None


def ours_nl(ent: dict) -> dict:
    """``{lam: reading}`` of the ``nl`` block of an ours state entry."""
    return {float(v["lam"]): C.reading_from_json(v["reading"]) for v in ent.get("nl", {}).values()}


def ccx_nl_of(block: dict) -> dict:
    """``{lam: reading}`` of a ccx proxy case (``doc["ccx"][name]``, keys ``"0.1"`` ...)."""
    return {float(k): C.reading_from_json(v) for k, v in block.items()}


def calibrated(nl_a: dict, lin_a: dict, s: float, lams) -> tuple[dict, dict]:
    """``(lin_B, {lam: reading_B})`` of the modulus-scaled proxy from the A march (``scale_reading`` docstring); loads of A missing from the march are skipped."""
    out = {}
    for lam in lams:
        rd = nearest(nl_a, lam / s)
        if rd is not None:
            out[lam] = C.scale_reading(rd, 1.0 / s)
    return C.scale_reading(lin_a, 1.0 / s), out


def fmt_reading(label, rd, note=""):
    return K10.reading_row(label, rd, note)


def judge_rows(table: dict, title: str) -> list[str]:
    """Markdown rows of a ``compare_increments`` table."""
    out = [f"### {title}", "", r"| lam | quantity | D ours | D ccx | gap / \|D ccx\| | gap | floor | allowed | gap / allowed | ok |", "|---|---|---|---|---|---|---|---|---|---|"]
    for lam, row in table.items():
        for q, j in row.items():
            ratio = "n/a" if j["gap_over_allowed"] is None else f"{j['gap_over_allowed']:.2f}"
            rel = "n/a" if j["gap_rel_ccx"] is None else f"{j['gap_rel_ccx']:.1%}"
            out.append(f"| {lam:g} | {q} | {j['d_ours']:+.5f} | {j['d_ccx']:+.5f} | {rel} | {j['gap']:.5f} | {j['floor']:.5f} | {j['allowed']:.5f} | {ratio} | {'yes' if j['ok'] else '**NO**'} |")
    v = C.verdict(table)
    out += ["", "per lam ok/n: " + ", ".join(f"{lam:g}: {p['ok']}/{p['n']}" for lam, p in v["per_lam"].items()) + f"; all ok: {v['all_ok']}", ""]
    return out


def readings_block(title, lin_o, lin_c, nl_o, nl_c, lams) -> list[str]:
    out = [f"### {title}", "", *K10.TABLE_HEAD]
    out.append(fmt_reading("ccx lin", lin_c))
    out.append(fmt_reading("ours lin", lin_o, "gap to ccx: " + ", ".join(f"{q} {v:+.4f}" for q, v in {"flap": lin_o["tip_flap"] - lin_c["tip_flap"], "edge": lin_o["tip_edge"] - lin_c["tip_edge"]}.items())))
    for lam in lams:
        if lam in nl_c:
            out.append(fmt_reading(f"ccx nl {lam:g}", nl_c[lam]))
        if lam in nl_o:
            out.append(fmt_reading(f"ours nl {lam:g}", nl_o[lam]))
    return out + [""]


def t10_fields(npz) -> dict:
    """``{lam: (n, 3) block}`` of a T10 / T11a ccx fields file: T10 stores ``labels`` and ``u0, u1, ...``; T11a ``<case>_u_<lam>`` keys (case name kept in the key)."""
    if "labels" in npz.files:
        return {float(lab): np.asarray(npz[f"u{i}"], float) for i, lab in enumerate(npz["labels"])}
    return {float(k.rsplit("_u_", 1)[1]): np.asarray(npz[k], float) for k in npz.files if "_u_" in k}


def ours_fields(npz, state: str = "parked") -> dict:
    """``{lam: (n, 3) total field}`` of the ours npz (keys ``<state>_u_<lam>``)."""
    pre = f"{state}_u_"
    return {float(k[len(pre):]): np.asarray(npz[k], float) for k in npz.files if k.startswith(pre)}


def field_rows(f_o: dict, f_c: dict, f3, lams, s=None) -> list[str]:
    """Per-unit work ``W = 1/2 f . u(lam) / lam`` (-> 1/2 f . u_lin) and the relative L2 distance of the translation fields at each ccx load; ours is taken at ``lam`` (A) or,
    with ``s``, at ``lam / s`` (B: ``u_B(lam) = u_A(lam / s)``).  The load vector ``f3`` is the unit channel-a load."""
    out = ["| lam | W ours [J] | W ccx [J] | W gap | rel L2 of u (ours - ccx) |", "|---|---|---|---|---|"]
    for lam in lams:
        u_o = nearest(f_o, lam if s is None else lam / s)
        u_c = nearest(f_c, lam)
        if u_o is None or u_c is None:
            continue
        w_o, w_c = C.half_fu(f3, u_o) / lam, C.half_fu(f3, u_c) / lam
        out.append(f"| {lam:g} | {w_o:.5g} | {w_c:.5g} | {w_o / w_c - 1:+.3%} | {C.rel_l2(u_o, u_c):.4%} |")
    return out + [""]


def build(args) -> str:
    ours = json.loads(Path(args.ours).read_text())
    t10 = json.loads(Path(args.t10).read_text())
    md = [f"# L5 T11a tables (N8, proxy E = {ours['E_Pa']:.6e} Pa, kind {ours['kind']}, ours job {ours.get('jobid')}); per unit load; twist deg at r/R 0.6 / 0.8 / 0.95", "", f"mesh: {ours['mesh']}", ""]
    ccx_lin = C.reading_from_json(t10["ccx"]["uni_parked_lin_a"]["1"])
    ccx_nl = ccx_nl_of(t10["ccx"]["uni_parked_nl_a"])
    p = ours.get("parked", {})
    if p:
        lin_o = C.reading_from_json(p["lin"]["reading"])
        lin_t = C.reading_from_json(p["lin_tangent"]["reading"])
        s = p.get("s_modulus_ratio")
        md += ["## 1. Parked, linear (ours K / K_T(0) vs ccx S8R)", "", *K10.TABLE_HEAD, fmt_reading("ccx S8R lin", ccx_lin), fmt_reading("ours K", lin_o),
               fmt_reading("ours K_T(0)", lin_t), ""]
        md += ["gap ours - ccx: flap " + f"{lin_o['tip_flap'] / ccx_lin['tip_flap'] - 1:+.3%}, edge {lin_o['tip_edge'] / ccx_lin['tip_edge'] - 1:+.3%}, twist "
               + ", ".join(f"{q} {C.flat(lin_o)[q] - C.flat(ccx_lin)[q]:+.4f}" for q in C.QUANTITIES[2:]) + f"; s = ours / ccx linear tip flap = {s:.6f}" if s else "", ""]
        mar = p.get("march", {})
        md += ["## 2. Parked, TL Newton march (T8 sub-step logic)", "", f"targets {p.get('targets')}", (f"reached {mar.get('reached')}; stop lam {mar.get('lam_stop')}; complete {mar.get('complete')}; halvings {mar.get('halvings')}; "
                f"attempts {mar.get('attempts')}; wall {mar.get('wall_s', 0):.0f} s; factorisations {mar.get('factorisations')}"), ""]
        steps = p.get("steps", [])
        md += ["Newton steps (lam, converged, iterations, final |R|/(lam|f|), stalled):", "", "| lam | converged | its | final rel residual | stalled |", "|---|---|---|---|---|"]
        md += [f"| {st['lam']:.6g} | {st['converged']} | {st['iterations']} | {st['rel_history'][-1]:.1e} | {st['stalled']} |" for st in steps] + [""]
        nl_a = ours_nl(p)
        lams = [x for x in LAMS if x in ccx_nl]
        md += readings_block("A: same E (specification)", lin_o, ccx_lin, {x: nearest(nl_a, x) for x in lams if nearest(nl_a, x)}, ccx_nl, lams)
        md += judge_rows(C.compare_increments(lin_o, {x: nearest(nl_a, x) for x in lams if nearest(nl_a, x)}, ccx_lin, ccx_nl), "A: nl - lin, same E")
        if s:
            lin_b, nl_b = calibrated(nl_a, lin_o, s, lams)
            md += readings_block(f"B: modulus x {s:.5f} (same linear tip flap as ccx; exact from the A march at lam / s)", lin_b, ccx_lin, nl_b, ccx_nl, lams)
            md += judge_rows(C.compare_increments(lin_b, nl_b, ccx_lin, ccx_nl), "B: nl - lin, same linear tip flap")
        if args.ours_npz and args.t10_npz:
            no, nc = np.load(args.ours_npz), np.load(args.t10_npz)
            f_o, f_c = ours_fields(no, "parked"), t10_fields(nc)
            f3 = np.asarray(no["fa3"], float) if "fa3" in no.files else C.cload_from_deck(Path(args.deck).read_text(), len(next(iter(f_o.values()))))
            md += ["### Work of the load and field distance, parked (ccx fields = the T10 ones)", "", "A (same E):", "", *field_rows(f_o, f_c, f3, lams)]
            if s:
                md += ["B (u_B(lam) = u_A(lam / s)):", "", *field_rows(f_o, f_c, f3, lams, s)]
    r = ours.get("rot", {})
    if r:
        md += ["## 3. Rotating (CENTRIF 7.56 rpm), A only", "", f"ours: {r.get('centrifugal')}", ""]
        ccx_rot = json.loads(Path(args.ccx_rot).read_text()) if args.ccx_rot else None
        if ccx_rot and "uni_rot_nl_a" in ccx_rot.get("ccx", {}):
            lin_c = C.reading_from_json(ccx_rot["ccx"]["uni_rot_lin_a"]["1"])
            nl_c = ccx_nl_of(ccx_rot["ccx"]["uni_rot_nl_a"])
            nl_o = ours_nl(r)
            lin_o = C.reading_from_json(r["lin"]["reading"])
            lams = [x for x in LAMS if x in nl_c]
            have = {x: nearest(nl_o, x) for x in lams if nearest(nl_o, x)}
            md += [f"ccx centrifugal state tip: {ccx_rot['cases']['uni_rot_nl_a'].get('u0_tip')}", ""]
            md += readings_block("rot: values", lin_o, lin_c, have, nl_c, lams)
            md += judge_rows(C.compare_increments(lin_o, have, lin_c, nl_c), "rot: nl - lin (own linear: ours K+K_G+K_SP, ccx perturbation)")
            if 0.01 in have and 0.01 in nl_c:
                ref_o, ref_c = have[0.01], nl_c[0.01]
                lam2 = [x for x in lams if x > 0.01]
                md += judge_rows(C.compare_increments(ref_o, {x: have[x] for x in lam2 if x in have}, ref_c, {x: nl_c[x] for x in lam2}), "rot: q(lam) - q(0.01), each code's own nonlinear lam = 0.01 state")
        else:
            md += ["(no ccx rotating NLGEOM result)", ""]
    return "\n".join(md) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--ours", required=True)
    ap.add_argument("--t10", required=True)
    ap.add_argument("--ccx-rot", default=None)
    ap.add_argument("--ours-npz", default=None)
    ap.add_argument("--t10-npz", default=None)
    ap.add_argument("--deck", default=None, help="a ccx deck of the lam = 1 parked channel-a case (its first *CLOAD card = the unit load), used when the ours npz has no fa3")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    text = build(args)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(text)
    print(f"written {args.out} ({len(text)} bytes)")


if __name__ == "__main__":
    main()
