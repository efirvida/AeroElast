"""L5 two-way T11b (S8, via the T11a tools): N8 -> N15 -> N20 trend of the ours-vs-ccx comparison on the uniform-thickness isotropic proxy, parked.

    scripts/aeroenv.sh python tools/l5tw_t11a_trend.py --case 8 <ours.json> <ccx.json> <ours.npz> <ccx.npz> <ccx deck for the unit load> \
        --case 15 <ours.json> --case 20 <ours.json> <ccx.json> <ours.npz> <ccx.npz> [<deck>] --out logs/l5_twoway/t11a/trend.md

Per mesh (``--case N ours.json [ccx.json ours.npz ccx.npz [deck]]``; ccx files have the T10 / T11a layout ``ccx.uni_parked_{lin,nl}_a``): the linear gap ours - ccx, the relative nonlinear
flap softening ``D / q_lin`` of each code, the ratio ``D_ours / D_ccx`` per quantity at lam 0.5 and 1 for A (same E) and B (E scaled so the linear tip flap equals ccx's, exact by
``l5tw_t11a_core.scale_reading``), the relative L2 distance of the displacement fields and the per-unit-work gap.  A mesh without ccx files gives the ours-only columns.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import l5tw_t11a_core as C  # noqa: E402
import l5tw_t11a_report as R  # noqa: E402

LAMS = (0.5, 1.0)


def ratios(d_ours: dict, d_ccx: dict) -> dict:
    """``{quantity: d_ours / d_ccx}`` (None where ccx's increment vanishes)."""
    return {q: (None if abs(d_ccx[q]) < 1e-12 else d_ours[q] / d_ccx[q]) for q in C.QUANTITIES}


def rel_flap_effect(lin: dict, nl: dict) -> float:
    """``(q_nl - q_lin) / q_lin`` of the tip flap per unit load."""
    return (nl["tip_flap"] - lin["tip_flap"]) / lin["tip_flap"]


def field_metrics(f_o: dict, f_c: dict, f3, lam: float, s=None) -> dict | None:
    """Per-unit work of both codes at the ccx load ``lam`` (ours read at ``lam`` or ``lam / s``), their relative gap and the relative L2 distance of the fields."""
    u_o, u_c = R.nearest(f_o, lam if s is None else lam / s), R.nearest(f_c, lam)
    if u_o is None or u_c is None:
        return None
    w_o, w_c = C.half_fu(f3, u_o) / lam, C.half_fu(f3, u_c) / lam
    return {"w_ours": w_o, "w_ccx": w_c, "w_gap": w_o / w_c - 1.0, "l2": C.rel_l2(u_o, u_c)}


def summarize(ours: dict, ccx_lin: dict | None, ccx_nl: dict | None, f_o: dict | None = None, f_c: dict | None = None, f3=None, lams=LAMS) -> dict:
    """Numbers of one mesh from the ours json (``parked`` entry) and, when given, the ccx readings and the field dicts."""
    p = ours["parked"]
    lin_o = C.reading_from_json(p["lin"]["reading"])
    nl_o = R.ours_nl(p)
    s = p.get("s_modulus_ratio")
    out = {"n_nodes": ours.get("n_nodes"), "mesh": ours["mesh"], "s": s, "march": {"reached": p["march"]["reached"], "complete": p["march"]["complete"], "halvings": p["march"]["halvings"]},
           "rel_flap_ours": {}, "rel_flap_ccx": {}, "ratio_A": {}, "ratio_B": {}, "fields_A": {}, "fields_B": {}}
    for lam in lams:
        rd = R.nearest(nl_o, lam)
        if rd is not None:
            out["rel_flap_ours"][lam] = rel_flap_effect(lin_o, rd)
    if ccx_lin is None or ccx_nl is None:
        return out
    flat_o, flat_c = C.flat(lin_o), C.flat(ccx_lin)
    out["lin_gap"] = {"tip_flap_rel": flat_o["tip_flap"] / flat_c["tip_flap"] - 1.0, "tip_edge_rel": flat_o["tip_edge"] / flat_c["tip_edge"] - 1.0,
                      "twist_deg": {q: flat_o[q] - flat_c[q] for q in C.QUANTITIES[2:]}}
    lin_b, nl_b = R.calibrated(nl_o, lin_o, s, list(lams)) if s else (None, {})
    for lam in lams:
        if lam in ccx_nl:
            out["rel_flap_ccx"][lam] = rel_flap_effect(ccx_lin, ccx_nl[lam])
            d_c = C.increment(ccx_nl[lam], ccx_lin)
            rd = R.nearest(nl_o, lam)
            if rd is not None:
                out["ratio_A"][lam] = ratios(C.increment(rd, lin_o), d_c)
            if lam in nl_b:
                out["ratio_B"][lam] = ratios(C.increment(nl_b[lam], lin_b), d_c)
        if f_o is not None and f_c is not None and f3 is not None:
            out["fields_A"][lam] = field_metrics(f_o, f_c, f3, lam)
            if s:
                out["fields_B"][lam] = field_metrics(f_o, f_c, f3, lam, s)
    return out


def _g(v, p=2):
    return "n/a" if v is None else f"{v:.{p}f}"


def render(summ: dict) -> str:
    """Markdown tables from ``{N: summarize(...)}``."""
    ns = sorted(summ)
    md = ["# L5 T11b trend (parked, proxy E fixed at the N8 calibration)", "", "| N | nodes | march reached | halvings |", "|---|---|---|---|"]
    md += [f"| {n} | {summ[n]['n_nodes']} | {summ[n]['march']['reached']} | {summ[n]['march']['halvings']} |" for n in ns]
    md += ["", "## linear gap ours - ccx", "", "| N | tip flap | tip edge | tw 0.6 | tw 0.8 | tw 0.95 [deg] |", "|---|---|---|---|---|---|"]
    for n in ns:
        g = summ[n].get("lin_gap")
        if g:
            md.append(f"| {n} | {g['tip_flap_rel']:+.2%} | {g['tip_edge_rel']:+.2%} | " + " | ".join(f"{g['twist_deg'][q]:+.4f}" for q in C.QUANTITIES[2:]) + " |")
    md += ["", "## relative nonlinear tip-flap effect (q_nl - q_lin) / q_lin", "", "| N | ours 0.5 | ccx 0.5 | ours 1 | ccx 1 |", "|---|---|---|---|---|"]
    for n in ns:
        o, c = summ[n]["rel_flap_ours"], summ[n]["rel_flap_ccx"]
        cell = lambda d, k: "n/a" if k not in d else f"{d[k]:+.3%}"  # noqa: E731
        md.append(f"| {n} | {cell(o, 0.5)} | {cell(c, 0.5)} | {cell(o, 1.0)} | {cell(c, 1.0)} |")
    for tag in ("A", "B"):
        md += ["", f"## D_ours / D_ccx ({'same E' if tag == 'A' else 'E scaled to the ccx linear tip flap'})", "", "| N | lam | tip flap | tip edge | tw 0.6 | tw 0.8 | tw 0.95 |", "|---|---|---|---|---|---|---|"]
        for n in ns:
            for lam, r in sorted(summ[n][f"ratio_{tag}"].items()):
                md.append(f"| {n} | {lam:g} | " + " | ".join(_g(r[q]) for q in C.QUANTITIES) + " |")
    md += ["", "## field L2 distance and per-unit-work gap (ours - ccx)", "", "| N | reading | lam | rel L2 | W gap |", "|---|---|---|---|---|"]
    for n in ns:
        for tag in ("A", "B"):
            for lam, m in sorted(summ[n][f"fields_{tag}"].items()):
                if m:
                    md.append(f"| {n} | {tag} | {lam:g} | {m['l2']:.3%} | {m['w_gap']:+.3%} |")
    return "\n".join(md) + "\n"


def load_case(spec: list[str]) -> tuple[int, dict]:
    n = int(spec[0])
    ours = json.loads(Path(spec[1]).read_text())
    if len(spec) < 3:
        return n, summarize(ours, None, None)
    ccx = json.loads(Path(spec[2]).read_text())
    ccx_lin = C.reading_from_json(ccx["ccx"]["uni_parked_lin_a"]["1"])
    ccx_nl = R.ccx_nl_of(ccx["ccx"]["uni_parked_nl_a"])
    f_o = f_c = f3 = None
    if len(spec) >= 5:
        no, nc = np.load(spec[3]), np.load(spec[4])
        f_o, f_c = R.ours_fields(no, "parked"), R.t10_fields(nc)
        f3 = np.asarray(no["fa3"], float) if "fa3" in no.files else C.cload_from_deck(Path(spec[5]).read_text(), len(next(iter(f_o.values()))))
    return n, summarize(ours, ccx_lin, ccx_nl, f_o, f_c, f3)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--case", nargs="+", action="append", required=True, metavar="N FILE")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    summ = dict(load_case(c) for c in args.case)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(render(summ))
    Path(args.out).with_suffix(".json").write_text(json.dumps({str(k): v for k, v in summ.items()}, default=str) + "\n")
    print(f"written {args.out}")


if __name__ == "__main__":
    main()
