"""L5 T99 report arithmetic (logs/l5_twoway/t99/README.md sections 6-8, README_addendum1.md): the stored station solves + the verification + the stored hypotheses -> tables and the pre-set classes.
Reads ``stations/*.json`` (tools/l5tw_t99_run.py station), ``verification/verification.json``, ``stored_predictions.json``; writes ``tables.md`` and ``results.json``.  Arithmetic only: the rule is the tested
``l5tw_t99_map.classify_station / classify_band / eps_total``.  Pure numpy (project environment).

    scripts/aeroenv.sh python tools/l5tw_t99_report.py [--out logs/l5_twoway/t99]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t99_map as MP  # noqa: E402

L5 = REPO / "logs" / "l5_twoway"
ETAS = ("0.25", "0.40", "0.50", "0.60")
LEVELS = ("m1", "m2", "m3", "m4")
DECISION = ("c_sc", "h_sc", "EI_flap_ref", "EI_edge_ref", "GJ", "EA")
NAME = {"S": "SONATA-0R", "T": "thin-wall", "H": "shell"}
UNITS = {"c_sc": "m", "h_sc": "m", "EI_flap_ref": "N m^2", "EI_edge_ref": "N m^2", "GJ": "N m^2", "EA": "N"}


def load_station(out: Path, eta: str, variant: str, level: str, tag: str = "", solver: str = "secfem"):
    p = out / ("stations" if solver == "secfem" else f"stations_{solver}") / (f"e{eta}_{variant}_{level}" + (f"_{tag}" if tag else "") + ".json")
    return json.loads(p.read_text()) if p.exists() else None


def hypotheses(stored: dict, q: str) -> dict:
    if q in ("c_sc", "h_sc"):
        return {"S": stored["0R"][q], "T": stored["thinwall_T97"][q], "H": stored["shell_effective"][q]}
    if q == "GJ":
        return {"S": stored["0R"]["GJ_sc"], "T": stored["thinwall_T79a"]["GJ"], "H": stored["shell_T79"]["GJ_sc"]}
    return {"S": stored["0R"][q], "T": stored["thinwall_T79a"][q], "H": stored["shell_T79"][q]}


def eps_ver(ver: dict, q: str, chord: float, x: float) -> float:
    if q in ("c_sc", "h_sc"):
        return ver["eps_ver"]["c_over_W"] * chord
    rel = ver["eps_ver"]["relative"]
    r = max(rel["EI_edge"], rel["EI_flap"]) if q.startswith("EI") else rel[q]
    return r * abs(x)


def build(out: Path, solver: str = "secfem") -> dict:
    stored = json.loads((out / "stored_predictions.json").read_text())
    ver = json.loads((out / ("verification" if solver == "secfem" else f"verification_{solver}") / "verification.json").read_text())
    load = lambda *a, **k: load_station(out, *a, solver=solver, **k)  # noqa: E731
    res = {"stations": {}, "verification_all_pass": ver["all_pass"]}
    for eta in ETAS:
        st = stored[eta]
        chord = st["chord"]
        row = {"chord": chord, "levels": {}, "quantities": {}}
        ys = {lv: load(eta, "Y", lv) for lv in LEVELS}
        cs = {lv: load(eta, "C", lv) for lv in LEVELS}
        os_ = {lv: load(eta, "O", lv) for lv in ("m2", "m3")}
        s1, s2 = load(eta, "Y", "m2", "pchip"), load(eta, "Y", "m2", "swap")
        finest = next((lv for lv in reversed(LEVELS) if ys[lv] is not None), None)
        row["finest"] = finest
        if finest is None:
            res["stations"][eta] = row
            continue
        prev = LEVELS[LEVELS.index(finest) - 1] if LEVELS.index(finest) > 0 else None
        row["n_tris"] = {lv: ys[lv]["n_tris"] for lv in LEVELS if ys[lv]}
        qs_all = list(ys[finest]["quantities"].keys())
        for q in qs_all:
            conv_tab = {lv: ys[lv]["quantities"][q] for lv in LEVELS if ys[lv]}
            c_tab = {lv: cs[lv]["quantities"][q] for lv in LEVELS if cs[lv]}
            x = ys[finest]["quantities"][q]
            conv = abs(x - ys[prev]["quantities"][q]) if prev and ys[prev] else float("nan")
            sens = []
            for sv in (s1, s2):
                if sv is not None and ys["m2"] is not None:
                    sens.append(abs(sv["quantities"][q] - ys["m2"]["quantities"][q]))
            entry = {"Y": conv_tab, "C": c_tab, "O": {lv: os_[lv]["quantities"][q] for lv in os_ if os_[lv]}, "x": x, "eps_conv": conv, "sens": sens,
                     "S1_pchip": (s1["quantities"][q] - ys["m2"]["quantities"][q]) if s1 and ys["m2"] else None, "S2_swap": (s2["quantities"][q] - ys["m2"]["quantities"][q]) if s2 and ys["m2"] else None}
            if q in DECISION:
                hyp = hypotheses(st, q)
                ev = eps_ver(ver, q, chord, x)
                eps = MP.eps_total(ev, conv, sens) if np.isfinite(conv) else float("nan")
                entry.update({"hyp": hyp, "eps_ver": ev, "eps": eps, "class": MP.classify_station(x, hyp, eps) if np.isfinite(eps) else None})
                # POST HOC, NOT the pre-set: S2 (the 90-degree swap of the material frame, G12 <-> G13 of the walls) is a check of the schema's axis convention, not a numerical idealisation; eps' keeps ver + conv + S1
                eps_post = MP.eps_total(ev, conv, sens[:1]) if np.isfinite(conv) else float("nan")
                entry.update({"eps_posthoc": eps_post, "class_posthoc": MP.classify_station(x, hyp, eps_post) if np.isfinite(eps_post) else None})
                xc = cs[finest]["quantities"][q] if cs[finest] else None
                if xc is not None and np.isfinite(eps):
                    conv_c = abs(xc - cs[prev]["quantities"][q]) if prev and cs[prev] else float("nan")
                    eps_c = MP.eps_total(ev, conv_c, sens)
                    entry["C_vs_0R"] = {"x_C": xc, "x_0R": hyp["S"], "diff": xc - hyp["S"], "eps_C": eps_c, "agrees": bool(abs(xc - hyp["S"]) <= eps_c)}
                xo = os_["m3"]["quantities"][q] if os_.get("m3") else (os_["m2"]["quantities"][q] if os_.get("m2") else None)
                if xo is not None:
                    entry["O_minus_Y"] = xo - x
            row["quantities"][q] = entry
        # frame gate G-F
        ec_t79 = (st["thinwall_T79a"]["ec_c"], st["thinwall_T79a"]["ec_h"])
        q = ys[finest]["quantities"]
        row["G_F"] = {"ec_c": q["ec_c"], "ec_h": q["ec_h"], "T79_ec_c": ec_t79[0], "T79_ec_h": ec_t79[1], "d_c": q["ec_c"] - ec_t79[0], "d_h": q["ec_h"] - ec_t79[1], "met": bool(abs(q["ec_c"] - ec_t79[0]) <= 0.02 and abs(q["ec_h"] - ec_t79[1]) <= 0.02)}
        res["stations"][eta] = row
    res["band"] = {}
    res["band_posthoc"] = {}
    for q in DECISION:
        classes = [res["stations"][e]["quantities"][q]["class"]["class"] for e in ETAS if e in res["stations"] and q in res["stations"][e].get("quantities", {}) and res["stations"][e]["quantities"][q].get("class")]
        if len(classes) == 4:
            res["band"][q] = {"classes": classes, "class": MP.classify_band(classes)}
            cp = [res["stations"][e]["quantities"][q]["class_posthoc"]["class"] for e in ETAS]
            res["band_posthoc"][q] = {"classes": cp, "class": MP.classify_band(cp)}
    return res


def fmt(v, q=None):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "-"
    if q in ("c_sc", "h_sc") or (q and q.startswith("ec")):
        return f"{v:+.4f}"
    return f"{v:.5g}"


def write_tables(out: Path, res: dict, solver: str = "secfem") -> None:
    sname = {"secfem": "b3_secfem", "opensg": "OpenSG"}[solver]
    stored = json.loads((out / "stored_predictions.json").read_text())
    L = ["# T99 tables (generated by tools/l5tw_t99_report.py from the stored station solves, the verification and the stored hypotheses)", "",
         (f"Frame: T79 / BeamDyn table (c toward the TE, h toward the suction side, origin on the reference axis), metres. Solid-2D = {sname} on our own mesh of the yaml, variant Y (README_addendum1: the yaml's layers + the adhesive fill aft of the closing line), finest level. "
          "`x` = solid value; thin-wall = T79 (EA, EI, GJ) / T97 (c_sc, h_sc); SONATA 0R, style 0, deck = stored tables; shell = T79 stored shell table (EA, EI, GJ) / T96's f x c_sc(0R) inference (c_sc, h_sc)."), ""]
    L += ["## 1. Gates", "", f"G-V (verification V1-V4 at the finest verification level): **{'PASS' if res['verification_all_pass'] else 'FAIL'}**", "",
          "| eta | finest level | triangles (Y, finest) | G-F: ec_c solid / T79 a / diff | ec_h solid / T79 a / diff | G-F (<= 0.02 m) |", "|---|---|---|---|---|---|"]
    for e in ETAS:
        r = res["stations"].get(e, {})
        if not r.get("finest"):
            L.append(f"| {e} | - | - | - | - | - |")
            continue
        g = r["G_F"]
        L.append(f"| {e} | {r['finest']} | {r['n_tris'][r['finest']]} | {g['ec_c']:+.4f} / {g['T79_ec_c']:+.4f} / {g['d_c']:+.4f} | {g['ec_h']:+.4f} / {g['T79_ec_h']:+.4f} / {g['d_h']:+.4f} | {'met' if g['met'] else '**NOT met**'} |")
    L += ["", "## 2. Decision quantities: solid-2D beside every stored table, the resolution and the pre-set class", ""]
    for q in DECISION:
        L += [f"### {q} [{UNITS[q]}]", "", "| eta | solid-2D (Y) | thin-wall | SONATA 0R | style 0 | style 2 | deck | shell | eps_ver | eps_conv | eps_sens | eps | class (Y) | C | C - 0R (eps_C) | O - Y |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for e in ETAS:
            r = res["stations"].get(e, {})
            ent = r.get("quantities", {}).get(q)
            if not ent:
                continue
            st = stored[e]
            h = ent["hyp"]
            key = {"GJ": "GJ_sc"}.get(q, q)
            sty0, sty2, deck = (st[k].get(key) for k in ("style0", "style2", "deck"))
            cc = ent.get("C_vs_0R")
            L.append(f"| {e} | **{fmt(ent['x'], q)}** | {fmt(h['T'], q)} | {fmt(h['S'], q)} | {fmt(sty0, q)} | {fmt(sty2, q)} | {fmt(deck, q)} | {fmt(h['H'], q)} | {fmt(ent['eps_ver'], q)} | {fmt(ent['eps_conv'], q)} | "
                     f"{fmt(max(ent['sens']) if ent['sens'] else None, q)} | {fmt(ent['eps'], q)} | **{ent['class']['class'] if ent['class'] else '-'}** | {fmt(cc['x_C'], q) if cc else '-'} | "
                     f"{(fmt(cc['diff'], q) + ' (' + fmt(cc['eps_C'], q) + ') ' + ('AGREES' if cc['agrees'] else 'DIFFERS')) if cc else '-'} | {fmt(ent.get('O_minus_Y'), q)} |")
        b = res.get("band", {}).get(q)
        L.append("")
        L.append(f"band (eta 0.25-0.60): **{b['class'] if b else '-'}** ({', '.join(b['classes']) if b else ''}); hypotheses S = SONATA 0R, T = thin-wall, H = shell")
        L.append("")
    L += ["## 2b. POST HOC (NOT the pre-set rule): the same classes with eps' = eps_ver + eps_conv + S1 (the 90-degree material-frame swap S2 left out: it is a check of the schema's axis convention, G12 <-> G13 of the walls)", "",
          "| quantity | eta | solid-2D (Y) | S (0R) | T (thin-wall) | H (shell) | eps' | class' | distances to S / T / H |", "|---|---|---|---|---|---|---|---|---|"]
    for q in DECISION:
        for e in ETAS:
            ent = res["stations"].get(e, {}).get("quantities", {}).get(q)
            if not ent or not ent.get("class_posthoc"):
                continue
            h, cp = ent["hyp"], ent["class_posthoc"]
            d = cp["distances"]
            L.append(f"| {q} | {e} | {fmt(ent['x'], q)} | {fmt(h['S'], q)} | {fmt(h['T'], q)} | {fmt(h['H'], q)} | {fmt(ent['eps_posthoc'], q)} | **{cp['class']}** | {fmt(d['S'], q)} / {fmt(d['T'], q)} / {fmt(d['H'], q)} |")
        b = res.get("band_posthoc", {}).get(q)
        if b:
            L.append(f"| {q} | band | | | | | | **{b['class']}** ({', '.join(b['classes'])}) | |")
    L += ["", "## 3. Convergence: q at m1 .. m4 (variant Y), the change of the last refinement, and the sensitivities (m2)", ""]
    for q in DECISION + ("ec_c", "ec_h", "GJ_raw", "EI_flap_ec", "EI_edge_ec", "K11", "K22", "K12", "K16", "K26", "e16", "e26"):
        L += [f"### {q}", "", "| eta | m1 | m2 | m3 | m4 | m2 - m1 | m3 - m2 | m4 - m3 | S1 PCHIP - Y m2 | S2 swap - Y m2 |", "|---|---|---|---|---|---|---|---|---|---|"]
        for e in ETAS:
            ent = res["stations"].get(e, {}).get("quantities", {}).get(q)
            if not ent:
                continue
            v = [ent["Y"].get(lv) for lv in LEVELS]
            d = [(v[i + 1] - v[i]) if v[i] is not None and v[i + 1] is not None else None for i in range(3)]
            L.append(f"| {e} | " + " | ".join(fmt(x, q) for x in v) + " | " + " | ".join(fmt(x, q) for x in d) + f" | {fmt(ent['S1_pchip'], q)} | {fmt(ent['S2_swap'], q)} |")
        L.append("")
    L += ["## 4. Variants: C (converter trim + adhesive) and O (open) against Y at the finest common level, all stored tables in one frame", ""]
    for q in ("c_sc", "h_sc", "EI_flap_ref", "EI_edge_ref", "GJ", "EA", "K16", "K26", "e16", "e26"):
        L += [f"### {q}", "", "| eta | Y | C | O (m3) | SONATA 0R | style 0 | deck |", "|---|---|---|---|---|---|---|"]
        for e in ETAS:
            ent = res["stations"].get(e, {}).get("quantities", {}).get(q)
            if not ent:
                continue
            r = res["stations"][e]
            f = r["finest"]
            key = {"GJ": "GJ_sc"}.get(q, q)
            st = stored[e]
            L.append(f"| {e} | {fmt(ent['Y'].get(f), q)} | {fmt(ent['C'].get(f), q)} | {fmt(ent['O'].get('m3', ent['O'].get('m2')), q)} | {fmt(st['0R'].get(key), q)} | {fmt(st['style0'].get(key), q)} | {fmt(st['deck'].get(key), q)} |")
        L.append("")
    (out / ("tables.md" if solver == "secfem" else f"tables_{solver}.md")).write_text("\n".join(L) + "\n")


def compare(out: Path) -> None:
    """The inter-solver comparison of addendum 2: q_OpenSG - q_b3_secfem on the IDENTICAL mesh, and the verdict AGREE / DISAGREE per decision quantity at the finest level."""
    rs = json.loads((out / "results.json").read_text())
    ro = json.loads((out / "results_opensg.json").read_text())
    vs = json.loads((out / "verification" / "verification.json").read_text())
    vo = json.loads((out / "verification_opensg" / "verification.json").read_text())
    L = ["# T99 inter-solver comparison (addendum 2): OpenSG (tri3, direct) minus b3_secfem (degree 2) on the IDENTICAL meshes, variants Y / C / O, all stations", "",
         "AGREE if |q_OS - q_SF| <= eps_pair = eps_ver(SF) + eps_ver(OS) + max(eps_conv(SF), eps_conv(OS)), eps_conv = |q(m4) - q(m3)| of each solver (variant Y); no sensitivity enters (same mesh, same data).", ""]
    verdict: dict = {}
    for var in ("Y", "C"):
        L += [f"## Variant {var}, finest level m4", "", "| eta | quantity | b3_secfem | OpenSG | OS - SF | eps_ver SF | eps_ver OS | eps_conv SF | eps_conv OS | eps_pair | verdict |", "|---|---|---|---|---|---|---|---|---|---|---|"]
        for e in ETAS:
            st_s, st_o = rs["stations"].get(e, {}), ro["stations"].get(e, {})
            chord = st_s.get("chord")
            for q in DECISION:
                es, eo = st_s.get("quantities", {}).get(q), st_o.get("quantities", {}).get(q)
                if not es or not eo or es[var].get("m4") is None or eo[var].get("m4") is None:
                    continue
                xs, xo = es[var]["m4"], eo[var]["m4"]
                ev_s, ev_o = eps_ver(vs, q, chord, xs), eps_ver(vo, q, chord, xo)
                conv_s = abs(es[var]["m4"] - es[var]["m3"]) if es[var].get("m3") is not None else float("nan")
                conv_o = abs(eo[var]["m4"] - eo[var]["m3"]) if eo[var].get("m3") is not None else float("nan")
                ep = ev_s + ev_o + max(conv_s, conv_o)
                ok = abs(xo - xs) <= ep
                verdict[f"{e}_{var}_{q}"] = bool(ok)
                L.append(f"| {e} | {q} | {fmt(xs, q)} | {fmt(xo, q)} | {fmt(xo - xs, q)} | {fmt(ev_s, q)} | {fmt(ev_o, q)} | {fmt(conv_s, q)} | {fmt(conv_o, q)} | {fmt(ep, q)} | {'AGREE' if ok else '**DISAGREE**'} |")
        L.append("")
    L += ["## All quantities, variant Y, m4: OpenSG - b3_secfem (absolute; relative to the b3_secfem value in brackets)", "", "| eta | " + " | ".join(("EA", "EI_flap_ref", "EI_edge_ref", "GJ", "ec_c", "ec_h", "c_sc", "h_sc", "K11", "K22", "K12", "K16", "K26")) + " |", "|---|" + "---|" * 13]
    for e in ETAS:
        row = []
        for q in ("EA", "EI_flap_ref", "EI_edge_ref", "GJ", "ec_c", "ec_h", "c_sc", "h_sc", "K11", "K22", "K12", "K16", "K26"):
            es, eo = rs["stations"].get(e, {}).get("quantities", {}).get(q), ro["stations"].get(e, {}).get("quantities", {}).get(q)
            if es and eo and es["Y"].get("m4") is not None and eo["Y"].get("m4") is not None:
                d = eo["Y"]["m4"] - es["Y"]["m4"]
                row.append(f"{d:+.3e} ({d / es['Y']['m4']:+.2%})" if q not in ("c_sc", "h_sc", "ec_c", "ec_h") else f"{d:+.4f}")
            else:
                row.append("-")
        L.append(f"| {e} | " + " | ".join(row) + " |")
    L += ["", "## Trend with the level: c_sc and EI_edge_ref, OS - SF (Y)", "", "| eta | quantity | m1 | m2 | m3 | m4 |", "|---|---|---|---|---|---|"]
    for e in ETAS:
        for q in ("c_sc", "EI_edge_ref", "GJ", "K16"):
            es, eo = rs["stations"].get(e, {}).get("quantities", {}).get(q), ro["stations"].get(e, {}).get("quantities", {}).get(q)
            if es and eo:
                cells = [fmt(eo["Y"][lv] - es["Y"][lv], q) if es["Y"].get(lv) is not None and eo["Y"].get(lv) is not None else "-" for lv in LEVELS]
                L.append(f"| {e} | {q} | " + " | ".join(cells) + " |")
    (out / "tables_intersolver.md").write_text("\n".join(L) + "\n")
    (out / "intersolver_verdict.json").write_text(json.dumps(verdict, indent=1) + "\n")
    print("wrote tables_intersolver.md")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=L5 / "t99")
    ap.add_argument("--solver", choices=["secfem", "opensg", "compare"], default="secfem")
    a = ap.parse_args(argv)
    if a.solver == "compare":
        compare(a.out)
        return 0
    res = build(a.out, a.solver)
    (a.out / ("results.json" if a.solver == "secfem" else f"results_{a.solver}.json")).write_text(json.dumps(res, indent=1, default=float) + "\n")
    write_tables(a.out, res, a.solver)
    print("wrote tables for", a.solver)
    return 0


if __name__ == "__main__":
    sys.exit(main())
