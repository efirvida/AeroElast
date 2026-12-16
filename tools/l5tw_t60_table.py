"""L5 two-way T60: the tables of ``logs/l5_twoway/t60/README.md`` (Q1a, Q1b, Q2a, Q2b) from the JSON of the stages, by the readings of ``tools/l5tw_t60_core.py``.

    scripts/aeroenv.sh python tools/l5tw_t60_table.py --root logs/l5_twoway/t60 --out logs/l5_twoway/t60/table
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t60_core as C  # noqa: E402


def load(path: Path) -> dict | None:
    return json.loads(path.read_text()) if path.exists() else None


def meshes(root: Path, sub: str, prefix: str) -> dict[int, dict]:
    out = {}
    for p in sorted((root / sub).glob(f"{prefix}_n*.json")):
        m = re.search(r"_n(\d+)\.json$", p.name)
        if m:
            out[int(m.group(1))] = json.loads(p.read_text())
    return out


def mode_rows(doc: dict, ours: bool) -> list[dict]:
    """The modes of a stage file with their family recomputed by the current ``family_of`` (amendment A12 uses the lobe extent, which the stage files carry; the label stored by the stage is kept as ``family_stored``)."""
    rows = doc["modes"]["modes"] if ours else doc["modes"]
    for m in rows:
        m.setdefault("family_stored", m["family"])
        m["family"] = C.family_of({"web_share": m["web_share"], "z_largest": m["z_of_largest_node"], "te_share": m["te_nodes_share"], "lobe_span_extent_m": m["lobe"]["span_extent_m"]})
    return rows


def build(root: Path) -> dict:
    ours, ccx = meshes(root, "modes", "modes"), meshes(root, "ccx", "ccx")
    for n, doc in ours.items():  # a stack-only re-run (``l5tw_t60_modes.py stack``) supersedes the stack block of a run made before the z-matched diagnostic existed
        extra = load(root / "modes" / f"modes_n{n}_stack.json")
        if extra:
            doc.update({k: extra[k] for k in ("stack", "web_stack", "tip_cap")})
    low_o = {n: C.lowest_by_family(mode_rows(d, True)) for n, d in ours.items()}
    ccx_unusable = {n: d["lambdas"][:6] for n, d in ccx.items() if not C.spectrum_usable(d["lambdas"])}
    low_c = {n: C.lowest_by_family(mode_rows(d, False)) for n, d in ccx.items() if n not in ccx_unusable}
    fams = ("all", "tip_skin", "web_end", "te_95")
    q1a = {"meshes_ours": sorted(ours), "meshes_ccx": sorted(ccx), "ccx_unusable_spectra": ccx_unusable, "lowest_ours": low_o, "lowest_ccx": low_c, "pairs": {}}
    for f in fams:
        d = C.paired_d(low_o, low_c, f)
        q1a["pairs"][f] = {**(C.q1a_verdict(d) if d else {"verdict": "NOT AVAILABLE", "reason": "no mesh where both codes have the family"}), "d": d}
    if 40 in low_o and 20 in low_c:
        q1a["criterion_C_ccx20_vs_ours40"] = {f: C.rel_diff(low_o[40][f]["lambda"], low_c[20][f]["lambda"]) for f in fams if f in low_o[40] and f in low_c[20]}
    q1a["ours_trend"] = {f: {n: low_o[n][f]["lambda"] for n in sorted(low_o) if f in low_o[n]} for f in fams}
    q1a["ccx_trend"] = {f: {n: low_c[n][f]["lambda"] for n in sorted(low_c) if f in low_c[n]} for f in fams}
    q1a["lobes"] = {"ours": {n: [{"lambda": m["lambda"], "family": m["family"], "z": m["z_of_largest_node"], "web_share": m["web_share"], "lobe": {k: m["lobe"].get(k) for k in ("span_extent_m", "chord_extent_m", "elements_per_half_wave_span", "elements_per_half_wave_chord", "regions")},
                                     "edge_wavelength": m.get("edge_wavelength")} for m in mode_rows(d, True)[:4]] for n, d in ours.items()},
                    "ccx": {n: [{"lambda": m["lambda"], "family": m["family"], "z": m["z_of_largest_node"], "web_share": m["web_share"], "lobe": {k: m["lobe"].get(k) for k in ("span_extent_m", "chord_extent_m", "elements_per_half_wave_span", "elements_per_half_wave_chord", "regions")},
                                    "edge_wavelength": m.get("edge_wavelength")} for m in mode_rows(d, False)[:6]] for n, d in ccx.items()}}
    plate, plate_s = load(root / "plate/plate.json"), load(root / "plate/plate_shear.json")
    for pl in (plate, plate_s):  # readings recomputed with the current rule (amendment A10 changed the slack after the plate jobs ran)
        if pl:
            pl["reading"] = {"ours": C.plate_reading({r["level"]: r["rel_error"] for r in pl["ours"]})}
            for recipe, rows in pl["ccx"].items():
                ok = {r["level"]: r["rel_error"] for r in rows if "rel_error" in r}
                if len(ok) >= 2:
                    pl["reading"][f"ccx_{recipe}"] = C.plate_reading(ok)
    n20 = ours.get(20)
    q2a = None
    if n20:
        q2a = {"kg_work": [{"lambda": m["lambda"], "family": m["family"], "z": m["z_of_largest_node"], **{k: m["kg_work"].get(k) for k in ("fraction", "driver")}} for m in mode_rows(n20, True) if "kg_work" in m],
               "control": n20.get("kg_parts_control"), "state": n20.get("Q2a_state"), "E1": n20.get("Q2a_E1"), "E2": n20.get("Q2a_E2"), "E3": n20.get("Q2a_E3")}
    q2b = {n: {"stack": d.get("stack"), "web_stack": d.get("web_stack"), "tip_cap": d.get("tip_cap")} for n, d in ours.items()}
    return {"q1a": q1a, "q1b": plate, "q1b_shear": plate_s, "q2a": q2a, "q2b": q2b}


def fmt(x, nd=3):
    return "-" if x is None else (f"{x:.{nd}f}" if isinstance(x, float) else str(x))


def render(doc: dict) -> str:
    q = doc["q1a"]
    L = ["# L5 T60 tables (generated by tools/l5tw_t60_table.py; numbers copied from the JSON of the stages)", "", "## Q1a: lambda_1 and the lowest lambda of each family, per code and mesh", "",
         "| N | code | lambda_1 (family, z) | tip_skin | web_end | te_95 |", "|---|---|---|---|---|---|"]
    for code, low in (("ours", q["lowest_ours"]), ("ccx", q["lowest_ccx"])):
        for n in sorted(low):
            row = low[n]
            cell = lambda f: f"{fmt(row[f]['lambda'])} (z {fmt(row[f]['z_of_largest_node'], 2)})" if f in row else "-"  # noqa: E731
            L.append(f"| {n} | {code} | {fmt(row['all']['lambda'])} ({row['all']['family']}, z {fmt(row['all']['z_of_largest_node'], 2)}) | {cell('tip_skin')} | {cell('web_end')} | {cell('te_95')} |")
    if q["ccx_unusable_spectra"]:
        L += ["", "ccx spectra NOT usable (the six lowest factors within 1.5e-3 of the shift 1.000; excluded from every pairing): " + "; ".join(f"N{n}: {[round(v, 4) for v in lam]}" for n, lam in q["ccx_unusable_spectra"].items())]
    L += ["", "### d(N) = |ours - ccx| / ccx on the same mesh, and the pre-set verdict", "", "| family | d by mesh | verdict | reason |", "|---|---|---|---|"]
    for f, r in q["pairs"].items():
        L.append(f"| {f} | {', '.join(f'N{n}: {v * 100:.1f} %' for n, v in r['d'].items()) or '-'} | {r['verdict']} | {r['reason']} |")
    if "criterion_C_ccx20_vs_ours40" in q:
        L += ["", "Criterion C (ccx N20 against ours N40, node-matched, NOT a convergence verdict): " + ", ".join(f"{f}: {v * 100:.1f} %" for f, v in q["criterion_C_ccx20_vs_ours40"].items())]
    L += ["", "### ours lowest lambda per family against N (stiff-side convergence)", ""]
    for f, tr in q["ours_trend"].items():
        L.append(f"- {f}: " + ", ".join(f"N{n} {v:.3f}" for n, v in tr.items()))
    L += ["", "### ccx lowest lambda per family against N", ""]
    for f, tr in q["ccx_trend"].items():
        L.append(f"- {f}: " + ", ".join(f"N{n} {v:.3f}" for n, v in tr.items()))
    L += ["", "### lobes (elements per half-wave) of the lowest modes", "", "| code | N | lambda | family | z | web share | span extent m | chord extent m | elements span | elements chord | nodes/wavelength span, across |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for code in ("ours", "ccx"):
        for n, rows in q["lobes"][code].items():
            for m in rows:
                lb, ew = m["lobe"], m.get("edge_wavelength") or {}
                npw = f"{fmt((ew.get('along_span') or {}).get('nodes_per_wavelength'), 1)}, {fmt((ew.get('across') or {}).get('nodes_per_wavelength'), 1)}"
                L.append(f"| {code} | {n} | {fmt(m['lambda'])} | {m['family']} | {fmt(m['z'], 2)} | {fmt(m['web_share'], 2)} | {fmt(lb['span_extent_m'])} | {fmt(lb['chord_extent_m'])} | {fmt(lb['elements_per_half_wave_span'], 1)} | {fmt(lb['elements_per_half_wave_chord'], 1)} | {npw} |")
    for title, p in (("Q1b: simply supported plate under uniform compression against the classical closed form", doc["q1b"]), ("Q1b-S (amendment A9): the same plate under tension + shear against the Galerkin series", doc.get("q1b_shear"))):
        L += ["", f"## {title}", ""]
        if not p:
            L.append("(not run)")
            continue
        sp = p["spec"]
        L.append(f"Plate: a {sp['a']:.3f} m (loaded along {sp['loaded_along']}), b {sp['b']:.3f} m, h {sp['h'] * 1e3:.2f} mm, E_eq {sp['E']:.3e} Pa (D {sp['D']:.3f} N m), nu {sp['nu']}, base grid {sp['n_long']} x {sp['n_short']} elements; closed form (Kirchhoff) N_cr {sp['closed_form_Kirchhoff_N_per_m']:.4g} N/m; first-order shear term {sp['shear_term'] * 100:.3f} %; "
                 f"source lobe lambda {fmt(sp['mode_lambda'])} at z {fmt(sp['mode_z_of_largest_node'], 2)}; closed-form area share of the lobe laminates {fmt(sp.get('lobe_closed_form_area_share'), 2)}." + (f" Load: N_x = {p['ratio']:.3f} N_xy; Galerkin 24 / 32 terms {p['galerkin_24_32_terms']}." if p.get("load") == "shear" else ""))
        L += ["", "| level | grid | ours MITC4 error | ccx S8R error (static + buckle load) | ccx S8R error (static load only) |", "|---|---|---|---|---|"]
        cb = {r["level"]: r for r in p["ccx"]["both_steps"]}
        cs = {r["level"]: r for r in p["ccx"]["static_only"]}
        for r in p["ours"]:
            lv = r["level"]
            pc = lambda d: f"{d[lv]['rel_error'] * 100:+.3f} %" if lv in d and "rel_error" in d[lv] else "-"  # noqa: E731
            L.append(f"| x{lv} | {r['nx']} x {r['ny']} | {r['rel_error'] * 100:+.3f} % | {pc(cb)} | {pc(cs)} |")
        L += ["", "Readings: " + "; ".join(f"{k}: {v['class']}" for k, v in p.get("reading", {}).items())]
    q2 = doc["q2a"]
    L += ["", "## Q2a: what drives the TE-panel modes (ours, N20)", ""]
    if q2:
        L += [f"K_G part controls: {q2['control']}", "", "| lambda | family | z | ss | cc | sc | driver |", "|---|---|---|---|---|---|---|"]
        for m in q2["kg_work"]:
            fr = m["fraction"] or {}
            L.append(f"| {fmt(m['lambda'])} | {m['family']} | {fmt(m['z'], 2)} | {fmt(fr.get('ss'), 2)} | {fmt(fr.get('cc'), 2)} | {fmt(fr.get('sc'), 2)} | {m['driver']} |")
        L += ["", "state (medians of the TE region, N/m): " + "; ".join(f"{k}: N_ss {v['N_ss']:.0f}, N_cc {v['N_cc']:.0f}, N_sc {v['N_sc']:.0f}, N2 {v['N2']:.0f} at {v['angle_of_N2_to_span_deg']:.0f} deg to the span" for k, v in (q2['state'] or {}).items())]
        L += ["", "E1: " + json.dumps(q2["E1"]), "", "E2: " + json.dumps((q2["E2"] or {}).get("reading")), "", "E3: " + json.dumps(q2["E3"])]
    L += ["", "## Q2b: the meshed TE panel against the yaml", ""]
    for n, d in doc["q2b"].items():
        for st, row in (d["stack"] or {}).items():
            m, y, yz = row["mesh"], row["yaml"], row.get("yaml_zmatched") or {}
            rnd = lambda dct: json.dumps({k: round(v, 2) for k, v in (dct or {}).items()})  # noqa: E731
            L.append(f"- N{n} {st}: mesh median {fmt(m.get('median_total_mm'), 2)} mm ({m.get('n_elements')} elements, min-max {m.get('total_mm_min_max')}) per material {rnd(m.get('per_material_mm'))}; yaml (5 stations) {fmt(y['median_total_mm'], 2)} mm {rnd(y['per_material_mm'])} -> pre-set match {row.get('match', {}).get('match')} {row.get('match', {}).get('failures')}; "
                     f"yaml z-matched {fmt(yz.get('median_total_mm'), 2)} mm {rnd(yz.get('per_material_mm'))} -> match {row.get('match_zmatched', {}).get('match')} {row.get('match_zmatched', {}).get('failures')}")
        ws = (d.get("web_stack") or {}).get("bins", {})
        if ws:
            L.append(f"- N{n} web: " + "; ".join(f"z {k}: mesh min/median/max {[round(x, 2) for x in v['mesh_total_mm_min_median_max']]} mm, yaml at the bin centre {round(v['yaml_total_mm_by_web_at_bin_centre']['web0'], 2)} mm, floor-valued elements {v['floor_valued_elements']}" for k, v in ws.items()) + f"; mesh web end z {d['web_stack']['web_end_z_m_mesh']:.3f} m, yaml web thickness zero beyond z {d['web_stack']['yaml_web_total_mm_zero_beyond_m']}")
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    doc = build(a.root)
    a.out.with_suffix(".json").write_text(json.dumps(doc, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)) + "\n")
    a.out.with_suffix(".md").write_text(render(doc))
    print(f"written {a.out.with_suffix('.md')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
