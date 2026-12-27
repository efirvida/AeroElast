"""L5 T24: table of the K_G-reference-coordinates twin (11779467) against the K_G-deformed-coordinates run (11778983 = T23), same merged gmsh N20 mesh.

    scripts/aeroenv.sh python -I logs/l5_twoway/t24/compare.py   (repo root; reads logs/l5_twoway/{t23,t24}/report.json, writes logs/l5_twoway/t24/table.md)

Nothing is an input of a result: references and verdicts come from the two report.json files (tools/l5tw_t5f_report.py, unchanged); S5 band 5 % is the tool's verdict;
the S6 column applies the declared mesh band (1 % relative on means / tip displacements / twists, 0.2 pp on the flexible-minus-rigid deltas) to the K_G difference.
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
A = json.loads((ROOT / "t23" / "report.json").read_text())   # K_G deformed, 11778983
B = json.loads((ROOT / "t24" / "report.json").read_text())   # K_G reference, 11779467
BAND_REL, BAND_PP = 1.0, 0.2


def cells(d):
    f = d["base"]["vs"]["n20"]
    v = d["verdict"]["n20"]
    return f["sonata"], f["deck"], v


def main():
    (sa, da, va), (sb, db, vb) = cells(A), cells(B)
    rows = []  # (name, a, b, ref, ref_deck, verdict_a, verdict_b, kind)  kind: rel | pp

    def add(name, a, b, ref, deck, va_, vb_, kind="rel", fmt="{:.4f}"):
        rows.append((name, a, b, ref, deck, va_, vb_, kind, fmt))

    for q, nm in (("power_MW", "power MW"), ("torque_MNm", "torque MN m"), ("thrust_MN", "thrust MN")):
        a, b = sa["flex_vs_of_flex"][q], sb["flex_vs_of_flex"][q]
        add(nm + " (last rev mean)", a["ours"], b["ours"], a["of"], da["flex_vs_of_flex"][q]["of"], f"{a['verdict']} [{da['flex_vs_of_flex'][q]['verdict']}]", f"{b['verdict']} [{db['flex_vs_of_flex'][q]['verdict']}]")
    for q, nm in (("power_MW", "flex-rigid power %"), ("torque_MNm", "flex-rigid torque %"), ("thrust_MN", "flex-rigid thrust %")):
        a, b = sa["delta_vs_of"][q], sb["delta_vs_of"][q]
        add(nm + " (pp of rigid)", a["ours_pp"], b["ours_pp"], a["of_pp"], da["delta_vs_of"][q]["of_pp"], f"{a['verdict']} [{da['delta_vs_of'][q]['verdict']}]", f"{b['verdict']} [{db['delta_vs_of'][q]['verdict']}]", "pp", "{:+.3f}")
    for q, nm in (("tip_flap", "tip flap m, axis read z 117 (|.|)"), ("tip_edge", "tip edge m, axis read z 117 (|.|)")):
        a, b = va[q], vb[q]
        add(nm, abs(a["ours"]), abs(b["ours"]), abs(a["of"]), None, a["verdict"], b["verdict"], "rel", "{:.3f}")
    for q, nm in (("tip_flap_m", "tip flap m, tip node csv (|.|)"), ("tip_edge_m", "tip edge m, tip node csv (|.|)")):
        a, b = sa[q], sb[q]
        add(nm, abs(a["ours"]), abs(b["ours"]), abs(a["of"]), abs(da[q]["of"]), f"{a['verdict']} [{da[q]['verdict']}]", f"{b['verdict']} [{db[q]['verdict']}]", "rel", "{:.3f}")
    for x in ("0.6", "0.8", "0.95"):
        for q, nm in ((f"twist_prod_{x}", f"twist {x} R production read deg"), (f"twist_{x}", f"twist {x} R rigid-slab read deg")):
            a, b = va[q], vb[q]
            add(nm, a["ours"], b["ours"], a["of"], None, a["verdict"], b["verdict"], "rel", "{:+.3f}")

    L = ["# L5 T24 table: K_G on deformed coordinates (11778983, T23) vs K_G on reference coordinates (11779467)", "",
         "**Mesh of every number: merged gmsh N20** (GmshBladeMesh chord_divisions 20, span_aspect 1, tip_cap True, web_min_thickness 0.001, skin_reference mid; coupling mesh 33091 nodes / 33138 elements, shell 38485 nodes). "
         "Same case except `kg_use_deformed_coords` (true / false) and the explicit-vs-default velocity keys; structural velocity on, WF false, cone_structure true, 60 s, 6000 windows. "
         "Flexible-minus-rigid uses ONE rigid twin (`logs/l5_twoway/t23/rigid_cone_N20_t23.json`: 2.4890 MN, 19.9963 MN m, 15.8307 MW; BEM-only, independent of K_G) for both columns.", "",
         "Reference = OpenFAST SONATA (deck in brackets where the tool has one). Verdict = S5 band 5 % (relative to the reference; for the flex-rigid rows the relative deviation of the delta), the tool's own. "
         f"Last column: |K_G(ref) - K_G(def)| inside the S6 mesh band ({BAND_REL:g} % relative on means / tip displacements / twists, {BAND_PP:g} pp on the deltas), applied as the declared criterion, not a statement that the K_G choice is a mesh effect.", "",
         "| quantity | K_G deformed (11778983) | K_G reference (11779467) | difference ref - def (abs; % of |deformed|) | OpenFAST SONATA [deck] | verdict deformed | verdict reference | inside S6 band |",
         "|---|---|---|---|---|---|---|---|"]
    for name, a, b, ref, deck, v1, v2, kind, fmt in rows:
        d = b - a
        pct = 100.0 * d / abs(a) if a != 0 else float("nan")
        refs = fmt.format(ref) + (f" [{fmt.format(deck)}]" if deck is not None else "")
        if kind == "pp":
            ok = abs(d) <= BAND_PP
            ds = f"{d:+.3f} pp; {pct:+.1f} % of the delta"
        else:
            ok = abs(pct) <= BAND_REL
            ds = f"{d:+.4f}; {pct:+.2f} %"
        L.append(f"| {name} | {fmt.format(a)} | {fmt.format(b)} | {ds} | {refs} | {v1} | {v2} | {'yes' if ok else 'no'} |")
    out = "\n".join(L) + "\n"
    (ROOT / "t24" / "table.md").write_text(out)
    print(out)


main()
