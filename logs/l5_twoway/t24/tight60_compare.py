"""L5 T24 L80: key true minus key false at 1e-6 / 60 s (tight60) against the single 1e-4 pair of L69 (11778983 true, 11779467 false).

    scripts/aeroenv.sh python -I logs/l5_twoway/t24/tight60_compare.py   (repo root; writes logs/l5_twoway/t24/tight60_table.md)
Reads report.json of tools/l5tw_t5f_report.py (unchanged) for the four runs; same row definitions as compare.py (copied, not edited).
Convention here: difference = key true MINUS key false; % = of |key false|; pp for the flexible-minus-rigid deltas (L69 printed reference minus deformed, % of deformed).
Verdict = S5 band 5 % from the tool; S6 column applies the declared mesh band (1 % relative, 0.2 pp) to the key difference as a criterion only."""
import json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
P = {"true6": ROOT / "t24" / "tight60_true_report.json", "false6": ROOT / "t24" / "tight60_false_report.json",
     "true4": ROOT / "t23" / "report.json", "false4": ROOT / "t24" / "report.json"}
J = {k: json.loads(v.read_text()) for k, v in P.items()}
BAND_REL, BAND_PP = 1.0, 0.2

def rows(d):
    f = d["base"]["vs"]["n20"]; v = d["verdict"]["n20"]; s, k = f["sonata"], f["deck"]; out = []
    for q, nm in (("power_MW", "power MW (last rev mean)"), ("torque_MNm", "torque MN m (last rev mean)"), ("thrust_MN", "thrust MN (last rev mean)")):
        a = s["flex_vs_of_flex"][q]; out.append((nm, a["ours"], a["of"], f"{a['verdict']} [{k['flex_vs_of_flex'][q]['verdict']}]", "rel", "{:.4f}"))
    for q, nm in (("power_MW", "flex-rigid power % (pp)"), ("torque_MNm", "flex-rigid torque % (pp)"), ("thrust_MN", "flex-rigid thrust % (pp)")):
        a = s["delta_vs_of"][q]; out.append((nm, a["ours_pp"], a["of_pp"], f"{a['verdict']} [{k['delta_vs_of'][q]['verdict']}]", "pp", "{:+.3f}"))
    for q, nm in (("tip_flap", "tip flap m, axis read z 117 (|.|)"), ("tip_edge", "tip edge m, axis read z 117 (|.|)")):
        a = v[q]; out.append((nm, abs(a["ours"]), abs(a["of"]), a["verdict"], "rel", "{:.4f}"))
    for q, nm in (("tip_flap_m", "tip flap m, tip node csv (|.|)"), ("tip_edge_m", "tip edge m, tip node csv (|.|)")):
        a = s[q]; out.append((nm, abs(a["ours"]), abs(a["of"]), f"{a['verdict']} [{k[q]['verdict']}]", "rel", "{:.4f}"))
    for x in ("0.6", "0.8", "0.95"):
        for q, nm in ((f"twist_prod_{x}", f"twist {x} R production deg"), (f"twist_{x}", f"twist {x} R rigid-slab deg")):
            a = v[q]; out.append((nm, a["ours"], a["of"], a["verdict"], "rel", "{:+.4f}"))
    return out

R = {k: rows(d) for k, d in J.items()}
def diff(a, b, kind):  # a - b
    d = a - b
    return d, (d if kind == "pp" else 100.0 * d / abs(b))
L = ["# L5 T24 tight60: key true minus key false, 1e-6 / 60 s, against the single 1e-4 pair of L69", "",
     "**Mesh of every number: merged gmsh N20** (GmshBladeMesh chord_divisions 20, span_aspect 1, tip_cap True, web_min_thickness 0.001, skin_reference mid; coupling 33091 nodes / 33138 elements, shell 38485 nodes), T22 snapshot (3d2c90af + T20 .so) for the 1e-6 runs, T20 snapshot for the 1e-4 true run, T22 for the 1e-4 false run (L69 twin check). One rigid twin (`logs/l5_twoway/t23/rigid_cone_N20_t23.json`) for all four columns.", "",
     "Difference = key true minus key false (abs; % of |key false|, pp for the deltas). Last column: |difference| inside the S6 band (1 % relative, 0.2 pp) as a criterion, not a statement that the key is a mesh effect. Verdicts: S5 band 5 %, the tool's, `ours vs SONATA [deck]`.", "",
     "| quantity | true 1e-6 (11780238) | false 1e-6 (11780239) | **true - false, 1e-6** | true - false, 1e-4 (11778983 - 11779467, L69) | change of the effect 1e-6 vs 1e-4 | SONATA [deck] | verdict true 1e-6 | verdict false 1e-6 | in S6 band (1e-6) |", "|---|---|---|---|---|---|---|---|---|---|"]
for i, (nm, t6, ref, vt, kind, fmt) in enumerate(R["true6"]):
    f6 = R["false6"][i][1]; t4, f4 = R["true4"][i][1], R["false4"][i][1]; vf = R["false6"][i][3]
    d6, p6 = diff(t6, f6, kind); d4, p4 = diff(t4, f4, kind)
    unit = "pp" if kind == "pp" else "%"
    ok = abs(p6) <= (BAND_PP if kind == "pp" else BAND_REL)
    L.append(f"| {nm} | {fmt.format(t6)} | {fmt.format(f6)} | {d6:+.4f}; {p6:+.3f} {unit if kind != 'pp' else ''}".rstrip() +
             f" | {d4:+.4f}; {p4:+.3f} {unit if kind != 'pp' else ''}".rstrip() + f" | {p6 - p4:+.3f} {unit} | {fmt.format(ref)} | {vt} | {vf} | {'yes' if ok else 'no'} |")
out = "\n".join(L) + "\n"
(ROOT / "t24" / "tight60_table.md").write_text(out); print(out)
