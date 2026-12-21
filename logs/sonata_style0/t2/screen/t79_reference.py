"""sonata-style0-adoption T2 closing step (README.md section 1): the T79 thin-wall yaml integral and its geometry gates at ALL 26 adopted stations.  yaml only, no SONATA.

    scripts/aeroenv.sh python logs/sonata_style0/t2/screen/t79_reference.py > logs/sonata_style0/t2/screen/t79_reference.out

Variants a, a_notrunc, a_webfull (options of ``tools/l5tw_t79_report.py``).  A station whose computation raises is recorded with the exception (no value).  Gate G-3: at the 14 stations that
``logs/l5_twoway/t79/clt_stations.json`` stores (0.20-0.85) the recomputation reproduces the stored mass and per-material areas to 1e-9.  Classification (README section 1): none / computed, outside the validated
range / usable, by the geometry gates against the range spanned by the stored stations.
"""
import json
import sys
import traceback
from pathlib import Path


REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t79_report as R  # noqa: E402
import l5tw_t79_section as S79  # noqa: E402
import l5tw_t79_yaml as Y  # noqa: E402
import twist_p1 as tp  # noqa: E402
import l5tw_t84_gate as G  # noqa: E402

ETAS = [float(e) for e in tp.parse_blade(G.DECK)[0]]
OPTS = {"a": {}, "a_notrunc": R.VARIANTS["a_notrunc"], "a_webfull": R.VARIANTS["a_webfull"]}
blade = Y.load(R.YAML)
stored = json.loads((REPO / "logs/l5_twoway/t79/clt_stations.json").read_text())


def key(e):
    return f"{e:g}"


def gate_values(g):
    return {"le_arc_error": abs(g["le_arc_error"]), "rthick_rel_error": abs(g["rthick_rel_error"]), "web_plane_error_mm": 1000.0 * max(g["web_plane_error_m"][g["twist_sign"]])}


# validated range: the geometry gates at the 14 stored stations, recomputed with the same function (the stored json keeps the same numbers)
rng_src = {key(e): gate_values(Y.geometry_gates(blade, e)) for e in stored["etas"]}
rng = {k: (min(v[k] for v in rng_src.values()), max(v[k] for v in rng_src.values())) for k in ("le_arc_error", "rthick_rel_error", "web_plane_error_mm")}
print("geometry-gate range of the 14 stored stations (min, max):", {k: (f"{a:.3g}", f"{b:.3g}") for k, (a, b) in rng.items()})

out, gate_g3 = {}, {}
for eta in ETAS:
    rec = {"eta": eta}
    try:
        st = Y.station(blade, eta, 4000, "linear")
        for name, opt in OPTS.items():
            res = S79.integrate(st.outline, st.stacks, st.webs, **opt)
            rec[name] = {"mass": float(res.mass), "area_by_name": {k: float(v) for k, v in res.area_by_name.items()}}
        gv = gate_values(Y.geometry_gates(blade, eta))
        rec["gates"] = gv
        rec["n_webs"] = len(st.webs)
        rec["layers_present"] = [n for n, (a, b, t) in st.layer_arcs.items() if t > 1e-9 and b > a]
        out_of = {k: ("above max" if gv[k] > rng[k][1] else "below min" if gv[k] < rng[k][0] else None) for k in gv}
        rec["gate_out_of_range"] = {k: v for k, v in out_of.items() if v}
        rec["class"] = "computed, outside the validated range" if rec["gate_out_of_range"] else "usable"
        if eta in stored["etas"]:
            c = stored["clt"][stored["etas"].index(eta)]["a"]
            gate_g3[key(eta)] = max([abs(rec["a"]["mass"] / c["mass"] - 1)] + [abs(rec["a"]["area_by_name"][k] / v - 1) for k, v in c["area_by_name"].items()])
    except Exception as e:  # noqa: BLE001
        traceback.print_exc()
        rec["class"] = "none"
        rec["error"] = f"{type(e).__name__}: {str(e)[:160]}"
    out[key(eta)] = rec
    print(f"eta {key(eta):6s} {rec['class']:40s}", ("mass a %.3f webs %d gates %s %s" % (rec["a"]["mass"], rec["n_webs"], {k: float(f"{v:.3g}") for k, v in rec["gates"].items()}, rec["gate_out_of_range"])) if "a" in rec else rec.get("error"), flush=True)
(Path(__file__).parent / "t79_areas.json").write_text(json.dumps({"stations": out, "gate_range": rng, "G3_max_rel_diff_vs_stored": gate_g3}, indent=1) + "\n")
print("G-3: max relative difference to the stored T79 values over the stored stations:", max(gate_g3.values()), "at", len(gate_g3), "stations")
