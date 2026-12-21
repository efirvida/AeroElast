"""sonata-style0-adoption T2 mass probe (README.md section 3): the T79 thin-wall yaml integral (mass and included area per material) at the 12 stations of the probe.  yaml only, no SONATA.

    scripts/aeroenv.sh python logs/sonata_style0/t2/massprobe/t79_reference.py > logs/sonata_style0/t2/massprobe/t79_reference.out

Variants (T79 `VARIANTS` of ``tools/l5tw_t79_report.py``, same options): ``a`` (the reference), ``a_notrunc`` (no TE-wedge truncation), ``a_webfull`` (webs not trimmed against the shell stack).  Gate (README G-3): at the stations that
``logs/l5_twoway/t79/clt_stations.json`` stores (0.40, 0.45, 0.50, 0.55, 0.60, 0.65) the recomputation must reproduce the stored mass and areas to 1e-9 relative; the result is reported, not hidden.
"""
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t79_report as R  # noqa: E402
import l5tw_t79_section as S79  # noqa: E402
import l5tw_t79_yaml as Y  # noqa: E402

ETAS = [0.40, 0.45, 0.50, 0.53, 0.54, 0.55, 0.555, 0.56, 0.57, 0.58, 0.60, 0.65]
OPTS = {"a": {}, "a_notrunc": R.VARIANTS["a_notrunc"], "a_webfull": R.VARIANTS["a_webfull"]}
blade = Y.load(R.YAML)
stored = json.loads((REPO / "logs/l5_twoway/t79/clt_stations.json").read_text())
out, gate = {}, {}
for eta in ETAS:
    rec = {}
    st = Y.station(blade, eta, 4000, "linear")
    for name, opt in OPTS.items():
        res = S79.integrate(st.outline, st.stacks, st.webs, **opt)
        rec[name] = {"mass": float(res.mass), "area_by_name": {k: float(v) for k, v in res.area_by_name.items()}}
    out[f"{eta:g}"] = rec
    if eta in stored["etas"]:
        c = stored["clt"][stored["etas"].index(eta)]["a"]
        d = max([abs(rec["a"]["mass"] / c["mass"] - 1)] + [abs(rec["a"]["area_by_name"][k] / v - 1) for k, v in c["area_by_name"].items()])
        gate[f"{eta:g}"] = d
    print(f"eta {eta:g}: mass a {rec['a']['mass']:.3f}  notrunc {rec['a_notrunc']['mass']:.3f}  webfull {rec['a_webfull']['mass']:.3f}", "gate vs stored %.2e" % gate[f"{eta:g}"] if f"{eta:g}" in gate else "(not stored)", flush=True)
(Path(__file__).parent / "t79_areas.json").write_text(json.dumps({"stations": out, "gate_vs_stored_max_rel_diff": gate}, indent=1) + "\n")
print("gate: max relative difference to the stored T79 values over the stored stations:", max(gate.values()))
