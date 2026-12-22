"""T99 pre-set support: the STORED values of every hypothesis at eta 0.25 / 0.40 / 0.50 / 0.60 (arithmetic on stored products only; no solid-2D number, no run of any solver).

    scripts/aeroenv.sh python logs/l5_twoway/t99/stored_predictions.py [--out logs/l5_twoway/t99]

Writes ``stored_predictions.json`` (read by the T99 driver and report) and ``stored_predictions.md``.
Sources (all read, none written): T79 ``clt_stations.json`` (thin-wall integral variant a, and the stored deck / shell / SONATA style-0 tables as T79 decomposed them),
the 0R table (T92 product, resampled-master `cutoff_style` 0) and the style-0 table (T84, original-master `cutoff_style` 0) parsed as BeamDyn blade files, the style-2 table (`sonata_yaml.json`, the adopted original) and the deck table, T97 ``stations.json`` (thin-wall shear centre), T96 ``stage2.json`` via T97's f.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t14_core as K14  # noqa: E402
import l5tw_t79_tables as TB  # noqa: E402

L5 = REPO / "logs" / "l5_twoway"
ETAS = [0.25, 0.40, 0.50, 0.60]
TABLES = {
    "0R": L5 / "t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat",
    "style0": L5 / "t84/IEA-15-240-RWT_BeamDyn_blade_sonata_style0.dat",
}
JSON_TABLES = {"style2": REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json", "deck": REPO / "logs/l3v2/bd_variants/deck_table.json"}


def shear_centre(K):
    C = np.linalg.inv(K)
    return float(C[5, 0] / C[5, 5]), float(C[5, 1] / C[5, 5])


def row_from_K(K) -> dict:
    d = TB.decompose(K)
    c, h = shear_centre(K)
    return {"EA": float(K[2, 2]), "EI_edge_ref": TB.edge(K), "EI_flap_ref": TB.flap(K), "EI_edge_ec": d["hi"], "EI_flap_ec": d["lo"], "GJ_sc": d["gj_sc"], "GJ_raw": TB.torsion_raw(K),
            "ec_c": float(K[3, 2] / K[2, 2]), "ec_h": float(K[4, 2] / K[2, 2]), "c_sc": c, "h_sc": h, "e16": float(K[0, 5] / K[0, 0]), "e26": float(K[1, 5] / K[1, 1]),
            "K16": float(K[0, 5]), "K26": float(K[1, 5]), "K11": float(K[0, 0]), "K22": float(K[1, 1]), "K12": float(K[0, 1])}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=L5 / "t99")
    a = ap.parse_args(argv)
    tabs = {}
    for k, p in TABLES.items():
        _h, eta, K, _m = K14.parse_blade(p.read_text())
        tabs[k] = (np.asarray(eta), np.asarray(K))
    for k, p in JSON_TABLES.items():
        d = TB.load(p)
        tabs[k] = (np.asarray(d["eta"], float), np.array(d["K"]))
    clt = json.loads((L5 / "t79/clt_stations.json").read_text())
    t97 = json.loads((L5 / "t97/stations.json").read_text())
    f_by = t97["f"]["N20"]
    f_mean = t97["f"]["mean_N20"]
    out = {}
    for eta in ETAS:
        rec = {}
        for k, (e, K) in tabs.items():
            i = int(np.argmin(np.abs(e - eta)))
            if abs(e[i] - eta) > 1e-6:
                raise SystemExit(f"table {k} has no station {eta}")
            rec[k] = row_from_K(K[i])
        j = int(np.argmin(np.abs(np.asarray(clt["etas"]) - eta)))
        c = clt["clt"][j]["a"]
        rec["thinwall_T79a"] = {"EA": c["EA"], "EI_edge_ref": c["edge"], "EI_flap_ref": c["flap"], "EI_edge_ec": c["hi"], "EI_flap_ec": c["lo"], "GJ_bredt_closed": c["gj_closed"],
                                "GJ": c["gj"], "ec_c": c["offset_c"], "ec_h": c["offset_h"], "mass": c["mass"]}
        s = clt["tables"]["shell"][j]
        rec["shell_T79"] = {"EA": s["ea"], "EI_edge_ref": s["edge"], "EI_flap_ref": s["flap"], "EI_edge_ec": s["hi"], "EI_flap_ec": s["lo"], "GJ_sc": s["gj_sc"], "GJ_raw": s["tors_raw"],
                            "ec_c": s["offset_c"], "ec_h": s["offset_h"]}
        p = t97["stations"][f"{eta:.2f}"]["primary"]
        rec["thinwall_T97"] = {"c_sc": p["c_sc"], "h_sc": p["h_sc"], "ec_c": p["ec_c"], "ec_h": p["ec_h"]}
        f = f_by.get(f"{eta:.2f}", f_mean)
        rec["shell_effective"] = {"f": f, "f_is_stored": f"{eta:.2f}" in f_by, "c_sc": f * rec["0R"]["c_sc"], "h_sc": f * rec["0R"]["h_sc"]}
        rec["chord"] = p["chord"]
        out[f"{eta:.2f}"] = rec
    (a.out / "stored_predictions.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    lines = ["# T99 stored values of the hypotheses (arithmetic on stored products; `stored_predictions.py`)", "",
             "Frame: T79 / BeamDyn table (c toward the TE, h toward the suction side, origin on the reference axis). EI_*_ref = diagonal about the reference axis (T79 primary definition: edge = K[3][3], flap = K[4][4]); EI_*_ec = principal values about the elastic centre (T79 `decompose` hi / lo); GJ = about the shear centre (`gj_sc`; thin-wall: Bredt closed + walls' own).", ""]
    for q in ("EA", "EI_flap_ref", "EI_edge_ref", "EI_flap_ec", "EI_edge_ec", "GJ", "ec_c", "ec_h", "c_sc", "h_sc"):
        lines += [f"## {q}", "", "| eta | thin-wall T79 (a) | 0R | style 0 | style 2 | deck | shell | thin-wall T97 | shell-effective |", "|---|---|---|---|---|---|---|---|---|"]
        for eta in ETAS:
            r = out[f"{eta:.2f}"]

            def g(src, key, alt=None):
                d = r[src]
                v = d.get(key, d.get(alt) if alt else None)
                return "-" if v is None else f"{v:.5g}"

            if q == "GJ":
                row = [g("thinwall_T79a", "GJ"), g("0R", "GJ_sc"), g("style0", "GJ_sc"), g("style2", "GJ_sc"), g("deck", "GJ_sc"), g("shell_T79", "GJ_sc"), "-", "-"]
            elif q in ("c_sc", "h_sc"):
                row = ["-", g("0R", q), g("style0", q), g("style2", q), g("deck", q), "-", g("thinwall_T97", q), g("shell_effective", q)]
            elif q in ("ec_c", "ec_h"):
                row = [g("thinwall_T79a", q), g("0R", q), g("style0", q), g("style2", q), g("deck", q), g("shell_T79", q), g("thinwall_T97", q), "-"]
            else:
                row = [g("thinwall_T79a", q), g("0R", q), g("style0", q), g("style2", q), g("deck", q), g("shell_T79", q), "-", "-"]
            lines.append(f"| {eta:.2f} | " + " | ".join(row) + " |")
        lines.append("")
    (a.out / "stored_predictions.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
