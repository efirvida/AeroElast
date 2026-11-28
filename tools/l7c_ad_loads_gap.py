"""P7c S37 (b): frame and operating point of ``s5_ad_blade1_loads.csv`` vs the BEM strip loads (the L6 "27-36 %" gap).

Measures, on the reference gmsh chord-scaled N20 mesh (loads from ``tools/l5_oneway_bd_parity.py``):

* the provenance of the csv: it is re-derived from the S-5 OpenFAST ``.out`` (window 80-100 s) and the deck settings that
  produced it (rpm, wind, pitch, shear, tower, ElastoDyn flexible blade) are read from the deck files;
* the mesh-frame resultants (edge Fx, flap Fy) of the csv under the frame ``apply_ad_loads`` builds today
  (psi = -BlTwist, T11 fix) and under the pre-T11 frame (psi = +BlTwist) that the L6/L7 numbers used;
* the same resultants for the matched-option OpenFAST rigid/flex twins (``tools/l5_twoway_openfast_deck.py``; last whole
  revolutions) and for the two BEM loads (production, pre-T18 T3).

Output: JSON under ``logs/l3v2/p7c/``.  Nothing here changes a load, a mesh or a tolerance.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7c_loads as L  # noqa: E402

REPO = L.REPO
CSV = REPO / "tests" / "IEA15MW" / "reference" / "s5_ad_blade1_loads.csv"
S5_DECK = Path("/scratch/leahk/eduardo.donestevez/ofruns/OpenFAST/IEA-15-240-RWT-Monopile")
INFLOW = Path("/scratch/leahk/eduardo.donestevez/ofruns/OpenFAST/IEA-15-240-RWT/IEA-15-240-RWT_InflowFile.dat")
TWOWAY = Path("/scratch/leahk/eduardo.donestevez/l5_twoway/openfast")
EDGES = (30.0, 60.0, 90.0, 117.0)


def deck_value(path, key):
    """First token of the line whose label (second field) is ``key``."""
    for ln in Path(path).read_text().splitlines():
        parts = ln.split()
        if len(parts) >= 2 and parts[1] == key:
            return parts[0]
    raise KeyError(f"{key} not in {path}")


def s5_deck_settings():
    ed = S5_DECK / "IEA-15-240-RWT-Monopile_ElastoDyn.dat"
    ad = S5_DECK / "IEA-15-240-RWT-Monopile_AeroDyn15.dat"
    fst = S5_DECK / "IEA-15-240-RWT-Monopile.fst"
    return {
        "RotSpeed_rpm": deck_value(ed, "RotSpeed"), "BlPitch1": deck_value(ed, "BlPitch(1)"),
        "PreCone1": deck_value(ed, "PreCone(1)"), "ShftTilt": deck_value(ed, "ShftTilt"),
        "FlapDOF1": deck_value(ed, "FlapDOF1"), "EdgeDOF": deck_value(ed, "EdgeDOF"), "GenDOF": deck_value(ed, "GenDOF"),
        "Gravity": deck_value(fst, "Gravity"), "CompElast": deck_value(fst, "CompElast"),
        "HWindSpeed": deck_value(INFLOW, "HWindSpeed"), "PLexp": deck_value(INFLOW, "PLexp"),
        "UA_Mod": deck_value(ad, "UA_Mod"), "DBEMT_Mod": deck_value(ad, "DBEMT_Mod"), "TwrPotent": deck_value(ad, "TwrPotent"),
        "TwrShadow": deck_value(ad, "TwrShadow"), "TwrAero": deck_value(ad, "TwrAero"), "BEM_Mod": deck_value(ad, "BEM_Mod"),
        "Wake_Mod": deck_value(ad, "Wake_Mod"),
    }


def twoway_settings(flavour):
    d = TWOWAY / flavour
    return {
        "RotSpeed_rpm": deck_value(d / "ElastoDyn.dat", "RotSpeed"), "PreCone1": deck_value(d / "ElastoDyn.dat", "PreCone(1)"),
        "ShftTilt": deck_value(d / "ElastoDyn.dat", "ShftTilt"), "Gravity": deck_value(d / "run.fst", "Gravity"),
        "CompElast": deck_value(d / "run.fst", "CompElast"), "PLexp": deck_value(TWOWAY / "common" / "IEA-15-240-RWT_InflowFile.dat", "PLexp"),
        "HWindSpeed": deck_value(TWOWAY / "common" / "IEA-15-240-RWT_InflowFile.dat", "HWindSpeed"),
        "UA_Mod": deck_value(d / "AeroDyn15.dat", "UA_Mod"), "DBEMT_Mod": deck_value(d / "AeroDyn15.dat", "DBEMT_Mod"),
        "TwrShadow": deck_value(d / "AeroDyn15.dat", "TwrShadow"), "TwrAero": deck_value(d / "AeroDyn15.dat", "TwrAero"),
    }


def band_table(r, fx, fy):
    """Cumulative edge and flap force [kN] up to each of EDGES."""
    return {"Fx_cum_kN": (L.cumulative_force(r, fx, EDGES) / 1e3).tolist(), "Fy_cum_kN": (L.cumulative_force(r, fy, EDGES) / 1e3).tolist()}


def nodal_cum(X, f3, edges=EDGES):
    z = X[:, 2]
    return {"Fx_cum_kN": [float(f3[z <= e, 0].sum() / 1e3) for e in edges], "Fy_cum_kN": [float(f3[z <= e, 1].sum() / 1e3) for e in edges]}


def station_set(r, tw, fn, ft, sign=-1.0):
    fx, fy = L.ad_frame_components(fn, ft, tw, sign)
    s = L.ad_frame_sums(r, fn, ft, tw, sign)
    return {"Fx_kN": s[0] / 1e3, "Fy_kN": s[1] / 1e3, "sum_ft_kN": s[2] / 1e3, "sum_fn_kN": s[3] / 1e3,
            "Mroot_edge_MNm": float(np.trapezoid(fx * r, r) / 1e6), **band_table(r, fx, fy)}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cache", type=Path, default=Path("/scratch/leahk/eduardo.donestevez/l7c/mesh_loads_v2.npz"))
    ap.add_argument("--out", type=Path, default=REPO / "logs/l3v2/p7c/ad_loads_gap.json")
    ap.add_argument("--twoway", type=Path, default=TWOWAY)
    args = ap.parse_args()

    r, tw, _ = L.read_ad_blade()
    csv = np.loadtxt(CSV, delimiter=",", skiprows=1)
    r_c, fn_c, ft_c, tw_c = csv.T
    doc = {"csv": str(CSV.relative_to(REPO)), "csv_vs_adblade": {"max_dr": float(np.abs(r_c - r).max()), "max_dtwist_deg": float(np.abs(tw_c - tw).max())}}

    # 1. provenance: the csv from the S-5 .out and the operating point of that run
    ops = ["Time", "GenSpeed", "RotSpeed", "BldPitch1", "Wind1VelX", "OoPDefl1", "IPDefl1", "TipDxc1", "TipDyc1"]
    cols = ops + [f"AB1N{k:03d}{c}" for k in range(1, 51) for c in ("Fn", "Ft")]
    df = L.read_out_columns(L.S5_OUT, cols)
    win = (df.Time >= 80) & (df.Time <= 100)
    doc["s5_operating_point_80_100s"] = {c: float(df[c][win].mean()) for c in ops[1:]}
    doc["s5_operating_point_80_100s"]["window_revolutions"] = 20.0 / L.T_REV
    doc["s5_deck"] = s5_deck_settings()
    fn80 = np.array([L.window_mean(df.Time, df[f"AB1N{k:03d}Fn"], 80, 100) for k in range(1, 51)])
    ft80 = np.array([L.window_mean(df.Time, df[f"AB1N{k:03d}Ft"], 80, 100) for k in range(1, 51)])
    doc["csv_vs_out_80_100"] = {"max_abs_dfn_Nm": float(np.abs(fn80 - fn_c).max()), "max_abs_dft_Nm": float(np.abs(ft80 - ft_c).max()),
                                "max_rel_fn": float(np.max(np.abs(fn80 - fn_c) / np.maximum(np.abs(fn_c), 1.0)))}
    fn2 = np.array([L.window_mean(df.Time, df[f"AB1N{k:03d}Fn"], 100 - 2 * L.T_REV, 100) for k in range(1, 51)])
    ft2 = np.array([L.window_mean(df.Time, df[f"AB1N{k:03d}Ft"], 100 - 2 * L.T_REV, 100) for k in range(1, 51)])

    sets = {
        "s5_csv_current_frame": station_set(r_c, tw_c, fn_c, ft_c, -1.0),
        "s5_csv_pre_T11_frame": station_set(r_c, tw_c, fn_c, ft_c, +1.0),
        "s5_out_last_2_revs": station_set(r, tw, fn2, ft2, -1.0),
    }
    for flavour in ("rigid", "flex"):
        out = args.twoway / flavour / "run.out"
        tmax = float(deck_value(args.twoway / flavour / "run.fst", "TMax"))
        fn3, ft3 = L.ad_station_means(out, tmax - 3 * L.T_REV, tmax)
        sets[f"openfast_{flavour}_matched_last_3_revs"] = station_set(r, tw, fn3, ft3, -1.0)
        doc[f"openfast_{flavour}_deck"] = twoway_settings(flavour)
    doc["station_sets"] = sets

    # 2. mesh nodal loads (what the shell and BeamDyn receive)
    m = L.mesh_loads(args.cache)
    X = m["X"]
    nodal = {}
    for key, name in (("f_ad", "s5_csv_nodal_apply_ad_loads"), ("f_prod", "bem_production_nodal"), ("f_bem", "bem_pre_T18_nodal")):
        s = m[key].sum(0)
        nodal[name] = {"Fx_kN": float(s[0] / 1e3), "Fy_kN": float(s[1] / 1e3), "Mroot_edge_MNm": float((X[:, 2] * m[key][:, 0]).sum() / 1e6), **nodal_cum(X, m[key])}
    doc["nodal_sets"] = nodal

    # 3. gaps (Fx = edge/tangential, Fy = flap)
    def rel(a, b):
        return float(a / b - 1.0)

    ad = nodal["s5_csv_nodal_apply_ad_loads"]
    gaps = {}
    for k in ("bem_production_nodal", "bem_pre_T18_nodal"):
        gaps[f"{k}_vs_s5csv"] = {"Fx": rel(nodal[k]["Fx_kN"], ad["Fx_kN"]), "Fy": rel(nodal[k]["Fy_kN"], ad["Fy_kN"])}
    gaps["s5csv_pre_T11_vs_bem_pre_T18"] = {"Fx": rel(sets["s5_csv_pre_T11_frame"]["Fx_kN"], nodal["bem_pre_T18_nodal"]["Fx_kN"]),
                                            "Fy": rel(sets["s5_csv_pre_T11_frame"]["Fy_kN"], nodal["bem_pre_T18_nodal"]["Fy_kN"])}
    for fl in ("rigid", "flex"):
        o = sets[f"openfast_{fl}_matched_last_3_revs"]
        gaps[f"bem_production_vs_openfast_{fl}"] = {"Fx": rel(nodal["bem_production_nodal"]["Fx_kN"], o["Fx_kN"]), "Fy": rel(nodal["bem_production_nodal"]["Fy_kN"], o["Fy_kN"])}
        gaps[f"s5csv_vs_openfast_{fl}"] = {"Fx": rel(ad["Fx_kN"], o["Fx_kN"]), "Fy": rel(ad["Fy_kN"], o["Fy_kN"])}
    doc["gaps"] = gaps
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("s5_operating_point_80_100s", "csv_vs_out_80_100", "gaps")}, indent=1))
    for k, v in {**sets, **nodal}.items():
        print(f"{k:45s} Fx {v['Fx_kN']:9.2f} kN  Fy {v['Fy_kN']:9.2f} kN  Mroot_edge {v['Mroot_edge_MNm']:7.3f} MN m  cumFx {np.round(v['Fx_cum_kN'], 1).tolist()}")


if __name__ == "__main__":
    main()
