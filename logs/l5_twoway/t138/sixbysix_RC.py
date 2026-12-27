"""T138 item 1b: SONATA 6x6 of the resampled yaml (R) against the official yaml (C).

Both tables are stored products of T92 job 11795978 (same SONATA c067e7a / ANBA4 9204862,
cutoff_style 0, mesh 400, one build per station); only the yaml differs.
Run: scripts/aeroenv.sh python logs/l5_twoway/t138/sixbysix_RC.py
Writes sixbysix_RC.json / sixbysix_RC.md beside this file. Reads only.

BeamDyn order of the 6x6: [Fx, Fy, Fz (axial), Mx, My, Mz (torsion)] with x the flapwise
(thickness) direction and y the chordwise (edgewise) direction of the section, so that
K[0,0] = GA_flap, K[1,1] = GA_edge, K[3,3] = EI_edge (bending about x), K[4,4] = EI_flap (about y).
Offsets: x_* is the thickness-direction offset, y_* the chordwise offset, from the reference axis.
The labelling was checked against T92 RESULT section 4 (EI_flap R/S0 1.1378 at eta 0.50).
Shear centre from the compliance F = K^-1: x_sc = -F[1,5] / F[5,5], y_sc = F[0,5] / F[5,5].
Tension centre: x_tc = -F[2,4]... is not used; the stiffness form x_tc = -K[2,4] / K[2,2],
y_tc = K[2,3] / K[2,2] is reported. Mass centre: x_cg = M[1,5] / m, y_cg = -M[0,5] / m.
"""
import json
from pathlib import Path

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PROD = ROOT / "logs/l5_twoway/t92/products"
YAML = ROOT / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"


def find_chord(node):
    """First dict holding a chord distribution {grid, values} in the windIO tree."""
    if isinstance(node, dict):
        c = node.get("chord")
        if isinstance(c, dict) and "grid" in c and "values" in c:
            return c
        for v in node.values():
            r = find_chord(v)
            if r is not None:
                return r
    elif isinstance(node, list):
        for v in node:
            r = find_chord(v)
            if r is not None:
                return r
    return None


def derived(K, M):
    K = np.asarray(K, float)
    M = np.asarray(M, float)
    F = np.linalg.inv(K)
    m = M[0, 0]
    return {
        "GA_flap": K[0, 0], "GA_edge": K[1, 1], "EA": K[2, 2], "EI_edge": K[3, 3],
        "EI_flap": K[4, 4], "GJ": K[5, 5],
        "x_sc": -F[1, 5] / F[5, 5], "y_sc": F[0, 5] / F[5, 5],
        "x_tc": -K[2, 4] / K[2, 2], "y_tc": K[2, 3] / K[2, 2],
        "mass": m, "x_cg": M[1, 5] / m, "y_cg": -M[0, 5] / m,
        "I_edge": M[3, 3], "I_flap": M[4, 4], "I_polar": M[5, 5],
        "K_flap_twist": K[4, 5], "K_asym": float(np.abs(K - K.T).max() / np.abs(K).max()),
    }


RATIO = ["GA_edge", "GA_flap", "EA", "EI_flap", "EI_edge", "GJ", "mass", "I_flap", "I_edge", "I_polar"]
OFFS = ["x_sc", "y_sc", "x_tc", "y_tc", "x_cg", "y_cg"]


def main():
    R = json.loads((PROD / "sonata_style0_R.json").read_text())
    C = json.loads((PROD / "sonata_style0_C.json").read_text())
    Rs = json.loads((PROD / "sonata_style0_R_sym.json").read_text())
    assert R["eta"] == C["eta"]
    ch = find_chord(yaml.safe_load(YAML.read_text()))
    rows = []
    for i, eta in enumerate(R["eta"]):
        dr, dc = derived(R["K"][i], R["M"][i]), derived(C["K"][i], C["M"][i])
        chord = float(np.interp(eta, ch["grid"], ch["values"]))
        row = {"eta": eta, "chord_m": chord}
        for k in RATIO:
            row["ratio_" + k] = dr[k] / dc[k]
        for k in OFFS:
            row[k + "_C_m"] = dc[k]
            row[k + "_R_m"] = dr[k]
            row["d_" + k + "_chord"] = (dr[k] - dc[k]) / chord
        row["flap_twist_R_over_C"] = dr["K_flap_twist"] / dc["K_flap_twist"] if dc["K_flap_twist"] else None
        row["K_asym_R"], row["K_asym_C"] = dr["K_asym"], dc["K_asym"]
        Ks = np.asarray(Rs["K"][i], float)
        Kr = np.asarray(R["K"][i], float)
        row["sym_vs_raw_R_max_rel"] = float(np.abs(Ks - Kr).max() / np.abs(Kr).max())
        rows.append(row)

    def stat(key, sel):
        v = np.array([r[key] for r in rows if sel(r["eta"])])
        return {"min": float(v.min()), "max": float(v.max()), "mean": float(v.mean())}

    spans = {"root 0-0.20": lambda e: e <= 0.2001, "band 0.25-0.60": lambda e: 0.2499 <= e <= 0.6001,
             "outboard 0.65-1.0": lambda e: e >= 0.6499}
    summ = {s: {k: stat(k, f) for k in ["ratio_" + q for q in RATIO] + ["d_" + q + "_chord" for q in OFFS]}
            for s, f in spans.items()}
    (HERE / "sixbysix_RC.json").write_text(json.dumps({"rows": rows, "summary": summ,
        "inputs": ["logs/l5_twoway/t92/products/sonata_style0_R.json", "sonata_style0_C.json",
                   "sonata_style0_R_sym.json"]}, indent=1))
    L = ["# R (resampled yaml) over C (official yaml), SONATA style 0, mesh 400, job 11795978", "",
         "| eta | EA | EI_flap | EI_edge | GJ | GA_flap | GA_edge | mass | I_flap | I_edge | d x_sc / c (thickness) | d y_sc / c (chordwise) | d x_tc / c | d y_tc / c | d x_cg / c | d y_cg / c |",
         "|" + "---|" * 16]
    for r in rows:
        L.append("| %.3f | " % r["eta"] + " | ".join("%.4f" % r["ratio_" + k] for k in
                 ["EA", "EI_flap", "EI_edge", "GJ", "GA_flap", "GA_edge", "mass", "I_flap", "I_edge"])
                 + " | " + " | ".join("%+.5f" % r["d_" + k + "_chord"] for k in OFFS) + " |")
    L += ["", "## Span summaries (min / max / mean)", "", "| span | quantity | min | max | mean |", "|---|---|---|---|---|"]
    for s, d in summ.items():
        for k, v in d.items():
            L.append("| %s | %s | %.5f | %.5f | %.5f |" % (s, k, v["min"], v["max"], v["mean"]))
    L += ["", "max relative K asymmetry: R %.2e, C %.2e; symmetrised R against raw R: %.2e (station %s)" % (
        max(r["K_asym_R"] for r in rows), max(r["K_asym_C"] for r in rows),
        max(r["sym_vs_raw_R_max_rel"] for r in rows),
        max(rows, key=lambda r: r["sym_vs_raw_R_max_rel"])["eta"])]
    (HERE / "sixbysix_RC.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
