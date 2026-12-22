"""L5 T106 A reader: window quantities of the canonical BeamDyn products against the T105 predictions and the tolerances of README section 3.

    scripts/aeroenv.sh python tools/l5tw_t106_readA.py [--out logs/l5_twoway/t106]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t105_core as C5  # noqa: E402
import l5tw_t106_bd as B  # noqa: E402

REPO = Path(__file__).resolve().parents[1]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t106")
    a = ap.parse_args(argv)
    sec = C5.section_theory()
    pt = C5.window_predictions(sec["c_sc0"], sec["GJ0"])
    bred = 3.0 / sec["GJ0"]
    res: dict = {"tables": {}, "checks": {}}
    for v in B.VARIANTS:
        for cs in ("taper", "twin"):
            p = a.out / f"canon_{v}_{cs}.json"
            if not p.exists():
                continue
            doc = json.loads(p.read_text())
            res["tables"][f"{v}_{cs}"] = {sc: B.window_table(doc, sc) for sc in ("0.1", "1")}
    T = res["tables"]
    ck = res["checks"]
    for sc in ("0.1", "1"):
        for v in B.VARIANTS:
            if f"{v}_twin" in T:
                t = T[f"{v}_twin"][sc]
                ck[f"twin_{v}_s{sc}"] = {"p0_ok": all(abs(t[k]["p0"] - sec["c_sc0"]) <= 0.004 for k in "abc"), "slope_ok": all(abs(t[k]["slope"] / bred - 1.0) <= 0.03 for k in "abc"),
                                         "dphiM_ok": all(abs(t[k]["dphiM"]) <= 0.31e-10 for k in "abc"), "p0": [t[k]["p0"] for k in "abc"], "slope_over_bredt": [t[k]["slope"] / bred for k in "abc"], "dphiM": [t[k]["dphiM"] for k in "abc"]}
            if f"{v}_taper" in T:
                t = T[f"{v}_taper"][sc]
                want = {"A1": "p0_m3", "A2": "p0_m4", "A3": "p0_m4"}[v]
                tol = 0.004 if v == "A1" else 0.006
                row = {"p0": [t[k]["p0"] for k in "abc"], "p0_pred": [pt[k][want] for k in "abc"], "p0_ok": all(abs(t[k]["p0"] - pt[k][want]) <= tol for k in "abc"),
                       "slope_ratio": [t[k]["slope"] / pt[k]["slope"] for k in "abc"], "slope_ok": all(abs(t[k]["slope"] / pt[k]["slope"] - 1.0) <= 0.04 for k in "abc"),
                       "dphiM": [t[k]["dphiM"] for k in "abc"], "dphiM_over_M4": [t[k]["dphiM"] / pt[k]["dphiM_m4"] for k in "abc"]}
                row["dphiM_ok"] = all(abs(t[k]["dphiM"]) <= 0.31e-10 for k in "abc") if v == "A1" else all(abs(t[k]["dphiM"] / pt[k]["dphiM_m4"] - 1.0) <= 0.08 for k in "abc")
                ck[f"taper_{v}_s{sc}"] = row
        if "A2_taper" in T and "A3_taper" in T:
            ck[f"A2_vs_A3_s{sc}"] = {"max_abs_dp": max(abs(T["A2_taper"][sc][k]["p0"] - T["A3_taper"][sc][k]["p0"]) for k in "abc"), "ok": max(abs(T["A2_taper"][sc][k]["p0"] - T["A3_taper"][sc][k]["p0"]) for k in "abc") <= 0.006}
    # the M1 / M2 statements of README section 3 (T105 level C and the re-read level B p0 are quoted)
    m1 = [-0.0894, -0.0934, -0.0935]
    m2 = [-0.0901, -0.0941, -0.0928]
    for v in ("A2", "A3"):
        if f"{v}_taper" in T:
            p = [T[f"{v}_taper"]["0.1"][k]["p0"] for k in "abc"]
            ck[f"{v}_vs_M1_M2"] = {"max_abs_vs_M1": float(np.max(np.abs(np.array(p) - m1))), "max_abs_vs_M2": float(np.max(np.abs(np.array(p) - m2))), "ok": bool(np.max(np.abs(np.array(p) - m1)) <= 0.006 and np.max(np.abs(np.array(p) - m2)) <= 0.006)}
    # class A
    twin_ok = all(all(v[k] for k in ("p0_ok", "slope_ok", "dphiM_ok")) for kk, v in ck.items() if kk.startswith("twin_") and kk.endswith("s0.1"))
    a1 = all(ck.get("taper_A1_s0.1", {}).get(k, False) for k in ("p0_ok", "dphiM_ok"))
    a2 = all(ck.get("taper_A2_s0.1", {}).get(k, False) for k in ("p0_ok", "slope_ok", "dphiM_ok"))
    a3 = all(ck.get("taper_A3_s0.1", {}).get(k, False) for k in ("p0_ok", "slope_ok", "dphiM_ok")) and ck.get("A2_vs_A3_s0.1", {}).get("ok", False)
    res["class_A"] = {"twin_ok": twin_ok, "A1_reproduces_M3": a1, "A2_meets_rows": a2, "A3_meets_rows": a3,
                      "class": "PASS" if (twin_ok and a1 and a2 and a3) else ("PARTIAL" if (twin_ok and a1 and (a2 != a3)) else "FAIL")}
    (a.out / "readA.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
    for k, v in ck.items():
        print(k, {q: (np.round(x, 4).tolist() if isinstance(x, list) else x) for q, x in v.items()})
    print("class A:", res["class_A"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
