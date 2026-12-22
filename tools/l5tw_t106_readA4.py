"""L5 T106 job A4 reader (README_addendum2.md section 2): the A2 / A3 canonical runs re-read with the swing-twist about the tangent, against the pre-registered prediction
(A3 tangent twist = M4: p0 -0.0900 +- 0.006 m, dphiM / M4 = 1 +- 0.08, slope within 4 %; A2 tangent = z read within 0.0005 m) and against the post-hoc value of the z read.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t105_core as C5  # noqa: E402
import l5tw_t106_bd as B  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "logs/l5_twoway/t106"


def main() -> int:
    sec = C5.section_theory()
    pt = C5.window_predictions(sec["c_sc0"], sec["GJ0"])
    f = 1.0 - sec["GJ0"] / (C5.E * (2 * C5.T_FL * C5.B_MID * (C5.A_MID / 2) ** 2 + (C5.T_LE + C5.T_TE) * C5.A_MID**3 / 12))
    res = {"f_post_hoc": f, "rows": {}}
    for v in ("A2", "A3"):
        doc = json.loads((OUT / f"canon4_{v}_taper.json").read_text())
        z, tan = B.window_table(doc, "0.1", "cases"), B.window_table(doc, "0.1", "cases_tan")
        row = {"p0_z": [z[k]["p0"] for k in "abc"], "p0_tan": [tan[k]["p0"] for k in "abc"], "p0_M4": [pt[k]["p0_m4"] for k in "abc"],
               "dphiM_tan_over_M4": [tan[k]["dphiM"] / pt[k]["dphiM_m4"] for k in "abc"], "dphiM_z_over_M4": [z[k]["dphiM"] / pt[k]["dphiM_m4"] for k in "abc"],
               "slope_tan_ratio": [tan[k]["slope"] / pt[k]["slope"] for k in "abc"], "p0_post_hoc_z": [pt[k]["p0_m3"] + f * (pt[k]["p0_m4"] - pt[k]["p0_m3"]) for k in "abc"]}
        row["tan_within_0.006_of_M4"] = bool(all(abs(a - b) <= 0.006 for a, b in zip(row["p0_tan"], row["p0_M4"], strict=True)))
        row["dphiM_tan_ok"] = bool(all(abs(r - 1.0) <= 0.08 for r in row["dphiM_tan_over_M4"]))
        row["slope_ok"] = bool(all(abs(r - 1.0) <= 0.04 for r in row["slope_tan_ratio"]))
        row["z_vs_tan_max_abs"] = float(np.max(np.abs(np.array(row["p0_z"]) - np.array(row["p0_tan"]))))
        row["within_0.004_of_M3_windows"] = int(sum(abs(a - pt[k]["p0_m3"]) <= 0.004 for a, k in zip(row["p0_tan"], "abc", strict=True)))
        res["rows"][v] = row
        tw = json.loads((OUT / f"canon4_{v}_twin.json").read_text())
        tt = B.window_table(tw, "0.1", "cases_tan")
        row["twin_p0_tan"] = [tt[k]["p0"] for k in "abc"]
    (OUT / "readA4.json").write_text(json.dumps(res, indent=1) + "\n")
    for v, r in res["rows"].items():
        print(v, {k: (np.round(x, 4).tolist() if isinstance(x, list) else x) for k, x in r.items()})
    return 0


if __name__ == "__main__":
    sys.exit(main())
