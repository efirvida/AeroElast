"""L5 T105 one-off reader (README section 5): turns the JSON products of ``tools/l5tw_t105_run.py`` into the window quantities, the control, the convergence and the decision.

Reports and arithmetic only (the pure estimators and the decision rule are in ``l5tw_t105_core``, tested).  Login node, seconds:
``scripts/aeroenv.sh python tools/l5tw_t105_report.py [--out logs/l5_twoway/t105]``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t105_core as C  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "logs/l5_twoway/t105"


def windows_of(doc: dict) -> dict:
    z, w = np.asarray(doc["z"]), {k: np.asarray(v) for k, v in doc["w"].items()}
    out = {}
    for k, (lo, hi) in C.WINDOWS.items():
        d = [C.window_rotation(z, w[f"F{p:+.2f}"], lo * C.LENGTH, hi * C.LENGTH) / doc["force"] for p in C.P_POS]
        f = C.fit_p0(C.P_POS, d)
        out[k] = {"p0": f["p0"], "slope": f["slope"], "resid": f["max_residual"], "dphiM": C.window_rotation(z, w["M"], lo * C.LENGTH, hi * C.LENGTH) / doc["moment"],
                  "dphiT": C.window_rotation(z, w["T"], lo * C.LENGTH, hi * C.LENGTH) / 1.0e3}
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args(argv)
    sec = C.section_theory()
    pred_t = C.window_predictions(sec["c_sc0"], sec["GJ0"])
    pred_w = C.window_predictions(sec["c_sc0"], sec["GJ0"], tapered=False)
    res: dict = {"theory": {"c_sc0": sec["c_sc0"], "GJ0": sec["GJ0"], "taper": pred_t, "twin": pred_w}, "runs": {}}
    docs = {}
    for p in sorted(a.out.glob("shell_*_*.json")) + sorted(a.out.glob("solid_*_*.json")):
        d = json.loads(p.read_text())
        docs[(d["model"], d["level"], d["case"])] = d
        res["runs"][f"{d['model']}_{d['level']}_{d['case']}"] = {"windows": windows_of(d), **{k: d[k] for k in d if k.startswith(("n_", "t_"))}}
    # ratios R_W = p0_taper / mean p0_twin (own twin, same model and level)
    ratios, dm, twin = {}, {}, {}
    for m, lv, cs in docs:
        if cs != "taper" or (m, lv, "twin") not in docs:
            continue
        wt, w0 = res["runs"][f"{m}_{lv}_taper"]["windows"], res["runs"][f"{m}_{lv}_twin"]["windows"]
        p_tw = float(np.mean([w0[k]["p0"] for k in "abc"]))
        ratios[(m, lv)] = np.array([wt[k]["p0"] / p_tw for k in "abc"])
        dm[(m, lv)] = np.array([wt[k]["dphiM"] for k in "abc"])
        twin[(m, lv)] = {"p0": p_tw, "slope": float(np.mean([w0[k]["slope"] for k in "abc"])), "dphiM": float(max(abs(w0[k]["dphiM"]) for k in "abc"))}
    res["R"] = {f"{m}_{lv}": v.tolist() for (m, lv), v in ratios.items()}
    res["dphiM_taper"] = {f"{m}_{lv}": v.tolist() for (m, lv), v in dm.items()}
    res["twin"] = {f"{m}_{lv}": v for (m, lv), v in twin.items()}
    order = {"Z": 0, "A": 1, "B": 2, "C": 3}
    levels = {m: sorted((lv for (mm, lv) in ratios if mm == m), key=order.get) for m in ("M1", "M2")}
    fine = {m: levels[m][-1] for m in levels if levels[m]}
    conv = {}
    for m, ls in levels.items():
        if len(ls) >= 2:
            conv[m] = {"levels": ls[-2:], "converged": C.converged(ratios[(m, ls[-1])], ratios[(m, ls[-2])], 0.03), "max_abs_change": float(np.max(np.abs(ratios[(m, ls[-1])] - ratios[(m, ls[-2])])))}
    res["convergence"] = conv
    res["finest"] = fine
    if len(fine) == 2:
        ctl = C.control_ok({"p0_twin": {m: twin[(m, fine[m])]["p0"] for m in fine}, "slope_twin": {m: twin[(m, fine[m])]["slope"] for m in fine},
                            "dphiM_twin": {m: twin[(m, fine[m])]["dphiM"] for m in fine}, "network_vs_closed": abs(C.section_theory(True)["c_sc0"] / sec["c_sc0"] - 1.0)})
        R = {m: ratios[(m, fine[m])] for m in fine}
        dM = {m: dm[(m, fine[m])] for m in fine}
        R3 = np.array([pred_t[k]["p0_m3"] / sec["c_sc0"] for k in "abc"])
        dM4 = np.array([pred_t[k]["dphiM_m4"] for k in "abc"])
        verdict = C.decide(ctl, R, dM, R3, dM4)
        if not all(v["converged"] for v in conv.values()) and conv:
            verdict = {"class": "NOT DECIDED", "reason": "a model is not converged by the 0.03 rule between its two finest meshes: " + json.dumps(conv)}
        res["fraction_of_m4_shift"] = {f"{m}_{fine[m]}": ((R3 - R[m]) / (R3 - 0.5)).tolist() for m in fine}
        res["dphiM_over_m4"] = {f"{m}_{fine[m]}": (dM[m] / dM4).tolist() for m in fine}
        res["control"], res["verdict"] = ctl, verdict
        res["R_M3"], res["dphiM_M4"] = R3.tolist(), dM4.tolist()
    (a.out / "report.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
    print(json.dumps({k: res[k] for k in res if k not in ("runs",)}, indent=1, default=float))
    for k, v in res["runs"].items():
        print(k, {w: {q: float(f"{x:.4g}") for q, x in d.items()} for w, d in v["windows"].items()})
    return 0


if __name__ == "__main__":
    sys.exit(main())
