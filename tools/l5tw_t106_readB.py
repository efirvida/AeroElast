"""L5 T106 B reader (README section 4, addenda 1 and 2): BeamDyn on the 0R blade with each variant of the tilt correction.

Reads ``bd_<V>.json`` (T84 run: t64 / t51 fields, lin + nl, profiles at 51 nodes) and ``states_<V>_t5f.json`` (T14 stage, T5f means) of job B, the stored T92 ``bd_R.json`` and T96
``bd_r0_t5f.json`` (control B1), T96 ``stage1`` / ``stage2`` (S, eps), T105 ``blade.json`` and T106 ``arith.json`` (predictions).  Login node, seconds:
``scripts/aeroenv.sh python tools/l5tw_t106_readB.py``.  D = corrected - table BeamDyn twist [deg]; S' = S - D (S = slab - BDlin).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t14_core as K14  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
T = REPO / "logs/l5_twoway"
OUT = T / "t106"
RADII = (0.4, 0.5, 0.6, 0.7, 0.8, 0.95)
VARS = ("B1", "B2a", "B2b", "B2c", "B2h", "B3", "Btau")
KEY = {"B2a": "B2a_central", "B2b": "B2b_local_linear", "B2c": "B2c_spline", "B2h": "B2h_helical", "B3": "B3_T99_locus", "Btau": "Btau_T105_networks"}
EPS = {0.6: 0.0225, 0.8: 0.1288, 0.95: 0.2014}
GAIN = {0.6: 0.437 / 0.2671, 0.8: 0.740 / 0.3313, 0.95: 0.291 / 0.2474}  # pp of D3 per deg of the linear term (T93 / T96, our chain)
GAP = {0.6: 0.57638, 0.8: 0.36629, 0.95: -0.47256}  # W1 / W2 / W3 gaps (CLOSING_TABLE Table 1)


def jl(p):
    return json.loads(Path(p).read_text())


def twist_at(doc: dict, case: str) -> dict:
    c = doc["cases"][case]
    return {r: float(K14.at_fracs(doc["z"], c["profile"]["rdzr"], (r,))[str(r)]) for r in RADII}


def classify(r, D, S, p_lo):
    if D < 0.5 * p_lo:
        return "CONTRADICTED"
    Sp = S - D
    eps = EPS.get(r)
    if eps is not None and abs(Sp) <= eps:
        return "EXPLAINS"
    if (S > 0 > Sp or S < 0 < Sp) and abs(Sp) > (eps if eps is not None else 0.02):
        return "OVERSHOOT"
    if abs(Sp) > abs(S):
        return "S MOVES AWAY"
    return "PARTLY"


def main() -> int:
    res: dict = {"controls": {}, "variants": {}}
    ref = jl(T / "t92/bd_R.json")
    base = jl(OUT / "bd_B1.json")
    m = 0.0
    for case in ref["cases"]:
        for st, vals in ref["cases"][case]["stations"].items():
            for q, x in vals.items():
                m = max(m, abs(base["cases"][case]["stations"][st][q] - x))
        if "profile" in ref["cases"][case]:
            for q in ("rdzr", "tangent", "flap", "edge", "axial"):
                m = max(m, float(np.max(np.abs(np.array(base["cases"][case]["profile"][q]) - np.array(ref["cases"][case]["profile"][q])))))
    res["controls"]["B1_vs_T92_bd_R_max_abs_profile"] = m
    st5 = jl(T / "t96/bd_r0_t5f.json")
    st1 = jl(OUT / "states_B1_t5f.json")
    m2 = 0.0
    for v in st5["bd"]["variants"]:
        for k in ("0.4", "0.5", "0.6", "0.7", "0.8", "0.95"):
            m2 = max(m2, abs(st1["bd"]["variants"][v]["total"][k] - st5["bd"]["variants"][v]["total"][k]))
    res["controls"]["B1_states_vs_T96_max_abs_total"] = m2
    # S (t64: slab - BDlin at 0.6 / 0.8 / 0.95) and S_T5f (all radii)
    s1 = jl(T / "t96/stage1.json")["A_identity_0R_t64"]
    s2 = jl(T / "t96/stage2.json")["S_T5f_by_state"]["N20"]["slab"]
    S64 = {r: s1[str(r)]["S"] for r in (0.6, 0.8, 0.95)}
    S5 = {r: s2[str(r)]["S_T5f"] for r in RADII}
    res["S_t64"], res["S_T5f"] = S64, S5
    m4 = jl(T / "t105/blade.json")["variants"]["d0.01"]["h=-y (T100)|full|inboard_const"]
    ar = jl(OUT / "arith.json")["B_predictions_deg_aero_only"]
    plo = {r: 0.42 * (m4[str(r)]["total"] if str(r) in m4 else ar["Btau_T105_networks"][str(r)]) for r in RADII}
    res["P_lo"] = plo
    lin1, nl1 = twist_at(base, "t64_all_lin"), twist_at(base, "t64_all_nl")
    tot1 = {r: st1["bd"]["variants"]["full"]["total"][str(r)] for r in RADII}
    for v in VARS[1:]:
        d = jl(OUT / f"bd_{v}.json")
        s = jl(OUT / f"states_{v}_t5f.json")
        lin, nl = twist_at(d, "t64_all_lin"), twist_at(d, "t64_all_nl")
        tot = {r: s["bd"]["variants"]["full"]["total"][str(r)] for r in RADII}
        rec = {"D_lin_t64": {r: lin[r] - lin1[r] for r in RADII}, "D_nl_t64": {r: nl[r] - nl1[r] for r in RADII}, "D_T5f_total": {r: tot[r] - tot1[r] for r in RADII}, "arith_pred": {r: ar[KEY[v]][str(r)] for r in RADII}}
        rec["impl_check_ok"] = {r: bool(abs(rec["D_lin_t64"][r] - rec["arith_pred"][r]) <= 0.25 * abs(rec["arith_pred"][r]) + 0.03) for r in RADII}
        rec["S_prime_t64"] = {r: S64[r] - rec["D_lin_t64"][r] for r in (0.6, 0.8, 0.95)}
        rec["S_prime_T5f"] = {r: S5[r] - rec["D_T5f_total"][r] for r in RADII}
        rec["class_t64"] = {r: classify(r, rec["D_lin_t64"][r], S64[r], plo[r]) for r in (0.6, 0.8, 0.95)}
        rec["class_T5f"] = {r: classify(r, rec["D_T5f_total"][r], S5[r], plo[r]) for r in RADII}
        rec["share_t64"] = {r: rec["D_lin_t64"][r] / S64[r] for r in (0.6, 0.8, 0.95)}
        rec["dD3_pp_derived"] = {r: -GAIN[r] * rec["D_lin_t64"][r] for r in (0.6, 0.8, 0.95)}
        rec["dD3_pp_total"] = float(sum(rec["dD3_pp_derived"].values()))
        rec["gap_prime"] = {r: GAP[r] - rec["D_nl_t64"][r] for r in (0.6, 0.8, 0.95)}
        res["variants"][v] = rec
    (OUT / "readB.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
    print("controls", res["controls"])
    print("S t64", {k: round(x, 4) for k, x in S64.items()}, "S T5f", {k: round(x, 3) for k, x in S5.items()})
    print("P_lo", {k: round(x, 3) for k, x in plo.items()})
    for v, r in res["variants"].items():
        print(v, "D_lin t64", {k: round(x, 3) for k, x in r["D_lin_t64"].items()}, "| arith", {k: round(x, 3) for k, x in r["arith_pred"].items()})
        print("   D_T5f", {k: round(x, 3) for k, x in r["D_T5f_total"].items()}, "| S't64", {k: round(x, 3) for k, x in r["S_prime_t64"].items()}, "| class t64", r["class_t64"], "| T5f", r["class_T5f"])
        print("   impl_ok", r["impl_check_ok"], "dD3 pp", {k: round(x, 3) for k, x in r["dD3_pp_derived"].items()}, "gap'", {k: round(x, 3) for k, x in r["gap_prime"].items()})
    return 0


if __name__ == "__main__":
    sys.exit(main())
