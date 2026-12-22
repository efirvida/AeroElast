"""L5 T102 stage 3 one-off reader (README, addendum 1): turns the BeamDyn products of ``tools/l5tw_t102_bd.py`` and the stored T100 / T96 / T98 products into the numbers of RESULT.md.

Reports and arithmetic only (the pure helpers it uses are tested in ``tools/tests/test_l5tw_t102_bd.py``); reads ``logs/l5_twoway/t102/bd_<geometry>_<rpm>.json``, ``states_*.json``, the
stored T100 ``result.json`` and ``blade_{K,Keff}3.json`` (the loaded rings' axes and the shell's zeros), T96 ``bd_r0_t5f.json`` / ``bd_r0_t64.json``, T98 ``bd_r0{,nok}_tip.json``.
Login node, seconds: ``scripts/aeroenv.sh python tools/l5tw_t102_report.py``.  Segment 0.5 - 0.6 r/R, 0.0364 deg per 0.01 m at 0.6 R (T100).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t102_bd as B  # noqa: E402

T102 = REPO / "logs/l5_twoway/t102"
T100 = REPO / "logs/l5_twoway/t100"
T96 = REPO / "logs/l5_twoway/t96"
T98 = REPO / "logs/l5_twoway/t98"
POS = (-0.30, -0.20, -0.10, 0.0, 0.10, 0.20)
FORCE = 1.0e4
K_DEG = 3.64
SEG = ("0.5", "0.6")
ZL = (72, 78, 85, 100)
UNTWISTED = {"c_hat": (-1.0, 0.0, 0.0), "h_hat": (0.0, 1.0, 0.0)}


def jl(p) -> dict:
    return json.loads(Path(p).read_text())


def axes(geo: str, zl: int, stored: dict) -> tuple:
    if geo in ("untwisted", "both"):
        return UNTWISTED["c_hat"], UNTWISTED["h_hat"]
    rec = stored["sweeps"][f"zL{zl}"]
    return rec["c_hat"], rec["h_hat"]


def p0_table(doc: dict, geo: str, stored: dict) -> dict:
    """``{var: {scale: {zL: p0 dict}}}`` for one product."""
    out: dict = {}
    for var, v in doc["tip"].items():
        out[var] = {}
        for zk, rec in v["z"].items():
            zl = int(zk[2:])
            c_hat, h_hat = axes(geo, zl, stored)
            for sk, per in rec.items():
                if not sk.startswith("s"):
                    continue
                ua = {n: per[n]["inc"][SEG[0]] for n in B.UNIT_LOADS}
                ub = {n: per[n]["inc"][SEG[1]] for n in B.UNIT_LOADS}
                out[var].setdefault(sk, {})[zl] = B.p0_from_units(ua, ub, FORCE, c_hat, h_hat, POS)
    return out


def main() -> int:
    stored = jl(T100 / "blade_K3.json")
    res100 = jl(T100 / "result.json")
    docs = {}
    for geo in ("real", "straight", "untwisted", "both", "nocone"):
        for rpm in ("7.56", "0"):
            p = T102 / f"bd_{geo}_{rpm}.json"
            if p.exists():
                docs[(geo, rpm)] = jl(p)
    tab = {k: p0_table(d, k[0], stored) for k, d in docs.items()}
    out: dict = {"p0": {f"{g}_{r}": {var: {sk: {str(z): v for z, v in zz.items()} for sk, zz in sc.items()} for var, sc in t.items()} for (g, r), t in tab.items()}}

    # ---- controls ------------------------------------------------------------------------------------------------------
    s98, n98 = jl(T98 / "bd_r0_tip.json"), jl(T98 / "bd_r0nok_tip.json")
    d = docs[("real", "7.56")]
    m = 0.0
    for var, st in (("full", s98), ("noK", n98)):
        for ld in B.UNIT_LOADS:
            a, b = d["tip"][var]["z"]["zL100"]["s1"][ld]["inc"], st["bd"]["tip"][ld]["inc"]
            m = max(m, max(abs(a[k] - b[k]) for k in a))
    out["controls"] = {"C1_tip_real_rot_s1_zL100_vs_T98_stored_max_abs_deg": m}
    sr, st5 = jl(T102 / "states_rot_t5f.json"), jl(T96 / "bd_r0_t5f.json")
    m2 = 0.0
    for g in st5["bd"]["groups"]:
        m2 = max(m2, max(abs(sr["bd"]["groups"][g]["inc"][k] - st5["bd"]["groups"][g]["inc"][k]) for k in st5["bd"]["groups"][g]["inc"]))
    for v in st5["bd"]["variants"]:
        m2 = max(m2, max(abs(sr["bd"]["variants"][v]["inc"][k] - st5["bd"]["variants"][v]["inc"][k]) for k in st5["bd"]["variants"][v]["inc"]))
    out["controls"]["C2_states_rot_t5f_vs_T96_stored_max_abs_deg"] = m2

    # ---- the zeros -------------------------------------------------------------------------------------------------------
    def z(geo, rpm, var, sc, zl):
        return tab[(geo, rpm)][var][sc][zl]["p0"]

    c_table = {"T99_weights": res100["blade"]["K"]["sweeps"]["zL100"]["reads"]["skin"]["segments"]["0.5-0.6"]["c_0R_table_T99"], "K66_weights": jl(T102 / "arith.json")["A1"]["c_table_GJ_weighted_this_tool"]}
    out["c_table"] = c_table
    rows = {}
    for geo, rpm in tab:
        for sc in ("s1", "s0.1"):
            rows[f"{geo}_{rpm}_{sc}"] = {"full": {str(zl): z(geo, rpm, "full", sc, zl) for zl in ZL}, "noK": {str(zl): z(geo, rpm, "noK", sc, zl) for zl in ZL}}
    out["p0_summary"] = rows

    def shell_p0(op):
        rr = res100["blade"][op]["lever"]["skin"]["0.5-0.6"]["rows"]
        return {int(round(r["z_L"])): r["p0"] for r in rr}, {int(round(r["z_L"])): r["lever"] for r in rr}

    pK, lever = shell_p0("K")
    pE, _ = shell_p0("Keff")
    out["shell_p0"] = {"K": pK, "Keff": pE, "lever": lever}
    # P2 preload shift (BeamDyn) and the shell's
    pre = {}
    for sc in ("s1", "s0.1"):
        pre[sc] = {str(zl): {"bd": z("real", "7.56", "full", sc, zl) - z("real", "0", "full", sc, zl), "bd_noK": z("real", "7.56", "noK", sc, zl) - z("real", "0", "noK", sc, zl), "shell": pE[zl] - pK[zl]} for zl in ZL}
    out["preload_shift"] = pre
    # P1 lever dependence of BeamDyn static
    p1 = {}
    for sc in ("s1", "s0.1"):
        vals = np.array([z("real", "0", "full", sc, zl) for zl in ZL])
        lev = np.array([lever[zl] for zl in ZL])
        slope, icpt = np.polyfit(lev, vals, 1)
        p1[sc] = {"p0_by_zL": dict(zip(map(str, ZL), vals.tolist(), strict=True)), "slope_m_per_m": float(slope), "intercept_lever0": float(icpt)}
    out["P1_static_lever_dependence"] = p1
    # P3 baselines, P4 geometry
    out["P3_baseline_noK"] = {f"{g}_{r}_{sc}": {str(zl): z(g, r, "noK", sc, zl) for zl in ZL} for (g, r) in tab for sc in ("s1", "s0.1")}
    p4 = {}
    for geo in ("straight", "untwisted", "both", "nocone"):
        for rpm in ("7.56", "0"):
            if (geo, rpm) in tab:
                p4[f"{geo}_{rpm}"] = {str(zl): z(geo, rpm, "full", "s0.1", zl) - z("real", rpm, "full", "s0.1", zl) for zl in ZL}
    out["P4_geometry_full_minus_real_s0.1"] = p4

    # ---- the corrected budget on raw zeros --------------------------------------------------------------------------------
    bud = {}
    for zl in ZL:
        bd_rot, bd_stat = z("real", "7.56", "full", "s0.1", zl), z("real", "0", "full", "s0.1", zl)
        bud[str(zl)] = {"lever": lever[zl], "D_total_shellKeff_minus_BDrot": pE[zl] - bd_rot, "D_K_shellK_minus_BDstatic": pK[zl] - bd_stat,
                        "preload_shell": pE[zl] - pK[zl], "preload_BD": bd_rot - bd_stat, "preload_shell_minus_BD": (pE[zl] - pK[zl]) - (bd_rot - bd_stat)}
    out["budget_raw"] = bud
    # lever-0 extrapolation of the K-only difference (D_K) with two lever sets
    lev = np.array([lever[zl] for zl in ZL])
    dk = np.array([bud[str(zl)]["D_K_shellK_minus_BDstatic"] for zl in ZL])
    near, t100set = slice(0, 3), slice(1, 4)
    out["D_K_lever_fits"] = {"near_levers_72_78_85": dict(zip(("slope", "intercept"), map(float, np.polyfit(lev[near], dk[near], 1)), strict=True)),
                             "T100_levers_78_85_100": dict(zip(("slope", "intercept"), map(float, np.polyfit(lev[t100set], dk[t100set], 1)), strict=True)),
                             "all_four": dict(zip(("slope", "intercept"), map(float, np.polyfit(lev, dk, 1)), strict=True))}
    dkb = np.array([bud[str(zl)]["D_total_shellKeff_minus_BDrot"] for zl in ZL])
    out["D_total_by_zL_deg"] = {str(zl): K_DEG * bud[str(zl)]["D_total_shellKeff_minus_BDrot"] for zl in ZL}
    out["D_total_lever_fits"] = {"near": dict(zip(("slope", "intercept"), map(float, np.polyfit(lev[near], dkb[near], 1)), strict=True)),
                                 "T100_set": dict(zip(("slope", "intercept"), map(float, np.polyfit(lev[t100set], dkb[t100set], 1)), strict=True))}

    # ---- the states ------------------------------------------------------------------------------------------------------------
    s_static5, s_static64 = jl(T102 / "states_static_t5f.json"), jl(T102 / "states_static_t64.json")
    s_rot5, s_rot64 = jl(T96 / "bd_r0_t5f.json"), jl(T96 / "bd_r0_t64.json")
    st = {}
    for tag, rot, stat in (("t5f", s_rot5, s_static5), ("t64", s_rot64, s_static64)):
        rec = {"variants": {}, "groups": {}}
        for v in rot["bd"]["variants"]:
            rec["variants"][v] = {k: {"rot": rot["bd"]["variants"][v]["inc"][k], "static": stat["bd"]["variants"][v]["inc"][k], "rot_minus_static": rot["bd"]["variants"][v]["inc"][k] - stat["bd"]["variants"][v]["inc"][k]} for k in ("0.4", "0.5", "0.6", "0.7", "0.8", "0.95")}
        for g in rot["bd"]["groups"]:
            rec["groups"][g] = {k: {"rot": rot["bd"]["groups"][g]["inc"][k], "static": stat["bd"]["groups"][g]["inc"][k], "rot_minus_static": rot["bd"]["groups"][g]["inc"][k] - stat["bd"]["groups"][g]["inc"][k]} for k in ("0.4", "0.5", "0.6", "0.7", "0.8", "0.95")}
        rec["base_rot_minus_static_full"] = {k: rot["bd"]["variants"]["full"]["base"][k] - stat["bd"]["variants"]["full"]["base"][k] for k in ("0.4", "0.5", "0.6", "0.7", "0.8", "0.95")}
        rec["total_rot_minus_static_full"] = {k: rot["bd"]["variants"]["full"]["total"][k] - stat["bd"]["variants"]["full"]["total"][k] for k in ("0.4", "0.5", "0.6", "0.7", "0.8", "0.95")}
        st[tag] = rec
    out["states"] = st
    # S with the static BeamDyn: shell N20 states of T14 (T5f) against the static BeamDyn states
    t14 = jl(REPO / "logs/l5_twoway/t14/run_n20.json")
    sh = {}
    for g, v in t14["shell"]["groups"].items():
        if g in st["t5f"]["groups"]:
            sh[g] = {"shell_slab_0.6": v["slab"]["0.6"], "BD_rot": st["t5f"]["groups"][g]["0.6"]["rot"], "BD_static": st["t5f"]["groups"][g]["0.6"]["static"]}
            sh[g]["S_rot"] = sh[g]["shell_slab_0.6"] - sh[g]["BD_rot"]
            sh[g]["S_static"] = sh[g]["shell_slab_0.6"] - sh[g]["BD_static"]
    out["S_by_state_0.6R_T5f"] = sh

    # ---- post hoc (not pre-set): the effective lever of the production shear force and the consistency with the tip-force lever law ----------------------
    try:
        import l5_oneway_bd_parity as bp
        import l5tw_t5d_core as C5
        import twist_p1 as tp

        kp = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())
        mz = np.load(REPO / "logs/l5_twoway/t64/long/means.npz")
        Xb = C5.to_blade_frame_points(mz["X"], -4.0, (0.0, 0.0, -3.97))
        fb = C5.to_blade_frame_vectors(mz["F"], -4.0)
        _rows, F_all, _M_all, z_all = bp.bin_rows(Xb, fb, kp[:, :3])
        fh = F_all[:, 1]
        lev = {}
        for tag, zs in (("0.45R", 0.45 * 120.97 - 3.97), ("0.55R", 0.55 * 120.97 - 3.97), ("0.65R", 0.65 * 120.97 - 3.97)):
            m = z_all > zs
            lev[tag] = {"z_s": float(zs), "effective_lever_m": float(np.sum(fh[m] * (z_all[m] - zs)) / np.sum(fh[m])), "shear_force_N": float(np.sum(fh[m]))}
        out["production_effective_lever"] = lev
        fit = out["D_total_lever_fits"]
        l55 = lev["0.55R"]["effective_lever_m"]
        out["production_D_total_from_tip_force_lever_law_m"] = {"near": fit["near"]["intercept"] + fit["near"]["slope"] * l55, "T100_set": fit["T100_set"]["intercept"] + fit["T100_set"]["slope"] * l55, "effective_lever_m": l55}
    except (OSError, KeyError, ImportError) as exc:
        out["production_effective_lever"] = {"missing": str(exc)}
    (T102 / "report.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: out[k] for k in ("controls", "c_table", "P1_static_lever_dependence", "preload_shift", "P4_geometry_full_minus_real_s0.1", "budget_raw", "D_K_lever_fits", "D_total_lever_fits")}, indent=1))
    for tag in ("t5f", "t64"):
        print(tag, "full total rot - static:", {k: round(v, 4) for k, v in st[tag]["total_rot_minus_static_full"].items()})
        print(tag, "base rot - static:", {k: round(v, 4) for k, v in st[tag]["base_rot_minus_static_full"].items()})
        for g, v in st[tag]["groups"].items():
            print(tag, g, "0.6R rot - static:", round(v["0.6"]["rot_minus_static"], 4), "rot", round(v["0.6"]["rot"], 4), "static", round(v["0.6"]["static"], 4))
        for v, rec in st[tag]["variants"].items():
            print(tag, "variant", v, "0.6R inc rot - static:", round(rec["0.6"]["rot_minus_static"], 4))
    print("S by state (0.6R, T5f):", json.dumps({g: {k: round(x, 4) for k, x in v.items()} for g, v in sh.items()}))
    print("production lever:", json.dumps(out.get("production_effective_lever")), json.dumps(out.get("production_D_total_from_tip_force_lever_law_m")))
    print("P3 baseline noK:", json.dumps({k: {z_: round(x, 4) for z_, x in v.items()} for k, v in out["P3_baseline_noK"].items() if k.endswith("7.56_s1") or k.endswith("7.56_s0.1") or "_0_" in k}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
