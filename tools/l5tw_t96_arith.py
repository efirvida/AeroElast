"""L5 T96 stage 1 (one-off driver, stored json only, login node, seconds): what carries the LINEAR twist difference shell - BeamDyn(0R).

Reads: T92 terms.json / bd_R.json, T83 result.json, T84 bd_old.json / bd_style0.json (stored BeamDyn t64 lin runs of style 2 / 0), T14 run_n20 / run_n30 (state split of the shell and of the
style-2 BeamDyn under the T5f loads), the three 26-station K tables.  Pre-set: ``logs/l5_twoway/t96/README.md`` (sha256 in ``preset_sha256.txt``, checked here).
Nothing is run, nothing existing is edited.  Identities stop the driver with a non-zero exit.  Sign: shell - BeamDyn, nose-down negative, deg.

usage: scripts/aeroenv.sh python tools/l5tw_t96_arith.py [--out logs/l5_twoway/t96]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t14_core as K14  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
L5 = ROOT / "logs" / "l5_twoway"
R3 = ("0.6", "0.8", "0.95")
R6 = ("0.4", "0.5", "0.6", "0.7", "0.8", "0.95")
EPS = {"0.6": 0.0225, "0.8": 0.1288, "0.95": 0.2014}  # T93 W-row eps, carried (README section 1)
TABLES = {"s2": L5 / "t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat", "s0": L5 / "t84/IEA-15-240-RWT_BeamDyn_blade_sonata_style0.dat",
          "0R": L5 / "t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat"}


def jl(p: Path):
    return json.loads(p.read_text())


def cum(z, rate):
    z = np.asarray(z, float)
    return np.concatenate([[0.0], np.cumsum(0.5 * (rate[1:] + rate[:-1]) * np.diff(z))])


def at(z, y, x: str) -> float:
    return float(np.interp(K14.z_at(float(x)), np.asarray(z, float), np.asarray(y, float)))


def rescale(rec, z, rho_z):
    """BeamDyn state record (stored style 2) -> profile with the twist RATE multiplied by rho(z) (a derived prediction, tier D)."""
    zz = np.asarray(rec["z"], float)
    inc = np.asarray(rec["inc_twist_deg"], float)
    rate = np.gradient(inc, zz) * np.interp(zz, z, rho_z)
    return zz, cum(zz, rate)


def ratio(num, den):
    return np.where(np.abs(den) > 0, num / np.where(den == 0, 1.0, den), 1.0)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=L5 / "t96")
    a = ap.parse_args(argv)
    chk: dict[str, bool] = {}
    want = (a.out / "preset_sha256.txt").read_text().split()[0]
    if hashlib.sha256((a.out / "README.md").read_bytes()).hexdigest() != want:
        raise SystemExit("README.md does not match preset_sha256.txt")
    chk["preset_hash"] = True
    doc: dict = {}

    # ---- A. identity L = d + S on the 0R blade, t64 loads, N20 (stored) ---------------------------------------------------------------------------
    terms = jl(L5 / "t92/terms.json")["style0R"]
    bd_r = jl(L5 / "t92/bd_R.json")
    box = jl(L5 / "t83/result.json")["c1_c2_c3"]["station_values"]["n20"]["stored"]["box_skin"]
    A = {}
    for r in R3:
        slab, bdlin = terms[f"twist_{r}"]["shell"], terms[f"twist_{r}"]["BDlin"]
        L, S, dd = box[r] - bdlin, slab - bdlin, box[r] - slab
        A[r] = {"box": box[r], "slab": slab, "BDlin": bdlin, "L": L, "S": S, "d": dd, "eps": EPS[r],
                "opposite_signs_both_gt_eps": bool(dd * S < 0 and abs(dd) > EPS[r] and abs(S) > EPS[r])}
        chk[f"A_identity_{r}"] = abs(L - (dd + S)) < 1e-12 and abs(bdlin - bd_r["cases"]["t64_all_lin"]["stations"][r]["rdzr"]) < 1e-9
    for r, v in zip(R3, (0.2671, 0.3313, 0.2474), strict=True):
        chk[f"A_matches_T93_Ulin_{r}"] = abs(A[r]["L"] - v) < 5e-4
    doc["A_identity_0R_t64"] = A

    # ---- B. style-2 state tables of T14 (T5f loads), both meshes, both reads ------------------------------------------------------------------------
    B: dict = {}
    for N in (20, 30):
        t14 = jl(L5 / f"t14/run_n{N}.json")
        bd = {g: t14["bd"]["groups"][g]["inc"] for g in K14.GROUPS}
        nst = {g: t14["bd"]["group_variants"][f"no_shear_twist/{g}"]["inc"] for g in K14.GROUPS}
        full = t14["bd"]["variants"]["full"]["inc"]
        rows: dict = {}
        for read in ("slab", "prod"):
            sh = {g: t14["shell"]["groups"][g][read] for g in ("torque", "bend", "shear", "intro")}
            rows[read] = {}
            for r in R6:
                pair_sh, pair_bd, pair_bd0 = sh["bend"][r] + sh["shear"][r], bd["bend"][r] + bd["shear"][r], nst["bend"][r] + nst["shear"][r]
                rows[read][r] = {
                    "shell": {g: sh[g][r] for g in sh}, "bd": {g: bd[g][r] for g in bd}, "bd_c": bd["shear"][r] - nst["shear"][r], "bd_rest_shear": nst["shear"][r],
                    "gap_torque": sh["torque"][r] - bd["torque"][r], "gap_bend": sh["bend"][r] - bd["bend"][r], "gap_shear": sh["shear"][r] - bd["shear"][r],
                    "gap_pair": pair_sh - pair_bd, "pair_shell": pair_sh, "pair_bd": pair_bd, "pair_bd_no_K16K26": pair_bd0,
                    "valid_state_split": bool(max(abs(sh["bend"][r]), abs(sh["shear"][r])) < 3.0),
                    "f_cumulative": (pair_sh - pair_bd0) / (pair_bd - pair_bd0), "bd_closure": full[r] - sum(bd[g][r] for g in bd)}
        loc = {}
        for r0, r1 in zip(R6[:3], R6[1:4], strict=True):
            s0, s1 = rows["slab"][r0], rows["slab"][r1]
            den = (s1["pair_bd"] - s0["pair_bd"]) - (s1["pair_bd_no_K16K26"] - s0["pair_bd_no_K16K26"])
            loc[f"{r0}-{r1}"] = {"f_local": ((s1["pair_shell"] - s0["pair_shell"]) - (s1["pair_bd_no_K16K26"] - s0["pair_bd_no_K16K26"])) / den, "bd_c_incr": s1["bd_c"] - s0["bd_c"]}
        rows["f_local_slab"] = loc
        B[f"N{N}"] = rows
    doc["B_style2_states_T14"] = B

    # ---- C. torsion and offsets of the three tables --------------------------------------------------------------------------------------------------
    C = {}
    for k, p in TABLES.items():
        _h, eta, K, _m = K14.parse_blade(p.read_text())
        Cm = np.array([np.linalg.inv(x) for x in K])
        C[k] = {"eta": eta, "gj_eff": 1.0 / Cm[:, 5, 5], "k66": K[:, 5, 5], "c61": Cm[:, 5, 0], "c62": Cm[:, 5, 1], "ei_flap": K[:, 3, 3],
                "e16": K[:, 0, 5] / K[:, 0, 0], "e26": K[:, 1, 5] / K[:, 1, 1]}
    t14 = jl(L5 / "t14/run_n20.json")
    gj_sh, z26, fac = (np.array(t14["gj"][k]) for k in ("gj_shell", "z", "factor"))
    chk["C_same_26_stations"] = bool(np.allclose(z26, C["s2"]["eta"] * 117.0) and np.allclose(z26, C["0R"]["eta"] * 117.0))
    chk["C_shell_gj_over_k66_s2_is_factor"] = bool(np.allclose(gj_sh / C["s2"]["k66"], fac, rtol=1e-6))
    doc["C_torsion"] = {"z": z26.tolist(), "eta": C["0R"]["eta"].tolist(), "gj_shell": gj_sh.tolist(), "gj_eff_s2": C["s2"]["gj_eff"].tolist(), "gj_eff_0R": C["0R"]["gj_eff"].tolist(),
                        "shell_over_gjeff_0R": (gj_sh / C["0R"]["gj_eff"]).tolist(), "shell_over_gjeff_s2": (gj_sh / C["s2"]["gj_eff"]).tolist(),
                        "gjeff_0R_over_s2": (C["0R"]["gj_eff"] / C["s2"]["gj_eff"]).tolist(), "e16": {k: C[k]["e16"].tolist() for k in C}, "e26": {k: C[k]["e26"].tolist() for k in C},
                        "c61_0R_over_s2": ratio(C["0R"]["c61"], C["s2"]["c61"]).tolist(), "c62_0R_over_s2": ratio(C["0R"]["c62"], C["s2"]["c62"]).tolist()}

    # ---- D. DERIVED prediction of the BeamDyn 0R states (T5f loads): the stored style-2 rate profiles x the 0R / style-2 compliance ratios --------------------
    st2 = t14["bd"]
    D: dict = {}
    for tag, rc in (("c_by_C61", ratio(C["0R"]["c61"], C["s2"]["c61"])), ("c_by_C62", ratio(C["0R"]["c62"], C["s2"]["c62"]))):
        zt, tq = rescale(st2["groups"]["torque"], z26, ratio(C["s2"]["gj_eff"], C["0R"]["gj_eff"]))
        zb, bn = rescale(st2["groups"]["bend"], z26, ratio(C["s2"]["ei_flap"], C["0R"]["ei_flap"]))
        zs = np.asarray(st2["groups"]["shear"]["z"], float)
        inc_rest = np.asarray(st2["group_variants"]["no_shear_twist/shear"]["inc_twist_deg"], float)  # K16 = K26 = 0: kept unchanged
        c_prof = cum(zs, np.gradient(np.asarray(st2["groups"]["shear"]["inc_twist_deg"], float) - inc_rest, zs) * np.interp(zs, z26, rc))
        out = {}
        for r in R6:
            c_s2 = st2["groups"]["shear"]["inc"][r] - st2["group_variants"]["no_shear_twist/shear"]["inc"][r]
            out[r] = {"torque": at(zt, tq, r), "bend": at(zb, bn, r), "c": at(zs, c_prof, r), "rest_shear": st2["group_variants"]["no_shear_twist/shear"]["inc"][r]}
            out[r]["shear"] = out[r]["c"] + out[r]["rest_shear"]
            out[r]["sum_states"] = out[r]["torque"] + out[r]["bend"] + out[r]["shear"]
            out[r]["delta_vs_s2_sum"] = out[r]["sum_states"] - sum(st2["groups"][g]["inc"][r] for g in K14.GROUPS)
            out[r]["delta_c_vs_s2"] = out[r]["c"] - c_s2
        D[tag] = out
    doc["D_predicted_BD0R_T5f"] = D
    stored = {}
    for r in R3:
        s = {k: jl(p)["cases"]["t64_all_lin"]["stations"][r]["rdzr"] for k, p in (("s2", L5 / "t84/bd_old.json"), ("s0", L5 / "t84/bd_style0.json"), ("0R", L5 / "t92/bd_R.json"))}
        s["0R_minus_s2_t64_stored"] = s["0R"] - s["s2"]
        s["0R_minus_s2_predicted_T5f"] = {t: D[t][r]["delta_vs_s2_sum"] for t in D}
        stored[r] = s
    doc["D_stored_check_sum_t64"] = stored
    doc["D_base_preload"] = {"0R_bd_R_base": bd_r["base"], "s2_T14": {r: st2["groups"]["torque"]["base"][r] for r in R6}}

    # ---- E. the load-set step on the shell (stored totals): T5f -> t64 --------------------------------------------------------------------------------
    sh_t5f = {r: t14["shell"]["base"]["slab"][r] + sum(t14["shell"]["groups"][g]["slab"][r] for g in ("torque", "bend", "shear", "intro")) for r in R3}
    doc["E_shell_slab_total_t5f_vs_t64"] = {r: {"T5f_N20": sh_t5f[r], "t64_N20": A[r]["slab"], "t64_minus_T5f": A[r]["slab"] - sh_t5f[r]} for r in R3}

    doc["checks"] = chk
    (a.out / "stage1.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    print("checks:", {k: bool(v) for k, v in chk.items()})
    bad = [k for k, v in chk.items() if not v]
    if bad:
        print("FAILED:", bad)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
