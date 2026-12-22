"""L5 T103: the budget table from the replay json (``tools/l5tw_t103_replay.py``) and the stored products (README addendum 1 section 7).  One-off arithmetic driver: every function it calls is tested in
``tools/tests/test_l5tw_t103_{def,budget}.py``; it reads json and the stored AeroDyn twin outputs, runs nothing else.

    scripts/aeroenv.sh python tools/l5tw_t103_table.py --replay logs/l5_twoway/t103/replay_n20.json --out logs/l5_twoway/t103/table_n20.json
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t103_budget as B  # noqa: E402
import l5tw_t103_def as K  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
RUNS = Path(os.environ.get("SCRATCH", "")) / "l5_twoway/t80"
T80 = REPO / "logs/l5_twoway/t80"
HUB = 3.97
B_RAD = np.radians(-4.0)
I_HAND = 0.021095341485048102  # stored: coupled run 11790528 minus the replay of its own mean field (T93 TERMS 2.1)
U_DEF = 0.2610  # stored: AeroDyn on OUR field minus q0 style 0R (T93 TERMS 2.1)


LINE = "ac"  # tangential coordinate of the application points of the C cells: "ac" = the shell's AC point (-x_AC) plus the handed sweep (addendum 2), "axis" = the handed sweep alone (pass 1), "deck" = AeroDyn's deck line


def strips_of(R: dict, state: str, mode: str, line: str | None = None, rb: dict | None = None) -> dict:
    """Strip data of one cell: loads, weights, handed positions and the angles of the axes (radians from the rotor plane).

    The p-system y of a strip's application point: ``line='ac'``: ``-x_AC`` (the reference AC point of the shell, ``centroid - ac_offset``; p y = -shell x, toward the trailing edge) plus the handed sweep (``0 + edge``; the BEM
    reference sweep ``st.sweep`` is 0 at every strip); ``'axis'``: the handed sweep alone (the first pass); ``'deck'``: AeroDyn's deck line plus the edge, resampled to the strips."""
    line = LINE if line is None else line
    ref, c = R["reference"], R["cells"][state][mode]
    h = c["handed"] if state == "flex" else {"r": ref["r"], "prebend": ref["prebend"], "sweep": ref["sweep"]}
    a_ref = np.asarray(ref["a_ref"], float)
    a_def = np.asarray(R["cells"][state]["follow"]["cone_used"], float) if state == "flex" else a_ref
    swp = np.asarray(h["sweep"], float)
    if line == "ac":
        swp = swp - (np.asarray(ref["centroid"], float) - np.asarray(ref["ac_offset"], float))[:, 0]
    elif line == "deck":
        g = rb["geometry"][state]
        swp = K.resample(np.asarray(g["z_span"], float), np.asarray(g["pos_p"], float)[:, 1], np.asarray(h["r"], float) - HUB)
    return {"np": np.asarray(c["Np"], float), "tp": np.asarray(c["Tp"], float), "mp": np.asarray(c["Mp"], float), "w": np.asarray(c["len"], float),
            "pos": B.positions_handed(h["r"], h["prebend"], swp, HUB, -4.0), "a_ref": a_ref, "a_def": a_def, "r": np.asarray(h["r"], float)}


def strip_level_at_reference(R: dict, state: str, mode: str, s_axis: float = 1.0) -> dict:
    """G-N0: the resultant about the rotor axis of the strip wrench at the REFERENCE application points (AC points), in the shell frame: ``(z' F_x - x' F_z) + M_y``, ``thrust = F_y``."""
    ref, c = R["reference"], R["cells"][state][mode]
    n0, span, tdir = (np.asarray(ref[k], float) for k in ("rotor_normal_dir", "span_dir", "rotor_tangential_dir"))
    a = np.asarray(ref["a_ref"], float) if (mode == "dead" or state == "rigid") else np.asarray(c["cone_used"], float)
    sgn = np.asarray(ref["moment_axis_sign"], float)
    w, np_, tp, mp = (np.asarray(c[k], float) for k in ("len", "Np", "Tp", "Mp"))
    ac = np.asarray(ref["centroid"], float) - np.asarray(ref["ac_offset"], float)
    nk = np.cos(a)[:, None] * n0[None, :] - np.sin(a)[:, None] * span[None, :]
    F = (np_ * w)[:, None] * nk + (tp * w)[:, None] * tdir[None, :]
    M = (mp * w * -sgn)[:, None] * span[None, :]
    zc, xc = ac[:, 2] + HUB, ac[:, 0]
    torque = float((zc * F[:, 0] - xc * F[:, 2]).sum() + M[:, 1].sum())
    return {"torque": torque, "thrust": float(F[:, 1].sum()), "moment_term": float(M[:, 1].sum())}


def d_of(flex: float, rigid: float) -> float:
    return 100.0 * (float(flex) / float(rigid) - 1.0)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--replay", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--stored", action="store_true", help="N20: compare with t80b.json and the AeroDyn twin of the stored field (N30 has none)")
    a = ap.parse_args(argv)
    R = json.load(open(a.replay))
    b80 = json.load(open(T80 / "t80b.json"))
    rb = json.load(open(T80 / "rebuild.json"))
    cells, ref = R["cells"], R["reference"]
    out: dict = {"config": R["config"] | {"replay": str(a.replay)}, "gates": {}, "cells": {}, "budget": {}}
    G = out["gates"]

    # ---- same BEM loads in both modes ---------------------------------------------------------------------------------------
    G["G-same"] = {s: float(max(np.abs(np.array(cells[s]["dead"][k]) - np.array(cells[s]["follow"][k])).max() for k in ("Np", "Tp", "Mp", "len"))) for s in cells}
    # ---- nodal D (N cells) ------------------------------------------------------------------------------------------------------
    N = {m: {"D": d_of(cells["flex"][m]["torque"], cells["rigid"][m]["torque"]), "D3": d_of(cells["flex"][m]["thrust"], cells["rigid"][m]["thrust"]),
             "D_X": d_of(cells["flex"][m]["torque_X"], cells["rigid"][m]["torque_X"]), "D3_X": d_of(cells["flex"][m]["thrust_X"], cells["rigid"][m]["thrust_X"])} for m in B_MODES}
    out["nodal"] = N
    out["lever_block_pp"] = {m: N[m]["D"] - N[m]["D_X"] for m in N}
    if a.stored:
        G["G-R"] = {"dead": B.gate(N["dead"]["D"], b80["ours"]["dead"]["mp"]["D1"], 1e-3, "abs"), "follow": B.gate(N["follow"]["D"], b80["ours"]["follow"]["mp"]["D1"], 1e-3, "abs"),
                    "dead_D3": B.gate(N["dead"]["D3"], b80["ours"]["dead"]["mp"]["D3"], 1e-3, "abs"), "follow_D3": B.gate(N["follow"]["D3"], b80["ours"]["follow"]["mp"]["D3"], 1e-3, "abs")}
    # ---- G-N0: nodal at X equals the strip wrench at the reference application points -------------------------------------------------
    G["G-N0"] = {f"{s}/{m}": {"torque": B.gate(strip_level_at_reference(R, s, m)["torque"], cells[s][m]["torque_X"], 1e-3, "rel"), "thrust": B.gate(strip_level_at_reference(R, s, m)["thrust"], cells[s][m]["thrust_X"], 1e-3, "rel")} for s in cells for m in B_MODES}
    # ---- the sign of Mp and G-M0 -------------------------------------------------------------------------------------------------
    sd = {(s, m): strips_of(R, s, m) for s in cells for m in B_MODES}

    def mom_term(s, sign):
        d = sd[(s, "dead")]
        th = B_RAD + d["a_ref"]
        return B.cell(d, th, np.full(len(th), B_RAD), sign)["torque_full"] - B.cell(d, th, np.full(len(th), B_RAD), sign, mp_on=False)["torque_full"]

    if a.stored:
        rig_stored = (b80["values"]["dead"]["mp"]["rigid"]["torque"] - b80["values"]["dead"]["no_mp"]["rigid"]["torque"]) / 3.0
        flx_stored = (b80["values"]["dead"]["mp"]["flex"]["torque"] - b80["values"]["dead"]["no_mp"]["flex"]["torque"]) / 3.0
        s_m = 1.0 if abs(mom_term("rigid", 1.0) - rig_stored) <= abs(mom_term("rigid", -1.0) - rig_stored) else -1.0
        G["G-M0"] = {"s_m": s_m, "rigid": B.gate(mom_term("rigid", s_m), rig_stored, 0.01, "rel"), "flex_dead": B.gate(mom_term("flex", s_m), flx_stored, 0.03, "rel")}
    else:
        s_m = 1.0  # N30: the sign of Mp fixed at the N20 value (+1, G-M0 of the N20 table)

    # ---- the C family on ours (B: own strips and CCBlade weights) ----------------------------------------------------------------
    def thetas(s, which):
        d = sd[(s, "dead")]
        a_def = sd[(s, "follow")]["a_def"]
        n = len(d["a_ref"])
        return {"dead": B_RAD + d["a_ref"], "follow": B_RAD + a_def, "axis_b": np.full(n, B_RAD), "axis_kappa": B_RAD + a_def}[which]

    def cvals(dir_, axis_):
        r = {s: B.cell(sd[(s, "dead")], thetas(s, dir_), thetas(s, axis_), s_m) for s in ("flex", "rigid")}
        return {"D": d_of(r["flex"]["torque_full"], r["rigid"]["torque_full"]), "D3": d_of(r["flex"]["thrust"], r["rigid"]["thrust"]), "flex": r["flex"], "rigid": r["rigid"]}

    C = {"C0": cvals("dead", "axis_b"), "C1": cvals("follow", "axis_b"), "C2": cvals("follow", "axis_kappa"), "C0k": cvals("dead", "axis_kappa")}
    out["cells"] = {k: {"D": v["D"], "D3": v["D3"]} for k, v in C.items()}
    out["line_variants"] = {}
    for ln in ("axis", "deck"):
        sdv = {(s, m): strips_of(R, s, m, ln, rb) for s in cells for m in B_MODES}
        for nm, (di, ax) in {"C0": ("dead", "axis_b"), "C1": ("follow", "axis_b"), "C2": ("follow", "axis_kappa")}.items():
            qv = {s: B.cell(sdv[(s, "dead")], thetas(s, di), thetas(s, ax), s_m) for s in ("flex", "rigid")}
            out["line_variants"][f"{ln}/{nm}"] = d_of(qv["flex"]["torque_full"], qv["rigid"]["torque_full"])
    G["G-dir"] = B.gate(C["C1"]["D"] - C["C0"]["D"], N["follow"]["D"] - N["dead"]["D"], 0.15, "abs")

    # CCBlade's own integral (the diagnostic definition of T65): sum Tp L z_az, no radial-force term, no moment; positions z of the handed points
    ccq = {s: float((sd[(s, "dead")]["tp"] * sd[(s, "dead")]["w"] * sd[(s, "dead")]["pos"][:, 2]).sum()) for s in ("flex", "rigid")}
    out["ccblade_integral_D"] = d_of(ccq["flex"], ccq["rigid"])
    out["definition_offset_C2_minus_CCBlade_integral_pp"] = C["C2"]["D"] - out["ccblade_integral_D"]
    if a.stored:
        # ---- the C family on the AeroDyn node grid (A): ours' loads resampled -----------------------------------------------------------
        z_ad = {s: np.asarray(rb["geometry"][s]["z_span"], float) for s in ("flex", "rigid")}  # the two twins' node spans differ by the imposed axial shortening (pass 2 used the flexible one for both: a tool defect)
        geo = {s: np.asarray(rb["geometry"][s]["pos_p"], float) for s in ("flex", "rigid")}

        def c_grid(dir_, axis_):
            q = {}
            for s in ("flex", "rigid"):
                d = sd[(s, "dead")]
                z = d["r"] - HUB
                res = {k: K.resample(z, d[k], z_ad[s]) for k in ("np", "tp", "mp")}
                td = K.resample(z, thetas(s, dir_), z_ad[s])
                ta = K.resample(z, thetas(s, axis_), z_ad[s])
                f, m = K.p_loads(res["np"], res["tp"], res["mp"], td, ta, s_m)
                q[s] = K.definition_c(geo[s], f, m)
            return {"D": d_of(q["flex"]["torque_full"], q["rigid"]["torque_full"]), "D3": d_of(q["flex"]["thrust"], q["rigid"]["thrust"])}

        C3 = c_grid("follow", "axis_kappa")
        C["C3"] = C3
        out["cells"]["C3"] = C3
        G["G-grid"] = B.gate(C3["D"], C["C2"]["D"], 0.03, "abs")

        # ---- AeroDyn's own loads through definition C ------------------------------------------------------------------------------------
        ad = K.aerodyn_node_loads(RUNS)
        adq = {s: K.definition_c(ad[s]["pos"], ad[s]["f"], ad[s]["m"]) for s in ad}
        AD = {"D": d_of(adq["flex"]["torque_full"], adq["rigid"]["torque_full"]), "D3": d_of(adq["flex"]["thrust"], adq["rigid"]["thrust"]), "D_forces_only": d_of(adq["flex"]["torque_force"], adq["rigid"]["torque_force"])}
        out["aerodyn_C"] = AD
        ad_channel = b80["AeroDyn_same_field"]["D1_forces_moment"]
        G["G-AD"] = B.gate(AD["D"], rb["D_rebuilt_full"]["D2"], 0.01, "abs")
        G["G-AD_channel_vs_rebuilt"] = B.gate(AD["D"], ad_channel, 0.05, "abs")
        # G-D1: AeroDyn's node loads: Fz / Fx = -tan(theta), the tangential load has no radial component
        chk = {}
        for s in ad:
            kap = np.asarray(rb["cases"][s]["orientation_deg"]["Curve"], float)
            th = K.theta(-4.0, kap)
            fx, fz = ad[s]["f"][:, 0], ad[s]["f"][:, 2]
            chk[s] = float((np.abs(fz + fx * np.tan(th)) * 1.0).sum() / np.abs(fx).sum())
        G["G-D1"] = {"relative_residual_of_Fz_plus_Fx_tan_theta": chk, "limit": 2e-3, "pass": bool(max(chk.values()) <= 2e-3)}
        # G-AC: the shell's AC points against the BEM presweep line (reference); tangential shell coordinate x
        ac = np.asarray(ref["centroid"], float) - np.asarray(ref["ac_offset"], float)
        sw = np.asarray(ref["sweep"], float)
        zr = np.asarray(ref["r"], float) - HUB
        y_deck = K.resample(np.asarray(rb["geometry"]["rigid"]["z_span"], float), np.asarray(rb["geometry"]["rigid"]["pos_p"], float)[:, 1], zr)
        dmis = np.abs(y_deck + ac[:, 0])
        G["G-AC"] = {"max|x_AC - st.sweep| (the first-pass gate: BEM presweep line)": float(np.abs(ac[:, 0] - sw).max()), "st.sweep nonzero strips": int((np.abs(sw) > 1e-9).sum()),
                     "max|y_deck + x_AC| for r > 38 m": float(dmis[zr + HUB > 38.0].max()), "max|y_deck + x_AC| for r <= 38 m": float(dmis[zr + HUB <= 38.0].max()), "limit_m (addendum 2, r > 38 m)": 0.005}

        # ---- the budget -----------------------------------------------------------------------------------------------------------------
        cells_order = [("N0", N["dead"]["D"]), ("C0", C["C0"]["D"]), ("C1", C["C1"]["D"]), ("C2", C["C2"]["D"]), ("C3", C["C3"]["D"]), ("AD(C)", AD["D"])]
        t = B.telescope(cells_order)
        out["budget"]["telescope"] = t
        out["budget"]["interaction_direction_x_arm_pp"] = (N["follow"]["D"] - N["dead"]["D"]) - (C["C1"]["D"] - C["C0"]["D"])
        out["budget"]["arm_dead_pp(C0-N0)"] = C["C0"]["D"] - N["dead"]["D"]
        out["budget"]["arm_follow_pp(C1-N1)"] = C["C1"]["D"] - N["follow"]["D"]
        out["budget"]["interaction_direction_x_axis_pp"] = (C["C0k"]["D"] - C["C0"]["D"]) - (C["C2"]["D"] - C["C1"]["D"])
        out["budget"]["definition_terms_pp"] = float(sum(v for k, v in t["terms"][:4]))
        out["budget"]["aero_residual_pp(AD(C)-C3)"] = AD["D"] - C["C3"]["D"]
        out["budget"]["rebuild_miss_pp(channel-rebuilt)"] = ad_channel - AD["D"]
        out["budget"]["U_def_stored"] = U_DEF
        out["budget"]["I_hand_stored"] = I_HAND
        out["budget"]["g_nodal_replay_vs_q0"] = N["dead"]["D"] - (ad_channel - U_DEF)
        out["budget"]["g_nodal_run_vs_q0_stored"] = -0.4942430906819615
        out["budget"]["g_C_ours(C3) + I_hand - q0"] = C["C3"]["D"] + I_HAND - (ad_channel - U_DEF)
        out["budget"]["g_C_ours(C2) + I_hand - q0"] = C["C2"]["D"] + I_HAND - (ad_channel - U_DEF)
        out["budget"]["cancelling_pairs_in_the_C_budget"] = B.cancelling_pairs([("I-hand", I_HAND), ("aero", out["budget"]["aero_residual_pp(AD(C)-C3)"]), ("U-def", U_DEF)])
        out["budget"]["cancelling_pairs_in_the_nodal_budget"] = B.cancelling_pairs([(n, v) for n, v in t["terms"]] + [("I-hand", I_HAND), ("rebuild", out["budget"]["rebuild_miss_pp(channel-rebuilt)"]), ("U-def", U_DEF)])

    if a.stored:
        # AeroDyn's own loads on OUR grid (B): resampled to the strips, our positions (AC line) and our CCBlade weights
        adb = {}
        for s_ in ("flex", "rigid"):
            d = sd[(s_, "dead")]
            z = d["r"] - HUB
            f = np.column_stack([K.resample(ad[s_]["z"], ad[s_]["f"][:, i], z) for i in range(3)])
            m = np.column_stack([K.resample(ad[s_]["z"], ad[s_]["m"][:, i], z) for i in range(3)])
            adb[s_] = K.strip_resultants(d["pos"], f, m, d["w"])
        out["aerodyn_on_own_grid"] = {"D": d_of(adb["flex"]["torque_full"], adb["rigid"]["torque_full"]), "D3": d_of(adb["flex"]["thrust"], adb["rigid"]["thrust"])}
        out["budget"]["aero_residual_own_grid_pp(AD_B - C2)"] = out["aerodyn_on_own_grid"]["D"] - C["C2"]["D"]
        out["budget"]["aero_residual_AD_grid_pp(AD - C3)"] = AD["D"] - C["C3"]["D"]
        out["budget"]["g_C_own_grid = C2 + I_hand - q0"] = C["C2"]["D"] + I_HAND - (ad_channel - U_DEF)
        out["budget"]["g_C_AD_grid = C3 + I_hand - q0"] = C["C3"]["D"] + I_HAND - (ad_channel - U_DEF)
        out["budget"]["g_C_own_grid_via_AD_B = AD_B + (C2 - AD_B) ... (identity check)"] = out["aerodyn_on_own_grid"]["D"] + (C["C2"]["D"] - out["aerodyn_on_own_grid"]["D"]) + I_HAND - (ad_channel - U_DEF)
    else:
        q0 = -3.842088110032693  # stored: ours N20 run D1 -4.33630 minus the gap -0.49424 (T93 TERMS 2.1); the style-0R q0 of the closing table
        t = B.telescope([("N0", N["dead"]["D"]), ("C0", C["C0"]["D"]), ("C1", C["C1"]["D"]), ("C2", C["C2"]["D"])])
        out["budget"]["telescope_own_grid"] = t
        out["budget"]["g_nodal_replay_vs_q0"] = N["dead"]["D"] - q0
        out["budget"]["g_C_own_grid(C2) - q0 (I-hand of N30 not measured)"] = C["C2"]["D"] - q0
    # ---- root axial force (kN, one blade, along the root / coned span axis) ------------------------------------------------------------
    d = sd[("flex", "dead")]
    out["root_axial_kN"] = {"dead (a_ref)": 1e-3 * K.root_axial_force(d["np"], d["w"], d["a_ref"]), "follower (a_def)": 1e-3 * K.root_axial_force(d["np"], d["w"], sd[("flex", "follow")]["a_def"]),
                            "stored: dead (T57), follower static (T58), OpenFAST R0": [36.42, -80.38, -83.65]}
    # ---- moment shares (% of the torque) ---------------------------------------------------------------------------------------------
    sh = {}
    for s in ("rigid", "flex"):
        d = sd[(s, "dead")]
        for nm, di, ax in (("dead/axis_b", "dead", "axis_b"), ("follow/axis_kappa", "follow", "axis_kappa")):
            q1 = B.cell(d, thetas(s, di), thetas(s, ax), s_m)["torque_full"]
            q0 = B.cell(d, thetas(s, di), thetas(s, ax), s_m, mp_on=False)["torque_full"]
            sh[f"{s}/{nm}"] = 100.0 * (q1 / q0 - 1.0)
    out["moment_share_pct"] = sh
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: out[k] for k in ("gates", "cells", "budget", "nodal", "lever_block_pp", "aerodyn_C", "root_axial_kN", "moment_share_pct") if k in out}, indent=1))
    return 0


B_MODES = ("dead", "follow")

if __name__ == "__main__":
    raise SystemExit(main())
