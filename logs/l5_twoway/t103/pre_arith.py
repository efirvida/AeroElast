"""T103 pre-set arithmetic (README_addendum1.md section 6): predictions of every difference of README section 2 from STORED products only.

Reads: the coupled run's strip loads of the last revolution (`bem_fsi_results/*/bem_sectional.csv`, run 11790528; the rigid strip loads are the run's FIRST window, t = 0.01 s, displacement ~ 0 -- an
approximation, declared), `t80b_replay.json` (`Mp_mean_*`, the stored replay values), `t80/rebuild.json` (AeroDyn twin geometry, cant `Curve`, lengths), `t80/field.json`, `t65/measure.json` (shortening).
Writes `pre_arith.json` and prints a table.  No replay, no job, no OpenFAST run.  One-off driver (tests of the functions it calls: tools/tests/test_l5tw_t103_def.py).
"""

import json
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t103_def as K  # noqa: E402

RUN = Path(os.environ["SCRATCH"]) / "l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528/bem_fsi_results"
OUT = REPO / "logs/l5_twoway/t103"
HUB = 3.97
T_REV = 60.0 / 7.56
PRECONE = -4.0


def window_mean():
    dirs = []
    for p in RUN.iterdir():
        try:
            t = float(p.name)
        except ValueError:
            continue
        if t > 60.0 - T_REV + 1e-9 and (p / "bem_sectional.csv").exists():
            dirs.append(p)
    acc = None
    for p in dirs:
        a = np.loadtxt(p / "bem_sectional.csv", delimiter=",", skiprows=1)
        acc = a if acc is None else acc + a
    return acc / len(dirs), len(dirs)


def main():
    rb = json.load(open(REPO / "logs/l5_twoway/t80/rebuild.json"))
    b80 = json.load(open(REPO / "logs/l5_twoway/t80/t80b.json"))
    rep = json.load(open(REPO / "logs/l5_twoway/t80/t80b_replay.json"))
    flex_csv, nwin = window_mean()
    rig_csv = np.loadtxt(RUN / "0.01/bem_sectional.csv", delimiter=",", skiprows=1)
    cols = ["r", "dr", "chord", "twist", "Np", "Tp", "alpha", "cl", "cd", "cn", "ct", "a", "ap", "W", "Re", "cm", "Mp"]
    ci = {c: i for i, c in enumerate(cols)}
    z_s = flex_csv[:, ci["r"]] - HUB
    # AeroDyn node grid and geometry (stored)
    geo = {c: np.asarray(rb["geometry"][c]["pos_p"], float) for c in ("flex", "rigid")}
    z_ad = np.asarray(rb["geometry"]["flex"]["z_span"], float)
    kap = {c: np.asarray(rb["cases"][c]["orientation_deg"]["Curve"], float) for c in ("flex", "rigid")}
    th = {c: K.theta(PRECONE, kap[c]) for c in kap}
    th_b = np.radians(np.full(len(z_ad), PRECONE))
    mp_rig_strip = np.asarray(rep["extra"]["Mp_mean_rigid"], float)
    mp_flex_strip = np.asarray(rep["extra"]["Mp_mean_flex_dead"], float)

    def loads(state):
        src = flex_csv if state == "flex" else rig_csv
        mp = mp_flex_strip if state == "flex" else mp_rig_strip
        return (K.resample(z_s, src[:, ci["Np"]], z_ad), K.resample(z_s, src[:, ci["Tp"]], z_ad), K.resample(z_s, mp, z_ad))

    ld = {s: loads(s) for s in ("flex", "rigid")}
    L = {c: K.element_lengths(geo[c]) for c in geo}

    def q(state, tdir, tax, s_m=1.0, weights=None, mp_on=True):
        np_, tp, mp = ld[state]
        f, m = K.p_loads(np_, tp, mp if mp_on else np.zeros_like(mp), tdir, tax, s_m)
        return K.definition_c(geo[state], f, m, L=weights)

    out = {"config": {"n_windows_flex": nwin, "rigid_loads": "first window t=0.01 s (approximation)", "grid": "AeroDyn node grid (50), ours' strip loads PCHIP-ed to it", "precone_deg": PRECONE}}
    # G-M0: sign of Mp: ours' stored rigid moment term (rotor, 3 blades) = +57491.4 N m (t80b.json values mp - no_mp, rigid)
    stored_rig_mom = b80["values"]["dead"]["mp"]["rigid"]["torque"] - b80["values"]["dead"]["no_mp"]["rigid"]["torque"]
    cand = {s: 3.0 * (q("rigid", th_b, th_b, s)["torque_full"] - q("rigid", th_b, th_b, s, mp_on=False)["torque_full"]) for s in (+1.0, -1.0)}
    s_m = min(cand, key=lambda s: abs(cand[s] - stored_rig_mom))
    out["G_M0"] = {"stored_rigid_moment_term_Nm": stored_rig_mom, "formula_Nm": cand, "chosen_s_m": s_m, "rel_err": cand[s_m] / stored_rig_mom - 1.0}

    # ---- anchors: the stored nodal replay N0 (dead, Mp on, X + U), per blade ----------------------------------------------------
    qf0 = b80["values"]["dead"]["mp"]["flex"]["torque"] / 3.0
    qr0 = b80["values"]["dead"]["mp"]["rigid"]["torque"] / 3.0
    d0 = 100.0 * (qf0 / qr0 - 1.0)
    out["anchor_N0"] = {"Q_flex_blade": qf0, "Q_rigid_blade": qr0, "D2": d0, "stored_D1": b80["ours"]["dead"]["mp"]["D1"]}

    def step(dq_flex, dq_rigid=0.0, base=(qf0, qr0)):
        """D after adding ``dq_*`` (N m per blade) to the flexible / rigid torques, minus D before (pp)."""
        return 100.0 * ((base[0] + dq_flex) / (base[1] + dq_rigid) - 1.0) - 100.0 * (base[0] / base[1] - 1.0)

    def qc(state, tdir, tax, mp_on=True, weights=None):
        np_, tp, mp = ld[state]
        f, m = K.p_loads(np_, tp, mp if mp_on else np.zeros_like(mp), tdir, tax, s_m)
        return K.definition_c(geo[state], f, m, L=weights)["torque_full"]

    # flex-state increments from ours' flex loads; the rigid-state increment only from the moment (Mp_mean_rigid stored), Np / Tp rigid are not needed
    d_flex_dir = qc("flex", th["flex"], th_b) - qc("flex", th["rigid"], th_b)
    d_flex_axis_follow = qc("flex", th["flex"], th["flex"]) - qc("flex", th["flex"], th_b)
    d_rig_axis = qc("rigid", th["rigid"], th["rigid"]) - qc("rigid", th["rigid"], th_b)  # rigid Np / Tp cancel in the difference: only Mp moves with the axis
    out["increments_Nm_per_blade"] = {"flex direction (dead -> follow)": d_flex_dir, "flex axis (b -> kappa)": d_flex_axis_follow, "rigid axis (b -> kappa)": d_rig_axis}
    p = {}
    p["direction (dead -> follow), axis b"] = step(d_flex_dir)
    p["stored dead -> follow, nodal replay (T80b)"] = b80["ours"]["follow"]["mp"]["D1"] - b80["ours"]["dead"]["mp"]["D1"]
    p["moment axis (b -> kappa), follower, flex AND rigid"] = step(d_flex_dir + d_flex_axis_follow, d_rig_axis) - step(d_flex_dir)
    p["moment axis (b -> kappa), dead, flex AND rigid"] = step(qc("flex", th["rigid"], th["flex"]) - qc("flex", th["rigid"], th_b), d_rig_axis)
    p["moment axis (b -> kappa), follower, flex only (rigid axis left at b)"] = step(d_flex_dir + d_flex_axis_follow) - step(d_flex_dir)
    wq = qc("flex", th["flex"], th["flex"], weights=L["rigid"]) - qc("flex", th["flex"], th["flex"])
    p["weights: flex path lengths -> reference lengths (follower, axis kappa)"] = step(wq)
    p["arm: shortening, stored dead lever (T65 / T68, L176 e, D2)"] = -0.4025
    p["arm: shortening part of it (T65 T3a)"] = -0.361
    out["predicted_pp"] = p
    sh = {}
    for ax, a_ in (("b", th_b), ("kappa", th["rigid"])):
        dm = qc("rigid", th["rigid"], a_) - qc("rigid", th["rigid"], a_, mp_on=False)
        sh[f"rigid/axis_{ax}"] = 100.0 * dm / qr0
    dmf = qc("flex", th["flex"], th["flex"]) - qc("flex", th["flex"], th["flex"], mp_on=False)
    sh["flex(follower)/axis_kappa"] = 100.0 * dmf / qf0
    out["moment_share_pct_of_torque"] = sh
    out["moment_share_stored_pct"] = b80["moment_share_pct_of_torque"]
    out["sum_L"] = {c: float(L[c].sum()) for c in L}
    # root axial force along the ROOT (coned) span axis: -sum Np w sin(kappa) (kappa relative to the coned frame; README item 9 wrote theta, the frame of the root force is the coned axis)
    w_nodes = np.zeros(len(z_ad))
    w_nodes[:-1] += 0.5 * L["flex"]
    w_nodes[1:] += 0.5 * L["flex"]
    np_f = ld["flex"][0]
    out["root_axial_kN"] = {"dead (kappa of the reference blade)": 1e-3 * K.root_axial_force(np_f, w_nodes, np.radians(kap["rigid"])),
                            "follower (kappa of the flexible field)": 1e-3 * K.root_axial_force(np_f, w_nodes, np.radians(kap["flex"])),
                            "stored: dead run 11786724 (T57), follower static (T58 key on), OpenFAST R0": [36.42, -80.38, -83.65]}
    c_pred = d0 + p["arm: shortening, stored dead lever (T65 / T68, L176 e, D2)"] + p["direction (dead -> follow), axis b"] + p["moment axis (b -> kappa), follower, flex AND rigid"] + p["weights: flex path lengths -> reference lengths (follower, axis kappa)"]
    ad_f = b80["AeroDyn_same_field"]["D1_forces_moment"]
    q0 = ad_f - 0.2610
    out["predicted_C_ours"] = {"D1_C_ours (pp)": c_pred, "AeroDyn on our field, stored (pp)": ad_f, "aero residual C_ours - AD_f (pp)": c_pred - ad_f, "q0 style 0R, stored (pp)": q0,
                              "g_C = C_ours + I-hand 0.0211 - q0 (pp)": c_pred + 0.0211 - q0,
                              "caveat": "flex strip loads = coupled-run last-revolution means resampled to the AeroDyn grid; D anchored on the stored nodal replay N0; arm term = the stored dead lever"}
    json.dump(out, open(OUT / "pre_arith.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
