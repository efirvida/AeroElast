"""L5 two-way T31 (S12): attribute the aero-model term of T30 (our BEM vs AeroDyn on the SAME deformed field F4: thrust +0.606 pp, power -0.051 pp).

Diagnostic only, no production behaviour.  Every stage re-uses the T30 path (``l5tw_t30_delta_split.Setup`` / ``beam_field``: the BEM settings read from the run's own
``case/fluid.yaml``, the frozen snapshot first on ``sys.path``, F4 mapped with the T5d convention); nothing is tuned.

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python -u tools/l5tw_t31_aero_term.py repro|strips|swaps --out logs/l5_twoway/t31/<stage>.json

``repro``  our BEM on F4 and on the rigid blade through this path must give T30's F4 deltas (thrust -11.173 %, power -2.777 %) before anything else is read.
``strips`` spanwise view: our 53 strips (CCBlade at the 8 azimuth sectors of ``rotor.evaluate``) against AeroDyn's 50 nodes (OpenFAST outputs of the T3 flexible
           run and of the T4 rigid twin, last revolution of 60 s), the flexible-minus-rigid CHANGE per code, per span region; thrust split into load change and
           projection (cos(cone) * path length) change; local cone, AoA, relative velocity, induction.
``table``  table.md from the three json files.
``swaps``  our BEM on F4 with ONE input channel replaced by what AeroDyn itself used at the same nodes (twist = Theta - BlTwist, local cone).  Static, no source edit.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
SCRATCH = Path(os.environ.get("SCRATCH", ""))
RUN = SCRATCH / "l5_twoway/t24/n20_sv_tight60_kgu_false-11780239"
OF_FLEX = SCRATCH / "l5_twoway/t5d/of_flex/run.out"
OF_RIGID = REPO / "logs/l5_twoway/t4/openfast/null/run.out"
AD_BLADE = SCRATCH / "l5_twoway/t3/common/IEA-15-240-RWT_AeroDyn15_blade.dat"
T30_TERMS = REPO / "logs/l5_twoway/t30/terms.json"
T_REV = 60.0 / 7.56
REGIONS = ((0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 0.9), (0.9, 1.0))
CH = ("Fx", "Fy", "Alpha", "Vrel", "AxInd", "TnInd", "Vindx", "Vindy", "Cl", "Cd")
TOL_REPRO_PP = 0.005


# ---------------------------------------------------------------------------------------------------------------
# set-up shared with T30
# ---------------------------------------------------------------------------------------------------------------
def setup(snap: Path):
    import l5tw_t30_delta_split as T30

    su = T30.Setup(RUN, snap)  # no participant build: F4 needs only the BEM of the YAML
    return T30, su


def fields(T30, su):
    import l5tw_t5d_defs as D

    of = D.of_means(OF_FLEX)
    rigid = (su.pre.copy(), su.ba.r.copy(), su.tw_ref.copy())
    f4 = T30.beam_field(su, of["z_qp"], of["bd"]["flap"], of["bd"]["edge"], of["bd"]["rdzr_deg"])
    return of, rigid, f4


def rigid_record() -> dict:
    d = json.loads(T30_TERMS.read_text())
    return d["rigid_twin_record"], d


def pct(x, ref):
    return 100.0 * (x / ref - 1.0)


# ---------------------------------------------------------------------------------------------------------------
# our BEM per strip
# ---------------------------------------------------------------------------------------------------------------
def build_solver(su, prebend, r, twist):
    """The production rebuild on a field (same recipe as ``l5tw_t4_run.evaluate``), returning the BEMSolver."""
    from aeroelast.solvers.bem.fsi_participant import BEMFSIParticipant

    T4 = su.T4
    p = object.__new__(BEMFSIParticipant)
    p._blade_aero = T4.with_prebend(su.ba, prebend)
    p._bem_solver_kwargs = su.kw
    p._ref_r = su.ba.r.copy()
    solver, _ = p._rebuild_bem_solver(np.asarray(r, float), np.asarray(twist, float))
    return solver


def deck_sign_geometry(cone_rad, x_az, precurve):
    """CCBlade's own-frame read-backs at the deck sign: ``(cone_deg, x_az, precurve)`` negated (the cone in degrees).

    Since T45 ``BEMSolver`` hands CCBlade its own frame (x downwind: positive cone / precurve = upwind / downwind opposite to the deck).  T31 compares the cone with AeroDyn's
    ``precone + BlCrvAng`` (deck sign, negative = upwind) and its stored products (``logs/l5_twoway/t31/``, written 2026-12-11, before T45) carry the deck sign, so the
    read-backs keep it.  Weights (``cos cone``, ``z_az``, path length) are even under the mirror and are not passed through here.
    """
    return -np.degrees(np.asarray(cone_rad, float)), -np.asarray(x_az, float), -np.asarray(precurve, float)


def our_strips(su, prebend, r, twist) -> dict:
    """Azimuth-mean (the 8 sectors CCBlade integrates over) strip quantities and the strip weights of its own thrust / torque quadrature."""
    from ccblade import _bem

    sol = build_solver(su, prebend, r, twist)
    rot = sol.rotor
    nsec = rot.nSector
    keys = ("Np", "Tp", "alpha", "Cl", "Cd", "a", "ap", "W", "Re")
    acc = {k: np.zeros(len(rot.r)) for k in keys}
    for az in np.linspace(0.0, 2 * np.pi, nsec + 1)[:-1]:
        loads, _ = rot.distributedAeroLoads(su.v, su.rpm, su.pitch, float(np.rad2deg(az)))
        for k in keys:
            acc[k] += np.asarray(loads[k], float) / nsec
    rfull = np.concatenate([[rot.Rhub], rot.r, [rot.Rtip]])
    cfull = np.concatenate([[0.0], rot.precurve, [rot.precurveTip]])
    sfull = np.concatenate([[0.0], rot.presweep, [rot.presweepTip]])
    x_az, _y, z_az, cone, s = _bem.definecurvature(rfull, cfull, sfull, rot.precone)
    ds = 0.5 * (s[2:] - s[:-2])  # trapezoid node weights (loads vanish at the hub and tip end points)
    wT = rot.B * ds * np.cos(cone[1:-1])
    wQ = rot.B * ds * z_az[1:-1]
    T = float(np.sum(wT * acc["Np"]))
    Q = float(np.sum(wQ * acc["Tp"]))
    out, _ = rot.evaluate([su.v], [su.rpm], [su.pitch])
    cone_deg, x_deck, precurve_deck = deck_sign_geometry(cone[1:-1], x_az[1:-1], rot.precurve)  # deck sign, as before T45 (AeroDyn's cone is compared with it)
    return {**acc, "wT": wT, "wQ": wQ, "cone_deg": cone_deg, "z_az": z_az[1:-1], "x_az": x_deck, "ds": ds, "r": np.asarray(rot.r, float),
            "precurve": precurve_deck, "Rtip": float(rot.Rtip), "r_last": float(rot.r[-1]), "T_quad": T, "Q_quad": Q,
            "T_ccblade": float(out["T"][0]), "Q_ccblade": float(out["Q"][0]), "nsec": int(nsec),
            "tip_segment_m": float(s[-1] - s[-2]), "tip_segment_thrust_share": float(rot.B * 0.5 * (s[-1] - s[-2]) * np.cos(cone[-1]) * acc["Np"][-1] / T)}


# ---------------------------------------------------------------------------------------------------------------
# AeroDyn per node
# ---------------------------------------------------------------------------------------------------------------
def ad_blade() -> np.ndarray:
    return np.array([[float(v) for v in ln.split()[:6]] for ln in AD_BLADE.read_text().splitlines()[6:56]])


def ad_nodes(path: Path) -> dict:
    """Last-revolution means of the AeroDyn node channels (blade 1) and the rotor totals of an OpenFAST run."""
    import l5tw_t4_shape as S
    import l5tw_t5_core as C5

    names, d = S.read_fast_out(path)
    ix = {k: i for i, k in enumerate(names)}
    m = C5.rev_mask(d[:, 0], 60.0, T_REV, 0)

    def mean(n):
        return float(d[m, ix[n]].mean())

    out = {"n_samples": int(m.sum()), "rotor": {"thrust": mean("RtAeroFxh"), "torque": mean("RtAeroMxh"), "power": mean("RtAeroPwr")}}
    for c in CH + ("Theta", "Curve", "Phi"):
        if f"AB1N001{c}" in ix:
            out[c] = np.array([mean(f"AB1N{j:03d}{c}") for j in range(1, 51)])
    bl = ad_blade()
    out.update({"BlSpn": bl[:, 0], "BlCrvAC": bl[:, 1], "BlSwpAC": bl[:, 2], "BlCrvAng": bl[:, 3], "BlTwist": bl[:, 4], "BlChord": bl[:, 5]})
    return out


def ad_weights(ad: dict, precone_deg: float) -> tuple[np.ndarray, np.ndarray]:
    """``(w, cone_deg)`` per node: trapezoid weights on the REFERENCE arc length and the local cone ``precone + Curve`` (Curve = BlCrvAng for the rigid run).

    Found by closing the rotor thrust of the rigid twin and of the flexible run (``closure`` printed by ``strips``): ``3 sum Fx cos(cone) w`` equals RtAeroFxh to < 1e-4.
    """
    z, c = ad["BlSpn"], ad["BlCrvAC"]
    arc = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(z), np.diff(c)))])
    w = np.zeros_like(arc)
    w[1:-1] = 0.5 * (arc[2:] - arc[:-2])
    w[0], w[-1] = 0.5 * (arc[1] - arc[0]), 0.5 * (arc[-1] - arc[-2])
    curve = ad["Curve"] if "Curve" in ad else ad["BlCrvAng"]
    return w, precone_deg + curve


# ---------------------------------------------------------------------------------------------------------------
# commands
# ---------------------------------------------------------------------------------------------------------------
def cmd_repro(a) -> int:
    T30, su = setup(a.snap)
    rec, t30 = rigid_record()
    of, rigid, f4 = fields(T30, su)
    r0 = su.evaluate(*rigid)
    r4 = su.evaluate(*f4)
    d = {q: pct(r4[q], rec[q]) for q in ("thrust", "torque", "power")}
    ref = t30["fields_delta_pct"]["F4"]
    diff = {q: d[q] - ref[q] for q in d}
    doc = {"aeroelast": su.aeroelast_file, "rigid_this_path": r0, "rigid_twin_record": rec, "rigid_diff_pp": {q: pct(r0[q], rec[q]) for q in r0}, "F4_abs": r4,
           "F4_delta_pct": d, "T30_F4_delta_pct": ref, "diff_pp": diff, "tolerance_pp": TOL_REPRO_PP, "ok": bool(all(abs(v) <= TOL_REPRO_PP for v in diff.values()))}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("rigid_diff_pp", "F4_delta_pct", "T30_F4_delta_pct", "diff_pp", "ok")}, indent=1))
    return 0 if doc["ok"] else 3


def region_sums(rr: np.ndarray, contrib: np.ndarray) -> list[float]:
    return [float(contrib[(rr >= lo) & (rr < hi + (1e-9 if hi == 1.0 else 0.0))].sum()) for lo, hi in REGIONS]


def cmd_strips(a) -> int:
    T30, su = setup(a.snap)
    rec, t30 = rigid_record()
    of, rigid, f4 = fields(T30, su)
    R = float(su.ba.hub_radius) + float(su.z[-1])  # hub-datum span fraction: z = 117 m -> r/R = 1 (the T5d R_ROTOR 120.97 m)
    hub = float(su.ba.hub_radius)
    A = {"rigid": ad_nodes(OF_RIGID), "F4": ad_nodes(OF_FLEX)}
    f4_adtw = (f4[0], f4[1], su.tw_ref + np.radians(np.interp(su.z, A["F4"]["BlSpn"], A["F4"]["Theta"] - A["F4"]["BlTwist"])))
    O = {"rigid": our_strips(su, *rigid), "F4": our_strips(su, *f4), "F4_adtw": our_strips(su, *f4_adtw)}
    precone = su.kw["precone"]
    adw = {k: ad_weights(A[k], precone) for k in A}
    B = 3
    doc: dict = {"aeroelast": su.aeroelast_file, "R_m": R, "hub_m": hub, "closure": {}, "regions_r_over_R": REGIONS}
    # --- closures of the per-strip bookkeeping --------------------------------------------------------------------------
    for k in O:
        o = O[k]
        doc["closure"][f"ours_{k}"] = {"T_quad_vs_ccblade": o["T_quad"] / o["T_ccblade"] - 1.0, "Q_quad_vs_ccblade": o["Q_quad"] / o["Q_ccblade"] - 1.0, "nSector": o["nsec"]}
    for k in A:
        w, cone = adw[k]
        t_ad = B * float(np.sum(A[k]["Fx"] * np.cos(np.radians(cone)) * w))
        doc["closure"][f"AeroDyn_{k}"] = {"3 sum Fx cos(cone) w vs RtAeroFxh": t_ad / A[k]["rotor"]["thrust"] - 1.0, "n_samples": A[k]["n_samples"]}
    # --- thrust per strip / node and the flexible-minus-rigid change per code ---------------------------------------------
    zs = su.z
    rr_o = (zs + hub) / R
    rr_a = (A["rigid"]["BlSpn"] + hub) / R
    dT_o = {k: O[k]["wT"] * O[k]["Np"] for k in O}
    wA = {k: B * np.cos(np.radians(adw[k][1])) * adw[k][0] for k in A}
    dT_a = {k: wA[k] * A[k]["Fx"] for k in A}
    Tr_o, Tr_a = float(dT_o["rigid"].sum()), float(dT_a["rigid"].sum())
    chg_a = region_sums(rr_a, dT_a["F4"] - dT_a["rigid"])
    for fld in ("F4", "F4_adtw"):
        chg_o = region_sums(rr_o, dT_o[fld] - dT_o["rigid"])
        reg = []
        for i, (lo, hi) in enumerate(REGIONS):
            reg.append({"r_over_R": [lo, hi], "ours_rigid_MN": region_sums(rr_o, dT_o["rigid"])[i] * 1e-6, "ours_field_MN": region_sums(rr_o, dT_o[fld])[i] * 1e-6,
                        "AD_rigid_MN": region_sums(rr_a, dT_a["rigid"])[i] * 1e-6, "AD_flex_MN": region_sums(rr_a, dT_a["F4"])[i] * 1e-6,
                        "ours_change_pp_of_own_rigid": 100 * chg_o[i] / Tr_o, "AD_change_pp_of_own_rigid": 100 * chg_a[i] / Tr_a,
                        "ours_minus_AD_pp": 100 * (chg_o[i] / Tr_o - chg_a[i] / Tr_a)})
        doc[f"thrust_regions_{fld}"] = reg
        print(fld, "regions (ours - AD, pp):", [round(r["ours_minus_AD_pp"], 4) for r in reg], "sum", round(sum(r["ours_minus_AD_pp"] for r in reg), 4))
    doc["thrust_totals"] = {"ours_rigid_MN": Tr_o * 1e-6, "ours_F4_MN": float(dT_o["F4"].sum()) * 1e-6, "AD_rigid_MN": Tr_a * 1e-6, "AD_flex_MN": float(dT_a["F4"].sum()) * 1e-6,
                            "ours_delta_pct": pct(dT_o["F4"].sum(), Tr_o), "ours_F4_adtw_delta_pct": pct(dT_o["F4_adtw"].sum(), Tr_o), "AD_delta_pct_quadrature": pct(dT_a["F4"].sum(), Tr_a),
                            "AD_delta_pct_RtAeroFxh": pct(A["F4"]["rotor"]["thrust"], A["rigid"]["rotor"]["thrust"]), "T30_AD_delta_pct": t30["openfast_sonata_delta_pct"]["thrust"]}
    # --- load change vs projection (weights) change ------------------------------------------------------------------------
    def split(wR, fR, wF, fF):
        load = float(np.sum(wR * (fF - fR)))
        proj = float(np.sum((wF - wR) * fF))
        return load, proj

    lo_, po_ = split(O["rigid"]["wT"], O["rigid"]["Np"], O["F4"]["wT"], O["F4"]["Np"])
    la_, pa_ = split(wA["rigid"], A["rigid"]["Fx"], wA["F4"], A["F4"]["Fx"])
    doc["load_vs_projection_pp_of_own_rigid"] = {"ours": {"load_change": 100 * lo_ / Tr_o, "projection_change": 100 * po_ / Tr_o},
                                                 "AeroDyn": {"load_change": 100 * la_ / Tr_a, "projection_change": 100 * pa_ / Tr_a}}
    # --- local cone ----------------------------------------------------------------------------------------------------------
    m50 = np.array([int(np.argmin(np.abs(zs - z))) for z in A["rigid"]["BlSpn"]])
    doc["node_strip_match_max_dz_m"] = float(np.abs(zs[m50] - A["rigid"]["BlSpn"]).max())
    # ``cone_deg`` of ``our_strips`` is at the deck sign (``deck_sign_geometry``, since T45), the sign of AeroDyn's ``precone + Curve`` in ``adw``
    doc["local_cone_deg"] = {"ours_rigid": O["rigid"]["cone_deg"][m50].tolist(), "ours_F4": O["F4"]["cone_deg"][m50].tolist(), "AD_rigid": adw["rigid"][1].tolist(),
                             "AD_flex": adw["F4"][1].tolist()}
    # --- local quantities at the 50 AeroDyn nodes: our strips at the same z -------------------------------------------------------
    loc = {}
    for q_o, q_a in (("alpha", "Alpha"), ("W", "Vrel"), ("a", "AxInd"), ("ap", "TnInd")):
        oR, oF = O["rigid"][q_o][m50], O["F4"][q_o][m50]
        aR, aF = A["rigid"][q_a], A["F4"][q_a]
        loc[q_o] = {"ours_rigid": oR.tolist(), "ours_F4": oF.tolist(), "AD_rigid": aR.tolist(), "AD_flex": aF.tolist()}
    loc["Np_Fx"] = {"ours_rigid": O["rigid"]["Np"][m50].tolist(), "ours_F4": O["F4"]["Np"][m50].tolist(), "AD_rigid": A["rigid"]["Fx"].tolist(), "AD_flex": A["F4"]["Fx"].tolist()}
    loc["Tp_Fy"] = {"ours_rigid": O["rigid"]["Tp"][m50].tolist(), "ours_F4": O["F4"]["Tp"][m50].tolist(), "AD_rigid": A["rigid"]["Fy"].tolist(), "AD_flex": A["F4"]["Fy"].tolist()}
    loc["alpha_F4_adtw"] = O["F4_adtw"]["alpha"][m50].tolist()
    loc["Np_F4_adtw"] = O["F4_adtw"]["Np"][m50].tolist()
    loc["a_F4_adtw"] = O["F4_adtw"]["a"][m50].tolist()
    # response of the strip load to the angle-of-attack change (all effects of the change, induction included): d Np / d alpha, flexible minus rigid
    sens = {}
    for tag, (nR, nF, aR, aF) in {"ours": (O["rigid"]["Np"][m50], O["F4"]["Np"][m50], O["rigid"]["alpha"][m50], O["F4"]["alpha"][m50]),
                                  "AeroDyn": (A["rigid"]["Fx"], A["F4"]["Fx"], A["rigid"]["Alpha"], A["F4"]["Alpha"])}.items():
        da = aF - aR
        sens[tag] = np.where(np.abs(da) > 0.3, (nF - nR) / np.where(np.abs(da) > 0.3, da, 1.0), np.nan).tolist()
    loc["dNp_dalpha_N_per_m_per_deg"] = sens
    doc["local"] = loc
    doc["rr_nodes"] = rr_a.tolist()
    # --- twist AeroDyn used vs the twist fed to ours (BEM sense, deg) ------------------------------------------------------------
    tw_ad = A["F4"]["Theta"] - A["F4"]["BlTwist"]
    tw_f4 = np.degrees(f4[2] - su.tw_ref)[m50]
    doc["twist_change_BEM_sense_deg"] = {"AeroDyn_Theta_minus_BlTwist": tw_ad.tolist(), "F4_fed_to_ours": tw_f4.tolist(), "AD_minus_ours": (tw_ad - tw_f4).tolist()}
    # --- torque bookkeeping (informational) ----------------------------------------------------------------------------------------
    q_o = {k: float(np.sum(O[k]["wQ"] * O[k]["Tp"])) for k in O}
    zaz = {k: O[k]["z_az"][m50] for k in O}
    q_a = {k: B * float(np.sum(A[k]["Fy"] * zaz[k] * adw[k][0])) for k in A}
    doc["torque"] = {"ours_delta_pct": pct(q_o["F4"], q_o["rigid"]), "AD_delta_pct_node_sum_with_our_z_az": pct(q_a["F4"], q_a["rigid"]),
                     "AD_node_sum_vs_RtAeroMxh": {k: q_a[k] / A[k]["rotor"]["torque"] - 1.0 for k in A}, "AD_delta_pct_RtAeroMxh": pct(A["F4"]["rotor"]["torque"], A["rigid"]["rotor"]["torque"])}
    doc["tip"] = {k: {"r_last_minus_Rtip_m": O[k]["r_last"] - O[k]["Rtip"], "tip_segment_m": O[k]["tip_segment_m"], "tip_segment_thrust_share": O[k]["tip_segment_thrust_share"]} for k in O}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("closure", "thrust_totals", "load_vs_projection_pp_of_own_rigid", "torque", "tip", "node_strip_match_max_dz_m")}, indent=1))
    for r in reg:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    return 0


def cmd_swaps(a) -> int:
    T30, su = setup(a.snap)
    rec, t30 = rigid_record()
    of, rigid, f4 = fields(T30, su)
    ad = ad_nodes(OF_FLEX)
    z_ad = ad["BlSpn"]
    zs = su.z
    # AeroDyn's twist change at the strips: Theta - BlTwist (deg, BEM sense: + nose-down, the sense of the F4 twist), linear in z between its nodes
    dtw_ad = np.interp(zs, z_ad, ad["Theta"] - ad["BlTwist"])
    tw_ad = su.tw_ref + np.radians(dtw_ad)
    adr = {q: pct(ad["rotor"][q], ad_nodes(OF_RIGID)["rotor"][q]) for q in ("thrust", "torque", "power")}
    out = {"AeroDyn_delta_pct_from_outputs": adr, "T30_AD_delta_pct": t30["openfast_sonata_delta_pct"]}
    cases = {"F4": f4, "F4 + AeroDyn twist": (f4[0], f4[1], tw_ad), "F4 + AeroDyn twist, no flap channel": (su.pre, f4[1], tw_ad), "F4 no flap channel": (su.pre, f4[1], f4[2]),
             "F4 + AeroDyn twist, no radius": (f4[0], su.ba.r.copy(), tw_ad), "F4 no radius": (f4[0], su.ba.r.copy(), f4[2])}
    res = {}
    for k, f in cases.items():
        e = su.evaluate(*f)
        res[k] = {q: pct(e[q], rec[q]) for q in ("thrust", "torque", "power")}
    # edge channel (S7: not fed in production): our BEM with presweep = +/- TDyr (CCBlade presweep positive = toward the TE, the sense of TDyr, l5tw_t4_run.cmd_bem)
    import l5tw_t4_shape as S

    edge = S.shape_at(np.asarray(of["z_qp"], float), of["bd"]["edge"], zs)
    ba_f4 = su.T4.with_prebend(su.ba, f4[0])
    for lab, tw, sg in (("F4 + presweep=+TDyr", f4[2], 1.0), ("F4 + presweep=-TDyr", f4[2], -1.0), ("F4 + AeroDyn twist + presweep=+TDyr", tw_ad, 1.0), ("F4 + AeroDyn twist + presweep=-TDyr", tw_ad, -1.0)):
        e = su.T4.evaluate(ba_f4, su.ba, su.kw, su.v, su.rpm, su.pitch, r_def=f4[1], twist_def=tw, presweep=sg * edge)
        res[lab] = {q: pct(e[q], rec[q]) for q in ("thrust", "torque", "power")}
    out["edge_tip_m"] = float(edge[-1])
    out["delta_pct"] = res
    ref = t30["openfast_sonata_delta_pct"]
    out["minus_AeroDyn_pp"] = {k: {q: v[q] - ref[q] for q in v} for k, v in res.items()}
    out["twist_deg_AD_minus_F4_at_strips"] = (dtw_ad - np.degrees(f4[2] - su.tw_ref)).tolist()
    out["note"] = "AD twist = tw_ref + radians(Theta - BlTwist) of the OpenFAST flexible run (Theta in AeroDyn's sense; sign checked in `strips`: twist_change_BEM_sense_deg)"
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: out[k] for k in ("AeroDyn_delta_pct_from_outputs", "delta_pct", "minus_AeroDyn_pp")}, indent=1))
    return 0


def cmd_table(a) -> int:
    """``table.md`` from the three json files of this directory (no recomputation)."""
    d = a.out.parent
    rp, st, sw = (json.loads((d / f).read_text()) for f in ("repro.json", "strips.json", "swaps.json"))
    rr = np.array(st["rr_nodes"])
    L = st["local"]
    out = ["# T31 tables (generated by `tools/l5tw_t31_aero_term.py table` from repro.json, strips.json, swaps.json)", ""]
    out += ["## Reproduction of T30 (before anything else)", "", (f"F4 delta thrust / power: {rp['F4_delta_pct']['thrust']:.6f} / {rp['F4_delta_pct']['power']:.6f} %; T30: {rp['T30_F4_delta_pct']['thrust']:.6f} / "
            f"{rp['T30_F4_delta_pct']['power']:.6f} %; difference {rp['diff_pp']['thrust']:.2e} / {rp['diff_pp']['power']:.2e} pp; rigid through this path vs the record {rp['rigid_diff_pp']['thrust']:.1e} pp; ok = {rp['ok']}"), ""]
    out += ["## Bookkeeping closures", "", "| item | value |", "|---|---|"]
    for k, v in st["closure"].items():
        out.append(f"| {k} | {json.dumps(v)} |")
    tt = st["thrust_totals"]
    out += ["", (f"Thrust totals (MN): ours rigid {tt['ours_rigid_MN']:.4f}, ours F4 {tt['ours_F4_MN']:.4f}, AeroDyn rigid {tt['AD_rigid_MN']:.4f}, AeroDyn flexible {tt['AD_flex_MN']:.4f}; "
            f"delta ours {tt['ours_delta_pct']:.3f} %, AeroDyn {tt['AD_delta_pct_RtAeroFxh']:.3f} % (RtAeroFxh), {tt['AD_delta_pct_quadrature']:.3f} % (node quadrature), T30 {tt['T30_AD_delta_pct']:.3f} % (4-digit rigid)"), ""]
    for fld, lab in (("F4", "F4 as T30 (BeamDyn RDzr twist)"), ("F4_adtw", "F4 with AeroDyn's own twist (Theta - BlTwist)")):
        out += [f"## Thrust change per span region, {lab}", "", "| r/R | ours rigid MN | ours field MN | AD rigid MN | AD flex MN | ours change pp | AD change pp | ours - AD pp |", "|---|---|---|---|---|---|---|---|"]
        for r in st[f"thrust_regions_{fld}"]:
            out.append(f"| {r['r_over_R'][0]:.2f}-{r['r_over_R'][1]:.2f} | {r['ours_rigid_MN']:.4f} | {r['ours_field_MN']:.4f} | {r['AD_rigid_MN']:.4f} | {r['AD_flex_MN']:.4f} | "
                       f"{r['ours_change_pp_of_own_rigid']:+.3f} | {r['AD_change_pp_of_own_rigid']:+.3f} | {r['ours_minus_AD_pp']:+.3f} |")
        out += [f"| sum | | | | | | | {sum(r['ours_minus_AD_pp'] for r in st[f'thrust_regions_{fld}']):+.3f} |", ""]
    lp = st["load_vs_projection_pp_of_own_rigid"]
    out += ["## Load change vs projection change (pp of own rigid thrust)", "", "| | load change | projection (cos cone, path) change |", "|---|---|---|",
            f"| ours | {lp['ours']['load_change']:+.3f} | {lp['ours']['projection_change']:+.3f} |", f"| AeroDyn | {lp['AeroDyn']['load_change']:+.3f} | {lp['AeroDyn']['projection_change']:+.3f} |", ""]
    out += ["## Strip quantities, flexible minus rigid (ours F4 / ours F4 + AD twist / AeroDyn)", "",
            "| r/R | d alpha deg | d W m/s | d a | dNp or dFx N/m | twist fed (BEM sense) deg: ours / AD | local cone change deg | dNp/d alpha N/m/deg |", "|---|---|---|---|---|---|---|---|"]
    tw = st["twist_change_BEM_sense_deg"]
    for i in sorted({*range(0, 50, 4), 46, 47, 48, 49}):
        oa, ob = np.array(L["alpha"]["ours_F4"])[i] - L["alpha"]["ours_rigid"][i], L["alpha_F4_adtw"][i] - L["alpha"]["ours_rigid"][i]
        da = L["alpha"]["AD_flex"][i] - L["alpha"]["AD_rigid"][i]
        dw = (L["W"]["ours_F4"][i] - L["W"]["ours_rigid"][i], L["W"]["AD_flex"][i] - L["W"]["AD_rigid"][i])
        dA = (L["a"]["ours_F4"][i] - L["a"]["ours_rigid"][i], L["a"]["AD_flex"][i] - L["a"]["AD_rigid"][i])
        dn = (L["Np_Fx"]["ours_F4"][i] - L["Np_Fx"]["ours_rigid"][i], L["Np_Fx"]["AD_flex"][i] - L["Np_Fx"]["AD_rigid"][i])
        cc = (st["local_cone_deg"]["ours_F4"][i] - st["local_cone_deg"]["ours_rigid"][i], st["local_cone_deg"]["AD_flex"][i] - st["local_cone_deg"]["AD_rigid"][i])
        sn = L["dNp_dalpha_N_per_m_per_deg"]
        sv = f"{sn['ours'][i]:.0f} / {sn['AeroDyn'][i]:.0f}" if not np.isnan(sn["ours"][i]) else "-"
        out.append(
            f"| {rr[i]:.3f} | {oa:+.3f} / {ob:+.3f} / {da:+.3f} | {dw[0]:+.3f} / {dw[1]:+.3f} | {dA[0]:+.4f} / {dA[1]:+.4f} | {dn[0]:+.0f} / {dn[1]:+.0f} | "
            f"{tw['F4_fed_to_ours'][i]:.3f} / {tw['AeroDyn_Theta_minus_BlTwist'][i]:.3f} | {cc[0]:+.2f} / {cc[1]:+.2f} | {sv} |"
        )
    out += ["", ("## Static swaps on F4 (delta % of own rigid, then ours minus AeroDyn in pp; AeroDyn from run outputs: "
            f"{sw['AeroDyn_delta_pct_from_outputs']['thrust']:.3f} thrust / {sw['AeroDyn_delta_pct_from_outputs']['power']:.3f} power)"), "",
            "| case | thrust % | power % | thrust ours-AD pp | power ours-AD pp |", "|---|---|---|---|---|"]
    for k, v in sw["delta_pct"].items():
        m = sw["minus_AeroDyn_pp"][k]
        out.append(f"| {k} | {v['thrust']:.3f} | {v['power']:.3f} | {m['thrust']:+.3f} | {m['power']:+.3f} |")
    a.out.write_text("\n".join(out) + "\n")
    print(f"wrote {a.out}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("stage", choices=("repro", "strips", "swaps", "table"))
    ap.add_argument("--snap", type=Path, default=SCRATCH / "tmp/l5_t22/snap")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    return {"repro": cmd_repro, "strips": cmd_strips, "swaps": cmd_swaps, "table": cmd_table}[a.stage](a)


if __name__ == "__main__":
    sys.exit(main())
