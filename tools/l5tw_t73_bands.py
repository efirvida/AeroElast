"""L5 T73 (odd/tasks/l5-two-way.md T68 follow-up, S5 S11): the effect of each RED row's OWN gap on D1-D3 and on rotor power / torque / thrust, run 11790528 (N20 chord-scaled, ONE mesh).

The BEM as the instrument of T68 (``tools/l5tw_t68_instrument.py``: the mean field of the run held fixed at 24 azimuths, the production participant of the run's own case, nodal resultants at X + U against the rigid twin of
the same job) with ONE field at a time swapped from our deformation to OpenFAST's (the q0 carrier ``carrier_fo`` of ``logs/l5_twoway/t68/of_sets.json``):

* ``flap``  F1: the whole flap profile;  ``edge`` E1: the whole edge profile;  ``twist_whole``: the whole twist (the closure check);
* ``twist_inboard`` / ``twist_W1`` / ``twist_W2`` / ``twist_W3``: the twist swapped only at the strips inside a spanwise band (``BAND_EDGES``, fixed in the README before any number); the four bands partition the span.

Both definitions: nodal resultants at the deformed positions (the reported one) and CCBlade's rotor integral (``res.power`` / ``res.torque`` / ``res.thrust`` of the participant's BEM result, the diagnostic).

    # on a node, from the run's own src snapshot (import proof printed), see scripts/slurm/l5_t73_bands.sbatch:
    scripts/aeroenv.sh env PYTHONPATH=$SNAP/src IEA15_DECK_DIR=<deck> python tools/l5tw_t73_bands.py run --run <run 11790528> --snap-src $SNAP/src --out logs/l5_twoway/t73/bands.json
    scripts/aeroenv.sh python tools/l5tw_t73_bands.py report --doc logs/l5_twoway/t73/bands.json --out logs/l5_twoway/t73

Measurement only; nothing under ``src/`` is touched.  The pure helpers are tested in ``tools/tests/test_l5tw_t73_bands.py``.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t68_instrument as K68  # noqa: E402
import l5tw_t68_span as SP  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
BAND_EDGES = (0.5, 0.7, 0.875)  # r/R (hub datum, R = 120.97): the midpoints between the stations 0.6 / 0.8 / 0.95 R and the lower edge of W1 symmetric about 0.6 R
BAND_NAMES = ("inboard", "W1", "W2", "W3")
RESOLUTION_PP = 0.2  # S5, user decision L185 (1): a gap <= 0.2 pp of D is declared not resolved
ADDITIVITY_LIMIT_PP = 0.05  # pre-set: sum of the four band effects against the whole-twist effect, each of D1-D3, each definition (T68 channel additivity limit 0.1 pp, measured 0.0075 / 0.0017)
REPRODUCTION_LIMIT_PP = 0.001  # pre-set: flap / edge / whole twist against L178 (f), printed to 3 decimals (rounding 0.0005)
L178_F = {"flap": {"D1": -0.447, "D2": -0.447, "D3": -0.238}, "edge": {"D1": -0.118, "D2": -0.118, "D3": -0.022}, "twist": {"D1": 0.270, "D2": 0.270, "D3": -0.667}}
GATE_REPLAY_REL, GATE_REPLAY_PP = K68.GATE_REPLAY_REL, K68.GATE_REPLAY_PP  # G-B3a limits of T68 (0.2 %, 0.2 pp), applied to both definitions
GATE_RIGID_REL = K68.GATE_RIGID_REL  # G-B3c of T68 (1e-4), applied to both definitions
GATE_TWIST_DEG = K68.GATE_TWIST_DEG  # G-B3b of T68 (0.01 deg), applied to every twist variant over ALL strips with a ring read
CHANNELS = ("D1", "D2", "D3")
DEFINITIONS = ("nodal", "ccb")
ROTOR_KEYS = {"D1": "power", "D2": "torque", "D3": "thrust"}
# row id -> (variant of the job, band text)
ROWS = (("F1", "flap", "whole span"), ("E1", "edge", "whole span"), ("W1", "twist_W1", "0.5 - 0.7 R"), ("W2", "twist_W2", "0.7 - 0.875 R"), ("W3", "twist_W3", "0.875 R - tip"),
        ("inboard", "twist_inboard", "root - 0.5 R"), ("whole twist", "twist_whole", "all strips"))
SUM_ROW = "sum of the four bands"
BAND_VARIANTS = {"inboard": "twist_inboard", "W1": "twist_W1", "W2": "twist_W2", "W3": "twist_W3"}


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
def _check_span(rr) -> np.ndarray:
    rr = np.asarray(rr, float)
    if rr.size and (rr.min() < 0.0 or rr.max() > 1.0 + 1e-9):
        raise ValueError(f"r/R outside the blade: {rr.min()} .. {rr.max()}")
    return rr


def band_of(rr) -> np.ndarray:
    """The band name of each strip radius ``rr`` (r/R): half-open ``[edge_i, edge_i+1)``, the last band closed at the tip; an edge belongs to the outer band."""
    rr = _check_span(rr)
    idx = np.searchsorted(np.asarray(BAND_EDGES, float), rr, side="right")
    return np.asarray(BAND_NAMES)[idx]


def band_masks(rr) -> dict[str, np.ndarray]:
    """Boolean mask per band over the strips: a partition of the span (every strip in exactly one band)."""
    names = band_of(rr)
    return {n: names == n for n in BAND_NAMES}


def masked_twist_target(ours_deg, ref_deg, mask) -> np.ndarray:
    """The twist the BEM must RECEIVE in a band variant: the reference's value at the strips of the band, ours elsewhere."""
    ours_deg, ref_deg, mask = np.asarray(ours_deg, float), np.asarray(ref_deg, float), np.asarray(mask, bool)
    if not (ours_deg.shape == ref_deg.shape == mask.shape):
        raise ValueError(f"shape {ours_deg.shape}, {ref_deg.shape}, {mask.shape}")
    return np.where(mask, ref_deg, ours_deg)


def effect(d_ours: float, d_variant: float) -> float:
    """The effect of the swap on a delta, pp: the variant's value minus ours (T68's ``Vi minus V0``)."""
    return float(d_variant) - float(d_ours)


def pct_change(x_ours: float, x_variant: float) -> float:
    """``100 (variant / ours - 1)``, the change of a rotor quantity in percent of ours."""
    return C5.pct(float(x_variant), float(x_ours))


def rotor_change(ours: dict, variant: dict) -> dict:
    """Power, torque and thrust change in percent of ours."""
    return {"dP": pct_change(ours["power"], variant["power"]), "dQ": pct_change(ours["torque"], variant["torque"]), "dT": pct_change(ours["thrust"], variant["thrust"])}


def share_of_gap(eff: float, d_ours: float, d_ref: float):
    """Share of the S5 gap ``d_ours - d_ref`` that the swap closes: ``-effect / gap`` (positive = toward the reference, T68's ``f_def`` sign).  ``None`` when ``|gap| <= RESOLUTION_PP``: not resolved (S5, L185 (1))."""
    gap = float(d_ours) - float(d_ref)
    if abs(gap) <= RESOLUTION_PP + 1e-9:  # float slack: -4.0 - -3.8 is 0.2 + 2e-16
        return None
    return -float(eff) / gap


def additivity_gate(band_effects: dict, whole: dict, limit: float = ADDITIVITY_LIMIT_PP) -> dict:
    """Sum of the four band effects minus the whole-twist effect, per channel; passes iff every |residual| <= ``limit``."""
    res = {k: float(sum(band_effects[n][k] for n in BAND_NAMES)) - float(whole[k]) for k in CHANNELS}
    return {"residual": res, "limit_pp": limit, "pass": bool(max(abs(v) for v in res.values()) <= limit)}


def reproduction_gate(measured: dict, limit: float = REPRODUCTION_LIMIT_PP) -> dict:
    """The flap / edge / whole-twist effects against L178 (f): the misses are the ``"<field> <channel>"`` entries whose difference exceeds ``limit``."""
    diff = {f: {k: float(measured[f][k]) - L178_F[f][k] for k in CHANNELS} for f in L178_F}
    misses = [f"{f} {k}" for f in L178_F for k in CHANNELS if abs(diff[f][k]) > limit]
    return {"diff": diff, "limit_pp": limit, "misses": misses, "pass": not misses}


def ccblade_mean(res_list) -> dict:
    """Mean over the azimuths of CCBlade's rotor integrals and the relative spread (max - min) / mean of each."""
    keys = ("power", "torque", "thrust")
    arr = {k: np.asarray([float(r[k]) for r in res_list]) for k in keys}
    return {"mean": {k: float(arr[k].mean()) for k in keys}, "spread_rel": {k: float((arr[k].max() - arr[k].min()) / arr[k].mean()) for k in keys}}


def deltas(flex: dict, rigid: dict) -> dict:
    """D1-D3 of rotor values in the SAME definition against the rigid twin of the same job (``K68.variant_deltas``)."""
    return K68.variant_deltas(flex, rigid)


def _variant_row(doc: dict, name: str, s5: dict, refs: dict) -> dict:
    rigid, v0 = doc["rigid"], doc["variants"]["V0_ours"]
    eff, chg, shr = {}, {}, {}
    for d in DEFINITIONS:
        key = "fed" if d == "nodal" else "ccb"  # the job's record: ``fed`` = nodal resultants, ``ccb`` = CCBlade's rotor integral
        d0, dv = deltas(v0[key], rigid[key]), deltas(doc["variants"][name][key], rigid[key])
        eff[d] = {k: effect(d0[k], dv[k]) for k in CHANNELS}
        chg[d] = rotor_change(v0[key], doc["variants"][name][key])
        shr[d] = {k: share_of_gap(eff[d][k], s5[d][k], refs[d][k]) for k in CHANNELS}
    return {"variant": name, "effect": eff, "change": chg, "share": shr}


def build_rows(doc: dict, s5: dict, refs: dict) -> list[dict]:
    """The table rows: one per RED row (F1, E1, W1-W3) and the inboard remainder, the whole-twist closure row and the sum of the four band effects.
    ``s5`` = our D of the S5 table (coupled run) per definition, ``refs`` = the q0 reference per definition: the gap a share is taken of."""
    rows = []
    for rid, vname, band in ROWS:
        r = _variant_row(doc, vname, s5, refs)
        rows.append({"id": rid, "band": band, **r})
    by = {r["id"]: r for r in rows}
    sum_eff = {d: {k: sum(by[n]["effect"][d][k] for n in BAND_NAMES) for k in CHANNELS} for d in DEFINITIONS}
    sum_chg = {d: {c: sum(by[n]["change"][d][c] for n in BAND_NAMES) for c in ("dP", "dQ", "dT")} for d in DEFINITIONS}
    sum_shr = {d: {k: share_of_gap(sum_eff[d][k], s5[d][k], refs[d][k]) for k in CHANNELS} for d in DEFINITIONS}
    rows.append({"id": SUM_ROW, "band": "four bands, added", "variant": "sum", "effect": sum_eff, "change": sum_chg, "share": sum_shr})
    return rows


def gaps(doc: dict, s5: dict, refs: dict) -> dict:
    """Per definition and channel: the S5 gap of the coupled run (ours - q0), the gap of the replay V0 (what the instrument starts from), their difference (the replay closure) and whether the S5 gap is resolved (> 0.2 pp)."""
    out = {}
    for d in DEFINITIONS:
        key = "fed" if d == "nodal" else "ccb"
        d0 = deltas(doc["variants"]["V0_ours"][key], doc["rigid"][key])
        out[d] = {k: {"s5_gap": s5[d][k] - refs[d][k], "replay_gap": d0[k] - refs[d][k], "replay_minus_s5": d0[k] - s5[d][k], "resolved": abs(s5[d][k] - refs[d][k]) > RESOLUTION_PP + 1e-9} for k in CHANNELS}
    return out


def _f(x, nd=4) -> str:
    return "n/r" if x is None else f"{x:+.{nd}f}"


def render_table(rows: list[dict]) -> str:
    """Markdown: (A) the effect on D1-D3 in both definitions and on rotor power / torque / thrust, (B) the CCBlade rotor changes, (C) the share of the row's own S5 gap; ``n/r`` = the gap is at most 0.2 pp, not resolved."""
    A = ["| row | band | dD1 nodal | dD2 nodal | dD3 nodal | dD1 CCBlade | dD2 CCBlade | dD3 CCBlade | dP nodal % | dQ nodal % | dT nodal % |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    B = ["| row | dP CCBlade % | dQ CCBlade % | dT CCBlade % |", "|---|---|---|---|"]
    C = ["| row | share D1 nodal | share D2 nodal | share D3 nodal | share D1 CCBlade | share D2 CCBlade | share D3 CCBlade |", "|---|---|---|---|---|---|---|"]
    for r in rows:
        e, c, s = r["effect"], r["change"], r["share"]
        A.append(f"| {r['id']} | {r['band']} | " + " | ".join(_f(e["nodal"][k]) for k in CHANNELS) + " | " + " | ".join(_f(e["ccb"][k]) for k in CHANNELS) + " | " + " | ".join(_f(c["nodal"][k], 3) for k in ("dP", "dQ", "dT")) + " |")
        B.append(f"| {r['id']} | " + " | ".join(_f(c["ccb"][k], 3) for k in ("dP", "dQ", "dT")) + " |")
        C.append(f"| {r['id']} | " + " | ".join(_f(s["nodal"][k], 3) for k in CHANNELS) + " | " + " | ".join(_f(s["ccb"][k], 3) for k in CHANNELS) + " |")
    return "\n".join(["Effect of the swap on D (pp of rigid; variant minus ours) and on the rotor quantities (% of ours):", "", *A, "", "Rotor changes in CCBlade's integral (% of ours):", "", *B, "",
                      "Share of the S5 gap of D (production minus q0) the swap closes (positive = toward q0; n/r = gap <= 0.2 pp, not resolved, S5 L185 (1)):", "", *C, ""])


# ------------------------------------------------------------------------------------------------------------
# the participant run
# ------------------------------------------------------------------------------------------------------------
def _stamper():
    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:6.1f} s] {msg}", flush=True)

    return stamp


def run_job(a, stamp) -> dict:
    proof = {m: SP.import_proof(m, a.snap_src) for m in ("aeroelast", "_aeroelast", "aeroelast.solvers.bem.force_projection")}  # FIRST: the tools below edit sys.path
    import l5tw_t5d_defs as D
    import l5tw_t5d_core as C
    import l5tw_t5f_core as F5
    import l5tw_t136_pin as PIN
    import l5tw_t58_axial as T58
    import l5tw_t65_nodal as N65

    part, _cfg = PIN.build_participant(a.run, T58.build_participant)  # T136: a stored case without the key read the ring
    xp = np.asarray(part._ref_coords, float)
    of = json.load(open(a.of))
    stored = json.load(open(K68.T23_RIGID))
    omega = float(stored["omega_rad_s"])
    azs = np.arange(0.0, 360.0, 15.0)
    mz = np.load(a.means)
    X, U = mz["X"], mz["U"]
    idx = T58.match_nodes(xp, X)
    up0 = U[idx]
    rot = C.cone_rotation(SP.PRECONE_DEG)
    xb = K68.CENTER + (xp - K68.CENTER) @ rot  # straight blade frame
    ub0 = up0 @ rot
    sup = np.linalg.norm(U, axis=1) > 0.0
    xs, us = F5.blade_frame_fields(X[sup], U[sup], SP.PRECONE_DEG)
    kp = np.asarray(of["sets"]["stored"]["flex"]["kp"])
    pr = D.ours_profiles(xs, us, kp)
    z_node = xb[:, 2]
    centre_xy = D.ref_axis_mesh_xy(kp, z_node) + np.column_stack([-K68.interp_table(z_node, pr["z"], pr["edge"]), K68.interp_table(z_node, pr["z"], pr["flap"])])
    rel = (xb + ub0)[:, :2] - centre_xy
    sense = float(part._twist_mesh_to_bem)
    ref_twist_deg = np.degrees(np.asarray(part._ref_twist, float))
    z_k = np.asarray(part._ref_r, float) - C5.R_HUB
    rr_k = np.asarray(part._ref_r, float) / C5.R_ROTOR
    masks = band_masks(rr_k)
    stamp("strips per band: " + json.dumps({n: int(m.sum()) for n, m in masks.items()}))

    def handoffs(up) -> dict:
        r_def, tw = part._compute_deformed_geometry(up)
        pre, swp = part._compute_deformed_prebend(up), part._compute_deformed_presweep(up)
        return {"r_def": np.asarray(r_def, float), "omega_deg": C5.elastic_twist_mesh_deg(np.degrees(np.asarray(tw, float)), ref_twist_deg, sense),
                "prebend": None if pre is None else np.asarray(pre, float), "presweep": None if swp is None else np.asarray(swp, float)}

    def evaluate(up) -> dict:
        """Single-blade nodal means over the azimuths (x 3 blades, T65) and CCBlade's rotor integrals (mean over the azimuths) of the displacement ``up`` as fed."""
        tq, th, ccb = [], [], []
        for az in azs:
            part._partner_theta = np.radians(az)
            f, res = part._compute_forces(up)
            n = N65.nodal_resultants(xp, up, f)
            tq.append(n["torque"]), th.append(n["thrust"])
            ccb.append({"power": float(res.power), "torque": float(res.torque), "thrust": float(res.thrust)})
        cm = ccblade_mean(ccb)
        return {"fed": N65.rotor_values(float(np.mean(tq)), float(np.mean(th)), omega), "ccb": cm["mean"], "ccb_spread_rel": cm["spread_rel"]}

    zeros = np.zeros_like(up0)
    rigid = evaluate(zeros)
    stamp(f"rigid twin: nodal {rigid['fed']} CCBlade {rigid['ccb']} (azimuth spread {rigid['ccb_spread_rel']})")
    v0 = evaluate(up0)
    h0 = handoffs(up0)
    stamp(f"V0 replay of our mean field: nodal {v0['fed']} CCBlade {v0['ccb']} (azimuth spread {v0['ccb_spread_rel']})")
    t65 = json.load(open(K68.T65_TABLE))
    gates = {}
    for dname, key in (("nodal", "fed"), ("ccb", "ccb")):
        flex65, rigid65 = t65["values"]["flex"][dname], t65["values"]["rigid"][dname]
        d_v0, d65 = deltas(v0[key], rigid[key]), deltas(flex65, rigid65)
        vals = {k: v0[key][k] / flex65[k] - 1.0 for k in ("power", "torque", "thrust")}
        dpp = {k: d_v0[k] - d65[k] for k in CHANNELS}
        gates[f"G-T73a replay closure {dname}"] = {"values_rel": vals, "limit_rel": GATE_REPLAY_REL, "D_pp": dpp, "limit_pp": GATE_REPLAY_PP,
                                                   "pass": bool(max(abs(v) for v in vals.values()) <= GATE_REPLAY_REL and max(abs(v) for v in dpp.values()) <= GATE_REPLAY_PP)}
        g_rig = {k: rigid[key][k] / rigid65[k] - 1.0 for k in ("power", "torque", "thrust")}
        gates[f"G-T73c rigid twin {dname} against T65"] = {"values_rel": g_rig, "limit_rel": GATE_RIGID_REL, "pass": bool(max(abs(v) for v in g_rig.values()) <= GATE_RIGID_REL)}
    stamp(f"gates: {json.dumps({k: v['pass'] for k, v in gates.items()})}")

    valid = np.abs(h0["omega_deg"]) > 0.0  # strips whose ring read exists (a strip with no ring keeps its reference twist: omega 0)
    z_ring = np.array([float(xb[np.asarray(r, int), 2].mean()) if len(r) >= 3 else z_k[k] for k, r in enumerate(part._strip_ring_indices)])
    if not np.all(np.diff(z_ring[valid]) > 0):
        raise SystemExit("the ring heights of the strips with a ring read are not increasing")
    z_tw = np.concatenate([[0.0], z_ring[valid]])
    c_ring = np.array([(xb + ub0)[np.asarray(r, int), :2].mean(axis=0) if len(r) >= 3 else np.full(2, np.nan) for r in part._strip_ring_indices])
    ok_ring = np.isfinite(c_ring[:, 0])
    centroid_xy = np.column_stack([np.interp(z_node, z_ring[ok_ring], c_ring[ok_ring, 0]), np.interp(z_node, z_ring[ok_ring], c_ring[ok_ring, 1])])
    rel_tw = (xb + ub0)[:, :2] - centroid_xy
    probe_deg = 0.3
    probe_tab = np.concatenate([[0.0], np.full(int(valid.sum()), probe_deg)])
    up_probe = (ub0 + K68.rigid_increment(rel_tw, np.radians(K68.interp_table(z_node, z_tw, probe_tab)), np.zeros((len(z_node), 3)))) @ rot.T
    h_probe = handoffs(up_probe)
    gain = np.ones(len(z_k))
    gain[valid] = (h_probe["omega_deg"][valid] - h0["omega_deg"][valid]) / probe_deg
    if not (np.all(gain[valid] > 0.5) and np.all(gain[valid] < 1.5)):
        raise SystemExit(f"estimator gain out of range: {gain[valid].min()} .. {gain[valid].max()}")
    stamp(f"ring-estimator gain per strip (probe {probe_deg} deg): min {gain[valid].min():.4f} max {gain[valid].max():.4f}")

    s = of["sets"]["carrier_fo"]
    z_qp = np.asarray(of["sets"]["stored"]["flex"]["z_qp"], float)
    tab_flap = np.asarray(s["flex"]["bd"]["flap"], float) - K68.interp_table(z_qp, pr["z"], pr["flap"])
    tab_edge = np.asarray(s["flex"]["bd"]["edge"], float) - K68.interp_table(z_qp, pr["z"], pr["edge"])
    om_of = np.interp(z_k, z_qp, np.asarray(s["flex"]["bd"]["rdzr_deg"], float))

    def build(which, d_om_use) -> np.ndarray:
        dfl = K68.interp_table(z_node, z_qp, tab_flap) if "flap" in which else np.zeros(len(z_node))
        ded = K68.interp_table(z_node, z_qp, tab_edge) if "edge" in which else np.zeros(len(z_node))
        dw = np.radians(K68.interp_table(z_node, z_tw, np.concatenate([[0.0], d_om_use[valid]]))) if "twist" in which else np.zeros(len(z_node))
        inc = K68.rigid_increment(rel_tw, dw, np.zeros((len(z_node), 3))) + K68.rigid_increment(rel, np.zeros(len(z_node)), K68.bd_to_mesh(dfl, ded, np.zeros(len(z_node))))
        return (ub0 + inc) @ rot.T

    def converge_twist(target_deg) -> tuple[np.ndarray, list]:
        """T68 run 5 (README 3.4) for a target: the rotation increments are divided by the measured estimator gain and corrected by the measured residual of the fed twist (hand-off only, no BEM evaluation) until it is
        below 0.004 deg or 6 passes; the 0.01 deg gate is unchanged."""
        d_use, hist = np.where(valid, (target_deg - h0["omega_deg"]) / gain, 0.0), []
        for it in range(7):
            up = build(("twist",), d_use)
            res = np.where(valid, target_deg - handoffs(up)["omega_deg"], 0.0)
            hist.append(float(np.abs(res).max()))
            if hist[-1] <= 0.004 or it == 6:
                return up, hist
            d_use = d_use + res / gain
        raise AssertionError("unreachable")

    variants = {"V0_ours": {"fed": v0["fed"], "ccb": v0["ccb"], "ccb_spread_rel": v0["ccb_spread_rel"]}}
    plan = [("flap", ("flap",), None), ("edge", ("edge",), None), ("twist_whole", ("twist",), np.ones(len(z_k), bool))] + [(f"twist_{n}", ("twist",), masks[n]) for n in BAND_NAMES]
    for vname, which, mask in plan:
        if "twist" in which:
            target = masked_twist_target(h0["omega_deg"], om_of, mask)
            up, hist = converge_twist(target)
        else:
            up, hist, target = build(which, np.zeros(len(z_k))), None, None
        ev = evaluate(up)
        h = handoffs(up)
        rec = {"fed": ev["fed"], "ccb": ev["ccb"], "ccb_spread_rel": ev["ccb_spread_rel"], "omega_fed_deg": h["omega_deg"].tolist(),
               "handoff_change": {"prebend": None if h["prebend"] is None else (h["prebend"] - h0["prebend"]).tolist(), "presweep": None if h["presweep"] is None else (h["presweep"] - h0["presweep"]).tolist()}}
        if target is not None:
            rec["twist_target_deg"] = target[valid].tolist()
            rec["twist_convergence_max_residual_deg"] = hist
            rec["gate_twist"] = K68.gate_increment(h["omega_deg"][valid], target[valid], GATE_TWIST_DEG)
        variants[vname] = rec
        stamp(f"{vname}: D nodal {deltas(ev['fed'], rigid['fed'])} D CCBlade {deltas(ev['ccb'], rigid['ccb'])}" + ("" if target is None else f" twist gate {rec['gate_twist']['max_abs']:.4f} deg"))
    return {"config": {"run": str(a.run), "src": proof, "azimuths_deg": azs.tolist(), "omega_rad_s": omega, "means": str(a.means), "set": "carrier_fo", "of": str(a.of),
                       "note": "static replay of the mean field at every azimuth; nodal and CCBlade-integral definitions"},
            "bands": {"edges_rR": list(BAND_EDGES), "names": list(BAND_NAMES), "strip_rR": rr_k.tolist(), "strip_band": band_of(rr_k).tolist(), "valid_strip": valid.tolist(), "om_of_deg": om_of.tolist(), "ours_omega_deg": h0["omega_deg"].tolist(),
                      "estimator_gain": gain.tolist()},
            "gates": gates, "rigid": rigid, "variants": variants}


# ------------------------------------------------------------------------------------------------------------
# report
# ------------------------------------------------------------------------------------------------------------
def references(t65_table: Path, rebase_table: Path) -> tuple[dict, dict]:
    """The S5 D of our coupled run per definition (T65 table: flexible and rigid twin of the same definition) and the q0 reference of D1-D3 (the rebase table the other T68 reads use)."""
    t65 = json.load(open(t65_table))
    s5 = {d: deltas(t65["values"]["flex"][d], t65["values"]["rigid"][d]) for d in DEFINITIONS}
    rows = {r["id"]: r for r in json.load(open(rebase_table))["rows"]}
    q0 = {k: float(rows[k]["q0"]) for k in CHANNELS}
    return s5, {d: dict(q0) for d in DEFINITIONS}


def gates_of(doc: dict, rows: list[dict]) -> dict:
    """All gates of the product: the job's pipeline gates, the twist gate of every twist variant, the additivity gate and the reproduction gate."""
    out = {k: g["pass"] for k, g in doc["gates"].items()}
    for n, v in doc["variants"].items():
        if "gate_twist" in v:
            out[f"G-T73b twist {n}"] = v["gate_twist"]["pass"]
    by = {r["id"]: r for r in rows}
    out["G-T73 additivity"] = {d: additivity_gate({n: by[n]["effect"][d] for n in BAND_NAMES}, by["whole twist"]["effect"][d]) for d in DEFINITIONS}
    out["G-T73 reproduction (nodal, L178 f)"] = reproduction_gate({"flap": by["F1"]["effect"]["nodal"], "edge": by["E1"]["effect"]["nodal"], "twist": by["whole twist"]["effect"]["nodal"]})
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="the participant job")
    r.add_argument("--run", type=Path, required=True)
    r.add_argument("--means", type=Path, default=REPO / "logs/l5_twoway/t64/long/means.npz")
    r.add_argument("--of", type=Path, default=REPO / "logs/l5_twoway/t68/of_sets.json")
    r.add_argument("--snap-src", required=True, help="the src directory of the run's own snapshot: aeroelast must be imported from under it (exit 5 otherwise)")
    r.add_argument("--out", type=Path, required=True)
    p = sub.add_parser("report", help="render the table and the gates from the job's json (login node)")
    p.add_argument("--doc", type=Path, required=True)
    p.add_argument("--t65", type=Path, default=REPO / "logs/l5_twoway/t65/table.json")
    p.add_argument("--rebase", type=Path, default=REPO / "logs/l5_twoway/t64/long/rebase/table.json")
    p.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t73")
    a = ap.parse_args(argv)
    if a.cmd == "run":
        stamp = _stamper()
        doc = run_job(a, stamp)
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc))
        stamp(f"wrote {a.out}")
        return 0
    doc = json.load(open(a.doc))
    s5, refs = references(a.t65, a.rebase)
    rows = build_rows(doc, s5, refs)
    gates = gates_of(doc, rows)
    a.out.mkdir(parents=True, exist_ok=True)
    gp = gaps(doc, s5, refs)
    (a.out / "table.json").write_text(json.dumps({"rows": rows, "gates": gates, "s5_D": s5, "q0": refs["nodal"], "gaps": gp}, default=float))
    text = render_table(rows) + "\n## Gaps (pp of rigid: S5 coupled run, replay V0, their difference)\n\n" + json.dumps(gp, indent=1) + "\n\n## Gates\n\n" + json.dumps(gates, indent=1, default=float) + "\n"
    (a.out / "table.md").write_text(text)
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
