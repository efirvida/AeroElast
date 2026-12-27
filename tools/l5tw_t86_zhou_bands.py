"""L5 T86 (odd/tasks/l5-causal-study.md H.2 test 5, S5 S11; README ``logs/l5_twoway/t86/README.md``): the T73 recipe on the T71 (Zhou 0 / 0) field with OpenFAST's Zhou-configuration profiles.

The mean field of the T71 run (``logs/l5_twoway/t71/means.npz``, N20, tilt 0 / precone 0, straight structure, gravity ON) held fixed at 24 azimuths through the production participant of the run's own case, ONE field
at a time replaced by OpenFAST's (flap, edge, twist whole / by band; ``tools/l5tw_t73_bands.py`` bands, imported), the reference being the BeamDyn profiles of the T38 run ``flex_bem_lc`` (SONATA blade, Zhou
configuration, loose coupling, gravity off).  Definition: CCBlade's rotor integral only (the stored Z5 / +1.934 pp are in it; the nodal tools are coned-specific, T71 README 2).

    scripts/aeroenv.sh python tools/l5tw_t86_zhou_bands.py carrier                      # the profile table of flex_bem_lc + gate G-R -> logs/l5_twoway/t86/carrier.json (reads the 182 MB run.out)
    scripts/aeroenv.sh env PYTHONPATH=$SNAP/src IEA15_DECK_DIR=<deck> python tools/l5tw_t86_zhou_bands.py run --run <T71 run> --snap-src $SNAP/src --out logs/l5_twoway/t86/bands.json   # on a node, see scripts/slurm/l5_t86_zhou.sbatch
    scripts/aeroenv.sh python tools/l5tw_t86_zhou_bands.py report --doc logs/l5_twoway/t86/bands.json                       # table, gates and the pre-set reading -> table.json / table.md

Measurement only; nothing under ``src/`` is touched.  The pure helpers are tested in ``tools/tests/test_l5tw_t86_zhou_bands.py``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t68_instrument as K68  # noqa: E402
import l5tw_t68_span as SP  # noqa: E402
import l5tw_t73_bands as B73  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "logs/l5_twoway/t86"
PRECONE_DEG = 0.0  # Zhou configuration: cone and tilt zero, straight structure
BAND_EDGES, BAND_NAMES = B73.BAND_EDGES, B73.BAND_NAMES  # T73's bands, imported
PRED_W12 = (-1.5, -1.0)  # README 3, P1 (H.2 test 5, quoted): W1 + W2 move the thrust delta, pp of rigid
PRED_FLAP = (-0.3, -0.2)  # README 3, P2
PARTLY_W12 = (-3.0, -0.5)  # README 6: a factor 2 either way of the band
PARTLY_FLAP = (-0.6, -0.1)
NEEDED_VARIANTS = ("twist_W1", "twist_W2")  # the variants P1 needs (README 6)
T_REV = 60.0 / 7.56
N_WINDOWS = 794  # last whole revolution of the T71 run, 52.07-60.00 s
READBACK_REL, READBACK_DEG, READBACK_AXIS = 1e-6, 1e-6, 1e-9  # README 5, G-R
SPLIT_TOL_OF, SPLIT_TOL_OURS = 0.0005, 0.001  # README 5, G-R: the quoted -13.477 / -7.058 pp and +1.934 / +0.211 pp
QUOTED_OF_D, QUOTED_SPLIT = {"D1": -7.058, "D3": -13.477}, {"D1": 0.211, "D3": 1.934}
RUN_OUT = Path("/scratch/leahk/eduardo.donestevez/l5_twoway/t38/flex_bem_lc/run.out")
CHANNELS = B73.CHANNELS


# ------------------------------------------------------------------------------------------------------------
# the reading rule (README 6)
# ------------------------------------------------------------------------------------------------------------
def in_band(x: float, band: tuple) -> bool:
    """Closed interval ``band = (lo, hi)``; NaN is outside."""
    return bool(band[0] <= x <= band[1])


def classify_reading(x1: float, x2: float, gates_pass: bool) -> str:
    """The pre-set class of ``x1`` (W1 + W2 effect on D3) and ``x2`` (flap effect on D3), pp: confirmed = both inside their bands; partly = exactly one inside, or neither inside but both inside the factor-2
    ranges (which are negative); not confirmed = otherwise; not decided = a gate that guards the reading failed."""
    if not gates_pass:
        return "not decided"
    a, b = in_band(x1, PRED_W12), in_band(x2, PRED_FLAP)
    if a and b:
        return "confirmed"
    if a or b or (in_band(x1, PARTLY_W12) and in_band(x2, PARTLY_FLAP)):
        return "partly"
    return "not confirmed"


# ------------------------------------------------------------------------------------------------------------
# stored numbers
# ------------------------------------------------------------------------------------------------------------
def openfast_split(ours: dict, flex: dict, rigid: dict) -> dict:
    """OpenFAST's flexible-minus-rigid D (% of rigid; ``flex`` / ``rigid`` = the ``last`` records of T38 ``means.json``), the part ours minus OpenFAST, and the arithmetic gate of README 5 against the
    quoted -13.477 / -7.058 pp (0.0005) and +1.934 / +0.211 pp (0.001).  ``ours`` = D1-D3 of the T71 run."""
    of = {"D1": C5.delta_pct(flex["power_MW"], rigid["power_MW"]), "D2": C5.delta_pct(flex["torque_MNm"], rigid["torque_MNm"]), "D3": C5.delta_pct(flex["thrust_MN"], rigid["thrust_MN"])}
    diff = {k: float(ours[k]) - of[k] for k in CHANNELS}
    ok = all(abs(of[k] - QUOTED_OF_D[k]) <= SPLIT_TOL_OF for k in QUOTED_OF_D) and all(abs(diff[k] - QUOTED_SPLIT[k]) <= SPLIT_TOL_OURS for k in QUOTED_SPLIT)
    return {"of": of, "ours_minus_of": diff, "gate": {"pass": bool(ok), "quoted_of": QUOTED_OF_D, "quoted_split": QUOTED_SPLIT, "tol_of_pp": SPLIT_TOL_OF, "tol_split_pp": SPLIT_TOL_OURS}}


def last_revolution_means(cols: dict, t_rev: float, t_end: float, n_expected: int) -> dict:
    """Mean thrust / torque / power (SI) of the per-window csv over the whole revolution ending at ``t_end``; refuses another window count than ``n_expected`` (T71: 794 windows)."""
    m = C5.rev_mask(cols["Time [s]"], t_end, t_rev, 0)
    if int(m.sum()) != n_expected:
        raise ValueError(f"{int(m.sum())} windows in the last revolution, expected {n_expected}")
    return {"thrust": float(cols["Thrust [N]"][m].mean()), "torque": float(cols["Torque [N.m]"][m].mean()), "power": float(cols["Power [W]"][m].mean())}


# ------------------------------------------------------------------------------------------------------------
# the gates (README 5)
# ------------------------------------------------------------------------------------------------------------
def closure_gate(v0: dict, rigid_replay: dict, flex_stored: dict, rigid_stored: dict) -> dict:
    """G-C: the replay V0 against the stored flexible values (0.2 %, the T73 G-T73a limits) and the D of V0 (replay twin) against the stored D (0.2 pp)."""
    vals = {k: v0[k] / flex_stored[k] - 1.0 for k in ("power", "torque", "thrust")}
    d_v0, d_st = B73.deltas(v0, rigid_replay), B73.deltas(flex_stored, rigid_stored)
    dpp = {k: d_v0[k] - d_st[k] for k in CHANNELS}
    ok = max(abs(v) for v in vals.values()) <= B73.GATE_REPLAY_REL and max(abs(v) for v in dpp.values()) <= B73.GATE_REPLAY_PP
    return {"values_rel": vals, "limit_rel": B73.GATE_REPLAY_REL, "D_pp": dpp, "limit_pp": B73.GATE_REPLAY_PP, "pass": bool(ok)}


def rigid_gate(rigid_replay: dict, rigid_stored: dict) -> dict:
    """G-T: the replay with zero displacement against the stored rigid twin of the T71 job (1e-4 relative, T73 G-T73c)."""
    vals = {k: rigid_replay[k] / rigid_stored[k] - 1.0 for k in ("power", "torque", "thrust")}
    return {"values_rel": vals, "limit_rel": B73.GATE_RIGID_REL, "pass": bool(max(abs(v) for v in vals.values()) <= B73.GATE_RIGID_REL)}


def readback_gate(of: dict, stored: dict, kp_ref, zqp_ref) -> dict:
    """G-R: what ``of_means`` returns for ``flex_bem_lc`` against the stored T38 ``last`` record (rotor, tips within 1e-6 relative, tip rotation 1e-6 deg, the sample count) and ``kp`` / ``z_qp`` against the
    T68 set (1e-9).  ``misses`` names every quantity that fails."""
    pairs = {"thrust_MN": (of["rotor"]["thrust_MN"], stored["thrust_MN"]), "power_MW": (of["rotor"]["power_MW"], stored["power_MW"]), "torque_MNm": (of["rotor"]["torque_MNm"], stored["torque_MNm"]),
             "tip_flap_m": (of["tip"]["TDxr"], stored["tip_flap_m"]), "tip_edge_m": (of["tip"]["TDyr"], stored["tip_edge_m"])}
    misses, diff = [], {}
    for k, (a, b) in pairs.items():
        diff[k] = float(a) / float(b) - 1.0
        if abs(diff[k]) > READBACK_REL:
            misses.append(k)
    diff["tip_twist_deg"] = float(of["tip_rdzr_deg"]) - float(stored["tip_twist_deg"])
    if abs(diff["tip_twist_deg"]) > READBACK_DEG:
        misses.append("tip_twist_deg")
    if int(of["n_samples"]) != int(stored["n"]):
        misses.append("n_samples")
    for k, a, b in (("kp", of["kp"], kp_ref), ("z_qp", of["z_qp"], zqp_ref)):
        a, b = np.asarray(a, float), np.asarray(b, float)
        diff[k] = float(np.abs(a - b).max()) if a.shape == b.shape else float("inf")
        if not diff[k] <= READBACK_AXIS:
            misses.append(k)
    return {"pass": not misses, "misses": misses, "diff": diff, "limits": {"rel": READBACK_REL, "deg": READBACK_DEG, "axis": READBACK_AXIS}}


def gates_pass(doc: dict, readback_ok: bool) -> bool:
    """Every gate that guards the reading (README 6): G-R, the job's G-C / G-T gates, and G-W of the variants P1 needs (a failed G-W of another variant is reported, it does not withdraw the reading)."""
    if not readback_ok or not all(g["pass"] for g in doc["gates"].values()):
        return False
    return all(v in doc["variants"] and doc["variants"][v]["gate_twist"]["pass"] for v in NEEDED_VARIANTS)


# ------------------------------------------------------------------------------------------------------------
# rows (CCBlade integral only)
# ------------------------------------------------------------------------------------------------------------
def ccb_rows(doc: dict, s5: dict, of_d: dict) -> list[dict]:
    """T73's table rows in CCBlade's integral: effect on D1-D3 (variant minus V0, pp of rigid), rotor change (% of V0), and the share of the gap ours (``s5`` = the stored T71 D) minus OpenFAST (``of_d``)
    that the swap closes (positive = toward OpenFAST; ``None`` when the gap is at most 0.2 pp, S5 L185 (1)); plus the sum of the four band effects."""
    rigid, v0 = doc["rigid"], doc["variants"]["V0_ours"]["ccb"]
    d0 = B73.deltas(v0, rigid)
    rows = []
    for rid, vname, band in B73.ROWS:
        v = doc["variants"][vname]["ccb"]
        dv = B73.deltas(v, rigid)
        eff = {k: B73.effect(d0[k], dv[k]) for k in CHANNELS}
        rows.append({"id": rid, "band": band, "variant": vname, "effect": eff, "change": B73.rotor_change(v0, v), "share": {k: B73.share_of_gap(eff[k], s5[k], of_d[k]) for k in CHANNELS}})
    by = {r["id"]: r for r in rows}
    s_eff = {k: sum(by[n]["effect"][k] for n in BAND_NAMES) for k in CHANNELS}
    s_chg = {c: sum(by[n]["change"][c] for n in BAND_NAMES) for c in ("dP", "dQ", "dT")}
    rows.append({"id": B73.SUM_ROW, "band": "four bands, added", "variant": "sum", "effect": s_eff, "change": s_chg, "share": {k: B73.share_of_gap(s_eff[k], s5[k], of_d[k]) for k in CHANNELS}})
    return rows


def reading_inputs(rows: list[dict]) -> tuple[float, float]:
    """``(x1, x2)`` of README 6: W1 + W2 and the flap effect on D3 (thrust delta)."""
    by = {r["id"]: r for r in rows}
    return by["W1"]["effect"]["D3"] + by["W2"]["effect"]["D3"], by["F1"]["effect"]["D3"]


def _f(x, nd=4) -> str:
    return "n/r" if x is None else f"{x:+.{nd}f}"


def render_rows(rows: list[dict]) -> str:
    A = ["| row | band | dD1 power | dD2 torque | dD3 thrust | dP % | dQ % | dT % |", "|---|---|---|---|---|---|---|---|"]
    C = ["| row | share D1 | share D2 | share D3 (thrust, the +1.934 pp part) |", "|---|---|---|---|"]
    for r in rows:
        e, c, s = r["effect"], r["change"], r["share"]
        A.append(f"| {r['id']} | {r['band']} | " + " | ".join(_f(e[k]) for k in CHANNELS) + " | " + " | ".join(_f(c[k], 3) for k in ("dP", "dQ", "dT")) + " |")
        C.append(f"| {r['id']} | " + " | ".join(_f(s[k], 3) for k in CHANNELS) + " |")
    return "\n".join(["Effect of the swap on D (CCBlade integral; pp of rigid; variant minus ours) and on the rotor quantities (% of ours); N20, ONE mesh:", "", *A, "",
                      "Share of the gap ours (T71 stored) minus OpenFAST (flex_bem_lc / rigid_bem_lc) that the swap closes (positive = toward OpenFAST; n/r = gap <= 0.2 pp, S5 L185 (1)):", "", *C, ""])


# ------------------------------------------------------------------------------------------------------------
# the carrier: OpenFAST's Zhou-configuration profiles
# ------------------------------------------------------------------------------------------------------------
def cmd_carrier(a) -> int:
    import l5tw_t5d_defs as D

    of = D.of_means(a.run_out)
    stored = json.load(open(a.means38))["flex_bem_lc"]["last"]
    sets = json.load(open(a.sets68))["sets"]["stored"]["flex"]
    gate = readback_gate(of, stored, kp_ref=sets["kp"], zqp_ref=sets["z_qp"])
    sha = hashlib.sha256(a.run_out.read_bytes()).hexdigest()
    doc = {"source": str(a.run_out), "sha256_run_out": sha, "case": "T38 flex_bem_lc (OpenFAST v5.0.0 DP, SONATA BeamDyn, tilt 0, precone 0, gravity off, loose DT 0.01)", "n_samples": of["n_samples"],
           "kp": of["kp"], "z_qp": of["z_qp"], "tip": of["tip"], "tip_rdzr_deg": of["tip_rdzr_deg"], "rotor": of["rotor"], "bd": of["bd"], "gate": gate}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc))
    print(f"carrier: {a.run_out} sha256 {sha[:12]}.., {of['n_samples']} samples, tip flap {of['tip']['TDxr']:.4f} m, edge {of['tip']['TDyr']:.4f} m, tip rotation {of['tip_rdzr_deg']:.4f} deg")
    print(f"G-R read back: {'PASS' if gate['pass'] else 'FAIL ' + str(gate['misses'])}; diffs {json.dumps(gate['diff'])}")
    return 0 if gate["pass"] else 3


# ------------------------------------------------------------------------------------------------------------
# the participant run (copy of the job function of tools/l5tw_t73_bands.py adapted to this configuration)
# ------------------------------------------------------------------------------------------------------------
def stored_t71(run: Path, zhou_json: Path, rigid_json: Path) -> dict:
    """The stored flexible (csv, last revolution) and rigid values of the T71 job in SI, and the check of the flexible thrust / power against ``zhou.json`` (1e-9 relative)."""
    flex = last_revolution_means(C5.read_csv_columns(run / "bem_fsi_results" / "bem_report.csv"), T_REV, 60.0, N_WINDOWS)
    rj = json.load(open(rigid_json))
    rigid = {"thrust": float(rj["thrust_N"]), "torque": float(rj["torque_Nm"]), "power": float(rj["power_W"])}
    rows = {r["q"]: r["ours"] for r in json.load(open(zhou_json))["rows"]}
    ref = {"thrust": rows["thrust MN, flexible (last-revolution mean)"] * 1e6, "power": rows["power MW, flexible"] * 1e6}
    diff = {k: flex[k] / ref[k] - 1.0 for k in ref}
    return {"flex": flex, "rigid": rigid, "D": B73.deltas(flex, rigid), "zhou_json_diff": diff, "zhou_json_pass": bool(max(abs(v) for v in diff.values()) <= 1e-9)}


def run_job(a, stamp) -> dict:
    proof = {m: SP.import_proof(m, a.snap_src) for m in ("aeroelast", "_aeroelast", "aeroelast.solvers.bem.force_projection")}  # FIRST: the tools below edit sys.path
    import l5tw_t5d_defs as D
    import l5tw_t5d_core as C
    import l5tw_t5f_core as F5
    import l5tw_t136_pin as PIN
    import l5tw_t58_axial as T58

    part, _cfg = PIN.build_participant(a.run, T58.build_participant)  # T136: a stored case without the key read the ring
    xp = np.asarray(part._ref_coords, float)
    car = json.load(open(a.carrier))
    if not car["gate"]["pass"]:
        raise SystemExit("G-R failed in carrier.json: the replay is not read")
    st = stored_t71(a.run, a.zhou, a.rigid)
    stamp(f"stored T71 flexible (csv, {N_WINDOWS} windows): {st['flex']}; rigid twin {st['rigid']}; vs zhou.json {st['zhou_json_diff']}")
    azs = np.arange(0.0, 360.0, 15.0)
    mz = np.load(a.means)
    X, U = mz["X"], mz["U"]
    idx = T58.match_nodes(xp, X)
    up0 = U[idx]
    rot = C.cone_rotation(PRECONE_DEG)  # identity: straight structure
    xb = K68.CENTER + (xp - K68.CENTER) @ rot
    ub0 = up0 @ rot
    sup = np.linalg.norm(U, axis=1) > 0.0
    xs, us = F5.blade_frame_fields(X[sup], U[sup], PRECONE_DEG)
    kp = np.asarray(car["kp"], float)
    pr = D.ours_profiles(xs, us, kp)
    z_node = xb[:, 2]
    centre_xy = D.ref_axis_mesh_xy(kp, z_node) + np.column_stack([-K68.interp_table(z_node, pr["z"], pr["edge"]), K68.interp_table(z_node, pr["z"], pr["flap"])])
    rel = (xb + ub0)[:, :2] - centre_xy
    sense = float(part._twist_mesh_to_bem)
    ref_twist_deg = np.degrees(np.asarray(part._ref_twist, float))
    z_k = np.asarray(part._ref_r, float) - C5.R_HUB
    rr_k = np.asarray(part._ref_r, float) / C5.R_ROTOR
    masks = B73.band_masks(rr_k)
    stamp("strips per band: " + json.dumps({n: int(m.sum()) for n, m in masks.items()}))

    def handoffs(up) -> dict:
        r_def, tw = part._compute_deformed_geometry(up)
        pre, swp = part._compute_deformed_prebend(up), part._compute_deformed_presweep(up)
        return {"r_def": np.asarray(r_def, float), "omega_deg": C5.elastic_twist_mesh_deg(np.degrees(np.asarray(tw, float)), ref_twist_deg, sense),
                "prebend": None if pre is None else np.asarray(pre, float), "presweep": None if swp is None else np.asarray(swp, float)}

    def evaluate(up) -> dict:
        """CCBlade's rotor integrals (mean over the azimuths) of the displacement ``up`` as fed."""
        ccb = []
        for az in azs:
            part._partner_theta = np.radians(az)
            _f, res = part._compute_forces(up)
            ccb.append({"power": float(res.power), "torque": float(res.torque), "thrust": float(res.thrust)})
        cm = B73.ccblade_mean(ccb)
        return {"ccb": cm["mean"], "ccb_spread_rel": cm["spread_rel"]}

    rigid = evaluate(np.zeros_like(up0))
    stamp(f"rigid twin: CCBlade {rigid['ccb']} (azimuth spread {rigid['ccb_spread_rel']})")
    v0 = evaluate(up0)
    h0 = handoffs(up0)
    stamp(f"V0 replay of our mean field: CCBlade {v0['ccb']} (azimuth spread {v0['ccb_spread_rel']})")
    gates = {"G-C stored flexible read (csv vs zhou.json, 1e-9)": {"diff": st["zhou_json_diff"], "pass": st["zhou_json_pass"]},
             "G-C no-swap closure": closure_gate(v0["ccb"], rigid["ccb"], st["flex"], st["rigid"]), "G-T rigid twin against the stored twin of the T71 job": rigid_gate(rigid["ccb"], st["rigid"])}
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

    z_qp = np.asarray(car["z_qp"], float)
    tab_flap = np.asarray(car["bd"]["flap"], float) - K68.interp_table(z_qp, pr["z"], pr["flap"])
    tab_edge = np.asarray(car["bd"]["edge"], float) - K68.interp_table(z_qp, pr["z"], pr["edge"])
    om_of = np.interp(z_k, z_qp, np.asarray(car["bd"]["rdzr_deg"], float))

    def build(which, d_om_use) -> np.ndarray:
        dfl = K68.interp_table(z_node, z_qp, tab_flap) if "flap" in which else np.zeros(len(z_node))
        ded = K68.interp_table(z_node, z_qp, tab_edge) if "edge" in which else np.zeros(len(z_node))
        dw = np.radians(K68.interp_table(z_node, z_tw, np.concatenate([[0.0], d_om_use[valid]]))) if "twist" in which else np.zeros(len(z_node))
        inc = K68.rigid_increment(rel_tw, dw, np.zeros((len(z_node), 3))) + K68.rigid_increment(rel, np.zeros(len(z_node)), K68.bd_to_mesh(dfl, ded, np.zeros(len(z_node))))
        return (ub0 + inc) @ rot.T

    def converge_twist(target_deg) -> tuple[np.ndarray, list]:
        """T68 run 5 (README 3.4) for a target, as in T73: the rotation increments are divided by the measured estimator gain and corrected by the measured residual of the fed twist until it is below 0.004 deg or 6 passes."""
        d_use, hist = np.where(valid, (target_deg - h0["omega_deg"]) / gain, 0.0), []
        for it in range(7):
            up = build(("twist",), d_use)
            res = np.where(valid, target_deg - handoffs(up)["omega_deg"], 0.0)
            hist.append(float(np.abs(res).max()))
            if hist[-1] <= 0.004 or it == 6:
                return up, hist
            d_use = d_use + res / gain
        raise AssertionError("unreachable")

    variants = {"V0_ours": {"ccb": v0["ccb"], "ccb_spread_rel": v0["ccb_spread_rel"]}}
    plan = [("flap", ("flap",), None), ("edge", ("edge",), None), ("twist_whole", ("twist",), np.ones(len(z_k), bool))] + [(f"twist_{n}", ("twist",), masks[n]) for n in BAND_NAMES]
    for vname, which, mask in plan:
        if "twist" in which:
            target = B73.masked_twist_target(h0["omega_deg"], om_of, mask)
            up, hist = converge_twist(target)
        else:
            up, hist, target = build(which, np.zeros(len(z_k))), None, None
        ev = evaluate(up)
        h = handoffs(up)
        rec = {"ccb": ev["ccb"], "ccb_spread_rel": ev["ccb_spread_rel"], "omega_fed_deg": h["omega_deg"].tolist(),
               "handoff_change": {"prebend": None if h["prebend"] is None else (h["prebend"] - h0["prebend"]).tolist(), "presweep": None if h["presweep"] is None else (h["presweep"] - h0["presweep"]).tolist()}}
        if target is not None:
            rec["twist_target_deg"] = target[valid].tolist()
            rec["twist_convergence_max_residual_deg"] = hist
            rec["gate_twist"] = K68.gate_increment(h["omega_deg"][valid], target[valid], B73.GATE_TWIST_DEG)
        variants[vname] = rec
        stamp(f"{vname}: D CCBlade {B73.deltas(ev['ccb'], rigid['ccb'])}" + ("" if target is None else f" twist gate {rec['gate_twist']['max_abs']:.4f} deg"))
    return {"config": {"run": str(a.run), "src": proof, "azimuths_deg": azs.tolist(), "means": str(a.means), "carrier": str(a.carrier), "precone_deg": PRECONE_DEG,
                       "note": "static replay of the T71 mean field at every azimuth, CCBlade integral; OpenFAST Zhou-configuration profiles (T38 flex_bem_lc) swapped one field at a time"},
            "bands": {"edges_rR": list(BAND_EDGES), "names": list(BAND_NAMES), "strip_rR": rr_k.tolist(), "strip_band": B73.band_of(rr_k).tolist(), "valid_strip": valid.tolist(), "om_of_deg": om_of.tolist(),
                      "ours_omega_deg": h0["omega_deg"].tolist(), "estimator_gain": gain.tolist()},
            "stored": st, "gates": gates, "rigid": rigid["ccb"], "rigid_spread_rel": rigid["ccb_spread_rel"], "variants": variants}


# ------------------------------------------------------------------------------------------------------------
# report
# ------------------------------------------------------------------------------------------------------------
def cmd_report(a) -> int:
    doc = json.load(open(a.doc))
    car = json.load(open(a.carrier))
    m38 = json.load(open(a.means38))
    st = doc["stored"]
    split = openfast_split(st["D"], m38["flex_bem_lc"]["last"], m38["rigid_bem_lc"]["last"])
    rows = ccb_rows(doc, st["D"], split["of"])
    by = {r["id"]: r for r in rows}
    gates = {k: g["pass"] for k, g in doc["gates"].items()}
    gates["G-R OpenFAST profiles read back"] = car["gate"]["pass"]
    gates["G-R split arithmetic (-13.477 / -7.058, +1.934 / +0.211)"] = split["gate"]["pass"]
    for n, v in doc["variants"].items():
        if "gate_twist" in v:
            gates[f"G-W twist {n}"] = v["gate_twist"]["pass"]
    add = B73.additivity_gate({n: by[n]["effect"] for n in BAND_NAMES}, by["whole twist"]["effect"])
    gates["G-A additivity (information for the reading, README 5)"] = add["pass"]
    ok = gates_pass(doc, readback_ok=bool(car["gate"]["pass"] and split["gate"]["pass"]))
    x1, x2 = reading_inputs(rows)
    cls = classify_reading(x1, x2, ok)
    sum3 = {k: by["F1"]["effect"][k] + by["E1"]["effect"][k] + by["whole twist"]["effect"][k] for k in CHANNELS}
    info = {"x1_w1_plus_w2_D3": x1, "x2_flap_D3": x2, "P1_band": PRED_W12, "P2_band": PRED_FLAP, "P1_in_band": in_band(x1, PRED_W12), "P2_in_band": in_band(x2, PRED_FLAP), "class": cls,
            "gates_that_guard_the_reading_pass": ok, "sum_flap_edge_whole_twist": sum3, "ours_minus_openfast": split["ours_minus_of"], "of_D": split["of"], "stored_ours_D": st["D"],
            "share_of_thrust_part_flap_edge_twist": {k: -sum3[k] / split["ours_minus_of"][k] for k in ("D3",)}, "additivity": add,
            "rigid_spread_rel": doc["rigid_spread_rel"], "v0_spread_rel": doc["variants"]["V0_ours"]["ccb_spread_rel"]}
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "table.json").write_text(json.dumps({"rows": rows, "gates": gates, "reading": info, "split": split, "gate_records": doc["gates"]}, default=float))
    text = render_rows(rows) + "\n## Reading (README 6, applied literally)\n\n" + json.dumps(info, indent=1, default=float) + "\n\n## Gates\n\n" + json.dumps(gates, indent=1) + "\n\n## Gate records\n\n" + json.dumps(doc["gates"], indent=1, default=float) + "\n"
    (a.out / "table.md").write_text(text)
    print(text)
    return 0


def _stamper():
    import time

    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:6.1f} s] {msg}", flush=True)

    return stamp


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("carrier", help="OpenFAST's Zhou-configuration profile table + gate G-R")
    c.add_argument("--run-out", type=Path, default=RUN_OUT)
    c.add_argument("--means38", type=Path, default=REPO / "logs/l5_twoway/t38/means.json")
    c.add_argument("--sets68", type=Path, default=REPO / "logs/l5_twoway/t68/of_sets.json")
    c.add_argument("--out", type=Path, default=OUT / "carrier.json")
    r = sub.add_parser("run", help="the participant job")
    r.add_argument("--run", type=Path, required=True)
    r.add_argument("--means", type=Path, default=REPO / "logs/l5_twoway/t71/means.npz")
    r.add_argument("--carrier", type=Path, default=OUT / "carrier.json")
    r.add_argument("--rigid", type=Path, default=REPO / "logs/l5_twoway/t71/rigid_zhou00_N20_t71.json")
    r.add_argument("--zhou", type=Path, default=REPO / "logs/l5_twoway/t71/zhou.json")
    r.add_argument("--snap-src", required=True, help="the src directory of the run's own snapshot: aeroelast must be imported from under it (exit 5 otherwise)")
    r.add_argument("--out", type=Path, required=True)
    p = sub.add_parser("report", help="table, gates and the pre-set reading from the job's json (login node)")
    p.add_argument("--doc", type=Path, default=OUT / "bands.json")
    p.add_argument("--carrier", type=Path, default=OUT / "carrier.json")
    p.add_argument("--means38", type=Path, default=REPO / "logs/l5_twoway/t38/means.json")
    p.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args(argv)
    if a.cmd == "carrier":
        return cmd_carrier(a)
    if a.cmd == "run":
        stamp = _stamper()
        doc = run_job(a, stamp)
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc))
        stamp(f"wrote {a.out}")
        return 0
    return cmd_report(a)


if __name__ == "__main__":
    raise SystemExit(main())
