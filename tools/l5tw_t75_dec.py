"""L5 T75 (README logs/l5_twoway/t75/README.md 2 and 0.5 item 3-4): the inner term of D1 / D2 -- the T68 replay (a COPY of ``l5tw_t68_instrument.run_job``, which is a monolithic function) with the extra evaluations of D-M1, and the
thrust-projection test of D-M2 on OpenFAST's own stored output.

    # D-M1, a job (scripts/slurm/l5_t75_dec.sbatch), from the run's own snapshot snap60 (import proof printed, exit 5 otherwise):
    scripts/aeroenv.sh env PYTHONPATH=$SCRATCH/tmp/l5_t64/snap60/src IEA15_DECK_DIR=<deck> python -u tools/l5tw_t75_dec.py run --run <run 11790528> --snap-src $SCRATCH/tmp/l5_t64/snap60/src --out logs/l5_twoway/t75/dec_instrument.json
    # D-M2 and the reading of D-M1 (login node, stored data only):
    scripts/aeroenv.sh python tools/l5tw_t75_dec.py openfast --out logs/l5_twoway/t75/dec_openfast.json
    scripts/aeroenv.sh python tools/l5tw_t75_dec.py report --doc logs/l5_twoway/t75/dec_instrument.json --out logs/l5_twoway/t75

The replay holds the MEAN field of run 11790528 fixed at 24 azimuths and evaluates the nodal D1-D3 (T65's definition) of OUR field (V0), one channel replaced by OpenFAST's value (V1 twist, V2 flap, V3 edge), the three together (V5) and the
three leave-one-out variants (V5-T = flap + edge, V5-F = twist + edge, V5-E = twist + flap), each at the load direction lambda = 0 (production) and 1 (the T58 key, ``bem.deformed_load_direction``), with and without OpenFAST's axial lever
(the ``fed`` and ``axial`` values of one ``evaluate`` call).  Reference set: ``carrier_fo`` (q0).  Measurement only; nothing under ``src/`` is touched.  Pure helpers: ``tools/tests/test_l5tw_t75_dec.py``.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t68_instrument as I68  # noqa: E402
import l5tw_t68_span as SP  # noqa: E402
import l5tw_t75_core as K  # noqa: E402

STORED_NAME = {"V0": "V0_ours", "V1": "V1_twist", "V2": "V2_flap", "V3": "V3_edge", "V5": "V5_all3"}
GATE_D1_REL = 1e-9
GATE_B4_TOTAL_REL, GATE_B4_D_PP = 0.01, 0.10
LAMBDAS = (0, 1)
VARIANTS = {"V1": ("twist",), "V2": ("flap",), "V3": ("edge",), "V5": ("twist", "flap", "edge"), "V5-T": ("flap", "edge"), "V5-F": ("twist", "edge"), "V5-E": ("twist", "flap")}
INSTRUMENT_ALL = REPO / "logs/l5_twoway/t68/instrument_all.json"
INSTRUMENT_SCAN = REPO / "logs/l5_twoway/t68/instrument_scan.json"
OF_SETS = REPO / "logs/l5_twoway/t68/of_sets.json"
REBASE = REPO / "logs/l5_twoway/t64/long/rebase/table.json"


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
def to_d(variants: dict, row: str) -> dict:
    """``variants[v][str(lambda)]`` (``D_fed`` / ``D_axial`` by row) as ``d[(v, lambda)] = {fed, axial}`` for one row (``D1`` / ``D2`` / ``D3``): the input of :func:`l5tw_t75_core.five_switch_additivity` / ``leave_one_out``."""
    return {(v, int(lam)): {"fed": e["D_fed"][row], "axial": e["D_axial"][row]} for v, by in variants.items() for lam, e in by.items()}


def reproduction_gate(new: dict, stored: dict, rel: float) -> dict:
    """G-D1: every stored ``D_fed`` / ``D_axial`` value (variant, lambda, row) is reproduced to the relative ``rel``."""
    worst, n = 0.0, 0
    for v, by in stored.items():
        for lam, e in by.items():
            if v not in new or lam not in new[v]:
                raise ValueError(f"missing evaluation {v} lambda {lam} in the new run")
            for kind in ("D_fed", "D_axial"):
                for row, ref in e[kind].items():
                    worst = max(worst, abs(new[v][lam][kind][row] - ref) / abs(ref))
                    n += 1
    return {"max_rel": worst, "n_values": n, "limit": rel, "pass": bool(worst <= rel)}


def flap_slope(z, flap, s) -> np.ndarray:
    """The slope angle of OpenFAST's BeamDyn flap profile at the AeroDyn node coordinates ``s``: ``arctan(d flap / dz)`` interpolated (rad, downwind positive)."""
    z, flap = np.asarray(z, float), np.asarray(flap, float)
    return np.interp(np.asarray(s, float), z, np.arctan(np.gradient(flap, z)))


def reconstruct_thrust(fx, s, cone_deg: float, slope, lam: float) -> float:
    """:func:`l5tw_t75_core.thrust_follow` (``lam`` = 0 is T68's B4-ref projection)."""
    return K.thrust_follow(fx, s, cone_deg, slope, lam)


def thrust_gate(recon_flex: float, recon_rigid: float, actual_flex: float, actual_rigid: float, d3_actual: float) -> dict:
    """The thrust part of T68's G-B4 (README 0.5 item 3): both rotor thrusts within 1 % of the run's own and D3 within 0.10 pp of OpenFAST's."""
    rel = {"flex": recon_flex / actual_flex - 1.0, "rigid": recon_rigid / actual_rigid - 1.0}
    d3 = 100.0 * (recon_flex / recon_rigid - 1.0)
    diff = d3 - d3_actual
    return {"rel": rel, "d3_recon": d3, "d3_actual": d3_actual, "d3_diff_pp": diff, "limits": [GATE_B4_TOTAL_REL, GATE_B4_D_PP], "pass": bool(max(abs(v) for v in rel.values()) <= GATE_B4_TOTAL_REL and abs(diff) <= GATE_B4_D_PP)}


# ------------------------------------------------------------------------------------------------------------
# D-M2 (login node, stored data)
# ------------------------------------------------------------------------------------------------------------
def cmd_openfast(a) -> int:
    import l5tw_t68_loads as L68

    of = json.load(open(a.of))["sets"]
    ad = np.array([[float(v) for v in ln.split()[:6]] for ln in L68.AD_BLADE.read_text().splitlines()[6:56]])
    s = ad[:, 0]
    out: dict = {"nodes": int(len(s)), "cone_deg": L68.CONE_DEG, "note": "thrust part of G-B4 only (README 0.5 item 3); lambda_o = 0 is T68's B4-ref projection", "sets": {}}
    scan = (0.0, 0.25, 0.5, 0.75, 1.0)
    for sname in ("stored", "carrier_fo"):
        sd = of[sname]
        z_qp = np.asarray(sd["flex"]["z_qp"], float)
        rec = {}
        for lam in scan:
            thr, act = {}, {}
            for rname in ("flex", "rigid"):
                rd = sd[rname]
                phi = flap_slope(z_qp, rd["bd"]["flap"], s)
                thr[rname] = reconstruct_thrust(rd["ad"]["Fx"], s, L68.CONE_DEG, phi, lam)
                act[rname] = rd["rotor"]["thrust_MN"] * 1e6
            rec[f"{lam:g}"] = thrust_gate(thr["flex"], thr["rigid"], act["flex"], act["rigid"], sd["D"]["D3"])
        lam_best = min(scan, key=lambda lam: abs(rec[f"{lam:g}"]["d3_diff_pp"]))
        out["sets"][sname] = {"by_lambda_o": rec, "lambda_o_best_of_scan": lam_best, "passes": {k: v["pass"] for k, v in rec.items()},
                              "convention_shown": ("lambda_o = 1" if rec["1"]["pass"] and not rec["0"]["pass"] else "lambda_o = 0" if rec["0"]["pass"] and not rec["1"]["pass"] else "NOT SHOWN")}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({sn: {"passes": v["passes"], "convention": v["convention_shown"], "best": v["lambda_o_best_of_scan"], "d3_diff_pp": {k: round(g["d3_diff_pp"], 4) for k, g in v["by_lambda_o"].items()}} for sn, v in out["sets"].items()}, indent=1))
    return 0


# ------------------------------------------------------------------------------------------------------------
# D-M1: the replay (a copy of l5tw_t68_instrument.run_job with the extra evaluations)
# ------------------------------------------------------------------------------------------------------------
def run_job(a, stamp) -> dict:
    proof = {m: SP.import_proof(m, a.snap_src) for m in ("aeroelast", "_aeroelast", "aeroelast.solvers.bem.force_projection")}  # FIRST: the tools below edit sys.path
    import l5tw_t5_core as C5
    import l5tw_t5d_core as C
    import l5tw_t5d_defs as D
    import l5tw_t5f_core as F5
    import l5tw_t136_pin as PIN
    import l5tw_t58_axial as T58
    import l5tw_t65_nodal as N65

    part, _cfg = PIN.build_participant(a.run, T58.build_participant)  # T136: a stored case without the key read the ring
    xp = np.asarray(part._ref_coords, float)
    orig_cone = part._compute_deformed_load_cone  # the participant's own (reads bem.deformed_load_direction at call time)

    def set_lambda(lam: float) -> None:
        """lambda = 0 -> the production reference angle (None); lambda > 0 -> a_ref + lambda (a_def - a_ref) with the key on for the participant's own deformed angle (as T68 item B)."""
        if lam == 0.0:
            part._bem_cfg["deformed_load_direction"] = False
            part._compute_deformed_load_cone = lambda deformed_aero: None
            return

        def cone(deformed_aero, lam=lam):
            part._bem_cfg["deformed_load_direction"] = True
            return I68.blend_cone(part._projector._strip_prebend_cone, orig_cone(deformed_aero), lam)

        part._compute_deformed_load_cone = cone

    of = json.load(open(a.of))
    stored = json.load(open(I68.T23_RIGID))
    omega = float(stored["omega_rad_s"])
    azs = np.arange(0.0, 360.0, 15.0)
    mz = np.load(a.means)
    X, U = mz["X"], mz["U"]
    idx = T58.match_nodes(xp, X)
    up0 = U[idx]
    rot = C.cone_rotation(SP.PRECONE_DEG)
    xb = I68.CENTER + (xp - I68.CENTER) @ rot  # straight blade frame
    ub0 = up0 @ rot
    sup = np.linalg.norm(U, axis=1) > 0.0
    xs, us = F5.blade_frame_fields(X[sup], U[sup], SP.PRECONE_DEG)
    kp = np.asarray(of["sets"]["stored"]["flex"]["kp"])
    pr = D.ours_profiles(xs, us, kp)
    z_node = xb[:, 2]
    centre_xy = D.ref_axis_mesh_xy(kp, z_node) + np.column_stack([-I68.interp_table(z_node, pr["z"], pr["edge"]), I68.interp_table(z_node, pr["z"], pr["flap"])])
    rel = (xb + ub0)[:, :2] - centre_xy
    sense = float(part._twist_mesh_to_bem)
    ref_twist_deg = np.degrees(np.asarray(part._ref_twist, float))
    z_k = np.asarray(part._ref_r, float) - C5.R_HUB

    def handoffs(up) -> dict:
        r_def, tw = part._compute_deformed_geometry(up)
        pre, swp = part._compute_deformed_prebend(up), part._compute_deformed_presweep(up)
        return {"r_def": np.asarray(r_def, float), "omega_deg": C5.elastic_twist_mesh_deg(np.degrees(np.asarray(tw, float)), ref_twist_deg, sense),
                "prebend": None if pre is None else np.asarray(pre, float), "presweep": None if swp is None else np.asarray(swp, float)}

    def evaluate(up, extra=None) -> dict:
        """Single-blade means over the azimuths of the nodal resultants of ``up`` (as fed) and, if ``extra`` is given, also at ``up + extra``."""
        tq, th, tq2, th2 = [], [], [], []
        for az in azs:
            part._partner_theta = np.radians(az)
            f, _res = part._compute_forces(up)
            n = N65.nodal_resultants(xp, up, f)
            tq.append(n["torque"]), th.append(n["thrust"])
            if extra is not None:
                n2 = N65.nodal_resultants(xp, up + extra, f)
                tq2.append(n2["torque"]), th2.append(n2["thrust"])
        out = {"fed": N65.rotor_values(float(np.mean(tq)), float(np.mean(th)), omega)}
        if extra is not None:
            out["axial"] = N65.rotor_values(float(np.mean(tq2)), float(np.mean(th2)), omega)
        return out

    set_lambda(0.0)
    zeros = np.zeros_like(up0)
    rigid = evaluate(zeros)
    stamp(f"rigid twin (nodal, rotor): {rigid['fed']}")
    v0 = evaluate(up0)
    h0 = handoffs(up0)
    stamp(f"V0 replay of our mean field (nodal, rotor): {v0['fed']}")
    t65 = json.load(open(I68.T65_TABLE))
    flex65, rigid65 = t65["values"]["flex"]["nodal"], t65["values"]["rigid"]["nodal"]
    d_v0, d65 = I68.variant_deltas(v0["fed"], rigid["fed"]), I68.variant_deltas(flex65, rigid65)
    gates = {"G-B3a replay closure": {"values_rel": {k: v0["fed"][k] / flex65[k] - 1.0 for k in ("power", "torque", "thrust")}, "limit_rel": I68.GATE_REPLAY_REL, "D_pp": {k: d_v0[k] - d65[k] for k in d_v0}, "limit_pp": I68.GATE_REPLAY_PP}}
    g = gates["G-B3a replay closure"]
    g["pass"] = bool(max(abs(v) for v in g["values_rel"].values()) <= I68.GATE_REPLAY_REL and max(abs(v) for v in g["D_pp"].values()) <= I68.GATE_REPLAY_PP)
    g_rig = {k: rigid["fed"][k] / rigid65[k] - 1.0 for k in ("power", "torque", "thrust")}
    gates["G-B3c rigid twin against T65"] = {"values_rel": g_rig, "limit_rel": I68.GATE_RIGID_REL, "pass": bool(max(abs(v) for v in g_rig.values()) <= I68.GATE_RIGID_REL)}
    stamp(f"gates: {json.dumps({k: v['pass'] for k, v in gates.items()})}")

    valid = np.abs(h0["omega_deg"]) > 0.0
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
    up_probe = (ub0 + I68.rigid_increment(rel_tw, np.radians(I68.interp_table(z_node, z_tw, probe_tab)), np.zeros((len(z_node), 3)))) @ rot.T
    h_probe = handoffs(up_probe)
    gain = np.ones(len(z_k))
    gain[valid] = (h_probe["omega_deg"][valid] - h0["omega_deg"][valid]) / probe_deg
    if not (np.all(gain[valid] > 0.5) and np.all(gain[valid] < 1.5)):
        raise SystemExit(f"estimator gain out of range: {gain[valid].min()} .. {gain[valid].max()}")
    stamp(f"ring-estimator gain per strip (probe {probe_deg} deg): min {gain[valid].min():.4f} max {gain[valid].max():.4f}")
    z_qp = np.asarray(of["sets"]["stored"]["flex"]["z_qp"], float)
    s = of["sets"]["carrier_fo"]
    post = s["shortening"]["posthoc_total_axis"]
    ax_of = np.asarray(post["profile"], float) if post["class"] == "carries" else np.asarray(I68.interp_table(z_qp, pr["z"], pr["axial"]), float)
    tab = {"flap": np.asarray(s["flex"]["bd"]["flap"], float) - I68.interp_table(z_qp, pr["z"], pr["flap"]), "edge": np.asarray(s["flex"]["bd"]["edge"], float) - I68.interp_table(z_qp, pr["z"], pr["edge"]),
           "axial": ax_of - I68.interp_table(z_qp, pr["z"], pr["axial"])}
    om_of = np.interp(z_k, z_qp, np.asarray(s["flex"]["bd"]["rdzr_deg"], float))
    d_fed = np.where(valid, om_of - h0["omega_deg"], 0.0)
    d_om = d_fed / gain
    tab["twist_deg"] = d_om

    def build(which, d_om_use) -> np.ndarray:
        dfl = I68.interp_table(z_node, z_qp, tab["flap"]) if "flap" in which else np.zeros(len(z_node))
        ded = I68.interp_table(z_node, z_qp, tab["edge"]) if "edge" in which else np.zeros(len(z_node))
        dw = np.radians(I68.interp_table(z_node, z_tw, np.concatenate([[0.0], d_om_use[valid]]))) if "twist" in which else np.zeros(len(z_node))
        inc = I68.rigid_increment(rel_tw, dw, np.zeros((len(z_node), 3))) + I68.rigid_increment(rel, np.zeros(len(z_node)), I68.bd_to_mesh(dfl, ded, np.zeros(len(z_node))))
        return (ub0 + inc) @ rot.T

    def converge(which) -> tuple[np.ndarray, np.ndarray, list]:
        d_use, hist = d_om.copy(), []
        for it in range(7):
            up = build(which, d_use)
            res = np.where(valid, om_of - handoffs(up)["omega_deg"], 0.0)
            hist.append(float(np.abs(res).max()))
            if hist[-1] <= 0.004 or it == 6:
                return up, d_use, hist
            d_use = d_use + res / gain
        raise AssertionError("unreachable")

    dax = I68.interp_table(z_node, z_qp, tab["axial"])
    extra = np.column_stack([np.zeros(len(z_node)), np.zeros(len(z_node)), dax]) @ rot.T
    ups, conv_hist, g_b3b = {"V0": up0}, {}, {}
    for vname, which in VARIANTS.items():
        if "twist" in which:
            ups[vname], _d, conv_hist[vname] = converge(which)
        else:
            ups[vname] = build(which, d_om)
        if vname in ("V1", "V5"):
            g_b3b[vname] = I68.gate_increment(np.asarray(handoffs(ups[vname])["omega_deg"])[valid], om_of[valid], I68.GATE_TWIST_DEG)
    variants: dict = {}
    for lam in LAMBDAS:
        set_lambda(float(lam))
        for vname, up in ups.items():
            ev = evaluate(up, extra=extra)
            variants.setdefault(vname, {})[str(lam)] = {"fed": ev["fed"], "axial": ev["axial"], "D_fed": I68.variant_deltas(ev["fed"], rigid["fed"]), "D_axial": I68.variant_deltas(ev["axial"], rigid["fed"])}
            stamp(f"lambda {lam} {vname}: D_fed {variants[vname][str(lam)]['D_fed']} D_axial {variants[vname][str(lam)]['D_axial']}")
    set_lambda(0.0)
    return {"config": {"run": str(a.run), "src": proof, "azimuths_deg": azs.tolist(), "omega_rad_s": omega, "means": str(a.means), "set": "carrier_fo", "lambdas": list(LAMBDAS),
                       "note": "static replay of the mean field at every azimuth; nodal definition; a copy of l5tw_t68_instrument.run_job (T75)"},
            "gates": gates, "gates_B3b": g_b3b, "twist_convergence_max_residual_deg": conv_hist, "rigid": rigid, "variants": variants}


def cmd_run(a) -> int:
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.1f} s] {m}", flush=True)  # noqa: E731
    doc = run_job(a, stamp)
    # G-D1: the stored replay (instrument_all.json at lambda 0, instrument_scan.json at lambda 0 and 1) reproduced
    ref_all = json.load(open(INSTRUMENT_ALL))["sets"]["carrier_fo"]["variants"]
    ref_scan = json.load(open(INSTRUMENT_SCAN))["sets"]["carrier_fo"]["scan"]
    stored: dict = {}
    for v, nm in STORED_NAME.items():
        stored.setdefault(v, {})["0"] = {"D_fed": ref_all[nm]["D_fed"], "D_axial": ref_all[nm]["D_axial"]}
    for v in ("V0", "V5"):
        stored[v]["1"] = {"D_fed": ref_scan["1"][v]["D_fed"], "D_axial": ref_scan["1"][v]["D_axial"]}
    doc["gates"]["G-D1 reproduction of the stored replay"] = reproduction_gate(doc["variants"], stored, GATE_D1_REL)
    for k, g in doc["gates_B3b"].items():
        doc["gates"][f"G-B3b twist hand-off {k}"] = g
    doc["gates_ok"] = bool(all(g["pass"] for g in doc["gates"].values()))
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc))
    stamp(f"gates {json.dumps({k: v['pass'] for k, v in doc['gates'].items()})} wrote {a.out}")
    return 0 if doc["gates_ok"] else 3


def cmd_report(a) -> int:
    doc = json.load(open(a.doc))
    rows = {r["id"]: r for r in json.load(open(a.rebase))["rows"]}
    out: dict = {"gates": {k: v["pass"] for k, v in doc["gates"].items()}, "rows": {}}
    for row in ("D1", "D3"):
        q0 = rows[row]["q0"]
        d = to_d(doc["variants"], row)
        tele = K.telescoping(d[("V5", 0)]["axial"], d[("V5", 1)]["axial"], q0)
        out["rows"][row] = {"q0": q0, "telescoping_V5_axial": tele, "five_switch": K.five_switch_additivity(d), "leave_one_out_lambda0": K.leave_one_out(d, 0), "leave_one_out_lambda1": K.leave_one_out(d, 1),
                            "direction_term_at_V0": d[("V0", 0)]["fed"] - d[("V0", 1)]["fed"], "direction_term_at_V5": d[("V5", 0)]["axial"] - d[("V5", 1)]["axial"],
                            "interaction_direction_x_channel": {k: (d[(v, 1)]["fed"] - d[("V0", 1)]["fed"]) - (d[(v, 0)]["fed"] - d[("V0", 0)]["fed"]) for k, v in (("twist", "V1"), ("flap", "V2"), ("edge", "V3")) if (v, 1) in d},
                            "values": {f"{v}@{lam}": e for (v, lam), e in d.items()}}
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "dec_reading.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    print(json.dumps({r: {"telescoping": v["telescoping_V5_axial"], "additivity": {k: v["five_switch"][k] for k in ("residual", "pass")}, "loo0": v["leave_one_out_lambda0"], "loo1": v["leave_one_out_lambda1"]} for r, v in out["rows"].items()}, indent=1, default=float))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="D-M1: the replay job")
    r.add_argument("--run", type=Path, required=True)
    r.add_argument("--means", type=Path, default=REPO / "logs/l5_twoway/t64/long/means.npz")
    r.add_argument("--of", type=Path, default=OF_SETS)
    r.add_argument("--snap-src", required=True)
    r.add_argument("--out", type=Path, required=True)
    o = sub.add_parser("openfast", help="D-M2: the thrust projection against OpenFAST's own thrust (login node, stored data)")
    o.add_argument("--of", type=Path, default=OF_SETS)
    o.add_argument("--out", type=Path, required=True)
    p = sub.add_parser("report", help="the reading of D-M1 (login node)")
    p.add_argument("--doc", type=Path, required=True)
    p.add_argument("--rebase", type=Path, default=REBASE)
    p.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    return {"run": cmd_run, "openfast": cmd_openfast, "report": cmd_report}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
