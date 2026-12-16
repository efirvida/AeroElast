"""L5 T63 follow-up (odd/tasks/l5-two-way.md S5 S11): the rigid twin in the nodal definition, the four flexible-minus-rigid tables, and the integration-rule split (``ds`` against ``dr``).

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python tools/l5tw_t63_rigid.py --run $SCRATCH/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095 \\
        --off-report logs/l5_twoway/t51/report.json --on-report logs/l5_twoway/t59/report.json --refs logs/l5_twoway/t44/dt_refs5.json \\
        --torque-json logs/l5_twoway/t63/torque.json --out logs/l5_twoway/t63/rigid.json

Pre-set readings: ``logs/l5_twoway/t63/README.md`` ("T63 follow-up"), written BEFORE this tool ran.  The production participant of the run's case is built (as ``tools/l5tw_t58_axial.py``), evaluated at zero
displacement (the rigid twin: reference = deformed positions) at 24 azimuths; the nodal torque / thrust of the single blade, CCBlade's rotor integral, and the three integrals of the strip loads
(A: CCBlade ``_bem.thrusttorque``, trapezoid over the path ``ds``; B: the same trapezoid over the radius differences; C: the projector's midpoint sum over ``strip_widths``) are recorded.
Measurement only; nothing in ``src/`` is touched.  The helpers at the top are pure (``tools/tests/test_l5tw_t63_rigid.py``).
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

CENTER = np.array([0.0, 0.0, -3.97])
BLADES = 3
GATE_RIGID_STORED = 1e-9
GATE_NODAL_RIGID = 0.003


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
def delta_pp(flex: float, rigid: float) -> float:
    """Flexible-minus-rigid in percent of the rigid value."""
    return 100.0 * (flex - rigid) / rigid


def verdict_row(ours: float, stored: float, q0: float, loose: float) -> dict:
    """One row against the three references (``l5tw_t47_rebase._row``'s arithmetic): relative difference ``100 (ours / ref - 1)``, the gap ``ours - ref`` and the S5 colour."""
    out = {"ours": ours, "stored": stored, "q0": q0, "loose": loose}
    for k, ref in (("stored", stored), ("q0", q0), ("loose", loose)):
        out[f"rel_{k}"] = C5.pct(ours, ref)
        out[f"verdict_{k}"] = C5.verdict(out[f"rel_{k}"])
        out[f"gap_{k}"] = ours - ref
    return out


def rotor_equivalent(per_az: list[dict], n_blades: int = BLADES) -> dict:
    """Rotor value of a single-blade quantity: ``n_blades`` times its mean over the azimuths."""
    keys = per_az[0].keys()
    return {k: n_blades * float(np.mean([a[k] for a in per_az])) for k in keys}


def delta_tables(flex: dict, rigid: dict, ref: dict) -> dict:
    """D1 (power), D2 (torque), D3 (thrust) per definition (``ccb`` / ``nodal``): flexible and rigid in the SAME definition against the stored, q0 and loose OpenFAST deltas.
    D1 = D2 (the power is the torque times the same omega)."""
    out = {}
    for d in flex:
        dq, dt = delta_pp(flex[d]["torque"], rigid[d]["torque"]), delta_pp(flex[d]["thrust"], rigid[d]["thrust"])
        out[d] = {"D1": verdict_row(dq, ref["delta_power"]["stored"], ref["delta_power"]["q0"], ref["delta_power"]["loose"]),
                  "D2": verdict_row(dq, ref["delta_torque"]["stored"], ref["delta_torque"]["q0"], ref["delta_torque"]["loose"]),
                  "D3": verdict_row(dt, ref["delta_thrust"]["stored"], ref["delta_thrust"]["q0"], ref["delta_thrust"]["loose"])}
    return out


def trapezoid(f_interior, step_full) -> float:
    """Trapezoid of ``[0, f_1..f_n, 0]`` over the ``n + 1`` segments ``step_full`` (CCBlade's rule: zero loads at the hub and tip nodes)."""
    f = np.concatenate(([0.0], np.asarray(f_interior, float), [0.0]))
    return float((0.5 * (f[:-1] + f[1:]) * np.asarray(step_full, float)).sum())


def rule_set(np_, tp_, b: dict, dr) -> dict:
    """The three integrals of thrust ``T = int Np cos(cone)``, torque ``Q = int Tp z_az`` and flap moment ``M = int Np z_az`` of the strip loads ``np_``, ``tp_`` (N/m) on the CCBlade rotor arrays ``b``
    (``r, precurve, presweep, precone, rhub, rtip, precurvetip, presweeptip``, CCBlade's own frame): A = ``_bem.thrusttorque`` (trapezoid over the path ``ds``), B = the same trapezoid over the radius
    differences of ``[Rhub, r, Rtip]``, C = the midpoint sum over the strip widths ``dr`` (what the projector hands the shell)."""
    from ccblade import _bem

    np_, tp_, dr = (np.asarray(v, float) for v in (np_, tp_, dr))
    t, _y, _z, q, m = _bem.thrusttorque(np_, tp_, b["r"], b["precurve"], b["presweep"], b["precone"], b["rhub"], b["rtip"], b["precurvetip"], b["presweeptip"])
    rfull = np.concatenate(([b["rhub"]], b["r"], [b["rtip"]]))
    cfull = np.concatenate(([0.0], b["precurve"], [b["precurvetip"]]))
    sfull = np.concatenate(([0.0], b["presweep"], [b["presweeptip"]]))
    _x_az, _y_az, z_az, cone, _s = _bem.definecurvature(rfull, cfull, sfull, b["precone"])
    cone_i, z_i = cone[1:-1], z_az[1:-1]
    f = {"T": np_ * np.cos(cone_i), "Q": tp_ * z_i, "M": np_ * z_i}
    step_r = np.diff(rfull)
    return {"A": {"T": float(t), "Q": float(q), "M": float(m)}, "B": {k: trapezoid(v, step_r) for k, v in f.items()}, "C": {k: float((v * dr).sum()) for k, v in f.items()}}


def rule_split(rs: dict) -> dict:
    """``pure_length = 1 - B / A`` (ds against dr of the unrolled axis), ``end_rule = C / B - 1`` (mirrored half cell against the trapezoid to the end nodes), ``net = C / A - 1``."""
    return {q: {"pure_length": 1.0 - rs["B"][q] / rs["A"][q], "end_rule": rs["C"][q] / rs["B"][q] - 1.0, "net": rs["C"][q] / rs["A"][q] - 1.0} for q in ("T", "Q", "M")}


# ------------------------------------------------------------------------------------------------------------
# the run
# ------------------------------------------------------------------------------------------------------------
def rotor_arrays(rotor) -> dict:
    zeros = np.zeros(len(rotor.r))
    return {"r": np.asarray(rotor.r, float), "precurve": zeros if rotor.precurve is None else np.asarray(rotor.precurve, float),
            "presweep": zeros if rotor.presweep is None else np.asarray(rotor.presweep, float), "precone": rotor.precone, "rhub": rotor.Rhub, "rtip": rotor.Rtip,
            "precurvetip": rotor.precurveTip, "presweeptip": rotor.presweepTip}


def run(a, stamp) -> dict:
    import l5tw_t58_axial as T58
    from aeroelast.solvers.bem.force_projection import strip_edges

    part, cfg = T58.build_participant(a.run)
    if bool(part._bem_cfg.get("deformed_load_direction", False)):
        stamp("note: the case has the follower key on; at zero displacement the branch is the reference one")
    X = np.asarray(part._ref_coords, float)
    zeros = np.zeros_like(X)
    arrays = rotor_arrays(part._bem_solver.rotor)
    azs = np.arange(0.0, 360.0, 15.0)
    per, res_rotor = [], None
    for az in azs:
        part._partner_theta = np.radians(az)
        f, res = part._compute_forces(zeros)
        q_nod = float(np.cross(X - CENTER, f).sum(0)[1])
        t_nod = float(f[:, 1].sum())
        r = np.asarray(res.r, float)
        lo, hi = strip_edges(r)
        rs = rule_set(res.Np, res.Tp, arrays, hi - lo)
        per.append({"az": float(az), "torque_nodal": q_nod, "thrust_nodal": t_nod, "rule": rs})
        res_rotor = {"thrust": float(res.thrust), "torque": float(res.torque), "power": float(res.power)}
    nod = rotor_equivalent([{"torque": p["torque_nodal"], "thrust": p["thrust_nodal"]} for p in per])
    stored = json.loads(a.stored_rigid.read_text())
    gate_r = {"thrust_rel": abs(res_rotor["thrust"] / stored["thrust_N"] - 1.0), "torque_rel": abs(res_rotor["torque"] / stored["torque_Nm"] - 1.0)}
    gate_r["pass"] = bool(max(gate_r.values()) <= GATE_RIGID_STORED)
    gate_n = {"thrust_rel": nod["thrust"] / res_rotor["thrust"] - 1.0, "torque_rel": nod["torque"] / res_rotor["torque"] - 1.0}
    gate_n["pass"] = bool(max(abs(gate_n["thrust_rel"]), abs(gate_n["torque_rel"])) <= GATE_NODAL_RIGID)
    rule_mean = {k: {q: float(np.mean([p["rule"][k][q] for p in per])) for q in ("T", "Q", "M")} for k in ("A", "B", "C")}
    stamp(f"rigid twin: CCBlade T {res_rotor['thrust']:.6f} Q {res_rotor['torque']:.6f}; nodal rotor T {nod['thrust']:.6f} Q {nod['torque']:.6f}; gate R {gate_r}; gate N {gate_n}")
    # ---- the four tables --------------------------------------------------------------------------------------------------------------------------
    refs = json.loads(a.refs.read_text())["table"]
    ref = {k: {"stored": None, "q0": refs[k]["richardson"]["q0_last"], "loose": refs[k]["loose_values"][0]} for k in ("delta_power", "delta_torque", "delta_thrust")}
    tj = json.loads(a.torque_json.read_text())
    out_tables = {}
    for label, rep_path in (("off", a.off_report), ("on", a.on_report)):
        rep = json.loads(rep_path.read_text())
        sonata = rep["base"]["vs"]["n20"]["sonata"]
        rf = {k: dict(v) for k, v in ref.items()}
        rf["delta_power"]["stored"] = sonata["delta_vs_of"]["power_MW"]["of_pp"]
        rf["delta_torque"]["stored"] = sonata["delta_vs_of"]["torque_MNm"]["of_pp"]
        rf["delta_thrust"]["stored"] = sonata["delta_vs_of"]["thrust_MN"]["of_pp"]
        rv = tj["runs"][label]["revolution"]
        flex = {"ccb": {"torque": rv["bem_torque_rotor_Nm"], "thrust": rv["bem_thrust_rotor_N"]}, "nodal": {"torque": BLADES * rv["csv_torque_Nm"], "thrust": BLADES * rv["csv_thrust_N"]}}
        rigid = {"ccb": {"torque": res_rotor["torque"], "thrust": res_rotor["thrust"]}, "nodal": {"torque": nod["torque"], "thrust": nod["thrust"]}}
        tabs = delta_tables(flex, rigid, rf)
        # the rigid rows R2 (torque), R3 (thrust) in both definitions against the stored / q0 OpenFAST rigid values
        rigid_rows = {}
        for d in ("ccb", "nodal"):
            rigid_rows[d] = {}
            for rid, key, q, scale in (("R2", "torque_MNm/rigid", "torque", 1e-6), ("R3", "thrust_MN/rigid", "thrust", 1e-6)):
                rr = refs[key]
                q0_ref = rr["richardson"]["q0_last"]  # the artefact-free value; the stored (DT 0.01) rigid value follows from the report's relative difference of the CCBlade rigid twin
                rel_stored = sonata["rigid_vs_of_rigid_pct"][{"torque": "torque_MNm", "thrust": "thrust_MN"}[q]]
                ours_stored_def = rigid["ccb"][q] * scale
                of_stored_val = ours_stored_def / (1.0 + rel_stored / 100.0)
                rigid_rows[d][rid] = verdict_row(rigid[d][q] * scale, of_stored_val, q0_ref, rr["loose_values"][0])
        out_tables[label] = {"flexible": flex, "tables": tabs, "rigid_rows": rigid_rows, "references": rf}
        stamp(f"{label}: D2 ccb {tabs['ccb']['D2']['ours']:+.4f} nodal {tabs['nodal']['D2']['ours']:+.4f}; D3 ccb {tabs['ccb']['D3']['ours']:+.4f} nodal {tabs['nodal']['D3']['ours']:+.4f}")
    return {"config": {"run": str(a.run), "azimuths_deg": azs.tolist(), "rigid_twin_stored": str(a.stored_rigid)}, "rigid": {"ccblade_rotor": res_rotor, "nodal_rotor": nod, "gate_R_stored_twin": gate_r, "gate_N_nodal_vs_ccblade": gate_n},
            "rule_split_rigid": {"mean_single_blade": rule_mean, "split": rule_split(rule_mean), "per_azimuth": per}, "tables": out_tables}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--off-report", type=Path, required=True)
    ap.add_argument("--on-report", type=Path, required=True)
    ap.add_argument("--refs", type=Path, required=True)
    ap.add_argument("--torque-json", type=Path, required=True)
    ap.add_argument("--stored-rigid", type=Path, default=Path("logs/l5_twoway/t23/rigid_cone_N20_t23.json"))
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:6.1f} s] {msg}", flush=True)

    doc = run(a, stamp)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1, default=float) + "\n")
    stamp(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
