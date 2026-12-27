"""L5 T64 (odd/tasks/l5-two-way.md S5 S11): the before / after ladder of the nodal resultants against CCBlade's own integrals, rigid blade and the stored mean states.

    # BEFORE (rigid only, on a frozen copy of the HEAD src):   PYTHONPATH=<head>/src scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python tools/l5tw_t64_ladder.py --rigid-only \\
    #     --on $SCRATCH/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095 --out logs/l5_twoway/t64/ladder_before_rigid.json
    # AFTER (rigid + both mean states, the working tree):
    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python tools/l5tw_t64_ladder.py --off $SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724 \\
        --on $SCRATCH/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095 --out logs/l5_twoway/t64/ladder_after.json

Pre-set readings and gates: ``logs/l5_twoway/t64/README.md`` (written BEFORE any run).  For each state it compares the nodal resultants of the projected load with the integrals CCBlade computes of the SAME
``Np`` / ``Tp`` on the arrays the (rebuilt) rotor holds:

* thrust: nodal ``sum F_y`` over CCBlade's ``T`` (``_bem.thrusttorque``), and over ``T_dir = sum Np L cos(cone_dir)``, CCBlade's sum with the cone of the load direction the projector was given (the deformed cone with
  ``bem.deformed_load_direction`` on, the REFERENCE cone with it off, where the load direction is the reference one by design, T58): ``T_dir`` is the like-for-like of the length rule when the direction differs;
* torque, three numbers: ``Qs`` the strip tangential force times CCBlade's lever ``z_az`` (the load the projector applies, the unit of behaviour), ``Qt`` the nodal ``sum z' F_x`` at the node
  positions (reference at the rigid twin, ``X + U`` at the mean states: adds the geometric lever the mesh carries), both over CCBlade's ``Q``; the total nodal torque (``Qt`` plus the radial-force x
  tangential-offset term) is reported beside them;
* flap moment: nodal ``sum z' F_y`` over CCBlade's axial-force flap moment ``Mc = sum Np cos(cone) z_az L`` (CCBlade's own ``M`` has no ``cos(cone)``; both printed).

Mean states: the four snapshots 54 / 56 / 58 / 60 s of each run (T63's rule): ``X``, ``U`` and the stored nodal ``F`` (the OLD projector's output) from ``fields.vtu``, the stored strip loads ``Np``, ``Tp``, ``Mp``
and radii of ``bem_sectional.csv``; the AFTER nodal forces are the projector of the working tree applied to those very strip loads on the geometry the participant rebuilds from ``U``
(``_compute_deformed_prebend`` / ``_compute_deformed_presweep`` / ``_rebuild_bem_solver`` / ``_compute_deformed_load_cone`` / ``_integration_lengths``).  Measurement only; nothing in ``src/`` is touched.
The helpers at the top are pure (``tools/tests/test_l5tw_t64_ladder.py``).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

CENTER = np.array([0.0, 0.0, -3.97])
BLADES = 3
TIMES = [54.0, 56.0, 58.0, 60.0]
GATE_RIGID_STORED = 1e-9
GATE_SNAPSHOT = 1e-6
GATE = 1e-3  # pre-set bound of the ladder (README)


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
def rel(a: float, ref: float) -> float:
    """``a / ref - 1``."""
    return float(a) / float(ref) - 1.0


def nodal_terms(X, U, F, center=CENTER) -> dict:
    """Nodal resultants about the rotor axis ``y`` through ``center`` at the positions ``X + U``: axial force ``T = sum F_y``, tangential-force-times-radius ``Qt = sum z' F_x``, the radial-force x tangential-offset term
    ``Qr = -sum x' F_z``, the total ``Q = Qt + Qr`` and the axial-force flap moment ``Mn = sum z' F_y`` (``z' = X_z + U_z - center_z``, ``x' = X_x + U_x - center_x``)."""
    X, U, F = (np.asarray(v, float) for v in (X, U, F))
    zr = X[:, 2] + U[:, 2] - float(center[2])
    xr = X[:, 0] + U[:, 0] - float(center[0])
    qt = float((zr * F[:, 0]).sum())
    qr = float(-(xr * F[:, 2]).sum())
    return {"T": float(F[:, 1].sum()), "Qt": qt, "Qr": qr, "Q": qt + qr, "Mn": float((zr * F[:, 1]).sum())}


def rotor_arrays(rotor) -> dict:
    zeros = np.zeros(len(rotor.r))
    return {"r": np.asarray(rotor.r, float), "precurve": zeros if rotor.precurve is None else np.asarray(rotor.precurve, float),
            "presweep": zeros if rotor.presweep is None else np.asarray(rotor.presweep, float), "precone": rotor.precone, "rhub": rotor.Rhub, "rtip": rotor.Rtip,
            "precurvetip": rotor.precurveTip, "presweeptip": rotor.presweepTip}


def ccblade_terms(rotor, Np, Tp) -> dict:
    """CCBlade's own integrals of the strip loads on the arrays ``rotor`` holds: ``T``, ``Q``, ``M`` (``_bem.thrusttorque``), the axial-force flap moment ``Mc = sum Np cos(cone) z_az L``, and the per-station
    ``z_az``, ``cone`` and trapezoid weight ``L`` (``definecurvature``)."""
    from ccblade import _bem

    b = rotor_arrays(rotor)
    np_, tp_ = np.asarray(Np, float), np.asarray(Tp, float)
    args = (b["r"], b["precurve"], b["presweep"], b["precone"], b["rhub"], b["rtip"], b["precurvetip"], b["presweeptip"])
    t, _y, _z, q, m = _bem.thrusttorque(np_, tp_, *args)
    rfull = np.concatenate(([b["rhub"]], b["r"], [b["rtip"]]))
    cfull = np.concatenate(([0.0], b["precurve"], [b["precurvetip"]]))
    sfull = np.concatenate(([0.0], b["presweep"], [b["presweeptip"]]))
    _x, _y_az, z_az, cone, s = _bem.definecurvature(rfull, cfull, sfull, b["precone"])
    cone_i, z_i = np.asarray(cone)[1:-1], np.asarray(z_az)[1:-1]
    mc = _bem.thrusttorque(np_ * np.cos(cone_i), tp_, *args)[4]
    return {"T": float(t), "Q": float(q), "M": float(m), "Mc": float(mc), "z_az": z_i, "cone": cone_i, "L": 0.5 * (np.asarray(s)[2:] - np.asarray(s)[:-2])}


def strip_torque(strips, F, z_az, t_hat) -> float:
    """``sum_k (tangential force of strip k) z_az_k``: the load the projector applies, in CCBlade's lever.  ``F`` in the participant's node numbering."""
    return float(sum(float((np.asarray(F)[s.node_indices] @ np.asarray(t_hat)).sum()) * float(z_az[k]) for k, s in enumerate(strips)))


def ladder(nodal: dict, ccb: dict, q_strip: float) -> dict:
    """The ratios of the ladder (``x / CCBlade - 1``): thrust, strip torque, nodal ``Qt``, total nodal torque, flap moment against ``Mc`` and against CCBlade's own ``M``."""
    t_dir = ccb.get("T_dir", ccb["T"])
    return {"T": rel(nodal["T"], ccb["T"]), "T_dir": rel(nodal["T"], t_dir), "Q_strip": rel(q_strip, ccb["Q"]), "Qt_nodal": rel(nodal["Qt"], ccb["Q"]), "Q_total_nodal": rel(nodal["Q"], ccb["Q"]),
            "Mn_over_Mc": rel(nodal["Mn"], ccb["Mc"]), "Mn_over_M": rel(nodal["Mn"], ccb["M"])}


def met(lad: dict, bound: float = GATE) -> dict:
    """Pre-set gates (README): thrust, strip torque and the flap moment are judged at ``bound``; the nodal ``Qt`` is judged too (and reported as a finding when it misses); the total torque is reported only."""
    keys = ("T", "T_dir", "Q_strip", "Qt_nodal", "Mn_over_Mc")
    return {k: bool(abs(lad[k]) <= bound) for k in keys}


def mean_terms(items: list[dict]) -> dict:
    """Mean of each key over the azimuths / snapshots."""
    return {k: float(np.mean([it[k] for it in items])) for k in items[0]}


# ------------------------------------------------------------------------------------------------------------
# the run
# ------------------------------------------------------------------------------------------------------------
def rigid_ladder(part, azs, stamp) -> dict:
    X = np.asarray(part._ref_coords, float)
    zeros = np.zeros_like(X)
    t_hat = np.asarray(part._projector._rotor_tangential_dir, float)
    strips = part._projector._strips
    nod, ccb, strip_q, res_rotor = [], [], [], None
    for az in azs:
        part._partner_theta = np.radians(az)
        f, res = part._compute_forces(zeros)
        c = ccblade_terms(part._bem_solver.rotor, res.Np, res.Tp)
        nod.append(nodal_terms(X, zeros, f))
        ccb.append({k: c[k] for k in ("T", "Q", "M", "Mc")})
        strip_q.append(strip_torque(strips, f, c["z_az"], t_hat))
        res_rotor = {"thrust": float(res.thrust), "torque": float(res.torque), "power": float(res.power)}
    n_m, c_m, q_m = mean_terms(nod), mean_terms(ccb), float(np.mean(strip_q))
    lad = ladder(n_m, c_m, q_m)
    stamp(f"rigid ({len(azs)} azimuths, single blade): " + ", ".join(f"{k} {v:+.3e}" for k, v in lad.items()))
    return {"azimuths_deg": [float(a) for a in azs], "nodal_mean_single_blade": n_m, "ccblade_mean_single_blade": c_m, "strip_torque_mean": q_m, "ladder": lad, "met": met(lad),
            "rotor_equivalent": {"nodal_T": BLADES * n_m["T"], "nodal_Qt": BLADES * n_m["Qt"], "nodal_Q": BLADES * n_m["Q"], "ccblade_T": BLADES * c_m["T"], "ccblade_Q": BLADES * c_m["Q"]}, "rotor_result_last_azimuth": res_rotor}


def state_run(run: Path, part, times, stamp) -> dict:
    import l5tw_t5_core as C5
    import l5tw_t5f_core as F5
    import l5tw_t58_axial as T58
    import l5tw_t63_torque as T63
    from aeroelast.solvers.bem.engine import BEMResult

    perf = C5.read_csv_columns(run / "results" / "rotor_performance.csv")
    t_hat = np.asarray(part._projector._rotor_tangential_dir, float)
    strips = part._projector._strips
    snaps = []
    idx = None
    for t in times:
        s = F5.snapshot_mean_fields(run, [t])
        X, U, F_old = s["X"], s["U"], s["F"]
        if idx is None:
            idx = T58.match_nodes(part._ref_coords, X)
        up = U[idx]
        sect = T63.read_sectional(run, t, C5)
        r_csv, np_, tp_ = (np.asarray(sect[k], float) for k in ("r", "Np", "Tp"))
        mp = np.asarray(sect["Mp"], float) if "Mp" in sect else None
        _r_def, twist_def = part._compute_deformed_geometry(up)
        kw = {}
        pre = part._compute_deformed_prebend(up)
        swp = part._compute_deformed_presweep(up)
        if pre is not None:
            kw["prebend"] = pre
        if swp is not None:
            kw["presweep"] = swp
        solver, deformed = part._rebuild_bem_solver(r_csv, twist_def, **kw)
        load_cone = part._compute_deformed_load_cone(deformed)
        lengths = part._integration_lengths(deformed)
        z0 = np.zeros(len(r_csv))
        bem = BEMResult(r=r_csv, Np=np_, Tp=tp_, alpha=z0, cl=z0, cd=z0, a=z0, ap=z0, thrust=0.0, torque=0.0, power=0.0, Mp=mp)
        f_new_part = part._projector.project(bem, prebend_cone=load_cone, strip_lengths=lengths)
        f_new = T58.scatter(f_new_part, idx, len(X))
        c = ccblade_terms(solver.rotor, np_, tp_)
        cone_dir = c["cone"] if load_cone is not None else ccblade_terms(part._bem_solver.rotor, np_, tp_)["cone"]  # the cone of the load direction the projector got
        c["T_dir"] = float(np.sum(np_ * c["L"] * np.cos(cone_dir)))
        n_old, n_new = nodal_terms(X, U, F_old), nodal_terms(X, U, f_new)
        q_old, q_new = strip_torque(strips, F_old[idx], c["z_az"], t_hat), strip_torque(strips, f_new_part, c["z_az"], t_hat)
        i_p = int(np.argmin(np.abs(perf["Time [s]"] - t)))
        csv_t = float(perf["Aero Thrust [N]"][i_p])
        gate = abs(n_old["T"] / csv_t - 1.0)
        snaps.append({"t": t, "csv_thrust_N": csv_t, "gate_snapshot_thrust_rel": float(gate), "nodal_old": n_old, "nodal_new": n_new, "ccblade": {k: c[k] for k in ("T", "T_dir", "Q", "M", "Mc")},
                      "q_strip_old": q_old, "q_strip_new": q_new, "ladder_old": ladder(n_old, c, q_old), "ladder_new": ladder(n_new, c, q_new), "follow": load_cone is not None,
                      "length_over_dr_sum": float(lengths.sum() / np.asarray(part._projector.strip_widths(bem)).sum())})
        stamp(f"{run.name} t={t}: old " + ", ".join(f"{k} {v:+.3e}" for k, v in snaps[-1]["ladder_old"].items()) + " | new " + ", ".join(f"{k} {v:+.3e}" for k, v in snaps[-1]["ladder_new"].items()))
    out = {"snapshots": snaps}
    for tag in ("old", "new"):
        n_m = mean_terms([s[f"nodal_{tag}"] for s in snaps])
        c_m = mean_terms([s["ccblade"] for s in snaps])
        q_m = float(np.mean([s[f"q_strip_{tag}"] for s in snaps]))
        out[f"mean_{tag}"] = {"nodal": n_m, "ccblade": c_m, "q_strip": q_m, "ladder": ladder(n_m, c_m, q_m), "met": met(ladder(n_m, c_m, q_m))}
    out["gate_snapshot_thrust_max_rel"] = float(max(s["gate_snapshot_thrust_rel"] for s in snaps))
    out["gate_snapshot_pass"] = bool(out["gate_snapshot_thrust_max_rel"] <= GATE_SNAPSHOT)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--on", type=Path, required=True, help="run 11789095 (key on); the rigid twin is built from its case")
    ap.add_argument("--off", type=Path, help="run 11786724 (key off); omitted with --rigid-only")
    ap.add_argument("--rigid-only", action="store_true")
    ap.add_argument("--stored-rigid", type=Path, default=Path("logs/l5_twoway/t23/rigid_cone_N20_t23.json"))
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    if not a.rigid_only and a.off is None:
        ap.error("--off is required unless --rigid-only")
    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:6.1f} s] {msg}", flush=True)

    import l5tw_t136_pin as PIN
    import l5tw_t58_axial as T58
    import aeroelast.solvers.bem.force_projection as fpm

    stamp(f"force_projection imported from {fpm.__file__}")
    part_on, _cfg = PIN.build_participant(a.on, T58.build_participant)  # T136: a stored case without the key read the ring
    azs = np.arange(0.0, 360.0, 15.0)
    doc = {"config": {"src": str(fpm.__file__), "on": str(a.on), "off": None if a.off is None else str(a.off), "gate_bound": GATE, "has_integration_lengths": hasattr(part_on, "_integration_lengths")}}
    doc["rigid"] = rigid_ladder(part_on, azs, stamp)
    # gate R: the BEM geometry of the rigid twin is the stored one (the projector change does not touch CCBlade)
    stored = json.loads(a.stored_rigid.read_text())
    rr = doc["rigid"]["rotor_result_last_azimuth"]  # CCBlade's own rotor integral (``evaluate``), as T63's gate R
    doc["gate_R"] = {"thrust_rel": rel(rr["thrust"], stored["thrust_N"]), "torque_rel": rel(rr["torque"], stored["torque_Nm"])}
    doc["gate_R"]["pass"] = bool(max(abs(doc["gate_R"]["thrust_rel"]), abs(doc["gate_R"]["torque_rel"])) <= 1e-9)
    stamp(f"gate R {doc['gate_R']}")
    if not a.rigid_only:
        doc["on"] = state_run(a.on, part_on, TIMES, stamp)
        del part_on
        part_off, _ = PIN.build_participant(a.off, T58.build_participant)  # T136: a stored case without the key read the ring
        doc["off"] = state_run(a.off, part_off, TIMES, stamp)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1, default=float) + "\n")
    stamp(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
