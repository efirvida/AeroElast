"""L5 T64 (odd/tasks/l5-two-way.md T64, parent decision 2): what the LAST strips carried before and after the end-rule correction, on the official blade.

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python tools/l5tw_t64_tip.py --off $SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724 --out logs/l5_twoway/t64/tip.json

For the rigid blade (24 azimuths, zero displacement) and for the T51 mean state (the 4 snapshots 54 / 56 / 58 / 60 s of run 11786724: stored strip loads of ``bem_sectional.csv``, geometry rebuilt by the participant), the same
``Np`` / ``Tp`` / ``Mp`` are projected twice: with the radial strip widths of the rule before T64 (``strip_lengths = strip_widths``: the old projector exactly) and with CCBlade's path weights (the corrected one).  Per strip it
records the station radius, ``Np``, the weights, the strip force (normal along the rotor normal, tangential along the rotor tangent), and the share of the blade's flap moment (``sum ((X - c0) x f) . t_hat``) and torsion moment
(``sum ((X - c0) x f) . span``) that strip carries, ``c0`` the centroid of the root strip and ``X`` the node positions (``X + U`` at the mean state).  It also records where the end of the old strip lay relative to ``Rtip``.
Measurement only; nothing in ``src/`` is touched.  The helpers at the top are pure (``tools/tests/test_l5tw_t64_tip.py``).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

LAST = 3  # the last strips reported


def strip_moments(X, F, strips, c0, span, t_hat) -> dict:
    """Per strip: the resultant ``force`` (3), the flap moment ``sum ((X - c0) x f) . t_hat`` and the torsion moment ``sum ((X - c0) x f) . span`` of the nodal forces ``F`` on the strip's nodes."""
    X, F = np.asarray(X, float), np.asarray(F, float)
    force, flap, tors = [], [], []
    for s in strips:
        idx = s.node_indices
        m = np.cross(X[idx] - np.asarray(c0, float), F[idx]).sum(axis=0) if len(idx) else np.zeros(3)
        force.append(F[idx].sum(axis=0) if len(idx) else np.zeros(3))
        flap.append(float(m @ np.asarray(t_hat, float)))
        tors.append(float(m @ np.asarray(span, float)))
    return {"force": np.array(force), "flap": np.array(flap), "tors": np.array(tors)}


def shares(values, last: int = LAST) -> dict:
    """Fraction of ``sum(values)`` carried by the last strip and by the last ``last`` strips."""
    v = np.asarray(values, float)
    tot = float(v.sum())
    return {"last": float(v[-1] / tot), f"last{last}": float(v[-last:].sum() / tot), "total": tot}


def table(rows_old: dict, rows_new: dict, np_, tp_, r, w_old, w_new, normal, t_hat, last: int = LAST) -> list[dict]:
    """The rows of the last ``last`` strips (station, loads, weights, strip force along the rotor normal / tangent and moments, before and after) and the shares of the flap and torsion moments."""
    out = []
    for k in range(len(r) - last, len(r)):
        out.append({"strip": k, "r": float(r[k]), "Np": float(np_[k]), "Tp": float(tp_[k]), "w_old": float(w_old[k]), "w_new": float(w_new[k]),
                    "Fn_old": float(rows_old["force"][k] @ normal), "Fn_new": float(rows_new["force"][k] @ normal), "Ft_old": float(rows_old["force"][k] @ t_hat), "Ft_new": float(rows_new["force"][k] @ t_hat),
                    "flap_moment_old": float(rows_old["flap"][k]), "flap_moment_new": float(rows_new["flap"][k]), "torsion_moment_old": float(rows_old["tors"][k]), "torsion_moment_new": float(rows_new["tors"][k])})
    sh = {"flap_old": shares(rows_old["flap"], last), "flap_new": shares(rows_new["flap"], last), "torsion_old": shares(rows_old["tors"], last), "torsion_new": shares(rows_new["tors"], last)}
    return out + [{"shares": sh}]


def mean_rows(rows) -> dict:
    return {k: np.mean([x[k] for x in rows], axis=0) for k in ("force", "flap", "tors")}


def tip_geometry(rotor, r) -> dict:
    """Where the last stations are against ``Rtip`` and where the old strip ended."""
    from aeroelast.solvers.bem.force_projection import strip_edges

    lo, hi = strip_edges(np.asarray(r, float))
    return {"Rtip": float(rotor.Rtip), "last_deck_stations": [float(x) for x in r[-LAST:]], "ccblade_stations": [float(x) for x in rotor.r[-LAST:]], "old_strip_upper_edge_last": float(hi[-1]),
            "old_strip_beyond_Rtip_m": float(hi[-1] - rotor.Rtip), "old_last_width": float(hi[-1] - lo[-1])}


def frame(part):
    proj = part._projector
    return proj._strips, np.asarray(proj._span_dir, float), np.asarray(proj._rotor_tangential_dir, float), np.asarray(proj._rotor_normal_dir, float), np.asarray(proj._strips[0].centroid, float)


def rigid_part(part, azs) -> dict:
    X = np.asarray(part._ref_coords, float)
    strips, span, t_hat, normal, c0 = frame(part)
    proj = part._projector
    zeros = np.zeros_like(X)
    old, new, np_l, tp_l, wo_l, wn_l = [], [], [], [], [], []
    r = None
    for az in azs:
        part._partner_theta = np.radians(az)
        f_new, res = part._compute_forces(zeros)
        f_old = proj.project(res, strip_lengths=proj.strip_widths(res))
        old.append(strip_moments(X, f_old, strips, c0, span, t_hat))
        new.append(strip_moments(X, f_new, strips, c0, span, t_hat))
        np_l.append(np.asarray(res.Np, float)), tp_l.append(np.asarray(res.Tp, float))
        wo_l.append(proj.strip_widths(res)), wn_l.append(part._integration_lengths(part._blade_aero))
        r = np.asarray(res.r, float)
    rows = table(mean_rows(old), mean_rows(new), np.mean(np_l, axis=0), np.mean(tp_l, axis=0), r, np.mean(wo_l, axis=0), np.mean(wn_l, axis=0), normal, t_hat)
    return {"azimuths_deg": [float(a) for a in azs], "rows": rows, "geometry": tip_geometry(part._bem_solver.rotor, r)}


def state_part(run: Path, part, times) -> dict:
    import l5tw_t5_core as C5
    import l5tw_t5f_core as F5
    import l5tw_t58_axial as T58
    import l5tw_t63_torque as T63
    from aeroelast.solvers.bem.engine import BEMResult

    strips, span, t_hat, normal, c0 = frame(part)
    proj = part._projector
    idx = None
    old, new, np_l, tp_l, wo_l, wn_l, gate = [], [], [], [], [], [], []
    r_csv = None
    for t in times:
        s = F5.snapshot_mean_fields(run, [t])
        X, U, f_stored = s["X"], s["U"], s["F"]
        if idx is None:
            idx = T58.match_nodes(part._ref_coords, X)
        up = U[idx]
        sect = T63.read_sectional(run, t, C5)
        r_csv, np_, tp_ = (np.asarray(sect[k], float) for k in ("r", "Np", "Tp"))
        mp = np.asarray(sect["Mp"], float) if "Mp" in sect else None
        _r, twist_def = part._compute_deformed_geometry(up)
        kw = {}
        pre, swp = part._compute_deformed_prebend(up), part._compute_deformed_presweep(up)
        if pre is not None:
            kw["prebend"] = pre
        if swp is not None:
            kw["presweep"] = swp
        _solver, deformed = part._rebuild_bem_solver(r_csv, twist_def, **kw)
        load_cone = part._compute_deformed_load_cone(deformed)
        z0 = np.zeros(len(r_csv))
        bem = BEMResult(r=r_csv, Np=np_, Tp=tp_, alpha=z0, cl=z0, cd=z0, a=z0, ap=z0, thrust=0.0, torque=0.0, power=0.0, Mp=mp)
        w_old, w_new = proj.strip_widths(bem), part._integration_lengths(deformed)
        f_old = proj.project(bem, prebend_cone=load_cone, strip_lengths=w_old)
        f_new = proj.project(bem, prebend_cone=load_cone, strip_lengths=w_new)
        gate.append(float(np.max(np.abs(f_old - f_stored[idx])) / np.max(np.abs(f_stored[idx]))))  # the old rule reproduces the run's own stored forces
        xd = (X + U)[idx]
        old.append(strip_moments(xd, f_old, strips, c0, span, t_hat))
        new.append(strip_moments(xd, f_new, strips, c0, span, t_hat))
        np_l.append(np_), tp_l.append(tp_), wo_l.append(w_old), wn_l.append(w_new)
    rows = table(mean_rows(old), mean_rows(new), np.mean(np_l, axis=0), np.mean(tp_l, axis=0), r_csv, np.mean(wo_l, axis=0), np.mean(wn_l, axis=0), normal, t_hat)
    return {"snapshots_s": list(times), "gate_old_rule_reproduces_stored_forces_max_rel": float(max(gate)), "rows": rows}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--off", type=Path, required=True, help="run 11786724 (T51)")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:6.1f} s] {msg}", flush=True)

    import l5tw_t136_pin as PIN
    import l5tw_t58_axial as T58

    part, _cfg = PIN.build_participant(a.off, T58.build_participant)  # T136: a stored case without the key read the ring
    stamp("participant built")
    doc = {"config": {"run": str(a.off)}}
    doc["rigid"] = rigid_part(part, np.arange(0.0, 360.0, 15.0))
    stamp("rigid done: " + json.dumps(doc["rigid"]["rows"][-1]["shares"]))
    doc["t51_mean_state"] = state_part(a.off, part, [54.0, 56.0, 58.0, 60.0])
    stamp("mean state done: " + json.dumps(doc["t51_mean_state"]["rows"][-1]["shares"]) + f" gate {doc['t51_mean_state']['gate_old_rule_reproduces_stored_forces_max_rel']:.2e}")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1, default=float) + "\n")
    stamp(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
