"""L5 T63 (odd/tasks/l5-two-way.md S5 S11): which torque is which, and the cause of the T57 gate G1 on run 11789095 (follower loads on) against run 11786724 (key off).

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python tools/l5tw_t63_torque.py --off $SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724 \\
        --on $SCRATCH/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095 --rigid logs/l5_twoway/t23/rigid_cone_N20_t23.json --out logs/l5_twoway/t63/torque.json

The pre-set reading is in ``logs/l5_twoway/t59/README.md`` section "T63" (written BEFORE this tool ran).  For the four snapshots of each run (the T51 read: 54 / 56 / 58 / 60 s) it decomposes the torque of the
nodal aerodynamic forces about the rotor axis at reference and deformed positions, the thrust the same way, a closed-form strip-band estimate of the edge-displacement lever term, and CCBlade's own integral
(``_bem.thrusttorque``) of the stored strip loads on the rebuilt deformed geometry.  Measurement only; nothing in ``src/`` is touched.  The helpers at the top are pure (``tools/tests/test_l5tw_t63_torque.py``).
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
PRECONE_DEG = -4.0
HUB = 3.97
TOL_GATE_A_TORQUE, TOL_GATE_A_THRUST = 5e-4, 1e-6
TOL_READING_B = 0.20


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
def pct(a: float, ref: float) -> float:
    """``(a - ref) / ref`` in percent."""
    return 100.0 * (a - ref) / ref


def torque_terms(X, U, F, center=CENTER, span=None, normal=None) -> dict:
    """Torque of the nodal forces ``F`` about the rotor axis (y) through ``center``, at the reference positions ``X`` and at ``X + U``.

    Exactly ``tau = sum z' F_x - sum x F_z`` (``F_y`` is parallel to the axis): ``Qt = sum z' F_x`` (tangential force times radius), ``Qs = -sum x F_z`` (radial force times the tangential offset);
    the deformed torque adds ``dQ_z = sum U_z F_x`` and ``dQ_x = -sum U_x F_z``.  With ``span`` and ``normal`` (unit vectors of the coned blade frame) ``Qs`` is split into the part of the normal force
    (``F_n n_z``) and of the spanwise force (``F_s s_z``)."""
    X, U, F = (np.asarray(v, float) for v in (X, U, F))
    zr = X[:, 2] - float(center[2])
    out = {"Qt_ref": float((zr * F[:, 0]).sum()), "Qs_ref": float(-(X[:, 0] * F[:, 2]).sum()), "dQ_z": float((U[:, 2] * F[:, 0]).sum()), "dQ_x": float(-(U[:, 0] * F[:, 2]).sum())}
    out["Q_ref"] = out["Qt_ref"] + out["Qs_ref"]
    out["Q_def"] = out["Q_ref"] + out["dQ_z"] + out["dQ_x"]
    if span is not None and normal is not None:
        span, normal = np.asarray(span, float), np.asarray(normal, float)
        out["Qs_n"] = float(-(X[:, 0] * (F @ normal) * normal[2]).sum())
        out["Qs_s"] = float(-(X[:, 0] * (F @ span) * span[2]).sum())
    return out


def thrust_terms(F, span, normal, axis=(0.0, 1.0, 0.0)) -> dict:
    """Axial force ``T = sum F . axis`` split into the normal-force part ``sum (F . n) n_axis`` and the spanwise-force part ``sum (F . s) s_axis``."""
    F, span, normal, ax = (np.asarray(v, float) for v in (F, span, normal, axis))
    return {"T": float((F @ ax).sum()), "T_n": float(((F @ normal) * (normal @ ax)).sum()), "T_s": float(((F @ span) * (span @ ax)).sum())}


def band_index(span_coord, r_low, r_high) -> np.ndarray:
    """Strip band of each node on the span coordinate: ``[r_low_k, r_high_k)``, the tip edge belongs to the last band, ``-1`` outside (the projector's rule without its ring regrouping)."""
    s = np.asarray(span_coord, float)
    idx = np.full(s.shape, -1, dtype=int)
    for k in range(len(r_low)):
        idx[(s >= r_low[k]) & (s < r_high[k])] = k
    idx[s == r_high[-1]] = len(r_low) - 1
    return idx


def closed_form(U, F, band, n_bands: int) -> dict:
    """Strip-band estimate of the displacement lever terms: ``E_x = -sum_k Ubar_x,k F_z,k`` and ``E_z = sum_k Ubar_z,k F_x,k``, ``Ubar`` the band mean displacement, ``F`` the band resultant
    (nodes outside every band are ignored)."""
    U, F, band = np.asarray(U, float), np.asarray(F, float), np.asarray(band)
    fz, fx, ux, uz = (np.zeros(n_bands) for _ in range(4))
    for k in range(n_bands):
        m = band == k
        if m.any():
            fz[k], fx[k] = F[m, 2].sum(), F[m, 0].sum()
            ux[k], uz[k] = U[m, 0].mean(), U[m, 2].mean()
    return {"E_x": float(-(ux * fz).sum()), "E_z": float((uz * fx).sum()), "Fz_band": fz, "Fx_band": fx, "Ux_band": ux, "Uz_band": uz}


def reading_b(ehat_pp: float, swing_pp: float, tol: float = TOL_READING_B) -> dict:
    """Pre-set reading R-B: CONFIRMED if the closed-form swing is within ``tol`` of the measured swing (both in pp of the csv torque), else NOT ISOLATED."""
    rel = abs(ehat_pp - swing_pp) / abs(swing_pp)
    return {"verdict": "CONFIRMED" if rel <= tol else "NOT ISOLATED", "rel_miss": float(rel), "estimate_pp": float(ehat_pp), "measured_swing_pp": float(swing_pp), "tol": tol}


def gate_a(q_def, q_csv, thrust, thrust_csv) -> dict:
    """Gate A (G1'): the torque of the stored forces at the deformed positions equals the run's own ``Aero Torque`` (each snapshot, 0.05 %) and the thrust equals ``Aero Thrust`` (1e-6)."""
    dq = [abs(a / b - 1.0) for a, b in zip(q_def, q_csv, strict=True)]
    dt = [abs(a / b - 1.0) for a, b in zip(thrust, thrust_csv, strict=True)]
    return {"max_torque_rel": float(max(dq)), "max_thrust_rel": float(max(dt)), "pass": bool(max(dq) <= TOL_GATE_A_TORQUE and max(dt) <= TOL_GATE_A_THRUST)}


# ------------------------------------------------------------------------------------------------------------
# the run
# ------------------------------------------------------------------------------------------------------------
def read_sectional(run: Path, t: float, C5) -> dict:
    import csv

    p = run / "bem_fsi_results" / C5.window_dir_name(t) / "bem_sectional.csv"
    with open(p) as f:
        r = csv.reader(f)
        head = next(r)
        a = np.array([[float(x) for x in row] for row in r])
    return {h.split("[")[0]: a[:, i] for i, h in enumerate(head)}


def one_run(run: Path, follow: bool, times, ba, stamp) -> dict:
    import l5tw_t5_core as C5
    import l5tw_t5f_core as F5
    from aeroelast.core.mesh.cone import cone_directions
    from aeroelast.models.blade.aerodynamics import AeroStation, BladeAero
    from aeroelast.solvers.bem.engine import BEMSolver
    from aeroelast.solvers.bem.force_projection import ccblade_prebend_cone, strip_edges
    from ccblade import _bem

    span, normal = (np.asarray(v, float) for v in cone_directions(PRECONE_DEG))
    e_te = np.array([-1.0, 0.0, 0.0])  # -t, t the rotor tangential (+x: checked below against the sign of Tp)
    perf = C5.read_csv_columns(run / "results" / "rotor_performance.csv")
    rep = C5.read_csv_columns(run / "bem_fsi_results" / "bem_report.csv")
    per_snap = []
    n_st = len(ba.stations)
    ref_r = np.asarray(ba.r, float)
    for t in times:
        s = F5.snapshot_mean_fields(run, [t])
        X, U, F = s["X"], s["U"], s["F"]
        sup = np.linalg.norm(U, axis=1) > 0.0
        i_p = int(np.argmin(np.abs(perf["Time [s]"] - t)))
        i_b = int(np.argmin(np.abs(rep["Time [s]"] - t)))
        csv_q, csv_t = float(perf["Aero Torque [Nm]"][i_p]), float(perf["Aero Thrust [N]"][i_p])
        bem_q, bem_t = float(rep["Torque [N.m]"][i_b]) / 3.0, float(rep["Thrust [N]"][i_b]) / 3.0
        tt = torque_terms(X, U, F, CENTER, span, normal)
        th = thrust_terms(F, span, normal)
        # strip bands (projector rule without ring regrouping) and the closed form
        sc = X @ span
        r_st = ref_r - float(ba.hub_radius) + float(sc[sup].min())
        lo, hi = strip_edges(r_st)
        band = np.where(sup, band_index(sc, lo, hi), -1)
        cf = closed_form(U, F, band, n_st)
        # rebuilt deformed geometry (the participant's rules) from the stored displacement and the strip loads of the window
        sect = read_sectional(run, t, C5)
        r_def, np_, tp_ = sect["r"], sect["Np"], sect["Tp"]
        # the strip widths the PROJECTOR integrates over: ``strip_edges`` of the deformed station radii (``ForceProjector.strip_widths``); the csv column ``dr`` is the REFERENCE width of the strip
        # (``_write_sectional_csv`` prints ``strip.dr``): the first run of this tool used it and the rebuilt thrust missed the nodal one by 0.5 % in both runs, a constant, key-independent offset
        w_lo, w_hi = strip_edges(r_def)
        dr = w_hi - w_lo
        dr_csv = sect["dr"]
        pre = np.array([st.prebend for st in ba.stations], float)
        swp = np.array([st.sweep for st in ba.stations], float)
        for k in range(n_st):
            m = band == k
            if m.any():
                pre[k] += float((U[m] @ normal).mean())
                swp[k] += float((U[m] @ e_te).mean())
        stations = [AeroStation(span_fraction=st.span_fraction, r=max(float(r_def[k]), float(ba.hub_radius)), chord=st.chord, twist=st.twist, pitch_axis=st.pitch_axis, airfoil=st.airfoil,
                                prebend=float(pre[k]), sweep=float(swp[k])) for k, st in enumerate(ba.stations)]
        tip = int(np.argmax(ref_r))
        rotor_radius = max(ba.tip_radius + float(r_def[tip] - ref_r[tip]), float(np.max(r_def)))
        dba = BladeAero(airfoils=ba.airfoils, stations=stations, blade_length=ba.blade_length, hub_radius=ba.hub_radius, rotor_radius=rotor_radius, n_blades=ba.n_blades)
        rotor = BEMSolver(dba, precone=PRECONE_DEG, tilt=-6.0, use_presweep=True).rotor
        zeros = np.zeros(len(rotor.r))
        curve = zeros if rotor.precurve is None else np.asarray(rotor.precurve, float)
        sweep = zeros if rotor.presweep is None else np.asarray(rotor.presweep, float)
        t_ccb, _y, _z, q_ccb, _m = _bem.thrusttorque(np_, tp_, rotor.r, curve, sweep, rotor.precone, rotor.Rhub, rotor.Rtip, rotor.precurveTip, rotor.presweepTip)
        rfull = np.concatenate(([rotor.Rhub], rotor.r, [rotor.Rtip]))
        cfull = np.concatenate(([0.0], curve, [rotor.precurveTip]))
        sfull = np.concatenate(([0.0], sweep, [rotor.presweepTip]))
        _x_az, y_az, z_az, cone, _s = _bem.definecurvature(rfull, cfull, sfull, rotor.precone)
        cone, z_az, y_az = cone[1:-1], z_az[1:-1], y_az[1:-1]
        import l5tw_t63_rigid as R63

        rule = R63.rule_set(np_, tp_, R63.rotor_arrays(rotor), dr)  # A: CCBlade, B: trapezoid over dr, C: midpoint over the projector's strip widths (T63 follow-up, Q3)
        t_dr = float((np_ * np.cos(cone) * dr).sum())
        q_dr = float((tp_ * z_az * dr).sum())
        a_k = ccblade_prebend_cone(dba.r, dba.prebend, dba.hub_radius, dba.tip_radius) if follow else ccblade_prebend_cone(ba.r, ba.prebend, ba.hub_radius, ba.tip_radius)
        n_k = np.cos(a_k)[:, None] * normal[None, :] - np.sin(a_k)[:, None] * span[None, :]
        t_strip = float((np_ * dr * n_k[:, 1]).sum())  # sum_k Np dr (n_k . y): what the projector hands the nodes along the rotor axis
        sign_tp = float(np.sign(F[:, 0].sum()) * np.sign((tp_ * dr).sum()))
        per_snap.append({"t": t, "csv_torque_Nm": csv_q, "csv_thrust_N": csv_t, "bem_torque_per_blade_Nm": bem_q, "bem_thrust_per_blade_N": bem_t, "torque": tt, "thrust": th,
                         "closed_form": {"E_x": cf["E_x"], "E_z": cf["E_z"]}, "ccb_instant": {"T": float(t_ccb), "Q": float(q_ccb), "T_dr": t_dr, "Q_dr": q_dr}, "dr_def_over_dr_csv_sum": float(dr.sum() / dr_csv.sum()),
                         "tangential": {"Fx_nodal": float(F[:, 0].sum()), "Tp_dr_def": float((tp_ * dr).sum()), "lever_nodal_def": float((tt["Qt_ref"] + tt["dQ_z"]) / F[:, 0].sum()), "lever_ccb": float(q_dr / (tp_ * dr).sum())},
                         "rule": rule, "rebuilt_thrust_strip_N": t_strip, "tp_sign_check": sign_tp, "max_cone_deg": float(np.degrees(np.abs(cone).max()))})
        stamp(f"{run.name} t={t}: nodal Q_ref {tt['Q_ref']:.5e} Q_def {tt['Q_def']:.5e} csv {csv_q:.5e}; CCBlade instant Q {q_ccb:.5e} (Q_dr {q_dr:.5e}); T nodal {th['T']:.5e} csv {csv_t:.5e} ccb {t_ccb:.5e} T_dr {t_dr:.5e}")
    rev = (perf["Time [s]"] > 60.0 - 794 * 0.01 + 1e-9) & (perf["Time [s]"] <= 60.0 + 1e-9)
    revb = (rep["Time [s]"] > 60.0 - 794 * 0.01 + 1e-9) & (rep["Time [s]"] <= 60.0 + 1e-9)
    return {"snapshots": per_snap, "revolution": {"csv_torque_Nm": float(perf["Aero Torque [Nm]"][rev].mean()), "csv_thrust_N": float(perf["Aero Thrust [N]"][rev].mean()),
                                                  "bem_torque_rotor_Nm": float(rep["Torque [N.m]"][revb].mean()), "bem_thrust_rotor_N": float(rep["Thrust [N]"][revb].mean()),
                                                  "rows": int(rev.sum())}}


def mean(snaps, *path):
    def get(d):
        for p in path:
            d = d[p]
        return d

    return float(np.mean([get(s) for s in snaps]))


def summarize(rec: dict) -> dict:
    sn = rec["snapshots"]
    q_csv = mean(sn, "csv_torque_Nm")
    out = {"mean_csv_torque_Nm": q_csv, "mean_csv_thrust_N": mean(sn, "csv_thrust_N"), "mean_bem_torque_per_blade_Nm": mean(sn, "bem_torque_per_blade_Nm"), "mean_bem_thrust_per_blade_N": mean(sn, "bem_thrust_per_blade_N")}
    for k in ("Qt_ref", "Qs_ref", "Qs_n", "Qs_s", "Q_ref", "dQ_z", "dQ_x", "Q_def"):
        out[k] = mean(sn, "torque", k)
        out[k + "_pct_of_csv"] = 100.0 * out[k] / q_csv
    for k in ("E_x", "E_z"):
        out[k] = mean(sn, "closed_form", k)
        out[k + "_pct_of_csv"] = 100.0 * out[k] / q_csv
    for k in ("T", "T_n", "T_s"):
        out[k] = mean(sn, "thrust", k)
    out["ccb_instant"] = {k: mean(sn, "ccb_instant", k) for k in ("T", "Q", "T_dr", "Q_dr")}
    out["rebuilt_thrust_strip_N"] = mean(sn, "rebuilt_thrust_strip_N")
    out["rule_mean"] = {k: {q: mean(sn, "rule", k, q) for q in ("T", "Q", "M")} for k in ("A", "B", "C")}
    out["rule_split"] = {q: {"pure_length": 1.0 - out["rule_mean"]["B"][q] / out["rule_mean"]["A"][q], "end_rule": out["rule_mean"]["C"][q] / out["rule_mean"]["B"][q] - 1.0,
                             "net": out["rule_mean"]["C"][q] / out["rule_mean"]["A"][q] - 1.0} for q in ("T", "Q", "M")}
    out["d_ref_pct"] = pct(out["Q_ref"], q_csv)  # the G1 number
    out["gate_a"] = gate_a([s["torque"]["Q_def"] for s in sn], [s["csv_torque_Nm"] for s in sn], [s["thrust"]["T"] for s in sn], [s["csv_thrust_N"] for s in sn])
    return out


def run(a, stamp) -> dict:
    import l5tw_t57_axial as T57  # noqa: F401  (frame constants shared with the T57 / T58 tools)
    import yaml
    from aeroelast.models.blade.aerodynamics import load_blade_aero

    times = [54.0, 56.0, 58.0, 60.0]
    fl = yaml.safe_load((a.on / "case" / "fluid.yaml").read_text())
    bem = fl["bem"]
    ba = load_blade_aero(fl["blade_file"], default_re=float(bem.get("default_re", 1e7)), neuralfoil_model=bem.get("neuralfoil_model", "large"), hub_radius=float(bem.get("hub_radius", 0.0)),
                         n_blades=int(bem.get("n_blades", 3)), viterna_ar=float(bem.get("viterna_ar", 17.0)), viterna_confidence_threshold=float(bem.get("viterna_confidence_threshold", 0.5)))
    rigid = json.loads(a.rigid.read_text())
    recs = {"off": one_run(a.off, False, times, ba, stamp), "on": one_run(a.on, True, times, ba, stamp)}
    summ = {k: summarize(v) for k, v in recs.items()}
    # reading R-B: swing of the G1 difference against the closed form
    d_off, d_on = summ["off"]["d_ref_pct"], summ["on"]["d_ref_pct"]
    swing = -(d_on - d_off)  # swing of (Q_def - Q_ref)/Q_csv in pp
    ehat = summ["on"]["E_x_pct_of_csv"] - summ["off"]["E_x_pct_of_csv"]
    rb = reading_b(ehat, swing)
    node_level = {k: {"dQ_x_pct": summ[k]["dQ_x_pct_of_csv"], "E_x_pct": summ[k]["E_x_pct_of_csv"], "dQ_z_pct": summ[k]["dQ_z_pct_of_csv"], "E_z_pct": summ[k]["E_z_pct_of_csv"]} for k in summ}
    # consequences for D1 / D2 (pp of the rigid torque), revolution means: nodal (csv x 3) against the BEM (bem_report), the rigid twin unchanged
    q_rigid = float(rigid["torque_Nm"])
    cons = {}
    for k, rec in recs.items():
        rv = rec["revolution"]
        cons[k] = {"bem_minus_nodal_def_pp_of_rigid": 100.0 * (rv["bem_torque_rotor_Nm"] - 3.0 * rv["csv_torque_Nm"]) / q_rigid, "bem_over_nodal_def_pct": pct(rv["bem_torque_rotor_Nm"], 3.0 * rv["csv_torque_Nm"]),
                   "D_bem_pp": 100.0 * (rv["bem_torque_rotor_Nm"] - q_rigid) / q_rigid, "D_nodal_def_pp": 100.0 * (3.0 * rv["csv_torque_Nm"] - q_rigid) / q_rigid,
                   "thrust_bem_over_nodal_pct": pct(rv["bem_thrust_rotor_N"], 3.0 * rv["csv_thrust_N"])}
    doc = {"config": {"off": str(a.off), "on": str(a.on), "times_s": times, "rigid": str(a.rigid), "rigid_torque_Nm": q_rigid},
           "runs": recs, "summary": summ, "reading_b": rb, "swing_pp": swing, "node_level_vs_closed_form": node_level, "consequences_rev_mean": cons}
    stamp(f"d_ref % off {d_off:+.3f} on {d_on:+.3f}; swing {swing:+.3f} pp; Ehat {ehat:+.3f} pp; R-B {rb}")
    return doc


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--off", type=Path, required=True)
    ap.add_argument("--on", type=Path, required=True)
    ap.add_argument("--rigid", type=Path, required=True)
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
