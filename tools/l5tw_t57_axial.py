"""L5 two-way T57-axial (odd/tasks/l5-two-way.md S5 S11): the time-mean axial resultant of the aerodynamic nodal forces APPLIED in the production coupled run T51 (job 11786724).

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python tools/l5tw_t57_axial.py --run $SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724 \
        --means logs/l5_twoway/t51/means.npz --refs logs/l5_twoway/t52/static_group2.json --out logs/l5_twoway/t57axial/axial.json

Frames, gates and the pre-set reading are written in ``logs/l5_twoway/t57axial/README.md`` sections 2-4 BEFORE the run.  The root resultant is the T52 one: ``bin_rows`` + ``row_resultants`` of
``tools/l5tw_t52_static.py`` on the time-mean ``F_AERO`` of the last whole revolution (the four snapshots of the T51 read), straight blade frame, BeamDyn components (x flap, y edge, z axial toward the tip).
The helpers at the top are pure (``tools/tests/test_l5tw_t57_axial.py``).  Documentation / post-processing only; nothing is applied to a solver.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5d_core as C  # noqa: E402
import l5tw_t52_static as S52  # noqa: E402

CONE = -4.0
CENTER = (0.0, 0.0, -3.97)
AXIS = (0.0, 1.0, 0.0)
OF_AXIAL_N, STATIC_AXIAL_N, BAND_N = -83.6e3, 35.6e3, 15.0e3  # pre-set reading, README 4
TOL_SNAPSHOT, TOL_REV_THRUST, TOL_REV_TORQUE = 0.005, 0.010, 0.015  # gates G1, G2 (README 3)
ANGLE_FRAC, ANGLE_MAX_DEG, ANGLE_MEAN_DEG = 0.05, 0.5, 0.1  # gate G3
TOL_BOOK_N, TOL_BOOK_M, TOL_BOOK_REL, TOL_NORM = 1e-6, 1e-9, 1e-6, 1e-9  # gates G0, G4
TARGETS_Z = (5.0, 58.0, 114.0)  # root / mid / tip rows of the printed angle table


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
def rotor_thrust_torque(X, F, center=CENTER, axis=AXIS) -> tuple[float, float]:
    """Thrust ``sum F . axis`` and torque ``(sum (X - center) x F) . axis`` of nodal forces ``F`` (rows) acting at ``X`` (rows)."""
    ax = np.asarray(axis, float)
    ax = ax / np.linalg.norm(ax)
    X, F = np.asarray(X, float), np.asarray(F, float)
    return float(F.sum(0) @ ax), float(np.cross(X - np.asarray(center, float), F).sum(0) @ ax)


def rel_diff(a: float, b: float) -> float:
    """Signed relative difference ``(a - b) / b``."""
    return (a - b) / b


def within_rel(value: float, ref: float, tol: float) -> bool:
    """Gate: ``value`` has the sign of ``ref`` (positive reference) and is within ``tol`` of it; a sign flip never passes."""
    return bool(value * ref > 0.0 and abs(rel_diff(value, ref)) <= tol)


def axial_reading(fzr_N: float, of_N: float = OF_AXIAL_N, static_N: float = STATIC_AXIAL_N, band_N: float = BAND_N) -> str:
    """The pre-set reading of the axial root resultant (README 4): ``confirmed`` (non-following loads) / ``refuted`` (already follows the blade) / ``finding``."""
    if abs(fzr_N - static_N) <= band_N:
        return "confirmed"
    if abs(fzr_N - of_N) <= band_N:
        return "refuted"
    return "finding"


def load_angle(fx, fz):
    """Angle of a flap-plane force from the BD flap axis, positive when the axial component points to the root: ``atan2(-Fz, Fx)``."""
    return np.arctan2(-np.asarray(fz, float), np.asarray(fx, float))


def slab_angles(z, fx, fz, z_prof, flap_prof, z_kp, kp_x) -> dict:
    """Per slab (flap plane, BD frame): ``a`` undeformed normal angle atan(s0), ``alpha`` measured load-normal angle, ``beta`` normal angle of the deformed axis atan(s0 + d flap / dz),
    ``theta = beta - alpha`` the angle between the applied load normal and the normal to the deformed axis (positive = the normal turns toward the root).  ``s0`` is the key-point prebend slope."""
    z = np.asarray(z, float)
    s0 = np.interp(z, z_kp, np.gradient(np.asarray(kp_x, float), np.asarray(z_kp, float)))
    d = np.interp(z, z_prof, np.gradient(np.asarray(flap_prof, float), np.asarray(z_prof, float)))
    a, beta, alpha = np.arctan(s0), np.arctan(s0 + d), load_angle(fx, fz)
    return {"a": a, "alpha": alpha, "beta": beta, "theta": beta - alpha}


def angle_gate(alpha, a, fx, frac: float = ANGLE_FRAC, max_deg: float = ANGLE_MAX_DEG, mean_deg: float = ANGLE_MEAN_DEG) -> dict:
    """G3: |alpha - a| over the slabs with a flap force >= ``frac`` of the largest: max and force-weighted mean in degrees against the pre-set limits."""
    fx = np.asarray(fx, float)
    sel = fx >= frac * fx.max()
    dev = np.abs(np.degrees(np.asarray(alpha, float) - np.asarray(a, float)))[sel]
    w = fx[sel]
    mx, mn = float(dev.max()), float((dev * w).sum() / w.sum())
    return {"n_judged": int(sel.sum()), "max_deg": mx, "mean_deg": mn, "limit_max_deg": max_deg, "limit_mean_deg": mean_deg, "pass": bool(mx <= max_deg and mn <= mean_deg)}


def axial_from_normal_angle(fx, angle) -> float:
    """Axial resultant of flap-plane forces whose normal makes ``angle`` with the BD flap axis (positive toward the root): ``-sum fx tan(angle)`` (post hoc check, README 6)."""
    return float(-(np.asarray(fx, float) * np.tan(np.asarray(angle, float))).sum())


def rotate_flap_rows(f_bd, theta) -> np.ndarray:
    """BD-frame forces (rows) with flap (x) and axial (z) turned by ``theta`` per row about the edge axis; the edge component is untouched (``l5tw_t52_static.rotate_flap_plane`` in BD components)."""
    f = np.asarray(f_bd, float)
    c, s = np.cos(theta), np.sin(theta)
    return np.column_stack([f[:, 0] * c + f[:, 2] * s, f[:, 1], -f[:, 0] * s + f[:, 2] * c])


def nearest_station_values(z, z_st, v_st) -> np.ndarray:
    """Per slab ``z`` the value of the closest station (the strips of the projector are bands around their stations, one value per strip)."""
    z, z_st = np.asarray(z, float), np.asarray(z_st, float)
    return np.asarray(v_st, float)[np.argmin(np.abs(z[:, None] - z_st[None, :]), axis=1)]


def pick_nearest(z, targets) -> list[int]:
    z = np.asarray(z, float)
    return [int(np.argmin(np.abs(z - t))) for t in targets]


# ------------------------------------------------------------------------------------------------------------
# the run
# ------------------------------------------------------------------------------------------------------------
def case_config(run: Path) -> dict:
    """The configuration the case files carry (mesh generator, cone, hub, rotor), for the log and the README."""
    import yaml

    s = yaml.safe_load((run / "case" / "solid.yaml").read_text())
    p = s["mesh"]["generator"]["params"]
    return {"mesh_type": s["mesh"]["generator"]["type"], "yaml_file": p.get("yaml_file"), "skin_reference": p.get("skin_reference"), "chord_divisions": p.get("chord_divisions"),
            "span_aspect": p.get("span_aspect"), "h_range": p.get("h_range"), "web_min_thickness": p.get("web_min_thickness"), "renumber": s["mesh"].get("renumber"),
            "precone": s["bem"]["precone"], "cone_structure": s["bem"]["cone_structure"], "hub_radius": s["bem"]["hub_radius"], "omega": s["solver"]["rotor"]["omega"],
            "rotation_axis": s["solver"]["rotor"]["rotation_axis"], "rotation_center": s["solver"]["rotor"]["rotation_center"]}


def vec_kn(v) -> dict:
    return {k: float(x) / 1e3 for k, x in zip(("Fxr", "Fyr", "Fzr"), v)}


def run(a, stamp) -> dict:
    import l5_oneway_bd_parity as bp
    import l5tw_t5_core as C5
    import l5tw_t5d_defs as D
    import l5tw_t5f_core as F5
    import twist_p1 as tp

    cfg = case_config(a.run)
    if (cfg["precone"], cfg["hub_radius"], list(cfg["rotation_axis"]), list(cfg["rotation_center"])) != (CONE, 3.97, list(AXIS), list(CENTER)):
        raise SystemExit(f"case frame differs from the one the README fixes: {cfg}")
    hub = float(cfg["hub_radius"])
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    times = F5.snapshot_times(60.0, 2.0)
    perf = C5.read_csv_columns(a.run / "results" / "rotor_performance.csv")
    tp_ = perf["Time [s]"]
    doc: dict = {"config": {"run": str(a.run), "case": cfg, "snapshots_s": times, "means": str(a.means), "refs": str(a.refs), "deck_dir": str(bp.DECK_DIR),
                            "frame": "straight blade frame (R^T, cone -4), BeamDyn components (x flap, y edge, z axial toward the tip); README 2"}}
    # ---- the four snapshots, one at a time (the T51 read: F_AERO rotated to the rotor frame by the angle of rotor_performance.csv) -------------
    snaps = [F5.snapshot_mean_fields(a.run, [t]) for t in times]
    X = snaps[0]["X"]
    if any(np.abs(s["X"] - X).max() > 1e-9 for s in snaps):
        raise SystemExit("reference coordinates differ between snapshots")
    Fm = np.mean([s["F"] for s in snaps], axis=0)
    Um = np.mean([s["U"] for s in snaps], axis=0)
    doc["config"]["nodes"] = int(X.shape[0])
    stamp(f"{X.shape[0]} nodes; mesh {cfg['mesh_type']} chord_divisions {cfg['chord_divisions']} span_aspect {cfg['span_aspect']}; snapshots {times}")
    # ---- G0 bookkeeping ----------------------------------------------------------------------------------------------------------------------
    mz = np.load(a.means)
    g0 = {"max_abs_F_vs_means_N": float(np.abs(Fm - mz["F"]).max()), "max_abs_X_vs_means_m": float(np.abs(X - mz["X"]).max()), "max_abs_U_vs_means_m": float(np.abs(Um - mz["U"]).max())}
    # ---- G1 / G2: thrust and torque of the nodal forces against the run's own report -----------------------------------------------
    rev = (tp_ > 60.0 - F5.T_REV + 1e-9) & (tp_ <= 60.0 + 1e-9)
    per = []
    for t, s in zip(times, snaps):
        i = int(np.argmin(np.abs(tp_ - t)))
        th, q = rotor_thrust_torque(X, s["F"])
        Fb_t = C.to_blade_frame_vectors(s["F"], CONE)
        per.append({"t": t, "thrust_N": th, "torque_Nm": q, "perf_thrust_N": float(perf["Aero Thrust [N]"][i]), "perf_torque_Nm": float(perf["Aero Torque [Nm]"][i]),
                    "d_thrust": rel_diff(th, float(perf["Aero Thrust [N]"][i])), "d_torque": rel_diff(q, float(perf["Aero Torque [Nm]"][i])),
                    "blade_Fzr_N": float(C.mesh_to_bd(Fb_t.sum(0)[None, :])[0][2]),
                    "norm_rel_diff": float(np.abs(np.linalg.norm(Fb_t, axis=1) - np.linalg.norm(s["F"], axis=1)).max() / max(np.linalg.norm(s["F"], axis=1).max(), 1.0))})
    th_m, q_m = rotor_thrust_torque(X, Fm)
    perf_th, perf_q = float(perf["Aero Thrust [N]"][rev].mean()), float(perf["Aero Torque [Nm]"][rev].mean())
    mean_of_snap = {"thrust_N": float(np.mean([p["thrust_N"] for p in per])), "torque_Nm": float(np.mean([p["torque_Nm"] for p in per]))}
    g1 = {"per_snapshot": per, "pass": bool(all(within_rel(p["thrust_N"], p["perf_thrust_N"], TOL_SNAPSHOT) and within_rel(p["torque_Nm"], p["perf_torque_Nm"], TOL_SNAPSHOT) for p in per)), "tol": TOL_SNAPSHOT}
    g2 = {"mean_thrust_N": th_m, "mean_torque_Nm": q_m, "perf_rev_mean_thrust_N": perf_th, "perf_rev_mean_torque_Nm": perf_q, "rows_in_revolution": int(rev.sum()),
          "d_thrust": rel_diff(th_m, perf_th), "d_torque": rel_diff(q_m, perf_q), "tol_thrust": TOL_REV_THRUST, "tol_torque": TOL_REV_TORQUE,
          "pass": bool(within_rel(th_m, perf_th, TOL_REV_THRUST) and within_rel(q_m, perf_q, TOL_REV_TORQUE)),
          "mean_of_snapshot_resultants_equals_resultant_of_mean": bool(abs(mean_of_snap["thrust_N"] - th_m) < 1e-6 * abs(th_m) and abs(mean_of_snap["torque_Nm"] - q_m) < 1e-6 * abs(q_m))}
    # ---- the root resultant, T52 chain ---------------------------------------------------------------------------------------------------------
    Xb = C.to_blade_frame_points(X, CONE, (0.0, 0.0, -hub))
    Fb = C.to_blade_frame_vectors(Fm, CONE)
    rows, _F, _M, z_all = bp.bin_rows(Xb, Fb, kp_bd)
    F_root, M_root = S52.row_resultants(rows, kp_bd)
    F_direct = C.mesh_to_bd(Fb.sum(0)[None, :])[0]
    g0["rows_vs_nodes_rel"] = float(np.abs(F_root - F_direct).max() / np.abs(F_direct).max())
    g0["pass"] = bool(g0["max_abs_F_vs_means_N"] <= TOL_BOOK_N and g0["max_abs_X_vs_means_m"] <= TOL_BOOK_M and g0["rows_vs_nodes_rel"] <= TOL_BOOK_REL)
    g4 = {"max_norm_rel_diff": max(p["norm_rel_diff"] for p in per), "tol": TOL_NORM}
    g4["pass"] = bool(g4["max_norm_rel_diff"] <= TOL_NORM)
    # ---- G3 and the per-strip angles -----------------------------------------------------------------------------------------------------------
    sup = np.linalg.norm(Um, axis=1) > 0.0  # the coupling (skin) nodes (T52 D.build)
    Ub = C.to_blade_frame_vectors(Um, CONE)
    pr = D.ours_profiles(Xb[sup], Ub[sup], kp_bd)
    ang = slab_angles(z_all, rows[:, 1], rows[:, 3], pr["z"], pr["flap"], kp_bd[:, 2], kp_bd[:, 0])
    g3 = angle_gate(ang["alpha"], ang["a"], rows[:, 1])
    # G3b (README 5, amendment after the first run): the reference is the projector's own per-strip a_k, built by the production code from the run's own blade input
    import yaml
    from aeroelast.models.blade.aerodynamics import load_blade_aero
    from aeroelast.solvers.bem.force_projection import ccblade_prebend_cone

    fl = yaml.safe_load((a.run / "case" / "fluid.yaml").read_text())
    bem = fl["bem"]
    ba = load_blade_aero(fl["blade_file"], default_re=float(bem.get("default_re", 1e7)), neuralfoil_model=bem.get("neuralfoil_model", "large"), hub_radius=float(bem.get("hub_radius", 0.0)),
                         n_blades=int(bem.get("n_blades", 3)), viterna_ar=float(bem.get("viterna_ar", 17.0)), viterna_confidence_threshold=float(bem.get("viterna_confidence_threshold", 0.5)))
    a_st = ccblade_prebend_cone(ba.r, ba.prebend, ba.hub_radius, ba.tip_radius)
    a_k = nearest_station_values(z_all, np.asarray(ba.r, float) - float(ba.hub_radius), a_st)
    g3b = angle_gate(ang["alpha"], a_k, rows[:, 1])
    g3b.update({"n_stations": int(len(a_st)), "blade_file": fl["blade_file"], "hub_radius": float(ba.hub_radius), "tip_radius": float(ba.tip_radius)})
    ang["a_k"] = a_k
    gates_pass = bool(g0["pass"] and g1["pass"] and g2["pass"] and g3b["pass"] and g4["pass"])
    released_under = "as pre-set" if (gates_pass and g3["pass"]) else "AMENDED G3b (the pre-set G3 failed on the reference definition, README 5)"
    # ---- the references (read from T52, not retyped) ------------------------------------------------------------------------------------------------
    ref = json.loads(a.refs.read_text())["runs"]["R0"]["H2b_i"]
    ref_of, ref_static = ref["openfast_applied"], ref["ours_rows"]
    res = {"T51_mean_kN": vec_kn(F_root), "openfast_applied_R0_kN": vec_kn([ref_of["Fxr"], ref_of["Fyr"], ref_of["Fzr"]]),
           "static_cross_application_kN": vec_kn([ref_static["Fxr"], ref_static["Fyr"], ref_static["Fzr"]]),
           "per_snapshot_Fzr_kN": [p["blade_Fzr_N"] / 1e3 for p in per], "moments_Nm_undeformed_positions_NOT_interpreted": [float(x) for x in M_root]}
    res["Fzr_minus_openfast_kN"] = res["T51_mean_kN"]["Fzr"] - res["openfast_applied_R0_kN"]["Fzr"]
    res["Fzr_minus_static_kN"] = res["T51_mean_kN"]["Fzr"] - res["static_cross_application_kN"]["Fzr"]
    res["reading"] = axial_reading(float(F_root[2])) if gates_pass else "withheld: a gate failed"
    res["reading_released_under"] = released_under if gates_pass else None
    # ---- rotation of each slab's load by theta (information; README 4.1) ------------------------------------------------------------------------
    rot = rotate_flap_rows(rows[:, 1:4], ang["theta"])
    th_node = np.interp(Xb[:, 2], pr["z"], S52.flap_slope(pr["z"], pr["flap"], kp_bd[:, 2], kp_bd[:, 0]))
    rot_t52 = C.mesh_to_bd(S52.rotate_flap_plane(Fb, th_node).sum(0)[None, :])[0]
    pick = pick_nearest(z_all, TARGETS_Z)
    table = [{"z": float(z_all[i]), "a_deg": float(np.degrees(ang["a"][i])), "alpha_deg": float(np.degrees(ang["alpha"][i])), "beta_deg": float(np.degrees(ang["beta"][i])),
              "a_k_deg": float(np.degrees(ang["a_k"][i])), "theta_deg": float(np.degrees(ang["theta"][i])), "Fx_N": float(rows[i, 1]), "Fz_N": float(rows[i, 3]), "Fz_rotated_N": float(rot[i, 2])} for i in range(len(z_all))]
    tt = np.degrees(ang["theta"])
    doc["rotation"] = {"axial_rotated_by_theta_kN": float(rot[:, 2].sum()) / 1e3, "resultant_rotated_by_theta_kN": vec_kn(rot.sum(0)),
                       "axial_rotated_t52_node_style_kN": float(rot_t52[2]) / 1e3, "resultant_rotated_t52_node_style_kN": vec_kn(rot_t52),
                       "theta_deg": {"min": float(tt.min()), "max": float(tt.max()), "at_root_mid_tip": [float(tt[i]) for i in pick], "z_root_mid_tip": [float(z_all[i]) for i in pick]},
                       "profile_flap_tip_m": C.extrapolate_to(pr["z"], pr["flap"], 117.0), "openfast_applied_Fzr_kN": res["openfast_applied_R0_kN"]["Fzr"], "h4e_follower_check_Fzr_kN": -84.18}
    ph = {"measured_Fzr_kN": float(rows[:, 3].sum()) / 1e3, "from_projector_a_k_kN": axial_from_normal_angle(rows[:, 1], a_k) / 1e3,
          "from_deck_slope_a_kN": axial_from_normal_angle(rows[:, 1], ang["a"]) / 1e3, "from_deformed_axis_normal_beta_kN": axial_from_normal_angle(rows[:, 1], ang["beta"]) / 1e3}
    dz = np.abs(rows[:, 3] - np.array([axial_from_normal_angle(f, k) for f, k in zip(rows[:, 1], a_k)]))
    ph["max_slab_axial_deviation_from_a_k_N"], ph["z_of_max"] = float(dz.max()), float(z_all[int(np.argmax(dz))])
    doc.update({"post_hoc_axial_check": ph, "gates": {"G0": g0, "G1": g1, "G2": g2, "G3": g3, "G3b": g3b, "G4": g4, "all_pass_with_G3b": gates_pass}, "result": res, "angle_table": table})
    stamp(f"gates G0 {g0['pass']} G1 {g1['pass']} G2 {g2['pass']} G3 {g3['pass']} (max {g3['max_deg']:.3f} deg) G3b {g3b['pass']} (max {g3b['max_deg']:.3f}, mean {g3b['mean_deg']:.3f} deg) G4 {g4['pass']}")
    stamp(f"T51 mean root resultant kN {res['T51_mean_kN']}; OpenFAST {res['openfast_applied_R0_kN']}; static {res['static_cross_application_kN']}; reading {res['reading']}")
    return doc


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", type=Path, required=True, help="T51 run directory (case/, results/)")
    ap.add_argument("--means", type=Path, required=True, help="T51 means.npz (bookkeeping gate G0)")
    ap.add_argument("--refs", type=Path, required=True, help="logs/l5_twoway/t52/static_group2.json (OpenFAST applied R0, static rows)")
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
    raise SystemExit(main())
