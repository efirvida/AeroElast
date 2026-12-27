"""L5 T58 (odd/tasks/l5-two-way.md S5 S11): the root axial resultant of the loads the production participant produces on the STORED time-mean deformed state of run 11786724 (T51), with
``bem.deformed_load_direction`` off and on, against OpenFAST's applied -83.6 kN; plus the strip-level check of the slab scatter inherited from L153.

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python tools/l5tw_t58_axial.py --run $SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724 \\
        --means logs/l5_twoway/t51/means.npz --refs logs/l5_twoway/t52/static_group2.json --t57 logs/l5_twoway/t57axial/axial.json --out logs/l5_twoway/t58/axial.json

Method, gates and the pre-set reading are in ``logs/l5_twoway/t58/README.md`` sections 4-5 (written BEFORE this tool ran).  The production participant is built from the run's own ``case/fluid.yaml`` (as
``tools/l5tw_t5_rigid.py``), ``_compute_forces`` is evaluated on the 4-snapshot mean displacement at each snapshot azimuth, the nodal forces are averaged and reduced to the root frame with the T57 / T52 chain.
Measurement only: nothing in ``src/`` is touched, nothing is applied to a solver.  The helpers at the top are pure (``tools/tests/test_l5tw_t58_axial.py``).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t57_axial as T57  # noqa: E402

BAND_KN, TOL_FLAP_EDGE = 10.0, 0.01  # pre-set reading (README 4)
GOFF_FLAP_EDGE, GOFF_AXIAL_KN = 0.01, 3.0  # gate G-off (README 4)
STRIP_FRAC, STRIP_MAX_DEG = 0.05, 0.05  # strip-level direction check (README 5)
MATCH_TOL_M = 1e-9


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
def reading(off: dict, on: dict, openfast: dict, band_kn: float = BAND_KN, tol: float = TOL_FLAP_EDGE) -> dict:
    """Pre-set reading (README 4), components in kN: MET when ``Fzr(on)`` is within ``band_kn`` of OpenFAST's and ``Fxr``, ``Fyr`` within ``tol`` (relative) of the key-off values."""
    axial = abs(on["Fzr"] - openfast["Fzr"]) <= band_kn
    fx = abs(on["Fxr"] - off["Fxr"]) <= tol * abs(off["Fxr"])
    fy = abs(on["Fyr"] - off["Fyr"]) <= tol * abs(off["Fyr"])
    return {"axial_in_band": bool(axial), "fxr_ok": bool(fx), "fyr_ok": bool(fy), "met": bool(axial and fx and fy),
            "fzr_minus_openfast_kN": on["Fzr"] - openfast["Fzr"], "fxr_rel_change": on["Fxr"] / off["Fxr"] - 1.0, "fyr_rel_change": on["Fyr"] / off["Fyr"] - 1.0}


def gate_off(offline: dict, stored: dict) -> dict:
    """G-off (README 4): the offline key-off resultant against T57's stored one (kN): Fxr, Fyr within 1 %, Fzr within 3 kN."""
    d = {"fxr_rel": offline["Fxr"] / stored["Fxr"] - 1.0, "fyr_rel": offline["Fyr"] / stored["Fyr"] - 1.0, "fzr_diff_kN": offline["Fzr"] - stored["Fzr"]}
    d["pass"] = bool(abs(d["fxr_rel"]) <= GOFF_FLAP_EDGE and abs(d["fyr_rel"]) <= GOFF_FLAP_EDGE and abs(d["fzr_diff_kN"]) <= GOFF_AXIAL_KN)
    return d


def strip_angle_check(fx, fz, a_k, frac: float = STRIP_FRAC, max_deg: float = STRIP_MAX_DEG) -> dict:
    """Strip-level direction check (README 5): ``alpha_k = atan2(-Fz, Fx)`` of each strip's flap-plane resultant against ``a_k`` over the strips with ``Fx >= frac`` of the largest."""
    fx, fz, a_k = (np.asarray(v, float) for v in (fx, fz, a_k))
    sel = fx >= frac * fx.max()
    dev = np.degrees(np.abs(T57.load_angle(fx, fz) - a_k))[sel]
    return {"n_judged": int(sel.sum()), "max_deg": float(dev.max()), "limit_deg": max_deg, "pass": bool(dev.max() <= max_deg)}


def match_nodes(part_xyz, vtu_xyz, tol: float = MATCH_TOL_M) -> np.ndarray:
    """Index in ``vtu_xyz`` of each participant node (nearest reference coordinate); ``SystemExit`` if any match is farther than ``tol``."""
    from scipy.spatial import cKDTree

    d, idx = cKDTree(np.asarray(vtu_xyz, float)).query(np.asarray(part_xyz, float))
    if float(d.max()) > tol:
        raise SystemExit(f"participant node farther than {tol} m from every stored node (max {float(d.max()):.3e} m): the coordinates do not match")
    return idx


def strip_resultants_bd(F_blade_mesh, idx, strips) -> np.ndarray:
    """Per strip, the resultant of the nodal forces ``F_blade_mesh`` (stored numbering, straight blade mesh frame) over the strip's nodes, in BeamDyn components (x flap, y edge, z axial)."""
    import l5tw_t5d_core as C

    return np.array([C.mesh_to_bd(F_blade_mesh[idx[s.node_indices]].sum(0)[None, :])[0] if len(s.node_indices) else np.zeros(3) for s in strips])


def scatter(rows, idx, n: int) -> np.ndarray:
    """Participant rows placed on the stored-node numbering (zeros on the nodes the coupling does not carry)."""
    out = np.zeros((n, np.asarray(rows).shape[1]))
    out[np.asarray(idx)] = rows
    return out


# ------------------------------------------------------------------------------------------------------------
# the run
# ------------------------------------------------------------------------------------------------------------
def build_participant(run: Path, pin: bool = True):
    """The production participant of the run's own ``case/fluid.yaml`` (as ``tools/l5tw_t5_rigid.py``).

    T140 (2026-12-27): ``run`` is a STORED run, so an absent ``bem.twist_estimator`` is resolved by the stored-run rule of ``tools/l5tw_t136_pin.py`` (``pin_stored``: key present -> untouched; key
    absent and no ``bem_twist_estimator.json`` -> ``ring``, the read of a run made before T127, b1778715; key absent with the record -> left as it ran) and the sentence is printed on stderr.  Without
    it a key-less pre-T127 run was rebuilt with today's default, ``flat_cut``, which it never read.  This is the loader of ``l5tw_t62_replay``, ``t62_startup``, ``t63_rigid``, ``t66_replay``,
    ``t68_instrument``, ``t76_instrument`` and ``t80_reverse_swap``.  When the caller already wraps the constructor (``PIN.build_participant(run, T58.build_participant)``, the nine tools of T136)
    the wrapper pins and reports, and this function does not do it a second time.  ``pin=False`` is the old behaviour, kept for the proof of T140 (``logs/l5_twoway/t140/pin_proof.py``) only.
    """
    import l5tw_t136_pin as PIN
    import yaml
    from aeroelast.cli import run_bem_fsi as cli
    from aeroelast.solvers.bem.fsi_participant import build_from_config

    cfg_path = run / "case" / "fluid.yaml"
    cfg = yaml.safe_load(cfg_path.read_text())
    for key in ("config_file", "blade_file"):
        if key in cfg and not Path(cfg[key]).is_absolute():
            cfg[key] = str((cfg_path.parent / cfg[key]).resolve())
    if pin and getattr(build_from_config, "__module__", None) != PIN.__name__:  # not already inside the T136 wrapper
        print(f"T136 twist_estimator of {cfg_path}: {PIN.pin_stored(cfg, run)}", file=sys.stderr)
    mesh, viz_mesh, element_properties = cli._build_mesh(cfg, cfg_path)
    part = build_from_config(mesh, cfg, viz_mesh=viz_mesh, element_properties=cli._effective_element_properties(cfg, element_properties))
    return part, cfg


def kn(v) -> dict:
    return {k: float(x) / 1e3 for k, x in zip(("Fxr", "Fyr", "Fzr"), v, strict=True)}


def run(a, stamp) -> dict:
    import l5_oneway_bd_parity as bp
    import l5tw_t52_static as S52
    import l5tw_t5_core as C5
    import l5tw_t5d_core as C
    import l5tw_t5f_core as F5
    import twist_p1 as tp

    hub = 3.97
    times = F5.snapshot_times(60.0, 2.0)
    perf = C5.read_csv_columns(a.run / "results" / "rotor_performance.csv")
    snaps = [F5.snapshot_mean_fields(a.run, [t]) for t in times]
    X = snaps[0]["X"]
    Um = np.mean([s["U"] for s in snaps], axis=0)
    Fm_stored = np.mean([s["F"] for s in snaps], axis=0)
    angles = [float(perf["Angle [deg]"][int(np.argmin(np.abs(perf["Time [s]"] - t)))]) for t in times]
    stamp(f"{X.shape[0]} stored nodes, snapshots {times}, angles {angles}")
    part, cfg = build_participant(a.run)
    bem = cfg["bem"]
    idx = match_nodes(part._ref_coords, X)
    stamp(f"participant {len(idx)} nodes matched to the stored coordinates (tolerance {MATCH_TOL_M} m); bem flags "
          f"{ {k: bem.get(k) for k in ('deformed_precurve', 'deformed_presweep', 'deformed_load_direction', 'structural_velocity')} }")
    if bool(part._bem_cfg.get("deformed_load_direction", False)):
        raise SystemExit("the run's own case already has the key on: this tool needs the key-off case of T51")
    u_part = Um[idx]
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    Xb = C.to_blade_frame_points(X, T57.CONE, (0.0, 0.0, -hub))

    def loads(key_on: bool):
        part._bem_cfg["deformed_load_direction"] = bool(key_on)
        fs = []
        for ang in angles:
            part._partner_theta = np.radians(ang)
            f, res = part._compute_forces(u_part)
            fs.append(scatter(f, idx, len(X)))
        Fm = np.mean(fs, axis=0)
        part._bem_cfg.pop("deformed_load_direction", None)
        Fb = C.to_blade_frame_vectors(Fm, T57.CONE)
        rows, _F, _M, z_all = bp.bin_rows(Xb, Fb, kp_bd)
        F_root, _ = S52.row_resultants(rows, kp_bd)
        thrust, torque = T57.rotor_thrust_torque(X, Fm)
        return {"Fm": Fm, "rows": rows, "z": z_all, "root_kN": kn(F_root), "thrust_N": thrust, "torque_Nm": torque}

    off = loads(False)
    stamp(f"key off: root resultant kN {off['root_kN']}")
    on = loads(True)
    stamp(f"key on : root resultant kN {on['root_kN']}")
    t57 = json.loads(a.t57.read_text())["result"]
    stored = t57["T51_mean_kN"]
    of = t57["openfast_applied_R0_kN"]
    ref = json.loads(a.refs.read_text())["runs"]["R0"]["H2b_i"]["openfast_applied"]
    of_ref = {"Fxr": ref["Fxr"] / 1e3, "Fyr": ref["Fyr"] / 1e3, "Fzr": ref["Fzr"] / 1e3}
    if any(abs(of[k] - of_ref[k]) > 1e-6 for k in of):
        raise SystemExit("OpenFAST references of T57 and static_group2.json disagree")
    g_off = gate_off(off["root_kN"], stored)
    rd = reading(off["root_kN"], on["root_kN"], of)
    res = {"stored_T51_kN": stored, "offline_key_off_kN": off["root_kN"], "offline_key_on_kN": on["root_kN"], "openfast_applied_R0_kN": of,
           "G_off": g_off, "reading": rd if g_off["pass"] else "withheld: G-off failed", "reading_if_it_were_released": rd,
           "info_thrust_N": {"key_off": off["thrust_N"], "key_on": on["thrust_N"], "rel_change": on["thrust_N"] / off["thrust_N"] - 1.0},
           "info_torque_Nm": {"key_off": off["torque_Nm"], "key_on": on["torque_Nm"], "rel_change": on["torque_Nm"] / off["torque_Nm"] - 1.0},
           "t57_one_pass_prediction_Fzr_kN": -79.12}
    # ---- slab scatter: strip-level check on the STORED mean forces (README 5) ------------------------------------------------------------------------
    proj = part._projector
    a_k = np.asarray(proj._strip_prebend_cone, float)
    Fb_st = C.to_blade_frame_vectors(Fm_stored, T57.CONE)
    strip_bd = strip_resultants_bd(Fb_st, idx, proj._strips)
    sc = strip_angle_check(strip_bd[:, 0], strip_bd[:, 2], a_k)
    # the same on the slab bins of the stored forces (T57's G3b number, recomputed here for the side-by-side) and of the offline key-off forces
    def slab_dev(rows, z):
        alpha = T57.load_angle(rows[:, 1], rows[:, 3])
        ak = T57.nearest_station_values(z, np.asarray(part._blade_aero.r, float) - float(part._blade_aero.hub_radius), a_k)
        gate = T57.angle_gate(alpha, ak, rows[:, 1])
        return {"max_deg": gate["max_deg"], "mean_deg": gate["mean_deg"], "n_judged": gate["n_judged"], "n_over_0.15deg": int((np.degrees(np.abs(alpha - ak))[rows[:, 1] >= 0.05 * rows[:, 1].max()] > 0.15).sum())}
    rows_st, _, _, z_st = bp.bin_rows(Xb, Fb_st, kp_bd)
    strip_off = strip_resultants_bd(C.to_blade_frame_vectors(off["Fm"], T57.CONE), idx, proj._strips)
    res_scatter = {"strip_level_stored": sc, "slab_level_stored": slab_dev(rows_st, z_st), "slab_level_offline_key_off": slab_dev(off["rows"], off["z"]),
                   "strip_level_offline_key_off": strip_angle_check(strip_off[:, 0], strip_off[:, 2], a_k),
                   "strip_width_m_median": float(np.median([s.dr for s in proj._strips])), "slab_width_m": float(bp.STRIP_M), "n_strips": len(proj._strips)}
    stamp(f"G-off {g_off}; reading {res['reading']}")
    stamp(f"slab scatter: {res_scatter}")
    return {"config": {"run": str(a.run), "snapshots_s": times, "angles_deg": angles, "bem_flags": {k: bem.get(k) for k in ("deformed_precurve", "deformed_presweep", "deformed_twist", "deformed_radius", "structural_velocity", "precone", "tilt")},
                       "nodes_stored": int(len(X)), "nodes_participant": int(len(idx)), "n_strips": len(proj._strips)},
            "result": res, "slab_scatter": res_scatter}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--refs", type=Path, required=True)
    ap.add_argument("--t57", type=Path, required=True, help="logs/l5_twoway/t57axial/axial.json")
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
