#!/usr/bin/env python3
"""L5 two-way T42 part 2 (S18, S5): per-azimuth mirror check of the BEM frame (stage ``azimuth``) and hub-radius / radial matching (stage ``radial``).

    scripts/aeroenv.sh python tools/l5tw_t42_frame_checks.py azimuth   # -> logs/l5_twoway/t42/azimuth.json
    scripts/aeroenv.sh python tools/l5tw_t42_frame_checks.py radial    # -> logs/l5_twoway/t42/radial.json  (builds the N20 mesh and the production participant)

Criteria were written before the numbers in ``logs/l5_twoway/t42/README.md`` (part 2, C-A and C-B).  The pure functions are tested in
``tools/tests/test_l5tw_t42_frame_checks.py``.  Nothing under ``src/`` or ``crates/`` is modified; the production frame is built through the production
``BEMSolver`` (``l5tw_t42_sweep_sign._solver``) and compared with CCBlade's own documented frame.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "logs/l5_twoway/t42"
SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
RUN = SCRATCH / "l5_twoway/t24/n20_sv_tight60_kgu_false-11780239"
RIGID = REPO / "logs/l5_twoway/t23/rigid_cone_N20_t23.json"
R_ROTOR, R_HUB = 120.97, 3.97
RR = (0.6, 0.8, 0.95)


# ---------------------------------------------------------------------------------------------------------------
# pure functions (tested)
# ---------------------------------------------------------------------------------------------------------------
def harmonic_1p(psi_deg, x) -> tuple[float, float, float]:
    """``(a0, A, phi_deg)`` of the least-squares ``x = a0 + A cos(psi - phi)``; ``phi`` in (-180, 180]."""
    psi = np.radians(np.asarray(psi_deg, float))
    x = np.asarray(x, float)
    if psi.size < 3 or psi.shape != x.shape:
        raise ValueError("need >= 3 samples of one shape")
    M = np.column_stack([np.ones_like(psi), np.cos(psi), np.sin(psi)])
    a0, a, b = np.linalg.lstsq(M, x, rcond=None)[0]
    return float(a0), float(math.hypot(a, b)), float(math.degrees(math.atan2(b, a)))


def mirror_index(psi_deg) -> list[int]:
    """For each ``psi`` the index of ``-psi`` (mod 360) in the same list; the set must be closed under negation."""
    psi = [float(p) % 360.0 for p in psi_deg]
    out = []
    for p in psi:
        t = (-p) % 360.0
        hit = [i for i, q in enumerate(psi) if abs(((q - t + 180.0) % 360.0) - 180.0) < 1e-9]
        if not hit:
            raise ValueError(f"-psi of {p} deg is not in the set")
        out.append(hit[0])
    return out


def max_abs_diff(a, b) -> tuple[float, tuple[int, int]]:
    """``(max |a - b|, (i, j))`` of two 2-D arrays of one shape."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != b.shape:
        raise ValueError("shape mismatch")
    d = np.abs(a - b)
    i, j = np.unravel_index(int(np.argmax(d)), d.shape)
    return float(d[i, j]), (int(i), int(j))


def relative_to_mean(err, loads) -> np.ndarray:
    """``err / mean_psi(loads)`` per strip; arrays are (psi, strip)."""
    mean = np.mean(np.asarray(loads, float), axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.asarray(err, float) / mean


def unconed_span_coordinate(X, X0, R) -> np.ndarray:
    """Blade-frame span coordinate ``((X - X0) R)_z`` of nodes of a mesh coned as ``X = X0 + R (X_u - X0)``: ``z_u + Rhub`` for ``X0 = (0, 0, -Rhub)``."""
    d = np.asarray(X, float) - np.asarray(X0, float)
    return (d @ np.asarray(R, float))[:, 2]


def strip_offsets(r_stations, zb_by_strip) -> list[dict]:
    """Per strip ``k``: node count, min / max / mean blade-frame span coordinate and ``resid = mean - r_k`` (NaN for an empty strip)."""
    rows = []
    for k, r in enumerate(np.asarray(r_stations, float)):
        z = np.asarray(zb_by_strip.get(k, []), float)
        if z.size == 0:
            rows.append({"k": k, "r": float(r), "n": 0, "zmin": math.nan, "zmax": math.nan, "zmean": math.nan, "resid": math.nan})
        else:
            rows.append({"k": k, "r": float(r), "n": int(z.size), "zmin": float(z.min()), "zmax": float(z.max()), "zmean": float(z.mean()),
                         "resid": float(z.mean() - r)})
    return rows


def centroid_radius(f, r) -> float:
    """``sum(f r) / sum(f)``."""
    f, r = np.asarray(f, float), np.asarray(r, float)
    s = float(f.sum())
    if s == 0.0:
        raise ValueError("zero total force")
    return float((f * r).sum() / s)


def slope(x, y) -> float:
    """Least-squares slope of ``y(x)`` (NaNs dropped)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y)
    return float(np.polyfit(x[m], y[m], 1)[0])


def offset_to_degrees(dz_m: float, grad_deg_per_m: float) -> float:
    """Twist change [deg] of a span offset ``dz`` [m] at a local twist gradient."""
    return float(dz_m * grad_deg_per_m)


def station_r(rR: float, R: float) -> float:
    """Hub-datum radius of the station ``r/R`` (the argument of ``l5tw_t5_core.at_rR``)."""
    return float(rR * R)


def station_z(rR: float, R: float, hub: float) -> float:
    """Blade-root-referenced span position of the station ``r/R`` (the argument of the OpenFAST interpolation over ``z_qp``)."""
    return float(rR * R - hub)


# ---------------------------------------------------------------------------------------------------------------
# stage azimuth
# ---------------------------------------------------------------------------------------------------------------
def _setup():
    sys.path.insert(0, str(REPO / "src"))
    sys.path.insert(0, str(REPO / "tools"))
    import l5tw_t4_run as T4
    import l5tw_t4_shape as S
    import l5tw_t31_openfast_twin as TW

    ba, kw, v, rpm, pitch = T4.production_bem()
    f = TW.field()
    z = ba.r - ba.hub_radius
    pre = np.array([s.prebend for s in ba.stations])
    flap = S.shape_at(f["zq"], f["of"]["bd"]["flap"], z)
    states = {"rigid": ba, "deformed_flap": T4.with_prebend(ba, pre + flap)}
    return states, kw, v, rpm, pitch


def _blade_integrals(rot, Np, Tp) -> tuple[float, float, float]:
    from ccblade import _bem

    T, _Y, _Z, Q, M = _bem.thrusttorque(Np, Tp, rot.r, rot.precurve, rot.presweep, rot.precone, rot.Rhub, rot.Rtip, rot.precurveTip, rot.presweepTip)
    return float(T), float(Q), float(M)


def _scan(sol, v, rpm, pitch, psi):
    rot = sol.rotor
    Np = np.zeros((len(psi), len(rot.r)))
    Tp = np.zeros_like(Np)
    for i, p in enumerate(psi):
        loads, _ = rot.distributedAeroLoads(v, rpm, pitch, float(p))
        Np[i], Tp[i] = loads["Np"], loads["Tp"]
    tq = np.array([_blade_integrals(rot, Np[i], Tp[i]) for i in range(len(psi))])
    return Np, Tp, tq


def cmd_azimuth(_a) -> int:
    import l5tw_t42_sweep_sign as W

    states, kw0, v, rpm, pitch = _setup()
    psi72 = np.arange(0.0, 360.0, 5.0)
    psi8 = np.arange(0.0, 360.0, 45.0)
    i8 = [int(np.argmin(np.abs(psi72 - p))) for p in psi8]
    mir72 = mirror_index(psi72)
    doc = {"setup": {"v": v, "rpm": rpm, "pitch": pitch, "kw": kw0, "psi8": psi8.tolist(), "n_psi_fit": len(psi72), "dVy_tilt_m_s": v * math.sin(math.radians(6.0))}, "cases": {}}
    for shear in (0.0, 0.2):
        kw = {**kw0, "shear_exp": shear}
        for sname, ba in states.items():
            sp = W._solver(ba, kw, "production")
            sf = W._solver(ba, kw, "physical")
            Np_p, Tp_p, tq_p = _scan(sp, v, rpm, pitch, psi72)
            Np_f, Tp_f, tq_f = _scan(sf, v, rpm, pitch, psi72)
            rec = {}
            # A1: P_prod(psi) = P_phys(-psi)
            for nm, P, F in (("Np", Np_p, Np_f), ("Tp", Tp_p, Tp_f)):
                d1, (i1, j1) = max_abs_diff(P, F[mir72])
                mean = np.mean(F, axis=0)
                rec[f"A1_{nm}_max_abs_N_per_m"] = d1
                rec[f"A1_{nm}_max_rel_of_strip_mean"] = float(np.max(np.abs(P - F[mir72]) / np.abs(mean)))
                # A2: the error applied to the shell
                D = (P - F)  # (psi72, strip)
                Dp8 = D[i8]
                d2, (ia, ja) = max_abs_diff(Dp8, np.zeros_like(Dp8))
                rel = relative_to_mean(D, F)
                big = np.abs(mean) > 0.05 * np.max(np.abs(mean))
                rel_big = np.where(big[None, :], np.abs(rel), 0.0)
                ib, jb = np.unravel_index(int(np.argmax(rel_big)), rel_big.shape)
                even = D + D[mir72]
                a0 = np.mean(D, axis=0)
                cos1 = 2 * np.mean(D * np.cos(np.radians(psi72))[:, None], axis=0)
                sin1 = 2 * np.mean(D * np.sin(np.radians(psi72))[:, None], axis=0)
                rms = np.sqrt(np.mean(D**2, axis=0))
                share = np.sqrt(np.mean((sin1[None, :] * np.sin(np.radians(psi72))[:, None]) ** 2, axis=0)) / np.where(rms > 0, rms, np.inf)
                rec[f"A2_{nm}"] = {"peak_psi8_abs_N_per_m": d2, "peak_psi8_at": {"psi": float(psi8[ia]), "strip": int(ja), "r": float(sp.rotor.r[ja]), "local_mean": float(mean[ja]),
                                                                              "rel_to_mean": float(Dp8[ia, ja] / mean[ja])},
                                   "peak_rel_big_strips": {"value": float(rel_big[ib, jb]), "psi": float(psi72[ib]), "strip": int(jb), "r": float(sp.rotor.r[jb]), "abs_N_per_m": float(D[ib, jb])},
                                   "even_part_max_over_mean": float(np.max(np.abs(even) / np.abs(mean)[None, :])),
                                   "azimuth_mean_over_mean": float(np.max(np.abs(a0) / np.abs(mean))),
                                   "cos1_over_mean": float(np.max(np.abs(cos1) / np.abs(mean))), "sin1_over_mean_max": float(np.max(np.abs(sin1) / np.abs(mean))),
                                   "sin1_share_of_rms_min_over_loaded_strips": float(np.min(share[big])),
                                   "per_strip": {"r": np.asarray(sp.rotor.r).tolist(), "mean_phys": mean.tolist(), "err_psi90_N_per_m": D[int(np.argmin(np.abs(psi72 - 90.0)))].tolist(),
                                                 "rel_psi90": rel[int(np.argmin(np.abs(psi72 - 90.0)))].tolist(), "sin1_amp_N_per_m": sin1.tolist()}}
            # A3: 1P of the blade integrals
            h = {}
            for ci, cn in enumerate(("thrust_N", "torque_Nm", "flap_moment_Nm")):
                a0p, Ap, php = harmonic_1p(psi72, tq_p[:, ci])
                a0f, Af, phf = harmonic_1p(psi72, tq_f[:, ci])
                a0d, Ad, phd = harmonic_1p(psi72, tq_p[:, ci] - tq_f[:, ci])
                h[cn] = {"mean_prod": a0p, "mean_phys": a0f, "A_prod": Ap, "A_phys": Af, "phi_prod_deg": php, "phi_phys_deg": phf,
                         "A_over_mean_phys": Af / a0f, "error_1P_amplitude": Ad, "error_1P_over_mean": Ad / a0f, "error_phi_deg": phd,
                         "mirror_check_phi_sum_deg": ((php + phf + 180.0) % 360.0) - 180.0, "mirror_check_dA_rel": abs(Ap - Af) / Af}
            rec["A3_blade"] = h
            doc["cases"][f"{sname}/shear{shear:g}"] = rec
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "azimuth.json").write_text(json.dumps(doc, indent=1) + "\n")
    for k, rec in doc["cases"].items():
        a2 = rec["A2_Np"]
        print(f"{k}: A1 Np {rec['A1_Np_max_abs_N_per_m']:.2e} N/m (rel {rec['A1_Np_max_rel_of_strip_mean']:.1e}), Tp {rec['A1_Tp_max_abs_N_per_m']:.2e} (rel {rec['A1_Tp_max_rel_of_strip_mean']:.1e})")
        print(f"   A2 Np psi8 peak {a2['peak_psi8_abs_N_per_m']:.1f} N/m at {a2['peak_psi8_at']}; rel big strips {a2['peak_rel_big_strips']}; even {a2['even_part_max_over_mean']:.1e} mean {a2['azimuth_mean_over_mean']:.1e} cos1 {a2['cos1_over_mean']:.1e} sin1 {a2['sin1_over_mean_max']:.3e} share {a2['sin1_share_of_rms_min_over_loaded_strips']:.4f}")
        for nm in ("Np", "Tp"):
            ps = rec[f"A2_{nm}"]["per_strip"]
            rr = np.asarray(ps["r"]) / ps["r"][-1]
            sel = [int(np.argmin(np.abs(rr - q))) for q in (0.25, 0.5, 0.75, 0.9, 0.95)]
            print(f"   A2 {nm} psi=90 per strip r/R: " + "; ".join(f"{rr[i]:.2f}: mean {ps['mean_phys'][i]:.0f} err {ps['err_psi90_N_per_m'][i]:+.1f} N/m ({100 * ps['rel_psi90'][i]:+.1f} %)" for i in sel))
        a2t = rec["A2_Tp"]
        print(f"   A2 Tp psi8 peak {a2t['peak_psi8_abs_N_per_m']:.2f} N/m at {a2t['peak_psi8_at']}; rel big {a2t['peak_rel_big_strips']['value']:.4f}")
        for cn, x in rec["A3_blade"].items():
            print(f"   A3 {cn}: mean {x['mean_phys']:.5g}  A_phys {x['A_phys']:.4g} ({100 * x['A_over_mean_phys']:.3f} %) phi_phys {x['phi_phys_deg']:+.2f}  A_prod {x['A_prod']:.4g} phi_prod {x['phi_prod_deg']:+.2f}  error 1P {x['error_1P_amplitude']:.4g} ({100 * x['error_1P_over_mean']:.3f} % of mean)  dA {x['mirror_check_dA_rel']:.1e}  phi sum {x['mirror_check_phi_sum_deg']:.1e}")
    return 0


# ---------------------------------------------------------------------------------------------------------------
# stage radial
# ---------------------------------------------------------------------------------------------------------------
def _participant():
    import yaml

    sys.path.insert(0, str(REPO / "src"))
    sys.path.insert(0, str(REPO / "tools"))
    import l7a_common as c
    from aeroelast.cli.run_bem_fsi import _build_mesh

    fy = RUN / "case/fluid.yaml"
    cfg = yaml.safe_load(fy.read_text())
    cfg["config_file"] = str((fy.parent / cfg["config_file"]).resolve())
    cmesh, viz, _ = _build_mesh(cfg, fy)
    prod = c.make_participant(cfg, cmesh, viz, None)
    return c, cfg, prod


def cmd_radial(_a) -> int:
    import yaml

    from aeroelast.core.mesh.cone import cone_rotation
    from aeroelast.solvers.bem.force_projection import strip_edges

    c, cfg, prod = _participant()
    ba = prod._blade_aero
    bem = cfg["bem"]
    solid = yaml.safe_load((RUN / "case/solid.yaml").read_text())
    rot_cfg = solid["solver"]["rotor"]
    rhub = float(bem["hub_radius"])
    precone = float(bem["precone"])
    X0 = np.array([0.0, 0.0, -rhub])
    R = cone_rotation(precone)
    X = np.asarray(prod._ref_coords, float)
    zb = unconed_span_coordinate(X, X0, R)
    r_k = np.asarray(prod._ref_r, float)
    doc: dict = {"B1": {}, "B2": {}, "B3": {}, "B4": {}}
    # --- B1
    tip_r = float(ba.tip_radius)
    doc["B1"]["constants"] = {"Rhub_BladeAero": float(ba.hub_radius), "Rhub_yaml_bem.hub_radius": rhub, "L_blade_length": float(ba.blade_length), "Rtip_BladeAero.tip_radius": tip_r,
                              "rotor_radius_BladeAero": float(ba.rotor_radius), "r_first": float(r_k[0]), "r_last": float(r_k[-1]), "n_strips": int(len(r_k)),
                              "source_hub": "windIO hub.diameter 7.94 / 2 (aerodynamics.py:502); the load_blade_aero hub_radius argument is not read there",
                              "eta_first_last": [float(ba.stations[0].span_fraction), float(ba.stations[-1].span_fraction)]}
    proj = prod._projector
    nodes_by_strip = {k: np.asarray(s.node_indices, int) for k, s in enumerate(proj._strips)}
    zb_by = {k: zb[idx] for k, idx in nodes_by_strip.items()}
    rows = strip_offsets(r_k, zb_by)
    span_dir = np.asarray(prod._span_dir, float)
    node_span = X @ span_dir
    shift = float(node_span.min() - r_k[0])
    r_anch = r_k + shift
    r_low, r_high = strip_edges(r_anch)
    for k, row in enumerate(rows):
        idx = nodes_by_strip[k]
        row["eta"] = float(ba.stations[k].span_fraction)
        row["zraw_min"] = float(X[idx, 2].min()) if idx.size else math.nan
        row["zraw_max"] = float(X[idx, 2].max()) if idx.size else math.nan
        row["zraw_mean_plus_Rhub"] = float(X[idx, 2].mean() + rhub) if idx.size else math.nan
        row["resid_raw"] = row["zraw_mean_plus_Rhub"] - row["r"] if idx.size else math.nan
        row["proj_station_r_anchored"] = float(r_anch[k])
        row["proj_node_span_mean_minus_anchored"] = float(node_span[idx].mean() - r_anch[k]) if idx.size else math.nan
        row["edge_low_high_blade_r"] = [float(r_low[k] - shift), float(r_high[k] - shift)]
        row["width"] = float(r_high[k] - r_low[k])
        rings = prod._strip_ring_indices[k]
        row["rings_n_nodes"] = int(len(rings))
        row["rings_zb_mean"] = float(zb[np.asarray(rings, int)].mean()) if len(rings) else math.nan
        row["rings_resid"] = row["rings_zb_mean"] - row["r"] if len(rings) else math.nan
    doc["B1"]["rows"] = rows
    res = np.array([r["resid"] for r in rows])
    res_ring = np.array([r["rings_resid"] for r in rows])
    widths = np.array([r["width"] for r in rows])
    kk = np.arange(len(rows), dtype=float)
    doc["B1"]["summary"] = {"anchor_shift_mesh_span_min_minus_r0": shift, "mean_resid_nodes": float(np.nanmean(res)), "max_abs_resid_nodes": float(np.nanmax(np.abs(res))),
                            "slope_resid_nodes_per_strip": slope(kk, res), "mean_resid_rings": float(np.nanmean(res_ring)), "max_abs_resid_rings": float(np.nanmax(np.abs(res_ring))),
                            "slope_resid_rings_per_strip": slope(kk, res_ring), "median_width": float(np.median(widths)), "n_empty_strips": int(sum(r["n"] == 0 for r in rows)),
                            "mean_resid_raw_plus_Rhub": float(np.nanmean([r["resid_raw"] for r in rows])),
                            "max_resid_over_half_width": float(np.nanmax(np.abs(res) / (0.5 * widths))),
                            "slope_resid_nodes_m_per_m": slope(r_k, res)}
    # --- B2
    f_cpl, results = c.mean_load(prod)
    n_b = int(bem["n_blades"])
    omega_rpm = prod._current_omega * 60.0 / (2.0 * math.pi)
    ref = prod._bem_solver.compute(float(bem["wind_speed"]), omega_rpm, float(bem["pitch"]))
    axis = np.asarray(bem["normal_direction"], float)
    f_ax = f_cpl @ axis
    f_tan = f_cpl @ np.array([1.0, 0.0, 0.0])
    dr = proj.strip_widths(results[0])
    Np = np.mean([np.asarray(r.Np) for r in results], axis=0)
    Tp = np.mean([np.asarray(r.Tp) for r in results], axis=0)
    r_bem = np.asarray(results[0].r, float)
    F = f_cpl.sum(axis=0)
    q_nodal = float((np.cross(X - X0, f_cpl) @ axis).sum())
    doc["B2"] = {"axial": {"r_c_shell_zb": centroid_radius(f_ax, zb), "r_c_shell_user_form_zraw_plus_Rhub": centroid_radius(f_ax, X[:, 2] + rhub),
                           "r_c_BEM_NpDrR": centroid_radius(Np * dr, r_bem), "r_c_shell_without_Rhub_arm": centroid_radius(f_ax, zb - rhub)},
                 "tangential": {"r_c_shell_zb": centroid_radius(f_tan, zb), "r_c_shell_user_form_zraw_plus_Rhub": centroid_radius(f_tan, X[:, 2] + rhub),
                                "r_c_BEM_TpDrR": centroid_radius(Tp * dr, r_bem), "r_c_shell_without_Rhub_arm": centroid_radius(f_tan, zb - rhub)},
                 "F_axial_over_T3_minus_1": float(F @ axis / (float(ref.thrust) / n_b) - 1.0), "Q_nodal_over_Q3_minus_1": float(q_nodal / (float(ref.torque) / n_b) - 1.0),
                 "F_axial_N": float(F @ axis), "T3_N": float(ref.thrust) / n_b, "Q_nodal_Nm": q_nodal, "Q3_Nm": float(ref.torque) / n_b,
                 "Q_nodal_arm": "cross(X - X0, f) . y with X0 = (0, 0, -Rhub): the arm includes Rhub (the mesh root sits at z = 0, the hub centre at z = -Rhub)"}
    for k_ in ("axial", "tangential"):
        d = doc["B2"][k_]
        key = [x for x in d if x.startswith("r_c_BEM")][0]
        d["diff_shell_zb_minus_BEM_m"] = d["r_c_shell_zb"] - d[key]
        d["diff_rel"] = d["diff_shell_zb_minus_BEM_m"] / d[key]
        d["diff_user_form_minus_BEM_m"] = d["r_c_shell_user_form_zraw_plus_Rhub"] - d[key]
        d["diff_without_Rhub_minus_BEM_m"] = d["r_c_shell_without_Rhub_arm"] - d[key]
    # --- B3
    axis_dir = np.asarray(rot_cfg["rotation_axis"], float)
    axis_dir /= np.linalg.norm(axis_dir)
    cen = np.asarray(rot_cfg["rotation_center"], float)
    d = X - cen
    rad = np.linalg.norm(d - np.outer(d @ axis_dir, axis_dir), axis=1)
    i_root, i_tip = int(np.argmin(zb)), int(np.argmax(zb))
    doc["B3"] = {"rotation_center_solid_yaml": cen.tolist(), "rotation_axis": axis_dir.tolist(), "hub_radius_solid_bem_block": float(solid["bem"]["hub_radius"]), "precone_solid_bem_block": float(solid["bem"]["precone"]),
                 "centrifugal_radius_root_node": float(rad[i_root]), "centrifugal_radius_tip_node": float(rad[i_tip]), "zb_root": float(zb[i_root]), "zb_tip": float(zb[i_tip]),
                 "expected_root_Rhub_cos_cone": rhub * math.cos(math.radians(precone)), "expected_tip_zb_cos_cone_approx": float(zb[i_tip] * math.cos(math.radians(precone))),
                 "root_node_coords": X[i_root].tolist(), "tip_node_coords": X[i_tip].tolist()}
    # --- B4
    import l5tw_t5_core as C5
    import l5tw_t5_report as RP

    rig = json.loads(RIGID.read_text())
    r_ref = np.asarray(rig["r_m"], float)
    tw_ref = np.asarray(rig["twist_ref_deg"], float)
    sense = float(rig["twist_mesh_to_bem"])
    t_last = sorted((float(p.name) for p in (RUN / "bem_fsi_results").iterdir() if p.is_dir() and (p / "bem_sectional.csv").exists()))[-1]
    s = C5.read_csv_columns(RUN / "bem_fsi_results" / C5.window_dir_name(t_last) / "bem_sectional.csv")
    ours_prof = C5.elastic_twist_mesh_deg(s["twist[deg]"], tw_ref, sense)
    of = {lab: RP.of_twist(lab) for lab in ("sonata",)}
    z_qp = np.asarray(of["sonata"]["z_qp_m"], float)
    of_prof = np.asarray(of["sonata"]["deg"], float)
    rows4 = []
    for x in RR:
        r_x, z_x = station_r(x, R_ROTOR), station_z(x, R_ROTOR, R_HUB)
        z_ours = r_x - R_HUB  # our read: at_rR(r_ref, ...) at hub-datum r_x -> span position r_x - Rhub
        g_o = float(np.interp(z_ours + 1.0, r_ref - R_HUB, ours_prof) - np.interp(z_ours - 1.0, r_ref - R_HUB, ours_prof)) / 2.0
        g_f = float(np.interp(z_x + 1.0, z_qp, of_prof) - np.interp(z_x - 1.0, z_qp, of_prof)) / 2.0
        d_rad = 0.95 * 0.0 + x * (R_ROTOR - float(ba.rotor_radius))
        rows4.append({"rR": x, "r_hub_datum_m": r_x, "z_ours_m": z_ours, "z_OpenFAST_m": z_x, "diff_m": z_ours - z_x,
                      "ours_read_deg": C5.at_rR(r_ref, ours_prof, x), "OpenFAST_read_deg": float(np.interp(z_x, z_qp, of_prof)),
                      "grad_ours_deg_per_m": g_o, "grad_OF_deg_per_m": g_f,
                      "offset_Rhub_deg_ours": offset_to_degrees(R_HUB, g_o), "offset_Rhub_deg_OF": offset_to_degrees(R_HUB, g_f),
                      "offset_rotor_radius_m": d_rad, "offset_rotor_radius_deg_ours": offset_to_degrees(d_rad, g_o), "offset_rotor_radius_deg_OF": offset_to_degrees(d_rad, g_f)})
    doc["B4"] = {"R_ROTOR_used_by_the_read": R_ROTOR, "R_HUB": R_HUB, "rotor_radius_BladeAero": float(ba.rotor_radius), "strip_r_range": [float(r_ref[0]), float(r_ref[-1])],
                 "z_qp_range": [float(z_qp[0]), float(z_qp[-1])], "last_window_s": t_last, "rows": rows4,
                 "OpenFAST_deck": "ElastoDyn TipRad 120.97 (apex to tip), HubRad 3.97 (apex to blade root): l5_twoway/t3/rigid/ElastoDyn.dat:46-47"}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "radial.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    print("B1 constants", doc["B1"]["constants"])
    print("B1 summary", doc["B1"]["summary"])
    for r_ in rows:
        if r_["k"] % 5 == 0 or r_["k"] < 3 or r_["k"] >= len(rows) - 3:
            print(f"k {r_['k']:2d} eta {r_['eta']:.4f} r {r_['r']:8.3f} n {r_['n']:4d} zb[{r_['zmin']:8.3f},{r_['zmax']:8.3f}] mean {r_['zmean']:8.3f} resid {r_['resid']:+.3f} rings resid {r_['rings_resid']:+.3f} raw+Rhub resid {r_['resid_raw']:+.3f} width {r_['width']:.3f}")
    print("B2", json.dumps({k_: v_ for k_, v_ in doc["B2"].items() if k_ not in ("Q_nodal_arm",)}, indent=None))
    print("B3", doc["B3"])
    for r_ in rows4:
        print("B4", r_)
    return 0


def cmd_coupled1p(_a) -> int:
    """A6: 1P amplitude / phase of the tip flap and edge in our run 11780239 and in the OpenFAST flexible runs (last whole revolution), phase against the azimuth."""
    sys.path.insert(0, str(REPO / "tools"))
    import l5tw_t4_shape as S
    import l5tw_t5_core as C5

    t_rev = 60.0 / 7.56
    rep = C5.read_csv_columns(RUN / "bem_fsi_results/bem_report.csv")
    t = rep["Time [s]"]
    t_end = float(t[-1])
    m = C5.rev_mask(t, t_end, t_rev, 0)
    omega = 7.56 * 2.0 * math.pi / 60.0
    psi_o = np.degrees(omega * t[m]) % 360.0
    out = {"ours": {"run": str(RUN), "t_end_s": t_end, "n_samples": int(m.sum()), "azimuth": "psi = omega t (theta = omega t, bem.azimuth 0)"}, "openfast": {}}
    for nm, col, sg in (("tip_flap_m", "Tip Disp Y [m]", 1.0), ("tip_edge_toward_TE_m", "Tip Disp X [m]", -1.0), ("thrust_N", "Thrust [N]", 1.0), ("torque_Nm", "Torque [N.m]", 1.0)):
        a0, A, ph = harmonic_1p(psi_o, sg * rep[col][m])
        out["ours"][nm] = {"mean": a0, "A": A, "phi_deg": ph, "A_over_mean": A / a0 if a0 else math.nan}
    for lab, path in (("sonata", SCRATCH / "l5_twoway/t3/flex/run.out"), ("deck", SCRATCH / "l5_twoway/openfast/flex/run.out")):
        names, d = S.read_fast_out(path)
        ix = {k: i for i, k in enumerate(names)}
        tt = d[:, 0]
        mm = C5.rev_mask(tt, 60.0, t_rev, 0)
        az = d[mm, ix["Azimuth"]] % 360.0
        out["openfast"][lab] = {"n_samples": int(mm.sum()), "azimuth_first_last_deg": [float(az[0]), float(az[-1])]}
        for nm, col in (("tip_flap_m", "B1TipTDxr"), ("tip_edge_toward_TE_m", "B1TipTDyr"), ("thrust_N", "RotThrust"), ("torque_Nm", "RotTorq")):
            y = d[mm, ix[col]] * (1e3 if col in ("RotThrust", "RotTorq") else 1.0)
            a0, A, ph = harmonic_1p(az, y)
            out["openfast"][lab][nm] = {"mean": a0, "A": A, "phi_deg": ph}
    rows = {}
    for lab in ("sonata", "deck"):
        for nm in ("tip_flap_m", "tip_edge_toward_TE_m"):
            o, f = out["ours"][nm], out["openfast"][lab][nm]
            dsame = ((o["phi_deg"] - f["phi_deg"] + 180.0) % 360.0) - 180.0
            dmir = ((o["phi_deg"] + f["phi_deg"] + 180.0) % 360.0) - 180.0
            rows[f"{lab}/{nm}"] = {"A_ours": o["A"], "A_OF": f["A"], "A_ratio": o["A"] / f["A"], "phi_ours": o["phi_deg"], "phi_OF": f["phi_deg"], "phi_ours_minus_phi_OF": dsame,
                                   "phi_ours_plus_phi_OF": dmir,
                                   "verdict": ("not discriminating" if abs(dsame) <= 30.0 and abs(dmir) <= 30.0 else "confirmed (mirror)" if abs(dmir) <= 30.0 and abs(o["A"] / f["A"] - 1.0) <= 0.3
                                               else "refuted (same phase)" if abs(dsame) <= 30.0 else "neither")}
    out["comparison"] = rows
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "coupled1p.json").write_text(json.dumps(out, indent=1) + "\n")
    for k_, v_ in out["ours"].items():
        if isinstance(v_, dict):
            print("ours", k_, {q: round(x, 5) for q, x in v_.items()})
    for lab, dd in out["openfast"].items():
        for k_, v_ in dd.items():
            if isinstance(v_, dict):
                print("OF", lab, k_, {q: round(x, 5) for q, x in v_.items()})
    for k_, v_ in rows.items():
        print(k_, {q: (round(x, 3) if isinstance(x, float) else x) for q, x in v_.items()})
    return 0


def cmd_adload(a) -> int:
    """A7 / A8: AeroDyn node normal-force 1P of an OpenFAST run against CCBlade Np 1P in both frames (shear 0); ``--run`` / ``--state`` / ``--tag`` select the run and the CCBlade blade state."""
    import l5tw_t4_shape as S
    import l5tw_t5_core as C5
    import l5tw_t42_sweep_sign as W

    states, kw, v, rpm, pitch = _setup()
    import l5tw_t31_openfast_twin as TW

    z_ad = np.asarray(TW.field()["z"], float)
    t_rev = 60.0 / 7.56
    names, d = S.read_fast_out(Path(a.run))
    ix = {k: i for i, k in enumerate(names)}
    mm = C5.rev_mask(d[:, 0], 60.0, t_rev, 0)
    az = d[mm, ix["Azimuth"]] % 360.0
    psi = np.arange(0.0, 360.0, 5.0)
    ba = states[a.state]
    sp, sf = W._solver(ba, kw, "production"), W._solver(ba, kw, "physical")
    Np_p, _, _ = _scan(sp, v, rpm, pitch, psi)
    Np_f, _, _ = _scan(sf, v, rpm, pitch, psi)
    r_all = np.asarray(sp.rotor.r, float)
    rows = []
    for rR in (0.5, 0.74, 0.9):
        r_t = rR * R_ROTOR
        k_ad = int(np.argmin(np.abs(z_ad + R_HUB - r_t)))
        k_cc = int(np.argmin(np.abs(r_all - (z_ad[k_ad] + R_HUB))))
        a0o, Ao, pho = harmonic_1p(az, d[mm, ix[f"AB1N{k_ad + 1:03d}Fx"]])
        a0p, Ap, php = harmonic_1p(psi, Np_p[:, k_cc])
        a0f, Af, phf = harmonic_1p(psi, Np_f[:, k_cc])
        dphys = ((pho - phf + 180.0) % 360.0) - 180.0
        dprod = ((pho - php + 180.0) % 360.0) - 180.0
        verdict = "physical side" if abs(dphys) <= 30.0 < abs(dprod) else "production side" if abs(dprod) <= 30.0 < abs(dphys) else "not discriminating"
        rows.append({"rR": rR, "ad_node": k_ad + 1, "ad_r_m": float(z_ad[k_ad] + R_HUB), "ccblade_strip": k_cc, "ccblade_r_m": float(r_all[k_cc]),
                     "AD": {"mean": a0o, "A": Ao, "A_over_mean": Ao / a0o, "phi_deg": pho}, "phys": {"mean": a0f, "A": Af, "A_over_mean": Af / a0f, "phi_deg": phf},
                     "prod": {"mean": a0p, "A": Ap, "A_over_mean": Ap / a0p, "phi_deg": php}, "phi_AD_minus_phys": dphys, "phi_AD_minus_prod": dprod, "verdict": verdict})
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"adload_{a.tag}.json").write_text(json.dumps({"run": a.run, "state": a.state, "rows": rows, "n_samples": int(mm.sum())}, indent=1) + "\n")
    for r_ in rows:
        print(r_["rR"], r_["ad_node"], r_["ccblade_strip"], "AD", {q: round(x, 4) for q, x in r_["AD"].items()}, "phys", {q: round(x, 4) for q, x in r_["phys"].items()},
              "prod", {q: round(x, 4) for q, x in r_["prod"].items()}, round(r_["phi_AD_minus_phys"], 1), round(r_["phi_AD_minus_prod"], 1), r_["verdict"])
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    sp.add_parser("azimuth").set_defaults(fn=cmd_azimuth)
    sp.add_parser("radial").set_defaults(fn=cmd_radial)
    sp.add_parser("coupled1p").set_defaults(fn=cmd_coupled1p)
    ap_ad = sp.add_parser("adload")
    ap_ad.add_argument("--run", default=str(SCRATCH / "l5_twoway/t5d/of_flex/run.out"))
    ap_ad.add_argument("--state", default="deformed_flap", choices=("rigid", "deformed_flap"))
    ap_ad.add_argument("--tag", default="A7_flex")
    ap_ad.set_defaults(fn=cmd_adload)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    raise SystemExit(main())
