"""L5 two-way T53 (POST HOC mechanism check of H-W3b; README Part B.0, criterion written before this tool produced a number).

The interaction matrix of the BeamDyn load components (``l5tw_t53_table.py``) puts the nl - lin twist term in the product of the flap force (Fx) and the edgewise force (Fy), not in either alone.  Candidate
mechanism: a linear beam takes the loads at the undeformed positions; on the flap-deflected blade an outboard edgewise force ``Fy(zeta)`` has an arm ``delta(zeta) - delta(z)`` about the section axis at ``z``
(``delta`` = flap displacement of the axis), a torque ``M_t(z) = sum_{zeta > z} (delta(zeta) - delta(z)) Fy(zeta)`` about +z that only the nonlinear solve contains.  Predicted twist at 0.95 R:
``integral_0^z0.95 C55(z) M_t(z) dz`` with ``C55`` the torsion entry of the compliance ``inv(K)`` of the SONATA 6x6 (other resultants unchanged), ``delta`` = the nl total flap profile of the same run.
No fit, no free coefficient.

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python -u tools/l5tw_t53_arm.py --dir logs/l5_twoway/t53 --work $SCRATCH/l5_twoway/t53/bd
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t53_bd as B  # noqa: E402


def arm_torque(z, delta, z_rows, fy) -> np.ndarray:
    """``M_t(z) = sum_{z_i > z} (delta(z_i) - delta(z)) Fy_i`` on the grid ``z`` [N m]; ``delta`` is the flap displacement profile on ``z`` (interpolated at the rows)."""
    z = np.asarray(z, float)
    delta = np.asarray(delta, float)
    z_rows = np.asarray(z_rows, float)
    fy = np.asarray(fy, float)
    d_rows = np.interp(z_rows, z, delta)
    out = np.zeros_like(z)
    for k, zk in enumerate(z):
        out[k] = float(np.sum((d_rows - delta[k]) * fy * (z_rows > zk)))
    return out


def twist_deg(z, m, c55, z_station: float) -> float:
    """``integral_0^z_station c55 m dz`` [deg] (trapezoid on ``z``, the last interval cut at the station)."""
    z = np.asarray(z, float)
    f = np.asarray(c55, float) * np.asarray(m, float)
    zz = np.concatenate([z[z < z_station], [z_station]])
    ff = np.concatenate([f[z < z_station], [np.interp(z_station, z, f)]])
    return math.degrees(float(np.trapezoid(ff, zz)))


def distributed_arm_rows(z, flap, z_rows, fy, h: float) -> np.ndarray:
    """Moments about +z per row [N m] that put the arm torque of ``arm_torque`` into a beam as applied loads (README B.1): ``Mz_i = delta'(z_i) S_y(z_i) h``, ``S_y(z) = sum_{z_j > z} Fy_j``."""
    z = np.asarray(z, float)
    z_rows = np.asarray(z_rows, float)
    fy = np.asarray(fy, float)
    slope = np.interp(z_rows, z, np.gradient(np.asarray(flap, float), z))
    shear = np.array([float(np.sum(fy[z_rows > zi])) for zi in z_rows])
    return slope * shear * h


def section_moment(z_eval, z_rows, forces, moments, r_rows, r_eval) -> np.ndarray:
    """Moment about the section point ``r_eval[k]`` of every row outboard of ``z_eval[k]`` [N m, (n, 3)]: ``sum_{z_j > z_k} [M_j + (r_j - r_k) x F_j]``."""
    z_eval = np.asarray(z_eval, float)
    z_rows = np.asarray(z_rows, float)
    out = np.zeros((len(z_eval), 3))
    for k, zk in enumerate(z_eval):
        sel = z_rows > zk
        out[k] = np.sum(moments[sel] + np.cross(r_rows[sel] - r_eval[k], forces[sel]), axis=0)
    return out


def torsion_change(z_eval, z_rows, forces, moments, r_ref, u, z_prof) -> np.ndarray:
    """``DeltaT(z_eval) = T_nl - T_lin`` [N m]: torsion moment about the deformed tangent minus the one about the reference tangent.  ``r_ref(z)`` -> (n, 3) callable, ``u`` = (n_prof, 2) transverse displacement
    profile (flap, edge) on ``z_prof``; tangents from the z-derivative of the (deformed) axis."""
    z_eval = np.asarray(z_eval, float)
    z_prof = np.asarray(z_prof, float)
    ux = lambda zz: np.interp(zz, z_prof, u[:, 0])  # noqa: E731
    uy = lambda zz: np.interp(zz, z_prof, u[:, 1])  # noqa: E731

    def tangent(zz, with_u):
        h = 1e-3
        zz = np.clip(
            zz, z_prof[0] + h, z_prof[-1] - h
        )  # one-sided at the ends of the profile (a clamped central difference would halve the slope there)
        dr = (r_ref(zz + h) - r_ref(zz - h)) / (2 * h)
        if with_u:
            dr = dr + np.column_stack(
                [
                    (ux(zz + h) - ux(zz - h)) / (2 * h),
                    (uy(zz + h) - uy(zz - h)) / (2 * h),
                    np.zeros_like(zz),
                ]
            )
        dr[:, 2] = 1.0
        return dr / np.linalg.norm(dr, axis=1, keepdims=True)

    def shift(zz, with_u):
        r = r_ref(zz).copy()
        if with_u:
            r[:, 0] += ux(zz)
            r[:, 1] += uy(zz)
        return r

    t = {}
    for with_u in (True, False):
        m = section_moment(
            z_eval,
            z_rows,
            forces,
            moments,
            shift(np.asarray(z_rows, float), with_u),
            shift(z_eval, with_u),
        )
        t[with_u] = np.einsum("ij,ij->i", tangent(z_eval, with_u), m)
    return t[True] - t[False]


def equivalent_rows(z_rows, forces, moments, r_ref, u, z_prof, h: float) -> np.ndarray:
    """``Mz_i = DeltaT(z_i - h/2) - DeltaT(z_i + h/2)`` per row: the applied moments whose cumulative sum from the tip is ``DeltaT``."""
    z_rows = np.asarray(z_rows, float)
    lo = torsion_change(z_rows - 0.5 * h, z_rows, forces, moments, r_ref, u, z_prof)
    hi = torsion_change(z_rows + 0.5 * h, z_rows, forces, moments, r_ref, u, z_prof)
    return lo - hi


def consistent(pred: float, target: float) -> dict:
    """README B.0 criterion: same sign as ``target`` and ``0.5 <= pred / target <= 2``."""
    if not math.isfinite(pred) or target == 0.0:
        return {"consistent": False, "ratio": float("nan")}
    r = pred / target
    return {"consistent": bool(0.5 <= r <= 2.0), "ratio": r}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dir", type=Path, required=True)
    ap.add_argument(
        "--work",
        type=Path,
        required=True,
        help="the BeamDyn case directory of tools/l5tw_t53_bd.py",
    )
    a = ap.parse_args(argv)
    h = B.harness()
    bd = json.loads((a.dir / "bd.json").read_text())
    tab = json.loads((a.dir / "table.json").read_text())
    z = np.array(bd["z"])
    flap = np.array(bd["cases"]["t51_all_nl"]["profile"]["flap"])
    rows = B.load_rows(h, "t51")
    kp = np.asarray(h["kp_bd"], float)
    s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    z_rows = np.interp(rows[:, 0] * s[-1], s, kp[:, 2])
    fy = rows[:, 2]
    eta, K, _ = h["tp"].parse_blade(a.work / "up4_noload/IEA-15-240-RWT_BeamDyn_blade.dat")
    z_st = np.interp(eta * s[-1], s, kp[:, 2])
    C = np.linalg.inv(K)
    c55 = np.interp(z, z_st, C[:, 5, 5])
    k66 = np.interp(z, z_st, K[:, 5, 5])
    zs = 0.95 * B.R_ROTOR - B.HUB
    m = arm_torque(z, flap, z_rows, fy)
    pred = twist_deg(z, m, c55, zs)
    pred_diag = twist_deg(z, m, 1.0 / k66, zs)
    # B.1: the arm torque as distributed moments through the linear BeamDyn
    mz = distributed_arm_rows(z, flap, z_rows, fy, h["bp"].STRIP_M)
    closure = max(
        abs(float(np.sum(mz[z_rows > zq])) - float(np.interp(zq, z, m))) / abs(float(m[0]))
        for zq in (z_rows.min() - 1e-6, 30.0, 60.0, 90.0)
    )
    extra = np.zeros_like(rows)
    extra[:, 0] = rows[:, 0]
    extra[:, 6] = mz
    base_run = B.bd_run_full(h, a.work, "up4_noload_arm", None)
    run = B.bd_run_full(h, a.work, "up4_arm_lin", B.scaled(extra, B.LIN_SCALE))
    base_a, run_a = B.angles(base_run), B.angles(run)
    tot = B.total(base_a, run_a, B.LIN_SCALE)
    resp = float(np.interp(zs, z, tot["rdzr"] - base_a["rdzr"]))
    # B.2: the full change of the torsion moment about the deformed tangent
    ref_x = lambda zz: np.column_stack(
        [
            np.interp(zz, kp[:, 2], kp[:, 0]),
            np.interp(zz, kp[:, 2], kp[:, 1]),
            np.asarray(zz, float),
        ]
    )  # noqa: E731
    u = np.column_stack([flap, np.array(bd["cases"]["t51_all_nl"]["profile"]["edge"])])
    hh = h["bp"].STRIP_M
    dT_grid = torsion_change(z, z_rows, rows[:, 1:4], rows[:, 4:7], ref_x, u, z)
    mz2 = equivalent_rows(z_rows, rows[:, 1:4], rows[:, 4:7], ref_x, u, z, hh)
    dT_rows_edge = torsion_change(
        z_rows[:1] - 0.5 * hh, z_rows, rows[:, 1:4], rows[:, 4:7], ref_x, u, z
    )[0]
    closure2 = abs(float(mz2.sum()) - float(dT_rows_edge)) / max(abs(float(dT_rows_edge)), 1.0)
    pred2a = twist_deg(z, dT_grid, c55, zs)
    extra2 = np.zeros_like(rows)
    extra2[:, 0] = rows[:, 0]
    extra2[:, 6] = mz2
    run2 = B.bd_run_full(h, a.work, "up4_arm2_lin", B.scaled(extra2, B.LIN_SCALE))
    tot2 = B.total(base_a, B.angles(run2), B.LIN_SCALE)
    resp2 = float(np.interp(zs, z, tot2["rdzr"] - base_a["rdzr"]))
    inter = tab["hw3b"]["components"]["pair"]["Fx+Fy"]["interaction"]
    d_nl = tab["hw3b"]["fields"]["t51"]["D_rdzr"]
    doc = {
        "predicted_twist_deg": pred,
        "predicted_twist_deg_diag_K66": pred_diag,
        "target_interaction_FxFy_deg": inter,
        "criterion": consistent(pred, inter),
        "D_nl_total_deg": d_nl,
        "B1_beamdyn_linear_response_deg": resp,
        "B1_criterion": consistent(resp, inter),
        "B1_ratio_to_D_nl": resp / d_nl,
        "B1_closure_rel_max": closure,
        "B2_dT_root_Nm": float(dT_grid[0]),
        "B2_dT_at_station_Nm": float(np.interp(zs, z, dT_grid)),
        "B2_closure_rel": closure2,
        "B2_pred_C55_deg": pred2a,
        "B2_beamdyn_linear_response_deg": resp2,
        "B2_ratio_to_D_nl": resp2 / d_nl,
        "B2_criterion": consistent(resp2, d_nl),
        "B2_ratio_C55_to_D_nl": pred2a / d_nl,
        "B2_ratio_to_FxFy_interaction": resp2 / inter,
        "B1_sum_Mz_Nm": float(mz.sum()),
        "B1_M_t_root_Nm": float(m[0]),
        "ratio_to_D_nl": pred / d_nl,
        "M_t_root_Nm": float(m[0]),
        "M_t_at_station_Nm": float(np.interp(zs, z, m)),
        "sum_Fy_N": float(fy.sum()),
        "tip_flap_m": float(flap[-1]),
        "C55_at_station": float(np.interp(zs, z, c55)),
        "K66_at_station": float(np.interp(zs, z, k66)),
    }
    (a.dir / "arm.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps(doc, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
