#!/usr/bin/env python3
"""L5 two-way T42 (S18, S5): sign and convention of the edge (presweep) channel, one-strip static evaluation.

    scripts/aeroenv.sh python tools/l5tw_t42_sweep_sign.py strip     # -> logs/l5_twoway/t42/strip.json (login node, BEM only, ~1 min)

Criterion (written first, ``logs/l5_twoway/t42/README.md`` section 0).  Rotor axis ``+x`` downwind, rotation about ``+x``, TE = ``+y``.  A section
displaced by ``y`` on a blade leaning upwind by ``c_u`` sees ``Vx = U cos c_u - Omega y sin c_u``: the sweep acts on the angle of attack only
through ``-Omega y sin c_u`` (odd in ``c_u``, so in the frame the cone is handed to the code in).

The pure functions are tested in ``tools/tests/test_l5tw_t42_sweep_sign.py``.  The ``strip`` stage builds CCBlade through the production
``engine.BEMSolver`` in two frames: ``pre_fix`` (what the engine handed CCBlade before L5 T45 / the hand-off fix: the deck values of
``cases/l5_oneway_rated/fluid/fluid.yaml`` unconverted, precone -4, tilt -6, precurve = -prebend, OpenFAST sign) and ``physical`` (CCBlade's own
documented frame: x downwind, precone > 0 = tip upwind, tilt > 0 = rotor up, precurve positive downwind), which is what ``BEMSolver`` builds since
T45.  The evidence of ``logs/l5_twoway/t42/`` (``strip.json``, ``azimuth.json``) was recorded with the old labels: its ``production`` is the ``pre_fix``
frame here (``_solver`` still accepts ``"production"`` as an alias of ``"pre_fix"`` for ``l5tw_t42_frame_checks.py``).  No source file of ``src/`` is touched.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "logs/l5_twoway/t42"
R_STRIP = 0.961  # the outboard strip of L93 (r/R)


# ---------------------------------------------------------------------------------------------------------------
# pure functions (tested)
# ---------------------------------------------------------------------------------------------------------------
def axial_velocity_from_sweep(omega: float, y: float, cone_up_rad: float) -> float:
    """``dVx = -Omega y sin(c_u)`` [m/s]: the normal-inflow change of a section displaced by ``y`` (``+y`` = TE) on a blade leaning upwind by ``c_u`` (rad)."""
    return -omega * y * math.sin(cone_up_rad)


def aoa_change_deg(dvx: float, vx: float, vy: float) -> float:
    """Angle-of-attack change [deg] at fixed twist for an axial-inflow change ``dvx``: ``d phi = Vy dVx / (Vx^2 + Vy^2)`` (no induction relief)."""
    w2 = vx * vx + vy * vy
    if w2 == 0.0:
        raise ValueError("zero relative speed")
    return math.degrees(vy * dvx / w2)


def expected_aoa_sign(y: float, cone_up_rad: float) -> int:
    """Sign of the AoA change of a displacement ``y`` on a blade leaning upwind by ``c_u``: ``-sign(y) sign(sin c_u)`` (0 when either vanishes)."""
    s = -y * math.sin(cone_up_rad)
    if abs(s) < 1e-15:
        return 0
    return 1 if s > 0.0 else -1


def physical_frame(precone_deg: float, tilt_deg: float, precurve) -> tuple[float, float, np.ndarray]:
    """Production values (OpenFAST sign: upwind negative) -> CCBlade's own frame (x downwind: precone > 0 = tip upwind, tilt > 0 = rotor up, precurve > 0 = downwind).

    Every x-related quantity changes sign; ``presweep`` (the y axis) does not.  An involution.
    """
    return -float(precone_deg), -float(tilt_deg), -np.asarray(precurve, dtype=float)


def presweep_multiplier(passed_precone_deg: float, upwind_precone_deg: float) -> int:
    """+1 if the precone handed to CCBlade has the sign CCBlade documents for the machine's upwind cone, -1 if it is mirrored (then ``presweep`` needs the opposite sign)."""
    if passed_precone_deg == 0.0 or upwind_precone_deg == 0.0:
        raise ValueError("a zero precone carries no orientation")
    return 1 if passed_precone_deg * upwind_precone_deg > 0.0 else -1


def sweep_lever_torque(np_strip, y, cone_up_rad, ds, n_blades: int) -> float:
    """``B sum(ds Np y sin c_u)`` [N m]: the torque about the shaft of the radial component of the normal force acting at the sweep offset ``y``."""
    a = [np.asarray(x, dtype=float) for x in (np_strip, y, cone_up_rad, ds)]
    if len({x.shape for x in a}) != 1:
        raise ValueError("Np, y, cone and ds must have one shape")
    return float(n_blades) * float(np.sum(a[3] * a[0] * a[1] * np.sin(a[2])))


def classify_sign(value: float, reference: float, rtol: float = 0.25) -> str:
    """``same`` / ``inverted`` / ``other``: ``value / reference`` within ``rtol`` of +1, of -1, or neither."""
    if reference == 0.0:
        raise ValueError("zero reference")
    ratio = value / reference
    if abs(ratio - 1.0) <= rtol:
        return "same"
    if abs(ratio + 1.0) <= rtol:
        return "inverted"
    return "other"


def pp_of(x: float, reference: float) -> float:
    """``x`` in percent points of ``reference``."""
    if reference == 0.0:
        raise ValueError("zero reference")
    return 100.0 * x / reference


# ---------------------------------------------------------------------------------------------------------------
# one-strip static evaluation (needs the package, CCBlade and the OpenFAST flexible run outputs)
# ---------------------------------------------------------------------------------------------------------------
def _solver(ba_case, kw: dict, frame: str):
    """``BEMSolver`` on ``ba_case`` in CCBlade's own ``physical`` frame (what the engine builds) or in the ``pre_fix`` frame.

    ``pre_fix`` reproduces the pre-T45 hand-off: CCBlade given the deck values as they are (precone -4, tilt -6, precurve = -prebend).  The engine now converts,
    so the mirrored values are passed in and CCBlade's precurve is put back to ``-prebend`` (``production`` is the old name of this frame).
    """
    from aeroelast.solvers.bem.engine import BEMSolver

    if frame == "physical":
        return BEMSolver(ba_case, **kw)
    if frame not in ("pre_fix", "production"):
        raise ValueError(f"frame must be 'physical' or 'pre_fix', got {frame!r}")
    sol = BEMSolver(ba_case, **{**kw, "precone": -kw["precone"], "tilt": -kw["tilt"]})
    rot = sol.rotor
    rot.precurve = -np.asarray(rot.precurve, float)
    rot.precurveTip = -float(rot.precurveTip)
    rot.rotorR = rot.Rtip * np.cos(rot.precone) + rot.precurveTip * np.sin(rot.precone)
    return sol


def _strip_means(sol, v: float, rpm: float, pitch: float, k: int) -> dict:
    """Azimuth means (the sectors CCBlade integrates over) of the strip ``k`` loads, and the whole-rotor ``T, Q, P`` of ``rotor.evaluate``."""
    rot = sol.rotor
    keys = ("Np", "Tp", "alpha", "W", "a", "ap")
    acc = dict.fromkeys(keys, 0.0)
    nsec = int(rot.nSector)
    for az in np.linspace(0.0, 2.0 * np.pi, nsec + 1)[:-1]:
        loads, _ = rot.distributedAeroLoads(v, rpm, pitch, float(np.rad2deg(az)))
        for q in keys:
            acc[q] += float(np.asarray(loads[q], float)[k]) / nsec
    out, _ = rot.evaluate([v], [rpm], [pitch])
    return {**acc, "T": float(out["T"][0]), "Q": float(out["Q"][0]), "P": float(out["P"][0])}


def _geometry(sol, k: int) -> dict:
    """x_az (tip), the local cone angle of the strip in the code's own frame, and the strip's ``z_az`` and the node weights."""
    from ccblade import _bem

    rot = sol.rotor
    rfull = np.concatenate([[rot.Rhub], rot.r, [rot.Rtip]])
    cfull = np.concatenate([[0.0], rot.precurve, [rot.precurveTip]])
    sfull = np.concatenate([[0.0], rot.presweep, [rot.presweepTip]])
    x_az, _y, z_az, cone, s = _bem.definecurvature(rfull, cfull, sfull, rot.precone)
    return {"x_az_tip": float(x_az[-1]), "cone_deg_strip": float(np.degrees(cone[1 + k])), "z_az_strip": float(z_az[1 + k]),
            "cone_deg_all": np.degrees(cone[1:-1]), "z_az": z_az[1:-1], "ds": 0.5 * (s[2:] - s[:-2])}


def cmd_strip(_a) -> int:
    sys.path.insert(0, str(REPO / "src"))
    sys.path.insert(0, str(REPO / "tools"))
    import l5tw_t4_run as T4
    import l5tw_t4_shape as S
    import l5tw_t31_openfast_twin as TW

    ba, kw, v, rpm, pitch = T4.production_bem()
    omega = rpm * 2.0 * math.pi / 60.0
    f = TW.field()
    z = ba.r - ba.hub_radius
    pre = np.array([s.prebend for s in ba.stations])
    flap = S.shape_at(f["zq"], f["of"]["bd"]["flap"], z)
    edge = S.shape_at(f["zq"], f["of"]["bd"]["edge"], z)
    k = int(np.argmin(np.abs(ba.r / ba.r[-1] - R_STRIP)))
    states = {"rigid": ba, "deformed_flap": T4.with_prebend(ba, pre + flap)}
    y0 = float(edge[k])  # the OpenFAST flexible-run edge deflection at this strip (negative = toward the LE)
    doc = {"setup": {"v": v, "rpm": rpm, "pitch": pitch, "kw": kw, "strip_index": k, "r": float(ba.r[k]), "r_over_Rtip": float(ba.r[k] / ba.r[-1]),
                     "edge_TDyr_at_strip_m": y0, "flap_at_strip_m": float(flap[k]), "delta_m_used": y0,
                     "fields": "F4 flap / edge profiles of l5tw_t31_openfast_twin.field() (OpenFAST flexible T5d run); reference twist and radius"},
           "cases": {}}
    for sname, ba_case in states.items():
        for frame in ("pre_fix", "physical"):
            sol = _solver(ba_case, kw, frame)
            geo = _geometry(sol, k)
            base = _strip_means(sol, v, rpm, pitch, k)
            rec = {"geometry": {kk: vv for kk, vv in geo.items() if not isinstance(vv, np.ndarray)}, "no_sweep": base, "sweep": {}}
            # the cone of the strip as the physical machine sees it (upwind positive): CCBlade's own cone in the physical frame, minus it in the pre_fix frame
            c_up = math.radians(geo["cone_deg_strip"]) * (1.0 if frame == "physical" else -1.0)
            rec["cone_up_deg_strip"] = math.degrees(c_up)
            vx0, vy0 = v * math.cos(c_up), omega * geo["z_az_strip"]
            for label, sgn in (("+TDyr", +1.0), ("-TDyr", -1.0)):
                sol_s = _solver(ba_case, kw, frame)
                pw = np.zeros_like(sol_s.rotor.r)
                pw[k] = sgn * y0
                sol_s.rotor.presweep = pw
                m = _strip_means(sol_s, v, rpm, pitch, k)
                y_phys = sgn * y0  # +y = TE in both codes' documented frames
                dvx = axial_velocity_from_sweep(omega, y_phys, c_up)
                rec["sweep"][label] = {"y_m": y_phys, "dAoA_deg": m["alpha"] - base["alpha"], "dNp": m["Np"] - base["Np"], "dTp": m["Tp"] - base["Tp"],
                                       "dT_N": m["T"] - base["T"], "dQ_Nm": m["Q"] - base["Q"], "dP_W": m["P"] - base["P"],
                                       "closed_form_dVx": dvx, "closed_form_dAoA_deg": aoa_change_deg(dvx, vx0, vy0),
                                       "expected_sign": expected_aoa_sign(y_phys, c_up)}
            doc["cases"][f"{sname}/{frame}"] = rec
    # whole-blade invariance of the no-sweep loads under the frame mirror, and the sweep-lever estimate (deformed blade, edge profile fed)
    inv, lever = {}, {}
    for sname, ba_case in states.items():
        a = _strip_means(_solver(ba_case, kw, "pre_fix"), v, rpm, pitch, k)
        b = _strip_means(_solver(ba_case, kw, "physical"), v, rpm, pitch, k)
        inv[sname] = {q: b[q] / a[q] - 1.0 for q in ("T", "Q", "P")}
    for frame in ("pre_fix", "physical"):
        ba_case = states["deformed_flap"]
        sol0 = _solver(ba_case, kw, frame)
        rot = sol0.rotor
        nsec = int(rot.nSector)
        Np = np.zeros(len(rot.r))
        for az in np.linspace(0.0, 2.0 * np.pi, nsec + 1)[:-1]:
            loads, _ = rot.distributedAeroLoads(v, rpm, pitch, float(np.rad2deg(az)))
            Np += np.asarray(loads["Np"], float) / nsec
        geo = _geometry(sol0, k)
        sgn_up = 1.0 if frame == "physical" else -1.0
        c_up = np.radians(geo["cone_deg_all"]) * sgn_up
        q_rigid = float(rot.evaluate([v], [rpm], [pitch])[0]["Q"][0])
        lev = sweep_lever_torque(Np, edge, c_up, geo["ds"], int(rot.B))
        lever[frame] = {"lever_Nm": lev, "lever_pp_of_Q_no_sweep": pp_of(lev, q_rigid), "Q_no_sweep_Nm": q_rigid}
        # production torque = CCBlade Q: with presweep fed it equals the quadrature sum(Tp z_az ds) of its own loads (no lever term inside)
        sol_s = _solver(ba_case, kw, frame)
        sol_s.rotor.presweep = edge.copy()
        sol_s.rotor.presweepTip = float(edge[-1])
        rs = sol_s.rotor
        Tp = np.zeros(len(rs.r))
        for az in np.linspace(0.0, 2.0 * np.pi, nsec + 1)[:-1]:
            loads, _ = rs.distributedAeroLoads(v, rpm, pitch, float(np.rad2deg(az)))
            Tp += np.asarray(loads["Tp"], float) / nsec
        g2 = _geometry(sol_s, k)
        q_quad = float(rs.B) * float(np.sum(g2["ds"] * Tp * g2["z_az"]))
        q_cc = float(rs.evaluate([v], [rpm], [pitch])[0]["Q"][0])
        lever[frame]["Q_quadrature_sum_Tp_zaz_ds_vs_CCBlade_Q"] = q_quad / q_cc - 1.0
    # the same mirror invariance with a sheared inflow (the production default shear_exp 0.2 of the non-L5 cases): the azimuth-mean loads still agree
    kw_sh = {**kw, "shear_exp": 0.2}
    inv_sh = {}
    for sname, ba_case in states.items():
        a = _strip_means(_solver(ba_case, kw_sh, "pre_fix"), v, rpm, pitch, k)
        b = _strip_means(_solver(ba_case, kw_sh, "physical"), v, rpm, pitch, k)
        inv_sh[sname] = {q: b[q] / a[q] - 1.0 for q in ("T", "Q", "P")}
    doc["rotor_loads_mirror_invariance_no_sweep_shear_0p2"] = inv_sh
    # whole-blade edge channel on the deformed blade: the full TDyr profile fed in both signs, both frames; pp of each frame's own no-sweep value (CCBlade Q / P)
    whole = {}
    for frame in ("pre_fix", "physical"):
        ba_case = states["deformed_flap"]
        ref = _strip_means(_solver(ba_case, kw, frame), v, rpm, pitch, k)
        whole[frame] = {}
        for label, sgn in (("+TDyr", +1.0), ("-TDyr", -1.0)):
            sol_s = _solver(ba_case, kw, frame)
            sol_s.rotor.presweep = sgn * edge
            sol_s.rotor.presweepTip = float(sgn * edge[-1])
            m = _strip_means(sol_s, v, rpm, pitch, k)
            lev = sgn * lever[frame]["lever_Nm"]  # first order in y: the lever is linear in the displacement
            whole[frame][label] = {"thrust_pp": pp_of(m["T"] - ref["T"], ref["T"]), "torque_loads_pp": pp_of(m["Q"] - ref["Q"], ref["Q"]),
                                   "torque_with_lever_pp": pp_of(m["Q"] + lev - ref["Q"], ref["Q"]), "lever_pp": pp_of(lev, ref["Q"])}
    doc["whole_blade_edge_deformed_flap_field"] = whole
    doc["rotor_loads_mirror_invariance_no_sweep"] = inv
    doc["sweep_lever_estimate_deformed_blade_full_edge_profile"] = lever
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "strip.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({"strip": doc["setup"]["r_over_Rtip"], "y0": y0}, indent=None))
    for name, rec in doc["cases"].items():
        for label, w in rec["sweep"].items():
            print(f"{name:28s} {label}  cone_up {rec['cone_up_deg_strip']:+7.3f} deg  dAoA {w['dAoA_deg']:+.5f}  closed-form {w['closed_form_dAoA_deg']:+.5f}  sign {w['expected_sign']:+d}")
    print("invariance shear 0.2", {k_: {q: f"{x:.2e}" for q, x in d.items()} for k_, d in inv_sh.items()})
    print("invariance", {k_: {q: f"{x:.2e}" for q, x in d.items()} for k_, d in inv.items()})
    for fr, d in whole.items():
        for lb, w in d.items():
            print(f"whole {fr:11s} {lb}: thrust {w['thrust_pp']:+.3f} pp, torque (loads) {w['torque_loads_pp']:+.3f}, with lever {w['torque_with_lever_pp']:+.3f}")
    print("lever", {k_: {q: (f"{x:.4g}") for q, x in d.items()} for k_, d in lever.items()})
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    sp.add_parser("strip").set_defaults(fn=cmd_strip)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    raise SystemExit(main())
