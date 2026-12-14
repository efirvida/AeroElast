"""L3 v2 closure T37 (odd/tasks/l3-v2-closure.md, S21 b/c; L59 T34-F1/F2/F5, T35-F2): what the production BEM -> shell load
transfer conserves, measured WITHOUT any structural solve, on the chord-scaled gmsh N20 mesh.

The rated rigid point (10.59 m/s, 7.56 rpm, pitch 0, zero displacement) is built exactly as ``tools/l3_torque_sensitivity.py::
solve_rated`` builds it up to the participant (``tests.support.v2_blade.build_v2_blade`` mesh, ``BEMFSIParticipant`` with the
production ``element_properties`` wall flow, the AeroDyn-deck ``BladeAero``), and the nodal force is the one the participant
hands to the shell: ``BEMFSIParticipant._compute_forces(zeros)`` (the zero-displacement path: ``self._bem_solver.compute`` +
``self._projector.project``).  Nothing is re-implemented but the sums that read the result back.

Two BEM configurations are run on the SAME mesh object, each at azimuth 0/90/180/270:

  tools  tilt 0, precone 0   (``l3_torque_sensitivity.BEM_CONFIG``: what every L3 rated tool uses; azimuth-independent,
                              CCBlade then runs one sector)
  case   tilt -6, precone -4 (``cases/l5_twoway_rated/fluid/fluid.yaml``; a 1P term appears, CCBlade runs 8 sectors)

Reported per azimuth (``bem_result`` of that azimuth; ``dr = ForceProjector.strip_widths``; r is the HUB datum of the BEM
stations, hub radius 3.97 m, mesh z = r - 3.97, rotation centre (0, 0, -3.97), shaft axis ``p._rotation_axis`` = +y):

  1  nodal force along the rotor normal / tangential vs sum Np dr / sum Tp dr, vs CCBlade's own integral of the same loads at
     this azimuth (``_bem.thrusttorque``) and vs ``bem.thrust/B``, ``bem.torque/B`` (azimuth-averaged, T34-F5)
  2  shaft torque sum((x - c) x f).axis vs sum Tp r dr, the CCBlade integral and ``bem.torque/B``; the "strip-exact" value
     sum((AC_k - c) x F_k + M_ac_k).axis (what a perfect nodal realisation of the strip loads gives) separates the arm datum
     (strip AC point vs station r) from the nodal realisation
  3  root flap moment about the root (c = origin) and about the hub centre vs sum Np (r - r_hub) dr, sum Np r dr, CCBlade's
     flap integral and ``bem.Mb``
  4  pitching moment, span component: nodes about each strip's AC point and about each strip's pitch-axis point vs
     sum Mp dr (raw) and sum -sign_k Mp_k dr_k (the sense ``project`` applies on +span)
  5  per strip: max |sum F_nodes - F_strip|, max |sum M_nodes - M_ac| about the AC point; empty strips; strips whose realised
     path fell back to ``ForceProjector._distribute`` (no realisable ring); strips whose twist ring returns None
  6  CCBlade's cos(precone) handling, read off the installed source (``ccblade/src/bem.f90::thrustTorque``): numerically, the
     same loads integrated with the case precone and with precone 0

    scripts/aeroenv.sh env TMPDIR=$SCRATCH/tmp PYTHONPATH=$PWD V2_BLADE_CHORD_DIVISIONS=20 python tools/l3v2_t37_conservation.py \
        [out.json] [N]
"""

import json
import os
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l3_torque_sensitivity as l3  # noqa: E402

AZIMUTHS = (0.0, 90.0, 180.0, 270.0)
CONFIGS = {
    "tools": dict(l3.BEM_CONFIG),
    "case": dict(l3.BEM_CONFIG, tilt=-6.0, precone=-4.0),
}


def pct(value, ref):
    """Signed residual of ``value`` against ``ref`` in percent (value - ref over ref); None when ref is zero."""
    return None if ref == 0.0 else 100.0 * (value - ref) / abs(ref)


def compare(nodes, **refs):
    """``{"nodes": v, ref: {"value", "residual", "pct"}}`` - the residual is nodes minus the reference."""
    out = {"nodes": float(nodes)}
    for name, ref in refs.items():
        out[name] = {"value": float(ref), "residual": float(nodes - ref), "pct": pct(float(nodes), float(ref))}
    return out


def build_participant(mesh, props, aero, config):
    """The participant exactly as ``l3.solve_rated`` builds it (wall flow on: ``element_properties=props``)."""
    from aeroelast.solvers.bem.fsi_participant import BEMFSIParticipant

    return BEMFSIParticipant(mesh, aero, config, element_properties=props)


def ccblade_integral(rotor, Np, Tp, precone=None):
    """CCBlade's blade integral (T, Y, Z, Q, M) of one azimuth's loads: the very routine ``rotor.evaluate`` calls."""
    from ccblade import _bem

    pc = rotor.precone if precone is None else precone
    return _bem.thrusttorque(Np, Tp, rotor.r, rotor.precurve, rotor.presweep, pc, rotor.Rhub, rotor.Rtip,
                             rotor.precurveTip, rotor.presweepTip)


def ccblade_chain(rotor, Np, Tp):
    """numpy replica of ``thrustTorque`` / ``defineCurvature`` that exposes each factor of CCBlade's integral.

    Trapezoid over the path length ``s`` of ``[Rhub, r_1..r_n, Rtip]`` with zero load at both ends; ``z_az = r cos(pc) +
    precurve sin(pc)`` is the arm, ``cone = atan2(-dx_az, dz_az)`` the local cone angle.  Returns the sums with and without the
    cone factor / z_az arm so the strip-rule -> trapezoid -> cos(cone) steps can be read apart; ``replica_vs_fortran``
    must be ~1e-15 (it is checked against ``_bem.thrusttorque``).
    """
    n = len(Np)
    pre = np.zeros(n) if rotor.precurve is None else np.asarray(rotor.precurve, float)
    rf = np.concatenate([[rotor.Rhub], rotor.r, [rotor.Rtip]])
    cv = np.concatenate([[0.0], pre, [rotor.precurveTip]])
    pc = rotor.precone
    x_az = -rf * np.sin(pc) + cv * np.cos(pc)
    z_az = rf * np.cos(pc) + cv * np.sin(pc)
    dxz = np.arctan2(-np.diff(x_az), np.diff(z_az))
    cone = np.concatenate([[dxz[0]], 0.5 * (dxz[:-1] + dxz[1:]), [dxz[-1]]])
    s = np.concatenate([[0.0], np.cumsum(np.sqrt(np.diff(cv) ** 2 + np.diff(rf) ** 2))])
    ds = np.diff(s)
    npf = np.concatenate([[0.0], Np, [0.0]])
    tpf = np.concatenate([[0.0], Tp, [0.0]])

    def trap(f):
        return float((0.5 * (f[:-1] + f[1:]) * ds).sum())

    out = {
        "thrust_path_no_cone": trap(npf), "thrust": trap(npf * np.cos(cone)),
        "torque_arm_r_no_cone": trap(tpf * rf), "torque": trap(tpf * z_az),
        "flap_arm_r_no_cone": trap(npf * rf), "flap": trap(npf * z_az),
        "span_covered_path_m": float(s[-1]), "span_covered_dr_m": float(rotor.Rtip - rotor.Rhub),
        # deck sign (positive toward the downwind normal, as reported before T45); CCBlade's own cone is positive upwind, the opposite
        "cone_deg_range": [float(-np.rad2deg(cone[1:-1].max())), float(-np.rad2deg(cone[1:-1].min()))],
        "mean_cos_cone_np_weighted": float(trap(npf * np.cos(cone)) / trap(npf)),
    }
    t, _y, _z, q, m = ccblade_integral(rotor, Np, Tp)
    out["replica_vs_fortran"] = [out["thrust"] / t - 1.0, out["torque"] / q - 1.0, out["flap"] / m - 1.0]
    return out


def ccblade_replica_check(p, bem):
    """The azimuth-average of ``ccblade_integral`` over CCBlade's sectors against ``bem.thrust/torque/Mb`` (B scaling)."""
    rotor = p._bem_solver.rotor
    omega_rpm = p._current_omega * 60.0 / (2.0 * np.pi)
    v_inf = float(p._bem_cfg["wind_speed"])
    pitch = float(p._bem_cfg.get("pitch", 0.0))
    acc = np.zeros(5)
    nsec = rotor.nSector
    for az in np.rad2deg(np.linspace(0.0, 2 * np.pi, nsec + 1)[:-1]):
        loads, _ = rotor.distributedAeroLoads(v_inf, omega_rpm, pitch, az)
        t, _y, _z, q, m = ccblade_integral(rotor, loads["Np"], loads["Tp"])
        acc += np.array([t, 0.0, 0.0, q, m]) / nsec
    return {
        "n_sectors": int(nsec),
        "thrust_replica_over_bem_minus1": float(rotor.B * acc[0] / bem.thrust - 1.0),
        "torque_replica_over_bem_minus1": float(rotor.B * acc[3] / bem.torque - 1.0),
        "Mb_replica_over_bem_minus1": float(acc[4] / bem.Mb - 1.0) if bem.Mb else None,
    }


def strip_diagnostics(p):
    """Azimuth-independent counts: empty strips, wall-flow fallbacks, twist rings that return None."""
    from aeroelast.solvers.bem.force_projection import _ring_section_is_realisable

    proj = p._projector
    n = len(proj._strips)
    empty, fallback, ring_none = [], [], []
    zeros = np.zeros((p._n_nodes, 3))
    for k, strip in enumerate(proj._strips):
        if len(strip.node_indices) == 0:
            empty.append(k)
        realisable = [s for s in proj._strip_wall_flow_sections[k] if s is not None and _ring_section_is_realisable(s)]
        if not realisable:
            fallback.append(k)
        if p._section_rotation(zeros, p._strip_ring_indices[k]) is None:
            ring_none.append(k)
    return {
        "n_strips": n,
        "empty_strips": empty,
        "n_empty": len(empty),
        "fallback_to_distribute_strips": fallback,
        "n_fallback_to_distribute": len(fallback),
        "twist_ring_none_strips": ring_none,
        "n_twist_ring_none": len(ring_none),
        "strip_node_counts": [int(len(s.node_indices)) for s in proj._strips],
        "ring_node_counts": [int(len(r)) for r in p._strip_ring_indices],
    }


def measure(p, az_deg):
    """One azimuth: production nodal force vs every reference quantity (see the module docstring)."""
    p._azimuth_offset = float(az_deg)
    p._partner_theta = 0.0
    forces, bem = p._compute_forces(np.zeros((p._n_nodes, 3)))
    proj = p._projector
    rotor = p._bem_solver.rotor
    coords = np.asarray(p._ref_coords, float)
    span = np.asarray(p._span_dir, float)
    hub = float(p._blade_aero.hub_radius)
    centre = np.array([0.0, 0.0, -hub])
    axis = np.asarray(p._rotation_axis, float)
    n_hat = np.asarray(proj._rotor_normal_dir, float)
    t_hat = np.asarray(proj._rotor_tangential_dir, float)
    B = int(rotor.B)
    dr = proj.strip_widths(bem)
    r = np.asarray(bem.r, float)
    Np, Tp = np.asarray(bem.Np, float), np.asarray(bem.Tp, float)
    Mp = np.zeros_like(Np) if bem.Mp is None else np.asarray(bem.Mp, float)

    # ---- per-strip realisation ------------------------------------------------------------------------------------
    n = len(proj._strips)
    err_F = np.full(n, np.nan)
    err_M = np.full(n, np.nan)
    arm_ac = np.full(n, np.nan)  # z of the AC point + hub (the arm the strip load really has about the shaft)
    arm_cen = np.full(n, np.nan)  # z of the strip centroid + hub
    exact_q = exact_mflap_hub = exact_mflap_root = 0.0  # strip-exact: sum((AC - c) x F + M_ac) projections
    nodes_mp_ac = nodes_mp_pitch = 0.0
    ac_frac, pitch_frac = np.full(n, np.nan), np.full(n, np.nan)
    sign = np.asarray(proj._strip_moment_axis_sign, float)
    for k, strip in enumerate(proj._strips):
        idx = strip.node_indices
        if len(idx) == 0:
            continue
        F_strip = (Np[k] * n_hat + Tp[k] * t_hat) * dr[k]
        M_ac = Mp[k] * dr[k] * (-sign[k] * span) if bem.Mp is not None else np.zeros(3)
        ac = strip.centroid - proj._strip_ac_offsets[k]
        f, x = forces[idx], coords[idx]
        err_F[k] = np.linalg.norm(f.sum(axis=0) - F_strip)
        m_ac_nodes = np.cross(x - ac, f).sum(axis=0)
        err_M[k] = np.linalg.norm(m_ac_nodes - M_ac)
        arm_ac[k] = ac[2] - centre[2]
        arm_cen[k] = strip.centroid[2] - centre[2]
        exact_q += float((np.cross(ac - centre, F_strip) + M_ac) @ axis)
        mt_hub = float((np.cross(ac - centre, F_strip) + M_ac) @ t_hat)
        mt_root = float((np.cross(ac, F_strip) + M_ac) @ t_hat)
        exact_mflap_hub += -mt_hub
        exact_mflap_root += -mt_root
        # pitch-axis point of the same station ring the AC is read on (same ends, ``station.pitch_axis`` fraction)
        ring_pts = proj._station_ring_points(k, strip, span)
        le_i, te_i = proj._section_ends(ring_pts, proj._strip_chord_dirs[k], span)
        station = p._blade_aero.stations[k]
        ac_frac[k] = float(station.airfoil.aerodynamic_center)
        pitch_frac[k] = float(station.pitch_axis)
        pitch_pt = ring_pts[le_i] + pitch_frac[k] * (ring_pts[te_i] - ring_pts[le_i])
        nodes_mp_ac += float(m_ac_nodes @ span)
        nodes_mp_pitch += float(np.cross(x - pitch_pt, f).sum(axis=0) @ span)

    # ---- global sums ----------------------------------------------------------------------------------------------
    F_nodes = forces.sum(axis=0)
    fn_nodes, ft_nodes = float(F_nodes @ n_hat), float(F_nodes @ t_hat)
    rel = coords - centre
    q_nodes = float(np.cross(rel, forces).sum(axis=0) @ axis)
    mflap_hub_nodes = -float(np.cross(rel, forces).sum(axis=0) @ t_hat)
    mflap_root_nodes = -float(np.cross(coords, forces).sum(axis=0) @ t_hat)
    T_cc, _Y, _Z, Q_cc, M_cc = ccblade_integral(rotor, Np, Tp)
    sum_np, sum_tp = float((Np * dr).sum()), float((Tp * dr).sum())
    sum_q = float((Tp * r * dr).sum())
    sum_mflap_hub = float((Np * r * dr).sum())
    # CCBlade moves the first / last station inside (``CCBlade.__init__``, "unique points at tip and hub"): the loads are
    # evaluated at ``rotor.r``, while ``bem.r`` stays the deck radius the projector centres its strips on
    r_cc = np.asarray(rotor.r, float)
    shifted = np.nonzero(np.abs(r_cc - r) > 1e-9)[0]
    sum_q_cc = float((Tp * r_cc * dr).sum())
    sum_mflap_hub_cc = float((Np * r_cc * dr).sum())
    sum_mflap_root = float((Np * (r - hub) * dr).sum())
    mp_raw = float((Mp * dr).sum())
    mp_signed = float((-sign * Mp * dr).sum())
    # the dr rule itself: CCBlade integrates with the trapezoid on [Rhub, Rtip] (zero load at both ends), the projector with
    # ``strip_edges`` (mirrored half cells at both ends); before T41 the last deck station sat past ``rotor_radius`` (T34-F4)
    cos_precone = float(np.cos(rotor.precone))
    T0, _y0, _z0, Q0, M0 = ccblade_integral(rotor, Np, Tp, precone=0.0)
    chain = ccblade_chain(rotor, Np, Tp)
    res = {
        "azimuth_deg": az_deg,
        "force_vector_nodes": F_nodes.tolist(),
        "force_normal": compare(fn_nodes, sum_Np_dr=sum_np, ccblade_integral_this_azimuth=T_cc,
                                bem_thrust_over_B=bem.thrust / B),
        "force_tangential": compare(ft_nodes, sum_Tp_dr=sum_tp),
        "force_off_axis_nodes": float(np.linalg.norm(F_nodes - fn_nodes * n_hat - ft_nodes * t_hat)),
        "shaft_torque": compare(q_nodes, sum_Tp_r_dr=sum_q, sum_Tp_rotor_r_dr=sum_q_cc, strip_exact_ac_arm=exact_q,
                                ccblade_integral_this_azimuth=Q_cc, bem_torque_over_B=bem.torque / B),
        "root_flap_moment_about_root": compare(mflap_root_nodes, sum_Np_r_minus_rhub_dr=sum_mflap_root,
                                               strip_exact_ac_arm=exact_mflap_root),
        "flap_moment_about_hub_centre": compare(mflap_hub_nodes, sum_Np_r_dr=sum_mflap_hub,
                                                sum_Np_rotor_r_dr=sum_mflap_hub_cc, strip_exact_ac_arm=exact_mflap_hub,
                                                ccblade_integral_this_azimuth=M_cc, bem_Mb=bem.Mb if bem.Mb else 0.0),
        "pitching_moment_nodes_about_ac": compare(nodes_mp_ac, sum_Mp_dr_raw=mp_raw, sum_minus_sign_Mp_dr=mp_signed),
        "pitching_moment_nodes_about_pitch_axis": compare(nodes_mp_pitch, sum_Mp_dr_raw=mp_raw,
                                                         sum_minus_sign_Mp_dr=mp_signed),
        "ac_fraction_range": [float(np.nanmin(ac_frac)), float(np.nanmax(ac_frac))],
        "pitch_axis_fraction_range": [float(np.nanmin(pitch_frac)), float(np.nanmax(pitch_frac))],
        "per_strip": {
            "max_abs_force_err_N": float(np.nanmax(err_F)),
            "argmax_force_err_strip": int(np.nanargmax(err_F)),
            "max_abs_moment_err_Nm": float(np.nanmax(err_M)),
            "argmax_moment_err_strip": int(np.nanargmax(err_M)),
            "force_err_N": np.where(np.isnan(err_F), -1.0, err_F).tolist(),
            "moment_err_Nm": np.where(np.isnan(err_M), -1.0, err_M).tolist(),
            "arm_ac_minus_station_r_m": (arm_ac - r).tolist(),
            "arm_centroid_minus_station_r_m": (arm_cen - r).tolist(),
        },
        "ccblade_precone": {
            "precone_deg": -float(np.rad2deg(rotor.precone)),  # deck sign (negative = upwind); CCBlade's own is the opposite since T45
            "cos_precone": cos_precone,
            "cos_precone_minus1_pct": 100.0 * (cos_precone - 1.0),
            "thrust_with_over_without_precone": float(T_cc / T0),
            "torque_with_over_without_precone": float(Q_cc / Q0),
            "flap_with_over_without_precone": float(M_cc / M0),
            "ccblade_thrust_over_sum_Np_dr": float(T_cc / sum_np),
            "ccblade_torque_over_sum_Tp_r_dr": float(Q_cc / sum_q),
            "ccblade_flap_over_sum_Np_r_dr": float(M_cc / sum_mflap_hub),
        },
        "ccblade_chain": chain,
        "ccblade_station_shift": {"strips": shifted.tolist(), "rotor_r_minus_bem_r_m": (r_cc - r)[shifted].tolist(),
                                  "bem_r": r[shifted].tolist(), "rotor_r": r_cc[shifted].tolist()},
        "strip_rule_span_covered_m": float(dr.sum()),
        "strip_sums": {"sum_Np_dr": sum_np, "sum_Tp_r_dr": sum_q, "sum_Np_r_dr": sum_mflap_hub},
        "bem": {"thrust_per_blade": bem.thrust / B, "torque_per_blade": bem.torque / B, "Mb": bem.Mb},
        "replica_check": ccblade_replica_check(p, bem),
    }
    return res


def fmt_pct(v):
    return "   n/a  " if v is None else f"{v:+8.4f}%"


def print_table(cfg_name, results, diag, geom):
    print(f"\n=== config {cfg_name}: tilt {geom['tilt']} precone {geom['precone']}  hub {geom['hub']:.4f}  "
          f"Rtip {geom['rotor_radius']:.5f}  r[0] {geom['r0']:.4f}  r[-1] {geom['r_last']:.4f} ===")
    print(f"strips {diag['n_strips']}: empty {diag['n_empty']}, fell back to _distribute {diag['n_fallback_to_distribute']}, "
          f"twist ring None {diag['n_twist_ring_none']}")

    def line(label, block, ref_key, unit):
        ref = block[ref_key]
        return (f"    {label:<46s} nodes {block['nodes']:+.6e} | ref {ref['value']:+.6e} | res {ref['residual']:+.4e} {unit} "
                f"{fmt_pct(ref['pct'])}  [{ref_key}]")

    for res in results:
        print(f"-- azimuth {res['azimuth_deg']:5.1f} deg")
        fn, ft = res["force_normal"], res["force_tangential"]
        for key in ("sum_Np_dr", "ccblade_integral_this_azimuth", "bem_thrust_over_B"):
            print(line("force normal (thrust/blade)", fn, key, "N"))
        print(line("force tangential", ft, "sum_Tp_dr", "N"))
        for key in ("sum_Tp_r_dr", "sum_Tp_rotor_r_dr", "strip_exact_ac_arm", "ccblade_integral_this_azimuth", "bem_torque_over_B"):
            print(line("shaft torque/blade", res["shaft_torque"], key, "N.m"))
        for key in ("sum_Np_r_minus_rhub_dr", "strip_exact_ac_arm"):
            print(line("root flap moment (about root)", res["root_flap_moment_about_root"], key, "N.m"))
        for key in ("sum_Np_r_dr", "sum_Np_rotor_r_dr", "strip_exact_ac_arm", "ccblade_integral_this_azimuth", "bem_Mb"):
            print(line("flap moment about hub centre", res["flap_moment_about_hub_centre"], key, "N.m"))
        for key in ("sum_Mp_dr_raw", "sum_minus_sign_Mp_dr"):
            print(line("pitching moment, nodes about AC", res["pitching_moment_nodes_about_ac"], key, "N.m"))
            print(line("pitching moment, nodes about pitch axis", res["pitching_moment_nodes_about_pitch_axis"], key, "N.m"))
        ps = res["per_strip"]
        print(f"    per strip: max |dF| {ps['max_abs_force_err_N']:.3e} N (strip {ps['argmax_force_err_strip']}), "
              f"max |dM| about AC {ps['max_abs_moment_err_Nm']:.3e} N.m (strip {ps['argmax_moment_err_strip']}); "
              f"max |AC arm - r| {np.nanmax(np.abs(ps['arm_ac_minus_station_r_m'])):.3f} m, "
              f"max |centroid - r| {np.nanmax(np.abs(ps['arm_centroid_minus_station_r_m'])):.3f} m")
        pc = res["ccblade_precone"]
        print(f"    CCBlade precone {pc['precone_deg']:+.1f} deg: cos {pc['cos_precone']:.6f} ({pc['cos_precone_minus1_pct']:+.4f}%); "
              f"with/without precone T {pc['thrust_with_over_without_precone']:.6f} Q {pc['torque_with_over_without_precone']:.6f} "
              f"M {pc['flap_with_over_without_precone']:.6f}; CCBlade integral / strip sum: T {pc['ccblade_thrust_over_sum_Np_dr']:.6f} "
              f"Q {pc['ccblade_torque_over_sum_Tp_r_dr']:.6f} M {pc['ccblade_flap_over_sum_Np_r_dr']:.6f}")
        sh = res["ccblade_station_shift"]
        print(f"    CCBlade moved stations {sh['strips']} by {np.round(sh['rotor_r_minus_bem_r_m'], 4).tolist()} m "
              f"(bem.r {np.round(sh['bem_r'], 3).tolist()} -> rotor.r {np.round(sh['rotor_r'], 3).tolist()})")
        ch = res["ccblade_chain"]
        print(f"    CCBlade chain (T / Q / M): strip-rule sum {res['strip_sums']['sum_Np_dr']:.6e} / {res['strip_sums']['sum_Tp_r_dr']:.6e}"
              f" / {res['strip_sums']['sum_Np_r_dr']:.6e} (span {res['strip_rule_span_covered_m']:.3f} m) -> trapezoid on "
              f"[Rhub, Rtip] w/o cone/z_az {ch['thrust_path_no_cone']:.6e} / {ch['torque_arm_r_no_cone']:.6e} / "
              f"{ch['flap_arm_r_no_cone']:.6e} (span {ch['span_covered_path_m']:.3f} m) -> with cos(cone), z_az "
              f"{ch['thrust']:.6e} / {ch['torque']:.6e} / {ch['flap']:.6e}; cone {ch['cone_deg_range'][0]:+.2f}..{ch['cone_deg_range'][1]:+.2f} deg, "
              f"Np-weighted mean cos(cone) {ch['mean_cos_cone_np_weighted']:.6f}; numpy replica vs Fortran {ch['replica_vs_fortran']}")
        rc = res["replica_check"]
        print(f"    replica of rotor.evaluate from distributedAeroLoads ({rc['n_sectors']} sectors): "
              f"T {rc['thrust_replica_over_bem_minus1']:+.2e} Q {rc['torque_replica_over_bem_minus1']:+.2e} "
              f"Mb {rc['Mb_replica_over_bem_minus1']}")


def main():
    from tests.support.openfast_bem import build_blade_aero_from_aerodyn
    from tests.support.paths import DATA_DIR
    from tests.support.v2_blade import build_v2_blade, mesh_identity

    out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("logs/l3v2/t37_conservation_n20.json")
    n_chord = int(sys.argv[2]) if len(sys.argv) > 2 else int(os.environ.get("V2_BLADE_CHORD_DIVISIONS", "20"))
    t0 = time.time()
    # the mesh call of ``l3.solve_rated(0.25, "gmsh", wall_flow=True, chord_divisions=N)``
    mesh, props = build_v2_blade(0.25, skin_reference="mid", es_range=(0.05, 0.25), chord_divisions=n_chord)
    ident = mesh_identity(mesh)
    print(ident, flush=True)
    ad = DATA_DIR / "reference" / "iea15mw_openfast" / "case" / "IEA-15-240-RWT_AeroDyn15.dat"
    aero = build_blade_aero_from_aerodyn(ad)
    z_root = float(np.min(mesh.coords_array[:, 2]))
    res = {"mesh_identity": ident, "chord_divisions": n_chord, "n_nodes": int(mesh.node_count),
           "root_mesh_z_m": z_root, "operating_point": {k: l3.BEM_CONFIG[k] for k in ("wind_speed", "omega", "pitch")},
           "configs": {}}
    for name, cfg in CONFIGS.items():
        p = build_participant(mesh, props, aero, cfg)
        geom = {"tilt": cfg.get("tilt", 0.0), "precone": cfg.get("precone", 0.0), "hub": float(aero.hub_radius),
                "rotor_radius": float(aero.rotor_radius), "r0": float(aero.r[0]), "r_last": float(aero.r[-1]),
                "rotor_normal_dir": np.asarray(p._projector._rotor_normal_dir).tolist(),
                "rotor_tangential_dir": np.asarray(p._projector._rotor_tangential_dir).tolist(),
                "rotation_axis": np.asarray(p._rotation_axis).tolist(),
                "ccblade_n_sectors": int(p._bem_solver.rotor.nSector)}
        diag = strip_diagnostics(p)
        results = [measure(p, az) for az in AZIMUTHS]
        res["configs"][name] = {"bem_config": dict(cfg), "geometry": geom, "strip_diagnostics": diag,
                                "azimuths": results}
        print_table(name, results, diag, geom)
        print(f"    frames: n_hat {np.round(geom['rotor_normal_dir'], 4).tolist()} t_hat "
              f"{np.round(geom['rotor_tangential_dir'], 4).tolist()} axis {geom['rotation_axis']}; root mesh z {z_root:.6f}",
              flush=True)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1))
    print(f"\nwrote {out} ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
