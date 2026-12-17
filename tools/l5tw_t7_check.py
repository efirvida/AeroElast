#!/usr/bin/env python3
"""L5 two-way T7 / S7 acceptance: the T4 '+ channel' row through the PRODUCTION participant path, key ``deformed_precurve`` on.

    scripts/aeroenv.sh python tools/l5tw_t7_check.py run     # -> logs/l5_twoway/t7/acceptance.json (+ a table on stdout)

T4 (``tools/l5tw_t4_run.py bem``, case ``j``) fed the production rebuild ``_rebuild_bem_solver`` by hand: ``r = r_ref + inextensible
axial``, twist from the OpenFAST ``RDzr``, ``prebend = prebend + TDxr``.  Here the same OpenFAST flex field (last revolution of
``$SCRATCH/l5_twoway/openfast/flex/run.out``, BeamDyn ``B1N001..051``, mapped to the BEM strips exactly as T4: PCHIP at
``z = r - Rhub``) is delivered as a **nodal displacement field** to ``BEMFSIParticipant._compute_forces`` of a mesh-free stub
(one 4-node ring of radius 1 m per BEM strip on the prebent reference axis, one clamped root node 1 m inside the first strip):

* flap ``TDxr`` -> displacement along the downwind load normal (+y), edge ``TDyr`` -> +x (not fed by the channel), the ring
  rotated by ``omega = radians(4 atan(RDzr / 4))`` about the span (the production twist estimator reads it back, sense -1);
* axial -> variant **A** (acceptance): chosen so the production ``r_def`` equals T4's ``r_ref + inextensible_axial``
  (``u_s = ax + _span_shortening(u_perp)``: the production formula subtracts the shortening the linear solve cannot carry, so the
  field carries it); variant **B**: the first-order axial a linear solve returns, ``u_s = -integral y0' v' dz`` (``v`` = flap), so
  ``r_def`` is the production formula on its own.

Means over 36 azimuths (``l5tw_t4_run.N_AZ``), BEM = production ``load_blade_aero`` of ``cases/l5_oneway_rated/fluid/fluid.yaml``
(the L5 BEM block).  Rigid = the same participant with zero displacement.  Percent of rigid: thrust / torque / power.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t4_run as T4  # noqa: E402
import l5tw_t4_shape as S  # noqa: E402

OUT = REPO / "logs/l5_twoway/t7"
L4 = {"thrust": -11.33, "torque": -2.69, "power": -2.69}  # odd/tasks/l5-two-way.md L4, "+ channel" row (OpenFAST field)
L4_NO_CHANNEL = {"thrust": -13.21, "torque": -4.85, "power": -4.85}
RING_RADIUS = 1.0
ROOT_Z = -1.0


def openfast_profiles():
    """``(z_qp, flap, edge, rz)``: BeamDyn output-node span position and last-revolution means of TDxr, TDyr, RDzr (as T4 ``shape``)."""
    kp, _, _ = T4.kp_rows((T4.OF / "flex/BeamDyn.dat").read_text())
    z_qp = S.arc_to_z(kp[:, 0], kp[:, 2], T4.qp_arcs())
    names, d = S.read_fast_out(T4.OF / "flex/run.out")
    ix = {k: i for i, k in enumerate(names)}
    t = d[:, 0]
    prof = {}
    for ch in ("TDxr", "TDyr", "RDzr"):
        prof[ch] = np.array([S.window_mean(t, d[:, ix[f"B1N{k:03d}_{ch}"]], T4.TMAX, T4.T_REV)[0] for k in range(1, 52)])
    return z_qp, prof["TDxr"], prof["TDyr"], prof["RDzr"]


def strip_fields(ba, z_qp, flap, edge, rz):
    """Per-BEM-strip ``(z, prebend, flap, edge, omega, axial)``: [m], [m], [m], [m], section rotation [rad], T4 inextensible axial [m]."""
    z = ba.r - ba.hub_radius
    pre = np.array([s.prebend for s in ba.stations])
    f = S.shape_at(z_qp, flap, z)
    e = S.shape_at(z_qp, edge, z)
    omega = np.radians(S.shape_at(z_qp, np.degrees(4.0 * np.arctan(rz / 4.0)), z))
    ax = S.inextensible_axial(z, pre, f, e)
    return z, pre, f, e, omega, ax


def make_participant(ba, kw, v, rpm, pitch, cfg_extra):
    """Mesh-free participant stub carrying exactly the state ``_compute_forces`` reads (one 4-node ring per strip)."""
    from aeroelast.solvers.bem import fsi_participant as fp
    from aeroelast.solvers.bem.engine import BEMSolver

    class _Projector:
        def project(self, bem_result, **kwargs):  # T64: the participant also hands ``strip_lengths`` (and ``prebend_cone``)
            return np.zeros((1, 3))

    n = len(ba.stations)
    z = ba.r - ba.hub_radius
    y0 = np.array([s.prebend for s in ba.stations])
    a = RING_RADIUS
    rel = np.array([[a, 0.0], [0.0, a], [-a, 0.0], [0.0, -a]])
    nodes = [[dx, y0[k] + dy, z[k]] for k in range(n) for dx, dy in rel]
    nodes.append([0.0, 0.0, ROOT_Z])
    p = object.__new__(fp.BEMFSIParticipant)
    omega_rads = rpm * 2.0 * np.pi / 60.0
    p._bem_cfg = {"wind_speed": v, "omega": omega_rads, "pitch": pitch, **cfg_extra}
    p._blade_aero = ba
    p._bem_solver_kwargs = dict(kw)
    p._bem_solver = BEMSolver(ba, **kw)
    p._projector = _Projector()
    p._span_dir = np.array([0.0, 0.0, 1.0])
    p._normal_dir = np.array([0.0, 1.0, 0.0])
    p._ref_coords = np.array(nodes)
    p._strip_node_indices = [np.arange(4 * k, 4 * k + 4) for k in range(n)]
    p._strip_ring_indices = [np.arange(4 * k, 4 * k + 4) for k in range(n)]
    p._skin_edges = None  # equal nodal weights: exact for the symmetric ring
    p._ref_r = np.asarray(ba.r, float).copy()
    p._ref_twist = np.asarray(ba.twist, float).copy()
    p._twist_mesh_to_bem = -1.0
    p._strip_span = z.copy()
    p._root_span = ROOT_Z
    p._current_omega = omega_rads
    p._azimuth_offset = 0.0
    p._partner_theta = 0.0
    return p


def displacement_field(p, flap, edge, omega, axial):
    """Nodal displacements: strip-uniform (edge x, flap y, axial z) plus the ring rotation ``omega`` about the span."""
    c = p._ref_coords
    u = np.zeros_like(c)
    for k, idx in enumerate(p._strip_node_indices):
        rel = c[idx] - c[idx].mean(axis=0)
        u[idx, 0] = edge[k] - omega[k] * rel[:, 1]
        u[idx, 1] = flap[k] + omega[k] * rel[:, 0]
        u[idx, 2] = axial[k]
    return u


def first_order_axial(z, pre, flap):
    """Axial displacement a linear solve returns for a flap ``v``: ``-integral y0' v' dz`` (prebent-axis straightening)."""
    g = -np.gradient(pre, z) * np.gradient(flap, z)
    return np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(z))])


def mean_loads(p, u, n_az=T4.N_AZ):
    """Azimuth-mean ``{thrust, torque, power}`` of ``p._compute_forces(u)`` (the production entry point)."""
    acc = np.zeros(3)
    for a in np.arange(n_az) * 360.0 / n_az:
        p._partner_theta = np.radians(a)
        _, res = p._compute_forces(u)
        acc += np.array([res.thrust, res.torque, res.power]) / n_az
    return dict(zip(("thrust", "torque", "power"), map(float, acc), strict=True))


def pct(x, ref):
    return {k: 100.0 * (x[k] / ref[k] - 1.0) for k in ref}


def cmd_run():
    OUT.mkdir(parents=True, exist_ok=True)
    ba, kw, v, rpm, pitch = T4.production_bem()
    z_qp, flap_n, edge_n, rz = openfast_profiles()
    z, pre, flap, edge, omega, ax = strip_fields(ba, z_qp, flap_n, edge_n, rz)

    probe = make_participant(ba, kw, v, rpm, pitch, {"deformed_twist": True, "deformed_radius": True})
    shorten = probe._span_shortening(np.column_stack([edge, flap, np.zeros_like(edge)]))
    fields = {
        "A_radius_matched_to_L4": displacement_field(probe, flap, edge, omega, ax + shorten),
        "B_first_order_axial": displacement_field(probe, flap, edge, omega, first_order_axial(z, pre, flap)),
    }
    zero = np.zeros_like(probe._ref_coords)
    rigid = mean_loads(make_participant(ba, kw, v, rpm, pitch, {}), zero)
    out = {
        "units": "percent of rigid (thrust, torque, power); rigid in N, N m, W",
        "config": {"fluid_yaml": str(T4.FLUID_YAML.relative_to(REPO)), "wind_m_s": v, "rpm": rpm, "pitch_deg": pitch, **kw,
                   "n_azimuth": T4.N_AZ, "stations": len(z), "rings": f"4 nodes, radius {RING_RADIUS} m, one per strip"},
        "field": {"tip_flap_m": float(flap[-1]), "tip_edge_m": float(edge[-1]), "tip_rotation_deg": float(np.degrees(omega[-1])),
                  "tip_axial_inextensible_m": float(ax[-1])},
        "rigid": rigid, "L4_plus_channel_pct": L4, "L4_no_channel_pct": L4_NO_CHANNEL, "variants": {},
    }
    for name, u in fields.items():
        row = {}
        for label, extra in (("no_channel", {}), ("plus_channel", {"deformed_precurve": True})):
            p = make_participant(ba, kw, v, rpm, pitch, {"deformed_twist": True, "deformed_radius": True, **extra})
            r_def, tw_def = p._compute_deformed_geometry(u)
            loads = mean_loads(p, u)
            row[label] = {"pct": pct(loads, rigid), "loads": loads, "tip_r_def_minus_ref_m": float(r_def[-1] - p._ref_r[-1]),
                          "tip_twist_def_minus_ref_deg": float(np.degrees(tw_def[-1] - p._ref_twist[-1])),
                          "r_def_max_abs_diff_vs_T4_radius_m": float(np.max(np.abs(r_def - (ba.r + ax)))),
                          "twist_def_max_abs_diff_vs_T4_twist_deg": float(np.degrees(np.max(np.abs(tw_def - (p._ref_twist - omega)))))}
        row["diff_vs_L4_pp"] = {
            "no_channel": {k: row["no_channel"]["pct"][k] - L4_NO_CHANNEL[k] for k in L4},
            "plus_channel": {k: row["plus_channel"]["pct"][k] - L4[k] for k in L4},
        }
        out["variants"][name] = row
        fmt = lambda d: {k: round(x, 3) for k, x in d.items()}  # noqa: E731
        print(f"{name}: no channel {fmt(row['no_channel']['pct'])}  + channel {fmt(row['plus_channel']['pct'])}  "
              f"diff vs L4 {fmt(row['diff_vs_L4_pp']['plus_channel'])} pp; r_def vs T4 {row['plus_channel']['r_def_max_abs_diff_vs_T4_radius_m']:.2e} m, "
              f"twist vs T4 {row['plus_channel']['twist_def_max_abs_diff_vs_T4_twist_deg']:.2e} deg")
    (OUT / "acceptance.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] != "run":
        sys.exit(__doc__)
    cmd_run()
