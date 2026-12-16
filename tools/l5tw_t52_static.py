"""L5 two-way T52 follow-up: what makes BeamDyn run statically under the AeroDyn mean loads fall short of OpenFAST's own BeamDyn (term t3 of ``decomp.json``).

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD IEA15_DECK_DIR=<deck> python -u tools/l5tw_t52_static.py group1 --run-case-solid <run>/case/solid.yaml \
        --of-run <OpenFAST run.out with Mm> --cross logs/l5_twoway/t52/cross_t51.json --sonata <sonata blade> --work <dir> --out logs/l5_twoway/t52/static_group1.json

The readings are written in ``logs/l5_twoway/t52/README.md`` (follow-up, sections 4.x) BEFORE each group ran.  The helpers at the top are pure (``tools/tests/test_l5tw_t52_static.py``).
Group 1 (BeamDyn only): H1a rotation on / off and the bound it gives, H2a six root reactions against OpenFAST, H2c nearest-node versus consistent lumping (the dynamic driver test H1b was
found invalid, README 4.3: the driver's point loads do not rotate with the blade).  Group 2: H2b applied load, H3 steady versus unsteady, H4 axial force (post hoc).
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

CONE = -4.0
UP = 4.0
Z_TIP = 117.0
ORDER = 10
Q0_EDGE, Q0_FLAP = 1.5602187915139003, 14.999205182911462  # |q0| of dt_refs5.json (tip edge, tip flap): the "1 % of q0" scales of the readings
F_CLOSE, F_NULL = 0.01, 0.001  # pre-set fractions of q0 (README 4.1)
ROOT_TOL, ROOT_FAIL = 0.005, 0.01
MESH_TO_BD = np.array([[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])  # twist_p1.MESH_TO_BD: bd = mesh @ M^T


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
def lagrange_weights(eta_nodes, eta: float) -> np.ndarray:
    """Values at ``eta`` of the Lagrange basis on ``eta_nodes`` (the BeamDyn element shape functions on its GLL nodes)."""
    x = np.asarray(eta_nodes, float)
    w = np.ones(len(x))
    for j in range(len(x)):
        for k in range(len(x)):
            if k != j:
                w[j] *= (eta - x[k]) / (x[j] - x[k])
    return w


def consistent_rows(rows, kp, order: int = ORDER) -> np.ndarray:
    """Point-load rows ``(eta F M)`` spread over the GLL nodes by the shape functions: ``F_j = N_j F``, ``M_j = N_j (M + lever_j x F)`` (lever = curve(eta) - curve(eta_j)).

    Partition of unity and linear completeness conserve the force resultant and the moment about any point; the curve is the cubic spline of the key points over the arc fraction (as ``snap_rows_to_nodes``).
    """
    import l7c_cone_beamdyn as L7C
    from scipy.interpolate import CubicSpline

    kp = np.asarray(kp, float)
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    curve = CubicSpline(arc / arc[-1], kp)
    eta_n = L7C.gll_eta(order)
    acc = np.zeros((len(eta_n), 6))
    for r in np.asarray(rows, float).reshape(-1, 7):
        w = lagrange_weights(eta_n, float(r[0]))
        for j, wj in enumerate(w):
            lever = curve(r[0]) - curve(eta_n[j])
            acc[j, :3] += wj * r[1:4]
            acc[j, 3:] += wj * (r[4:7] + np.cross(lever, r[1:4]))
    return np.column_stack([eta_n, acc])


def root_closure(of: dict, bd: dict) -> dict:
    """d_k = (BD - OF) / max(|OF_k|, 1 % of the norm of its vector); keys Fxr Fyr Fzr Mxr Myr Mzr."""
    out = {}
    for group in (("Fxr", "Fyr", "Fzr"), ("Mxr", "Myr", "Mzr")):
        floor = 0.01 * float(np.linalg.norm([of[k] for k in group]))
        for k in group:
            out[k] = (bd[k] - of[k]) / max(abs(of[k]), floor)
    return out


def root_reading(d: dict) -> str:
    forces, moments = [abs(d[k]) for k in ("Fxr", "Fyr", "Fzr")], [abs(d[k]) for k in ("Mxr", "Myr", "Mzr")]
    if max(forces) >= ROOT_FAIL:
        return f"force magnitude differs (max |d| {max(forces) * 100:.2f} %)"
    if max(moments) >= ROOT_FAIL:
        return f"moment only differs (max |d| {max(moments) * 100:.2f} %)"
    if max(forces + moments) <= ROOT_TOL:
        return "closed (all six <= 0.5 %)"
    return f"inconclusive (max |d| {max(forces + moments) * 100:.2f} %)"


def h1_bound(E_rot: float, t3: float) -> str:
    if abs(E_rot) < abs(t3):
        return f"excluded as the cause: the whole rotation effect {E_rot:+.4f} m is smaller than the term {t3:+.4f} m"
    return f"not excluded by the bound: rotation effect {E_rot:+.4f} m >= the term {t3:+.4f} m"


def term_reading(before: float, after: float, q0: float) -> str:
    if abs(after) <= F_CLOSE * abs(q0):
        return f"closes: the term goes from {before:+.5f} to {after:+.5f} m (<= 1 % of q0)"
    if abs(after - before) <= F_NULL * abs(q0):
        return f"null: the term stays {after:+.5f} m (change {after - before:+.5f} m <= 0.1 % of q0)"
    return f"partial: the term goes from {before:+.5f} to {after:+.5f} m"


def add_root_applied_channels(text: str) -> str:
    """BeamDyn primary input with ``RootApplied{F,M}xr`` (the applied loads mapped to the root) added after the tip rotation channels; idempotent."""
    if "RootAppliedFxr" in text:
        return text
    key = '"TipRDxr, TipRDyr, TipRDzr"\n'
    if key not in text:
        raise ValueError("TipRDxr channel line not found in the BeamDyn primary input")
    return text.replace(key, key + '"RootAppliedFxr, RootAppliedFyr, RootAppliedFzr"\n"RootAppliedMxr, RootAppliedMyr, RootAppliedMzr"\n', 1)


def inertial_part(root: dict, applied: dict) -> dict:
    """Root reaction force minus the applied force, per component (the inertial / centrifugal part carried by the rotating blade)."""
    return {k: root[k] - applied[k] for k in ("Fxr", "Fyr", "Fzr")}


def inertial_closure(of_i: dict, bd_i: dict) -> dict:
    floor = 0.01 * float(np.linalg.norm([of_i[k] for k in ("Fxr", "Fyr", "Fzr")]))
    return {k: (bd_i[k] - of_i[k]) / max(abs(of_i[k]), floor) for k in ("Fxr", "Fyr", "Fzr")}


def inertial_reading(d: dict) -> str:
    m = max(abs(v) for v in d.values())
    if m <= 0.01:
        return f"same inertial state (max |d| {m * 100:.2f} %)"
    if m >= 0.03:
        return f"differs: the inertial / centrifugal state is not the same (max |d| {m * 100:.2f} %)"
    return f"inconclusive (max |d| {m * 100:.2f} %)"


def scale_axial(rows, s: float) -> np.ndarray:
    """Copy of the point-load rows with the axial force (column 3) multiplied by ``s``; moments and the other components untouched."""
    out = np.array(rows, float)
    out[:, 3] *= s
    return out


def rotation_vectors(p0, p) -> np.ndarray:
    """Per node the minimal rotation (axis * angle, rows) taking the undeformed tangent of the polyline ``p0`` into the deformed tangent of ``p`` (tangents by ``np.gradient`` along the index)."""
    def tangents(q):
        g = np.gradient(np.asarray(q, float), axis=0)
        return g / np.linalg.norm(g, axis=1)[:, None]

    t0, t1 = tangents(p0), tangents(p)
    cr = np.cross(t0, t1)
    n = np.linalg.norm(cr, axis=1)
    ang = np.arctan2(n, np.einsum("ij,ij->i", t0, t1))
    axis = np.divide(cr, n[:, None], out=np.zeros_like(cr), where=n[:, None] > 1e-14)
    return axis * ang[:, None]


def follow_rows(rows, eta, rotvecs) -> np.ndarray:
    """Point-load rows with force and couple of every row rotated by the rotation vector interpolated at its eta (Rodrigues): the loads turn with the deformed section."""
    out = np.array(rows, float)
    eta, rotvecs = np.asarray(eta, float), np.asarray(rotvecs, float)
    for i, r in enumerate(out):
        w = np.array([np.interp(r[0], eta, rotvecs[:, k]) for k in range(3)])
        th = float(np.linalg.norm(w))
        if th < 1e-15:
            continue
        k = w / th
        K = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
        R = np.eye(3) + np.sin(th) * K + (1.0 - np.cos(th)) * (K @ K)
        out[i, 1:4], out[i, 4:7] = R @ r[1:4], R @ r[4:7]
    return out


def flap_slope(z_nodes, flap_disp, z_kp, kp_x) -> np.ndarray:
    """Elastic flap-plane rotation of the tangent: ``arctan(s0 + d'(z)) - arctan(s0)``, s0 the prebend slope of the key points at z, d' the slope of the flap displacement."""
    z = np.asarray(z_nodes, float)
    s0 = np.interp(z, z_kp, np.gradient(np.asarray(kp_x, float), np.asarray(z_kp, float)))
    return np.arctan(s0 + np.gradient(np.asarray(flap_disp, float), z)) - np.arctan(s0)


def flap_rotvecs(theta) -> np.ndarray:
    """Rotation vectors about the edge axis (BD y) only, one per node."""
    th = np.asarray(theta, float)
    return np.column_stack([np.zeros_like(th), th, np.zeros_like(th)])


def rotate_flap_plane(f_mesh, theta) -> np.ndarray:
    """Blade-frame nodal forces (mesh components, rows) with the BD flap (x) and axial (z) components turned by ``theta`` per row about the edge axis; the edge component is untouched."""
    import l5tw_t5d_core as C5d

    bd = C5d.mesh_to_bd(f_mesh)
    c, s = np.cos(theta), np.sin(theta)
    out = np.column_stack([bd[:, 0] * c + bd[:, 2] * s, bd[:, 1], -bd[:, 0] * s + bd[:, 2] * c])
    return out @ MESH_TO_BD  # BD -> mesh: mesh = bd @ M (M orthogonal, bd = mesh @ M^T)


def row_resultants(rows, kp):
    """Force resultant and moment about the root point (all components, BD frame) of point-load rows ``(eta F M)``: ``F = sum F``, ``M = sum (pos x F + M)``, pos = curve(eta) - kp[0]."""
    from scipy.interpolate import CubicSpline

    kp = np.asarray(kp, float)
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    curve = CubicSpline(arc / arc[-1], kp)
    r = np.asarray(rows, float).reshape(-1, 7)
    pos = curve(r[:, 0]) - kp[0]
    return r[:, 1:4].sum(0), (np.cross(pos, r[:, 1:4]) + r[:, 4:7]).sum(0)


def within(a: float, b: float, tol: float) -> bool:
    return abs(a - b) <= tol


def peak_to_peak(x) -> float:
    return float(np.ptp(np.asarray(x, float)))


# ------------------------------------------------------------------------------------------------------------
# the run
# ------------------------------------------------------------------------------------------------------------
def tip_reads(z, td) -> dict:
    return {"flap": C.extrapolate_to(z, td[:, 0], Z_TIP), "edge": C.extrapolate_to(z, td[:, 1], Z_TIP)}


class Ctx:
    """The shared set-up of the groups: shell mesh (coupling indices), participant / projector, BeamDyn runner."""


def setup(a, stamp):
    import logging

    logging.getLogger().setLevel(logging.WARNING)
    import l5_oneway_bd_parity as bp
    import l5tw_t2_run as T2
    import l5tw_t5d_cross as X5
    import l5tw_t5d_defs as D
    import l5tw_t5f_cross as F5
    import l7a_common as c
    import l7c_cone_beamdyn as L7C
    import twist_p1 as tp
    import yaml
    from aeroelast.cli.run_bem_fsi import _build_mesh

    x = Ctx()
    x.bp, x.X5, x.D, x.L7C, x.tp, x.c = bp, X5, D, L7C, tp, c
    x.HUB = X5.HUB
    x.sonata_text = a.sonata.read_text()
    x.kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    x.arc_total = float(np.linalg.norm(np.diff(x.kp_bd, axis=0), axis=1).sum())
    x.mesh, x.asm, x.info = F5.build_shell_from_run_case(a.run_case_solid, CONE)
    x.Xb = C.to_blade_frame_points(np.asarray(x.mesh.coords_array, float), CONE, (0.0, 0.0, -x.HUB))
    cfg = bp.production_cfg()
    cfg["bem"]["cone_structure"] = True
    cfg["mesh"]["generator"]["params"] = yaml.safe_load((a.run_case_solid.parent / "fluid.yaml").read_text())["mesh"]["generator"]["params"]
    cmesh, viz, _ep = _build_mesh(cfg, bp.FLUID_YAML)
    x.prod = c.make_participant(cfg, cmesh, viz, None)
    x.idx = c.coupling_index(x.prod, x.mesh)
    x.res0 = x.prod._bem_solver.compute(float(x.prod._bem_cfg["wind_speed"]), X5.OMEGA * 60.0 / (2 * np.pi), float(x.prod._bem_cfg.get("pitch", 0.0)), azimuth=0.0)
    a.work.mkdir(parents=True, exist_ok=True)

    def ad_rows(of):
        import dataclasses

        z_ad = np.array(of["ad"]["BlSpn"])
        zq = np.clip(np.asarray(x.res0.r, float) - x.HUB, z_ad.min(), z_ad.max())
        fx, fy, mm = C.ad_to_strips(zq, z_ad, of["ad"]["Fx"], of["ad"]["Fy"], of["ad"]["Mm"])
        f_ad = np.zeros((x.mesh.node_count, 3))
        f_ad[x.idx] = x.prod._projector.project(dataclasses.replace(x.res0, Np=fx, Tp=fy, Mp=mm))
        return bp.bin_rows(x.Xb, C.to_blade_frame_vectors(f_ad, CONE), x.kp_bd)[0], f_ad

    def run_bd(name, rows, omega, t_final=0.01, dt=0.01):
        import diagnose_radii_beamdyn as dmr

        L7C.CFG["up"] = UP
        old, old_tune = tp.write_driver, tp.tune_deck
        tp.write_driver = L7C._coned_write_driver

        def tuned(work):
            old_tune(work)
            f = Path(work) / "bd_primary.dat"
            f.write_text(add_root_applied_channels(f.read_text()))

        tp.tune_deck = tuned
        try:
            tp.HUB_RADIUS = x.HUB
            ctx = {"work": a.work, "deck_dir": bp.DECK_DIR, "beamdyn": bp.BEAMDYN, "dmr": T2._SonataDeck(dmr, x.sonata_text), "hashes": {}}
            deck, names, data = tp.run_case(ctx, name, dynamic=True, omega=omega, rows=None if rows is None else L7C.rows_to_driver(rows, UP), t_final=t_final, dt=dt)
        finally:
            tp.write_driver, tp.tune_deck = old, old_tune
        return deck, names, data

    def static_case(name, rows, omega=X5.OMEGA):
        deck, names, data = run_bd(name, rows, omega)
        row = tp.pick_row(data, True)
        td, _rd = tp.node_fields(names, row, len(deck.eta))
        col = {h: i for i, h in enumerate(names)}
        out = tip_reads(deck.qp[:, 2], td)
        out["root"] = {k[4:]: float(row[col[k]]) for k in names if k.startswith("Root")}
        out["eta"], out["td"], out["qp"] = deck.eta, td, deck.qp
        return out

    x.ad_rows, x.run_bd, x.static_case = ad_rows, run_bd, static_case
    stamp(f"set-up done: {x.info['describe']} nodes={x.info['nodes']}")
    return x


def of_root(run_out, D, prefix="B1Root", comps=("Fxr", "Fyr", "Fzr", "Mxr", "Myr", "Mzr")):
    names, dd = D.S.read_fast_out(run_out)
    ix = {k: i for i, k in enumerate(names)}
    msk = D.C5.rev_mask(dd[:, 0], 60.0, D.T_REV, 0)
    return {k: float(dd[msk, ix[f"{prefix}{k}"]].mean()) for k in comps}


def group1(a, x, stamp, doc):
    D, X5, tp = x.D, x.X5, x.tp
    q0 = {"edge": Q0_EDGE, "flap": Q0_FLAP}
    of = D.of_means(a.of_run)
    rows_ad, f_ad = x.ad_rows(of)
    stamp(f"AeroDyn loads: resultant {f_ad.sum(0)}, {len(rows_ad)} slab rows")
    base = x.static_case("g1_base", rows_ad)
    A_cross = json.loads(a.cross.read_text())["bd"]["up4_ad_nl"]
    gate = max(abs(base["edge"] - A_cross["tip_edge"]), abs(base["flap"] - A_cross["tip_flap"]))
    doc["base_gate"] = {"edge": base["edge"], "flap": base["flap"], "cross_edge": A_cross["tip_edge"], "cross_flap": A_cross["tip_flap"], "max_abs_diff_m": gate, "limit_m": 1e-6, "pass": bool(gate <= 1e-6)}
    stamp(f"base case: edge {base['edge']:+.6f} flap {base['flap']:.6f}; gate vs cross_t51.json {gate:.2e} ({'PASS' if gate <= 1e-6 else 'FAIL'})")
    P = tip_reads(np.array(of["z_qp"]), np.column_stack([of["bd"]["flap"], of["bd"]["edge"]]))
    t3 = {k: base[k] - P[k] for k in ("edge", "flap")}
    doc["openfast_profile_read"], doc["base"], doc["t3_base"] = P, {k: base[k] for k in ("edge", "flap")}, t3

    # H1a: rotation on / off
    nl_on, nl_off = x.static_case("g1_noload_on", None), x.static_case("g1_noload_off", None, omega=0.0)
    off = x.static_case("g1_rows_omega0", rows_ad, omega=0.0)
    h1a = {"noload_flap_on_minus_off_m": nl_on["flap"] - nl_off["flap"], "rotation_applied": bool(abs(nl_on["flap"] - nl_off["flap"]) >= 0.1),
           "E_rot": {k: base[k] - off[k] for k in ("edge", "flap")}, "total_omega0": {k: off[k] for k in ("edge", "flap")}}
    h1a["bound"] = {k: h1_bound(h1a["E_rot"][k], t3[k]) for k in ("edge", "flap")}
    doc["H1a"] = h1a
    stamp(f"H1a: no-load flap on - off {h1a['noload_flap_on_minus_off_m']:+.4f} m (applied {h1a['rotation_applied']}); E_rot edge {h1a['E_rot']['edge']:+.5f} flap {h1a['E_rot']['flap']:+.4f}; {h1a['bound']['edge']}")

    # H2a: root reactions
    ofr = of_root(a.of_run, D)
    bd_root = {k: base["root"][k] for k in ofr}
    d = root_closure(ofr, bd_root)
    doc["H2a"] = {"openfast": ofr, "beamdyn_static": bd_root, "d": d, "reading": root_reading(d)}
    stamp(f"H2a: d = {{{', '.join(f'{k} {v * 100:+.2f}%' for k, v in d.items())}}} -> {doc['H2a']['reading']}")

    # H2c: consistent lumping
    cons = x.static_case("g1_consistent", consistent_rows(rows_ad, x.kp_bd, ORDER))
    h2c = {"consistent": {k: cons[k] for k in ("edge", "flap")}, "dL": {k: cons[k] - base[k] for k in ("edge", "flap")}, "t3_after": {k: cons[k] - P[k] for k in ("edge", "flap")}, "root_consistent": cons["root"]}
    h2c["reading"] = {k: term_reading(t3[k], h2c["t3_after"][k], q0[k]) for k in ("edge", "flap")}
    doc["H2c"] = h2c
    stamp(f"H2c: dL edge {h2c['dL']['edge']:+.5f} flap {h2c['dL']['flap']:+.4f}; {h2c['reading']['edge']}")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")


def group2(a, x, stamp, doc):
    D = x.D
    q0 = {"edge": Q0_EDGE, "flap": Q0_FLAP}
    stored = json.loads(a.refs.read_text())["table"]["tip_edge_m/flex"]["values"][0]
    doc["runs"] = {}
    for label, run in (("R0", a.of_run), ("R1", a.of_run1)):
        r: dict = {"of_run": str(run)}
        of = D.of_means(run)
        names, dd = D.S.read_fast_out(run)
        ix = {k: i for i, k in enumerate(names)}
        msk = D.C5.rev_mask(dd[:, 0], 60.0, D.T_REV, 0)
        tip = dd[msk, ix["B1TipTDyr"]]
        r["tip_edge_mean"], r["tip_edge_p2p_last_rev"] = float(tip.mean()), peak_to_peak(tip)
        if label == "R0":
            r["gate_identity"] = {"value": r["tip_edge_mean"], "stored": stored, "pass": within(r["tip_edge_mean"], stored, 1e-4)}
        else:
            r["gate_steady"] = {"p2p": r["tip_edge_p2p_last_rev"], "limit": 1e-4, "pass": r["tip_edge_p2p_last_rev"] <= 1e-4}
        P = tip_reads(np.array(of["z_qp"]), np.column_stack([of["bd"]["flap"], of["bd"]["edge"]]))
        rows_ad, f_ad = x.ad_rows(of)
        A = x.static_case(f"g2_{label}_ad", rows_ad)
        t3 = {k: A[k] - P[k] for k in ("edge", "flap")}
        r.update({"P": P, "A": {k: A[k] for k in ("edge", "flap")}, "t3": t3})
        stamp(f"{label}: tip edge mean {r['tip_edge_mean']:+.6f} p2p {r['tip_edge_p2p_last_rev']:.2e}; t3 edge {t3['edge']:+.5f} flap {t3['flap']:+.4f}")
        # applied loads as BeamDyn received them (H2b(i), H4b): OpenFAST RootApplied against the resultant of the rows the static case applies
        ap = of_root(run, D, prefix="B1RootApplied")
        F_o, M_o = row_resultants(rows_ad, x.kp_bd)
        ours = {"Fxr": F_o[0], "Fyr": F_o[1], "Fzr": F_o[2], "Mxr": M_o[0], "Myr": M_o[1], "Mzr": M_o[2]}
        d_i = root_closure(ap, ours)
        r["H2b_i"] = {"openfast_applied": ap, "ours_rows": ours, "d": d_i, "reading": root_reading(d_i)}
        df_max = max(float(np.abs(dd[msk, ix[f"B1N{k:03d}_{ch}"]]).max()) for k in (1, 10, 25, 40, 51) for ch in ("DFxr", "DFyr", "DFzr", "DMxr", "DMyr", "DMzr"))
        r["DF_channels_max_abs"] = df_max  # zero: this build does not populate them (README 4.5)
        # H4a: inertial part, the same on both sides?
        ofr_all = of_root(run, D)
        i_of = inertial_part(ofr_all, ap)
        i_bd = inertial_part(A["root"], ours)
        d_i4 = inertial_closure(i_of, i_bd)
        r["H4a"] = {"inertial_openfast": i_of, "inertial_beamdyn": i_bd, "d": d_i4, "reading": inertial_reading(d_i4)}
        # H4c: the rows' axial force scaled to OpenFAST's applied axial resultant; sensitivity with it set to zero
        s_ax = ap["Fzr"] / ours["Fzr"]
        c_ax, z_ax = x.static_case(f"g2_{label}_axial_scaled", scale_axial(rows_ad, s_ax)), x.static_case(f"g2_{label}_axial_zero", scale_axial(rows_ad, 0.0))
        r["H4c"] = {"scale": s_ax, "A": {k: c_ax[k] for k in ("edge", "flap")}, "t3_after": {k: c_ax[k] - P[k] for k in ("edge", "flap")},
                    "reading": {k: term_reading(t3[k], c_ax[k] - P[k], q0[k]) for k in ("edge", "flap")},
                    "sensitivity_axial_zero": {k: z_ax[k] - A[k] for k in ("edge", "flap")}}
        # H4d: follower rotation, fixed point
        cur, hist = A, []
        for it in range(6):
            w = rotation_vectors(cur["qp"], cur["qp"] + cur["td"])
            rows_f = follow_rows(rows_ad, cur["eta"], w)
            nxt = x.static_case(f"g2_{label}_follow{it + 1}", rows_f)
            hist.append({"it": it + 1, "edge": nxt["edge"], "flap": nxt["flap"]})
            conv = max(abs(nxt["edge"] - cur["edge"]), abs(nxt["flap"] - cur["flap"]))
            cur = nxt
            if conv <= 1e-4:
                break
        F_f, M_f = row_resultants(rows_f, x.kp_bd)
        foll = {"Fxr": F_f[0], "Fyr": F_f[1], "Fzr": F_f[2], "Mxr": M_f[0], "Myr": M_f[1], "Mzr": M_f[2]}
        d_f = root_closure(ap, foll)
        r["H4d"] = {"iterations": hist, "converged": bool(conv <= 1e-4), "A": {k: cur[k] for k in ("edge", "flap")}, "t3_after": {k: cur[k] - P[k] for k in ("edge", "flap")},
                    "reading": {k: term_reading(t3[k], cur[k] - P[k], q0[k]) for k in ("edge", "flap")}, "applied_follow": foll, "d_applied_vs_openfast": d_f, "reading_applied": root_reading(d_f),
                    "root_follow": cur["root"], "max_slope_deg": float(np.degrees(np.linalg.norm(w, axis=1).max()))}
        stamp(f"{label}: H2b(i) {r['H2b_i']['reading']}; H4a {r['H4a']['reading']}; H4c scale {s_ax:.3f} edge {r['H4c']['reading']['edge']}")
        stamp(f"{label}: H4d {len(hist)} it, conv {r['H4d']['converged']}: applied {r['H4d']['reading_applied']}; edge {r['H4d']['reading']['edge']}; flap {r['H4d']['reading']['flap']}")
        doc["runs"][label] = r
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc, indent=1, default=float) + "\n")
    t0e, t1e = doc["runs"]["R0"]["t3"]["edge"], doc["runs"]["R1"]["t3"]["edge"]
    doc["H3"] = {"t3_R0": doc["runs"]["R0"]["t3"], "t3_R1": doc["runs"]["R1"]["t3"], "share_azimuthal_edge": t0e - t1e,
                 "reading_edge": term_reading(t0e, t1e, Q0_EDGE), "reading_flap": term_reading(doc["runs"]["R0"]["t3"]["flap"], doc["runs"]["R1"]["t3"]["flap"], Q0_FLAP)}
    stamp(f"H3: {doc['H3']['reading_edge']}")


def group3(a, x, stamp, doc):
    import l5tw_t52_decomp as DC
    from run_s5_oneway import solve_static
    from scipy.spatial import cKDTree

    D, X5, bp, tp = x.D, x.X5, x.bp, x.tp
    q0 = {"edge": Q0_EDGE, "flap": Q0_FLAP}
    R = C.cone_rotation(CONE)
    kp = x.kp_bd

    def follow_bd(name, rows0):
        """Flap-plane follower fixed point on BeamDyn: returns the converged static case and the rows used."""
        cur, rows = x.static_case(f"{name}_u", rows0), rows0
        hist = [{"it": 0, "edge": cur["edge"], "flap": cur["flap"]}]
        for it in range(1, 7):
            th = flap_slope(cur["qp"][:, 2], cur["td"][:, 0], kp[:, 2], kp[:, 0])
            rows = follow_rows(rows0, cur["eta"], flap_rotvecs(th))
            nxt = x.static_case(f"{name}_e{it}", rows)
            hist.append({"it": it, "edge": nxt["edge"], "flap": nxt["flap"]})
            conv = max(abs(nxt["edge"] - cur["edge"]), abs(nxt["flap"] - cur["flap"]))
            cur = nxt
            if conv <= 1e-4:
                break
        return cur, rows, hist, bool(conv <= 1e-4)

    # ---- loads -----------------------------------------------------------------------------------------------------------
    tree = cKDTree(np.asarray(x.mesh.coords_array, float))
    z = np.load(a.means)
    dist, j = tree.query(z["X"])
    loaded = np.linalg.norm(z["F"], axis=1) > 0
    if dist[loaded].max() > 1e-6 or len(np.unique(j[loaded])) != int(loaded.sum()):
        raise SystemExit("T51 means do not map on the run-case mesh")
    f_ours = np.zeros((x.mesh.node_count, 3))
    f_ours[j[loaded]] = z["F"][loaded]
    rows_ours = bp.bin_rows(x.Xb, C.to_blade_frame_vectors(f_ours, CONE), kp)[0]
    of = D.of_means(a.of_run)
    rows_ad, _f = x.ad_rows(of)
    P = tip_reads(np.array(of["z_qp"]), np.column_stack([of["bd"]["flap"], of["bd"]["edge"]]))
    T = float(of["tip"]["TDyr"])
    Q = float(json.loads(a.refs.read_text())["table"]["tip_edge_m/flex"]["richardson"]["q0_last"])
    O = float({r["name"]: r for r in json.loads(a.coupled_table.read_text())["rows"]}[DC.EDGE_ROW]["new"])

    # ---- BeamDyn: A, B unrotated and with the flap-plane follower ------------------------------------------------------------
    A_u, B_u = x.static_case("g3_A", rows_ad), x.static_case("g3_B", rows_ours)
    A_e, rows_Ae, hA, cA = follow_bd("g3_A", rows_ad)
    B_e, rows_Be, hB, cB = follow_bd("g3_B", rows_ours)
    t3_u = {k: A_u[k] - P[k] for k in ("edge", "flap")}
    t3_e = {k: A_e[k] - P[k] for k in ("edge", "flap")}
    doc["bd"] = {"A": {k: A_u[k] for k in ("edge", "flap")}, "A_e": {k: A_e[k] for k in ("edge", "flap")}, "B": {k: B_u[k] for k in ("edge", "flap")}, "B_e": {k: B_e[k] for k in ("edge", "flap")},
                 "iterations_A": hA, "iterations_B": hB, "converged": [cA, cB], "P": P, "T": T, "t3_unrotated": t3_u, "t3_follower": t3_e,
                 "reading_t3_follower": {k: term_reading(t3_u[k], t3_e[k], q0[k]) for k in ("edge", "flap")}}
    stamp(f"BeamDyn: A {A_u['edge']:+.5f} -> A_e {A_e['edge']:+.5f} (P {P['edge']:+.5f}); t3 {t3_u['edge']:+.5f} -> {t3_e['edge']:+.5f}; flap {t3_u['flap']:+.4f} -> {t3_e['flap']:+.4f}; {doc['bd']['reading_t3_follower']['edge']}")

    # ---- the applied-load check of the follower rows against OpenFAST's RootApplied (R0, DT 0.01 run) ----------------------------
    of0 = D.of_means(a.of_r0)
    rows0, _f0 = x.ad_rows(of0)
    A0_u = x.static_case("g3_R0_A", rows0)
    A0_e, rows0_e, h0, c0 = follow_bd("g3_R0_A", rows0)
    ap = of_root(a.of_r0, D, prefix="B1RootApplied")
    F_e, M_e = row_resultants(rows0_e, kp)
    foll = {"Fxr": F_e[0], "Fyr": F_e[1], "Fzr": F_e[2], "Mxr": M_e[0], "Myr": M_e[1], "Mzr": M_e[2]}
    P0 = tip_reads(np.array(of0["z_qp"]), np.column_stack([of0["bd"]["flap"], of0["bd"]["edge"]]))
    d_f = root_closure(ap, foll)
    doc["r0_check"] = {"openfast_applied": ap, "applied_flap_follower": foll, "d": d_f, "reading_applied": root_reading(d_f), "t3_unrotated": {k: A0_u[k] - P0[k] for k in ("edge", "flap")},
                       "t3_follower": {k: A0_e[k] - P0[k] for k in ("edge", "flap")}, "converged": c0}
    doc["r0_check"]["reading_t3"] = {k: term_reading(doc["r0_check"]["t3_unrotated"][k], doc["r0_check"]["t3_follower"][k], q0[k]) for k in ("edge", "flap")}
    stamp(f"R0 check: applied {doc['r0_check']['reading_applied']}; t3 edge {doc['r0_check']['reading_t3']['edge']}; flap {doc['r0_check']['reading_t3']['flap']}")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1, default=float) + "\n")

    # ---- shell twin ----------------------------------------------------------------------------------------------------------
    K, free, f_cf = X5.rotating_system(x.asm, x.mesh, bp)
    dpn = x.asm.dofs_per_node
    sup = np.zeros(x.mesh.node_count, bool)
    sup[x.idx] = True

    def shell_solve(f3_rotor):
        f = np.zeros(x.asm.dofs_count)
        for d in range(3):
            f[d::dpn] = f3_rotor[:, d]
        u = solve_static(x.asm, K, free, f + f_cf)
        Ur = np.column_stack([u[d::dpn] for d in range(3)])
        Ub = C.to_blade_frame_vectors(Ur, CONE)
        pr = D.ours_profiles(x.Xb[sup], Ub[sup], kp)
        return {"edge": C.extrapolate_to(pr["z"], pr["edge"], Z_TIP), "flap": C.extrapolate_to(pr["z"], pr["flap"], Z_TIP), "prof_z": pr["z"], "prof_flap": pr["flap"]}

    S_u = shell_solve(f_ours)
    stamp(f"shell static: edge {S_u['edge']:+.5f} flap {S_u['flap']:.4f}")
    fb0, cur, hS = C.to_blade_frame_vectors(f_ours, CONE), S_u, []
    for it in range(1, 7):
        th = flap_slope(cur["prof_z"], cur["prof_flap"], kp[:, 2], kp[:, 0])
        th_n = np.interp(x.Xb[:, 2], cur["prof_z"], th)
        f_e = rotate_flap_plane(fb0, th_n) @ R.T
        nxt = shell_solve(f_e)
        hS.append({"it": it, "edge": nxt["edge"], "flap": nxt["flap"]})
        conv = max(abs(nxt["edge"] - cur["edge"]), abs(nxt["flap"] - cur["flap"]))
        cur = nxt
        if conv <= 1e-4:
            break
    S_e = cur
    stamp(f"shell follower: edge {S_e['edge']:+.5f} flap {S_e['flap']:.4f} after {len(hS)} it")
    chain_u = DC.telescope(O=O, S=S_u["edge"], B=B_u["edge"], A=A_u["edge"], P=P["edge"], T=T, Q=Q)
    O_e = O + (S_e["edge"] - S_u["edge"])
    chain_e = DC.telescope(O=O_e, S=S_e["edge"], B=B_e["edge"], A=A_e["edge"], P=P["edge"], T=T, Q=Q)
    doc["shell"] = {"S": {k: S_u[k] for k in ("edge", "flap")}, "S_e": {k: S_e[k] for k in ("edge", "flap")}, "iterations": hS, "converged": bool(conv <= 1e-4), "O": O, "O_e_estimate": O_e}
    doc["table_unrotated"], doc["table_follower"] = chain_u, chain_e
    doc["change_of_shares_m"] = {k: chain_e["terms_m"][k] - chain_u["terms_m"][k] for k in chain_u["terms_m"]}
    doc["change_of_shares_m"]["gap"] = chain_e["gap"] - chain_u["gap"]
    doc["flap_t3"] = {"unrotated": t3_u["flap"], "follower": t3_e["flap"]}
    stamp(f"follower table: t1 {chain_e['terms_m']['t1_structure']:+.5f} (was {chain_u['terms_m']['t1_structure']:+.5f}), t2 {chain_e['terms_m']['t2_loads']:+.5f} (was {chain_u['terms_m']['t2_loads']:+.5f}), "
          f"t3 {chain_e['terms_m']['t3_static_vs_openfast_profile']:+.5f} (was {chain_u['terms_m']['t3_static_vs_openfast_profile']:+.5f}); gap {chain_e['gap']:+.5f} (was {chain_u['gap']:+.5f})")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("group", choices=["group1", "group2", "group3"])
    ap.add_argument("--run-case-solid", type=Path, required=True)
    ap.add_argument("--of-run", type=Path, required=True)
    ap.add_argument("--of-run1", type=Path, default=None, help="group2: the tilt-0 steady OpenFAST run (R1); --of-run is R0")
    ap.add_argument("--cross", type=Path, default=None, help="group1: cross_t51.json of the same AeroDyn loads (base-case gate)")
    ap.add_argument("--means", type=Path, default=None, help="group3: T51 means.npz (our mean loads)")
    ap.add_argument("--coupled-table", type=Path, default=None, help="group3: T51 table.json (O, the coupled tip edge)")
    ap.add_argument("--of-r0", type=Path, default=None, help="group3: R0 run.out (RootApplied) for the applied check of the follower rows")
    ap.add_argument("--refs", type=Path, default=Path("logs/l5_twoway/t44/dt_refs5.json"))
    ap.add_argument("--sonata", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    t0 = time.time()

    def stamp(m):
        print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)

    if a.group == "group1" and a.cross is None:
        raise SystemExit("group1 needs --cross")
    if a.group == "group3" and (a.means is None or a.coupled_table is None or a.of_r0 is None):
        raise SystemExit("group3 needs --means, --coupled-table and --of-r0")
    if a.group == "group2" and a.of_run1 is None:
        raise SystemExit("group2 needs --of-run1")
    x = setup(a, stamp)
    doc: dict = {"config": {"group": a.group, "run_case_solid": str(a.run_case_solid), "of_run": str(a.of_run), "sonata": str(a.sonata), "order": ORDER, "omega_rad_s": x.X5.OMEGA, "shell_mesh": x.info}}
    {"group1": group1, "group2": group2, "group3": group3}[a.group](a, x, stamp, doc)
    doc["elapsed_s"] = time.time() - t0
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1, default=float) + "\n")
    stamp(f"written {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
