"""L5 T76 COPY of tools/l5tw_t68_instrument.py (the T68 original is untouched).  The ONLY change: the `run` option `--sets` accepts any set name of the `--of` file (the original restricts it to stored / carrier_fo), so that the sets of
logs/l5_twoway/t76/of_sets_t76.json (carrier_fo with its flap channel replaced by BeamDyn linear, README 3 R-4) can be replayed.  Everything else, the gates included, is the original's.

Original docstring: L5 T68 (odd/tasks/l5-two-way.md S5 S11; README logs/l5_twoway/t68/README.md B3, sections 2.2, 2.5, 2.7): our BEM, projector and nodal definition as the instrument for the D1-D3 gap.

    # on a node, from the run's own src snapshot (import proof printed), see scripts/slurm/l5_t68_instrument.sbatch:
    scripts/aeroenv.sh env PYTHONPATH=$SCRATCH/tmp/l5_t64/snap60/src IEA15_DECK_DIR=<deck> python tools/l5tw_t68_instrument.py run --run <run 11790528> --of logs/l5_twoway/t68/of_sets.json --out logs/l5_twoway/t68/instrument.json
    scripts/aeroenv.sh python tools/l5tw_t68_instrument.py report --doc logs/l5_twoway/t68/instrument.json --of logs/l5_twoway/t68/of_sets.json --out logs/l5_twoway/t68

The production participant of the run's case holds the MEAN field of the run (``means.npz``, four snapshots) fixed at 24 azimuths of 15 deg (a static replay; the rotor value is 3 x the single-blade mean, the T65 method);
V0 = our field, V1 twist / V2 flap / V3 edge = ONE channel replaced by OpenFAST's value per section as a rigid-section increment added to the nodal displacement, V4 = OpenFAST's axial profile on the evaluation positions of
the same forces (never fed through the participant, README 2.5 / 2.7), V5 = V1 + V2 + V3 through the participant and V4 on the resultant.  D1-D3 are the nodal resultants at the deformed positions against the rigid twin of
the same job (T65's definition).  Measurement only; nothing under ``src/`` is touched.  The pure helpers are tested in ``tools/tests/test_l5tw_t68_instrument.py``.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t68_span as SP  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
CENTER = np.array([0.0, 0.0, -3.97])
BLADES = 3
GATE_REPLAY_REL, GATE_REPLAY_PP = 2e-3, 0.2  # G-B3a: V0 against T65's flexible nodal values (0.2 %) and D (0.2 pp, the L88 / T30 limit)
GATE_TWIST_DEG, GATE_PREBEND_M = 0.01, 0.02  # G-B3b
GATE_RIGID_REL = 1e-4  # G-B3c
T65_TABLE = REPO / "logs/l5_twoway/t65/table.json"
T23_RIGID = REPO / "logs/l5_twoway/t23/rigid_cone_N20_t23.json"


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
def bd_to_mesh(d_flap, d_edge, d_axial) -> np.ndarray:
    """Straight-blade-frame mesh translation of BeamDyn (flap, edge, axial) components: ``mesh_to_bd`` is (x, y, z) -> (y, -x, z), so flap = mesh y and edge = -mesh x."""
    d_flap, d_edge, d_axial = (np.atleast_1d(np.asarray(v, float)) for v in (d_flap, d_edge, d_axial))
    return np.column_stack([-d_edge, d_flap, d_axial])


def interp_table(z, z_tab, values) -> np.ndarray:
    """Linear interpolation of a per-height table, constant beyond its ends."""
    return np.interp(np.asarray(z, float), np.asarray(z_tab, float), np.asarray(values, float))


def rigid_increment(rel_xy, d_omega, d_trans) -> np.ndarray:
    """Displacement increment of nodes at ``rel_xy`` from their section centre: a rotation ``d_omega`` [rad] about +z through the centre plus the translation ``d_trans`` (per node, 3).
    ``u = d_trans + d_omega z x rel`` -> ``(tx - d_omega rel_y, ty + d_omega rel_x, tz)`` (small angle: the second-order term is below 1 mm for 0.03 rad at 2 m)."""
    rel_xy = np.asarray(rel_xy, float)
    d_omega = np.asarray(d_omega, float)
    d_trans = np.asarray(d_trans, float)
    return np.column_stack([d_trans[:, 0] - d_omega * rel_xy[:, 1], d_trans[:, 1] + d_omega * rel_xy[:, 0], d_trans[:, 2]])


def antisymmetric_rotation(rel_xy, u_xy) -> float:
    """Rotation of a ring from the affine fit ``u = A rel + t``: ``(A_10 - A_01) / 2`` (the antisymmetric part; test helper, the production read is the participant's own)."""
    rel_xy, u_xy = np.asarray(rel_xy, float), np.asarray(u_xy, float)
    a = np.column_stack([rel_xy, np.ones(len(rel_xy))])
    coef, *_ = np.linalg.lstsq(a, u_xy, rcond=None)  # rows: dux/dx, dux/dy, tx ; duy/dx, duy/dy, ty  (columns of coef = the two displacement components)
    return float(0.5 * (coef[0, 1] - coef[1, 0]))


def gate_increment(delivered, target, tol: float) -> dict:
    """G-B3b: the change of a hand-off array (per strip) equals the intended increment within ``tol``."""
    delivered, target = np.asarray(delivered, float), np.asarray(target, float)
    if delivered.shape != target.shape:
        raise ValueError(f"shape {delivered.shape} against {target.shape}")
    m = float(np.max(np.abs(delivered - target))) if delivered.size else 0.0
    return {"max_abs": m, "limit": tol, "pass": bool(m <= tol)}


def variant_deltas(flex: dict, rigid: dict) -> dict:
    """D1-D3 (power, torque, thrust; flexible minus rigid, % of rigid) of rotor values in the SAME (nodal) definition."""
    return {"D1": C5.delta_pct(flex["power"], rigid["power"]), "D2": C5.delta_pct(flex["torque"], rigid["torque"]), "D3": C5.delta_pct(flex["thrust"], rigid["thrust"])}


ONE_SCALAR_TOL = 0.15


def blend_cone(a_ref, a_def, lam: float) -> np.ndarray:
    """Item B (README 6.2): the per-strip cone angle of a PARTIAL follower, ``a_ref + lambda (a_def - a_ref)``; lambda = 0 is the reference angle (production), 1 the deformed one (the T58 key)."""
    if not 0.0 <= lam <= 1.0:
        raise ValueError(f"lambda {lam} outside [0, 1]")
    a_ref, a_def = np.asarray(a_ref, float), np.asarray(a_def, float)
    return a_ref + lam * (a_def - a_ref)


def lambda_star(lams, values, ref: float):
    """The lambda at which ``values`` cross ``ref`` (linear between adjacent scan points, the first point if it is on ``ref``); ``None`` if there is no sign change inside the scan."""
    lams, v = np.asarray(lams, float), np.asarray(values, float) - float(ref)
    if v[0] == 0.0:
        return float(lams[0])
    for i in range(len(v) - 1):
        if v[i] * v[i + 1] <= 0.0 and v[i] != v[i + 1]:
            return float(lams[i] + (lams[i + 1] - lams[i]) * (0.0 - v[i]) / (v[i + 1] - v[i]))
    return None


def scan_error(lams, values, ref: float) -> list[dict]:
    """``100 (value / ref - 1)`` and the S5 band colour (``l5tw_t5_core.verdict``) at every lambda."""
    return [{"lambda": float(lam), "error_pct": C5.pct(v, ref), "verdict": C5.verdict(C5.pct(v, ref))} for lam, v in zip(lams, values, strict=True)]


def one_scalar(lams, d1, ref1: float, d3, ref3: float) -> dict:
    """R-B2: the crossings of D1 and D3 with their references, and whether both exist and differ by <= 0.15 in lambda."""
    a, b = lambda_star(lams, d1, ref1), lambda_star(lams, d3, ref3)
    return {"lambda_D1": a, "lambda_D3": b, "one_scalar": bool(a is not None and b is not None and abs(a - b) <= ONE_SCALAR_TOL + 1e-12)}


# ------------------------------------------------------------------------------------------------------------
# the participant run
# ------------------------------------------------------------------------------------------------------------
def _stamper():
    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:6.1f} s] {msg}", flush=True)

    return stamp


def run_job(a, stamp) -> dict:
    proof = {m: SP.import_proof(m, a.snap_src) for m in ("aeroelast", "_aeroelast", "aeroelast.solvers.bem.force_projection")}  # FIRST: the tools below edit sys.path
    import l5tw_t5d_defs as D
    import l5tw_t5d_core as C
    import l5tw_t5f_core as F5
    import l5tw_t58_axial as T58
    import l5tw_t65_nodal as N65

    part, _cfg = T58.build_participant(a.run)
    if a.follow:  # README 2.8: post-hoc diagnostic, the T58 key on the participant (read at call time by ``follower_load_direction_enabled``)
        part._bem_cfg["deformed_load_direction"] = True
        stamp("FOLLOW ON: bem.deformed_load_direction set on the participant (post-hoc diagnostic, no closure reference)")
    xp = np.asarray(part._ref_coords, float)
    orig_cone = part._compute_deformed_load_cone  # the participant's own (reads bem.deformed_load_direction at call time)

    def set_lambda(lam: float) -> None:
        """Item B: lambda = 0 -> the production reference angle (None); lambda > 0 -> a_ref + lambda (a_def - a_ref) with the key on for the participant's own deformed angle."""
        if lam == 0.0:
            part._bem_cfg["deformed_load_direction"] = False
            part._compute_deformed_load_cone = lambda deformed_aero: None
            return

        def cone(deformed_aero, lam=lam):
            part._bem_cfg["deformed_load_direction"] = True
            return blend_cone(part._projector._strip_prebend_cone, orig_cone(deformed_aero), lam)

        part._compute_deformed_load_cone = cone

    of = json.load(open(a.of))
    stored = json.load(open(T23_RIGID))
    omega = float(stored["omega_rad_s"])
    azs = np.arange(0.0, 360.0, 15.0)
    mz = np.load(a.means)
    X, U = mz["X"], mz["U"]
    idx = T58.match_nodes(xp, X)
    up0 = U[idx]
    rot = C.cone_rotation(SP.PRECONE_DEG)
    xb = CENTER + (xp - CENTER) @ rot  # straight blade frame
    ub0 = up0 @ rot
    sup = np.linalg.norm(U, axis=1) > 0.0
    xs, us = F5.blade_frame_fields(X[sup], U[sup], SP.PRECONE_DEG)
    kp = np.asarray(of["sets"]["stored"]["flex"]["kp"])
    pr = D.ours_profiles(xs, us, kp)
    z_node = xb[:, 2]
    centre_xy = D.ref_axis_mesh_xy(kp, z_node) + np.column_stack([-interp_table(z_node, pr["z"], pr["edge"]), interp_table(z_node, pr["z"], pr["flap"])])
    rel = (xb + ub0)[:, :2] - centre_xy
    sense = float(part._twist_mesh_to_bem)
    ref_twist_deg = np.degrees(np.asarray(part._ref_twist, float))
    z_k = np.asarray(part._ref_r, float) - C5.R_HUB

    def handoffs(up) -> dict:
        r_def, tw = part._compute_deformed_geometry(up)
        pre, swp = part._compute_deformed_prebend(up), part._compute_deformed_presweep(up)
        return {"r_def": np.asarray(r_def, float), "omega_deg": C5.elastic_twist_mesh_deg(np.degrees(np.asarray(tw, float)), ref_twist_deg, sense),
                "prebend": None if pre is None else np.asarray(pre, float), "presweep": None if swp is None else np.asarray(swp, float)}

    def evaluate(up, extra=None, collect=False) -> dict:
        """Single-blade means over the azimuths of the nodal resultants of ``up`` (as fed) and, if ``extra`` (a displacement increment of the evaluation positions) is given, also at ``up + extra``."""
        tq, th, tq2, th2, strips = [], [], [], [], []
        for az in azs:
            part._partner_theta = np.radians(az)
            f, res = part._compute_forces(up)
            n = N65.nodal_resultants(xp, up, f)
            tq.append(n["torque"]), th.append(n["thrust"])
            if extra is not None:
                n2 = N65.nodal_resultants(xp, up + extra, f)
                tq2.append(n2["torque"]), th2.append(n2["thrust"])
            if collect:
                strips.append({k: np.asarray(getattr(res, k), float) for k in ("r", "Np", "Tp", "alpha", "a", "ap") if getattr(res, k, None) is not None})
        out = {"fed": N65.rotor_values(float(np.mean(tq)), float(np.mean(th)), omega)}
        if extra is not None:
            out["axial"] = N65.rotor_values(float(np.mean(tq2)), float(np.mean(th2)), omega)
        if collect:
            out["strips"] = {k: np.mean([s[k] for s in strips], axis=0).tolist() for k in strips[0]}
        return out

    zeros = np.zeros_like(up0)
    rigid = evaluate(zeros, collect=True)
    stamp(f"rigid twin (nodal, rotor): {rigid['fed']}")
    v0 = evaluate(up0, collect=True)
    h0 = handoffs(up0)
    stamp(f"V0 replay of our mean field (nodal, rotor): {v0['fed']}")
    t65 = json.load(open(T65_TABLE))
    flex65, rigid65 = t65["values"]["flex"]["nodal"], t65["values"]["rigid"]["nodal"]
    d_v0, d65 = variant_deltas(v0["fed"], rigid["fed"]), variant_deltas(flex65, rigid65)
    gates = {"G-B3a replay closure": {"values_rel": {k: v0["fed"][k] / flex65[k] - 1.0 for k in ("power", "torque", "thrust")}, "limit_rel": GATE_REPLAY_REL,
                                      "D_pp": {k: d_v0[k] - d65[k] for k in d_v0}, "limit_pp": GATE_REPLAY_PP}}
    g = gates["G-B3a replay closure"]
    g["pass"] = bool(max(abs(v) for v in g["values_rel"].values()) <= GATE_REPLAY_REL and max(abs(v) for v in g["D_pp"].values()) <= GATE_REPLAY_PP)
    if a.follow:
        g["pass"] = None  # not applicable: T65's flexible values are the follow-OFF state; the coupled twin of this state is run (b)
    g_rig = {k: rigid["fed"][k] / rigid65[k] - 1.0 for k in ("power", "torque", "thrust")}
    gates["G-B3c rigid twin against T65"] = {"values_rel": g_rig, "limit_rel": GATE_RIGID_REL, "pass": bool(max(abs(v) for v in g_rig.values()) <= GATE_RIGID_REL)}
    stamp(f"gates: {json.dumps({k: v['pass'] for k, v in gates.items()})}")

    valid = np.abs(h0["omega_deg"]) > 0.0  # strips whose ring read exists (a strip with no ring keeps its reference twist: omega 0)
    # run 2 (README 3.4): the twist increment of strip k must sit at the height of the RING the participant reads for it, not at the strip's reference height: run 1 (job 11791395) delivered the fed twist
    # up to 0.052 deg from the target (G-B3b limit 0.01) because the table abscissa was the strip height; the gate limit is unchanged
    z_ring = np.array([float(xb[np.asarray(r, int), 2].mean()) if len(r) >= 3 else z_k[k] for k, r in enumerate(part._strip_ring_indices)])
    if not np.all(np.diff(z_ring[valid]) > 0):
        raise SystemExit("the ring heights of the strips with a ring read are not increasing")
    z_tw = np.concatenate([[0.0], z_ring[valid]])
    # run 3 (README 3.4): rotating a section about the reference axis moves its centroid (the offset is about 1 m) and, because the increment varies along the span, bends the centroid line whose slope the ring estimator removes
    # as bending rotation: run 2 still delivered up to 0.051 deg off target (G-B3b limit 0.01), the overshoot growing outboard where the increment steps.  The rotation is therefore applied about the centroid of each ring
    # (interpolated along the span), which the increment does not move.  The gate limit is unchanged.
    c_ring = np.array([(xb + ub0)[np.asarray(r, int), :2].mean(axis=0) if len(r) >= 3 else np.full(2, np.nan) for r in part._strip_ring_indices])
    ok_ring = np.isfinite(c_ring[:, 0])
    centroid_xy = np.column_stack([np.interp(z_node, z_ring[ok_ring], c_ring[ok_ring, 0]), np.interp(z_node, z_ring[ok_ring], c_ring[ok_ring, 1])])
    rel_tw = (xb + ub0)[:, :2] - centroid_xy
    # run 4 (README 3.4): runs 2 and 3 still delivered 4-9 % MORE twist than the increment outboard of 95 m (ratio 1.04-1.07, 1.00 inboard): the ring estimator reads the rotation in the TILTED section plane,
    # i.e. the rotation about the span axis divided by the cosine of the flap slope (the 1 / cos(slope) of T41).  The gain of the estimator at each strip is MEASURED with a probe rotation of 0.3 deg on every ring read and
    # the increment is divided by it; the target (the fed twist equals OpenFAST's RDzr at the strip) and the gate limit (0.01 deg) are unchanged.
    probe_deg = 0.3
    probe_tab = np.concatenate([[0.0], np.full(int(valid.sum()), probe_deg)])
    up_probe = (ub0 + rigid_increment(rel_tw, np.radians(interp_table(z_node, z_tw, probe_tab)), np.zeros((len(z_node), 3)))) @ rot.T
    h_probe = handoffs(up_probe)
    gain = np.ones(len(z_k))
    gain[valid] = (h_probe["omega_deg"][valid] - h0["omega_deg"][valid]) / probe_deg
    if not (np.all(gain[valid] > 0.5) and np.all(gain[valid] < 1.5)):
        raise SystemExit(f"estimator gain out of range: {gain[valid].min()} .. {gain[valid].max()}")
    stamp(f"ring-estimator gain per strip (probe {probe_deg} deg): min {gain[valid].min():.4f} max {gain[valid].max():.4f}")
    z_qp = np.asarray(of["sets"]["stored"]["flex"]["z_qp"], float)
    sets_out = {}
    for sname in a.sets:
        s = of["sets"][sname]
        post = s["shortening"]["posthoc_total_axis"]
        ax_of = np.asarray(post["profile"], float) if post["class"] == "carries" else np.asarray(interp_table(z_qp, pr["z"], pr["axial"]), float)  # null variant if OpenFAST does not carry it
        tab = {"flap": np.asarray(s["flex"]["bd"]["flap"], float) - interp_table(z_qp, pr["z"], pr["flap"]), "edge": np.asarray(s["flex"]["bd"]["edge"], float) - interp_table(z_qp, pr["z"], pr["edge"]),
               "axial": ax_of - interp_table(z_qp, pr["z"], pr["axial"])}
        om_of = np.interp(z_k, z_qp, np.asarray(s["flex"]["bd"]["rdzr_deg"], float))
        d_fed = np.where(valid, om_of - h0["omega_deg"], 0.0)  # deg, per strip: what the BEM receives becomes OpenFAST's RDzr
        d_om = d_fed / gain  # the rotation about the span axis that delivers it through the ring estimator (first pass)
        tab["twist_deg"] = d_om

        def build(which, d_om_use) -> np.ndarray:
            dfl = interp_table(z_node, z_qp, tab["flap"]) if "flap" in which else np.zeros(len(z_node))
            ded = interp_table(z_node, z_qp, tab["edge"]) if "edge" in which else np.zeros(len(z_node))
            dw = np.radians(interp_table(z_node, z_tw, np.concatenate([[0.0], d_om_use[valid]]))) if "twist" in which else np.zeros(len(z_node))
            inc = rigid_increment(rel_tw, dw, np.zeros((len(z_node), 3))) + rigid_increment(rel, np.zeros(len(z_node)), bd_to_mesh(dfl, ded, np.zeros(len(z_node))))
            return (ub0 + inc) @ rot.T

        def converge(which) -> tuple[np.ndarray, np.ndarray, list]:
            """Run 5 (README 3.4): run 4 left 0.0195 deg at the two outermost strips (0.6 m apart, increments of opposite sign); the rotation increments are corrected by the measured residual of the fed twist (hand-off only, no BEM
            evaluation) until it is below 0.004 deg or 6 passes.  The target and the 0.01 deg gate are unchanged."""
            d_use, hist = d_om.copy(), []
            for it in range(7):
                up = build(which, d_use)
                res = np.where(valid, om_of - handoffs(up)["omega_deg"], 0.0)
                hist.append(float(np.abs(res).max()))
                if hist[-1] <= 0.004 or it == 6:
                    return up, d_use, hist
                d_use = d_use + res / gain
            raise AssertionError("unreachable")

        dax = interp_table(z_node, z_qp, tab["axial"])
        extra = np.column_stack([np.zeros(len(z_node)), np.zeros(len(z_node)), dax]) @ rot.T  # the axial increment on the evaluation positions, mesh frame
        variants, conv_hist, ups = {}, {}, {}
        for vname, which in (("V1_twist", ("twist",)), ("V2_flap", ("flap",)), ("V3_edge", ("edge",)), ("V5_all3", ("twist", "flap", "edge"))):
            if "twist" in which:
                up, d_used, hist = converge(which)
                conv_hist[vname] = hist
            else:
                up = build(which, d_om)
            ups[vname] = up
            ev = evaluate(up, extra=extra)
            h = handoffs(up)
            variants[vname] = {"fed": ev["fed"], "axial": ev["axial"], "D_fed": variant_deltas(ev["fed"], rigid["fed"]), "D_axial": variant_deltas(ev["axial"], rigid["fed"]),
                               "handoff_change": {"omega_deg": (h["omega_deg"] - h0["omega_deg"]).tolist(), "prebend": None if h["prebend"] is None else (h["prebend"] - h0["prebend"]).tolist(),
                                                  "presweep": None if h["presweep"] is None else (h["presweep"] - h0["presweep"]).tolist(), "r_def": (h["r_def"] - h0["r_def"]).tolist()},
                               "omega_fed_deg": h["omega_deg"].tolist()}
            stamp(f"{sname} {vname}: D_fed {variants[vname]['D_fed']} D_axial {variants[vname]['D_axial']}")
        ev0 = evaluate(up0, extra=extra)
        variants["V0_ours"] = {"fed": v0["fed"], "axial": ev0["axial"], "D_fed": d_v0, "D_axial": variant_deltas(ev0["axial"], rigid["fed"])}
        variants["V4_axial_only"] = {"fed": ev0["axial"], "D_fed": variant_deltas(ev0["axial"], rigid["fed"])}
        # G-B3b: the hand-off changes equal the intended increments
        zk_tab = lambda t: interp_table(z_k, z_qp, t)  # noqa: E731
        gb = {"twist (V1)": gate_increment(np.asarray(variants["V1_twist"]["omega_fed_deg"])[valid], om_of[valid], GATE_TWIST_DEG),
              "twist (V5)": gate_increment(np.asarray(variants["V5_all3"]["omega_fed_deg"])[valid], om_of[valid], GATE_TWIST_DEG),
              "flap -> prebend (V2)": gate_increment(np.asarray(variants["V2_flap"]["handoff_change"]["prebend"]), zk_tab(tab["flap"]), GATE_PREBEND_M) if variants["V2_flap"]["handoff_change"]["prebend"] is not None else None,
              "edge -> presweep (V3, magnitude)": gate_increment(np.abs(np.asarray(variants["V3_edge"]["handoff_change"]["presweep"])), np.abs(zk_tab(tab["edge"])), GATE_PREBEND_M) if variants["V3_edge"]["handoff_change"]["presweep"] is not None else None}
        scan = {}
        for lam in a.lambdas:
            set_lambda(lam)
            e0, e5 = evaluate(up0, extra=extra), evaluate(ups["V5_all3"], extra=extra)
            scan[f"{lam:g}"] = {"V0": {"fed": e0["fed"], "axial": e0["axial"], "D_fed": variant_deltas(e0["fed"], rigid["fed"]), "D_axial": variant_deltas(e0["axial"], rigid["fed"])},
                                "V5": {"fed": e5["fed"], "axial": e5["axial"], "D_fed": variant_deltas(e5["fed"], rigid["fed"]), "D_axial": variant_deltas(e5["axial"], rigid["fed"])}}
            stamp(f"{sname} scan lambda {lam:g}: V0 D_axial {scan[f'{lam:g}']['V0']['D_axial']} V5 D_axial {scan[f'{lam:g}']['V5']['D_axial']}")
        if a.lambdas:
            set_lambda(0.0)
        sets_out[sname] = {"scan": scan, "variants": variants, "gates_B3b": gb, "increments": {"z_qp": z_qp.tolist(), "flap": tab["flap"].tolist(), "edge": tab["edge"].tolist(), "axial": tab["axial"].tolist(), "strip_z": z_k.tolist(), "twist_deg_per_strip": d_om.tolist(), "twist_fed_increment_deg_per_strip": d_fed.tolist(), "estimator_gain": gain.tolist()},
                           "axial_variant_is_null": bool(post["class"] != "carries"), "twist_convergence_max_residual_deg": conv_hist}
    return {"config": {"run": str(a.run), "follow": bool(a.follow), "src": proof, "azimuths_deg": azs.tolist(), "omega_rad_s": omega, "means": str(a.means), "note": "static replay of the mean field at every azimuth; nodal definition"},
            "gates": gates, "rigid": rigid, "V0": v0, "sets": sets_out, "ours_profile_tip": {"axial": float(pr["axial"][-1]), "flap": float(pr["flap"][-1]), "edge": float(pr["edge"][-1]), "z": float(pr["z"][-1])}}


# ------------------------------------------------------------------------------------------------------------
# report
# ------------------------------------------------------------------------------------------------------------
def _gate_line(name, g) -> str:
    return f"* {name}: {'n/a' if g['pass'] is None else 'PASS' if g['pass'] else 'FAIL'} ({', '.join(f'{k} {v}' for k, v in g.items() if k != 'pass')})"


def build_reading(doc: dict, of: dict, refs: dict) -> dict:
    """Per set: D1-D3 of each variant against the set's own reference, the share of the gap removed by the deformation (README 2.2) and the single-channel additivity."""
    out = {}
    for sname, sd in doc["sets"].items():
        v = sd["variants"]
        ref = {k: refs[k]["q0" if sname == "carrier_fo" else "stored"] for k in ("D1", "D2", "D3")}
        rows = {}
        for k in ("D1", "D2", "D3"):
            d0, d5 = v["V0_ours"]["D_fed"][k], v["V5_all3"]["D_axial"][k]
            singles = {"twist": v["V0_ours"]["D_fed"][k] - v["V1_twist"]["D_fed"][k], "flap": v["V0_ours"]["D_fed"][k] - v["V2_flap"]["D_fed"][k], "edge": v["V0_ours"]["D_fed"][k] - v["V3_edge"]["D_fed"][k],
                       "axial": v["V0_ours"]["D_fed"][k] - v["V4_axial_only"]["D_fed"][k]}
            try:
                f = SP.f_def(d0, d5, ref[k])
                cls = SP.f_def_class(f)
            except ValueError:
                f, cls = None, "no gap"
            rows[k] = {"ours": d0, "ref": ref[k], "V5_all": d5, "gap": d0 - ref[k], "residual_after_V5": d5 - ref[k], "f_def": f, "class": cls, "singles": singles, "additivity_residual": SP.additivity_residual(list(singles.values()), d0 - d5)}
        out[sname] = rows
    return out


def render(doc: dict, reading: dict) -> str:
    L = ["# L5 T68 B3: our BEM, projector and nodal definition as the instrument (run 11790528, N20, mean field of 54 / 56 / 58 / 60 s fixed at 24 azimuths)\n", "## Gates\n"]
    for k, g in doc["gates"].items():
        L.append(_gate_line(k, g))
    for sname, sd in doc["sets"].items():
        for k, g in sd["gates_B3b"].items():
            if g is not None:
                L.append(_gate_line(f"G-B3b {sname} {k}", g))
    L += ["", f"Rigid twin (nodal, rotor): {doc['rigid']['fed']}", f"V0 (our mean field): {doc['V0']['fed']}", ""]
    for sname, rows in reading.items():
        L += [f"## OpenFAST set `{sname}` (reference: {'q0' if sname == 'carrier_fo' else 'stored'}), D in pp of rigid\n", "| row | ours V0 | reference | gap | V1 twist | V2 flap | V3 edge | V4 axial | V5 all (twist+flap+edge+axial) | residual after V5 | f_def | class | additivity residual |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        sv = doc["sets"][sname]["variants"]
        for k, r in rows.items():
            f = "n/a" if r["f_def"] is None else f"{r['f_def']:+.3f}"
            L.append(f"| {k} | {r['ours']:+.4f} | {r['ref']:+.4f} | {r['gap']:+.4f} | {sv['V1_twist']['D_fed'][k]:+.4f} | {sv['V2_flap']['D_fed'][k]:+.4f} | {sv['V3_edge']['D_fed'][k]:+.4f} | {sv['V4_axial_only']['D_fed'][k]:+.4f} | "
                     f"{r['V5_all']:+.4f} | {r['residual_after_V5']:+.4f} | {f} | {r['class']} | {r['additivity_residual']:+.4f} |")
        L.append("")
        L.append(f"Axial variant is the null variant (OpenFAST does not carry the shortening): {doc['sets'][sname]['axial_variant_is_null']}\n")
    return "\n".join(L) + "\n"


def render_scan(doc: dict, refs: dict) -> tuple[str, dict]:
    """README 6.2 R-B1 / R-B2 / R-B3: D1, D2, D3 of V0 and V5 against the set's own reference at every lambda, the crossings and the one-scalar reading."""
    L = ["# L5 T68 item B: the partial follower (lambda: 0 = production, 1 = the T58 key) at fixed OpenFAST deformation and at our own field (README 6.2)\n"]
    out: dict = {}
    for sname, sd in doc["sets"].items():
        if not sd.get("scan"):
            continue
        ref = {k: refs[k]["q0" if sname == "carrier_fo" else "stored"] for k in ("D1", "D2", "D3")}
        lams = sorted(float(k) for k in sd["scan"])
        key = lambda lam: f"{lam:g}"  # noqa: E731
        out[sname] = {}
        L += [f"## set `{sname}` (reference: {'q0' if sname == 'carrier_fo' else 'stored'}: D1 {ref['D1']:+.4f}, D2 {ref['D2']:+.4f}, D3 {ref['D3']:+.4f})\n", "| variant | lambda | D1 | error D1 | D3 | error D3 | D1 colour | D3 colour |", "|---|---|---|---|---|---|---|---|"]
        for vname in ("V0", "V5"):
            which = "D_fed" if vname == "V0" else "D_axial"  # V0 = OUR field as it is; V5 = OpenFAST's deformation including its axial lever
            d1 = [sd["scan"][key(lam)][vname][which]["D1"] for lam in lams]
            d3 = [sd["scan"][key(lam)][vname][which]["D3"] for lam in lams]
            e1, e3 = scan_error(lams, d1, ref["D1"]), scan_error(lams, d3, ref["D3"])
            for lam, a1, a3, x1, x3 in zip(lams, d1, d3, e1, e3, strict=True):
                L.append(f"| {vname} | {lam:g} | {a1:+.4f} | {x1['error_pct']:+.2f} % | {a3:+.4f} | {x3['error_pct']:+.2f} % | {x1['verdict']} | {x3['verdict']} |")
            sc = one_scalar(lams, d1, ref["D1"], d3, ref["D3"])
            both = [lam for lam, x1, x3 in zip(lams, e1, e3, strict=True) if x1["verdict"] == "PASS" and x3["verdict"] == "PASS"]
            out[sname][vname] = {"D1": d1, "D3": d3, "lambdas": lams, "one_scalar": sc, "lambdas_with_D1_and_D3_inside_band": both}
            L.append(f"\n{vname}: lambda*(D1) {sc['lambda_D1']}, lambda*(D3) {sc['lambda_D3']}, one scalar {sc['one_scalar']}; scan points with D1 AND D3 inside the S5 band: {both}\n")
    return "\n".join(L) + "\n", out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="the participant job")
    r.add_argument("--run", type=Path, required=True)
    r.add_argument("--means", type=Path, default=REPO / "logs/l5_twoway/t64/long/means.npz")
    r.add_argument("--of", type=Path, default=REPO / "logs/l5_twoway/t68/of_sets.json")
    r.add_argument("--snap-src", required=True, help="the src directory of the run's own snapshot: aeroelast must be imported from under it (exit 5 otherwise)")
    r.add_argument("--follow", action="store_true", help="README 2.8: set bem.deformed_load_direction on the participant (post-hoc diagnostic)")
    r.add_argument("--lambdas", type=float, nargs="*", default=[], help="item B (README 6.2): the partial-follower scan of V0 and V5 at these lambdas in [0, 1] (0 = production)")
    r.add_argument("--sets", nargs="+", default=["stored", "carrier_fo"])
    r.add_argument("--out", type=Path, required=True)
    p = sub.add_parser("report", help="render the reading from the job's json (login node)")
    p.add_argument("--doc", type=Path, nargs="+", required=True, help="one json per job; the sets of the later ones are merged into the first")
    p.add_argument("--of", type=Path, default=REPO / "logs/l5_twoway/t68/of_sets.json")
    p.add_argument("--rebase", type=Path, default=REPO / "logs/l5_twoway/t64/long/rebase/table.json")
    p.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t68")
    q = sub.add_parser("scan", help="render the partial-follower scan (item B) from the job's json (login node)")
    q.add_argument("--doc", type=Path, nargs="+", required=True)
    q.add_argument("--rebase", type=Path, default=REPO / "logs/l5_twoway/t64/long/rebase/table.json")
    q.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t68")
    a = ap.parse_args(argv)
    if a.cmd == "scan":
        docs = [json.load(open(p)) for p in a.doc]
        doc = docs[0]
        for extra in docs[1:]:
            doc["sets"].update(extra["sets"])
        rows = {r["id"]: r for r in json.load(open(a.rebase))["rows"]}
        text, reading = render_scan(doc, {k: {"stored": rows[k]["stored"], "q0": rows[k]["q0"]} for k in ("D1", "D2", "D3")})
        a.out.mkdir(parents=True, exist_ok=True)
        (a.out / "follow_scan.md").write_text(text)
        (a.out / "follow_scan.json").write_text(json.dumps(reading))
        print(text)
        return 0
    if a.cmd == "run":
        stamp = _stamper()
        doc = run_job(a, stamp)
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc))
        stamp(f"wrote {a.out}")
        return 0
    docs = [json.load(open(p)) for p in a.doc]
    doc = docs[0]
    for extra in docs[1:]:
        doc["sets"].update(extra["sets"])
    of = json.load(open(a.of))
    rows = {r["id"]: r for r in json.load(open(a.rebase))["rows"]}
    refs = {k: {"stored": rows[k]["stored"], "q0": rows[k]["q0"]} for k in ("D1", "D2", "D3")}
    reading = build_reading(doc, of, refs)
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "instrument_reading.json").write_text(json.dumps(reading))
    (a.out / "instrument.md").write_text(render(doc, reading))
    print(render(doc, reading))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
