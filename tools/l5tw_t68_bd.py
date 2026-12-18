"""L5 T68 item A (README logs/l5_twoway/t68/README.md 6.1): BeamDyn static (linear, nonlinear) and our shell twin under the SAME loads, and the axial tip displacement.

    # BeamDyn: T53's recipe on the mean field of run 11790528 (field t64) and on the T51 field (gate G-A2), a job (scripts/slurm/l5_t68_bd.sbatch)
    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python -u tools/l5tw_t68_bd.py run --work $SCRATCH/l5_twoway/t68/bd --out logs/l5_twoway/t68/bd_t64.json
    # the reading (login node): terms, gates, axial analysis
    PYTHONPATH=$SCRATCH/tmp/l5_t64/snap60/src:$PWD scripts/aeroenv.sh python tools/l5tw_t68_bd.py read --bd logs/l5_twoway/t68/bd_t64.json --twin logs/l5_twoway/t68/shell_twin --out logs/l5_twoway/t68

``run`` registers the new field in ``l5tw_t53_bd.MEANS`` and keeps the axial translation beside flap / edge / rdzr / tangent (T53 kept only the first four); everything else is T53's own code, unchanged.  The pure helpers are tested in
``tools/tests/test_l5tw_t68_bd.py``; thresholds are the pre-set ones of README 6.1.  Measurement only; nothing under ``src/`` is touched.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t68_span as SP  # noqa: E402

GATE_A1_REL_L2 = 1e-4
GATE_A2_REL = 1e-6
GATE_A3_FORCE_REL, GATE_A3_MOMENT_REL = 1e-9, 5e-3
LEVER_CONFIRMED, LEVER_REFUTED = 0.25, 0.25
STRETCH_SHARE = 0.5
BD_AXIAL_ZERO_M, SHELL_OUTWARD_M = 0.1, 0.5
STATIONS = (0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
FIELD_T64 = REPO / "logs/l5_twoway/t64/long/means.npz"


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
def gap_terms(shell: float, bd_lin: float, bd_nl: float, of: float) -> dict:
    """``shell - OF = (shell - BDlin) + (BDlin - BDnl) + (BDnl - OF)``: linear stiffness difference, the geometric nonlinearity the linear shell lacks, and OpenFAST's own loads + closure."""
    return {"gap": shell - of, "linear stiffness (shell - BDlin)": shell - bd_lin, "nonlinearity (BDlin - BDnl)": bd_lin - bd_nl, "loads + closure (BDnl - OF)": bd_nl - of}


def station_gate(new: dict, stored: dict, keys, tol: float) -> dict:
    """G-A2: the station values of ``new`` equal the stored ones to a relative ``tol`` for every key of every station."""
    worst = 0.0
    for st, vals in stored.items():
        for k in keys:
            ref = float(vals[k])
            worst = max(worst, abs(float(new[st][k]) - ref) / max(abs(ref), 1e-300))
    return {"max_rel": worst, "limit": tol, "pass": bool(worst <= tol)}


def load_identity(force_rows, force_field, moment_rows: float, moment_field: float) -> dict:
    """G-A3 as stored in ``bd_t64.json``: the resultant force of the per-strip resultants ``bin_rows`` builds (``f_all`` / ``m_all``, MESH frame, BEFORE ``MESH_TO_BD``) equals that of the blade-frame nodal field (1e-9 relative) and the root moments
    agree to 5e-3.  It proves the strip binning (and the moment transfer to the reference axis) loses nothing.  It does NOT see the cone rotation or the ``MESH_TO_BD`` map: both operands are formed with the same ``to_blade_frame_*``
    and neither is the row array BeamDyn reads (``rows[:, 1:7]``): that is :func:`rows_identity` (G-A3b)."""
    fr, ff = np.asarray(force_rows, float), np.asarray(force_field, float)
    f_rel = float(np.linalg.norm(fr - ff) / np.linalg.norm(ff))
    m_rel = abs(moment_rows / moment_field - 1.0)
    return {"force_rel": f_rel, "moment_rel": float(m_rel), "limits": [GATE_A3_FORCE_REL, GATE_A3_MOMENT_REL], "pass": bool(f_rel <= GATE_A3_FORCE_REL and m_rel <= GATE_A3_MOMENT_REL)}


def _cone_to_blade(v, precone_deg: float, center=None) -> np.ndarray:
    """Rotor-frame rows as blade-frame components of a blade coned by ``precone_deg`` (deck sign, negative = upwind): ``center + R_x(-precone)^T (v - center)`` written out, independent of ``cone_rotation`` and ``to_blade_frame_*``."""
    a = np.radians(-float(precone_deg))
    ca, sa = np.cos(a), np.sin(a)
    c = np.zeros(3) if center is None else np.asarray(center, float)
    d = np.asarray(v, float) - c
    return np.column_stack([d[:, 0], ca * d[:, 1] + sa * d[:, 2], -sa * d[:, 1] + ca * d[:, 2]]) + c


def _mesh_to_bd(v) -> np.ndarray:
    """Mesh (x, y, z) -> BeamDyn blade frame (y, -x, z), written out (``twist_p1.MESH_TO_BD``)."""
    v = np.asarray(v, float)
    return np.column_stack([v[:, 1], -v[:, 0], v[:, 2]])


def rows_identity(rows, z_rows, kp_bd, x_rotor, f_rotor, precone_deg: float, hub_radius: float) -> dict:
    """G-A3b: the rows BeamDyn is handed (``bin_rows`` output ``[eta, F_bd, M_bd]``, columns 1:4 and 4:7, BD frame; ``z_rows`` the strip heights, ``kp_bd`` the BeamDyn key points) against a blade-frame resultant formed independently
    from the ROTOR-frame field ``x_rotor`` / ``f_rotor``: explicit cone rotation by ``precone_deg`` about ``(0, 0, -hub_radius)`` and the explicit map (x, y, z) -> (y, -x, z).  Force: ``sum rows[:, 1:4]`` against ``sum f_bd``
    (relative L2 of the difference, limit 1e-9); moment about the root reference point ``kp_bd`` at z = 0: ``sum (rows[:, 4:7] + (r0_i - root) x rows[:, 1:4])`` against ``sum (x_bd - root) x f_bd`` (relative L2, limit 5e-3,
    the G-A3 limits).  A wrong cone sign or an axis swap in the map changes ``rows`` and not the independent side, so it fails here while the stored G-A3 (mesh-frame ``f_all`` against ``fb``) passes."""
    rows, z_rows, kp = np.asarray(rows, float), np.asarray(z_rows, float), np.asarray(kp_bd, float)
    r_of = lambda z: np.column_stack([np.interp(z, kp[:, 2], kp[:, a]) for a in range(3)])  # noqa: E731
    root = r_of(np.array([0.0]))[0]
    f_rows = rows[:, 1:4].sum(0)
    m_rows = (rows[:, 4:7] + np.cross(r_of(z_rows) - root, rows[:, 1:4])).sum(0)
    f_bd = _mesh_to_bd(_cone_to_blade(f_rotor, precone_deg))
    x_bd = _mesh_to_bd(_cone_to_blade(x_rotor, precone_deg, (0.0, 0.0, -float(hub_radius))))
    f_ind, m_ind = f_bd.sum(0), np.cross(x_bd - root, f_bd).sum(0)
    f_rel = float(np.linalg.norm(f_rows - f_ind) / np.linalg.norm(f_ind))
    m_rel = float(np.linalg.norm(m_rows - m_ind) / np.linalg.norm(m_ind))
    return {"force_rel": f_rel, "moment_rel": m_rel, "limits": [GATE_A3_FORCE_REL, GATE_A3_MOMENT_REL], "pass": bool(f_rel <= GATE_A3_FORCE_REL and m_rel <= GATE_A3_MOMENT_REL),
            "force_rows_BD_N": f_rows.tolist(), "force_independent_BD_N": f_ind.tolist(), "moment_rows_BD_Nm": m_rows.tolist(), "moment_independent_BD_Nm": m_ind.tolist(), "n_rows": int(len(rows))}


def lever_prediction(theta: float, y_ref: float, y_cen: float) -> float:
    """R-ax2: axial displacement of a point at flap offset ``y_ref - y_cen`` from the section centroid when the section rotates by the flap slope ``theta``: ``-theta (y_ref - y_cen)``."""
    return -theta * (y_ref - y_cen)


def lever_class(extra: float, predicted: float) -> str:
    """CONFIRMED iff the lever prediction is within +-25 % of the axial displacement to explain, REFUTED iff it carries < 25 % of it, else PARTIAL."""
    ratio = predicted / extra
    if abs(ratio - 1.0) <= LEVER_CONFIRMED + 1e-12:
        return "CONFIRMED"
    if ratio < LEVER_REFUTED:
        return "REFUTED"
    return "PARTIAL"


def stretch_explains(stretch: float, total: float) -> bool:
    """R-ax1: the centrifugal stretch explains the outward tip iff it is >= 50 % of it."""
    return bool(stretch >= STRETCH_SHARE * total - 1e-12)


def operator_sequence(k_only: float, k_kg: float, k_ksp: float, k_eff: float) -> dict:
    """R-ax3: the share of the K_eff tip axial that each operator already carries; K only >= 50 % puts the term in the linear stiffness / kinematics, else in the prestress."""
    out = {"K only": k_only / k_eff, "K + K_G": k_kg / k_eff, "K + K_SP": k_ksp / k_eff}
    out["term"] = "linear stiffness / kinematics (K only carries >= 50 %)" if out["K only"] >= STRETCH_SHARE else "prestress (K only carries < 50 %)"
    return out


def prebend_axial(z, alpha, flap) -> np.ndarray:
    """H-preb (README 6.3): first-order axial displacement of an inextensible pre-bent axis, ``u_z(z) = - integral_0^z alpha w' dz`` (``alpha`` the reference slope, ``w`` the flap displacement)."""
    z, alpha, flap = (np.asarray(v, float) for v in (z, alpha, flap))
    integrand = -alpha * np.gradient(flap, z)
    return np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(z))])


def stretch_term(centrifugal_axial: float, centrifugal_prebend: float) -> float:
    """The true axial elongation of the centrifugal load: its tip axial minus the prebend coupling of its own flap (README 11).  A field that carries the centrifugal load has that flap in its profile, so
    ``prebend_axial`` on it already holds ``centrifugal_prebend``; adding the whole ``centrifugal_axial`` counted it twice (L180 c)."""
    return centrifugal_axial - centrifugal_prebend


def prebend_readings(stats: dict) -> dict:
    """H-preb (README 6.3) per field: prediction = prebend integral on the field's flap profile + the stretch term of the loads the field carries.  The twin carries the centrifugal load: it gets :func:`stretch_term`.  The aero-alone
    operator fields (T36 ``a`` = ``s`` - ``f``) carry none: their stretch term is 0.  ``prediction_with_stretch_L180`` is the value of L180 (prebend + the WHOLE centrifugal tip axial for every non-centrifugal field), kept for the record."""
    cent = stats[CENTRIFUGAL_KEY]
    stretch = stretch_term(cent["reference_point_axial"], cent["prebend_term_tip"])
    out = {}
    for name, v in stats.items():
        pb, tot = v["prebend_term_tip"], v["reference_point_axial"]
        if name == CENTRIFUGAL_KEY:
            applied, pred, pred_l180 = None, pb, pb
        else:
            applied = stretch if name == TWIN_KEY else 0.0
            pred, pred_l180 = pb + applied, pb + cent["reference_point_axial"]
        out[name] = {"prebend_term": pb, "second_order_term_if_it_were_nonlinear": v["second_order_term_tip"], "stretch_term": applied, "prediction_with_stretch": pred, "prediction_with_stretch_L180": pred_l180,
                     "tip_axial": tot, "class": None if name == CENTRIFUGAL_KEY else lever_class(tot, pred), "ratio": None if name == CENTRIFUGAL_KEY else pred / tot,
                     "class_L180": None if name == CENTRIFUGAL_KEY else lever_class(tot, pred_l180), "ratio_L180": None if name == CENTRIFUGAL_KEY else pred_l180 / tot}
    return out


def stretch_decomposition(stats: dict) -> dict:
    """The named terms of the centrifugal tip axial and R-ax1 / R-ax2 re-read with the true stretch term (the pre-set R-ax1 / R-ax2 of :func:`axial_analysis`, which use the whole centrifugal tip axial, are left as they were)."""
    cent, twin = stats[CENTRIFUGAL_KEY], stats[TWIN_KEY]
    stretch = stretch_term(cent["reference_point_axial"], cent["prebend_term_tip"])
    extra = twin["reference_point_axial"] - stretch
    return {"stretch_term": {"centrifugal_tip_axial": cent["reference_point_axial"], "prebend_coupling_of_centrifugal_flap": cent["prebend_term_tip"], "stretch_term": stretch, "counted_twice_in_L180": cent["prebend_term_tip"]},
            "R_ax1_with_stretch_term": {"share_of_twin_tip": stretch / twin["reference_point_axial"], "explains": stretch_explains(stretch, twin["reference_point_axial"])},
            "R_ax2_with_stretch_term": {"extra_to_explain": extra, "lever_prediction": twin["lever_prediction"], "ratio": twin["lever_prediction"] / extra, "class": lever_class(extra, twin["lever_prediction"])}}


def bd_axial_reading(bd_lin_minus_base: float, twin_ref_point: float) -> bool:
    """R-ax4: BeamDyn's linear axial tip is within 0.1 m of zero while the twin's reference point is outward by more than 0.5 m."""
    return bool(abs(bd_lin_minus_base) <= BD_AXIAL_ZERO_M and twin_ref_point > SHELL_OUTWARD_M)


def slab_axial_stats(X, U, r0) -> dict:
    """One slab: axial displacement of the reference point ``r0`` (rigid-slab fit, ``l5tw_t5d_core.rigid_slab_fit``), the equal-weight mean axial displacement of its nodes and their mean flap coordinate."""
    import l5tw_t5d_core as C

    X, U, r0 = np.asarray(X, float), np.asarray(U, float), np.asarray(r0, float)
    t, _w = C.rigid_slab_fit(X, U, r0)
    return {"reference_point_axial": float(t[2]), "centroid_axial": float(U[:, 2].mean()), "y_cen": float(X[:, 1].mean()), "y_ref": float(r0[1])}


# ------------------------------------------------------------------------------------------------------------
# command: run (BeamDyn, a job)
# ------------------------------------------------------------------------------------------------------------
def load_identity_of_field(B, h, field: str) -> dict:
    """G-A3 on a field (the stored definition, see :func:`load_identity`): the mesh-frame strip resultants ``bin_rows`` returns against the nodal field rotated into the blade frame, force and moment about the root reference point."""
    import l5tw_t5d_core as C5D

    mz = np.load(B.MEANS[field])
    xb = C5D.to_blade_frame_points(mz["X"], B.PRECONE, (0.0, 0.0, -B.HUB))
    fb = C5D.to_blade_frame_vectors(mz["F"], B.PRECONE)
    _rows, f_all, m_all, z_all = h["bp"].bin_rows(xb, fb, h["kp_bd"])
    r_root = h["bp"].ref_axis_mesh(h["kp_bd"], 0.0)[0]
    m_field = np.cross(xb - r_root, fb).sum(0)
    r0 = np.array([h["bp"].ref_axis_mesh(h["kp_bd"], z)[0] for z in z_all])
    m_rows = (m_all + np.cross(r0 - r_root, f_all)).sum(0)
    out = load_identity(f_all.sum(0), fb.sum(0), float(np.linalg.norm(m_rows)), float(np.linalg.norm(m_field)))
    out.update({"force_field_N": fb.sum(0).tolist(), "moment_field_Nm": m_field.tolist(), "moment_rows_Nm": m_rows.tolist(), "n_rows": int(len(z_all))})
    return out


def rows_identity_of_field(B, bp, kp_bd, field: str) -> dict:
    """G-A3b on a field: the rows ``bin_rows`` returns for the harness' blade-frame field (``B.PRECONE`` / ``B.HUB`` of T53, as :func:`load_identity_of_field`) against the independent resultant formed with this module's own cone
    (``SP.PRECONE_DEG``) and hub radius (``SP.R_HUB``) from the rotor-frame field in the file."""
    import l5tw_t5d_core as C5D

    mz = np.load(B.MEANS[field])
    xb = C5D.to_blade_frame_points(mz["X"], B.PRECONE, (0.0, 0.0, -B.HUB))
    fb = C5D.to_blade_frame_vectors(mz["F"], B.PRECONE)
    rows, _f, _m, z_all = bp.bin_rows(xb, fb, kp_bd)
    return rows_identity(rows, z_all, kp_bd, mz["X"], mz["F"], SP.PRECONE_DEG, SP.R_HUB)


def cmd_run(a) -> int:
    import l5tw_t53_bd as B

    B.MEANS["t64"] = FIELD_T64
    base_angles = B.angles
    captured: list[dict] = []

    def angles_with_axial(run: dict) -> dict:
        d = base_angles(run)
        d["axial"] = run["td"][:, 2]
        captured.append({k: np.asarray(v).tolist() for k, v in d.items()})  # the first call is the centrifugal base (T53 calls ``angles(base_run)`` first)
        return d

    B.angles = angles_with_axial
    rc = B.main(["--work", str(a.work), "--out", str(a.out), "--fields", "t64", "t51", "--detail", "t64", "--cases", "main"])
    if rc:
        return rc
    h = B.harness()
    doc = json.load(open(a.out))
    doc["base_profile"] = captured[0]
    doc["gate_A3_load_identity"] = {f: load_identity_of_field(B, h, f) for f in ("t64", "t51")}
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print("G-A3:", {f: (v["force_rel"], v["moment_rel"], v["pass"]) for f, v in doc["gate_A3_load_identity"].items()}, flush=True)
    return 0


# ------------------------------------------------------------------------------------------------------------
# command: read (login node)
# ------------------------------------------------------------------------------------------------------------
TWIN_KEY = "twin (K_eff, run 11790528 loads)"  # total load: centrifugal + aero (T56: the ``o`` field includes the centrifugal load)
CENTRIFUGAL_KEY = "centrifugal alone (T36 f)"
OPERATOR_FIELDS = {
    CENTRIFUGAL_KEY: REPO / "logs/l5_twoway/t36/var_n20f.npz",
    "K only, aero alone (T36 k)": REPO / "logs/l5_twoway/t36/var_n20k.npz",
    "K + K_G, aero alone (T39 g)": REPO / "logs/l5_twoway/t39/var_n20g.npz",
    "K + K_SP, aero alone (T39 r)": REPO / "logs/l5_twoway/t39/var_n20r.npz",
    "K_eff, aero alone (T36 a)": REPO / "logs/l5_twoway/t36/var_n20a.npz",
}


def tip_slab_stats(path: Path, kp, slab_width: float = 0.5) -> dict:
    """Axial reading of one shell field at its last slab: the reference point, the node mean, the offsets and the flap slope over the last 6 m (straight blade frame, ``l5tw_t5d_defs.ours_profiles`` slabs)."""
    import l5tw_t5d_core as C
    import l5tw_t5d_defs as D
    import l5tw_t5f_core as F

    mz = np.load(path)
    X, U = mz["X"], mz["U"]
    sup = np.linalg.norm(U, axis=1) > 0.0
    xb, ub = F.blade_frame_fields(X[sup], U[sup], SP.PRECONE_DEG)
    pr = D.ours_profiles(xb, ub, kp)
    groups = C.slab_groups(xb[:, 2], slab_width, 24)
    z_last, idx = groups[-1]
    r0 = np.array([*D.ref_axis_mesh_xy(kp, z_last)[0], z_last])
    st = slab_axial_stats(xb[idx], ub[idx], r0)
    m = pr["z"] >= pr["z"][-1] - 6.0
    theta = float(np.polyfit(pr["z"][m], pr["flap"][m], 1)[0])
    alpha = np.gradient(np.interp(pr["z"], kp[:, 2], kp[:, 0]), pr["z"])
    st.update({"z_last": float(z_last), "n_nodes": int(len(idx)), "theta_tip": theta, "flap_tip": float(pr["flap"][-1]), "axial_profile_last": float(pr["axial"][-1]),
               "prebend_term_tip": float(prebend_axial(pr["z"], alpha, pr["flap"])[-1]), "second_order_term_tip": float(SP.shortening_estimate(pr["z"], pr["flap"], np.zeros_like(pr["flap"]))[-1])})
    st["lever_prediction"] = lever_prediction(theta, st["y_ref"], st["y_cen"])
    return st


def axial_analysis(twin_path: Path, kp, bd: dict | None, of: dict | None = None) -> dict:
    """README 6.1 R-ax1 .. R-ax4 on the twin field, the five operator fields and (if given) BeamDyn's axial tip."""
    fields = {TWIN_KEY: twin_path, **OPERATOR_FIELDS}
    stats = {k: tip_slab_stats(p, kp) for k, p in fields.items()}
    twin = stats[TWIN_KEY]
    stretch = stats["centrifugal alone (T36 f)"]["reference_point_axial"]
    extra = twin["reference_point_axial"] - stretch
    out = {"fields": stats, "stretch_tip": stretch, "twin_tip": twin["reference_point_axial"],
           "R_ax1_stretch_explains": stretch_explains(stretch, twin["reference_point_axial"]),
           "R_ax2": {"extra_to_explain": extra, "lever_prediction": twin["lever_prediction"], "class": lever_class(extra, twin["lever_prediction"]), "ratio": twin["lever_prediction"] / extra,
                     "centroid_axial_twin": twin["centroid_axial"], "centroid_minus_stretch": twin["centroid_axial"] - stats["centrifugal alone (T36 f)"]["centroid_axial"],
                     "centroid_read_says_point_not_section": bool(abs(twin["centroid_axial"] - stats["centrifugal alone (T36 f)"]["centroid_axial"]) <= BD_AXIAL_ZERO_M and twin["reference_point_axial"] > SHELL_OUTWARD_M)}}
    out["R_ax5_prebend"] = prebend_readings(stats)
    out.update(stretch_decomposition(stats))
    k_eff = stats["K_eff, aero alone (T36 a)"]["reference_point_axial"]
    out["R_ax3"] = operator_sequence(stats["K only, aero alone (T36 k)"]["reference_point_axial"], stats["K + K_G, aero alone (T39 g)"]["reference_point_axial"], stats["K + K_SP, aero alone (T39 r)"]["reference_point_axial"], k_eff)
    if of is not None:
        z, kp_a = np.asarray(of["z_qp"], float), np.asarray(kp)
        alpha = np.gradient(np.interp(z, kp_a[:, 2], kp_a[:, 0]), z)
        d_tdz = of["dTDz"]
        pb = float(prebend_axial(z, alpha, np.asarray(of["flap"], float))[-1])
        s2 = float(SP.shortening_estimate(z, np.asarray(of["flap"], float), np.zeros_like(z))[-1])
        out["OpenFAST_carrier_fo"] = {"dTDz_flex_minus_rigid": d_tdz, "prebend_term": pb, "second_order_term": s2, "sum": pb + s2, "linear_part_implied": d_tdz - s2, "class_of_prebend_term_for_linear_part": lever_class(d_tdz - s2, pb)}
    if bd is not None:
        out["R_ax4"] = {"bd_lin_minus_base": bd["lin_minus_base"], "bd_nl_minus_base": bd["nl_minus_base"], "reading": bd_axial_reading(bd["lin_minus_base"], twin["reference_point_axial"])}
    return out


def render_read(doc: dict) -> str:
    L = ["# L5 T68 item A: shell twin, BeamDyn linear and nonlinear under the SAME loads (run 11790528, N20), against OpenFAST carrier_fo\n", "## Gates\n"]
    for k, g in doc["gates"].items():
        L.append(f"* {k}: {'PASS' if g['pass'] else 'FAIL'} ({', '.join(f'{a} {b}' for a, b in g.items() if a not in ('pass', 'nl', 'lin'))})")
    for q, unit in (("flap", "m"), ("edge", "m"), ("twist", "deg")):
        t = doc["tables"][q]
        L += ["", f"## {q} ({unit}) at r/R (hub datum)\n", "| series | " + " | ".join(str(x) for x in t["stations"]) + " |", "|---|" + "---|" * len(t["stations"])]
        for k, v in t.items():
            if k != "stations" and k != "BD tangent":
                L.append(f"| {k} | " + " | ".join(f"{x:+.3f}" for x in v) + " |")
    L += ["", "## Three-term split of the gap, shell - OpenFAST (README 6.1)\n", "| row | gap | terms | best term (share) | class by the rule | terms >= 0.8 | overshoot / cancellation (flag; the class is the pre-set rule's) |", "|---|---|---|---|---|---|---|"]
    for k, r in doc["rows"].items():
        L.append(f"| {k} | {r['terms']['gap']:+.4f} | " + "; ".join(f"{a} {b:+.4f}" for a, b in r["terms"].items() if a != "gap") + f" | {r['term']} ({r['share']:+.2f}) | {r['class']} | {', '.join(r['terms_carrying_80pct']) or 'none'} | " + (f"OVERSHOOT: {r['overshoot_reason']}" if r.get("overshoot") else "-") + " |")
    ax = doc["axial"]
    L += ["", "## Axial tip displacement\n", f"twin {ax['twin_tip']:+.4f} m, centrifugal alone {ax['stretch_tip']:+.4f} m; BeamDyn tip axial minus its centrifugal base: linear {doc['bd_tip']['lin_minus_base']:+.4f} m, nonlinear {doc['bd_tip']['nl_minus_base']:+.4f} m (base {doc['bd_tip']['base_tip']:+.4f} m)", "", "```", json.dumps({k: v for k, v in ax.items() if k != "fields"}, indent=1, default=float), "```"]
    return "\n".join(L) + "\n"


def cmd_read(a) -> int:
    """README 6.1: gates G-A1 .. G-A3, the spanwise profiles of the shell twin, BeamDyn linear and nonlinear and OpenFAST, the three-term gap of F1 / E1 / W1-W3, and the axial reading with BeamDyn."""
    SP.import_proof("aeroelast", os.environ["T68_SNAP_SRC"])  # FIRST: the tools below edit sys.path
    import l5tw_t33_twist_diag as T33
    import l5tw_t53_reads as C53
    import l5tw_t5d_core as C
    import l5tw_t5d_defs as D
    import l5tw_t5f_core as F

    bd, twin_json = json.load(open(a.bd)), json.load(open(a.twin_dir / "twin_n20.json"))
    of = json.load(open(a.of))["sets"]
    ofq = of["carrier_fo"]["flex"]
    kp = np.asarray(of["stored"]["flex"]["kp"])
    stored53 = json.load(open(REPO / "logs/l5_twoway/t53/bd.json"))
    gates = {"G-A1 shell twin closure (rel L2 of U)": {"value": twin_json["gate_displacement"]["rel_L2_U_vs_run_mean"], "limit": GATE_A1_REL_L2,
                                                      "pass": bool(twin_json["gate_displacement"]["rel_L2_U_vs_run_mean"] <= GATE_A1_REL_L2)}}
    ga2 = {}
    for kind in ("nl", "lin"):
        ga2[kind] = station_gate(bd["cases"][f"t51_all_{kind}"]["stations"], stored53["cases"][f"t51_all_{kind}"]["stations"], ("rdzr", "tangent", "flap", "edge"), GATE_A2_REL)
    gates["G-A2 BeamDyn pipeline reproduces T53's t51 stations"] = {"nl": ga2["nl"], "lin": ga2["lin"], "pass": bool(ga2["nl"]["pass"] and ga2["lin"]["pass"])}
    ga3 = bd["gate_A3_load_identity"]["t64"]
    gates["G-A3 load identity (t64 rows against the nodal field)"] = ga3
    import l5_oneway_bd_parity as bp
    import l5tw_t53_bd as B53

    B53.MEANS["t64"] = FIELD_T64
    gates["G-A3b rows handed to BeamDyn against an independent blade-frame resultant (t64, recomputed from the field)"] = rows_identity_of_field(B53, bp, kp[:, :3], "t64")
    gates_ok = all(g["pass"] for g in gates.values())
    # shell twin profiles (straight blade frame, rigid slabs) and the reads
    twin = np.load(a.twin_dir / "var_n20o.npz")
    sup = np.linalg.norm(twin["U"], axis=1) > 0.0
    xb, ub = F.blade_frame_fields(twin["X"][sup], twin["U"][sup], SP.PRECONE_DEG)
    pr = D.ours_profiles(xb, ub, kp)
    T33.FIELDS["t68twin"] = ("n20", a.twin_dir / "var_n20o.npz")
    C53.FIELD_TAGS["t68twin"] = "t68twin"
    reads = C53.build("t68twin")
    ref_r = np.asarray(reads["ref_r"], float)
    z_bd = np.asarray(bd["z"], float)
    prof = {k: {q: np.asarray(v, float) for q, v in bd["cases"][f"t64_all_{k}"]["profile"].items()} for k in ("lin", "nl")}
    st_z = np.asarray(STATIONS) * SP.R_ROTOR - SP.R_HUB
    at = lambda zz, vv, zq: np.interp(zq, zz, vv)  # noqa: E731
    tab = {}
    for q, shell_p, bd_q, of_q in (("flap", pr["flap"], "flap", ofq["bd"]["flap"]), ("edge", pr["edge"], "edge", ofq["bd"]["edge"]), ("twist", pr["rot_deg"], "rdzr", ofq["bd"]["rdzr_deg"])):
        tab[q] = {"stations": list(STATIONS), "shell": at(pr["z"], shell_p, st_z).tolist(), "BDlin": at(z_bd, prof["lin"][bd_q], st_z).tolist(), "BDnl": at(z_bd, prof["nl"][bd_q], st_z).tolist(), "OpenFAST": at(np.asarray(ofq["z_qp"]), of_q, st_z).tolist()}
    tab["twist"]["shell production ring"] = [float(np.interp(s * SP.R_ROTOR, ref_r, np.nan_to_num(np.asarray(reads["strips"]["skin_arc"], float)))) for s in STATIONS]
    tab["twist"]["shell box_skin"] = [float(np.interp(s * SP.R_ROTOR, ref_r[np.isfinite(np.asarray(reads["strips"]["skin_between_arc"], float))], np.asarray(reads["strips"]["skin_between_arc"], float)[np.isfinite(np.asarray(reads["strips"]["skin_between_arc"], float))])) for s in STATIONS]
    tab["twist"]["BD tangent"] = at(z_bd, prof["lin"]["tangent"], st_z).tolist(), at(z_bd, prof["nl"]["tangent"], st_z).tolist()
    tip = {"flap": (float(C.extrapolate_to(pr["z"], pr["flap"], 117.0)), prof["lin"]["flap"][-1], prof["nl"]["flap"][-1], ofq["bd"]["flap"][-1]),
           "edge": (float(C.extrapolate_to(pr["z"], pr["edge"], 117.0)), prof["lin"]["edge"][-1], prof["nl"]["edge"][-1], ofq["bd"]["edge"][-1])}
    rows = {}
    for q, (sh, bl, bn, o) in tip.items():
        t = gap_terms(sh, bl, bn, o)
        v = SP.row_verdict({k: x for k, x in t.items() if k != "gap"}, t["gap"], gates_ok)
        rows[f"tip {q}"] = {"values": {"shell": sh, "BDlin": bl, "BDnl": bn, "OpenFAST": o}, "terms": t, "relative_to_OF_pct": {k: 100.0 * x / o for k, x in t.items()}, **v}
    for x in (0.6, 0.8, 0.95):
        i = STATIONS.index(x)
        sh, bl, bn, o, ring = tab["twist"]["shell"][i], tab["twist"]["BDlin"][i], tab["twist"]["BDnl"][i], tab["twist"]["OpenFAST"][i], tab["twist"]["shell production ring"][i]
        t = gap_terms(sh, bl, bn, o)
        v = SP.row_verdict({k: y for k, y in t.items() if k != "gap"}, t["gap"], gates_ok)
        rows[f"twist {x} R (rigid-slab read)"] = {"values": {"shell": sh, "BDlin": bl, "BDnl": bn, "OpenFAST": o}, "terms": t, **v}
        t2 = gap_terms(sh, bl, bn, o)
        t2 = {"gap": ring - o, "read definition (ring - slab)": ring - sh, **{k: y for k, y in t2.items() if k != "gap"}}
        v2 = SP.row_verdict({k: y for k, y in t2.items() if k != "gap"}, t2["gap"], gates_ok)
        rows[f"twist {x} R (production ring read)"] = {"values": {"shell ring": ring, "shell slab": sh, "BDlin": bl, "BDnl": bn, "OpenFAST": o}, "terms": t2, **v2}
    for x in (0.6, 0.8, 0.95):  # POST HOC row (the box_skin read is within 0.04 deg of BeamDyn linear at 0.95 R: the closure is shown, not chosen)
        i = STATIONS.index(x)
        box, bl, bn, o = tab["twist"]["shell box_skin"][i], tab["twist"]["BDlin"][i], tab["twist"]["BDnl"][i], tab["twist"]["OpenFAST"][i]
        t3 = {"gap": box - o, "linear stiffness (box_skin read - BDlin)": box - bl, "nonlinearity (BDlin - BDnl)": bl - bn, "loads + closure (BDnl - OF)": bn - o}
        v3 = SP.row_verdict({k: y for k, y in t3.items() if k != "gap"}, t3["gap"], gates_ok)
        rows[f"twist {x} R (box_skin read, POST HOC)"] = {"values": {"shell box_skin": box, "BDlin": bl, "BDnl": bn, "OpenFAST": o}, "terms": t3, **v3}
    kind_bd = {"lin_minus_base": prof["lin"]["axial"][-1] - bd["base_profile"]["axial"][-1], "nl_minus_base": prof["nl"]["axial"][-1] - bd["base_profile"]["axial"][-1], "base_tip": bd["base_profile"]["axial"][-1], "z_tip": float(z_bd[-1])}
    of_ax = {"z_qp": ofq["z_qp"], "flap": ofq["bd"]["flap"], "dTDz": of["carrier_fo"]["shortening"]["dTDz"]}
    ax = axial_analysis(a.twin_dir / "var_n20o.npz", kp, kind_bd, of_ax)
    # prebend term on BeamDyn's own linear and nonlinear profiles
    alpha = np.gradient(np.interp(z_bd, kp[:, 2], kp[:, 0]), z_bd)
    ax["BeamDyn_prebend_check"] = {k: {"tip_axial_minus_base": kind_bd[f"{k}_minus_base"], "prebend_term": float(prebend_axial(z_bd, alpha, prof[k]["flap"] - np.asarray(bd["base_profile"]["flap"]))[-1]),
                                       "second_order_term": float(SP.shortening_estimate(z_bd, prof[k]["flap"] - np.asarray(bd["base_profile"]["flap"]), np.zeros_like(z_bd))[-1])} for k in ("lin", "nl")}
    for r in rows.values():  # every term that carries >= 80 % of its gap (a gap carried by two terms is a cancellation, not an isolated cause)
        r["terms_carrying_80pct"] = [k for k, v in r["shares"].items() if v >= SP.SHARE_MEASURED]
    doc = {"gates": gates, "gates_ok": gates_ok, "tables": tab, "rows": rows, "axial": ax, "bd_tip": kind_bd}
    a.out.write_text(json.dumps(doc, indent=1, default=float))
    a.out.with_suffix(".md").write_text(render_read(doc))
    print(json.dumps({"gates": {k: (v.get("pass")) for k, v in gates.items()}, "rows": {k: (v["class"], round(v["share"], 2), v["term"]) for k, v in rows.items()}}, indent=1))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    rd = sub.add_parser("read", help="gates, profiles, terms and the axial reading (login node)")
    rd.add_argument("--bd", type=Path, required=True)
    rd.add_argument("--twin-dir", type=Path, required=True)
    rd.add_argument("--of", type=Path, default=REPO / "logs/l5_twoway/t68/of_sets.json")
    rd.add_argument("--out", type=Path, required=True)
    q = sub.add_parser("axial", help="the axial reading of the shell fields (and BeamDyn if --bd is given), login node")
    q.add_argument("--twin", type=Path, required=True)
    q.add_argument("--bd", type=Path)
    q.add_argument("--of", type=Path, default=REPO / "logs/l5_twoway/t68/of_sets.json")
    q.add_argument("--out", type=Path, required=True)
    r = sub.add_parser("run", help="BeamDyn nl / lin under the t64 and t51 mean loads (a job)")
    r.add_argument("--work", type=Path, required=True)
    r.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    if a.cmd == "run":
        return cmd_run(a)
    if a.cmd == "read":
        return cmd_read(a)
    if a.cmd == "axial":
        SP.import_proof("aeroelast", os.environ["T68_SNAP_SRC"])
        kp = np.asarray(json.load(open(a.of))["sets"]["stored"]["flex"]["kp"])
        bd = None
        if a.bd:
            d = json.load(open(a.bd))
            tip = lambda kind: d["cases"][f"t64_all_{kind}"]["profile"]["axial"][-1]  # noqa: E731
            bd = {"lin_minus_base": tip("lin") - d["base_profile"]["axial"][-1], "nl_minus_base": tip("nl") - d["base_profile"]["axial"][-1], "base_tip": d["base_profile"]["axial"][-1], "z_tip": d["z"][-1]}
        ofd = json.load(open(a.of))["sets"]["carrier_fo"]
        of = {"z_qp": ofd["flex"]["z_qp"], "flap": ofd["flex"]["bd"]["flap"], "dTDz": ofd["shortening"]["dTDz"]}
        out = axial_analysis(a.twin, kp, bd, of)
        a.out.write_text(json.dumps(out, indent=1))
        print(json.dumps({k: v for k, v in out.items() if k != "fields"}, indent=1, default=float))
        return 0
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
