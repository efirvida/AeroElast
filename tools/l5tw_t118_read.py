"""L5 T118 (odd/tasks/l5-two-way.md S20; pre-set ``logs/l5_twoway/trigaux/STEP_B_PRESET.md``, hashed in ``logs/l5_twoway/trigaux/step_b/preset_sha256.txt``): the reading of the Step B coupled runs, rows TG1-TG7.

Written AFTER the pre-set freeze and BEFORE the runs finished, rehearsed only on a stored RATED run (``--rehearsal-rated``: 7.56 rpm, 2.0 s snapshots, run 11790528; its output is stamped "REHEARSAL: not results").  It designs nothing at read
time: every constant below is a number of the pre-set (a test pins them), and it changes no existing tool (it imports ``l5tw_t5_core``, ``l5tw_t5d_core`` / ``_defs``, ``l5tw_t5f_core``, ``l5tw_t65_nodal``, ``l5tw_t64_ladder``,
``l5tw_t61_health``, ``l5tw_t107_read``, ``l5tw_t114_trigaux_stepa``, unchanged).

    scripts/aeroenv.sh python -u tools/l5tw_t118_read.py rigid --yaml cases/l5_twoway_rated/t118_n20/fluid.yaml --out DIR/rigid.json      # compute node (participant of the case's own yaml, zero displacement, 24 azimuths)
    scripts/aeroenv.sh python -I tools/l5tw_t118_read.py gates --run RUN --ref REF --out DIR                                                # login: G-H, G-R(oot), G-P, snapshots
    scripts/aeroenv.sh python tools/l5tw_t118_read.py rows --run RUN --rigid DIR/rigid.json --out DIR/rows.json                             # login: TG1-TG7 values, G-S, G-N, decomposition
    scripts/aeroenv.sh python -I tools/l5tw_t118_read.py compare --n20 DIR20/rows.json --n30 DIR30/rows.json --out DIR/verdicts                # login: mesh gate, both references, row classes

Exit codes: 0; 6 a gate failed (the products are written; the numbers the gate guards are not read as results); 2 argparse.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402

# ----------------------------------------------------------------------------------------------------------------------------------
# the numbers of the frozen pre-set (sections 1-8); a test pins every one of them
# ----------------------------------------------------------------------------------------------------------------------------------
PRESET_SHA256_FILE = REPO / "logs/l5_twoway/trigaux/step_b/preset_sha256.txt"
RPM = 6.45
OMEGA = RPM * 2.0 * math.pi / 60.0
T_REV = 60.0 / RPM  # 9.30233 s
N_REV = 4  # whole revolutions of the averaging window
T_END = 60.0
WRITE_INTERVAL = 2.33
N_SNAPSHOTS = 8  # the last eight multiples of WRITE_INTERVAL up to T_END
CONE_DEG = -4.0
HUB_RADIUS = 3.97
CENTER = (0.0, 0.0, -HUB_RADIUS)
WIND = 9.0
TILT_DEG = -6.0
RHO = 1.225
V_SHAFT = WIND * math.cos(math.radians(TILT_DEG))  # OpenFAST's RtVAvgxh, 8.9507 m/s
BLADES = 3
FRACTION = 0.05  # S5
MESH_BAND_PCT = 1.0  # S6, absolute rows
MESH_BAND_PP = 0.2  # S6, delta rows
DELTA_RES_PP = 0.2  # L185 (1)
PAPER_ROUNDING_PP = {"TG4": 0.13, "TG5": 0.21}  # the paper's 3-decimal CT / CP tables [P, arith]
SAMPLING_FRACTION = 0.1  # G-S: the snapshot mean vs the four-revolution mean of the per-window tip displacement, in units of the row's 5 % band vs 0R
DRIFT_LIMIT = 1e-4  # T51 criterion: last revolution against the previous one
IDENTITY_RTOL = 1e-9
ROWS = ("TG1", "TG2", "TG3", "TG4", "TG5", "TG6", "TG7")
ABSOLUTE = ("TG1", "TG2", "TG3", "TG6", "TG7")
DELTAS = ("TG4", "TG5")
UNITS = {"TG1": "m", "TG2": "m", "TG3": "deg", "TG4": "pp", "TG5": "pp", "TG6": "-", "TG7": "-"}

# references (section 3): paper BEM column [P, UNVERIFIED] and OpenFAST 0R pair (``step_b/ref0r.json``, ``ref0r.md``); the N1 rows are the verdict definition of TG4 / TG5
PAPER = {"TG1": 11.76, "TG2": -1.02, "TG3": -2.83, "TG6": 0.804, "TG7": 0.488,
         "TG4": 100.0 * (0.732 / 0.804 - 1.0), "TG5": 100.0 * (0.479 / 0.488 - 1.0)}
OF_0R = {"TG1": 11.121112619124062, "TG2": -1.1100540090727322, "TG3": -3.186840518900138, "TG6": 0.8054769101636432, "TG7": 0.48738494993191334,
         "TG4": -9.649768631992995, "TG5": -2.136392915940055}  # TG4 / TG5: N1
OF_0R_DIMENSIONAL = {"TG4": -8.703332939910691, "TG5": -1.1112532732531544}  # diagnostic definition
# Step A floors (draft formula max(|nominal - paper|, bracket range)): absolute rows from ``step_a/report.json``; the N1 delta floors from ``ref0r.json`` ``step_a_n1_floors`` (the paper's own bracket)
FLOOR_ABSOLUTE = {"TG1": 1.8782560735406744, "TG2": 0.3106587753088289, "TG3": 0.40926999658450125, "TG6": 0.09733739954089049, "TG7": 0.008049762442559394}
FLOOR_N1_PP = {"TG4": 1.970104244155646, "TG5": 5.238851436920766}
CANDIDATE_AREA = {"N2_R120_U": 120.0, "N3_Rtip_U": 120.97}  # the Step A normalisation candidates that need no run area (printed beside, never the verdict)


def band_0r(row: str) -> float:
    """5 % of the OpenFAST 0R value (section 5), absolute rows."""
    return FRACTION * abs(OF_0R[row])


def band_paper_5pct(row: str) -> float:
    return FRACTION * abs(PAPER[row])


def band_paper_floor(row: str) -> float:
    """The draft's ``max(5 %, Step A floor)``: the verdict band against the paper (section 5)."""
    return max(band_paper_5pct(row), FLOOR_ABSOLUTE[row])


def resolution_paper(row: str) -> float:
    """Delta rows vs the paper: the larger of 0.2 pp and the paper's rounding floor."""
    return max(DELTA_RES_PP, PAPER_ROUNDING_PP[row])


# ----------------------------------------------------------------------------------------------------------------------------------
# pure helpers
# ----------------------------------------------------------------------------------------------------------------------------------
def snapshot_times(t_end: float = T_END, interval: float = WRITE_INTERVAL, n: int = N_SNAPSHOTS) -> list[float]:
    """The last ``n`` multiples of ``interval`` up to ``t_end`` (the times the solid writes ``results/<t>/fields.vtu``), ascending, rounded to the window grid."""
    last = int(math.floor(t_end / interval + 1e-9))
    if last - n + 1 < 1:
        raise ValueError(f"{n} snapshots of {interval} s do not fit before {t_end}")
    return [round(interval * j, 6) for j in range(last - n + 1, last + 1)]


def window_mask(t, t_end: float, span: float) -> np.ndarray:
    """Samples in ``(t_end - span, t_end]`` (the whole-revolution convention of ``l5tw_t5_core.rev_mask``, for ``span`` = n revolutions)."""
    t = np.asarray(t, float)
    return (t > t_end - span + 1e-9) & (t <= t_end + 1e-9)


def window_mean(t, y, t_end: float, span: float) -> float:
    m = window_mask(t, t_end, span)
    if not m.any():
        raise ValueError(f"empty window (t_end {t_end}, span {span})")
    return float(np.asarray(y, float)[m].mean())


def drift_relative(t, y, t_end: float, t_rev: float) -> float:
    """Last whole revolution against the previous one, relative to the last: ``(last - prev) / last``."""
    last, prev = C5.rev_mean(t, y, t_end, t_rev, 0), C5.rev_mean(t, y, t_end, t_rev, 1)
    return float((last - prev) / last)


def r_max(points, center=CENTER) -> float:
    """OpenFAST's ``RtArea`` radius rule on the nodes we have: the largest distance from the rotor axis (the line through ``center`` along +Y) in the rotor plane (x, z)."""
    p = np.asarray(points, float)
    return float(np.sqrt(p[:, 0] ** 2 + (p[:, 2] - center[2]) ** 2).max())


def area(radius: float) -> float:
    return math.pi * radius**2


def coefficients(thrust: float, power: float, a: float, rho: float = RHO, v: float = V_SHAFT) -> tuple[float, float]:
    """(CT, CP) = F / (0.5 rho A V^2), P / (0.5 rho A V^3) (OpenFAST's ``RtAeroCt`` / ``RtAeroCp`` form, N1)."""
    return thrust / (0.5 * rho * a * v**2), power / (0.5 * rho * a * v**3)


def delta_rows(flex: dict, rigid: dict, a_flex: float, a_rigid: float) -> dict:
    """TG4 / TG5 in the verdict definition N1 (the area follows the blade), the dimensional diagnostic, and the decomposition ``N1 = dimensional + area term`` (pp of rigid).

    ``flex`` / ``rigid`` hold the nodal ``thrust`` [N] and ``power`` [W] of the rotor (3 blades)."""
    out = {}
    for row, ch in (("TG4", "thrust"), ("TG5", "power")):
        ratio = flex[ch] / rigid[ch]
        dim = 100.0 * (ratio - 1.0)
        n1 = 100.0 * (ratio * (a_rigid / a_flex) - 1.0)
        out[row] = {"n1": n1, "dimensional": dim, "area_term": n1 - dim, "area_ratio_flex_over_rigid": a_flex / a_rigid}
    return out


def classify_absolute(gap: float, band: float) -> str:
    return "PASS" if abs(gap) <= band + 1e-12 else "RED"


def classify_delta(gap: float, resolution: float) -> str:
    return "NOT RESOLVED" if abs(gap) <= resolution + 1e-12 else "RESOLVED GAP"


def mesh_gate(row: str, q20: float, q30: float) -> dict:
    """S6: absolute rows ``|q(N20) - q(N30)| <= 1 %`` of q(N30); delta rows ``<= 0.2 pp``."""
    if row in DELTAS:
        d = q20 - q30
        return {"converged": abs(d) <= MESH_BAND_PP + 1e-12, "difference": d, "band": MESH_BAND_PP, "unit": "pp"}
    rel = 100.0 * (q20 - q30) / abs(q30)
    return {"converged": abs(rel) <= MESH_BAND_PCT + 1e-12, "difference_pct": rel, "band": MESH_BAND_PCT, "unit": "%"}


def row_against(row: str, value: float, which: str) -> dict:
    """Gap and class of one row against one reference (``0R`` or ``paper``)."""
    if which not in ("0R", "paper"):
        raise ValueError(which)
    ref = OF_0R[row] if which == "0R" else PAPER[row]
    gap = value - ref
    if row in ABSOLUTE:
        band = band_0r(row) if which == "0R" else band_paper_floor(row)
        out = {"reference": ref, "gap": gap, "gap_pct": 100.0 * gap / abs(ref), "band": band, "class": classify_absolute(gap, band)}
        if which == "paper":
            out["band_5pct_only"] = band_paper_5pct(row)
            out["class_5pct_only"] = classify_absolute(gap, band_paper_5pct(row))
        return out
    res = DELTA_RES_PP if which == "0R" else resolution_paper(row)
    out = {"reference": ref, "gap": gap, "resolution": res, "class": classify_delta(gap, res)}
    if which == "paper":
        out["resolution_floor_widened"] = FLOOR_N1_PP[row]
        out["class_floor_widened"] = classify_delta(gap, FLOOR_N1_PP[row])
    return out


def acceptance_class(row: str, c0r: dict, cpaper: dict) -> dict:
    """The L5-acceptance class of a row (section 5): absolute PASS iff PASS against BOTH, else RED naming which; delta NOT RESOLVED iff against both, else RESOLVED GAP naming which."""
    good = "PASS" if row in ABSOLUTE else "NOT RESOLVED"
    bad = "RED" if row in ABSOLUTE else "RESOLVED GAP"
    r0, rp = c0r["class"], cpaper["class"]
    if r0 == good and rp == good:
        return {"class": good, "against": "both"}
    which = [n for n, c in (("OpenFAST 0R", r0), ("paper", rp)) if c != good]
    return {"class": bad, "against": " and ".join(which)}


def verdict_table(rows20: dict, rows30: dict) -> dict:
    """The mesh gate and, where it holds, the classes against both references on the N30 value (N20 beside)."""
    out = {}
    for row in ROWS:
        q20, q30 = rows20[row]["value"], rows30[row]["value"]
        g = mesh_gate(row, q20, q30)
        rec = {"unit": UNITS[row], "n20": q20, "n30": q30, "mesh_gate": g}
        for tag, q in (("n20", q20), ("n30", q30)):
            rec[f"vs_0R_{tag}"] = row_against(row, q, "0R")
            rec[f"vs_paper_{tag}"] = row_against(row, q, "paper")
        if g["converged"]:
            rec["acceptance"] = acceptance_class(row, rec["vs_0R_n30"], rec["vs_paper_n30"])
        else:
            rec["acceptance"] = {"class": "NOT CONVERGED: no verdict", "against": None}
        out[row] = rec
    return out


# ----------------------------------------------------------------------------------------------------------------------------------
# reading a run
# ----------------------------------------------------------------------------------------------------------------------------------
def kp_blade() -> np.ndarray:
    import l5tw_t5d_defs as D

    return np.asarray(D.T4.kp_rows(D.BD_MAIN.read_text())[0], float)


def tip_rows(X, U, cone_deg: float = CONE_DEG, kp=None) -> dict:
    """TG1 / TG2 of a mean field (F1 / E1 read): the reference-axis point at z = 117 m in the coned blade frame; flap = BD x_r (mesh +Y), edge = BD y_r (mesh -X, toward the trailing edge)."""
    import l5tw_t5d_core as C
    import l5tw_t5d_defs as D
    import l5tw_t5f_core as F5

    kp = kp_blade() if kp is None else kp
    X, U = np.asarray(X, float), np.asarray(U, float)
    sup = np.linalg.norm(U, axis=1) > 0.0  # the coupling (skin) nodes carry the displacement; web nodes read zero
    Xb, Ub = F5.blade_frame_fields(X[sup], U[sup], cone_deg, CENTER)
    pr = D.ours_profiles(Xb, Ub, kp)
    return {"flap": C.extrapolate_to(pr["z"], pr["flap"], 117.0), "edge": C.extrapolate_to(pr["z"], pr["edge"], 117.0), "axial_tip": C.extrapolate_to(pr["z"], pr["axial"], 117.0)}


def window_dirs(root: Path, t_end: float, span: float, every: int, dt: float = 0.01) -> list[float]:
    hi = round(t_end / dt)
    n = int(round(span / dt))
    times = [round((hi - k) * dt, 6) for k in range(n)][::-1]
    times = [t for i, t in enumerate(times) if i % every == 0]
    return [t for t in times if (root / C5.window_dir_name(t) / "bem_sectional.csv").exists()]


def twist_rows(run: Path, rigid: dict, t_end: float, t_rev: float, n_rev: int = N_REV, every: int = 4) -> dict:
    """The production ring read: elastic twist ``(twist_def - twist_ref) / sense`` per strip from ``bem_sectional.csv``, mean over the sampled windows of the n whole revolutions (mesh sense; negative = nose-down)."""
    root = Path(run) / "bem_fsi_results"
    r_ref = np.asarray(rigid["record"]["r_m"], float)
    tw_ref = np.asarray(rigid["record"]["twist_ref_deg"], float)
    sense = float(rigid["record"]["twist_mesh_to_bem"])
    times = window_dirs(root, t_end, n_rev * t_rev, every)
    if not times:
        raise ValueError(f"{run}: no bem_sectional.csv in the averaging window")
    acc = []
    for t in times:
        s = C5.read_csv_columns(root / C5.window_dir_name(t) / "bem_sectional.csv")
        if len(s["r[m]"]) != len(r_ref):
            raise ValueError(f"{run}: {len(s['r[m]'])} strips against the rigid record's {len(r_ref)}")
        acc.append(C5.elastic_twist_mesh_deg(s["twist[deg]"], tw_ref, sense))
    prof = np.mean(acc, axis=0)
    return {"n_windows": len(times), "last_strip": float(prof[-1]), "r_last_m": float(r_ref[-1]), "at_rR": {str(x): C5.at_rR(r_ref, prof, x) for x in (0.8, 0.95)}, "profile": prof.tolist()}


def sampling_gate(bem: dict, snap_times, t_end: float, span: float) -> dict:
    """G-S: the snapshot mean of the per-window tip displacement against its whole-window mean; limit 0.1 of the 5 % band vs OpenFAST 0R (flap Y, edge X)."""
    t = np.asarray(bem["Time [s]"], float)
    idx = np.array([int(np.argmin(np.abs(t - s))) for s in snap_times])
    out = {"pass": True}
    for name, col, row in (("flap", "Tip Disp Y [m]", "TG1"), ("edge", "Tip Disp X [m]", "TG2")):
        d = np.asarray(bem[col], float)
        full, part = window_mean(t, d, t_end, span), float(d[idx].mean())
        lim = SAMPLING_FRACTION * band_0r(row)
        out[name] = {"window_mean_m": full, "snapshot_mean_m": part, "difference_m": part - full, "limit_m": lim, "pass": bool(abs(part - full) <= lim)}
        out["pass"] = bool(out["pass"] and out[name]["pass"])
    return out


def rotor_means(perf: dict, t_end: float, span: float) -> dict:
    """Nodal (``rotor_performance.csv``) four-revolution means, x blades; power = omega x torque and the csv's own rotor-equivalent power (their agreement is a gate)."""
    blades = np.asarray(perf["Blade Count [-]"], float)
    if not np.all(blades == BLADES):
        raise ValueError(f"blade count {np.unique(blades)} is not {BLADES}")
    t = perf["Time [s]"]
    thrust = BLADES * window_mean(t, perf["Aero Thrust [N]"], t_end, span)
    torque = BLADES * window_mean(t, perf["Aero Torque [Nm]"], t_end, span)
    omega = window_mean(t, perf["Omega [rad/s]"], t_end, span)
    p_csv = window_mean(t, perf["Aero Power Rotor Equivalent [W]"], t_end, span)
    return {"thrust": thrust, "torque": torque, "omega": omega, "power": omega * torque, "power_csv": p_csv, "power_identity": omega * torque / p_csv - 1.0}


def rows_from_parts(*, tip: dict, twist: dict, flex: dict, rigid_nodal: dict, rigid_ccb: dict, flex_ccb: dict, a_flex: float, a_rigid: float) -> dict:
    """TG1-TG7 values from the measured parts (no I/O): ``flex`` / ``rigid_nodal`` hold nodal ``thrust`` / ``power``; the CCBlade integrals are the diagnostic line."""
    d = delta_rows(flex, rigid_nodal, a_flex, a_rigid)
    ct_r, cp_r = coefficients(rigid_nodal["thrust"], rigid_nodal["power"], a_rigid)
    ct_f, cp_f = coefficients(flex["thrust"], flex["power"], a_flex)
    rows = {
        "TG1": {"value": tip["flap"]},
        "TG2": {"value": tip["edge"]},
        "TG3": {"value": twist["last_strip"], "diagnostic": {"at_0.95R_ring": twist["at_rR"]["0.95"], "at_0.8R_ring": twist["at_rR"]["0.8"]}},
        "TG4": {"value": d["TG4"]["n1"], "diagnostic": {"dimensional": d["TG4"]["dimensional"], "area_term": d["TG4"]["area_term"],
                                                         "ccblade_integral": 100.0 * (flex_ccb["thrust"] / rigid_ccb["thrust"] - 1.0)}},
        "TG5": {"value": d["TG5"]["n1"], "diagnostic": {"dimensional": d["TG5"]["dimensional"], "area_term": d["TG5"]["area_term"],
                                                         "ccblade_integral": 100.0 * (flex_ccb["power"] / rigid_ccb["power"] - 1.0)}},
        "TG6": {"value": ct_r, "diagnostic": {"flexible_ct_n1": ct_f, **_candidates(rigid_nodal["thrust"], "ct")}},
        "TG7": {"value": cp_r, "diagnostic": {"flexible_cp_n1": cp_f, **_candidates(rigid_nodal["power"], "cp")}},
    }
    rows["area"] = {"flex_m2": a_flex, "rigid_m2": a_rigid, "ratio": a_flex / a_rigid}
    return rows


def _candidates(value: float, kind: str) -> dict:
    """The Step A normalisation candidates that need no extra run area (printed beside the N1 value of TG6 / TG7; never the verdict): ``value / (0.5 rho A U^p)``, p = 2 (CT) or 3 (CP)."""
    p = 2 if kind == "ct" else 3
    return {name: value / (0.5 * RHO * area(radius) * WIND**p) for name, radius in CANDIDATE_AREA.items()}


# ----------------------------------------------------------------------------------------------------------------------------------
# I/O commands
# ----------------------------------------------------------------------------------------------------------------------------------
def _stamper():
    import time

    t0 = time.time()

    def stamp(msg: str) -> None:
        print(f"[{time.time() - t0:6.1f} s] {msg}", flush=True)

    return stamp


def _write(path: Path, doc) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(doc, indent=1, default=float) + "\n")


def build_participant(yaml_path: Path):
    """The production participant of a case's ``fluid.yaml`` (as ``l5tw_t58_axial.build_participant`` and ``l5tw_t5_rigid.rigid_record``, from the file itself)."""
    import yaml
    from aeroelast.cli import run_bem_fsi as cli
    from aeroelast.solvers.bem.fsi_participant import build_from_config

    cfg = yaml.safe_load(Path(yaml_path).read_text())
    for key in ("config_file", "blade_file"):
        if key in cfg and not Path(cfg[key]).is_absolute():
            cfg[key] = str((Path(yaml_path).parent / cfg[key]).resolve())
    mesh, viz_mesh, element_properties = cli._build_mesh(cfg, Path(yaml_path))
    part = build_from_config(mesh, cfg, viz_mesh=viz_mesh, element_properties=cli._effective_element_properties(cfg, element_properties))
    return part, cfg, mesh


def cmd_rigid(a) -> int:
    """The rigid twin at the Trigaux point: zero displacement, 24 azimuths, rotor = 3 x the single-blade mean, nodal and CCBlade definitions, the strip abscissa and twist datum, the rigid area."""
    import l5tw_t64_ladder as T64
    import l5tw_t65_nodal as T65

    stamp = _stamper()
    proof = T65.import_proof(stamp)
    part, cfg, mesh = build_participant(a.yaml)
    X = np.asarray(part._ref_coords, float)
    zeros = np.zeros_like(X)
    azs = np.arange(0.0, 360.0, 15.0)
    per_az = []
    for az in azs:  # G-R: the engine's rotor integral is azimuth-independent (it averages over sectors itself)
        part._partner_theta = np.radians(az)
        _f, res = part._compute_forces(zeros)
        per_az.append((float(res.thrust), float(res.torque), float(res.power)))
    per_az = np.asarray(per_az)
    spread = (per_az.max(0) - per_az.min(0)) / np.abs(per_az.mean(0))
    part._partner_theta = 0.0
    _f, res0 = part._compute_forces(zeros)
    rig = T64.rigid_ladder(part, azs, stamp)
    omega = float(part._current_omega)
    nodal = T65.rotor_values(rig["nodal_mean_single_blade"]["Q"], rig["nodal_mean_single_blade"]["T"], omega)
    rr = rig["rotor_result_last_azimuth"]
    gate_n = {"thrust_rel": nodal["thrust"] / rr["thrust"] - 1.0, "torque_rel": nodal["torque"] / rr["torque"] - 1.0}
    gate_n["pass"] = bool(max(abs(gate_n["thrust_rel"]), abs(gate_n["torque_rel"])) <= T65.GATE_RIGID_NODAL)
    gate_r = {"max_azimuth_spread_rel": float(spread.max()), "pass": bool(spread.max() <= IDENTITY_RTOL)}
    gate_omega = {"omega_rad_s": omega, "expected": OMEGA, "pass": bool(abs(omega / OMEGA - 1.0) <= IDENTITY_RTOL)}
    rec = {"nodes": int(len(mesh.nodes)), "section_weights_mode": str(part.section_weights_mode), "twist_mesh_to_bem": float(part._twist_mesh_to_bem), "thrust_N": float(res0.thrust), "torque_Nm": float(res0.torque),
           "power_W": float(res0.power), "omega_rad_s": omega, "r_m": [float(x) for x in res0.r], "twist_ref_deg": [float(x) for x in res0.twist_deg]}
    r_rig = r_max(X)
    doc = {"yaml": str(a.yaml), "src": proof, "record": rec,
           "nodal_rotor": {"thrust": nodal["thrust"], "torque": nodal["torque"], "power": nodal["power"]},
           "ccblade_rotor": {"thrust": rr["thrust"], "torque": rr["torque"], "power": rr["power"]},
           "r_max_m": r_rig, "area_m2": area(r_rig), "n_nodes": int(len(X)),
           "gates": {"G-N nodal rigid vs CCBlade (T63 gate N)": gate_n, "G-R azimuth independence of the engine integral": gate_r, "G-omega": gate_omega},
           "ladder_met_t64_bound": rig["met"]}
    doc["failed_gates"] = [k for k, g in doc["gates"].items() if not g["pass"]]
    _write(a.out, doc)
    stamp(f"rigid twin: nodal T {nodal['thrust']:.6e} N, P {nodal['power']:.6e} W, CCBlade T {rr['thrust']:.6e}; r_max {r_rig:.4f} m; failed gates {doc['failed_gates']}")
    return 6 if doc["failed_gates"] else 0


def run_constants(rehearsal: bool) -> dict:
    """The averaging constants; ``rehearsal`` swaps in the RATED run's (7.56 rpm, T5f's 2.0 s snapshots) so a stored rated run can be read for plumbing only."""
    if rehearsal:
        t_rev = 60.0 / 7.56
        return {"t_rev": t_rev, "t_end": 60.0, "snap_times": [54.0, 56.0, 58.0, 60.0], "n_rev": 1, "rehearsal": True}
    return {"t_rev": T_REV, "t_end": T_END, "snap_times": snapshot_times(), "n_rev": N_REV, "rehearsal": False}


def cmd_rows(a) -> int:
    import l5tw_t5f_core as F5
    import l5tw_t65_nodal as T65

    stamp = _stamper()
    k = run_constants(a.rehearsal_rated)
    run = Path(a.run)
    rig = json.loads(Path(a.rigid).read_text())
    perf = C5.read_csv_columns(run / "results" / "rotor_performance.csv")
    bem = C5.read_csv_columns(run / "bem_fsi_results" / "bem_report.csv")
    span = k["n_rev"] * k["t_rev"]
    flex = rotor_means(perf, k["t_end"], span)
    fb = {"thrust": window_mean(bem["Time [s]"], bem["Thrust [N]"], k["t_end"], span), "power": window_mean(bem["Time [s]"], bem["Power [W]"], k["t_end"], span)}
    snaps, nod_gate = [], []
    sx, su = None, None
    tp = perf["Time [s]"]
    for t in k["snap_times"]:
        s = F5.snapshot_mean_fields(run, [t])
        sx = s["X"] if sx is None else sx + s["X"]
        su = s["U"] if su is None else su + s["U"]
        n = T65.nodal_resultants(s["X"], s["U"], s["F"])
        i = int(np.argmin(np.abs(tp - t)))
        snaps.append({"t": t, "torque_nodal": n["torque"], "thrust_nodal": n["thrust"], "csv_torque": float(perf["Aero Torque [Nm]"][i]), "csv_thrust": float(perf["Aero Thrust [N]"][i])})
        stamp(f"snapshot {t}: nodal torque {n['torque']:.6e} csv {snaps[-1]['csv_torque']:.6e}")
    X, U = sx / len(k["snap_times"]), su / len(k["snap_times"])
    nod_gate = T65.flexible_gate([s["torque_nodal"] for s in snaps], [s["csv_torque"] for s in snaps], [s["thrust_nodal"] for s in snaps], [s["csv_thrust"] for s in snaps])
    sup = np.linalg.norm(U, axis=1) > 0.0
    a_flex, a_rigid_run = area(r_max((X + U)[sup])), area(r_max(X[sup]))
    tip = tip_rows(X, U)
    twist = twist_rows(run, rig, k["t_end"], k["t_rev"], k["n_rev"])
    gs = sampling_gate(bem, k["snap_times"], k["t_end"], span)
    rows = rows_from_parts(tip=tip, twist=twist, flex=flex, rigid_nodal=rig["nodal_rotor"], rigid_ccb=rig["ccblade_rotor"], flex_ccb=fb, a_flex=a_flex, a_rigid=rig["area_m2"])
    gates = {"G-N flexible nodal vs csv at the snapshots (T63 G1')": nod_gate, "G-S sampling": gs,
             "G-X rigid-twin mesh identity (r_max of the run's mesh equals the twin's)": {"pass": bool(abs(a_rigid_run / rig["area_m2"] - 1.0) <= IDENTITY_RTOL), "area_run": a_rigid_run, "area_twin": rig["area_m2"]},
             }
    failed = [name for name, g in gates.items() if not (g.get("pass") if "pass" in g else g.get("ok", False))]
    doc = {"run": str(run), "rehearsal_not_results": bool(k["rehearsal"]), "constants": {kk: vv for kk, vv in k.items() if kk != "rehearsal"}, "tip_axial_m": tip["axial_tip"], "rows": rows, "flex_nodal_rotor": flex, "recorded_no_pre_set_limit": {"omega_x_torque_over_csv_rotor_equivalent_power_minus_1": flex["power_identity"]},
           "gates": gates, "failed_gates": failed}
    _write(a.out, doc)
    for r in ROWS:
        print(f"{r} {rows[r]['value']:+.6g} {UNITS[r]}" + ("  [REHEARSAL: not a result]" if k["rehearsal"] else ""))
    print(f"area flex / rigid {rows['area']['ratio']:.6f}; failed gates: {failed}")
    return 6 if failed else 0


def cmd_gates(a) -> int:
    import contextlib
    import io

    import l5tw_t107_read as T107
    import l5tw_t61_health as H61

    k = run_constants(a.rehearsal_rated)
    run, out = Path(a.run), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    perf = C5.read_csv_columns(run / "results" / "rotor_performance.csv")
    bem = C5.read_csv_columns(run / "bem_fsi_results" / "bem_report.csv")
    t = perf["Time [s]"]
    gates = [T107.job_state(run)]
    # G-P4: the rotor speed and the wind as run (the TSR column carries both)
    rpm_ok = bool(np.max(np.abs(np.asarray(perf["Speed [RPM]"], float) - (7.56 if a.rehearsal_rated else RPM))) <= 1e-9)
    # the csv prints Omega with 4 decimals and TSR / Deformed Radius with 6: the expectation uses the exact requested speed, not the printed Omega column
    omega_exact = (7.56 if a.rehearsal_rated else RPM) * 2.0 * math.pi / 60.0
    tsr = np.asarray(perf["TSR"], float) / (omega_exact * np.asarray(perf["Deformed Radius [m]"], float) / (10.59 if a.rehearsal_rated else WIND)) - 1.0
    gates.append({"name": "G-P4 rpm and wind as requested", "pass": bool(rpm_ok and np.max(np.abs(tsr)) <= 1e-6), "max_tsr_relative_error": float(np.max(np.abs(tsr)))})
    g = np.asarray(perf["Gravity Torque [Nm]"], float)
    gates.append({"name": "G-P5 gravity active (not identically zero, finite)", "pass": bool(np.all(np.isfinite(g)) and np.any(g != 0.0) or a.rehearsal_rated), "peak_to_peak_last_rev": float(np.ptp(g[C5.rev_mask(t, k["t_end"], k["t_rev"], 0)]))})
    written = sorted({float(p.name) for p in (run / "results").iterdir() if p.is_dir() and p.name.replace(".", "", 1).isdigit()})
    want = k["snap_times"]
    gates.append({"name": "G-P6 the quarter-turn snapshots exist", "pass": bool(all(any(abs(w - x) < 1e-6 for w in written) for x in want)), "wanted": want, "written_tail": written[-10:]})
    drifts = {f"{kk}_drift_last_vs_prev_rev": drift_relative(t, perf[col], k["t_end"], k["t_rev"]) for kk, col in (("power", "Aero Power Rotor Equivalent [W]"), ("thrust", "Aero Thrust [N]"), ("torque", "Aero Torque [Nm]"))}
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        H61.main(["--run", str(run), "--ref", str(a.ref), "--windows", str(a.windows), "--read-window", str(k["t_end"] - k["n_rev"] * k["t_rev"]), str(k["t_end"]), "--out", str(out / "health_t61.json")])
    (out / "health_t61.out").write_text(buf.getvalue())
    h = T107.health_verdict(json.loads((out / "health_t61.json").read_text()), drifts, T107.root_failure_status(run))
    gates.append(h)
    failed = [x["name"] for x in gates if not x["pass"]]
    _write(out / "gates.json", {"run": str(run), "rehearsal_not_results": bool(k["rehearsal"]), "gates": gates, "failed": failed, "drift": drifts, "tip_rev_flap": float(C5.rev_mean(bem["Time [s]"], bem["Tip Disp Y [m]"], k["t_end"], k["t_rev"], 0))})
    for x in gates:
        print(("PASS " if x["pass"] else "FAIL ") + x["name"])
    print(f"root failures: {h['root_failures']['status']}; health: {'HEALTHY' if h['healthy'] else 'NOT HEALTHY'}")
    return 6 if failed else 0


def render_md(table: dict) -> str:
    L = ["# T118 verdicts (rows TG1-TG7, both references, mesh gate)", "", "| row | N20 | N30 | mesh gate | vs OpenFAST 0R (N30) | vs paper (N30) | acceptance class |", "|---|---:|---:|---|---|---|---|"]
    for r in ROWS:
        v = table[r]
        g = v["mesh_gate"]
        gtxt = f"{'OK' if g['converged'] else 'NOT CONVERGED'} ({g.get('difference_pct', g.get('difference')):+.3g} {g['unit']})"
        a, b = v["vs_0R_n30"], v["vs_paper_n30"]
        L.append(f"| {r} | {v['n20']:+.5g} | {v['n30']:+.5g} | {gtxt} | gap {a['gap']:+.4g}: {a['class']} | gap {b['gap']:+.4g}: {b['class']} | {v['acceptance']['class']} ({v['acceptance']['against']}) |")
    return "\n".join(L) + "\n"


def cmd_compare(a) -> int:
    r20, r30 = json.loads(Path(a.n20).read_text()), json.loads(Path(a.n30).read_text())
    if r20.get("rehearsal_not_results") or r30.get("rehearsal_not_results"):
        print("REHEARSAL products: the table below is plumbing, not results")
    table = verdict_table(r20["rows"], r30["rows"])
    _write(Path(a.out).with_suffix(".json"), {"rows": table, "n20_failed_gates": r20["failed_gates"], "n30_failed_gates": r30["failed_gates"]})
    md = render_md(table)
    Path(a.out).with_suffix(".md").write_text(md)
    print(md)
    return 6 if (r20["failed_gates"] or r30["failed_gates"]) else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rigid")
    r.add_argument("--yaml", type=Path, required=True)
    r.add_argument("--out", type=Path, required=True)
    g = sub.add_parser("gates")
    g.add_argument("--run", type=Path, required=True)
    g.add_argument("--ref", type=Path, required=True, help="reference run of the health verdict (run 11790528)")
    g.add_argument("--windows", type=int, default=6000)
    g.add_argument("--out", type=Path, required=True)
    g.add_argument("--rehearsal-rated", action="store_true")
    w = sub.add_parser("rows")
    w.add_argument("--run", type=Path, required=True)
    w.add_argument("--rigid", type=Path, required=True)
    w.add_argument("--out", type=Path, required=True)
    w.add_argument("--rehearsal-rated", action="store_true")
    c = sub.add_parser("compare")
    c.add_argument("--n20", type=Path, required=True)
    c.add_argument("--n30", type=Path, required=True)
    c.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    return {"rigid": cmd_rigid, "gates": cmd_gates, "rows": cmd_rows, "compare": cmd_compare}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
