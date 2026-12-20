"""L5 T80 (odd/tasks/l5-two-way.md T78 -> T80, S5 S11; spec ``odd/tasks/l5-causal-study.md`` H.2 test 2, sections 0 (item 3), C.5, I, J): the reverse swap.

AeroDyn (OpenFAST v5.0.0 fixed-geometry twin, the T31 / T38 / T44 tooling) on OUR mean deformed geometry: the geometry our production participant hands the BEM for the mean field of run 11790528 (N20, ``means.npz``,
snapshot snap60), flexible and rigid, with the AeroDyn node outputs; D1-D3 (flexible minus rigid, pp of rigid) from OpenFAST's own ``RtAero*`` channels and rebuilt by hand from its node outputs.

    scripts/slurm/l5_t80_field.sbatch                                     # `field`: the participant job (snap60 src): logs/l5_twoway/t80/field.json
    scripts/aeroenv.sh python tools/l5tw_t80_reverse_swap.py decks         # $SCRATCH/l5_twoway/t80/{flex,rigid}/ (T31 decks + our field, loose coupling, node outputs)
    scripts/slurm/l5_t80_run.sbatch                                        # OpenFAST, one task per case
    scripts/aeroenv.sh python tools/l5tw_t80_reverse_swap.py rebuild       # gate, D tables, reading -> logs/l5_twoway/t80/rebuild.json (+ the printed summary)

Definitions (``logs/l5_twoway/t80/README.md`` section 2, pre-set before any OpenFAST number): the AeroDyn reference position of node j is the blade-root system point ``(BlCrvAC, BlSwpAC, BlSpn)`` rotated by the precone
and moved by ``HubRad`` along the coned axis (``AeroDyn.f90:1319-1337``); it is expressed in the rotor-plane ``p`` system of the node outputs (x along the shaft, blade 1 along +z); the loads are ``y%BladeLoad`` per unit
length, lumped by ``Lump_Line2_to_Point`` (element length = distance between the REFERENCE node positions, ``ModMesh.f90:2233``) and moved to the hub by ``Transfer_Loads_Point_to_Point``.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t4_shape as S  # noqa: E402
import l5tw_t44_steady_twin as T44  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
SCRATCH = Path(os.environ.get("SCRATCH", ""))
OFD = SCRATCH / "l5_twoway"
RUNDIR = OFD / "t80"
OUT = REPO / "logs/l5_twoway/t80"
T_REV = 60.0 / 7.56
TMAX = 60.0
OMEGA = 7.56 * 2.0 * np.pi / 60.0
DT = 0.01
BLADES = 3
HUB = 3.97
CASES = ("flex", "rigid")
NODE_CHANNELS = ("Fxp", "Fyp", "Fzp", "Mxp", "Myp", "Mzp", "Toe", "STVx", "STVy", "STVz")  # added to the node outputs of the T5d / T31 AeroDyn15.dat
RT_CHANNELS = ("RtAeroFxh", "RtAeroMxh", "RtAeroPwr")
T_START_OUT = 44.0  # output only: the last two whole revolutions are 44.13 .. 60 s

# ---- pre-set constants (README section 3; written before any OpenFAST number, never tuned) --------------------------
GATE_D_PP = 0.05  # H.2 test 2: OpenFAST's own RtAeroMxh / RtAeroFxh rebuilt from its node outputs, D within 0.05 pp
GATE_ABS_PCT = 0.05  # and each rebuilt value within 0.05 % of its channel
LAMBDA_VANISHES = 0.05  # T44 section 18 item 2 rule (b): the lag ratio below 0.05 = the artefact is absent
AERO_D1, AERO_TOL_D1 = -3.26, 0.25  # H.2 test 2, verbatim
ARTEFACT_D1, ARTEFACT_TOL_D1 = -4.36, 0.2
AERO_D3, AERO_TOL_D3 = -11.25, 0.2
R_MIN_RR = 0.3
CONTROL_PCT = 0.01  # the rigid twin against T44's loose-coupled rigid reference (same deck, same coupling): a build check, not a physics band
LOOSE_REF = OFD / "t44/ref_loose010"
T31_COMMON = OFD / "t3/common"  # the reference AeroDyn blade file (T31 ``COMMON``)


# ---- the geometry our BEM receives -> AeroDyn field ----------------------------------------------------------------
def fed_channels(part, up, hub: float = HUB) -> dict:
    """Per strip, what the production participant hands the BEM for the displacement ``up``, as increments over the reference: ``axial = r_def - r_ref`` (the deformed POINT of the axis: first-order span
    displacement minus the second-order shortening, ``_compute_deformed_geometry``), ``flap`` = fed prebend minus reference prebend (+ downwind, the ``BlCrvAC`` sense), ``edge`` = fed presweep minus reference sweep
    (+ toward the trailing edge, the ``BlSwpAC`` sense), ``tw_ad`` = fed twist minus reference twist in degrees (the BEM sense = the AeroDyn ``Theta - BlTwist`` sense, T30 / T31)."""
    r_def, twist_def = part._compute_deformed_geometry(up)
    pre = part._compute_deformed_prebend(up)
    swp = part._compute_deformed_presweep(up)
    if pre is None:
        raise ValueError("bem.deformed_precurve is off: the flap channel is not fed, the field would not be what the BEM receives")
    if swp is None:
        raise ValueError("bem.deformed_presweep is off: the edge channel is not fed, the field would not be what the BEM receives")
    ref_r = np.asarray(part._ref_r, float)
    pre0 = np.array([st.prebend for st in part._blade_aero.stations], float)
    swp0 = np.array([st.sweep for st in part._blade_aero.stations], float)
    return {"z": ref_r - hub, "axial": np.asarray(r_def, float) - ref_r, "flap": np.asarray(pre, float) - pre0, "edge": np.asarray(swp, float) - swp0,
            "tw_ad": np.degrees(np.asarray(twist_def, float) - np.asarray(part._ref_twist, float))}


def strips_to_ad_field(z_ad, strips: dict) -> dict:
    """The strip profiles on the AeroDyn nodes ``z_ad``: monotone cubic (PCHIP) clamped at the ends, the interpolant of T31's ``field`` (``S.shape_at``); the root node (z = 0) is the clamp and takes 0 in every channel
    (BeamDyn refuses a first key point that is not 0; the root strip carries 0.4 mm of flap)."""
    z_ad = np.asarray(z_ad, float)
    out = {"z": z_ad}
    for k in ("flap", "edge", "axial", "tw_ad"):
        v = np.asarray(S.shape_at(np.asarray(strips["z"], float), strips[k], z_ad), float)
        v[np.isclose(z_ad, 0.0)] = 0.0
        out[k] = v
    return out


def ad_blade_nodes(text: str) -> dict:
    """The node rows of an AeroDyn blade file (header ``BlSpn`` + 2 lines, ``NumBlNds`` rows): ``z, crv, swp, ang, twist`` (the first five columns, T31's layout)."""
    lines = text.splitlines()
    h = next((i for i, ln in enumerate(lines) if ln.split()[:1] == ["BlSpn"]), None)
    if h is None:
        raise ValueError("BlSpn header not found")
    n = next(int(ln.split()[0]) for ln in lines if "NumBlNds" in ln and ln.split()[0].lstrip("-").isdigit())
    rows = [lines[h + 2 + k].split() for k in range(n)]
    if len(rows) != n or any(len(r) < 5 for r in rows):
        raise ValueError(f"NumBlNds {n} does not match the node rows of the file")
    a = np.array([[float(x) for x in r[:5]] for r in rows])
    return {"z": a[:, 0], "crv": a[:, 1], "swp": a[:, 2], "ang": a[:, 3], "twist": a[:, 4]}


def ed_value(text: str, key: str) -> float:
    """Value of the ElastoDyn line whose second token is ``key`` (``PreCone(1)``, ``HubRad``, ``RotSpeed``, ...)."""
    hits = [ln.split() for ln in text.splitlines() if len(ln.split()) >= 2 and ln.split()[1] == key]
    if len(hits) != 1:
        raise ValueError(f"{key} found on {len(hits)} lines")
    return float(hits[0][0])


# ---- AeroDyn node geometry and the load transfer to the hub ----------------------------------------------------------
def p_frame_positions(span, crv, swp, hub_rad: float, precone_deg: float) -> np.ndarray:
    """Reference node positions in the rotor-plane ``p`` system (x along the shaft, downwind; blade along +z): root at ``hub_rad`` along the coned axis plus ``(BlCrvAC, BlSwpAC, BlSpn)`` of the blade-root system, the
    root system being the ``p`` system rotated about y by the precone (``AeroDyn.f90:1319-1337``): ``x = crv cos(b) + zb sin(b)``, ``y = swp``, ``z = -crv sin(b) + zb cos(b)``, ``zb = span + hub_rad``."""
    b = np.radians(precone_deg)
    zb = np.asarray(span, float) + hub_rad
    xb = np.asarray(crv, float)
    return np.column_stack([xb * np.cos(b) + zb * np.sin(b), np.asarray(swp, float), -xb * np.sin(b) + zb * np.cos(b)])


def element_lengths(pos) -> np.ndarray:
    """Line2 element lengths ``|p_{j+1} - p_j|`` of the reference mesh (``det_jac = L / 2``, ``ModMesh.f90:2233``)."""
    return np.linalg.norm(np.diff(np.asarray(pos, float), axis=0), axis=1)


def lump_consistent(L, f) -> np.ndarray:
    """``Lump_Line2_to_Point`` (``ModMesh_Mapping.f90:5110-5111``): the per-unit-length load ``f`` (nodes on axis -2, components last) lumped on the nodes, ``F1 = L (2 f1 + f2) / 6``, ``F2 = L (f1 + 2 f2) / 6`` per element."""
    f = np.asarray(f, float)
    a = (np.asarray(L, float) / 6.0)[:, None]
    out = np.zeros_like(f)
    out[..., :-1, :] += a * (2.0 * f[..., :-1, :] + f[..., 1:, :])
    out[..., 1:, :] += a * (f[..., :-1, :] + 2.0 * f[..., 1:, :])
    return out


def rebuild_blade(pos, L, f, m) -> dict:
    """Per sample, the hub resultants of one blade about the shaft (x of the ``p`` system): ``thrust = sum F_x``; ``torque_force = sum (y F_z - z F_y)`` (the force resultant at the node positions, OUR nodal definition);
    ``torque_full`` adds the lumped distributed moment ``sum M_x`` (``Transfer_Loads_Point_to_Point``: ``M_hub = sum (p_i - p_hub) x F_i + sum M_i``; the +- ``pCrossf`` terms of ``Lump_Line2_to_Point`` cancel in the sum)."""
    pos = np.asarray(pos, float)
    F = lump_consistent(L, f)
    M = lump_consistent(L, m)
    t_force = (pos[:, 1] * F[..., 2] - pos[:, 2] * F[..., 1]).sum(axis=-1)
    return {"thrust": F[..., 0].sum(axis=-1), "torque_force": t_force, "torque_full": t_force + M[..., 0].sum(axis=-1)}


def rebuild_rotor(pos, L, f, m) -> dict:
    """``rebuild_blade`` summed over the blade axis (axis -3 of ``f``: samples, blades, nodes, components): ``RtAeroFxh`` / ``RtAeroMxh`` of the rotor, per sample."""
    r = rebuild_blade(pos, L, f, m)
    return {k: v.sum(axis=-1) for k, v in r.items()}


# ---- reading the output file -----------------------------------------------------------------------------------------
def node_channel(names, data, chan: str, nb: int, nn: int) -> np.ndarray:
    """Column block ``AB<b>N<nnn><chan>`` (AeroDyn node outputs carry the ``A`` prefix) of the run output as ``(samples, blades, nodes)``; ``KeyError`` if a column is missing."""
    ix = {k: i for i, k in enumerate(names)}
    cols = [[ix[f"AB{b}N{n:03d}{chan}"] for n in range(1, nn + 1)] for b in range(1, nb + 1)]
    return np.asarray(data)[:, cols]


def last_rev_mask(t, t_end: float = TMAX, t_rev: float = T_REV) -> np.ndarray:
    """The whole revolution ``(t_end - t_rev, t_end]`` (``S.window_mean``'s window, the read of T3 / T44 / T65)."""
    t = np.asarray(t, float)
    return (t > t_end - t_rev + 1e-9) & (t <= t_end + 1e-9)


def d_pp(flex: dict, rigid: dict) -> dict:
    """D1 (power), D2 (torque), D3 (thrust): flexible minus rigid in percent of the rigid value of the same channel; D1 falls back on the torque when no power is given (power = Omega torque)."""
    pw = "power" if "power" in flex and "power" in rigid else "torque"
    return {"D1": 100.0 * (flex[pw] / rigid[pw] - 1.0), "D2": 100.0 * (flex["torque"] / rigid["torque"] - 1.0), "D3": 100.0 * (flex["thrust"] / rigid["thrust"] - 1.0)}


def rebuild_gate(rebuilt: dict, channel: dict, d_limit: float = GATE_D_PP, abs_limit: float = GATE_ABS_PCT) -> dict:
    """H.2 test 2 gate: ``rebuilt`` and ``channel`` are ``{"flex": {"torque", "thrust"}, "rigid": {...}}`` window means.  PASS iff D2 and D3 of the rebuild are within ``d_limit`` pp of the channels' own AND every rebuilt
    value is within ``abs_limit`` % of its channel."""
    abs_pct = {f"{c}/{q}": 100.0 * (rebuilt[c][q] / channel[c][q] - 1.0) for c in CASES for q in ("torque", "thrust")}
    d_rb, d_ch = d_pp(rebuilt["flex"], rebuilt["rigid"]), d_pp(channel["flex"], channel["rigid"])
    d_miss = {k: d_rb[k] - d_ch[k] for k in ("D2", "D3")}
    max_abs, max_d = max(abs(v) for v in abs_pct.values()), max(abs(v) for v in d_miss.values())
    return {"abs_pct": abs_pct, "D_miss_pp": d_miss, "max_abs_pct": max_abs, "max_D_pp": max_d, "limits": {"D_pp": d_limit, "abs_pct": abs_limit}, "pass": bool(round(max_abs, 9) <= abs_limit and round(max_d, 9) <= d_limit)}


def classify_reading(d1: float, d3: float) -> dict:
    """H.2 test 2, as written: D1 within 0.25 of -3.26 -> aero response / definition (stop coupled runs for D1 / D2); within 0.2 of -4.36 -> hand-off artefact (audit the instrument, not the chain); else unresolved.
    D3 (predicted -11.25 +- 0.2 on the aero branch) is reported next to the branch; the stop rule reads D1."""
    near_aero = round(abs(d1 - AERO_D1), 9) <= AERO_TOL_D1
    near_art = round(abs(d1 - ARTEFACT_D1), 9) <= ARTEFACT_TOL_D1
    branch = "AERO_OR_DEFINITION" if near_aero else "HANDOFF_ARTEFACT" if near_art else "UNRESOLVED"
    return {"branch": branch, "D1": d1, "D3": d3, "D1_minus_aero": d1 - AERO_D1, "D1_minus_artefact": d1 - ARTEFACT_D1, "D3_minus_aero": d3 - AERO_D3, "D3_in_aero_window": bool(round(abs(d3 - AERO_D3), 9) <= AERO_TOL_D3)}


def control_vs_reference(twin: dict, ref: dict, limit_pct: float = CONTROL_PCT) -> dict:
    """The rigid twin's channel means against the same quantities of a stored reference run (``thrust`` / ``torque`` / ``power``): PASS iff every one is within ``limit_pct`` %; ``worst`` names the largest."""
    pct = {k: 100.0 * (twin[k] / ref[k] - 1.0) for k in ("thrust", "torque", "power")}
    worst = max(pct, key=lambda k: abs(pct[k]))
    return {"pct": pct, "worst": worst, "max_abs_pct": abs(pct[worst]), "limit_pct": limit_pct, "pass": bool(round(abs(pct[worst]), 9) <= limit_pct)}


def artefact_check(stvz, stvy, rr, omega: float = OMEGA, dt: float = DT) -> dict:
    """T44's lag ratio ``lambda`` (median over r/R >= 0.3 of ``(STVz / -STVy) / (Omega DT / 2)``): ~1 under tight coupling (``epsilon = Omega GammaPrime``), ~0 under loose coupling; ``vanishes`` iff |lambda| < 0.05."""
    lam = T44.lag_lambda(stvz, stvy, omega, dt, rr, R_MIN_RR)
    return {"lambda": lam, "vanishes": bool(abs(lam) < LAMBDA_VANISHES)}


def node_cone_deg(pos) -> np.ndarray:
    """Angle of the node path with the rotor-plane normal axis in the ``p`` system, ``atan2(dx, dz)`` of the local slope (central differences): the cone ``c`` of the annulus frame (precone included)."""
    pos = np.asarray(pos, float)
    return np.degrees(np.arctan2(np.gradient(pos[:, 0]), np.gradient(pos[:, 2])))


def kinematic_lag_ratio(pos, cone_deg, omega: float = OMEGA, dt: float = DT) -> np.ndarray:
    """What ``(STVz / -STVy) / (Omega DT / 2)`` is for a node that moves rigidly with the rotor and nothing else: the node velocity is ``Omega x p = Omega (0, -z, y)`` in the ``p`` system, the annulus frame (cone ``c``) has
    ``y`` tangential and ``z`` along the coned axis, so ``STVy = -Omega z`` and ``STVz = Omega y cos(c)``: the ratio is ``y cos(c) / z / (Omega DT / 2)``, the sweep term ``-Omega y sin(cone)`` of T44 section S5 (sweep offset ``y``)."""
    pos = np.asarray(pos, float)
    return pos[:, 1] * np.cos(np.radians(np.asarray(cone_deg, float))) / pos[:, 2] / (omega * dt / 2.0)


def artefact_check_kinematic(stvz, stvy, pos, rr, omega: float = OMEGA, dt: float = DT) -> dict:
    """POST HOC (README 5.2): T44's lag ratio net of the kinematic one of the node's own position, median over r/R >= 0.3; ``lambda_raw`` is the pre-set statistic, ``lambda_kin`` its rigid-body value for this geometry,
    ``lambda_net`` the artefact (tight coupling ~ 1, loose ~ 0); ``vanishes`` iff |lambda_net| < 0.05."""
    m = np.asarray(rr, float) >= R_MIN_RR
    raw = T44.lag_ratio(stvz, stvy, omega, dt)
    kin = kinematic_lag_ratio(pos, node_cone_deg(pos), omega, dt)
    net = float(np.median((raw - kin)[m]))
    return {"lambda_raw": float(np.median(raw[m])), "lambda_kin": float(np.median(kin[m])), "lambda_net": net, "vanishes": bool(abs(net) < LAMBDA_VANISHES)}


def field_imposed_check(theta_flex, theta_rigid, tw_ad) -> dict:
    """Information after the run: AeroDyn's own node twist change ``Theta_flex - Theta_rigid`` against the imposed ``tw_ad`` (degrees), largest miss and its node (0-based)."""
    miss = np.asarray(theta_flex, float) - np.asarray(theta_rigid, float) - np.asarray(tw_ad, float)
    k = int(np.argmax(np.abs(miss)))
    return {"max_abs_deg": float(abs(miss[k])), "worst_node": k}


# ---- deck edits ------------------------------------------------------------------------------------------------------
def add_node_outputs(text: str, names) -> str:
    """AeroDyn input with the node outputs of all three blades (``BldNd_BladesOut`` 3) and ``names`` added to the nodal OutList, each once (``T44.add_nodal_outputs``)."""
    return T44.add_nodal_outputs(T44.set_switch(text, "BldNd_BladesOut", str(BLADES)), names)


# ---- T80b: ours {dead, follower} x {forces + moment, forces only} (README section 8) ----------------------------------------
T80B_TOL_PP = 0.2  # the parent's pre-set: within 0.2 pp of AeroDyn's value (S5 / L185 (1) resolution)
GATE_R1_REL, GATE_R1_PP = 1e-9, 1e-6
GATE_R2_REL, GATE_R2_SWITCH = 1e-9, 1e-6
T68_INSTRUMENT = REPO / "logs/l5_twoway/t68/instrument_all.json"
T68_FOLLOW = REPO / "logs/l5_twoway/t68/instrument_follow.json"
T23_RIGID = REPO / "logs/l5_twoway/t23/rigid_cone_N20_t23.json"
MODES = ("dead", "follow")
MPS = ("mp", "no_mp")


def without_pitching_moment(project):
    """The projector's ``project`` with ``Mp`` set to None in the ``BEMResult`` it receives (``force_projection.py:1453-1459``: the moment about the strip centroid is then only ``-ac_offset x F_strip``, the force acts at the aerodynamic centre
    and nothing else); every other argument is passed on, the caller's result is not modified (T18's ``tools/l5_t18_loads.py:72`` precedent)."""

    def wrapped(bem_result, *args, **kwargs):
        return project(dataclasses.replace(bem_result, Mp=None), *args, **kwargs)

    return wrapped


def t80b_table(values: dict) -> dict:
    """``values[mode][mp][case]`` -> ``{torque, thrust}`` of rigid / flex (nodal rotor values) -> ``{mode: {mp: {D1, D3}}}`` with each cell's D taken between its OWN rigid and flexible values (the SAME definition, S5)."""
    return {m: {mp: {k: v for k, v in d_pp(cells["flex"], cells["rigid"]).items() if k in ("D1", "D3")} for mp, cells in by_mp.items()} for m, by_mp in values.items()}


def moment_share(torque_with_mp: float, torque_without_mp: float) -> float:
    """What the pitching moment adds to the torque, % of the torque without it."""
    return 100.0 * (torque_with_mp / torque_without_mp - 1.0)


def reading_t80b(a1_d1: float, a1_d3: float, a2_d1: float, b1: float, b2: float, b3: float, tol: float = T80B_TOL_PP) -> dict:
    """README 8.4: A1 = ours(follower, forces + moment), A2 = ours(follower, forces only); B1 / B2 = AeroDyn's D1 (forces + moment / forces only), B3 = its D3.  Within ``tol`` of all three -> P1_P2_EXPLAIN; both D1 cells in and D3 out ->
    P1_P2_DO_NOT_EXPLAIN_D3; exactly one D1 cell in -> ONE_D1_CELL; both D1 cells out -> NOT_EXPLAINED (the remainders are the aero-model difference, not attributed further)."""
    inn = lambda x, ref: bool(round(abs(x - ref), 9) <= tol)  # noqa: E731
    a1, a2, d3 = inn(a1_d1, b1), inn(a2_d1, b2), inn(a1_d3, b3)
    branch = ("P1_P2_EXPLAIN" if d3 else "P1_P2_DO_NOT_EXPLAIN_D3") if a1 and a2 else "ONE_D1_CELL" if a1 or a2 else "NOT_EXPLAINED"
    return {"branch": branch, "A1_D1_in": a1, "A2_D1_in": a2, "A1_D3_in": d3, "remainder_A1_D1": a1_d1 - b1, "remainder_A2_D1": a2_d1 - b2, "remainder_D3": a1_d3 - b3, "tol_pp": tol}


def replay_gates(meas: dict, stored: dict) -> dict:
    """README 8.2: G-R1 the Mp-as-produced cells reproduce the stored ones (rigid values 1e-9 relative, D1 / D3 of the dead and the follower field 1e-6 pp); G-R2 the switch acts and only on couples (thrust with and without Mp equal to
    1e-9 relative in every evaluation, the rigid torque differs by more than 1e-6 relative)."""
    rel = {k: meas["rigid_on"][k] / stored["rigid"][k] - 1.0 for k in ("power", "torque", "thrust")}
    dpp = {f"{m}/{k}": meas[f"D_{m}_on"][k] - stored[f"D_{m}"][k] for m in ("dead", "follow") for k in ("D1", "D3")}
    r1 = bool(max(abs(v) for v in rel.values()) <= GATE_R1_REL and max(abs(v) for v in dpp.values()) <= GATE_R1_PP)
    thr = meas["thrust_on_vs_off_rel"]
    r2 = bool(max(abs(v) for v in thr.values()) <= GATE_R2_REL and abs(meas["torque_rigid_on_vs_off_rel"]) > GATE_R2_SWITCH)
    return {"G-R1": {"rigid_rel": rel, "D_pp": dpp, "limits": {"rel": GATE_R1_REL, "pp": GATE_R1_PP}, "pass": r1},
            "G-R2": {"thrust_on_vs_off_rel": thr, "torque_rigid_on_vs_off_rel": meas["torque_rigid_on_vs_off_rel"], "limits": {"thrust_rel": GATE_R2_REL, "switch_rel": GATE_R2_SWITCH}, "pass": r2}}


# ---- jobs ------------------------------------------------------------------------------------------------------------
def _stamper():
    t0 = time.time()

    def stamp(msg: str) -> None:
        print(f"[{time.time() - t0:7.1f}s] {msg}", flush=True)

    return stamp


def run_field(a, stamp) -> dict:
    """The participant job (login node or ``sequana_cpu_dev``): the geometry the production participant of run 11790528 hands the BEM for the mean field, imported from the run's own snapshot (proof printed, exit 5 otherwise)."""
    import l5tw_t68_span as SP

    proof = {m: SP.import_proof(m, a.snap_src) for m in ("aeroelast", "_aeroelast", "aeroelast.solvers.bem.force_projection")}  # FIRST: the tools below edit sys.path
    import l5tw_t58_axial as T58
    import l5tw_t5_core as C5

    part, _cfg = T58.build_participant(a.run)
    xp = np.asarray(part._ref_coords, float)
    mz = np.load(a.means)
    idx = T58.match_nodes(xp, mz["X"])
    up0 = mz["U"][idx]
    fed = fed_channels(part, up0)
    sense = float(part._twist_mesh_to_bem)
    # G-T80a: the fed twist (mesh sense) at the T68 stations equals the stored production-ring profile of the same means (G-B0a limit 0.005 deg)
    prof = json.load(open(a.profiles))
    st = np.array(prof["stations"]["twist"], float)
    r_ref = np.asarray(part._ref_r, float)
    om_mesh = fed["tw_ad"] / sense
    mine = np.interp(st * C5.R_ROTOR, r_ref, om_mesh)
    stored = np.array(prof["twist"]["ours"]["production ring (skin_arc)"], float)
    gate = {"max_abs_deg": float(np.abs(mine - stored).max()), "limit_deg": 0.005, "stations_rR": st.tolist(), "mine": mine.tolist(), "stored": stored.tolist()}
    gate["pass"] = bool(gate["max_abs_deg"] <= gate["limit_deg"])
    stamp(f"G-T80a twist at the T68 stations vs profiles.json: max {gate['max_abs_deg']:.5f} deg (limit 0.005) pass {gate['pass']}")
    doc = {"config": {"run": str(a.run), "means": str(a.means), "src": proof, "sense_mesh_to_bem": sense, "n_strips": int(len(r_ref)), "note": "increments over the reference of what the participant hands the BEM, mean field, strips"},
           "strips": {k: np.asarray(v, float).tolist() for k, v in fed.items()}, "gate_T80a": gate,
           "tips": {"flap_m": float(fed["flap"][-1]), "edge_m": float(fed["edge"][-1]), "axial_m": float(fed["axial"][-1]), "tw_ad_deg": float(fed["tw_ad"][-1]), "z_last": float(fed["z"][-1])}}
    return doc


def run_replay(a, stamp) -> dict:
    """T80b job: the T68 static replay (participant of the run's own case on snap60, ``means.npz`` mean field at 24 azimuths of 15 deg, rotor = 3 x the single-blade mean, nodal resultants at ``X + U``, ``l5tw_t68_instrument.run_job``'s
    ``evaluate``) for {rigid, flexible} x {dead, follower} x {Mp as produced, Mp None}; follower = the T58 key on the participant (lambda 1), Mp None = ``without_pitching_moment`` on its projector."""
    import l5tw_t68_span as SP

    proof = {m: SP.import_proof(m, a.snap_src) for m in ("aeroelast", "_aeroelast", "aeroelast.solvers.bem.force_projection")}  # FIRST: the tools below edit sys.path
    import l5tw_t58_axial as T58
    import l5tw_t65_nodal as N65

    part, _cfg = T58.build_participant(a.run)
    xp = np.asarray(part._ref_coords, float)
    mz = np.load(a.means)
    up0 = mz["U"][T58.match_nodes(xp, mz["X"])]
    omega = float(json.load(open(T23_RIGID))["omega_rad_s"])
    azs = np.arange(0.0, 360.0, 15.0)
    project0 = part._projector.project

    def evaluate(up, collect: bool = False) -> dict:
        tq, th, mps = [], [], []
        for az in azs:
            part._partner_theta = np.radians(az)
            f, res = part._compute_forces(up)
            n = N65.nodal_resultants(xp, up, f)
            tq.append(n["torque"]), th.append(n["thrust"])
            if collect and getattr(res, "Mp", None) is not None:
                mps.append(np.asarray(res.Mp, float))
        out = {"values": N65.rotor_values(float(np.mean(tq)), float(np.mean(th)), omega)}
        if mps:
            out["Mp_mean_N_m_per_m"] = np.mean(mps, axis=0).tolist()
        return out

    values: dict = {}
    extra: dict = {}
    for mode in MODES:
        part._bem_cfg["deformed_load_direction"] = mode == "follow"
        for mp in MPS:
            part._projector.project = project0 if mp == "mp" else without_pitching_moment(project0)
            rigid = evaluate(np.zeros_like(up0), collect=True)
            flex = evaluate(up0, collect=True)
            values.setdefault(mode, {})[mp] = {"rigid": rigid["values"], "flex": flex["values"]}
            if mp == "mp" and mode == "dead":
                extra = {"Mp_mean_rigid": rigid.get("Mp_mean_N_m_per_m"), "Mp_mean_flex_dead": flex.get("Mp_mean_N_m_per_m")}
            stamp(f"{mode}/{mp}: rigid {rigid['values']} flex {flex['values']}")
    part._projector.project = project0
    part._bem_cfg["deformed_load_direction"] = False
    return {"config": {"run": str(a.run), "means": str(a.means), "src": proof, "azimuths_deg": azs.tolist(), "omega_rad_s": omega, "note": "static replay of the mean field; nodal definition (T65); follower = bem.deformed_load_direction lambda 1"},
            "values": values, "extra": extra}


def build_t80b(replay: dict, rebuild: dict) -> dict:
    """The T80b table, gates and reading from the replay json and T80's ``rebuild.json`` (AeroDyn on the same field)."""
    v = replay["values"]
    table = t80b_table(v)
    inst, fol = json.load(open(T68_INSTRUMENT)), json.load(open(T68_FOLLOW))
    stored = {"rigid": inst["rigid"]["fed"], "D_dead": {k: d_pp(inst["V0"]["fed"], inst["rigid"]["fed"])[k] for k in ("D1", "D3")}, "D_follow": {k: d_pp(fol["V0"]["fed"], fol["rigid"]["fed"])[k] for k in ("D1", "D3")}}
    meas = {"rigid_on": v["dead"]["mp"]["rigid"], "D_dead_on": table["dead"]["mp"], "D_follow_on": table["follow"]["mp"],
            "thrust_on_vs_off_rel": {f"{m}/{c}": v[m]["mp"][c]["thrust"] / v[m]["no_mp"][c]["thrust"] - 1.0 for m in MODES for c in ("flex", "rigid")},
            "torque_rigid_on_vs_off_rel": v["dead"]["mp"]["rigid"]["torque"] / v["dead"]["no_mp"]["rigid"]["torque"] - 1.0}
    gates = replay_gates(meas, stored)
    b1, b2, b3 = rebuild["D_channel"]["D1"], rebuild["D_rebuilt_force_only_nodal"]["D1"], rebuild["D_channel"]["D3"]
    reading = reading_t80b(table["follow"]["mp"]["D1"], table["follow"]["mp"]["D3"], table["follow"]["no_mp"]["D1"], b1, b2, b3)
    shares = {m: {c: moment_share(v[m]["mp"][c]["torque"], v[m]["no_mp"][c]["torque"]) for c in ("rigid", "flex")} for m in MODES}
    aero_shares = {c: moment_share(rebuild["values"]["rebuilt_full"][c]["torque"], rebuild["values"]["rebuilt_force_only"][c]["torque"]) for c in ("rigid", "flex")}
    return {"AeroDyn_same_field": {"D1_forces_moment": b1, "D1_forces_only": b2, "D3": b3}, "ours": table, "values": v, "gates": gates, "reading": reading, "moment_share_pct_of_torque": {"ours": shares, "AeroDyn": aero_shares}, "stored": stored}


def cmd_t80b_replay(a) -> int:
    stamp = _stamper()
    doc = run_replay(a, stamp)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"wrote {a.out}")
    return 0


def cmd_t80b_table(a) -> int:
    doc = build_t80b(json.load(open(a.replay)), json.load(open(a.rebuild)))
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("AeroDyn_same_field", "ours", "gates", "reading", "moment_share_pct_of_torque")}, indent=1))
    return 0


def _t31():
    import l5tw_t31_openfast_twin as T31

    return T31


def cmd_decks(a) -> int:
    T31 = _t31()
    field_doc = json.load(open(a.field))
    blade_src = (T31.COMMON / "IEA-15-240-RWT_AeroDyn15_blade.dat").read_text()
    nodes = ad_blade_nodes(blade_src)
    strips = {k: np.asarray(v, float) for k, v in field_doc["strips"].items()}
    zero = {k: np.zeros_like(nodes["z"]) for k in ("flap", "edge", "axial", "tw_ad")}
    fields = {"flex": {"z": nodes["z"], **{k: v for k, v in strips_to_ad_field(nodes["z"], strips).items() if k != "z"}}, "rigid": {"z": nodes["z"], **zero}}
    rep = {}
    for case, f in fields.items():
        d = RUNDIR / case
        d.mkdir(parents=True, exist_ok=True)
        txt, info = T31.ad_blade_text(blade_src, f, 1, 1, "ad", 1)
        (d / "IEA-15-240-RWT_AeroDyn15_blade.dat").write_text(txt)
        (d / "BeamDyn.dat").write_text(T31.bd_main_text((T31.RIGID / "BeamDyn.dat").read_text(), f, 1, 1, 1))
        for fn, src in (("IEA-15-240-RWT_BeamDyn_blade.dat", T31.RIGID), ("ElastoDyn.dat", T31.RIGID), ("AeroDyn15.dat", None), ("run.fst", T31.RIGID)):
            t = (T31.AD_FLEX_DECK if src is None else src / fn).read_text().replace("../common/", f"{T31.COMMON}/")
            if fn == "AeroDyn15.dat":
                t = t.replace(f"{T31.COMMON}/IEA-15-240-RWT_AeroDyn15_blade.dat", "IEA-15-240-RWT_AeroDyn15_blade.dat")
                t = add_node_outputs(t, NODE_CHANNELS)
            if fn == "run.fst":
                t = re.sub(r'"ES10\.3E2"(\s+OutFmt)', r'"ES14.6E3"\1', t)
                for key, val in (("ModCoupling", "1"), ("TStart", f"{T_START_OUT}")):
                    t = T44.set_switch(t, key, val)
            (d / fn).write_text(t)
        rep[case] = {"AD_blade_tip": {k: float(v) for k, v in info.items()}, "field_tip": {k: float(f[k][-1]) for k in ("flap", "edge", "axial", "tw_ad")}, "field_max_abs": {k: float(np.abs(f[k]).max()) for k in ("flap", "edge", "axial", "tw_ad")}}
        print(case, rep[case]["AD_blade_tip"], rep[case]["field_tip"])
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "decks.json").write_text(json.dumps(rep, indent=1) + "\n")
    return 0


def cmd_run(a) -> int:
    T31 = _t31()
    for case in a.cases:
        d = RUNDIR / case
        subprocess.run(["bash", "-c", f"ulimit -t 3600; nice {T31.OPENFAST} run.fst > run.log 2>&1"], cwd=d, check=False)
        tail = (d / "run.log").read_text().strip().splitlines()[-3:] if (d / "run.log").exists() else ["no log"]
        print(case, " | ".join(t.strip() for t in tail))
    return 0


def case_data(case: str, run_dir: Path = RUNDIR) -> dict:
    """Everything one twin gives: window means of the channels, the rebuilt resultants, the geometry used, the lag check."""
    d = run_dir / case
    names, data = S.read_fast_out(d / "run.out")
    t = data[:, names.index("Time")]
    win = last_rev_mask(t)
    prev = (t > TMAX - 2.0 * T_REV + 1e-9) & (t <= TMAX - T_REV + 1e-9)
    ix = {k: i for i, k in enumerate(names)}
    nodes = ad_blade_nodes((d / "IEA-15-240-RWT_AeroDyn15_blade.dat").read_text())
    ed = (d / "ElastoDyn.dat").read_text()
    pos = p_frame_positions(nodes["z"], nodes["crv"], nodes["swp"], ed_value(ed, "HubRad"), ed_value(ed, "PreCone(1)"))
    L = element_lengths(pos)
    nn = len(nodes["z"])
    f = np.stack([node_channel(names, data, c, BLADES, nn) for c in ("Fxp", "Fyp", "Fzp")], axis=-1)
    m = np.stack([node_channel(names, data, c, BLADES, nn) for c in ("Mxp", "Myp", "Mzp")], axis=-1)
    rb = rebuild_rotor(pos, L, f[win], m[win])
    chan = {c: float(data[win, ix[c]].mean()) for c in RT_CHANNELS}
    steady = {c: T44.steadiness(t, data[:, ix[c]], TMAX, T_REV) for c in RT_CHANNELS[:2]}
    stvz, stvy = node_channel(names, data, "STVz", BLADES, nn)[win, 0].mean(axis=0), node_channel(names, data, "STVy", BLADES, nn)[win, 0].mean(axis=0)
    rr = (nodes["z"] + HUB) / (nodes["z"][-1] + HUB)
    lag = artefact_check(stvz, stvy, rr)
    lag_net = artefact_check_kinematic(stvz, stvy, pos, rr)
    orient = {c: node_channel(names, data, c, BLADES, nn)[win, 0].mean(axis=0).tolist() for c in ("Theta", "Curve", "Toe")}
    mean_prev = {c: float(data[prev, ix[c]].mean()) for c in RT_CHANNELS}
    return {"channel": {"thrust": chan["RtAeroFxh"], "torque": chan["RtAeroMxh"], "power": chan["RtAeroPwr"]},
            "rebuilt_full": {"thrust": float(rb["thrust"].mean()), "torque": float(rb["torque_full"].mean())}, "rebuilt_force": {"thrust": float(rb["thrust"].mean()), "torque": float(rb["torque_force"].mean())},
            "steady": steady, "n_window": int(win.sum()), "t_end": float(t[-1]), "drift_prev_pct": {c: 100.0 * (chan[c] / mean_prev[c] - 1.0) for c in RT_CHANNELS}, "lag": lag, "lag_posthoc_kinematic": lag_net, "orientation_deg": orient,
            "geometry": {"z_span": nodes["z"].tolist(), "pos_p": pos.tolist(), "L": L.tolist(), "sum_L": float(L.sum()), "sum_dspan": float(np.diff(nodes["z"]).sum()), "precone_deg": ed_value(ed, "PreCone(1)"), "hub_rad": ed_value(ed, "HubRad")}}


def reference_channels(path: Path) -> dict:
    """Window means (last whole revolution) of ``RtAeroFxh`` / ``RtAeroMxh`` / ``RtAeroPwr`` of a stored run output."""
    names, data = S.read_fast_out(path)
    win = last_rev_mask(data[:, names.index("Time")])
    return {q: float(data[win, names.index(c)].mean()) for q, c in (("thrust", "RtAeroFxh"), ("torque", "RtAeroMxh"), ("power", "RtAeroPwr"))}


def build_rebuild(flex: dict, rigid: dict) -> dict:
    """Gate, D tables (channels, rebuilt full, rebuilt force-only = our nodal definition) and the pre-set reading, from the two ``case_data`` documents."""
    ch = {"flex": flex["channel"], "rigid": rigid["channel"]}
    full = {"flex": flex["rebuilt_full"], "rigid": rigid["rebuilt_full"]}
    force = {"flex": flex["rebuilt_force"], "rigid": rigid["rebuilt_force"]}
    gate = rebuild_gate(full, ch)
    d_ch, d_full, d_force = d_pp(ch["flex"], ch["rigid"]), d_pp(full["flex"], full["rigid"]), d_pp(force["flex"], force["rigid"])
    doc = {"gate_rebuild": gate, "D_channel": d_ch, "D_rebuilt_full": d_full, "D_rebuilt_force_only_nodal": d_force,
           "values": {"channel": ch, "rebuilt_full": full, "rebuilt_force_only": force},
           "gate_lag": {c: d["lag"] for c, d in (("flex", flex), ("rigid", rigid))}, "gate_lag_posthoc_kinematic": {c: d["lag_posthoc_kinematic"] for c, d in (("flex", flex), ("rigid", rigid))}}
    doc["reading_primary_channels"] = classify_reading(d_ch["D1"], d_ch["D3"])
    doc["reading_secondary_nodal"] = classify_reading(d_force["D1"], d_force["D3"])
    return doc


def cmd_rebuild(a) -> int:
    flex, rigid = case_data("flex", a.rundir), case_data("rigid", a.rundir)
    doc = build_rebuild(flex, rigid)
    ref = LOOSE_REF / "rigid/run.out"
    doc["control_rigid_vs_T44_loose_reference"] = control_vs_reference(rigid["channel"], reference_channels(ref)) | {"reference": str(ref)} if ref.exists() else {"pass": None, "reference": str(ref), "note": "reference run output not found"}
    nodes = ad_blade_nodes((T31_COMMON / "IEA-15-240-RWT_AeroDyn15_blade.dat").read_text())
    tw_nodes = strips_to_ad_field(nodes["z"], {k: np.asarray(v, float) for k, v in json.load(open(a.field))["strips"].items()})["tw_ad"]
    doc["field_imposed_Theta"] = field_imposed_check(flex["orientation_deg"]["Theta"], rigid["orientation_deg"]["Theta"], tw_nodes)
    doc["cases"] = {"flex": {k: v for k, v in flex.items() if k != "geometry"}, "rigid": {k: v for k, v in rigid.items() if k != "geometry"}}
    doc["geometry"] = {"flex": flex["geometry"], "rigid": rigid["geometry"]}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "rebuild.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("gate_rebuild", "D_channel", "D_rebuilt_full", "D_rebuilt_force_only_nodal", "gate_lag", "gate_lag_posthoc_kinematic", "control_rigid_vs_T44_loose_reference", "field_imposed_Theta", "reading_primary_channels", "reading_secondary_nodal")}, indent=1))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    fl = sub.add_parser("field", help="the participant job")
    fl.add_argument("--run", type=Path, required=True)
    fl.add_argument("--means", type=Path, default=REPO / "logs/l5_twoway/t64/long/means.npz")
    fl.add_argument("--profiles", type=Path, default=REPO / "logs/l5_twoway/t68/profiles.json")
    fl.add_argument("--snap-src", required=True, help="the src directory of the run's own snapshot: aeroelast must be imported from under it (exit 5 otherwise)")
    fl.add_argument("--out", type=Path, default=OUT / "field.json")
    dk = sub.add_parser("decks")
    dk.add_argument("--field", type=Path, default=OUT / "field.json")
    rn = sub.add_parser("run")
    rn.add_argument("cases", nargs="+", choices=CASES)
    rb = sub.add_parser("rebuild")
    rb.add_argument("--rundir", type=Path, default=RUNDIR)
    rb.add_argument("--field", type=Path, default=OUT / "field.json")
    rp = sub.add_parser("replay", help="T80b job: the static replay with and without Mp, dead and follower")
    rp.add_argument("--run", type=Path, required=True)
    rp.add_argument("--means", type=Path, default=REPO / "logs/l5_twoway/t64/long/means.npz")
    rp.add_argument("--snap-src", required=True)
    rp.add_argument("--out", type=Path, default=OUT / "t80b_replay.json")
    tb = sub.add_parser("t80b", help="T80b table, gates and reading from the replay json and rebuild.json (login node)")
    tb.add_argument("--replay", type=Path, default=OUT / "t80b_replay.json")
    tb.add_argument("--rebuild", type=Path, default=OUT / "rebuild.json")
    tb.add_argument("--out", type=Path, default=OUT / "t80b.json")
    a = ap.parse_args(argv)
    if a.cmd == "replay":
        return cmd_t80b_replay(a)
    if a.cmd == "t80b":
        return cmd_t80b_table(a)
    if a.cmd == "field":
        stamp = _stamper()
        doc = run_field(a, stamp)
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc, indent=1) + "\n")
        stamp(f"wrote {a.out}")
        return 0
    return {"decks": cmd_decks, "run": cmd_run, "rebuild": cmd_rebuild}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
