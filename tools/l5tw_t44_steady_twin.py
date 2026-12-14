"""L5 two-way T44 (S18, S5): mechanism of the aero-model gap of T31 -- the OpenFAST rigid twins repeated with one AeroDyn switch changed (UA_Mod 3 -> 0; Skew_Mod, AoA34 only if the criterion says so).

The criterion is written in ``logs/l5_twoway/t44/README.md`` sections 1-4 BEFORE any run; the constants and ``classify`` below implement it and nothing else.

    scripts/aeroenv.sh python tools/l5tw_t44_steady_twin.py decks <variant>               # copy the T31 decks of the variant's cases, edit ONE line of AeroDyn15.dat, check it (V1)
    scripts/aeroenv.sh python tools/l5tw_t44_steady_twin.py run <variant> [case ...]      # OpenFAST (binary of the variant), ~1.7 min per case; SLURM when several run together
    scripts/aeroenv.sh python tools/l5tw_t44_steady_twin.py means                          # steadiness + means of every run found -> logs/l5_twoway/t44/means.json
    scripts/aeroenv.sh python tools/l5tw_t44_steady_twin.py compare                        # gaps, V1-V4, classification -> gap.json, table.md   (no BEM rerun: ours = stored T31 numbers)
    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> PYTHONPATH=<snap>/src:$PWD python tools/l5tw_t44_steady_twin.py strips <variant> <case> [...]   # T31 cmd_strips on the variant's run dir
    scripts/aeroenv.sh python tools/l5tw_t44_steady_twin.py where <variant> <case> [...]    # regional gap before / after + AoA change -> where.json

Everything not named here is imported from ``tools/l5tw_t31_openfast_twin.py`` (CASES, rotor_means window, cmd_strips); nothing of logs/l5_twoway/t31 or of the T31 tools is written.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from itertools import zip_longest
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))

SCRATCH = Path(os.environ.get("SCRATCH", ""))
RUNDIR = SCRATCH / "l5_twoway/t44"
T31_RUNDIR = SCRATCH / "l5_twoway/t31"
T31_OUT = REPO / "logs/l5_twoway/t31"
OUT = REPO / "logs/l5_twoway/t44"

# ---- pre-set constants (README sections 1-2; never tuned after a result) -------------------------------------------
BAND_PP = 0.2  # S6 / L91 delta scale
STEADY_LIMIT_PCT = 0.02  # V3: std / mean and last-vs-previous revolution, RtAeroFxh and RtAeroPwr
REPEAT_PCT = 0.01  # V2: UA 3 repeat of r0 vs the stored T31 means, per channel (%)
REPEAT_PP = 0.03  # V2 / V4: the 4-digit resolution of T31 (pp)
BINARY_TOL_PP = 0.03  # V4
OUTBOARD_SHARE = 0.9  # "flap channel" location: share of the gap change in r/R >= 0.5
T_REV = 60.0 / 7.56
TMAX = 60.0
KEY = {"thrust": "RtAeroFxh", "torque": "RtAeroMxh", "power": "RtAeroPwr"}
QS = ("thrust", "power")
DECK_FILES = ("AeroDyn15.dat", "BeamDyn.dat", "IEA-15-240-RWT_AeroDyn15_blade.dat", "IEA-15-240-RWT_BeamDyn_blade.dat", "ElastoDyn.dat", "run.fst")


def binaries() -> dict[str, Path]:
    """``t31``: the binary the T31 twins ran with (``T4.OPENFAST``, single precision, README section 1); ``dp``: the double-precision build, a control only."""
    return {"t31": SCRATCH / "conda-envs/openfast/bin/openfast", "dp": SCRATCH / "openfast-5.0.0-dp/bin/openfast"}


def variants() -> dict[str, dict]:
    """Run table: edits to AeroDyn15.dat of the T31 deck (one switch at most), cases, binary."""
    return {
        "ua0": {"edits": [("UA_Mod", "0")], "cases": ["r0", "r1", "r2", "s_flap"], "binary": "t31"},
        "ua3_rep": {"edits": [], "cases": ["r0", "r2"], "binary": "t31"},
        "ua0_dp": {"edits": [("UA_Mod", "0")], "cases": ["r0", "r2"], "binary": "dp"},
        "skew0": {"edits": [("Skew_Mod", "0")], "cases": ["r0", "r2"], "binary": "t31"},
        "aoa34f": {"edits": [("AoA34", "False")], "cases": ["r0", "r2"], "binary": "t31"},
        "nosweep": {"edits": [], "blade_edit": "zero_sweep", "cases": ["r0", "r1", "r2"], "binary": "t31"},  # S6: AeroDyn blade file without its reference sweep
        "nosweep_ch": {"edits": [], "blade_edit": "zero_sweep", "outputs_add": NODAL_EXTRA, "cases": ["r0", "r2"], "binary": "t31"},  # part 3: the S6 twins with the nodal VUnd / VDis / STV channels
        "nosweep_ch_tilt0": {"edits": [], "ed_edits": [("ShftTilt", "0.0")], "blade_edit": "zero_sweep", "outputs_add": NODAL_EXTRA, "cases": ["r2"], "binary": "t31"},  # and the shaft tilt set to 0
        "nosweep_ch_dt005": {"edits": [], "blade_edit": "zero_sweep", "outputs_add": NODAL_EXTRA, "fst_edits": [("DT", "0.005")], "cases": ["r0", "r1", "r2"], "binary": "t31"},  # part 4 A
        "nosweep_ch_dt0025": {"edits": [], "blade_edit": "zero_sweep", "outputs_add": NODAL_EXTRA, "fst_edits": [("DT", "0.0025")], "cases": ["r0", "r1", "r2"], "binary": "t31"},
        "ref_dt010": {"src": "t3", "link_common": True, "edits": [], "fst_edits": [("OutFmt", '"ES14.6E3"')], "cases": ["flex", "rigid"], "binary": "t31"},  # part 4 C: the T3 references, control at DT 0.01 (output format only)
        "ref_dt005": {"src": "t3", "link_common": True, "edits": [], "fst_edits": [("DT", "0.005"), ("OutFmt", '"ES14.6E3"')], "cases": ["flex", "rigid"], "binary": "t31"},
        "ref_dt0025": {"src": "t3", "link_common": True, "edits": [], "fst_edits": [("DT", "0.0025"), ("OutFmt", '"ES14.6E3"')], "cases": ["flex", "rigid"], "binary": "t31"},
        "ref_dt00125": {"src": "t3", "link_common": True, "edits": [], "fst_edits": [("DT", "0.00125"), ("DT_Out", "0.005"), ("OutFmt", '"ES14.6E3"')], "cases": ["flex", "rigid"], "binary": "t31"},  # part 5 item 1
        "ref_dt000625": {"src": "t3", "link_common": True, "edits": [], "fst_edits": [("DT", "0.000625"), ("DT_Out", "0.005"), ("OutFmt", '"ES14.6E3"')], "cases": ["flex", "rigid"], "binary": "t31"},
        "ref_loose010": {"src": "t3", "link_common": True, "edits": [], "fst_edits": [("ModCoupling", "1"), ("OutFmt", '"ES14.6E3"')], "cases": ["flex", "rigid"], "binary": "t31"},  # part 5 item 1b: loose coupling
        "ref_loose005": {"src": "t3", "link_common": True, "edits": [], "fst_edits": [("ModCoupling", "1"), ("DT", "0.005"), ("OutFmt", '"ES14.6E3"')], "cases": ["flex", "rigid"], "binary": "t31"},
        "nosweep_ch_rho05": {"edits": [], "blade_edit": "zero_sweep", "outputs_add": NODAL_EXTRA, "fst_edits": [("RhoInf", "0.5")], "cases": ["r0", "r2"], "binary": "t31"},  # part 5 item 2 (a)
        "nosweep_ch_edonly": {"edits": [], "blade_edit": "zero_sweep", "outputs_add": NODAL_EXTRA, "fst_edits": [("CompElast", "1")], "cases": ["r0"], "binary": "t31"},  # (b)
        "nosweep_ch_loose": {"edits": [], "blade_edit": "zero_sweep", "outputs_add": NODAL_EXTRA, "fst_edits": [("ModCoupling", "1")], "cases": ["r0"], "binary": "t31"},  # (c)
        "nosweep_wake0": {"edits": [("Wake_Mod", "0")], "blade_edit": "zero_sweep", "cases": ["r0", "r1", "r2"], "binary": "t31"},  # S8: and no induction at all
    }


# ---- pure functions ------------------------------------------------------------------------------------------------
def set_switch(text: str, key: str, value: str) -> str:
    """AeroDyn input ``text`` with the value of the line whose second token is ``key`` replaced (column of the key and the comment kept); exactly one such line, and a real change."""
    lines = text.splitlines(keepends=True)
    hits = [i for i, ln in enumerate(lines) if len(ln.split()) >= 2 and ln.split()[1] == key]
    if len(hits) != 1:
        raise ValueError(f"key {key!r} not found exactly once: found on {len(hits)} lines")
    ln = lines[hits[0]]
    old = ln.split()[0]
    if old == value:
        raise ValueError(f"{key} is already {value}")
    col = ln.index(key)
    lines[hits[0]] = value.ljust(col) + ln[col:] if len(value) < col else value + " " + ln[col:]
    return "".join(lines)


def zero_sweep_column(text: str) -> str:
    """AeroDyn blade file with the ``BlSwpAC`` column (third) of the node rows set to 0.0; every other token is kept as written (T31's node-row layout: header ``BlSpn`` + 2 lines, ``NumBlNds`` rows)."""
    lines = text.splitlines(keepends=True)
    h = next((i for i, ln in enumerate(lines) if ln.split()[:1] == ["BlSpn"]), None)
    if h is None:
        raise ValueError("BlSpn header not found")
    n = next(int(ln.split()[0]) for ln in lines if "NumBlNds" in ln and ln.split()[0].lstrip("-").isdigit())
    rows = lines[h + 2 : h + 2 + n]
    if len(rows) != n or any(len(r.split()) < 6 for r in rows):
        raise ValueError(f"NumBlNds {n} does not match the node rows of the file")
    if all(float(r.split()[2]) == 0.0 for r in rows):
        raise ValueError("the sweep column is already zero")
    for k, r in enumerate(rows):
        t = r.split()
        t[2] = "0.000000000000000e+00"
        lines[h + 2 + k] = " " + "  ".join(t) + "\n"
    return "".join(lines)


def differing_lines(a: str, b: str) -> list[int]:
    """1-based numbers of the lines that differ between ``a`` and ``b`` (a missing line counts as different)."""
    return [i for i, (x, y) in enumerate(zip_longest(a.splitlines(), b.splitlines()), 1) if x != y]


def steadiness(t, y, t_end: float, t_rev: float) -> dict:
    """Last revolution ``(t_end - t_rev, t_end]`` against the previous one: means, ``std_pct`` (std / mean of the last) and ``drift_pct`` (last minus previous, % of the last mean)."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    if t.min() > t_end - 2.0 * t_rev + 1e-9:
        raise ValueError("no previous revolution in the record")
    m1 = (t > t_end - t_rev + 1e-9) & (t <= t_end + 1e-9)
    m0 = (t > t_end - 2.0 * t_rev + 1e-9) & (t <= t_end - t_rev + 1e-9)
    last, prev = float(y[m1].mean()), float(y[m0].mean())
    return {"mean_last": last, "mean_prev": prev, "std_pct": 100.0 * float(y[m1].std()) / last, "drift_pct": 100.0 * (last - prev) / last, "n": int(m1.sum())}


def steady_ok(s: dict) -> bool:
    """V3 for one channel."""
    return abs(s["std_pct"]) <= STEADY_LIMIT_PCT and abs(s["drift_pct"]) <= STEADY_LIMIT_PCT


def pct(x: float, ref: float) -> float:
    return 100.0 * (x / ref - 1.0)


def gap_pp(ours_delta_pct: float, ad_delta_pct: float) -> float:
    """T31 convention: ours minus AeroDyn, each delta in % of its own rigid."""
    return ours_delta_pct - ad_delta_pct


def classify(g3: dict, g0: dict, band: float = BAND_PP) -> dict:
    """README section 2: REMOVED (|G0| <= band, thrust and power), INVARIANT (|G0 - G3| < band, both), else PARTIAL; ``D`` = G0 - G3 and ``fraction`` = D / (-G3) per quantity."""
    d = {q: g0[q] - g3[q] for q in QS}
    if all(abs(round(g0[q], 9)) <= band for q in QS):
        v = "REMOVED"
    elif all(abs(round(d[q], 9)) < band for q in QS):
        v = "INVARIANT"
    else:
        v = "PARTIAL"
    return {"verdict": v, "D": d, "fraction": {q: d[q] / -g3[q] for q in QS}}


def combine(verdicts: dict) -> str:
    """The classification of r2 and r1 must agree, otherwise NOT DECIDED (README section 2)."""
    vs = set(verdicts.values())
    return vs.pop() if len(vs) == 1 else "NOT DECIDED"


def repeat_ok(stored_abs: dict, new_abs: dict, stored_delta: dict, new_delta: dict) -> dict:
    """V2: the UA 3 repeat of r0 reproduces the stored absolute means (<= REPEAT_PCT per channel) and r2's delta the stored one (<= REPEAT_PP)."""
    a = {q: 100.0 * abs(new_abs[q] / stored_abs[q] - 1.0) for q in QS}
    d = {q: abs(new_delta[q] - stored_delta[q]) for q in QS}
    return {"ok": all(a[q] <= REPEAT_PCT for q in QS) and all(round(d[q], 9) <= REPEAT_PP for q in QS), "abs_pct": a, "delta_pp": d}


def binary_ok(g_a: dict, g_b: dict) -> bool:
    """V4: the two binaries give the same r2 gap within BINARY_TOL_PP in thrust and power."""
    return all(round(abs(g_a[q] - g_b[q]), 9) <= BINARY_TOL_PP for q in QS)


def outboard_share(regions, before, after) -> dict:
    """Change of the per-region thrust gap (after - before, pp) and its share in the regions with lo >= 0.5; ``share`` is None when nothing changed."""
    ch = [a - b for a, b in zip(after, before, strict=True)]
    tot = float(sum(ch))
    out = float(sum(c for (lo, _hi), c in zip(regions, ch, strict=True) if lo >= 0.5 - 1e-12))
    return {"changes": ch, "total_change": tot, "outboard_change": out, "share": None if abs(tot) < 1e-12 else out / tot}


# ---- part 2 constants and pure functions (README section 5) ---------------------------------------------------------
STATION_TOL_M = 0.05  # S0: same station if |dr|, |dz_az|, |dx| <= 5 cm
MIRROR_TOL_PP = 1e-6  # S1
SHARE_CARRIES = (0.8, 1.2)  # S3: median share of the AoA-change difference carried by the induction swap
SHARE_NOT = 0.2
EPS_MIN_DEG = 0.01  # strips with a smaller |eps| carry no share
ALPHA_RECON_TOL_DEG = 0.01  # S3 readability: reconstruction vs measured AoA change
DT_SCALE_PROP_TOL = 0.02  # part 4 rule A(ii): STVz proportional to DT within 2 %
DELTA_SCALE_PP = 0.2  # part 4 rule C: scale of the flexible-minus-rigid deltas
OTHER_SCALE_REL = 0.01  # part 4 rule C: relative scale of every other reference quantity
DT_LEVELS = (0.01, 0.005, 0.0025)
DT_LEVELS_5 = (0.01, 0.005, 0.0025, 0.00125)
T3_FILES = ("AeroDyn15.dat", "BeamDyn.dat", "ElastoDyn.dat", "IEA-15-240-RWT_BeamDyn_blade.dat", "run.fst")
TOL_R = 3e-4  # part 3 rule: m/s, README section 9 (stored outputs fix R to ~1e-4 m/s)
R_MIN_RR = 0.3
NODAL_EXTRA = ["VUndx", "VUndy", "VDisx", "VDisy", "VDisz", "STVx", "STVy", "STVz"]  # AeroDyn nodal channels added to the part-3 twins (outputs only)
REGIONS = ((0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 0.9), (0.9, 1.0))  # as T31


def ad_node_position(hub: float, span, crv, precone_up_deg: float):
    """``(x_down, z_plane)`` of AeroDyn nodes in CCBlade's physical frame (x downwind, precone > 0 = tip upwind): ``r = hub + span``, ``x = -r sin(pc) + crv cos(pc)``, ``z = r cos(pc) + crv sin(pc)``."""
    pc = np.radians(precone_up_deg)
    r = hub + np.asarray(span, float)
    c = np.asarray(crv, float)
    return -r * np.sin(pc) + c * np.cos(pc), r * np.cos(pc) + c * np.sin(pc)


def station_report(a, b, rr, tol: float = STATION_TOL_M) -> dict:
    """Offsets ``a - b`` [m] per strip; failures counted overall and for r/R >= 0.5 (the strips the flap-channel gap lives on)."""
    d = np.asarray(a, float) - np.asarray(b, float)
    bad = np.abs(d) > tol
    out = np.asarray(rr, float) >= 0.5
    bad_out = np.nonzero(bad & out)[0].tolist()
    return {"offset_m": d.tolist(), "max_abs_m": float(np.max(np.abs(d))), "bad_all": np.nonzero(bad)[0].tolist(), "bad_outboard": bad_out, "ok_outboard": not bad_out}


def flow_angle_deg(vx0, vy0, a, ap):
    """CCBlade's flow angle from the UN-induced components: ``atan2(Vx (1 - a), Vy (1 + a'))`` [deg]."""
    return np.degrees(np.arctan2(np.asarray(vx0) * (1.0 - np.asarray(a)), np.asarray(vy0) * (1.0 + np.asarray(ap))))


def alpha_deg(vx0, vy0, a, ap, theta_deg):
    return flow_angle_deg(vx0, vy0, a, ap) - np.asarray(theta_deg)


def inflow_from_outputs(w, alpha, theta_deg, a, ap):
    """Un-induced ``(Vx0, Vy0)`` from the mean outputs of a code: ``phi = alpha + theta``, ``Vx = W sin(phi) / (1 - a)``, ``Vy = W cos(phi) / (1 + a')``."""
    phi = np.radians(np.asarray(alpha, float) + np.asarray(theta_deg, float))
    return np.asarray(w) * np.sin(phi) / (1.0 - np.asarray(a)), np.asarray(w) * np.cos(phi) / (1.0 + np.asarray(ap))


def alpha_swaps(inflow_o: dict, inflow_a: dict, ind_o: dict, ind_a: dict, theta_o: dict, theta_a: dict) -> dict:
    """AoA change (``r2 - r0``) of the code O (ours) and A (AeroDyn) and its split: ``eps = d_alpha_O - d_alpha_A = eps_ind + eps_inflow + eps_twist``.

    ``d_phi(inflow, induction)`` is the change of the flow angle for each of the four (inflow, induction) combinations; the induction / inflow parts are the mean of the two swap orders (exact identity);
    ``eps_twist`` is the change of the twist handed to each code (``alpha = phi - theta``).  ``theta_*`` are dicts ``{"r0": ..., "r2": ...}`` in degrees.
    """

    def dphi(inf, ind):
        return flow_angle_deg(*inf["r2"], *ind["r2"]) - flow_angle_deg(*inf["r0"], *ind["r0"])

    oo, aa, oa, ao = dphi(inflow_o, ind_o), dphi(inflow_a, ind_a), dphi(inflow_o, ind_a), dphi(inflow_a, ind_o)
    dth_o = np.asarray(theta_o["r2"]) - np.asarray(theta_o["r0"])
    dth_a = np.asarray(theta_a["r2"]) - np.asarray(theta_a["r0"])
    eps_ind = 0.5 * ((oo - oa) + (ao - aa))
    eps_inflow = 0.5 * ((oo - ao) + (oa - aa))
    eps_twist = -(dth_o - dth_a)
    eps = eps_ind + eps_inflow + eps_twist
    share = np.where(np.abs(eps) < 1e-12, np.nan, eps_ind / np.where(np.abs(eps) < 1e-12, 1.0, eps))
    return {"d_alpha_O": oo - dth_o, "d_alpha_A": aa - dth_a, "eps": eps, "eps_ind": eps_ind, "eps_inflow": eps_inflow, "eps_twist": eps_twist, "share": share}


def share_verdict(share, eps, eps_min: float = EPS_MIN_DEG) -> dict:
    """S3 verdict on the median share over strips with |eps| >= ``eps_min`` deg: CARRIES / DOES NOT / PARTIAL / NO DATA."""
    s, e = np.asarray(share, float), np.asarray(eps, float)
    m = np.isfinite(s) & (np.abs(e) >= eps_min)
    if not m.any():
        return {"verdict": "NO DATA", "n": 0, "median": None}
    med = float(np.median(s[m]))
    if SHARE_CARRIES[0] <= med <= SHARE_CARRIES[1]:
        v = "CARRIES"
    elif abs(med) <= SHARE_NOT:
        v = "DOES NOT"
    else:
        v = "PARTIAL"
    return {"verdict": v, "n": int(m.sum()), "median": med}


def regional_pp(contrib, rr, regions, reference: float) -> list[float]:
    """Sum of per-strip contributions in each region (right-closed at 1.0), in percent of ``reference``."""
    c, r = np.asarray(contrib, float), np.asarray(rr, float)
    out = []
    for lo, hi in regions:
        m = (r >= lo) & (r < hi + (1e-9 if hi == 1.0 else 0.0))
        out.append(100.0 * float(c[m].sum()) / reference)
    return out


def reference_sweep(z_nodes, sweep_nodes, z_strips):
    """AeroDyn's ``BlSwpAC`` (m, at the reference span ``z_nodes``) on our strips; clamped at both ends."""
    return np.interp(np.asarray(z_strips, float), np.asarray(z_nodes, float), np.asarray(sweep_nodes, float))


def sweep_for(sweep, frame: str, sense: str):
    """Presweep array to hand CCBlade for a sweep whose positive sense is the TE (``BlSwpAC``): ``te`` = the physical sense in the given frame (T42: the production frame mirrors the cone, so it needs ``-y``), ``as_fed`` = the signed array unchanged."""
    if frame not in ("physical", "production", "mirror"):
        raise ValueError(f"unknown frame {frame!r}")
    if sense not in ("te", "as_fed"):
        raise ValueError(f"unknown sense {sense!r}")
    sw = np.asarray(sweep, float)
    return -sw if (frame in ("production", "mirror") and sense == "te") else sw.copy()


def mean_components(vrel, phi_deg):
    """Exact time means of the axial / tangential components ``Vrel sin(Phi)``, ``Vrel cos(Phi)`` of an AeroDyn node (the product of the means is not the mean of the product)."""
    v, p = np.asarray(vrel, float), np.radians(np.asarray(phi_deg, float))
    return float(np.mean(v * np.sin(p))), float(np.mean(v * np.cos(p)))


def effective_cone_deg(vx0, uinf: float, tilt_deg: float) -> float:
    """Cone [deg, magnitude] whose azimuth-mean axial velocity at zero sweep is ``vx0``: ``Vx0 = U cos(tilt) cos(cone)`` (the ``cos(psi)`` tilt term averages out)."""
    c = np.asarray(vx0, float) / (uinf * np.cos(np.radians(tilt_deg)))
    if np.any(np.abs(c) > 1.0 + 1e-3):  # a mean above U cos(tilt) by < 0.1 % is a zero cone within the noise of the time mean
        raise ValueError("Vx0 exceeds U cos(tilt)")
    return np.degrees(np.arccos(np.clip(c, -1.0, 1.0)))


def inflow_offsets(vx_ours, vy_ours, m50, vx_ad, vy_ad):
    """Per-strip ``(dVx, dVy)`` = AeroDyn minus ours on the mapped strips (``m50`` = strip of each AeroDyn node), zero on the others."""
    dvx, dvy = np.zeros(len(vx_ours)), np.zeros(len(vy_ours))
    dvx[m50] = np.asarray(vx_ad, float) - np.asarray(vx_ours, float)[m50]
    dvy[m50] = np.asarray(vy_ad, float) - np.asarray(vy_ours, float)[m50]
    return dvx, dvy


def shift_inflow(vx, vy, dvx, dvy):
    """``(Vx + dVx, Vy + dVy)`` as new arrays."""
    arrs = [np.asarray(x, float) for x in (vx, vy, dvx, dvy)]
    if len({a.shape for a in arrs}) != 1:
        raise ValueError("Vx, Vy, dVx, dVy must have one shape")
    return arrs[0] + arrs[2], arrs[1] + arrs[3]


def r_meas(vx0, uinf: float, tilt_deg: float, cone_deg):
    """Departure of an AeroDyn un-induced axial velocity from the geometric projection: ``Vx0 - U cos(tilt) cos(cone)`` [m/s]; ``cone`` in AeroDyn's sign (negative = upwind)."""
    return np.asarray(vx0, float) - uinf * np.cos(np.radians(tilt_deg)) * np.cos(np.radians(np.asarray(cone_deg, float)))


def k_from_r(r, cone_deg):
    """``k`` of ``R = k sin(cone)`` (AeroDyn cone sign); None where the cone is zero."""
    s = np.sin(np.radians(cone_deg))
    return None if np.all(np.abs(s) < 1e-9) else np.asarray(r, float) / s


def cand_sweep_lever(omega: float, y_te, cone_ad_deg):
    """F1: ``R = -Omega y sin(c_u)``, ``y`` positive toward the TE, ``c_u = -cone`` (AeroDyn cone is negative for a tip leaning upwind)."""
    return -omega * np.asarray(y_te, float) * np.sin(np.radians(-np.asarray(cone_ad_deg, float)))


def cand_tilt_terms(uinf: float, tilt_deg: float, cone_ad_deg) -> dict:
    """F2 / F3: second-order tilt terms of the cone-with-tilt average, ``-U (1 - cos tau) sin(c)`` and ``-U sin^2(tau) sin(c)`` (cone in AeroDyn's sign)."""
    sc, t = np.sin(np.radians(cone_ad_deg)), np.radians(tilt_deg)
    return {"F2": -uinf * (1.0 - np.cos(t)) * sc, "F3": -uinf * np.sin(t) ** 2 * sc}


def node_velocity_projection(span, crv, swp, cone_up_deg, hub: float, precone_up_deg: float, tilt_deg: float, omega: float, n_psi: int = 360):
    """F4: azimuth mean of ``x_hat . (Omega e_shaft x p)`` for each node [m/s] (physical frame, x downwind, nose-up tilt): ``p = (hub + span) z_b + crv x_b + swp y_b`` with the blade axis ``z_b`` at the root cone
    (upwind positive), ``y_b`` toward the TE (against the direction of rotation), and the annulus normal ``x_hat = cos(c_u) e_s + sin(c_u) rho_hat`` with the node's own cone ``c_u``. The R it predicts is minus this value."""
    span, crv, swp, c_u = (np.atleast_1d(np.asarray(a, float)) for a in (span, crv, swp, cone_up_deg))
    t, b, cu = np.radians(tilt_deg), np.radians(precone_up_deg), np.radians(c_u)
    e_s = np.array([np.cos(t), 0.0, -np.sin(t)])
    rho0 = np.array([np.sin(t), 0.0, np.cos(t)])
    acc = np.zeros(len(span))
    for psi in np.linspace(0.0, 2.0 * np.pi, n_psi, endpoint=False):
        rho = np.cos(psi) * rho0 + np.sin(psi) * np.cross(e_s, rho0)
        phi = np.cross(e_s, rho)
        z_b, x_b, y_b = np.cos(b) * rho - np.sin(b) * e_s, np.cos(b) * e_s + np.sin(b) * rho, -phi
        p = (hub + span)[:, None] * z_b + crv[:, None] * x_b + swp[:, None] * y_b
        v = omega * np.cross(e_s, p)
        xh = np.cos(cu)[:, None] * e_s + np.sin(cu)[:, None] * rho
        acc += np.einsum("ij,ij->i", xh, v)
    return acc / n_psi


def rule_residual(meas, pred, rr, tol: float = TOL_R, rr_min: float = R_MIN_RR) -> dict:
    """Part-3 rule: maximum |R_pred - R_meas| over the nodes with r/R >= ``rr_min``; passes if <= ``tol``."""
    m = np.asarray(rr, float) >= rr_min
    d = np.abs(np.asarray(pred, float) - np.asarray(meas, float))[m]
    mx = float(d.max()) if d.size else float("nan")
    return {"max_abs": mx, "n": int(m.sum()), "pass": bool(d.size and round(mx, 12) <= tol)}


def add_nodal_outputs(text: str, names) -> str:
    """AeroDyn input with ``names`` added to the NODAL OutList (before the ``END (the word ...`` line that closes it); each name once."""
    lines = text.splitlines()
    end = next((i for i, ln in enumerate(lines) if ln.startswith("END (the word")), None)
    if end is None:
        raise ValueError("nodal OutList end line not found")
    start = max(i for i, ln in enumerate(lines[:end]) if ln.strip().startswith("OutList"))
    have = {ln.strip() for ln in lines[start + 1 : end]}
    dup = [n for n in names if n in have]
    if dup:
        raise ValueError(f"{dup} already in the nodal OutList")
    return "\n".join([*lines[:end], *names, *lines[end:]]) + "\n"


def lag_ratio(stvz, stvy, omega: float, dt: float):
    """``(STVz / -STVy) / (Omega DT / 2)``: the angle between the node velocity and the annulus frame in units of the rotation in half a time step."""
    if dt <= 0.0:
        raise ValueError("DT must be positive")
    return (np.asarray(stvz, float) / -np.asarray(stvy, float)) / (omega * dt / 2.0)


def cand_half_step_lag(omega: float, dt: float, z_plane, cone_ad_deg):
    """F7 (post-hoc): if the annulus frame and the node velocity differ by the rotation in half a step, ``eps = Omega DT / 2``, the velocity (tangential speed ``Omega z_plane``) acquires a component
    ``eps Omega z_plane`` along the blade axis, whose projection on the annulus normal gives ``R = eps Omega z_plane tan(cone)`` (AeroDyn cone sign)."""
    return (omega * dt / 2.0) * omega * np.asarray(z_plane, float) * np.tan(np.radians(np.asarray(cone_ad_deg, float)))


def cand_azimuth_lag(omega: float, dt: float, z_plane, cone_ad_deg):
    """F8 (post-hoc, refinement of F7): the annulus frame rotated about the SHAFT by ``eps = Omega DT / 2`` against the node velocity: the velocity then has the radial component ``eps Omega z_plane`` in the
    rotor plane, whose projection on the annulus normal is ``R = eps Omega z_plane sin(cone)`` (AeroDyn cone sign); equal to the sweep lever ``-Omega y sin(c_u)`` of a tangential offset ``y = +eps z_plane`` (toward the TE)."""
    return (omega * dt / 2.0) * omega * np.asarray(z_plane, float) * np.sin(np.radians(np.asarray(cone_ad_deg, float)))


def channel_identities(vdisx, stvx, vx0, uinf: float, tilt_deg: float, cone_deg) -> dict:
    """Max |.| over the nodes of the three identities read in part 3: ``VDisx = U cos(tau) cos(c)``, ``Vx0 = VDisx - STVx`` and ``R = -STVx``."""
    proj = uinf * np.cos(np.radians(tilt_deg)) * np.cos(np.radians(np.asarray(cone_deg, float)))
    vdisx, stvx, vx0 = (np.asarray(a, float) for a in (vdisx, stvx, vx0))
    return {"VDisx_minus_projection": float(np.max(np.abs(vdisx - proj))), "VDisx_minus_STVx_minus_Vx0": float(np.max(np.abs(vdisx - stvx - vx0))), "R_plus_STVx": float(np.max(np.abs((vx0 - proj) + stvx)))}


def scaling_residual(r_dt, r_ref, ratio: float, rr, tol: float = TOL_R, rr_min: float = R_MIN_RR) -> dict:
    """Part 4 A(i): max |R(DT) - ratio R(0.01)| over the nodes with r/R >= ``rr_min`` [m/s]."""
    m = np.asarray(rr, float) >= rr_min
    d = np.abs(np.asarray(r_dt, float) - ratio * np.asarray(r_ref, float))[m]
    mx = float(d.max()) if d.size else float("nan")
    return {"max_abs": mx, "n": int(m.sum()), "pass": bool(d.size and round(mx, 12) <= tol)}


def proportionality_dev(stvz_dt, stvz_ref, ratio: float, rr, tol: float = DT_SCALE_PROP_TOL, rr_min: float = R_MIN_RR) -> dict:
    """Part 4 A(ii): max relative departure of STVz(DT) from ``ratio`` x STVz(0.01) over the nodes with r/R >= ``rr_min``."""
    m = np.asarray(rr, float) >= rr_min
    d = np.abs(np.asarray(stvz_dt, float)[m] / (ratio * np.asarray(stvz_ref, float)[m]) - 1.0)
    mx = float(d.max()) if d.size else float("nan")
    return {"max_rel": mx, "n": int(m.sum()), "pass": bool(d.size and round(mx, 12) <= tol)}


def richardson(q_h, q_h2, q_h4) -> dict:
    """Trend of a quantity at ``h, h/2, h/4``: observed order ``p = log2((q_h - q_h2)/(q_h2 - q_h4))`` (None when the increments are zero or change sign) and the DT -> 0 value
    ``q_h4 - (q_h2 - q_h4)/(2^p - 1)``; without an order the first-order extrapolation ``2 q_h4 - q_h2``."""
    e1, e2 = q_h - q_h2, q_h2 - q_h4
    first = 2.0 * q_h4 - q_h2
    if e2 == 0.0 or e1 * e2 <= 0.0:
        return {"order": None, "q0": q_h4 if e2 == 0.0 and e1 == 0.0 else first, "first_order": first, "e1": e1, "e2": e2}
    p = float(np.log2(e1 / e2))
    if p <= 0.05:
        return {"order": p, "q0": first, "first_order": first, "e1": e1, "e2": e2}
    return {"order": p, "q0": float(q_h4 - e2 / (2.0**p - 1.0)), "first_order": first, "e1": e1, "e2": e2}


def scale_for(kind: str, q_010: float) -> float:
    """Part 4 C scale of a reference quantity: 0.2 pp for the flexible-minus-rigid deltas, 1 % of the DT 0.01 value for the others."""
    if kind == "delta":
        return DELTA_SCALE_PP
    if kind == "other":
        return OTHER_SCALE_REL * abs(q_010)
    raise ValueError(f"unknown kind {kind!r}")


def dt_convergence(q_010: float, q_005: float, q_0025: float, scale: float) -> dict:
    """Part 4 C verdict: converged at 0.01 if the total move to 0.0025 is below ``scale``; otherwise not, and not converged at 0.0025 either if the last halving still moves by ``scale`` or more."""
    total, last = q_0025 - q_010, q_0025 - q_005
    if abs(total) < scale:
        v = "CONVERGED at 0.01"
    elif abs(last) >= scale:
        v = "NOT CONVERGED at 0.0025 either"
    else:
        v = "NOT CONVERGED at 0.01 (settled by 0.0025)"
    return {"verdict": v, "move_total": total, "move_last": last, "move_first": q_005 - q_010, "scale": scale}


def ref_reads(names, data, z_qp, hub: float, R: float, xs=(0.6, 0.8, 0.95), t_end: float = 60.0, t_rev: float = T_REV) -> dict:
    """The reads of the L5 reference rows from an OpenFAST output: last-revolution means of thrust / torque / power (aero), tip flap / edge, the tip WM rotation as an angle, the BeamDyn node twist
    ``4 atan(c/4)`` of ``B1N###_RDzr`` interpolated at ``z = x R - hub`` on ``z_qp``, drift (last vs previous revolution) and relative std (last revolution) of the integral and tip reads."""
    ix = {k: i for i, k in enumerate(names)}
    d = np.asarray(data, float)
    t = d[:, 0]

    def mask(back):
        hi = t_end - back * t_rev
        return (t > hi - t_rev + 1e-9) & (t <= hi + 1e-9)

    m0, m1 = mask(0), mask(1)

    def mean(ch, m=m0):
        return float(d[m, ix[ch]].mean())

    chans = {"power_MW": ("RtAeroPwr", 1e-6), "thrust_MN": ("RtAeroFxh", 1e-6), "torque_MNm": ("RtAeroMxh", 1e-6), "tip_flap_m": ("B1TipTDxr", 1.0), "tip_edge_m": ("B1TipTDyr", 1.0)}
    out: dict = {k: mean(c) * sc for k, (c, sc) in chans.items()}
    out["drift_pct"] = {k: 100.0 * (mean(c) / mean(c, m1) - 1.0) for k, (c, _) in chans.items()}
    out["rel_std_pct"] = {k: 100.0 * float(d[m0, ix[c]].std()) / abs(mean(c)) for k, (c, _) in chans.items()}
    wm = lambda c: float(np.degrees(4.0 * np.arctan(c / 4.0)))  # noqa: E731
    out["tip_rot_deg"] = wm(mean("B1TipRDzr"))
    node = np.array([wm(mean(f"B1N{k:03d}_RDzr")) for k in range(1, len(z_qp) + 1)])
    out["twist_deg"] = {str(x): float(np.interp(x * R - hub, z_qp, node)) for x in xs}
    out["n_samples"] = int(m0.sum())
    return out


def frame_flip_needed(precone_cc_rad: float, want: str) -> bool:
    """Does the rotor the engine returned (``precone`` as CCBlade holds it, rad) need its frame flipped to be in the ``want`` frame? ``physical`` = CCBlade's own (``precone_cc > 0`` = tip upwind);
    ``mirror`` = the old engine hand-off (``precone_cc < 0``); ``production`` is the alias of ``mirror`` (the meaning of every stored stage)."""
    if want not in ("physical", "mirror", "production"):
        raise ValueError(f"unknown frame {want!r}")
    if precone_cc_rad == 0.0:
        raise ValueError("a zero precone carries no orientation")
    return bool(precone_cc_rad < 0.0) if want == "physical" else bool(precone_cc_rad > 0.0)


def flip_ccblade_frame(precone, tilt, precurve, precurve_tip):
    """The x-mirror of CCBlade's inputs: ``precone``, ``tilt``, ``precurve`` and ``precurveTip`` change sign (``presweep`` and ``yaw`` do not); an involution; the input array is not modified."""
    return -precone, -tilt, -np.asarray(precurve, float), -precurve_tip


def converged_dt(values, dts, scale: float):
    """First DT (of ``dts``, successive halvings) whose halving from the previous DT moves the value by less than ``scale``; None if none does."""
    if len(values) != len(dts):
        raise ValueError("values and dts must have the same length")
    for k in range(1, len(values)):
        if abs(values[k] - values[k - 1]) < scale:
            return dts[k]
    return None


def richardson_pairs(values) -> dict:
    """Four values at DT, DT/2, DT/4, DT/8: the Richardson value and order of the last triple, of the previous triple, and ``uncertainty = |q0_last - q0_prev|`` (+ the first-order value of the last pair)."""
    if len(values) != 4:
        raise ValueError("richardson_pairs needs four values")
    last, prev = richardson(*values[1:4]), richardson(*values[0:3])
    return {"q0_last": last["q0"], "order_last": last["order"], "q0_prev": prev["q0"], "order_prev": prev["order"], "uncertainty": abs(last["q0"] - prev["q0"]), "first_order": 2.0 * values[3] - values[2]}


def lag_lambda(stvz, stvy, omega: float, dt: float, rr, rr_min: float = R_MIN_RR) -> float:
    """Median over the nodes with r/R >= ``rr_min`` of ``(STVz / -STVy) / (Omega DT / 2)``."""
    m = np.asarray(rr, float) >= rr_min
    return float(np.median(lag_ratio(np.asarray(stvz, float)[m], np.asarray(stvy, float)[m], omega, dt)))


def gamma_prime_over_h(rho_inf: float) -> float:
    """``GammaPrime / h = Gamma (1 - AlphaF)/(1 - AlphaM)`` of the generalized-alpha integrator of the tight-coupling solver (``FAST_Solver.f90:86-93``; ``RhoInf = 1`` -> 1/2)."""
    if not 0.0 <= rho_inf <= 1.0:
        raise ValueError("RhoInf must be in [0, 1]")
    am, af = (2.0 * rho_inf - 1.0) / (rho_inf + 1.0), rho_inf / (rho_inf + 1.0)
    return (0.5 - am + af) * (1.0 - af) / (1.0 - am)


def lag_lambda_cos(stvz, stvy, cone_ad_deg, omega: float, dt: float, rr, rr_min: float = R_MIN_RR) -> float:
    """Like ``lag_lambda`` with the cosine of the node cone divided out (``STVz = eps V cos(cone)``, the F8 geometry): the median of ``(STVz / -STVy / cos(c)) / (Omega DT / 2)``."""
    m = np.asarray(rr, float) >= rr_min
    ratio = np.asarray(stvz, float) / -np.asarray(stvy, float) / np.cos(np.radians(np.asarray(cone_ad_deg, float)))
    return float(np.median(ratio[m])) / (omega * dt / 2.0)


S5_BAND_PCT = 5.0


def rel_pct(ours: float, ref: float) -> float:
    """``100 (ours / ref - 1)``: the relative difference of the T5 report."""
    return 100.0 * (ours / ref - 1.0)


def s5_verdict(rel_percent: float, band: float = S5_BAND_PCT) -> str:
    """The S5 label of the T5 report: PASS within the band, RED outside (``n/a`` for a non-finite value)."""
    if not np.isfinite(rel_percent):
        return "n/a"
    return "PASS" if abs(rel_percent) <= band else "RED"


def corroborates(value: float, q0: float, uncertainty: float, scale: float) -> bool:
    """Item 1b rule: ``value`` lies within ``max(uncertainty, scale / 4)`` of the extrapolated ``q0``."""
    return bool(abs(value - q0) <= max(uncertainty, scale / 4.0) + 1e-12)


def mirror_ok(delta_a: dict, delta_b: dict) -> bool:
    """S1: the flexible-minus-rigid deltas (%, thrust and power) of the two frames agree within MIRROR_TOL_PP."""
    return all(abs(delta_a[q] - delta_b[q]) <= MIRROR_TOL_PP for q in QS)


def definecurvature_py(r, precurve, presweep, precone) -> dict:
    """numpy copy of CCBlade's Fortran ``defineCurvature`` (``bem.f90``): azimuth-frame coordinates, local cone (rad) and path length."""
    r, pc, sw = (np.asarray(x, float) for x in (r, precurve, presweep))
    x = -r * np.sin(precone) + pc * np.cos(precone)
    z = r * np.cos(precone) + pc * np.sin(precone)
    cone = np.empty_like(r)
    f = np.arctan2(-np.diff(x), np.diff(z))  # segment angles
    cone[0], cone[-1] = f[0], f[-1]
    cone[1:-1] = 0.5 * (f[:-1] + f[1:])
    s = np.concatenate([[0.0], np.cumsum(np.sqrt(np.diff(pc) ** 2 + np.diff(sw) ** 2 + np.diff(r) ** 2))])
    return {"x_az": x, "y_az": sw, "z_az": z, "cone": cone, "s": s}


def windcomponents_py(r, precurve, presweep, precone, yaw, tilt, azimuth, uinf, omega_rpm, hub_ht, shear_exp, cone=None):
    """numpy copy of CCBlade's Fortran ``windComponents`` (angles in rad); ``cone`` (rad, per strip) replaces the local cone derived from the polyline, nothing else changes."""
    g = definecurvature_py(r, precurve, presweep, precone)
    c = g["cone"] if cone is None else np.asarray(cone, float)
    sy, cy, st, ct, sa, ca = np.sin(yaw), np.cos(yaw), np.sin(tilt), np.cos(tilt), np.sin(azimuth), np.cos(azimuth)
    omega = omega_rpm * np.pi / 30.0
    sc, cc = np.sin(c), np.cos(c)
    height = (g["y_az"] * sa + g["z_az"] * ca) * ct - g["x_az"] * st
    v = uinf * (1.0 + height / hub_ht) ** shear_exp
    vx = v * ((cy * st * ca + sy * sa) * sc + cy * ct * cc) - omega * g["y_az"] * sc
    vy = v * (cy * st * sa - sy * ca) + omega * g["z_az"]
    return vx, vy


# ---- stages ----------------------------------------------------------------------------------------------------------
def t31():
    import l5tw_t31_openfast_twin as M

    return M


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def cmd_decks(a) -> int:
    v = variants()[a.variant]
    rep = {}
    for case in v["cases"]:
        src, dst = (T31_RUNDIR if v.get("src") is None else SCRATCH / "l5_twoway" / v["src"]) / case, RUNDIR / a.variant / case
        dst.mkdir(parents=True, exist_ok=True)
        if v.get("link_common"):  # the T3 decks reach their common files as ../common
            link = RUNDIR / a.variant / "common"
            if not link.exists():
                link.symlink_to(SCRATCH / "l5_twoway" / v["src"] / "common")
        info = {}
        for fn in T3_FILES if v.get("src") == "t3" else DECK_FILES:
            txt = (src / fn).read_text()
            new = txt
            for key, val in v["edits"] if fn == "AeroDyn15.dat" else []:
                new = set_switch(new, key, val)
            if v.get("blade_edit") == "zero_sweep" and fn == "IEA-15-240-RWT_AeroDyn15_blade.dat":
                new = zero_sweep_column(new)
            if v.get("outputs_add") and fn == "AeroDyn15.dat":
                new = add_nodal_outputs(new, v["outputs_add"])
            for key, val in v.get("ed_edits", []) if fn == "ElastoDyn.dat" else []:
                new = set_switch(new, key, val)
            for key, val in v.get("fst_edits", []) if fn == "run.fst" else []:
                new = set_switch(new, key, val)
            (dst / fn).write_text(new)
            diff = differing_lines(txt, new)
            info[fn] = {"sha_t31": sha(src / fn), "sha_t44": sha(dst / fn), "differing_lines": diff, "changed": [new.splitlines()[i - 1].split("-")[0].strip() for i in diff]}
        blade = "IEA-15-240-RWT_AeroDyn15_blade.dat"
        other = [fn for fn in info if fn != "AeroDyn15.dat" and not (v.get("blade_edit") and fn == blade) and not (v.get("ed_edits") and fn == "ElastoDyn.dat") and not (v.get("fst_edits") and fn == "run.fst")]
        ok = all(not info[fn]["differing_lines"] for fn in other)
        if v.get("outputs_add"):  # outputs only: the file equals the original with the channel names inserted
            ok = ok and (src / "AeroDyn15.dat").read_text().splitlines() == [ln for ln in (dst / "AeroDyn15.dat").read_text().splitlines() if ln.strip() not in set(v["outputs_add"])] and len(v["edits"]) == 0
        else:
            ok = ok and len(info["AeroDyn15.dat"]["differing_lines"]) == len(v["edits"])
        if v.get("ed_edits"):
            ok = ok and len(info["ElastoDyn.dat"]["differing_lines"]) == len(v["ed_edits"])
        if v.get("fst_edits"):
            ok = ok and len(info["run.fst"]["differing_lines"]) == len(v["fst_edits"])
        if v.get("blade_edit"):  # only the node rows whose sweep was not already 0 may differ
            ok = ok and 0 < len(info[blade]["differing_lines"]) <= 50
        rep[case] = {"V1_ok": ok, "files": info}
        print(a.variant, case, "V1", ok, info["AeroDyn15.dat"]["changed"])
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"decks_{a.variant}.json").write_text(json.dumps(rep, indent=1) + "\n")
    return 0 if all(r["V1_ok"] for r in rep.values()) else 1


def cmd_run(a) -> int:
    v = variants()[a.variant]
    exe = binaries()[v["binary"]]
    if v["binary"] == "t31" and exe != t31().OPENFAST:
        raise RuntimeError(f"T31 binary {t31().OPENFAST} != {exe}")
    for case in a.cases or v["cases"]:
        d = RUNDIR / a.variant / case
        subprocess.run(["bash", "-c", f"ulimit -t 1800; nice {exe} run.fst > run.log 2>&1"], cwd=d, check=False)
        tail = (d / "run.log").read_text().strip().splitlines()[-3:] if (d / "run.log").exists() else ["no log"]
        print(a.variant, case, " | ".join(t.strip() for t in tail))
    return 0


def run_means(path: Path) -> dict:
    """Steadiness + last-revolution mean of the three rotor channels of one OpenFAST run."""
    names, d = t31().S.read_fast_out(path)
    ix = {k: i for i, k in enumerate(names)}
    return {ch: steadiness(d[:, 0], d[:, ix[ch]], TMAX, T_REV) for ch in KEY.values()}


def cmd_means(_a) -> int:
    res = {}
    for name in variants():
        if variants()[name].get("src"):  # the T3 references are read by `part4`, not here
            continue
        for case in variants()[name]["cases"]:
            p = RUNDIR / name / case / "run.out"
            if p.exists():
                res.setdefault(name, {})[case] = run_means(p)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "means.json").write_text(json.dumps(res, indent=1) + "\n")
    for name, cs in res.items():
        for case, m in cs.items():
            s = " ".join(f"{k[6:]} {x['mean_last'] / 1e6:.6f} std {x['std_pct']:.4f}% drift {x['drift_pct']:+.4f}%" for k, x in m.items())
            print(f"{name:8s} {case:7s} {s}")
    return 0


def gaps_for(means: dict, comp: dict, name: str, cases) -> dict:
    """Gap per case of one variant: AeroDyn delta against the variant's own r0, ours = stored T31 delta (UA does not enter our BEM)."""
    ref = {q: means[name]["r0"][KEY[q]]["mean_last"] for q in KEY}
    out = {}
    for c in cases:
        if c == "r0" or c not in means[name]:
            continue
        ad = {q: pct(means[name][c][KEY[q]]["mean_last"], ref[q]) for q in KEY}
        ours = comp["rows"][c]["ours_delta_pct"]
        out[c] = {"AD_delta_pct": ad, "ours_delta_pct": {q: ours[q] for q in KEY}, "gap_pp": {q: gap_pp(ours[q], ad[q]) for q in KEY}}
    return out


def cmd_compare(_a) -> int:
    means = json.loads((OUT / "means.json").read_text())
    comp = json.loads((T31_OUT / "twin_compare.json").read_text())
    stored = json.loads((T31_OUT / "twin_means.json").read_text())
    g3 = {c: {q: comp["rows"][c]["ours_minus_AD_pp"][q] for q in QS} for c in ("r1", "r2", "s_flap")}
    # the stored UA 3 means must give the stored gap (reads the same files, closes the bookkeeping of this tool against T31's)
    ref3 = {q: stored["r0"][KEY[q]]["mean"] for q in KEY}
    chk3 = {c: max(abs(gap_pp(comp["rows"][c]["ours_delta_pct"][q], pct(stored[c][KEY[q]]["mean"], ref3[q])) - g3[c][q]) for q in QS) for c in g3}
    doc: dict = {"G3_t31": g3, "G3_recompute_vs_stored_pp": chk3, "variants": {}}
    for name, cs in means.items():
        gp = gaps_for(means, comp, name, cs)
        steady = {c: all(steady_ok(m[ch]) for ch in (KEY["thrust"], KEY["power"])) for c, m in cs.items()}
        doc["variants"][name] = {"gaps": gp, "steady": steady, "steadiness": {c: {ch: {k: m[ch][k] for k in ("std_pct", "drift_pct", "n")} for ch in KEY.values()} for c, m in cs.items()}}
    # V1 from decks_<variant>.json, V2 from the repeat, V4 from the dp binary
    v1 = {n: all(r["V1_ok"] for r in json.loads((OUT / f"decks_{n}.json").read_text()).values()) for n in means if (OUT / f"decks_{n}.json").exists()}
    doc["V1"] = v1
    if "ua3_rep" in means:
        rep = means["ua3_rep"]
        new_abs = {q: rep["r0"][KEY[q]]["mean_last"] for q in QS}
        old_abs = {q: stored["r0"][KEY[q]]["mean"] for q in QS}
        gp = doc["variants"]["ua3_rep"]["gaps"]["r2"]["AD_delta_pct"]
        doc["V2"] = repeat_ok(old_abs, new_abs, {q: comp["rows"]["r2"]["AeroDyn_delta_pct"][q] for q in QS}, {q: gp[q] for q in QS})
    if "ua0_dp" in means and "ua0" in means:
        a_, b_ = doc["variants"]["ua0"]["gaps"]["r2"]["gap_pp"], doc["variants"]["ua0_dp"]["gaps"]["r2"]["gap_pp"]
        doc["V4"] = {"ok": binary_ok(a_, b_), "diff_pp": {q: b_[q] - a_[q] for q in QS}}
    # classification
    if "ua0" in means:
        v3 = all(doc["variants"]["ua0"]["steady"].values())
        valid = v1.get("ua0", False) and doc.get("V2", {}).get("ok", False) and v3 and doc.get("V4", {}).get("ok", False)
        doc["V3"] = v3
        cl = {c: classify(g3[c], doc["variants"]["ua0"]["gaps"][c]["gap_pp"]) for c in ("r2", "r1")}
        doc["classification"] = cl
        doc["outcome"] = combine({c: x["verdict"] for c, x in cl.items()}) if valid else "UNREADABLE"
    for name in ("skew0", "aoa34f"):
        if name in means and "r2" in doc["variants"][name]["gaps"]:
            doc["classification_" + name] = classify(g3["r2"], doc["variants"][name]["gaps"]["r2"]["gap_pp"])
    if "nosweep" in means:
        cl6 = {c: classify(g3[c], doc["variants"]["nosweep"]["gaps"][c]["gap_pp"]) for c in ("r2", "r1")}
        doc["classification_nosweep"] = cl6
        doc["outcome_nosweep"] = combine({c: x["verdict"] for c, x in cl6.items()}) if v1.get("nosweep", False) and all(doc["variants"]["nosweep"]["steady"].values()) else "UNREADABLE"
        print("nosweep", {c: (x["verdict"], x["D"]) for c, x in cl6.items()}, doc["outcome_nosweep"])
    (OUT / "gap.json").write_text(json.dumps(doc, indent=1) + "\n")
    scale = comp["pp_to_unit_factor"]
    lines = ["| variant | case | thrust gap pp | power gap pp | D thrust | D power | steady |", "|---|---|---|---|---|---|---|"]
    for c in ("r2", "r1", "s_flap"):
        lines.append(f"| T31 UA 3 | {c} | {g3[c]['thrust']:+.3f} | {g3[c]['power']:+.3f} | | | |")
    for name, vv in doc["variants"].items():
        if name == "nosweep_wake0":  # AeroDyn without induction vs OUR production BEM (with induction): meaningless here, read through `part2 noinduction`
            continue
        for c, g in vv["gaps"].items():
            if c in g3:
                dd = {q: g["gap_pp"][q] - g3[c][q] for q in QS}
                lines.append(f"| {name} | {c} | {g['gap_pp']['thrust']:+.3f} | {g['gap_pp']['power']:+.3f} | {dd['thrust']:+.3f} | {dd['power']:+.3f} | {vv['steady'][c]} |")
    lines += ["", f"pp -> MN / MW (ours rigid): thrust {scale['thrust']:.5f}, power {scale['power']:.5f}", f"outcome: {doc.get('outcome', 'n/a')}"]
    (OUT / "table.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(json.dumps({k: doc[k] for k in ("V1", "V2", "V3", "V4") if k in doc}, indent=1, default=float))
    print(json.dumps(dict(doc.get("classification", {})), indent=1))
    return 0


def cmd_strips(a) -> int:
    """T31 ``cmd_strips`` on the run dir of a variant (its module globals RUNDIR / OUT pointed at T44; ours = the BEM strips of the same identical geometry)."""
    M = t31()
    M.RUNDIR = RUNDIR / a.variant
    M.OUT = OUT / f"strips_{a.variant}"
    M.OUT.mkdir(parents=True, exist_ok=True)
    return M.cmd_strips(argparse.Namespace(cases=a.cases, snap=a.snap))


def cmd_where(a) -> int:
    """Per region: thrust gap (ours - AeroDyn, pp) before (T31 UA 3) and after (variant), the outboard share of the change, and the AoA-change difference at three stations."""
    before = json.loads((T31_OUT / "twin_strips.json").read_text())
    after = json.loads((OUT / f"strips_{a.variant}" / "twin_strips.json").read_text())
    rr = np.array(after["rr_nodes"])
    doc = {}
    for c in a.cases:
        b, f = before["cases"][c], after["cases"][c]
        reg = [tuple(x["r_over_R"]) for x in b["regions"]]
        gb = [x["thrust_diff_pp"] for x in b["regions"]]
        ga = [x["thrust_diff_pp"] for x in f["regions"]]
        tb = [x["torque_diff_pp"] for x in b["regions"]]
        ta = [x["torque_diff_pp"] for x in f["regions"]]
        st = [int(np.argmin(np.abs(rr - r))) for r in (0.51, 0.74, 0.98)]
        al = {}
        for tag, d in (("UA3", b), ("after", f)):
            o, ad = np.array(d["local"]["alpha"]["ours"]), np.array(d["local"]["alpha"]["AD"])
            al[tag] = {f"{rr[i]:.2f}": {"ours_deg": float(o[i]), "AD_deg": float(ad[i]), "ours_minus_AD_deg": float(o[i] - ad[i])} for i in st}
        doc[c] = {"regions": reg, "thrust_gap_before": gb, "thrust_gap_after": ga, "torque_gap_before": tb, "torque_gap_after": ta, "outboard": outboard_share(reg, gb, ga),
                  "sum_thrust_before": sum(gb), "sum_thrust_after": sum(ga), "alpha_change": al, "closure_after": f["closure"], "quadrature_after": f["quadrature_vs_ccblade"]}
        print(c, "regions", reg)
        print("  thrust gap before", [round(x, 3) for x in gb], "sum", round(sum(gb), 3))
        print("  thrust gap after ", [round(x, 3) for x in ga], "sum", round(sum(ga), 3), "outboard share", doc[c]["outboard"]["share"])
        print("  alpha", json.dumps(al))
    (OUT / f"where_{a.variant}.json").write_text(json.dumps(doc, indent=1) + "\n")
    return 0


# ---- part 2 evaluation (needs the package, CCBlade and the T31 / T30 machinery) ----------------------------------------
GEOMS = ("r0", "r1", "r2")  # r0 = rigid reference of both codes


def ctx(snap: Path, base: str = "t31"):
    """Everything the part-2 stages share: T31 / T30 set-up, the identical-geometry table of the twins, the node -> strip map and the stored AeroDyn / ours numbers."""
    from types import SimpleNamespace

    import l5tw_t31_aero_term as M

    TW = t31()
    T30, su = M.setup(snap)
    of, rigid, f4 = M.fields(T30, su)
    f = TW.field()
    mk = TW.ours_geometries(su, f4, rigid, f)
    comp = json.loads((T31_OUT / "twin_compare.json").read_text())
    hub = float(su.ba.hub_radius)
    m50 = np.array([int(np.argmin(np.abs(su.z - z))) for z in f["z"]])
    if base in ("nosweep", "wake0"):  # S7 / S8: the AeroDyn twins without their reference sweep (S6), also without induction (S8); ours unchanged
        name = {"nosweep": "nosweep", "wake0": "nosweep_wake0"}[base]
        TW.RUNDIR = RUNDIR / name
        means = json.loads((OUT / "means.json").read_text())
        gp = gaps_for(means, comp, name, GEOMS)
        for g in gp:
            comp["rows"][g]["AeroDyn_delta_pct"] = gp[g]["AD_delta_pct"]
            comp["rows"][g]["ours_minus_AD_pp"] = gp[g]["gap_pp"]
    ad = {c: TW.ad_case(M, c) for c in GEOMS}
    return SimpleNamespace(M=M, TW=TW, su=su, f=f, mk=mk, comp=comp, hub=hub, m50=m50, ad=ad, R=hub + float(su.z[-1]))


def build_rotor(c, case: str, frame: str = "production", restore_ends: bool = False, sweep=None):
    """Production rebuild of the twin geometry ``case`` in the requested CCBlade frame; ``restore_ends`` undoes the CCBlade constructor's end-point shift.

    The frames are defined by what CCBlade holds, not by what the engine does (T45 changed the engine's hand-off): ``physical`` = CCBlade's own frame (``precone > 0`` = tip upwind, ``tilt > 0`` = rotor up,
    ``precurve > 0`` = downwind); ``mirror`` = the x-mirror that the engine handed before T45 (``precone < 0``); ``production`` is the alias of ``mirror``, so every stage evaluated before the fix keeps its meaning.
    The rotor the engine returns is flipped (``flip_ccblade_frame``) when its own ``precone`` sign is not that of the requested frame, whichever engine built it.
    """
    from aeroelast.solvers.bem.fsi_participant import BEMFSIParticipant

    su = c.su
    pb, r, tw, sw = c.mk[case]
    p = object.__new__(BEMFSIParticipant)
    p._blade_aero = su.T4.with_prebend(su.ba, pb)
    p._bem_solver_kwargs = dict(su.kw)  # deck signs, as the case YAML writes them (the engine owns the hand-off to CCBlade)
    p._ref_r = su.ba.r.copy()
    sol, _ = p._rebuild_bem_solver(np.asarray(r, float), np.asarray(tw, float))
    rot = sol.rotor
    flipped = frame_flip_needed(rot.precone, frame)
    if flipped:
        rot.precone, rot.tilt, rot.precurve, rot.precurveTip = flip_ccblade_frame(rot.precone, rot.tilt, rot.precurve, rot.precurveTip)
    if sweep is not None:
        sw = sweep
    if sw is not None:
        rot.presweep = np.asarray(sw, float).copy()
        rot.presweepTip = float(sw[-1])
    if restore_ends:
        rr = np.asarray(sol.blade_aero.r, float)
        rot.r[0], rot.r[-1] = rr[0], rr[-1]
        rot.precurve[-1] = (-1.0 if flipped else 1.0) * float(sol.precurve[-1])
    return rot


def frozen_loads(rot, vx, vy, a, ap, pitch_rad: float):
    """``CCBlade.__loads`` for GIVEN induction: relative wind, polar, ``Np``, ``Tp`` (all strips)."""
    from ccblade import _bem

    n = len(rot.r)
    out = {k: np.zeros(n) for k in ("Np", "Tp", "alpha", "W", "Cl", "Cd")}
    for i in range(n):
        phi = float(np.arctan2(vx[i] * (1.0 - a[i]), vy[i] * (1.0 + ap[i])))
        alpha, w, re = _bem.relativewind(phi, a[i], ap[i], vx[i], vy[i], pitch_rad, rot.chord[i], rot.theta[i], rot.rho, rot.mu)
        cl, cd = rot.af[i].evaluate(alpha, re)
        cn, ct = cl * np.cos(phi) + cd * np.sin(phi), cl * np.sin(phi) - cd * np.cos(phi)
        q = 0.5 * rot.rho * w * w
        out["Np"][i], out["Tp"][i], out["alpha"][i], out["W"][i], out["Cl"][i], out["Cd"][i] = cn * q * rot.chord[i], ct * q * rot.chord[i], np.degrees(alpha), w, cl, cd
    return out


def run_rotor(c, rot, cone_deg=None, ind=None, dv=None) -> dict:
    """Azimuth-mean (the ``nSector`` sectors CCBlade integrates over) strip loads and ``T, Q, P`` by CCBlade's own quadrature.

    ``cone_deg``: per-strip cone [deg] replacing the polyline cone in the wind components AND in the thrust weights (None keeps the polyline); ``ind = (a, ap)`` per strip with NaN = keep our own: AeroDyn's induction imposed.
    """
    su = c.su
    n = len(rot.r)
    pitch_rad = np.radians(su.pitch)
    omega = su.rpm * np.pi / 30.0
    g_n = definecurvature_py(rot.r, rot.precurve, rot.presweep, rot.precone)
    cone_w = g_n["cone"].copy()
    rfull = np.concatenate([[rot.Rhub], rot.r, [rot.Rtip]])
    g_f = definecurvature_py(rfull, np.concatenate([[0.0], rot.precurve, [rot.precurveTip]]), np.concatenate([[0.0], rot.presweep, [rot.presweepTip]]), rot.precone)
    cone_t = g_f["cone"][1:-1].copy()
    if cone_deg is not None:
        ov = np.isfinite(cone_deg)
        cone_w[ov], cone_t[ov] = np.radians(np.asarray(cone_deg)[ov]), np.radians(np.asarray(cone_deg)[ov])
    if cone_deg is not None or dv is not None:
        base_wind = rot._CCBlade__windComponents

        def wind(U, Om, az):
            if cone_deg is not None:
                vx, vy = windcomponents_py(rot.r, rot.precurve, rot.presweep, rot.precone, rot.yaw, rot.tilt, az, U, Om, rot.hubHt, rot.shearExp, cone=cone_w)
            else:
                vx, vy = base_wind(U, Om, az)[:2]
            if dv is not None:
                vx, vy = shift_inflow(vx, vy, *dv)
            return vx, vy, 0.0, 0.0, 0.0, 0.0

        rot._CCBlade__windComponents = wind
    try:
        nsec = int(rot.nSector)
        keys = ("Np", "Tp", "alpha", "W", "a", "ap", "Cl", "Cd")
        acc = {k: np.zeros(n) for k in (*keys, "vx0", "vy0")}
        for az in np.linspace(0.0, 2.0 * np.pi, nsec + 1)[:-1]:
            loads, _ = rot.distributedAeroLoads(su.v, su.rpm, su.pitch, float(np.rad2deg(az)))
            vx, vy = rot._CCBlade__windComponents(su.v, su.rpm, az)[:2]
            acc["vx0"] += vx / nsec
            acc["vy0"] += vy / nsec
            if ind is not None:
                a_use = np.where(np.isfinite(ind[0]), ind[0], loads["a"])
                ap_use = np.where(np.isfinite(ind[1]), ind[1], loads["ap"])
                fl = frozen_loads(rot, vx, vy, a_use, ap_use, pitch_rad)
                fl["a"], fl["ap"] = a_use, ap_use
                loads = fl
            for k in keys:
                acc[k] += np.asarray(loads[k], float) / nsec
    finally:
        if "_CCBlade__windComponents" in rot.__dict__:
            del rot.__dict__["_CCBlade__windComponents"]
    ds = 0.5 * (g_f["s"][2:] - g_f["s"][:-2])
    wT, wQ = rot.B * ds * np.cos(cone_t), rot.B * ds * g_f["z_az"][1:-1]
    T, Q = float(np.sum(wT * acc["Np"])), float(np.sum(wQ * acc["Tp"]))
    return {**acc, "wT": wT, "wQ": wQ, "T": T, "Q": Q, "P": Q * omega, "cone_deg_used": np.degrees(cone_t), "z_az": g_f["z_az"][1:-1], "x_az": g_f["x_az"][1:-1], "theta_deg": np.degrees(rot.theta) + su.pitch}


def deltas(res: dict) -> dict:
    """Thrust / power change of r1 and r2 in % of the variant's own r0."""
    return {g: {"thrust": pct(res[g]["T"], res["r0"]["T"]), "power": pct(res[g]["P"], res["r0"]["P"])} for g in GEOMS if g != "r0"}


def gaps(c, res: dict) -> dict:
    d = deltas(res)
    return {g: {q: gap_pp(d[g][q], c.comp["rows"][g]["AeroDyn_delta_pct"][q]) for q in QS} for g in d}


def eval_variant(c, frame="production", restore_ends=False, cone_from_ad=False, ind_from_ad=False, sweep_sense=None, dv_by_geom=None) -> dict:
    res = {}
    for g in GEOMS:
        sweep = None
        if sweep_sense is not None:  # AeroDyn's own reference sweep of this twin, positive = TE (the sense T42 verified)
            sweep = sweep_for(reference_sweep(c.f["z"], c.ad[g]["BlSwpAC"], c.su.z), frame, sweep_sense)
        rot = build_rotor(c, g, frame, restore_ends, sweep)
        cone = ind = None
        ad = c.ad[g]
        n = len(rot.r)
        if cone_from_ad:  # True: AeroDyn's precone + Curve at the mapped strips; "own": all NaN = the polyline cone through the python wind path (closure)
            cone = np.full(n, np.nan)
            if cone_from_ad is True:
                cone[c.m50] = c.ad[g]["cone"]
        if ind_from_ad:  # True: AeroDyn's a, a' at the mapped strips; "own": all NaN = our own induction through the frozen-load path (closure)
            ind = (np.full(n, np.nan), np.full(n, np.nan))
            if ind_from_ad is True:
                ind[0][c.m50], ind[1][c.m50] = ad["AxInd"], ad["TnInd"]
            elif ind_from_ad == "zero":  # S8: no induction at all
                ind = (np.zeros(n), np.zeros(n))
        res[g] = run_rotor(c, rot, cone, ind, None if dv_by_geom is None else dv_by_geom[g])
        res[g]["r"] = np.asarray(rot.r, float).copy()
    return res


def jsonable(x):
    if isinstance(x, dict):
        return {k: jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    return x


def save(name: str, doc: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"part2_{name}.json").write_text(json.dumps(jsonable(doc), indent=1) + "\n")


def positions(c, res: dict, g: str) -> dict:
    """Ours vs AeroDyn station of the matched strips of geometry ``g`` in metres: blade-axis radius, plane radius, downwind coordinate (physical frame)."""
    ad = c.ad[g]
    x_ad, z_ad = ad_node_position(c.hub, ad["BlSpn"], ad["BlCrvAC"], 4.0)
    rr = (c.f["z"] + c.hub) / c.R
    ours = {"r": res[g]["r"][c.m50], "z_plane": res[g]["z_az"][c.m50], "x_down": -res[g]["x_az"][c.m50]}
    theirs = {"r": c.hub + ad["BlSpn"], "z_plane": z_ad, "x_down": x_ad}
    return {k: station_report(ours[k], theirs[k], rr) | {"ours": ours[k], "AD": theirs[k]} for k in ours} | {"rr": rr}


def region_table(c, res: dict, g: str, ad_cone=None) -> dict:
    """Thrust change (case g minus r0) per region, ours and AeroDyn, pp of each code's own rigid thrust; ``ad_cone`` replaces AeroDyn's cone (the reverse statement)."""
    ad0, ad = c.ad["r0"], c.ad[g]
    rr_o, rr_a = (c.su.z + c.hub) / c.R, (c.f["z"] + c.hub) / c.R
    T0o = float(np.sum(res["r0"]["wT"] * res["r0"]["Np"]))
    dTo = res[g]["wT"] * res[g]["Np"] - res["r0"]["wT"] * res["r0"]["Np"]
    cn = lambda a, k: np.cos(np.radians(a["cone"] if ad_cone is None else ad_cone[k]))  # noqa: E731
    T0a = 3.0 * float(np.sum(ad0["w"] * cn(ad0, "r0") * ad0["Fx"]))
    dTa = 3.0 * (ad["w"] * cn(ad, g) * ad["Fx"] - ad0["w"] * cn(ad0, "r0") * ad0["Fx"])
    o = regional_pp(dTo, rr_o, REGIONS, T0o)
    a = regional_pp(dTa, rr_a, REGIONS, T0a)
    return {"ours_pp": o, "AD_pp": a, "diff_pp": [x - y for x, y in zip(o, a, strict=True)], "AD_delta_thrust_pct_from_nodes": 100.0 * float(np.sum(dTa)) / T0a}


def summarize(c, res: dict, base: dict | None = None) -> dict:
    gp = gaps(c, res)
    out = {"ours_delta_pct": deltas(res), "gap_pp": gp}
    if base is not None:
        out["D_pp"] = {g: {q: gp[g][q] - base[g][q] for q in QS} for g in gp}
        out["class"] = {g: classify(base[g], gp[g]) for g in gp}
        out["combined"] = combine({g: out["class"][g]["verdict"] for g in ("r2", "r1")})
    return out


def cmd_part2(a) -> int:
    c = ctx(a.snap, a.base)
    G3 = {g: {q: c.comp["rows"][g]["ours_minus_AD_pp"][q] for q in QS} for g in ("r1", "r2")}
    stage = a.stage + {"t31": "", "nosweep": "_nosweep", "wake0": "_wake0"}[a.base]
    doc: dict = {"G3": G3, "base": a.base}
    prod = eval_variant(c)
    base = summarize(c, prod)
    doc["closure"] = {"gap_vs_stored_pp": {g: {q: base["gap_pp"][g][q] - G3[g][q] for q in QS} for g in G3}}
    doc["closure"]["ok"] = all(abs(v) <= 1e-6 for g in doc["closure"]["gap_vs_stored_pp"].values() for v in g.values())
    print("closure production vs stored (pp):", doc["closure"])
    if not doc["closure"]["ok"]:
        save(stage, doc)
        return 2
    st0 = a.stage
    if st0 == "stations":
        doc["stations"] = {g: positions(c, prod, g) for g in GEOMS}
        fix = eval_variant(c, restore_ends=True)
        doc["restore_ends"] = summarize(c, fix, G3) | {"stations": {g: positions(c, fix, g) for g in GEOMS}}
        for g in GEOMS:
            for k in ("r", "z_plane", "x_down"):
                r = doc["stations"][g][k]
                print(f"{g} {k:8s} max |ours-AD| {r['max_abs_m']:.4f} m, bad outboard {r['bad_outboard']}, bad all {r['bad_all']}")
        print("restore_ends gap", doc["restore_ends"]["gap_pp"], doc["restore_ends"]["class"]["r2"]["verdict"], "D", doc["restore_ends"]["D_pp"])
    if st0 == "mirror":
        phys = eval_variant(c, frame="physical")
        d_p, d_q = deltas(prod), deltas(phys)
        doc["delta_pct"] = {"production": d_p, "physical": d_q}
        doc["delta_diff_pp"] = {g: {q: d_q[g][q] - d_p[g][q] for q in QS} for g in d_p}
        doc["mirror_ok"] = {g: mirror_ok(d_p[g], d_q[g]) for g in d_p}
        doc["abs_rel_diff"] = {g: {q: phys[g][k] / prod[g][k] - 1.0 for q, k in (("thrust", "T"), ("torque", "Q"), ("power", "P"))} for g in GEOMS}
        doc["physical"] = summarize(c, phys, G3)
        doc["geometry_check"] = {g: {"tip_x_az_prod": float(prod[g]["x_az"][-1]), "tip_x_az_phys": float(phys[g]["x_az"][-1]), "cone_prod_deg_75": float(prod[g]["cone_deg_used"][c.m50[38]]), "cone_phys_deg_75": float(phys[g]["cone_deg_used"][c.m50[38]])} for g in GEOMS}
        print("mirror: delta diff (pp)", doc["delta_diff_pp"], "ok", doc["mirror_ok"])
        print("abs rel diff", doc["abs_rel_diff"])
        print("physical gap", doc["physical"]["gap_pp"], doc["physical"]["combined"])
    if st0 == "sweep":
        v = {"physical_te": eval_variant(c, "physical", sweep_sense="te"), "production_te": eval_variant(c, "production", sweep_sense="te"), "production_as_fed": eval_variant(c, "production", sweep_sense="as_fed")}
        doc["frame_check_production_te_vs_physical_te"] = {g: {k: v["production_te"][g][k] / v["physical_te"][g][k] - 1.0 for k in ("T", "Q", "P")} for g in GEOMS}
        print("frame check (production -BlSwpAC vs physical +BlSwpAC):", doc["frame_check_production_te_vs_physical_te"])
        rr = (c.f["z"] + c.hub) / c.R
        st = [int(np.argmin(np.abs(rr - r))) for r in (0.51, 0.74, 0.98)]
        doc["reference_sweep_m"] = {g: c.ad[g]["BlSwpAC"][st] for g in ("r0", "r2")}
        for name, res in v.items():
            doc[name] = summarize(c, res, G3)
            doc[name]["regions"] = {g: region_table(c, res, g) for g in ("r1", "r2")}
            doc[name]["eps_alpha_deg_at_0p51_0p74_0p98"] = {g: ((res[g]["alpha"][c.m50] - res["r0"]["alpha"][c.m50]) - (c.ad[g]["Alpha"] - c.ad["r0"]["Alpha"]))[st] for g in ("r1", "r2")}
            print(name, "gap", doc[name]["gap_pp"], "D", doc[name]["D_pp"], {g: x["verdict"] for g, x in doc[name]["class"].items()}, doc[name]["combined"])
            print("   eps alpha deg", doc[name]["eps_alpha_deg_at_0p51_0p74_0p98"], "regions diff r2", [round(x, 3) for x in doc[name]["regions"]["r2"]["diff_pp"]])
        doc["regions_before"] = {g: region_table(c, prod, g) for g in ("r1", "r2")}
        doc["eps_alpha_before"] = {g: ((prod[g]["alpha"][c.m50] - prod["r0"]["alpha"][c.m50]) - (c.ad[g]["Alpha"] - c.ad["r0"]["Alpha"]))[st] for g in ("r1", "r2")}
        print("before: eps alpha", doc["eps_alpha_before"], "regions diff r2", [round(x, 3) for x in doc["regions_before"]["r2"]["diff_pp"]])
    if st0 == "noinduction":
        means = json.loads((OUT / "means.json").read_text())
        g6 = {g: v["gap_pp"] for g, v in gaps_for(means, json.loads((T31_OUT / "twin_compare.json").read_text()), "nosweep", GEOMS).items()}
        doc["G6"] = g6
        nz = eval_variant(c, ind_from_ad="zero")
        doc["no_induction"] = summarize(c, nz, g6)
        doc["regions"] = {g: region_table(c, nz, g) for g in ("r1", "r2")}
        nzc = eval_variant(c, cone_from_ad=True, ind_from_ad="zero")
        doc["no_induction_AD_cone"] = summarize(c, nzc, g6)
        rr = (c.f["z"] + c.hub) / c.R
        sel = (rr >= 0.5) & (np.arange(len(rr)) != 49)
        st = [int(np.argmin(np.abs(rr - r))) for r in (0.51, 0.74, 0.98)]
        import l5tw_t5_core as C5

        def ad_exact(g):
            names, d = t31().S.read_fast_out(RUNDIR / "nosweep_wake0" / g / "run.out")
            ix = {k: i for i, k in enumerate(names)}
            m = C5.rev_mask(d[:, 0], TMAX, T_REV, 0)
            vx, vy = np.zeros(50), np.zeros(50)
            for j in range(50):
                vx[j], vy[j] = mean_components(d[m, ix[f"AB1N{j + 1:03d}Vrel"]], d[m, ix[f"AB1N{j + 1:03d}Phi"]])
            return vx, vy

        ex = {g: ad_exact(g) for g in GEOMS}
        kin = {}
        for g in GEOMS:
            ours_vx, ours_vy = nz[g]["vx0"][c.m50], nz[g]["vy0"][c.m50]
            kin[g] = {"Vx0_ours": ours_vx, "Vx0_AD": ex[g][0], "Vy0_ours": ours_vy, "Vy0_AD": ex[g][1], "alpha_ours": nz[g]["alpha"][c.m50], "alpha_AD": c.ad[g]["Alpha"], "Np_ours": nz[g]["Np"][c.m50], "Np_AD": c.ad[g]["Fx"],
                      "cone_eff_ours": effective_cone_deg(ours_vx, c.su.v, 6.0), "cone_eff_AD": effective_cone_deg(ex[g][0], c.su.v, 6.0), "cone_reported_AD": np.abs(c.ad[g]["cone"])}
        doc["kinematics"] = kin
        summ = {}
        for g in GEOMS:
            k = kin[g]
            summ[g] = {q: float(np.median(np.abs(k[f"{q}_ours"] - k[f"{q}_AD"])[sel])) for q in ("Vx0", "Vy0", "alpha", "Np")}
        for g in ("r1", "r2"):
            dvx = (kin[g]["Vx0_ours"] - kin["r0"]["Vx0_ours"]) - (kin[g]["Vx0_AD"] - kin["r0"]["Vx0_AD"])
            dal = (kin[g]["alpha_ours"] - kin["r0"]["alpha_ours"]) - (kin[g]["alpha_AD"] - kin["r0"]["alpha_AD"])
            summ[g + "_change_diff"] = {"dVx0_median": float(np.median(dvx[sel])), "dVx0_at_stations": dvx[st], "d_alpha_median": float(np.median(dal[sel])), "d_alpha_at_stations": dal[st]}
        doc["kinematics_summary"] = summ
        print("no-induction gap", doc["no_induction"]["gap_pp"], "D vs G6", doc["no_induction"]["D_pp"], {g: x["verdict"] for g, x in doc["no_induction"]["class"].items()}, doc["no_induction"]["combined"])
        print("with AD cone", doc["no_induction_AD_cone"]["gap_pp"], {g: x["verdict"] for g, x in doc["no_induction_AD_cone"]["class"].items()})
        print("median |ours-AD| r/R>=0.5 (no tip):", {g: {q: round(v, 4) for q, v in summ[g].items()} for g in GEOMS})
        print("change diff r2:", {k: (np.round(v, 4) if hasattr(v, "shape") else round(v, 4)) for k, v in summ["r2_change_diff"].items()})
        print("effective cone at stations ours/AD/reported:", {g: [np.round(kin[g][k][st], 2).tolist() for k in ("cone_eff_ours", "cone_eff_AD", "cone_reported_AD")] for g in ("r0", "r2")})
        print("regions diff r2", [round(x, 3) for x in doc["regions"]["r2"]["diff_pp"]])
    if st0 == "transplant":
        import l5tw_t5_core as C5

        def ad_exact(g):
            names, d = t31().S.read_fast_out(RUNDIR / "nosweep_wake0" / g / "run.out")
            ix = {k: i for i, k in enumerate(names)}
            m = C5.rev_mask(d[:, 0], TMAX, T_REV, 0)
            vx, vy = np.zeros(50), np.zeros(50)
            for j in range(50):
                vx[j], vy[j] = mean_components(d[m, ix[f"AB1N{j + 1:03d}Vrel"]], d[m, ix[f"AB1N{j + 1:03d}Phi"]])
            return vx, vy

        nz = eval_variant(c, ind_from_ad="zero")
        ex = {g: ad_exact(g) for g in GEOMS}
        dv = {g: inflow_offsets(nz[g]["vx0"], nz[g]["vy0"], c.m50, *ex[g]) for g in GEOMS}
        doc["offsets"] = {g: {"dVx": dv[g][0][c.m50], "dVy": dv[g][1][c.m50]} for g in GEOMS}
        cl = eval_variant(c, ind_from_ad="zero", dv_by_geom=dv)
        doc["closure_noind_shift"] = {g: {"vx0": float(np.max(np.abs(cl[g]["vx0"][c.m50] - ex[g][0]))), "vy0": float(np.max(np.abs(cl[g]["vy0"][c.m50] - ex[g][1])))} for g in GEOMS}
        print("closure (shift, a = 0) max |ours - AD| per strip [m/s]:", doc["closure_noind_shift"])
        if max(v for g in doc["closure_noind_shift"].values() for v in g.values()) > 1e-9:
            save(stage, doc)
            return 2
        means = json.loads((OUT / "means.json").read_text())
        w0 = {g: {q: pct(means["nosweep_wake0"][g][KEY[q]]["mean_last"], means["nosweep_wake0"]["r0"][KEY[q]]["mean_last"]) for q in QS} for g in ("r1", "r2")}
        d_cl = deltas(cl)
        doc["no_induction_after_shift"] = {"gap_pp_vs_AD_wake0": {g: {q: d_cl[g][q] - w0[g][q] for q in QS} for g in w0}, "AD_wake0_delta_pct": w0, "ours_delta_pct": d_cl}
        tr = eval_variant(c, dv_by_geom=dv)
        doc["transplant"] = summarize(c, tr, G3)
        doc["regions_before"] = {g: region_table(c, prod, g) for g in ("r1", "r2")}
        doc["regions_after"] = {g: region_table(c, tr, g) for g in ("r1", "r2")}
        rr = (c.f["z"] + c.hub) / c.R
        st = [int(np.argmin(np.abs(rr - r))) for r in (0.51, 0.74, 0.98)]
        doc["eps_alpha_after"] = {g: ((tr[g]["alpha"][c.m50] - tr["r0"]["alpha"][c.m50]) - (c.ad[g]["Alpha"] - c.ad["r0"]["Alpha"]))[st] for g in ("r1", "r2")}
        doc["share_of_G6"] = {g: {q: doc["transplant"]["D_pp"][g][q] / -G3[g][q] for q in QS} for g in G3}
        print("no-induction gap after the shift (vs AeroDyn Wake_Mod 0):", doc["no_induction_after_shift"]["gap_pp_vs_AD_wake0"])
        print("transplant: gap", doc["transplant"]["gap_pp"], "D", doc["transplant"]["D_pp"], {g: x["verdict"] for g, x in doc["transplant"]["class"].items()}, doc["transplant"]["combined"], "share", doc["share_of_G6"])
        print("eps alpha after", doc["eps_alpha_after"], "regions diff r2", [round(x, 3) for x in doc["regions_after"]["r2"]["diff_pp"]])
    if st0 == "cone":
        own = eval_variant(c, cone_from_ad="own")
        doc["closure_python_wind"] = {g: {k: own[g][k] / prod[g][k] - 1.0 for k in ("T", "Q", "P")} for g in GEOMS}
        print("closure python wind path vs rotor.evaluate:", doc["closure_python_wind"])
        if max(abs(v) for g in doc["closure_python_wind"].values() for v in g.values()) > 1e-9:
            save(stage, doc)
            return 2
        cn = eval_variant(c, cone_from_ad=True)
        doc["cone"] = summarize(c, cn, G3)
        doc["cone_difference_deg"] = {g: {"ours_polyline": prod[g]["cone_deg_used"][c.m50], "AeroDyn": c.ad[g]["cone"], "diff": prod[g]["cone_deg_used"][c.m50] - c.ad[g]["cone"]} for g in GEOMS}
        ch = {"ours_change": prod["r2"]["cone_deg_used"][c.m50] - prod["r0"]["cone_deg_used"][c.m50], "AD_change": c.ad["r2"]["cone"] - c.ad["r0"]["cone"]}
        doc["cone_change_r2_minus_r0_deg"] = dict(ch) | {"diff": ch["ours_change"] - ch["AD_change"]}
        doc["regions_before"] = {g: region_table(c, prod, g) for g in ("r1", "r2")}
        doc["regions_after"] = {g: region_table(c, cn, g) for g in ("r1", "r2")}
        own_cone = {g: prod[g]["cone_deg_used"][c.m50] for g in GEOMS}
        doc["reverse_AD_with_our_cone"] = {g: region_table(c, prod, g, ad_cone=own_cone) for g in ("r1", "r2")}
        print("cone: gap", doc["cone"]["gap_pp"], "D", doc["cone"]["D_pp"], {g: x["verdict"] for g, x in doc["cone"]["class"].items()}, doc["cone"]["combined"])
        print("cone diff outboard max |ours-AD| deg r0/r2:", [float(np.abs(doc["cone_difference_deg"][g]["diff"][25:49]).max()) for g in ("r0", "r2")], "change diff max", float(np.abs(ch["ours_change"] - ch["AD_change"])[25:49].max()))
        print("reverse: AD delta thrust own cone vs our cone (pct):", {g: (doc["regions_before"][g]["AD_delta_thrust_pct_from_nodes"], doc["reverse_AD_with_our_cone"][g]["AD_delta_thrust_pct_from_nodes"]) for g in ("r1", "r2")})
    if st0 == "induction":
        own = eval_variant(c, ind_from_ad="own")
        doc["closure_frozen_own"] = {g: {k: own[g][k] / prod[g][k] - 1.0 for k in ("T", "Q", "P")} for g in GEOMS}
        print("closure frozen path with own induction:", doc["closure_frozen_own"])
        if max(abs(v) for g in doc["closure_frozen_own"].values() for v in g.values()) > 1e-9:
            save(stage, doc)
            return 2
        fr = eval_variant(c, ind_from_ad=True)
        doc["frozen_AD_induction"] = summarize(c, fr, G3)
        doc["regions_before"] = {g: region_table(c, prod, g) for g in ("r1", "r2")}
        doc["regions_after"] = {g: region_table(c, fr, g) for g in ("r1", "r2")}
        m = (c.f["z"] + c.hub) / c.R >= 0.5
        doc["r0_sign_check_alpha_deg"] = {"ours_with_AD_induction_minus_AD": (fr["r0"]["alpha"][c.m50] - c.ad["r0"]["Alpha"])[m], "ours_own_minus_AD": (prod["r0"]["alpha"][c.m50] - c.ad["r0"]["Alpha"])[m]}
        doc["r0_sign_check_alpha_deg"]["median_abs"] = {k: float(np.median(np.abs(v))) for k, v in doc["r0_sign_check_alpha_deg"].items()}
        sw = {}
        for g in ("r2", "r1"):
            infl_o, infl_a, ind_o, ind_a, th_o, th_a = {}, {}, {}, {}, {}, {}
            for gg in ("r0", g):
                P, ad = prod[gg], c.ad[gg]
                key = "r2" if gg == g else "r0"
                th_o[key] = P["theta_deg"][c.m50]
                th_a[key] = ad["Phi"] - ad["Alpha"]
                ind_o[key] = (P["a"][c.m50], P["ap"][c.m50])
                ind_a[key] = (ad["AxInd"], ad["TnInd"])
                infl_o[key] = inflow_from_outputs(P["W"][c.m50], P["alpha"][c.m50], th_o[key], *ind_o[key])
                infl_a[key] = inflow_from_outputs(ad["Vrel"], ad["Alpha"], th_a[key], *ind_a[key])
            s_ = alpha_swaps(infl_o, infl_a, ind_o, ind_a, th_o, th_a)
            meas_o = prod[g]["alpha"][c.m50] - prod["r0"]["alpha"][c.m50]
            meas_a = c.ad[g]["Alpha"] - c.ad["r0"]["Alpha"]
            sel = m.copy()
            sel[49] = False  # tip strip: CCBlade end-point shift (S0)
            verdict = share_verdict(s_["share"][sel], s_["eps"][sel])
            rec = {"ours": float(np.median(np.abs(s_["d_alpha_O"] - meas_o)[sel])), "AD": float(np.median(np.abs(s_["d_alpha_A"] - meas_a)[sel]))}
            sw[g] = {"verdict": verdict, "recon_vs_measured_median_abs_deg": rec, "readable": bool(max(rec.values()) <= ALPHA_RECON_TOL_DEG),
                     "median_eps_deg": float(np.median(s_["eps"][sel])), "median_eps_ind_deg": float(np.median(s_["eps_ind"][sel])), "median_eps_inflow_deg": float(np.median(s_["eps_inflow"][sel])), "median_eps_twist_deg": float(np.median(s_["eps_twist"][sel])),
                     "measured_eps_deg": (meas_o - meas_a)[sel], "swaps": s_, "rr": ((c.f["z"] + c.hub) / c.R)}
        doc["alpha_swaps"] = sw
        print("frozen AD induction: gap", doc["frozen_AD_induction"]["gap_pp"], "D", doc["frozen_AD_induction"]["D_pp"], {g: x["verdict"] for g, x in doc["frozen_AD_induction"]["class"].items()}, doc["frozen_AD_induction"]["combined"])
        print("r0 sign check (median |dalpha| deg):", doc["r0_sign_check_alpha_deg"]["median_abs"])
        for g, x in sw.items():
            print(g, "share", x["verdict"], "readable", x["readable"], "recon", x["recon_vs_measured_median_abs_deg"], "median eps/ind/inflow/twist", round(x["median_eps_deg"], 4), round(x["median_eps_ind_deg"], 4), round(x["median_eps_inflow_deg"], 4), round(x["median_eps_twist_deg"], 4))
    save(stage, doc)
    return 0


def read_dt(run_fst: Path) -> float:
    """``DT`` of an OpenFAST main input."""
    for ln in run_fst.read_text().splitlines():
        t = ln.split()
        if len(t) >= 2 and t[1] == "DT":
            return float(t[0])
    raise ValueError("DT not found")


def cmd_part3(_a) -> int:
    """README section 9: per-node R_meas, the candidates F0-F7 and their residuals on the part-3 twins (+ the S6 / S8 sweep-free twins as a cross-check); also the AeroDyn channel identities."""
    import l5tw_t5_core as C5

    S = t31().S
    twins = [("nosweep_ch", "r0", 6.0), ("nosweep_ch", "r2", 6.0), ("nosweep_ch_tilt0", "r2", 0.0)]
    omega = 7.56 * np.pi / 30.0
    U = 10.59
    hub = 3.97
    doc: dict = {"TOL_R": TOL_R, "twins": {}}
    means = json.loads((OUT / "means.json").read_text())
    for v, g, tilt in twins:
        d_ = RUNDIR / v / g
        names, d = S.read_fast_out(d_ / "run.out")
        ix = {k: i for i, k in enumerate(names)}
        m = C5.rev_mask(d[:, 0], TMAX, T_REV, 0)

        def mean(ch, ix=ix, d=d, m=m):
            return np.array([d[m, ix[f"AB1N{j:03d}{ch}"]].mean() for j in range(1, 51)])

        vx0 = np.array([mean_components(d[m, ix[f"AB1N{j:03d}Vrel"]], d[m, ix[f"AB1N{j:03d}Phi"]])[0] - d[m, ix[f"AB1N{j:03d}Vindx"]].mean() for j in range(1, 51)])
        cone = -4.0 + mean("Curve")
        blade = np.array([[float(x) for x in ln.split()[:6]] for ln in (d_ / "IEA-15-240-RWT_AeroDyn15_blade.dat").read_text().splitlines()[6:56]])
        span, crv, swp = blade[:, 0], blade[:, 1], blade[:, 2]
        rr = (span + hub) / (hub + 117.0)
        x_, z_plane = ad_node_position(hub, span, crv, 4.0)
        Rm = r_meas(vx0, U, tilt, cone)
        dt = read_dt(d_ / "run.fst")
        cand = {"F0": np.zeros(50), "F1": cand_sweep_lever(omega, swp, cone), "F2": cand_tilt_terms(U, tilt, cone)["F2"], "F3": cand_tilt_terms(U, tilt, cone)["F3"],
                "F4": -node_velocity_projection(span, crv, swp, -cone, hub, 4.0, tilt, omega), "F5": np.zeros(50), "F7_post_hoc": cand_half_step_lag(omega, dt, z_plane, cone), "F8_post_hoc": cand_azimuth_lag(omega, dt, z_plane, cone)}
        res = {k: rule_residual(Rm, val, rr) for k, val in cand.items()}
        stvx, stvy, stvz = mean("STVx"), mean("STVy"), mean("STVz")
        ident = channel_identities(mean("VDisx"), stvx, vx0, U, tilt, cone)
        lr = lag_ratio(stvz, stvy, omega, dt)
        sel = rr >= R_MIN_RR
        st = [int(np.argmin(np.abs(rr - r))) for r in (0.51, 0.74, 0.98)]
        # the unchanged channels reproduce the S6 twin (outputs-only edit): thrust and power means
        ref = means["nosweep"][g] if v == "nosweep_ch" else None
        chk = None if ref is None else {ch: float(np.mean(d[m, ix[ch]]) / ref[ch]["mean_last"] - 1.0) for ch in ("RtAeroFxh", "RtAeroPwr")}
        doc["twins"][f"{v}/{g}"] = {"tilt_deg": tilt, "DT": dt, "rr": rr, "cone_deg": cone, "R_meas": Rm, "k_meas": k_from_r(Rm, cone), "candidates": cand, "residual": res, "identities": ident,
                                    "STVx": stvx, "STVy": stvy, "STVz": stvz, "lag_ratio": lr, "lag_ratio_range_rr_ge_0p3": [float(lr[sel].min()), float(np.median(lr[sel])), float(lr[sel].max())], "unchanged_channels_vs_S6": chk}
        print(f"== {v}/{g} tilt {tilt} DT {dt}  R_meas at r/R 0.51/0.74/0.98: {np.round(Rm[st], 4)}  k {np.round(np.asarray(k_from_r(Rm, cone))[st], 4)}")
        for k, r in res.items():
            print(f"   {k:12s} max|R_pred - R_meas| (r/R >= {R_MIN_RR}, n={r['n']}) = {r['max_abs']:.2e}  pass={r['pass']}   at stations {np.round(np.asarray(cand[k])[st], 4)}")
        print(f"   identities {ident}  lag ratio eps/(Omega DT/2) min/med/max {np.round(doc['twins'][f'{v}/{g}']['lag_ratio_range_rr_ge_0p3'], 4)}  unchanged-channel check {chk}")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "part3.json").write_text(json.dumps(jsonable(doc), indent=1) + "\n")
    return 0


def read_twin(run_dir: Path, tilt: float = 6.0, channels: bool = True) -> dict:
    """Window means of the aero integral channels, and (with the part-3 channels) the per-node R_meas, STVz and the F8 prediction of one twin run (README sections 9 and 13)."""
    import l5tw_t5_core as C5

    S = t31().S
    omega, U, hub = 7.56 * np.pi / 30.0, 10.59, 3.97
    names, d = S.read_fast_out(run_dir / "run.out")
    ix = {k: i for i, k in enumerate(names)}
    m = C5.rev_mask(d[:, 0], TMAX, T_REV, 0)
    m1 = C5.rev_mask(d[:, 0], TMAX, T_REV, 1)
    out = {"DT": read_dt(run_dir / "run.fst"), "n": int(m.sum())}
    for q, ch in KEY.items():
        out[q] = float(d[m, ix[ch]].mean())
        out[f"{q}_std_pct"] = 100.0 * float(d[m, ix[ch]].std()) / abs(out[q])
        out[f"{q}_drift_pct"] = 100.0 * (out[q] / float(d[m1, ix[ch]].mean()) - 1.0)
    if not channels:
        return out

    def mean(ch):
        return np.array([d[m, ix[f"AB1N{j:03d}{ch}"]].mean() for j in range(1, 51)])

    vx0 = np.array([mean_components(d[m, ix[f"AB1N{j:03d}Vrel"]], d[m, ix[f"AB1N{j:03d}Phi"]])[0] - d[m, ix[f"AB1N{j:03d}Vindx"]].mean() for j in range(1, 51)])
    cone = -4.0 + mean("Curve")
    blade = np.array([[float(x) for x in ln.split()[:6]] for ln in (run_dir / "IEA-15-240-RWT_AeroDyn15_blade.dat").read_text().splitlines()[6:56]])
    span, crv = blade[:, 0], blade[:, 1]
    _x, z_plane = ad_node_position(hub, span, crv, 4.0)
    out.update({"rr": (span + hub) / (hub + 117.0), "cone_deg": cone, "R": r_meas(vx0, U, tilt, cone), "STVz": mean("STVz"), "STVy": mean("STVy"),
                "F8": cand_azimuth_lag(omega, out["DT"], z_plane, cone), "z_plane": z_plane})
    return out


def cmd_dtscan(_a) -> int:
    """README section 13 A: the twins at DT 0.01 / 0.005 / 0.0025: R and STVz against DT, F8, the means, the extrapolation and the measured gap of our BEM."""
    dirs = {0.01: ("nosweep_ch", {"r0": True, "r1": False, "r2": True}), 0.005: ("nosweep_ch_dt005", {"r0": True, "r1": True, "r2": True}), 0.0025: ("nosweep_ch_dt0025", {"r0": True, "r1": True, "r2": True})}
    reads: dict = {}
    for dt, (v, cs) in dirs.items():
        for g, ch in cs.items():
            if dt == 0.01 and g == "r1":
                reads[(dt, g)] = read_twin(RUNDIR / "nosweep" / "r1", channels=False)  # the S6 twin (no channels), same physics
            else:
                reads[(dt, g)] = read_twin(RUNDIR / v / g, 6.0, ch)
    doc: dict = {"rules": {"TOL_R": TOL_R, "STVz_prop_tol": DT_SCALE_PROP_TOL}, "scaling": {}, "means": {}, "steady": {}}
    print("== A(i)-(iii): R and STVz against DT (nodes r/R >= 0.3)")
    for g in ("r0", "r2"):
        ref = reads[(0.01, g)]
        for dt in (0.005, 0.0025):
            r = reads[(dt, g)]
            ratio = dt / 0.01
            i_ = scaling_residual(r["R"], ref["R"], ratio, r["rr"])
            ii = proportionality_dev(r["STVz"], ref["STVz"], ratio, r["rr"])
            iii = rule_residual(r["R"], r["F8"], r["rr"])
            st = [int(np.argmin(np.abs(r["rr"] - x))) for x in (0.51, 0.74, 0.98)]
            doc["scaling"][f"{g}/{dt}"] = {"(i) max|R - ratio R0.01| m/s": i_, "(ii) STVz proportionality": ii, "(iii) F8 residual": iii, "R_at_0.51_0.74_0.98": r["R"][st], "STVz_at_0.51_0.74_0.98": r["STVz"][st], "R_0.01": ref["R"][st], "STVz_0.01": ref["STVz"][st]}
            print(f"  {g} DT {dt}: (i) max {i_['max_abs']:.2e} pass {i_['pass']} | (ii) max rel {ii['max_rel']:.4f} pass {ii['pass']} | (iii) F8 max {iii['max_abs']:.2e} pass {iii['pass']} | R {np.round(r['R'][st], 4)} (0.01: {np.round(ref['R'][st], 4)}) STVz {np.round(r['STVz'][st], 4)} (0.01: {np.round(ref['STVz'][st], 4)})")
    comp = json.loads((T31_OUT / "twin_compare.json").read_text())
    print("== means (AeroDyn rigid twin r0 and deltas of r1, r2 in % of r0) against DT")
    for q in ("thrust", "torque", "power"):
        row = {}
        for g in ("r0", "r1", "r2"):
            qs = [reads[(dt, g)][q] for dt in DT_LEVELS]
            row[g] = {"values": qs, "richardson": richardson(*qs)}
        for g in ("r1", "r2"):
            dl = [pct(reads[(dt, g)][q], reads[(dt, "r0")][q]) for dt in DT_LEVELS]
            row[f"delta_{g}"] = {"values_pct": dl, "richardson": richardson(*dl)}
        doc["means"][q] = row
        r0v = row["r0"]
        print(f"  {q:7s} r0 {np.round(np.array(r0v['values']) / 1e6, 6).tolist()} MN|MNm|MW  p {r0v['richardson']['order']}  q0 {r0v['richardson']['q0'] / 1e6:.6f} | delta r2 {np.round(row['delta_r2']['values_pct'], 4).tolist()} % q0 {row['delta_r2']['richardson']['q0']:.4f} | delta r1 {np.round(row['delta_r1']['values_pct'], 4).tolist()} q0 {row['delta_r1']['richardson']['q0']:.4f}")
    g6 = {}
    gap = {}
    for g in ("r2", "r1"):
        ours = comp["rows"][g]["ours_delta_pct"]
        gap[g] = {}
        for q in QS:
            dl = doc["means"][q][f"delta_{g}"]
            gap[g][q] = {"DT0.01": ours[q] - dl["values_pct"][0], "DT0.005": ours[q] - dl["values_pct"][1], "DT0.0025": ours[q] - dl["values_pct"][2], "DT->0": ours[q] - dl["richardson"]["q0"], "DT->0_first_order": ours[q] - dl["richardson"]["first_order"]}
        g6[g] = {q: gap[g][q]["DT0.01"] for q in QS}
    doc["gap_pp"] = gap
    doc["class_DT0"] = {g: classify(g6[g], {q: gap[g][q]["DT->0"] for q in QS}) for g in gap}
    doc["class_DT0_first_order"] = {g: classify(g6[g], {q: gap[g][q]["DT->0_first_order"] for q in QS}) for g in gap}
    print("== measured gap of our BEM (ours - AeroDyn delta), thrust | power pp; S9 estimate r2 -0.229 | +0.146")
    for g in gap:
        for k in ("DT0.01", "DT0.005", "DT0.0025", "DT->0", "DT->0_first_order"):
            print(f"  {g} {k:18s} {gap[g]['thrust'][k]:+.4f} | {gap[g]['power'][k]:+.4f}")
        print(f"  {g} class vs DT 0.01: {doc['class_DT0'][g]['verdict']} (first-order: {doc['class_DT0_first_order'][g]['verdict']})")
    for (dt, g), r in reads.items():
        doc["steady"][f"{dt}/{g}"] = {"thrust_std_pct": r["thrust_std_pct"], "power_std_pct": r["power_std_pct"], "thrust_drift_pct": r["thrust_drift_pct"], "power_drift_pct": r["power_drift_pct"], "n": r["n"]}
    print("steady: max std %", max(max(v["thrust_std_pct"], v["power_std_pct"]) for v in doc["steady"].values()), "max |drift| %", max(max(abs(v["thrust_drift_pct"]), abs(v["power_drift_pct"])) for v in doc["steady"].values()))
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "dt_twins.json").write_text(json.dumps(jsonable(doc), indent=1) + "\n")
    return 0


OURS_N20 = {  # run 11780239 (T24 / T5f report `tight60_false_report`): the numbers the L5 rows compare against the OpenFAST references
    "power_MW": 15.3978, "thrust_MN": 2.2361, "torque_MNm": 19.4495, "tip_flap_m": 14.19096, "tip_edge_m": -1.43451,
    "twist_0.6": -0.37884, "twist_0.8": -2.14443, "twist_0.95": -4.27023, "delta_power": -2.735, "delta_thrust": -10.157, "delta_torque": -2.735,
}


def cmd_refscan(_a) -> int:
    """README section 13 C: the T3 references (SONATA flexible and rigid) at DT 0.01 (control) / 0.005 / 0.0025, the reads of the L5 report, the verdict per quantity."""
    import l5tw_t5d_defs as D

    S = t31().S
    kp, _, _ = t31().T4.kp_rows(D.BD_MAIN.read_text())
    z_qp = S.arc_to_z(kp[:, 0], kp[:, 2], t31().T4.qp_arcs())
    reads: dict = {}
    for dt, v in zip(DT_LEVELS, ("ref_dt010", "ref_dt005", "ref_dt0025"), strict=True):
        for g in ("flex", "rigid"):
            names, d = S.read_fast_out(RUNDIR / v / g / "run.out")
            reads[(dt, g)] = ref_reads(names, d, z_qp, hub=D.HUB, R=D.R)
            reads[(dt, g)]["DT"] = read_dt(RUNDIR / v / g / "run.fst")
            print("read", v, g, "DT", reads[(dt, g)]["DT"], "samples/rev", reads[(dt, g)]["n_samples"], flush=True)
    stored = json.loads((REPO / "logs/l5_twoway/t3/means.json").read_text())["table"]
    rows: dict = {}
    for q in ("power_MW", "thrust_MN", "torque_MNm", "tip_flap_m", "tip_edge_m"):
        for g in ("flex", "rigid"):
            rows[f"{q}/{g}"] = ("other", [reads[(dt, g)][q] for dt in DT_LEVELS])
    for x in ("0.6", "0.8", "0.95"):
        rows[f"twist_{x}/flex"] = ("other", [reads[(dt, "flex")]["twist_deg"][x] for dt in DT_LEVELS])
    rows["tip_rot_deg/flex"] = ("other", [reads[(dt, "flex")]["tip_rot_deg"] for dt in DT_LEVELS])
    for q in ("power_MW", "thrust_MN", "torque_MNm"):
        rows[f"delta_{q.split('_')[0]}"] = ("delta", [pct(reads[(dt, "flex")][q], reads[(dt, "rigid")][q]) for dt in DT_LEVELS])
    table = {}
    for name, (kind, qs) in rows.items():
        sc = scale_for(kind, qs[0])
        table[name] = {"kind": kind, "values": qs, "convergence": dt_convergence(*qs, sc), "richardson": richardson(*qs)}
    ours = {"power_MW/flex": OURS_N20["power_MW"], "thrust_MN/flex": OURS_N20["thrust_MN"], "torque_MNm/flex": OURS_N20["torque_MNm"], "tip_flap_m/flex": OURS_N20["tip_flap_m"], "tip_edge_m/flex": OURS_N20["tip_edge_m"],
            "twist_0.6/flex": OURS_N20["twist_0.6"], "twist_0.8/flex": OURS_N20["twist_0.8"], "twist_0.95/flex": OURS_N20["twist_0.95"], "delta_power": OURS_N20["delta_power"], "delta_thrust": OURS_N20["delta_thrust"], "delta_torque": OURS_N20["delta_torque"]}
    for k, o in ours.items():
        t = table[k]
        q0 = t["richardson"]["q0"]
        if t["kind"] == "delta":
            t["ours"], t["gap_pp_DT0.01"], t["gap_pp_DT->0"] = o, o - t["values"][0], o - q0
        else:
            t["ours"], t["rel_pct_DT0.01"], t["rel_pct_DT->0"] = o, pct(o, t["values"][0]), pct(o, q0)
    ctrl = {f"{q}/{g}": reads[(0.01, g)][q] / stored[f"sonata_{g}"][q] - 1.0 for q in ("power_MW", "thrust_MN", "torque_MNm", "tip_flap_m", "tip_edge_m") for g in ("flex", "rigid")}
    health = {f"{dt}/{g}": {"drift_pct": r["drift_pct"], "rel_std_pct": r["rel_std_pct"], "n": r["n_samples"]} for (dt, g), r in reads.items()}
    doc = {"rule": {"delta_scale_pp": DELTA_SCALE_PP, "other_scale_rel": OTHER_SCALE_REL}, "table": table, "control_vs_T3_stored_rel": ctrl, "health": health, "reads": {f"{dt}/{g}": r for (dt, g), r in reads.items()}}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "dt_refs.json").write_text(json.dumps(jsonable(doc), indent=1) + "\n")
    print("control (DT 0.01, ES14.6E3) vs the T3 stored 4-digit values, max |rel|:", max(abs(v) for v in ctrl.values()))
    print(f"{'quantity':18s} {'DT0.01':>11s} {'DT0.005':>11s} {'DT0.0025':>11s} {'DT->0':>11s} {'p':>6s} {'move':>9s}  verdict")
    for k, t in table.items():
        v = t["values"]
        c = t["convergence"]
        p_ = t["richardson"]["order"]
        print(f"{k:18s} {v[0]:11.5f} {v[1]:11.5f} {v[2]:11.5f} {t['richardson']['q0']:11.5f} {('%.2f' % p_) if p_ is not None else 'n/a':>6s} {c['move_total']:+9.4f}  {c['verdict']} (scale {c['scale']:.3g})")
    for k in ours:
        t = table[k]
        print(k, "ours", t["ours"], {kk: round(vv, 3) for kk, vv in t.items() if kk.startswith(("rel_pct", "gap_pp"))})
    print("max std % / max |drift| % over the runs:", max(max(r["rel_std_pct"].values()) for r in reads.values()), max(max(abs(x) for x in r["drift_pct"].values()) for r in reads.values()))
    return 0


def cmd_lagscan(_a) -> int:
    """README section 18 item 2: the lag ratio lambda of the part-3 channel twins with one coupling switch each (baseline, RhoInf 0.5, ElastoDyn-only blades, loose coupling)."""
    omega = 7.56 * np.pi / 30.0
    runs = [("baseline", "nosweep_ch", "r0"), ("baseline", "nosweep_ch", "r2"), ("RhoInf 0.5", "nosweep_ch_rho05", "r0"), ("RhoInf 0.5", "nosweep_ch_rho05", "r2"),
            ("CompElast 1 (ElastoDyn blades)", "nosweep_ch_edonly", "r0"), ("ModCoupling 1 (loose)", "nosweep_ch_loose", "r0")]
    doc: dict = {}
    print(f"{'switch':32s} {'case':4s} {'lambda':>8s} {'STVz 0.51 / 0.74 / 0.98 [m/s]':>34s} {'STVy 0.98':>10s} {'R 0.51 / 0.74 / 0.98 [m/s]':>30s} {'thrust MN':>10s} {'power MW':>9s}")
    for label, v, g in runs:
        d_ = RUNDIR / v / g
        if not (d_ / "run.out").exists():
            print(f"{label:32s} {g:4s} no run.out")
            continue
        try:
            r = read_twin(d_, 6.0, True)
        except Exception as exc:  # noqa: BLE001
            print(f"{label:32s} {g:4s} read failed: {exc}")
            continue
        st = [int(np.argmin(np.abs(r["rr"] - x))) for x in (0.51, 0.74, 0.98)]
        lam = lag_lambda(r["STVz"], r["STVy"], omega, r["DT"], r["rr"])
        lam_c = lag_lambda_cos(r["STVz"], r["STVy"], r["cone_deg"], omega, r["DT"], r["rr"])
        rho = 0.5 if "rho05" in v else 1.0
        doc[f"{v}/{g}"] = {"label": label, "lambda": lam, "lambda_cos": lam_c, "pred_2gamma_prime_over_h": 2.0 * gamma_prime_over_h(rho), "RhoInf": rho, "STVz_stations": r["STVz"][st], "STVy_098": float(r["STVy"][st[2]]), "R_stations": r["R"][st], "thrust": r["thrust"], "power": r["power"],
                           "thrust_std_pct": r["thrust_std_pct"], "power_std_pct": r["power_std_pct"], "DT": r["DT"]}
        print(f"{label:32s} {g:4s} {lam:8.4f} cos-corrected {lam_c:7.4f} (2 gamma'/h {2.0 * gamma_prime_over_h(rho):.4f}) {np.array2string(r['STVz'][st], precision=4):>34s} {r['STVy'][st[2]]:10.3f} {np.array2string(r['R'][st], precision=4):>30s} {r['thrust'] / 1e6:10.5f} {r['power'] / 1e6:9.4f}")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "lag_b.json").write_text(json.dumps(jsonable(doc), indent=1) + "\n")
    return 0


def cmd_refscan5(_a) -> int:
    """README section 18 items 1, 1b, 4: the T3 references at DT 0.01 / 0.005 / 0.0025 / 0.00125 (+ the loose-coupled runs), convergence, Richardson with its uncertainty, table D."""
    import l5tw_t5d_defs as D

    S = t31().S
    kp, _, _ = t31().T4.kp_rows(D.BD_MAIN.read_text())
    z_qp = S.arc_to_z(kp[:, 0], kp[:, 2], t31().T4.qp_arcs())
    tight = {0.01: "ref_dt010", 0.005: "ref_dt005", 0.0025: "ref_dt0025", 0.00125: "ref_dt00125"}
    loose = {0.01: "ref_loose010", 0.005: "ref_loose005"}
    reads: dict = {}
    for tag, dts in (("tight", tight), ("loose", loose)):
        for dt, v in dts.items():
            for g in ("flex", "rigid"):
                f = RUNDIR / v / g / "run.out"
                if not f.exists():
                    continue
                names, d = S.read_fast_out(f)
                if not np.all(np.isfinite(d)):
                    print("non-finite output in", v, g)
                    continue
                reads[(tag, dt, g)] = ref_reads(names, d, z_qp, hub=D.HUB, R=D.R)
                print("read", v, g, "DT", read_dt(RUNDIR / v / g / "run.fst"), "t_end", float(d[-1, 0]), flush=True)

    def series(tag, dts, getter):
        return [getter(reads[(tag, dt, "flex")], reads[(tag, dt, "rigid")]) for dt in dts]

    getters = {}
    for q in ("power_MW", "thrust_MN", "torque_MNm", "tip_flap_m", "tip_edge_m"):
        for g in ("flex", "rigid"):
            getters[f"{q}/{g}"] = ("other", (lambda f, r, q=q, g=g: (f if g == "flex" else r)[q]))
    for x in ("0.6", "0.8", "0.95"):
        getters[f"twist_{x}/flex"] = ("other", (lambda f, r, x=x: f["twist_deg"][x]))
    getters["tip_rot_deg/flex"] = ("other", (lambda f, r: f["tip_rot_deg"]))
    for q in ("power_MW", "thrust_MN", "torque_MNm"):
        getters[f"delta_{q.split('_')[0]}"] = ("delta", (lambda f, r, q=q: pct(f[q], r[q])))
    dts4 = list(tight)
    table = {}
    for name, (kind, get) in getters.items():
        vals = series("tight", dts4, get)
        sc = scale_for(kind, vals[0])
        rp = richardson_pairs(vals)
        row = {"kind": kind, "values": vals, "scale": sc, "converged_at": converged_dt(vals, dts4, sc), "richardson": rp,
               "last_halving_move": vals[3] - vals[2], "move_0.01_to_last": vals[3] - vals[0]}
        lv = [get(reads[("loose", dt, "flex")], reads[("loose", dt, "rigid")]) for dt in loose if ("loose", dt, "flex") in reads and ("loose", dt, "rigid") in reads]
        if lv:
            row["loose_values"] = lv
            row["loose_corroborates_q0"] = [corroborates(v, rp["q0_last"], rp["uncertainty"], sc) for v in lv]
            row["loose_minus_q0"] = [v - rp["q0_last"] for v in lv]
        table[name] = row
    ours = {"power_MW/flex": OURS_N20["power_MW"], "thrust_MN/flex": OURS_N20["thrust_MN"], "torque_MNm/flex": OURS_N20["torque_MNm"], "tip_flap_m/flex": OURS_N20["tip_flap_m"], "tip_edge_m/flex": OURS_N20["tip_edge_m"],
            "twist_0.6/flex": OURS_N20["twist_0.6"], "twist_0.8/flex": OURS_N20["twist_0.8"], "twist_0.95/flex": OURS_N20["twist_0.95"], "delta_power": OURS_N20["delta_power"], "delta_thrust": OURS_N20["delta_thrust"], "delta_torque": OURS_N20["delta_torque"]}
    for k, o in ours.items():
        t = table[k]
        v0, q0 = t["values"][0], t["richardson"]["q0_last"]
        t["ours"] = o
        t["old"] = {"rel_pct": rel_pct(o, v0), "verdict": s5_verdict(rel_pct(o, v0)), "gap": o - v0}
        t["new"] = {"rel_pct": rel_pct(o, q0), "verdict": s5_verdict(rel_pct(o, q0)), "gap": o - q0, "gap_uncertainty": t["richardson"]["uncertainty"]}
    # our rigid against the OpenFAST rigid (T5 report line "Our rigid vs OpenFAST rigid")
    ours_rigid = {"power_MW": 15.830721, "thrust_MN": 2.488962, "torque_MNm": 15.830721 / (7.56 * np.pi / 30.0)}
    for q, o in ours_rigid.items():
        t = table[f"{q}/rigid"]
        v0, q0 = t["values"][0], t["richardson"]["q0_last"]
        t["ours"], t["old"], t["new"] = o, {"rel_pct": rel_pct(o, v0), "verdict": s5_verdict(rel_pct(o, v0)), "gap": o - v0}, {"rel_pct": rel_pct(o, q0), "verdict": s5_verdict(rel_pct(o, q0)), "gap": o - q0, "gap_uncertainty": t["richardson"]["uncertainty"]}
    doc = {"dts": dts4, "table": table, "health": {f"{t}/{dt}/{g}": {"drift_pct": r["drift_pct"], "rel_std_pct": r["rel_std_pct"], "n": r["n_samples"]} for (t, dt, g), r in reads.items()}}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "dt_refs5.json").write_text(json.dumps(jsonable(doc), indent=1) + "\n")
    print(f"{'quantity':16s} {'0.01':>10s} {'0.005':>10s} {'0.0025':>10s} {'0.00125':>10s} | {'q0':>10s} {'p':>5s} {'unc':>8s} {'1st':>10s} | conv@  last-move  loose0.01 loose0.005")
    for k, t in table.items():
        v, rp = t["values"], t["richardson"]
        lv = t.get("loose_values", [])
        print(f"{k:16s} {v[0]:10.5f} {v[1]:10.5f} {v[2]:10.5f} {v[3]:10.5f} | {rp['q0_last']:10.5f} {rp['order_last'] if rp['order_last'] is not None else float('nan'):5.2f} {rp['uncertainty']:8.5f} {rp['first_order']:10.5f} | {t['converged_at']}  {t['last_halving_move']:+.4f}  " + "  ".join(f"{x:10.5f}" for x in lv))
    print("table D (ours vs reference): old DT 0.01 -> new q0")
    for k in list(ours) + [f"{q}/rigid" for q in ours_rigid]:
        t = table[k]
        print(f"{k:16s} ours {t['ours']:10.5f}  old rel {t['old']['rel_pct']:+8.3f} % {t['old']['verdict']:4s} gap {t['old']['gap']:+8.4f} -> new rel {t['new']['rel_pct']:+8.3f} % {t['new']['verdict']:4s} gap {t['new']['gap']:+8.4f} +- {t['new']['gap_uncertainty']:.4f}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    for n in ("decks", "run", "strips", "where"):
        p = sp.add_parser(n)
        p.add_argument("variant", choices=sorted(variants()))
        p.add_argument("cases", nargs="*" if n in ("run",) else "*")
        if n == "strips":
            p.add_argument("--snap", type=Path, default=SCRATCH / "tmp/l5_t22/snap")
    sp.add_parser("means")
    sp.add_parser("compare")
    sp.add_parser("part3")
    sp.add_parser("dtscan")
    sp.add_parser("refscan")
    sp.add_parser("lagscan")
    sp.add_parser("refscan5")
    p2 = sp.add_parser("part2")
    p2.add_argument("stage", choices=["stations", "mirror", "cone", "induction", "sweep", "noinduction", "transplant"])
    p2.add_argument("--snap", type=Path, default=SCRATCH / "tmp/l5_t22/snap")
    p2.add_argument("--base", choices=["t31", "nosweep", "wake0"], default="t31", help="AeroDyn twins of the comparison: the T31 ones or the sweep-free ones of S6 / S7")
    a = ap.parse_args(argv)
    return {"decks": cmd_decks, "run": cmd_run, "means": cmd_means, "compare": cmd_compare, "strips": cmd_strips, "where": cmd_where, "part2": cmd_part2, "part3": cmd_part3, "dtscan": cmd_dtscan, "refscan": cmd_refscan, "lagscan": cmd_lagscan, "refscan5": cmd_refscan5}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
