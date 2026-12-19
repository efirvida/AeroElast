"""L5 T76 (logs/l5_twoway/t76/README.md): the reading of the flap-stiffness reconciliation (login node, no snapshot needed).

    scripts/aeroenv.sh python tools/l5tw_t76_read.py report --shell logs/l5_twoway/t76/shell_m5.json --bd logs/l5_twoway/t76/bd_m5.json --out logs/l5_twoway/t76/report_m5 [--instrument <json>]
    scripts/aeroenv.sh python tools/l5tw_t76_read.py sens-sets --bd logs/l5_twoway/t76/bd_m5.json --of logs/l5_twoway/t68/of_sets.json --out logs/l5_twoway/t76/of_sets_t76.json
    scripts/aeroenv.sh python tools/l5tw_t76_read.py m3p-case --run <run dir> --dst $SCRATCH/tmp/l5_t76/m3p

``report`` forms Q1 (the reconciliation table, the uniform-EI and Euler-Bernoulli arithmetic), Q2 (the split of the rotating ratio, where along the span), Q3 (the replay of the instrument, when ``--instrument`` is given) and Q4
(the statement) exactly with the rules fixed in the README before any number was computed; pure helpers are tested in ``tools/tests/test_l5tw_t76_read.py`` and ``test_l5tw_t76_core.py``.  ``sens-sets`` writes the instrument's
``of_sets`` file with one extra set per blade whose FLAP channel is the BeamDyn linear total (rotating, the run's loads); ``m3p-case`` writes the scratch case of the closest approximation to L3's mesh (README 2).
Measurement only; nothing under ``src/`` is touched.
"""

from __future__ import annotations

import argparse
import copy
import json
import shutil
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t76_core as CORE  # noqa: E402

R_ROTOR, R_HUB, PRECONE_DEG = 120.97, 3.97, -4.0
HUB_CENTER = (0.0, 0.0, -R_HUB)
BAND = (0.2, 0.85)  # the S-1 band of eta (L3: 0.2-0.85 of the tip z)
EDGES_RR = (0.0, 0.3, 0.5, 0.7, 0.85, 0.95, 1.0)  # segment edges of README R-3 (r/R at the hub datum; the first edge is the root z = 0)
ZONES = {"inboard": (0.0, 0.5), "mid": (0.5, 0.8), "outboard": (0.8, 1.0001)}
SHELL_JSON_RATIOS = REPO / "logs/l3v2/sections/shell.json"
DECK_BLADE = REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT/IEA-15-240-RWT_BeamDyn_blade.dat"
SONATA_BLADE = REPO / "logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat"
FIELD_C = REPO / "logs/l5_twoway/t64/long/means.npz"
L3_LC4_PCT, L3_LC1_PCT, L3_LC2_PCT = -5.229, -4.754, 3.419
L23_EB_PCT = {"LC2": 2.335, "LC4": -1.159}  # T18 predictions from the sections (odd/tasks/l3-v2-closure.md L23)
T44 = {"tip_flap_pct": 5.26, "torque_pct": -0.319, "thrust_pct": -0.291}  # L77, V4
L178F = {"D1": -0.447, "D2": -0.447, "D3": -0.238}  # replacing only the flap channel by OpenFAST's (carrier_fo, q0)
F1 = {"gap_m": -0.880, "linear_m": -1.134}  # L180, tip flap, shell - OpenFAST and shell - BDlin


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
STATE_OPERATOR = {"parked": "K", "rot": "K_eff"}


def recon_rows(shell: dict, bd: dict) -> list[dict]:
    """One row per (load case, state): the shell tip flap increment (parked = K, rotating = K_eff) and BeamDyn's (SONATA, deck) and the ratios; rotating rows also carry the K + K_G solve."""
    rows = []
    for case in ("a", "b", "c"):
        for state in ("parked", "rot"):
            op = STATE_OPERATOR[state]
            sh = float(shell["cases"][case][op]["tip_flap"])
            son = float(bd["cases"]["sonata"][state][case]["tip_flap_inc"])
            dk = float(bd["cases"]["deck"][state][case]["tip_flap_inc"])
            row = {"case": case, "state": state, "operator": op, "shell": sh, "bd_sonata": son, "bd_deck": dk, **CORE.table_row(sh, son, dk)}
            row["r_kg_vs_sonata"] = float(shell["cases"][case]["K+K_G"]["tip_flap"]) / son - 1.0 if state == "rot" else None
            rows.append(row)
    return rows


def flap_loads_blade_frame(X, F, precone_deg: float, center=HUB_CENTER):
    """``(z, flap)`` of nodal forces ``F`` at the points ``X``: blade-frame height and the flap component (BeamDyn x = the straight blade frame's y)."""
    import l5tw_t5d_core as C

    xb = C.to_blade_frame_points(np.asarray(X, float), precone_deg, center)
    fb = C.to_blade_frame_vectors(np.asarray(F, float), precone_deg)
    return np.asarray(xb[:, 2], float), np.asarray(fb[:, 1], float)


def flap_moment(X, F, z_grid, precone_deg: float = PRECONE_DEG, center=HUB_CENTER) -> np.ndarray:
    """Flap bending moment of the nodal field about each station of ``z_grid``."""
    z, flap = flap_loads_blade_frame(X, F, precone_deg, center)
    return CORE.moment_from_loads(z_grid, z, flap)


def flap_at_rr(z, w, rr: float) -> float:
    """Value of a profile at the hub-datum station ``r / R = rr`` (``z = rr R - R_hub``)."""
    return float(np.interp(rr * R_ROTOR - R_HUB, np.asarray(z, float), np.asarray(w, float)))


def band_mean(eta, ratio, lo: float = BAND[0], hi: float = BAND[1]) -> float:
    """Mean of ``ratio`` over the S-1 band of eta (inclusive)."""
    eta, ratio = np.asarray(eta, float), np.asarray(ratio, float)
    m = (eta >= lo) & (eta <= hi)
    return float(ratio[m].mean())


def section_profiles(deck_text: str, sonata_text: str, shell_ratio_eta, shell_ratio, length: float) -> dict:
    """EI_flap (README 2: ``CORE.ei_flap_min``) of the deck and the SONATA blade at the 26 stations, and the shell's (``shell.json`` ratio to the deck, interpolated in eta)."""
    eta_d, k_d, _ = CORE.parse_beamdyn_blade(deck_text)
    eta_s, k_s, _ = CORE.parse_beamdyn_blade(sonata_text)
    if not np.allclose(eta_d, eta_s):
        raise ValueError("the deck and the SONATA blade files do not share their stations")
    ei_d = np.array([CORE.ei_flap_min(k) for k in k_d])
    ei_s = np.array([CORE.ei_flap_min(k) for k in k_s])
    ratio = np.interp(eta_d, np.asarray(shell_ratio_eta, float), np.asarray(shell_ratio, float))
    return {"eta": eta_d, "z": eta_d * float(length), "ei_deck": ei_d, "ei_sonata": ei_s, "ei_shell": ei_d * ratio, "ratio_shell_deck": ratio}


def refine(s: dict, dz: float = 0.25) -> dict:
    """The section profiles on a fine grid (linear in z) for the Euler-Bernoulli integrals."""
    z = np.arange(0.0, float(s["z"][-1]) + 0.5 * dz, dz)
    out = {"z": z}
    for k in ("ei_deck", "ei_sonata", "ei_shell"):
        out[k] = np.interp(z, s["z"], s[k])
    return out


def eb_row(s: dict, moment) -> dict:
    """Euler-Bernoulli tip-flap ratios (fractions) of the three section sets under one moment distribution on the grid ``s['z']``."""
    w = {k: CORE.eb_tip_response(s["z"], s[f"ei_{k}"], moment) for k in ("shell", "deck", "sonata")}
    return {"shell_vs_deck": w["shell"] / w["deck"] - 1.0, "shell_vs_sonata": w["shell"] / w["sonata"] - 1.0, "deck_vs_sonata": w["deck"] / w["sonata"] - 1.0, "tip": w}


def sens_set(of_doc: dict, base_name: str, z_src, flap_total, new_name: str | None = None) -> dict:
    """A copy of the instrument's ``of_sets`` document in which the FLAP channel of set ``base_name`` is the profile ``flap_total`` given on ``z_src`` (BeamDyn's driver stations), interpolated onto the set's own
    ``z_qp`` (OpenFAST's output stations: the two differ by < 0.05 m); with ``new_name`` the set is added beside the original.  ``z_src`` must cover the set's stations to within 0.05 m."""
    out = copy.deepcopy(of_doc)
    src = out["sets"][base_name]
    z_of = np.asarray(src["flex"]["z_qp"], float)
    z_src = np.asarray(z_src, float)
    if abs(z_src[0] - z_of[0]) > 0.05 or abs(z_src[-1] - z_of[-1]) > 0.05:
        raise ValueError(f"the profile spans {z_src[0]:.3f} .. {z_src[-1]:.3f} m, the set {z_of[0]:.3f} .. {z_of[-1]:.3f} m")
    target = copy.deepcopy(src) if new_name else src
    target["flex"]["bd"]["flap"] = [float(v) for v in np.interp(z_of, z_src, np.asarray(flap_total, float))]
    if new_name:
        out["sets"][new_name] = target
    return out


def sens_rows(instr: dict, names) -> dict:
    """Per set: D1-D3 (pp) and the nodal means (%) of the flap-replaced variant ``V2_flap`` minus our own field ``V0_ours`` of the same instrument job."""
    out = {}
    for n in names:
        v = instr["sets"][n]["variants"]
        v0, v2 = v["V0_ours"], v["V2_flap"]
        out[n] = {"delta_pp": {k: v2["D_fed"][k] - v0["D_fed"][k] for k in ("D1", "D2", "D3")},
                  "delta_means_pct": {k: 100.0 * (v2["fed"][k] / v0["fed"][k] - 1.0) for k in ("power", "torque", "thrust")}, "V0": v0["D_fed"], "V2_flap": v2["D_fed"]}
    return out


def m3p_case_yaml(text: str) -> str:
    """The solid yaml of the run's case with the two post-merge mesher settings removed: no ``web_min_thickness`` and ``tip_cap: false`` (the closest the current mesher gets to the mesh L3 used; README 2)."""
    import yaml

    d = yaml.safe_load(text)
    params = d["mesh"]["generator"]["params"]
    if "web_min_thickness" not in params:
        raise ValueError("no web_min_thickness in the mesh params: this is not the case of the L5 production run")
    del params["web_min_thickness"]
    params["tip_cap"] = False
    return yaml.safe_dump(d, sort_keys=False)


# ------------------------------------------------------------------------------------------------------------
# the report
# ------------------------------------------------------------------------------------------------------------
QUOTED = [
    {"id": "S-1", "what": "EI_flap, mean |rel err| 0.2-0.85, sign + (shell stiffer)", "value": "+4.97 %", "load": "sectional (static unit responses)", "reference": "BeamDyn DECK principal EI, elastic centre", "blade": "official deck",
     "mesh": "L3: N20 gmsh AR 1, 38485 nodes / 39648 elements (pre-merge)", "operator": "K only", "state": "parked", "source": "l3-v2-closure L134, L87"},
    {"id": "S-2 LC1", "what": "tip flap, gravity, signed shell / BD - 1", "value": f"{L3_LC1_PCT:+.2f} %", "load": "self weight", "reference": "OpenFAST BeamDyn p60, linear static", "blade": "official deck",
     "mesh": "L3 (as S-1)", "operator": "K only", "state": "parked", "source": "L23, L75"},
    {"id": "S-2 LC4", "what": "tip flap, 5 kN/m uniform flap load", "value": f"{L3_LC4_PCT:+.2f} %", "load": "5 kN/m uniform", "reference": "OpenFAST BeamDyn p60, linear static", "blade": "official deck",
     "mesh": "L3 (as S-1)", "operator": "K only", "state": "parked", "source": "L23, L75"},
    {"id": "S-2 LC2", "what": "tip flap, 1 MN tip force (info only in L3)", "value": f"{L3_LC2_PCT:+.2f} %", "load": "1 MN at the tip", "reference": "OpenFAST BeamDyn p60, linear static", "blade": "official deck",
     "mesh": "L3 (as S-1)", "operator": "K only", "state": "parked", "source": "L23, L75"},
    {"id": "T2 / L9", "what": "tip flap, one-way gate (min-norm)", "value": "-0.24 % (deck) / -3.99 % (SONATA)", "load": "production loads, binned, OLD projector (radial width)", "reference": "BeamDyn scale 1 = geometrically NONLINEAR (L11 correction)",
     "blade": "deck / SONATA", "mesh": "N20 gmsh AR 1, frozen b43aa73a (pre-merge)", "operator": "K + K_G + K_SP + centrifugal", "state": "rotating 7.56 rpm", "source": "l5-two-way L9, L11"},
    {"id": "L180 F1 linear", "what": "tip flap, (shell - BDlin) / OpenFAST; shell / BDlin - 1 = -7.43 %", "value": "-7.56 %", "load": "run 11790528 mean nodal loads, corrected projector", "reference": "BeamDyn LINEAR (scale 0.01)",
     "blade": "SONATA", "mesh": "L5: N20 merged, 38485 nodes / 39667 elements (tip cap, web floor 1 mm)", "operator": "K + K_G + K_SP + centrifugal", "state": "rotating 7.56 rpm", "source": "l5-two-way L180, T68 README 7.2"},
]


def _fmt(x, p=3):
    return "n/a" if x is None else f"{x:+.{p}f}"


def _pct(x):
    return "n/a" if x is None else f"{100.0 * x:+.2f}"


def build_report(shell: dict, bd: dict, instr: dict | None = None) -> dict:
    rows = recon_rows(shell, bd)
    by = {(r["case"], r["state"]): r for r in rows}
    shell_json = json.load(open(SHELL_JSON_RATIOS))
    eta26 = np.asarray(shell_json["eta"], float)
    sec = section_profiles(DECK_BLADE.read_text(), SONATA_BLADE.read_text(), eta26, shell_json["ratios"]["ei_flap"], length=float(shell_json["z_m"][-1]))
    fine = refine(sec)
    fields = {k: np.load(v["path"]) for k, v in shell["fields"].items() if k in ("a", "b")}
    fields["c"] = np.load(FIELD_C)
    moments = {k: flap_moment(f["X"], f["F"], fine["z"]) for k, f in fields.items()}
    eb = {k: eb_row(fine, m) for k, m in moments.items()}
    lc_m = {"LC2": 1.0 * (fine["z"][-1] - fine["z"]), "LC4": 0.5 * (fine["z"][-1] - fine["z"]) ** 2}
    eb_g = {k: CORE.eb_gate(100.0 * eb_row(fine, m)["shell_vs_deck"], L23_EB_PCT[k]) for k, m in lc_m.items()}
    band_ratio_deck = band_mean(sec["eta"], sec["ratio_shell_deck"])
    band_ratio_sonata = band_mean(sec["eta"], sec["ei_shell"] / sec["ei_sonata"])
    uni_deck = CORE.uniform_ei_prediction(1.0497)
    rot_pred = {}
    for case in "abc":
        w_k = shell["cases"][case]["K"]["tip_flap"]
        w_e = shell["cases"][case]["K_eff"]["tip_flap"]
        rot_pred[case] = CORE.rotating_uniform_prediction(w_k, w_e, 1.0497)
    c_rot, c_par = by[("c", "rot")], by[("c", "parked")]
    split = CORE.split_terms(CORE.uniform_ei_prediction(band_ratio_sonata), eb["c"]["shell_vs_sonata"], c_par["r_vs_sonata"], c_rot["r_vs_sonata"])
    # where: contributions of the segments to (shell - BeamDyn SONATA) tip flap, c parked and rotating (also deck, a, b parked for the record)
    zc = np.linspace(0.0, 117.0, 469)
    edges_z = [max(0.0, e * R_ROTOR - R_HUB) for e in EDGES_RR]
    where = {}
    for case in "abc":
        for state in ("parked", "rot"):
            op = STATE_OPERATOR[state]
            ps = shell["cases"][case][op]
            w_sh = np.interp(zc, ps["z"], ps["flap"])
            for blade in ("sonata", "deck"):
                w_bd = np.interp(zc, bd["z"], bd["cases"][blade][state][case]["inc"]["flap"])
                seg = CORE.segment_contributions(zc, w_sh, w_bd, edges_z, tip=117.0)
                zs = CORE.zone_shares([seg["contributions"][0] + seg["root_term"], *seg["contributions"][1:]], EDGES_RR, ZONES)  # the root term belongs to the inboard zone
                where[f"{case} {state} vs {blade}"] = {**seg, "zone_shares": zs["shares"], "zone_class": CORE.zone_class(zs["shares"]), "ei_ratio_shell_over_bd": CORE.segment_stiffness_ratio(zc, w_sh, w_bd, edges_z)}
    rr_station = {f"{case} {state}": {"flap_ratio_at_rr": {str(rr): float(flap_at_rr(shell["cases"][case][STATE_OPERATOR[state]]["z"], shell["cases"][case][STATE_OPERATOR[state]]["flap"], rr)
                                                                         / flap_at_rr(bd["z"], bd["cases"]["sonata"][state][case]["inc"]["flap"], rr) - 1.0) for rr in (0.3, 0.5, 0.7, 0.85, 0.95)}}
                  for case in "abc" for state in ("parked", "rot")}
    deck_vs_sonata_c_rot_pct = 100.0 * c_rot["r_deck_vs_sonata"]
    stmt = CORE.statement(100.0 * by[("b", "parked")]["r_vs_deck"], L3_LC4_PCT, deck_vs_sonata_c_rot_pct)
    doc = {"rows": rows, "section_ratio": {"band_mean_shell_over_deck": band_ratio_deck, "band_mean_shell_over_sonata": band_ratio_sonata, "band_mean_sonata_over_deck": float(np.mean(sec["ei_sonata"][(sec["eta"] >= BAND[0]) & (sec["eta"] <= BAND[1])]
                                                                                                                                                   / sec["ei_deck"][(sec["eta"] >= BAND[0]) & (sec["eta"] <= BAND[1])]))},
           "uniform_ei_4_97": {"parked_all_cases": uni_deck, "rotating_K_only_scaled": rot_pred}, "eb": eb, "eb_gate_L23": eb_g, "split_c_rot_vs_sonata_pp": split, "where": where, "rr_station": rr_station, "statement": stmt,
           "sections": {"eta": sec["eta"].tolist(), "ei_deck": sec["ei_deck"].tolist(), "ei_sonata": sec["ei_sonata"].tolist(), "ei_shell": sec["ei_shell"].tolist()}}
    doc["totals_c_rot"] = {"shell_total_tip": shell["rotating_total_run_loads"]["tip_flap"], "r_total_vs_bdlin_pct": 100.0 * (shell["rotating_total_run_loads"]["tip_flap"] / (bd["base"]["sonata"]["rot"]["flap"][-1] + bd["cases"]["sonata"]["rot"]["c"]["tip_flap_inc"]) - 1.0)}
    if instr is not None:
        names = [n for n in instr["sets"] if n.startswith("t76_")]
        sens = sens_rows(instr, names)
        scaled = {k: CORE.scaled_sensitivity(L178F[k], F1["gap_m"], F1["linear_m"]) for k in L178F}
        doc["sensitivity"] = {"replay": sens, "scaled_L178f": scaled, "verdict": {n: {k: CORE.scaling_verdict(scaled[k], sens[n]["delta_pp"][k]) for k in ("D1", "D3")} for n in names if n.endswith("sonata")},
                              "T44_scaled": {"torque_pct": T44["torque_pct"] * 8.0 / T44["tip_flap_pct"], "thrust_pct": T44["thrust_pct"] * 8.0 / T44["tip_flap_pct"]}}
    return doc


def render(doc: dict, shell: dict, bd: dict) -> str:
    L = ["# L5 T76: the flap stiffness difference shell / BeamDyn, reconciled (generated by tools/l5tw_t76_read.py; every number from the jobs' json and the stored L3 / L5 values)\n"]
    g = {**{k: v["pass"] for k, v in shell["gates"].items()}, **{k: v["pass"] for k, v in bd["gates"].items()}}
    L += ["## Gates\n", "| gate | pass |", "|---|---|", *[f"| {k} | {v} |" for k, v in g.items()], ""]
    L += ["## 1. The four flap numbers as published, each with its definition\n", "| id | what | value | load | reference | blade | mesh | operator | state | source |", "|---|---|---|---|---|---|---|---|---|---|"]
    for q in QUOTED:
        L.append("| " + " | ".join(q[k] for k in ("id", "what", "value", "load", "reference", "blade", "mesh", "operator", "state", "source")) + " |")
    L += ["", "## 2. Measured here (tip flap, axis read at z = 117 m, increments per load; one mesh: the L5 N20 merged mesh; ratios in %)\n",
          "| case | state | shell operator | shell [m] | BD SONATA [m] | BD deck [m] | shell / SONATA | shell / deck | deck / SONATA | chain error | (K+K_G) / SONATA |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in doc["rows"]:
        L.append(f"| {r['case']} | {r['state']} | {r['operator']} | {r['shell']:.4f} | {r['bd_sonata']:.4f} | {r['bd_deck']:.4f} | {_pct(r['r_vs_sonata'])} | {_pct(r['r_vs_deck'])} | {_pct(r['r_deck_vs_sonata'])} | {r['chain_error']:.1e} | {_pct(r['r_kg_vs_sonata'])} |")
    t = doc["totals_c_rot"]
    L += ["", f"Total (with the centrifugal base) of the rotating run-load case: shell {t['shell_total_tip']:.4f} m, shell / BDlin - 1 = {t['r_total_vs_bdlin_pct']:+.2f} % (L180: -7.43 %; the -7.56 % of L180 is (shell - BDlin) / OpenFAST).", ""]
    sr = doc["section_ratio"]
    L += ["## 3. Arithmetic from the sections (cross-mesh: shell.json = L3 mesh)\n", f"* S-1 band mean (eta 0.2-0.85): shell / deck {sr['band_mean_shell_over_deck']:.4f}, SONATA / deck {sr['band_mean_sonata_over_deck']:.4f}, shell / SONATA {sr['band_mean_shell_over_sonata']:.4f} (EI_flap = CORE.ei_flap_min).",
          f"* A uniform +4.97 % of EI_flap predicts {100 * doc['uniform_ei_4_97']['parked_all_cases']:+.2f} % of tip flap in every parked case; rotating, with the centrifugal stiffness unchanged (the shell's own K / K_eff compliances): "
          + ", ".join(f"{c} {100 * v:+.2f} %" for c, v in doc["uniform_ei_4_97"]["rotating_K_only_scaled"].items()) + ".",
          "* Euler-Bernoulli from the section profiles (shell.json ratio x deck, deck, SONATA), parked, each load case's own moment: " + "; ".join(f"{k}: shell/deck {_pct(v['shell_vs_deck'])} %, shell/SONATA {_pct(v['shell_vs_sonata'])} %, deck/SONATA {_pct(v['deck_vs_sonata'])} %" for k, v in doc["eb"].items()),
          "* G-E (helper vs L23): " + "; ".join(f"{k} {v['eb_pp']:+.3f} vs {v['reference_pp']:+.3f} (diff {v['difference_pp']:+.3f} pp, {'PASS' if v['pass'] else 'NOT REPRODUCED'})" for k, v in doc["eb_gate_L23"].items()), ""]
    sp = doc["split_c_rot_vs_sonata_pp"]
    L += ["## 4. Split of the rotating run-load ratio vs SONATA (README R-2, pp, closing exactly)\n", "| bare (sections) | weighting (EB, c) | response (measured parked - EB) | centrifugal (rot - parked) | total |", "|---|---|---|---|---|",
          f"| {sp['bare']:+.2f} | {sp['weighting']:+.2f} | {sp['response']:+.2f} | {sp['centrifugal']:+.2f} | {sp['total']:+.2f} |", ""]
    L += ["## 5. Where along the span (contribution of each r/R segment to shell - BeamDyn tip flap; edges r/R " + ", ".join(f"{e:g}" for e in EDGES_RR) + ")\n",
          "| case / state / reference | tip difference [m] | root term [m] | segment contributions [m] (0-0.3, 0.3-0.5, 0.5-0.7, 0.7-0.85, 0.85-0.95, 0.95-tip) | closure with root / segments only | zone shares (inboard incl. root / mid / outboard) | class | EI_shell / EI_BD per segment, tip segment not read (measured) |", "|---|---|---|---|---|---|---|---|"]
    for k, v in doc["where"].items():
        zs = v["zone_shares"]
        L.append(f"| {k} | {v['tip_difference']:+.4f} | {v['root_term']:+.3f} | " + ", ".join(f"{c:+.3f}" for c in v["contributions"]) + f" | {v['closure_rel']:.1e} {'PASS' if v['closure_pass'] else 'FAIL'} / {v['closure_rel_segments_only']:.1e} {'PASS' if v['closure_pass_segments_only'] else 'FAIL'} | {zs['inboard']:.2f} / {zs['mid']:.2f} / {zs['outboard']:.2f} | {v['zone_class'][1]} {v['zone_class'][0] or ''} | " + ", ".join(f"{x:.3f}" for x in v["ei_ratio_shell_over_bd"][:-1]) + " |")
    L += ["", "Flap ratio shell / SONATA - 1 at r/R 0.3 / 0.5 / 0.7 / 0.85 / 0.95 (%): "]
    for k, v in doc["rr_station"].items():
        L.append(f"* {k}: " + " / ".join(f"{100 * x:+.2f}" for x in v["flap_ratio_at_rr"].values()))
    if "sensitivity" in doc:
        s = doc["sensitivity"]
        L += ["", "## 6. Sensitivity (flap channel := BeamDyn linear total, rotating, run loads; instrument replay, fixed loads, nodal definition)\n", "| set | D1 pp | D2 pp | D3 pp | power % | torque % | thrust % |", "|---|---|---|---|---|---|---|"]
        for n, r in s["replay"].items():
            L.append(f"| {n} | {r['delta_pp']['D1']:+.3f} | {r['delta_pp']['D2']:+.3f} | {r['delta_pp']['D3']:+.3f} | {r['delta_means_pct']['power']:+.3f} | {r['delta_means_pct']['torque']:+.3f} | {r['delta_means_pct']['thrust']:+.3f} |")
        L += ["", f"L178 (f) scaled by the linear share (1.29): D1 = D2 {s['scaled_L178f']['D1']:+.3f} pp, D3 {s['scaled_L178f']['D3']:+.3f} pp; T44 scaled to +8 % tip flap: torque / power {s['T44_scaled']['torque_pct']:+.3f} %, thrust {s['T44_scaled']['thrust_pct']:+.3f} %.", "Scaling verdict (R-4, within 25 % of the replay): " + json.dumps(s["verdict"])]
    L += ["", "## 7. Statement (README R-5)\n", f"{doc['statement']['verdict']}: {doc['statement']['text']}"]
    return "\n".join(L) + "\n"


def cmd_report(a) -> int:
    shell, bd = json.load(open(a.shell)), json.load(open(a.bd))
    instr = json.load(open(a.instrument)) if a.instrument else None
    doc = build_report(shell, bd, instr)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.with_suffix(".json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    a.out.with_suffix(".md").write_text(render(doc, shell, bd))
    print(f"written {a.out.with_suffix('.md')}")
    return 0


def cmd_sens_sets(a) -> int:
    bd, of = json.load(open(a.bd)), json.load(open(a.of))
    z_bd = np.asarray(bd["z"], float)
    out = of
    for blade in ("deck", "sonata"):
        total = np.asarray(bd["base"][blade]["rot"]["flap"], float) + np.asarray(bd["cases"][blade]["rot"]["c"]["inc"]["flap"], float)
        out = sens_set(out, a.base, z_bd, total, new_name=f"t76_{blade}")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out) + "\n")
    print(f"written {a.out}: sets {sorted(out['sets'])}")
    return 0


def cmd_m3p_case(a) -> int:
    src, dst = Path(a.run) / "case", Path(a.dst) / "case"
    if dst.exists():
        raise SystemExit(f"{dst} exists: not overwriting")
    shutil.copytree(src, dst)
    (dst / "solid.yaml").write_text(m3p_case_yaml((src / "solid.yaml").read_text()))
    print(f"written {dst / 'solid.yaml'} (tip_cap false, no web_min_thickness)")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("report", help="the reading (login node)")
    r.add_argument("--shell", type=Path, required=True)
    r.add_argument("--bd", type=Path, required=True)
    r.add_argument("--instrument", type=Path)
    r.add_argument("--out", type=Path, required=True)
    s = sub.add_parser("sens-sets", help="of_sets with one extra set per blade, flap = BeamDyn linear total (rotating, run loads)")
    s.add_argument("--bd", type=Path, required=True)
    s.add_argument("--of", type=Path, required=True)
    s.add_argument("--base", default="carrier_fo")
    s.add_argument("--out", type=Path, required=True)
    m = sub.add_parser("m3p-case", help="a scratch copy of the run's case with the post-merge mesher settings removed")
    m.add_argument("--run", type=Path, required=True)
    m.add_argument("--dst", type=Path, required=True)
    a = ap.parse_args(argv)
    return {"report": cmd_report, "sens-sets": cmd_sens_sets, "m3p-case": cmd_m3p_case}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
