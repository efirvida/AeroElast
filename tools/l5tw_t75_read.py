"""L5 T75 (README logs/l5_twoway/t75/README.md): the records of a structure's response and the readings built from them (pure helpers, ``tools/tests/test_l5tw_t75_read.py``) and the login-node reading command ``read``.

A RECORD is what both structures are reduced to before anything is compared: the tip flap and tip edge (m), and the flap / edge (m) and twist (deg) at r/R 0.6 / 0.8 / 0.95 (hub datum, ``z = x R - hub``), BeamDyn frame, shell twist = rigid-slab
read, BeamDyn twist = ``RDzr``.  The five READS of the three-term rows are the tip flap, the tip edge and the twist at the three stations (T68 7.2).  Measurement only; nothing under ``src/`` is touched.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t68_bd as B68  # noqa: E402
import l5tw_t68_span as SP  # noqa: E402
import l5tw_t75_core as K  # noqa: E402

STATIONS = (0.6, 0.8, 0.95)
READS = ("tip_flap", "tip_edge", "tw_0.6", "tw_0.8", "tw_0.95")
GROUPS = ("cf", "gx", "gy", "gz")


def record(z, flap, edge, twist, tip_flap: float, tip_edge: float, stations=STATIONS) -> dict:
    """The record of one response: station values by interpolation on the span coordinate ``z`` (hub datum) and the tip values as given (shell: extrapolated to z = 117 m, BeamDyn: its last quadrature point)."""
    z = np.asarray(z, float)
    zq = [x * SP.R_ROTOR - SP.R_HUB for x in stations]
    at = lambda v: {str(x): float(np.interp(q, z, np.asarray(v, float))) for x, q in zip(stations, zq, strict=True)}  # noqa: E731
    return {"tip_flap": float(tip_flap), "tip_edge": float(tip_edge), "flap": at(flap), "edge": at(edge), "twist": at(twist)}


def read_vector(rec: dict) -> np.ndarray:
    """The five reads of a record in the order of :data:`READS`."""
    return np.array([rec["tip_flap"], rec["tip_edge"], rec["twist"]["0.6"], rec["twist"]["0.8"], rec["twist"]["0.95"]], float)


def increment(total: dict, base: dict) -> np.ndarray:
    """The response to the load alone: the reads of the total record minus those of the base state."""
    return read_vector(total) - read_vector(base)


def reproduction_gate(new: dict, stored: dict, tol: float) -> dict:
    """G-R3: every read of every structure equals the stored one to an absolute ``tol`` (m or deg)."""
    if set(new) != set(stored):
        raise ValueError(f"structures differ: {sorted(new)} against {sorted(stored)}")
    diffs = {k: float(np.max(np.abs(np.asarray(new[k], float) - np.asarray(stored[k], float)))) for k in stored}
    worst = max(diffs, key=lambda k: diffs[k])
    return {"max_abs": diffs[worst], "worst": worst, "by_structure": diffs, "limit": tol, "pass": bool(diffs[worst] <= tol)}


def profile_gate(new: dict, stored: dict, tol: float) -> dict:
    """G-R1: ``max |new - stored| / max |stored|`` per profile, the largest against ``tol``."""
    rel = {}
    for k, ref in stored.items():
        ref, got = np.asarray(ref, float), np.asarray(new[k], float)
        if ref.shape != got.shape:
            raise ValueError(f"shape {got.shape} against {ref.shape} for {k}")
        rel[k] = float(np.max(np.abs(got - ref)) / np.max(np.abs(ref)))
    worst = max(rel, key=lambda k: rel[k])
    return {"max_rel": rel[worst], "worst": worst, "by_profile": rel, "limit": tol, "pass": bool(rel[worst] <= tol)}


def rel_l2(u, ref) -> float:
    """``||u - ref|| / ||ref||`` (Frobenius)."""
    u, ref = np.asarray(u, float), np.asarray(ref, float)
    return float(np.linalg.norm(u - ref) / np.linalg.norm(ref))


def row_terms(shell, bd_lin, bd_nl, of) -> dict:
    """The three-term split of T68 (``l5tw_t68_bd.gap_terms``) for each of the five reads."""
    return {k: B68.gap_terms(float(shell[i]), float(bd_lin[i]), float(bd_nl[i]), float(of[i])) for i, k in enumerate(READS)}


def nonlinear_series(totals: dict, lin_a, s_a: float, lin_b, s_b: float) -> dict:
    """``d(s) = total(s) - lin0`` per read for every load scale, ``lin0`` the zero-load limit of the two linear cases (:func:`l5tw_t75_core.lin0`); ``totals[s]`` = the five reads of the nonlinear case at scale ``s``."""
    lin0 = K.lin0(np.asarray(lin_a, float), s_a, np.asarray(lin_b, float), s_b)
    s_sorted = sorted(totals)
    return {"s": [float(s) for s in s_sorted], "lin0": lin0.tolist(), "d": [(np.asarray(totals[s], float) - lin0).tolist() for s in s_sorted]}


def rho_table(shell: dict, bd: dict, reads=READS) -> dict:
    """Shell response over BeamDyn response, per load and read (above 1 the shell is the softer)."""
    idx = {k: i for i, k in enumerate(READS)}
    return {load: {r: K.compliance_ratio(float(shell[load][idx[r]]), float(bd[load][idx[r]])) for r in reads} for load in shell}


def group_table(shell: dict, bd: dict, reads=READS) -> dict:
    """The linear term (shell - BeamDyn) of each read split by load group (:func:`l5tw_t75_core.group_terms`)."""
    idx = {k: i for i, k in enumerate(READS)}
    return {r: K.group_terms({g: float(shell[g][idx[r]]) for g in shell}, {g: float(bd[g][idx[r]]) for g in bd}) for r in reads}


def flap_driven_table(base_lin, pert_lin, base_nl, pert_nl, gap, lin_term, reads=READS) -> dict:
    """README 1, H-F: the fraction of the full gap (nonlinear case) and of the linear term (linear case) moved by the BeamDyn run whose flap stiffness is scaled to the shell's; the class of the nonlinear fraction."""
    idx = {k: i for i, k in enumerate(READS)}
    out = {}
    for r in reads:
        i = idx[r]
        phi_nl = K.driven_fraction(float(pert_nl[i] - base_nl[i]), float(gap[i]))
        phi_lin = K.driven_fraction(float(pert_lin[i] - base_lin[i]), float(lin_term[i]))
        out[r] = {"delta_nonlinear": float(pert_nl[i] - base_nl[i]), "delta_linear": float(pert_lin[i] - base_lin[i]), "gap": float(gap[i]), "linear_term": float(lin_term[i]),
                  "phi_nonlinear": phi_nl, "class_nonlinear": K.driven_class(phi_nl), "phi_linear": phi_lin, "class_linear": K.driven_class(phi_lin)}
    return out


# ------------------------------------------------------------------------------------------------------------
# the login-node reading
# ------------------------------------------------------------------------------------------------------------
STORED_ROW_KEYS = {"tip_flap": "tip flap", "tip_edge": "tip edge", "tw_0.6": "twist 0.6 R (rigid-slab read)", "tw_0.8": "twist 0.8 R (rigid-slab read)", "tw_0.95": "twist 0.95 R (rigid-slab read)"}
L3_LC3_EDGE_TIP = (1.1087, 1.1193)  # S-2 LC3 edge tip force, shell / deck BeamDyn: +10.87 % (L7) and +11.93 % (N20, L75), l3-v2-closure.md
GATE_R3, GATE_L2_REL, GATE_L3_FRACTION = 1e-6, 2e-3, 0.1
DECK_BLADE = "IEA-15-240-RWT_BeamDyn_blade.dat"
SONATA_BLADE = Path(__file__).resolve().parents[1] / "logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat"
BLADE_LENGTH_M = 117.0


def stored_vectors(bd_read: dict) -> dict:
    """The five reads of ``shell`` / ``BDlin`` / ``BDnl`` / ``OpenFAST`` of T68's ``bd_read.json`` rows."""
    return {k: np.array([bd_read["rows"][STORED_ROW_KEYS[r]]["values"][k] for r in READS], float) for k in ("shell", "BDlin", "BDnl", "OpenFAST")}


def hand_calculation(deck_blade: Path, sonata_blade: Path) -> dict:
    """README 1, H-L1: the Euler-Bernoulli tip compliance (edge) of the SONATA and the deck blade from the elastic-centre edge stiffness, their ratio and the prediction of the shell against SONATA from L3's shell / deck number."""
    import twist_p1 as tp

    out = {}
    for name, path in (("deck", deck_blade), ("sonata", sonata_blade)):
        eta, k, _m = tp.parse_blade(path)
        z = eta * BLADE_LENGTH_M
        out[name] = {"stations": int(len(eta)), "c_edge": K.tip_compliance_integral(z, [K.ei_edge_schur(x) for x in k]), "c_edge_diag": K.tip_compliance_integral(z, k[:, 3, 3]),
                     "c_flap": K.tip_compliance_integral(z, [K.ei_flap_schur(x) for x in k]), "ei_edge_root": K.ei_edge_schur(k[0]), "ei_edge_mid": K.ei_edge_schur(k[len(k) // 2])}
    r_sd = out["sonata"]["c_edge"] / out["deck"]["c_edge"]
    out["R_SD_edge"] = r_sd
    out["R_SD_edge_diag"] = out["sonata"]["c_edge_diag"] / out["deck"]["c_edge_diag"]
    out["R_SD_flap"] = out["sonata"]["c_flap"] / out["deck"]["c_flap"]
    out["L3_shell_over_deck_edge_tip"] = list(L3_LC3_EDGE_TIP)
    out["predicted_shell_over_sonata_edge"] = [x / r_sd for x in L3_LC3_EDGE_TIP]
    return out


def cmd_read(a) -> int:
    import os

    tw, bd = json.load(open(a.twin)), json.load(open(a.bd))
    bd_read = json.load(open(a.stored_read))
    st = stored_vectors(bd_read)
    rec = tw["records"]
    cases = {k: v for k, v in bd["cases"].items() if "record" in v}
    gates: dict = {}
    # ---- reproduction first (README 0.3): nothing below is a result unless these pass
    new = {"shell": read_vector(rec["rot/prod"]), "BDlin": read_vector(cases["rot/prod/s0.01"]["record"]), "BDnl": read_vector(cases["rot/prod/s1"]["record"])}
    gates["G-R1 BeamDyn profiles"] = bd["gates"]["G-R1 BeamDyn reproduction of bd_t64.json"]
    gates["G-R2 twin"] = tw["gates"]["G-R2 twin reproduction"]
    gates["G-R3 the five reads against bd_read.json"] = reproduction_gate(new, {k: st[k] for k in new}, GATE_R3)
    repro_ok = all(gates[k]["pass"] for k in list(gates))
    gates["G-I1 / G-I2 loads"] = {"shell_fields": json.load(open(a.fields))["gates_ok"], "beamdyn_rows": bd["gates"]["G-I2 rows handed to BeamDyn against the independent wrench"]["pass"], "pass": bool(json.load(open(a.fields))["gates_ok"] and bd["gates"]["G-I2 rows handed to BeamDyn against the independent wrench"]["pass"])}
    gates["G-L1 shell additivity"] = {k: v for k, v in tw["gates"].items() if k.startswith("G-L1")}
    gates["G-L1 shell additivity"]["pass"] = bool(all(v["pass"] for v in gates["G-L1 shell additivity"].values()))
    of, shell, lin, nl = st["OpenFAST"], new["shell"], new["BDlin"], new["BDnl"]
    rows = row_terms(shell, lin, nl, of)
    out: dict = {"reads": list(READS), "values": {"shell": shell.tolist(), "BDlin": lin.tolist(), "BDnl": nl.tolist(), "OpenFAST": of.tolist()}, "rows": rows}
    # ---- G-L2, G-L3
    base_rot = read_vector(bd["base"]["rot"]["record"])
    shell_inc = {g: read_vector(rec[f"rot/{g}"]) for g in ("gx", "gy", "gz")}
    bd_inc = {g: increment(cases[f"rot/{g}/s0.01"]["record"], bd["base"]["rot"]["record"]) for g in ("gx", "gy", "gz")}
    g_l2 = {r: K.additivity([base_rot[i : i + 1]] + [bd_inc[g][i : i + 1] for g in bd_inc], lin[i : i + 1], GATE_L2_REL) for i, r in enumerate(READS)}
    gates["G-L2 BeamDyn additivity"] = {"by_read": g_l2, "pass": bool(all(v["pass"] for v in g_l2.values()))}
    lin_half = read_vector(cases["rot/prod/s0.005"]["record"])
    lin_term = shell - lin
    g_l3 = {r: {"diff": float(lin_half[i] - lin[i]), "limit": GATE_L3_FRACTION * abs(lin_term[i]), "pass": bool(abs(lin_half[i] - lin[i]) <= GATE_L3_FRACTION * abs(lin_term[i]))} for i, r in enumerate(READS)}
    gates["G-L3 linear regime"] = {"by_read": g_l3, "pass": bool(all(v["pass"] for v in g_l3.values()))}
    # ---- the linear term by load group, rotating and parked
    grp_shell = {"cf": read_vector(rec["rot/cf"]), **shell_inc}
    grp_bd = {"cf": base_rot, **bd_inc}
    out["groups_rotating"] = group_table(grp_shell, grp_bd)
    par_shell = {g: read_vector(rec[f"parked/{g}"]) for g in ("gx", "gy", "gz")}
    par_bd = {g: increment(cases[f"parked/{g}/s0.01"]["record"], bd["base"]["parked"]["record"]) for g in ("gx", "gy", "gz")}
    out["groups_parked"] = group_table(par_shell, par_bd)
    aero_rot = {"shell": shell - grp_shell["cf"], "BDlin": lin - base_rot}
    aero_par = {"shell": read_vector(rec["parked/prod"]), "BDlin": increment(cases["parked/prod/s0.01"]["record"], bd["base"]["parked"]["record"])}
    out["aero_linear_term"] = {"rotating": (aero_rot["shell"] - aero_rot["BDlin"]).tolist(), "parked": (aero_par["shell"] - aero_par["BDlin"]).tolist(), "centrifugal_state": (grp_shell["cf"] - base_rot).tolist(), "total_linear_term": lin_term.tolist(),
                               "shell_over_bd_aero_rotating": {r: K.compliance_ratio(aero_rot["shell"][i], aero_rot["BDlin"][i]) for i, r in enumerate(READS)}, "shell_over_bd_aero_parked": {r: K.compliance_ratio(aero_par["shell"][i], aero_par["BDlin"][i]) for i, r in enumerate(READS)}}
    # ---- unit loads
    unit = {}
    for state in ("rot", "parked"):
        sh = {u: read_vector(rec[f"{state}/{u}"]) for u in ("uflap", "uedge", "utors")}
        b = {u: increment(cases[f"{state}/{u}/s0.01"]["record"], bd["base"][state]["record"]) for u in sh}
        unit[state] = {"shell": {u: v.tolist() for u, v in sh.items()}, "BD": {u: v.tolist() for u, v in b.items()}, "rho": rho_table(sh, b)}
    out["unit_loads"] = unit
    # ---- nonlinearity (G-N1)
    scales = [1.0, -1.0, -0.5, 0.5, 1.5]
    avail = [s for s in scales if f"rot/prod/s{s:g}" in cases]
    series = nonlinear_series({s: read_vector(cases[f"rot/prod/s{s:g}"]["record"]) for s in avail}, lin_half, 0.005, lin, 0.01)
    nl_term = lin - nl
    gn = {r: K.scaling_gate(series["s"], np.array(series["d"])[:, i], float(np.sign(nl_term[i]))) for i, r in enumerate(READS)}
    out["nonlinear_series"] = {**series, "gate_by_read": gn}
    gates["G-N1 smoothness"] = {"by_read": {r: {"pass": g["pass"], "residual_ok": g["residual_ok"], "sign_ok": g["sign_ok"], "max_residual": g["max_residual"], "d1": g["d1"], "odd_part": g["odd_part"], "even_part": g["even_part"]} for r, g in gn.items()},
                                "pass": bool(all(g["pass"] for g in gn.values()))}
    # ---- flap-driven fractions
    ei = bd.get("ei", {})
    out["flap_driven"] = {}
    for mode in ("diag", "sym"):
        e = ei.get(mode, {})
        if e.get("G_F1_pass"):
            out["flap_driven"][mode] = {"f": e["f"], "table": flap_driven_table(lin, read_vector(e["lin"]), nl, read_vector(e["nl"]), shell - of, lin_term), "G_F2_changed_entries": e.get("G_F2_changed_entries"), "G_F2_mass_unchanged": e.get("G_F2_mass_unchanged")}
        else:
            out["flap_driven"][mode] = {"G_F1": "NOT SHOWN: " + ("no calibration" if not e else "the secant did not converge"), "calibration": e.get("calibration")}
    gates["G-F1 / G-F2 EI calibration"] = {"diag": ei.get("diag", {}).get("G_F1_pass"), "sym": ei.get("sym", {}).get("G_F1_pass"), "diag_only_k55": ei.get("diag", {}).get("G_F2_changed_entries") == [[4, 4]], "pass": bool(ei.get("diag", {}).get("G_F1_pass") and ei.get("diag", {}).get("G_F2_changed_entries") == [[4, 4]])}
    # ---- E1 closure split (T52 stored) and the statements
    t52 = json.load(open(a.t52))
    split = K.closure_split(float(nl[1]), float(of[1]), float(t52["base"]["edge"]), float(t52["openfast_profile_read"]["edge"]))
    gates["G-C1 closure relation"] = {"reference_mismatch": split["reference_mismatch"], "tol": split["tol"], "pass": split["gate_pass"]}
    out["E1_closure_split"] = {**split, "t52_t3_base_edge": t52["t3_base"]["edge"], "b5_moment_ratios": "see T68 README 3.5 (edge 1.0022 / 1.0059, flap 1.0235 / 1.0254)"}
    gates_ok = bool(repro_ok and all(g["pass"] for k, g in gates.items() if k.startswith(("G-I", "G-L", "G-N1", "G-C1"))))
    t = rows["tip_edge"]
    e1_terms = {"linear stiffness (shell - BDlin)": t["linear stiffness (shell - BDlin)"], "nonlinearity (BDlin - BDnl)": t["nonlinearity (BDlin - BDnl)"], "loads (our loads against AeroDyn's on BeamDyn)": split["loads"], "closure (BeamDyn static against OpenFAST's, T52)": split["closure"], "reference mismatch": split["reference_mismatch"]}
    out["E1_statement"] = K.statement(e1_terms, t["gap"], gates_ok and gates["G-N1 smoothness"]["by_read"]["tip_edge"]["pass"] and gates["G-C1 closure relation"]["pass"])
    out["E1_terms"] = e1_terms
    w = rows["tw_0.6"]
    w1_terms = {k: v for k, v in w.items() if k != "gap"}
    out["W1_statement"] = K.statement(w1_terms, w["gap"], gates_ok and gates["G-N1 smoothness"]["by_read"]["tw_0.6"]["pass"])
    out["W1_terms"] = w1_terms
    deck = Path(os.environ.get("IEA15_DECK_DIR", str(Path(__file__).resolve().parents[1] / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"))) / DECK_BLADE
    out["hand_calculation"] = hand_calculation(deck, SONATA_BLADE)
    out["gates"] = gates
    out["gates_ok"] = gates_ok
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "e1_w1_reading.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    print(json.dumps({"gates": {k: g["pass"] for k, g in gates.items()}, "E1": out["E1_statement"], "W1": out["W1_statement"]}, indent=1, default=float))
    return 0


def main(argv=None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("read", help="the reading of E1 / W1 from the twin and BeamDyn products (login node)")
    root = Path(__file__).resolve().parents[1]
    r.add_argument("--twin", type=Path, default=root / "logs/l5_twoway/t75/twin_records.json")
    r.add_argument("--bd", type=Path, default=root / "logs/l5_twoway/t75/bd_cases.json")
    r.add_argument("--fields", type=Path, default=root / "logs/l5_twoway/t75/fields.json")
    r.add_argument("--stored-read", type=Path, default=root / "logs/l5_twoway/t68/bd_read.json")
    r.add_argument("--t52", type=Path, default=root / "logs/l5_twoway/t52/static_group1.json")
    r.add_argument("--out", type=Path, default=root / "logs/l5_twoway/t75")
    a = ap.parse_args(argv)
    return cmd_read(a)


if __name__ == "__main__":
    raise SystemExit(main())
