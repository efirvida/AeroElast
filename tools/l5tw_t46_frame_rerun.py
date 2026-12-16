#!/usr/bin/env python3
"""L5 two-way T46 (S19, S18, S5): read of the coupled rerun with the BEM frame fixed (HEAD 04bd3a03) against run 11780239.

    scripts/aeroenv.sh python tools/l5tw_t46_frame_rerun.py proof <fluid.yaml> [--snap DIR] [--stored-rigid JSON]
        in-job proof: ``aeroelast`` comes from the snapshot, the CCBlade rotor of the production participant holds precone +4 / tilt +6
        (its own frame, from the deck's -4 / -6), and the rigid twin re-measured on this tree against the stored one (T23); exit 4 on a frame problem.
    scripts/aeroenv.sh python tools/l5tw_t46_frame_rerun.py table --new-run RUN --new-report report.json --ref-run REF --ref-report REF.json --out DIR [--health health.json]
        -> DIR/table.md and DIR/table.json: the 16 quantities of T34's table (same classes, pre-set in ``logs/l5_twoway/t46/README.md``), the pre-set
        expectation, the 1P amplitude / phase of tip flap and tip edge over the last revolutions before / after, and the S5 verdict rows.

T51 (odd/tasks/l5-two-way.md, pre-set in ``logs/l5_twoway/t51/README.md``): ``proof ... --require-presweep --label T51`` also proves the ``bem.deformed_presweep`` path (exit 4 if it is not active);
``table ... --reading presweep`` replaces the T46 expectation by the reading of the three flexible-minus-rigid deltas against the static whole-channel figures (negative, within a factor 3, else a FINDING).
T59 (pre-set in ``logs/l5_twoway/t59/README.md``): ``proof ... --require-follow --label T59`` also proves that the participant applies the follower load direction (``bem.deformed_load_direction``);
``table ... --reading follow`` replaces the expectation by the reading of the four tip rows against the static-twin estimate of T52 4.8 (right sign, within a factor 3, else a FINDING).

Classes (the T34 criterion, fixed before any T46 number): IDENTICAL |d| <= 1e-4 (0.01 % / 0.01 pp); otherwise CHANGED, and then against the scales already in
use (S6: 1 % for the quantities, 0.2 pp for the flexible-minus-rigid deltas): inside / OUTSIDE.  Pure functions are tested in ``tools/tests/test_l5tw_t46_frame_rerun.py``.
Nothing here changes a tolerance; the S5 verdicts come from ``tools/l5tw_t5f_report.py`` unchanged.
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
from l5tw_t42_frame_checks import harmonic_1p  # noqa: E402

REL_IDENTICAL_PCT, PP_IDENTICAL = 0.01, 0.01  # T34: 1e-4 as a fraction, 0.01 pp
REL_SCALE_PCT, PP_SCALE = 1.0, 0.2  # S6 band (quantities) and deltas
RPM = 7.56
OMEGA = RPM * 2.0 * math.pi / 60.0
T_REV = 60.0 / RPM
N_INTEGRAL = 6  # rows 0-5: the three means and the three flexible-minus-rigid deltas
REF_RUN_DEFAULT = "t24/n20_sv_tight60_kgu_false-11780239"


# ---------------------------------------------------------------------------------------------------------------
# pure functions (tested)
# ---------------------------------------------------------------------------------------------------------------
def change(ref: float, new: float, kind: str) -> float:
    """``rel``: 100 (new - ref) / |ref| in %; ``pp``: new - ref (both in percentage points of the rigid value)."""
    if kind == "pp":
        return float(new - ref)
    if kind == "rel":
        if ref == 0.0:
            raise ValueError("relative change of a zero reference")
        return float(100.0 * (new - ref) / abs(ref))
    raise ValueError(f"unknown kind {kind!r}")


def classify(d: float, kind: str) -> str:
    """The T34 class and, for a change, its place against the S6 scale (1 % or 0.2 pp)."""
    if kind not in ("rel", "pp"):
        raise ValueError(f"unknown kind {kind!r}")
    ident, scale = (PP_IDENTICAL, PP_SCALE) if kind == "pp" else (REL_IDENTICAL_PCT, REL_SCALE_PCT)
    if abs(d) <= ident:
        return "IDENTICAL"
    return "CHANGED (inside scale)" if abs(d) <= scale else "CHANGED (OUTSIDE scale)"


def report_rows(rep: dict) -> list[dict]:
    """The 16 quantities of T34's table from one ``tools/l5tw_t5f_report.py`` report (principal label n20), in T34's order."""
    b, v = rep["base"]["vs"]["n20"]["sonata"], rep["verdict"]["n20"]
    rows = []

    def add(name, kind, value, verdict, margin):
        rows.append({"name": name, "kind": kind, "value": float(value), "verdict": verdict, "margin": margin})

    for q, nm in (("power_MW", "power MW (last-revolution mean)"), ("torque_MNm", "torque MN m"), ("thrust_MN", "thrust MN")):
        e = b["flex_vs_of_flex"][q]
        add(nm, "rel", e["ours"], e["verdict"], e.get("rel_pct"))
    for q, nm in (("power_MW", "flex-rigid power % of rigid"), ("torque_MNm", "flex-rigid torque %"), ("thrust_MN", "flex-rigid thrust %")):
        e = b["delta_vs_of"][q]
        add(nm, "pp", e["ours_pp"], e["verdict"], e.get("diff_pp"))
    for q, nm in (("tip_flap", "tip flap m, axis read z 117"), ("tip_edge", "tip edge m, axis read z 117")):
        add(nm, "rel", v[q]["ours"], v[q]["verdict"], v[q].get("rel_pct"))
    for q, nm in (("tip_flap_m", "tip flap m, tip node (csv)"), ("tip_edge_m", "tip edge m, tip node (csv)")):
        add(nm, "rel", b[q]["ours"], b[q]["verdict"], b[q].get("rel_pct_abs"))
    for x in ("0.6", "0.8", "0.95"):
        for k, nm in ((f"twist_prod_{x}", f"twist {x} R deg, production read"), (f"twist_{x}", f"twist {x} R deg, rigid-slab read")):
            add(nm, "rel", v[k]["ours"], v[k]["verdict"], v[k].get("rel_pct"))
    return rows


def compare_rows(ref: list[dict], new: list[dict]) -> list[dict]:
    """Row by row: d, class, both verdicts, ``moved`` (the S5 verdict differs), both margins against OpenFAST."""
    if len(ref) != len(new) or any(a["name"] != b["name"] or a["kind"] != b["kind"] for a, b in zip(ref, new, strict=True)):
        raise ValueError("the two row lists do not line up")
    out = []
    for a, b in zip(ref, new, strict=True):
        d = change(a["value"], b["value"], a["kind"])
        out.append({"name": a["name"], "kind": a["kind"], "ref": a["value"], "new": b["value"], "diff": b["value"] - a["value"], "d": d,
                    "class": classify(d, a["kind"]), "verdict_ref": a["verdict"], "verdict_new": b["verdict"],
                    "moved": a["verdict"] != b["verdict"], "margin_ref": a.get("margin"), "margin_new": b.get("margin")})
    return out


def expectation(cmp_rows: list[dict]) -> dict:
    """Pre-set expectation (ii): integral means and deltas IDENTICAL or inside scale; deflection / twist means changed at second order (inside the 1 % scale)."""
    ints, defl = cmp_rows[:N_INTEGRAL], cmp_rows[N_INTEGRAL:]
    integral = "confirmed" if all(r["class"] in ("IDENTICAL", "CHANGED (inside scale)") for r in ints) else "refuted"
    if any(r["class"] == "CHANGED (OUTSIDE scale)" for r in defl):
        dt = "larger than second order (OUTSIDE scale)"
    elif all(r["class"] == "IDENTICAL" for r in defl):
        dt = "not changed above the T34 floor (change part refuted)"
    else:
        dt = "changed, inside scale (second order)"
    return {"integral": integral, "deflection_twist": dt}


# T51 pre-set (logs/l5_twoway/t51/README.md, fixed before the run): the static whole-channel figures of the flexible-minus-rigid deltas (L124, L139 / L141),
# in pp (min, max); "of the static order" = |change| within a factor PRESWEEP_ORDER_FACTOR of that range, negative.
PRESWEEP_STATIC_PP = {"flex-rigid power % of rigid": (-1.43, -1.16), "flex-rigid torque %": (-1.43, -1.16), "flex-rigid thrust %": (-0.44, -0.40)}
PRESWEEP_ORDER_FACTOR = 3.0


def presweep_expectation(cmp_rows: list[dict]) -> dict:
    """T51 reading of the three flexible-minus-rigid deltas: negative and of the static order, or a FINDING (positive, null, outside the factor)."""
    out = {}
    for r in cmp_rows:
        if r["name"] not in PRESWEEP_STATIC_PP:
            continue
        lo, hi = PRESWEEP_STATIC_PP[r["name"]]
        d = r["d"]
        if r["class"] == "IDENTICAL":
            reading = "FINDING: no change (IDENTICAL)"
        elif d > 0.0:
            reading = "FINDING: positive change"
        elif hi / PRESWEEP_ORDER_FACTOR >= d >= lo * PRESWEEP_ORDER_FACTOR:
            reading = "negative, of the static order"
        else:
            reading = f"FINDING: negative, outside a factor {PRESWEEP_ORDER_FACTOR:g} of the static order"
        out[r["name"]] = {"d_pp": d, "static_pp": (lo, hi), "reading": reading}
    return out


# T59 pre-set (logs/l5_twoway/t59/README.md, fixed before the run): the static-twin estimate of T52 4.8 (flap-plane follower rotation, shell K_eff, T51 mean loads): the tip flap
# of the coupled run changes by -0.2711 m (gap -0.9292 -> -1.2003 m) and the tip edge MAGNITUDE by -0.0057 m.  Per table row: the expected signed change ``new - ref`` in m;
# "right sign, within a factor FOLLOW_ORDER_FACTOR" confirms, anything else is a FINDING.  The thrust / torque / power rows have no prior and are not read here.
FOLLOW_STATIC_M = {"tip flap m, axis read z 117": -0.2711, "tip flap m, tip node (csv)": -0.2711, "tip edge m, axis read z 117": -0.0057, "tip edge m, tip node (csv)": -0.0057}
FOLLOW_ORDER_FACTOR = 3.0


def follow_expectation(cmp_rows: list[dict]) -> dict:
    """T59 reading of the four tip rows against the static twin: the flap change is negative, the edge MAGNITUDE shrinks (sign of ``new - ref`` is minus the sign of the reference edge value)."""
    out = {}
    for r in cmp_rows:
        if r["name"] not in FOLLOW_STATIC_M:
            continue
        exp = FOLLOW_STATIC_M[r["name"]] * (1.0 if r["name"].startswith("tip flap") else (1.0 if r["ref"] > 0.0 else -1.0))
        diff = r["diff"]
        if r["class"] == "IDENTICAL":
            reading = "FINDING: no change (IDENTICAL)"
        elif diff * exp < 0.0:
            reading = "FINDING: opposite sign to the static twin"
        elif abs(diff) > FOLLOW_ORDER_FACTOR * abs(exp):
            reading = f"FINDING: right sign, larger than a factor {FOLLOW_ORDER_FACTOR:g} of the static twin"
        elif abs(diff) < abs(exp) / FOLLOW_ORDER_FACTOR:
            reading = f"FINDING: right sign, smaller than a factor {FOLLOW_ORDER_FACTOR:g} of the static twin"
        else:
            reading = f"confirmed: right sign, within a factor {FOLLOW_ORDER_FACTOR:g} of the static twin"
        out[r["name"]] = {"change_m": diff, "expected_m": exp, "range_m": sorted((exp / FOLLOW_ORDER_FACTOR, exp * FOLLOW_ORDER_FACTOR)), "reading": reading}
    return out


def check_follow_path(key_on: bool, enabled: bool, zero_identical: bool, cone_err_rad: float, beta: float, span_shift_N: float, expected_shift_N: float) -> list[str]:
    """T59 in-job proof of ``bem.deformed_load_direction``: the config key, the participant's switch, a zero displacement that leaves the loads untouched, a probe flap rotation ``beta`` that raises the load
    angle by ``beta`` (``cone_err_rad`` = deviation of the interior-strip mean from it) and turns the projected load toward the root by about ``beta`` times the normal force (``span_shift_N`` against ``expected_shift_N``)."""
    problems = []
    if key_on is not True:
        problems.append("bem.deformed_load_direction is not true in the participant's config")
    if enabled is not True:
        problems.append("the participant does not enable the follower load direction")
    if zero_identical is not True:
        problems.append("zero displacement changed the loads with the key on (the reference branch must be untouched)")
    if not cone_err_rad <= 0.05 * beta:
        problems.append(f"a probe flap rotation of {beta} rad moves the load angle by {beta - cone_err_rad:.3e} rad at best: the deformed angle does not follow the axis (error {cone_err_rad:.3e} rad)")
    if not (span_shift_N * expected_shift_N > 0.0 and abs(span_shift_N - expected_shift_N) <= 0.2 * abs(expected_shift_N)):
        problems.append(f"the projected load does not turn toward the root as the rotation requires: span-direction shift {span_shift_N:.4e} N, expected {expected_shift_N:.4e} N within 20 %")
    return problems


def check_presweep_path(key_on: bool, kwarg_on: bool, solver_on: bool, probe_shift_m: float, rebuilt_mismatch_m: float) -> list[str]:
    """T51 in-job proof of ``bem.deformed_presweep``: the config key, the participant's solver kwarg, the BEM solver flag, a probe displacement that moves the presweep, and a rebuilt CCBlade holding it."""
    problems = []
    for ok, msg in ((key_on, "bem.deformed_presweep is not true in the participant's config"),
                    (kwarg_on, "the participant's BEM solver kwargs do not carry use_presweep"),
                    (solver_on, "the BEM solver was built with use_presweep False")):
        if ok is not True:
            problems.append(msg)
    if not probe_shift_m > 1e-6:
        problems.append(f"a probe displacement moves the presweep by {probe_shift_m:.3e} m (the channel feeds nothing)")
    if not rebuilt_mismatch_m <= 1e-12:
        problems.append(f"the rebuilt CCBlade presweep differs from the requested one by {rebuilt_mismatch_m:.3e} m")
    return problems


def wrap_deg(x: float) -> float:
    """Angle in (-180, 180]."""
    y = ((float(x) + 180.0) % 360.0) - 180.0
    return 180.0 if y == -180.0 else y


def phase_vs(phi_a: float, phi_b: float) -> float:
    """``phi_a - phi_b`` wrapped to (-180, 180]."""
    return wrap_deg(phi_a - phi_b)


def one_p(t, y, omega_rad_s: float, t_end: float, t_rev: float, back: int = 0) -> dict:
    """``x = a0 + A cos(psi - phi)``, ``psi = omega t`` over the whole revolution ``back`` before the end (0 = last); also ``a_cos = A cos phi``, ``b_sin = A sin phi``."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    m = C5.rev_mask(t, t_end, t_rev, back)
    if int(m.sum()) < 3:
        raise ValueError("fewer than 3 samples in the revolution")
    a0, amp, phi = harmonic_1p(np.degrees(omega_rad_s * t[m]) % 360.0, y[m])
    return {"mean": a0, "A": amp, "phi_deg": phi, "a_cos": amp * math.cos(math.radians(phi)), "b_sin": amp * math.sin(math.radians(phi)), "n": int(m.sum())}


def harmonic_change(ref: dict, new: dict) -> dict:
    """Amplitude change in %, wrapped phase change in deg and the change of the cos / sin coefficients."""
    if ref["A"] == 0.0:
        raise ValueError("zero reference amplitude")
    return {"dA_pct": 100.0 * (new["A"] - ref["A"]) / ref["A"], "dphi_deg": phase_vs(new["phi_deg"], ref["phi_deg"]),
            "d_a_cos": new["a_cos"] - ref["a_cos"], "d_b_sin": new["b_sin"] - ref["b_sin"]}


def check_frame_handoff(precone_rad: float, tilt_rad: float, precone_deck_deg: float, tilt_deck_deg: float, tol: float = 1e-12) -> list[str]:
    """CCBlade holds its own frame: ``precone = -deck precone``, ``tilt = -deck tilt`` (engine.py hand-off, T45).  Returns the problems (empty = ok)."""
    problems = []
    for nm, got, deck in (("precone", precone_rad, precone_deck_deg), ("tilt", tilt_rad, tilt_deck_deg)):
        want = -math.radians(deck)
        if abs(got - want) > tol:
            problems.append(f"{nm}: CCBlade holds {math.degrees(got):+.6f} deg, its own frame needs {math.degrees(want):+.6f} deg (deck {deck:+.3f})")
    return problems


def rigid_twin_agreement(stored: dict, new: dict) -> float:
    """Largest relative difference of thrust / torque / power between two rigid records."""
    return max(abs(new[k] - stored[k]) / abs(stored[k]) for k in ("thrust_N", "torque_Nm", "power_W"))


# ---------------------------------------------------------------------------------------------------------------
# table (reads files)
# ---------------------------------------------------------------------------------------------------------------
ONE_P_QUANTITIES = (  # (label, bem_report column, sign, key in logs/l5_twoway/t42/coupled1p.json, information only)
    ("tip flap (Tip Disp Y)", "Tip Disp Y [m]", 1.0, "tip_flap_m"),
    ("tip edge toward TE (-Tip Disp X)", "Tip Disp X [m]", -1.0, "tip_edge_toward_TE_m"),
    ("thrust N (azimuth mean + geometry 1P)", "Thrust [N]", 1.0, "thrust_N"),
    ("torque N m (azimuth mean + geometry 1P)", "Torque [N.m]", 1.0, "torque_Nm"),
)
BACKS = (0, 1, 2)


def _one_p_block(ref_run: Path, new_run: Path) -> tuple[list[str], dict]:
    cols = {k: C5.read_csv_columns(Path(r) / "bem_fsi_results/bem_report.csv") for k, r in (("ref", ref_run), ("new", new_run))}
    of = json.loads((REPO / "logs/l5_twoway/t42/coupled1p.json").read_text())["openfast"]
    L = ["| quantity | rev (back) | A ref | phi ref | A new | phi new | dA % | dphi deg | a_cos ref -> new | b_sin ref -> new |", "|---|---|---|---|---|---|---|---|---|---|"]
    out = {}
    for lab, col, sg, key in ONE_P_QUANTITIES:
        for back in BACKS:
            r, n = (one_p(cols[w]["Time [s]"], sg * cols[w][col], OMEGA, float(cols[w]["Time [s]"][-1]), T_REV, back) for w in ("ref", "new"))
            c = harmonic_change(r, n)
            out[f"{key}/back{back}"] = {"ref": r, "new": n, "change": c}
            L.append(f"| {lab} | {back} | {r['A']:.5g} | {r['phi_deg']:+.1f} | {n['A']:.5g} | {n['phi_deg']:+.1f} | {c['dA_pct']:+.1f} | {c['dphi_deg']:+.1f} | "
                     f"{r['a_cos']:+.4g} -> {n['a_cos']:+.4g} | {r['b_sin']:+.4g} -> {n['b_sin']:+.4g} |")
    L += ["", "OpenFAST 1P beside it (INFORMATION ONLY: AeroDyn's skewed-wake and unsteady models move its 1P by about 27 % in amplitude and 50 deg in phase, T42 A7 / A8); `x = a0 + A cos(psi - phi)`, last revolution, from `logs/l5_twoway/t42/coupled1p.json`:", "",
          "| quantity | OpenFAST SONATA A | phi | deck A | phi | ours new / SONATA A | phi_new - phi_SONATA | phi_ref - phi_SONATA |", "|---|---|---|---|---|---|---|---|"]
    for lab, _col, _sg, key in ONE_P_QUANTITIES[:2]:
        s, d = of["sonata"][key], of["deck"][key]
        n, r = out[f"{key}/back0"]["new"], out[f"{key}/back0"]["ref"]
        L.append(f"| {lab} | {s['A']:.4g} | {s['phi_deg']:+.1f} | {d['A']:.4g} | {d['phi_deg']:+.1f} | {n['A'] / s['A']:.2f} | {phase_vs(n['phi_deg'], s['phi_deg']):+.1f} | {phase_vs(r['phi_deg'], s['phi_deg']):+.1f} |")
    return L, out


def build_table(ref_report: dict, new_report: dict) -> tuple[list[dict], dict]:
    cmp_rows = compare_rows(report_rows(ref_report), report_rows(new_report))
    return cmp_rows, expectation(cmp_rows)


READING_AID = ("back 0 = last whole revolution ending at the run's last window. Reading aid fixed before the run (not a criterion): the tilt term was the only 1P source and the error was a pure sin(psi) part of the load, "
               "so to first order the cos coefficient of the 1P response is unchanged and the sin coefficient moves toward its mirror image (its sign reverses); the geometry feedback and the Coriolis coupling make that approximate.")


def cmd_table(a) -> int:
    presweep = a.reading == "presweep"
    follow = a.reading == "follow"
    ref_rep, new_rep = (json.loads(Path(p).read_text()) for p in (a.ref_report, a.new_report))
    cmp_rows, exp = build_table(ref_rep, new_rep)
    ref_name, new_name = Path(a.ref_run).name, Path(a.new_run).name
    n_id = sum(r["class"] == "IDENTICAL" for r in cmp_rows)
    n_in = sum(r["class"] == "CHANGED (inside scale)" for r in cmp_rows)
    n_out = sum(r["class"] == "CHANGED (OUTSIDE scale)" for r in cmp_rows)
    moved = [r["name"] for r in cmp_rows if r["moved"]]
    if presweep:
        title = f"# L5 T51: coupled rerun with bem.deformed_presweep on (HEAD 4e8b57f4) {new_name} vs reference {ref_name} (T46; N20, tilt -6, kg false, 1e-6, structural velocity on, 60 s)"
        twin = "Same rigid twin as the reference (the stored T23 record): zero displacement and zero reference sweep, so the presweep path changes nothing there (bit-identical; the in-job proof re-measures it): `README.md` section 3. "
    elif follow:
        title = f"# L5 T59: coupled rerun with bem.deformed_load_direction on {new_name} vs reference {ref_name} (T51; N20, tilt -6, kg false, 1e-6, structural velocity on, presweep on, 60 s)"
        twin = "The rigid twin is the stored T23 record (zero displacement: the follower direction is the reference direction there, bit-identical; the in-job proof re-measures it): `README.md` section 3. "
    else:
        title = f"# L5 T46: coupled rerun with the BEM frame fixed (HEAD 04bd3a03) {new_name} vs reference {ref_name} (N20, tilt -6, kg false, 1e-6, structural velocity on, 60 s)"
        twin = "Same rigid twin as the reference (the stored T23 record; it depends only on azimuth-mean loads, identical by T45: `README.md` section 3). "
    L = [title, "",
         (twin + "d = (new - reference) / |reference| in % (pp for the flexible-minus-rigid deltas). IDENTICAL <= 0.01 % (0.01 pp) (T34's 1e-4); otherwise CHANGED, "
          "inside / OUTSIDE the S6 scale (1 %, 0.2 pp). Pre-set reading in `README.md` section 2."), "",
         "## 1. The 16 quantities of T34's table", "",
         "| quantity | reference | new | new - reference | d | class | S5 verdict ref / new | error vs OpenFAST ref / new |", "|---|---|---|---|---|---|---|---|"]

    def m(x):
        return "n/a" if x is None else f"{x:+.3f}"

    for r in cmp_rows:
        L.append(f"| {r['name']} | {r['ref']:+.8g} | {r['new']:+.8g} | {r['diff']:+.3e} | {r['d']:+.3e} {'pp' if r['kind'] == 'pp' else '%'} | {r['class']} | "
                 f"{r['verdict_ref']} / {r['verdict_new']} | {m(r['margin_ref'])} / {m(r['margin_new'])} {'pp' if r['kind'] == 'pp' else '%'} |")
    L += ["", f"IDENTICAL {n_id} / CHANGED inside scale {n_in} / CHANGED OUTSIDE scale {n_out} of {len(cmp_rows)} quantities.",
          "CHANGED inside scale: " + ("; ".join(r["name"] for r in cmp_rows if r["class"] == "CHANGED (inside scale)") or "none"),
          "CHANGED OUTSIDE scale: " + ("; ".join(r["name"] for r in cmp_rows if r["class"] == "CHANGED (OUTSIDE scale)") or "none"), "",
          "## 2. Pre-set expectation (ii), as a result", ""]
    if presweep:
        pe = presweep_expectation(cmp_rows)
        L += ["Pre-set (`README.md` section 2): the change of each flexible-minus-rigid delta is negative and of the order of the static whole-channel figure (L124, L139 / L141), within a factor "
              f"{PRESWEEP_ORDER_FACTOR:g}; a positive, null or differently-ordered change is a FINDING, reported, not explained away. The static figures are a different field and a different calculation.", "",
              "| delta | change (pp) | static range (pp) | reading |", "|---|---|---|---|"]
        L += [f"| {k} | {v['d_pp']:+.4f} | {v['static_pp'][0]:+.2f} .. {v['static_pp'][1]:+.2f} | {v['reading']} |" for k, v in pe.items()]
        L += ["The T46 expectation (frame fix) does not apply to this reading; the classes are in section 1.", ""]
    elif follow:
        fe = follow_expectation(cmp_rows)
        L += [("Pre-set (`README.md` section 2): the four tip rows change in the sense of the T52 4.8 static twin (flap -0.2711 m, edge magnitude -0.0057 m) within a factor "
              f"{FOLLOW_ORDER_FACTOR:g}; another size, a null or an opposite sign is a FINDING, reported, not explained away. The thrust / torque / power rows and the three deltas have NO prior: they are the measured classes of section 1."), "",
              "| row | change (m) | expected (m) | factor-3 range (m) | reading |", "|---|---|---|---|---|"]
        L += [f"| {k} | {v['change_m']:+.5f} | {v['expected_m']:+.4f} | {v['range_m'][0]:+.4f} .. {v['range_m'][1]:+.4f} | {v['reading']} |" for k, v in fe.items()]
        L += [""]
    else:
        L += [f"- integral means and flexible-minus-rigid deltas (rows 1-6) IDENTICAL or inside scale: **{exp['integral']}**",
              f"- tip flap / edge and twist means (rows 7-16): **{exp['deflection_twist']}**", ""]
    ref_run, new_run = Path(a.ref_run), Path(a.new_run)
    L += ["## 3. 1P of the tip flap and tip edge, last three revolutions (psi = omega t, `bem_report.csv`, 794 samples per revolution)", "",
          ("back 0 = last whole revolution ending at the run's last window; information only, no criterion (`README.md` section 2)." if presweep or follow else READING_AID), ""]
    blk, one_p_json = _one_p_block(ref_run, new_run)
    L += blk
    L += ["", "## 4. S5 verdict rows (unchanged tolerances)", "", f"Rows whose verdict moved: {('; '.join(moved)) if moved else 'none'}.", "",
          "| quantity | verdict ref | verdict new | error vs OpenFAST ref | new |", "|---|---|---|---|---|"]
    for r in cmp_rows:
        L.append(f"| {r['name']} | {r['verdict_ref']} | {r['verdict_new']} | {m(r['margin_ref'])} | {m(r['margin_new'])} |")
    if a.health and Path(a.health).exists():
        hj = json.loads(Path(a.health).read_text())
        L += ["", "## 5. Health (logs/l5_twoway/t22/health.py, labels ref / head = reference / new)", "", "| | reference | new |", "|---|---|---|"]
        for k in ("windows", "t_end", "nan_or_inf_cells", "maxU_growth_last5s_over_prev5s", "tip_flap_pk_pk_last_rev_m", "power_drift_last_vs_prev_rev", "thrust_drift_last_vs_prev_rev", "torque_drift_last_vs_prev_rev"):
            L.append(f"| {k} | {hj['ref'][k]:.6g} | {hj['head'][k]:.6g} |")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "table.md").write_text("\n".join(L) + "\n")
    (out / "table.json").write_text(json.dumps({"rows": cmp_rows, "expectation": exp, **({"presweep_expectation": pe} if presweep else {}), **({"follow_expectation": fe} if follow else {}), "verdict_rows_moved": moved, "one_p": one_p_json}, indent=1) + "\n")
    print("\n".join(L))
    return 0


# ---------------------------------------------------------------------------------------------------------------
# in-job proof (builds the production participant)
# ---------------------------------------------------------------------------------------------------------------
def _presweep_proof(part, cfg: dict, label: str) -> list[str]:
    """T51: the participant has ``bem.deformed_presweep`` true, its BEM solver is built with ``use_presweep``, and a probe displacement reaches a rebuilt CCBlade as ``presweep``."""
    sweep_ref = np.array([st.sweep for st in part._blade_aero.stations], dtype=float)
    probe = 0.1 * np.tile(np.asarray(part._projector._rotor_tangential_dir, dtype=float), (len(part._ref_coords), 1))
    pre = part._compute_deformed_presweep(probe)
    shift = float("nan") if pre is None else float(np.max(np.abs(pre - sweep_ref)))
    solver, _ = part._rebuild_bem_solver(part._ref_r, part._ref_twist, presweep=pre)
    got = getattr(solver.rotor, "presweep", None)
    mismatch = float("inf") if pre is None or got is None else float(np.max(np.abs(np.asarray(got)[:-1] - pre[:-1])))
    key = cfg["bem"].get("deformed_presweep")
    kwarg, flag = part._bem_solver_kwargs.get("use_presweep"), part._bem_solver.use_presweep
    print(f"{label} PROOF presweep: config deformed_presweep {key!r}, participant solver kwarg use_presweep {kwarg!r}, BEM solver use_presweep {flag!r} "
          f"(reference sweep max |.| {float(np.max(np.abs(sweep_ref))):.3e} m, so the reference solver's own presweep array is {'absent' if part._bem_solver.presweep is None else 'present'}); "
          f"a probe of 0.1 m along the rotor tangent moves the presweep by max {shift:.6e} m; the rebuilt CCBlade presweep matches the request to {mismatch:.3e} m")
    return check_presweep_path(key is True, kwarg is True, flag is True, shift, mismatch)


def _follow_proof(part, cfg: dict, label: str) -> list[str]:
    """T59: the participant has ``bem.deformed_load_direction`` true and really applies it: a probe flap rotation ``beta`` (first-order field, downwind) raises the load angle of the interior strips by ``beta``
    and turns the projected resultant toward the root by ``beta`` times its normal part; zero displacement is the reference branch (identical with the key on and off)."""
    from aeroelast.solvers.bem.fsi_participant import follower_load_direction_enabled

    beta = 0.02
    n_nodes = len(part._ref_coords)
    span, normal = np.asarray(part._span_dir, float), np.asarray(part._normal_dir, float)
    z = part._ref_coords @ span
    probe = np.outer(beta * (z - z.min()), normal)
    key = cfg["bem"].get("deformed_load_direction")
    enabled = follower_load_direction_enabled(part._bem_cfg)
    saved = part._bem_cfg.get("deformed_load_direction")

    def forces(u, on):
        part._bem_cfg["deformed_load_direction"] = on
        try:
            return part._compute_forces(u)[0]
        finally:
            part._bem_cfg["deformed_load_direction"] = saved

    zero = np.zeros((n_nodes, 3))
    zero_identical = bool(np.array_equal(forces(zero, True), forces(zero, False)))
    f_on, f_off = forces(probe, True), forces(probe, False)
    r_def, twist_def = part._compute_deformed_geometry(probe)
    _, deformed = part._rebuild_bem_solver(r_def, twist_def, prebend=part._compute_deformed_prebend(probe), presweep=part._compute_deformed_presweep(probe))
    cone = part._compute_deformed_load_cone(deformed)
    cone_ref = np.asarray(part._projector._strip_prebend_cone, float)
    inner = slice(2, -3)
    # the mean over the interior strips, not the worst strip: the BEM is fed the strip-MEAN displacement of the real nodes at the station radius, so the secant between two strips follows the
    # offsets of the node centroids from the stations (worst strip 7.6e-3 rad off beta in the first login-node proof, the projected resultant still turns by beta to 0.06 %)
    d_cone = None if cone is None else (cone - cone_ref)[inner]
    cone_err = float("inf") if d_cone is None else float(abs(d_cone.mean() - beta))
    worst = float("nan") if d_cone is None else float(np.max(np.abs(d_cone - beta)))
    shift = float((f_on.sum(0) - f_off.sum(0)) @ span)
    expected = -beta * float(f_off.sum(0) @ normal)
    print(f"{label} PROOF follow: config deformed_load_direction {key!r}, participant enabled {enabled!r}; zero displacement identical on/off {zero_identical}; a probe flap rotation of {beta} rad "
          f"raises the interior strips' load angle by {beta:.6f} rad on average (error of the mean {cone_err:.3e} rad; worst single strip {worst:.3e} rad off, strip-mean sampling); the projected resultant turns toward the root by {shift:.5e} N along the span "
          f"(rotation of the normal part: {expected:.5e} N)")
    return check_follow_path(key is True, enabled is True, zero_identical, cone_err, beta, shift, expected)


def cmd_proof(a) -> int:
    import yaml

    import aeroelast
    import _aeroelast
    from aeroelast.cli import run_bem_fsi as cli
    from aeroelast.solvers.bem import engine
    from aeroelast.solvers.bem.fsi_participant import build_from_config

    snap = Path(a.snap).resolve() if a.snap else None
    where = {"aeroelast": aeroelast.__file__, "_aeroelast": _aeroelast.__file__, "engine": engine.__file__}
    for k, v in where.items():
        print(f"{a.label} PROOF {k} from {v}")
    problems = []
    if snap is not None:
        problems += [f"{k} not under the snapshot {snap}: {v}" for k, v in where.items() if snap not in Path(v).resolve().parents]
    cfg_path = Path(a.fluid_yaml).resolve()
    cfg = yaml.safe_load(cfg_path.read_text())
    for key in ("config_file", "blade_file"):
        if key in cfg and not Path(cfg[key]).is_absolute():
            cfg[key] = str((cfg_path.parent / cfg[key]).resolve())
    mesh, viz_mesh, element_properties = cli._build_mesh(cfg, cfg_path)
    part = build_from_config(mesh, cfg, viz_mesh=viz_mesh, element_properties=cli._effective_element_properties(cfg, element_properties))
    rot = part._bem_solver.rotor
    print(f"{a.label} PROOF CCBlade rotor precone {math.degrees(rot.precone):+.6f} deg, tilt {math.degrees(rot.tilt):+.6f} deg (deck bem.precone {cfg['bem']['precone']}, bem.tilt {cfg['bem']['tilt']})")
    problems += check_frame_handoff(rot.precone, rot.tilt, float(cfg["bem"]["precone"]), float(cfg["bem"]["tilt"]))
    _forces, res = part._compute_forces(np.zeros((len(part._ref_coords), 3)))
    new = {"thrust_N": float(res.thrust), "torque_Nm": float(res.torque), "power_W": float(res.power)}
    stored = json.loads(Path(a.stored_rigid).read_text())
    agree = rigid_twin_agreement(stored, new)
    print(f"{a.label} PROOF rigid twin on this tree: thrust {new['thrust_N']!r} torque {new['torque_Nm']!r} power {new['power_W']!r}; stored (T23) {stored['thrust_N']!r} / {stored['torque_Nm']!r} / {stored['power_W']!r}; largest relative difference {agree:.3e}")
    if a.require_presweep:
        problems += _presweep_proof(part, cfg, a.label)
    if a.require_follow:
        problems += _follow_proof(part, cfg, a.label)
    for p in problems:
        print(f"{a.label} PROOF PROBLEM", p)
    paths = ", ".join(n for n, on in (("presweep", a.require_presweep), ("follow-load", a.require_follow)) if on)
    print(f"{a.label} PROOF", "FAILED" if problems else "OK (frame hand-off and import path" + (f", {paths} path)" if paths else ")"))
    return 4 if problems else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("proof")
    p.add_argument("fluid_yaml")
    p.add_argument("--snap")
    p.add_argument("--stored-rigid", default=str(REPO / "logs/l5_twoway/t23/rigid_cone_N20_t23.json"))
    p.add_argument("--label", default="T46", help="prefix of the proof lines")
    p.add_argument("--require-presweep", action="store_true", help="T51: also prove the bem.deformed_presweep path (exit 4 if it is not active)")
    p.add_argument("--require-follow", action="store_true", help="T59: also prove the bem.deformed_load_direction path (exit 4 if the participant does not apply the follower direction)")
    p.set_defaults(fn=cmd_proof)
    t = sub.add_parser("table")
    t.add_argument("--new-run", required=True)
    t.add_argument("--new-report", required=True)
    t.add_argument("--ref-run", required=True)
    t.add_argument("--ref-report", required=True)
    t.add_argument("--out", required=True)
    t.add_argument("--health")
    t.add_argument("--reading", choices=("frame", "presweep", "follow"), default="frame", help="T46 frame reading (default), the T51 presweep reading or the T59 follower-load reading")
    t.set_defaults(fn=cmd_table)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    raise SystemExit(main())
