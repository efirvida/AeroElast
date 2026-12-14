"""L5 two-way T43 (S18, S5, S13): rotor thrust / torque / power sensitivity of the INBOARD (r/R < cut) twist gap alone.

    scripts/aeroenv.sh env PYTHONPATH=$SCRATCH/tmp/l5_t22/snap/src:$PWD IEA15_DECK_DIR=<deck> python -u tools/l5tw_t43_region_swap.py \
        --run $SCRATCH/l5_twoway/t24/n20_sv_tight60_kgu_false-11780239 --out logs/l5_twoway/t43/result.json

Static production BEM (``l5tw_t30_delta_split.Setup.evaluate``, the settings of the run's own ``case/fluid.yaml``) on F1 = the revolution-mean N20 field of run 11780239 as the participant feeds it
(``prod_r`` / ``prod_twist`` / ``prod_prebend`` of ``logs/l5_twoway/t33/structure_n20.npz``), with ONLY the twist channel blended toward BeamDyn F2 (linear) / F3 (nonlinear) under our loads
(``tight60_false_cross.json``, T5d convention): ``tw = tw_F1 + w * (tw_X - tw_F1)``, ``w`` = 1 for r/R below the cut, 0 above, a linear ramp of half width ``HALF_WIDTH`` between.  Inboard-only uses ``w``,
outboard-only ``1 - w`` (weights add to 1), all-span ``w = 1``.  Radius and flap / precurve stay F1's.  Gates are checked before any swap is written; the pure helpers are tested in
``tools/tests/test_l5tw_t43_region_swap.py``.  Read order and gates: ``logs/l5_twoway/t43/README.md`` (written before the run).
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
R_ROTOR = 120.97  # m, l5tw_t5_core.R_ROTOR (hub datum 3.97 + blade 117), the r/R convention of T33
QTY = ("thrust", "torque", "power")
UNIT = {"thrust": "MN", "torque": "MN m", "power": "MW"}
HALF_WIDTH = 0.025  # ramp half width in r/R (about 6 m)
CASES = ((0.70, HALF_WIDTH), (0.65, HALF_WIDTH), (0.75, HALF_WIDTH), (0.70, 0.0))  # (cut, half width): main, the two alternative cuts, the hard step
GATE_TOL_PP = 1e-6  # same code path and data as T30: deterministic reproduction
CLOSURE_LIMIT_PP = 0.2  # L88
ADDITIVITY_NOTE_PP = 0.05  # README 2: a quarter of the 0.2 pp delta band
STRUCTURE = REPO / "logs/l5_twoway/t33/structure_n20.npz"
MEANS = REPO / "logs/l5_twoway/t24/tight60_false_means.npz"
CROSS = REPO / "logs/l5_twoway/t24/tight60_false_cross.json"
RECORD = REPO / "logs/l5_twoway/t24/tight60_false_report.json"
TERMS = REPO / "logs/l5_twoway/t30/terms.json"


# ---------------------------------------------------------------------------------------------------------------
# pure helpers
# ---------------------------------------------------------------------------------------------------------------
def rr(r) -> np.ndarray:
    """Strip radius (hub datum included) over the rotor radius."""
    return np.asarray(r, float) / R_ROTOR


def blend_weights(x, cut: float, half_width: float) -> np.ndarray:
    """1 inboard of ``cut - half_width``, 0 outboard of ``cut + half_width``, linear between; ``half_width`` 0 is a hard step (the strip at the cut is outboard)."""
    if half_width < 0:
        raise ValueError("half_width must be >= 0")
    x = np.asarray(x, float)
    if half_width == 0:
        return (x < cut).astype(float)
    return np.clip((cut + half_width - x) / (2.0 * half_width), 0.0, 1.0)


def blend_twist(tw_base, tw_other, w) -> np.ndarray:
    """``tw_base + w * (tw_other - tw_base)`` strip by strip."""
    tw_base, tw_other, w = (np.asarray(v, float) for v in (tw_base, tw_other, w))
    if not (tw_base.shape == tw_other.shape == w.shape):
        raise ValueError(f"shape mismatch {tw_base.shape} {tw_other.shape} {w.shape}")
    return tw_base + w * (tw_other - tw_base)


def pp_of_rigid(case: dict, base: dict, rigid: dict) -> dict:
    """Change ``case - base`` in percent of the rigid value; identical to the change of the flex-minus-rigid delta in pp (delta = X / rigid - 1)."""
    return {q: 100.0 * (case[q] - base[q]) / rigid[q] for q in QTY}


def to_units(pp: dict, rigid: dict) -> dict:
    """pp of rigid -> MN, MN m, MW."""
    return {q: pp[q] * rigid[q] / 100.0 * 1e-6 for q in QTY}


def share(part: dict, whole: dict) -> dict:
    """``part / whole`` per quantity, NaN where the whole is zero."""
    return {q: (part[q] / whole[q] if whole[q] != 0 else float("nan")) for q in QTY}


def closure(inboard: dict, outboard: dict, allspan: dict) -> dict:
    """Inboard + outboard - all-span swap (pp), and as a share of the all-span swap: the non-additivity of the BEM in the twist channel."""
    res = {q: inboard[q] + outboard[q] - allspan[q] for q in QTY}
    return {"residual_pp": res, "residual_share_of_allspan": share(res, allspan)}


def nearest_strip(x, target: float) -> int:
    return int(np.argmin(np.abs(np.asarray(x, float) - target)))


def check_gate(name: str, diff_pp: dict, tol: float) -> None:
    """Raise when any quantity of ``diff_pp`` is outside ``tol``: nothing downstream is read."""
    bad = {q: v for q, v in diff_pp.items() if not abs(v) <= tol}
    if bad:
        raise RuntimeError(f"gate {name} failed (tolerance {tol} pp): {bad}")


# ---------------------------------------------------------------------------------------------------------------
# run
# ---------------------------------------------------------------------------------------------------------------
def deltas_pct(abs_: dict, rigid: dict) -> dict:
    return {q: 100.0 * (abs_[q] / rigid[q] - 1.0) for q in QTY}


def run(a) -> dict:
    import l5tw_t30_delta_split as T30

    rig_rec, coupled = T30.rigid_record(a.rigid_record)
    su = T30.Setup(a.run, a.snap)
    rigid = su.rigid()
    gates: dict[str, dict] = {}
    gates["rigid_vs_record"] = {q: 100.0 * (rigid[q] / rig_rec[q] - 1.0) for q in QTY}
    check_gate("rigid_vs_record", gates["rigid_vs_record"], GATE_TOL_PP)

    st = np.load(a.structure)
    ref_r = np.asarray(st["ref_r"], float)
    if np.abs(ref_r - su.ba.r).max() > 1e-9:
        raise RuntimeError("structure_n20.npz strips differ from the BEM strips of the YAML")
    pb1, r1, tw1 = (np.asarray(st[k], float) for k in ("prod_prebend", "prod_r", "prod_twist"))
    stored = json.loads(a.terms.read_text())
    cross = json.loads(a.cross.read_text())
    F = {"F1": (pb1, r1, tw1)}
    for lab, key in (("F2", "up4_ours_lin"), ("F3", "up4_ours_nl")):
        p = cross["bd"][key]["profile"]
        F[lab] = T30.beam_field(su, p["z"], p["flap"], p["edge"], p["twist_deg"])

    cache: dict[str, dict] = {}

    def ev(label: str, pb, r, tw) -> dict:
        cache[label] = su.evaluate(pb, r, tw)
        print(label, {q: round(v, 4) for q, v in deltas_pct(cache[label], rigid).items()}, flush=True)
        return cache[label]

    base = {lab: ev(lab, *F[lab]) for lab in F}
    d1 = deltas_pct(base["F1"], rigid)
    gates["F1_vs_T30"] = {q: d1[q] - stored["fields_delta_pct"]["F1"][q] for q in QTY}
    check_gate("F1_vs_T30", gates["F1_vs_T30"], GATE_TOL_PP)
    gates["F1_closure_vs_coupled_pp"] = {q: 100.0 * (base["F1"][q] - coupled[q]) / rig_rec[q] for q in QTY}
    check_gate("F1_closure_vs_coupled (L88 0.2 pp)", gates["F1_closure_vs_coupled_pp"], CLOSURE_LIMIT_PP)
    for lab in ("F2", "F3"):
        d = deltas_pct(base[lab], rigid)
        gates[f"{lab}_vs_T30"] = {q: d[q] - stored["fields_delta_pct"][lab][q] for q in QTY}
        check_gate(f"{lab}_vs_T30", gates[f"{lab}_vs_T30"], GATE_TOL_PP)

    x = rr(ref_r)
    i06 = nearest_strip(x, 0.6)
    out: dict = {"cases": {}, "tw_at_0.6R": {"strip_index": i06, "r_over_R": float(x[i06]), "z_m": float(ref_r[i06] - su.ba.hub_radius),
                                              "F1_minus_ref_deg": float(np.degrees(tw1[i06] - su.tw_ref[i06])),
                                              "F2_minus_F1_deg": float(np.degrees(F["F2"][2][i06] - tw1[i06])), "F3_minus_F1_deg": float(np.degrees(F["F3"][2][i06] - tw1[i06]))}}
    ones = np.ones_like(x)
    allspan = {}
    for lab in ("F2", "F3"):
        e = ev(f"allspan {lab}", pb1, r1, blend_twist(tw1, F[lab][2], ones))
        allspan[lab] = pp_of_rigid(e, base["F1"], rigid)
    # gate (d): the all-span F1 -> F2 twist swap is minus T30's stored A_to_B twist term (same base, same path)
    st_tw = stored["channel_swaps"]["structure_F1_minus_F2"]["A_to_B"]["channels_pp"]["twist"]
    gates["allspan_F2_vs_T30_stored_twist_swap"] = {q: allspan["F2"][q] + st_tw[q] for q in QTY}
    check_gate("allspan_F2_vs_T30_stored_twist_swap", gates["allspan_F2_vs_T30_stored_twist_swap"], GATE_TOL_PP)

    gap = stored["total_gap_ours_minus_openfast_pp"]
    for lab in ("F2", "F3"):
        for cut, hw in CASES:
            w = blend_weights(x, cut, hw)
            tag = f"{lab} cut {cut:.2f} hw {hw:.3f}"
            inb = pp_of_rigid(ev(f"{tag} inboard", pb1, r1, blend_twist(tw1, F[lab][2], w)), base["F1"], rigid)
            outb = pp_of_rigid(ev(f"{tag} outboard", pb1, r1, blend_twist(tw1, F[lab][2], 1.0 - w)), base["F1"], rigid)
            c = closure(inb, outb, allspan[lab])
            out["cases"][tag] = {"field": lab, "cut_r_over_R": cut, "half_width": hw, "n_strips_inboard_full": int((w == 1.0).sum()), "n_strips_ramp": int(((w > 0) & (w < 1)).sum()),
                                 "inboard_pp": inb, "outboard_pp": outb, "allspan_pp": allspan[lab], "inboard_units": to_units(inb, rigid), "outboard_units": to_units(outb, rigid),
                                 "allspan_units": to_units(allspan[lab], rigid), "inboard_share_of_allspan": share(inb, allspan[lab]), "inboard_share_of_F1_delta": share(inb, d1),
                                 "inboard_share_of_T30_gap_to_openfast": share(inb, gap), **c}
    inb_main = {lab: [out["cases"][f"{lab} cut {c:.2f} hw {h:.3f}"]["inboard_pp"] for c, h in CASES] for lab in ("F2", "F3")}
    out["boundary_spread_pp"] = {lab: {q: float(max(v[q] for v in inb_main[lab]) - min(v[q] for v in inb_main[lab])) for q in QTY} for lab in inb_main}
    out["max_abs_closure_pp"] = {q: float(max(abs(c["residual_pp"][q]) for c in out["cases"].values())) for q in QTY}
    return {"aeroelast": su.aeroelast_file, "fluid_yaml": str(su.fluid_yaml), "kw": su.kw, "v_inf": su.v, "rpm": su.rpm, "pitch": su.pitch, "n_az": 36, "R_ROTOR": R_ROTOR,
            "rigid": rigid, "rigid_twin_record": rig_rec, "F_delta_pct": {lab: deltas_pct(base[lab], rigid) for lab in base}, "T30_gap_ours_minus_openfast_pp": gap,
            "gates_pp": gates, "allspan_pp": allspan, **out, "evaluations": cache}


# ---------------------------------------------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------------------------------------------
def md_table(rows: list[list], head: list[str]) -> list[str]:
    return ["| " + " | ".join(head) + " |", "|" + "---|" * len(head), *["| " + " | ".join(str(c) for c in r) + " |" for r in rows], ""]


def render(d: dict) -> str:
    f = lambda v: f"{v:+.3f}"  # noqa: E731
    g = lambda v: f"{v:+.4f}"  # noqa: E731
    t = d["tw_at_0.6R"]
    out = ["# T43 result (generated by tools/l5tw_t43_region_swap.py from result.json; pre-run text in README.md)", "",
           (f"Sense: swapped minus F1 = the change of OUR number if its twist channel were BeamDyn's (F2 linear / F3 nonlinear, under our loads) where stated; pp of the rigid twin = % of rigid = pp of the "
           f"flex-minus-rigid delta. Rigid {d['rigid']['thrust'] * 1e-6:.4f} MN / {d['rigid']['torque'] * 1e-6:.4f} MN m / {d['rigid']['power'] * 1e-6:.4f} MW. F1 delta % thrust / power: "
           f"{d['F_delta_pct']['F1']['thrust']:+.3f} / {d['F_delta_pct']['F1']['power']:+.3f}; F2 {d['F_delta_pct']['F2']['thrust']:+.3f} / {d['F_delta_pct']['F2']['power']:+.3f}; "
           f"F3 {d['F_delta_pct']['F3']['thrust']:+.3f} / {d['F_delta_pct']['F3']['power']:+.3f}. T30 gap ours - OpenFAST: thrust {d['T30_gap_ours_minus_openfast_pp']['thrust']:+.3f} pp, power {d['T30_gap_ours_minus_openfast_pp']['power']:+.3f} pp."),
           f"Twist at the strip nearest 0.6 R (r/R {t['r_over_R']:.4f}, z {t['z_m']:.2f} m): F1 - reference {t['F1_minus_ref_deg']:+.3f} deg; BeamDyn lin - F1 {t['F2_minus_F1_deg']:+.3f} deg, nonlinear - F1 {t['F3_minus_F1_deg']:+.3f} deg.", "",
           "## Gates (pp; every one inside 1e-6 except the L88 closure, limit 0.2)", "", *md_table([[k, " / ".join(f"{v[q]:+.2e}" for q in QTY)] for k, v in d["gates_pp"].items()], ["gate", "thrust / torque / power"]),
           "## Swaps (pp of rigid = % of rigid; MN / MN m / MW in brackets)", ""]
    rows = []
    for tag, c in d["cases"].items():
        for part in ("inboard", "outboard", "allspan"):
            p, u = c[f"{part}_pp"], c[f"{part}_units"]
            rows.append([tag if part == "inboard" else "", part, *[f"{f(p[q])} ({g(u[q])})" for q in QTY]])
        r = c["residual_pp"]
        rows.append(["", "closure in + out - all", *[f"{f(r[q])} ({100 * c['residual_share_of_allspan'][q]:+.1f} % of all-span)" for q in QTY]])
    out += md_table(rows, ["field, cut r/R, ramp half width", "region", "thrust pp (MN)", "torque pp (MN m)", "power pp (MW)"])
    rows = [[tag, *[f"{100 * c['inboard_share_of_allspan'][q]:.1f} %" for q in QTY], f"{100 * c['inboard_share_of_F1_delta']['thrust']:.1f} % / {100 * c['inboard_share_of_F1_delta']['power']:.1f} %",
             f"{100 * c['inboard_share_of_T30_gap_to_openfast']['thrust']:.1f} %"] for tag, c in d["cases"].items()]
    out += ["## Inboard effect as a share", "", *md_table(rows, ["case", "of all-span thrust", "torque", "power", "of our F1 delta (thrust / power)", "of the T30 thrust gap"])]
    out += ["## Boundary spread of the inboard effect (max - min over the four cases, pp)", "", *md_table([[lab, *[f"{v[q]:.3f}" for q in QTY]] for lab, v in d["boundary_spread_pp"].items()], ["field", "thrust", "torque", "power"]),
            f"Largest |closure| over all cases (pp): {' / '.join(f'{d['max_abs_closure_pp'][q]:.4f}' for q in QTY)} (thrust / torque / power).", ""]
    return "\n".join(out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True, help="result.json; result.md is written beside it")
    ap.add_argument("--snap", type=Path, default=Path(os.environ.get("SCRATCH", "")) / "tmp/l5_t22/snap")
    ap.add_argument("--structure", type=Path, default=STRUCTURE)
    ap.add_argument("--cross", type=Path, default=CROSS)
    ap.add_argument("--rigid-record", type=Path, default=RECORD)
    ap.add_argument("--terms", type=Path, default=TERMS)
    a = ap.parse_args(argv)
    doc = run(a)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    a.out.with_suffix(".md").write_text(render(doc))
    print(render(doc))
    return 0


if __name__ == "__main__":
    sys.exit(main())
