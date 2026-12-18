"""L5 T68 (odd/tasks/l5-two-way.md S5 S11; README logs/l5_twoway/t68/README.md sections 2.2, 2.3, 2.5, 2.6): the spanwise helpers of the re-diagnosis of the RED rows on run 11790528.

Pure helpers (``tools/tests/test_l5tw_t68_span.py``) and the OpenFAST reader; the commands of this module (``openfast``, ``profiles``, ``loads``) are added below the helpers.  The thresholds are the pre-set ones of the README
(written before any number of these functions was computed): shortening classes +-25 % / 10 %, first station at 50 % of the tip gap, the share of the gap explained by the deformation 0.8 / 0.2, the per-row verdict classes 0.8 / 0.5.
Nothing under ``src/`` is touched and no Spec, band, tolerance or store row is read as an input.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np

import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402

T_REV = 60.0 / 7.56
R_ROTOR, R_HUB = C5.R_ROTOR, C5.R_HUB
L_BLADE = 117.0
PRECONE_DEG = -4.0
STATIONS = (0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
BIN_EDGES_RR = (0.0328, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1.0)
SHORTENING_CARRIES = 0.25  # |dTDz / s_est - 1| <= 25 %
SHORTENING_DOES_NOT = 0.10  # |dTDz / s_est| <= 10 %
GAP_HALF = 0.5
F_DEFORMATION, F_AERO = 0.8, 0.2
SHARE_MEASURED, SHARE_UNKNOWN = 0.8, 0.5
AD_CHANNELS = ("Alpha", "Vrel", "Fx", "Fy", "Fn", "Ft", "Cn", "Ct", "AxInd", "TnInd", "Vindx", "Vindy")


def import_proof(module: str, expected_root: str) -> str:
    """Import ``module`` and require that it comes from under ``expected_root`` (the run's own src snapshot); print the proof and exit with 5 otherwise.  Call it BEFORE importing any tool that edits ``sys.path``
    (``l5tw_t4_run`` puts the repository ``src`` first: the T68 instrument imported the working tree until this proof was moved ahead of it)."""
    import importlib

    path = str(importlib.import_module(module).__file__)
    print(f"IMPORT PROOF {module} {path} (expected under {expected_root})", flush=True)
    if not str(Path(path).resolve()).startswith(str(Path(expected_root).resolve())):
        raise SystemExit(5)
    return path


# ------------------------------------------------------------------------------------------------------------
# B1: second-order span shortening
# ------------------------------------------------------------------------------------------------------------
def shortening_estimate(z, flap, edge) -> np.ndarray:
    """``s(z) = -1/2 integral_0^z (flap'^2 + edge'^2) dz`` along the span (the inextensible-beam shortening of a deflected axis), 0 at the root, non-increasing."""
    z, flap, edge = (np.asarray(v, float) for v in (z, flap, edge))
    f, e = np.gradient(flap, z), np.gradient(edge, z)
    integrand = f * f + e * e
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(z))])
    return -0.5 * cum


def shortening_estimate_total(z, flap_ref, edge_ref, flap_def, edge_def) -> np.ndarray:
    """POST HOC refinement of :func:`shortening_estimate` (README section 3.1): the shortening of the extent of the TOTAL axis (reference prebend / sweep plus deflection) relative to the reference axis,
    ``-1/2 integral [(f_ref' + f_def')^2 + (e_ref' + e_def')^2 - f_ref'^2 - e_ref'^2] dz`` (the cross term with the reference slope is what the deflection-only estimate leaves out)."""
    z = np.asarray(z, float)
    fr, er, fd, ed = (np.gradient(np.asarray(v, float), z) for v in (flap_ref, edge_ref, flap_def, edge_def))
    integrand = (fr + fd) ** 2 + (er + ed) ** 2 - fr**2 - er**2
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(z))])
    return -0.5 * cum


def shortening_class(d_tdz: float, s_tip: float) -> str:
    """README B1 reading: ``carries`` if ``d_tdz`` is within +-25 % of the estimate, ``does_not`` if ``|d_tdz| <= 10 %`` of ``|s_tip|``, else ``other``."""
    if s_tip == 0.0:
        raise ValueError("the shortening estimate is zero: the reading has no scale")
    ratio = d_tdz / s_tip
    if abs(ratio - 1.0) <= SHORTENING_CARRIES:
        return "carries"
    if abs(ratio) <= SHORTENING_DOES_NOT:
        return "does_not"
    return "other"


# ------------------------------------------------------------------------------------------------------------
# B2: where the gap is built
# ------------------------------------------------------------------------------------------------------------
def first_station_exceeding(stations, gap, frac: float = GAP_HALF):
    """First station at which ``|gap| > frac |gap at the last station|``; ``None`` if there is no gap."""
    gap = np.abs(np.asarray(gap, float))
    hit = np.flatnonzero(gap > frac * gap[-1])
    return None if len(hit) == 0 else float(np.asarray(stations, float)[hit[0]])


def largest_increment_station(stations, gap) -> float:
    """The outer station of the interval in which ``|gap|`` changes the most."""
    inc = np.abs(np.diff(np.asarray(gap, float)))
    return float(np.asarray(stations, float)[int(np.argmax(inc)) + 1])


# ------------------------------------------------------------------------------------------------------------
# B4: loads by span
# ------------------------------------------------------------------------------------------------------------
def trapezoid_weights(s) -> np.ndarray:
    """Node weights of the trapezoid rule on the node coordinate ``s`` (the end nodes carry half an interval)."""
    s = np.asarray(s, float)
    d = np.diff(s)
    w = np.zeros(len(s))
    w[:-1] += 0.5 * d
    w[1:] += 0.5 * d
    return w


def reconstruct_rotor(fx, fy, s, z_prime, cone_deg: float, blades: int = 3) -> dict:
    """Rotor thrust ``blades sum Fx w cos(cone)`` and torque ``blades sum Fy w z'`` from per-unit-length loads at the nodes ``s`` (path coordinate) with radial coordinate ``z'`` (README 2.6)."""
    w = trapezoid_weights(s)
    fx, fy, z_prime = (np.asarray(v, float) for v in (fx, fy, z_prime))
    return {"thrust": float(blades * np.sum(fx * w) * np.cos(np.radians(cone_deg))), "torque": float(blades * np.sum(fy * w * z_prime))}


def bin_sums(r_rr, q, edges) -> np.ndarray:
    """Sum of ``q`` in the bins ``[edges_i, edges_{i+1})`` of ``r_rr``; the last edge belongs to the last bin; a value outside every bin raises."""
    r_rr, q, edges = np.asarray(r_rr, float), np.asarray(q, float), np.asarray(edges, float)
    if np.any(r_rr < edges[0]) or np.any(r_rr > edges[-1]):
        raise ValueError(f"a value outside the bins [{edges[0]}, {edges[-1]}]")
    idx = np.minimum(np.searchsorted(edges, r_rr, side="right") - 1, len(edges) - 2)
    out = np.zeros(len(edges) - 1)
    np.add.at(out, idx, q)
    return out


# ------------------------------------------------------------------------------------------------------------
# B3 reading and the per-row verdict (README 2.2 / 2.3)
# ------------------------------------------------------------------------------------------------------------
def f_def(d_ours: float, d_fed: float, d_ref: float) -> float:
    """Share of the gap ``d_ours - d_ref`` removed by feeding the reference deformation: ``(d_ours - d_fed) / (d_ours - d_ref)``."""
    gap = d_ours - d_ref
    if abs(gap) < 1e-12:
        raise ValueError("no gap to share out")
    return (d_ours - d_fed) / gap


def f_def_class(f: float) -> str:
    if f >= F_DEFORMATION:
        return "DEFORMATION"
    if f <= F_AERO:
        return "AERO_RESPONSE"
    return "MIXED"


def additivity_residual(singles, total: float) -> float:
    """Sum of the single-channel effects minus the joint effect."""
    return float(np.sum(np.asarray(singles, float)) - total)


def row_verdict(terms: dict[str, float], gap: float, gates_ok: bool) -> dict:
    """README 2.3: CAUSE MEASURED (gates passed and one term of the sign of the gap carries >= 80 %), UNKNOWN (no term carries 50 %), else CAUSE CONSISTENT BUT NOT ISOLATED.

    The class rule is the pre-set one, unchanged.  Beside it, ``overshoot`` (with ``overshoot_reason``) is ``True`` when a share is above 1 (the term is larger than the gap and the other terms cancel it) or when two terms
    each reach 0.8 of the gap in magnitude (opposed terms that cancel): the rule labels such a row CAUSE MEASURED by its literal text and the flag says what the label hides; it never changes ``class``.
    A non-finite gap or term raises: a NaN share fails every threshold and would otherwise read as a diagnosis.
    """
    if not all(np.isfinite(v) for v in (gap, *terms.values())):
        raise ValueError(f"a gap or term is not finite (gap {gap}, terms {terms}): there is no verdict on a non-measurement")
    if gap == 0.0:
        raise ValueError("the row has no gap")
    shares = {k: v / gap for k, v in terms.items()}
    term = max(shares, key=lambda k: shares[k])
    best = shares[term]
    if best < SHARE_UNKNOWN:
        cls = "UNKNOWN"
    elif gates_ok and best >= SHARE_MEASURED:
        cls = "CAUSE MEASURED"
    else:
        cls = "CAUSE CONSISTENT BUT NOT ISOLATED"
    reasons = []
    if best > 1.0:
        reasons.append(f"share > 1 ({best:+.2f}): the term is larger than the gap and the other terms cancel it")
    if sum(abs(v) >= SHARE_MEASURED for v in shares.values()) >= 2:
        reasons.append(f"two terms each reach {SHARE_MEASURED} of the gap: opposed terms cancel")
    return {"class": cls, "term": term, "share": best, "shares": shares, "overshoot": bool(reasons), "overshoot_reason": "; ".join(reasons) or None}


# ------------------------------------------------------------------------------------------------------------
# the OpenFAST reader
# ------------------------------------------------------------------------------------------------------------
NOT_EXTRAPOLATED = ("n_samples", "t_end")


def first_order_extrapolation(coarse, fine):
    """T44's ``first_order`` DT -> 0 rule, ``2 q(h/2) - q(h)``, applied elementwise to two reads of the same structure (``read_of_run`` dicts); sample counts are dropped."""
    if isinstance(coarse, dict):
        if coarse.keys() != fine.keys():
            raise ValueError("the two reads do not have the same structure")
        return {k: first_order_extrapolation(coarse[k], fine[k]) for k in coarse if k not in NOT_EXTRAPOLATED}
    if isinstance(coarse, (list, tuple)):
        if len(coarse) != len(fine):
            raise ValueError("the two reads do not have the same structure")
        return [first_order_extrapolation(a, b) for a, b in zip(coarse, fine, strict=True)]
    return 2.0 * float(fine) - float(coarse)


def rotor_deltas(flex: dict, rigid: dict) -> dict:
    """D1-D3 of a pair of runs: ``100 (flexible - rigid) / rigid`` of power, torque, thrust (``RtAeroPwr`` / ``RtAeroMxh`` / ``RtAeroFxh``)."""
    return {k: C5.delta_pct(flex[q], rigid[q]) for k, q in (("D1", "power_MW"), ("D2", "torque_MNm"), ("D3", "thrust_MN"))}



def read_of_run(run_out: Path, t_end: float = 60.0, t_rev: float = T_REV, with_geometry: bool = True) -> dict:
    """Last-revolution means of one OpenFAST run (the window rule of ``l5tw_t5d_defs.of_means``): rotor rows, tip displacements, BeamDyn node flap / edge / twist, AeroDyn node channels.

    Only the channels the file carries are read (the t3 / t44 runs have no ``Mm`` / ``Theta`` / ``Curve``).  ``with_geometry`` adds the BeamDyn key points and the node heights ``z_qp`` (the repository's BeamDyn deck)."""
    import l5tw_t4_shape as S

    names, d = S.read_fast_out(run_out)
    ix = {k: i for i, k in enumerate(names)}
    t = d[:, 0]
    if t.max() < t_end - 1e-6:
        raise ValueError(f"{run_out} ends at t = {t.max()} s before the window end {t_end}")
    m = C5.rev_mask(t, t_end, t_rev, 0)

    def mean(n: str) -> float:
        return float(d[m, ix[n]].mean())

    n_bd = len([k for k in names if re.fullmatch(r"B1N\d+_TDxr", k)])
    n_ad = len([k for k in names if re.fullmatch(r"AB1N\d+Fx", k)])
    out = {"n_samples": int(m.sum()), "t_end": t_end,
           "rotor": {"power_MW": mean("RtAeroPwr") * 1e-6, "thrust_MN": mean("RtAeroFxh") * 1e-6, "torque_MNm": mean("RtAeroMxh") * 1e-6},
           "tip": {k: mean(f"B1Tip{k}") for k in ("TDxr", "TDyr", "TDzr")},
           "bd": {"flap": [mean(f"B1N{k:03d}_TDxr") for k in range(1, n_bd + 1)], "edge": [mean(f"B1N{k:03d}_TDyr") for k in range(1, n_bd + 1)],
                  "rdzr_deg": [float(C5.wm_angle_deg(mean(f"B1N{k:03d}_RDzr"))) for k in range(1, n_bd + 1)]},
           "ad": {c: [mean(f"AB1N{j:03d}{c}") for j in range(1, n_ad + 1)] for c in AD_CHANNELS if f"AB1N001{c}" in ix}}
    if "B1TipRDzr" in ix:
        out["tip_rdzr_deg"] = float(C5.wm_angle_deg(mean("B1TipRDzr")))
    if with_geometry:
        import l5tw_t4_run as T4

        bd_main = Path("/scratch/leahk/eduardo.donestevez/l5_twoway/t3/flex/BeamDyn.dat")
        kp, _, _ = T4.kp_rows(bd_main.read_text())
        out["kp"] = kp.tolist()
        out["z_qp"] = S.arc_to_z(kp[:, 0], kp[:, 2], T4.qp_arcs()).tolist()
    return out


# ------------------------------------------------------------------------------------------------------------
# command: openfast  (README B1, G-B0c)
# ------------------------------------------------------------------------------------------------------------
REPO = Path(__file__).resolve().parents[1]
OF_ROOT = Path("/scratch/leahk/eduardo.donestevez/l5_twoway")
OF_SETS = {"stored": ((OF_ROOT / "t3/flex/run.out", OF_ROOT / "t3/rigid/run.out"),), "carrier": ((OF_ROOT / "t44/ref_dt00125/flex/run.out", OF_ROOT / "t44/ref_dt00125/rigid/run.out"),),
           # POST HOC (README 3.1): the pre-set carrier failed G-B0c, T44's own first-order DT -> 0 rule on the two finest runs replaces it as the q0 carrier of the spanwise channels (same limit)
           "carrier_fo": ((OF_ROOT / "t44/ref_dt0025/flex/run.out", OF_ROOT / "t44/ref_dt0025/rigid/run.out"), (OF_ROOT / "t44/ref_dt00125/flex/run.out", OF_ROOT / "t44/ref_dt00125/rigid/run.out"))}
CARRIER_VS_Q0_PP = 0.05  # G-B0c: the carrier's D1-D3 against q0
STORED_ROW_REL = 1e-6  # G-B0c: the stored run's rotor rows against the stored set of the table


def _read_pair(paths) -> tuple[dict, dict]:
    """``(flex, rigid)`` reads of one set: one pair of runs, or the first-order extrapolation of two pairs (coarse, fine)."""
    if len(paths) == 1:
        return read_of_run(paths[0][0]), read_of_run(paths[0][1])
    coarse, fine = ([read_of_run(p) for p in pair] for pair in paths)
    return first_order_extrapolation(coarse[0], fine[0]), first_order_extrapolation(coarse[1], fine[1])


def build_openfast(rebase_rows: list[dict]) -> dict:
    """The OpenFAST sets (flexible + rigid), their D1-D3, the G-B0c gates and the B1 shortening reading (pre-set deflection-only estimate; post hoc total-axis estimate beside it)."""
    rows = {r["id"]: r for r in rebase_rows}
    out: dict = {"gates": {}, "sets": {}}
    for name, paths in OF_SETS.items():
        flex, rigid = _read_pair(paths)
        if name == "carrier_fo":  # the extrapolation drops the geometry-independent keys it cannot rebuild: take them from the fine run
            geo = read_of_run(paths[1][0])
            flex["kp"], flex["z_qp"], rigid["kp"], rigid["z_qp"] = geo["kp"], geo["z_qp"], geo["kp"], geo["z_qp"]
        d = rotor_deltas(flex["rotor"], rigid["rotor"])
        z, kp = np.asarray(flex["z_qp"]), np.asarray(flex["kp"])
        s_flex = shortening_estimate(z, flex["bd"]["flap"], flex["bd"]["edge"])
        s_rigid = shortening_estimate(z, rigid["bd"]["flap"], rigid["bd"]["edge"])
        s_tot = shortening_estimate_total(z, np.interp(z, kp[:, 2], kp[:, 0]), np.interp(z, kp[:, 2], kp[:, 1]), flex["bd"]["flap"], flex["bd"]["edge"])
        d_tdz = flex["tip"]["TDzr"] - rigid["tip"]["TDzr"]
        out["sets"][name] = {"flex": flex, "rigid": rigid, "D": d, "shortening": {
            "tip_TDzr_flex": flex["tip"]["TDzr"], "tip_TDzr_rigid": rigid["tip"]["TDzr"], "dTDz": d_tdz, "s_est_tip_flex": float(s_flex[-1]), "s_est_tip_rigid": float(s_rigid[-1]),
            "ratio_dTDz_over_s_est": d_tdz / float(s_flex[-1]) if s_flex[-1] != 0.0 else None, "class": shortening_class(d_tdz, float(s_flex[-1])),
            "s_est_profile_flex": s_flex.tolist(),
            "posthoc_total_axis": {"s_tip": float(s_tot[-1]), "ratio": d_tdz / float(s_tot[-1]) if s_tot[-1] != 0.0 else None, "class": shortening_class(d_tdz, float(s_tot[-1])) if s_tot[-1] != 0.0 else None,
                                   "profile": s_tot.tolist()}}}
    st = out["sets"]["stored"]
    g_rows = {k: abs(st["flex"]["rotor"][q] / rows[i]["stored"] - 1.0) for k, q, i in (("power", "power_MW", "P1"), ("torque", "torque_MNm", "P2"), ("thrust", "thrust_MN", "P3"))}
    out["gates"]["G-B0c stored rotor rows (relative)"] = {"values": g_rows, "limit": STORED_ROW_REL, "pass": bool(max(g_rows.values()) <= STORED_ROW_REL)}
    for name in ("carrier", "carrier_fo"):
        g_q0 = {k: out["sets"][name]["D"][k] - rows[k]["q0"] for k in ("D1", "D2", "D3")}
        out["gates"][f"G-B0c {name} D1-D3 minus q0 (pp)"] = {"values": g_q0, "limit": CARRIER_VS_Q0_PP, "pass": bool(max(abs(v) for v in g_q0.values()) <= CARRIER_VS_Q0_PP)}
    out["d_references"] = {k: {"stored": rows[k]["stored"], "q0": rows[k]["q0"]} for k in ("D1", "D2", "D3")}
    return out


def render_openfast(doc: dict) -> str:
    lines = ["# L5 T68 B1 / G-B0c: the OpenFAST sets (last revolution of 60 s, DT of each set), flexible and rigid\n",
             "| set | D1 | D2 | D3 | tip TDzr flex | tip TDzr rigid | dTDz | s_est tip (flex), pre-set | dTDz / s_est | class | s_est total axis (post hoc) | ratio | class |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for name, s in doc["sets"].items():
        sh = s["shortening"]
        ratio = "n/a" if sh["ratio_dTDz_over_s_est"] is None else f"{sh['ratio_dTDz_over_s_est']:+.3f}"
        lines.append(f"| {name} | {s['D']['D1']:+.4f} | {s['D']['D2']:+.4f} | {s['D']['D3']:+.4f} | {sh['tip_TDzr_flex']:+.5f} | {sh['tip_TDzr_rigid']:+.5f} | {sh['dTDz']:+.5f} | {sh['s_est_tip_flex']:+.5f} | {ratio} | {sh['class']} | {sh['posthoc_total_axis']['s_tip']:+.5f} | {sh['posthoc_total_axis']['ratio']:+.3f} | {sh['posthoc_total_axis']['class']} |")
    lines += ["", "References (S5 table): " + "; ".join(f"{k} stored {v['stored']:+.4f} / q0 {v['q0']:+.4f}" for k, v in doc["d_references"].items()), ""]
    for g, v in doc["gates"].items():
        lines.append(f"* {g}: {', '.join(f'{k} {x:+.3e}' for k, x in v['values'].items())}; limit {v['limit']:g}: {'PASS' if v['pass'] else 'FAIL'}")
    return "\n".join(lines) + "\n"


def main(argv=None) -> int:
    import argparse
    import json

    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("openfast", help="read both OpenFAST sets, D1-D3, the G-B0c gates and the B1 shortening reading")
    p.add_argument("--rebase", type=Path, default=REPO / "logs/l5_twoway/t64/long/rebase/table.json")
    p.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t68")
    a = ap.parse_args(argv)
    if a.cmd == "openfast":
        doc = build_openfast(json.load(open(a.rebase))["rows"])
        a.out.mkdir(parents=True, exist_ok=True)
        (a.out / "of_sets.json").write_text(json.dumps(doc))
        (a.out / "openfast.md").write_text(render_openfast(doc))
        print(render_openfast(doc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
