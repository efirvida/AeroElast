"""L5 two-way T5 report: settled means of the production two-way runs vs OpenFAST (SONATA BeamDyn, deck), flexible minus rigid, verdicts.

    scripts/aeroenv.sh python tools/l5tw_t5_report.py --out logs/l5_twoway/t5/report \
        --run n20=<run dir> --run n20wf=<run dir> --run n30=<run dir> \
        --rigid n20=<rigid.json> --rigid n30=<rigid.json> [--principal n20] [--band-wf n20wf] [--mesh-band n30]

Run directory = ``$SCRATCH/l5_twoway/t5/<tag>-<jobid>`` of ``scripts/slurm/l5_t5_run.sbatch``.  Per run: ``bem_fsi_results/bem_report.csv``
(rotor thrust / torque / power of the BEM on the deformed geometry, tip node displacement, one row per converged window) and
``bem_fsi_results/<t>/bem_sectional.csv`` (strip radius and deformed twist).  Means are over the LAST whole revolution
(T_rev = 60 / 7.56 s) ending at the last window; the revolution before it gives the drift (settled indicator).  Elastic twist
= the production strip read: ``(twist_def - twist_ref) / sense`` from the sectional csv and the rigid record.

References (l5-two-way L3): ``logs/l5_twoway/t3/means.json`` (SONATA BeamDyn + deck, flexible and rigid, last revolution ending 60 s,
OpenFAST means of RtAeroPwr / Fxh / Mxh) and, for the twist profile, ``B1N001..051_RDzr`` of the OpenFAST ``run.out`` of the same runs.
Verdicts are S5 (5 %), mesh band S6 (1 % vs N30, deltas 0.2 pp); no band is an input.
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
import l5tw_t5_core as C  # noqa: E402

SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
T_REV = 60.0 / 7.56
T3_MEANS = REPO / "logs/l5_twoway/t3/means.json"
OF_RUNS = {  # label -> (run.out, BeamDyn.dat) of the flexible OpenFAST runs
    "sonata": (SCRATCH / "l5_twoway/t3/flex/run.out", SCRATCH / "l5_twoway/t3/flex/BeamDyn.dat"),
    "deck": (SCRATCH / "l5_twoway/openfast/flex/run.out", SCRATCH / "l5_twoway/openfast/flex/BeamDyn.dat"),
}
RR = (0.6, 0.8, 0.95)
QUANTITIES = ("power_MW", "thrust_MN", "torque_MNm")


# Known sensitivities, QUOTED from odd/tasks/l5-two-way.md (not re-derived here); printed under the verdicts of every red.
SENSITIVITIES = (
    ("twist load-introduction band (L10, L12): changing the shell twist to BeamDyn phi_z moves the two-way delta by torque(=power) / thrust "
     "+0.945 / -0.462 pp (wall-flow shell) and -0.618 / -2.684 pp (min-norm shell) vs SONATA; r/R 0.6-0.95 carries >= 76 % of the torque effect; "
     "wall-flow and min-norm shells differ by 1.40 pp torque (the L12 band: this run's n20wf - n20)."),
    ("mesh band of the twist read (L7): wall-flow deltas 0.26 pp torque / 0.42 pp thrust over N20-N26 (not converged); min-norm deltas <= 0.10 pp torque; "
     "twist at r/R 0.95 N20-N30 0.06 deg min-norm, 0.18 deg wall-flow."),
    ("geometric nonlinearity (L11, L13): BeamDyn nl - lin in the force channel at r/R 0.6 / 0.8 / 0.95 = -0.38 / -0.69 / -0.78 deg (tip flap -0.82 m at N8); "
     "absent from the linear shell solve; the TL shell path does not reach rated (L13, L15, L16)."),
    ("model-form edge (L9): shell tip edge 5.3-5.9 % stiffer than SONATA BeamDyn (+11.95 % vs the deck BeamDyn); tip flap -3.99 % vs SONATA (pass); "
     "twist r/R 0.95 vs SONATA +3.45 % (min-norm), shell twist ~0 inboard of r/R 0.6 where BeamDyn has -0.2 to -0.8 deg."),
    "OpenFAST input (L3): SONATA vs deck BeamDyn blade: delta flex-rigid 0.26 pp torque; tip flap +3.1 %, edge +18.3 %, tip rotation +7.6 %.",
    ("BEM feedback channels (L4, L8): our BEM with the flap channel gets thrust -11.33 / torque -2.69 vs OpenFAST -11.72 / -2.49 on the same OpenFAST field; AeroDyn's "
     "channel torque effect is 1/0.7 of ours (cause not isolated); edge/sweep not fed (sign disagreement, L4)."),
    ("Zhou et al. 2025 (cone = tilt = 0, 7.55 rpm): rigid 16.11 MW / 2.53 MN, flexible 14.76 MW / 2.20 MN, tip flap 13.86 m, edge -1.22 m, torsion -3.60 deg: NOT compared "
     "(different operating configuration, -6/-4 vs 0/0 is +2.44 % torque, L4); no 0/0 two-way case was run in T5."),
)

# Zhou et al. 2025 (Energy 336:138488), cases/l5_twoway_rated/README.md: cone = tilt = 0, 7.55 rpm: NOT comparable with the -6/-4 runs.
ZHOU = {"rigid_MW": 16.11, "rigid_MN": 2.53, "flex_MW": 14.76, "flex_MN": 2.20, "tip_flap_m": 13.86, "tip_edge_m": -1.22, "tip_twist_deg": -3.60}


# ---------------------------------------------------------------------------------------------------------------
# our runs
# ---------------------------------------------------------------------------------------------------------------
def window_times(sectional_root: Path, t_end: float, t_rev: float, every: int, dt: float = 0.01) -> list[float]:
    """Window times of the whole revolution ending at ``t_end`` (snapped to the window grid), every ``every``-th, that exist as directories."""
    hi = round(t_end / dt)
    n = int(round(t_rev / dt))
    times = [round((hi - k) * dt, 6) for k in range(n)][::-1]
    times = [t for i, t in enumerate(times) if i % every == 0]
    return [t for t in times if (sectional_root / C.window_dir_name(t) / "bem_sectional.csv").exists()]


def run_means(run_dir: Path, rigid: dict, every: int = 4, t_end: float | None = None) -> dict:
    t_end_arg = t_end
    """Means of one run; ``t_end`` (s) truncates the run to the windows up to it (a run that diverged late: the cut is named in the output)."""
    root = run_dir / "bem_fsi_results"
    rep = C.read_csv_columns(root / "bem_report.csv")
    if t_end is not None:
        keep = rep["Time [s]"] <= t_end + 1e-9
        if not keep.any():
            raise ValueError(f"{run_dir}: no window up to t_end {t_end}")
        rep = {k: v[keep] for k, v in rep.items()}
    t = rep["Time [s]"]
    truncated = bool(t_end_arg is not None)
    t_end = float(t[-1])
    out: dict = {"run_dir": str(run_dir), "t_end_s": t_end, "n_windows": int(len(t)), "t_rev_s": T_REV, "truncated": truncated}
    for key, col, scale in (("thrust_MN", "Thrust [N]", 1e-6), ("torque_MNm", "Torque [N.m]", 1e-6), ("power_MW", "Power [W]", 1e-6),
                            ("tip_edge_m", "Tip Disp X [m]", 1.0), ("tip_flap_m", "Tip Disp Y [m]", 1.0), ("tip_axial_m", "Tip Disp Z [m]", 1.0)):
        y = rep[col] * scale
        out[key] = C.rev_mean(t, y, t_end, T_REV, 0)
        out[key + "_prev"] = C.rev_mean(t, y, t_end, T_REV, 1)
        out[key + "_drift_pct"] = C.drift_pct(t, y, t_end, T_REV)
        out[key + "_rev_std"] = float(np.asarray(y)[C.rev_mask(t, t_end, T_REV, 0)].std())
    # strip twist, elastic, mesh sense, mean over the sampled windows of the last (and previous) revolution
    r_ref = np.asarray(rigid["r_m"], float)
    tw_ref = np.asarray(rigid["twist_ref_deg"], float)
    sense = float(rigid["twist_mesh_to_bem"])
    for back, tag in ((0, "twist"), (1, "twist_prev")):
        te = t_end - back * T_REV
        times = window_times(root, te, T_REV, every)
        if not times:
            out[tag] = None
            continue
        acc = []
        for tt in times:
            s = C.read_csv_columns(root / C.window_dir_name(tt) / "bem_sectional.csv")
            if len(s["r[m]"]) != len(r_ref):
                raise ValueError(f"{run_dir}: {len(s['r[m]'])} strips vs rigid record {len(r_ref)}")
            acc.append(C.elastic_twist_mesh_deg(s["twist[deg]"], tw_ref, sense))
        prof = np.mean(acc, axis=0)
        out[tag] = {"n_windows": len(times), "r_ref_m": r_ref.tolist(), "elastic_deg": prof.tolist(),
                    "at_rR": {str(x): C.at_rR(r_ref, prof, x) for x in RR}, "last_strip": float(prof[-1])}
    return out


# ---------------------------------------------------------------------------------------------------------------
# OpenFAST references
# ---------------------------------------------------------------------------------------------------------------
def of_scalars() -> dict:
    tab = json.loads(T3_MEANS.read_text())["table"]
    out = {}
    for lab in ("sonata", "deck"):
        fl, ri = tab[f"{lab}_flex"], tab[f"{lab}_rigid"]
        out[lab] = {"flex": {k: fl[k] for k in (*QUANTITIES, "tip_flap_m", "tip_edge_m", "tip_rot_deg")},
                    "rigid": {k: ri[k] for k in QUANTITIES},
                    "delta_pct": {k: C.delta_pct(fl[k], ri[k]) for k in QUANTITIES}}
    return out


def of_twist(label: str) -> dict:
    """OpenFAST elastic twist ``B1Nxxx_RDzr`` (deg, last revolution ending 60 s) at r/R 0.6 / 0.8 / 0.95 (z = r - hub radius)."""
    import l5tw_t4_run as T4
    import l5tw_t4_shape as S

    run_out, bd = OF_RUNS[label]
    kp, _, _ = T4.kp_rows(bd.read_text())
    z_qp = S.arc_to_z(kp[:, 0], kp[:, 2], T4.qp_arcs())
    names, d = S.read_fast_out(run_out)
    ix = {k: i for i, k in enumerate(names)}
    t = d[:, 0]
    prof = np.array([S.window_mean(t, C.wm_angle_deg(d[:, ix[f"B1N{k:03d}_RDzr"]]), 60.0, T_REV)[0] for k in range(1, 52)])
    return {"z_qp_m": z_qp.tolist(), "deg": prof.tolist(),
            "at_rR": {str(x): float(np.interp(x * C.R_ROTOR - C.R_HUB, z_qp, prof)) for x in RR}}


# ---------------------------------------------------------------------------------------------------------------
# assembly
# ---------------------------------------------------------------------------------------------------------------
def compare(flex: dict, rigid: dict, ref: dict, ref_twist: dict) -> dict:
    """Our flexible and rigid means against one OpenFAST reference: relative differences, verdicts, flexible minus rigid."""
    rig = {"power_MW": rigid["power_W"] * 1e-6, "thrust_MN": rigid["thrust_N"] * 1e-6, "torque_MNm": rigid["torque_Nm"] * 1e-6}
    out: dict = {"rigid_vs_of_rigid_pct": {k: C.pct(rig[k], ref["rigid"][k]) for k in QUANTITIES}, "flex_vs_of_flex": {}, "delta_pct": {}, "delta_vs_of": {}}
    for k in QUANTITIES:
        rel = C.pct(flex[k], ref["flex"][k])
        out["flex_vs_of_flex"][k] = {"ours": flex[k], "of": ref["flex"][k], "rel_pct": rel, "verdict": C.verdict(rel)}
        ours_d = C.delta_pct(flex[k], rig[k])
        out["delta_pct"][k] = ours_d
        out["delta_vs_of"][k] = {"ours_pp": ours_d, "of_pp": ref["delta_pct"][k], "diff_pp": ours_d - ref["delta_pct"][k],
                                 "delta_rel_pct": C.pct(ours_d, ref["delta_pct"][k]), "verdict": C.verdict(C.pct(ours_d, ref["delta_pct"][k]))}
    # flexible (ours) vs OpenFAST rigid: the secondary delta (ours flex over the OpenFAST rigid twin)
    out["flex_over_of_rigid_pct"] = {k: C.pct(flex[k], ref["rigid"][k]) for k in QUANTITIES}
    tw = flex.get("twist")
    if tw:
        out["twist"] = {x: {"ours_deg": tw["at_rR"][x], "of_deg": ref_twist["at_rR"][x],
                            "rel_pct": C.pct(tw["at_rR"][x], ref_twist["at_rR"][x]), "diff_deg": tw["at_rR"][x] - ref_twist["at_rR"][x],
                            "verdict": C.verdict(C.pct(tw["at_rR"][x], ref_twist["at_rR"][x]))} for x in map(str, RR)}
        out["twist"]["tip_of_deg"] = ref["flex"]["tip_rot_deg"]
        out["twist"]["last_strip_ours_deg"] = tw["last_strip"]
    for k in ("tip_flap_m", "tip_edge_m"):
        out[k] = {"ours": flex[k], "of": ref["flex"][k], "rel_pct_abs": C.pct(abs(flex[k]), abs(ref["flex"][k])),
                  "verdict": C.verdict(C.pct(abs(flex[k]), abs(ref["flex"][k])))}
    return out


def build(runs: dict, rigids: dict, principal: str, band_wf: str | None, mesh_ref: str | None, t_ends: dict | None = None) -> dict:
    ofs = of_scalars()
    of_tw = {lab: of_twist(lab) for lab in OF_RUNS}
    doc: dict = {"revision_note": "frozen snapshot commit is in each run's sbatch log", "t_rev_s": T_REV, "openfast": ofs, "openfast_twist": of_tw,
                 "zhou_not_comparable": ZHOU, "runs": {}, "vs": {}}
    # the rigid record of a run is the one of its mesh (same N); runs with wall-flow share the N of their mm twin
    for lab, d in runs.items():
        rig = rigids.get(lab) or rigids.get(principal)
        doc["runs"][lab] = run_means(Path(d), rig, t_end=(t_ends or {}).get(lab))
        doc["runs"][lab]["rigid_record"] = {k: rig[k] for k in ("nodes", "elements", "section_weights_mode", "twist_mesh_to_bem", "thrust_N", "torque_Nm", "power_W")}
        doc["vs"][lab] = {o: compare(doc["runs"][lab], rig, ofs[o], of_tw[o]) for o in ofs}
    p = doc["runs"][principal]
    if band_wf:
        w = doc["runs"][band_wf]
        doc["load_introduction_band"] = {
            "quantity_pct": {k: C.pct(w[k], p[k]) for k in QUANTITIES},
            "delta_pp": {k: doc["vs"][band_wf]["sonata"]["delta_pct"][k] - doc["vs"][principal]["sonata"]["delta_pct"][k] for k in QUANTITIES},
            "twist_deg": {x: w["twist"]["at_rR"][x] - p["twist"]["at_rR"][x] for x in map(str, RR)} if w.get("twist") and p.get("twist") else None}
    if mesh_ref:
        m = doc["runs"][mesh_ref]
        mb = {}
        for k in (*QUANTITIES, "tip_flap_m", "tip_edge_m"):
            mb[k] = dict(zip(("rel_pct", "status"), C.mesh_band(p[k], m[k]), strict=True))
        for k in QUANTITIES:
            dd = doc["vs"][principal]["sonata"]["delta_pct"][k] - doc["vs"][mesh_ref]["sonata"]["delta_pct"][k]
            mb["delta_" + k] = {"pp": dd, "status": C.delta_band(doc["vs"][principal]["sonata"]["delta_pct"][k], doc["vs"][mesh_ref]["sonata"]["delta_pct"][k])[1]}
        if p.get("twist") and m.get("twist"):
            mb["twist_deg"] = {x: p["twist"]["at_rR"][x] - m["twist"]["at_rR"][x] for x in map(str, RR)}
        doc["mesh_band"] = mb
    doc["principal"] = principal
    return doc


def markdown(doc: dict) -> str:
    p = doc["principal"]
    L = [f"# L5 two-way T5 report (principal run `{p}`)", ""]
    for lab, r in doc["runs"].items():
        rr = r["rigid_record"]
        L.append(f"- run `{lab}`: {r['run_dir']}; t_end {r['t_end_s']:.2f} s, {r['n_windows']} windows, mesh {rr['nodes']} nodes / {rr['elements']} elements, "
                 f"{'(CUT: run truncated, see the cut reason) ' if r['truncated'] else ''}twist weights `{rr['section_weights_mode']}`, drift last/prev rev (%): " +
                 ", ".join(f"{k.split('_')[0]} {r[k + '_drift_pct']:+.3f}" for k in ("power_MW", "thrust_MN", "torque_MNm")))
    for o in ("sonata", "deck"):
        L += ["", f"## vs OpenFAST {o.upper()} (flexible, last revolution to 60 s)", "",
              "| run | quantity | ours | OpenFAST | rel % | S5 |", "|---|---|---|---|---|---|"]
        for lab in doc["runs"]:
            v = doc["vs"][lab][o]
            for k in QUANTITIES:
                f = v["flex_vs_of_flex"][k]
                L.append(f"| {lab} | {k} | {f['ours']:.4f} | {f['of']:.4f} | {f['rel_pct']:+.2f} | {f['verdict']} |")
            for k in ("tip_flap_m", "tip_edge_m"):
                f = v[k]
                L.append(f"| {lab} | {k} (tip node, |.|) | {f['ours']:.3f} | {f['of']:.3f} | {f['rel_pct_abs']:+.2f} | {f['verdict']} |")
            for x in map(str, RR):
                if "twist" in v:
                    f = v["twist"][x]
                    L.append(f"| {lab} | twist r/R {x} [deg] | {f['ours_deg']:.3f} | {f['of_deg']:.3f} | {f['rel_pct']:+.2f} ({f['diff_deg']:+.2f} deg) | {f['verdict']} |")
        L += ["", "Flexible minus rigid (percent of rigid), ours vs OpenFAST:", "", "| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |", "|---|---|---|---|---|---|---|"]
        for lab in doc["runs"]:
            for k in QUANTITIES:
                d = doc["vs"][lab][o]["delta_vs_of"][k]
                L.append(f"| {lab} | {k} | {d['ours_pp']:+.3f} | {d['of_pp']:+.3f} | {d['diff_pp']:+.3f} | {d['delta_rel_pct']:+.1f} | {d['verdict']} |")
        L.append("")
        L.append("Our rigid vs OpenFAST rigid (%): " + ", ".join(f"{k} {v:+.3f}" for k, v in doc["vs"][p][o]["rigid_vs_of_rigid_pct"].items()))
    if "load_introduction_band" in doc:
        b = doc["load_introduction_band"]
        L += ["", "## load-introduction band (wall-flow minus min-norm, L12)", "",
              "quantity %: " + ", ".join(f"{k} {v:+.3f}" for k, v in b["quantity_pct"].items()),
              "delta pp: " + ", ".join(f"{k} {v:+.3f}" for k, v in b["delta_pp"].items())]
        if b["twist_deg"]:
            L.append("twist deg: " + ", ".join(f"r/R {x} {v:+.3f}" for x, v in b["twist_deg"].items()))
    if "mesh_band" in doc:
        L += ["", "## mesh band (principal vs finest, S6: 1 %, deltas 0.2 pp)", ""]
        for k, v in doc["mesh_band"].items():
            L.append(f"- {k}: {json.dumps(v)}")
    L += ["", "## Known sensitivities (quoted from the Log; every red above carries these, none is added by this report)", ""] + [f"- {n}" for n in SENSITIVITIES]
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", action="append", default=[], metavar="LABEL=DIR")
    ap.add_argument("--rigid", action="append", default=[], metavar="LABEL=JSON")
    ap.add_argument("--principal", default="n20")
    ap.add_argument("--band-wf", default=None)
    ap.add_argument("--mesh-band", default=None)
    ap.add_argument("--t-end", action="append", default=[], metavar="LABEL=SECONDS", help="cut a run that diverged late at this time (named in the report)")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    runs = dict(x.split("=", 1) for x in a.run)
    rigids = {k: json.loads(Path(v).read_text()) for k, v in (x.split("=", 1) for x in a.rigid)}
    doc = build(runs, rigids, a.principal, a.band_wf, a.mesh_band, {k: float(v) for k, v in (x.split('=', 1) for x in a.t_end)})
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.with_suffix(".json").write_text(json.dumps(doc, indent=1))
    md = markdown(doc)
    a.out.with_suffix(".md").write_text(md)
    print(md)
    return 0


if __name__ == "__main__":
    sys.exit(main())
