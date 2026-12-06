"""L5 two-way T5f: the coned two-way measurement (``bem.cone_structure: true``, K_G revolution-mean fix) in the COMMON definitions of T5d.

    scripts/aeroenv.sh python tools/l5tw_t5f_report.py --out logs/l5_twoway/t5f/report \
        --run n20=<run dir> --run n30=<run dir> --means n20=<n20_means.npz> --means n30=<n30_means.npz> \
        --rigid logs/l5_twoway/t5f/rigid_cone_N20.json [--cross logs/l5_twoway/t5f/cross_n20.json] [--cone-deg -4]

Sections: (1) the integral means and flexible-minus-rigid deltas vs OpenFAST SONATA / deck (``tools/l5tw_t5_report.build``: last whole revolution, S5 5 %, mesh band S6);
(2) tip flap / edge (BeamDyn reference-axis point at z = 117, blade frame) and twist at r/R 0.6 / 0.8 / 0.95 with BOTH reads (production skin-weight strip read, rigid-slab
read) vs OpenFAST (``B1TipTD``, ``RDzr``, AeroDyn effective) with the S5 verdict and the N20-N30 band (S6: 1 %); (3) the L29 chain updated on the coned end point;
(4) the K_G trigger (rebuild steps, def_ratio) and the stability of each run to its last window.  No band is an input of a result.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t5_report as R5  # noqa: E402
import l5tw_t5d_core as C  # noqa: E402
import l5tw_t5d_defs as D  # noqa: E402
import l5tw_t5f_core as F  # noqa: E402

OF_RUN = Path("/scratch/leahk/eduardo.donestevez/l5_twoway/t5d/of_flex/run.out")
RR = ("0.6", "0.8", "0.95")
QS = ("tip_flap", "tip_edge", "twist_0.6", "twist_0.8", "twist_0.95")
STEPS = ("ref_closure", "load", "nonlinearity", "structure", "ours_closure")


def common_ours(means: Path, cone_deg: float, kp, strips_rigid: dict, twist_prod: dict) -> dict:
    """Common-definition scalars of one run from its mean fields (blade frame): axis flap / edge at z = 117, rigid-slab twist, and the production strip twist."""
    mz = np.load(means)
    X, U = mz["X"], mz["U"]
    sup = np.linalg.norm(U, axis=1) > 0.0
    Xb, Ub = F.blade_frame_fields(X[sup], U[sup], cone_deg)
    pr = D.ours_profiles(Xb, Ub, kp)
    out = {"tip_flap": C.extrapolate_to(pr["z"], pr["flap"], 117.0), "tip_edge": C.extrapolate_to(pr["z"], pr["edge"], 117.0)}
    for x in RR:
        z = float(x) * C5.R_ROTOR - C5.R_HUB
        out[f"twist_{x}"] = float(C.interp_profile(pr["z"], pr["rot_deg"], z)[0])
        out[f"twist_prod_{x}"] = twist_prod[x]
    return out


def run_health(run_dir: Path, t_end: float = 60.0) -> dict:
    nodes, elements = F.coupling_mesh((run_dir / "fluid.log").read_text(errors="replace"))
    rep = C5.read_csv_columns(run_dir / "bem_fsi_results" / "bem_report.csv")
    t = rep["Time [s]"]
    st = F.stable_to(t, rep["Max Disp [m]"], t_end)
    kg = F.kg_rebuilds((run_dir / "solid.log").read_text(errors="replace"))
    return {"coupling_nodes": nodes, "coupling_elements": elements, "last_window_s": float(t[-1]), "n_windows": int(len(t)), "max_disp_last_m": float(rep["Max Disp [m]"][-1]), "stability": st,
            "kg_rebuilds": [{"step": s, "def_ratio": d} for s, d in kg]}


def straight_section(base: dict, straight: dict, straight_means: dict, rigid: dict, t5: dict | None) -> dict:
    """K_G-fixed STRAIGHT runs (``bem.cone_structure`` unset: the T5e control of the fix on the T5 configuration): stability, T5 integral means vs OpenFAST SONATA, and the means of
    the T5 report (L27, K_G from the start-up transient) of the run of the same N for the before/after of the fix.  Same mesh and same read as the coned runs (cone angle 0)."""
    out: dict = {}
    for lab, d in straight.items():
        d = Path(d)
        fl = R5.run_means(d, rigid)
        rec = {"run_dir": str(d), "health": run_health(d), "means": {k: fl[k] for k in (*R5.QUANTITIES, "tip_flap_m", "tip_edge_m", "tip_axial_m")}, "twist_prod": fl["twist"]["at_rR"],
               "vs_sonata": R5.compare(fl, rigid, base["openfast"]["sonata"], base["openfast_twist"]["sonata"])}
        kp = np.array(D.of_means(OF_RUN)["kp"])
        rec["common"] = common_ours(straight_means[lab], 0.0, kp, rigid, fl["twist"]["at_rR"])
        if t5:
            rec["t5_L27"] = {k: {q: {"t5": t5["runs"][k][q], "fixed": fl[q], "rel_pct": C.pct(fl[q], t5["runs"][k][q])} for q in R5.QUANTITIES} for k in ("n20", "n30") if k in t5["runs"]}
        out[lab] = rec
    return out


def build(runs: dict, means: dict, rigid: dict, cone_deg: float, cross: dict | None, straight: dict | None = None, straight_means: dict | None = None, t5: dict | None = None) -> dict:
    principal = "n20"
    base = R5.build(runs, dict.fromkeys(runs, rigid), principal, None, "n30" if "n30" in runs else None)
    ofm = D.of_means(OF_RUN)
    kp = np.array(ofm["kp"])
    of_c = {"tip_flap": ofm["tip"]["TDxr"], "tip_edge": ofm["tip"]["TDyr"]}
    zq = np.array(ofm["z_qp"])
    ad_eff = {}
    for x in RR:
        z = float(x) * C5.R_ROTOR - C5.R_HUB
        of_c[f"twist_{x}"] = float(np.interp(z, zq, ofm["bd"]["rdzr_deg"]))
        ad_eff[x] = float(np.interp(z, ofm["ad"]["BlSpn"], -(np.array(ofm["ad"]["Theta"]) - np.array(ofm["ad"]["BlTwist"]))))
    for lab, d in runs.items():  # the rigid record carries the mesh of the principal run; every run names its own coupling mesh (fluid.log)
        nodes, elements = F.coupling_mesh((Path(d) / "fluid.log").read_text(errors="replace"))
        base["runs"][lab]["rigid_record"].update({"nodes": nodes, "elements": elements})
    doc: dict = {"base": base, "openfast_common": of_c, "openfast_ad_effective_twist": ad_eff, "runs": {}, "health": {}}
    for lab, d in runs.items():
        tw_prod = base["runs"][lab]["twist"]["at_rR"]
        doc["runs"][lab] = common_ours(means[lab], cone_deg, kp, rigid, tw_prod)
        doc["health"][lab] = run_health(Path(d))
    # verdicts vs S5 and the mesh band
    doc["verdict"] = {}
    for lab, v in doc["runs"].items():
        row = {}
        for q in QS:
            rel = C.pct(abs(v[q]), abs(of_c[q]))
            row[q] = {"ours": v[q], "of": of_c[q], "rel_pct": rel, "verdict": C5.verdict(rel)}
        for x in RR:
            rel = C.pct(abs(v[f"twist_prod_{x}"]), abs(of_c[f"twist_{x}"]))
            row[f"twist_prod_{x}"] = {"ours": v[f"twist_prod_{x}"], "of": of_c[f"twist_{x}"], "rel_pct": rel, "verdict": C5.verdict(rel)}
            relad = C.pct(abs(v[f"twist_prod_{x}"]), abs(ad_eff[x]))
            row[f"twist_prod_{x}_vs_AD_effective"] = {"ours": v[f"twist_prod_{x}"], "of": ad_eff[x], "rel_pct": relad, "verdict": C5.verdict(relad)}
        doc["verdict"][lab] = row
    if "n30" in doc["runs"]:
        doc["mesh_band_common"] = {q: dict(zip(("rel_pct", "status"), C5.mesh_band(doc["runs"]["n20"][q], doc["runs"]["n30"][q]), strict=True)) for q in QS}
        doc["mesh_band_common"].update({f"twist_prod_{x}_deg": doc["runs"]["n20"][f"twist_prod_{x}"] - doc["runs"]["n30"][f"twist_prod_{x}"] for x in RR})
        doc["mesh_band_common"].update({f"twist_prod_{x}": dict(zip(("rel_pct", "status"), C5.mesh_band(doc["runs"]["n20"][f"twist_prod_{x}"], doc["runs"]["n30"][f"twist_prod_{x}"]), strict=True)) for x in RR})
    if straight:
        doc["straight_kg_fix"] = straight_section(base, straight, straight_means or {}, rigid, t5)
    if cross:
        n20 = doc["runs"]["n20"]
        sh = cross["shell"]["cone-4_ours"]
        bd = cross["bd"]
        doc["chain"] = {}
        for q in QS:
            vals = [of_c[q], bd["up4_ad_nl"][q], bd["up4_ours_nl"][q], bd["up4_ours_lin"][q], sh[q], n20[q]]
            sp = C.chain_split(STEPS, vals)
            doc["chain"][q] = {"values": vals, **sp, "load_on_shell": cross["shell"]["cone-4_ad"][q] - sh[q]}
        doc["chain_note"] = "a step = value before - value after along OpenFAST -> BD nl (AeroDyn loads) -> BD nl (our loads) -> BD lin (our loads) -> shell (our loads) -> ours coupled"
    return doc


def markdown(doc: dict) -> str:
    base = doc["base"]
    L = ["# L5 two-way T5f: coned two-way measurement (K_G revolution-mean fix), common definitions", ""]
    L += ["## Health: K_G trigger and stability", "", "| run | last window s | windows | max disp last m | stable to 60 s | growth last/prev 5 s | K_G rebuilds (step: def_ratio) |", "|---|---|---|---|---|---|---|"]
    for lab, h in doc["health"].items():
        L.append(f"| {lab} | {h['last_window_s']:.2f} | {h['n_windows']} | {h['max_disp_last_m']:.3f} | {h['stability']['stable']} | {h['stability']['growth_ratio']:.4f} | "
                 + ", ".join(f"{r['step']}: {r['def_ratio']:.4g}" for r in h["kg_rebuilds"]) + " |")
    L += ["", "## Common definitions (blade frame): tip flap / edge at the reference axis z = 117, twist deg (mesh sense)", "",
          "| quantity | OpenFAST | " + " | ".join(f"{lab} ours | {lab} rel % (S5) " for lab in doc["runs"]) + "|", "|---|---|" + "---|---|" * len(doc["runs"])]
    names = {"tip_flap": "tip flap m", "tip_edge": "tip edge m (|.|)", "twist_0.6": "twist 0.6 R rigid-slab", "twist_0.8": "twist 0.8 R rigid-slab", "twist_0.95": "twist 0.95 R rigid-slab"}
    rows = [(q, names[q]) for q in QS] + [(f"twist_prod_{x}", f"twist {x} R production read") for x in RR] + [(f"twist_prod_{x}_vs_AD_effective", f"twist {x} R production vs AeroDyn effective") for x in RR]
    for q, nm in rows:
        any_run = next(iter(doc["verdict"].values()))[q]
        cells = " | ".join(f"{v[q]['ours']:+.3f} | {v[q]['rel_pct']:+.2f} {v[q]['verdict']}" for v in doc["verdict"].values())
        L.append(f"| {nm} | {any_run['of']:+.3f} | {cells} |")
    if "mesh_band_common" in doc:
        L += ["", "Mesh band N20 vs N30 (S6: 1 %, common definition): " + "; ".join(f"{q} {v['rel_pct']:+.2f} % {v['status']}" for q, v in doc["mesh_band_common"].items() if isinstance(v, dict)),
              "production twist N20 - N30 [deg]: " + ", ".join(f"{x} R {doc['mesh_band_common'][f'twist_prod_{x}_deg']:+.3f}" for x in RR)]
    L += ["", "## Integral means and flexible minus rigid (tools/l5tw_t5_report), T5 definitions", "", base_md(base)]
    if "straight_kg_fix" in doc:
        L += ["", "## T5e: the K_G revolution-mean fix on the STRAIGHT configuration (bem.cone_structure unset), same mesh and reads", ""]
        for lab, r in doc["straight_kg_fix"].items():
            h = r["health"]
            L.append(f"- `{lab}`: coupling mesh {h['coupling_nodes']} nodes / {h['coupling_elements']} elements; last window {h['last_window_s']:.2f} s, stable to 60 s {h['stability']['stable']} "
                     f"(growth last/prev 5 s {h['stability']['growth_ratio']:.4f}), K_G rebuilds " + ", ".join(f"step {k['step']} def_ratio {k['def_ratio']:.4g}" for k in h["kg_rebuilds"]))
            m = r["means"]
            L.append(f"  means: power {m['power_MW']:.4f} MW, thrust {m['thrust_MN']:.4f} MN, torque {m['torque_MNm']:.4f} MN m; tip flap (rotor-frame Y) {m['tip_flap_m']:.3f} m, edge {m['tip_edge_m']:.3f} m; "
                     "twist 0.6/0.8/0.95 R " + "/".join(f"{r['twist_prod'][x]:+.3f}" for x in RR) + " deg; common read flap " + f"{r['common']['tip_flap']:.3f}, edge {r['common']['tip_edge']:.3f} m")
            v = r["vs_sonata"]["flex_vs_of_flex"]
            L.append("  vs OpenFAST SONATA: " + ", ".join(f"{q} {v[q]['rel_pct']:+.2f} % {v[q]['verdict']}" for q in v))
            for ref, row in (r.get("t5_L27") or {}).items():
                L.append(f"  fixed minus T5 {ref} (L27, K_G from the start-up transient, same straight configuration): " + ", ".join(f"{q} {v['rel_pct']:+.3f} %" for q, v in row.items()))
    if "chain" in doc:
        L += ["", "## Updated L29 chain on the coned end point (N20): OpenFAST - ours", "", "| quantity | gap | " + " | ".join(STEPS) + " | load on the shell |", "|---|---|" + "---|" * (len(STEPS) + 1)]
        for q in QS:
            c = doc["chain"][q]
            L.append(f"| {names[q]} | {c['total']:+.3f} | " + " | ".join(f"{c[k]:+.3f} ({100 * c[k] / c['total']:+.0f} %)" if c["total"] else f"{c[k]:+.3f}" for k in STEPS) + f" | {c['load_on_shell']:+.3f} |")
        L += ["", doc["chain_note"]]
    return "\n".join(L) + "\n"


def base_md(base: dict) -> str:
    return R5.markdown(base)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--run", action="append", default=[], metavar="LABEL=DIR")
    ap.add_argument("--means", action="append", default=[], metavar="LABEL=NPZ")
    ap.add_argument("--rigid", type=Path, required=True)
    ap.add_argument("--cross", type=Path, default=None)
    ap.add_argument("--straight-run", action="append", default=[], metavar="LABEL=DIR", help="K_G-fixed STRAIGHT run (T5e), health + means + before/after of the fix")
    ap.add_argument("--straight-means", action="append", default=[], metavar="LABEL=NPZ")
    ap.add_argument("--t5-report", type=Path, default=None, help="logs/l5_twoway/t5/report.json (L27 means of the straight runs)")
    ap.add_argument("--cone-deg", type=float, default=-4.0)
    a = ap.parse_args(argv)
    runs = dict(x.split("=", 1) for x in a.run)
    means = {k: Path(v) for k, v in (x.split("=", 1) for x in a.means)}
    rigid = json.loads(a.rigid.read_text())
    cross = json.loads(a.cross.read_text()) if a.cross else None
    straight = dict(x.split("=", 1) for x in a.straight_run)
    smeans = {k: Path(v) for k, v in (x.split("=", 1) for x in a.straight_means)}
    t5 = json.loads(a.t5_report.read_text()) if a.t5_report else None
    doc = build(runs, means, rigid, a.cone_deg, cross, straight, smeans, t5)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.with_suffix(".json").write_text(json.dumps(doc, indent=1))
    md = markdown(doc)
    a.out.with_suffix(".md").write_text(md)
    print(md)
    return 0


if __name__ == "__main__":
    sys.exit(main())
