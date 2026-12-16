"""L5 two-way T56 follow-up F: F1-F4 of ``logs/l5_twoway/t56/README.md`` assembled from the jsons of ``tools/l5tw_t56_kg.py`` / ``tools/l5tw_t56_cf.py`` and the reads of ``tools/l5tw_t56_reads.py``.

Login-sized.  Writes ``table_followup.md`` / ``table_followup.json`` next to ``--out``; a missing input is reported as absent.  Every reading is a function of ``tools/l5tw_t56_core.py``.

    scripts/aeroenv.sh python tools/l5tw_t56_ftable.py --out logs/l5_twoway/t56/table_followup.md
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t56_core as C  # noqa: E402
import l5tw_t56_table as T  # noqa: E402

T56 = REPO / "logs/l5_twoway/t56"


def f4_block(reads: dict, lam_ours: float, lam_ccx: float) -> dict:
    """F.4: the measured K -> K + K_G amplification of TE_rot (ours ``n20ok`` -> ``n20og``, ccx P -> R), the single-mode prediction of their ratio and the K_G-scale scan fields ``kg_n20_s<s>``."""
    te = lambda n: T.te_pair(reads, n)[0]  # noqa: E731
    ours_amp, ccx_amp = te("n20og") / te("n20ok"), te("ccx_n20_R") / te("ccx_n20_P")
    pred = C.amp_ratio(lam_ours, lam_ccx)
    scan = {n[len("kg_n20_s") :]: {"te_rot": te(n), "te_rot2": T.te_pair(reads, n)[1], "amp_vs_K_only": te(n) / te("n20ok")} for n in sorted((n for n in reads if n.startswith("kg_n20_s")), key=lambda n: float(n[len("kg_n20_s") :]))}
    sstar = C.s_star(lam_ours, lam_ccx)
    near = min(scan, key=lambda k: abs(float(k) - sstar)) if scan else None
    reading = C.scan_reading(scan[near]["te_rot"], te("ccx_n20_R")) if near and abs(float(near) - sstar) < 5e-4 else None
    eq = C.equivalent_scale([float(k) for k in scan], [v["te_rot"] for v in scan.values()], te("ccx_n20_R")) if len(scan) > 1 else None
    nearest = min(scan, key=lambda k: abs(scan[k]["te_rot"] - te("ccx_n20_R"))) if scan else None
    return {"nearest_scan_to_ccx": None if nearest is None else {"s": float(nearest), "te_rot": scan[nearest]["te_rot"], "rel_diff": C.rel_change(scan[nearest]["te_rot"], te("ccx_n20_R"))},
            "measured": {"ours_amp": ours_amp, "ccx_amp": ccx_amp, "ratio": ccx_amp / ours_amp, "te_rot_ours_K": te("n20ok"), "te_rot_ours_KKG": te("n20og"), "te_rot_ccx_P": te("ccx_n20_P"), "te_rot_ccx_R": te("ccx_n20_R")},
            "lambda_ours": lam_ours, "lambda_ccx": lam_ccx, "predicted_ratio": pred, "follows": C.f4_follows(pred), "s_star": sstar, "scan": scan, "scan_reading": reading, "equivalent_scale_to_ccx": eq}


def load(p: Path):
    return json.loads(p.read_text()) if p.exists() else None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=T56 / "table_followup.md")
    a = ap.parse_args(argv)
    reads = T.load_reads()
    kg1, kgf = load(T56 / "kg" / "kg_n20_run1.json"), load(T56 / "kg" / "kg_n20.json")
    cf = load(T56 / "cf" / "cf_n20.json")
    doc: dict = {}
    out = ["# L5 T56 follow-up F: pre-stress, linear buckling, TL tangent, amplification (tools/l5tw_t56_ftable.py)", ""]
    f1 = (kgf or kg1 or {}).get("F1")
    if f1:
        doc["F1"] = f1
        out += [f"## F1 pre-stress, z {f1['window_m']} m: **{f1['verdict']}** ({f1['n_elements']} elements, {f1['n_compressive']} with a negative principal resultant in either code)", ""]
        rows = [[k, f"{f1['all'][k]['peak']:.0f}", f"{f1['all'][k]['max_d']:.4f}", f"{f1['all'][k]['p99_d']:.4f}", f"{f1['all'][k]['median_signed_diff']:+.2f}", f"{f1['compressive'][k]['max_d']:.4f}",
                 " / ".join(f"{r} {f1['by_region'][r][k]['max_d']:.3f}" for r in ('te', 'cap', 'le', 'web'))] for k in ("N_ss", "N_cc", "N_sc")]
        out += T.md(rows, ["component", "peak [N/m]", "max d", "p99 d", "median ours - ccx [N/m]", "max d (compressive)", "max d by region"])
        out += ["max d per 2.5 m bin: " + "; ".join(f"{b} {' '.join(f'{v[k]['max_d']:.3f}' for k in ('N_ss', 'N_cc', 'N_sc'))}" for b, v in f1["by_z_bin"].items()), "",
                "worst element per component: " + "; ".join(f"{k} d {v['d']:.3f} z {v['z']:.1f} {v['region']} ours {v['ours']:.0f} ccx {v['ccx']:.0f}" for k, v in f1["worst_element"].items()), "",
                "section force / centrifugal pull (cut estimator) ours: " + " ".join(f"z{z} {v['cut']['ratio']:.3f}" for z, v in f1["closure"]["ours"].items()) + "; ccx: " + " ".join(f"z{z} {v['cut']['ratio']:.3f}" for z, v in f1["closure"]["ccx"].items()), ""]
        if "local" in f1:
            rows = [[k, v["n"], *[f"{v[c]['ours_median']:.0f} / {v[c]['ccx_median']:.0f}" for c in ("N_ss", "N_cc", "N_sc")]] for k, v in f1["local"].items()]
            out += ["Medians ours / ccx [N/m] per region and 2.5 m bin:", ""] + T.md(rows, ["region z-bin", "n", "N_ss", "N_cc", "N_sc"])
    if kg1:
        doc["F2"] = kg1["F2"]
        out += ["## F2 linear buckling, whole blade, N20 (lambda = omega_cr^2 / omega_rated^2 of `(A + lambda K_G) phi = 0`)", ""]
        for name in ("A_K", "A_K_plus_KSP"):
            rows = [[i + 1, f"{m['lambda']:.4f}", f"{m['z_of_largest_node']:.1f}", f"{m['z_energy_mean']:.1f}", f"{m['z_range_90pct_energy'][0]:.1f}-{m['z_range_90pct_energy'][1]:.1f}",
                     " ".join(f"{k} {v:.2f}" for k, v in m["energy_share_by_region"].items() if v > 0.01)] for i, m in enumerate(kg1["F2"][name]["modes"])]
            out += [f"A = {name}:", ""] + T.md(rows, ["mode", "lambda", "z largest node", "z mean", "z 90 % energy", "energy by region"])
        out += [f"class: {json.dumps(kg1['F2_class'])}", "", "ccx (T40, same deck): 1.059 (z 112.24, te-edge share 0.49), 1.167 (z 113.0), 1.194 (z 112.5), 1.337 (z 95.34), 1.363 (z 113.8), 1.393 (z 113.5), 1.495, 1.498", ""]
    if cf:
        doc["F3"] = cf
        out += ["## F3 TL ramp of the centrifugal state", "", f"ramp: {cf.get('march')}", ""]
        out += T.md([[s["mu"], s["from_mu"], s["converged"], s["iterations"], f"{s['rel_history'][-1]:.1e}"] for s in cf["steps"]], ["mu", "from", "converged", "its", "final |R|/(mu|f|)"])
        mus, nus = [], []
        for mu, e in cf.get("eig", {}).items():
            m0 = e["modes"][0]
            mus.append(float(mu))
            nus.append(m0["nu"])
            out += [f"mu {mu}: nu {[round(m['nu'], 5) for m in e['modes']]}; lowest mode z largest {m0['z_of_largest_node']:.1f}, z90 {m0['z_range_90pct_energy']}, regions {({k: round(v, 2) for k, v in m0['energy_share_by_region'].items() if v > 0.01})}", ""]
        if len(mus) >= 2:
            doc["F3_trend"] = C.nu_trend(mus, nus)
            out += [f"nu_min trend: {json.dumps(doc['F3_trend'])}", ""]
        if cf.get("failing_step"):
            fs = cf["failing_step"]
            out += [f"failing step mu {fs['mu']} from {fs['from_mu']}: converged {fs['converged']}, {fs['iterations']} its, rel history {[round(h, 4) for h in fs['rel_history']]}", ""]
            for tag, v in fs["localisation"].items():
                out += [f"residual at {tag}: node {v['node']} z {v['z']:.2f} m, share of |R|^2 within +-1 m {v['share_within']:.2f}, translational DOF share {v['translational_dof_share']:.2f}, region shares "
                        f"{({k: round(x, 2) for k, x in v['region_energy_share'].items() if x > 0.01})}, z90 {v['z_range_90pct']}", ""]
    for tag, fn in (("F3b tip zone z >= 105 m", "cf_n20_restricted_105_1e+09.json"), ("F3c z 90-100 m (the z 95 TE panel)", "cf_n20_restricted_90_100.json")):
        r = load(T56 / "cf" / fn)
        if r:
            doc[tag] = r
            out += [f"## {tag}: lowest nu of the tangent restricted to the zone ({r['dofs']} DOFs)", ""]
            out += T.md([[mu, " ".join(f"{m['nu']:.4e}" for m in e["modes"][:4]), " ".join(f"{m['z_of_largest_node']:.1f}" for m in e["modes"][:4]),
                          " ".join(f"{k} {v:.2f}" for k, v in e["modes"][0]["energy_share_by_region"].items() if v > 0.01)] for mu, e in r["eig"].items()], ["mu", "4 lowest nu", "z of largest node", "regions of the lowest mode"])
            out += [f"trend (fixed rule): {json.dumps(r['trend'])}", ""]
    if all(n in reads for n in ("n20ok", "n20og", "ccx_n20_P", "ccx_n20_R")) and kg1:
        lam_o = kg1["F4"]["lambda_ours_strip_zone_A_K"]
        f4 = f4_block(reads, lam_o, kg1["F4"]["lambda_ccx_strip_zone"])
        doc["F4"] = f4
        m = f4["measured"]
        out += ["## F4 amplification", "", f"TE_rot [deg]: ours K {m['te_rot_ours_K']:+.4f} -> K + K_G {m['te_rot_ours_KKG']:+.4f} (x{m['ours_amp']:.2f}); ccx P {m['te_rot_ccx_P']:+.4f} -> R {m['te_rot_ccx_R']:+.4f} (x{m['ccx_amp']:.2f}); measured ratio ccx / ours {m['ratio']:.2f}",
                f"single-mode prediction (1 - 1/{f4['lambda_ours']:.4f}) / (1 - 1/{f4['lambda_ccx']:.4f}) = {f4['predicted_ratio']:.2f}: follows {f4['follows']} (window {C.F4_WINDOW})", "",
                f"K_G scale scan on our K + s K_G (s* = {f4['s_star']:.4f}):", ""]
        out += T.md([[s, f"{v['te_rot']:+.4f}", f"{v['te_rot2']:+.4f}", f"{v['amp_vs_K_only']:.2f}"] for s, v in f4["scan"].items()], ["s", "TE_rot", "TE_rot2", "x K-only"])
        out += [f"direct reading at s*: {f4['scan_reading']}; K_G scale at which our TE_rot equals the ccx R value (interpolated inside the scan): {f4['equivalent_scale_to_ccx']}; scanned point nearest to it: {f4['nearest_scan_to_ccx']}", ""]
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text("\n".join(out) + "\n")
    a.out.with_suffix(".json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    print(f"written {a.out} ({len(out)} lines)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
