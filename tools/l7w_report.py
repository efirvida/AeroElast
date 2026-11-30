"""T80 / S54: assemble the decomposition of the S-7 torsion ratio from the outputs of ``tools/l7w_decompose.py`` (i, ii), ``tools/l7w_ccx.py`` (iii), ``tools/l7w_bd.py`` (iv).

Pure numpy / json (no aeroelast import).  Every ratio is the S-7 metric: the mean over the rings of 0.2-0.85 z_tip of theta_x / theta_ref66, theta_ref66 the test's BeamDyn-deck
K66 reference.  Differences of these means are exactly additive (telescoping), so the pp of each step add to the S-7 gap with no cross term.  The band table splits the same gap
by the z-band in which the twist accumulates (exact: theta(z_i) is the sum of the band increments below it).

    python tools/l7w_report.py <N_dir> [<out.md>]        # N_dir = logs/l3v2/p7w80/N20
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

BANDS = [(0.0, 0.1), (0.1, 0.2), (0.2, 0.4), (0.4, 0.6), (0.6, 0.85), (0.85, 1.0)]
BAND = (0.2, 0.85)


def ratio_mean(th, ref, mask):
    ok = mask & np.isfinite(th) & (np.abs(ref) > 0)
    return float(np.mean(th[ok] / ref[ok]))


def band_contrib(zr, th, zeval, lo, hi):
    """Increment of the profile ``th`` (rings ``zr``, linear interpolation, zero at z = 0) over [lo, hi] [m] seen from the heights ``zeval`` (clipped): the part of theta(z_i) accumulated in that band."""
    ok = np.isfinite(th)
    zz = np.concatenate([[0.0], zr[ok]])
    tt = np.concatenate([[0.0], th[ok]])
    f = lambda x: np.interp(x, zz, tt)  # noqa: E731
    return f(np.clip(zeval, lo, hi)) - f(lo)


def main():
    nd = Path(sys.argv[1])
    out_md = Path(sys.argv[2]) if len(sys.argv) > 2 else nd / f"report_{nd.name}.md"
    N = nd.name
    D = np.load(nd / f"decompose_{N}.npz")
    DJ = json.loads((nd / f"decompose_{N}.json").read_text())
    z = D["z"]
    zt = float(z.max())
    mask = (z >= BAND[0] * zt) & (z <= BAND[1] * zt)
    ref = D["th_ref66"]
    series = {"ref66": ref, "reflc": D["th_reflc"], "gj": D["th_gj"], "s7": D["th_s7"]}
    # S-1 estimator (box fit at the bay stations) interpolated to the rings
    zst, tbox = D["z_st"], D["th_box_st"]
    series["box"] = np.interp(z, np.concatenate([[0.0], zst]), np.concatenate([[0.0], tbox]))
    cc = None
    if (nd / f"ccx_{N}.npz").exists():
        C = np.load(nd / f"ccx_{N}.npz")
        assert np.allclose(C["z"], z), "ccx rings differ from the decomposition rings"
        series["ccx"] = C["th_ccx"]
        series["shell_ccx_run"] = C["th_shell"]
        cc = json.loads((nd / f"ccx_{N}.json").read_text())
    bd = None
    if (nd / f"bd_{N}.json").exists():
        bd = json.loads((nd / f"bd_{N}.json").read_text())
        for vn, v in bd["variants"].items():
            assert np.allclose(v["z_ring"], z), "BD rings differ from the decomposition rings"
            series[f"bd_{vn}"] = np.asarray(v["theta_about_tangent_deg"])
    if bd and "oneD" in bd:
        for k, v in bd["oneD"].items():
            if isinstance(v, dict):
                series[f"oneD_{k}"] = np.asarray(v["theta_about_tangent_deg"])
    R = {k: ratio_mean(v, ref, mask) for k, v in series.items()}
    L = []
    P = L.append
    P(f"# T80 / S54 decomposition, {N} (job ids in jobs.txt)\n")
    P(f"mesh: `{DJ['mesh']}`\n")
    P(f"snapshot: `{DJ['aeroelast_file']}`; decompose job {DJ['jobid']}; band {BAND[0]}-{BAND[1]} z_tip of {zt:.3f} m = {int(mask.sum())} rings; tip-ring normal {np.round(D['normal'], 6).tolist()}\n")
    P("## 1. Ratios, mean over the S-7 band of theta_x / theta_ref66 (theta_ref66 = deck raw K66, as the test reads it)\n")
    P("| x | ratio | pp vs 1 |\n|---|---|---|")
    for k, v in R.items():
        P(f"| {k} | {v:.6f} | {100 * (v - 1):+.2f} |")
    P("")
    P("`s7` = the test's reading (reproduces 1.176426 at N20); `reflc` = deck 1/(K^-1)[5,5] as S-1 reads it; `gj` = M int (n.t) dz / GJ_shell, GJ_shell the S-1 extraction of THIS mesh; `box` = the S-1 estimator's own "
      "cumulative rotation (box fit at the 49 bay stations, interpolated to the rings); `ccx` = CalculiX S8R through the S-7 reading; `bd_*` = BeamDyn on the deck / SONATA 6x6 (rotation about the ring tangent).\n")
    r = DJ["ratios"]
    P("## 2. S-1 -> S-7 chain (pp, band means; steps telescope exactly)\n")
    local_signed = 100 * r["s1_signed_mean_rel_lc"]
    conv = 100 * (r["s1_mean_gjlc_over_gjshell"] - 1)
    local66 = 100 * (r["s1_mean_gj66_over_gjshell"] - 1)
    steps = [
        ("S-1 GJ error as the test prints it (mean |rel|, 0.2-0.85 of the last bay centre, 31 bay centres, vs 1/(K^-1)[5,5])", 100 * r["s1_mean_abs_rel_lc"], "tools/run_s1_sectional via tests/support/v2_sectional, this job"),
        ("  signed mean (sign: shell softer than the deck)", local_signed, "same extraction"),
        ("  stiffness deficit -> compliance excess, mean(GJ_lc/GJ_shell) - 1 (local, S-1 stations)", conv, "same"),
        ("  reference the S-7 uses: raw K66 instead of 1/(K^-1)[5,5], mean(GJ_66/GJ_shell) - 1 (local, S-1 stations)", local66, "same"),
    ]
    for t, v, s in steps:
        P(f"- {t}: {v:+.2f} pp ({s})")
    P("")
    P("| step | term | pp | source |\n|---|---|---|---|")
    a = 100 * (R["reflc"] - 1)
    b = 100 * (R["gj"] - R["reflc"])
    c = 100 * (R["s7"] - R["gj"])
    P(f"| T1 | reference definition: S-7 reads raw K66, S-1 reads 1/(K^-1)[5,5] (twist ratio theta_reflc/theta_ref66) | {a:+.2f} | deck 6x6, `load_beamdyn_load_case` (NOT among the terms named in S54) |")
    P(f"| T2 | S-1 GJ deficit, integrated from the root with the S-7 weighting (theta_gj/theta_reflc) | {b:+.2f} | S-1 extraction of this mesh, same integrator as the S-7 reference |")
    P(f"| T3 | S-7 shell reading minus the integral of its own S-1 GJ (theta_s7/theta_gj) | {c:+.2f} | ring estimator (skin weights, production rings) vs S-1 (box fit, bay stations) |")
    P(f"| | total = S-7 gap | {100 * (R['s7'] - 1):+.2f} | test reading |")
    P("")
    P(f"(ii) ratio theta_s7 / theta_GJshell as the test would read it: mean of ring ratios {r['s7_over_gj']:.6f}; difference of the band means {100 * (R['s7'] - R['gj']):+.2f} pp.\n")
    P("T3 split: estimator vs rate integral\n")
    P(f"- S-7 ring estimator vs S-1 box-fit cumulative rotation (theta_s7 - theta_box): {100 * (R['s7'] - R['box']):+.2f} pp; theta_box vs integral of the S-1 rate (theta_box - theta_gj): {100 * (R['box'] - R['gj']):+.2f} pp.")
    P(f"- at the 32 S-1 stations of the band (own z): box/s7 {r['box_over_s7_stations']:.4f}, box/gj {r['box_over_gj_stations']:.4f}, box/ref66 {r['box_over_ref66_stations']:.4f}.\n")

    # ---- band table
    P("## 3. Where the twist accumulates: contribution of each z-band to the band-mean ratio (pp relative to ref66; exact additive)\n")
    cols = [k for k in ("reflc", "gj", "s7", "box", "ccx", "bd_deck", "bd_son_full", "bd_son_diag", "bd_son_noSC", "bd_noadh_full") if k in series]
    head = "| z/z_tip band | " + " | ".join(f"{k}-ref66" for k in cols) + " | deg ref66 | deg s7 | deg gj | s7/ref66 | s7/gj | gj/reflc |"
    P(head)
    P("|" + "---|" * (len(cols) + 7))
    sums = dict.fromkeys(cols, 0.0)
    for lo, hi in BANDS:
        lo_m, hi_m = lo * zt, hi * zt
        base = band_contrib(z, ref, z, lo_m, hi_m)
        row = []
        for k in cols:
            d = band_contrib(z, series[k], z, lo_m, hi_m) - base
            ok = mask & np.isfinite(d) & (np.abs(ref) > 0)
            v = 100 * float(np.mean(d[ok] / ref[ok]))
            sums[k] += v
            row.append(f"{v:+.2f}")
        inc = {k: float(band_contrib(z, series[k], np.array([hi_m]), lo_m, hi_m)[0]) for k in ("ref66", "s7", "gj", "reflc")}
        P(f"| {lo:.2f}-{hi:.2f} | " + " | ".join(row) + f" | {inc['ref66']:.5f} | {inc['s7']:.5f} | {inc['gj']:.5f} | {inc['s7'] / inc['ref66']:.3f} | {inc['s7'] / inc['gj']:.3f} | {inc['gj'] / inc['reflc']:.3f} |")
    P("| sum | " + " | ".join(f"{sums[k]:+.2f}" for k in cols) + " | | | | | | |")
    P("")
    # ---- weighting diagnostics
    P("## 4. The weighting of the S-7 metric\n")
    P("| z/z_tip | theta_ref66 [deg] | s7/ref66 | gj/ref66 | s7/gj | (theta_s7 - theta_s7(0.2)) / (theta_ref66 - theta_ref66(0.2)) |\n|---|---|---|---|---|---|")
    f_ref = lambda x, s: float(np.interp(x * zt, np.concatenate([[0.0], z]), np.concatenate([[0.0], np.where(np.isfinite(s), s, 0.0)])))  # noqa: E731
    for x in (0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85):
        tr, ts, tg = f_ref(x, ref), f_ref(x, series["s7"]), f_ref(x, series["gj"])
        loc = (ts - f_ref(0.2, series["s7"])) / (tr - f_ref(0.2, ref)) if x > 0.2 else float("nan")
        P(f"| {x:.2f} | {tr:.5f} | {ts / tr:.3f} | {tg / tr:.3f} | {ts / tg:.3f} | {loc:.3f} |")
    zs_sorted = np.sort(z[mask])
    P("")
    P(f"ring spacing in the band: {np.diff(zs_sorted).mean():.2f} m (rings are uniform in z, so the S-7 mean weights every z equally, while theta_ref66 grows {f_ref(0.85, ref) / max(f_ref(0.2, ref), 1e-12):.0f}-fold across the band).\n")
    # twist-weighted and end-point ratios, plus the ratio with the root band (0-0.2) removed
    sel = mask
    for k in ("s7", "gj", "reflc"):
        P(f"- {k}: sum(theta)/sum(theta_ref66) over the band {np.nansum(series[k][sel]) / np.nansum(ref[sel]):.4f}; value at 0.85 z_tip / ref66 {f_ref(0.85, series[k]) / f_ref(0.85, ref):.4f}")
    k0 = {}
    for k in ("s7", "gj", "reflc"):
        base = {"ref": np.interp(z, np.concatenate([[0.0], z]), np.concatenate([[0.0], ref]))}
        t0r = f_ref(0.2, ref)
        t0k = f_ref(0.2, series[k])
        ok = mask & (z > 0.2 * zt + 1e-9)
        k0[k] = float(np.mean(((series[k][ok] - t0k) / (ref[ok] - t0r))))
    P(f"- mean over rings of (theta_x(z) - theta_x(0.2)) / (theta_ref66(z) - theta_ref66(0.2)) (root band removed): s7 {k0['s7']:.4f}, gj {k0['gj']:.4f}, reflc {k0['reflc']:.4f}\n")

    # ---- iii
    if cc:
        P("## 5. (iii) CalculiX S8R, same mesh / layup / clamp / nodal force vector\n")
        P(f"job {cc['jobid']}, `{cc['ccx_bin']}`, nodes without displacement {cc['ccx_missing_nodes']}, max |u_shell - u_ccx| / max |u_shell| = {cc['rel_diff_max_disp']:.3e}\n")
        P("| band | shell/beam | ccx/beam | shell/ccx |\n|---|---|---|---|")
        for k, v in cc["ratios"].items():
            P(f"| {k} ({v['rings']} rings) | {v['shell/beam']:.6f} | {v['ccx/beam']:.6f} | {v['shell/ccx']:.6f} |")
        P("")
        P(f"tip-node mean displacement under 1000 N.m (m): shell x(edge) {cc['tip_shell']['x_edge_m']:+.4e} y(flap) {cc['tip_shell']['y_flap_m']:+.4e}; ccx x {cc['tip_ccx']['x_edge_m']:+.4e} y {cc['tip_ccx']['y_flap_m']:+.4e}\n")
    # ---- iv
    if bd:
        P("## 6. (iv) BeamDyn under the same torque (omega 0, +-M central difference), rotation about the shell ring tangent\n")
        P(f"job {bd['jobid']}; harness `tools/l7n_bd.py` (order {bd['disc']['order_elem']}, refine {bd['disc']['refine']}); tip moment vector in the BD frame {np.round(bd['m_vec_bd'], 3).tolist()} N.m\n")
        P("| model | band-mean theta/theta_ref66 | pp | shell(S-7)/model | tip edge [m] | tip flap [m] | twist at the last ring [deg] |\n|---|---|---|---|---|---|---|")
        tipS = DJ["tip"]
        P(f"| shell (S-7 reading) | {R['s7']:.4f} | {100 * (R['s7'] - 1):+.2f} | 1 | {tipS['x_edge_m']:+.3e} | {tipS['y_flap_m']:+.3e} | {series['s7'][np.isfinite(series['s7'])][-1]:+.5f} |")
        for vn, v in bd["variants"].items():
            kk = f"bd_{vn}"
            sr = ratio_mean(series["s7"], series[kk], mask)
            P(f"| BD {vn} | {R[kk]:.4f} | {100 * (R[kk] - 1):+.2f} | {sr:.4f} | {v['tip_qp_edge_m']:+.3e} | {v['tip_qp_flap_m']:+.3e} | {v['theta_about_tangent_deg'][-1]:+.5f} |")
        P(f"| deck K66 integral (ref66) | 1 | 0 | {R['s7']:.4f} | - | - | {ref[-1]:+.5f} |")
        P("")
        if "oneD" in bd:
            P("1-D integrals M int (n.t) dz / GJ on the 26 deck stations (the S-7 reference construction), 6x6 from the deck / SONATA (own adhesive) / SONATA yaml as written (no adhesive):\n")
            P("| 6x6 | GJ = K66: ratio, shell/this | GJ = 1/(K^-1)[5,5]: ratio, shell/this |\n|---|---|---|")
            for nm in ("deck", "sonata", "noadh"):
                a66, alc = R[f"oneD_{nm}_K66"], R[f"oneD_{nm}_lc"]
                P(f"| {nm} | {a66:.4f}, {R['s7'] / a66:.4f} | {alc:.4f}, {R['s7'] / alc:.4f} |")
            P("")
            zd = np.asarray(bd["oneD"]["z_deck_stations"])
            gsh = np.interp(zd, D["z_eg"], D["gj_shell"]) / 1e9
            P("| z [m] | z/z_tip | GJ shell (S-1) | deck lc | SONATA lc | noadh lc | shell/deck | SONATA/deck | noadh/deck |\n|---|---|---|---|---|---|---|---|---|")
            for i, zv in enumerate(zd):
                gd, gs, gn = bd["oneD"]["deck_lc"]["gj_gnm2"][i], bd["oneD"]["sonata_lc"]["gj_gnm2"][i], bd["oneD"]["noadh_lc"]["gj_gnm2"][i]
                P(f"| {zv:.1f} | {zv / zt:.3f} | {gsh[i]:.3f} | {gd:.3f} | {gs:.3f} | {gn:.3f} | {gsh[i] / gd:.3f} | {gs / gd:.3f} | {gn / gd:.3f} |")
            P("")
        P("BD with the full 6x6 vs the deck's own pure-torque compliance (bd_deck - reflc): "
          f"{100 * (R['bd_deck'] - R['reflc']):+.2f} pp; SONATA full 6x6 vs deck in BD: {100 * (R['bd_son_full'] - R['bd_deck']):+.2f} pp.\n")
    out_md.write_text("\n".join(L) + "\n")
    summ = {"ratios": R, "terms_pp": {"T1_reference": a, "T2_S1_GJ_integrated": b, "T3_S7_minus_GJ_integral": c, "gap": 100 * (R["s7"] - 1)}, "band": list(BAND)}
    (out_md.with_suffix(".json")).write_text(json.dumps(summ, indent=1) + "\n")
    print("\n".join(L))
    print("written", out_md)


if __name__ == "__main__":
    main()
