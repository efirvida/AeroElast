"""T76 / S52: per-variant table and verdict of the web / web-cap-junction / TE-adhesive isolating variants (shell vs solid, window z 71-81 of the true yaml loft, s = 1).

Inputs (``logs/l3v2/p7t76/``): ``shell_<tag>_N<N>.json`` (``tools/l7t_shellcomp.py``, N = 15 / 20 / 30; tags ``base`` and ``W1e3``) and ``res/<tag>.json`` (``tools/l7t_loft.py analyze``).  Definitions are those of L120 / L125
(``tools/l7q_report.py``, ``tools/l7s_report.py``: D_F, D_E from the compliance blocks / the six unit solid loads, levers z_s - 76 = about 10, 14, 24, 34, 41 m at the shell load rings, the solid at the SAME load points,
D = a + b * lever by least squares, GJ_eff = (z_rb - z_ra) / (theta_M(rb) - theta_M(ra))).

Criterion of S52 (written in the spec before running; neither the criterion nor its thresholds are changed here):
  a candidate is NAMED the cause if in its variant both |b_shell - b_solid| and the lever-0 offset |a_shell - a_solid| (of D_F) fall to <= 1/4 of their baseline values, with shell vs solid GJ within 2 % in that variant;
  a variant whose residual stays within 3/4 .. 4/3 of the baseline rules the candidate OUT; anything between is PARTIAL (with its fraction).
Disambiguation declared (``config.md``) before the numbers were read: evaluated for each of the 12 combinations shell N (15, 20, 30) x shell read (mean, skinw) x solid read (area, oml) on D_F, ratio = variant gap / baseline gap of the SAME
combination (baseline: same shell N / read, same solid mesh configuration: W -> ``base`` (tmax 0.03), W2 -> ``base_t20`` (tmax 0.02, the level lattice W2 needs), A -> ``base``); per combination NAMED iff both ratios <= 1/4, RULED OUT iff both ratios in [3/4, 4/3],
otherwise PARTIAL.  Variant verdict: "named" iff all 12 combinations are named AND the GJ premise holds (shell ``mean`` read vs solid area / oml, N15 / N20 / N30, |dev| <= 0.02), "named but premise fails" if all 12 are named and the premise fails,
"ruled out" iff all 12 are ruled out, otherwise "partial" with the counts and the ratio ranges.  A candidate with two variants (A: x 0.01, x 100) is named if one variant names it, ruled out iff both rule it out.  D_E is secondary (outside the verdict).
The rated tip-twist effect of the residual uses ``tools/l7t_twist.py`` (BEM flap / edge distribution of the L121 N20 base run, wall-flow and min-norm).

    scripts/aeroenv.sh python tools/l7t_report.py [<dir>]     (default logs/l3v2/p7t76)
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7s_report as S  # noqa: E402
import l7t_twist as TW  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
RP = S.RP
NS, SHELL_READS, SOLID_READS = S.NS, S.SHELL_READS, S.SOLID_READS
GJ_BAND = 0.02
L125 = REPO / "logs/l3v2/p7s75"
L120 = REPO / "logs/l3v2/p7q73"
# name, shell tag, solid result, baseline shell tag, baseline solid result (relative to the p7t76 dir unless absolute)
VARIANTS = (
    ("W (webs x 1e-3, both models)", "W1e3", "res/W1e3.json", "base", "res/base.json"),
    ("W2 (solid web to the cap mid-surface, tmax 0.02)", "base", "res/W2_t20.json", "base", "res/base_t20.json"),
    ("A x 0.01 (solid TE adhesive)", "base", "res/A0p01.json", "base", "res/base.json"),
    ("A x 100 (solid TE adhesive)", "base", "res/A100.json", "base", "res/base.json"),
)
ALT = (  # alternative solid pairs of the same verdicts (convergence of the verdict): name, shell tag, solid, baseline shell, baseline solid
    ("W, solid tmax 0.015", "W1e3", "res/W1e3_t15.json", "base", L125 / "res/s1_tmax15.json"),
    ("W, solid length 20 m (z 66-86)", "W1e3", "res/W1e3_l20.json", "base", L120 / "res/len_66_86.json"),
    ("W2, solid tmax 0.01 (baseline tmax 0.02)", "base", "res/W2_t10.json", "base", "res/base_t20.json"),
    ("W2, solid length 20 m (baseline length 20 m, tmax 0.02)", "base", "res/W2_t20_l20.json", "base", "res/base_t20_l20.json"),
)


def P_(d, p):
    p = Path(p)
    return p if p.is_absolute() else d / p


def fits(d, shell_tag, solid_path):
    """dict[(N, shell_read, 'shell')] and dict[(N, shell_read, solid_read)] -> fits (b, a of D_F and D_E, GJ)."""
    out = {}
    so = S.load(P_(d, solid_path))
    for N in NS:
        sh = S.load(d / f"shell_{shell_tag}_N{N}.json")
        for kind in SHELL_READS:
            sf = S.shell_fit(sh, kind)
            out[(N, kind, "shell")] = sf
            for rd in SOLID_READS:
                out[(N, kind, rd)] = S.solid_fit(so, sf["zs"], sf["ys"], rd)
    return out


def gaps(c, N, kind, rd, q="F"):
    sh, so = c[(N, kind, "shell")], c[(N, kind, rd)]
    return abs(sh["b" + q] - so["b" + q]), abs(sh["a" + q] - so["a" + q])


def gj_dev(c):
    return [c[(N, "mean", "shell")]["GJ"] / c[(N, "mean", rd)]["GJ"] - 1.0 for N in NS for rd in SOLID_READS]


def classify(rb, ra):
    if rb <= 0.25 and ra <= 0.25:
        return "named"
    if 0.75 <= rb <= 4.0 / 3.0 and 0.75 <= ra <= 4.0 / 3.0:
        return "ruled out"
    return "partial"


def verdict(cv, cb):
    """(rows, counts, premise ok, max |GJ dev|, text) of variant fits ``cv`` against baseline fits ``cb``."""
    rows = []
    for N, kind, rd in itertools.product(NS, SHELL_READS, SOLID_READS):
        bv, av = gaps(cv, N, kind, rd)
        bb, ab = gaps(cb, N, kind, rd)
        rb, ra = bv / bb, av / ab
        rows.append((N, kind, rd, bv, av, bb, ab, rb, ra, classify(rb, ra)))
    cnt = {k: sum(1 for r in rows if r[-1] == k) for k in ("named", "ruled out", "partial")}
    dev = gj_dev(cv)
    prem = max(abs(x) for x in dev) <= GJ_BAND
    if cnt["named"] == len(rows):
        txt = "named" if prem else "named but GJ premise fails"
    elif cnt["ruled out"] == len(rows):
        txt = "ruled out"
    else:
        txt = "partial"
    return rows, cnt, prem, max(abs(x) for x in dev), txt


def gj_conj(sh):
    """Work-conjugate shell GJ_eff of the window: (zbar_rb - zbar_ra) / (theta_M(rb) - theta_M(ra)) averaged over the five load stations (the ``conj`` block)."""
    tz, zb = sh["stations_target_z"], np.array(sh["stations_zbar"])
    return float(np.mean((zb[tz.index(S.RB)] - zb[tz.index(S.RA)]) * RP.shell_D(sh, "conj", S.RA, S.RB)[:, 3]))


def rng(v, f="{:+.5f}"):
    return "[" + f.format(min(v)) + ", " + f.format(max(v)) + "]"


def regression(d, lines):
    P = lines.append
    P("## regression point: baseline shell / solid of this run against L125 s = 1 (bitwise L120)")
    worst = 0.0
    ok = True
    for N in NS:
        a, b = S.load(L125 / f"shell_s1_N{N}.json"), S.load(d / f"shell_base_N{N}.json")
        md, eq = 0.0, True
        for k in ("conj", "mean", "mean_skinw", "axis"):
            x, y = np.array(a["states"]["K0"][k], float), np.array(b["states"]["K0"][k], float)
            eq &= bool(np.array_equal(x, y, equal_nan=True))
            md = max(md, float(np.nanmax(np.abs(x - y)) / np.nanmax(np.abs(x))))
        P(f"  shell N{N}: blocks conj / mean / mean_skinw / axis bit-identical {eq}, max relative difference {md:.3e}")
        ok &= eq
        worst = max(worst, md)
    for lab, fa, fb in (("solid base (tmax 0.03)", L125 / "res/s1_base.json", d / "res/base.json"),):
        a, b = S.load(fa), S.load(fb)
        md, eq = 0.0, True
        for k, pl in a["planes"].items():
            for rd in ("area", "oml"):
                for cse, v in pl["theta"][rd].items():
                    w = b["planes"][k]["theta"][rd][cse]
                    eq &= (v == w)
                    md = max(md, abs(v - w) / max(abs(v), 1e-300))
        P(f"  {lab}: plane rotations (6 cases x 3 planes x 2 reads) bit-identical {eq}, max relative difference {md:.3e}")
        ok &= eq
        worst = max(worst, md)
    P(f"  => regression {'BITWISE EQUAL' if ok else 'NOT bitwise equal (worst relative difference %.3e)' % worst}")
    return ok


def main():
    d = Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / "logs/l3v2/p7t76"
    lines = []
    P = lines.append
    summary = {"variants": {}}
    P("# T76 / S52 report: window z 71-81, D = a + b * lever over the five load rings (levers about 10, 14, 24, 34, 41 m); D_F, D_E in m; b in 1/m; N = shell chord division, reads: shell mean / skinw, solid area / oml")
    reg = regression(d, lines)
    summary["regression_bitwise"] = bool(reg)
    base = fits(d, "base", "res/base.json")
    base_t20 = fits(d, "base", "res/base_t20.json")
    P("\n## baselines (D_F; ranges over N x shell read x solid read)")
    for lab, c in (("base (tmax 0.03)", base), ("base_t20 (tmax 0.02)", base_t20)):
        sh = [c[(N, k, "shell")] for N in NS for k in SHELL_READS]
        so = [c[(N, k, rd)] for N in NS for k in SHELL_READS for rd in SOLID_READS]
        gg = [gaps(c, N, k, rd) for N in NS for k in SHELL_READS for rd in SOLID_READS]
        P(f"  {lab}: shell b_F {rng([x['bF'] for x in sh])} a_F {rng([x['aF'] for x in sh], '{:+.4f}')} | solid b_F {rng([x['bF'] for x in so])} a_F {rng([x['aF'] for x in so], '{:+.4f}')} | "
          f"|db| {rng([g[0] for g in gg], '{:.5f}')} offset {rng([g[1] for g in gg], '{:.4f}')} | GJ shell/solid - 1 {rng(gj_dev(c), '{:+.4f}')}")
    store = [("baseline (tmax 0.03)", base, None), ("baseline_t20 (tmax 0.02)", base_t20, None)]
    for name, st, sp, bst, bsp in VARIANTS:
        if not P_(d, sp).exists() or not all((d / f"shell_{st}_N{N}.json").exists() for N in NS):
            P(f"\n## {name}: MISSING inputs ({sp})")
            continue
        cv, cb = fits(d, st, sp), fits(d, bst, bsp)
        rows, cnt, prem, gmax, txt = verdict(cv, cb)
        store.append((name, cv, txt))
        P(f"\n## {name}")
        for N in NS:
            for kind in SHELL_READS:
                sf = cv[(N, kind, "shell")]
                P(f"  shell N{N} {kind:10s}: D_F b {sf['bF']:+.5f} a {sf['aF']:+.4f} | D_E b {sf['bE']:+.5f} a {sf['aE']:+.4f} | GJ_eff {sf['GJ']:.4e}")
        for rd in SOLID_READS:
            for N in NS:
                so = cv[(N, "mean", rd)]
                P(f"  solid {rd:4s} (N{N} load points): D_F b {so['bF']:+.5f} a {so['aF']:+.4f} | D_E b {so['bE']:+.5f} a {so['aE']:+.4f} | GJ_eff {so['GJ']:.4e}")
        P("  per combination:  |db_F| variant (baseline, ratio) | lever-0 offset |da_F| variant (baseline, ratio) | class | GJ shell/solid - 1 (variant, baseline) | D_E |db| |da| variant -> baseline")
        for N, kind, rd, bv, av, bb, ab, rb, ra, cl in rows:
            eb, ea = gaps(cv, N, kind, rd, "E")
            eb0, ea0 = gaps(cb, N, kind, rd, "E")
            gv = cv[(N, kind, "shell")]["GJ"] / cv[(N, kind, rd)]["GJ"] - 1
            gb0 = cb[(N, kind, "shell")]["GJ"] / cb[(N, kind, rd)]["GJ"] - 1
            P(f"   N{N} {kind:10s} {rd:4s}: {bv:.5f} ({bb:.5f}, x{rb:.2f}) | {av:.4f} ({ab:.4f}, x{ra:.2f}) | {cl:9s} | {gv:+.4f} ({gb0:+.4f}) | {eb:.5f} {ea:.4f} -> {eb0:.5f} {ea0:.4f}")
        ratios_b, ratios_a = [r[7] for r in rows], [r[8] for r in rows]
        sh = [cv[(N, k, "shell")] for N in NS for k in SHELL_READS]
        so = [cv[(N, k, rd)] for N in NS for k in SHELL_READS for rd in SOLID_READS]
        n20 = {"shell": cv[(20, "mean", "shell")], "area": cv[(20, "mean", "area")], "oml": cv[(20, "mean", "oml")]}
        P(f"  RANGES: shell b_F {rng([x['bF'] for x in sh])} a_F {rng([x['aF'] for x in sh], '{:+.4f}')} b_E {rng([x['bE'] for x in sh])} a_E {rng([x['aE'] for x in sh], '{:+.4f}')} | "
          f"solid b_F {rng([x['bF'] for x in so])} a_F {rng([x['aF'] for x in so], '{:+.4f}')} b_E {rng([x['bE'] for x in so])} a_E {rng([x['aE'] for x in so], '{:+.4f}')}")
        P(f"  RATIO to baseline: |db| {rng(ratios_b, '{:.2f}')} offset {rng(ratios_a, '{:.2f}')}; classes named {cnt['named']} / ruled out {cnt['ruled out']} / partial {cnt['partial']} of {len(rows)}; "
          f"GJ premise max |dev| {gmax:.4f} ({'<=' if prem else '>'} {GJ_BAND})  => VERDICT: {txt}")
        wc = [gj_conj(S.load(d / f'shell_{st}_N{N}.json')) for N in NS]
        P(f"  GJ_eff: shell mean read N15/N20/N30 {[round(cv[(N, 'mean', 'shell')]['GJ'] / 1e7, 4) for N in NS]} e7, shell work-conjugate {[round(x / 1e7, 4) for x in wc]} e7, solid area / oml {round(n20['area']['GJ'] / 1e7, 4)} / {round(n20['oml']['GJ'] / 1e7, 4)} e7")
        # twist effect of the variant's residual
        tw = {}
        for real in TW.REAL:
            vals = []
            for N, kind, rd in itertools.product(NS, SHELL_READS, SOLID_READS):
                a, b = cv[(N, kind, "shell")], cv[(N, kind, rd)]
                e = TW.window_effect(real, (a["aF"] - b["aF"], a["bF"] - b["bF"]), (a["aE"] - b["aE"], a["bE"] - b["bE"]), a["GJ"])
                vals.append(e)
            tw[real] = {"flap_deg": [v["flap_deg"] for v in vals], "edge_deg": [v["edge_deg"] for v in vals], "total_deg": [v["total_deg"] for v in vals]}
            a, b = cv[(20, "mean", "shell")], cv[(20, "mean", "area")]
            e20 = TW.window_effect(real, (a["aF"] - b["aF"], a["bF"] - b["bF"]), (a["aE"] - b["aE"], a["bE"] - b["bE"]), a["GJ"])
            tw[real]["N20_mean_area"] = e20
        summary["variants"][name] = {"verdict": txt, "counts": cnt, "premise_ok": bool(prem), "gj_max_abs_dev": gmax, "ratio_db": [min(ratios_b), max(ratios_b)], "ratio_offset": [min(ratios_a), max(ratios_a)], "twist": tw}
        for real in TW.REAL:
            t = tw[real]
            e20 = t["N20_mean_area"]
            P(f"  TWIST EFFECT of this variant's residual (shell - solid), rated {real}, window z 71-81 only, outboard flap {e20['F_flap_outboard_N']:.0f} N / edge {e20['F_edge_outboard_N']:.0f} N (of which z 81-86: {e20['F_flap_81_86_N']:.0f} N): "
              f"total {rng(t['total_deg'], '{:+.4f}')} deg over the 12 combinations (flap {rng(t['flap_deg'], '{:+.4f}')}, edge {rng(t['edge_deg'], '{:+.4f}')}); N20 mean / area {e20['total_deg']:+.4f} deg = "
              f"{100 * e20['total_deg'] / TW.tip_twist_mesh_deg(real):+.2f} % of the tip twist {TW.tip_twist_mesh_deg(real):+.3f} deg (mesh sense)")
    # compact markdown table (ranges over shell N x shell read x solid read)
    P("\n## compact table (D_F fits over levers 10-41 m; ranges over shell N15/20/30 x shell read (mean, skinw) x solid read (area, oml); GJ in e7 N m^2)")
    P("| variant | shell b_F | shell a_F | solid b_F | solid a_F | \\|b_sh - b_so\\| | lever-0 offset \\|a_sh - a_so\\| | GJ shell (mean read) | GJ solid area / oml | GJ sh/so - 1 | shell b_E / a_E | solid b_E / a_E | verdict |")
    P("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for name, c, txt in store:
        sh = [c[(N, k, "shell")] for N in NS for k in SHELL_READS]
        so = [c[(N, k, rd)] for N in NS for k in SHELL_READS for rd in SOLID_READS]
        gg = [gaps(c, N, k, rd) for N in NS for k in SHELL_READS for rd in SOLID_READS]
        gs = [x["GJ"] for x in sh]
        ga, go = c[(20, "mean", "area")]["GJ"], c[(20, "mean", "oml")]["GJ"]
        P(f"| {name} | {rng([x['bF'] for x in sh], '{:+.5f}')} | {rng([x['aF'] for x in sh], '{:+.4f}')} | {rng([x['bF'] for x in so], '{:+.5f}')} | {rng([x['aF'] for x in so], '{:+.4f}')} | {rng([g[0] for g in gg], '{:.5f}')} | {rng([g[1] for g in gg], '{:.4f}')} | "
          f"{min(gs) / 1e7:.3f}-{max(gs) / 1e7:.3f} | {ga / 1e7:.3f} / {go / 1e7:.3f} | {rng(gj_dev(c), '{:+.3f}')} | {rng([x['bE'] for x in sh], '{:+.4f}')} / {rng([x['aE'] for x in sh], '{:+.3f}')} | {rng([x['bE'] for x in so], '{:+.4f}')} / {rng([x['aE'] for x in so], '{:+.3f}')} | {txt or ''} |")
    # candidate verdicts
    P("\n## candidate verdicts (S52 criterion, unchanged)")
    for k, v in summary["variants"].items():
        P(f"  {k}: {v['verdict']} (named {v['counts']['named']} / ruled out {v['counts']['ruled out']} / partial {v['counts']['partial']} of 12; |db| ratio {v['ratio_db'][0]:.2f}-{v['ratio_db'][1]:.2f}, offset ratio {v['ratio_offset'][0]:.2f}-{v['ratio_offset'][1]:.2f}; GJ premise max |dev| {v['gj_max_abs_dev']:.4f})")
    # alternative solids of the verdict
    P("\n## verdict with the convergence solids (same rules; baseline in brackets)")
    for name, st, sp, bst, bsp in ALT:
        if not P_(d, sp).exists():
            P(f"  {name}: MISSING ({sp})")
            continue
        cv, cb = fits(d, st, sp), fits(d, bst, bsp)
        rows, cnt, prem, gmax, txt = verdict(cv, cb)
        P(f"  {name}: ratio |db| {rng([r[7] for r in rows], '{:.2f}')} offset {rng([r[8] for r in rows], '{:.2f}')}; named {cnt['named']} / ruled out {cnt['ruled out']} / partial {cnt['partial']}; GJ max |dev| {gmax:.4f} -> {txt}")
        summary.setdefault("alt", {})[name] = {"verdict": txt, "counts": cnt, "gj_max_abs_dev": gmax}
    # solid convergence of the variants (N20 stations, mean shell read)
    P("\n## solid convergence checks at the N20 load points (D_F db / da, GJ relative change; area | oml)")
    sh20 = S.shell_fit(S.load(d / "shell_base_N20.json"), "mean")
    pairs = (("W2: tmax 0.02 -> 0.01", "res/W2_t20.json", "res/W2_t10.json"), ("W2: length 38 -> 20 m (tmax 0.02)", "res/W2_t20.json", "res/W2_t20_l20.json"),
             ("baseline: length 38 -> 20 m (tmax 0.02)", "res/base_t20.json", "res/base_t20_l20.json"), ("baseline: length 38 -> 20 m (tmax 0.03, L120)", "res/base.json", L120 / "res/len_66_86.json"),
             ("baseline: tmax 0.03 -> 0.02", "res/base.json", "res/base_t20.json"),
             ("W: tmax 0.03 -> 0.015", "res/W1e3.json", "res/W1e3_t15.json"), ("W: length 38 -> 20 m", "res/W1e3.json", "res/W1e3_l20.json"))
    for lab, fa, fb in pairs:
        if not (P_(d, fa).exists() and P_(d, fb).exists()):
            P(f"  {lab}: MISSING")
            continue
        out = []
        for rd in SOLID_READS:
            a, b = (S.solid_fit(S.load(P_(d, f)), sh20["zs"], sh20["ys"], rd) for f in (fa, fb))
            out.append(f"{rd}: db {b['bF'] - a['bF']:+.5f} da {b['aF'] - a['aF']:+.4f} GJ {b['GJ'] / a['GJ'] - 1:+.4f}")
        P(f"  {lab}: " + " | ".join(out))
    # baseline residual twist effect (the real residual) with the per-MN figure
    P("\n## rated tip-twist effect of the BASELINE residual (shell - solid, window z 71-81 only, loads outboard of z 81; mesh sense, tip twist from L121 N20)")
    for real in TW.REAL:
        vals = []
        for N, kind, rd in itertools.product(NS, SHELL_READS, SOLID_READS):
            a, b = base[(N, kind, "shell")], base[(N, kind, rd)]
            vals.append(TW.window_effect(real, (a["aF"] - b["aF"], a["bF"] - b["bF"]), (a["aE"] - b["aE"], a["bE"] - b["bE"]), a["GJ"]))
            vals[-1].update(N=N, kind=kind, rd=rd, dDF_lever0=a["aF"] - b["aF"], dDF_lever41=(a["aF"] - b["aF"]) + (a["bF"] - b["bF"]) * 41.0)
        tot = [v["total_deg"] for v in vals]
        fl = [v["flap_deg"] for v in vals]
        ed = [v["edge_deg"] for v in vals]
        ref = TW.tip_twist_mesh_deg(real)
        v20 = [v for v in vals if v["N"] == 20 and v["kind"] == "mean" and v["rd"] == "area"][0]
        P(f"  {real}: tip twist {ref:+.3f} deg; outboard of z 81: flap {vals[0]['F_flap_outboard_N']:.0f} N, edge {vals[0]['F_edge_outboard_N']:.0f} N; window residual effect total {rng(tot, '{:+.4f}')} deg "
          f"(flap {rng(fl, '{:+.4f}')}, edge {rng(ed, '{:+.4f}')}) = {rng([100 * t / ref for t in tot], '{:+.2f}')} % of the tip twist; N20 mean / area: {v20['total_deg']:+.4f} deg (flap {v20['flap_deg']:+.4f}, edge {v20['edge_deg']:+.4f}); "
          f"constant-offset reading of L125 (0.04 m): {TW.per_mn(0.04, 8.4e7):.3f} deg/MN x {vals[0]['F_flap_outboard_N'] / 1e6:.3f} MN = {TW.per_mn(0.04, 8.4e7) * vals[0]['F_flap_outboard_N'] / 1e6:.4f} deg")
        summary.setdefault("baseline_twist", {})[real] = {"total_deg": [min(tot), max(tot)], "flap_deg": [min(fl), max(fl)], "edge_deg": [min(ed), max(ed)], "N20_mean_area_total_deg": v20["total_deg"], "tip_twist_mesh_deg": ref,
                                                          "pct_of_tip": [min(100 * t / ref for t in tot), max(100 * t / ref for t in tot)], "dDF_lever0": [min(v["dDF_lever0"] for v in vals), max(v["dDF_lever0"] for v in vals)],
                                                          "dDF_lever41": [min(v["dDF_lever41"] for v in vals), max(v["dDF_lever41"] for v in vals)]}
    out = d / "report_s52.txt"
    out.write_text("\n".join(lines) + "\n")
    (d / "summary_s52.json").write_text(json.dumps(summary, indent=1) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
