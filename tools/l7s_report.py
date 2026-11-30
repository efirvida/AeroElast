"""T75 / S51: per-scale table and verdict of the thickness-scaling isolating variant (shell vs solid, window z 71-81 of the true yaml loft).

Inputs (``logs/l3v2/p7s75/``): ``shell_<tag>_N<N>.json`` (``tools/l7s_shellcomp.py``, N = 15 / 20 / 30) and ``res/<tag>_<variant>.json`` (``tools/l7s_loft.py analyze``), tag in s1, s0p5, s0p25 (all laminates,
s = 1, 0.5, 0.25) and C0p25 (spar-cap laminates only, s = 0.25).  Definitions are those of L120 (``tools/l7q_report.py``): D_F, D_E from the compliance blocks / the six unit solid loads, lever = z_s - 76 at the
shell load rings (levers about 10, 14, 24, 34, 41 m), the solid evaluated at the SAME load points (z_s, y0(z_s)) of each shell mesh; D = a + b * lever by least squares over the five stations; GJ_eff =
(z_rb - z_ra) / (theta_M(rb) - theta_M(ra)) (shell: mean over the five load stations, ring z; solid: nominal planes 71 / 81), the quantity of L120 ("shell 8.40e7 (N15) / 8.39e7 (N20), solid 8.54e7 / 8.43e7").

Criterion of S51 (written in the spec before running; neither the criterion nor the 1/4 threshold is changed here):
  "thick-laminate kinematics" iff  |b_shell - b_solid|  and  the lever-0 offset |a_shell - a_solid| (both of D_F)  each fall MONOTONICALLY with s (s = 1 > 0.5 > 0.25 strictly) and at s = 0.25 are <= 1/4 of
  their s = 1 values; otherwise it is not thickness and stays open with the measured trend.
Disambiguation declared here, before the S51 numbers were read (the spec names no mesh / read): the criterion is evaluated for each of the 12 combinations shell N (15, 20, 30) x shell read (mean = equal
weights, skinw = skin wall-length weights) x solid read (area, oml), on D_F, with the solid base run of each s.  VERDICT = "named" iff every one of the 12 combinations satisfies it, "not named" iff none does,
otherwise "mixed" (reported with the count; treated as not satisfying the criterion).  The same evaluation with the through-thickness-convergence solid runs (half tmax) shows whether the verdict depends on the
solid's through-thickness resolution.  Variant C is judged with the same 1/4 threshold against the s = 1 values.  D_E is reported (and tested the same way) as secondary information, outside the verdict.
Premise: GJ_eff of shell and solid within 1.8 % at every s (L120 value), else the constant-A premise failed.

    scripts/aeroenv.sh python tools/l7s_report.py [<dir>]     (default logs/l3v2/p7s75)
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7q_report as RP  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
RA, RB, MID = 71.0, 81.0, 76.0
NS = (15, 20, 30)
SHELL_READS = ("mean", "mean_skinw")
SOLID_READS = ("area", "oml")
SCALES = (("s1", 1.0), ("s0p5", 0.5), ("s0p25", 0.25))
GJ_BAND = 0.018


def load(p):
    return json.load(open(p))


def fit(lev, y):
    p = np.polyfit(lev, y, 1)
    return float(p[0]), float(p[1])


def shell_fit(sh, kind):
    rows = RP.shell_D(sh, kind, RA, RB)
    lev = rows[:, 0] - MID
    bF, aF = fit(lev, rows[:, 1])
    bE, aE = fit(lev, rows[:, 2])
    tz = sh["stations_target_z"]
    zb = np.array(sh["stations_zbar"])
    gj = float(np.mean((zb[tz.index(RB)] - zb[tz.index(RA)]) * rows[:, 3]))
    return {"lev": lev, "zs": rows[:, 0], "ys": rows[:, 4], "DF": rows[:, 1], "DE": rows[:, 2], "bF": bF, "aF": aF, "bE": bE, "aE": aE, "GJ": gj}


def solid_fit(res, zs, ys, read):
    S = RP.solid_D(res, RA, RB, zs, ys, read=read)
    lev = zs - MID
    bF, aF = fit(lev, S[:, 0])
    bE, aE = fit(lev, S[:, 1])
    return {"DF": S[:, 0], "DE": S[:, 1], "bF": bF, "aF": aF, "bE": bE, "aE": aE, "GJ": float((RB - RA) * S[0, 2])}


def collect(d, tag, base, conv):
    """dict[(N, shell_read, solid_variant_name, solid_read)] -> fits."""
    out = {}
    shells = {N: load(d / f"shell_{tag}_N{N}.json") for N in NS}
    sol = {"base": load(d / "res" / f"{base}.json")}
    if conv and (d / "res" / f"{conv}.json").exists():
        sol["conv"] = load(d / "res" / f"{conv}.json")
    for N, sh in shells.items():
        for kind in SHELL_READS:
            sf = shell_fit(sh, kind)
            out[(N, kind, "shell")] = sf
            for vn, res in sol.items():
                for rd in SOLID_READS:
                    out[(N, kind, vn, rd)] = solid_fit(res, sf["zs"], sf["ys"], rd)
    return out


def gap(c, N, kind, vn, rd, q):
    sh, so = c[(N, kind, "shell")], c[(N, kind, vn, rd)]
    return abs(sh["b" + q] - so["b" + q]), abs(sh["a" + q] - so["a" + q])


def main():
    d = Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / "logs/l3v2/p7s75"
    lines = []
    P = lines.append
    data = {}
    for tag, _s in SCALES:
        base = f"{tag}_base"
        conv = {"s1": "s1_tmax15", "s0p5": "s0p5_tmax75", "s0p25": "s0p25_tmax375"}[tag]
        data[tag] = collect(d, tag, base, conv)
    if all((d / f"shell_C0p25_N{N}.json").exists() for N in NS) and (d / "res" / "C0p25_base.json").exists():
        data["C0p25"] = collect(d, "C0p25", "C0p25_base", "C0p25_tmax375")
    P("# T75 / S51 report: window z 71-81, D = a + b * lever over the five load rings (levers about 10, 14, 24, 34, 41 m); D_F, D_E in m; b in 1/m")
    summary = {"tags": {}}
    for tag, c in data.items():
        P(f"\n## {tag}")
        for N in NS:
            for kind in SHELL_READS:
                sf = c[(N, kind, "shell")]
                P(f"shell N{N} {kind:10s}: D_F b {sf['bF']:+.5f} a {sf['aF']:+.4f} | D_E b {sf['bE']:+.5f} a {sf['aE']:+.4f} | GJ_eff {sf['GJ']:.4e}  levers {np.round(sf['lev'], 1).tolist()}")
        for vn in ("base", "conv"):
            for rd in SOLID_READS:
                for N in NS:
                    if (N, "mean", vn, rd) not in c:
                        continue
                    so = c[(N, "mean", vn, rd)]
                    P(f"solid {vn:4s} {rd:4s} (at the N{N} load points): D_F b {so['bF']:+.5f} a {so['aF']:+.4f} | D_E b {so['bE']:+.5f} a {so['aE']:+.4f} | GJ_eff {so['GJ']:.4e}")
        # shell - solid
        P("shell - solid (base):  |db_F|  |da_F| (lever-0 offset)  | |db_E| |da_E| | GJ shell/solid - 1 | D_F(shell - solid) at levers 10 / 41 m")
        for N in NS:
            for kind in SHELL_READS:
                for rd in SOLID_READS:
                    sh, so = c[(N, kind, "shell")], c[(N, kind, "base", rd)]
                    gb, ga = gap(c, N, kind, "base", rd, "F")
                    eb, ea = gap(c, N, kind, "base", rd, "E")
                    dd = sh["DF"] - so["DF"]
                    P(f"  N{N} {kind:10s} {rd:4s}: {gb:.5f} {ga:.4f} (signed {sh['aF'] - so['aF']:+.4f}) | {eb:.5f} {ea:.4f} | {sh['GJ'] / so['GJ'] - 1:+.4f} | {dd[0]:+.4f} / {dd[-1]:+.4f}")
        if "conv" in {k[2] for k in c if len(k) == 4}:
            P("solid through-thickness convergence (base vs half tmax): |db_F| |da_F| per solid read at N20 stations")
            for rd in SOLID_READS:
                b, cv = c[(20, "mean", "base", rd)], c[(20, "mean", "conv", rd)]
                P(f"  {rd}: {abs(b['bF'] - cv['bF']):.5f} {abs(b['aF'] - cv['aF']):.4f} | D_E {abs(b['bE'] - cv['bE']):.5f} {abs(b['aE'] - cv['aE']):.4f} | GJ {cv['GJ'] / b['GJ'] - 1:+.5f}")
    # premise
    P("\n## premise: GJ_eff shell vs solid (all N, shell reads mean/skinw excluded: the 'mean' read of the L120 value; solid area / oml)")
    for tag, c in data.items():
        dev = []
        for N in NS:
            for rd in SOLID_READS:
                dev.append(c[(N, "mean", "shell")]["GJ"] / c[(N, "mean", "base", rd)]["GJ"] - 1.0)
        P(f"  {tag}: GJ shell-solid deviations (N x solid read) {np.round(dev, 4).tolist()} max |dev| {max(abs(x) for x in dev):.4f} ({'<=' if round(max(abs(x) for x in dev), 3) <= GJ_BAND else '>'} {GJ_BAND} at the 0.1 pp resolution of the L120 figure); "
          f"GJ_eff shell N20 {c[(20, 'mean', 'shell')]['GJ']:.4e}, solid area {c[(20, 'mean', 'base', 'area')]['GJ']:.4e}, oml {c[(20, 'mean', 'base', 'oml')]['GJ']:.4e}")
        summary["tags"].setdefault(tag, {})["gj_max_abs_dev"] = float(max(abs(x) for x in dev))
    # verdict
    def evaluate(vn, q):
        rows = []
        for N, kind, rd in itertools.product(NS, SHELL_READS, SOLID_READS):
            vb = {}
            va = {}
            for tag, _ in SCALES:
                key = (N, kind, vn, rd)
                if key not in data[tag]:
                    break
                vb[tag], va[tag] = gap(data[tag], N, kind, vn, rd, q)
            else:
                ok_b = vb["s1"] > vb["s0p5"] > vb["s0p25"] and vb["s0p25"] <= 0.25 * vb["s1"]
                ok_a = va["s1"] > va["s0p5"] > va["s0p25"] and va["s0p25"] <= 0.25 * va["s1"]
                rows.append((N, kind, rd, vb, va, ok_b, ok_a))
        return rows

    P("\n## S51 criterion (evaluated on D_F; both |db| and |da| must fall monotonically and reach <= 1/4 of the s = 1 value at s = 0.25)")
    verdicts = {}
    for vn in ("base", "conv"):
        for q in ("F", "E"):
            rows = evaluate(vn, q)
            if not rows:
                continue
            P(f"\n-- solid {vn}, D_{q}{'  (secondary, outside the verdict)' if q == 'E' else ''}")
            for N, kind, rd, vb, va, okb, oka in rows:
                P(f"  N{N} {kind:10s} {rd:4s}: |db| s1 {vb['s1']:.5f} s.5 {vb['s0p5']:.5f} s.25 {vb['s0p25']:.5f} (ratio {vb['s0p25'] / vb['s1']:.2f}) {'ok' if okb else 'NO'} | "
                  f"|da| s1 {va['s1']:.4f} s.5 {va['s0p5']:.4f} s.25 {va['s0p25']:.4f} (ratio {va['s0p25'] / va['s1']:.2f}) {'ok' if oka else 'NO'}")
            n_ok = sum(1 for r in rows if r[5] and r[6])
            n_b = sum(1 for r in rows if r[5])
            n_a = sum(1 for r in rows if r[6])
            v = "named" if n_ok == len(rows) else "not named" if n_ok == 0 else "mixed"
            P(f"  => combinations satisfying both: {n_ok}/{len(rows)} (|db| alone {n_b}, |da| alone {n_a}) -> {v}")
            verdicts[f"{vn}_D{q}"] = {"n_ok": n_ok, "n": len(rows), "n_b": n_b, "n_a": n_a, "verdict": v}
    summary["verdict"] = verdicts
    if "C0p25" in data:
        c = data["C0p25"]
        P("\n## variant C (spar-cap laminates only, s = 0.25) against the s = 1 values (D_F)")
        for N, kind, rd in itertools.product(NS, SHELL_READS, SOLID_READS):
            b1, a1 = gap(data["s1"], N, kind, "base", rd, "F")
            bc, ac = gap(c, N, kind, "base", rd, "F")
            b25, a25 = gap(data["s0p25"], N, kind, "base", rd, "F")
            P(f"  N{N} {kind:10s} {rd:4s}: |db| s1 {b1:.5f} -> C {bc:.5f} (ratio {bc / b1:.2f}; all-laminates s.25 {b25:.5f}) | |da| {a1:.4f} -> {ac:.4f} (ratio {ac / a1:.2f}; s.25 {a25:.4f})")
        n = sum(1 for N, kind, rd in itertools.product(NS, SHELL_READS, SOLID_READS)
                if gap(c, N, kind, "base", rd, "F")[0] <= 0.25 * gap(data["s1"], N, kind, "base", rd, "F")[0] and gap(c, N, kind, "base", rd, "F")[1] <= 0.25 * gap(data["s1"], N, kind, "base", rd, "F")[1])
        P(f"  => combinations with both |db| and |da| <= 1/4 of the s = 1 values: {n}/12")
        summary["variantC_n_quarter"] = n
    # in-plane check of the solid at s = 0.25 (length 20 m)
    ip = [(d / "res" / "s0p25_l20.json"), (d / "res" / "s0p25_l20_h018.json")]
    if all(p.exists() for p in ip):
        sh = shell_fit(load(d / "shell_s0p25_N20.json"), "mean")
        P("\n## solid in-plane convergence at s = 0.25 (length 20 m: z 66-86; hchord 0.036 vs 0.018), at the N20 load points")
        for rd in SOLID_READS:
            a, b = (solid_fit(load(p), sh["zs"], sh["ys"], rd) for p in ip)
            P(f"  {rd}: D_F b {a['bF']:+.5f} -> {b['bF']:+.5f} (d {b['bF'] - a['bF']:+.5f}), a {a['aF']:+.4f} -> {b['aF']:+.4f} (d {b['aF'] - a['aF']:+.4f}) | D_E b {a['bE']:+.5f} -> {b['bE']:+.5f}, a {a['aE']:+.4f} -> {b['aE']:+.4f} | GJ {b['GJ'] / a['GJ'] - 1:+.4f}")
    # compact per-scale table (ranges over the shell N15 / N20 / N30 x two reads and the two solid reads, solid base run)
    P("\n## compact table per scale: ranges [min, max] over shell N (15, 20, 30) x shell read (mean, skinw) x solid read (area, oml); D_F / D_E fits over the levers 10-41 m")
    for tag, c in data.items():
        sh = [c[(N, k, "shell")] for N in NS for k in SHELL_READS]
        so = [c[(N, "mean", "base", rd)] for N in NS for rd in SOLID_READS]
        rng = lambda v, f="{:+.5f}": "[" + f.format(min(v)) + ", " + f.format(max(v)) + "]"  # noqa: E731
        gb = [gap(c, N, k, "base", rd, "F") for N in NS for k in SHELL_READS for rd in SOLID_READS]
        gc = []
        for N in NS:
            s_ = load(d / f"shell_{tag}_N{N}.json")
            tz, zb = s_["stations_target_z"], np.array(s_["stations_zbar"])
            gc.append(float(np.mean((zb[tz.index(RB)] - zb[tz.index(RA)]) * RP.shell_D(s_, "conj", RA, RB)[:, 3])))
        P(f"{tag:6s} shell b_F {rng([x['bF'] for x in sh])} a_F {rng([x['aF'] for x in sh], '{:+.4f}')} | b_E {rng([x['bE'] for x in sh])} a_E {rng([x['aE'] for x in sh], '{:+.4f}')} | GJ(mean read) {rng([x['GJ'] for x in sh], '{:.3e}')} GJ(work-conjugate, N15/20/30) {rng(gc, '{:.3e}')}")
        P(f"{'':6s} solid b_F {rng([x['bF'] for x in so])} a_F {rng([x['aF'] for x in so], '{:+.4f}')} | b_E {rng([x['bE'] for x in so])} a_E {rng([x['aE'] for x in so], '{:+.4f}')} | GJ {rng([x['GJ'] for x in so], '{:.3e}')}")
        P(f"{'':6s} |b_shell - b_solid| {rng([g[0] for g in gb], '{:.5f}')} lever-0 offset |a_shell - a_solid| {rng([g[1] for g in gb], '{:.4f}')}")
    # length sensitivity of the solid (window planes 71 / 76 / 81 with the clamped end at 62 and the load end at 90 versus 66 and 86): s = 1 (L120 runs, identical to s1_base) and s = 0.25
    lp = REPO / "logs/l3v2/p7q73/res/len_66_86.json"
    if lp.exists() and (d / "res" / "s0p25_l20.json").exists():
        sh = shell_fit(load(d / "shell_s0p25_N20.json"), "mean")
        P("\n## solid length sensitivity (z 62-90 against z 66-86), D_F at the N20 load points: s = 1 (L120 len_66_86 vs this run's s1_base) and s = 0.25 (s0p25_base vs s0p25_l20)")
        for lab, f38, f20 in (("s1", d / "res" / "s1_base.json", lp), ("s0p25", d / "res" / "s0p25_base.json", d / "res" / "s0p25_l20.json")):
            for rd in SOLID_READS:
                a, b = solid_fit(load(f38), sh["zs"], sh["ys"], rd), solid_fit(load(f20), sh["zs"], sh["ys"], rd)
                P(f"  {lab} {rd}: b {a['bF']:+.5f} (38 m) -> {b['bF']:+.5f} (20 m) d {b['bF'] - a['bF']:+.5f}; a {a['aF']:+.4f} -> {b['aF']:+.4f} d {b['aF'] - a['aF']:+.4f}; GJ {b['GJ'] / a['GJ'] - 1:+.4f}")
    out = d / "report_s51.txt"
    out.write_text("\n".join(lines) + "\n")
    (d / "summary_s51.json").write_text(json.dumps(summary, indent=1) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
