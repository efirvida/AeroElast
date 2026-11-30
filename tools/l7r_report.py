"""L3 v2 closure S50 (T74): convergence of the production one-way rated global scalars over gmsh chord-scaled N15/N20/N30.

    scripts/aeroenv.sh python -I tools/l7r_report.py logs/l3v2/p7r74 > logs/l3v2/p7r74/report.txt     (reads N<N>/s50_N<N>_<variant>.json)

Criterion declared BEFORE the measurements (S50, AGENTS rule 9), relative to the quantity L5 reports, the deformed-vs-rigid
delta d = X_deformed / X_rigid - 1 of torque, power, thrust (power = torque x omega, so it moves with torque):

  C1  |d(N30) - d(N20)| <= 5 % of |d(N30)|   (5 % is the repository's own accuracy band for a converged quantity: S-4 rejects
                                              a frequency at 5 %, and T71 judged the profile against 5 %);
  C2  |d(N30) - d(N20)| <= 1/4 of the min-norm minus wall-flow spread of d at N30 (the model-form uncertainty L5 already declares,
                                              S45, ~1 pp): a mesh change above that would not be separable from the declared one;
  C3  the sequence N15 -> N20 -> N30 is monotone, so the change N20 -> N30 can be read as a trend and not as scatter.

Verdict "N20 converged" needs C1 and C2 for the quantity, in both realisations, both variants; Richardson (d = d_inf + C h^p,
h = 1/N, p solved from the three meshes) is reported only when C3 holds and p exists in [0.1, 8].
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

NS = (15, 20, 30)
SC = ("torque", "power", "thrust")


def load(root, N, v):
    p = Path(root) / f"N{N}" / f"s50_N{N}_{v}.json"
    return json.loads(p.read_text()) if p.exists() else None


def richardson(d):
    h = 1.0 / np.array(NS, float)
    a, b = d[1] - d[0], d[2] - d[1]
    if a * b <= 0 or b == 0:
        return None
    from scipy.optimize import brentq

    g = lambda p: a / b - (h[1] ** p - h[0] ** p) / (h[2] ** p - h[1] ** p)  # noqa: E731
    ps = np.linspace(0.1, 8.0, 400)
    gs = [g(p) for p in ps]
    for p0, p1, g0, g1 in zip(ps[:-1], ps[1:], gs[:-1], gs[1:]):
        if g0 * g1 < 0:
            p = brentq(g, p0, p1)
            return float(p), float(d[2] + b / ((h[1] / h[2]) ** p - 1.0) * 1.0)  # d_inf = d30 + (d30 - d20) / ((h20/h30)^p - 1)
    return None


def main():
    root = sys.argv[1]
    verdicts = {}
    for v in ("base", "V1"):
        docs = {N: load(root, N, v) for N in NS}
        have = [N for N in NS if docs[N]]
        print(f"\n######## variant {v}: meshes present {have}")
        for N in have:
            d = docs[N]
            print(f"N{N}: {d['mesh']} | nodes {d['n_nodes']} coupling {d['n_coupling_nodes']} | job {d.get('jobid')} | rev {d['revision']}")
        if len(have) < 3:
            continue
        for tag in ("wall_flow", "min_norm"):
            R = {N: docs[N]["realisations"][tag] for N in NS}
            print(f"\n== {v} {tag}")
            print("  N   | tip twist mesh | tip flap | tip edge |  rigid torque |  deformed torque | d torque % | d power % | d thrust % | rigid thrust")
            for N in NS:
                r = R[N]
                cr = r["cases_rel_to_rigid"]["deformed"]
                print(f" {N:3d} | {r['tip_twist_mesh_deg']:+.4f} | {r['tip_flap_y_m']:.4f} | {r['tip_edge_x_m']:.4f} | {r['cases']['rigid']['torque']:.1f} | "
                      f"{r['cases']['deformed']['torque']:.1f} | {100 * cr['torque']:+.4f} | {100 * cr['power']:+.4f} | {100 * cr['thrust']:+.4f} | {r['cases']['rigid']['thrust']:.1f}")
            for q in SC:
                d = np.array([R[N]["cases_rel_to_rigid"]["deformed"][q] for N in NS]) * 100
                rig = [R[N]["cases"]["rigid"][q] for N in NS]
                ch1, ch2 = d[1] - d[0], d[2] - d[1]
                mono = ch1 * ch2 > 0
                rch = abs(ch2) / abs(d[2])
                rch1 = abs(ch1) / abs(d[1])
                rr = richardson(d / 100) if mono else None
                extra = f" Richardson p={rr[0]:.2f} d_inf={100 * rr[1]:+.4f}" if rr else " Richardson n/a"
                print(f"  {q:7s}: d(N15,N20,N30) = {d[0]:+.4f} {d[1]:+.4f} {d[2]:+.4f} %  | change 15->20 {ch1:+.4f} pp, 20->30 {ch2:+.4f} pp | "
                      f"|20->30|/|d30| = {100 * rch:.1f} % (15->20/|d20| {100 * rch1:.1f} %) | monotone {mono} |{extra} | rigid spread {max(rig) / min(rig) - 1:.1e}")
                verdicts[(v, tag, q)] = (d, rch)
            for q in ("tip_twist_mesh_deg", "tip_flap_y_m", "tip_edge_x_m"):
                x = np.array([R[N][q] for N in NS])
                print(f"  {q:20s}: {x[0]:+.4f} {x[1]:+.4f} {x[2]:+.4f} | change 15->20 {x[1] - x[0]:+.4f}, 20->30 {x[2] - x[1]:+.4f} "
                      f"(|20->30|/|x30| {100 * abs(x[2] - x[1]) / abs(x[2]):.1f} %)")
        # model-form spread at N30 and C1/C2/C3 verdict
        print(f"\n== {v} criteria (C1 <= 5 % of |d30|; C2 <= 1/4 of min-norm minus wall-flow spread at N30; C3 monotone)")
        for q in SC:
            dw, _ = verdicts[(v, "wall_flow", q)]
            dm, _ = verdicts[(v, "min_norm", q)]
            spread = abs(dm[2] - dw[2])
            for tag, (d, rch) in (("wall_flow", (dw, abs(dw[2] - dw[1]) / abs(dw[2]))), ("min_norm", (dm, abs(dm[2] - dm[1]) / abs(dm[2])))):
                c1 = rch <= 0.05
                c2 = abs(d[2] - d[1]) <= 0.25 * spread
                c3 = (d[1] - d[0]) * (d[2] - d[1]) > 0
                print(f"  {q:7s} {tag:9s}: C1 {rch * 100:5.1f} % -> {c1} | C2 {abs(d[2] - d[1]):.4f} pp vs 1/4 spread {0.25 * spread:.4f} pp -> {c2} | C3 {c3}")
        # z >= 90 twist profile (production estimator, mesh deg) on the 53 strips
        for tag in ("wall_flow", "min_norm"):
            z = {N: np.array(docs[N]["realisations"][tag]["strips"]["z"]) for N in NS}
            th = {N: np.array(docs[N]["realisations"][tag]["strips"]["twist_mesh_deg"]) for N in NS}
            same = all(len(z[N]) == len(z[15]) for N in NS)
            print(f"\n== {v} {tag} twist profile z >= 90 (deg), strips {[len(z[N]) for N in NS]}, max |dz| between meshes "
                  f"{max(np.abs(z[N] - z[15]).max() for N in NS) if same else float('nan'):.3f} m")
            if not same:
                continue
            m = z[30] >= 90.0
            T = np.vstack([th[N][m] for N in NS])
            spread = np.nanmax(T, 0) - np.nanmin(T, 0)
            rms = lambda a, b: float(np.sqrt(np.nanmean((a - b) ** 2)))  # noqa: E731
            print(f"  strips {int(m.sum())}: spread max-min over N15/N20/N30: max {np.nanmax(spread):.3f} deg at z={z[30][m][np.nanargmax(spread)]:.1f}, mean {np.nanmean(spread):.3f}; "
                  f"|profile| mean {np.nanmean(np.abs(T[2])):.3f} -> max spread / |tip| {100 * np.nanmax(spread) / abs(T[2][-1]):.1f} %")
            print(f"  rms differences: N15-N30 {rms(T[0], T[2]):.3f}, N20-N30 {rms(T[1], T[2]):.3f}, N15-N20 {rms(T[0], T[1]):.3f} deg; "
                  f"rms second difference N15/N20/N30 {[round(float(np.sqrt(np.nanmean(np.diff(t, 2) ** 2))), 3) for t in T]}")
            zz = z[30][m]
            for lo in (90, 100, 110):
                sel = (zz >= lo) & (zz < lo + 10) if lo < 110 else zz >= lo
                if sel.any():
                    print(f"   z {lo}-{lo + 10 if lo < 110 else 'tip'}: spread max {np.nanmax(spread[sel]):.3f} mean {np.nanmean(spread[sel]):.3f} deg; mean twist N15/N20/N30 "
                          f"{T[0][sel].mean():+.3f} {T[1][sel].mean():+.3f} {T[2][sel].mean():+.3f}")
            bd = docs[30]["realisations"][tag].get("beamdyn_compare")
            if bd:
                zb = np.array(bd["z"])
                sel = zb >= 90
                print("   BeamDyn stations z >= 90: z | shell N15 N20 N30 | BeamDyn (N-specific binned load)")
                for i in np.where(sel)[0]:
                    vals = [docs[N]["realisations"][tag]["beamdyn_compare"]["shell_twist_deg"][i] for N in NS]
                    bds = [docs[N]["realisations"][tag]["beamdyn_compare"]["bd_twist_deg"][i] for N in NS]
                    print(f"     {zb[i]:7.2f} | {vals[0]:+.3f} {vals[1]:+.3f} {vals[2]:+.3f} | {bds[0]:+.3f} {bds[1]:+.3f} {bds[2]:+.3f}")


if __name__ == "__main__":
    main()
