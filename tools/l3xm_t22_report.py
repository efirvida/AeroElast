"""T22 (S18) tables from ``logs/l3xm/t22``: integrated-rotation check on the real blade (candidate 0), FE / CLT per candidate and refinement, ovalization, geometry match.

    python3 tools/l3xm_t22_report.py > logs/l3xm/t22/report.md        (numpy only; reads logs/l3xm/t22/{base,f1,f1.5,f2}/)
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path("logs/l3xm/t22")
ORDER = ["ctl", "c1_layup", "c2_shape", "c3_twist", "c3b_centre", "c3c_lin", "c3d_quad", "l_x05", "l_x10", "l_x20", "l_y10", "c2c_shape_centre", "c4_web", "ctl74", "c4b_web", "c4b_web0", "x1_shape_layup", "x2_loft", "x2_t4", "x2_h", "x3_loft_layup", "x4_all", "x5_shape_layup_web"]
LABEL = {
    "ctl": "control: prismatic section of z 4.7 m, laminate of z 4.7 m",
    "c1_layup": "(1) + wall / layup taper (real laminate of each z)",
    "c2_shape": "(2) + circle-to-airfoil shape (real loft, yaml twist removed, centre line fixed)",
    "c3_twist": "(3) + yaml pre-twist",
    "c3b_centre": "(3b) + real centroid path (sweep / pitch axis / prebend)",
    "c3c_lin": "probe: (3b) with a straight centre line (real mean slope z 2.5-7 m)",
    "c3d_quad": "probe: (3b) with the quadratic fit of the real centre path (constant curvature)",
    "l_x05": "probe: prismatic section of z 4.7 m, straight axis leaning dx/dz = 0.05",
    "l_x10": "probe: same, dx/dz = 0.10",
    "l_x20": "probe: same, dx/dz = 0.20",
    "l_y10": "probe: same, leaning in the bending plane dy/dz = 0.10",
    "c2c_shape_centre": "(2)+(3b): shape + centroid path, no twist",
    "c4_web": "(4) + both webs from 6.3 m (section of z 4.7 m)",
    "ctl74": "control 2: prismatic section of z 7.4 m (laminate of z 7.4 m)",
    "c4b_web": "(4) control 2 + both webs from 6.3 m",
    "c4b_web0": "control 2 + both webs from z = 0",
    "x1_shape_layup": "(5a) shape + layup taper",
    "x2_loft": "(5b) shape + twist + centroid path (real loft), constant laminate",
    "x2_t4": "probe: (5b) with every ply thickness x 4",
    "x2_h": "probe: (5b) at half the loft amplitude (shape, twist, centre path x 0.5)",
    "x3_loft_layup": "(5c) real loft + layup taper",
    "x4_all": "(5d) real loft + layup taper + webs from 6.3 m (hand-built replica)",
    "x5_shape_layup_web": "(5e) shape + layup taper + webs (no twist, no centre path)",
}
ZQ = [2.67, 3.66, 4.73, 5.53, 7.09, 8.58, 9.88]


def load(path):
    return json.loads(Path(path).read_text()) if Path(path).exists() else None


def ratios(pm, which="flap"):
    z = np.array(pm["zs"])
    return z, np.array(pm["ei"][which]) / np.array(pm["clt"][which])


def at(z, q, zq):
    return np.array([q[np.argmin(np.abs(z - v))] for v in zq])


def band(z, q, lo=2.6, hi=7.2):
    m = (z >= lo) & (z <= hi)
    return float(np.nanmean(q[m])), float(np.nanmin(q[m]))


def rot_check(pm, ranges, moment=1.0e6):
    """Rotation between two stations (rigid-fit, flap pure couple, component about the bend axis ~ global x) against the integral of M / EI_CLT over the same span."""
    z = np.array(pm["zs"])
    th = np.array(pm["theta_rigid_fit"]["flap"])[:, 0]
    clt = np.array(pm["clt"]["flap"])
    out = []
    for a, b in ranges:
        ia, ib = int(np.argmin(np.abs(z - a))), int(np.argmin(np.abs(z - b)))
        zz = np.linspace(z[ia], z[ib], 2001)
        integ = float(np.trapezoid(moment / np.interp(zz, z, clt), zz))
        out.append((float(z[ia]), float(z[ib]), float(th[ib] - th[ia]), integ))
    return out


def main():
    base = load(ROOT / "base/result.json")["pm"]
    zb, qb = ratios(base)
    p = print
    p("# T22 (S18) IEA-3.4 root deficit candidates: report from logs/l3xm/t22\n")
    p("## (0) integrated rotation vs CLT integral, real blade (base, N20, pure flap couple, rigid-fit rotation about x)\n")
    p("| z from m | z to m | dtheta FE rad | integral M / EI_CLT dz rad | FE / CLT integral | equivalent EI ratio |")
    p("|---|---|---|---|---|---|")
    for a, b, d, i in rot_check(base, [(0.58, 3.66), (2.67, 5.53), (3.66, 7.09), (2.67, 7.09), (0.58, 7.09), (0.58, 14.1), (7.09, 14.1)]):
        p(f"| {a:.2f} | {b:.2f} | {d:.4e} | {i:.4e} | {d / i:.3f} | {i / d:.3f} |")
    p("")
    for f in ("1", "1.5", "2"):
        res = {n: load(ROOT / f"f{f}/{n}.json") for n in ORDER}
        res = {n: r for n, r in res.items() if r is not None and "pm" in r}
        if not res:
            continue
        p(f"## FE / CLT flap, f = {f} (hand-built, {next(iter(res.values()))['mesh'].split(',')[1].strip() if res else ''})\n")
        p("| model | " + " | ".join(f"z {v}" for v in ZQ) + " | band 2.7-7.1 mean | min | edge band mean |")
        p("|---|" + "---|" * (len(ZQ) + 3))
        p("| real blade (base) | " + " | ".join(f"{v:.3f}" for v in at(zb, qb, ZQ)) + f" | {band(zb, qb)[0]:.3f} | {band(zb, qb)[1]:.3f} | {band(zb, ratios(base, 'edge')[1])[0]:.3f} |")
        for n, r in res.items():
            z, q = ratios(r["pm"])
            qe = ratios(r["pm"], "edge")[1]
            p(f"| {n} | " + " | ".join(f"{v:.3f}" for v in at(z, q, ZQ)) + f" | {band(z, q)[0]:.3f} | {band(z, q)[1]:.3f} | {band(z, qe)[0]:.3f} |")
        p("")
    p("## convergence: band-mean FE / CLT flap z 2.7-7.1 m (and min) per refinement; nodes\n")
    p("| model | f = 1 | f = 1.5 | f = 2 | spread (max - min of the band mean) | nodes f1 / f1.5 / f2 |")
    p("|---|---|---|---|---|---|")
    for n in ORDER:
        cells, means, nodes = [], [], []
        for f in ("1", "1.5", "2"):
            r = load(ROOT / f"f{f}/{n}.json")
            if r is None or "pm" not in r:
                cells.append("-")
                nodes.append("-")
                continue
            z, q = ratios(r["pm"])
            m, mn = band(z, q)
            cells.append(f"{m:.3f} ({mn:.3f})")
            means.append(m)
            nodes.append(str(r["nodes"]))
        p(f"| {n} | " + " | ".join(cells) + f" | {(max(means) - min(means)) if len(means) > 1 else float('nan'):.3f} | {' / '.join(nodes)} |")
    p("\n## section distortion at the stations, flap pure couple (planarity residual of u_z | in-plane ovalization measure), f = 1; real blade first\n")
    zq = [2.67, 4.73, 7.09]
    p("| model | " + " | ".join(f"z {v}" for v in zq) + " |")
    p("|---|" + "---|" * len(zq))
    p("| real blade | " + " | ".join(f"{np.array(base['dist_planarity_inplane']['flap'])[np.argmin(np.abs(zb - v))][0]:.2f} / {np.array(base['dist_planarity_inplane']['flap'])[np.argmin(np.abs(zb - v))][1]:.2f}" for v in zq) + " |")
    for n in ORDER:
        r = load(ROOT / f"f1/{n}.json")
        if r is None or "pm" not in r:
            continue
        z = np.array(r["pm"]["zs"])
        d = np.array(r["pm"]["dist_planarity_inplane"]["flap"])
        p(f"| {n} | " + " | ".join(f"{d[np.argmin(np.abs(z - v))][0]:.2f} / {d[np.argmin(np.abs(z - v))][1]:.2f}" for v in zq) + " |")
    p("\n## mechanism probe: rigid in-plane diaphragms (u_x, u_y of the ring restricted to translation + rotation about z) every K rows, f = 1; band 2.7-7.1 m, FE / CLT flap, mean (min)\n")
    p("| model | no diaphragm | K = 8 rows (1.05 m) | K = 4 rows (0.53 m) | K = 8 relative to the control with K = 8 |")
    p("|---|---|---|---|---|")
    ctl8 = load(ROOT / "f1/ctl_dia8.json")
    c8 = band(*ratios(ctl8["pm"]))[0] if ctl8 else float("nan")
    for n in ORDER:
        cells, vals = [], []
        for suf in ("", "_dia8", "_dia4"):
            r = load(ROOT / f"f1/{n}{suf}.json")
            if r is None or "pm" not in r:
                cells.append("-")
                vals.append(float("nan"))
                continue
            m, mn = band(*ratios(r["pm"]))
            cells.append(f"{m:.3f} ({mn:.3f})")
            vals.append(m)
        if any(c != "-" for c in cells[1:]):
            p(f"| {n} | " + " | ".join(cells) + f" | {vals[1] / c8:.3f} |")
    p("\n## integrated rotation z 2.67-7.09 m, hand-built models (f = 1): dtheta FE / integral M / EI_CLT\n")
    p("| model | FE / CLT integral | equivalent EI ratio |")
    p("|---|---|---|")
    d0, i0 = rot_check(base, [(2.67, 7.09)])[0][2:]
    p(f"| real blade | {d0 / i0:.3f} | {i0 / d0:.3f} |")
    for n in ORDER:
        r = load(ROOT / f"f1/{n}.json")
        if r is None or "pm" not in r:
            continue
        d, i = rot_check(r["pm"], [(2.67, 7.09)])[0][2:]
        p(f"| {n} | {d / i:.3f} | {i / d:.3f} |")
    p("\n## geometry match: hand-built x4_all rings against the real contour at the same z (PCA extents m, principal angle deg, centroid m)\n")
    r = load(ROOT / "f1/x4_all.json")
    if r:
        p("| z m | which | major | minor | angle | centroid x, y |")
        p("|---|---|---|---|---|---|")
        for g in r["geometry"]:
            p(f"| {g['z']:.2f} | {g['which']} | {g['major']:.3f} | {g['minor']:.3f} | {g['angle_deg']:.1f} | {g['centroid'][0]:.3f}, {g['centroid'][1]:.3f} |")
        p(f"\nbuild: {r['build']}; yaml twist sign s = {r['twist_sign']:+.0f}, {r['twist_fit']}")


if __name__ == "__main__":
    main()
