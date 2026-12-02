"""T20 (S17) report: tables from the ``logs/l3xm/t20/<variant>/result.json`` files written by ``tools/l3xm_t20_rootclamp.py``.

    scripts/aeroenv.sh python tools/l3xm_t20_report.py [--root logs/l3xm/t20] --out logs/l3xm/t20/report.md

Reads only the JSON results; no solve.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

ORDER = ("base", "ext2", "ext5", "ext10", "rigid_uz", "rigid_u", "rigid_uth")
L = 63.0
BANDS = ((0.0, 0.1), (0.1, 0.2))
PROFILE_Z = (-5.0, -2.0, 0.06, 0.58, 1.5, 2.7, 3.7, 4.7, 5.5, 7.1, 9.9, 12.1)
S2_STORED = Path("logs/l3xm/iea34/N20/s2_shell/result.json")
MODAL_STORED = Path("logs/l3xm/iea34/N20/modal_shell/result.json")


def gmean(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x) & (x > 0)]
    return float(np.exp(np.log(x).mean())) if x.size else float("nan")


def load(root):
    out = {}
    for name in ORDER:
        p = Path(root) / name / "result.json"
        if p.exists():
            out[name] = json.loads(p.read_text())
    return out


def ratio_rows(res):
    """Per variant: z, flap FE/CLT, edge FE/CLT (stations z <= 14.5 m)."""
    out = {}
    for name, r in res.items():
        if "pm" not in r:
            continue
        pm = r["pm"]
        z = np.array(pm["zs"])
        f = np.array(pm["ei"]["flap"]) / np.array(pm["clt"]["flap"])
        e = np.array(pm["ei"]["edge"]) / np.array(pm["clt"]["edge"])
        out[name] = (z, f, e)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", default="logs/l3xm/t20")
    ap.add_argument("--out", default="logs/l3xm/t20/report.md")
    a = ap.parse_args(argv)
    res = load(a.root)
    rr = ratio_rows(res)
    base = rr["base"]
    L_ = [f"# T20 (S17) IEA-3.4 N20 root-support variants: report from {a.root}", ""]
    for name, r in res.items():
        L_.append(f"- {name}: job {r.get('jobid')}, {r['nodes']} nodes, {r['elements']} elements, {r['elapsed_s']:.0f} s; support {json.dumps(r['support'])}" + (f"; extension {json.dumps(r['extension'])}" if r.get("extension") else ""))
    L_ += ["", f"mesh (base): {res['base']['mesh']}", ""]
    zs = base[0]
    sel = np.nonzero(zs <= 14.5)[0]
    L_ += ["## FE / CLT of the same mesh per station, pure tip moment (flap | edge)", "", "| z m | " + " | ".join(f"{n} flap | {n} edge" for n in rr) + " |", "|---|" + "---|---|" * len(rr)]
    for i in sel:
        cells = []
        for n in rr:
            z, f, e = rr[n]
            j = int(np.argmin(np.abs(z - zs[i])))
            cells += [f"{f[j]:.3f}", f"{e[j]:.3f}"] if abs(z[j] - zs[i]) < 1e-6 else ["-", "-"]
        L_.append(f"| {zs[i]:.2f} | " + " | ".join(cells) + " |")
    L_ += ["", "geometric band means of FE / CLT (flap | edge), stations of the band; the last row is z 2.7-7.1 m (the stations quoted by T19)", "", "| band | " + " | ".join(rr) + " |", "|---|" + "---|" * len(rr)]
    for lo, hi in BANDS:
        cells = []
        for n in rr:
            z, f, e = rr[n]
            m = (z / L >= lo) & (z / L < hi)
            cells.append(f"{gmean(f[m]):.3f} / {gmean(e[m]):.3f}")
        L_.append(f"| {lo:g}-{hi:g} L | " + " | ".join(cells) + " |")
    cells = []
    for n in rr:
        z, f, e = rr[n]
        m = (z >= 2.6) & (z <= 7.2)
        cells.append(f"{gmean(f[m]):.3f} / {gmean(e[m]):.3f} (min {np.nanmin(f[m]):.3f})")
    L_.append("| z 2.7-7.1 m | " + " | ".join(cells) + " |")
    L_ += ["", "## warping residual of u_z (planarity, T19 `section_distortion`, flap case) along the bay profile, interpolated at z", "", "| z m | " + " | ".join(rr) + " |", "|---|" + "---|" * len(rr)]
    for zq in PROFILE_Z:
        cells = []
        for n in rr:
            p = np.array(res[n]["pm"]["warping_profile_z_le_15"])
            cells.append(f"{np.interp(zq, p[:, 0], p[:, 2]):.2f}" if p[0, 0] <= zq + 0.2 else "-")
        L_.append(f"| {zq:g} | " + " | ".join(cells) + " |")
    L_ += ["", "in-plane ovalization measure (flap case, second `section_distortion` entry) at the same z", "", "| z m | " + " | ".join(rr) + " |", "|---|" + "---|" * len(rr)]
    for zq in PROFILE_Z:
        cells = []
        for n in rr:
            p = np.array(res[n]["pm"]["warping_profile_z_le_15"])
            cells.append(f"{np.interp(zq, p[:, 0], p[:, 3]):.2f}" if p[0, 0] <= zq + 0.2 else "-")
        L_.append(f"| {zq:g} | " + " | ".join(cells) + " |")
    # prismatic extension region (stations inside the extruded root: root section, no taper, away from both ends)
    exts = {n: r["pm"]["extension_region"] for n, r in res.items() if n.startswith("ext") and "extension_region" in r.get("pm", {})}
    if exts:
        L_ += ["", "## FE / CLT inside the prismatic root extension (stations z < 0, pure moment, the root section repeated; flap | edge)", ""]
        for n, er in exts.items():
            L_.append(f"- {n}: " + "; ".join(f"z {z:.2f}: {f / c:.3f} | {e / ce:.3f}" for z, f, c, e, ce in zip(er["z"], er["ei"]["flap"], er["clt"]["flap"], er["ei"]["edge"], er["clt"]["edge"], strict=True)))
    tubes = sorted(Path(a.root).glob("tube_z*/result.json")) + sorted(Path(a.root).glob("taper_z*/result.json"))
    if tubes:
        L_ += ["", "## control: prismatic tubes of one mesh ring (clamped at one end, pure couple at the other), FE / CLT over the stations 1.6 m inside both ends (flap | edge), with the blade value of the base clamp at the same z", "",
               "| ring mean z m | taper per m | ring nodes | tube length m | tube flap min-max | tube edge min-max | tube warping residual (flap, middle) | blade flap | blade edge |", "|---|---|---|---|---|---|---|---|---|"]
        zb, fb, eb = base
        for t in tubes:
            r = json.loads(t.read_text())
            pm = r["pm"]
            f = np.array(pm["ei"]["flap"]) / np.array(pm["clt"]["flap"])
            e = np.array(pm["ei"]["edge"]) / np.array(pm["clt"]["edge"])
            zz = r["extension"]["row_mean_z_m"]
            j = int(np.argmin(np.abs(zb - zz)))
            mid = len(f) // 2
            L_.append(f"| {zz:.2f} | {r['extension'].get('taper_per_m', 0.0):g} | {r['extension']['ring_nodes']} | {r['extension']['length_m']:.2f} | {f.min():.3f}-{f.max():.3f} | {e.min():.3f}-{e.max():.3f} | {pm['dist_planarity_inplane']['flap'][mid][0]:.2f} | {fb[j]:.3f} (z {zb[j]:.2f}) | {eb[j]:.3f} |")
    bp = Path(a.root) / "extraction_bias" / "result.json"
    if bp.exists():
        bb = json.loads(bp.read_text())
        zb2 = np.array(bb["z_m"])
        L_ += ["", f"## extraction bias: the T19 curvature extraction (local quadratic, half window {bb['half_window_m']:.2f} m) applied to a perfect beam with the CLT EI of the mesh: EI extracted / EI CLT (flap | edge)", ""]
        L_.append("; ".join(f"z {z:.2f}: {f:.3f} | {e:.3f}" for z, f, e in zip(zb2, bb["bias"]["flap"]["ei_extracted_over_clt"], bb["bias"]["edge"]["ei_extracted_over_clt"], strict=True) if z <= 14.5))
    # (b)
    mv = res["base"]["pm"].get("membership")
    if mv:
        L_ += ["", "## (b) station membership, base clamp: FE / CLT flap | edge", ""]
        names = list(mv)
        zref = np.array(mv[names[0]]["z"])
        L_ += ["| variant | stations (note) |", "|---|---|"] + [f"| {n} | {mv[n]['note']} |" for n in names]
        L_ += ["", "| z m (b0) | " + " | ".join(n.split(" ")[0] + (" " + n.split("+-")[1].split(" ")[0] if "+-" in n else "") for n in names) + " |", "|---|" + "---|" * len(names)]
        for i in np.nonzero(zref <= 14.5)[0]:
            cells = []
            for n in names:
                z = np.array(mv[n]["z"])
                j = int(np.argmin(np.abs(z - zref[i])))
                f = mv[n]["ei"]["flap"][j] / mv[n]["clt"]["flap"][j]
                e = mv[n]["ei"]["edge"][j] / mv[n]["clt"]["edge"][j]
                cells.append(f"{f:.3f} / {e:.3f} (z {z[j]:.2f})")
            L_.append(f"| {zref[i]:.2f} | " + " | ".join(cells) + " |")
        L_ += ["", "min over the stations z 2.6-7.2 m of FE/CLT flap, per membership variant: " + "; ".join(
            f"{n.split(' ')[0]}{(' ' + n.split('+-')[1].split(' ')[0]) if '+-' in n else ''} {min(a / b for a, b, z in zip(mv[n]['ei']['flap'], mv[n]['clt']['flap'], mv[n]['z'], strict=True) if 2.6 <= z <= 7.2):.3f}" for n in names)]
    # modes and tips
    stored_m = json.loads(MODAL_STORED.read_text())["cases"]["parked"]["families"] if MODAL_STORED.exists() else None
    L_ += ["", "## parked modes (Hz, K only, 12 modes, classifier of the S-4 test) and S-2 tips (ring reading, m)", ""]
    if stored_m:
        L_.append(f"stored production (T10b, `N20/modal_shell`): {', '.join(f'{k} {v:.6f}' for k, v in stored_m.items())}")
    fams = ("1F", "1E", "2F", "2E")
    L_ += ["", "| variant | " + " | ".join(fams) + " | " + " | ".join(f"{f} vs base %" for f in fams) + " |", "|---|" + "---|" * 8]
    mb = res["base"].get("modal", {}).get("families")
    for n, r in res.items():
        if "modal" not in r:
            continue
        fm = r["modal"]["families"]
        L_.append(f"| {n} | " + " | ".join(f"{fm[f]:.6f}" if fm[f] else "-" for f in fams) + " | " + " | ".join(f"{100 * (fm[f] / mb[f] - 1):+.2f}" if fm[f] and mb and mb[f] else "-" for f in fams) + " |")
    L_ += ["", "| variant | LC1 uy (ring) | LC2 uy | LC3 ux | LC4 uy | LC1 vs base % | LC2 | LC3 | LC4 | rel. to z=0 section (plain ring): LC1 / LC2 / LC3 / LC4 vs base % |", "|---|" + "---|" * 9]
    comp = {"LC1": 1, "LC2": 1, "LC3": 0, "LC4": 1}
    sb = res["base"].get("static")
    for n, r in res.items():
        if "static" not in r:
            continue
        s = r["static"]
        v = {k: s[k]["tip"]["ring"][comp[k]] for k in comp}
        rel = {k: s[k]["ring_plain_relative_to_z0_section"][comp[k]] for k in comp}
        relb = {k: sb[k]["ring_plain_relative_to_z0_section"][comp[k]] for k in comp} if sb else None
        L_.append(f"| {n} | " + " | ".join(f"{v[k]:.4f}" for k in comp) + " | " + " | ".join(f"{100 * (v[k] / sb[k]['tip']['ring'][comp[k]] - 1):+.2f}" if sb else "-" for k in comp) + " | "
                  + " / ".join(f"{100 * (rel[k] / relb[k] - 1):+.2f}" for k in comp) + " |")
    if S2_STORED.exists():
        st = json.loads(S2_STORED.read_text())["cases"]
        L_ += ["", "stored production S-2 (ring): " + ", ".join(f"{k} {st[k]['test']['ring'][comp[k]]:.5f}" for k in comp)]
    Path(a.out).write_text("\n".join(L_) + "\n")
    print("\n".join(L_))


if __name__ == "__main__":
    main()
