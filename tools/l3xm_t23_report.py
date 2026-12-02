"""T23 (S20): tables of the IEA-3.4 tip-torque response across the chord-scaled meshes, from ``logs/l3xm/t23/N<N>/`` (``l3xm_t23_torsion.py``).  Reads files only; no mesh, no solve.

    scripts/aeroenv.sh python tools/l3xm_t23_report.py [--ns 15 20 30] [--root logs/l3xm/t23] [--out logs/l3xm/t23/report.md]

Sections (every number carries its N; the mesh identity of each is in the header):

1. global, fit-free: W = 1/2 f.u and the membrane strain energy by z band of the whole blade (centroid z of the element), as a share of W and in J.  The tip region carries almost all of W, so W is NOT the
   mid-span torsion measure; the energy in the S-7 band (0.2-0.85 L) is.
2. twist at common z: the dense-ring skin-weighted reading, the S-7 production-ring ratio, the dense-ring ratio (all section rings, z-uniform weights) over the same band, and the band-mean ratio split into
   the part accumulated inboard of the band (theta at z = 0.2 L) and the in-band increment.
3. twist rate per z band: FE (difference of the dense-ring theta), Bredt of the mesh's own rings, BeamDyn deck, and the energy-implied rate 2 E_band / (M dz).
4. where around the section: membrane energy by chordwise class (LE / forward / aft / TE / web) per z band, from the section frame of each 0.5 m slab of element centroids.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

M_NM = 1000.0
L_BLADE = 63.0  # IEA-3.4 blade length [m] used only for the band edges below (z_tip of the mesh is 63.003)
ENERGY_BANDS = [(0.0, 0.1), (0.1, 0.2), (0.2, 0.85), (0.85, 0.95), (0.95, 1.0)]
RATE_EDGES = [0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.6, 16.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 53.5, 56.0, 58.0, 60.0, 62.0]
Z_REF = [12.6, 20.0, 30.0, 40.0, 50.0, 53.5]
CLASS_ORDER = ["LE", "fwd", "aft", "TE", "web"]
CLASS_EDGES = (0.15, 0.5, 0.88)  # xi < 0.15 LE nose, < 0.5 forward panel, < 0.88 aft panel, else TE (web: normal along the chord axis, interior)


def load(root: Path, n: int):
    d = json.loads((root / f"N{n}" / "result.json").read_text())
    e = np.load(root / f"N{n}" / "elements.npz")
    return d, {k: e[k] for k in e.files}


def ring_arrays(d):
    r = d["rings"]
    return {k: np.array(r[k], float) for k in ("z", "theta_skin_deg", "theta_equal_deg", "theta_beam_deg", "bredt_rate_rad_per_m", "enclosed_area", "n_nodes", "n_cells")}


def theta_at(r, z, key="theta_skin_deg"):
    return float(np.interp(z, r["z"], np.deg2rad(r[key])))


def bredt_cum(r):
    z, br = r["z"], r["bredt_rate_rad_per_m"]
    return np.concatenate([[0.0], np.cumsum(0.5 * (br[1:] + br[:-1]) * np.diff(z))])


def element_classes(c, nrm, edges=CLASS_EDGES, slab=0.5, z_min=5.0):
    """Chordwise class per element from the PCA chord axis of its 0.5 m slab of element centroids (TE = the narrower end).  Elements below ``z_min`` (the root circle) get ``-1``."""
    z = c[:, 2]
    cls = np.full(len(c), -1)
    for k in range(int(np.floor(z.max() / slab)) + 1):
        m = (z >= k * slab) & (z < (k + 1) * slab)
        if m.sum() < 8 or (k + 0.5) * slab < z_min:
            continue
        xy = c[m][:, :2]
        ctr = xy.mean(axis=0)
        ax = np.linalg.svd(xy - ctr)[2][0]
        s = (xy - ctr) @ ax
        t = (xy - ctr) @ np.array([-ax[1], ax[0]])
        lo, hi = s.min(), s.max()
        xi = (s - lo) / max(hi - lo, 1e-9)
        w_end = [np.ptp(t[xi < 0.1]) if (xi < 0.1).any() else 0.0, np.ptp(t[xi > 0.9]) if (xi > 0.9).any() else 0.0]
        if w_end[0] < w_end[1]:  # the narrower end is the TE: flip so that TE is at xi = 1
            xi = 1.0 - xi
            ax = -ax
        nxy = nrm[m][:, :2]
        web = (np.abs(nxy @ ax) / np.maximum(np.linalg.norm(nxy, axis=1), 1e-12) > 0.8) & (xi > 0.15) & (xi < 0.88)
        lab = np.digitize(xi, edges)  # 0 LE, 1 fwd, 2 aft, 3 TE
        lab = np.where(web, 4, lab)
        cls[m] = lab
    return cls


def surface_strains(coords, u3, corners, span=(0.0, 0.0, 1.0)):
    """Membrane strain of every element at its centroid in the surface frame (a1 = span projected on the element plane, a2 = n x a1), from the nodal translations only: ``(eps_ss, eps_cc, gamma_sc)``
    plus the element's own (exx, eyy, gxy) invariants for a cross-check against the Rust recovery (trace and Mohr radius are frame-independent).  Bilinear quad at (0, 0) or constant triangle."""
    n_el = len(corners)
    out = np.zeros((n_el, 3))
    t = np.asarray(span, float)
    for k in range(n_el):
        c = corners[k][corners[k] >= 0]
        p, d = coords[c], u3[c]
        if len(c) == 4:
            ex = 0.25 * (-p[0] + p[1] + p[2] - p[3])
            ey = 0.25 * (-p[0] - p[1] + p[2] + p[3])
            ux = 0.25 * (-d[0] + d[1] + d[2] - d[3])
            uy = 0.25 * (-d[0] - d[1] + d[2] + d[3])
        else:
            ex, ey, ux, uy = p[1] - p[0], p[2] - p[0], d[1] - d[0], d[2] - d[0]
        g = np.column_stack([ex, ey])
        du = np.column_stack([ux, uy]) @ np.linalg.solve(g.T @ g, g.T)
        nrm = np.cross(ex, ey)
        nrm /= np.linalg.norm(nrm)
        a1 = t - (t @ nrm) * nrm
        a1 /= np.linalg.norm(a1)
        a2 = np.cross(nrm, a1)
        sym = 0.5 * (du + du.T)
        out[k] = (a1 @ sym @ a1, a2 @ sym @ a2, 2.0 * (a1 @ sym @ a2))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--ns", type=int, nargs="+", default=[15, 20, 30])
    ap.add_argument("--root", default="logs/l3xm/t23")
    ap.add_argument("--out", default="logs/l3xm/t23/report.md")
    a = ap.parse_args(argv)
    root = Path(a.root)
    data = {n: load(root, n) for n in a.ns}
    rr = {n: ring_arrays(data[n][0]) for n in a.ns}
    L = ["# T23 IEA-3.4 tip-torque response across N (S20)", ""]
    for n in a.ns:
        L.append(f"- N{n}: {data[n][0]['mesh']} (job {data[n][0]['jobid']})")
    L.append("")
    res: dict = {"ns": a.ns}

    # 1 ---- global
    L += ["## 1. Global, fit-free (M = 1000 N.m at the tip ring, clamped root)", ""]
    L.append("| quantity | " + " | ".join(f"N{n}" for n in a.ns) + " | " + " | ".join(f"N{p}->N{q} [%]" for p, q in zip(a.ns[:-1], a.ns[1:], strict=True)) + " |")
    L.append("|---|" + "---|" * (len(a.ns) + len(a.ns) - 1))

    def row(name, vals, fmt="{:.6g}"):
        ch = [f"{100.0 * (vals[j + 1] / vals[j] - 1.0):+.3f}" if vals[j] else "n/a" for j in range(len(vals) - 1)]
        L.append(f"| {name} | " + " | ".join(fmt.format(v) for v in vals) + " | " + " | ".join(ch) + " |")

    row("W = 1/2 f.u [J]", [data[n][0]["W_J"] for n in a.ns])
    row("2W/M [deg]", [data[n][0]["phi_W_deg"] for n in a.ns])
    row("tip-ring rotation skin weights [deg]", [data[n][0]["tip_rot_skin_deg"] for n in a.ns])
    row("tip-ring rotation equal weights [deg]", [data[n][0]["tip_rot_equal_deg"] for n in a.ns])
    row("membrane strain energy, all [J]", [data[n][0]["membrane_energy_J"] for n in a.ns])
    egl = {}
    for lo, hi in ENERGY_BANDS:
        vals = []
        for n in a.ns:
            c, w = data[n][1]["centroid"][:, 2], data[n][1]["w_membrane"]
            zt = float(c.max())
            vals.append(float(w[(c >= lo * zt) & (c < hi * zt + (1e-9 if hi >= 1.0 else 0.0))].sum()))
        egl[f"{lo}-{hi}"] = vals
        row(f"E membrane z {lo:.2f}-{hi:.2f} L [J]", vals)
    L.append("")
    L.append("share of the membrane energy by band (N-wise): " + "; ".join(f"{k}: " + " / ".join(f"{100 * v / sum(x[j] for x in egl.values()):.2f} %" for j, v in enumerate(vs)) for k, vs in egl.items()))
    L.append("")
    res["energy_bands_J"] = egl
    res["W_J"] = {n: data[n][0]["W_J"] for n in a.ns}

    # 2 ---- twist at common z, ratios
    L += ["## 2. Twist at common z and the S-7 ratio", ""]
    L.append("| quantity | " + " | ".join(f"N{n}" for n in a.ns) + " | " + " | ".join(f"N{p}->N{q} [%]" for p, q in zip(a.ns[:-1], a.ns[1:], strict=True)) + " |")
    L.append("|---|" + "---|" * (len(a.ns) + len(a.ns) - 1))
    row("S-7 ratio, 27 production rings, band 0.2-0.85 L", [data[n][0]["s7_ratio_27_rings"] for n in a.ns], "{:.5f}")
    dense = []
    for n in a.ns:
        r = rr[n]
        zt = float(r["z"].max())
        m = (r["z"] >= 0.2 * zt) & (r["z"] <= 0.85 * zt) & (np.abs(r["theta_beam_deg"]) > 0)
        dense.append(float(np.mean(r["theta_skin_deg"][m] / r["theta_beam_deg"][m])))
    row("S-7 ratio on all section rings (ring-uniform mean) 0.2-0.85 L", dense, "{:.5f}")
    zt = L_BLADE
    z_lo, z_hi = 0.2 * zt, 0.85 * zt
    for zz in Z_REF:
        row(f"theta skin at z = {zz} m [1e-5 rad]", [1e5 * theta_at(rr[n], zz) for n in a.ns], "{:.4f}")
    row("theta equal-weight at z = 30 m [1e-5 rad]", [1e5 * theta_at(rr[n], 30.0, "theta_equal_deg") for n in a.ns], "{:.4f}")
    row("theta BeamDyn deck at z = 30 m [1e-5 rad]", [1e5 * theta_at(rr[n], 30.0, "theta_beam_deg") for n in a.ns], "{:.4f}")
    inb = [theta_at(rr[n], z_lo) for n in a.ns]
    band_fe = [theta_at(rr[n], z_hi) - theta_at(rr[n], z_lo) for n in a.ns]
    band_br = [float(np.interp(z_hi, rr[n]["z"], bredt_cum(rr[n])) - np.interp(z_lo, rr[n]["z"], bredt_cum(rr[n]))) for n in a.ns]
    band_bd = [theta_at(rr[n], z_hi, "theta_beam_deg") - theta_at(rr[n], z_lo, "theta_beam_deg") for n in a.ns]
    inb_br = [float(np.interp(z_lo, rr[n]["z"], bredt_cum(rr[n]))) for n in a.ns]
    inb_bd = [theta_at(rr[n], z_lo, "theta_beam_deg") for n in a.ns]
    row(f"theta FE accumulated inboard, z = {z_lo:.1f} m [1e-5 rad]", [1e5 * v for v in inb], "{:.4f}")
    row("  same, Bredt of the mesh walls [1e-5 rad]", [1e5 * v for v in inb_br], "{:.4f}")
    row("  same, BeamDyn deck [1e-5 rad]", [1e5 * v for v in inb_bd], "{:.4f}")
    row(f"in-band increment {z_lo:.1f}-{z_hi:.1f} m, FE [1e-5 rad]", [1e5 * v for v in band_fe], "{:.4f}")
    row("  same, Bredt of the mesh walls [1e-5 rad]", [1e5 * v for v in band_br], "{:.4f}")
    row("  same, BeamDyn deck [1e-5 rad]", [1e5 * v for v in band_bd], "{:.4f}")
    row("in-band increment FE / BeamDyn", [f / b for f, b in zip(band_fe, band_bd, strict=True)], "{:.4f}")
    row("in-band increment FE / Bredt", [f / b for f, b in zip(band_fe, band_br, strict=True)], "{:.4f}")
    row("Bredt of the mesh / BeamDyn, in-band increment", [f / b for f, b in zip(band_br, band_bd, strict=True)], "{:.4f}")
    L.append("")
    res["ratio_dense"] = dense
    res["inboard_theta_rad"] = {"fe": inb, "bredt": inb_br, "beam": inb_bd}
    res["band_increment_rad"] = {"fe": band_fe, "bredt": band_br, "beam": band_bd}

    # 3 ---- rate by band
    L += ["## 3. Twist rate per z band [1e-6 rad/m under 1000 N.m] (FE: difference of the dense-ring skin-weighted theta over the band; Bredt: median of the ring rates of the band (a ring that is not a section, e.g. a 103-node ring at z 7.3 m, gives an outlier); E: 2 E_band M / (M^2 dz))", ""]
    hdr = "| z band [m] |" + "".join(f" FE N{n} | Bredt N{n} | E N{n} |" for n in a.ns) + " BD |"
    L.append(hdr)
    L.append("|---|" + "---|" * (3 * len(a.ns) + 1))
    rate_tbl = []
    for lo, hi in zip(RATE_EDGES[:-1], RATE_EDGES[1:], strict=True):
        cells, rec = [], {"band": [lo, hi]}
        for n in a.ns:
            r = rr[n]
            fe = (theta_at(r, hi) - theta_at(r, lo)) / (hi - lo)
            m = (r["z"] >= lo) & (r["z"] < hi)
            br = float(np.median(r["bredt_rate_rad_per_m"][m])) if m.any() else float("nan")
            c = data[n][1]["centroid"][:, 2]
            en = float(data[n][1]["w_membrane"][(c >= lo) & (c < hi)].sum())
            ei = 2.0 * en / M_NM / (hi - lo)
            cells.append(f" {1e6 * fe:.4g} | {1e6 * br:.4g} | {1e6 * ei:.4g} |")
            rec[f"N{n}"] = {"fe": fe, "bredt": br, "energy": ei}
        r = rr[a.ns[0]]
        bd = (theta_at(r, hi, "theta_beam_deg") - theta_at(r, lo, "theta_beam_deg")) / (hi - lo)
        rec["bd"] = bd
        L.append(f"| {lo:g}-{hi:g} |" + "".join(cells) + f" {1e6 * bd:.4g} |")
        rate_tbl.append(rec)
    L.append("")
    res["rate_bands"] = rate_tbl

    # 4 ---- around the section
    L += ["## 4. Membrane energy by chordwise class and z band [mJ] (class from the 0.5 m slab frame; z >= 5 m)", ""]
    zb = [(5.0, 6.3), (6.3, 10.0), (10.0, 12.6), (12.6, 30.0), (30.0, 53.5), (53.5, 60.0), (60.0, 63.1)]
    L.append("| z band [m] | class |" + "".join(f" N{n} |" for n in a.ns) + " " + " ".join(f"N{p}->N{q} [%] |" for p, q in zip(a.ns[:-1], a.ns[1:], strict=True)))
    L.append("|---|---|" + "---|" * (len(a.ns) + len(a.ns) - 1))
    cls_all = {n: element_classes(data[n][1]["centroid"], data[n][1]["normal"]) for n in a.ns}
    by_class = {}
    for lo, hi in zb:
        for ci, cn in enumerate(CLASS_ORDER):
            vals = []
            for n in a.ns:
                c = data[n][1]["centroid"][:, 2]
                m = (c >= lo) & (c < hi) & (cls_all[n] == ci)
                vals.append(1e3 * float(data[n][1]["w_membrane"][m].sum()))
            by_class[f"{lo}-{hi}/{cn}"] = vals
            ch = [f"{100.0 * (vals[j + 1] / vals[j] - 1.0):+.1f}" if vals[j] > 0 else "n/a" for j in range(len(vals) - 1)]
            L.append(f"| {lo:g}-{hi:g} | {cn} | " + " | ".join(f"{v:.4g}" for v in vals) + " | " + " | ".join(ch) + " |")
    L.append("")
    res["energy_class_mJ"] = by_class

    # 5 ---- strain components
    L += ["## 5. Membrane strain components by z band (area-weighted RMS, 1e-6; ss = along the span in the element plane, cc = circumferential, sc = shear); cross-check against the Rust recovery", ""]
    sc = {}
    for n in a.ns:
        f = np.load(root / f"N{n}" / "fields.npz")
        el = data[n][1]
        sc[n] = surface_strains(f["coords"], f["u"][:, :3], el["corners"])
        rust = el["eps"]
        tr_m, tr_r = sc[n][:, 0] + sc[n][:, 1], rust[:, 0] + rust[:, 1]
        rad_m = np.sqrt(((sc[n][:, 0] - sc[n][:, 1]) / 2) ** 2 + (sc[n][:, 2] / 2) ** 2)
        rad_r = np.sqrt(((rust[:, 0] - rust[:, 1]) / 2) ** 2 + (rust[:, 2] / 2) ** 2)
        sig = np.sqrt(np.mean(rad_r**2))
        L.append(f"- N{n} cross-check: rms |trace(own) - trace(Rust)| / rms(Mohr radius of Rust) = {np.sqrt(np.mean((tr_m - tr_r) ** 2)) / sig:.3e}, rms |R(own) - R(Rust)| / rms R(Rust) = {np.sqrt(np.mean((rad_m - rad_r) ** 2)) / sig:.3e}")
    L.append("")
    L.append("| z band [m] | comp | " + " | ".join(f"N{n}" for n in a.ns) + " | " + " | ".join(f"N{p}->N{q} [%]" for p, q in zip(a.ns[:-1], a.ns[1:], strict=True)) + " |")
    L.append("|---|---|" + "---|" * (len(a.ns) + len(a.ns) - 1))
    sc_tbl = {}
    for lo, hi in [(4, 6.3), (6.3, 8), (8, 10), (10, 12.6), (12.6, 16), (16, 20), (20, 30), (30, 40), (40, 53.5)]:
        for ci, cn in enumerate(("ss", "cc", "sc")):
            vals = []
            for n in a.ns:
                c, ar = data[n][1]["centroid"][:, 2], data[n][1]["area"]
                m = (c >= lo) & (c < hi)
                vals.append(1e6 * float(np.sqrt(np.sum(ar[m] * sc[n][m, ci] ** 2) / np.sum(ar[m]))))
            sc_tbl[f"{lo}-{hi}/{cn}"] = vals
            ch = [f"{100.0 * (vals[j + 1] / vals[j] - 1.0):+.1f}" for j in range(len(vals) - 1)]
            L.append(f"| {lo:g}-{hi:g} | {cn} | " + " | ".join(f"{v:.4g}" for v in vals) + " | " + " | ".join(ch) + " |")
    L.append("")
    res["strain_rms_1e6"] = sc_tbl

    # 6 ---- S-7 sampling test
    L += ["## 6. Is the S-7 band mean a sampling of a steep function?  Ratio theta_FE / theta_beam over the 0.2-0.85 L band, profile of mesh P read at the production-ring z of mesh S", ""]
    lo_b, hi_b = 0.2 * L_BLADE, 0.85 * L_BLADE
    z_sets = {}
    for n in a.ns:
        z27 = np.array(data[n][0]["z27"], float)
        z_sets[n] = z27[(z27 >= 0.2 * z27.max()) & (z27 <= 0.85 * z27.max())]

    def ratio_at(p, zq):
        r = rr[p]
        return np.interp(zq, r["z"], np.deg2rad(r["theta_skin_deg"])) / np.interp(zq, r["z"], np.deg2rad(r["theta_beam_deg"]))

    L.append("| profile of \\ z set of | " + " | ".join(f"S N{n} ({len(z_sets[n])} rings)" for n in a.ns) + " | uniform 17 z | uniform 400 z |")
    L.append("|---|" + "---|" * (len(a.ns) + 2))
    mat = {}
    for pn in a.ns:
        row_v = [float(np.mean(ratio_at(pn, z_sets[sn]))) for sn in a.ns]
        zu17, zu400 = np.linspace(lo_b, hi_b, 17), np.linspace(lo_b, hi_b, 400)
        row_v += [float(np.mean(ratio_at(pn, zu17))), float(np.mean(ratio_at(pn, zu400)))]
        mat[pn] = row_v
        L.append(f"| P N{pn} | " + " | ".join(f"{v:.4f}" for v in row_v) + " |")
    L.append("")
    L.append("production-ring z in the band [m]: " + "; ".join(f"N{n}: " + ", ".join(f"{z:.1f}" for z in z_sets[n]) for n in a.ns))
    L.append("")
    L.append("S-7 as stored (production rings of each mesh, their own reading): " + ", ".join(f"N{n} {data[n][0]['s7_ratio_27_rings']:.4f}" for n in a.ns))
    dev = []
    for n in a.ns:
        z27 = np.array(data[n][0]["z27"], float)
        t27 = np.array(data[n][0]["theta27_deg"], float)
        m = (z27 >= 0.2 * z27.max()) & (z27 <= 0.85 * z27.max())
        dr = t27[m] / np.rad2deg(np.interp(z27[m], rr[n]["z"], np.deg2rad(rr[n]["theta_skin_deg"]))) - 1.0
        dev.append(f"N{n}: {100 * np.max(np.abs(dr)):.2f} % max, {100 * np.mean(np.abs(dr)):.2f} % mean")
    L.append("production-ring theta against the dense-ring profile interpolated at the same z (the estimator itself, same weights): " + "; ".join(dev))
    L.append("")
    res["sampling_matrix"] = mat

    # 7 ---- S-1 GJ by estimator
    L += ["## 7. S-1 static-torsion GJ per station, four section-rotation estimators on one displacement field (``l3xm_t23_s1gj.py``); band 0.2-0.85 L, ratio to the BeamDyn deck GJ", ""]
    s1 = {n: json.loads((root / f"N{n}" / "s1gj" / "result.json").read_text()) for n in a.ns if (root / f"N{n}" / "s1gj" / "result.json").exists()}
    if s1:
        ns1 = [n for n in a.ns if n in s1]
        L.append("| estimator | statistic | " + " | ".join(f"N{n}" for n in ns1) + " | " + " | ".join(f"N{p}->N{q} [%]" for p, q in zip(ns1[:-1], ns1[1:], strict=True)) + " |")
        L.append("|---|---|" + "---|" * (len(ns1) + len(ns1) - 1))
        s1_tbl = {}
        for k in ("box", "all", "affine", "dense"):
            for stat in ("mean", "median", "std", "NaN stations", "integral"):
                vals = []
                for n in ns1:
                    z = np.array(s1[n]["z"], float)
                    g = np.array(s1[n]["gj"][k], float)
                    gd = np.array(s1[n]["gj_deck"], float)
                    mid = (z > 0.2 * z.max()) & (z < 0.85 * z.max())
                    r = g[mid] / gd[mid]
                    if stat == "mean":
                        vals.append(float(np.nanmean(r)))
                    elif stat == "median":
                        vals.append(float(np.nanmedian(r)))
                    elif stat == "std":
                        vals.append(float(np.nanstd(r)))
                    elif stat == "NaN stations":
                        vals.append(float(np.isnan(r).sum()))
                    else:  # band-integrated compliance: sum dz / GJ against the deck (the estimator's own twist over the band)
                        zz, gg, dd = z[mid], g[mid], gd[mid]
                        okk = np.isfinite(gg)
                        vals.append(float(np.trapezoid(1.0 / dd[okk], zz[okk]) / np.trapezoid(1.0 / gg[okk], zz[okk])) if okk.sum() > 3 else float("nan"))
                s1_tbl[f"{k}/{stat}"] = vals
                ch = [f"{100.0 * (vals[j + 1] / vals[j] - 1.0):+.2f}" if vals[j] and np.isfinite(vals[j]) and stat != "NaN stations" else "n/a" for j in range(len(vals) - 1)]
                L.append(f"| {k} | {stat if stat != 'integral' else 'band integral GJ_eff/deck'} | " + " | ".join(f"{v:.4f}" for v in vals) + " | " + " | ".join(ch) + " |")
        L.append("")
        L.append("S-1 station z in the band [m]: " + ", ".join(f"{z:.1f}" for z in np.array(s1[ns1[0]]["z"])[(np.array(s1[ns1[0]]["z"]) > 0.2 * max(s1[ns1[0]]["z"])) & (np.array(s1[ns1[0]]["z"]) < 0.85 * max(s1[ns1[0]]["z"]))]))
        L.append("box reproduces the stored S-1 GJ (max rel): " + ", ".join(f"N{n} {s1[n]['gj_box_vs_s1_max_rel']:.1e}" for n in ns1) + "; box nodes per station at z < 14 m: " + "; ".join(f"N{n}: " + ",".join(str(b) for b, zz in zip(s1[n]["n_box_nodes"], s1[n]["z"], strict=True) if zz < 14) for n in ns1))
        res["s1gj"] = s1_tbl
        L.append("")

    # 8 ---- rigid in-plane diaphragms
    def dia_file(n):
        d = root / f"N{n}" / "diaphragm"
        return d / "result_skin.json" if (d / "result_skin.json").exists() else d / "result.json"

    dia = {n: json.loads(dia_file(n).read_text()) for n in a.ns if dia_file(n).exists()}
    if dia:
        nd = [n for n in a.ns if n in dia and "all" in dia[n]["variants"]]
        L += ["## 8. Rigid in-plane diaphragms (``l3xm_t23_diaphragm.py``): same mesh, same load; the section rotation is the reduced coordinate of the diaphragm ring (no estimator)", ""]
        L.append("| quantity | " + " | ".join(f"N{n}" for n in nd) + " | " + " | ".join(f"N{p}->N{q} [%]" for p, q in zip(nd[:-1], nd[1:], strict=True)) + " |")
        L.append("|---|" + "---|" * (len(nd) + len(nd) - 1))

        def row8(name, vals, fmt="{:.5g}"):
            ch = [f"{100.0 * (vals[j + 1] / vals[j] - 1.0):+.3f}" if vals[j] else "n/a" for j in range(len(vals) - 1)]
            L.append(f"| {name} | " + " | ".join(fmt.format(v) for v in vals) + " | " + " | ".join(ch) + " |")

        for var in ("base", "inboard", "all"):
            row8(f"W {var} [J]", [dia[n]["variants"][var]["W_J"] if var in dia[n]["variants"] else float("nan") for n in nd])
        tbl8 = {}
        for zz, var in ((12.6, "inboard"), (20.0, "inboard"), (30.0, "inboard"), (30.0, "all"), (40.0, "all"), (50.0, "all"), (53.5, "all")):
            vals_d, vals_b = [], []
            for n in nd:
                v = dia[n]["variants"].get(var)
                if v is None:
                    vals_d.append(float("nan"))
                    vals_b.append(float("nan"))
                    continue
                th = np.array(v["theta_rad"], float)
                zg = np.array(dia[n]["z_grid"], float)
                okk = np.isfinite(th)
                vals_d.append(float(np.interp(zz, zg[okk], th[okk])))
                vals_b.append(theta_at(rr[n], zz) if n in rr else float("nan"))
            tbl8[f"{var}@{zz}"] = vals_d
            row8(f"theta diaphragms ({var}) at z = {zz} m [1e-5 rad]", [1e5 * v for v in vals_d], "{:.4f}")
            row8("  same z, base skin-weighted ring reading [1e-5 rad]", [1e5 * v for v in vals_b], "{:.4f}")
            row8(f"  BeamDyn deck at z = {zz} m [1e-5 rad]", [1e5 * theta_at(rr[n], zz, "theta_beam_deg") for n in nd], "{:.4f}")
        s7d = []
        for n in nd:
            z27 = np.array(data[n][0]["z27"], float)
            zq = z27[(z27 >= 0.2 * z27.max()) & (z27 <= 0.85 * z27.max())]
            th = np.array(dia[n]["variants"]["all"]["theta_rad"], float)
            zg = np.array(dia[n]["z_grid"], float)
            okk = np.isfinite(th)
            bq = np.interp(zq, rr[n]["z"], np.deg2rad(rr[n]["theta_beam_deg"]))
            s7d.append(float(np.mean(np.interp(zq, zg[okk], th[okk]) / bq)))
        row8("S-7 band mean theta / theta_beam with diaphragms at 2, 3, ... 62 m (production-ring z of each N, 0.2-0.85 L)", s7d, "{:.4f}")
        res["s7_ratio_all_diaphragms"] = s7d
        L.append("")
        res["diaphragm_theta"] = tbl8
        res["diaphragm_W"] = {n: {k: v["W_J"] for k, v in dia[n]["variants"].items()} for n in dia}
        L.append("")

    # 9 ---- zone-localised diaphragms, skin-weighted readings
    dz = {n: json.loads((root / f"N{n}" / "diaphragm" / "result_skin.json").read_text()) for n in a.ns if (root / f"N{n}" / "diaphragm" / "result_skin.json").exists()}
    if dz:
        n9 = [n for n in a.ns if n in dz]
        L += ["## 9. Diaphragms by zone, twist read by the S-7 estimator (skin-weighted ``ring_section_rotation``) at fixed rings (``l3xm_t23_diaphragm.py``, ``result_skin.json``)", ""]
        variants = ["base", "z2-9", "z9-13", "z13-30", "inboard", "all"]
        rz = dz[n9[0]]["read_z"]
        res["zone_diaphragms"] = {}
        for ir, zq in enumerate(rz):
            L.append(f"**reading ring z = {zq:g} m** (theta [1e-5 rad]; ring z per N: " + ", ".join(f"N{n} {dz[n]['variants']['base']['skin_readings'][ir]['z_ring']:.2f}" for n in n9) + ")")
            L.append("")
            L.append("| variant | " + " | ".join(f"N{n}" for n in n9) + " | " + " | ".join(f"N{p}->N{q} [%]" for p, q in zip(n9[:-1], n9[1:], strict=True)) + " |")
            L.append("|---|" + "---|" * (len(n9) + len(n9) - 1))
            for var in variants:
                vals = []
                for n in n9:
                    v = dz[n]["variants"].get(var)
                    r = None if v is None else v["skin_readings"][ir]
                    vals.append(float("nan") if r is None or r["theta_rad"] is None else 1e5 * r["theta_rad"])
                res["zone_diaphragms"][f"{var}@{zq:g}"] = vals
                ch = [f"{100.0 * (vals[j + 1] / vals[j] - 1.0):+.2f}" if np.isfinite(vals[j]) and np.isfinite(vals[j + 1]) and vals[j] else "n/a" for j in range(len(vals) - 1)]
                L.append(f"| {var} | " + " | ".join(f"{v:.4f}" for v in vals) + " | " + " | ".join(ch) + " |")
            L.append("")
        L.append("W [J] per variant: " + "; ".join(f"{var}: " + ", ".join(f"N{n} {dz[n]['variants'][var]['W_J']:.4f}" for n in n9 if var in dz[n]["variants"]) for var in variants))
        L.append("")

    # 10 ---- local hot spots
    L += ["## 10. Local strain concentrations (hottest membrane-energy element in 9-13 m and the largest hoop strain below 53.5 m), by N", ""]
    L.append("| N | element area [m2] | energy in 9-13 m [mJ] | hottest element: z, (x, y) [m] | h [mm] | E [mJ] | cc [1e-6] | top-5 sum [mJ] | max abs cc below 53.5 m [1e-6] at z, (x, y), h [mm] |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    hot = {}
    for n in a.ns:
        el = data[n][1]
        f = np.load(root / f"N{n}" / "fields.npz")
        scn = sc[n] if n in sc else surface_strains(f["coords"], f["u"][:, :3], el["corners"])
        c, w, h_el = el["centroid"], el["w_membrane"], el["h"]
        idx = np.nonzero((c[:, 2] > 9) & (c[:, 2] < 13))[0]
        k = idx[np.argmax(w[idx])]
        top5 = idx[np.argsort(-w[idx])][:5]
        kk = int(np.argmax(np.where(c[:, 2] < 53.5, np.abs(scn[:, 1]), 0.0)))
        hot[n] = {"E9_13_mJ": 1e3 * float(w[idx].sum()), "hot_E_mJ": 1e3 * float(w[k]), "hot_cc": 1e6 * float(scn[k, 1]), "max_abs_cc": 1e6 * float(abs(scn[kk, 1]))}
        L.append(f"| {n} | {el['area'][k]:.4f} | {1e3 * w[idx].sum():.1f} | {c[k, 2]:.2f}, ({c[k, 0]:.2f}, {c[k, 1]:.2f}) | {1e3 * h_el[k]:.1f} | {1e3 * w[k]:.2f} | {1e6 * scn[k, 1]:.0f} | {1e3 * w[top5].sum():.1f} | {1e6 * abs(scn[kk, 1]):.0f} at {c[kk, 2]:.2f}, ({c[kk, 0]:.2f}, {c[kk, 1]:.2f}), {1e3 * h_el[kk]:.1f} |")
    L.append("")
    res["hot_spots"] = hot
    out = Path(a.out)
    out.write_text("\n".join(L) + "\n")
    (out.with_suffix(".json")).write_text(json.dumps(res, indent=1) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
