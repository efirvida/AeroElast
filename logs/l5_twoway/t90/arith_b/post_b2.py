"""T90b after the job, part 2: G-2' and G-1' (README_b.md section 3): the T79 functions fed SONATA's REAL outline (CBM.BoundaryBSplineLst, unit-chord frame) instead of the replica blend.
Orientation of the real outline (mirror, start, sense) is fixed by the best Hausdorff match to the replica outline in the T79 frame, not by any stiffness."""
import json, os, sys
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
sys.path.insert(0, str(REPO / "tools")); sys.path.insert(0, str(HERE.parent / "arith"))
import l5tw_t90_blend as TB90
import t90_common as C
from t90_common import S, Y, TB

OUT = REPO / "logs/l5_twoway/t90/sonata"; TAB = Path(os.environ["SCRATCH"]) / "l5_twoway/t90"
blade = C.load_blade()
spec = blade.raw["components"]["blade"]["outer_shape"]["airfoils"]
pos = [s["spanwise_position"] for s in spec]; names = [s["name"] for s in spec]
S0 = TB.load(C.STYLE0)
oA, oB = C.load_json(OUT / "outline_A.json"), C.load_json(OUT / "outline_B.json")
mat_adh = next(m for m in blade.mats.values() if m.name.lower() == "adhesive")
lines = []
def P(s=""):
    lines.append(s); print(s)

def master(name, resampled):
    xy = C._yaml_airfoil(blade, name)
    if resampled:
        xy, _ = TB90.resample_master(xy, 201, 100); xy[:, 1] -= (xy[0, 1] + xy[-1, 1]) / 2.0
    return xy

def replica(eta, resampled):
    if eta in pos: return master(names[pos.index(eta)], resampled)
    mi = int(np.argmin([abs(p - eta) for p in pos])); iv = (mi, mi + 1) if eta > pos[mi] else (mi - 1, mi)
    k = (eta - pos[iv[0]]) / (pos[iv[1]] - pos[iv[0]])
    return TB90.index_blend(master(names[iv[0]], resampled), master(names[iv[1]], resampled), k)

def t79_orient(unit_xy, ref_t79):
    """The real unit-chord outline in the T79 convention (TE suction -> LE -> TE pressure, h > 0 first leg), as a (N_GRID, 2) arc-fraction grid; mirror chosen by Hausdorff to `ref_t79`."""
    best = None
    for mirror in (1.0, -1.0):
        q = unit_xy * np.array([1.0, mirror])
        # start at the TE corner with the larger y, run along the leg whose mean y is positive
        i0 = int(np.argmax(q[:, 0] - 1e3 * (q[:, 1] < 0)))
        q = np.roll(q, -i0, axis=0)
        k = int(np.argmin(q[:, 0]))
        if q[: k + 1, 1].mean() < 0: q = np.vstack([q[:1], q[1:][::-1]])
        q = q[np.r_[True, np.hypot(*np.diff(q, axis=0).T) > 1e-9]]  # the curve joins repeat a sample
        t = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(q, axis=0).T))])
        g = CubicSpline(t / t[-1], q, bc_type="natural")(np.linspace(0, 1, Y.N_GRID))
        h = TB90.hausdorff(g, ref_t79)
        if best is None or h < best[0]: best = (h, mirror, g)
    return best

res = {}
for tag, outl, tabdir in (("A", oA, "tables_A"), ("B", oB, "tables_B")):
    P(f"\n## {tag}: SONATA's real outline through the T79 functions")
    for eta in C.ETAS4:
        key = f"{eta:.6f}"; rec = outl["stations"][key]
        xy, chord = TB90.unit_chord_frame(np.asarray(rec["outline"]))
        rep_list = replica(eta, tag == "B")
        ref_t79 = C.to_unit_grid(rep_list, True)
        rep_unit, _ = TB90.unit_chord_frame(rep_list)
        haus = min(TB90.hausdorff(xy, rep_unit), TB90.hausdorff(xy * np.array([1, -1.0]), rep_unit))
        hm, mirror, unit = t79_orient(xy, ref_t79)
        st = C.station_with(blade, eta, unit)
        a = C.values(C.integrate(st))
        stk, ext, _ = C.trimmed_stacks(blade, st, eta)
        sec = C.integrate(st, stk)
        # adhesive wedge from SONATA's own stored adhesive cell area (as T90 step1, lumped)
        first, last = st.outline.point_at_s(0.0), st.outline.point_at_s(st.outline.perimeter)
        c_te = 0.5 * (first[0] + last[0]); s_ext = ext * st.outline.perimeter
        c_ext = 0.5 * (st.outline.point_at_s(s_ext)[0] + st.outline.point_at_s(st.outline.perimeter - s_ext)[0]); c_w = c_te - 0.4 * (c_te - c_ext)
        h_w = 0.5 * (st.outline.point_at_s(s_ext)[1] + st.outline.point_at_s(st.outline.perimeter - s_ext)[1])
        A_w = rec["areas"]["adhesive"]
        sec.EA += mat_adh.E1 * A_w; sec.S_c += mat_adh.E1 * A_w * c_w; sec.S_h += mat_adh.E1 * A_w * h_w; sec.I_cc += mat_adh.E1 * A_w * c_w**2; sec.I_hh += mat_adh.E1 * A_w * h_w**2; sec.I_ch += mat_adh.E1 * A_w * c_w * h_w
        sec.mass += mat_adh.rho * A_w; sec.M_c += mat_adh.rho * A_w * c_w; sec.M_h += mat_adh.rho * A_w * h_w
        bw = C.values(sec)
        K, M = [np.asarray(x) for x in ((S0["K"][C.idx(S0, eta)], S0["M"][C.idx(S0, eta)]) if tag == "A" else (None, None))] if tag == "A" else (None, None)
        if tag == "B":
            import twist_p1 as tp
            st_, k_, m_ = tp.parse_blade(TAB / tabdir / f"eta_{eta:.6f}" / "IEA-15-240-RWT_BeamDyn_Blade.dat"); K, M = k_[0], m_[0]
        sm = {"flap": K[4, 4], "edge": K[3, 3], "EA": K[2, 2], "mass": M[0, 0], "offset_c": K[3, 2] / K[2, 2], "offset_h": K[4, 2] / K[2, 2], "mass_c": -M[0, 5] / M[0, 0], "mass_h": -M[1, 5] / M[0, 0]}
        P(f"eta {eta:.2f}: Hausdorff(replica outline, real outline) = {haus:.5f} chord (unit-chord frame, best mirror); orientation Hausdorff in the T79 grid {hm:.5f}, mirror {mirror:+.0f}; chord real {chord:.4f} m vs yaml {st.chord:.4f} m")
        P(f"   T79 on the real outline (untrimmed a / + trim + wedge DBw) vs SONATA {tag}: flap {a['flap'] / sm['flap']:.4f} / {bw['flap'] / sm['flap']:.4f}; edge {a['edge'] / sm['edge']:.4f} / {bw['edge'] / sm['edge']:.4f}; EA {a['EA'] / sm['EA']:.4f} / {bw['EA'] / sm['EA']:.4f}; mass {a['mass'] / sm['mass']:.4f} / {bw['mass'] / sm['mass']:.4f}  (T79 / SONATA)")
        offs = {}
        for q, kk in (("offset_c", "offset_c"), ("offset_h", "offset_h"), ("mass_c", "mass_c"), ("mass_h", "mass_h")):
            va = a[kk] if q.startswith("offset") else a[q]; vb = bw[kk] if q.startswith("offset") else bw[q]
            offs[q] = (sm[q], va, vb)
        P("   offsets [m] (SONATA | T79 a | T79 DBw | |a-S| | |DBw-S|): " + "; ".join(f"{q} {v[0]:+.4f} | {v[1]:+.4f} | {v[2]:+.4f} | {abs(v[1] - v[0]):.4f} | {abs(v[2] - v[0]):.4f}" for q, v in offs.items()))
        # G-1': per-material areas, T79 trimmed stacks on the real outline against SONATA's real cell areas
        sa = rec["areas"]
        tr = dict(sec.area_by_name)
        P("   G-1' areas (SONATA | T79 untrimmed | T79 trimmed | (S-trim)/trim): " + "; ".join(f"{m} {sa[m]:.5f} | {a['area_by_name'].get(m, 0):.5f} | {tr.get(m, 0):.5f} | {100 * (sa[m] / max(tr.get(m, 1e-12), 1e-12) - 1):+.2f} %" for m in ("Gelcoat", "glass_triax", "glass_uni", "CarbonUD", "medium_density_foam", "glass_biax")))
        res[(tag, eta)] = {"haus": haus, "a": {k: a[k] for k in ("flap", "edge", "EA", "mass")}, "DBw": {k: bw[k] for k in ("flap", "edge", "EA", "mass")}, "sonata": {k: float(v) for k, v in sm.items()}, "offs": {k: list(map(float, v)) for k, v in offs.items()}}
json.dump({f"{k[0]}_{k[1]:.2f}": v for k, v in res.items()}, open(HERE / "post_b2.json", "w"), indent=1, default=float)
(HERE / "post_b2.md").write_text("\n".join(lines) + "\n")
