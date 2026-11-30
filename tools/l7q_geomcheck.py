"""T73 / S49: geometry equivalence of the true-loft solid and the shell (same yaml, same geometry code).

Shell: gmsh chord-scaled N<N> mesh (``tests.support.v2_blade.build_v2_blade``, skin_reference 'oml' and 'mid'; cached arrays).  Solid: the mesh directory built by ``tools/l7q_loft.py`` (``geom.npz`` = every node at every level,
``meta.json``).  Both are compared with ONE reference, the yaml section at the ring's span position (``l7q_geom.Lev``: the ``skin_points`` curve, layers, web chart lines):

  (1) outer surface: in-plane distance of every OML node of the shell rings (and of the solid levels, incl. their curved edge mids; and the solid's vertical mid nodes at the half levels) to the yaml OML curve of the
      section, and the out-of-plane residual to the section plane z = a + c y;
  (2) ply positions: distance of every MID-SURFACE skin node of the shell rings to the stack mid-line of the solid layup at the same z (P(s) + D_tot(s)/2 n_in(s), D_tot = the cumulative ply thickness of the cell
      at that z, the very depth the solid's ply interfaces are placed at), over the skin away from the TE band, and the thickness law of the stack: shell laminate thickness (2 x |mid-surface offset|) against the
      solid cell depth at the node's s;
  (3) webs: perpendicular distance of the shell web nodes to the yaml web chart line (web A-B) and the same for the solid's web core nodes.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l7q_geomcheck.py <N> <solid-dir> <z1,z2,...> <out.txt>
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7q_geom as G  # noqa: E402
import l7q_loft as LF  # noqa: E402
from l7l_rings import mesh_rings, skin_wall_edges  # noqa: E402
from tests.support.v2_blade import build_v2_blade  # noqa: E402


def dist_to_curve(P, xy):
    """In-plane distance from points P (n, 2) to the dense polyline ``xy``."""
    a, b = xy[:-1], xy[1:]
    d = b - a
    L2 = (d * d).sum(1)
    out = np.empty(len(P))
    for i, p in enumerate(P):
        t = np.clip(((p - a) * d).sum(1) / np.where(L2 > 0, L2, 1), 0, 1)
        q = a + t[:, None] * d
        out[i] = np.sqrt(((p - q) ** 2).sum(1).min())
    return out


def main():
    N = int(sys.argv[1])
    sdir = Path(sys.argv[2])
    zs_req = [float(x) for x in sys.argv[3].split(",")]
    out = open(sys.argv[4], "w")

    def pr(*a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True)
        out.write(s + "\n")

    pv = G.Prov()
    meshes = {}
    for ref in ("oml", "mid"):
        m, _props = build_v2_blade(0.25, skin_reference=ref, mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=N)
        meshes[ref] = m
    mo, mm = meshes["oml"], meshes["mid"]
    Xo, Xm = np.asarray(mo.coords_array, float), np.asarray(mm.coords_array, float)
    pr(f"shell N{N}: nodes {mo.node_count}, elements {mo.elements_count}; cache key {(getattr(mo, 'v2_info', {}) or {}).get('cache_key', '?')[:16]} (oml) / {(getattr(mm, 'v2_info', {}) or {}).get('cache_key', '?')[:16]} (mid)")
    skin = np.unique(skin_wall_edges(mo))
    web_nodes = None
    try:
        web_nodes = np.array([mo.node_id_to_index[i] for i in mo.get_node_set("allWebNods").node_ids])
    except Exception as ex:  # noqa: BLE001
        pr("no allWebNods:", ex)
    rings = mesh_rings(mo)
    zb = np.array([Xo[r, 2].mean() for r in rings])
    meta = json.load(open(sdir / "meta.json"))
    gz = np.load(sdir / "geom.npz")
    X3, zlev = gz["X3"], gz["zs"]
    nz = len(zlev) - 1
    ntot = {"oml": [], "mid": [], "web": []}
    pr("\n(1) OML: shell ring nodes (skin_reference oml) -> yaml OML curve at the ring zbar; z residual to the section plane")
    for z in zs_req:
        k = int(np.argmin(np.abs(zb - z)))
        ring = rings[k]
        sk = ring[np.isin(ring, skin)]
        lev = pv.lev(float(zb[k]))
        d = dist_to_curve(Xo[sk, :2], lev.xy_dense)
        zr = Xo[sk, 2] - (lev.za + lev.zc * Xo[sk, 1])
        # node-wise: the section of the node's own span position (z = za(zn) + zc(zn) y solved by one Newton step)
        dn = np.zeros(len(sk))
        for i, nd in enumerate(sk):
            x, y, zz = Xo[nd]
            l0 = pv.lev(float(zz))
            zn = zz - (l0.za + l0.zc * y - zz) * 1.0
            ln = pv.lev(float(zn))
            dn[i] = dist_to_curve(np.array([[x, y]]), ln.xy_dense)[0]
        pr(f"  ring z {zb[k]:.3f} ({len(sk)} skin nodes): in-plane distance to the section at the ring zbar max {d.max() * 1e3:.3f} mm; to the section of each node's own span position max {dn.max() * 1e3:.3f} mm "
           f"rms {np.sqrt((dn ** 2).mean()) * 1e3:.3f} mm (z of the ring nodes spans {np.ptp(Xo[sk, 2]) * 1e3:.1f} mm)")
        ntot["oml"].append(dn.max())
    pr("  solid: nodes of the OML (level corner nodes at depth 0 and the curved edge mids) of every level and the vertical mid nodes at the half levels -> yaml OML at that z")
    N2 = meta["N2"]
    oml_ids = np.array(meta["oml_ids"])
    dmax_lv, dmax_mid = 0.0, 0.0
    for k in range(0, nz + 1, max(1, (nz + 1) // 13)):
        lev = pv.lev(float(zlev[k]))
        d = dist_to_curve(X3[k, oml_ids, :2], lev.xy_dense)
        dmax_lv = max(dmax_lv, d.max())
    for k in range(0, nz, max(1, nz // 13)):
        zm = 0.5 * (zlev[k] + zlev[k + 1])
        lev = pv.lev(float(zm))
        mid = 0.5 * (X3[k, oml_ids, :2] + X3[k + 1, oml_ids, :2])
        d = dist_to_curve(mid, lev.xy_dense)
        dmax_mid = max(dmax_mid, d.max())
    pr(f"  solid level OML nodes: max {dmax_lv * 1e3:.4f} mm (13 sampled levels); half-level (vertical mid) OML nodes: max {dmax_mid * 1e3:.4f} mm (loft interpolation error)")
    pr("\n(2) ply positions: shell mid-surface skin nodes -> stack mid-line of the solid layup at the same z (excluding the TE band arcs)")
    for z in zs_req:
        k = int(np.argmin(np.abs(zb - z)))
        ring = rings[k]
        sk = ring[np.isin(ring, skin)]
        lev = pv.lev(float(zb[k]))
        s = np.linspace(0, 1, 20001)
        Dt = np.array([lev.depth_total(x) for x in s])
        mid = lev.P(s) + 0.5 * Dt[:, None] * lev.normal_in(s)
        keep = (lev.arc_at(s) > 0.30) & (lev.arc_at(s) < lev.per - 0.30)
        pts = Xm[sk, :2]
        # nearest solid mid-line sample (dense samples: 0.4 mm apart); the web-junction nodes lie off the skin mid-line and are excluded by a 0.05 m gate
        dd = np.sqrt(((pts[:, None, :] - mid[keep][None, :, :]) ** 2).sum(2))
        j = dd.argmin(1)
        dmin = dd.min(1)
        arcs_n = lev.arc_at(lev.s_dense[np.argmin(((lev.xy_dense[None, ::10, :] - pts[:, None, :]) ** 2).sum(2), axis=1) * 10])
        bnd_arc = lev.arc_at(np.array(lev.bounds))
        dbnd = np.abs(arcs_n[:, None] - bnd_arc[None, :]).min(1)
        gate = (dmin < 0.05) & (dbnd > 0.04) & (arcs_n > 0.30) & (arcs_n < lev.per - 0.30)  # nodes in a cell interior (> 4 cm of arc from a laminate step), on the skin
        # shell laminate thickness: 2 |offset OML - mid| along the normal ~ distance OML node -> mid node of the same node index
        h_sh = 2.0 * np.linalg.norm(Xo[sk] - Xm[sk], axis=1)
        h_so = Dt[keep][j]
        pr(f"  ring z {zb[k]:.3f}: interior nodes: mid-node -> solid mid-line max {dmin[gate].max() * 1e3:.2f} mm rms {np.sqrt((dmin[gate] ** 2).mean()) * 1e3:.2f} mm ({int(gate.sum())}/{len(sk)} nodes); "
           f"laminate thickness shell 2|offset| vs solid D_tot: mean |dh| {np.abs(h_sh[gate] - h_so[gate]).mean() * 1e3:.2f} mm, max {np.abs(h_sh[gate] - h_so[gate]).max() * 1e3:.2f} mm (mean h {h_so[gate].mean() * 1e3:.1f} mm)")
        ntot["mid"].append(dmin[gate].max())
    pr("\n(3) webs: shell web nodes -> yaml web chart line (perpendicular), solid web core mid nodes -> same line")
    for z in zs_req:
        k = int(np.argmin(np.abs(zb - z)))
        ring = rings[k]
        wn = ring[~np.isin(ring, skin)] if web_nodes is None else ring[np.isin(ring, web_nodes) & ~np.isin(ring, skin)]
        lev = pv.lev(float(zb[k]))
        dw = []
        for p in Xm[wn, :2]:
            best = 1e9
            for w in lev.webs:
                u, wd, ln = LF.web_axes(w)
                t = (p - w["A"]) @ u
                if -0.02 <= t <= ln + 0.02:
                    best = min(best, abs((p - w["A"]) @ wd))
            dw.append(best)
        dw = np.array([x for x in dw if x < 1e8])
        pr(f"  ring z {zb[k]:.3f}: {len(dw)} web nodes: perpendicular distance to the chart line max {dw.max() * 1e3:.3f} mm rms {np.sqrt((dw ** 2).mean()) * 1e3:.3f} mm")
        ntot["web"].append(dw.max())
    # solid webs: interior web-grid nodes of the plane levels -> lam offsets of the yaml web laminate (rebuilt template of the solid)
    ar = meta["args"]
    R = pv.lev(float(ar["zref"]))
    T = LF.build_template(R, ar["hchord"] * R.chord, ar["tmax"], ar.get("web_mode", "bonded"))
    dws, dcore = 0.0, 0.0
    for ks, pl in meta["planes"].items():
        k = int(ks)
        lev = pv.lev(float(pl["z_nom"]))
        xyk = np.array(pl["xy"])
        for wd_ in T.webs:
            w = lev.webs[wd_["wi"]]
            u, wdn, ln = LF.web_axes(w)
            lam = np.array(LF.web_lams(lev, wd_, w))
            mids = {}
            for q in range(wd_["Q"]):
                for j in range(1, wd_["J"]):
                    nid_ = T.nid[("web", wd_["wi"], j, q)]
                    sd_ = float((xyk[nid_] - w["A"]) @ wdn)
                    dws = max(dws, abs(sd_ - lam[q]))
                    mids.setdefault(j, {})[q] = sd_
            for j, dq in mids.items():
                c = [q for q in range(wd_["Q"]) if abs(lam[q]) < 1e-12 or True]
                nq = wd_["Q"]
                if nq >= 4:
                    dcore = max(dcore, abs(0.5 * (dq[wd_["nsub"][0]] + dq[wd_["nsub"][0] + wd_["nsub"][1]])))
    pr(f"  solid web-grid nodes at the printed planes: perpendicular offset from the chart line vs the yaml lam offsets: max {dws * 1e3:.4f} mm; web core mid-line (average of the two core lam lines) from the chart line: max {dcore * 1e3:.4f} mm")
    pr("\n(summary) max OML distance shell %.3f mm, solid %.4f mm; shell mid-surface vs solid stack mid-line max %.2f mm; shell web nodes to the chart line max %.3f mm" %
       (max(ntot["oml"]) * 1e3, dmax_lv * 1e3, max(ntot["mid"]) * 1e3, max(ntot["web"]) * 1e3))
    out.close()


if __name__ == "__main__":
    main()
