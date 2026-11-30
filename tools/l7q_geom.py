"""T73 / S49: geometry provider of the TRUE yaml loft (windIO v2 topology, the source the shell mesher is built from).

``Prov`` reads the official yaml ONCE (``Blade.windio2_topology``, read-only import of the repo geometry code) and returns, for a span position z, a ``Lev`` (one section of the loft):
  * the OML curve ``P(s)`` (the xy of ``topo.skin_points(eta, s)``, the very call the shell mesher makes) and the PLANE of the section z = a + c y (the sections are exactly planar,
    tilted by the prebend slope c = dy/dz: 0.025 at z 55, 0.050 at z 70, 0.065 at z 85; residual 1e-13 m) so the 3D OML node is exactly the ``skin_points`` point;
  * the RAW skin cells (no merging of equal neighbouring stacks, so the cell count is the same at every z of the loft), cumulative ply depths per cell, the web ends and layers;
  * the TE helpers (normal-ray partner of an SS point on the opposite surface, vectorised) used by the TE band of the solid.
The ply stacks grow INWARD from the OML along the normal (``MappedStack.reference == "outer_mold_line"``), like the shell's ply stack before the mid-surface inset.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l7q_geom.py scan   (topology scan along z)
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

REPO = Path(__file__).resolve().parents[1]
YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
R_BLADE = 117.0


class Lev:
    """One section of the loft at span position z (eta = z / 117)."""

    def __init__(self, prov, z):
        self.z_nom = z
        eta = z / R_BLADE
        topo = prov.topo
        sec = topo.section(eta)
        sd = np.linspace(0.0, 1.0, 20001)
        p3 = np.asarray(topo.skin_points(eta, sd), float)
        self.p3 = p3
        xy = p3[:, :2]
        A = np.c_[np.ones(len(p3)), p3[:, 0], p3[:, 1]]
        co, *_ = np.linalg.lstsq(A, p3[:, 2], rcond=None)
        assert np.abs(p3[:, 2] - A @ co).max() < 1e-9, "section not planar"
        self.za, self.zc = float(co[0]), float(co[2])  # z = za + zc * y   (zb = coefficient of x is 0 to 1e-17)
        assert abs(co[1]) < 1e-9
        self.s_dense, self.xy_dense = sd, xy
        self._cs = CubicSpline(sd, xy)
        seg = np.linalg.norm(np.diff(xy, axis=0), axis=1)
        self.arc = np.concatenate([[0.0], np.cumsum(seg)])
        area2 = np.sum(xy[:-1, 0] * xy[1:, 1] - xy[1:, 0] * xy[:-1, 1])
        self.ccw = area2 > 0
        self.per = float(self.arc[-1])
        # cells (raw): bounds, per-cell materials and cumulative depths
        self.bounds = [float(c.nd_bounds[0]) for c in sec.skin_cells] + [float(sec.skin_cells[-1].nd_bounds[1])]
        self.cell_mats = [[l.material_name for l in c.layers] for c in sec.skin_cells]
        self.cell_t = [[float(l.thickness_m) for l in c.layers] for c in sec.skin_cells]
        self.cell_cum = [np.concatenate([[0.0], np.cumsum(t)]) for t in self.cell_t]
        for c in sec.skin_cells:
            for l in c.layers:
                prov.mats.setdefault(l.material_name, prov.mprop(l.material))
        self.le = xy[np.argmax(np.linalg.norm(xy - xy[0], axis=1))]
        self.te = xy[0]
        self.chord = float(np.linalg.norm(self.le - self.te))
        self.webs = []
        wc = {c.surface: c for c in sec.web_cells}
        for name, (pa, pb) in sec.webs:
            lay = []
            for l in wc[name].layers:
                prov.mats.setdefault(l.material_name, prov.mprop(l.material))
                lay.append((l.material_name, float(l.thickness_m)))
            self.webs.append({"name": name, "A": np.array(pa.xyz[:2]), "B": np.array(pb.xyz[:2]), "sA": float(pa.nd_arc), "sB": float(pb.nd_arc), "layers": lay,
                              "le_dir": self.le - self.te})
        self.mats = prov.mats

    # -- curve ---------------------------------------------------------------------------------------------------------------------------------------------------------------
    def P(self, s):
        return self._cs(s)

    def tangent(self, s):
        t = self._cs(s, 1)
        return t / np.linalg.norm(t, axis=-1, keepdims=True)

    def normal_in(self, s):
        t = self.tangent(s)
        n = np.stack([-t[..., 1], t[..., 0]], axis=-1)
        return n if self.ccw else -n

    def arc_at(self, s):
        return np.interp(s, self.s_dense, self.arc)

    def s_at_arc(self, a):
        return np.interp(a, self.arc, self.s_dense)

    def cell_index(self, s):
        i = int(np.searchsorted(self.bounds, s, side="right") - 1)
        return min(max(i, 0), len(self.bounds) - 2)

    def depth_total(self, s):
        return float(self.cell_cum[self.cell_index(s)][-1])

    def z_of(self, y):
        return self.za + self.zc * y

    def ray_partner(self, s_arr):
        """Vectorised normal ray of SS points s (inward normal): hit point Q on the opposite OML, distance, partner s.  Ray: P + t u, t > 1e-6; first crossing of the OML polyline."""
        s_arr = np.atleast_1d(np.asarray(s_arr, float))
        xy = self.xy_dense
        a, b = xy[:-1], xy[1:]
        d = b - a
        out = []
        for s in s_arr:
            Pp, u = self.P(s), self.normal_in(s)
            # solve Pp + t u = a + r d  -> [u, -d] [t r]^T = a - Pp
            det = u[0] * (-d[:, 1]) - (-d[:, 0]) * u[1]
            rhs = a - Pp
            with np.errstate(divide="ignore", invalid="ignore"):
                t = (rhs[:, 0] * (-d[:, 1]) - (-d[:, 0]) * rhs[:, 1]) / det
                r = (u[0] * rhs[:, 1] - u[1] * rhs[:, 0]) / det
            ok = (t > 1e-6) & (r >= 0) & (r <= 1) & np.isfinite(t)
            if not ok.any():
                out.append((None, np.nan, np.nan))
                continue
            i = np.where(ok)[0][np.argmin(t[ok])]
            q = a[i] + r[i] * d[i]
            sq = self.s_dense[i] + r[i] * (self.s_dense[i + 1] - self.s_dense[i])
            out.append((q, float(t[i]), float(sq)))
        return out


class Prov:
    def __init__(self, yaml_path=YAML):
        from aeroelast.models.blade.numad.objects.blade import Blade

        b = Blade()
        b.read_yaml(str(yaml_path))
        self.topo = b.windio2_topology
        self.mats = {}
        self.yaml = yaml_path
        import yaml as _y

        self._ym = {m["name"]: m for m in _y.safe_load(open(yaml_path))["materials"]}
        if "adhesive" in self._ym:
            self.mats["adhesive"] = self.mprop(self._ym["adhesive"])

    @staticmethod
    def mprop(m):
        E = m["E"]
        if np.ndim(E) == 0:
            return {"E": float(E), "nu": float(m["nu"]), "G": float(m["G"]) if "G" in m else float(E) / (2 * (1 + float(m["nu"])))}
        return {"E": tuple(float(v) for v in E), "nu": tuple(float(v) for v in m["nu"]), "G": tuple(float(v) for v in m["G"])}

    def lev(self, z):
        return Lev(self, z)


def scan(z0, z1, dz):
    pv = Prov()
    prev = None
    print("z   ncell  nweb  signature-hash  bounds[1..4]  tot-depth-cells(0,1,2) chord  plane(za,zc)")
    for z in np.arange(z0, z1 + 1e-9, dz):
        lv = pv.lev(float(z))
        sig = (tuple(tuple(m) for m in lv.cell_mats), tuple((w["name"], tuple(m for m, _ in w["layers"])) for w in lv.webs))
        h = hash(sig) % 10**5
        tot = [round(float(c[-1]), 4) for c in lv.cell_cum[:3]]
        print(f"{z:6.2f} {len(lv.cell_mats):3d} {len(lv.webs)} {h:5d} {'CHANGED' if prev is not None and h != prev else '       '} {np.round(lv.bounds[1:5], 4).tolist()} {tot} {lv.chord:.3f} ({lv.za:.3f},{lv.zc:.4f})", flush=True)
        prev = h


if __name__ == "__main__":
    if sys.argv[1] == "scan":
        scan(float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]))
