"""L3 v2 closure T25: does the S-1 EI extractor return the exact EI of a prismatic tube?  (l3-v2-closure.md L31)

The S-1 static-response extractor reads the blade's EI_flap ~4 % below both the thin-wall section integral and the
blade's own global response (B of the BeamDyn decomposition), and the box fit does not change it.  If the extractor is
exact on a prismatic thin-walled tube, the error comes from what the blade has and the tube does not (taper, twist,
pre-bend, short bays, ply stacks); if it is not, the method itself is biased and the bias is measured here.

Tube: the rectangular tube of ``tools/diagnose_s1_gj_tube.py`` (isotropic, uniform wall), length ``L``. Exact EI for the
shell's mid-surface model: E (I_wall-midline + sum of each wall's own E t^3/12 b), computed from the mesh rings, so
nothing in the reference depends on the extractor.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l3v2_t25_ei_prismatic.py [length_m]
"""

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tools"))

import diagnose_s1_gj_tube as tube  # noqa: E402


def exact_ei(mesh, props, z0=0.0):
    """EI about the section centroid in x and y from the ring at z0 (mid-line integral + wall self-bending)."""
    ring = [n.coords for n in mesh.nodes if abs(n.coords[2] - z0) < 1e-9]
    pts = np.array(ring)[:, :2]
    # order by angle around the centroid so consecutive points are wall segments
    c = pts.mean(axis=0)
    pts = pts[np.argsort(np.arctan2(pts[:, 1] - c[1], pts[:, 0] - c[0]))]
    prop = next(iter(props.values()))
    E, t = prop.material.E, prop.thickness
    ixx = iyy = 0.0
    for a, b in zip(pts, np.roll(pts, -1, axis=0), strict=True):
        L = float(np.linalg.norm(b - a))
        m = 0.5 * (a + b) - c
        d = (b - a) / L
        # thin strip of length L, thickness t: centroidal I_local = t L^3/12 along d, plus parallel axis
        ixx += t * L * m[1] ** 2 + t * L ** 3 / 12.0 * d[1] ** 2 + L * t ** 3 / 12.0 * d[0] ** 2
        iyy += t * L * m[0] ** 2 + t * L ** 3 / 12.0 * d[0] ** 2 + L * t ** 3 / 12.0 * d[1] ** 2
    return E * ixx, E * iyy


def main():
    from aeroelast.postprocess.sectional import SectionalExtractor

    length = float(sys.argv[1]) if len(sys.argv) > 1 else 24.0
    g_layer = np.full(int(round(length / tube.ES)), tube.G_UNIFORM)
    mesh, props, _zl = tube.build_tube(g_layer, "rect", tube.T_WALL, length=length)
    mesh.coords_array = np.asarray([n.coords for n in mesh.nodes], dtype=float)
    # the tube's stations are its own element sets; use one property object per set as built
    ei_x, ei_y = exact_ei(mesh, props)
    ext = SectionalExtractor(mesh, props)
    stations = np.arange(0.5, length, 1.0)
    z, fl, ed = ext.ei_from_static_response(props, frame="tangent", stations=stations)
    z, fl, ed = (np.asarray(v, float) for v in (z, fl, ed))
    mid = (z > 0.2 * z.max()) & (z < 0.85 * z.max())
    # which extractor channel is which exact axis: match by magnitude
    pairs = sorted([(abs(np.nanmean(fl[mid]) / e - 1), "flap", e, n) for e, n in ((ei_x, "EI_x"), (ei_y, "EI_y"))])
    e_fl, n_fl = pairs[0][2], pairs[0][3]
    e_ed, n_ed = (ei_y, "EI_y") if n_fl == "EI_x" else (ei_x, "EI_x")
    rel_fl, rel_ed = fl / e_fl - 1, ed / e_ed - 1
    print(f"tube {tube.B_MID} x {tube.H_MID} m, t {tube.T_WALL} m, L {length} m; exact EI_x {ei_x:.6e}, EI_y {ei_y:.6e}")
    print(f"extractor flap vs exact {n_fl}: mean {100 * np.nanmean(rel_fl[mid]):+.3f} %, "
          f"range [{100 * np.nanmin(rel_fl[mid]):+.3f}, {100 * np.nanmax(rel_fl[mid]):+.3f}] % over 0.2-0.85 L")
    print(f"extractor edge vs exact {n_ed}: mean {100 * np.nanmean(rel_ed[mid]):+.3f} %, "
          f"range [{100 * np.nanmin(rel_ed[mid]):+.3f}, {100 * np.nanmax(rel_ed[mid]):+.3f}] % over 0.2-0.85 L")
    print("per station flap %:", " ".join(f"{z[i]:.1f}:{100 * rel_fl[i]:+.2f}" for i in range(len(z))))


if __name__ == "__main__":
    main()
