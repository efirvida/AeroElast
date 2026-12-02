"""T20 (S17, question (b)): how much of the FE / CLT deficit could the S-1 curvature extraction itself produce on a beam that has exactly the CLT stiffness?

    scripts/aeroenv.sh python tools/l3xm_t20_extraction_bias.py [--blade iea34 --chord-divisions 20] --out-dir logs/l3xm/t20/extraction_bias

The S-1 / pure-moment reading takes the slope of the station rotation theta(z) from a local quadratic fit over +-2 median station spacings (``_local_quadratic``).  Where EI(z) changes fast (flap
EI of IEA-3.4 falls from 8.4e9 at 0.6 m to 2.2e9 at 9.9 m) the slope of that fit is a window average of M / EI(z) and not its centre value.  Here the extraction is applied to the rotation of
a PERFECT beam carrying the plane-cut CLT EI of the same mesh (theta(z) = integral of M / EI_CLT on a 0.1 m grid, sampled at the 49 stations of the T19 reading, same window, same fit): the
ratio EI_extracted / EI_CLT is the bias of the extraction alone, by station.  No FE solve.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import l3xm_blade as B
import numpy as np


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--t19", default="logs/l3xm/t19/puremoment/result.json")
    ap.add_argument("--dz", type=float, default=0.1)
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    import l3xm_t3_common as C
    from l3xm_t19_sections import clt_section, mesh_arrays

    from aeroelast.postprocess.sectional import _local_quadratic

    mesh, _props, ident = C.build_mesh(run)
    t19 = json.loads(Path(a.t19).read_text())
    zs = np.array(t19["z_m"], float)
    half = 2.0 * float(np.median(np.diff(zs)))
    polys, a11, rho = mesh_arrays(mesh)
    zmax = float(zs.max()) + half
    zf = np.arange(0.0, zmax + a.dz, a.dz)
    zend = 0.9995 * run.blade.blade_length_m
    sec = [clt_section(polys, a11, rho, float(min(max(z, 1e-3), zend))) for z in zf]
    res = {"mesh": ident, "half_window_m": half, "dz_m": a.dz, "z_m": zs.tolist(), "bias": {}}
    for k, key in (("flap", "ei_flap"), ("edge", "ei_edge")):
        ei = np.array([s[key] for s in sec])
        theta_f = np.concatenate([[0.0], np.cumsum(0.5 * (1.0 / ei[1:] + 1.0 / ei[:-1]) * np.diff(zf))])  # M = 1
        theta = np.interp(zs, zf, theta_f)
        slope = _local_quadratic(zs, theta, half, True)
        ei_x = 1.0 / slope
        ei_clt_st = np.exp(np.interp(zs, zf, np.log(ei)))
        res["bias"][k] = {"ei_extracted_over_clt": (ei_x / ei_clt_st).tolist(), "ei_clt_fine_at_stations": ei_clt_st.tolist(), "t19_fe_over_clt": (np.array(t19["ei_pure_moment"][k]) / np.array(t19["clt"][k])).tolist()}
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    L = [f"# T20 extraction bias on a perfect CLT beam, {run.blade.key} N{run.n}", "", f"mesh: {ident}", f"window half-width {half:.3f} m (2 x median station spacing), CLT sampled every {a.dz} m", "",
         "| z m | flap: EI extracted / EI CLT (perfect beam) | flap: T19 FE pure moment / CLT | edge: perfect beam | edge: T19 FE |", "|---|---|---|---|---|"]
    for i in np.nonzero(zs <= 14.5)[0]:
        b = res["bias"]
        L.append(f"| {zs[i]:.2f} | {b['flap']['ei_extracted_over_clt'][i]:.3f} | {b['flap']['t19_fe_over_clt'][i]:.3f} | {b['edge']['ei_extracted_over_clt'][i]:.3f} | {b['edge']['t19_fe_over_clt'][i]:.3f} |")
    (out / "table.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
