"""Decompose the S-7 v2 torsion ratio into its reading choices (odd/tasks/l3-v2-closure.md L46).

One solve per N (``V2_BLADE_CHORD_DIVISIONS``), cached as ``logs/l3v2/s7_decompose_n<N>.npz``; then, on the same
production strip rings, the band ratio under every combination of
  axis       -- rotation about the local tangent / about global z,
  reference  -- M int (n.t)/GJ / M int 1/GJ,
  arc        -- integrate over arc length ds = dz/t_z / over dz,
  mean       -- per-ring arithmetic mean / z-trapezoid mean (independent of how many rings fall in the band),
and a per-ring table, so a move in the band number can be traced to one choice.
"""

from __future__ import annotations

import itertools
import json
import os
from pathlib import Path

import numpy as np

from tests.validation.blade.v2 import test_v2_iea15mw_s7_torsion as s7

N = int(os.environ.get("V2_BLADE_CHORD_DIVISIONS", "20"))
OUT = Path("logs/l3v2")


def _solve():
    cache = OUT / f"s7_decompose_n{N}.npz"
    mesh, properties = s7.build_v2_blade(s7.ELEMENT_SIZE, skin_reference=s7.SKIN_REFERENCE)
    print(s7.mesh_identity(mesh), flush=True)
    if cache.exists():
        d = np.load(cache)
        return mesh, d["u"], d["normal"]
    u = np.asarray(s7.run_torsion_case_v2(mesh, properties, s7.MOMENT_NM), float)
    normal = np.asarray(s7._LAST_NORMAL["n"], float)
    np.savez(cache, u=u, normal=normal)
    return mesh, u, normal


def _thetas(mesh, u, axis_mode):
    from aeroelast.solvers.bem.section_contour import ring_section_rotation, ring_tributary_lengths

    from tests.support.production_rings import production_stations, skin_wall_edges

    coords = np.asarray(mesh.coords_array, float)
    disp = np.asarray(u, float).reshape(coords.shape[0], -1)[:, :3]
    stations, rings = production_stations(mesh)
    zs = np.array(sorted(stations))
    ring_list = [np.asarray(rings[s]) for s in sorted(stations)]
    cen = np.array([coords[r].mean(axis=0) for r in ring_list])
    tang = np.gradient(cen, axis=0)
    tang /= np.linalg.norm(tang, axis=1, keepdims=True)
    edges = skin_wall_edges(mesh)
    out = []
    for ring, t_k in zip(ring_list, tang, strict=True):
        ax = t_k if axis_mode == "tangent" else np.array([0.0, 0.0, 1.0])
        w = ring_tributary_lengths(ring, edges, coords)
        th = ring_section_rotation(coords[ring], disp[ring], ax, weights=w)
        out.append(np.nan if th is None else np.rad2deg(th))
    return zs, np.asarray(out), tang


def _beam(zs, tang, normal, proj_on, arc_on):
    base = s7.beam_twist_profile_deg(s7.MOMENT_NM, np.maximum(zs, 0.0))
    fac = (tang @ normal) if proj_on else np.ones(len(zs))
    if arc_on:
        fac = fac / tang[:, 2]
    inc = np.diff(np.concatenate([[0.0], base]))
    w = np.concatenate([[fac[0]], 0.5 * (fac[1:] + fac[:-1])])
    return np.cumsum(inc * w)


def _band(zs, ts, tb, band, mean):
    z_tip = float(zs.max())
    m = (zs >= band[0] * z_tip) & (zs <= band[1] * z_tip) & np.isfinite(ts) & (np.abs(tb) > 0)
    r = ts[m] / tb[m]
    if mean == "ring":
        return float(r.mean()), int(m.sum())
    z = zs[m]
    return float(np.trapezoid(r, z) / (z[-1] - z[0])), int(m.sum())


def main():
    mesh, u, normal = _solve()
    rows, table = [], {}
    readings = {a: _thetas(mesh, u, a) for a in ("tangent", "z")}
    for axis, proj, arc, mean in itertools.product(("tangent", "z"), (True, False), (False, True), ("ring", "trap")):
        zs, ts, tang = readings[axis]
        tb = _beam(zs, tang, normal, proj, arc)
        r1, n1 = _band(zs, ts, tb, (0.20, 0.85), mean)
        r2, n2 = _band(zs, ts, tb, (0.30, 0.90), mean)
        r3, n3 = _band(zs, ts, tb, (0.30, 0.85), mean)
        rows.append({"axis": axis, "proj": proj, "arc": arc, "mean": mean, "b020_085": r1, "n": n1,
                     "b030_090": r2, "b030_085": r3})
        print(f"axis={axis:7s} proj={proj!s:5s} arc={arc!s:5s} mean={mean:4s}  0.20-0.85 {r1:.5f} ({n1})  "
              f"0.30-0.90 {r2:.5f} ({n2})  0.30-0.85 {r3:.5f} ({n3})", flush=True)
    zs, ts, tang = readings["tangent"]
    _, tz, _ = readings["z"]
    tb = _beam(zs, tang, normal, True, False)
    z_tip = float(zs.max())
    print("per ring: z/z_tip  t_z  n.t  theta_t  theta_z  theta_beam  ratio_t", flush=True)
    for i, z in enumerate(zs):
        print(f"  {z / z_tip:6.3f} {tang[i, 2]:.5f} {tang[i] @ normal:.5f} {ts[i]:+.5f} {tz[i]:+.5f} {tb[i]:+.5f} "
              f"{ts[i] / tb[i] if tb[i] else np.nan:8.4f}", flush=True)
        table[f"{z:.4f}"] = [float(tang[i, 2]), float(tang[i] @ normal), float(ts[i]), float(tz[i]), float(tb[i])]
    (OUT / f"s7_decompose_n{N}.json").write_text(json.dumps({"N": N, "rows": rows, "rings": table}, indent=1))


if __name__ == "__main__":
    main()
