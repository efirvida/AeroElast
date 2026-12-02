"""T23 (S20): the S-1 static-torsion GJ of IEA-3.4, station by station, with the SAME displacement field read by four section-rotation estimators (extraction vs response).

    scripts/aeroenv.sh python tools/l3xm_t23_s1gj.py [--blade iea34 --chord-divisions 20] [--out-dir logs/l3xm/t23/N20/s1gj] [--dense logs/l3xm/t23/N20/result.json]

``tests.support.v2_sectional.ea_gj_from_static_response_v2`` is called as S-1 does (``fit_nodes="box"``, the yaml's bay-centre stations, ``info`` to keep the torque solution; torque 1e6 N.m on the end ring).
On that one displacement field the section twist is then read four ways and differentiated by the S-1 rule (``_local_quadratic`` over +-2 median station spacings, times t_z; GJ_i = M.t_i / theta'):

* ``box``   : rigid-fit rotation on the box nodes (caps + webs) of the station: what S-1 reports (NaN when fewer than 6 box nodes);
* ``all``   : rigid-fit rotation on every station node;
* ``affine``: ``ring_section_rotation`` (equal weights) on every station node: the BEM-style in-plane affine fit;
* ``dense`` : the skin-weighted production-ring twist of the S-7 solve of ``l3xm_t23_torsion.py`` (same load shape, scaled by the ratio of the delivered moments), interpolated to the station z.

Also stored: the station tangents, z, node counts, box node counts, the deck GJ at the stations, and the torque ring (nodes, delivered moment).  Nothing runs at import; one SLURM job per N.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import l3xm_blade as B
import l3xm_t3_common as C
import numpy as np


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--dense", default=None, help="result.json of l3xm_t23_torsion.py for the same N (default logs/l3xm/t23/N<N>/result.json)")
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    blade = run.blade
    t0 = time.time()
    out = Path(a.out_dir) if a.out_dir else Path("logs/l3xm/t23") / f"N{run.n}" / "s1gj"
    out.mkdir(parents=True, exist_ok=True)
    dense_file = Path(a.dense) if a.dense else Path("logs/l3xm/t23") / f"N{run.n}" / "result.json"

    from beam_reference import load_beamdyn_blade
    from tests.support.v2_sectional import V2SectionalExtractor, bay_centres_v2, ea_gj_from_static_response_v2, ring_ids_for_v2_mesh

    from aeroelast.postprocess.sectional import _local_quadratic, box_node_mask, select_stations, station_rigid_rotation
    from aeroelast.solvers.bem.section_contour import ring_section_rotation

    mesh, props, ident = C.build_mesh(run)
    print(ident, flush=True)
    ring = ring_ids_for_v2_mesh(mesh)
    stations = bay_centres_v2(blade.yaml)
    info: dict = {}
    z_eg, _ea, gj_box_s1, _ea_clt = ea_gj_from_static_response_v2(mesh, props, numad_data=mesh.numad_mesh_data, stations=stations, ring_ids=ring, fit_nodes="box", info=info)
    u_t = np.asarray(info["solutions"]["torque"], float)
    coords = np.asarray(mesh.coords_array, float)
    dpn = 6
    u_xyz = u_t.reshape(-1, dpn)[:, :3]
    f_ring = np.asarray(info["torque_forces"], float)
    ring_nodes = np.asarray(info["torque_nodes"])
    ring_c = np.asarray(info["torque_centre"], float)
    m_delivered = np.cross(coords[ring_nodes] - ring_c, f_ring).sum(axis=0)

    ext = V2SectionalExtractor(mesh, props, ring_ids=ring)
    membership = ext.station_membership()
    sts = sorted(membership)
    sts = [sts[i] for i in select_stations([membership[s]["z"] for s in sts], stations)]
    zs = np.array([membership[s]["z"] for s in sts])
    assert zs.shape == z_eg.shape and np.max(np.abs(zs - z_eg)) < 1e-9, "station set differs from the one ea_gj_from_static_response_v2 used"
    cents = np.array([coords[membership[s]["nodes"]].mean(axis=0) for s in sts])
    tangs = np.gradient(cents, zs, axis=0)
    tangs /= np.linalg.norm(tangs, axis=1)[:, None]
    box_mask = box_node_mask(mesh)
    th = {k: [] for k in ("box", "all", "affine")}
    n_nodes, n_box = [], []
    for i, s in enumerate(sts):
        nodes = np.asarray(membership[s]["nodes"])
        n_nodes.append(int(len(nodes)))
        n_box.append(int(box_mask[nodes].sum()))
        th["box"].append(float(station_rigid_rotation(coords, nodes, u_xyz, "box", box_mask) @ tangs[i]))
        th["all"].append(float(station_rigid_rotation(coords, nodes, u_xyz, "all", None) @ tangs[i]))
        t_aff = ring_section_rotation(coords[nodes], u_xyz[nodes], tangs[i], weights=None)
        th["affine"].append(np.nan if t_aff is None else float(t_aff))
    # dense production-ring twist of the S-7 solve, scaled to this torque (linear), at the station z
    dense = json.loads(dense_file.read_text())
    rz = np.array(dense["rings"]["z"], float)
    rth = np.deg2rad(np.array(dense["rings"]["theta_skin_deg"], float))
    scale = float(np.linalg.norm(m_delivered)) / float(dense["moment_Nm"])
    th["dense"] = (scale * np.interp(zs, rz, rth)).tolist()
    half = 2.0 * float(np.median(np.diff(zs)))
    m_t = tangs @ m_delivered
    gj = {}
    for k, v in th.items():
        v = np.asarray(v, float)
        ok = np.isfinite(v)
        rate = np.full(len(v), np.nan)
        if ok.sum() >= 5:
            rate[ok] = _local_quadratic(zs[ok], v[ok], half, True) * tangs[ok, 2]
        g = np.where(rate * m_t > 1e-12, m_t / np.where(rate == 0.0, np.nan, rate), np.nan)
        gj[k] = g
    bd = load_beamdyn_blade(blade.bd_blade, blade_length=blade.blade_length_m)
    gj_bd = np.interp(zs, bd.z, bd.gj)
    check = float(np.nanmax(np.abs(gj["box"] - gj_box_s1) / np.abs(gj_box_s1))) if np.isfinite(gj_box_s1).any() else float("nan")
    res = {"blade": blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "z": zs.tolist(), "n_nodes": n_nodes, "n_box_nodes": n_box,
           "gj": {k: v.tolist() for k, v in gj.items()}, "gj_s1_reported": gj_box_s1.tolist(), "gj_box_vs_s1_max_rel": check, "gj_deck": gj_bd.tolist(), "theta_rad": {k: list(map(float, v)) for k, v in th.items()},
           "tangent": tangs.tolist(), "half_window_m": half, "m_delivered": m_delivered.tolist(), "torque_ring_nodes": int(len(ring_nodes)), "dense_scale": scale,
           "elapsed_s": time.time() - t0}
    (out / "result.json").write_text(json.dumps(res) + "\n")
    mid = (zs > 0.2 * zs.max()) & (zs < 0.85 * zs.max())
    for k, g in gj.items():
        r = g[mid] / gj_bd[mid]
        print(f"{k:7s} band stations {int(mid.sum())}, NaN {int(np.isnan(r).sum())}, mean GJ/deck {np.nanmean(r):.4f}, median {np.nanmedian(r):.4f}, std {np.nanstd(r):.4f}", flush=True)
    print(f"box reproduces S-1 GJ: max rel {check:.2e}", flush=True)
    B.print_todos(blade)


if __name__ == "__main__":
    main()
