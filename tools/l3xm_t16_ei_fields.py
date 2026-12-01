"""T16 (odd/tasks/l3-cross-model-multiblade.md, S13 a / b): the S-1 flap / edge EI re-read from stored S-2 displacement fields, shell and CalculiX, tip-force and distributed load.

    scripts/aeroenv.sh python tools/l3xm_t16_ei_fields.py [--blade iea34 --chord-divisions 20] --out-dir logs/l3xm/iea34/t16/ei_fields

No FE solve.  The fields are ``$SCRATCH/tmp/l3xm/<blade>/N<N>/{shell,ccx}_static_*fields.npz`` (node order of ``l3xm_t3_common.build_mesh``, the S-2 loads of
``Blade.s2_load_specs``).  Four readings per field, all at the stations of ``l3xm_shell_s1.compute_s1`` (v2 bays nearest to the yaml bay centres):

* ``library``: ``V2SectionalExtractor.ei_from_static_response(frame="tangent", solutions=...)`` with the stored LC2 field and its load (flap EI only; the edge reading is not used here) - the T13 number; the
  shell reading must reproduce ``ei_sonata/result.json`` (checked, ``reproduces_t13``);
* ``own_tip``: ``ei_from_moment`` (rigid section rotation of every station, local quadratic fit, EI = |M| / |kappa|) with the tip-force moment arm - must agree with ``library``;
* ``own_lc4``: the same function on the LC4 distributed-load field with the moment of the nodal force vector above each station, M(z_i) = sum_k f_y,k (z_k - z_i) (no moment at the
  tip: a different end condition, and a different load path into the sections than the tip ring load).

Station ratios of the shell to CalculiX (same extraction, same stations) show whether the two codes differ in the sections they deform like a beam.  Writes ``<out-dir>/result.json`` and ``table.md``.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import l3xm_blade as B
import numpy as np

BANDS = ((0.0, 0.1), (0.1, 0.2), (0.2, 0.5), (0.5, 0.85), (0.85, 1.0))


# ------------------------------------------------------------------------------------------------ pure functions
def ei_from_moment(z, theta, moment):
    """EI(z) = |M| / |kappa| with kappa = d theta / dz from the local quadratic fit of ``aeroelast.postprocess.sectional`` (window +-2 median station spacings, NaN where kappa is ~0)."""
    from aeroelast.postprocess.sectional import _local_quadratic

    z = np.asarray(z, float)
    half = 2.0 * float(np.median(np.diff(z)))
    kappa = np.abs(_local_quadratic(z, np.asarray(theta, float), half, True))
    return np.where(kappa > 1e-12, np.abs(np.asarray(moment, float)) / np.maximum(kappa, 1e-12), np.nan)


def moment_of_forces(z_st, z_nodes, fy):
    """Flap moment about each station: M_i = sum over nodes above the station (z_k > z_i) of fy_k (z_k - z_i)."""
    z_st, z_nodes, fy = (np.asarray(a, float) for a in (z_st, z_nodes, fy))
    return np.array([float(np.sum(fy[z_nodes > zi] * (z_nodes[z_nodes > zi] - zi))) for zi in z_st])


def band_mean(frac, ratio, bands=BANDS):
    """Per band (the last closed): count and arithmetic mean of the finite entries of ``ratio``."""
    frac, ratio = np.asarray(frac, float), np.asarray(ratio, float)
    out = []
    for k, (lo, hi) in enumerate(bands):
        m = (frac >= lo) & ((frac < hi) if k < len(bands) - 1 else (frac <= hi))
        v = ratio[m]
        v = v[np.isfinite(v)]
        out.append({"band": [lo, hi], "n": int(v.size), "mean": float(v.mean()) if v.size else None})
    return out


# ------------------------------------------------------------------------------------------------ mesh side
def stations_and_rotations(ext, u3, stations):
    """``(z, centroid z, rotation about x, about y)`` of the v2 stations nearest to ``stations`` for the translation field ``u3`` (rigid fit of all station nodes)."""
    from aeroelast.postprocess.sectional import select_stations, station_rigid_rotation

    mem = ext.station_membership()
    sts = sorted(mem)
    zs = np.array([mem[s]["z"] for s in sts])
    sel = select_stations(zs, stations)
    rot = np.array([station_rigid_rotation(ext.coords, mem[sts[i]]["nodes"], u3) for i in sel])
    return zs[sel], rot


def library_ei(ext, props, field, load, stations):
    """``(z, EI_flap, EI_edge)`` of ``ei_from_static_response(frame='tangent')`` for a translation field used as both solutions (the reading of the matching component is taken by the caller)."""
    u6 = np.zeros((field.shape[0], 6))
    u6[:, :3] = field
    u = u6.ravel()
    return ext.ei_from_static_response(props, load=load, frame="tangent", stations=stations, solutions={"flap": u, "edge": u})


def table_md(res):
    L = []
    w = L.append
    w(f"# T16 EI re-read from stored S-2 fields, {res['blade']} N{res['chord_divisions']}")
    w("")
    w(f"mesh: {res['mesh']}")
    w(f"library reproduces T13 shell flap/edge (max rel diff): {res['reproduces_t13']}")
    w("")
    w("band mean of the station ratio (flap EI):")
    w("")
    names = list(res["ratio_bands"])
    w("| band (z/L) | " + " | ".join(names) + " |")
    w("|---|" + "---|" * len(names))
    for k, (lo, hi) in enumerate(BANDS):
        cells = []
        for n in names:
            b = res["ratio_bands"][n][k]
            cells.append("-" if b["mean"] is None else f"{b['mean']:.3f}")
        w(f"| {lo:g}-{hi:g} | " + " | ".join(cells) + " |")
    w("")
    w("per station flap EI [N m^2]")
    w("")
    w("| z m | shell LC2 | ccx LC2 | shell own LC2 | shell own LC4 | ccx own LC4 |")
    w("|---|---|---|---|---|---|")
    for i, z in enumerate(res["z_m"]):
        w(f"| {z:.2f} | {res['ei']['shell_lib'][i]:.3e} | {res['ei']['ccx_lib'][i]:.3e} | {res['ei']['shell_own_lc2'][i]:.3e} | {res['ei']['shell_own_lc4'][i]:.3e} | {res['ei']['ccx_own_lc4'][i]:.3e} |")
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    blade = run.blade
    t0 = time.time()
    import l3xm_t3_common as C
    from tests.support.v2_sectional import V2SectionalExtractor, bay_centres_v2, ring_ids_for_v2_mesh

    mesh, props, ident = C.build_mesh(run)
    print(ident, flush=True)
    ext = V2SectionalExtractor(mesh, props, ring_ids=ring_ids_for_v2_mesh(mesh))
    stations = bay_centres_v2(blade.yaml)
    loads = blade.s2_load_specs()
    scratch = Path(os.environ["SCRATCH"]) / "tmp" / "l3xm" / blade.key / f"N{run.n}"
    fields = {"shell": np.load(scratch / "shell_static_fields.npz"), "ccx": np.load(scratch / "ccx_static_LC1_LC2_LC3_LC4_fields.npz")}
    f2 = abs(loads["LC2"]["value"][1])
    old = json.loads((run.dir("ei_sonata") / "result.json").read_text())
    out = {}
    z = None
    for who, f in fields.items():
        zz, flap, _ = library_ei(ext, props, f["LC2"], f2, stations)
        out[f"{who}_lib"] = flap
        z = zz
    reproduces = float(np.max(np.abs(out["shell_lib"] / np.asarray(old["ei"]["shell"]["flap"]) - 1.0)))
    # own readings
    tip_c = float(np.asarray(ext.coords)[ext.station_membership()[max(ext.station_membership())]["nodes"], 2].mean())
    force = f2
    nodal4 = C.nodal_forces(mesh, "LC4", loads)[:, 1]
    zn = np.asarray(ext.coords)[:, 2]
    for who, f in fields.items():
        zr, rot = stations_and_rotations(ext, f["LC2"], stations)
        sign = np.sign(rot[-1, 0]) or 1.0
        out[f"{who}_own_lc2"] = ei_from_moment(zr, sign * rot[:, 0], force * (tip_c - zr))
        zr4, rot4 = stations_and_rotations(ext, f["LC4"], stations)
        sign4 = np.sign(rot4[-1, 0]) or 1.0
        out[f"{who}_own_lc4"] = ei_from_moment(zr4, sign4 * rot4[:, 0], moment_of_forces(zr4, zn, nodal4))
    frac = np.asarray(z) / blade.blade_length_m
    ratios = {"shell/ccx (LC2, library)": out["shell_lib"] / out["ccx_lib"], "shell own LC2 / library": out["shell_own_lc2"] / out["shell_lib"],
              "shell LC4 / shell LC2": out["shell_own_lc4"] / out["shell_own_lc2"], "ccx LC4 / ccx LC2": out["ccx_own_lc4"] / out["ccx_own_lc2"],
              "shell LC4 / ccx LC4": out["shell_own_lc4"] / out["ccx_own_lc4"],
              "shell LC2 / SON-a lin (T13 reference)": out["shell_lib"] / np.asarray(old["ei"]["adh"]["flap"]),
              "shell LC4 / SON-a lin": out["shell_own_lc4"] / np.asarray(old["ei"]["adh"]["flap"]),
              "ccx LC2 / SON-a lin": out["ccx_lib"] / np.asarray(old["ei"]["adh"]["flap"])}
    res = {"blade": blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "reproduces_t13": reproduces, "z_m": [float(x) for x in z],
           "ei": {k: [float(x) for x in v] for k, v in out.items()}, "ratio_bands": {k: band_mean(frac, v) for k, v in ratios.items()}, "elapsed_s": time.time() - t0}
    d = Path(a.out_dir)
    d.mkdir(parents=True, exist_ok=True)
    (d / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    (d / "table.md").write_text(table_md(res))
    print((d / "table.md").read_text())


if __name__ == "__main__":
    main()
