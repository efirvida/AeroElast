"""L3 v2 closure T1 (odd/tasks/l3-v2-closure.md): is the S-1 GJ jump 10.85 -> 12.58 % harness or physics?

Same mesh, same revision, three GJ estimates per S-1 station:
  (a) static-torsion GJ with gmsh-row rings (the current harness, ``ring_ids_for_v2_mesh``),
  (b) static-torsion GJ with uniform 0.25 m z strips (the pre-T20 harness, ``GMSH_STRIP_M``),
  (c) thin-wall Bredt GJ of the same yaml section (``l3_w6_scale.thin_wall``), independent of the FE extraction.
All against the BeamDyn deck GJ. Mean |rel err| over 0.2-0.85 of the tip z (the S-1 definition) and per band.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l3v2_t1_gj_rings.py <mesh> <out.json>
    <mesh>: default (build_v2_blade(0.25), as the S-1 test) | nNN (chord_divisions NN, es_range 0.05-0.25; n20 is the
            mesh of l3_w6_*; n15/n30 are the refinement sweep that tests whether the tip errors fall with the mesh)
"""

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tools"))

from beam_reference import load_beamdyn_blade  # noqa: E402

from tests.support.v2_blade import build_v2_blade  # noqa: E402
from tests.support.v2_sectional import (  # noqa: E402
    GMSH_STRIP_M,
    bay_centres_v2,
    ea_gj_from_static_response_v2,
    ring_ids_for_v2_mesh,
)

BANDS = {"S-1 mean 0.2-0.85": (0.2, 0.85), "mid 0.3-0.7": (0.3, 0.7), "outboard 0.8-0.95": (0.8, 0.95)}


def band_stats(z, rel):
    zf = z / z.max()
    out = {}
    for name, (lo, hi) in BANDS.items():
        m = (zf > lo) & (zf < hi) & np.isfinite(rel)
        out[name] = {"mean_abs_pct": float(100 * np.mean(np.abs(rel[m]))), "mean_signed_pct": float(100 * np.mean(rel[m])),
                     "n": int(m.sum())}
    return out


def band_stats_eta(eta, rel):
    out = {}
    for name, (lo, hi) in BANDS.items():
        m = (eta > lo) & (eta < hi) & np.isfinite(rel)
        out[name] = {"mean_abs_pct": float(100 * np.mean(np.abs(rel[m]))), "mean_signed_pct": float(100 * np.mean(rel[m])),
                     "n": int(m.sum())}
    return out


def main():
    which, out = sys.argv[1], Path(sys.argv[2])
    kw = {} if which == "default" else {"chord_divisions": int(which[1:]), "es_range": (0.05, 0.25)}
    bd = load_beamdyn_blade(ROOT / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat")
    mesh, props = build_v2_blade(0.25, skin_reference="mid", **kw)
    stations = bay_centres_v2()
    coords = np.asarray(mesh.coords_array, float)
    rings = {
        "a_rows": ring_ids_for_v2_mesh(mesh),
        "b_strips": np.floor((coords[:, 2] - coords[:, 2].min()) / GMSH_STRIP_M).astype(np.int64),
    }
    res = {"mesh": which, "kw": {k: list(v) if isinstance(v, tuple) else v for k, v in kw.items()},
           "n_nodes": int(mesh.node_count), "strip_m": GMSH_STRIP_M, "est": {}}
    for name, ring in rings.items():
        z, _ea, gj, _ea_clt = ea_gj_from_static_response_v2(
            mesh, props, numad_data=mesh.numad_mesh_data, stations=stations, ring_ids=ring)
        z, gj = np.asarray(z, float), np.asarray(gj, float)
        ref = np.interp(z, bd.z, bd.gj)
        res["est"][name] = {"z": z.tolist(), "gj": gj.tolist(), "gj_bd": ref.tolist(),
                            "bands": band_stats(z, gj / ref - 1)}
        print(name, json.dumps(res["est"][name]["bands"]), flush=True)
    if which != "default":  # (c) thin-wall on the same raw arrays as l3_w6_scale.calibrate
        import l3_w6_scale as sc

        from tests.support.v2_blade import _inset

        raw = sc.raw_case()
        tables = json.loads(bytes(raw["tables_json"]).decode())
        X = _inset(raw)
        Xo = np.asarray(raw["nodes"], float)
        zmin, zmax = float(Xo[:, 2].min()), float(Xo[:, 2].max())
        lid = np.asarray(raw["layup_id"])
        ones = np.ones(len(lid))
        t2, l2 = sc.expand_tables(tables, lid, ones, ones)
        etas = [round(e, 3) for e in np.arange(0.25, 0.951, 0.05)] + [0.875, 0.925]
        etas = sorted(set(etas))
        tw = sc.thin_wall(raw, t2, l2, zmin, zmax, etas, X)
        z = zmin + np.array(etas) * (zmax - zmin)
        gj = np.array([tw[e]["GJ"] for e in etas])
        ref = np.interp(z, bd.z, bd.gj)
        # the FE estimates interpolated onto the same etas, for a station-by-station (a)/(b)/(c) table
        table = []
        for i, e in enumerate(etas):
            row = {"eta": e, "c_thin_wall_pct": float(100 * (gj[i] / ref[i] - 1))}
            for name in rings:
                d = res["est"][name]
                row[f"{name}_pct"] = float(100 * (np.interp(z[i], d["z"], d["gj"]) / ref[i] - 1))
            table.append(row)
        res["est"]["c_thin_wall"] = {"z": z.tolist(), "gj": gj.tolist(), "gj_bd": ref.tolist(),
                                     # bands by eta = z/z_tip, as the FE columns (L42: z - zmin normalised by eta 0.95)
                                     "bands": band_stats_eta(np.array(etas), gj / ref - 1)}
        res["table"] = table
        for row in table:
            print(json.dumps(row), flush=True)
    out.write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
