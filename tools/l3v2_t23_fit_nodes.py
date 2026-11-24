"""L3 v2 closure T23: is the ~4 % (mid) / 9-24 % (tip) EI under-read the all-node fit reading section distortion?

The repository already pins, on a tube, that an all-node rigid fit is biased by in-plane distortion of the skin and TE
panels while a box-node fit (caps + webs) is exact (``tests/software/test_box_kinematics.py``).  The S-1 test fits on
all nodes.  This re-reads EI_flap, EI_edge and GJ with ``fit_nodes="box"`` from the *same* solves and compares both
readings with the thin-wall section integral of the same yaml on the same mesh (T22), station by station.

    scripts/aeroenv.sh env PYTHONPATH=$PWD V2_BLADE_CHORD_DIVISIONS=20 python tools/l3v2_t23_fit_nodes.py <out.json>
"""

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tools"))


def thin_wall_reference(etas):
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
    tw = sc.thin_wall(raw, t2, l2, zmin, zmax, etas, X)
    return zmin + np.array(etas) * (zmax - zmin), tw


def main():
    from tests.support.v2_blade import build_v2_blade, mesh_identity
    from tests.support.v2_sectional import (
        V2SectionalExtractor,
        bay_centres_v2,
        ea_gj_from_static_response_v2,
        ring_ids_for_v2_mesh,
    )

    out = Path(sys.argv[1])
    mesh, props = build_v2_blade(0.25, skin_reference="mid")
    print(mesh_identity(mesh), flush=True)
    ring = ring_ids_for_v2_mesh(mesh)
    ext = V2SectionalExtractor(mesh, props, ring_ids=ring)
    st = bay_centres_v2()
    rec: dict = {}
    z, fl_all, ed_all = ext.ei_from_static_response(props, frame="tangent", stations=st, info=rec)
    info_e: dict = {}
    _z, fl_box, ed_box = ext.ei_from_static_response(props, frame="tangent", stations=st, fit_nodes="box",
                                                     solutions=rec["solutions"], info=info_e)
    zg, _ea, gj_all, _ = ea_gj_from_static_response_v2(mesh, props, numad_data=mesh.numad_mesh_data, stations=st,
                                                       ring_ids=ring)
    info_g: dict = {}
    _zg, _ea2, gj_box, _ = ea_gj_from_static_response_v2(mesh, props, numad_data=mesh.numad_mesh_data, stations=st,
                                                         ring_ids=ring, fit_nodes="box", info=info_g)
    print(f"box NaN stations: EI {info_e.get('n_box_nan')}, GJ {info_g.get('n_box_nan')}", flush=True)
    etas = [round(e, 3) for e in np.arange(0.2, 0.951, 0.05)]
    z_tw, tw = thin_wall_reference(etas)
    rows = {}
    for name, (zz, a, key) in {
        "EI_flap all": (z, fl_all, "EI_flap"), "EI_flap box": (z, fl_box, "EI_flap"),
        "EI_edge all": (z, ed_all, "EI_edge"), "EI_edge box": (z, ed_box, "EI_edge"),
        "GJ all": (zg, gj_all, "GJ"), "GJ box": (zg, gj_box, "GJ"),
    }.items():
        zz, a = np.asarray(zz, float), np.asarray(a, float)
        ok = np.isfinite(a)
        sh = np.interp(z_tw, zz[ok], a[ok])
        rows[name] = (100 * (sh / np.array([tw[e][key] for e in etas]) - 1)).tolist()
    print("vs thin-wall [%]  " + "  ".join(f"{e:>6.2f}" for e in etas))
    mid = (np.array(etas) >= 0.2) & (np.array(etas) <= 0.85)
    for name, r in rows.items():
        r = np.array(r)
        print(f"{name:16s} " + "  ".join(f"{v:+6.1f}" for v in r) + f"   mean0.2-0.85 {np.mean(r[mid]):+.2f}", flush=True)
    out.write_text(json.dumps({"eta": etas, "rows": rows, "identity": mesh_identity(mesh)}, indent=1))


if __name__ == "__main__":
    main()
