"""Shell S-1 sectional properties (EI flap / edge, mass per length, GJ, EA) vs the blade's BeamDyn deck (odd/tasks/l3-cross-model-multiblade.md, T6, S3).

    scripts/aeroenv.sh python tools/l3xm_shell_s1.py [--blade iea15 --chord-divisions 20] [--check-against-test]

The calls are those of ``compute_s1_v2`` of ``tests/validation/blade/v2/test_v2_iea15mw_s1_sectional.py`` (the v2 extractor of ``tests/support/v2_sectional.py``:
mass path, tangent-frame EI on two tip-load solves, static-torsion GJ with the box fit, CLT EA), with the blade's yaml (station bays), deck and mesh in place of
the IEA-15 constants that function hard-wires; the errors are the test's own ``mid_errors`` / ``report_s1``.  Those read the 0.2-0.85 of z_tip mid-span band, so a
blade whose ``s7_band`` differs is refused (S-1 and S-7 share the band).  ``--check-against-test`` (IEA-15 only) also runs ``compute_s1_v2`` itself on the same
mesh and requires every channel to agree to 1e-12 relative: the proof that this orchestration is the test's.
Writes ``logs/l3xm/<blade>/N<N>/s1_shell/result.json``.
"""

from __future__ import annotations

import argparse
import json
import os
import time

import l3xm_blade as B
import l3xm_t3_common as C
import numpy as np


def compute_s1(run):
    """``(mesh identity, channel dict)`` of ``compute_s1_v2`` for ``run.blade`` (same keys, same extraction calls)."""
    from beam_reference import load_beamdyn_blade, load_beamdyn_load_case
    from tests.support.v2_sectional import V2SectionalExtractor, bay_centres_v2, ea_gj_from_static_response_v2, ring_ids_for_v2_mesh

    blade = run.blade
    deck = blade.bd_blade
    bd = load_beamdyn_blade(deck, blade_length=blade.blade_length_m)
    lc = load_beamdyn_load_case(deck, blade_length=blade.blade_length_m)
    mesh, props, ident = C.build_mesh(run)
    print(ident, flush=True)
    ring = ring_ids_for_v2_mesh(mesh)
    ext = V2SectionalExtractor(mesh, props, ring_ids=ring)
    stations = bay_centres_v2(blade.yaml)
    sec = ext.extract(stations=stations)
    z_static, ei_flap, ei_edge = ext.ei_from_static_response(props, frame="tangent", stations=stations)
    z_eg, _ea_resp, gj_static, ea_clt = ea_gj_from_static_response_v2(mesh, props, numad_data=mesh.numad_mesh_data, stations=stations, ring_ids=ring, fit_nodes="box")
    mid = (z_static > 0.2 * z_static.max()) & (z_static < 0.85 * z_static.max())
    interp = np.interp
    return ident, {
        "z": z_static, "mid": mid, "ei_flap": ei_flap, "ei_edge": ei_edge,
        "ei_flap_bd": interp(z_static, bd.z, bd.ei_flap_ec), "ei_edge_bd": interp(z_static, bd.z, bd.ei_edge_ec),
        "z_mass": sec.z, "mass": sec.mass_dens, "mass_bd": interp(sec.z, bd.z, bd.mass_dens),
        "gj": gj_static, "gj_bd": interp(z_eg, bd.z, bd.gj), "ea": ea_clt, "ea_bd": interp(z_eg, bd.z, bd.ea),
        "ei_flap_bd_lc": interp(z_static, lc.z, lc.ei_flap_moment), "ei_edge_bd_lc": interp(z_static, lc.z, lc.ei_edge_moment),
        "gj_bd_lc": interp(z_eg, lc.z, lc.gj_torque), "ea_bd_lc": interp(z_eg, lc.z, lc.ea_strain),
        "k44_bd": interp(z_static, lc.z, lc.k44), "k55_bd": interp(z_static, lc.z, lc.k55),
        "k66_bd": interp(z_eg, lc.z, lc.k66), "k33_bd": interp(z_eg, lc.z, lc.k33), "z_eg": z_eg,
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--check-against-test", action="store_true", help="IEA-15 only: also run the test's compute_s1_v2 and require identical channels")
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    blade = run.blade
    if tuple(blade.s7_band) != (0.2, 0.85):
        raise SystemExit(f"{blade.key}: S-1 mid_errors reads the 0.2-0.85 band; the blade's band is {blade.s7_band}")
    if a.check_against_test and blade.key != "iea15":
        raise SystemExit("--check-against-test exists for iea15 only (compute_s1_v2 is IEA-15 hard-wired)")
    t0 = time.time()

    from tests.validation.blade.v2 import test_v2_iea15mw_s1_sectional as s1

    ident, r = compute_s1(run)
    s1.report_s1(r)
    doc = {"blade": blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "tolerance": s1._TOL, "band_fractions_z_tip": [0.2, 0.85],
           "mid_errors": {ref: {k: {"mean_abs_rel": v[0], "mean_signed_rel": v[1]} for k, v in s1.mid_errors(r, reference=ref).items()} for ref in s1._REFERENCES},
           "beam_reference": str(blade.bd_blade)}
    if a.check_against_test:
        t = s1.compute_s1_v2()  # the mesh is the memoised one: no second mesh build
        worst = {k: float(np.max(np.abs(np.asarray(r[k], float) - np.asarray(t[k], float)) / (np.abs(np.asarray(t[k], float)) + 1e-300))) for k in r if k != "mid"}
        doc["check_against_test_max_rel_diff"] = worst
        assert max(worst.values()) < 1e-12, worst
    doc["elapsed_s"] = time.time() - t0
    out = run.make("s1_shell")
    (out / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps(doc["mid_errors"], indent=1))
    B.print_todos(blade)


if __name__ == "__main__":
    main()
