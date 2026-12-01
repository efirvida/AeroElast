"""Shell S-7 global torsion for any configured blade (odd/tasks/l3-cross-model-multiblade.md, T6, S3): the v2 test's own functions, the blade's own deck.

    scripts/aeroenv.sh python tools/l3xm_shell_s7.py [--blade iea15 --chord-divisions 20]

Calls ``run_torsion_case_v2`` / ``ring_twists_deg`` / ``beam_twist_about_tangent_deg`` / ``_band_ratio`` of
``tests/validation/blade/v2/test_v2_iea15mw_s7_torsion.py`` unchanged (a 1000 N.m wall-shear-flow torque at the tip ring, twist read on the production
rings with skin wall-length weights).  Only the BeamDyn reference changes: the test module's ``beam_twist_profile_deg`` name is bound, for the call, to
``tools/run_s7_torsion.beam_twist_profile_deg`` with the blade's deck, length and razor-tip cut.  The ratio is the mean shell/beam twist over the blade's
S-7 band (``Blade.s7_band``, fractions of z_tip) and is judged against the test's ``_RATIO_TOL``.  Writes ``logs/l3xm/<blade>/N<N>/s7_shell/result.json``.
"""

from __future__ import annotations

import argparse
import functools
import json
import os
import time

import l3xm_blade as B
import l3xm_t3_common as C
import numpy as np


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    run = B.Run.from_args(ap.parse_args(argv))
    blade = run.blade
    t0 = time.time()

    from run_s7_torsion import beam_twist_profile_deg
    from tests.validation.blade.v2 import test_v2_iea15mw_s7_torsion as t7

    mesh, props, ident = C.build_mesh(run)
    print(f"{blade.key} {ident}", flush=True)
    t7.beam_twist_profile_deg = functools.partial(beam_twist_profile_deg, blade_length=blade.blade_length_m, beamdyn_file=blade.bd_blade,
                                                  z_cut=float("inf") if blade.s7_z_cut_m is None else blade.s7_z_cut_m)
    u = np.asarray(t7.run_torsion_case_v2(mesh, props, t7.MOMENT_NM), dtype=np.float64)
    zs, theta_s, tang = t7.ring_twists_deg(mesh, u)
    normal = t7._LAST_NORMAL["n"]
    theta_beam = t7.beam_twist_about_tangent_deg(zs, tang, normal)
    ratio, n_band, nan_band = t7._band_ratio(zs, theta_s, theta_beam, blade.s7_band)
    legacy, n_legacy, _ = t7._band_ratio(zs, theta_s, theta_beam, t7._BAND_LEGACY)
    res = {"blade": blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "moment_Nm": t7.MOMENT_NM,
           "band_fractions_z_tip": list(blade.s7_band), "ratio_shell_over_beam": ratio, "rings_in_band": n_band, "nan_rings_in_band": nan_band,
           "legacy_band": list(t7._BAND_LEGACY), "ratio_legacy_band_printed_only": legacy, "rings_legacy_band": n_legacy,
           "rings": int(len(zs)), "nan_rings": int(np.isnan(theta_s).sum()), "min_n_dot_t": float(np.min(tang @ normal)),
           "tolerance": t7._RATIO_TOL, "within_tolerance": bool(abs(ratio - 1.0) < t7._RATIO_TOL),
           "beam_reference": str(blade.bd_blade), "elapsed_s": time.time() - t0}
    out = run.make("s7_shell")
    (out / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))
    B.print_todos(blade)


if __name__ == "__main__":
    main()
