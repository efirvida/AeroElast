"""S41 (T63): tables from ``tools/l7a_run.py`` outputs, before / after the ring-grouping change, both realisations vs BeamDyn.

    scripts/aeroenv.sh python tools/l7i_compare.py <before.json> <after.json> [--z0 90]

Both files are the output of the **same command** (``tools/l7a_run.py {base,V1} <out> --bd``) on two trees: ``before`` the HEAD
projector (``git archive HEAD src`` on ``PYTHONPATH``), ``after`` the working tree.  Per realisation (min-norm, wall-flow):

* tip twist, tip flap / edge, deformed-minus-rigid torque / thrust / power (``cases_rel_to_rigid.deformed``);
* the twist profile of the production estimator against BeamDyn's at the span fractions of ``l5_oneway_bd_parity.SPAN_FRACTIONS``
  with z >= ``--z0``, and the tip flap / edge of the shell against BeamDyn's at the same stations;
* the projector's own diagnostic line (skipped rings), if the run captured it.
"""

from __future__ import annotations

import json
import sys

import numpy as np


def load(path):
    return json.loads(open(path).read())


def row(r):
    rel = r["cases_rel_to_rigid"]["deformed"]
    return (
        f"tip twist {r['tip_twist_mesh_deg']:+.3f} deg | tip flap {r['tip_flap_y_m']:.3f} m edge {r['tip_edge_x_m']:.3f} m | "
        f"deformed-vs-rigid torque {rel['torque']:+.3%} thrust {rel['thrust']:+.3%} power {rel['power']:+.3%}"
    )


def profile(r, z0):
    b = r.get("beamdyn_compare")
    if not b:
        return []
    z = np.array(b["z"])
    sel = z >= z0
    shell, bd = np.array(b["shell_twist_deg"])[sel], np.array(b["bd_twist_deg"])[sel]
    return list(zip(z[sel], shell, bd, strict=True))


def main():
    before, after = load(sys.argv[1]), load(sys.argv[2])
    z0 = float(sys.argv[sys.argv.index("--z0") + 1]) if "--z0" in sys.argv else 90.0
    print(
        f"before: rev {before['revision']} job {before.get('jobid')} | after: rev {after['revision']} job {after.get('jobid')}"
    )
    print(f"mesh {after['mesh']} | coupling nodes {after['n_coupling_nodes']}")
    for tag in ("min_norm", "wall_flow"):
        b, a = before["realisations"][tag], after["realisations"][tag]
        print(f"\n== {tag}")
        print(f" before: {row(b)}")
        print(f" after : {row(a)}")
        for name, r in (("before", b), ("after", a)):
            if r.get("projector_diagnostics"):
                print(f" {name} diagnostics: {r['projector_diagnostics'][-1][:260]}")
        pb, pa = profile(b, z0), profile(a, z0)
        if pa:
            print(
                f" twist profile z >= {z0:g} (deg): z | shell before | shell after | BeamDyn | after-BD"
            )
            for (z, sb, bd), (_, sa, _) in zip(pb, pa, strict=True):
                print(f"   {z:7.2f} | {sb:+7.3f} | {sa:+7.3f} | {bd:+7.3f} | {sa - bd:+7.3f}")
            cb, ca = b["beamdyn_compare"], a["beamdyn_compare"]
            print(
                f" tip (last station) flap shell/BD before {cb['shell_flap'][-1]:.3f}/{cb['bd_flap'][-1]:.3f} after "
                f"{ca['shell_flap'][-1]:.3f}/{ca['bd_flap'][-1]:.3f} m; edge before {cb['shell_edge'][-1]:.3f}/{cb['bd_edge'][-1]:.3f} "
                f"after {ca['shell_edge'][-1]:.3f}/{ca['bd_edge'][-1]:.3f} m"
            )
            rms_b = float(np.sqrt(np.mean([(s - d) ** 2 for _, s, d in pb])))
            rms_a = float(np.sqrt(np.mean([(s - d) ** 2 for _, s, d in pa])))
            print(
                f" rms(shell - BeamDyn) twist over z >= {z0:g}: before {rms_b:.3f} deg, after {rms_a:.3f} deg"
            )
        strips_b, strips_a = (
            np.array(b["strips"]["twist_mesh_deg"]),
            np.array(a["strips"]["twist_mesh_deg"]),
        )
        zs = np.array(a["strips"]["z"])
        # roughness: rms of the second difference of the production twist over the outer strips (smoothness of the profile)
        for name, t in (("before", strips_b), ("after", strips_a)):
            sel = zs >= z0
            d2 = np.diff(t[sel], 2)
            print(
                f" {name}: strips z >= {z0:g}: {sel.sum()}, rms second difference of twist {np.sqrt(np.mean(d2**2)):.3f} deg, NaN {int(np.isnan(t).sum())}"
            )


if __name__ == "__main__":
    main()
