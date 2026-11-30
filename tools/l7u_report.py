"""L3 v2 closure S53 b (T77): text report of ``tools/l7u_run.py`` output (the P7-8 ring-datum offset, L91's 0.07 deg).

    scripts/aeroenv.sh python tools/l7u_report.py logs/l3v2/p7u77/l7u_N20.json > logs/l3v2/p7u77/report.txt

Verdict rule, declared before the run (``l7u_run`` docstring): the L91 bound is on the per-strip twist shift; it holds for a read
when ``max |d theta|`` over the strips is <= 0.07 deg.  ``interp`` is the primary read; ``slope`` separates the offset from the
ring-to-ring roughness of the N20 profile (L121).  Outboard = strips with z_deck >= 90 m.
"""

from __future__ import annotations

import json
import sys

import numpy as np

BOUND = 0.07
OUTBOARD_Z = 90.0


def main(path):
    d = json.load(open(path))
    print(f"mesh: {d['mesh']}")
    print(f"coupling nodes {d['n_coupling_nodes']}, rated {d['rpm']} rpm, tilt {d['tilt']}, precone {d['precone']}, hub {d['hub_radius']}, "
          f"window {d['window']}; revision field '{d['revision']}' (cwd HEAD, not the snapshot); job {d['jobid']}; src {d['aeroelast_file']}")
    for tag, r in d["realisations"].items():
        zd, zr, zc = (np.array(r[k]) for k in ("z_deck", "z_ring", "z_strip_centre"))
        off = np.array(r["datum_offset_ring_minus_deck_m"])
        offc = np.array(r["datum_offset_centre_minus_deck_m"])
        print(f"\n== {tag}: {r['n_strips']} strips, {r['n_no_read']} without a read, {r['n_deck_outside_ring_range']} deck stations outside the ring range")
        print(f"datum offsets (m): ring - deck  max|.| {np.max(np.abs(off)):.3f} at z_deck {zd[np.argmax(np.abs(off))]:.1f}, rms {np.sqrt(np.mean(off ** 2)):.3f}, "
              f"n > 0.3 m: {int(np.sum(np.abs(off) > 0.3))};  centre - deck max|.| {np.max(np.abs(offc)):.3f}")
        out = zd >= OUTBOARD_Z
        for name in ("interp", "slope"):
            dt = np.array(r["dtheta_deg"][name])
            ok = bool(np.nanmax(np.abs(dt)) <= BOUND)
            print(f"d theta [{name}] (deg): max|.| {np.nanmax(np.abs(dt)):.4f} at z_deck {zd[np.nanargmax(np.abs(dt))]:.1f}; rms {np.sqrt(np.nanmean(dt ** 2)):.4f}; "
                  f"outboard (z>={OUTBOARD_Z:.0f}) max|.| {np.nanmax(np.abs(dt[out])):.4f}; mean {np.nanmean(dt):+.4f}; <= {BOUND} deg: {ok}")
        tm, tb = r["tip_twist_mesh_deg"], r["tip_twist_bem_deg"]
        print(f"tip twist, mesh sense (deg): ring {tm['ring']:+.4f}  interp {tm['interp']:+.4f} ({tm['interp'] - tm['ring']:+.4f})  slope {tm['slope']:+.4f} ({tm['slope'] - tm['ring']:+.4f}); "
              f"BEM sense ring {tb['ring']:+.4f}")
        rig = r["cases"]["rigid"]
        print(f"rigid: thrust {rig['thrust']:.0f} N, torque {rig['torque']:.0f} N m, power {rig['power']:.0f} W")
        for fb in ("deformed", "twist_only"):
            row = []
            for name in ("ring", "interp", "slope"):
                rel = r["cases_rel_to_rigid"][name][fb]
                row.append(f"{name}: thrust {100 * rel['thrust']:+.3f} torque {100 * rel['torque']:+.3f} power {100 * rel['power']:+.3f} %")
            print(f"{fb} vs rigid  " + " | ".join(row))
            for name in ("interp", "slope"):
                dp = r["delta_vs_ring_pp"][name][fb]
                print(f"   {name} - ring [{fb}] (pp of rigid): thrust {dp['thrust']:+.4f}  torque {dp['torque']:+.4f}  power {dp['power']:+.4f}")
    print("\nbound check (L91: <= 0.07 deg): "
          + "; ".join(f"{t}/{n}: {max(abs(x) for x in r['dtheta_deg'][n] if x == x):.4f} deg" for t, r in d["realisations"].items() for n in ("interp", "slope")))


if __name__ == "__main__":
    main(sys.argv[1])
