"""L5 T103 (odd/tasks/l5-two-way.md T93 -> T103; README logs/l5_twoway/t103/README.md and addendum 1): the replay of the stored mean field and the budget table.

``replay``: the T80b recipe (participant of the run's own case on its src snapshot, ``means.npz`` mean field, 24 azimuths of 15 deg) for {rigid, flexible} x {dead, follower}: the nodal resultants at ``X + U`` and at ``X``, the BEM strip loads,
the lengths and the cone angle the projector was given, the handed geometry and the reference arrays, the strips' AC points.  No shell solve, no coupled run, nothing under ``src/``.
``table``: offline, from the replay json and the stored products: the C-family cells, the gates of addendum 1 section 7, the telescoped budget.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "logs/l5_twoway/t103"
HUB = 3.97
PRECONE = -4.0
AZ = np.arange(0.0, 360.0, 15.0)
MODES = ("dead", "follow")
STATES = ("rigid", "flex")


def _stamper():
    t0 = time.time()

    def stamp(msg: str) -> None:
        print(f"[{time.time() - t0:7.1f}s] {msg}", flush=True)

    return stamp


def node_strip_of(proj, n_nodes: int) -> np.ndarray:
    """Strip index of every node (-1 for a node outside every strip)."""
    out = np.full(n_nodes, -1, dtype=int)
    for k, s in enumerate(proj._strips):
        out[np.asarray(s.node_indices, int)] = k
    return out


def run_replay(a, stamp) -> dict:
    import l5tw_t68_span as SP

    proof = {m: SP.import_proof(m, a.snap_src) for m in ("aeroelast", "_aeroelast", "aeroelast.solvers.bem.force_projection")}  # FIRST: the tools below edit sys.path
    import l5tw_t136_pin as PIN
    import l5tw_t58_axial as T58
    import l5tw_t65_nodal as N65

    part, _cfg = PIN.build_participant(a.run, T58.build_participant)  # T136: a stored case without the key read the ring
    xp = np.asarray(part._ref_coords, float)
    mz = np.load(a.means)
    up0 = mz["U"][T58.match_nodes(xp, mz["X"])]
    proj = part._projector
    seen: dict = {}
    orig = proj.project

    def wrapped(bem_result, prebend_cone=None, strip_lengths=None):
        seen["cone"] = None if prebend_cone is None else np.asarray(prebend_cone, float).copy()
        seen["len"] = np.asarray(strip_lengths, float).copy()
        seen["res"] = bem_result
        return orig(bem_result, prebend_cone=prebend_cone, strip_lengths=strip_lengths)

    proj.project = wrapped
    st = part._blade_aero.stations
    ref = {"r": np.asarray(part._ref_r, float).tolist(), "prebend": [float(s.prebend) for s in st], "sweep": [float(s.sweep) for s in st],
           "a_ref": np.asarray(proj._strip_prebend_cone, float).tolist(), "twist_ref": np.asarray(part._ref_twist, float).tolist(), "hub_radius": float(part._blade_aero.hub_radius), "tip_radius": float(part._blade_aero.tip_radius),
           "centroid": [np.asarray(s.centroid, float).tolist() for s in proj._strips], "ac_offset": [np.asarray(o, float).tolist() for o in proj._strip_ac_offsets],
           "moment_axis_sign": [float(v) for v in proj._strip_moment_axis_sign], "span_dir": np.asarray(proj._span_dir, float).tolist(), "rotor_normal_dir": np.asarray(proj._rotor_normal_dir, float).tolist(),
           "rotor_tangential_dir": np.asarray(proj._rotor_tangential_dir, float).tolist(), "node_strip": [int(i) for i in node_strip_of(proj, len(xp))]}
    cells: dict = {}
    for state in STATES:
        up = np.zeros_like(up0) if state == "rigid" else up0
        handed = None
        if state == "flex":
            r_def, twist_def = part._compute_deformed_geometry(up)
            handed = {"r": np.asarray(r_def, float).tolist(), "prebend": np.asarray(part._compute_deformed_prebend(up), float).tolist(), "sweep": np.asarray(part._compute_deformed_presweep(up), float).tolist(), "twist": np.asarray(twist_def, float).tolist()}
        for mode in MODES:
            part._bem_cfg["deformed_load_direction"] = mode == "follow"
            acc = {k: [] for k in ("torque", "thrust", "Qt", "Qr", "torque_X", "thrust_X", "Qt_X", "Qr_X", "Np", "Tp", "Mp", "len")}
            cone = None
            for az in AZ:
                part._partner_theta = np.radians(az)
                f, res = part._compute_forces(up)
                n = N65.nodal_resultants(xp, up, f)
                n0 = N65.nodal_resultants(xp, np.zeros_like(up), f)
                for k, v in (("torque", n["torque"]), ("thrust", n["thrust"]), ("Qt", n["Qt"]), ("Qr", n["Qr"]), ("torque_X", n0["torque"]), ("thrust_X", n0["thrust"]), ("Qt_X", n0["Qt"]), ("Qr_X", n0["Qr"])):
                    acc[k].append(float(v))
                acc["Np"].append(np.asarray(res.Np, float))
                acc["Tp"].append(np.asarray(res.Tp, float))
                acc["Mp"].append(np.asarray(res.Mp, float))
                acc["len"].append(seen["len"])
                cone = seen["cone"]
            rec = {k: (np.mean(v, axis=0).tolist() if isinstance(v[0], np.ndarray) else float(np.mean(v))) for k, v in acc.items()}
            rec["cone_used"] = None if cone is None else cone.tolist()
            rec["handed"] = handed
            cells.setdefault(state, {})[mode] = rec
            stamp(f"{state}/{mode}: nodal torque {rec['torque']:.1f} thrust {rec['thrust']:.1f} | at X: {rec['torque_X']:.1f} {rec['thrust_X']:.1f}")
    proj.project = orig
    part._bem_cfg["deformed_load_direction"] = False
    return {"config": {"run": str(a.run), "means": str(a.means), "src": proof, "azimuths_deg": AZ.tolist(), "precone_deg": PRECONE, "hub": HUB, "note": "static replay of the mean field; per-blade means over 24 azimuths"}, "reference": ref, "cells": cells}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    rp = sub.add_parser("replay")
    rp.add_argument("--run", type=Path, required=True)
    rp.add_argument("--means", type=Path, default=REPO / "logs/l5_twoway/t64/long/means.npz")
    rp.add_argument("--snap-src", required=True)
    rp.add_argument("--out", type=Path, default=OUT / "replay_n20.json")
    a = ap.parse_args(argv)
    stamp = _stamper()
    doc = run_replay(a, stamp)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
