"""L5 T107 (odd/tasks/l5-two-way.md T103 -> T107; README logs/l5_twoway/t107/README.md): the T103 replay of the stored N20 mean field with the completed follower options.

T103 measured the two projector omissions in strip-level formulas (definition C) and gated them against the nodal replay.  This tool applies the REAL projector with the options
(``bem.deformed_load_direction`` = direction of ``Np``, T58; ``bem.deformed_moment_axis`` = axis of ``Mp``, T107) to the same field and reads the nodal resultants at ``X + U``, the
table's definition (T65), for {rigid twin, flexible} x {dead, follow, axis, full}: the rigid twin is in the SAME option state as the flexible one (the moment axis moves the rigid
torque by +0.17 %, so a rigid twin of another state would not be a twin).

Gates (T103's own bands, written before this run in README section 4 of ``logs/l5_twoway/t107/``):
  G-off        the option-off cells (dead, follow) equal the cells of ``--ref`` to ``NOISE_RTOL`` (the PRESERVE differential on the real field: ``--ref`` is the same command run
               on the HEAD copy of ``src`` in the same environment, ``--modes dead,follow``).  The replay is NOT bit-reproducible from run to run: the same command on the same
               tree twice differs by 1e-14 .. 1e-13 relative (measured: HEAD copy against itself, working tree against HEAD copy), so exactness is not demanded here; the exact differential is the projector's, on
               a synthetic case (``logs/l5_twoway/t107/diff/``);
  G-off-T103   the same cells against T103's stored replay (a stored product of another build), same bound;
  G-dir        direction step of D1 within 0.15 pp of T103's +1.8809 (its G-dir band);
  G-dir-D3     direction step of D3 within 0.05 pp of T103's +0.4799;
  G-axis       axis step of D1 within 0.10 pp of T103's -0.5625 (its P4 band);
  G-thrust     the axis step of D3 is zero (the moment is realised as couples of zero resultant);
  G-rigid-moment  the rigid twin's torque moves by +0.1713 % +- 0.03 with the axis (T103's moment share 0.2883 -> 0.4596 % of the torque).
No shell solve, no coupled run, nothing under ``src/``.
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
OUT = REPO / "logs/l5_twoway/t107"
T103_REPLAY = REPO / "logs/l5_twoway/t103/replay_n20.json"
AZ = np.arange(0.0, 360.0, 15.0)
STATES = ("rigid", "flex")
#: mode -> (bem.deformed_load_direction, bem.deformed_moment_axis); ``dead`` and ``follow`` are T103's two modes, unchanged.
MODES = {"dead": (False, False), "follow": (True, False), "axis": (False, True), "full": (True, True)}
CELL_KEYS = ("torque", "thrust", "Qt", "Qr", "torque_X", "thrust_X", "Qt_X", "Qr_X")
#: T103 (RESULT section 4, README addendum 1): the definition terms this replay must reproduce and the bands it pre-set.
T103_DIRECTION_D1, T103_DIRECTION_D3, T103_AXIS_D1, T103_RIGID_MOMENT_PCT = 1.8809, 0.4799, -0.5625, 0.1713
BAND_DIR, BAND_DIR_D3, BAND_AXIS, BAND_RIGID_MOMENT, BAND_THRUST = 0.15, 0.05, 0.10, 0.03, 1e-4
#: relative bound of the identity gates: 10 x the largest difference measured between two runs of the replay (1.1e-13: working tree against the HEAD copy; the HEAD copy against itself 9.7e-15).
NOISE_RTOL = 1e-12


def d_table(cells: dict) -> dict:
    """D1 (= D2: power and torque share omega) and D3, in pp of the rigid twin of the SAME mode, from the nodal torque and thrust at ``X + U``."""
    out = {}
    for mode in cells["flex"]:
        f, r = cells["flex"][mode], cells["rigid"][mode]
        out[mode] = {"D1": 100.0 * (f["torque"] / r["torque"] - 1.0), "D3": 100.0 * (f["thrust"] / r["thrust"] - 1.0)}
    return out


def steps(d: dict) -> dict:
    """The option steps of the D table: direction (follow - dead), axis (full - follow), and the axis alone (axis - dead)."""
    return {
        "direction_D1": d["follow"]["D1"] - d["dead"]["D1"],
        "direction_D3": d["follow"]["D3"] - d["dead"]["D3"],
        "axis_D1": d["full"]["D1"] - d["follow"]["D1"],
        "axis_D3": d["full"]["D3"] - d["follow"]["D3"],
        "axis_alone_D1": d["axis"]["D1"] - d["dead"]["D1"],
    }


def identity_gate(new: dict, ref: dict, modes=("dead", "follow"), keys=CELL_KEYS, rtol: float = 0.0) -> dict:
    """Largest difference of the listed keys between two cell sets, over both states and the given modes (cells absent from either side are skipped).

    ``pass`` iff every difference is within ``rtol`` of the reference value: ``rtol = 0`` (default) demands equal floats (the option-off differential against the
    HEAD copy, same environment); a small ``rtol`` is for a stored product of another build, whose last digits differ (T103's replay: 3 ULP).
    """
    worst, name, worst_rel, compared = 0.0, None, 0.0, 0
    for state in STATES:
        for mode in modes:
            for k in keys:
                if k not in ref.get(state, {}).get(mode, {}) or k not in new.get(state, {}).get(mode, {}):
                    continue
                compared += 1
                diff = abs(float(new[state][mode][k]) - float(ref[state][mode][k]))
                rel = diff / max(abs(float(ref[state][mode][k])), 1e-300)
                if diff > worst:
                    worst, name = diff, f"{state}/{mode}/{k}"
                worst_rel = max(worst_rel, rel)
    return {"max_abs_difference": worst, "max_rel_difference": worst_rel, "worst": name, "compared": compared, "rtol": rtol, "pass": compared > 0 and worst_rel <= rtol}


def t103_gates(st: dict, rigid_torque_axis_pct: float) -> dict:
    """The gates against T103's definition terms; every entry carries its value, reference, band and verdict."""

    def gate(value, ref, band):
        return {"value": value, "reference": ref, "band": band, "pass": bool(abs(value - ref) <= band)}

    return {
        "G-dir": gate(st["direction_D1"], T103_DIRECTION_D1, BAND_DIR),
        "G-dir-D3": gate(st["direction_D3"], T103_DIRECTION_D3, BAND_DIR_D3),
        "G-axis": gate(st["axis_D1"], T103_AXIS_D1, BAND_AXIS),
        "G-thrust": gate(st["axis_D3"], 0.0, BAND_THRUST),
        "G-rigid-moment": gate(rigid_torque_axis_pct, T103_RIGID_MOMENT_PCT, BAND_RIGID_MOMENT),
    }


def _stamper():
    t0 = time.time()

    def stamp(msg: str) -> None:
        print(f"[{time.time() - t0:7.1f}s] {msg}", flush=True)

    return stamp


def run_replay(a, stamp) -> dict:
    import l5tw_t68_span as SP

    proof = {m: SP.import_proof(m, a.src_root) for m in ("aeroelast", "aeroelast.solvers.bem.force_projection", "aeroelast.solvers.bem.fsi_participant")}  # FIRST: the tools below edit sys.path
    import l5tw_t136_pin as PIN
    import l5tw_t58_axial as T58
    import l5tw_t65_nodal as N65

    modes = {m: MODES[m] for m in a.modes}
    part, cfg = PIN.build_participant(a.run, T58.build_participant)  # T136: a stored case without the key read the ring
    keys_in_case = {k: cfg["bem"].get(k) for k in ("deformed_precurve", "deformed_presweep", "deformed_load_direction", "deformed_moment_axis", "twist_estimator")}
    stamp(f"case bem keys {keys_in_case}")
    xp = np.asarray(part._ref_coords, float)
    mz = np.load(a.means)
    up0 = mz["U"][T58.match_nodes(xp, mz["X"])]
    cells: dict = {}
    for state in STATES:
        up = np.zeros_like(up0) if state == "rigid" else up0
        for mode, (direction, axis) in modes.items():
            part._bem_cfg["deformed_load_direction"] = direction
            if axis or "deformed_moment_axis" in part._bem_cfg:  # the HEAD copy has no such key: never write it there with the option off
                part._bem_cfg["deformed_moment_axis"] = axis
            acc = {k: [] for k in CELL_KEYS}
            for az in AZ:
                part._partner_theta = np.radians(az)
                f, _res = part._compute_forces(up)
                n = N65.nodal_resultants(xp, up, f)
                n0 = N65.nodal_resultants(xp, np.zeros_like(up), f)
                for k, v in (("torque", n["torque"]), ("thrust", n["thrust"]), ("Qt", n["Qt"]), ("Qr", n["Qr"]), ("torque_X", n0["torque"]), ("thrust_X", n0["thrust"]), ("Qt_X", n0["Qt"]), ("Qr_X", n0["Qr"])):
                    acc[k].append(float(v))
            rec = {k: float(np.mean(v)) for k, v in acc.items()}
            cells.setdefault(state, {})[mode] = rec
            stamp(f"{state}/{mode}: nodal torque {rec['torque']:.1f} thrust {rec['thrust']:.1f}")
    part._bem_cfg["deformed_load_direction"] = False
    d = d_table(cells)
    gates = {"G-off-T103": identity_gate(cells, json.loads(T103_REPLAY.read_text())["cells"], rtol=NOISE_RTOL)}
    if a.ref is not None:
        gates["G-off"] = identity_gate(cells, json.loads(Path(a.ref).read_text())["cells"], rtol=NOISE_RTOL)
    doc = {
        "config": {"run": str(a.run), "means": str(a.means), "src": proof, "case_bem_keys": keys_in_case, "azimuths_deg": AZ.tolist(), "modes": {m: list(v) for m, v in modes.items()},
                   "note": "static replay of the mean field; per-blade means over 24 azimuths; the rigid twin is in the same option state as the flexible cell"},
        "cells": cells,
        "D": d,
    }
    if set(MODES) <= set(cells["flex"]):
        st = steps(d)
        rigid_pct = 100.0 * (cells["rigid"]["axis"]["torque"] / cells["rigid"]["dead"]["torque"] - 1.0)
        doc.update({"steps": st, "rigid_torque_axis_pct": rigid_pct})
        gates.update(t103_gates(st, rigid_pct))
    doc["gates"] = gates
    for name, g in doc["gates"].items():
        stamp(f"{name}: {'PASS' if g['pass'] else 'FAIL'} {json.dumps({k: v for k, v in g.items() if k != 'pass'})}")
    return doc


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", type=Path, required=True, help="the run directory whose case/fluid.yaml builds the participant (run 11790528)")
    ap.add_argument("--means", type=Path, default=REPO / "logs/l5_twoway/t64/long/means.npz")
    ap.add_argument("--src-root", required=True, help="the src directory the aeroelast package must be imported from (exit 5 otherwise)")
    ap.add_argument("--ref", type=Path, default=None, help="a replay json of the same command on the HEAD copy of src (same environment): G-off compares its dead / follow cells to NOISE_RTOL")
    ap.add_argument("--modes", type=lambda v: v.split(","), default=list(MODES), help="comma list of option states; the HEAD copy has no axis option: --modes dead,follow")
    ap.add_argument("--out", type=Path, default=OUT / "replay_n20.json")
    a = ap.parse_args(argv)
    stamp = _stamper()
    doc = run_replay(a, stamp)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"wrote {a.out}")
    return 0 if all(g["pass"] for g in doc["gates"].values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
