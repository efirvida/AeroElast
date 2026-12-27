"""T140 item 6: proof on ONE stored key-less pre-T127 run that ``l5tw_t58_axial.build_participant`` reproduces the run's read with the pin and not without.

Run ``$SCRATCH/l5_twoway/t126/ring_n20-11800098`` (N20, corrected mesher f7f18809, code 137b3dff = before T127; no ``twist_estimator`` key and no
``bem_twist_estimator.json``, T137 B8: it read the ring by omission).  The first choice, run 11790528 (t64), cannot be rebuilt on today's tree at all: the
mesher was corrected after it and the rebuilt nodes are 1.09e-3 m from the stored ones, ``match_nodes`` stops (``pin_proof_run11790528_NODES_DO_NOT_MATCH.out``).  Reference, independent of any rebuild: the twist the run itself fed to the BEM, the
per-window csv mean stored in ``logs/l5_twoway/t128/ring_n20/long/means.npz`` (``strips``, column ``twist[deg]``; windows 54 / 56 / 58 / 60 s).  Compared with the
section rotation the rebuilt participant reads on the mean displacement field of the same windows (``U`` of the same file), with ``pin=True`` (the loader as
fixed) and ``pin=False`` (the loader as it was).  The mean of a field against the mean of fed values is not an identity: the closure of the ring read is the
size of that effect, the flat-cut read must miss it by much more.  Also: the rigid twin (zero displacement, ``l5tw_t5_rigid``) of both participants.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u logs/l5_twoway/t140/pin_proof.py
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
REPO = OUT.parents[2]
sys.path.insert(0, str(REPO / "tools"))
RUN = Path(os.environ["SCRATCH"]) / "l5_twoway/t126/ring_n20-11800098"
MEANS = REPO / "logs/l5_twoway/t128/ring_n20/long/means.npz"
R_ROTOR = 120.97


def read(part, U, X) -> dict:
    import l5tw_t58_axial as T58

    idx = T58.match_nodes(part._ref_coords, X)
    uc = U[idx]
    _, tw = part._compute_deformed_geometry(uc)
    _, res = part._compute_forces(uc)
    _, rig = part._compute_forces(np.zeros_like(uc))
    return {
        "effective": str(getattr(part, "twist_estimator_effective", "?")),
        "key_in_dictionary": part._bem_cfg.get("twist_estimator", "<absent>"),
        "rotation_deg": (np.degrees(np.asarray(tw) - np.asarray(part._ref_twist)) / float(part._twist_mesh_to_bem)).tolist(),
        "thrust_N": float(res.thrust), "torque_Nm": float(res.torque),
        "rigid_thrust_N": float(rig.thrust), "rigid_torque_Nm": float(rig.torque),
    }


def main() -> int:
    import l5tw_t58_axial as T58

    t0 = time.time()
    mz = np.load(MEANS)
    X, U = mz["X"], mz["U"]
    cols = [str(c) for c in mz["strip_cols"]]
    doc = {"run": str(RUN), "means": str(MEANS), "case_has_key": "twist_estimator" in (RUN / "case/fluid.yaml").read_text(), "reads": {}}
    for name, pin in (("pinned", True), ("unpinned", False)):
        part, _cfg = T58.build_participant(RUN, pin=pin)
        doc["reads"][name] = read(part, U, X)
        ref_r, ref_tw, sense = np.asarray(part._ref_r, float), np.asarray(part._ref_twist, float), float(part._twist_mesh_to_bem)
        print(f"[{time.time() - t0:6.1f} s] {name}: effective {doc['reads'][name]['effective']}", flush=True)
    csv = (mz["strips"][:, cols.index("twist[deg]")] - np.degrees(ref_tw)) / sense
    core = ref_r >= 0.5 * R_ROTOR
    doc["csv_rotation_deg"], doc["r_over_R"] = csv.tolist(), (ref_r / R_ROTOR).tolist()
    for name, rd in doc["reads"].items():
        d = np.abs(np.asarray(rd["rotation_deg"]) - csv)
        rd["closure_vs_csv_deg"] = {"max_all": float(d.max()), "max_r_ge_0p5R": float(d[core].max()), "mean_r_ge_0p5R": float(d[core].mean()), "strip_of_max": int(d.argmax())}
        print(name, rd["effective"], json.dumps(rd["closure_vs_csv_deg"]), "thrust", rd["thrust_N"], "torque", rd["torque_Nm"], "rigid", rd["rigid_thrust_N"], rd["rigid_torque_Nm"])
    a, b = doc["reads"]["pinned"], doc["reads"]["unpinned"]
    doc["pinned_minus_unpinned"] = {"max_abs_rotation_deg": float(np.abs(np.asarray(a["rotation_deg"]) - np.asarray(b["rotation_deg"])).max()),
                                    "thrust_pct": 100.0 * (a["thrust_N"] / b["thrust_N"] - 1.0), "torque_pct": 100.0 * (a["torque_Nm"] / b["torque_Nm"] - 1.0),
                                    "rigid_thrust_identical": a["rigid_thrust_N"] == b["rigid_thrust_N"], "rigid_torque_identical": a["rigid_torque_Nm"] == b["rigid_torque_Nm"]}
    print(json.dumps(doc["pinned_minus_unpinned"]))
    (OUT / "pin_proof.json").write_text(json.dumps(doc, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
