"""L5 two-way T137: regenerate the T53 strip reads on the corrected mesher (run t126/ring_n20-11800098), field tag ``t137``.

Pre-set: ``logs/l5_twoway/t137/README.md`` section 3.  The tools are not edited: the tag is registered in their tables and
``T33.structure_path`` is wrapped for this tag only; ``build_structure`` and ``l5tw_t53_reads.build`` run unchanged.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u logs/l5_twoway/t137/regen.py
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
REPO = OUT.parents[2]
sys.path.insert(0, str(REPO / "tools"))
TAG = "t137"
RUN = Path(os.environ["SCRATCH"]) / "l5_twoway/t126/ring_n20-11800098"
MEANS = REPO / "logs/l5_twoway/t128/ring_n20/long/means.npz"
OLD = REPO / "logs/l5_twoway/t53/reads_t51.json"


def main() -> int:
    import l5tw_t30_delta_split as T30
    import l5tw_t33_twist_diag as T33
    import l5tw_t53_reads as R

    original = T33.structure_path
    T33.structure_path = lambda mesh: OUT / f"structure_{mesh}.npz" if mesh == TAG else original(mesh)
    T33.FIELDS[TAG] = (TAG, MEANS)
    R.FIELD_TAGS[TAG] = TAG

    su = T30.Setup(RUN, REPO)
    key_in_case = su.cfg["bem"].get("twist_estimator", "<absent>")
    su.cfg["bem"]["twist_estimator"] = "ring"  # explicit: no reliance on the key-less default (flat_cut since T127)
    prod = su.participant()
    effective = prod.twist_estimator_effective
    if effective != "ring":
        raise RuntimeError(f"participant reads {effective}, not ring")
    T33.build_structure(su, MEANS, T33.structure_path(TAG))
    T33.use_snapshot(REPO)
    doc = R.build(TAG)
    doc["aeroelast"] = sys.modules["aeroelast"].__file__
    doc["t137"] = {"run": str(RUN), "twist_estimator_key_in_case": key_in_case, "twist_estimator_set": "ring", "twist_estimator_effective": effective}
    (OUT / f"reads_{TAG}.json").write_text(json.dumps(doc, indent=1) + "\n")

    old = json.loads(OLD.read_text())
    r = np.asarray(doc["ref_r"])
    print("aeroelast", doc["aeroelast"], "| key in case:", key_in_case, "| effective:", effective)
    print("ref_r equal to old:", float(np.abs(r - np.asarray(old["ref_r"])).max()))
    print("closure vs csv:", json.dumps(doc["closure"]))
    for k in R.READS:
        print(f"  station 0.95R {k:18s} old {old['station'][k]['value']:+.6f} new {doc['station'][k]['value']:+.6f} deg")
    for name, d in (("old", old), ("new", doc)):
        s = {k: np.asarray(v, float) for k, v in d["strips"].items()}
        gap = np.abs(s["skin_between_arc"] - s["box"])[r >= 0.5 * T33.R_ROTOR]
        nan = np.flatnonzero(np.isnan(s["skin_between_arc"])).tolist()
        print(f"{name}: max / mean |skin_between_arc - box| r/R>=0.5: {np.nanmax(gap):.4f} / {np.nanmean(gap):.4f} deg; NaN strips {nan}")
        for k in (28, 29, 46, 47):
            print(f"  {name} strip {k} r/R {r[k] / T33.R_ROTOR:.4f} skin_arc {s['skin_arc'][k]:+.6f} box {s['box'][k]:+.6f} skin_between_arc {s['skin_between_arc'][k]:+.6f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
