"""T140 item 5: recompute the T53 strip reads from the TRACKED structures and mean fields and compare with the TRACKED reads.

Nothing tracked is written: the recomputed documents go to ``$SCRATCH/tmp/l5_t140/reads/<stage>_<field>.json`` and the comparison to
``logs/l5_twoway/t140/reads_<stage>.json``.  Run once with the tool as committed (``--stage before``: how well today's tree reproduces
each stored file) and once with the fixed tool (``--stage after``: what the fix moves).

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u logs/l5_twoway/t140/reads_recompute.py --stage before
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
REPO = OUT.parents[2]
sys.path.insert(0, str(REPO / "tools"))
T137 = REPO / "logs/l5_twoway/t137"
STORED = {"t137": T137 / "reads_t137.json", "t51": REPO / "logs/l5_twoway/t53/reads_t51.json", "o20": REPO / "logs/l5_twoway/t53/reads_o20.json", "o30": REPO / "logs/l5_twoway/t53/reads_o30.json"}
TOL = 1e-9  # deg: above round-off (identical reruns differ by 1e-13, T137 B13)


def _differs(a, b) -> bool:
    if a is None or b is None:
        return a is not b
    a, b = float(a), float(b)
    return not ((np.isnan(a) and np.isnan(b)) or abs(a - b) <= TOL)


def compare(new: dict, old: dict) -> dict:
    moved, worst = [], 0.0
    for key, row in new["strips"].items():
        for k, (x, y) in enumerate(zip(row, old["strips"][key], strict=True)):
            if _differs(x, y):
                moved.append({"strip": k, "read": key, "stored": y, "now": x})
            elif x is not None and y is not None and not np.isnan(float(x)):
                worst = max(worst, abs(float(x) - float(y)))
    book = [{"strip": k, "key": kk, "stored": o.get(kk), "now": n.get(kk)} for k, (n, o) in enumerate(zip(new["book"], old["book"], strict=True)) for kk in ("f_min", "n_skin_removed") if _differs(n.get(kk), o.get(kk))]
    station = {k: {"stored": old["station"][k]["value"], "now": v["value"]} for k, v in new["station"].items() if _differs(v["value"], old["station"][k]["value"])}
    return {"n_moved": len(moved), "moved": moved, "book_moved": book, "station_moved": station, "max_abs_diff_of_the_unmoved_deg": worst}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True, choices=["before", "after"])
    a = ap.parse_args()
    import l5tw_t33_twist_diag as T33
    import l5tw_t53_reads as R

    original = T33.structure_path
    T33.structure_path = lambda mesh: T137 / f"structure_{mesh}.npz" if mesh == "t137" else original(mesh)
    T33.FIELDS["t137"] = ("t137", REPO / "logs/l5_twoway/t128/ring_n20/long/means.npz")
    R.FIELD_TAGS["t137"] = "t137"
    T33.use_snapshot(REPO)
    scratch = Path(os.environ["SCRATCH"]) / "tmp/l5_t140/reads"
    scratch.mkdir(parents=True, exist_ok=True)
    report = {"stage": a.stage, "tolerance_deg": TOL, "aeroelast": sys.modules["aeroelast"].__file__, "fields": {}}
    for field, stored in STORED.items():
        try:
            doc = R.build(field)
        except Exception as exc:  # a field whose structure or means is gone is reported, not hidden
            report["fields"][field] = {"error": f"{type(exc).__name__}: {exc}"}
            continue
        (scratch / f"{a.stage}_{field}.json").write_text(json.dumps(doc, indent=1) + "\n")
        report["fields"][field] = compare(doc, json.loads(stored.read_text()))
        f = report["fields"][field]
        print(field, "moved", f["n_moved"], "book", len(f["book_moved"]), "station", list(f["station_moved"]), "unmoved max", f["max_abs_diff_of_the_unmoved_deg"])
        for row in f["moved"][:12]:
            print("   ", row)
    (OUT / f"reads_{a.stage}.json").write_text(json.dumps(report, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
