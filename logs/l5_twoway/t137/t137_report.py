"""pytest plugin of T137 (``-p t137_report``): copy the arrays of the test's own ``reads`` fixture into ``measured.json``.

It changes no outcome: it only reads what the fixture returned and repeats the node-distance query of ``f1_field``.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

OUT = Path(__file__).resolve().parent


@pytest.hookimpl(hookwrapper=True)
def pytest_fixture_setup(fixturedef, request):
    outcome = yield
    if fixturedef.argname != "reads" or outcome.excinfo is not None:
        return
    from scipy.spatial import cKDTree

    res = fixturedef.cached_result[0]
    mod = request.module
    prod, ref_r = res["prod"], res["ref_r"]
    dist, idx = cKDTree(np.load(mod.MEANS)["X"]).query(np.asarray(prod._ref_coords))
    stored = res["t53"]
    doc = {
        "run": str(mod.RUN),
        "means": str(mod.MEANS),
        "reads_json": str(mod.T53),
        "twist_estimator_key": prod.twist_estimator_key,
        "twist_estimator_effective": prod.twist_estimator_effective,
        "cut_operators_built": prod._strip_cut_operators is not None,
        "guard_max_distance_m": float(dist.max()),
        "guard_unique": bool(len(np.unique(idx)) == len(idx)),
        "coupling_nodes": int(len(idx)),
        "ring_vs_skin_arc_max_deg": float(np.abs(res["ring"] - stored["skin_arc"]).max()),
        "box_vs_skin_between_arc_max_deg_all_strips": float(np.nanmax(np.abs(res["box"] - stored["skin_between_arc"]))),
        "fallback_strips": [int(k) for k in prod.box_skin_fallback_strips],
        "t53_nan_strips": np.flatnonzero(np.isnan(stored["skin_between_arc"])).tolist(),
        "n_strips_box_differs_from_ring": int(np.sum(res["box"] != res["ring"])),
        "stations": {},
        "strips": {
            "r_over_R": (ref_r / mod.R_ROTOR).tolist(),
            "box_skin_deg": res["box"].tolist(),
            "ring_deg": res["ring"].tolist(),
            "n_box_nodes": [None if b is None else int(len(b)) for b in prod._strip_box_indices],
            "n_ring_nodes": [int(len(g)) for g in prod._strip_ring_indices],
        },
    }
    for station in (0.6, 0.95):
        doc["stations"][str(station)] = [
            {
                "strip": int(k),
                "r_over_R": float(ref_r[k] / mod.R_ROTOR),
                "box_skin_deg": float(res["box"][k]),
                "ring_deg": float(res["ring"][k]),
                "stored_skin_between_arc_deg": float(stored["skin_between_arc"][k]),
                "stored_skin_arc_deg": float(stored["skin_arc"][k]),
                "abs_box_minus_stored_deg": float(abs(res["box"][k] - stored["skin_between_arc"][k])),
            }
            for k in mod._bracket(ref_r, station)
        ]
    (OUT / "measured.json").write_text(json.dumps(doc, indent=1) + "\n")
    print("\nT137 measured:", json.dumps({k: v for k, v in doc.items() if k not in ("stations", "strips")}))
