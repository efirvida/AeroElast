"""pytest plugin of T141 (``-p t141_report``): copy the arrays of the test's own ``reads`` fixture and every asserted value into ``measured.json``.

It changes no outcome: it only reads what the fixture returned.  The values are recomputed here from the arrays, not taken from the test
functions, so the table of ``RESULT.md`` is a second evaluation of each metric.  ``T141_OUT`` overrides the output path.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pytest

OUT = Path(os.environ.get("T141_OUT", Path(__file__).resolve().parent / "measured.json"))


def document(res: dict, mod) -> dict:
    """Every asserted quantity of the nine tests from the fixture result ``res`` (old tests 1 - 4, new tests 5 - 9)."""
    box, ring, ref_r = np.asarray(res["box"], float), np.asarray(res["ring"], float), np.asarray(res["ref_r"], float)
    between, arc = res["t53"]["skin_between_arc"], res["t53"]["skin_arc"]
    fallback = sorted(int(k) for k in res["prod"].box_skin_fallback_strips)
    nan_t53 = np.flatnonzero(np.isnan(between)).tolist()
    compared = [k for k in range(len(between)) if k not in fallback and np.isfinite(between[k])]
    reading_box = [k for k in range(len(box)) if k not in fallback]
    d_box = {k: float(abs(box[k] - between[k])) for k in compared}
    d_ring = [float(abs(ring[k] - arc[k])) for k in range(len(ring))]
    d_br = {k: float(abs(box[k] - ring[k])) for k in reading_box}
    stations = {str(st): [{"strip": int(k), "r_over_R": float(ref_r[k] / mod.R_ROTOR), "abs_box_minus_stored_deg": float(abs(box[k] - between[k])),
                           "abs_box_minus_ring_deg": float(abs(box[k] - ring[k]))} for k in mod._bracket(ref_r, st)] for st in (0.6, 0.95)}
    return {
        "bounds": {"TOL_BOX_DEG": mod.TOL_BOX_DEG, "TOL_RING_DEG": mod.TOL_RING_DEG, "TOL_ROUNDOFF_DEG": mod.TOL_ROUNDOFF_DEG, "DIFFER_FLOOR_DEG": mod.DIFFER_FLOOR_DEG},
        "t1_t2_t9_stations": stations,
        "t3_ring_vs_skin_arc_max_deg": max(d_ring),
        "t4_fallback_box_equals_ring": bool(all(box[k] == ring[k] for k in fallback)),
        "t5_compared_strips": compared,
        "t5_n_compared": len(compared),
        "t5_max_deg": max(d_box.values()),
        "t5_argmax_strip": max(d_box, key=d_box.get),
        "t5_per_strip_deg": d_box,
        "t6_max_deg": max(d_ring),
        "t6_argmax_strip": int(np.argmax(d_ring)),
        "t6_per_strip_deg": d_ring,
        "t7_fallback_strips": fallback,
        "t7_t53_nan_strips": nan_t53,
        "t7_nan_minus_fallback": sorted(set(nan_t53) - set(fallback)),
        "t7_fallback_minus_nan": sorted(set(fallback) - set(nan_t53)),
        "t7_box_finite_at_11": bool(np.isfinite(box[11])),
        "t8_n_reading_box": len(reading_box),
        "t8_n_differing": int(sum(v > mod.DIFFER_FLOOR_DEG for v in d_br.values())),
        "t8_min_deg": min(d_br.values()),
        "t8_argmin_strip": min(d_br, key=d_br.get),
        "t8_max_deg": max(d_br.values()),
        "t8_argmax_strip": max(d_br, key=d_br.get),
        "strips": {"r_over_R": (ref_r / mod.R_ROTOR).tolist(), "box_skin_deg": box.tolist(), "ring_deg": ring.tolist()},
    }


@pytest.hookimpl(hookwrapper=True)
def pytest_fixture_setup(fixturedef, request):
    outcome = yield
    if fixturedef.argname != "reads" or outcome.excinfo is not None:
        return
    res, mod = fixturedef.cached_result[0], request.module
    prod = res["prod"]
    doc = {"run": str(mod.RUN), "means": str(mod.MEANS), "reads_json": str(mod.T53), "twist_estimator_key": getattr(prod, "twist_estimator_key", None),
           "twist_estimator_effective": getattr(prod, "twist_estimator_effective", None)}
    if hasattr(prod, "_ref_coords"):  # the real participant (not the cached stand-in of ``t141_mutate``): repeat the node-distance query of ``f1_field``
        from scipy.spatial import cKDTree

        dist, idx = cKDTree(np.load(mod.MEANS)["X"]).query(np.asarray(prod._ref_coords))
        doc |= {"guard_max_distance_m": float(dist.max()), "guard_unique": bool(len(np.unique(idx)) == len(idx)), "coupling_nodes": int(len(idx)),
                "n_box_nodes": [None if b is None else int(len(b)) for b in prod._strip_box_indices]}
    doc |= document(res, mod)
    OUT.write_text(json.dumps(doc, indent=1) + "\n")
    print("\nT141 measured:", json.dumps({k: v for k, v in doc.items() if k not in ("strips", "t5_per_strip_deg", "t6_per_strip_deg", "t5_compared_strips", "n_box_nodes")}))
