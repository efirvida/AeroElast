"""``bem.twist_estimator: box_skin`` against the T53 tool's stored ``skin_between_arc`` reads on the time-mean deformed state of run 11800098 (T126 ``ring_n20``, N20).

README ``logs/l5_twoway/t61/README.md`` section 4 (5), tolerance fixed by the parent before any run: at the strips bracketing 0.6 R and 0.95 R,
``|participant box_skin - T53 skin_between_arc| <= 0.06 deg`` (the distance 0.0514 deg measured between T53's ``skin_between_arc`` and ``box``, rounded up).
This is NOT a check against the T53 ``box`` read (webs included): the participant never receives web-node displacements.  Also asserted: the participant's ``ring`` read
equals T53's stored ``skin_arc`` at every strip (``1e-6`` deg, the same code path and data), the strips that read the box are finite, and the strips that fall back are exactly
the ones where the stored read is NaN or the ones the README names (the set is printed; a difference from T53's NaN set is reported by the one-pass tool, not asserted away here).

Reference RE-MEASURED on 2026-12-27 (T137, ``logs/l5_twoway/t137/README.md`` and ``RESULT.md``; tree 7b7a9842): run ``$SCRATCH/l5_twoway/t126/ring_n20-11800098`` on the corrected
mesher (f7f18809), its mean field ``logs/l5_twoway/t128/ring_n20/long/means.npz`` and the reads ``logs/l5_twoway/t137/reads_t137.json`` (``tools/l5tw_t53_reads.build`` through
``logs/l5_twoway/t137/regen.py``, working-tree ``aeroelast``, the estimator set to ``ring`` explicitly).  The assertions and the tolerances (1e-6 m of ``f1_field``, 1e-6 deg,
0.06 deg) are the ones of T61, unchanged.  The old reference was run 11786724 (T51) with ``logs/l5_twoway/t51/means.npz`` and ``logs/l5_twoway/t53/reads_t51.json``, all on the
pre-fix mesher: since f7f18809 moved 151 trailing-edge nodes by up to 1.09 mm the fixture's 1e-6 m guard rejected that field and the four tests errored at setup (L292).
The run's ``case/fluid.yaml`` has no ``twist_estimator`` key; nothing here reads a default: the fixture asks for ``box_skin`` explicitly and takes the ring read by removing the boxes.

Mesh: N20 chord-scaled of run 11800098, built by the participant's own ``_build_mesh`` from the run's ``case/fluid.yaml`` (about 4 min): run on SLURM.
Skipped when the run directory or the stored field is not on this machine.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
RUN = Path(os.environ.get("SCRATCH", "/nonexistent")) / "l5_twoway/t126/ring_n20-11800098"
MEANS = REPO / "logs/l5_twoway/t128/ring_n20/long/means.npz"
T53 = REPO / "logs/l5_twoway/t137/reads_t137.json"
R_ROTOR = 120.97
TOL_BOX_DEG = 0.06
TOL_RING_DEG = 1e-6

pytestmark = pytest.mark.skipif(not (RUN / "case/fluid.yaml").exists() or not MEANS.exists() or not T53.exists(), reason="run 11800098 / its stored field not available")


@pytest.fixture(scope="module")
def reads():
    import l5tw_t30_delta_split as T30

    su = T30.Setup(RUN, REPO)
    su.cfg["bem"]["twist_estimator"] = "box_skin"
    prod = su.participant()
    boxes = prod._strip_box_indices
    assert boxes is not None
    prod._strip_box_indices = None
    _, _, tw_ring, _, Uc = T30.f1_field(su, MEANS)
    prod._strip_box_indices = boxes
    _, tw_box = prod._compute_deformed_geometry(Uc)
    deg = lambda tw: np.degrees((tw - su.tw_ref) / prod._twist_mesh_to_bem)  # noqa: E731
    t53 = json.loads(T53.read_text())
    return {"ring": deg(tw_ring), "box": deg(tw_box), "t53": {k: np.asarray(v, float) for k, v in t53["strips"].items()}, "ref_r": np.asarray(t53["ref_r"], float), "prod": prod}


def _bracket(ref_r, station):
    hi = int(np.clip(np.searchsorted(ref_r, station * R_ROTOR, side="left"), 1, len(ref_r) - 1))
    return hi - 1, hi


@pytest.mark.parametrize("station", [0.6, 0.95])
def test_box_skin_agrees_with_the_t53_skin_between_arc_at_the_station(reads, station):
    lo, hi = _bracket(reads["ref_r"], station)
    stored = reads["t53"]["skin_between_arc"]
    for k in (lo, hi):
        assert np.isfinite(stored[k]) and np.isfinite(reads["box"][k]), f"strip {k}: no box read"
        assert abs(reads["box"][k] - stored[k]) <= TOL_BOX_DEG, f"strip {k}: box_skin {reads['box'][k]:.4f} vs T53 skin_between_arc {stored[k]:.4f} deg"


def test_ring_read_of_the_same_participant_is_the_t53_skin_arc(reads):
    assert np.abs(reads["ring"] - reads["t53"]["skin_arc"]).max() <= TOL_RING_DEG


def test_fallback_strips_read_the_ring_and_the_others_differ_from_it(reads):
    fallback = set(reads["prod"].box_skin_fallback_strips)
    nan_t53 = set(np.flatnonzero(np.isnan(reads["t53"]["skin_between_arc"])).tolist())
    print(f"\nfallback strips {sorted(fallback)} (r/R {[round(float(reads['ref_r'][k] / R_ROTOR), 4) for k in sorted(fallback)]}); T53 NaN strips {sorted(nan_t53)}")
    for k in fallback:
        assert reads["box"][k] == reads["ring"][k]
    assert any(reads["box"][k] != reads["ring"][k] for k in range(len(reads["box"])) if k not in fallback)
