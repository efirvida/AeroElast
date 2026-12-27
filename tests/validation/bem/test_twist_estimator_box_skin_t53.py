"""``bem.twist_estimator: box_skin`` against the T53 tool's stored ``skin_between_arc`` reads on the time-mean deformed state of run 11800098 (T126 ``ring_n20``, N20).

README ``logs/l5_twoway/t61/README.md`` section 4 (5), tolerance fixed by the parent before any run: at the strips bracketing 0.6 R and 0.95 R,
``|participant box_skin - T53 skin_between_arc| <= 0.06 deg`` (the distance 0.0514 deg measured between T53's ``skin_between_arc`` and ``box``, rounded up).
This is NOT a check against the T53 ``box`` read (webs included): the participant never receives web-node displacements.  Also asserted: the participant's ``ring`` read
equals T53's stored ``skin_arc`` at every strip (``1e-6`` deg, the same code path and data), and on the participant's fallback strips the ``box_skin`` read IS the ring read.

T141 (2026-12-27; pre-set ``logs/l5_twoway/t141/README.md``, results ``RESULT.md``).  The four tests above are unchanged (names, assertions, ``0.06`` / ``1e-6`` deg).  They left three
gaps (L322): the fallback set was printed, not asserted (an earlier version of this text said "exactly"; the sets differ by strip 11); 4 of the 42 strips with a stored read were
compared; ``0.06`` deg bounds a distance that measures 1e-13 deg and comes from another quantity (T53 ``skin_between_arc`` against ``box``, field O20).  Five tests are ADDED:

* ``box_skin`` against the stored ``skin_between_arc`` on EVERY strip that reads the box and has a stored read (42 strips: 4 - 10, 12 - 36, 38 - 47), and the ring against the stored
  ``skin_arc`` on all 53, each strip within ``TOL_ROUNDOFF_DEG = 1e-11`` deg: about 20 times the largest round-off measured in three T137 jobs (5.3e-13 deg; it moves by a factor
  1.6 between identical runs).  A failure names every strip beyond the bound.
* the participant's fallback strips are ``EXPECTED_FALLBACK`` (its own rule on this mesh: 0 - 3 inboard of the webs, 37 a seam ring whose nearest window is 1.16 m away against
  the 1.0 m borrow, 48 - 52 outboard of the web ends at z 112.22 m); the NaN strips of the stored ``skin_between_arc`` are ``EXPECTED_T53_NAN``; the two differ by strip 11 only
  (documented, ``logs/l5_twoway/t61/README.md`` section 2: the T53 tool takes donor rings above z = 36.5 m only, the participant every ring).  A change of either set fails.
* every strip that reads the box differs from the ring by more than ``DIFFER_FLOOR_DEG = 1e-9`` deg (100 x the round-off tolerance), the count and the extremes given.
* at the four station strips ``box_skin`` and ring differ by more than ``TOL_BOX_DEG``: otherwise the loose station tests could not tell the box read from the ring read.

What this file does NOT cover.  (1) One mesh, N20, one time-mean field: no convergence statement.  (2) The stored reference was produced with the SAME estimator code
(``section_contour.ring_section_rotation``, the same weights) by a tool with its own node selection, so agreement to round-off is a REGRESSION guard of the node set, the weights
and the fallback rule, not an independent check that ``box_skin`` is the right section rotation.  (3) The expected lists are today's outcome of the rule, not derived independently.
(4) Strip 11 reads the box and has no stored read: only "finite" and "differs from the ring".  (5) Strip 47 (r/R 0.9605) is beyond ``CORE_MAX_RR = 0.96`` of
``tools/l5tw_t33_twist_diag.py``, where that tool declares the RING read defective: the box read is compared there (its own web window), and ring against ring says nothing about
the ring being a good read.  (6) Nothing here depends on ``tools/l5tw_t33_twist_diag.py`` at run time (only ``l5tw_t30_delta_split`` is imported), on its metadata flag
``production_skin_edges_inside_full_mesh``, or on the reads it stores at the tip through a lent window (``skin_noTE_*``, ``full_noTE_arc``, ``book`` at strips 48 / 49): of the
stored file only ``ref_r``, ``skin_arc`` and ``skin_between_arc`` are read, and at strips 48 - 52 only that ``skin_between_arc`` is NaN.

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
# T141 (basis of each: logs/l5_twoway/t141/README.md section 3; module docstring)
TOL_ROUNDOFF_DEG = 1e-11  # about 20 x the largest measured round-off of either comparison (5.3e-13 deg, three T137 jobs)
DIFFER_FLOOR_DEG = 1e-9  # 100 x TOL_ROUNDOFF_DEG: a distance that cannot be round-off
N_STRIPS = 53
EXPECTED_FALLBACK = (0, 1, 2, 3, 37, 48, 49, 50, 51, 52)  # the participant's own rule on the N20 mesh of run 11800098
EXPECTED_T53_NAN = (0, 1, 2, 3, 11, 37, 48, 49, 50, 51, 52)  # NaN entries of the stored ``skin_between_arc``
DOCUMENTED_DIFFERENCE = {11}  # t61 README section 2: donor rings above z = 36.5 m only in the T53 tool
EXPECTED_COMPARED = tuple(k for k in range(N_STRIPS) if k not in EXPECTED_T53_NAN)  # 42 strips: box read AND stored read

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


# --- T141: the tests below are additions; nothing above this line was changed by T141 except the docstring and the new constants ---


def _beyond(measured, stored, strips, tol):
    """One line per strip of ``strips`` whose ``abs(measured - stored)`` is not within ``tol`` (a NaN on either side counts as beyond)."""
    return [
        f"strip {k}: {measured[k]:+.15f} vs stored {stored[k]:+.15f} deg, distance {abs(measured[k] - stored[k]):.3e}"
        for k in strips
        if not abs(measured[k] - stored[k]) <= tol
    ]


def test_box_skin_equals_the_stored_skin_between_arc_on_every_strip_that_reads_the_box(reads):
    stored = reads["t53"]["skin_between_arc"]
    fallback = set(reads["prod"].box_skin_fallback_strips)
    compared = tuple(k for k in range(len(stored)) if k not in fallback and np.isfinite(stored[k]))
    assert compared == EXPECTED_COMPARED, (
        f"strips with a box read and a stored read: {len(compared)} against {len(EXPECTED_COMPARED)} expected; "
        f"gained {sorted(set(compared) - set(EXPECTED_COMPARED))}, lost {sorted(set(EXPECTED_COMPARED) - set(compared))}"
    )
    bad = _beyond(reads["box"], stored, compared, TOL_ROUNDOFF_DEG)
    assert not bad, f"box_skin vs T53 skin_between_arc: {len(bad)} of {len(compared)} strips beyond {TOL_ROUNDOFF_DEG:g} deg: " + "; ".join(bad)


def test_ring_read_equals_the_stored_skin_arc_on_every_strip(reads):
    stored = reads["t53"]["skin_arc"]
    assert len(stored) == len(reads["ring"]) == N_STRIPS
    bad = _beyond(reads["ring"], stored, range(N_STRIPS), TOL_ROUNDOFF_DEG)
    assert not bad, f"ring vs T53 skin_arc: {len(bad)} of {N_STRIPS} strips beyond {TOL_ROUNDOFF_DEG:g} deg: " + "; ".join(bad)


def test_fallback_set_is_the_expected_one_and_differs_from_the_t53_nan_set_by_strip_11_only(reads):
    stored = reads["t53"]["skin_between_arc"]
    assert len(stored) == len(reads["box"]) == N_STRIPS
    fallback = set(reads["prod"].box_skin_fallback_strips)
    nan_t53 = set(np.flatnonzero(np.isnan(stored)).tolist())
    assert fallback == set(EXPECTED_FALLBACK), (
        f"participant fallback strips {sorted(fallback)}: gained {sorted(fallback - set(EXPECTED_FALLBACK))}, lost {sorted(set(EXPECTED_FALLBACK) - fallback)}"
    )
    assert nan_t53 == set(EXPECTED_T53_NAN), (
        f"stored skin_between_arc NaN strips {sorted(nan_t53)}: gained {sorted(nan_t53 - set(EXPECTED_T53_NAN))}, lost {sorted(set(EXPECTED_T53_NAN) - nan_t53)}"
    )
    assert nan_t53 - fallback == DOCUMENTED_DIFFERENCE, f"T53 NaN strips the participant reads with a box: {sorted(nan_t53 - fallback)}, documented {sorted(DOCUMENTED_DIFFERENCE)}"
    assert fallback - nan_t53 == set(), f"participant fallback strips with a stored T53 read: {sorted(fallback - nan_t53)}"
    for k in sorted(DOCUMENTED_DIFFERENCE):
        assert np.isfinite(reads["box"][k]), f"strip {k}: the participant reads the box there and the read is not finite"


def test_every_strip_that_reads_the_box_differs_from_the_ring_beyond_round_off(reads):
    fallback = set(reads["prod"].box_skin_fallback_strips)
    reading_box = [k for k in range(len(reads["box"])) if k not in fallback]
    distance = {k: abs(reads["box"][k] - reads["ring"][k]) for k in reading_box}
    differing = [k for k in reading_box if distance[k] > DIFFER_FLOOR_DEG]
    lo, hi = min(reading_box, key=distance.get), max(reading_box, key=distance.get)
    summary = (
        f"{len(differing)} of {len(reading_box)} strips that read the box differ from the ring by more than {DIFFER_FLOOR_DEG:g} deg; "
        f"smallest |box_skin - ring| {distance[lo]:.6f} deg (strip {lo}), largest {distance[hi]:.6f} deg (strip {hi})"
    )
    print("\n" + summary)
    same = {k: float(distance[k]) for k in reading_box if k not in differing}
    assert len(differing) == len(reading_box), summary + f"; at or under the floor: {same}"


@pytest.mark.parametrize("station", [0.6, 0.95])
def test_the_loose_station_bound_can_tell_the_box_from_the_ring(reads, station):
    for k in _bracket(reads["ref_r"], station):
        distance = abs(reads["box"][k] - reads["ring"][k])
        assert distance > TOL_BOX_DEG, f"strip {k}: |box_skin - ring| {distance:.4f} deg is within the {TOL_BOX_DEG} deg of the station test, which could not tell them apart"
