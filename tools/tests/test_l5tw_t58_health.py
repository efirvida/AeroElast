"""L5 T58: pure helpers of ``tools/l5tw_t58_health.py`` (the pre-set verdict of README 6: all windows converged, mean iterations <= 1.5 x the reference's over the same windows, no non-finite value)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t58_health as H  # noqa: E402


def its(n, k=6, cap_at=None):
    rows = np.array([[w + 1, 0, k, 1] for w in range(n)], dtype=float)
    if cap_at is not None:
        rows[cap_at - 1, 2:4] = (30, 0)
    return rows


def test_iteration_stats_counts_converged_windows_and_the_cap():
    s = H.iteration_stats(its(10, cap_at=4))
    assert (s["windows"], s["converged"], s["at_cap"], s["max"]) == (10, 9, 1, 30)
    assert s["non_converged_windows"] == [4]
    assert s["mean"] == pytest.approx((9 * 6 + 30) / 10)


def test_verdict_healthy_only_when_complete_converged_finite_and_within_1p5_of_the_reference_mean():
    ref = H.iteration_stats(its(1000, k=6.4))
    ok = H.verdict(H.iteration_stats(its(1000, k=9.0)), ref, non_finite=0, expected=1000)
    assert ok["healthy"] is True and ok["ratio"] == pytest.approx(9.0 / 6.4)
    assert H.verdict(H.iteration_stats(its(1000, k=10.0)), ref, 0, 1000)["healthy"] is False  # 1.5625 x
    assert H.verdict(H.iteration_stats(its(1000, cap_at=44)), ref, 0, 1000)["healthy"] is False  # one window not converged
    assert H.verdict(H.iteration_stats(its(999)), ref, 0, 1000)["healthy"] is False  # the run did not reach the span
    assert H.verdict(H.iteration_stats(its(1000)), ref, 1, 1000)["healthy"] is False  # a non-finite value


def test_growth_is_max_displacement_of_the_last_5_s_over_the_previous_5_s_of_the_span():
    t = np.arange(1, 1001) * 0.01
    u = np.where(t <= 5.0, 1.0, 2.0)
    assert H.growth(t, u) == pytest.approx(2.0)
    assert H.growth(t, np.ones_like(t)) == pytest.approx(1.0)
