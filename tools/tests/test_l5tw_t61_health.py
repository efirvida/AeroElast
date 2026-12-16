"""L5 T61: the pre-set "not worse than the reference" verdict of ``tools/l5tw_t61_health.py`` (README section 7).

HEALTHY iff the run reached the span, converged windows >= the reference's minus 1, mean iterations per window <= 1.5 x the reference's over the
same windows, no non-finite value, and the growth measure of the span <= 1.001 (the T51 health limit).  T58's "all windows converged" is not reused.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t58_health as H58  # noqa: E402
import l5tw_t61_health as H  # noqa: E402


def its(n, k=6.0, cap_at=()):
    rows = np.array([[w + 1, 0, k, 1] for w in range(n)], dtype=float)
    for c in cap_at:
        rows[c - 1, 2:4] = (30, 0)
    return H58.iteration_stats(rows)


REF = its(1000, k=6.4, cap_at=(44,))  # 999 converged, as run 11786724 over windows 1..1000


def verdict(new, growth=1.0, nf=0, expected=1000):
    return H.verdict_not_worse(new, REF, non_finite=nf, expected=expected, growth_new=growth)


def test_the_reference_itself_is_healthy_under_its_own_criterion():
    assert verdict(REF)["healthy"] is True


def test_one_fewer_converged_window_than_the_reference_passes_two_fewer_fails():
    assert verdict(its(1000, k=6.4, cap_at=(30, 44)))["healthy"] is True  # 998 = 999 - 1
    out = verdict(its(1000, k=6.4, cap_at=(30, 42, 44)))  # 997
    assert out["healthy"] is False and out["converged_ok"] is False


def test_iterations_within_1p5_of_the_reference_mean():
    assert verdict(its(1000, k=9.6))["healthy"] is True  # 1.5 x
    assert verdict(its(1000, k=9.7))["healthy"] is False


def test_non_finite_growth_and_span_each_fail_it():
    assert verdict(its(1000, k=6.4), nf=1)["healthy"] is False
    assert verdict(its(1000, k=6.4), growth=1.0011)["healthy"] is False
    assert verdict(its(1000, k=6.4), growth=1.001)["healthy"] is True
    assert verdict(its(999, k=6.4))["healthy"] is False  # the run did not reach 1000 windows


def test_a_missing_growth_value_is_not_healthy():
    assert H.verdict_not_worse(its(1000, k=6.4), REF, 0, 1000, growth_new=None)["healthy"] is False
    assert pytest.approx(H.GROWTH_LIMIT) == 1.001
