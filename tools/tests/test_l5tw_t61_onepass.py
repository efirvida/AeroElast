"""L5 T61: pure helpers of ``tools/l5tw_t61_onepass.py`` (README section 6: the pre-set reading against the T49 sensitivity range, and the agreement with the T53 stored reads)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t61_onepass as O  # noqa: E402


def test_effect_is_the_difference_in_percentage_points_of_the_rigid_value():
    new = {"thrust": 102.0, "torque": 50.2, "power": 30.0}
    base = {"thrust": 100.0, "torque": 50.0, "power": 30.0}
    rigid = {"thrust": 200.0, "torque": 100.0, "power": 60.0}
    assert O.effect_pp(new, base, rigid) == {"thrust": pytest.approx(1.0), "torque": pytest.approx(0.2), "power": 0.0}


@pytest.mark.parametrize(
    "value, consistent",
    [(0.15, True), (0.44, True), (0.05, True), (0.049, False), (1.32, True), (1.33, False), (-0.2, False), (0.0, False)],
)
def test_reading_is_positive_sign_and_within_a_factor_of_three_of_the_t49_range(value, consistent):
    out = O.reading(value, 0.15, 0.44)
    assert out["consistent"] is consistent
    assert out["band"] == pytest.approx((0.05, 1.32))
    assert out["sign_positive"] is (value > 0.0)


def test_agreement_compares_only_the_selected_finite_strips_and_reports_the_worst():
    a = np.array([1.0, 2.0, np.nan, 4.0])
    b = np.array([1.5, 2.0, 3.0, 4.2])
    out = O.agreement(a, b, [0, 1, 2])
    assert out["n"] == 2 and out["max_abs"] == pytest.approx(0.5) and out["worst_index"] == 0
    assert O.agreement(a, b, [2])["n"] == 0


def test_fallback_set_is_compared_with_the_t53_nan_set():
    stored = np.array([np.nan, 1.0, np.nan, 2.0])
    assert O.compare_fallback((0, 2), stored) == {"participant": [0, 2], "t53_nan": [0, 2], "only_participant": [], "only_t53": []}
    assert O.compare_fallback((0,), stored)["only_t53"] == [2]
    assert O.compare_fallback((0, 1, 2), stored)["only_participant"] == [1]
