"""L5 T62: the census helpers of ``tools/l5tw_t62_census.py`` (the ``NaNs at k/53`` lines of CCBlade and the zeroed-strip fingerprint of the per-window ``bem_sectional.csv``)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t62_census as C  # noqa: E402

LINES = [
    "14:53:50 [INFO] [BEM-FSI] something else\n",
    "NaNs at 52/53: 1.5707963267948966 0.0 3.141591653589793\n",
    "NaNs at 52/53: 1.5707963267948966 0.0 3.141591653589793\n",
    "NaNs at 51/53: 1.5707963267948966 0.0 3.141591653589793\n",
    "NaNs at 52/53: 1e-06 0.0 1.5707963267948966\n",
    "NaNs at nonsense\n",
]


def test_parse_nan_lines_counts_per_strip_and_per_bracket_triple():
    r = C.parse_nan_lines(LINES)
    assert r["n_lines"] == 4 and r["n_strips"] == 53
    assert r["per_strip"] == {51: 1, 52: 3}
    assert r["triples"]["1.5707963267948966 0.0 3.141591653589793"] == 3
    assert r["triples"]["1e-06 0.0 1.5707963267948966"] == 1
    assert r["unparsed"] == 1  # a line that starts with 'NaNs at' but does not match the CCBlade format is reported, not dropped


def test_parse_nan_lines_on_a_log_without_any():
    r = C.parse_nan_lines(["a\n", "b\n"])
    assert r["n_lines"] == 0 and r["per_strip"] == {} and r["unparsed"] == 0


def test_tail_block_position_detects_lines_that_are_not_interleaved_with_the_timestamped_log():
    log = ["14:00:00 [INFO] a\n", "14:00:01 [INFO] b\n", "NaNs at 1/3: 1 0.0 2\n", "NaNs at 1/3: 1 0.0 2\n"]
    p = C.nan_block_position(log)
    assert p == {"first_line": 3, "last_line": 4, "n_lines": 2, "contiguous": True, "after_last_timestamp": True}
    mixed = ["NaNs at 1/3: 1 0.0 2\n", "14:00:01 [INFO] b\n", "NaNs at 1/3: 1 0.0 2\n"]
    pm = C.nan_block_position(mixed)
    assert pm["contiguous"] is False and pm["after_last_timestamp"] is False


def _table(n=5):
    return {
        "Np[N/m]": np.arange(1.0, n + 1),
        "Tp[N/m]": np.arange(1.0, n + 1),
        "alpha[deg]": np.arange(1.0, n + 1),
        "a": np.full(n, 0.3),
        "ap": np.full(n, 0.01),
        "W[m/s]": np.full(n, 50.0),
    }


def test_zeroed_mask_needs_all_five_exact_zeros_and_ignores_a_single_legitimate_zero():
    t = _table()
    t["Np[N/m]"][1] = 0.0  # one zero alone is not the fingerprint
    for k in ("Np[N/m]", "Tp[N/m]", "alpha[deg]", "a", "ap"):
        t[k][4] = 0.0
    t["W[m/s]"][4] = np.nan
    m = C.zeroed_mask(t)
    assert m.tolist() == [False, False, False, False, True]
    assert C.zeroed_with_finite_w(t).tolist() == [False] * 5  # NaN W: the row is the NaN-branch kind


def test_zeroed_mask_flags_the_row_when_w_is_finite_separately():
    t = _table()
    for k in ("Np[N/m]", "Tp[N/m]", "alpha[deg]", "a", "ap"):
        t[k][2] = 0.0
    assert C.zeroed_mask(t).tolist() == [False, False, True, False, False]
    assert C.zeroed_with_finite_w(t).tolist() == [False, False, True, False, False]


@pytest.mark.parametrize(
    "t,expected",
    [(0.01, "startup"), (19.99, "startup"), (20.0, "settled"), (53.99, "settled"), (54.0, "read"), (60.0, "read"), (60.01, "out")],
)
def test_time_class(t, expected):
    assert C.time_class(t) == expected


def test_census_windows_counts_strips_and_classes_and_windows_with_any():
    flags = {10.0: np.array([0, 0, 1], bool), 25.0: np.array([0, 1, 1], bool), 55.0: np.array([0, 0, 0], bool), 60.0: np.array([1, 0, 0], bool)}
    r = C.census_windows(flags)
    assert r["n_windows"] == {"startup": 1, "settled": 1, "read": 2, "out": 0, "all": 4}
    assert r["per_strip"]["startup"] == [0, 0, 1]
    assert r["per_strip"]["settled"] == [0, 1, 1]
    assert r["per_strip"]["read"] == [1, 0, 0]
    assert r["windows_with_any"] == {"startup": 1, "settled": 1, "read": 1, "out": 0, "all": 3}
    assert r["first_last_read_hit"] == [60.0, 60.0]


def test_parse_iterations_and_the_converged_iteration_is_the_last_of_each_window():
    text = "  TimeWindow  TotalIterations  Iterations  Convergence\n     1      13      13       1\n     2      27      14       1\n     3      30       3       0\n"
    it = C.parse_iterations(text)
    assert it == [(1, 13, 13, 1), (2, 27, 14, 1), (3, 30, 3, 0)]
    assert C.converged_windows(it) == [1, 2]  # a window without Convergence 1 has no converged iteration to read


def test_evaluation_fraction():
    f = C.evaluation_fraction(n_lines=9603, n_iterations=34613, calls_per_iteration=17, n_strips=53)
    assert f["per_call"] == pytest.approx(9603 / (34613 * 17))
    assert f["per_strip_evaluation"] == pytest.approx(9603 / (34613 * 17 * 53))
    assert f["lines_per_iteration"] == pytest.approx(9603 / 34613)
