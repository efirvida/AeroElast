"""L5 T61 long-run read: pure helpers of ``tools/l5tw_t61_longread.py`` (the 0.95 R twist under each read against OpenFAST, S5 error convention of ``l5tw_t53_core.s5_error_pct``)."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t61_longread as L  # noqa: E402


def test_error_is_value_minus_reference_over_reference_in_percent_of_a_negative_reference():
    # nose-down negative: a larger magnitude is positive, as the stored verdict tables and L148
    assert L.error_pct(-4.2889, -3.67061) == pytest.approx(16.84, abs=0.01)
    assert L.error_pct(-3.2890, -3.67061) == pytest.approx(-10.40, abs=0.01)


def test_twist_rows_carry_the_gap_and_the_s5_colour_against_both_references():
    rows = L.twist_rows({"production ring": -4.2878, "box_skin as fed": -3.7}, q0=-3.67061, stored=-3.67158)
    ring, fed = rows
    assert ring["name"] == "production ring" and ring["colour_q0"] == "RED" and ring["colour_stored"] == "RED"
    assert ring["gap_q0_deg"] == pytest.approx(-4.2878 + 3.67061)
    assert fed["colour_q0"] == "PASS" and fed["colour_stored"] == "PASS"  # 0.80 % and 0.78 %: inside 5 %


def test_the_band_is_exactly_five_percent_inclusive():
    assert L.colour(-3.67061 * 1.05, -3.67061) == "PASS"
    assert L.colour(-3.67061 * 1.0501, -3.67061) == "RED"
