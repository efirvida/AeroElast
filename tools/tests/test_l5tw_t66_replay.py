"""L5 T66: the bit-identity comparison of ``tools/l5tw_t66_replay.py`` (the loads of the tree before T66 against the tree after it).

Metric: ``numpy.array_equal`` (NaN equal to NaN), no tolerance.  A field present on one side only (the T66 ``failed_*`` fields) is listed, not compared.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t66_replay as R  # noqa: E402


def case(**kw):
    base = {"forces": np.arange(6.0).reshape(2, 3), "Np": np.array([1.0, 0.0, np.nan]), "thrust": np.array(3.5)}
    base.update(kw)
    return base


def test_identical_cases_are_bit_identical_nan_included():
    out = R.compare({"c1": case()}, {"c1": case()})
    assert out["bit_identical"] is True and out["cases"]["c1"]["differing_fields"] == []


def test_one_ulp_is_a_difference_and_names_the_field():
    b = case(thrust=np.array(np.nextafter(3.5, 4.0)))
    out = R.compare({"c1": case()}, {"c1": b})
    assert out["bit_identical"] is False
    assert out["cases"]["c1"]["differing_fields"] == ["thrust"]
    assert out["cases"]["c1"]["max_abs_diff"]["thrust"] > 0.0


def test_fields_on_one_side_only_are_listed_not_compared():
    out = R.compare({"c1": case()}, {"c1": case(failed_strips=np.array([52]))})
    assert out["bit_identical"] is True
    assert out["cases"]["c1"]["only_in_new"] == ["failed_strips"] and out["cases"]["c1"]["only_in_old"] == []


def test_a_case_missing_on_one_side_is_not_identical():
    out = R.compare({"c1": case()}, {"c1": case(), "c2": case()})
    assert out["bit_identical"] is False and out["missing_cases"] == ["c2"]
