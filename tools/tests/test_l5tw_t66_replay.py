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


# --- an engine that reports the root search as unobservable (T66 follow-up): the failure fields are None, not zeros -------------------
from types import SimpleNamespace  # noqa: E402


def result(observable=True, **kw):
    r = {"Np": np.array([1.0, 2.0]), "thrust": 3.5, "root_search_observable": observable}
    r.update({"failed_strips": (52,), "failed_sector_strips": (51, 52), "n_failed_evaluations": 3} if observable else {"failed_strips": None, "failed_sector_strips": None, "n_failed_evaluations": None})
    r.update(kw)
    return SimpleNamespace(**r)


PART = SimpleNamespace(_applied_lengths=np.ones(2))


def test_dump_of_an_unobservable_result_carries_a_marker_and_no_zeros():
    d = R.dump(np.zeros((2, 3)), result(observable=False), PART)
    assert bool(d["root_search_observable"]) is False
    assert not set(R.T66_FIELDS) & set(d)  # absent, not 0 / empty
    assert float(d["thrust"]) == 3.5


def test_dump_of_an_observable_result_keeps_the_failure_fields():
    d = R.dump(np.zeros((2, 3)), result(), PART)
    assert bool(d["root_search_observable"]) is True
    assert d["failed_strips"].tolist() == [52] and int(d["n_failed_evaluations"]) == 3


def test_two_unobservable_results_are_compared_on_the_loads_only():
    a = {"c": R.dump(np.zeros((2, 3)), result(observable=False), PART)}
    b = {"c": R.dump(np.zeros((2, 3)), result(observable=False), PART)}
    assert R.compare(a, b)["bit_identical"] is True
    b["c"]["thrust"] = np.array(4.0)
    assert R.compare(a, b)["cases"]["c"]["differing_fields"] == ["thrust"]


def test_failure_fields_present_on_one_unobservable_side_are_not_compared():
    a = {"c": {**R.dump(np.zeros((2, 3)), result(observable=False), PART), "failed_strips": np.array([], dtype=int)}}
    b = {"c": R.dump(np.zeros((2, 3)), result(observable=False), PART)}
    out = R.compare(a, b)
    assert out["bit_identical"] is True and "failed_strips" not in out["cases"]["c"]["differing_fields"]


def test_observable_against_unobservable_is_not_identical():
    a = {"c": R.dump(np.zeros((2, 3)), result(), PART)}
    b = {"c": R.dump(np.zeros((2, 3)), result(observable=False), PART)}
    out = R.compare(a, b)
    assert out["bit_identical"] is False and "root_search_observable" in out["cases"]["c"]["differing_fields"]
