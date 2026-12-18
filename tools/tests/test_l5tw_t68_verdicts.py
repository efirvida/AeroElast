"""L5 T68 (odd/tasks/l5-two-way.md S5 S11): the per-row verdict classes of README section 2.3 applied to the measured terms of B2 / B3 / B5 (glue of ``tools/l5tw_t68_verdicts.py``).

The class rule itself is pinned in ``test_l5tw_t68_span.py``; here the terms handed to it are checked to add up to the gap they explain (a decomposition that does not close is not a decomposition)."""

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t68_verdicts as K  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
T68 = REPO / "logs/l5_twoway/t68"


def test_log_decomposition_of_a_deflection_ratio_closes_exactly():
    d = K.log_terms(deflection_ratio=0.9, moment_ratio=1.05)
    assert d["gap"] == pytest.approx(d["loads"] + d["compliance"], rel=1e-12)
    assert d["compliance"] == pytest.approx(__import__("math").log(0.9 / 1.05))


def test_twist_terms_are_the_read_definition_and_the_residual_and_add_up_to_the_gap():
    t = K.twist_terms(ring=-4.3214, box=-3.3283, ref=-3.6706)
    assert t["gap"] == pytest.approx(-0.6508, abs=1e-4)
    assert t["read definition"] + t["remainder"] == pytest.approx(t["gap"], abs=1e-12)
    assert t["read definition"] == pytest.approx(-0.9931, abs=1e-4)


@pytest.mark.skipif(not (T68 / "instrument_reading.json").exists(), reason="B3 outputs not present")
def test_stored_b3_reading_splits_each_d_gap_into_deformation_plus_aero_response_exactly():
    reading = json.load(open(T68 / "instrument_reading.json"))
    for sname, rows in reading.items():
        for k, r in rows.items():
            deformation, aero = r["ours"] - r["V5_all"], r["V5_all"] - r["ref"]
            assert deformation + aero == pytest.approx(r["gap"], abs=1e-9), (sname, k)
