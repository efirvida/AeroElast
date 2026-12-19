"""L5 T75 (logs/l5_twoway/t75/README.md 0.1): the solve plan of ``tools/l5tw_t75_twin.py`` (the job itself is verified by its gates G-R2, G-L1, not unit tests)."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t75_twin as T  # noqa: E402


def test_plan_has_the_rotating_and_the_parked_cases_and_only_the_rotating_total_carries_the_centrifugal_load():
    plan = T.plan()
    names = [(p["state"], p["field"]) for p in plan]
    assert ("rot", "prod") in names and ("rot", "cf") in names and ("parked", "prod") in names
    assert len(plan) == len(set(names)) == 15
    rot_cf = {p["field"]: p["with_cf"] for p in plan if p["state"] == "rot"}
    assert rot_cf["prod"] is True and rot_cf["cf"] is True  # the stored twin's total and the centrifugal state alone
    assert all(not v for k, v in rot_cf.items() if k not in ("prod", "cf"))  # components and unit loads are increments
    assert not any(p["with_cf"] for p in plan if p["state"] == "parked")
    assert next(p for p in plan if p["state"] == "rot" and p["field"] == "cf")["field_file"] is None  # no aero field: f = 0


def test_plan_labels_are_the_keys_of_the_records():
    assert T.label({"state": "rot", "field": "gx"}) == "rot/gx"
