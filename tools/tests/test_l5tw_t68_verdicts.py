"""L5 T68 (odd/tasks/l5-two-way.md S5 S11): the per-row verdict classes of README section 2.3 applied to the measured terms of B2 / B3 / B5 (glue of ``tools/l5tw_t68_verdicts.py``).

The class rule itself is pinned in ``test_l5tw_t68_span.py``; here the terms handed to it are checked to add up to the gap they explain (a decomposition that does not close is not a decomposition)."""

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t68_instrument as INS  # noqa: E402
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


def _instrument(b3a=True, b3c=True, b3b=None):
    b3b = {"twist (V1)": {"pass": True}, "flap -> prebend (V2)": {"pass": True}} if b3b is None else b3b
    return {"gates": {"G-B3a replay closure": {"pass": b3a}, "G-B3c rigid twin against T65": {"pass": b3c}}, "sets": {"stored": {"gates_B3b": b3b}}}


def test_gates_b3_passes_only_when_every_gate_is_present_and_passed():
    assert K.gates_b3(_instrument(), "stored") is True
    assert K.gates_b3(_instrument(b3a=False), "stored") is False
    assert K.gates_b3(_instrument(b3b={"twist (V1)": {"pass": True}, "flap -> prebend (V2)": {"pass": False}}), "stored") is False


def test_gates_b3_does_not_pass_a_missing_gate():
    """A ``None`` entry of ``gates_B3b`` (a gate nobody evaluated), an empty set of gates, a missing gate key and a gate without a ``pass`` field are not passes."""
    assert K.gates_b3(_instrument(b3b={"twist (V1)": {"pass": True}, "flap -> prebend (V2)": None}), "stored") is False
    assert K.gates_b3(_instrument(b3b={}), "stored") is False
    ins = _instrument()
    del ins["gates"]["G-B3c rigid twin against T65"]
    assert K.gates_b3(ins, "stored") is False
    assert K.gates_b3(_instrument(b3b={"twist (V1)": {"value": 1.0}}), "stored") is False


def _instrument_doc():
    def v(d1, d2, d3):
        return {"D_fed": {"D1": d1, "D2": d2, "D3": d3}, "D_axial": {"D1": d1, "D2": d2, "D3": d3}}

    variants = {"V0_ours": v(-4.0, -4.0, -11.0), "V1_twist": v(-4.1, -4.1, -11.1), "V2_flap": v(-4.1, -4.1, -11.1), "V3_edge": v(-4.0, -4.0, -11.0), "V4_axial_only": v(-4.0, -4.0, -11.0), "V5_all3": v(-5.0, -5.0, -12.0)}
    return {"sets": {"stored": {"variants": variants}, "carrier_fo": {"variants": variants}}}


def test_build_reading_takes_the_q0_reference_for_carrier_fo_and_the_stored_one_for_stored():
    refs = {k: {"stored": s, "q0": q} for k, s, q in (("D1", -2.7, -3.96), ("D2", -2.71, -3.97), ("D3", -11.78, -12.17))}
    out = INS.build_reading(_instrument_doc(), {}, refs)
    assert out["carrier_fo"]["D1"]["ref"] == -3.96 and out["stored"]["D1"]["ref"] == -2.7
    assert out["carrier_fo"]["D3"]["gap"] == pytest.approx(-11.0 - (-12.17)) and out["stored"]["D3"]["gap"] == pytest.approx(-11.0 - (-11.78))


def test_render_prints_the_overshoot_flag_beside_the_class_and_the_stored_classes_do_not_change():
    doc = {"rows": {"D1 / carrier_fo": {"gap_pp": 0.0013, "terms_pp": {"a": -0.3746, "b": 0.3951}, **__import__("l5tw_t68_span").row_verdict({"a": -0.3746, "b": 0.3951}, 0.0013, True)}}}
    md = K.render(doc)
    assert "CAUSE MEASURED" in md and "OVERSHOOT" in md
    plain = {"rows": {"F1 / stored": {"gap_log": -1.0, "terms_log": {"a": -0.85}, **__import__("l5tw_t68_span").row_verdict({"a": -0.85}, -1.0, True)}}}
    assert "OVERSHOOT" not in K.render(plain)
