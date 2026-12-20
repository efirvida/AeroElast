"""L5 T86 (odd/tasks/l5-causal-study.md H.2 test 5; README logs/l5_twoway/t86/README.md): the T73 recipe on the T71 (Zhou 0 / 0) field with OpenFAST's Zhou-configuration profiles.

Pure helpers of ``tools/l5tw_t86_zhou_bands.py``: the pre-set reading rule (README 6), the stored-number arithmetic (the +1.934 pp split), the stored T71 flexible values from the per-window csv, the gates
(README 5) and the table rows in CCBlade's integral.  The participant job itself is verified by its gates, not here."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t73_bands as B73  # noqa: E402
import l5tw_t86_zhou_bands as K  # noqa: E402


# ------------------------------------------------------------------------------------------------------------
# configuration fixed in the README before any number
# ------------------------------------------------------------------------------------------------------------
def test_configuration_is_the_zhou_one_and_the_bands_and_predictions_are_the_preset_ones():
    assert K.PRECONE_DEG == 0.0  # Zhou: cone and tilt zero, straight structure
    assert K.BAND_EDGES == B73.BAND_EDGES == (0.5, 0.7, 0.875)  # T73's bands, imported not copied
    assert K.PRED_W12 == (-1.5, -1.0)  # H.2 test 5, quoted: W1 + W2 move the thrust delta by -1.0 .. -1.5 pp
    assert K.PRED_FLAP == (-0.3, -0.2)  # flap swap -0.2 .. -0.3 pp
    assert K.PARTLY_W12 == (-3.0, -0.5) and K.PARTLY_FLAP == (-0.6, -0.1)  # factor 2 of each band (README 6)


# ------------------------------------------------------------------------------------------------------------
# the reading rule (README 6), applied literally
# ------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize(
    "x1, x2, expected",
    [
        (-1.25, -0.25, "confirmed"),
        (-1.0, -0.2, "confirmed"),  # closed intervals: the edges are inside
        (-1.5, -0.3, "confirmed"),
        (-1.343, -0.3055, "partly"),  # the CCBlade analogue of D3 on the coned field (README 3): P1 inside, P2 outside by 0.0055 -> exactly one in band
        (-1.6, -0.25, "partly"),  # exactly one inside
        (-2.0, -0.4, "partly"),  # neither inside, both negative and inside the factor-2 ranges
        (-0.5, -0.1, "partly"),  # factor-2 edges inclusive
        (-3.0, -0.6, "partly"),
        (-3.01, -0.4, "not confirmed"),  # x1 outside its factor-2 range, x2 outside its band
        (-2.0, -0.61, "not confirmed"),
        (+0.5, -0.25, "partly"),  # x2 inside its band: exactly one inside is enough for "partly" whatever the other does
        (+0.5, +0.2, "not confirmed"),  # opposite sign on both
        (-2.0, +0.1, "not confirmed"),  # neither inside, one of the opposite sign
        (-0.2, -0.05, "not confirmed"),  # too small by more than a factor 2
    ],
)
def test_classify_reading_is_the_preset_rule(x1, x2, expected):
    assert K.classify_reading(x1, x2, gates_pass=True) == expected


def test_a_failed_gate_makes_the_reading_not_decided_whatever_the_numbers_are():
    assert K.classify_reading(-1.25, -0.25, gates_pass=False) == "not decided"
    assert K.classify_reading(+3.0, +3.0, gates_pass=False) == "not decided"


def test_in_band_is_closed_and_rejects_nan():
    assert K.in_band(-1.0, (-1.5, -1.0)) and K.in_band(-1.5, (-1.5, -1.0)) and not K.in_band(-0.9999, (-1.5, -1.0))
    assert not K.in_band(float("nan"), (-1.5, -1.0))


# ------------------------------------------------------------------------------------------------------------
# the stored numbers: the +1.934 pp split
# ------------------------------------------------------------------------------------------------------------
def _last(thrust, power, torque):
    return {"thrust_MN": thrust, "power_MW": power, "torque_MNm": torque}


def test_openfast_delta_and_the_ours_minus_openfast_split_reproduce_the_causal_study_numbers():
    flex, rigid = _last(2.1960684137279594, 15.258054340050377, 19.27297437783375), _last(2.538137, 16.416756, 20.73657)
    ours = {"D1": -6.847112236342701, "D2": -6.847112236342701, "D3": -11.542663386946595}
    s = K.openfast_split(ours, flex, rigid)
    assert s["of"]["D3"] == pytest.approx(-13.477152, abs=5e-7)
    assert s["of"]["D1"] == pytest.approx(-7.058043, abs=5e-7)
    assert s["of"]["D2"] == pytest.approx(-7.058041, abs=5e-7)
    assert s["ours_minus_of"]["D3"] == pytest.approx(1.934489, abs=5e-7)  # the part test 5 speaks to
    assert s["ours_minus_of"]["D1"] == pytest.approx(0.210931, abs=5e-7)
    assert s["gate"]["pass"]  # the arithmetic gate of README 5: -13.477 / -7.058 within 0.0005 pp, +1.934 / +0.211 within 0.001 pp


def test_the_split_gate_fails_when_the_stored_openfast_delta_is_not_the_quoted_one():
    flex, rigid = _last(2.1960684137279594, 15.258054340050377, 19.27297437783375), _last(2.50, 16.416756, 20.73657)
    ours = {"D1": -6.847112, "D2": -6.847112, "D3": -11.542663}
    assert not K.openfast_split(ours, flex, rigid)["gate"]["pass"]


# ------------------------------------------------------------------------------------------------------------
# the stored T71 flexible values (per-window csv, last whole revolution)
# ------------------------------------------------------------------------------------------------------------
def _csv(t_end=60.0, dt=0.01):
    t = np.round(np.arange(dt, t_end + dt / 2, dt), 6)
    return {"Time [s]": t, "Thrust [N]": 2.0e6 + t, "Torque [N.m]": 1.0e7 + 2 * t, "Power [W]": 1.5e7 + 3 * t}


def test_last_revolution_means_use_the_window_of_the_revolution_ending_at_t_end():
    cols = _csv()
    m = K.last_revolution_means(cols, t_rev=60.0 / 7.56, t_end=60.0, n_expected=794)
    t_sel = cols["Time [s]"][(cols["Time [s]"] > 60.0 - 60.0 / 7.56 + 1e-9) & (cols["Time [s]"] <= 60.0 + 1e-9)]
    assert t_sel.size == 794 and t_sel[0] == pytest.approx(52.07) and t_sel[-1] == pytest.approx(60.0)  # the 794 windows 52.07-60.00 s of T71
    assert m["thrust"] == pytest.approx(2.0e6 + t_sel.mean()) and m["torque"] == pytest.approx(1.0e7 + 2 * t_sel.mean()) and m["power"] == pytest.approx(1.5e7 + 3 * t_sel.mean())


def test_last_revolution_means_refuse_another_window_count():
    with pytest.raises(ValueError, match="794"):
        K.last_revolution_means(_csv(dt=0.02), t_rev=60.0 / 7.56, t_end=60.0, n_expected=794)  # 397 windows of 0.02 s


# ------------------------------------------------------------------------------------------------------------
# the gates (README 5)
# ------------------------------------------------------------------------------------------------------------
RIGID = {"power": 16.395658564450363e6, "torque": 20.709921474438444e6, "thrust": 2.5444669189532865e6}
FLEX = {"power": 15.273029420654911e6, "torque": 19.2919e6, "thrust": 2.250767667506297e6}


def test_closure_gate_passes_inside_the_t73_limits_and_reports_the_deltas():
    v0 = {k: v * 1.0005 for k, v in FLEX.items()}  # +0.05 %
    g = K.closure_gate(v0, RIGID, FLEX, RIGID)
    assert g["pass"] and g["limit_rel"] == 2e-3 and g["limit_pp"] == 0.2
    assert max(abs(v) for v in g["values_rel"].values()) == pytest.approx(5e-4)
    assert g["D_pp"]["D3"] == pytest.approx(100 * (v0["thrust"] - FLEX["thrust"]) / RIGID["thrust"])


def test_closure_gate_fails_at_the_t73_limits_not_wider():
    assert not K.closure_gate({k: v * 1.0021 for k, v in FLEX.items()}, RIGID, FLEX, RIGID)["pass"]  # 0.21 % > 0.2 %
    v0 = dict(FLEX, thrust=FLEX["thrust"] + 0.0021 * RIGID["thrust"])  # +0.21 pp of rigid in D3 (and 0.24 % in the value)
    g = K.closure_gate(v0, RIGID, FLEX, RIGID)
    assert not g["pass"] and g["D_pp"]["D3"] > 0.2


def test_rigid_gate_is_the_t73_limit_1e_4():
    assert K.rigid_gate(RIGID, RIGID)["pass"]
    assert K.rigid_gate({k: v * (1 + 0.9e-4) for k, v in RIGID.items()}, RIGID)["pass"]
    assert not K.rigid_gate({k: v * (1 + 1.1e-4) for k, v in RIGID.items()}, RIGID)["pass"]


def test_readback_gate_lists_every_quantity_that_misses():
    stored = {**_last(2.1960684137279594, 15.258054340050377, 19.27297437783375), "tip_flap_m": 14.495234866624687, "tip_edge_m": -1.5099576702267004, "tip_twist_deg": -3.703957272202319, "n": 794}
    of = {"rotor": {"thrust_MN": stored["thrust_MN"], "power_MW": stored["power_MW"], "torque_MNm": stored["torque_MNm"]}, "tip": {"TDxr": stored["tip_flap_m"], "TDyr": stored["tip_edge_m"]},
          "tip_rdzr_deg": stored["tip_twist_deg"], "n_samples": 794, "kp": [[0.0, 0.1, 0.2]], "z_qp": [0.0, 1.0]}
    ok = K.readback_gate(of, stored, kp_ref=[[0.0, 0.1, 0.2]], zqp_ref=[0.0, 1.0])
    assert ok["pass"] and ok["misses"] == []
    bad = dict(of, tip={"TDxr": stored["tip_flap_m"] * (1 + 2e-6), "TDyr": stored["tip_edge_m"]}, n_samples=793)
    g = K.readback_gate(bad, stored, kp_ref=[[0.0, 0.1, 0.2]], zqp_ref=[0.0, 1.0001])
    assert not g["pass"] and set(g["misses"]) == {"tip_flap_m", "n_samples", "z_qp"}


# ------------------------------------------------------------------------------------------------------------
# the rows (CCBlade integral only) and the reading inputs
# ------------------------------------------------------------------------------------------------------------
def _doc(effects_d3):
    """Job document with a rigid twin, a V0 and the variants; thrust changes chosen so that D3 moves by ``effects_d3[name]`` pp of rigid, power / torque by half of it."""
    doc = {"rigid": dict(RIGID), "variants": {"V0_ours": {"ccb": dict(FLEX), "ccb_spread_rel": {"power": 0.0, "torque": 0.0, "thrust": 0.0}}}}
    for name in ("flap", "edge", "twist_whole", "twist_inboard", "twist_W1", "twist_W2", "twist_W3"):
        e = effects_d3.get(name, 0.0)
        doc["variants"][name] = {"ccb": {"thrust": FLEX["thrust"] + e / 100 * RIGID["thrust"], "power": FLEX["power"] + 0.5 * e / 100 * RIGID["power"], "torque": FLEX["torque"] + 0.5 * e / 100 * RIGID["torque"]},
                                 "ccb_spread_rel": {"power": 0.0, "torque": 0.0, "thrust": 0.0}}
    return doc


SPLIT = {"of": {"D1": -7.058043, "D2": -7.058041, "D3": -13.477152}, "ours_minus_of": {"D1": 0.210931, "D2": 0.210929, "D3": 1.934489}}
S5_T71 = {"D1": -6.847112, "D2": -6.847112, "D3": -11.542663}


def test_rows_carry_the_effect_in_pp_of_rigid_the_rotor_change_and_the_share_of_the_ours_minus_openfast_part():
    eff = {"flap": -0.25, "twist_W1": -0.8, "twist_W2": -0.5, "twist_W3": 0.7, "twist_inboard": -0.1}
    eff["twist_whole"] = sum(eff[k] for k in ("twist_W1", "twist_W2", "twist_W3", "twist_inboard"))
    rows = K.ccb_rows(_doc(eff), S5_T71, SPLIT["of"])
    by = {r["id"]: r for r in rows}
    assert [r["id"] for r in rows] == ["F1", "E1", "W1", "W2", "W3", "inboard", "whole twist", B73.SUM_ROW]
    assert by["F1"]["effect"]["D3"] == pytest.approx(-0.25, abs=1e-9)
    assert by["W1"]["effect"]["D1"] == pytest.approx(-0.4, abs=1e-9)  # power moves half as much in this synthetic field
    assert by["F1"]["change"]["dT"] == pytest.approx(100 * (-0.25 / 100 * RIGID["thrust"]) / FLEX["thrust"], abs=1e-9)
    # share of the gap ours (T71 stored) - OpenFAST loose: thrust gap +1.934489, resolved; positive when the swap moves ours toward OpenFAST
    assert by["F1"]["share"]["D3"] == pytest.approx(0.25 / 1.934489, rel=1e-5)
    assert by["W1"]["share"]["D3"] == pytest.approx(0.8 / 1.934489, rel=1e-5)
    assert by["W3"]["share"]["D3"] == pytest.approx(-0.7 / 1.934489, rel=1e-5)
    assert by[B73.SUM_ROW]["effect"]["D3"] == pytest.approx(by["whole twist"]["effect"]["D3"], abs=1e-9)  # the masks partition the span


def test_a_gap_of_at_most_the_s5_resolution_has_no_share():
    rows = K.ccb_rows(_doc({"flap": -0.25}), {"D1": -7.0, "D2": -7.0, "D3": -11.5}, {"D1": -7.1, "D2": -7.1, "D3": -13.5})
    by = {r["id"]: r for r in rows}
    assert by["F1"]["share"]["D1"] is None and by["F1"]["share"]["D3"] is not None  # D1 gap 0.1 pp <= 0.2 pp: not resolved (S5 L185 (1))


def test_reading_inputs_are_w1_plus_w2_and_the_flap_effect_on_d3():
    rows = K.ccb_rows(_doc({"twist_W1": -0.8, "twist_W2": -0.5, "flap": -0.25}), S5_T71, SPLIT["of"])
    x1, x2 = K.reading_inputs(rows)
    assert x1 == pytest.approx(-1.3, abs=1e-9) and x2 == pytest.approx(-0.25, abs=1e-9)
    assert K.classify_reading(x1, x2, gates_pass=True) == "confirmed"


def test_the_gate_summary_withdraws_the_reading_on_the_gates_of_the_readme():
    ok_doc = {"gates": {"G-C closure": {"pass": True}, "G-T rigid twin": {"pass": True}}, "variants": {"twist_W1": {"gate_twist": {"pass": True}}, "twist_W2": {"gate_twist": {"pass": True}}}}
    assert K.gates_pass(ok_doc, readback_ok=True)
    assert not K.gates_pass(ok_doc, readback_ok=False)  # G-R
    bad = {"gates": {"G-C closure": {"pass": False}, "G-T rigid twin": {"pass": True}}, "variants": ok_doc["variants"]}
    assert not K.gates_pass(bad, readback_ok=True)  # G-C
    bad = {"gates": ok_doc["gates"], "variants": {"twist_W1": {"gate_twist": {"pass": True}}, "twist_W2": {"gate_twist": {"pass": False}}}}
    assert not K.gates_pass(bad, readback_ok=True)  # G-W of a needed variant
    other = {"gates": ok_doc["gates"], "variants": {**ok_doc["variants"], "twist_W3": {"gate_twist": {"pass": False}}}}
    assert K.gates_pass(other, readback_ok=True)  # a variant the prediction does not need does not withdraw the reading (it is reported failed)
