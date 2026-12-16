"""L5 two-way T46: pure helpers of ``tools/l5tw_t46_frame_rerun.py`` (change classes, report rows, 1P read, hand-off check)."""

import copy
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t46_frame_rerun as K  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
REAL_REPORT = REPO / "logs/l5_twoway/t24/tight60_false_report.json"


def _report(scale=1.0):
    """A report with the structure of ``tools/l5tw_t5f_report.py`` (label n20), values scaled by ``scale`` where the row is a plain quantity."""
    def fx(q, verdict="PASS"):
        return {"ours": q * scale, "verdict": verdict, "rel_pct": 0.5}

    def dl(pp, verdict="PASS"):
        return {"ours_pp": pp, "diff_pp": 0.1, "verdict": verdict}

    sonata = {
        "flex_vs_of_flex": {"power_MW": fx(15.4), "torque_MNm": fx(19.4), "thrust_MN": fx(2.24)},
        "delta_vs_of": {"power_MW": dl(-2.7), "torque_MNm": dl(-2.7), "thrust_MN": dl(-10.1, "RED")},
        "tip_flap_m": {"ours": 14.1 * scale, "verdict": "RED", "rel_pct_abs": -6.2},
        "tip_edge_m": {"ours": 1.4 * scale, "verdict": "RED", "rel_pct_abs": -8.0},
    }
    verdict = {k: {"ours": v * scale, "verdict": "RED", "rel_pct": -5.0} for k, v in (
        ("tip_flap", 14.2), ("tip_edge", 1.4), ("twist_0.6", -1.0), ("twist_0.8", -1.5), ("twist_0.95", -2.0),
        ("twist_prod_0.6", -1.1), ("twist_prod_0.8", -2.1), ("twist_prod_0.95", -2.5))}
    return {"base": {"vs": {"n20": {"sonata": sonata}}}, "verdict": {"n20": verdict}}


# ---- change and classes -------------------------------------------------------------------------------------------
def test_change_relative_is_percent_of_the_reference_magnitude():
    assert K.change(-2.0, -2.002, "rel") == pytest.approx(-0.1)
    assert K.change(2.0, 2.002, "rel") == pytest.approx(0.1)


def test_change_in_pp_is_the_plain_difference_and_zero_reference_is_rejected_for_rel():
    assert K.change(-2.7, -2.65, "pp") == pytest.approx(0.05)
    with pytest.raises(ValueError):
        K.change(0.0, 1.0, "rel")


@pytest.mark.parametrize(
    "d,kind,cls",
    [
        (0.01, "rel", "IDENTICAL"),            # T34's own 1e-4 (fraction) = 0.01 %
        (-0.01, "rel", "IDENTICAL"),
        (0.0100001, "rel", "CHANGED (inside scale)"),
        (1.0, "rel", "CHANGED (inside scale)"),   # S6 1 %
        (-1.0000001, "rel", "CHANGED (OUTSIDE scale)"),
        (0.01, "pp", "IDENTICAL"),             # T34's 0.01 pp
        (0.0100001, "pp", "CHANGED (inside scale)"),
        (0.2, "pp", "CHANGED (inside scale)"),    # S6 0.2 pp
        (-0.2000001, "pp", "CHANGED (OUTSIDE scale)"),
    ],
)
def test_classify_uses_the_t34_identical_limit_and_the_s6_scales(d, kind, cls):
    assert K.classify(d, kind) == cls


def test_classify_rejects_an_unknown_kind():
    with pytest.raises(ValueError):
        K.classify(0.0, "abs")


# ---- report rows --------------------------------------------------------------------------------------------------
def test_report_rows_are_the_sixteen_quantities_of_t34_in_order():
    rows = K.report_rows(_report())
    assert len(rows) == 16
    assert [r["kind"] for r in rows] == ["rel"] * 3 + ["pp"] * 3 + ["rel"] * 10
    assert rows[0]["name"].startswith("power MW") and rows[5]["name"] == "flex-rigid thrust %"
    assert rows[6]["name"] == "tip flap m, axis read z 117" and rows[8]["name"] == "tip flap m, tip node (csv)"
    assert [r["name"] for r in rows[10:]] == [
        "twist 0.6 R deg, production read", "twist 0.6 R deg, rigid-slab read",
        "twist 0.8 R deg, production read", "twist 0.8 R deg, rigid-slab read",
        "twist 0.95 R deg, production read", "twist 0.95 R deg, rigid-slab read"]
    # production read = twist_prod_*, rigid-slab = twist_*
    assert rows[10]["value"] == -1.1 and rows[11]["value"] == -1.0
    assert rows[5]["verdict"] == "RED" and rows[5]["value"] == -10.1


@pytest.mark.skipif(not REAL_REPORT.exists(), reason="stored T24 report not present")
def test_report_rows_read_the_stored_reference_report_like_t34_compare():
    import json

    rows = K.report_rows(json.loads(REAL_REPORT.read_text()))
    assert len(rows) == 16
    assert rows[0]["value"] == pytest.approx(15.39779603274559)
    assert rows[5]["value"] == pytest.approx(-10.157472486525377)
    assert rows[6]["value"] == pytest.approx(14.190964209992444)


def test_compare_rows_of_a_report_with_itself_is_all_identical_and_no_verdict_moves():
    rows = K.report_rows(_report())
    cmp = K.compare_rows(rows, rows)
    assert {c["class"] for c in cmp} == {"IDENTICAL"}
    assert not any(c["moved"] for c in cmp)


def test_compare_rows_flags_class_value_and_a_moved_verdict():
    ref = K.report_rows(_report())
    new = K.report_rows(_report())
    new[0] = {**new[0], "value": ref[0]["value"] * 1.005}                 # +0.5 %: changed, inside the 1 % scale
    new[3] = {**new[3], "value": ref[3]["value"] + 0.3, "verdict": "RED"}   # +0.3 pp: outside 0.2 pp, verdict PASS -> RED
    cmp = K.compare_rows(ref, new)
    assert cmp[0]["class"] == "CHANGED (inside scale)" and cmp[0]["d"] == pytest.approx(0.5)
    assert cmp[3]["class"] == "CHANGED (OUTSIDE scale)" and cmp[3]["moved"] is True
    assert cmp[3]["verdict_ref"] == "PASS" and cmp[3]["verdict_new"] == "RED"
    assert sum(c["moved"] for c in cmp) == 1


def test_compare_rows_rejects_rows_that_do_not_line_up():
    ref = K.report_rows(_report())
    with pytest.raises(ValueError):
        K.compare_rows(ref, ref[:-1])
    other = copy.deepcopy(ref)
    other[2]["name"] = "something else"
    with pytest.raises(ValueError):
        K.compare_rows(ref, other)


# ---- the pre-set expectation (ii) --------------------------------------------------------------------------------
def _cmp_with(integral_d=0.0, deflection_d=0.0):
    ref = K.report_rows(_report())
    new = copy.deepcopy(ref)
    for i, r in enumerate(new):
        d = integral_d if i < 6 else deflection_d
        r["value"] = r["value"] + (d if r["kind"] == "pp" else abs(r["value"]) * d / 100.0)
    return K.compare_rows(ref, new)


def test_expectation_confirmed_when_integrals_stay_and_deflections_change_inside_scale():
    e = K.expectation(_cmp_with(integral_d=0.0, deflection_d=0.3))
    assert e["integral"] == "confirmed" and e["deflection_twist"] == "changed, inside scale (second order)"


def test_expectation_reports_no_change_when_the_deflection_rows_stay_identical():
    e = K.expectation(_cmp_with(0.0, 0.0))
    assert e["integral"] == "confirmed" and e["deflection_twist"] == "not changed above the T34 floor (change part refuted)"


def test_expectation_refuted_when_an_integral_row_leaves_the_scale_or_a_deflection_row_does():
    e = K.expectation(_cmp_with(integral_d=0.5, deflection_d=0.3))   # pp rows move 0.5 pp > 0.2
    assert e["integral"] == "refuted"
    e = K.expectation(_cmp_with(integral_d=0.0, deflection_d=1.5))
    assert e["deflection_twist"] == "larger than second order (OUTSIDE scale)"


# ---- 1P read ------------------------------------------------------------------------------------------------------
OMEGA = 7.56 * 2.0 * math.pi / 60.0
T_REV = 60.0 / 7.56


def _signal(a0, amp, phi_deg, t):
    return a0 + amp * np.cos(OMEGA * t - math.radians(phi_deg))


def test_wrap_deg_maps_to_minus_180_180():
    assert K.wrap_deg(190.0) == pytest.approx(-170.0)
    assert K.wrap_deg(-190.0) == pytest.approx(170.0)
    assert K.wrap_deg(180.0) == pytest.approx(180.0)
    assert K.wrap_deg(30.0) == pytest.approx(30.0)


def test_one_p_recovers_mean_amplitude_phase_and_coefficients_over_the_last_revolution():
    t = np.arange(0.01, 60.0 + 1e-9, 0.01)
    y = _signal(14.0, 0.11, -135.0, t)
    r = K.one_p(t, y, OMEGA, 60.0, T_REV, back=0)
    assert r["mean"] == pytest.approx(14.0, abs=1e-4) and r["A"] == pytest.approx(0.11, abs=1e-4)
    assert r["phi_deg"] == pytest.approx(-135.0, abs=0.1)
    assert r["a_cos"] == pytest.approx(0.11 * math.cos(math.radians(-135.0)), abs=1e-4)
    assert r["b_sin"] == pytest.approx(0.11 * math.sin(math.radians(-135.0)), abs=1e-4)


def test_one_p_back_selects_an_earlier_whole_revolution():
    t = np.arange(0.01, 60.0 + 1e-9, 0.01)
    y = np.where(t > 60.0 - T_REV, _signal(1.0, 0.5, 20.0, t), _signal(1.0, 0.25, 20.0, t))
    last = K.one_p(t, y, OMEGA, 60.0, T_REV, back=0)
    prev = K.one_p(t, y, OMEGA, 60.0, T_REV, back=1)
    assert last["A"] == pytest.approx(0.5, abs=1e-3) and prev["A"] == pytest.approx(0.25, abs=1e-3)


def test_harmonic_change_gives_amplitude_percent_wrapped_phase_and_coefficient_changes():
    ref = {"A": 2.0, "phi_deg": 170.0, "a_cos": 1.0, "b_sin": 0.5}
    new = {"A": 2.2, "phi_deg": -170.0, "a_cos": 1.1, "b_sin": -0.5}
    c = K.harmonic_change(ref, new)
    assert c["dA_pct"] == pytest.approx(10.0)
    assert c["dphi_deg"] == pytest.approx(20.0)
    assert c["d_a_cos"] == pytest.approx(0.1) and c["d_b_sin"] == pytest.approx(-1.0)


def test_harmonic_change_with_a_zero_reference_amplitude_is_rejected():
    with pytest.raises(ValueError):
        K.harmonic_change({"A": 0.0, "phi_deg": 0.0, "a_cos": 0, "b_sin": 0}, {"A": 1.0, "phi_deg": 0.0, "a_cos": 1, "b_sin": 0})


def test_phase_against_reference_code_is_the_wrapped_difference():
    assert K.phase_vs(-135.0, -158.0) == pytest.approx(23.0)
    assert K.phase_vs(170.0, -170.0) == pytest.approx(-20.0)


# ---- hand-off proof and rigid twin -------------------------------------------------------------------------------
def test_check_frame_handoff_accepts_ccblade_own_signs_for_the_deck_values():
    assert K.check_frame_handoff(math.radians(4.0), math.radians(6.0), precone_deck_deg=-4.0, tilt_deck_deg=-6.0) == []


def test_check_frame_handoff_names_the_deck_sign_defect():
    problems = K.check_frame_handoff(math.radians(-4.0), math.radians(-6.0), precone_deck_deg=-4.0, tilt_deck_deg=-6.0)
    assert len(problems) == 2 and "precone" in problems[0] and "tilt" in problems[1]


def test_rigid_twin_agreement_is_the_largest_relative_difference_of_the_three_loads():
    stored = {"thrust_N": 3.0e6, "torque_Nm": 2.0e7, "power_W": 1.5e7}
    new = {"thrust_N": 3.0e6 * (1 + 1e-12), "torque_Nm": 2.0e7, "power_W": 1.5e7 * (1 - 3e-12)}
    assert K.rigid_twin_agreement(stored, new) == pytest.approx(3e-12, rel=1e-3)
    assert K.rigid_twin_agreement(stored, stored) == 0.0


# ---- T51: bem.deformed_presweep read (pre-set in logs/l5_twoway/t51/README.md) ---------------------------------------
def _cmp_with_pp(thrust=0.0, torque=0.0, power=0.0):
    """T34 rows with the three flexible-minus-rigid deltas moved by the given pp (all other rows unchanged)."""
    ref = K.report_rows(_report())
    new = copy.deepcopy(ref)
    for r, d in zip(new[3:6], (power, torque, thrust), strict=True):
        r["value"] += d
    return K.compare_rows(ref, new)


def test_presweep_expectation_confirms_a_negative_change_of_the_static_order():
    e = K.presweep_expectation(_cmp_with_pp(thrust=-0.42, torque=-1.3, power=-1.3))
    assert {k: v["reading"] for k, v in e.items()} == {
        "flex-rigid power % of rigid": "negative, of the static order",
        "flex-rigid torque %": "negative, of the static order",
        "flex-rigid thrust %": "negative, of the static order",
    }
    assert e["flex-rigid torque %"]["static_pp"] == (-1.43, -1.16) and e["flex-rigid thrust %"]["static_pp"] == (-0.44, -0.40)


def test_presweep_expectation_reports_a_positive_change_as_a_finding_not_as_noise():
    e = K.presweep_expectation(_cmp_with_pp(thrust=0.3, torque=1.0, power=1.0))
    assert all(v["reading"] == "FINDING: positive change" for v in e.values())


def test_presweep_expectation_reports_a_change_outside_a_factor_of_three_and_a_null_change():
    e = K.presweep_expectation(_cmp_with_pp(thrust=-0.42, torque=-14.0, power=0.0))
    assert e["flex-rigid torque %"]["reading"] == "FINDING: negative, outside a factor 3 of the static order"
    assert e["flex-rigid power % of rigid"]["reading"] == "FINDING: no change (IDENTICAL)"
    assert e["flex-rigid thrust %"]["reading"] == "negative, of the static order"
    e = K.presweep_expectation(_cmp_with_pp(thrust=-0.42, torque=-0.2, power=-1.3))   # 0.2 pp is below 1.16 / 3 = 0.387
    assert e["flex-rigid torque %"]["reading"] == "FINDING: negative, outside a factor 3 of the static order"


def test_check_presweep_path_accepts_the_active_path_and_names_each_defect():
    ok = dict(key_on=True, kwarg_on=True, solver_on=True, probe_shift_m=0.05, rebuilt_mismatch_m=0.0)
    assert K.check_presweep_path(**ok) == []
    assert len(K.check_presweep_path(**{**ok, "key_on": False})) == 1
    assert len(K.check_presweep_path(**{**ok, "kwarg_on": False})) == 1
    assert len(K.check_presweep_path(**{**ok, "solver_on": False})) == 1
    assert len(K.check_presweep_path(**{**ok, "probe_shift_m": 0.0})) == 1
    assert len(K.check_presweep_path(**{**ok, "rebuilt_mismatch_m": 1e-3})) == 1


# ---- the table: the frame reading (default, T46) is unchanged, the presweep reading is selectable ------------------------
T24_RUN = Path(__import__("os").environ.get("SCRATCH", "/nonexistent")) / "l5_twoway/t24/n20_sv_tight60_kgu_false-11780239"
T46_RUN = Path(__import__("os").environ.get("SCRATCH", "/nonexistent")) / "l5_twoway/t46/n20_sv_tight60_kgu_false-11785736"


@pytest.mark.skipif(not (T24_RUN.exists() and T46_RUN.exists() and (REPO / "logs/l5_twoway/t46/report.json").exists()), reason="stored runs absent")
@pytest.mark.parametrize("reading, head, absent", [(None, "# L5 T46: coupled rerun with the BEM frame fixed", "T51"),
                                                    ("presweep", "# L5 T51: coupled rerun with bem.deformed_presweep on", "Reading aid fixed before the run")])
def test_table_title_and_reading_follow_the_selected_reading(tmp_path, reading, head, absent):
    args = ["table", "--new-run", str(T46_RUN), "--new-report", str(REPO / "logs/l5_twoway/t46/report.json"),
            "--ref-run", str(T24_RUN), "--ref-report", str(REAL_REPORT), "--out", str(tmp_path)]
    if reading:
        args += ["--reading", reading]
    assert K.main(args) == 0
    md = (tmp_path / "table.md").read_text()
    assert md.startswith(head)
    assert absent not in md
    if reading:
        sec2 = md.split("## 2.")[1].split("## 3.")[0]
        assert "flex-rigid torque %" in sec2 and "second order" not in sec2 and "confirmed" not in sec2.replace("negative, of the static order", "")
        assert "presweep_expectation" in (tmp_path / "table.json").read_text()
    else:
        assert "presweep_expectation" not in (tmp_path / "table.json").read_text()
        assert "IDENTICAL or inside scale: **" in md


# ---- T59: bem.deformed_load_direction read (pre-set in logs/l5_twoway/t59/README.md) -------------------------------------
def _rows_with_tip_change(flap=0.0, edge_axis=0.0, edge_node=0.0):
    """T34 rows with the tip rows moved by the given metres (rows 7-10: flap axis read, edge axis read, flap tip node, edge tip node)."""
    ref = K.report_rows(_report())
    new = copy.deepcopy(ref)
    for i, d in ((6, flap), (7, edge_axis), (8, flap), (9, edge_node)):
        new[i]["value"] += d
    return K.compare_rows(ref, new), ref


def _sgn(x):
    return 1.0 if x > 0 else -1.0


def test_follow_expectation_confirms_the_static_twin_sign_inside_a_factor_of_three():
    cmp_rows, ref = _rows_with_tip_change()
    flap0, edge_axis0, edge_node0 = ref[6]["value"], ref[7]["value"], ref[9]["value"]
    # static twin (T52 4.8): tip flap -0.2711 m; tip edge magnitude -0.0057 m (axis read negative: +0.0057; csv read positive: -0.0057)
    cmp_rows, _ = _rows_with_tip_change(flap=-0.2711, edge_axis=-0.0057 * _sgn(edge_axis0), edge_node=-0.0057 * _sgn(edge_node0))
    e = K.follow_expectation(cmp_rows)
    assert set(e) == {"tip flap m, axis read z 117", "tip edge m, axis read z 117", "tip flap m, tip node (csv)", "tip edge m, tip node (csv)"}
    assert all(v["reading"] == "confirmed: right sign, within a factor 3 of the static twin" for v in e.values()), e
    assert flap0 > 0


def test_follow_expectation_names_size_sign_and_null_findings():
    _, ref = _rows_with_tip_change()
    es = _sgn(ref[7]["value"])
    big, _ = _rows_with_tip_change(flap=-0.2711 * 4.0, edge_axis=-0.0057 * 4.0 * es, edge_node=-0.0057 * 4.0 * _sgn(ref[9]["value"]))
    assert all(v["reading"] == "FINDING: right sign, larger than a factor 3 of the static twin" for v in K.follow_expectation(big).values())
    small, _ = _rows_with_tip_change(flap=-0.2711 / 4.0, edge_axis=-0.0057 / 4.0 * es, edge_node=-0.0057 / 4.0 * _sgn(ref[9]["value"]))
    assert all(v["reading"] == "FINDING: right sign, smaller than a factor 3 of the static twin" for v in K.follow_expectation(small).values())
    wrong, _ = _rows_with_tip_change(flap=+0.27, edge_axis=+0.0057 * es, edge_node=+0.0057 * _sgn(ref[9]["value"]))
    assert all(v["reading"] == "FINDING: opposite sign to the static twin" for v in K.follow_expectation(wrong).values())
    null, _ = _rows_with_tip_change()
    assert all(v["reading"] == "FINDING: no change (IDENTICAL)" for v in K.follow_expectation(null).values())


def test_check_follow_path_accepts_the_active_path_and_names_each_defect():
    ok = {"key_on": True, "enabled": True, "zero_identical": True, "cone_err_rad": 1e-5, "beta": 0.02, "span_shift_N": -14000.0, "expected_shift_N": -14500.0}
    assert K.check_follow_path(**ok) == []
    assert len(K.check_follow_path(**{**ok, "key_on": False})) == 1
    assert len(K.check_follow_path(**{**ok, "enabled": False})) == 1
    assert len(K.check_follow_path(**{**ok, "zero_identical": False})) == 1
    assert len(K.check_follow_path(**{**ok, "cone_err_rad": 0.02})) == 1       # the angle did not turn by beta (the key feeds nothing)
    assert len(K.check_follow_path(**{**ok, "span_shift_N": 0.0})) == 1        # the projected load did not turn toward the root
    assert len(K.check_follow_path(**{**ok, "span_shift_N": +14000.0})) == 1   # turned the wrong way


@pytest.mark.skipif(not (T24_RUN.exists() and T46_RUN.exists() and (REPO / "logs/l5_twoway/t46/report.json").exists()), reason="stored runs absent")
def test_table_follow_reading_has_its_title_the_four_tip_rows_and_no_prior_for_the_integrals(tmp_path):
    args = ["table", "--new-run", str(T46_RUN), "--new-report", str(REPO / "logs/l5_twoway/t46/report.json"),
            "--ref-run", str(T24_RUN), "--ref-report", str(REAL_REPORT), "--out", str(tmp_path), "--reading", "follow"]
    assert K.main(args) == 0
    md = (tmp_path / "table.md").read_text()
    assert md.startswith("# L5 T59: coupled rerun with bem.deformed_load_direction on")
    sec2 = md.split("## 2.")[1].split("## 3.")[0]
    assert "tip edge m, tip node (csv)" in sec2 and "NO prior" in sec2
    assert "follow_expectation" in (tmp_path / "table.json").read_text()
    assert "presweep_expectation" not in (tmp_path / "table.json").read_text()
    assert "second order" not in sec2
