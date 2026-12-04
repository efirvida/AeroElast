"""L5 two-way T2 follow-up (S5): torque / power / thrust sensitivity of the shell-minus-BeamDyn twist difference
(``tools/l5tw_t2s_sens.py``, pure logic: regions, twist mix, bookkeeping).

A synthetic linear evaluator ``q = q0 * (1 + sum_i c_i (theta_i - ref_i))`` has a known answer for every split, so the percent-of-rigid
numbers, the region additivity and the with / without-tip bookkeeping are checked against closed forms (not against the BEM)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t2s_sens as S  # noqa: E402

R = np.linspace(0.05, 1.0, 20)  # r/R of the stations
REF = np.deg2rad(np.linspace(10.0, 0.0, 20))
C = np.linspace(0.5, 2.0, 20)  # sensitivity per rad at each station (thrust); torque 2x, power 2x
Q0 = {"thrust": 100.0, "torque": 10.0, "power": 20.0}
GAIN = {"thrust": 1.0, "torque": 2.0, "power": 2.0}


def fake_eval(theta):
    d = np.asarray(theta) - REF
    return {q: Q0[q] * (1.0 + GAIN[q] * float(np.sum(C * d))) for q in Q0}


def test_regions_are_inboard_below_06_mid_06_to_095_inclusive_and_tip_above():
    m = S.region_masks(np.array([0.0, 0.59, 0.6, 0.95, 0.9500001, 1.0]))
    assert m["inboard"].tolist() == [True, True, False, False, False, False]
    assert m["mid"].tolist() == [False, False, True, True, False, False]
    assert m["tip"].tolist() == [False, False, False, False, True, True]


def test_theta_applies_the_production_sense_minus_one():
    th = S.bem_theta(REF, np.full(20, 1.0))
    assert th - REF == pytest.approx(-np.deg2rad(1.0))


def test_mix_takes_shell_where_masked_and_beamdyn_elsewhere():
    shell, bd = np.full(20, 2.0), np.full(20, 1.0)
    out = S.mix(shell, bd, R > 0.5)
    assert out[R > 0.5] == pytest.approx(2.0) and out[R <= 0.5] == pytest.approx(1.0)


def test_analyse_total_matches_closed_form_in_percent_of_rigid():
    shell, bd = np.full(20, 0.3), np.full(20, 0.1)  # deg, mesh sense
    out = S.analyse(fake_eval, REF, R, shell, bd)
    dth = -np.deg2rad(0.2)  # (shell - BD) in BEM sense
    for q in Q0:
        exp = 100.0 * GAIN[q] * float(np.sum(C)) * dth
        assert out["total"]["pct_of_rigid"][q] == pytest.approx(exp, rel=1e-12)
        # the two-way delta would change by BD - shell = minus that number
        assert out["total"]["delta_change_pp"][q] == pytest.approx(-exp, rel=1e-12)
        assert out["flex_minus_rigid_pct"]["shell"][q] == pytest.approx(100.0 * GAIN[q] * float(np.sum(C)) * -np.deg2rad(0.3), rel=1e-12)
        assert out["flex_minus_rigid_pct"]["beamdyn"][q] == pytest.approx(100.0 * GAIN[q] * float(np.sum(C)) * -np.deg2rad(0.1), rel=1e-12)


def test_analyse_regions_add_up_for_a_linear_evaluator_and_exclusion_of_the_tip_is_total_minus_tip():
    rng = np.random.default_rng(3)
    shell, bd = rng.normal(size=20), rng.normal(size=20)
    out = S.analyse(fake_eval, REF, R, shell, bd)
    for q in Q0:
        parts = sum(out["regions"][k]["pct_of_rigid"][q] for k in ("inboard", "mid", "tip"))
        assert parts == pytest.approx(out["total"]["pct_of_rigid"][q], rel=1e-10)
        assert out["without_tip"]["pct_of_rigid"][q] == pytest.approx(
            out["regions"]["inboard"]["pct_of_rigid"][q] + out["regions"]["mid"]["pct_of_rigid"][q], rel=1e-10)
        assert out["interaction_pp"][q] == pytest.approx(0.0, abs=1e-10)


def test_identical_twists_give_zero_everywhere():
    t = np.linspace(0.0, -3.0, 20)
    out = S.analyse(fake_eval, REF, R, t, t)
    assert out["total"]["pct_of_rigid"] == {q: pytest.approx(0.0, abs=1e-12) for q in Q0}
    assert all(v == pytest.approx(0.0, abs=1e-12) for r in out["regions"].values() for v in r["pct_of_rigid"].values())


def test_compare_gives_ratios_to_the_references_with_sign():
    ch = {"thrust": 0.2, "torque": 0.13, "power": 0.13}  # pp change of the delta
    ref = {"thrust": -11.78, "torque": -2.72, "power": -2.73}
    band = {"thrust": 0.42, "torque": 0.26}
    c = S.compare(ch, ref, band)
    assert c["fraction_of_openfast_delta"]["torque"] == pytest.approx(0.13 / -2.72)
    assert c["over_mesh_band"]["torque"] == pytest.approx(0.13 / 0.26)
    assert c["over_mesh_band"]["thrust"] == pytest.approx(0.2 / 0.42)
    assert "power" not in c["over_mesh_band"]


def test_sample_to_stations_is_linear_held_outboard_and_ignores_nonfinite_nodes():
    z = np.array([0.0, 10.0, 20.0, 30.0])
    v = np.array([0.0, np.nan, 2.0, 3.0])
    out = S.sample_to_stations(np.array([0.0, 10.0, 25.0, 40.0]), z, v)
    assert out == pytest.approx([0.0, 1.0, 2.5, 3.0])


def test_tables_render_the_change_of_the_delta_from_a_summary():
    import l5tw_t2s_run as RUN

    out = S.analyse(fake_eval, REF, R, np.full(20, 0.3), np.full(20, 0.1))
    out["compare_total"] = S.compare(out["total"]["delta_change_pp"], RUN.OPENFAST_DELTA["sonata"], RUN.MESH_BAND_PP)
    summ = {"production_bem": {"cases": {"wall_flow/sonata": out}}, "deck_harness": {"cases": {}}}
    md = RUN.tables(summ)
    chg = out["total"]["delta_change_pp"]["torque"]
    assert f"| wall_flow/sonata | {out['flex_minus_rigid_pct']['shell']['torque']:+.3f} -> {out['flex_minus_rigid_pct']['beamdyn']['torque']:+.3f} | {chg:+.3f} / " in md
    assert md.count("| wall_flow/sonata |") == 1
