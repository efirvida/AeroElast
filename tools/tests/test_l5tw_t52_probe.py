"""L5 two-way T52 H-E1b: pure helpers of ``tools/l5tw_t52_probe.py`` (load split, tip-force frames, compliance ratios, prediction, 2 x 2 main effects)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5d_core as C  # noqa: E402
import l5tw_t52_probe as K  # noqa: E402


def test_split_components_sums_to_the_load_and_each_part_keeps_one_axis():
    f = np.random.default_rng(0).normal(size=(7, 3))
    parts = K.split_components(f)
    assert set(parts) == {"flap", "edge", "axial"}
    assert np.array_equal(parts["flap"] + parts["edge"] + parts["axial"], f)
    assert np.all(parts["flap"][:, [0, 2]] == 0) and np.array_equal(parts["flap"][:, 1], f[:, 1])  # BD x (flap) is mesh y
    assert np.all(parts["edge"][:, [1, 2]] == 0) and np.array_equal(parts["edge"][:, 0], f[:, 0])  # BD y (edge) is mesh -x
    assert np.all(parts["axial"][:, :2] == 0) and np.array_equal(parts["axial"][:, 2], f[:, 2])


def test_tip_force_mesh_is_the_bd_force_in_mesh_components_and_round_trips():
    assert np.allclose(K.tip_force_mesh(1.0, 0.0), [0.0, 1.0, 0.0])
    assert np.allclose(K.tip_force_mesh(0.0, 1.0), [-1.0, 0.0, 0.0])  # +BD edge is -mesh x
    f = K.tip_force_mesh(3.0, -5.0)
    assert np.allclose(C.mesh_to_bd(f[None, :])[0], [3.0, -5.0, 0.0])


def test_bd_tip_row_is_one_point_load_at_eta_one_in_the_bd_frame():
    r = K.bd_tip_row(2.0, -3.0)
    assert r.shape == (1, 7) and r[0].tolist() == [1.0, 2.0, -3.0, 0.0, 0.0, 0.0, 0.0]


def test_compliance_and_ratio_and_reciprocity():
    assert K.compliance(2e-3, 1e3) == pytest.approx(2e-6)
    assert K.ratio(3.0, 2.0) == pytest.approx(1.5)
    assert K.reciprocity_defect(1.2e-6, 1.2e-6) == 0.0
    assert K.reciprocity_defect(1.0, 1.1) == pytest.approx(0.1)


def test_prediction_is_the_ratio_excess_times_the_beamdyn_component_responses():
    assert K.predict_linear_share(r_ee=1.0, r_ef=1.0, E_e=-1.4, E_f=-0.1) == 0.0
    assert K.predict_linear_share(r_ee=0.9, r_ef=1.6, E_e=-1.0, E_f=-0.2) == pytest.approx((-0.1) * (-1.0) + 0.6 * (-0.2))


def test_prediction_reading_uses_thirty_percent_of_the_measured_share_both_signs():
    assert K.prediction_reading(0.065, 0.066) == "within"
    assert K.prediction_reading(0.066 * 1.30, 0.066) == "within"  # inclusive boundary
    assert K.prediction_reading(0.066 * 1.31, 0.066) == "outside"
    assert K.prediction_reading(-0.03, 0.066) == "outside"
    assert K.prediction_reading(0.0, 0.0) == "within"


def test_superposition_defect_is_relative_to_the_whole_response():
    assert K.superposition_defect([0.5, 0.3, 0.2], 1.0) == pytest.approx(0.0, abs=1e-15)
    assert K.superposition_defect([0.5, 0.3, 0.19], 1.0) == pytest.approx(0.01)


def test_main_effects_add_up_to_the_difference_between_the_two_named_cells():
    cells = {("L106", "deck"): 17.0, ("L106", "sonata"): 3.0, ("T51", "deck"): 8.0, ("T51", "sonata"): -6.0}
    e = K.main_effects(cells)
    assert e["difference"] == pytest.approx(-6.0 - 17.0)  # (T51, sonata) - (L106, deck)
    assert e["bd_model"] + e["load"] == pytest.approx(e["difference"])
    assert e["bd_model"] == pytest.approx(0.5 * ((3.0 - 17.0) + (-6.0 - 8.0)))
    assert e["load"] == pytest.approx(0.5 * ((8.0 - 17.0) + (-6.0 - 3.0)))


def test_main_effects_explains_when_at_least_half_of_the_difference_with_the_same_sign():
    e = K.main_effects({("L106", "deck"): 17.0, ("L106", "sonata"): -1.0, ("T51", "deck"): 15.0, ("T51", "sonata"): -3.0})
    assert e["explains"] == ["bd_model"]
    e = K.main_effects({("L106", "deck"): 10.0, ("L106", "sonata"): 10.0, ("T51", "deck"): 0.0, ("T51", "sonata"): 0.0})
    assert e["explains"] == ["load"]


def test_main_effects_both_listed_when_each_carries_half():
    e = K.main_effects({("L106", "deck"): 10.0, ("L106", "sonata"): 5.0, ("T51", "deck"): 5.0, ("T51", "sonata"): 0.0})
    assert sorted(e["explains"]) == ["bd_model", "load"]


def test_percent_ratio_excess_is_shell_over_beamdyn_minus_one():
    assert K.excess_pct(-1.43, -1.50) == pytest.approx((1.43 / 1.50 - 1) * 100)
    assert K.excess_pct(1.6, 1.4) == pytest.approx((1.6 / 1.4 - 1) * 100)
