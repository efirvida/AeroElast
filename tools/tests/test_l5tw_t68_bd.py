"""L5 T68 item A (logs/l5_twoway/t68/README.md 6.1): BeamDyn linear / nonlinear and the shell twin under the same loads, and the axial tip displacement.

Pure helpers of ``tools/l5tw_t68_bd.py`` pinned on hand cases: the three-term split of the gap (linear stiffness, nonlinearity, loads + closure), the gates G-A1 .. G-A3, and the pre-set readings R-ax1 .. R-ax4."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t68_bd as K  # noqa: E402


def test_gap_terms_add_up_to_shell_minus_openfast():
    t = K.gap_terms(shell=14.12, bd_lin=14.40, bd_nl=14.90, of=15.00)
    assert t["gap"] == pytest.approx(14.12 - 15.00)
    assert t["linear stiffness (shell - BDlin)"] == pytest.approx(-0.28)
    assert t["nonlinearity (BDlin - BDnl)"] == pytest.approx(-0.50)
    assert t["loads + closure (BDnl - OF)"] == pytest.approx(-0.10)
    assert sum(v for k, v in t.items() if k != "gap") == pytest.approx(t["gap"])


def test_station_gate_compares_every_key_of_every_station_to_a_relative_tolerance():
    new = {"0.6": {"flap": 1.0, "edge": -0.5}, "0.8": {"flap": 2.0, "edge": -1.0}}
    ok = K.station_gate(new, {"0.6": {"flap": 1.0 + 5e-7, "edge": -0.5}, "0.8": {"flap": 2.0, "edge": -1.0}}, ("flap", "edge"), 1e-6)
    assert ok["pass"] is True
    bad = K.station_gate(new, {"0.6": {"flap": 1.0 + 5e-6, "edge": -0.5}, "0.8": {"flap": 2.0, "edge": -1.0}}, ("flap", "edge"), 1e-6)
    assert bad["pass"] is False and bad["max_rel"] == pytest.approx(5e-6, rel=1e-3)


def test_load_identity_gate_limits_are_1e9_for_the_force_and_5e3_for_the_moment():
    assert K.load_identity(np.array([1.0, 2.0, 3.0]), np.array([1.0, 2.0, 3.0]), 100.0, 100.4)["pass"] is True
    assert K.load_identity(np.array([1.0, 2.0, 3.0]), np.array([1.0, 2.0, 3.0 + 1e-8]), 100.0, 100.0)["pass"] is False
    assert K.load_identity(np.array([1.0, 2.0, 3.0]), np.array([1.0, 2.0, 3.0]), 100.0, 100.6)["pass"] is False


def test_lever_prediction_is_minus_slope_times_the_offset_of_the_read_point():
    assert K.lever_prediction(theta=0.3, y_ref=0.2, y_cen=-0.1) == pytest.approx(-0.3 * 0.3)


@pytest.mark.parametrize(("extra", "pred", "cls"), [(0.84, 0.84, "CONFIRMED"), (0.84, 0.63, "CONFIRMED"), (0.84, 1.05, "CONFIRMED"), (0.84, 0.62, "PARTIAL"), (0.84, 1.06, "PARTIAL"), (0.84, 0.2, "REFUTED"), (0.84, -0.9, "REFUTED")])
def test_lever_class_thresholds_are_25_percent_for_confirmed_and_25_percent_for_refuted(extra, pred, cls):
    assert K.lever_class(extra, pred) == cls


def test_stretch_explains_the_outward_tip_only_if_it_is_half_of_it():
    assert K.stretch_explains(stretch=0.45, total=0.9) is True
    assert K.stretch_explains(stretch=0.449, total=0.9) is False


def test_operator_sequence_reports_the_share_of_the_final_value_each_operator_already_carries():
    s = K.operator_sequence(k_only=0.80, k_kg=0.83, k_ksp=0.81, k_eff=0.838)
    assert s["K only"] == pytest.approx(0.80 / 0.838)
    assert s["term"] == "linear stiffness / kinematics (K only carries >= 50 %)"
    s2 = K.operator_sequence(k_only=0.10, k_kg=0.60, k_ksp=0.12, k_eff=0.80)
    assert s2["term"].startswith("prestress")


def test_beamdyn_axial_reading_needs_a_near_zero_linear_value_and_an_outward_shell():
    assert K.bd_axial_reading(bd_lin_minus_base=0.05, twin_ref_point=0.9) is True
    assert K.bd_axial_reading(bd_lin_minus_base=0.15, twin_ref_point=0.9) is False
    assert K.bd_axial_reading(bd_lin_minus_base=0.05, twin_ref_point=0.4) is False


def test_slab_statistics_of_a_rigidly_rotated_slab_give_the_lever_exactly():
    """A slab (two layers of four nodes, flap offsets y = -1, +1 about its centre) rotated by w = (-theta, 0, 0) about the centroid: u = w x d = (0, theta dz, -theta dy).  The axial displacement of the point
    at flap offset y_ref is -theta y_ref (the lever), the equal-weight mean over the nodes is 0, and the centre of the nodes is at y = 0."""
    theta = 0.2
    layers = []
    for dz in (-0.5, 0.5):
        for x, y in ((-1.0, -1.0), (1.0, -1.0), (-1.0, 1.0), (1.0, 1.0)):
            layers.append((x, y, 50.0 + dz))
    X = np.array(layers)
    d = X - X.mean(axis=0)
    w = np.array([-theta, 0.0, 0.0])
    U = np.cross(w, d)
    st = K.slab_axial_stats(X, U, r0=np.array([0.0, 0.5, 50.0]))
    assert st["centroid_axial"] == pytest.approx(0.0, abs=1e-12)
    assert st["y_cen"] == pytest.approx(0.0, abs=1e-12)
    assert st["reference_point_axial"] == pytest.approx(-theta * 0.5)
    assert st["y_ref"] == 0.5


def test_prebend_axial_prediction_is_minus_the_integral_of_slope_times_deflection_slope():
    """alpha = -0.05 (constant, upwind prebend), w = 0.1 z^2 / 100 on 0..100 m: w' = 0.002 z, integral alpha w' = -0.05 * 0.002 * 100^2 / 2 = -0.5, so u_z(tip) = +0.5."""
    z = np.linspace(0.0, 100.0, 2001)
    u = K.prebend_axial(z, alpha=np.full_like(z, -0.05), flap=0.1 * z**2 / 100.0)
    assert u[0] == 0.0
    assert u[-1] == pytest.approx(0.5, rel=1e-4)


def test_total_axis_shortening_is_the_prebend_term_plus_the_second_order_term():
    """OpenFAST's total-axis estimate of B1 = -integral alpha w' - 1/2 integral w'^2 = prebend_axial + shortening_estimate (deflection only)."""
    import l5tw_t68_span as SP

    z = np.linspace(0.0, 100.0, 4001)
    x_ref = -0.05 * z
    w = 0.1 * z**2 / 100.0
    total = SP.shortening_estimate_total(z, x_ref, np.zeros_like(z), w, np.zeros_like(z))
    assert total[-1] == pytest.approx(K.prebend_axial(z, np.gradient(x_ref, z), w)[-1] + SP.shortening_estimate(z, w, np.zeros_like(z))[-1], rel=1e-3)
