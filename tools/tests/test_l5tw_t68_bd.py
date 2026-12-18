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


# ------------------------------------------------------------------------------------------------------------
# H1: the rows BeamDyn is handed (``bin_rows`` output, BD frame) against an independently formed blade-frame resultant
# ------------------------------------------------------------------------------------------------------------
HUB = 3.97
KP_BD = np.column_stack([np.zeros(5), np.zeros(5), np.linspace(0.0, 120.0, 5)])  # straight reference axis, BD frame (x_bd, y_bd, z)


def _synthetic_field(seed: int = 7, n: int = 600):
    """Rotor-frame nodes of a blade coned by -4 deg about (0, 0, -HUB) and arbitrary nodal forces, with the blade-frame fields the harness hands to ``bin_rows`` (``to_blade_frame_*`` of l5tw_t5d_core)."""
    rng = np.random.default_rng(seed)
    x_rotor = np.column_stack([rng.uniform(-1.0, 1.0, n), rng.uniform(-0.5, 0.5, n), rng.uniform(0.2, 9.0, n)])
    f_rotor = rng.normal(size=(n, 3)) * np.array([2.0, 30.0, 5.0]) + np.array([0.0, 10.0, 1.0])
    return x_rotor, f_rotor


def _harness_rows(x_rotor, f_rotor, precone_deg):
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_core as C5D

    xb = C5D.to_blade_frame_points(x_rotor, precone_deg, (0.0, 0.0, -HUB))
    fb = C5D.to_blade_frame_vectors(f_rotor, precone_deg)
    rows, f_all, m_all, z_all = bp.bin_rows(xb, fb, KP_BD)
    return rows, f_all, m_all, z_all, fb


def test_bin_rows_hand_the_blade_frame_resultant_through_mesh_to_bd_to_beamdyn():
    """The rows' force sum is ``MESH_TO_BD @ fb.sum(0)`` (mesh (x, y, z) -> BD (y, -x, z)); this is what the stored G-A3 (``f_all`` before the map) cannot see."""
    import twist_p1 as tp

    x_rotor, f_rotor = _synthetic_field()
    rows, f_all, _m, _z, fb = _harness_rows(x_rotor, f_rotor, -4.0)
    assert rows[:, 1:4].sum(0) == pytest.approx(tp.MESH_TO_BD @ fb.sum(0), rel=1e-12)
    assert f_all.sum(0) == pytest.approx(fb.sum(0), rel=1e-12)  # the stored gate's own comparison: true by construction of the binning


def test_rows_identity_passes_on_the_rows_the_harness_builds():
    x_rotor, f_rotor = _synthetic_field()
    rows, _f, _m, z_all, _fb = _harness_rows(x_rotor, f_rotor, -4.0)
    g = K.rows_identity(rows, z_all, KP_BD, x_rotor, f_rotor, -4.0, HUB)
    assert g["pass"] is True and g["force_rel"] < 1e-12 and g["moment_rel"] < 1e-12 and g["limits"] == [K.GATE_A3_FORCE_REL, K.GATE_A3_MOMENT_REL]
    assert np.allclose(g["force_rows_BD_N"], g["force_independent_BD_N"], rtol=1e-12)


def test_rows_identity_fails_on_a_wrong_cone_sign_that_the_stored_gate_a3_passes():
    """Rows built with the cone sign flipped (+4 for a blade coned -4): the stored G-A3 comparison (``f_all`` against ``fb``, both formed with the same wrong rotation) still passes, the rows gate does not."""
    x_rotor, f_rotor = _synthetic_field()
    rows, f_all, m_all, z_all, fb = _harness_rows(x_rotor, f_rotor, +4.0)
    assert K.load_identity(f_all.sum(0), fb.sum(0), 1.0, 1.0)["pass"] is True
    g = K.rows_identity(rows, z_all, KP_BD, x_rotor, f_rotor, -4.0, HUB)
    assert g["pass"] is False and g["force_rel"] > 1e-3


def test_rows_identity_fails_on_an_axis_swap_in_the_mesh_to_bd_map():
    """The transposed map (x, y, z) -> (-y, x, z) in place of (y, -x, z): force and moment columns of the rows both change."""
    x_rotor, f_rotor = _synthetic_field()
    rows, f_all, m_all, z_all, _fb = _harness_rows(x_rotor, f_rotor, -4.0)
    swap = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    bad = rows.copy()
    bad[:, 1:4], bad[:, 4:7] = f_all @ swap.T, m_all @ swap.T
    g = K.rows_identity(bad, z_all, KP_BD, x_rotor, f_rotor, -4.0, HUB)
    assert g["pass"] is False and g["force_rel"] > 0.1 and g["moment_rel"] > 5e-3
    swapped_xy_only = rows.copy()
    swapped_xy_only[:, [1, 2]] = rows[:, [2, 1]]
    assert K.rows_identity(swapped_xy_only, z_all, KP_BD, x_rotor, f_rotor, -4.0, HUB)["pass"] is False


# ------------------------------------------------------------------------------------------------------------
# H-preb prediction: the stretch term must not count the prebend coupling of the centrifugal flap twice (logs/l5_twoway/t68/README.md 11; L180 c)
# ------------------------------------------------------------------------------------------------------------
Z = np.linspace(0.0, 100.0, 2001)
ALPHA = np.full_like(Z, -0.05)  # constant upwind prebend slope: u_z(tip) = 0.05 * w(tip)
S0 = 0.004  # the TRUE axial elongation under the centrifugal load, known by construction
W_CF, W_AERO = 0.02 * Z**2 / 100.0, 0.08 * Z**2 / 100.0  # flap response of the centrifugal load alone (tip 2 m) and of the aero load alone (tip 8 m)


def _stats(flap, stretch=0.0):
    """Tip statistics of a field whose axial displacement is exactly the first-order prebend coupling of its flap plus ``stretch`` (the layout of ``tip_slab_stats``)."""
    pb = float(K.prebend_axial(Z, ALPHA, flap)[-1])
    return {"prebend_term_tip": pb, "reference_point_axial": pb + stretch, "second_order_term_tip": -1.0, "centroid_axial": pb + stretch, "lever_prediction": 0.0035}


def _hand_stats():
    """Twin = centrifugal + aero load (T56: total fields include the centrifugal load); the four operator fields carry the AERO load alone (T36 ``a`` = ``s`` - ``f``)."""
    stats = {K.CENTRIFUGAL_KEY: _stats(W_CF, S0), K.TWIN_KEY: _stats(W_CF + W_AERO, S0)}
    for name in K.OPERATOR_FIELDS:
        if name != K.CENTRIFUGAL_KEY:
            stats[name] = _stats(W_AERO)
    return stats


def test_stretch_term_is_the_centrifugal_axial_minus_the_prebend_coupling_of_its_own_flap():
    assert K.stretch_term(0.0692, 0.0657) == pytest.approx(0.0035)
    assert K.stretch_term(0.1 + S0, 0.1) == pytest.approx(S0)


def test_twin_prediction_counts_the_centrifugal_prebend_coupling_once():
    """The twin's flap already holds the centrifugal flap, so ``prebend(twin flap)`` already carries 0.05 * 2 = 0.1 m of the centrifugal axial; the whole centrifugal axial (0.104) added on top counts it twice.  Exact answer: 0.5 + 0.004."""
    r = K.prebend_readings(_hand_stats())[K.TWIN_KEY]
    assert r["tip_axial"] == pytest.approx(0.504)
    assert r["stretch_term"] == pytest.approx(S0)
    assert r["prediction_with_stretch"] == pytest.approx(0.504) and r["ratio"] == pytest.approx(1.0)
    assert r["prediction_with_stretch_L180"] == pytest.approx(0.604) and r["ratio_L180"] == pytest.approx(0.604 / 0.504)  # the old value, kept for the record: overshoots by the double count 0.1


def test_aero_alone_field_has_no_centrifugal_stretch_to_add():
    """An aero-alone field holds neither the centrifugal flap nor the centrifugal elongation: its prebend term is the whole prediction (0.4 against 0.4); L180 added 0.104 to it."""
    r = K.prebend_readings(_hand_stats())["K only, aero alone (T36 k)"]
    assert r["stretch_term"] == 0.0
    assert r["prediction_with_stretch"] == pytest.approx(0.4) and r["ratio"] == pytest.approx(1.0) and r["class"] == "CONFIRMED"
    assert r["prediction_with_stretch_L180"] == pytest.approx(0.504) and r["class_L180"] == "PARTIAL"


def test_centrifugal_alone_entry_stays_unclassified_and_is_its_own_prebend_term():
    r = K.prebend_readings(_hand_stats())[K.CENTRIFUGAL_KEY]
    assert r["class"] is None and r["ratio"] is None
    assert r["prediction_with_stretch"] == pytest.approx(0.1) and r["prediction_with_stretch_L180"] == pytest.approx(0.1)


def test_stretch_decomposition_names_the_terms_and_rereads_r_ax1_and_r_ax2_with_the_true_stretch():
    d = K.stretch_decomposition(_hand_stats())
    assert d["stretch_term"] == {"centrifugal_tip_axial": pytest.approx(0.104), "prebend_coupling_of_centrifugal_flap": pytest.approx(0.1), "stretch_term": pytest.approx(S0), "counted_twice_in_L180": pytest.approx(0.1)}
    assert d["R_ax1_with_stretch_term"] == {"share_of_twin_tip": pytest.approx(S0 / 0.504), "explains": False}
    assert d["R_ax2_with_stretch_term"]["extra_to_explain"] == pytest.approx(0.5)
    assert d["R_ax2_with_stretch_term"]["class"] == "REFUTED" and d["R_ax2_with_stretch_term"]["ratio"] == pytest.approx(0.0035 / 0.5)


def test_axial_analysis_keeps_every_pre_set_reading_and_adds_the_corrected_ones(monkeypatch):
    """PRESERVE: R-ax1 (the centrifugal-only field's tip axial, 0.104 of 0.504), R-ax2 (extra = twin - that), R-ax3 are the pre-set values; the new keys sit beside them."""
    stats = _hand_stats()
    stats[K.TWIN_KEY]["theta_tip"] = 0.3
    by_path = {p: n for n, p in {K.TWIN_KEY: Path("twin.npz"), **K.OPERATOR_FIELDS}.items()}
    monkeypatch.setattr(K, "tip_slab_stats", lambda path, kp: stats[by_path[path]])
    out = K.axial_analysis(Path("twin.npz"), np.zeros((2, 3)), None, None)
    assert out["stretch_tip"] == pytest.approx(0.104) and out["R_ax1_stretch_explains"] is False
    assert out["R_ax2"]["extra_to_explain"] == pytest.approx(0.504 - 0.104) and out["R_ax2"]["class"] == "REFUTED"
    assert out["R_ax3"]["K only"] == pytest.approx(1.0)
    assert out["R_ax5_prebend"][K.TWIN_KEY]["ratio"] == pytest.approx(1.0)
    assert out["R_ax1_with_stretch_term"]["explains"] is False and out["stretch_term"]["stretch_term"] == pytest.approx(S0)
