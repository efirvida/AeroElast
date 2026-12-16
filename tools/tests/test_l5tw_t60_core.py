"""Tests of ``tools/l5tw_t60_core.py`` (L5 T60): the readings written in ``logs/l5_twoway/t60/README.md`` Parts 2-5, as pure functions."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t60_core as C  # noqa: E402

# ------------------------------------------------------------------ Part 2: Q1a


def test_rel_diff_is_relative_to_the_reference_code():
    assert C.rel_diff(1.310, 1.059) == pytest.approx(0.2370, abs=1e-4)
    assert C.rel_diff(1.0, 1.0) == 0.0


@pytest.mark.parametrize(
    ("mode", "family"),
    [
        ({"web_share": 0.9, "z_largest": 112.2, "te_share": 0.0}, "web_end"),
        ({"web_share": 0.9, "z_largest": 105.0, "te_share": 0.0}, "other"),  # web energy but not at the web end
        ({"web_share": 0.0, "z_largest": 113.1, "te_share": 0.68}, "tip_skin"),
        ({"web_share": 0.05, "z_largest": 111.5, "te_share": 0.1}, "tip_skin"),  # boundary of the z rule included
        ({"web_share": 0.0, "z_largest": 95.34, "te_share": 1.0}, "te_95"),
        ({"web_share": 0.0, "z_largest": 95.3, "te_share": 0.8}, "other"),  # TE share below 0.9
        ({"web_share": 0.0, "z_largest": 102.8, "te_share": 1.0}, "other"),
        ({"web_share": 0.2, "z_largest": 113.5, "te_share": 0.3}, "tip_skin"),  # amendment A4: any shape with its largest node at z >= 111.5 and web share < 0.5
        ({"web_share": 0.0, "z_largest": 112.26, "te_share": 0.77}, "tip_skin"),  # the lowest mode of the N15 mesh, between the old web_end and tip_skin rules
        ({"web_share": 0.6, "z_largest": 113.5, "te_share": 0.0}, "other"),  # web energy but beyond the web end: neither
        ({"web_share": 0.4, "z_largest": 111.0, "te_share": 0.0}, "other"),  # below z 111.5
    ],
)
def test_family_rule(mode, family):
    assert C.family_of(mode) == family


def test_q1a_discretisation_needs_small_d_at_the_finest_mesh_and_no_growth():
    r = C.q1a_verdict({15: 0.19, 20: 0.12, 25: 0.04})
    assert r["verdict"] == "DISCRETISATION"
    assert r["finest_common_mesh"] == 25
    assert r["d_finest"] == pytest.approx(0.04)


def test_q1a_formulation_when_large_and_not_decreasing():
    assert C.q1a_verdict({15: 0.12, 20: 0.13, 25: 0.13})["verdict"] == "FORMULATION"
    assert C.q1a_verdict({15: 0.12, 20: 0.115, 25: 0.115})["verdict"] == "FORMULATION"  # inside the 1 pp slack
    assert C.q1a_verdict({15: 0.01, 20: 0.02, 25: 0.07})["verdict"] == "FORMULATION"  # d grows to >= 5 %: the difference does not shrink with refinement


def test_q1a_not_decided_cases():
    assert C.q1a_verdict({15: 0.30, 20: 0.20, 25: 0.10})["verdict"] == "NOT DECIDED"  # decreasing but still >= 5 %
    assert C.q1a_verdict({20: 0.01})["verdict"] == "NOT DECIDED"  # one common mesh: no trend


def test_q1a_small_but_growing_is_not_discretisation():
    assert C.q1a_verdict({15: 0.01, 20: 0.03, 25: 0.04})["verdict"] == "NOT DECIDED"  # grows by 3 pp > the 1 pp slack, stays below 5 %


# ------------------------------------------------------------------ lobe of a buckling shape


def _grid(nz: int, nc: int, lz: float, lc: float):
    """Structured quad grid in the plane (c, 0, z): nodes (n, 3), quads, the z axis is the span."""
    zs, cs = np.linspace(0.0, lz, nz + 1), np.linspace(0.0, lc, nc + 1)
    nodes = np.array([[c, 0.0, z] for z in zs for c in cs])
    idx = lambda iz, ic: iz * (nc + 1) + ic  # noqa: E731
    quads = [[idx(iz, ic), idx(iz, ic + 1), idx(iz + 1, ic + 1), idx(iz + 1, ic)] for iz in range(nz) for ic in range(nc)]
    return nodes, quads


SPAN, CHORD = np.array([0.0, 0.0, 1.0]), np.array([1.0, 0.0, 0.0])


def test_lobe_of_a_two_halfwave_sine_counts_the_elements_of_one_halfwave():
    # sin(pi z) over 2 m with 20 elements: one half-wave is 1 m = 10 elements; one half-wave across the 0.5 m width = 5 elements
    nodes, quads = _grid(20, 5, 2.0, 0.5)
    un = np.sin(math.pi * nodes[:, 2]) * np.sin(math.pi * nodes[:, 0] / 0.5)
    peak = int(np.argmax(un))
    r = C.lobe_extent(nodes, un, quads, peak, span=SPAN, chord=CHORD)
    assert r["span_extent_m"] == pytest.approx(1.0)
    assert r["chord_extent_m"] == pytest.approx(0.5)
    assert r["elements_per_half_wave_span"] == pytest.approx(10.0)
    assert r["elements_per_half_wave_chord"] == pytest.approx(5.0)
    assert r["median_edge_span_m"] == pytest.approx(0.1)
    assert r["median_edge_chord_m"] == pytest.approx(0.1)


def test_lobe_excludes_the_opposite_sign_lobe_and_reports_the_regions_it_touches():
    nodes, quads = _grid(20, 5, 2.0, 0.5)
    un = np.sin(math.pi * nodes[:, 2])
    peak = int(np.argmax(un))
    region = np.where(nodes[:, 0] < 0.25, "te", "cap").astype(object)
    r = C.lobe_extent(nodes, un, quads, peak, span=SPAN, chord=CHORD, region=region)
    zs = nodes[r["nodes"], 2]
    assert zs.min() > 0.0 and zs.max() < 1.0  # only the first positive half-wave (z in (0, 1)) holds the peak
    assert set(r["regions"]) == {"te", "cap"}


def test_lobe_of_a_zero_shape_is_an_error():
    nodes, quads = _grid(4, 2, 1.0, 1.0)
    with pytest.raises(ValueError):
        C.lobe_extent(nodes, np.zeros(len(nodes)), quads, 0, span=SPAN, chord=CHORD)


# ------------------------------------------------------------------ Part 3: Q1b


def test_square_isotropic_plate_has_k_equal_4():
    d = 210e9 * 0.01**3 / (12 * (1 - 0.3**2))
    ncr, m = C.plate_iso_ncr(1.0, 1.0, 0.01, 210e9, 0.3)
    assert ncr == pytest.approx(4.0 * math.pi**2 * d)
    assert m == 1


def test_plate_k_picks_the_half_wave_count_that_minimises_it():
    # a / b = 1.5: k(m=1) = 4.694, k(m=2) = 4.340 (the minimum), k(m=3) = 6.25; h = 1 and E = 12 (1 - nu^2) give D = 1
    ncr, m = C.plate_iso_ncr(1.5, 1.0, 1.0, 12.0 * (1 - 0.3**2), 0.3)
    assert m == 2
    assert ncr == pytest.approx(math.pi**2 * (4.0 / 3.0 + 3.0 / 4.0) ** 2)


def test_orthotropic_closed_form_reduces_to_the_isotropic_one():
    d, nu = 3.7, 0.3
    ncr_o, m_o = C.plate_ortho_ncr(1.5, 1.0, d11=d, d12=nu * d, d22=d, d66=(1 - nu) / 2 * d)
    ncr_i, m_i = C.plate_iso_ncr(1.5, 1.0, 1.0, d * 12 * (1 - nu**2), nu)
    assert ncr_o == pytest.approx(ncr_i)
    assert m_o == m_i


def test_orthotropic_buckling_load_rises_with_the_stiffness_across():
    base, _ = C.plate_ortho_ncr(1.0, 1.0, d11=1.0, d12=0.3, d22=1.0, d66=0.35)
    stiff, _ = C.plate_ortho_ncr(1.0, 1.0, d11=1.0, d12=0.3, d22=3.0, d66=0.35)
    assert stiff > base


def test_equivalent_isotropic_modulus_reproduces_d11():
    h, nu, d11 = 0.004, 0.3, 123.4
    e = C.equivalent_iso_modulus(d11, h, nu)
    assert e * h**3 / (12 * (1 - nu**2)) == pytest.approx(d11)


def test_laminate_abd_isotropic_ply_and_symmetry():
    ply = {"E1": 70e9, "E2": 70e9, "G12": 70e9 / 2.6, "nu12": 0.3, "t": 0.002, "angle_deg": 0.0}
    abd = C.laminate_abd([ply])
    assert abd["D"][0, 0] == pytest.approx(70e9 * 0.002**3 / (12 * (1 - 0.09)))
    assert np.abs(abd["B"]).max() == pytest.approx(0.0, abs=1e-6)
    soft = {**ply, "E1": 10e9, "E2": 10e9, "G12": 10e9 / 2.6}
    assert np.abs(C.laminate_abd([ply, soft])["B"]).max() > 1.0  # an unsymmetric stack couples membrane and bending


def test_laminate_rotated_ply_has_d16():
    ply = {"E1": 140e9, "E2": 10e9, "G12": 5e9, "nu12": 0.3, "t": 0.002, "angle_deg": 30.0}
    assert abs(C.laminate_abd([ply])["D"][0, 2]) > 0.0


def test_laminate_flags_apply_the_two_thresholds():
    ply = {"E1": 140e9, "E2": 10e9, "G12": 5e9, "nu12": 0.3, "t": 0.002, "angle_deg": 0.0}
    assert C.laminate_flags(C.laminate_abd([ply]), 0.002)["closed_form_available"] is True
    rot = C.laminate_flags(C.laminate_abd([{**ply, "angle_deg": 45.0}]), 0.002)
    assert rot["closed_form_available"] is False
    assert rot["d16_ratio"] > 0.05
    unsym = C.laminate_flags(C.laminate_abd([ply, {**ply, "E1": 20e9, "E2": 5e9, "G12": 2e9}]), 0.004)
    assert unsym["closed_form_available"] is False
    assert unsym["b_ratio"] > 0.05


def test_edge_nodal_weights_of_quadratic_elements_sum_to_the_length():
    w = C.edge_nodal_weights(3, 1.5)  # 3 elements of 0.5 m: 7 nodes (corner, mid, corner, mid, ...)
    assert len(w) == 7
    assert sum(w) == pytest.approx(1.5)
    assert w[1] == pytest.approx(4.0 / 6.0 * 0.5)  # mid-side node: 2/3 of the element length
    assert w[2] == pytest.approx(2.0 / 6.0 * 0.5)  # shared corner: 1/6 + 1/6 of the element length
    assert w[0] == pytest.approx(1.0 / 6.0 * 0.5)


def test_plate_reading_classes():
    clean = C.plate_reading({1: 0.06, 2: 0.03, 4: 0.012, 8: 0.004})
    assert clean["class"] == "CLEAN"
    assert clean["error_at_blade_resolution"] == pytest.approx(0.06)
    assert C.plate_reading({1: 0.2, 2: 0.12, 4: 0.09, 8: 0.07})["class"] == "AT FAULT"
    assert C.plate_reading({1: 0.1, 2: 0.06, 4: 0.035, 8: 0.03})["class"] == "INCONCLUSIVE"
    assert C.plate_reading({1: 0.01, 2: 0.01, 4: 0.011, 8: 0.019})["class"] == "INCONCLUSIVE"  # within 2 % but the error grows with refinement


def test_plate_reading_uses_absolute_errors():
    assert C.plate_reading({1: -0.05, 2: -0.02, 4: -0.01, 8: -0.004})["class"] == "CLEAN"


# ------------------------------------------------------------------ Part 4: Q2a


def test_split_components_sums_back_to_the_input_in_a_tilted_element():
    rng = np.random.default_rng(1)
    span = np.array([0.0, 0.3, 1.0]) / math.hypot(0.3, 1.0)
    for _ in range(5):
        a, b = rng.normal(size=3), rng.normal(size=3)
        e3 = np.cross(a, b)
        e3 /= np.linalg.norm(e3)
        e1 = a - (a @ e3) * e3
        e1 /= np.linalg.norm(e1)
        sigma = rng.normal(size=3) * 1e6
        parts = C.split_components(sigma, e1, e3, span)
        assert set(parts) == {"ss", "cc", "sc"}
        assert parts["ss"] + parts["cc"] + parts["sc"] == pytest.approx(sigma, rel=1e-12, abs=1e-6)


def test_split_components_in_an_aligned_element_isolates_each_component():
    e1, e3 = np.array([0.0, 0.0, 1.0]), np.array([1.0, 0.0, 0.0])  # the element's first axis along the span
    parts = C.split_components(np.array([5.0, 7.0, 3.0]), e1, e3, SPAN)
    assert parts["ss"] == pytest.approx([5.0, 0.0, 0.0])
    assert parts["cc"] == pytest.approx([0.0, 7.0, 0.0])
    assert parts["sc"] == pytest.approx([0.0, 0.0, 3.0])


def test_kg_work_fractions_sum_and_driver():
    # phi' K_G^(k) phi: tension stabilises (positive), shear destabilises (negative); c_k = -w_k / (phi' K phi), sum c_k = 1 / lambda
    r = C.kg_work_fractions({"ss": 40.0, "cc": -2.0, "sc": -60.0}, phi_k_phi=100.0)
    assert r["c"]["ss"] == pytest.approx(-0.4)
    assert r["c"]["cc"] == pytest.approx(0.02)
    assert r["c"]["sc"] == pytest.approx(0.6)
    assert r["inverse_lambda"] == pytest.approx(0.22)
    assert r["lambda"] == pytest.approx(1.0 / 0.22)
    assert r["driver"] == "sc"
    assert sum(r["fraction"].values()) == pytest.approx(1.0)
    assert r["fraction"]["ss"] == pytest.approx(-0.4 / 0.22)


def test_kg_work_fractions_rejects_a_mode_with_no_destabilising_work():
    with pytest.raises(ValueError):
        C.kg_work_fractions({"ss": 1.0, "cc": 1.0, "sc": 1.0}, phi_k_phi=1.0)


def test_principal_resultants_and_compressive_angle():
    n1, n2, ang = C.principal(883.0, -74.0, 1071.0)
    mean, rad = 0.5 * (883.0 - 74.0), math.hypot(0.5 * (883.0 + 74.0), 1071.0)
    assert n1 == pytest.approx(mean + rad)
    assert n2 == pytest.approx(mean - rad)
    assert 0.0 <= ang <= 90.0
    assert C.principal(0.0, 0.0, 100.0)[2] == pytest.approx(45.0)  # pure shear: the compression is at 45 deg to the span
    assert C.principal(-5.0, 0.0, 0.0)[2] == pytest.approx(0.0)  # uniaxial compression along the span


def test_e1_edge_skew_reading():
    assert C.e1_reading(measured_ratio=0.09, alpha_rad=math.atan(0.1))["explains"] is True
    far = C.e1_reading(measured_ratio=1.21, alpha_rad=math.atan(0.09))
    assert far["explains"] is False
    assert far["predicted_ratio"] == pytest.approx(0.09)


def test_e2_attribution_rule():
    assert C.e2_reading(1000.0, 800.0, 100.0)["attribution"] == "axial"
    assert C.e2_reading(1000.0, 100.0, 800.0)["attribution"] == "transverse"
    assert C.e2_reading(1000.0, 600.0, 700.0)["attribution"] == "mixed"
    assert C.e2_reading(1000.0, 100.0, 100.0)["attribution"] == "neither"


def test_e3_bredt_reading_and_equivalent_offset():
    r = C.e3_reading(torque=50.0, area=0.025, n_sc_measured=1000.0, pull=2000.0)
    assert r["q_estimate"] == pytest.approx(1000.0)
    assert r["counts"] is True
    assert r["offset_m"] == pytest.approx(0.025)
    assert C.e3_reading(torque=50.0, area=0.025, n_sc_measured=300.0, pull=2000.0)["counts"] is False


# ------------------------------------------------------------------ Part 5: Q2b


def test_stack_match_all_pass():
    mesh = {"median_total_mm": 4.0, "per_material_mm": {"TE_foam": 2.0, "skin": 2.0}}
    yaml = {"median_total_mm": 4.1, "per_material_mm": {"TE_foam": 2.0, "skin": 2.1}}
    r = C.stack_match(mesh, yaml)
    assert r["match"] is True
    assert r["failures"] == []


def test_stack_match_names_thinner_and_missing_layer():
    mesh = {"median_total_mm": 2.5, "per_material_mm": {"skin": 2.5}}
    yaml = {"median_total_mm": 4.0, "per_material_mm": {"TE_foam": 1.5, "skin": 2.5}}
    r = C.stack_match(mesh, yaml)
    assert r["match"] is False
    assert any("(a)" in f for f in r["failures"])
    assert any("TE_foam" in f and "(c)" in f for f in r["failures"])


def test_stack_match_per_material_tolerance_has_an_absolute_floor():
    mesh = {"median_total_mm": 3.0, "per_material_mm": {"a": 0.02, "b": 2.98}}
    yaml = {"median_total_mm": 3.0, "per_material_mm": {"a": 0.06, "b": 2.94}}
    assert C.stack_match(mesh, yaml)["match"] is True  # 0.04 mm on a thin layer is inside the 0.05 mm floor


def test_web_floor_rule():
    assert C.web_floor_acts_only_below_1mm(yaml_mm=0.4, mesh_mm=1.0) is True  # the floor lifted a 0.4 mm yaml web to 1 mm: allowed
    assert C.web_floor_acts_only_below_1mm(yaml_mm=1.4, mesh_mm=1.0) is False  # the mesh is thinner than a yaml web that is above the floor
    assert C.web_floor_acts_only_below_1mm(yaml_mm=3.0, mesh_mm=3.0) is True  # no floor action
    assert C.web_floor_acts_only_below_1mm(yaml_mm=3.0, mesh_mm=3.4) is False  # thickened without cause


# ------------------------------------------------------------------ Part 4: element components, cut resultants, edge angle


def test_component_values_match_the_split_in_a_tilted_element():
    rng = np.random.default_rng(3)
    span = np.array([0.1, 0.2, 1.0]) / np.linalg.norm([0.1, 0.2, 1.0])
    a, b = rng.normal(size=3), rng.normal(size=3)
    e3 = np.cross(a, b)
    e3 /= np.linalg.norm(e3)
    e1 = a - (a @ e3) * e3
    e1 /= np.linalg.norm(e1)
    sigma = rng.normal(size=3)
    vals = C.component_values(sigma, e1, e3, span)
    assert len(vals) == 3
    # the aligned element of the split test: (5, 7, 3)
    aligned = C.component_values(np.array([5.0, 7.0, 3.0]), np.array([0.0, 0.0, 1.0]), np.array([1.0, 0.0, 0.0]), SPAN)
    assert aligned == pytest.approx((5.0, 7.0, 3.0))
    # trace is invariant: sigma_ss + sigma_cc = sxx + syy
    assert vals[0] + vals[1] == pytest.approx(sigma[0] + sigma[1])


def _square_element():
    corners = np.array([[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 1.0], [0.0, 0.0, 1.0]]])
    return corners, np.array([[0.0, 1.0, 0.0]])


def test_cut_resultants_of_a_tension_state():
    corners, e3 = _square_element()
    n = np.array([100.0 * np.outer([0, 0, 1.0], [0, 0, 1.0])])
    r = C.cut_resultants(corners, e3, n, SPAN, 0.5, origin=np.array([0.5, 0.0, 0.5]))
    assert r["n_cut"] == 1
    assert r["F_span"] == pytest.approx(100.0)
    assert r["F_transverse"] == pytest.approx([0.0, 0.0, 0.0], abs=1e-12)
    assert r["M_span"] == pytest.approx(0.0, abs=1e-12)


def test_cut_resultants_of_a_shear_state_give_a_torque_about_the_span():
    corners, e3 = _square_element()
    tau = 50.0
    n = np.array([tau * (np.outer([0, 0, 1.0], [1.0, 0, 0]) + np.outer([1.0, 0, 0], [0, 0, 1.0]))])
    r = C.cut_resultants(corners, e3, n, SPAN, 0.5, origin=np.array([0.5, 1.0, 0.5]))
    assert r["F_span"] == pytest.approx(0.0, abs=1e-12)
    assert np.linalg.norm(r["F_transverse"]) == pytest.approx(tau)
    assert r["M_span"] == pytest.approx(tau)


def test_cut_resultants_ignore_elements_the_plane_does_not_cut():
    corners, e3 = _square_element()
    n = np.array([100.0 * np.outer([0, 0, 1.0], [0, 0, 1.0])])
    assert C.cut_resultants(corners, e3, n, SPAN, 2.0, origin=np.zeros(3))["n_cut"] == 0


def test_line_inclination_recovers_the_slope_of_a_skewed_edge():
    z = np.linspace(94.0, 97.0, 12)
    pts = np.column_stack([0.07 * z + 3.0, 0.02 * z, z])  # transverse slope (0.07, 0.02) per unit span
    ang = C.line_inclination(pts, SPAN)
    assert ang == pytest.approx(math.atan(math.hypot(0.07, 0.02)))


# ------------------------------------------------------------------ Part 5: stack summary


def test_weighted_quantile_is_the_area_weighted_median():
    assert C.weighted_quantile([1.0, 2.0, 10.0], [1.0, 1.0, 1.0], 0.5) == pytest.approx(2.0)
    assert C.weighted_quantile([1.0, 2.0, 10.0], [1.0, 1.0, 5.0], 0.5) == pytest.approx(10.0)  # the heavy element carries the median


def test_stack_summary_sums_plies_by_material_and_weights_by_area():
    layups = [[("skin", 0.002, 0.0), ("foam", 0.020, 0.0), ("skin", 0.002, 0.0)], [("skin", 0.003, 0.0), ("gel", 0.001, 0.0)]]
    s = C.stack_summary(layups, [3.0, 1.0])
    assert s["n_elements"] == 2
    assert s["median_total_mm"] == pytest.approx(24.0)  # the first element holds 75 % of the area
    assert s["per_material_mm"]["skin"] == pytest.approx(4.0)  # median of (4, 3) with weights (3, 1): the heavier one
    assert s["per_material_mm"]["gel"] == pytest.approx(0.0)  # absent from the heavy element: median 0
    assert s["per_material_max_mm"]["gel"] == pytest.approx(1.0)
    assert s["per_material_mean_mm"]["foam"] == pytest.approx(15.0)
    assert s["total_mm_min_max"] == pytest.approx([4.0, 24.0])
    assert s["top_layups"][0]["area_share"] == pytest.approx(0.75)


# ------------------------------------------------------------------ Part 3 amendment A1: the plate of the lobe


def test_plate_spec_caps_the_aspect_and_copies_the_resolution_of_the_lobe():
    lobe = {"span_extent_m": 0.9, "chord_extent_m": 0.5, "elements_per_half_wave_span": 9.4, "elements_per_half_wave_chord": 4.6}
    spec = C.plate_spec(lobe, h_m=0.004, d11=200.0, nu=0.3)
    assert spec["loaded_along"] == "span"
    assert spec["b"] == pytest.approx(0.5)
    assert spec["a"] == pytest.approx(0.7)  # 0.9 / 0.5 = 1.8 capped at 1.4
    assert (spec["n_long"], spec["n_short"]) == (9, 5)
    assert spec["E"] * 0.004**3 / (12 * (1 - 0.09)) == pytest.approx(200.0)
    ncr, m = C.plate_iso_ncr(spec["a"], spec["b"], spec["h"], spec["E"], spec["nu"])
    assert m == 1


def test_plate_spec_loads_along_the_chord_when_the_chord_extent_is_longer_and_floors_the_counts_at_two():
    lobe = {"span_extent_m": 0.3, "chord_extent_m": 0.36, "elements_per_half_wave_span": 1.2, "elements_per_half_wave_chord": 3.6}
    spec = C.plate_spec(lobe, h_m=0.003, d11=10.0)
    assert spec["loaded_along"] == "chord"
    assert spec["b"] == pytest.approx(0.3)
    assert spec["a"] == pytest.approx(0.36)  # 1.2 is below the cap
    assert (spec["n_long"], spec["n_short"]) == (4, 2)


def test_ply_from_material_reads_orthotropic_and_isotropic_constants():
    ortho = {"name": "glass_triax", "elastic": {"E": [28.7e9, 16.6e9, 16.7e9], "nu": [0.5, 0.0, 0.17], "G": [8.4e9, 3.49e9, 3.49e9]}}
    p = C.ply_from_material(ortho, 0.002, 0.0)
    assert (p["E1"], p["E2"], p["G12"], p["nu12"], p["t"], p["angle_deg"]) == (28.7e9, 16.6e9, 8.4e9, 0.5, 0.002, 0.0)
    iso = {"name": "Gelcoat", "elastic": {"E": 3.44e9, "nu": 0.3, "G": 1.323e9}}
    q = C.ply_from_material(iso, 0.001, 0.0)
    assert (q["E1"], q["E2"], q["G12"], q["nu12"]) == (3.44e9, 3.44e9, 1.323e9, 0.3)


def test_laminate_bending_of_a_sandwich_is_dominated_by_the_skins():
    skin = {"name": "skin", "elastic": {"E": [11.1e9, 11.1e9, 16.7e9], "nu": [0.5, 0.0, 0.066], "G": [5.0e9, 3.0e9, 3.0e9]}}
    foam = {"name": "foam", "elastic": {"E": 0.129e9, "nu": 0.32, "G": 0.049e9}}
    plies = [C.ply_from_material(skin, 0.00074, 0.0), C.ply_from_material(foam, 0.020, 0.0), C.ply_from_material(skin, 0.00074, 0.0)]
    abd = C.laminate_abd(plies)
    h = 0.02148
    sandwich_d11 = abd["D"][0, 0]
    # thin-skin sandwich: D ~ 2 * Q t (h_core / 2 + t / 2)^2 with the skin's plane-stress Q11
    q11 = 11.1e9 / (1 - 0.5 * 0.5)
    assert sandwich_d11 == pytest.approx(2 * q11 * 0.00074 * (0.010 + 0.00037) ** 2, rel=0.05)
    assert np.abs(abd["B"]).max() == pytest.approx(0.0, abs=1e-3)
    assert C.laminate_flags(abd, h)["closed_form_available"] is True


# ------------------------------------------------------------------ Part 2: pairing of the two codes


MODES_A = [{"lambda": 1.30, "family": "tip_skin", "z_of_largest_node": 113.1}, {"lambda": 1.35, "family": "tip_skin", "z_of_largest_node": 112.5}, {"lambda": 1.53, "family": "te_95", "z_of_largest_node": 95.3},
           {"lambda": 1.80, "family": "other", "z_of_largest_node": 102.0}]


def test_lowest_by_family_picks_the_smallest_lambda_of_each_family_and_the_overall_lowest():
    low = C.lowest_by_family(MODES_A)
    assert low["all"]["lambda"] == pytest.approx(1.30)
    assert low["all"]["family"] == "tip_skin"
    assert low["tip_skin"]["lambda"] == pytest.approx(1.30)
    assert low["te_95"]["lambda"] == pytest.approx(1.53)
    assert "web_end" not in low


def test_lowest_by_family_ignores_modes_without_a_buckling_factor():
    low = C.lowest_by_family([{"lambda": None, "family": "other"}, {"lambda": 2.0, "family": "other"}])
    assert low["all"]["lambda"] == pytest.approx(2.0)


def test_paired_d_uses_only_the_meshes_where_both_codes_have_the_family():
    ours = {15: C.lowest_by_family(MODES_A), 20: C.lowest_by_family(MODES_A)}
    ccx = {15: C.lowest_by_family([{"lambda": 1.20, "family": "tip_skin"}, {"lambda": 1.40, "family": "te_95"}]), 20: C.lowest_by_family([{"lambda": 1.10, "family": "web_end"}])}
    d = C.paired_d(ours, ccx, "tip_skin")
    assert set(d) == {15}
    assert d[15] == pytest.approx(abs(1.30 - 1.20) / 1.20)
    assert C.paired_d(ours, ccx, "all").keys() == {15, 20}
    assert C.paired_d(ours, ccx, "te_95")[15] == pytest.approx(abs(1.53 - 1.40) / 1.40)


def test_plate_reading_treats_a_plateau_as_not_growing():
    # ccx S8R under compression: -0.224 % at x4 and x8 (the second a hair larger): a plateau inside 2 %, not growth (amendment A10: 0.1 percentage point of slack)
    assert C.plate_reading({1: -0.00326, 2: -0.00226, 4: -0.002241, 8: -0.002242})["class"] == "CLEAN"
    assert C.plate_reading({1: 0.01, 2: 0.01, 4: 0.011, 8: 0.0125})["class"] == "INCONCLUSIVE"  # +0.15 pp: growth beyond the slack


@pytest.mark.parametrize(
    ("mode", "family"),
    [
        ({"web_share": 0.04, "z_largest": 112.24, "te_share": 0.62, "lobe_span_extent_m": 0.25}, "web_end"),  # ccx N15: a localised mode at the web end on the skin side of the junction (amendment A12)
        ({"web_share": 0.0, "z_largest": 113.1, "te_share": 0.68, "lobe_span_extent_m": 3.6}, "tip_skin"),
        ({"web_share": 0.0, "z_largest": 112.26, "te_share": 0.77, "lobe_span_extent_m": 3.76}, "tip_skin"),  # ours N15: long lobe at z 112.26 stays a skin mode
        ({"web_share": 0.0, "z_largest": 100.0, "te_share": 0.5, "lobe_span_extent_m": 0.3}, "other"),  # a small lobe away from the web end is not a web-end mode
        ({"web_share": 0.0, "z_largest": 113.5, "te_share": 0.5, "lobe_span_extent_m": 0.3}, "tip_skin"),  # z above 112.8: not the web end
    ],
)
def test_family_rule_local_web_end_modes(mode, family):
    assert C.family_of(mode) == family


def test_spectrum_usable_rejects_a_cluster_at_the_shift():
    assert C.spectrum_usable([1.059, 1.167, 1.194, 1.337, 1.363, 1.393]) is True
    assert C.spectrum_usable([0.9988, 0.9989, 0.9989, 0.999, 0.9991, 0.9992, 1.001]) is False  # ccx N22
    assert C.spectrum_usable([0.99994, 1.0005, 1.0008]) is False  # T40's N30 (20 factors within 1.3e-3 of the shift)
    assert C.spectrum_usable([1.0005, 1.2, 1.3, 1.4, 1.5, 1.6]) is True  # one factor near the shift is not a cluster
