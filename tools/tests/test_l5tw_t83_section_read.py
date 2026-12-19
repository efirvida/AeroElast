"""L5 T83 (odd/tasks/l5-two-way.md T78 / T81 follow-up; README logs/l5_twoway/t83/README.md sections 2-5): the arithmetic of the admissibility test of the section-twist reads.

``tools/l5tw_t83_section_read.py``: the rigid-motion field of C1, the panel bulge of C3, the production ``box_skin`` node rule, the thin-airfoil flap bound, the band sensitivity from the stored T73 swaps, the
pre-set judgments (C1 1e-6 deg, C2 0.05 deg, C3 0.02 deg, boundaries included) and the refusal to read when a gate failed.  Synthetic data only; nothing stored is read here."""

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t83_section_read as T  # noqa: E402

from aeroelast.solvers.bem.section_contour import ring_section_rotation, ring_tributary_lengths  # noqa: E402

SPAN = np.array([0.0, 0.0, 1.0])


def ellipse_section(n=48, a=1.5, b=0.4, z=10.0, webs=(0.5, -0.4)):
    """A planar section ``z = const``: ``n`` skin nodes on an ellipse (chord along x, leading edge at +x), skin walls between neighbours, and one web per ``webs`` x position
    (the top and bottom skin node nearest that x joined through one interior node).  Returns ``(coords, skin, full, edges)`` with the skin nodes first."""
    ang = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    skin_xyz = np.column_stack([a * np.cos(ang), b * np.sin(ang), np.full(n, z)])
    edges = [(i, (i + 1) % n) for i in range(n)]
    extra, web_edges = [], []
    for xw in webs:
        top = int(np.argmin(np.where(np.sin(ang) > 0, np.abs(skin_xyz[:, 0] - xw), 9.0)))
        bot = int(np.argmin(np.where(np.sin(ang) < 0, np.abs(skin_xyz[:, 0] - xw), 9.0)))
        mid = n + len(extra)
        extra.append([0.5 * (skin_xyz[top, 0] + skin_xyz[bot, 0]), 0.0, z])
        web_edges += [(top, mid), (mid, bot)]
    coords = np.vstack([skin_xyz, np.array(extra)]) if extra else skin_xyz
    return coords, np.arange(n), np.arange(len(coords)), np.array(edges + web_edges)


# ---------------------------------------------------------------------------------------------------------------- C1: the rigid field
def test_rigid_field_is_translation_plus_rotation_about_the_span():
    X = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 5.0]])
    U = T.rigid_field(X, SPAN, 90.0, np.array([0.1, 0.2, 0.3]), np.zeros(3), linear=False)
    assert U[0] == pytest.approx([0.1 - 1.0, 0.2 + 1.0, 0.3])  # (1, 0) -> (0, 1)
    assert U[1] == pytest.approx([0.1 - 2.0, 0.2 - 2.0, 0.3])  # (0, 2) -> (-2, 0): displacement (-2, -2)


def test_linear_rigid_field_is_the_small_rotation_vector_cross_product():
    X = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 5.0]])
    th = np.radians(2.0)
    U = T.rigid_field(X, SPAN, 2.0, np.array([0.0, 0.0, 0.0]), np.zeros(3))
    assert U[0] == pytest.approx([0.0, th, 0.0]) and U[1] == pytest.approx([-2.0 * th, 0.0, 0.0])


def test_the_production_estimator_returns_the_imposed_angle_on_a_rigid_section():
    coords, skin, _, edges = ellipse_section()
    U = T.rigid_field(coords[skin], SPAN, 2.0, np.array([0.3, -0.2, 0.5]), coords[skin].mean(axis=0))
    w = ring_tributary_lengths(skin, edges, coords)
    assert np.degrees(ring_section_rotation(coords[skin], U, SPAN, weights=w)) == pytest.approx(2.0, abs=1e-9)


def test_rigid_fit_residual_is_zero_for_a_rigid_field_and_sees_a_bulge():
    rng = np.random.default_rng(0)
    X = rng.normal(size=(40, 3))
    U = T.rigid_field(X, SPAN, 2.0, np.array([0.3, -0.2, 0.5]), X.mean(axis=0))
    assert T.rigid_fit_residual(X, U) < 1e-12
    U2 = U.copy()
    U2[5] += [0.01, 0.0, 0.0]
    assert T.rigid_fit_residual(X, U2) > 1e-4


# ---------------------------------------------------------------------------------------------------------------- C3: the panel bulge
def test_panel_bulge_is_the_panel_deviation_from_the_affine_motion_of_the_rest():
    coords, skin, _, _ = ellipse_section()
    P = coords[skin, :2]
    A = np.array([[0.002, -0.03], [0.03, 0.001]])
    D = 0.05 + P @ A.T
    panel = P[:, 0] < -0.6
    bump = np.zeros_like(D)
    bump[panel] = np.column_stack([np.zeros(panel.sum()), 0.08 * (-0.6 - P[panel, 0])])
    dev, ok = T.panel_bulge(P, D + bump, np.ones(len(P)), panel)
    assert ok
    assert dev == pytest.approx(bump, abs=1e-12)  # the affine rest is fitted exactly, the panel deviation is the bump itself
    assert not dev[~panel].any()


def test_panel_bulge_without_a_panel_or_without_enough_rest_nodes_is_zero_and_flagged():
    P = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0], [2.0, 2.0]])
    D = np.ones_like(P)
    dev, ok = T.panel_bulge(P, D, np.ones(5), np.zeros(5, bool))
    assert ok and not dev.any()
    dev, ok = T.panel_bulge(P, D, np.ones(5), np.array([True, True, True, False, False]))  # two rest nodes: no affine fit
    assert (not ok) and not dev.any()


def test_a_read_is_linear_in_the_bulge_so_conversion_scales_with_amplitude():
    coords, skin, _, edges = ellipse_section()
    X = coords[skin]
    w = ring_tributary_lengths(skin, edges, coords)
    rigid = T.rigid_field(X, SPAN, 2.0, np.array([0.3, -0.2, 0.5]), X.mean(axis=0))
    bump = np.zeros_like(X)
    panel = X[:, 0] < -0.6
    bump[panel, 1] = 0.05 * (-0.6 - X[panel, 0])
    read = lambda u: np.degrees(ring_section_rotation(X, u, SPAN, weights=w))  # noqa: E731
    e1, e2 = read(rigid + bump) - 2.0, read(rigid + 2.0 * bump) - 2.0
    assert abs(e1) > 1e-4 and e2 == pytest.approx(2.0 * e1, rel=1e-9)


def test_bulge_statistics_rms_and_chord_normal_maximum():
    b = np.array([[0.0, 0.0], [0.0, 0.03], [0.04, 0.0], [0.0, -0.06]])
    n = np.array([0.0, 1.0])
    s = T.bulge_stats(b, np.ones(4), np.array([False, True, True, True]), n)
    assert s["rms"] == pytest.approx(math.sqrt((0.03**2 + 0.04**2 + 0.06**2) / 3.0))
    assert s["max_normal"] == pytest.approx(0.06) and s["n_panel"] == 3
    assert T.bulge_stats(b, np.ones(4), np.zeros(4, bool), n)["rms"] == 0.0


# ---------------------------------------------------------------------------------------------------------------- R3: production box_skin node rule
def test_box_skin_nodes_are_the_skin_nodes_between_the_outer_junctions_junctions_included():
    coords, skin, full, edges = ellipse_section(webs=(0.5, -0.4))
    nodes, window = T.box_skin_nodes(skin, full, coords, edges, SPAN)
    assert nodes is not None and window is not None
    x = coords[nodes, 0]
    assert set(nodes) <= set(skin) and len(nodes) >= 3
    assert x.max() <= 0.5 + 0.1 and x.min() >= -0.4 - 0.1  # between the webs, junction columns included
    rest = np.setdiff1d(skin, nodes)
    assert (coords[rest, 0] > x.max() - 1e-9).any() and (coords[rest, 0] < x.min() + 1e-9).any()  # nose and trailing-edge panel are out
    assert not np.isin(np.arange(len(skin), len(coords)), nodes).any()  # web interiors are never read


def test_box_skin_has_no_window_without_four_junctions():
    coords, skin, full, edges = ellipse_section(webs=(0.5,))  # one web: two junctions
    nodes, window = T.box_skin_nodes(skin, full, coords, edges, SPAN)
    assert nodes is None and window is None


def test_box_skin_borrows_the_given_window_when_the_ring_has_none():
    coords, skin, full, edges = ellipse_section(webs=(0.5,))
    ref_coords, ref_skin, ref_full, ref_edges = ellipse_section(webs=(0.5, -0.4))
    _, win = T.box_skin_nodes(ref_skin, ref_full, ref_coords, ref_edges, SPAN)
    nodes, window = T.box_skin_nodes(skin, full, coords, edges, SPAN, borrowed=win)
    assert window == win and nodes is not None


def test_physical_rings_are_every_label_group_of_three_or_more_nodes_at_any_height():
    label = np.array([-1, 0, 0, 0, 5, 5, 7, 7, 7, 7, -1, 3, 3])  # label 5 and 3 have two nodes, -1 is no ring
    rings = T.physical_rings(label)
    assert [r.tolist() for r in rings] == [[1, 2, 3], [6, 7, 8, 9]]


def test_nearest_window_borrows_within_the_distance_and_not_beyond():
    donors = [(10.0, (0.1, 0.5)), (12.0, (0.2, 0.6))]
    assert T.nearest_window(donors, 10.4, 1.0) == (0.1, 0.5)
    assert T.nearest_window(donors, 11.7, 1.0) == (0.2, 0.6)
    assert T.nearest_window(donors, 20.0, 1.0) is None  # beyond the borrow distance
    assert T.nearest_window([], 10.0, 1.0) is None


# ---------------------------------------------------------------------------------------------------------------- analytic: thin-airfoil flap
def test_flap_effectiveness_limits_and_known_values():
    assert T.flap_effectiveness(0.0) == pytest.approx(0.0, abs=1e-12)
    assert T.flap_effectiveness(1.0) == pytest.approx(1.0)
    assert T.flap_effectiveness(0.5) == pytest.approx(1.0 - (math.pi / 2.0 - 1.0) / math.pi)
    assert T.flap_effectiveness(0.25) == pytest.approx(0.6090, abs=1e-4)
    e = np.linspace(0.05, 0.95, 19)
    assert np.all(np.diff([T.flap_effectiveness(x) for x in e]) > 0.0)


def test_equivalent_angle_of_a_rigid_flap_is_tau_times_the_flap_angle():
    c, E, delta = 2.0, 0.5, 0.1  # panel length 1.0 m, flap angle 0.1 rad
    got = T.delta_alpha_eq_deg(E, c, delta, "rigid")
    assert got == pytest.approx(math.degrees(T.flap_effectiveness(E) * delta / (E * c)), rel=1e-6)


def test_rigid_flap_angle_is_the_arctangent_of_the_tip_deflection_over_the_panel_length():
    assert T.flap_angle_deg(0.5, 2.0, 0.1) == pytest.approx(math.degrees(math.atan(0.1 / 1.0)))
    assert T.flap_angle_deg(0.0, 2.0, 0.1) == 0.0 and T.flap_angle_deg(0.5, 2.0, 0.0) == 0.0


def test_equivalent_angle_is_linear_in_the_deflection_and_the_bound_is_the_larger_shape():
    a1 = T.delta_alpha_eq_deg(0.55, 2.8, 0.05, "parabola")
    a2 = T.delta_alpha_eq_deg(0.55, 2.8, 0.10, "parabola")
    assert a2 == pytest.approx(2.0 * a1, rel=1e-9) and a1 > 0.0
    r = T.delta_alpha_eq_deg(0.55, 2.8, 0.05, "rigid")
    assert T.alpha_bound_deg(0.55, 2.8, 0.05) == pytest.approx(max(a1, r))
    assert T.alpha_bound_deg(0.55, 2.8, 0.0) == 0.0
    with pytest.raises(ValueError):
        T.delta_alpha_eq_deg(0.55, 2.8, 0.05, "sine")


def test_band_sensitivity_is_the_effect_over_the_weighted_mean_increment():
    s = T.band_sensitivity(-0.5, np.array([-1.0, -1.0]), np.array([1.0, 3.0]))
    assert s == pytest.approx(0.5)
    s = T.band_sensitivity(0.6, np.array([0.1, 0.3]), np.array([1.0, 1.0]))  # weighted mean 0.2
    assert s == pytest.approx(3.0)
    with pytest.raises(ValueError):
        T.band_sensitivity(0.1, np.array([1.0]), np.array([1.0, 2.0]))
    with pytest.raises(ValueError):
        T.band_sensitivity(0.1, np.array([0.0, 0.0]), np.array([1.0, 1.0]))  # a zero mean increment has no sensitivity


def test_weighted_mean_of_a_strip_profile_over_a_band():
    assert T.weighted_mean(np.array([1.0, 3.0]), np.array([1.0, 3.0])) == pytest.approx(2.5)
    with pytest.raises(ValueError):
        T.weighted_mean(np.array([1.0]), np.array([0.0]))


# ---------------------------------------------------------------------------------------------------------------- the pre-set judgments
def test_c1_c2_c3_are_judged_with_the_preset_tolerances_boundaries_included():
    assert T.TOL == {"c1": 1.0e-6, "c2": 0.05, "c3": 0.02}
    assert T.judge("c1", 1.0e-6) and not T.judge("c1", 1.0000001e-6) and T.judge("c1", -9e-7)
    assert T.judge("c2", 0.05) and not T.judge("c2", 0.0500001) and T.judge("c2", -0.05)
    assert T.judge("c3", 0.02) and not T.judge("c3", 0.0200001)
    assert not T.judge("c1", math.nan) and not T.judge("c3", math.inf)
    with pytest.raises(KeyError):
        T.judge("c4", 0.0)


def test_c2_compares_n20_minus_n30_at_every_station():
    reads = {"n20": {"0.6": -0.3, "0.8": -2.20, "0.95": -4.20}, "n30": {"0.6": -0.31, "0.8": -2.16, "0.95": -4.25}}
    d = T.c2_differences(reads)
    assert d == pytest.approx({"0.6": 0.01, "0.8": -0.04, "0.95": 0.05})
    assert all(T.judge("c2", v) for v in d.values())
    reads["n30"]["0.8"] = -2.0
    assert not T.judge("c2", T.c2_differences(reads)["0.8"])


def test_admissible_needs_all_three_criteria_at_all_stations_and_all_meshes():
    ok = {"c1": {"n15": [0.0, 0.0, 0.0], "n20": [0.0, 0.0, 0.0], "n30": [0.0, 0.0, 0.0]},
          "c2": [0.01, 0.0, -0.02], "c3": {"n15": [0.0, 0.0, 0.0], "n20": [0.0, 0.01, 0.0], "n30": [0.0, 0.0, 0.0]}}
    assert T.admissible(ok)["admissible"]
    bad = json.loads(json.dumps(ok))
    bad["c3"]["n20"][1] = 0.03
    r = T.admissible(bad)
    assert not r["admissible"] and r["failed"] == ["c3"]
    bad = json.loads(json.dumps(ok))
    bad["c2"][2] = math.nan
    assert T.admissible(bad)["failed"] == ["c2"]


def test_the_statement_says_none_one_or_more_than_one():
    assert "NONE" in T.statement({"a": True and False, "b": False})
    one = T.statement({"single": False, "box_skin": True})
    assert "exactly ONE" in one and "box_skin" in one
    many = T.statement({"single": True, "avg": True, "box_skin": False})
    assert "MORE THAN ONE" in many and "single" in many and "avg" in many


# ---------------------------------------------------------------------------------------------------------------- the refusal to read after a failed gate
def test_result_is_refused_without_a_gate_record_or_with_a_failed_gate(tmp_path, capsys):
    assert T.main(["result", "--dir", str(tmp_path)]) == 4
    assert "REFUSED" in capsys.readouterr().err
    (tmp_path / "gates.json").write_text(json.dumps({"all_pass": False, "failed": ["G2"], "missing_inputs": []}))
    assert T.main(["result", "--dir", str(tmp_path)]) == 4
    assert not (tmp_path / "result.json").exists() and not (tmp_path / "result.md").exists()
