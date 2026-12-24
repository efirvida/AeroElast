"""L5 two-way T119 (odd/tasks/l5-two-way.md S5 S6; pre-set ``logs/l5_twoway/t119/README.md``): the pure rules of ``tools/l5tw_t119.py``: the mesh matrix, the pre-set check, the sizing handed to the
production participant, the web-thickness floor wrapper, the load-conservation gate, the twist-profile summary, the rotation statistics, the per-radius convergence verdict and the web-floor neutrality rule."""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(REPO))
import l5tw_t119 as D  # noqa: E402


# ------------------------------------------------------------------------------------------------ the matrix
def test_the_matrix_names_the_seven_gate_passing_meshes_and_the_two_families_in_refinement_order():
    assert set(D.MESHES) == {"N15_S30", "N20_S15", "N20_S20", "N20_S25", "N20_S30", "N30_S30", "N40_S30"}
    assert set(D.GATE_REJECTED) == {"N20_S35", "N20_S40", "N30_S20", "N30_S25", "N30_S35", "N30_S40"} and not set(D.GATE_REJECTED) & set(D.MESHES)
    assert D.CHORD_FAMILY == ("N15_S30", "N20_S30", "N30_S30", "N40_S30")
    assert D.SPAN_FAMILIES == {20: ("N20_S15", "N20_S20", "N20_S25", "N20_S30")}
    # every family member is one mesh of the matrix and the chordwise family keeps the spanwise size c / 30
    assert all(m in D.MESHES for fam in (D.CHORD_FAMILY, *D.SPAN_FAMILIES.values()) for m in fam)
    assert {D.mesh_spec(m)["s"] for m in D.CHORD_FAMILY} == {30}
    assert {D.mesh_spec(m)["n"] for m in D.SPAN_FAMILIES[20]} == {20}


def test_the_span_aspect_is_the_chordwise_over_the_spanwise_division():
    s = D.mesh_spec("N40_S30")
    assert s["n"] == 40 and s["s"] == 30 and s["aspect"] == pytest.approx(4.0 / 3.0)
    assert D.mesh_spec("N15_S30")["aspect"] == pytest.approx(0.5)
    assert D.mesh_spec("N20_S20")["aspect"] == pytest.approx(1.0)
    assert D.mesh_spec("N20_S15")["aspect"] == pytest.approx(20.0 / 15.0)
    assert D.mesh_spec("N30_S40")["aspect"] == pytest.approx(0.75)
    with pytest.raises(KeyError):
        D.mesh_spec("N25_S25")


def test_the_refinement_parameter_of_a_family_decreases_along_it():
    h = D.family_h(D.CHORD_FAMILY, "chord")
    assert h == pytest.approx([1 / 15, 1 / 20, 1 / 30, 1 / 40])
    assert D.family_h(D.SPAN_FAMILIES[20], "span") == pytest.approx([1 / 15, 1 / 20, 1 / 25, 1 / 30])
    with pytest.raises(ValueError):
        D.family_h(D.CHORD_FAMILY, "diagonal")


def test_the_floor_variants_are_the_two_documented_floors_on_two_meshes():
    assert D.FLOORS == {"F1": 0.001, "F5": 0.005}
    assert D.FLOOR_MESHES == ("N20_S20", "N30_S30")


# ------------------------------------------------------------------------------------------------ pre-set
def test_check_preset_refuses_a_missing_or_altered_readme_or_addendum(tmp_path, monkeypatch):
    monkeypatch.setattr(D, "T119", tmp_path)
    with pytest.raises(SystemExit) as e:
        D.check_preset()
    assert e.value.code == 3
    (tmp_path / "README.md").write_text("pre-set")
    (tmp_path / "preset_sha256.txt").write_text(hashlib.sha256(b"pre-set").hexdigest() + "  README.md\n")
    assert D.check_preset() == hashlib.sha256(b"pre-set").hexdigest()
    (tmp_path / "README_addendum1.md").write_text("a")
    with pytest.raises(SystemExit):
        D.check_preset()
    (tmp_path / "addendum1_sha256.txt").write_text(hashlib.sha256(b"a").hexdigest() + "\n")
    assert D.check_preset() == hashlib.sha256(b"pre-set").hexdigest()
    (tmp_path / "README.md").write_text("pre-set, edited")
    with pytest.raises(SystemExit):
        D.check_preset()


# ------------------------------------------------------------------------------------------------ the sizing of the participant
def test_cfg_with_sizing_sets_both_divisions_and_keeps_the_rest_without_touching_the_input():
    cfg = {"mesh": {"generator": {"type": "GmshBladeMesh", "params": {"chord_divisions": 20, "span_aspect": 1.0, "h_range": [0.05, 0.25]}}}, "bem": {"tilt": -6.0}}
    out = D.cfg_with_sizing(cfg, 40, 4.0 / 3.0)
    p = out["mesh"]["generator"]["params"]
    assert p["chord_divisions"] == 40 and isinstance(p["chord_divisions"], int) and p["span_aspect"] == pytest.approx(4.0 / 3.0)
    assert p["h_range"] == [0.05, 0.25] and out["bem"] == {"tilt": -6.0}
    assert cfg["mesh"]["generator"]["params"] == {"chord_divisions": 20, "span_aspect": 1.0, "h_range": [0.05, 0.25]}


# ------------------------------------------------------------------------------------------------ the web floor
def _web_arrays():
    """Three web elements of one web (thickest 20.8 mm, then 0.4 mm and 0.2 mm outboard of it) and one skin element; stacks symmetric in materials with the foam core as the centre ply."""
    layups = [[["biax", 0.0004, 45.0], ["foam", 0.02, 0.0], ["biax", 0.0004, 45.0]],
              [["biax", 0.0002, 45.0], ["foam", 0.0004, 0.0], ["biax", 0.0002, 45.0]],
              [["biax", 0.0001, 45.0], ["foam", 0.0002, 0.0], ["biax", 0.0001, 45.0]],
              [["glass", 0.01, 0.0]]]
    mats = {"biax": {"E": [1.0e10, 1.0e10, 5.0e9], "nu": [0.3, 0.3, 0.3], "G": None, "rho": 1800.0}, "foam": {"E": 5.0e7, "nu": 0.3, "G": None, "rho": 100.0}, "glass": {"E": 4.0e10, "nu": 0.3, "G": None, "rho": 1900.0}}
    params = np.full((4, 4, 2), np.nan)
    for k, eta in enumerate((0.5, 0.9, 0.95, 0.5)):
        params[k, :, 0] = eta
    return {"nodes": np.zeros((8, 3)), "elements": np.zeros((4, 4), dtype=np.int64), "surfaces": np.array(["web0", "web0", "web0", "skin"]), "params": params, "layup_id": np.array([0, 1, 2, 3]),
            "normals": np.ones((4, 3)), "offsets": np.zeros(4), "areas": np.ones(4), "tables_json": np.frombuffer(json.dumps({"layups": layups, "materials": mats, "surfaces": ["web0", "skin"]}).encode(), dtype=np.uint8)}


def _thickness(arrays):
    t = json.loads(bytes(arrays["tables_json"]).decode())["layups"]
    return np.array([sum(layer[1] for layer in t[i]) for i in arrays["layup_id"]])


def test_floored_raw_raises_the_thin_web_end_elements_to_the_floor_and_nothing_else():
    raw = _web_arrays()
    out = D.floored_raw(raw, 0.001)
    t0, t1 = _thickness(raw), _thickness(out)
    assert t0.tolist() == pytest.approx([0.0208, 0.0008, 0.0004, 0.01])
    assert t1[:3].tolist() == pytest.approx([0.0208, 0.0010, 0.0010], abs=1e-9)
    assert t1[3] == pytest.approx(0.01)  # the skin is untouched
    assert out["web_floor"]["n_changed"] == 2
    for k in ("nodes", "elements", "surfaces", "params", "normals", "offsets", "areas"):
        assert np.array_equal(out[k], raw[k], equal_nan=True)  # no coordinate, connectivity or area changes: the shell nodes are the unfloored mesh's
    assert np.array_equal(_thickness(raw), t0)  # the input is not mutated


def test_floored_raw_rejects_no_floor_and_a_floor_above_the_thickest_element():
    with pytest.raises(ValueError):
        D.floored_raw(_web_arrays(), None)
    with pytest.raises(ValueError):
        D.floored_raw(_web_arrays(), 0.5)


# ------------------------------------------------------------------------------------------------ the load gate
def test_conserve_gate_uses_the_t119_tolerances_and_reports_both_resultants():
    rng = np.random.default_rng(1)
    X = rng.uniform(1.0, 100.0, (50, 3))
    F = rng.normal(size=(50, 3))
    same = D.conserve_gate(X, F, X[::-1], F[::-1])
    assert same["pass"] and same["force_rel"] < 1e-12 and same["moment_rel"] < 1e-12
    big = D.conserve_gate(X, F, X, F * (1.0 + 2 * D.CONSERVE_FORCE))
    assert not big["pass"] and big["force_rel"] > D.CONSERVE_FORCE
    # a moment difference of 5e-4 (the force unchanged) is above T115's 1e-4 and below this unit's tolerance
    scaled = D.conserve_gate(X, F, X * (1.0 + 5.0e-4), F)
    assert scaled["force_rel"] < 1e-12 and scaled["moment_rel"] == pytest.approx(5.0e-4, rel=1e-6) and scaled["pass"]
    too_far = D.conserve_gate(X, F, X * (1.0 + 5.0 * D.CONSERVE_MOMENT), F)
    assert not too_far["pass"] and too_far["moment_rel"] > D.CONSERVE_MOMENT
    assert {"force_a_N", "force_b_N", "moment_a_Nm", "moment_b_Nm"} <= set(same)


def test_the_conservation_tolerances_are_the_preset_ones():
    assert D.CONSERVE_FORCE == 1.0e-9 and D.CONSERVE_MOMENT == 1.0e-3


# ------------------------------------------------------------------------------------------------ the twist profile
def test_twist_summary_gives_increments_from_eta_025_at_the_strips_and_at_the_radii():
    ref_r = np.linspace(3.97, 120.97, 53)
    z = ref_r - D.T112.HUB
    deg = -0.04 * z  # linear in z: -0.04 deg per m
    s = D.twist_summary(ref_r, deg, deg + 0.1)
    # the increment from eta 0.25 (z = 29.25 m): linear, so exactly -0.04 (z - 29.25)
    assert s["ring_increment_strip_deg"][30] == pytest.approx(-0.04 * (z[30] - 29.25))
    assert s["box_increment_strip_deg"][30] == pytest.approx(-0.04 * (z[30] - 29.25))  # the box read is offset by 0.1: the increment cancels it
    for frac in (0.6, 0.8, 0.95):
        zf = frac * 120.97 - 3.97
        assert s["ring_increment_at"][str(frac)] == pytest.approx(-0.04 * (zf - 29.25))
        assert s["ring_at"][str(frac)] == pytest.approx(-0.04 * zf)
    assert s["ring_at_eta025"] == pytest.approx(-0.04 * 29.25)


def test_twist_summary_keeps_nan_strips_as_nan_and_never_interpolates_across_them():
    ref_r = np.linspace(3.97, 120.97, 53)
    deg = -0.04 * (ref_r - D.T112.HUB)
    deg[42] = np.nan  # 0.8 R (r = 96.78 m, 41.25 strip spacings from the first strip) lies between strips 41 and 42
    s = D.twist_summary(ref_r, deg, deg)
    assert np.isnan(s["ring_increment_strip_deg"][42]) and np.isfinite(s["ring_increment_strip_deg"][41])
    assert np.isnan(s["ring_increment_at"]["0.8"]) and np.isnan(s["ring_at"]["0.8"])
    assert np.isfinite(s["ring_increment_at"]["0.6"]) and np.isfinite(s["ring_increment_at"]["0.95"])


# ------------------------------------------------------------------------------------------------ rotation statistics
def test_rotation_stats_counts_dofs_above_the_threshold_and_locates_the_maximum():
    n = 10
    u = np.zeros((n, 6))
    u[:, :3] = 7.0  # translations never count
    u[2, 4] = -0.7
    u[2, 5] = 0.6
    u[5, 3] = 1.5
    u[6, 5] = 0.5  # exactly the threshold: not above
    z = np.linspace(0.0, 117.0, n)
    sup = np.array([True] * 5 + [False] * 5)
    r = D.rotation_stats(u, z, sup, threshold=0.5)
    assert r["n_dofs_above"] == 3 and r["n_nodes_above"] == 2
    assert r["max_rot_rad"] == pytest.approx(1.5) and r["node_of_max"] == 5 and not r["max_at_coupling_node"] and r["z_of_max_m"] == pytest.approx(z[5])
    assert r["n_dofs_above_coupling"] == 2 and r["n_dofs_above_noncoupling"] == 1


def test_rotation_stats_web_end_group_is_the_non_coupling_nodes_in_the_window():
    n = 6
    u = np.zeros((n, 6))
    z = np.array([50.0, 112.1, 112.2, 112.3, 112.5, 112.2])
    sup = np.array([False, False, False, True, False, False])
    u[1, 4] = 3.0  # in the window, non-coupling
    u[2, 3] = -0.4  # in the window, below the threshold
    u[3, 4] = 9.0  # coupling node: not in the group
    u[4, 4] = 8.0  # outside the window
    u[5, 5] = 0.9  # in the window, non-coupling
    g = D.rotation_stats(u, z, sup, threshold=0.5)["web_end"]
    assert g["window_m"] == [112.0, 112.35] and g["n_nodes"] == 3 and g["n_nodes_above"] == 2 and g["max_rot_rad"] == pytest.approx(3.0)


# ------------------------------------------------------------------------------------------------ the convergence verdict
def test_band_is_one_percent_of_the_finest_value_with_an_absolute_floor():
    assert D.band(-4.0) == pytest.approx(0.04)
    assert D.band(-0.2) == pytest.approx(D.BAND_ABS_DEG)  # 1 % of 0.2 deg is 0.002: the floor applies
    assert D.band(float("nan")) == D.BAND_ABS_DEG
    assert D.BAND_REL == 0.01 and D.BAND_ABS_DEG == 0.01


def test_a_monotone_second_order_sequence_within_band_is_converged_with_its_order_and_extrapolation():
    h = [1 / 15, 1 / 20, 1 / 30, 1 / 40]
    q = [-4.0 + 3.0 * x**2 for x in h]  # q = q_inf + C h^2 with C = 3
    v = D.verdict(q, h)
    assert v["label"] == "CONVERGED" and v["monotone"] and v["order"] == pytest.approx(2.0, abs=1e-6)
    assert v["extrapolated_error_deg"] == pytest.approx(3.0 * h[-1] ** 2, rel=1e-6)
    assert v["diffs_deg"] == pytest.approx([q[1] - q[0], q[2] - q[1], q[3] - q[2]])
    assert v["last_diff_pct_of_finest"] == pytest.approx(100 * abs(q[3] - q[2]) / abs(q[3]))


def test_a_last_difference_beyond_the_band_is_not_converged_even_when_monotone():
    h = [1 / 20, 1 / 30, 1 / 40]
    v = D.verdict([-3.5, -3.8, -4.0], h)
    assert v["label"] == "NOT CONVERGED" and v["monotone"]


def test_a_non_monotone_sequence_within_band_is_not_called_converged():
    h = [1 / 20, 1 / 30, 1 / 40]
    v = D.verdict([-3.971, -3.920, -3.940], h)  # the T115 ring read at 0.95 R: differences +0.051, -0.020 (the last is 0.5 % of the finest value)
    assert v["monotone"] is False and v["order"] is None
    assert v["label"] in ("NOT CONVERGED", "WITHIN BAND, NON-MONOTONE")
    w = D.verdict([-3.95, -3.93, -3.94], h)
    assert w["label"] == "WITHIN BAND, NON-MONOTONE"


def test_a_monotone_sequence_whose_differences_grow_is_not_converged_but_within_band_is_labelled():
    h = [1 / 20, 1 / 30, 1 / 40]
    v = D.verdict([-4.000, -3.995, -3.980], h)  # differences +0.005, +0.015: within 0.04 but growing
    assert v["label"] == "WITHIN BAND, NOT CONTRACTING" and v["monotone"]


def test_the_band_is_inclusive():
    h = [1 / 20, 1 / 30, 1 / 40]
    edge = D.verdict([-4.0, -3.9, -3.96], h)  # last difference -0.06: beyond 0.0396
    assert edge["label"] == "NOT CONVERGED"
    inside = D.verdict([-4.0, -3.98, -3.9604 + 0.0], h)  # last difference 0.0196 within 0.0396 (non-monotone is possible)
    assert inside["label"] != "NOT CONVERGED"
    exact = D.verdict([0.0, 0.0, -D.BAND_ABS_DEG], [0.05, 0.033, 0.025])  # |d| = 0.01 and 1 % of 0.01 is below the floor: the band is the floor, inclusive
    assert exact["label"] != "NOT CONVERGED"


def test_two_levels_and_nan_levels_cannot_converge():
    assert D.verdict([-4.0, -3.99], [1 / 20, 1 / 30])["label"] == "TWO LEVELS: NO ORDER"
    assert D.verdict([-4.0, float("nan"), -3.99], [1 / 20, 1 / 30, 1 / 40])["label"] == "NOT EVALUABLE"
    assert D.verdict([-4.0], [0.05])["label"] == "NOT EVALUABLE"


def test_the_verdict_uses_the_last_three_levels_of_a_four_level_family_and_reports_the_first_three_too():
    h = [1 / 15, 1 / 20, 1 / 30, 1 / 40]
    q = [-3.0, -3.8, -3.98, -4.0]
    v = D.verdict(q, h)
    assert v["levels_used"] == 3 and v["label"] in ("CONVERGED", "WITHIN BAND, NOT CONTRACTING")
    assert v["first_three"]["label"] == "NOT CONVERGED"  # |q[2] - q[1]| = 0.18 > band
    assert len(v["diffs_deg"]) == 3


def test_profile_verdicts_apply_the_verdict_per_strip():
    h = [1 / 20, 1 / 30, 1 / 40]
    levels = np.array([[-1.0, -4.0], [-1.0, -4.5], [-1.0, -4.6]])  # (level, strip): strip 0 identical, strip 1 moving by 0.5 then 0.1
    out = D.profile_verdicts(levels, h)
    assert [v["label"] for v in out] == ["CONVERGED", "NOT CONVERGED"] or out[0]["label"] != "NOT CONVERGED"
    assert out[1]["label"] == "NOT CONVERGED"


# ------------------------------------------------------------------------------------------------ the web floor neutrality rule
def test_neutral_inboard_compares_the_strips_up_to_the_height_and_ignores_nan():
    z = np.linspace(0.0, 117.0, 53)
    base = -0.04 * z
    floored = base.copy()
    floored[z > 105.0] += 0.3  # the web end: changes allowed
    floored[10] += 0.004
    r = D.neutral_inboard(base, floored, z)
    assert r["pass"] and r["max_abs_deg"] == pytest.approx(0.004) and r["n_strips"] == int((z <= 105.0).sum())
    floored[20] += 0.006
    r = D.neutral_inboard(base, floored, z)
    assert not r["pass"] and r["worst_strip"] == 20
    base2, floored2 = base.copy(), floored.copy()
    base2[:] = np.nan
    assert D.neutral_inboard(base2, floored2, z)["pass"] is False  # nothing to compare: not neutral by default, reported as not evaluable
    assert D.neutral_inboard(base2, floored2, z)["n_strips"] == 0


def test_the_neutrality_tolerance_and_height_are_the_preset_ones():
    assert D.NEUTRAL_Z_MAX_M == 105.0 and D.NEUTRAL_TOL_DEG == 0.005
