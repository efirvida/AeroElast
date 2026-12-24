"""L5 two-way T120 (odd/tasks/l5-two-way.md S5 S6; pre-set ``logs/l5_twoway/t120/README.md``): the pure measures and rules of ``tools/l5tw_t120.py``."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(REPO))
import l5tw_t119 as T119  # noqa: E402
import l5tw_t120 as D  # noqa: E402


# ------------------------------------------------------------------------------------------------ pre-set
def test_check_preset_refuses_an_altered_readme(tmp_path, monkeypatch):
    monkeypatch.setattr(D, "T120", tmp_path)
    (tmp_path / "README.md").write_text("a")
    (tmp_path / "preset_sha256.txt").write_text("0" * 64 + "  README.md\n")
    with pytest.raises(SystemExit) as e:
        D.check_preset()
    assert e.value.code == 3


# ------------------------------------------------------------------------------------------------ the smooth profile
def test_the_local_quadratic_reproduces_a_quadratic_on_uneven_rings_and_needs_seven_rings():
    rng = np.random.default_rng(1)
    z = np.sort(rng.uniform(0, 40, 400))
    q = 0.3 - 0.1 * z + 0.004 * z**2
    at = np.array([0.0, 5.0, 20.0, 40.0])
    assert D.local_quadratic(z, q, at, 2.39) == pytest.approx(0.3 - 0.1 * at + 0.004 * at**2, abs=1e-10)
    assert np.isnan(D.local_quadratic(np.arange(6) * 0.1, np.zeros(6), [0.25], 2.39)[0])


def test_the_local_quadratic_removes_ring_noise_and_keeps_a_smooth_offset_and_skips_nan_rings():
    z = np.arange(0, 40, 0.08)
    noise = 0.05 * (-1.0) ** np.arange(len(z))
    q = 0.1 * z + noise
    q[100] = np.nan
    s = D.local_quadratic(z, q, [20.0], 2.39)[0]
    assert s == pytest.approx(2.0, abs=2e-3)
    assert D.local_quadratic(z, q + 0.07, [20.0], 2.39)[0] - s == pytest.approx(0.07, abs=1e-12)


def test_ring_spacing_is_half_the_distance_between_the_neighbours():
    assert D.ring_spacing([0.0, 1.0, 3.0]) == pytest.approx([1.0, 1.5, 2.0])


# ------------------------------------------------------------------------------------------------ the windowed fit
def _tube(n_ring=41, n_th=36, helix=0.05):
    s = np.repeat(np.linspace(-1.2, 1.2, n_ring), n_th)
    th = np.tile(np.linspace(0, 2 * np.pi, n_th, endpoint=False), n_ring)
    s = s + helix * np.cos(th)
    xc, yc = 0.02 * s**2 - 0.1 * s, 0.3 + 0.05 * s
    return s, xc + 1.5 * np.cos(th), yc + 0.3 * np.sin(th), xc, yc, np.ones(len(s))


def test_the_windowed_rotation_is_exact_for_a_rigid_motion_of_a_prebent_helical_section():
    s, x, y, *_, w = _tube()
    th = np.radians([5.0, -3.0, 1.0])
    ux, uy = th[1] * s - th[2] * y + 0.4, th[2] * x - th[0] * s - 0.1
    assert np.degrees(D.window_rotation(s, x, y, ux, uy, w)) == pytest.approx(1.0, abs=1e-9)


def test_the_windowed_rotation_reads_the_centre_of_a_linear_twist_and_ignores_symmetric_strain():
    s, x, y, xc, yc, w = _tube()
    t = np.radians(-2.0) + np.radians(0.1) * s
    ux, uy = -t * (y - yc) + 0.01 * (x - xc), t * (x - xc) - 0.02 * (y - yc)
    assert np.degrees(D.window_rotation(s, x, y, ux, uy, w)) == pytest.approx(-2.0, abs=1e-9)


def test_the_windowed_rotation_has_no_value_without_enough_nodes():
    s, x, y, *_, w = _tube(n_ring=1, helix=0.0)
    assert np.isnan(D.window_rotation(s, x, y, x, y, w))
    assert np.isnan(D.window_rotation(s[:3], x[:3], y[:3], x[:3], y[:3], w[:3]))


# ------------------------------------------------------------------------------------------------ quantity and roughness
def test_increment_weights_reproduce_t119s_twist_summary():
    r = np.linspace(3.97, 120.97, 50)
    deg = np.random.default_rng(3).normal(size=50)
    ref = T119.twist_summary(r, deg, deg)["ring_increment_at"]
    for f in T119.FRACS:
        w = D.increment_weights(r, f)
        assert w @ deg == pytest.approx(ref[str(f)], abs=1e-12)
        assert np.count_nonzero(w) <= 4


def test_sigma_of_the_quantity_is_the_quadrature_of_the_strip_sigmas():
    assert D.sigma_quantity([0.5, 0.5, 0, -1.0], [0.1, 0.1, np.nan, 0.2]) == pytest.approx(np.sqrt(0.0025 * 2 + 0.04))
    assert np.isnan(D.sigma_quantity([0.5, 0.5], [0.1, np.nan]))


@pytest.mark.parametrize(("spread", "sigma", "label"), [(1.693, 1.0, "CONSISTENT"), (5.2, 1.0, "TOO SMALL"), (0.5, 1.0, "LARGER THAN NEEDED"), (1.0, float("nan"), "NOT EVALUABLE")])
def test_roughness_label(spread, sigma, label):
    assert D.roughness_label(spread, sigma)["label"] == label


# ------------------------------------------------------------------------------------------------ the rules
@pytest.mark.parametrize(("alt", "strip", "band", "label"), [(0.01, 0.1, 0.02, "SUPPORTS"), (0.02, 0.04, 0.02, "SUPPORTS"), (0.06, 0.1, 0.02, "REFUTES"), (0.03, 0.1, 0.02, "UNDECIDED"), (0.019, 0.03, 0.02, "UNDECIDED"),
                                                           (float("nan"), 0.1, 0.02, "NOT EVALUABLE")])
def test_spread_label(alt, strip, band, label):
    assert D.spread_label(alt, strip, band) == label


def test_opposite_labels_make_a_measure_undecided():
    assert D.reconcile("SUPPORTS", ["REFUTES", "SUPPORTS"]) == "UNDECIDED"
    assert D.reconcile("REFUTES", ["SUPPORTS"]) == "UNDECIDED"
    assert D.reconcile("SUPPORTS", ["UNDECIDED", "NOT EVALUABLE"]) == "SUPPORTS"


@pytest.mark.parametrize(("m1", "m4", "m2", "v"), [("SUPPORTS", "SUPPORTS", "CONSISTENT", "SUPPORTED"), ("SUPPORTS", "SUPPORTS", "LARGER THAN NEEDED", "SUPPORTED"), ("SUPPORTS", "SUPPORTS", "TOO SMALL", "UNDECIDED"),
                                                 ("REFUTES", "REFUTES", "CONSISTENT", "REFUTED"), ("SUPPORTS", "REFUTES", "CONSISTENT", "UNDECIDED"), ("SUPPORTS", "NOT EVALUABLE", "CONSISTENT", "UNDECIDED")])
def test_cell_verdict(m1, m4, m2, v):
    assert D.cell_verdict(0.1, 0.02, m1, m4, m2) == v
    assert D.cell_verdict(0.02, 0.02, m1, m4, m2) == "NOTHING TO EXPLAIN"


def test_radius_verdict_needs_every_testable_cell():
    n = "NOTHING TO EXPLAIN"
    assert D.radius_verdict([n, n]) == n
    assert D.radius_verdict([n, "SUPPORTED", "SUPPORTED"]) == "SUPPORTED"
    assert D.radius_verdict(["REFUTED", "REFUTED"]) == "REFUTED"
    assert D.radius_verdict(["SUPPORTED", "UNDECIDED"]) == "UNDECIDED"
    assert D.radius_verdict(["SUPPORTED", "REFUTED"]) == "UNDECIDED"


def test_spread_uses_the_last_three_levels_and_is_nan_with_a_missing_one():
    assert D.spread([9.0, 1.0, 2.0, 1.5]) == pytest.approx(1.0)
    assert D.spread([9.0, 1.0, 2.0, 1.5], last=4) == pytest.approx(8.0)
    assert np.isnan(D.spread([1.0, np.nan, 2.0]))


@pytest.mark.parametrize(("r", "label"), [(0.5, "ASSOCIATED"), (0.2, "NOT ASSOCIATED"), (-0.6, "NOT ASSOCIATED"), (0.3, "WEAK")])
def test_association_label(r, label):
    assert D.association_label(r) == label


def test_nodes_are_matched_by_coordinates_one_to_one_whatever_their_order():
    rng = np.random.default_rng(5)
    X = rng.uniform(size=(50, 3))
    p = rng.permutation(50)
    j = D.match_nodes(X, X[p])
    assert np.array_equal(X[p][j], X)
    with pytest.raises(RuntimeError):
        D.match_nodes(X, X[p] + 1e-3)
    with pytest.raises(RuntimeError):
        D.match_nodes(X, X[p][:-1])
