"""S36(b) ``tools/l7b_aspect.py``: the principal-axis share and the long-edge direction on synthetic geometry (no mesh cache read)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l7b_aspect as la  # noqa: E402


def test_principal_share_of_two_flanges_and_a_web_matches_the_parallel_axis_theorem():
    # two flange elements (weight 1 each) at y = +-1, one web element (weight 2) at the centroid y = 0: I_yy = 2 * 1 * 1 = 2, I_xx = 0
    xy = np.array([[0.0, 1.0], [0.0, -1.0], [0.0, 0.0]])
    w = np.array([1.0, 1.0, 2.0])
    out = la.principal_share(xy, w, {"top": np.array([True, False, False]), "web": np.array([False, False, True])})
    assert out["hi"] == pytest.approx(2.0) and out["lo"] == pytest.approx(0.0, abs=1e-12)
    assert out["sets"]["top"]["ei_edge_frac"] == pytest.approx(0.5)  # one flange carries half of I_yy
    assert out["sets"]["top"]["weight_frac"] == pytest.approx(0.25)
    assert out["sets"]["web"]["ei_edge_frac"] == pytest.approx(0.0, abs=1e-12)  # on the centroid: no parallel-axis term


def test_shares_of_complementary_sets_sum_to_one_on_both_axes():
    rng = np.random.default_rng(3)
    xy = rng.normal(size=(40, 2)) * [3.0, 1.0]
    w = rng.uniform(0.5, 2.0, 40)
    mask = rng.uniform(size=40) > 0.7
    out = la.principal_share(xy, w, {"a": mask, "b": ~mask})
    for key in ("ei_flap_frac", "ei_edge_frac", "weight_frac"):
        assert out["sets"]["a"][key] + out["sets"]["b"][key] == pytest.approx(1.0)


def test_long_edge_spanwise_distinguishes_a_tall_quad_from_a_wide_one():
    # element 0: 1 (x) by 4 (z) -> long edge along the span; element 1: 4 (x) by 1 (z) -> long edge in the section plane
    xyz = np.array([[0, 0, 0], [1, 0, 0], [1, 0, 4], [0, 0, 4], [10, 0, 0], [14, 0, 0], [14, 0, 1], [10, 0, 1]], float)
    el = np.array([[0, 1, 2, 3], [4, 5, 6, 7]])
    assert la.long_edge_spanwise(xyz, el).tolist() == [True, False]


def test_distribution_counts_the_thresholds(capsys):
    rec = la.distribution(np.array([1.0, 2.0, 3.5, 6.0, 12.0]), "t")
    assert (rec["n"], rec["n_gt_3"], rec["n_gt_5"], rec["n_gt_10"]) == (5, 3, 2, 1)
    assert rec["max"] == 12.0
    assert "t" in capsys.readouterr().out
