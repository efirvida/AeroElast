"""L5 two-way T48 / T49: pure helpers of ``tools/l5tw_t48_t49_swaps.py`` (window weights, effect arithmetic, closure, reading classes)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t48_t49_swaps as K  # noqa: E402

X = np.linspace(0.05, 0.995, 48)
QTY = ("thrust", "torque", "power")


# ---- window weights (T43 convention: weights in [0, 1], ramp of half width hw, hard step when hw is 0) -------------------
def test_outboard_weights_are_one_minus_the_t43_inboard_weights_and_nest_with_the_cut():
    w9, w7 = K.outboard_weights(X, 0.90, 0.025), K.outboard_weights(X, 0.70, 0.025)
    assert np.all((w9 >= 0) & (w9 <= 1))
    assert np.all(w7 >= w9 - 1e-15)  # nested: outboard of 0.70 contains outboard of 0.90
    assert w9[X < 0.875].max() == 0.0 and w9[X > 0.925].min() == 1.0


def test_hard_step_puts_the_strip_at_the_cut_outboard():
    x = np.array([0.89, 0.90, 0.91])
    assert K.outboard_weights(x, 0.90, 0.0).tolist() == [0.0, 1.0, 1.0]


def test_band_weights_hard_window_excludes_the_tip():
    x = np.array([0.85, 0.90, 0.95, 0.97, 0.99])
    assert K.band_weights(x, 0.90, 0.97).tolist() == [0.0, 1.0, 1.0, 0.0, 0.0]


def test_band_weights_reject_an_empty_or_inverted_window():
    with pytest.raises(ValueError):
        K.band_weights(X, 0.97, 0.90)


def test_complement_weights_plus_window_equal_the_wider_outboard_weights():
    wide, win = K.outboard_weights(X, 0.70, 0.025), K.outboard_weights(X, 0.90, 0.025)
    comp = K.complement_weights(X, 0.70, 0.90, 0.025)
    assert np.all(comp >= -1e-15)
    assert np.allclose(comp + win, wide, atol=1e-15)


def test_complement_weights_reject_cuts_out_of_order():
    with pytest.raises(ValueError):
        K.complement_weights(X, 0.90, 0.70, 0.025)


# ---- effect arithmetic -----------------------------------------------------------------------------------------------------
def test_minus_is_per_quantity_a_minus_b():
    a, b = {"thrust": 1.0, "torque": 2.0, "power": 3.0}, {"thrust": 0.5, "torque": 0.5, "power": 4.0}
    assert K.minus(a, b) == {"thrust": 0.5, "torque": 1.5, "power": -1.0}


def test_closure_residual_is_parts_minus_whole_and_zero_for_additive_parts():
    p1, p2 = dict.fromkeys(QTY, 1.0), dict.fromkeys(QTY, 2.0)
    assert K.closure_residual([p1, p2], dict.fromkeys(QTY, 3.0)) == dict.fromkeys(QTY, 0.0)
    assert K.closure_residual([p1, p2], dict.fromkeys(QTY, 2.5))["power"] == pytest.approx(0.5)


def test_spread_is_max_minus_min_per_quantity():
    s = K.spread([{"thrust": 1.0, "torque": 0.0, "power": 0.0}, {"thrust": -0.5, "torque": 0.2, "power": 0.0}])
    assert s == {"thrust": 1.5, "torque": 0.2, "power": 0.0}


@pytest.mark.parametrize("vals,expected", [([0.1, 0.3], "positive"), ([-0.1, -0.3], "negative"), ([-0.1, 0.3], "straddles zero"), ([0.0, 0.0], "zero")])
def test_sign_class(vals, expected):
    assert K.sign_class(vals) == expected


def test_sign_class_of_nothing_raises():
    with pytest.raises(ValueError):
        K.sign_class([])


def test_pp_of_rigid_is_the_t43_definition():
    base, case, rigid = dict.fromkeys(QTY, 100.0), dict.fromkeys(QTY, 101.0), dict.fromkeys(QTY, 200.0)
    assert K.pp_of_rigid(case, base, rigid) == {q: pytest.approx(0.5) for q in QTY}
