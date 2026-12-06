"""The effective shear-twist factor of the L5 two-way T14 closure (tools/l5tw_t14_closure.py)."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t14_closure as CL  # noqa: E402


def run_with(shell_b, shell_s, bd_b, bd_s, nst_b, nst_s):
    return {"shell": {"groups": {"bend": {"slab": {"0.6": shell_b}, "prod": {"0.6": 9.9}}, "shear": {"slab": {"0.6": shell_s}, "prod": {"0.6": 9.9}}}},
            "bd": {"groups": {"bend": {"inc": {"0.6": bd_b}}, "shear": {"inc": {"0.6": bd_s}}},
                   "group_variants": {"no_shear_twist/bend": {"inc": {"0.6": nst_b}}, "no_shear_twist/shear": {"inc": {"0.6": nst_s}}}}}


def test_factor_is_the_fraction_of_the_beamdyn_k16_k26_effect_the_shell_pair_shows():
    ef = CL.effective_factor(run_with(0.2491, -0.1648, 0.2579, -0.3921, 0.2272, -0.0624))
    assert ef["f"] == pytest.approx((0.2491 - 0.1648 - (0.2272 - 0.0624)) / ((0.2579 - 0.3921) - (0.2272 - 0.0624)))
    assert ef["f"] == pytest.approx(0.269, abs=1e-3)
    assert CL.effective_factor(run_with(0.2272, -0.0624, 0.2579, -0.3921, 0.2272, -0.0624))["f"] == pytest.approx(0.0)
    assert CL.effective_factor(run_with(0.2579, -0.3921, 0.2579, -0.3921, 0.2272, -0.0624))["f"] == pytest.approx(1.0)


def test_factor_is_insensitive_to_a_cancelling_move_between_the_bend_and_shear_states():
    a = CL.effective_factor(run_with(0.009 + 0.24, -0.227 + 0.0, 0.2579, -0.3921, 0.2272, -0.0624))["f"]
    b = CL.effective_factor(run_with(0.009 + 0.24 - 0.075, -0.227 + 0.077, 0.2579, -0.3921, 0.2272, -0.0624))["f"]
    assert abs(a - b) < 0.01  # a bend -0.075 / shear +0.077 move (the N20 -> N30 one) changes the pair by 0.002 deg


def test_factor_reads_the_requested_read_and_refuses_states_without_the_coupling_effect():
    assert CL.effective_factor(run_with(0.2, -0.2, 0.3, -0.4, 0.1, -0.1), read="prod")["shell_bend_plus_shear"] == pytest.approx(19.8)
    with pytest.raises(ValueError, match="no K16/K26 effect"):
        CL.effective_factor(run_with(0.2, -0.2, 0.3, -0.4, 0.3, -0.4))
