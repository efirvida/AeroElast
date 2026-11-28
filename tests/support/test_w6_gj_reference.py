"""The W6 V1 calibration target for GJ (odd/tasks/l3-v2-closure.md T50, S32).

The shell side of the V1 calibration is a Bredt pure-torque GJ, so the same-load-case deck target is the shear-free
1/(K^-1)[5,5] (T48a, S28). The default stays the raw K66 the stored w6/w6v2 factors were calibrated against.
"""

import sys

import numpy as np
import pytest

from tests.support.paths import REPO_ROOT

sys.path.insert(0, str(REPO_ROOT / "tools"))

from beam_reference import load_case_stiffness  # noqa: E402
from l3_w6_scale import DECK, deck_gj_targets, read_deck  # noqa: E402

ETA = [0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95]


def test_default_target_is_raw_k66_interpolated():
    eta, K = read_deck(DECK)
    got = deck_gj_targets(eta, K, ETA)
    want = {e: float(np.interp(e, eta, K[:, 5, 5])) for e in ETA}
    assert got == want


def test_load_case_target_is_shear_free_torque_stiffness():
    eta, K = read_deck(DECK)
    got = deck_gj_targets(eta, K, ETA, ref="load_case")
    gj_lc = load_case_stiffness(K, 5)
    for e in ETA:
        assert got[e] == pytest.approx(float(np.interp(e, eta, gj_lc)), rel=1e-12)
        # the shear-free stiffness can only be softer than the raw diagonal (Schur complement of a PD matrix)
        assert got[e] <= float(np.interp(e, eta, K[:, 5, 5]))


def test_unknown_reference_is_rejected():
    eta, K = read_deck(DECK)
    with pytest.raises(ValueError, match="W6_GJ_REF"):
        deck_gj_targets(eta, K, ETA, ref="k55")
