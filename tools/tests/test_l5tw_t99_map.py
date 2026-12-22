"""L5 T99 (logs/l5_twoway/t99/README.md sections 2, 7, 8): K (the 6x6 of the section solve, already in the BeamDyn frame) -> the decision quantities, and the pre-set decision rule.

Written BEFORE ``tools/l5tw_t99_map.py`` existed (RED first).  Pure numpy: no solver, no mesh.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t99_map as MP  # noqa: E402


def synthetic_K(ea=2.0e10, ei_flap=1.0e10, ei_edge=3.0e10, gj=5.0e8, ec=(0.30, -0.02), k11=2.0e9, k22=1.5e9, k12=1.0e8, k16=-3.0e8, k26=-1.0e8):
    """A symmetric positive-definite BeamDyn-frame 6x6 about the reference axis: bending about the reference axis carries the parallel-axis term EA ec^2."""
    ec_c, ec_h = ec
    K = np.zeros((6, 6))
    K[2, 2] = ea
    K[3, 2] = K[2, 3] = ea * ec_c
    K[4, 2] = K[2, 4] = ea * ec_h
    K[3, 3] = ei_edge + ea * ec_c**2
    K[4, 4] = ei_flap + ea * ec_h**2
    K[3, 4] = K[4, 3] = ea * ec_c * ec_h
    K[0, 0], K[1, 1], K[0, 1], K[1, 0] = k11, k22, k12, k12
    K[0, 5] = K[5, 0] = k16
    K[1, 5] = K[5, 1] = k26
    K[5, 5] = gj + np.array([k16, k26]) @ np.linalg.solve(K[:2, :2], np.array([k16, k26]))
    return K


def test_quantities_from_K_definitions():
    K = synthetic_K()
    q = MP.quantities_from_K(K)
    assert q["EA"] == K[2, 2]
    assert q["ec_c"] == pytest.approx(0.30) and q["ec_h"] == pytest.approx(-0.02)
    assert q["EI_edge_ref"] == K[3, 3] and q["EI_flap_ref"] == K[4, 4]
    assert q["GJ"] == pytest.approx(5.0e8, rel=1e-12)  # about the shear centre: K66 - k^T Ks^-1 k
    assert q["GJ_raw"] == K[5, 5]
    assert q["K16"] == K[0, 5] and q["K26"] == K[1, 5]
    assert q["e16"] == pytest.approx(K[0, 5] / K[0, 0]) and q["e26"] == pytest.approx(K[1, 5] / K[1, 1])
    C = np.linalg.inv(K)
    assert q["c_sc"] == pytest.approx(C[5, 0] / C[5, 5]) and q["h_sc"] == pytest.approx(C[5, 1] / C[5, 5])
    # about the elastic centre the bending is decoupled and the principal values equal the Schur values
    assert q["EI_edge_ec"] == pytest.approx(3.0e10, rel=1e-9) and q["EI_flap_ec"] == pytest.approx(1.0e10, rel=1e-9)


def test_translating_the_reference_axis_moves_the_centres_by_minus_the_shift():
    """The sign convention of the mapping (c toward the TE, h toward the suction side): a reference axis moved to (dc, dh) sees every centre at (old - d)."""
    K = synthetic_K()
    q0 = MP.quantities_from_K(K)
    dc, dh = 0.10, -0.04
    Kt = MP.translate_reference_axis(K, dc, dh)
    q1 = MP.quantities_from_K(Kt)
    assert q1["ec_c"] == pytest.approx(q0["ec_c"] - dc, abs=1e-9) and q1["ec_h"] == pytest.approx(q0["ec_h"] - dh, abs=1e-9)
    assert q1["c_sc"] == pytest.approx(q0["c_sc"] - dc, abs=1e-9) and q1["h_sc"] == pytest.approx(q0["h_sc"] - dh, abs=1e-9)
    assert q1["EA"] == pytest.approx(q0["EA"]) and q1["GJ"] == pytest.approx(q0["GJ"], rel=1e-9)
    assert q1["EI_edge_ec"] == pytest.approx(q0["EI_edge_ec"], rel=1e-9)
    assert np.allclose(Kt, Kt.T)


@pytest.mark.parametrize(
    "x, eps, cls",
    [
        (-0.110, 0.02, "S SUPPORTED"),
        (-0.170, 0.02, "T SUPPORTED"),
        (-0.020, 0.02, "H SUPPORTED"),
        (-0.140, 0.02, "NEITHER"),
        (-0.140, 0.045, "NOT DECIDED"),  # S and T both within eps
    ],
)
def test_station_class_is_the_set_rule(x, eps, cls):
    hyp = {"S": -0.100, "T": -0.175, "H": -0.019}
    got = MP.classify_station(x, hyp, eps)
    assert got["class"] == cls
    assert got["members"] == sorted(k for k, v in hyp.items() if abs(x - v) <= eps + 1e-12)


def test_coincident_hypotheses_cannot_be_separated():
    assert MP.classify_station(-0.1, {"S": -0.100, "T": -0.100, "H": -0.019}, 0.001)["class"] == "NOT DECIDED"


def test_tie_at_exactly_eps_is_inside():
    assert MP.classify_station(0.0, {"S": 0.1, "T": 1.0}, 0.1)["class"] == "S SUPPORTED"


def test_band_class_needs_three_of_four_and_no_opposite_station():
    S, T, N, D = "S SUPPORTED", "T SUPPORTED", "NEITHER", "NOT DECIDED"
    assert MP.classify_band([S, S, S, D]) == S
    assert MP.classify_band([S, S, S, S]) == S
    assert MP.classify_band([S, S, D, D]) == D
    assert MP.classify_band([S, S, S, T]) == D  # a station supports the opposite hypothesis: vetoed
    assert MP.classify_band([N, N, N, D]) == N
    assert MP.classify_band([N, N, N, T]) == D  # NEITHER is vetoed by a station that supports any hypothesis
    assert MP.classify_band([D, D, D, D]) == D


def test_eps_is_the_sum_of_ver_conv_sens():
    assert MP.eps_total(ver=0.01, conv=0.002, sens=[0.003, 0.0005]) == pytest.approx(0.015)
    assert MP.eps_total(ver=0.01, conv=0.002, sens=[]) == pytest.approx(0.012)
