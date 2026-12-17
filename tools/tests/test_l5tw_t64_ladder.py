"""L5 T64: helpers of ``tools/l5tw_t64_ladder.py`` (nodal resultants, CCBlade's own integrals, the ladder ratios)."""

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t64_ladder as K  # noqa: E402


def _rotor(n=8, slope=0.05, precone_deg=-4.0, rhub=3.0, length=40.0):
    r = np.linspace(rhub + 1.0, rhub + length - 1.0, n)
    curve = slope * (r - rhub)
    return SimpleNamespace(r=r, precurve=curve, presweep=None, precone=np.radians(-precone_deg), Rhub=rhub, Rtip=rhub + length, precurveTip=float(slope * (length)), presweepTip=0.0)


def test_nodal_terms_against_a_hand_case():
    X = np.array([[0.5, 0.0, 10.0], [-0.5, 0.0, 12.0]])
    U = np.array([[0.0, 0.0, -0.1], [0.2, 0.0, 0.0]])
    F = np.array([[3.0, 5.0, 0.7], [2.0, 4.0, -0.3]])
    t = K.nodal_terms(X, U, F, center=np.array([0.0, 0.0, -4.0]))
    z = np.array([10.0 - 0.1 + 4.0, 12.0 + 4.0])
    x = np.array([0.5, -0.5 + 0.2])
    assert t["T"] == pytest.approx(9.0)
    assert t["Qt"] == pytest.approx(float((z * F[:, 0]).sum()))
    assert t["Qr"] == pytest.approx(float(-(x * F[:, 2]).sum()))
    assert t["Q"] == pytest.approx(t["Qt"] + t["Qr"])
    assert t["Mn"] == pytest.approx(float((z * F[:, 1]).sum()))


def test_ccblade_terms_weights_reproduce_the_trapezoid_and_mc_is_the_axial_moment():
    rotor = _rotor()
    Np, Tp = np.linspace(500.0, 900.0, 8), np.linspace(200.0, 90.0, 8)
    c = K.ccblade_terms(rotor, Np, Tp)
    assert float(np.sum(Np * np.cos(c["cone"]) * c["L"])) == pytest.approx(c["T"], rel=1e-12)  # the weights ARE the trapezoid
    assert float(np.sum(Tp * c["z_az"] * c["L"])) == pytest.approx(c["Q"], rel=1e-12)
    assert float(np.sum(Np * c["z_az"] * c["L"])) == pytest.approx(c["M"], rel=1e-12)
    assert float(np.sum(Np * np.cos(c["cone"]) * c["z_az"] * c["L"])) == pytest.approx(c["Mc"], rel=1e-12)
    assert c["Mc"] < c["M"]  # cos(cone) < 1


def test_ladder_ratios_and_gates():
    nodal = {"T": 100.05, "Qt": 49.0, "Q": 50.01, "Mn": 1000.0}
    ccb = {"T": 100.0, "Q": 50.0, "M": 1010.0, "Mc": 1000.0}
    lad = K.ladder(nodal, ccb, q_strip=50.01)
    assert lad["T"] == pytest.approx(5e-4)
    assert lad["Q_strip"] == pytest.approx(2e-4)
    assert lad["Qt_nodal"] == pytest.approx(-0.02)
    assert lad["Q_total_nodal"] == pytest.approx(2e-4)
    assert lad["Mn_over_Mc"] == pytest.approx(0.0)
    assert lad["Mn_over_M"] == pytest.approx(1000.0 / 1010.0 - 1.0)
    assert lad["T_dir"] == pytest.approx(5e-4)  # no ``T_dir`` given: the like-for-like is T itself
    assert K.met(lad) == {"T": True, "T_dir": True, "Q_strip": True, "Qt_nodal": False, "Mn_over_Mc": True}
    # a load direction that differs from CCBlade's: T misses by the direction, T_dir does not
    lad2 = K.ladder({**nodal, "T": 99.5}, {**ccb, "T_dir": 99.5}, q_strip=50.0)
    assert lad2["T"] == pytest.approx(-5e-3) and lad2["T_dir"] == pytest.approx(0.0)
    assert K.met(lad2)["T"] is False and K.met(lad2)["T_dir"] is True


def test_strip_torque_is_the_tangential_strip_force_times_the_lever():
    strips = [SimpleNamespace(node_indices=np.array([0, 1])), SimpleNamespace(node_indices=np.array([2]))]
    F = np.array([[1.0, 9.0, 0.0], [2.0, 9.0, 0.0], [4.0, 9.0, 0.0]])
    assert K.strip_torque(strips, F, np.array([10.0, 20.0]), np.array([1.0, 0.0, 0.0])) == pytest.approx(3.0 * 10.0 + 4.0 * 20.0)
    assert K.strip_torque(strips, F, np.array([10.0, 20.0]), np.array([0.0, 0.0, 1.0])) == pytest.approx(0.0)


def test_mean_terms():
    assert K.mean_terms([{"a": 1.0, "b": 2.0}, {"a": 3.0, "b": 4.0}]) == {"a": 2.0, "b": 3.0}
