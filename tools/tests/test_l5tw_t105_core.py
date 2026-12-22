"""L5 T105 (logs/l5_twoway/t105/README.md + addendum 1): the pure core of ``tools/l5tw_t105_core.py``.

Written BEFORE the module existed (RED first).  References are closed forms or invariants, never the module's own output:

* the taper law and the graded rows (dz proportional to s, s(L) = 1/2);
* the thin-wall section theory of the box against ``ref_box_single`` (T97 tests, the cut-and-close closed form) and against the T97 network solver, GJ against Bredt;
* M3 / M4: M4 reduces to M3 without taper; with the homothetic taper the zero-twist position is the shear centre of the TIP section at every z (the shear-centre axis is a
  straight line); the window table of README section 4 (recomputed to 1e-3);
* the planar rigid twist fit (exact for any rigid in-plane motion, blind to out-of-plane rotations), the window extraction and the straight-line fit of p0;
* the decision logic on synthetic inputs.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(TOOLS / "tests"))
import l5tw_t105_core as C  # noqa: E402


def test_taper_law_and_graded_rows():
    assert C.scale(0.0) == 1.0 and C.scale(C.LENGTH) == pytest.approx(0.5, rel=1e-14)
    z = C.graded_rows(60)
    assert len(z) == 61 and z[0] == 0.0 and z[-1] == pytest.approx(C.LENGTH, rel=1e-13)
    assert np.all(np.diff(z) > 0)
    dz = np.diff(z)
    s_mid = C.scale(0.5 * (z[1:] + z[:-1]))
    r = dz / s_mid
    assert r.max() / r.min() < 1.02  # dz proportional to s: constant element aspect ratio along the span


def test_twin_rows_are_uniform_and_scale_is_one():
    z = C.graded_rows(30, tapered=False)
    np.testing.assert_allclose(np.diff(z), C.LENGTH / 30, rtol=1e-12)
    assert C.scale(z, tapered=False).max() == 1.0


def test_section_theory_against_the_closed_form_and_the_network():
    import test_l5tw_t97_shear_centre as V

    sec = C.section_theory()
    ref = V.ref_box_single(C.B_MID, C.A_MID, C.T_LE, C.T_TE, C.T_FL)
    assert sec["c_sc0"] == pytest.approx(ref, rel=1e-12)
    assert sec["c_sc0"] == pytest.approx(-0.18, abs=1e-4)
    G = C.E / (2 * (1 + C.NU))
    ds = 2 * C.B_MID / C.T_FL + C.A_MID / C.T_LE + C.A_MID / C.T_TE
    assert sec["GJ0"] == pytest.approx(4 * (C.B_MID * C.A_MID) ** 2 * G / ds, rel=1e-12)
    assert sec["GJ0"] == pytest.approx(1.2923e8, rel=1e-4)
    net = C.section_theory(use_network=True)  # the T97 wall-network solver, independent of the closed form
    assert net["c_sc0"] == pytest.approx(sec["c_sc0"], rel=1e-2)


def test_m4_reduces_to_m3_without_taper_and_is_the_tip_shear_centre_with_it():
    sec = C.section_theory()
    z = np.linspace(2.0, 18.0, 9)
    np.testing.assert_allclose(C.p0_m3(z, sec["c_sc0"], tapered=False), sec["c_sc0"], rtol=1e-14)
    np.testing.assert_allclose(C.p0_m4(z, sec["c_sc0"], tapered=False), C.p0_m3(z, sec["c_sc0"], tapered=False), rtol=1e-14)
    np.testing.assert_allclose(C.p0_m4(z, sec["c_sc0"]), 0.5 * sec["c_sc0"], rtol=1e-12)  # the shear centre of the tip section
    np.testing.assert_allclose(C.p0_m3(z, sec["c_sc0"]), C.scale(z) * sec["c_sc0"], rtol=1e-14)


def test_window_predictions_match_the_readme_table():
    sec = C.section_theory()
    pr = C.window_predictions(sec["c_sc0"], sec["GJ0"])
    a, b, c = pr["a"], pr["b"], pr["c"]
    assert [a["p0_m3"], b["p0_m3"], c["p0_m3"]] == pytest.approx([-0.1549, -0.1368, -0.1187], abs=1e-3)
    assert [a["p0_m4"], b["p0_m4"], c["p0_m4"]] == pytest.approx([-0.0900] * 3, abs=1e-3)
    assert [a["dphiM_m4"], b["dphiM_m4"], c["dphiM_m4"]] == pytest.approx([-1.900e-10, -3.115e-10, -5.481e-10], rel=1e-3)
    assert [a["slope"], b["slope"], c["slope"]] == pytest.approx([4.221e-8, 6.923e-8, 1.218e-7], rel=1e-3)
    tw = C.window_predictions(sec["c_sc0"], sec["GJ0"], tapered=False)
    assert tw["b"]["p0_m4"] == pytest.approx(sec["c_sc0"], rel=1e-12) and tw["b"]["dphiM_m4"] == 0.0
    assert tw["a"]["slope"] == pytest.approx(3.0 / sec["GJ0"], rel=1e-9)


def test_planar_twist_is_exact_for_rigid_motion_and_blind_to_out_of_plane_rotation():
    rng = np.random.default_rng(1)
    X = np.column_stack([rng.uniform(-0.5, 0.5, 40), rng.uniform(-0.2, 0.2, 40), np.full(40, 3.0)])
    w = 2.5e-4
    U = np.column_stack([1e-3 - w * X[:, 1], -2e-3 + w * X[:, 0], 7e-3 + 1e-4 * X[:, 0] - 3e-4 * X[:, 1]])  # rigid in plane + an out-of-plane tilt
    assert C.planar_twist(X, U) == pytest.approx(w, rel=1e-12)
    assert C.planar_twist(X, U * 0.0) == 0.0


def test_window_rotation_interpolates_and_fit_recovers_zero_and_slope():
    z = np.linspace(0, 20, 41)
    w = 3.0e-9 * z**2
    assert C.window_rotation(z, w, 4.0, 7.0) == pytest.approx(3.0e-9 * (49 - 16), rel=1e-3)
    p = np.array([-0.1, 0.0, 0.1])
    d = 5.0e-8 * (p + 0.09)
    f = C.fit_p0(p, d)
    assert f["p0"] == pytest.approx(-0.09, rel=1e-12) and f["slope"] == pytest.approx(5.0e-8, rel=1e-12)


def _ctl(**kw):
    base = {"p0_twin": {"M1": -0.178, "M2": -0.176}, "slope_twin": {"M1": 2.3e-8, "M2": 2.4e-8}, "dphiM_twin": {"M1": 2e-12, "M2": -3e-12}, "network_vs_closed": 0.001}
    base.update(kw)
    return C.control_ok(base)


def test_control_rule():
    assert _ctl()["ok"]
    assert not _ctl(p0_twin={"M1": -0.178, "M2": -0.14})["ok"]  # M2 25 % off the closed form
    assert not _ctl(slope_twin={"M1": 2.3e-8, "M2": 3.0e-8})["ok"]
    assert not _ctl(dphiM_twin={"M1": 2e-12, "M2": 9e-11})["ok"]


def test_decision_logic():
    R4, R3 = np.array([0.5, 0.5, 0.5]), np.array([0.861, 0.760, 0.659])
    dM4 = np.array([-1.900e-10, -3.115e-10, -5.481e-10])
    ok = {"ok": True}
    shell = C.decide(ok, {"M1": R4 + 0.03, "M2": R4 - 0.04}, {"M1": dM4 * 1.1, "M2": dM4 * 0.9}, R3, dM4)
    assert shell["class"] == "SHELL RIGHT"
    beam = C.decide(ok, {"M1": R4, "M2": R3 + 0.02}, {"M1": dM4, "M2": dM4 * 0.05}, R3, dM4)
    assert beam["class"] == "BEAM RIGHT"
    mid = C.decide(ok, {"M1": R4, "M2": 0.5 * (R3 + R4)}, {"M1": dM4, "M2": dM4 * 0.5}, R3, dM4)
    assert mid["class"] == "NOT DECIDED"
    assert C.decide({"ok": False}, {"M1": R4, "M2": R4}, {"M1": dM4, "M2": dM4}, R3, dM4)["class"] == "NOT DECIDED"
    # M2 follows M4 but the shell does not: the shell is not declared right
    split = C.decide(ok, {"M1": R3, "M2": R4}, {"M1": dM4 * 0.0, "M2": dM4}, R3, dM4)
    assert split["class"] == "NOT DECIDED" and "shell" in split["reason"].lower()


def test_converged_band():
    assert C.converged(np.array([0.50, 0.51, 0.49]), np.array([0.52, 0.50, 0.50]), 0.03)
    assert not C.converged(np.array([0.50, 0.55, 0.49]), np.array([0.52, 0.50, 0.50]), 0.03)
