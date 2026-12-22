"""L5 T106 (logs/l5_twoway/t106/README.md sections 2 and 6): the pure core of ``tools/l5tw_t106_core.py``.  Written BEFORE the module existed (RED first).

References are closed forms of the T105 box (c_sc0 = -0.18 m, GJ0, the M3 / M4 twist-rate laws) or invariants, never the module's own output:

* the box station table (K scaled by s): the plain table under the statics resultants of README section 2 (F(s) = tip force, M(s) = M_tip + l z x F) gives kappa3 = F_h (p - c_sc) / GJ
  (M3); with the correction of section 2 it gives the M4 law ``F_h [p - c_sc (1 + l s'/s)] / GJ`` and, under a pure moment, ``-(s'/s) c_sc M / GJ``;
* the correction is the projection of the bending-moment resultant on the tangent of the shear-centre axis: for both bending directions and both locus coordinates
  ``GJ kappa3 = M1 x' + M2 y'`` for pure bending resultants;
* the reference-point shift ``K_P = S^T K S`` (symmetric, K16 -> 0 at the shear centre, round trip), the locus slope estimators, the helical term, the deck helpers and the
  thickness-equalised twist read.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t105_core as C5  # noqa: E402
import l5tw_t106_core as C  # noqa: E402

L = C5.LENGTH


def resultants(F_h, p, ell, s_unused=None, moment_h=0.0):
    """Statics of README section 2 in BeamDyn axes for a T105 tip force F_h along +h (= -x_BD) at x_T = p (BD y = p) and a tip moment ``moment_h`` (-y_BD per unit)."""
    F = np.array([-F_h, 0.0, 0.0])
    r = np.array([0.0, p, 0.0])  # the load point from the tip reference point (BD x, y)
    M = np.cross(r, F) + ell * np.cross([0.0, 0.0, 1.0], F) + np.array([0.0, -moment_h, 0.0])
    return np.concatenate([F, M])


def kappa3(K, R):
    return float(np.linalg.solve(K, R)[5])


def test_plain_table_is_the_prismatic_beam_m3():
    sec = C5.section_theory()
    for s in (1.0, 0.75):
        st = C.box_station(s)
        z = L * (1 - s) * 2.0  # s = 1 - z/40
        ell = L - z
        for p in (-0.1, 0.0, 0.1):
            k3 = kappa3(st["K"], resultants(1.0, p, ell))
            assert k3 * st["GJ"] == pytest.approx(p - st["c_sc"], rel=1e-9, abs=1e-12)
        assert st["c_sc"] == pytest.approx(s * sec["c_sc0"], rel=1e-12) and st["GJ"] == pytest.approx(s**4 * sec["GJ0"], rel=1e-12)


def test_corrected_table_is_the_m4_law_force_and_moment():
    sec = C5.section_theory()
    sp = -1.0 / C5.TAPER_LEN
    for s in (1.0, 0.8, 0.6):
        st = C.box_station(s)
        z = 40.0 * (1.0 - s)
        ell = L - z
        dK = C.tilt_correction(st["K"], x_slope=0.0, y_slope=sec["c_sc0"] * sp)  # y_sc' = c_sc0 s'
        Kc = st["K"] + dK
        for p in (-0.1, 0.0, 0.1):
            k3 = kappa3(Kc, resultants(1.0, p, ell))
            want = (p - st["c_sc"] * (1.0 + ell * sp / s)) / st["GJ"]
            assert k3 == pytest.approx(want, rel=2e-3, abs=1e-14)
            assert k3 != pytest.approx((p - st["c_sc"]) / st["GJ"], rel=1e-2)  # it is NOT the prismatic value
        k3m = kappa3(Kc, resultants(0.0, 0.0, ell, moment_h=1.0e3))
        assert k3m == pytest.approx(-(sp / s) * st["c_sc"] * 1.0e3 / st["GJ"], rel=2e-3)
        assert kappa3(st["K"], resultants(0.0, 0.0, ell, moment_h=1.0e3)) == pytest.approx(0.0, abs=1e-18)


def test_correction_is_the_projection_on_the_tilted_axis_both_directions():
    K = np.diag([8e8, 6e8, 5e9, 3e8, 2e8, 1.3e8])
    for xs, ys in ((0.004, 0.0), (0.0, -0.003), (0.002, 0.005), (-0.006, 0.001)):
        Kc = K + C.tilt_correction(K, xs, ys)
        for M1, M2 in ((1e4, 0.0), (0.0, 1e4), (7e3, -5e3)):
            R = np.array([0, 0, 0, M1, M2, 0.0])
            assert kappa3(Kc, R) == pytest.approx((M1 * xs + M2 * ys) / K[5, 5], rel=1e-3, abs=1e-15)
    assert np.allclose(C.tilt_correction(K, 0.0, 0.0), 0.0)
    Kc = K + C.tilt_correction(K, 0.002, 0.005)
    assert np.allclose(Kc, Kc.T) and np.all(np.linalg.eigvalsh(Kc) > 0)


def test_correction_uses_the_bending_block_with_coupling():
    K = np.diag([8e8, 6e8, 5e9, 3e8, 2e8, 1.3e8])
    K[3, 4] = K[4, 3] = 4e7
    dK = C.tilt_correction(K, 0.003, 0.002)
    assert dK[5, 3] == pytest.approx(-(K[3, 3] * 0.003 + K[3, 4] * 0.002), rel=1e-14)
    assert dK[5, 4] == pytest.approx(-(K[4, 3] * 0.003 + K[4, 4] * 0.002), rel=1e-14)
    assert dK[3, 5] == dK[5, 3] and dK[4, 5] == dK[5, 4]
    assert np.count_nonzero(dK) == 4


def test_reference_shift_is_symmetric_zeroes_k16_at_the_shear_centre_and_round_trips():
    st = C.box_station(1.0)
    xs, ys = C.locus_from_K(st["K"])
    assert (xs, ys) == pytest.approx((0.0, st["c_sc"]), abs=1e-9)
    K2, M2 = C.shift_reference(st["K"], st["M"], xs, ys)
    assert np.allclose(K2, K2.T, rtol=1e-12)
    assert abs(K2[0, 5]) <= 1e-9 * abs(st["K"][0, 5]) and abs(K2[1, 5]) <= 1e-9 * abs(st["K"][0, 5])
    assert K2[5, 5] == pytest.approx(st["GJ"], rel=1e-9)  # the torsional stiffness about the shear centre
    K3, M3 = C.shift_reference(K2, M2, -xs, -ys)
    np.testing.assert_allclose(K3, st["K"], rtol=1e-9, atol=1e-3)
    assert np.all(np.linalg.eigvalsh(M2) > 0)


def test_locus_slope_estimators():
    z = np.linspace(0.0, 20.0, 26)
    v = 0.01 * z - 0.1
    for m in ("central", "local_linear", "spline"):
        d = C.locus_slope(z, v, m)
        np.testing.assert_allclose(d, 0.01, atol=1e-9)
    rng = np.random.default_rng(3)
    noisy = v + rng.normal(0, 2e-3, len(z))
    raw, loc = C.locus_slope(z, noisy, "central"), C.locus_slope(z, noisy, "local_linear", half_window=0.15 * 20.0)
    assert np.std(loc - 0.01) < 0.5 * np.std(raw - 0.01)
    with pytest.raises(ValueError):
        C.locus_slope(z, v, "nonsense")


def test_helical_term():
    xs, ys, xs_p, ys_p, phi_p = 0.036, -0.106, 1e-4, -2e-3, 0.0019
    xe, ye = C.helical_slopes(xs, ys, xs_p, ys_p, phi_p)
    assert xe == pytest.approx(xs_p - phi_p * ys, rel=1e-14) and ye == pytest.approx(ys_p + phi_p * xs, rel=1e-14)
    assert C.helical_slopes(xs, ys, xs_p, ys_p, 0.0) == (xs_p, ys_p)


def test_deck_helpers_roundtrip():
    import l5tw_t14_core as K14

    sts = [C.box_station(1.0 - 0.5 * e) for e in np.linspace(0, 1, 51)]
    eta = np.linspace(0.0, 1.0, 51)
    head = [" ------- BEAMDYN V1.00.* INDIVIDUAL BLADE INPUT FILE --------------------------", "x", " ---------------------- DISTRIBUTED PROPERTIES---------------------------------"]
    text = C.blade_text(head, eta, [s["K"] for s in sts], [s["M"] for s in sts])
    _h, e2, K2, M2 = K14.parse_blade(text)
    assert len(e2) == 51 and np.allclose(K2[7], sts[7]["K"], rtol=1e-12) and np.allclose(M2[7], sts[7]["M"], rtol=1e-12)
    prim = "\n".join(["a", "b", "         4   kp_total        - Total number of key points (-)", "     1      4                 - Member number; Number of key points in this member",
                      "\t\t kp_xr \t\t\t kp_yr \t\t\t kp_zr \t\t\t initial_twist", "\t\t  (m)  ", *[" 9 9 9 9"] * 4, "tail"]) + "\n"
    kp = np.array([[0.0, 0.1 * i, 2.0 * i, 0.0] for i in range(4)])
    out = C.set_keypoints(prim, kp)
    rows = [ln.split() for ln in out.splitlines()[6:10]]
    assert np.allclose(np.array(rows, float), kp) and out.splitlines()[-1] == "tail"
    with pytest.raises(ValueError):
        C.set_keypoints(prim, kp[:3])


def test_equalised_twist_read_is_exact_for_rigid_motion_and_removes_the_node_count_bias():
    # wall A has 4 nodes through the plane, wall B 2: a rigid motion is recovered exactly; when the two walls rotate by 2 w and w the plain fit leans toward the over-represented wall,
    # the equalised one gives each wall one vote (hand value 1.536 w; the plain fit gives 1.558 w)
    XA = np.array([[-0.5, -0.3], [-0.5, -0.1], [-0.5, 0.1], [-0.5, 0.3]])
    XB = np.array([[0.5, -0.1], [0.5, 0.1]])
    X = np.column_stack([np.vstack([XA, XB]), np.zeros(6)])
    keys = np.array([0, 0, 0, 0, 1, 1])
    w = 1e-3
    U = np.column_stack([-w * X[:, 1], w * X[:, 0], np.zeros(6)])
    assert C.equalised_twist(X, U, keys) == pytest.approx(w, rel=1e-12)
    rot = np.where(keys == 0, 2.0 * w, w)
    U2 = np.column_stack([-rot * X[:, 1], rot * X[:, 0], np.zeros(6)])
    plain, eq = C5.planar_twist(X, U2), C.equalised_twist(X, U2, keys)
    assert eq == pytest.approx(1.536 * w, rel=0.01)  # by hand: weights 1/4 and 1/2 with the radii of the two walls
    assert abs(eq - 1.5 * w) < abs(plain - 1.5 * w)
