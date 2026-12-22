"""L5 T102 (logs/l5_twoway/t102/README.md section 2 and 3): the pure functions of ``tools/l5tw_t102_arith.py``.

Written BEFORE the module existed (RED first).  References are closed forms, never the module's own output:

* ``tension_profile``: N(z) = omega^2 int_z^L mu (hub + s) cos^2(cone) ds (constant mu: a polynomial);
* ``slope_per_force``: theta / F = int_0^{z_s} (z_L - s) c ds (constant compliance c: c (z_L z_s - z_s^2 / 2));
* ``preload_shift`` = rho_N (c_EC - c_sc) with rho_N = N theta / F (README mechanism M_N);
* ``taper_kappa``: four equal flange areas at (+-w, +-H/2), shear centre at c = d, the walls inclined by the relative thickness taper h'/h and no chord taper:
  the transverse component of the bending stress resultant gives kappa = -(h'/h) d (derived in the test by hand: only the (c - c_sc) h_i^2 sum survives);
* ``relabel_chain``: the T100 chain re-expressed against the 0R TABLE offset: the identities (table -> prism, BeamDyn's own shift) and the unchanged total.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t102_arith as A  # noqa: E402


def test_tension_profile_constant_mass_closed_form():
    z = np.linspace(0.0, 10.0, 2001)
    mu, om, hub = 100.0, 0.8, 4.0
    n = A.tension_profile(z, np.full_like(z, mu), om, hub, cone_deg=0.0)
    ref = om**2 * mu * (hub * (10.0 - z) + (100.0 - z**2) / 2.0)
    assert n[-1] == pytest.approx(0.0, abs=1e-9)
    np.testing.assert_allclose(n, ref, rtol=1e-6, atol=1e-6)


def test_tension_profile_cone_factor():
    z = np.linspace(0.0, 10.0, 501)
    m = np.full_like(z, 50.0)
    n0 = A.tension_profile(z, m, 0.8, 4.0, cone_deg=0.0)
    n4 = A.tension_profile(z, m, 0.8, 4.0, cone_deg=4.0)
    np.testing.assert_allclose(n4, n0 * np.cos(np.radians(4.0)) ** 2, rtol=1e-12)


def test_slope_per_force_constant_compliance():
    z = np.linspace(0.0, 60.0, 3001)
    c = np.full_like(z, 2.0e-9)
    got = A.slope_per_force(z, c, z_s=40.0, z_load=100.0)
    assert got == pytest.approx(2.0e-9 * (100.0 * 40.0 - 40.0**2 / 2.0), rel=1e-6)


def test_slope_per_force_linear_in_load_station():
    z = np.linspace(0.0, 60.0, 601)
    c = 1.0e-9 * (1.0 + 0.01 * z)
    a, b = A.slope_per_force(z, c, 40.0, 78.0), A.slope_per_force(z, c, 40.0, 100.0)
    a2 = A.slope_per_force(z, c, 40.0, 89.0)
    assert a2 == pytest.approx(0.5 * (a + b), rel=1e-12)


def test_preload_shift_is_rho_times_distance():
    assert A.preload_shift(5.0e5, 4.0e-7, c_ec=0.17, c_sc=-0.11) == pytest.approx(5.0e5 * 4.0e-7 * 0.28, rel=1e-14)
    assert A.preload_shift(0.0, 4.0e-7, 0.17, -0.11) == 0.0
    assert A.preload_shift(5.0e5, 4.0e-7, 0.17, 0.17) == 0.0  # the elastic centre on the shear centre: nothing to move


def test_taper_kappa_four_flange_closed_form():
    w, H, d, hrel = 0.5, 0.6, -0.1, -0.01  # c_sc = d, h'/h = hrel, no chord taper
    pos = np.array([[w, H / 2], [-w, H / 2], [w, -H / 2], [-w, -H / 2]])
    ea = np.full(4, 1.0e8)
    dpos = np.column_stack([np.zeros(4), hrel * pos[:, 1]])
    got = A.taper_kappa(pos, ea, dpos, c_sc=d, h_sc=0.0)
    assert got == pytest.approx(-hrel * d, rel=1e-12)  # = -(h'/h) d = -0.001: p0 moves toward +c (TE) with the lever
    # a section scaled in the chord only (c' / c = -0.01) and a centred shear centre: nothing survives
    dpos_c = np.column_stack([hrel * pos[:, 0], np.zeros(4)])
    assert A.taper_kappa(pos, ea, dpos_c, c_sc=0.0, h_sc=0.0) == pytest.approx(0.0, abs=1e-15)


def test_taper_kappa_sign_flips_with_the_taper_and_vanishes_without():
    pos = np.array([[0.5, 0.3], [-0.5, 0.3], [0.5, -0.3], [-0.5, -0.3]])
    ea = np.full(4, 1.0)
    base = A.taper_kappa(pos, ea, np.column_stack([np.zeros(4), -0.01 * pos[:, 1]]), c_sc=-0.1, h_sc=0.0)
    flip = A.taper_kappa(pos, ea, np.column_stack([np.zeros(4), 0.01 * pos[:, 1]]), c_sc=-0.1, h_sc=0.0)
    assert flip == pytest.approx(-base, rel=1e-12)
    assert A.taper_kappa(pos, ea, np.zeros((4, 2)), c_sc=-0.1, h_sc=0.0) == 0.0


def test_relabel_chain_identities():
    chain = {"BD0R_e": -0.0849, "prism_section_c": -0.1146, "blade_K_e0_lever0": -0.0826, "blade_K_e_zL100": -0.0483, "blade_Keff_e_zL100": -0.0054}
    r = A.relabel_chain(chain, c_table=-0.1107, deg_per_m=3.64)
    assert r["table_minus_prism_m"] == pytest.approx(-0.1107 - -0.1146, rel=1e-12)
    assert r["bd_own_shift_m"] == pytest.approx(-0.0849 - -0.1107, rel=1e-12)
    assert r["bd_own_shift_deg"] == pytest.approx(3.64 * (-0.0849 + 0.1107), rel=1e-12)
    # the total is the same number whatever the reference of the split: shell K_eff at z_L = 100 minus BeamDyn's loaded value
    assert r["total_m"] == pytest.approx(-0.0054 - -0.0849, rel=1e-12)
    # shell steps against the table: lever 0, bending, preload; they add up to (K_eff e at 100) - table
    assert r["shell_lever0_vs_table_m"] + r["shell_bending_m"] + r["shell_preload_m"] == pytest.approx(-0.0054 - -0.1107, rel=1e-12)
    assert r["shell_total_vs_table_m"] - r["bd_own_shift_m"] == pytest.approx(r["total_m"], rel=1e-12)
