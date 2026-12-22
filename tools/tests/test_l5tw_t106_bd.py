"""L5 T106 A (``tools/l5tw_t106_bd.py``): the canonical-box BeamDyn runs.  Written BEFORE the module existed (RED first).

* tables: 51 stations, every K symmetric positive definite for A1 / A2 / A3 (twin and tapered); A2 differs from A1 only in the two bend-twist pairs; A3's shear-centre offsets vanish and its
  key points lie on the locus; loads rows in BeamDyn axes (the signs of README section 2);
* a BeamDyn smoke (skipped without the deck / binary): the untapered twin, A1, scale 0.1: the zero-twist position -0.1800 m within 0.01 m and the slope of the rotation increment
  against the force position within 5 % of Bredt (this fixes the load-row convention before any variant is read).
"""

import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t105_core as C5  # noqa: E402
import l5tw_t106_bd as B  # noqa: E402


@pytest.mark.parametrize("tapered", [False, True])
@pytest.mark.parametrize("variant", B.VARIANTS)
def test_tables_are_symmetric_positive_definite(variant, tapered):
    eta, Ks, Ms, kp = B.canon_tables(variant, tapered)
    assert len(eta) == 51 and kp.shape == (50, 4)
    for K in Ks:
        assert np.allclose(K, K.T, rtol=1e-12) and np.all(np.linalg.eigvalsh(K) > 0)
    for M in Ms:
        assert np.all(np.linalg.eigvalsh(M) > 0)


def test_variants_differ_only_where_stated():
    _e, K1, M1, kp1 = B.canon_tables("A1", True)
    _e, K2, M2, kp2 = B.canon_tables("A2", True)
    _e, K3, M3, kp3 = B.canon_tables("A3", True)
    d = K2[20] - K1[20]
    assert np.count_nonzero(d) == 2 and d[5, 4] == d[4, 5] and d[5, 4] < 0  # y_sc' = c_sc0 s' = +0.0045 > 0: the entry is negative
    assert d[5, 4] == pytest.approx(-K1[20][4, 4] * C5.section_theory()["c_sc0"] * C5.dscale(True), rel=1e-12)
    np.testing.assert_array_equal(kp1, kp2)
    np.testing.assert_allclose(kp3[:, 1], C5.section_theory()["c_sc0"] * (C5.scale(kp3[:, 2]) - 1.0), rtol=1e-12, atol=1e-15)  # the locus translated so that kp_yr(root) = 0 (BeamDyn input rule)
    assert kp3[0, 1] == 0.0
    assert abs(K3[20][0, 5]) < 1e-6 * abs(K1[20][0, 5]) and abs(K3[20][1, 5]) < 1e-6 * abs(K1[20][0, 5])
    twin = B.canon_tables("A2", False)[1]
    assert np.count_nonzero(twin[20] - B.canon_tables("A1", False)[1][20]) == 0  # the twin has a zero-slope locus: the correction is exactly zero


def test_load_rows_signs():
    r = B.load_rows("F", 0.1, 0.0, 1.0e4, 1.0e4, 0.1)
    assert r[0] == pytest.approx([1.0, -1.0e3, 0.0, 0.0, 0.0, 0.0, 0.1 * 1.0e3])  # F_x = -F_h, M_z = p F_h
    r = B.load_rows("F", 0.1, -0.09, 1.0e4, 1.0e4, 1.0)
    assert r[0, 6] == pytest.approx((0.1 + 0.09) * 1.0e4)
    r = B.load_rows("M", 0.0, 0.0, 1.0e4, 1.0e4, 1.0)
    assert r[0] == pytest.approx([1.0, 0, 0, 0, 0, -1.0e4, 0])


@pytest.mark.skipif(not os.environ.get("IEA15_DECK_DIR"), reason="IEA15_DECK_DIR not set")
def test_beamdyn_smoke_twin_a1(tmp_path):
    import l5_oneway_bd_parity as bp

    if not shutil.which(bp.BEAMDYN) and not Path(bp.BEAMDYN).exists():
        pytest.skip("beamdyn_driver not available")
    doc = B.run_canon("A1", False, [0.1], tmp_path)
    t_tan = B.window_table(doc, read="cases_tan")
    t_z = B.window_table(doc)
    for k in "abc":
        assert t_tan[k]["p0"] == pytest.approx(t_z[k]["p0"], abs=2e-4)  # a straight z axis: the tangent twist is the z rotation
    t = B.window_table(doc)
    sec = C5.section_theory()
    for k in "abc":
        assert t[k]["p0"] == pytest.approx(sec["c_sc0"], abs=0.01)
        assert t[k]["slope"] == pytest.approx(3.0 / sec["GJ0"], rel=0.05)
