"""L5 T106 B (``tools/l5tw_t106_blade.py``): the blade-table builder.  Written BEFORE the module existed (RED first).

* ``B1`` is the identity (the table is returned byte for byte through the same formatter); every other variant changes only the two bend-twist pairs of every station (K[5,3], K[5,4] and
  their transposes), adds a symmetric correction and keeps K positive definite, and the entries equal ``-(K33 x' + K34 y')`` / ``-(K43 x' + K44 y')`` with the variant's slopes;
* the slope variants on a synthetic locus (linear -> its slope; noisy -> smoothed); the locus of the real 0R table agrees with the stage-1 arithmetic of T106 (``arith.json``).
"""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t14_core as K14  # noqa: E402
import l5tw_t106_blade as BL  # noqa: E402

REPO = TOOLS.parent
TABLE = REPO / "logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat"
pytestmark = pytest.mark.skipif(not TABLE.exists(), reason="0R table not available")


def test_b1_is_the_identity():
    text = TABLE.read_text()
    out = BL.variant_table(text, "B1")
    _h, e0, K0, M0 = K14.parse_blade(text)
    _h, e1, K1, M1 = K14.parse_blade(out)
    np.testing.assert_array_equal(K0, K1)
    np.testing.assert_array_equal(M0, M1)
    np.testing.assert_array_equal(e0, e1)


@pytest.mark.parametrize("variant", ["B2a", "B2b", "B2c", "B2h", "B3", "Btau"])
def test_variants_change_only_the_bend_twist_pairs(variant):
    text = TABLE.read_text()
    _h, _e, K0, M0 = K14.parse_blade(text)
    _h, _e, K1, M1 = K14.parse_blade(BL.variant_table(text, variant))
    np.testing.assert_array_equal(M0, M1)
    d = K1 - K0
    mask = np.zeros((6, 6), bool)
    mask[5, 3] = mask[3, 5] = mask[5, 4] = mask[4, 5] = True
    assert np.all(d[:, ~mask] == 0.0)
    assert np.any(d[:, mask] != 0.0)
    assert np.array_equal(d, d.transpose(0, 2, 1))  # the correction is symmetric (the table itself carries the small asymmetry of SONATA's builds, T92)
    for k in range(len(K1)):
        assert np.all(np.linalg.eigvalsh(0.5 * (K1[k] + K1[k].T)) > 0)


def test_entries_follow_the_slopes_of_the_variant():
    text = TABLE.read_text()
    _h, eta, K0, _M = K14.parse_blade(text)
    xs, ys, xs_p, ys_p = BL.locus_slopes(K0, eta, "B2b")
    _h, _e, K1, _M = K14.parse_blade(BL.variant_table(text, "B2b"))
    for k in (3, 10, 20):
        assert K1[k][5, 3] - K0[k][5, 3] == pytest.approx(-(K0[k][3, 3] * xs_p[k] + K0[k][3, 4] * ys_p[k]), rel=1e-12)
        assert K1[k][5, 4] - K0[k][5, 4] == pytest.approx(-(K0[k][4, 3] * xs_p[k] + K0[k][4, 4] * ys_p[k]), rel=1e-12)


def test_locus_of_the_table_matches_the_stage1_arithmetic():
    p = REPO / "logs/l5_twoway/t106/arith.json"
    if not p.exists():
        pytest.skip("arith.json not available")
    a = json.loads(p.read_text())
    _h, eta, K0, _M = K14.parse_blade(TABLE.read_text())
    for name, key in (("B2a", "B2a_central"), ("B2b", "B2b_local_linear"), ("B2c", "B2c_spline"), ("B2h", "B2h_helical"), ("B3", "B3_T99_locus"), ("Btau", "Btau_T105_networks")):
        _xs, _ys, xs_p, ys_p = BL.locus_slopes(K0, eta, name)
        want = a["B_predictions_deg_aero_only"][key]["slopes_stations"]
        np.testing.assert_allclose(xs_p, want["x"], rtol=1e-9, atol=1e-12, err_msg=name)
        np.testing.assert_allclose(ys_p, want["y"], rtol=1e-9, atol=1e-12, err_msg=name)


def test_unknown_variant_rejected():
    with pytest.raises(ValueError):
        BL.variant_table(TABLE.read_text(), "B9")
