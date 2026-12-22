"""L5 T105 (README section 3, M1): ``tools/l5tw_t105_shell.py``.  Written BEFORE the module existed (RED first).

* geometry: the mesh holds exactly the material of the box (sum of strip areas x thickness against ``L sum(wall length x t)`` for the twin and ``sum(...) int s^2 dz`` for the taper),
  rows graded as ``core.graded_rows``, tip ring at z = L, root ring at z = 0, node counts of the level;
* physics (level A, twin): a tip torque twists a window by ``Dz / GJ0`` within 8 % (Bredt), a force swept in x has its zero-twist position within 15 % of the closed-form shear centre;
  the pure moment does not twist the untapered beam (|dphiM| <= 1 % of the force-case slope x 0.1 m).
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t105_core as C  # noqa: E402
import l5tw_t105_shell as S  # noqa: E402


@pytest.fixture(scope="module")
def twin_a():
    return S.build("A", tapered=False)


@pytest.fixture(scope="module")
def taper_a():
    return S.build("A", tapered=True)


def test_counts_and_rows(taper_a):
    n_c, n_h = C.LEVELS["A"]["shell"]
    n_ring = 2 * (n_c + n_h)
    assert len(taper_a["rings"]) == C.LEVELS["A"]["n_z"] + 1
    assert all(len(r) == n_ring for r in taper_a["rings"])
    X, rings = taper_a["X"], taper_a["rings"]
    z = np.array([X[r, 2].mean() for r in rings])
    np.testing.assert_allclose(z, C.graded_rows(C.LEVELS["A"]["n_z"]), atol=1e-12)
    # the ring at z is the root rectangle scaled by s(z)
    r = rings[30]
    s = C.scale(z[30])
    assert np.abs(X[r, 0]).max() == pytest.approx(0.5 * C.B_MID * s, rel=1e-12)
    assert np.abs(X[r, 1]).max() == pytest.approx(0.5 * C.A_MID * s, rel=1e-12)


@pytest.mark.parametrize("tapered", [False, True])
def test_material_volume(tapered, twin_a, taper_a):
    m = taper_a if tapered else twin_a
    per_len = 2 * C.B_MID * C.T_FL + C.A_MID * (C.T_LE + C.T_TE)
    ref = per_len * (np.trapezoid(C.scale(np.linspace(0, C.LENGTH, 20001), tapered) ** 2, np.linspace(0, C.LENGTH, 20001)))
    assert m["volume"] == pytest.approx(ref, rel=0.01)


def test_twin_torsion_and_shear_centre(twin_a):
    res = S.solve(twin_a, force=C.FORCE, moment=C.MOMENT)
    z, w = res["z"], res["w"]
    lo, hi = C.WINDOWS["b"][0] * C.LENGTH, C.WINDOWS["b"][1] * C.LENGTH
    d = [C.window_rotation(z, w[f"F{p:+.2f}"], lo, hi) for p in C.P_POS]
    f = C.fit_p0(C.P_POS, d)
    sec = C.section_theory()
    assert f["p0"] == pytest.approx(sec["c_sc0"], rel=0.15)
    assert f["slope"] == pytest.approx((hi - lo) / sec["GJ0"] * C.FORCE, rel=0.08)
    dM = C.window_rotation(z, w["M"], lo, hi) / C.MOMENT
    assert abs(dM) <= 1e-3 * (hi - lo) / sec["GJ0"]  # a pure moment twists the untapered beam by < 0.1 % of what a torque of the same size does
