"""L5 T99 (logs/l5_twoway/t99/README.md section 4): the closed-form references of the verification cases, tested WITHOUT any solver.

Written BEFORE ``tools/l5tw_t99_verify.py`` existed (RED first).  The references are the ones the pre-set names: Saint-Venant rectangle (series), annulus, Cowper's shear coefficients (limits checked
against the values every textbook quotes: the solid circle 6 (1 + nu) / (7 + 6 nu) and the thin ring 2 (1 + nu) / (4 + 3 nu)), the single-cell box with unequal walls (the formula of
``test_l5tw_t97_shear_centre.py::ref_box_single``, pinned here against T97's own function) and the exact second moments of rectangle sets.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(TOOLS / "tests"))
import l5tw_t99_verify as VF  # noqa: E402

E, NU = 210e9, 0.3
G = E / (2 * (1 + NU))


def test_rectangle_torsion_constant_series_matches_the_square_value():
    r = VF.rect_refs(0.1, 0.1, E, NU)
    assert r["J"] == pytest.approx(0.1406 * 0.1**4, rel=1e-3)  # Saint-Venant square, J = 0.1406 a^4
    thin = VF.rect_refs(1.0, 0.01, E, NU)
    assert thin["J"] == pytest.approx(1.0 * 0.01**3 / 3.0, rel=0.02)  # long thin strip: J -> a b^3 / 3 (1 - 0.63 b / a)


def test_rectangle_refs_exact_forms():
    r = VF.rect_refs(0.30, 0.12, E, NU)
    assert r["EA"] == pytest.approx(E * 0.30 * 0.12)
    assert r["EI_edge"] == pytest.approx(E * 0.12 * 0.30**3 / 12)  # lever along c (the 0.30 m side)
    assert r["EI_flap"] == pytest.approx(E * 0.30 * 0.12**3 / 12)
    assert r["GJ"] == pytest.approx(G * r["J"])


def test_annulus_refs_and_cowper_limits():
    t = VF.tube_refs(0.5, 0.01, E, NU)
    ro, ri = 0.505, 0.495
    assert t["EA"] == pytest.approx(E * np.pi * (ro**2 - ri**2))
    assert t["EI"] == pytest.approx(E * np.pi * (ro**4 - ri**4) / 4)
    assert t["GJ"] == pytest.approx(G * np.pi * (ro**4 - ri**4) / 2)
    assert t["GJ"] == pytest.approx(G * 2 * np.pi * 0.5**3 * 0.01, rel=1e-3)  # thin wall: J = 2 pi r^3 t
    assert VF.cowper_tube(0.0, NU) == pytest.approx(6 * (1 + NU) / (7 + 6 * NU))
    assert VF.cowper_tube(1.0, NU) == pytest.approx(2 * (1 + NU) / (4 + 3 * NU))
    assert VF.cowper_rect(NU) == pytest.approx(10 * (1 + NU) / (12 + 11 * NU))


def test_single_cell_box_formula_is_t97s():
    import test_l5tw_t97_shear_centre as T97

    for b, a, tl, tr, tf in ((1.0, 0.5, 0.012, 0.004, 0.008), (2.0, 1.0, 0.008, 0.002, 0.004), (0.7, 0.3, 0.005, 0.005, 0.002)):
        assert VF.ref_box_single(b, a, tl, tr, tf) == pytest.approx(T97.ref_box_single(b, a, tl, tr, tf), rel=1e-12, abs=1e-15)
    # symmetric walls: the shear centre is the centre
    assert VF.ref_box_single(1.0, 0.5, 0.01, 0.01, 0.01) == pytest.approx(0.0, abs=1e-12)


def test_box_reference_in_the_outer_frame_and_both_orientations():
    ref = VF.box_refs(1.0, 0.5, left=0.012, right=0.004, top=0.008, bottom=0.008, center=(0.3, 0.1))
    # from the outer-box centre: (tl - tr) / 4 + the mid-line closed form (T97's adapter correction), h_sc = 0 by symmetry
    c_rel = (0.012 - 0.004) / 4 + VF.ref_box_single(1.0 - 0.008, 0.5 - 0.008, 0.012, 0.004, 0.008)
    assert ref["c_sc"] == pytest.approx(0.3 + c_rel, abs=1e-12)
    assert ref["h_sc"] == pytest.approx(0.1, abs=1e-12)
    # exact rectangle-set moments: area and centroid of the wall ring
    A = 1.0 * 0.5 - (1.0 - 0.016) * (0.5 - 0.016)
    assert ref["A"] == pytest.approx(A)
    a_in = (1.0 - 0.012 - 0.004) * (0.5 - 0.016)
    assert ref["ec_c"] == pytest.approx(0.3 - a_in * (0.012 - 0.004) / 2.0 / A, abs=1e-12)  # the ring minus the off-centre interior rectangle
    assert ref["ec_h"] == pytest.approx(0.1, abs=1e-12)
    rot = VF.rotate_point(np.array([ref["c_sc"], ref["h_sc"]]), 90.0)
    assert rot == pytest.approx([-ref["h_sc"], ref["c_sc"]])


def test_rect_set_moments_against_a_single_rectangle():
    m = VF.rect_set_moments([(-0.15, -0.06, 0.15, 0.06, 1.0)])
    assert m["A"] == pytest.approx(0.036) and m["c"] == pytest.approx(0.0) and m["h"] == pytest.approx(0.0)
    assert m["I_cc"] == pytest.approx(0.12 * 0.30**3 / 12) and m["I_hh"] == pytest.approx(0.30 * 0.12**3 / 12)
    # a hole (negative weight) off-centre moves the centroid away from it
    m2 = VF.rect_set_moments([(-0.5, -0.5, 0.5, 0.5, 1.0), (0.1, -0.1, 0.3, 0.1, -1.0)])
    assert m2["c"] < 0.0 and m2["A"] == pytest.approx(1.0 - 0.04)
