"""S28 (odd/tasks/l3-v2-closure.md, T48a): the S-1 deck reference is the stiffness of the load case the shell applies.

Fast, no FE.  The shell extraction applies (a) a pure end torque for GJ, (b) a tip force whose section resultant is a
pure bending moment about one axis (shear and torque ride in the decoupled {1,2,6} block of this deck) for EI, and
reads (c) the direct CLT section integral for EA, i.e. the stiffness for a uniform axial strain with zero curvature.
The deck-side counterparts, from the FULL 6x6 K at the station:

    GJ_ref      = 1 / (K^-1)[5,5]   all resultants but the torque zero (K66 - c^T Ks^-1 c with shear free)
    EI_ref(b)   = 1 / (K^-1)[b,b]   all resultants but the moment about axis b zero
    EA_strain   = K[2,2]            uniform axial strain, curvatures zero (what the CLT sum computes)

The closed forms below are derived by hand, independent of ``load_case_stiffness``.
"""

import sys

import numpy as np
import pytest

from tests.support.paths import REPO_ROOT

sys.path.insert(0, str(REPO_ROOT / "tools"))

from beam_reference import (  # noqa: E402
    load_beamdyn_blade,
    load_beamdyn_load_case,
    load_case_stiffness,
    rotate_section_frame,
)

DECK = REPO_ROOT / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"


def _synthetic():
    """6x6 with shear-torsion coupling (c1, c2), axial-bending coupling k and a bending cross term."""
    a, b, c1, c2, gj = 4.0e9, 5.0e9, 3.0e9, -2.0e9, 9.0e10
    ea, k4, k5, eie, eif, k45 = 4.0e10, 1.0e9, -5.0e8, 1.5e11, 1.0e11, -8.0e9
    K = np.zeros((6, 6))
    K[0, 0], K[1, 1], K[0, 5], K[5, 0], K[1, 5], K[5, 1], K[5, 5] = a, b, c1, c1, c2, c2, gj
    K[2, 2], K[2, 3], K[3, 2], K[2, 4], K[4, 2] = ea, k4, k4, k5, k5
    K[3, 3], K[4, 4], K[3, 4], K[4, 3] = eie, eif, k45, k45
    return K, {"a": a, "b": b, "c1": c1, "c2": c2, "gj": gj, "ea": ea, "k4": k4, "k5": k5, "eie": eie,
               "eif": eif, "k45": k45}


def test_gj_is_the_shear_free_torsion_stiffness_closed_form():
    """Pure torque, shear free: GJ = K66 - c1^2/a - c2^2/b (Ks diagonal), NOT the raw K66."""
    K, p = _synthetic()
    expected = p["gj"] - p["c1"] ** 2 / p["a"] - p["c2"] ** 2 / p["b"]
    assert load_case_stiffness(K, 5) == pytest.approx(expected, rel=1e-12)
    assert abs(expected / K[5, 5] - 1) > 1e-3  # the coupling is large enough that the load case matters
    # definition check: solve K eps = e6 (torque 1, every other resultant zero), twist rate = 1/GJ
    eps = np.linalg.solve(K, np.eye(6)[5])
    assert 1.0 / eps[5] == pytest.approx(expected, rel=1e-12)


def test_bending_load_case_closed_form_with_axial_and_cross_coupling():
    """Moment about axis 1 only (N = 0, shear = 0, other moment = 0): curvature_1 = (K^-1)[3,3] M, closed form from the
    3x3 block [[EA, k4, k5], [k4, EIe, k45], [k5, k45, EIf]] inverted by cofactors (unit-vector response)."""
    K, p = _synthetic()
    B = np.array([[p["ea"], p["k4"], p["k5"]], [p["k4"], p["eie"], p["k45"]], [p["k5"], p["k45"], p["eif"]]])
    cof_edge = (p["ea"] * p["eif"] - p["k5"] ** 2)  # minor of (row 1, col 1) of B
    cof_flap = (p["ea"] * p["eie"] - p["k4"] ** 2)
    det = np.linalg.det(B)
    assert load_case_stiffness(K, 3) == pytest.approx(det / cof_edge, rel=1e-10)
    assert load_case_stiffness(K, 4) == pytest.approx(det / cof_flap, rel=1e-10)
    # a force-driven axial reading is below the strain-driven K33 by the bending coupling
    assert load_case_stiffness(K, 2) < K[2, 2]


def test_frame_rotation_reproduces_principal_bending_of_a_decoupled_section():
    """Section with principal EI (e1 on axis 1, e2 on axis 2) read in a frame rotated by phi:
    1/(K'^-1)[3,3] = 1/(cos^2 phi / e1 + sin^2 phi / e2)  (compliance transforms as a tensor)."""
    e1, e2, phi = 8.0e10, 3.0e10, np.deg2rad(11.0)
    K = np.diag([1e9, 1e9, 5e10, e1, e2, 4e10])
    got = load_case_stiffness(K, 3, frame_angle=phi)
    assert got == pytest.approx(1.0 / (np.cos(phi) ** 2 / e1 + np.sin(phi) ** 2 / e2), rel=1e-12)
    np.testing.assert_allclose(rotate_section_frame(K, 0.0), K, rtol=0, atol=0)
    # the default (no angle) is the deck frame itself
    assert load_case_stiffness(K, 3) == pytest.approx(e1, rel=1e-12)


def test_real_deck_station_pins_the_load_case_values():
    """One real deck station (eta 0.15, z 17.55 m): raw K66/K44/K55/K33 against the load-case stiffnesses."""
    lc = load_beamdyn_load_case(DECK)
    i = int(np.argmin(np.abs(lc.z - 17.55)))
    assert lc.z[i] == pytest.approx(17.55, abs=1e-6)
    # raw deck diagonals (what S-1 compared with until T48a)
    assert lc.k66[i] == pytest.approx(8.0766405589e9, rel=1e-9)
    assert lc.k44[i] == pytest.approx(5.4125167812e10, rel=1e-9)
    assert lc.k55[i] == pytest.approx(2.7988353519e10, rel=1e-9)
    # load-case stiffnesses of the full 6x6 (hand-derived: shear-free torsion; bending with N = 0 and the cross term)
    assert lc.gj_torque[i] == pytest.approx(8.0599165900e9, rel=1e-9)
    assert lc.ei_edge_moment[i] == pytest.approx(4.8277765831e10, rel=1e-9)
    assert lc.ei_flap_moment[i] == pytest.approx(2.7531460549e10, rel=1e-9)
    assert lc.ea_strain[i] == lc.k33[i]
    assert lc.ea_force[i] == pytest.approx(2.0532511263e10, rel=1e-9)
    # independent evaluation of the same torque case from the station matrix itself (Schur complement of the shear)
    bd_k = np.asarray(lc.k6[i])
    c, ks = bd_k[0:2, 5], bd_k[0:2, 0:2]
    assert lc.gj_torque[i] == pytest.approx(bd_k[5, 5] - c @ np.linalg.solve(ks, c), rel=1e-9)


def test_existing_blade_loader_is_unchanged():
    """PRESERVE: ``load_beamdyn_blade`` keeps its raw-diagonal and principal-eigenvalue fields at the same station."""
    bd = load_beamdyn_blade(DECK)
    i = int(np.argmin(np.abs(bd.z - 17.55)))
    assert bd.gj[i] == pytest.approx(8.0766405589e9, rel=1e-9)
    assert bd.ei_edge[i] == pytest.approx(5.4125167812e10, rel=1e-9)
    assert bd.ei_flap[i] == pytest.approx(2.7988353519e10, rel=1e-9)
    assert bd.ei_edge_ec[i] > bd.ei_flap_ec[i]


def test_the_load_case_reference_is_a_different_number_than_the_principal_one_where_the_frame_is_twisted():
    """The principal elastic-centre EI and the shell-frame load-case EI differ where the section is off-axis (K45)."""
    bd = load_beamdyn_blade(DECK)
    lc = load_beamdyn_load_case(DECK)
    np.testing.assert_allclose(lc.z, bd.z)
    inboard = (lc.z > 15) & (lc.z < 25)
    assert np.all(np.abs(lc.ei_edge_moment[inboard] / bd.ei_edge_ec[inboard] - 1) > 0.01)
    outboard = lc.z > 60
    assert np.all(np.abs(lc.ei_edge_moment[outboard] / bd.ei_edge_ec[outboard] - 1) < 0.01)


def _fake_s1(scale_lc):
    """Synthetic S-1 result dict: 'principal' deck values 1.0, load-case deck values ``scale_lc``, shell values 1.1."""
    z = np.linspace(1.0, 100.0, 50)
    ones = np.ones_like(z)
    r = {"z": z, "mid": (z > 20) & (z < 85), "z_mass": z, "mass": 1.1 * ones, "mass_bd": ones,
         "ei_flap": 1.1 * ones, "ei_edge": 1.1 * ones, "gj": 1.1 * ones, "ea": 1.1 * ones,
         "ei_flap_bd": ones, "ei_edge_bd": ones, "gj_bd": ones, "ea_bd": ones}
    for k in ("ei_flap_bd_lc", "ei_edge_bd_lc", "gj_bd_lc", "ea_bd_lc"):
        r[k] = scale_lc * ones
    return r


def test_mid_errors_reads_the_load_case_reference_only_when_asked():
    """The S-1 harness compares with the load-case reference when ``reference='load_case'``; the default keeps the
    principal/raw reference every existing consumer (tools/l3v2_t18_*, l3v2_beamdyn) was written against."""
    from tests.validation.blade.v2.test_v2_iea15mw_s1_sectional import mid_errors

    r = _fake_s1(1.1)
    old = mid_errors(r)
    assert old["gj"][0] == pytest.approx(0.1) and old["edgewise_ei"][0] == pytest.approx(0.1)
    new = mid_errors(r, reference="load_case")
    for name in ("edgewise_ei", "flapwise_ei", "gj", "ea"):
        assert new[name][0] == pytest.approx(0.0, abs=1e-12)
    assert new["mass"] == old["mass"]  # mass has no frame: one reference
    with pytest.raises(ValueError, match="reference"):
        mid_errors(r, reference="nope")
