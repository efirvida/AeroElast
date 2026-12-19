"""L5 T79 (logs/l5_twoway/t79/README.md sections 3 and 5): the thin-wall laminate integral on closed-form sections (gates T1-T3, B1-B3).

Written BEFORE ``tools/l5tw_t79_section.py`` existed (RED first).  Every reference below is analytic (annulus, rectangle, hand-solved Bredt) or an exact polygon moment (shapely); the module
under test is never used to produce its own reference.  Tolerances are the pre-set ones of README section 5; they are not changed to pass.
"""

import sys
from pathlib import Path

import numpy as np
import pytest
from shapely.geometry import Polygon, box

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t79_section as S  # noqa: E402

E, NU, RHO = 70.0e9, 0.3, 2700.0
G = E / (2.0 * (1.0 + NU))
ISO = S.Mat.iso(E, NU, RHO)


def polygon_second_moments(poly):
    """(area, int c dA, int h dA, int c^2 dA, int h^2 dA, int c h dA) of a shapely polygon (shoelace, rings with holes)."""
    out = np.zeros(6)
    for ring, sign in [(poly.exterior, 1.0)] + [(r, -1.0) for r in poly.interiors]:
        xy = np.asarray(ring.coords)
        if (xy[:-1, 0] * xy[1:, 1] - xy[1:, 0] * xy[:-1, 1]).sum() < 0:  # every ring counter-clockwise; holes enter with sign -1
            xy = xy[::-1]
        x0, y0, x1, y1 = xy[:-1, 0], xy[:-1, 1], xy[1:, 0], xy[1:, 1]
        cr = x0 * y1 - x1 * y0
        out += sign * np.array([
            cr.sum() / 2, ((x0 + x1) * cr).sum() / 6, ((y0 + y1) * cr).sum() / 6,
            ((x0**2 + x0 * x1 + x1**2) * cr).sum() / 12, ((y0**2 + y0 * y1 + y1**2) * cr).sum() / 12,
            ((x0 * y1 + 2 * x0 * y0 + 2 * x1 * y1 + x1 * y0) * cr).sum() / 24,
        ])
    return out


# ---------------------------------------------------------------- materials and the wall modulus
def test_isotropic_wall_modulus_is_young_modulus_whatever_the_poisson_ratio():
    assert S.wall_moduli([(ISO, 0.01)])[0] == pytest.approx(E, rel=1e-12)


def test_orthotropic_ply_alone_has_e1_when_the_hoop_stress_is_free():
    ply = S.Mat(E1=44.6e9, E2=17.0e9, nu12=0.262, G12=3.27e9, rho=1940.0)
    assert S.wall_moduli([(ply, 0.002)])[0] == pytest.approx(44.6e9, rel=1e-12)


def test_wall_modulus_sum_is_the_schur_complement_of_a_over_the_hoop_row():
    a = S.Mat(E1=28.7e9, E2=16.6e9, nu12=0.5, G12=8.4e9, rho=1940.0)
    b = S.Mat(E1=44.6e9, E2=17.0e9, nu12=0.262, G12=3.27e9, rho=1940.0)
    plies = [(a, 0.003), (b, 0.010), (a, 0.002)]
    mods = S.wall_moduli(plies)
    rows = []
    for m, t in plies:
        nu21 = m.nu12 * m.E2 / m.E1
        d = 1.0 - m.nu12 * nu21
        rows.append((t, m.E1 / d, m.E2 / d, m.nu12 * m.E2 / d))
    a11, a22, a12 = (sum(r[0] * r[k] for r in rows) for k in (1, 2, 3))
    expected = a11 - a12**2 / a22
    assert sum(e * t for e, (_, t) in zip(mods, plies)) == pytest.approx(expected, rel=1e-12)


# ---------------------------------------------------------------- T1 / T2: isotropic thin circular tube
def tube(r_out=1.0, t=0.01, mat=ISO, m=4000):
    out = S.Outline.circle(r_out, m)
    stacks = [[(mat, t)] for _ in range(out.M)]
    return out, S.integrate(out, stacks, [])


def test_T1_tube_extensional_stiffness_bending_stiffness_and_mass():
    out, res = tube()
    ro, ri = 1.0, 0.99
    assert res.EA == pytest.approx(E * np.pi * (ro**2 - ri**2), rel=2e-3)
    assert res.I_cc == pytest.approx(E * np.pi / 4 * (ro**4 - ri**4), rel=2e-3)
    assert res.I_hh == pytest.approx(E * np.pi / 4 * (ro**4 - ri**4), rel=2e-3)
    assert res.mass == pytest.approx(RHO * np.pi * (ro**2 - ri**2), rel=2e-3)
    assert abs(res.S_c) < 1e-6 * res.EA and abs(res.S_h) < 1e-6 * res.EA


def test_T2_tube_torsion_bredt_plus_wall_term_against_the_exact_annulus():
    out, res = tube()
    tors = S.torsion(out, res, [])
    ro, ri = 1.0, 0.99
    assert tors.gj == pytest.approx(G * np.pi / 2 * (ro**4 - ri**4), rel=2e-3)
    rm, t = 0.995, 0.01
    assert tors.gj_closed == pytest.approx(2 * np.pi * G * t * rm**3, rel=1e-3)
    assert tors.gj_open == pytest.approx(2 * np.pi * rm * G * t**3 / 3.0, rel=1e-2)


def test_T3_two_layer_tube_puts_each_ply_at_its_true_depth():
    soft = S.Mat.iso(0.2 * E, NU, 1000.0)
    out = S.Outline.circle(1.0, 4000)
    stacks = [[(ISO, 0.005), (soft, 0.005)] for _ in range(out.M)]  # stiff ply outside, soft ply inside
    res = S.integrate(out, stacks, [])
    ro, rm, ri = 1.0, 0.995, 0.99
    expected = np.pi / 4 * (E * (ro**4 - rm**4) + 0.2 * E * (rm**4 - ri**4))
    assert res.I_cc == pytest.approx(expected, rel=2e-3)
    swapped = S.integrate(out, [[(soft, 0.005), (ISO, 0.005)] for _ in range(out.M)], [])
    assert swapped.I_cc == pytest.approx(np.pi / 4 * (0.2 * E * (ro**4 - rm**4) + E * (rm**4 - ri**4)), rel=2e-3)
    assert swapped.I_cc < res.I_cc


# ---------------------------------------------------------------- B1 / B2 / B3: rectangular box, with and without a web
W, H, T = 2.0, 1.0, 0.004


def box_outline(m=6000):
    return S.Outline.rectangle(W, H, m)


def box_stacks(out):
    return [[(ISO, T)] for _ in range(out.M)]


def test_B1_box_tube_second_moments_against_exact_polygon_moments():
    out = box_outline()
    res = S.integrate(out, box_stacks(out), [])
    ring = box(-W / 2, -H / 2, W / 2, H / 2).difference(box(-W / 2 + T, -H / 2 + T, W / 2 - T, H / 2 - T))
    a, sc, sh, icc, ihh, ich = polygon_second_moments(ring)
    assert res.EA == pytest.approx(E * a, rel=5e-3)
    assert res.I_cc == pytest.approx(E * icc, rel=5e-3)
    assert res.I_hh == pytest.approx(E * ihh, rel=5e-3)


def test_B2_box_with_a_mid_web_trims_the_web_at_the_inner_wall():
    out = box_outline()
    web = S.Web(a=(0.0, H / 2), b=(0.0, -H / 2), plies=[(ISO, T)])
    res = S.integrate(out, box_stacks(out), [web])
    ring = box(-W / 2, -H / 2, W / 2, H / 2).difference(box(-W / 2 + T, -H / 2 + T, W / 2 - T, H / 2 - T))
    solid = ring.union(box(-T / 2, -H / 2, T / 2, H / 2))
    a, sc, sh, icc, ihh, ich = polygon_second_moments(solid)
    assert res.EA == pytest.approx(E * a, rel=5e-3)
    assert res.I_cc == pytest.approx(E * icc, rel=5e-3)
    assert res.I_hh == pytest.approx(E * ihh, rel=5e-3)


def test_B2b_an_untrimmed_web_would_count_the_overlap_so_trimming_is_a_real_decision():
    out = box_outline()
    web = S.Web(a=(0.0, H / 2), b=(0.0, -H / 2), plies=[(ISO, T)])
    trimmed = S.integrate(out, box_stacks(out), [web])
    full = S.integrate(out, box_stacks(out), [web], trim_webs=False)
    assert full.EA > trimmed.EA


def test_B3_box_single_cell_bredt_against_the_closed_form():
    out = box_outline()
    res = S.integrate(out, box_stacks(out), [])
    tors = S.torsion(out, res, [])
    area, perimeter = (W - T) * (H - T), 2 * ((W - T) + (H - T))
    assert tors.gj_closed == pytest.approx(4 * area**2 * G * T / perimeter, rel=5e-3)


def two_cell_bredt(x_web):
    """Hand-solved two-cell Bredt for the box of this file with a web at c = x_web (mid-line geometry, uniform g = G T)."""
    wm, hm = W - T, H - T
    g = G * T
    left_w, right_w = x_web + wm / 2, wm / 2 - x_web
    a1, a2 = left_w * hm, right_w * hm
    c1 = (2 * left_w + hm) / g  # skin of the left cell
    c2 = (2 * right_w + hm) / g
    cw = hm / g
    mat = np.array([[c1 + cw, -cw], [-cw, c2 + cw]])
    q = np.linalg.solve(mat, np.array([2 * a1, 2 * a2]))
    return 2 * (q[0] * a1 + q[1] * a2)


@pytest.mark.parametrize("x_web", [0.0, 0.5])
def test_B3_two_cell_box_bredt_against_the_hand_solved_system(x_web):
    out = box_outline()
    web = S.Web(a=(x_web, H / 2), b=(x_web, -H / 2), plies=[(ISO, T)])
    res = S.integrate(out, box_stacks(out), [web])
    tors = S.torsion(out, res, [web])
    assert tors.gj_closed == pytest.approx(two_cell_bredt(x_web), rel=5e-3)


# ---------------------------------------------------------------- the reduction to the table definitions
def test_reduce_bending_of_an_offset_symmetric_block():
    ea, c0, h0 = 1.0e9, 0.3, -0.05
    icc_c, ihh_c = 8.0e9, 2.0e9
    red = S.reduce_bending(ea, ea * c0, ea * h0, icc_c + ea * c0**2, ihh_c + ea * h0**2, 0.0 + ea * c0 * h0)
    assert red["offset"] == pytest.approx([c0, h0])
    assert red["hi"] == pytest.approx(icc_c) and red["lo"] == pytest.approx(ihh_c)
    assert abs(red["angle_deg"]) < 1e-9
