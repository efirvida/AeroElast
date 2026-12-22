"""L5 T97 (logs/l5_twoway/t97/README.md sections 3 and 7): the thin-wall shear-flow solver on sections with known shear centres, and the decision rule.

Written BEFORE ``tools/l5tw_t97_shear_centre.py`` existed (RED first).  Every reference below is a closed form derived by hand from the textbook procedure (slit tube, C-channel, single-cell
box with unequal walls) or the textbook cut-and-close procedure solved symbolically with sympy (two-cell box, and the single-cell box a second time); the module under test is never used to
produce its own reference.  Tolerance (README section 3, pre-set, not changed to pass): |c_code - c_ref| <= 2e-3 x W, W = c-extent of the case.
No published numeric value is used (this unit had no web access of its own).
"""

import sys
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

TOOLS = Path(__file__).resolve().parents[1]
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
import l5tw_t79_section as S  # noqa: E402
import l5tw_t97_shear_centre as SC  # noqa: E402

E, NU, RHO = 70.0e9, 0.3, 2700.0
ISO = S.Mat.iso(E, NU, RHO)
G = E / (2.0 * (1.0 + NU))
TOL = 2e-3


# ---------------------------------------------------------------- references
def ref_slit_tube(radius):
    """Textbook: thin circular tube with a longitudinal slit, shear centre at 2 R from the centre on the side opposite to the slit (q = -(F / pi R)(1 - cos theta), M_O = -2 F R)."""
    return -2.0 * radius, 0.0


def ref_channel(b, h, tw, tf):
    """Textbook C-channel (flanges of length b, web of height h, mid-line dimensions): e = 3 b^2 tf / (h tw + 6 b tf) from the web, on the side opposite to the flanges."""
    return -3.0 * b**2 * tf / (h * tw + 6.0 * b * tf), 0.0


def ref_box_single(b, a, t_left, t_right, t_flange):
    """Single-cell rectangular box, mid-line width b (c), height a (h), the c coordinate of the shear centre from the centre of the mid-line rectangle (closed form of the cut-and-close solution, F along h)."""
    q0_over_k = -a * b * (b + t_flange * a / t_right) / (2.0 * (2.0 * b / t_flange + a / t_right + a / t_left))
    m_over_k = a * b * (2.0 * q0_over_k + t_flange * a * b / 2.0) + a**3 * b * (t_right - t_left) / 24.0
    phi = a**2 * b * t_flange / 2.0 + a**3 * (t_left + t_right) / 12.0
    return m_over_k / phi


def sympy_two_cell(b1, b2, a, t_left, t_web, t_right, t_flange):
    """Sympy solution of the textbook procedure for the two-cell box; returns c_sc (from the centre of the mid-line rectangle) for F_h = 1, E = G = 1.

    Open flows (K = E beta' = 1 / I with E = 1 and I the second moment of the section), then the two closed circulations q01 (left cell, clockwise) and q02 (right cell, counter-clockwise):
    all wall integrals by sympy.
    """
    b = b1 + b2
    cw = -b / 2 + b1
    ii = (t_left + t_right + t_web) * a**3 / 12 + 2 * t_flange * b * (a / 2) ** 2
    kk = 1 / ii
    q01, q02 = sp.symbols("q01 q02")
    s = sp.symbols("s")

    def wall(p0, p1, tt, qs, extra):
        """Flow q(s) = qs + extra - K t int h ds along the straight wall p0 -> p1: returns (int q ds / t, int q u ds (2-vector), int q (c u_h - h u_c) ds, end flow without the constant)."""
        p0v, p1v = sp.Matrix(p0), sp.Matrix(p1)
        ln = sp.sqrt(((p1v - p0v).T * (p1v - p0v))[0])
        u = (p1v - p0v) / ln
        pos = p0v + u * s
        qs_open = qs - kk * tt * sp.integrate(pos[1], (s, 0, s))
        q = qs_open + extra
        i_ = lambda f: sp.integrate(sp.expand(f), (s, 0, ln))  # noqa: E731
        return i_(q) / tt, sp.Matrix([i_(q * u[0]), i_(q * u[1])]), i_(q * (pos[0] * u[1] - pos[1] * u[0])), sp.simplify(qs_open.subs(s, ln))

    BL, BR, TL, TR = (-b / 2, -a / 2), (b / 2, -a / 2), (-b / 2, a / 2), (b / 2, a / 2)
    TW, BW = (cw, a / 2), (cw, -a / 2)
    cut1, cut2 = ((-b / 2 + cw) / 2, -a / 2), ((cw + b / 2) / 2, -a / 2)

    # open flows (no constants) -------------------------------------------------------------------------------------------
    def chain(points, ths, q0, extra):
        q = q0
        c_ = 0
        f_ = sp.zeros(2, 1)
        m_ = 0
        for p0, p1, tt in zip(points[:-1], points[1:], ths, strict=True):
            c1, f1, m1, q_open_end = wall(p0, p1, tt, q, extra)
            c_ += c1
            f_ += f1
            m_ += m1
            q = q_open_end
        return c_, f_, m_, q

    zero = sp.Integer(0)
    # L1, R1 start at the free cuts (flow 0), run to the web top; their circulation constant is q01 / q02
    cL1, fL1, mL1, qL1 = chain([cut1, BL, TL, TW], [t_flange, t_left, t_flange], zero, q01)
    cR1, fR1, mR1, qR1 = chain([cut2, BR, TR, TW], [t_flange, t_right, t_flange], zero, q02)
    q_web0 = qL1 + qR1
    cW, fW, mW, qW = chain([TW, BW], [t_web], q_web0, q01 + q02)
    # L2 / R2 run from the web bottom to the free cuts; their open flow at the start is fixed by zero flow at the cut (free end), found by integrating backwards:
    qL2s, qR2s = sp.symbols("qL2s qR2s")
    cL2, fL2, mL2, qL2e = chain([BW, cut1], [t_flange], qL2s, q01)
    cR2, fR2, mR2, qR2e = chain([BW, cut2], [t_flange], qR2s, q02)
    sol_open = sp.solve([qL2e, qR2e], [qL2s, qR2s], dict=True)[0]
    sub = {**sol_open}
    compat1 = sp.simplify((cL1 + cW + cL2).subs(sub))
    compat2 = sp.simplify((cR1 + cW + cR2).subs(sub))
    sol = sp.solve([compat1, compat2], [q01, q02], dict=True)[0]
    force = (fL1 + fR1 + fW + fL2 + fR2).subs(sub).subs(sol)
    moment = (mL1 + mR1 + mW + mL2 + mR2).subs(sub).subs(sol)
    return float(sp.N(moment / force[1])), float(sp.N(force[0]))


# ---------------------------------------------------------------- the textbook references check each other
def test_single_cell_closed_form_is_the_symmetric_centre_when_the_walls_are_equal():
    assert ref_box_single(1.0, 0.5, 0.004, 0.004, 0.003) == pytest.approx(0.0, abs=1e-15)


def test_single_cell_closed_form_moves_toward_the_thicker_wall():
    assert ref_box_single(1.0, 0.5, 0.008, 0.002, 0.004) < 0.0 < ref_box_single(1.0, 0.5, 0.002, 0.008, 0.004)


def test_two_cell_symbolic_reference_with_a_vanishing_web_is_the_single_cell_closed_form():
    c, fh_off = sympy_two_cell(0.5, 0.5, 0.5, 0.008, 1e-9, 0.002, 0.004)
    assert fh_off == pytest.approx(0.0, abs=1e-9)  # no net force along c: the identity of the symbolic solution
    assert c == pytest.approx(ref_box_single(1.0, 0.5, 0.008, 0.002, 0.004), abs=1e-6)


# ---------------------------------------------------------------- V6: the 6x6 mapping and the decision rule are exercised separately below; V1-V5 solver cases
def test_V1_closed_thin_circular_tube_has_its_shear_centre_at_the_centre_through_the_adapter():
    radius, t, m = 1.0, 0.01, 2000
    out = S.Outline.circle(radius, m)
    res = S.integrate(out, [[(ISO, t)] for _ in range(out.M)], [])
    sol = SC.solve(SC.network_from_section(out, res, []))
    assert abs(sol.c_sc) <= TOL * 2 * radius and abs(sol.h_sc) <= TOL * 2 * radius


def test_V2_slit_circular_tube_has_its_shear_centre_two_radii_from_the_centre_opposite_to_the_slit():
    radius, t = 1.0, 0.01
    th = np.linspace(0.0, 2 * np.pi, 721)
    pts = np.stack([radius * np.cos(th), radius * np.sin(th)], 1)  # slit at theta = 0 (the point (R, 0))
    br = SC.polyline_branch(pts, np.full(720, E * t), np.full(720, G * t), 1, 0, 1)
    sol = SC.solve(SC.Network(2, [br]))
    c_ref, h_ref = ref_slit_tube(radius)
    assert sol.c_sc == pytest.approx(c_ref, abs=TOL * 2 * radius)
    assert sol.h_sc == pytest.approx(h_ref, abs=TOL * 2 * radius)


def test_V3_open_channel_with_unequal_web_and_flange_thickness_against_the_closed_form():
    b, h, tw, tf = 0.5, 1.0, 0.012, 0.004
    pts = np.array([[b, h / 2], [0.0, h / 2], [0.0, -h / 2], [b, -h / 2]])
    ea = np.array([E * tf, E * tw, E * tf])
    gt = np.array([G * tf, G * tw, G * tf])
    sol = SC.solve(SC.Network(2, [SC.polyline_branch(pts, ea, gt, 400, 0, 1)]))
    c_ref, h_ref = ref_channel(b, h, tw, tf)
    assert sol.c_sc == pytest.approx(c_ref, abs=TOL * b)
    assert sol.h_sc == pytest.approx(h_ref, abs=TOL * b)


def test_V3b_channel_flange_load_direction_has_no_shear_centre_height_offset():
    b, h, tw, tf = 0.5, 1.0, 0.012, 0.004
    pts = np.array([[b, h / 2], [0.0, h / 2], [0.0, -h / 2], [b, -h / 2]])
    sol = SC.solve(SC.Network(2, [SC.polyline_branch(pts, np.array([E * tf, E * tw, E * tf]), np.array([G * tf, G * tw, G * tf]), 400, 0, 1)]))
    assert abs(sol.h_sc) <= 1e-6


def box_loop(b, a, t_left, t_right, t_flange, g_scale_left=1.0, e_scale=1.0):
    """Single-cell mid-line rectangle centred on the origin, counter-clockwise from the bottom-left corner (direct network)."""
    pts = np.array([[-b / 2, -a / 2], [b / 2, -a / 2], [b / 2, a / 2], [-b / 2, a / 2], [-b / 2, -a / 2]])
    ts = [t_flange, t_right, t_flange, t_left]
    gs = [1.0, 1.0, 1.0, g_scale_left]
    return SC.Network(1, [SC.polyline_branch(pts, np.array([e_scale * E * t for t in ts]), np.array([G * t * g for t, g in zip(ts, gs, strict=True)]), 400, 0, 0)])


def test_V4_single_cell_box_with_unequal_wall_thickness_against_the_closed_form():
    b, a, tl, tr, tf = 1.0, 0.5, 0.008, 0.002, 0.004
    sol = SC.solve(box_loop(b, a, tl, tr, tf))
    assert sol.c_sc == pytest.approx(ref_box_single(b, a, tl, tr, tf), abs=TOL * b)
    assert sol.h_sc == pytest.approx(0.0, abs=1e-6)


def test_V4_single_cell_closed_form_is_also_what_the_symbolic_procedure_gives():
    b, a, tl, tr, tf = 1.0, 0.5, 0.008, 0.002, 0.004
    c, _ = sympy_two_cell(b / 2, b / 2, a, tl, 1e-9, tr, tf)
    assert c == pytest.approx(ref_box_single(b, a, tl, tr, tf), abs=1e-6)


def test_V4_single_cell_box_through_the_adapter_with_face_dependent_stacks():
    width, height, m = 2.0, 1.0, 6000
    tl, tr, tf = 0.008, 0.002, 0.004
    out = S.Outline.rectangle(width, height, m)
    stacks = []
    for p in out.P:
        if p[0] > width / 2 - 1e-9:
            t = tr
        elif p[0] < -width / 2 + 1e-9:
            t = tl
        else:
            t = tf
        stacks.append([(ISO, t)])
    res = S.integrate(out, stacks, [])
    sol = SC.solve(SC.network_from_section(out, res, []))
    b, a = width - (tl + tr) / 2, height - tf
    c_ref = (tl - tr) / 4 + ref_box_single(b, a, tl, tr, tf)
    assert sol.c_sc == pytest.approx(c_ref, abs=TOL * width)
    assert sol.h_sc == pytest.approx(0.0, abs=TOL * width)


def test_V4b_the_shear_stiffness_enters_the_compatibility():
    b, a, tl, tr, tf = 1.0, 0.5, 0.004, 0.004, 0.004
    sym = SC.solve(box_loop(b, a, tl, tr, tf))
    stiff_left = SC.solve(box_loop(b, a, tl, tr, tf, g_scale_left=3.0))
    assert abs(sym.c_sc) <= 1e-6
    assert stiff_left.c_sc < -0.01  # a stiffer left wall carries more of the shear flow and pulls the shear centre toward it


def two_cell_loop(b1, b2, a, tl, tw, tr, tf):
    b = b1 + b2
    cw = -b / 2 + b1
    bl, br, tl_, tr_ = (-b / 2, -a / 2), (b / 2, -a / 2), (-b / 2, a / 2), (b / 2, a / 2)
    tw_top, bw = (cw, a / 2), (cw, -a / 2)

    def branch(points, ts, u, v):
        pts = np.array(points)
        return SC.polyline_branch(pts, np.array([E * t for t in ts]), np.array([G * t for t in ts]), 400, u, v)

    return SC.Network(2, [branch([bw, bl, tl_, tw_top], [tf, tl, tf], 0, 1), branch([tw_top, bw], [tw], 1, 0), branch([bw, br, tr_, tw_top], [tf, tr, tf], 0, 1)])


@pytest.mark.parametrize("b1,b2", [(0.5, 0.5), (0.3, 0.7), (0.8, 0.2)])
def test_V5_two_cell_box_against_the_symbolic_textbook_procedure(b1, b2):
    a, tl, tw, tr, tf = 0.5, 0.006, 0.003, 0.004, 0.005
    sol = SC.solve(two_cell_loop(b1, b2, a, tl, tw, tr, tf))
    c_ref, _ = sympy_two_cell(b1, b2, a, tl, tw, tr, tf)
    assert sol.c_sc == pytest.approx(c_ref, abs=TOL * (b1 + b2))
    assert sol.h_sc == pytest.approx(0.0, abs=1e-6)


def test_V5_two_cell_box_with_equal_cells_and_equal_walls_is_symmetric():
    sol = SC.solve(two_cell_loop(0.5, 0.5, 0.5, 0.004, 0.004, 0.004, 0.004))
    assert abs(sol.c_sc) <= 1e-6


def test_V5_two_cell_box_through_the_adapter_with_one_web():
    width, height, t, m, x_web = 2.0, 1.0, 0.004, 6000, 0.5
    out = S.Outline.rectangle(width, height, m)
    web = S.Web(a=(x_web, height / 2), b=(x_web, -height / 2), plies=[(ISO, t)])
    res = S.integrate(out, [[(ISO, t)] for _ in range(out.M)], [web])
    sol = SC.solve(SC.network_from_section(out, res, [web]))
    b, a = width - t, height - t
    c_ref, _ = sympy_two_cell(x_web + b / 2, b / 2 - x_web, a, t, t, t, t)
    assert sol.c_sc == pytest.approx(c_ref, abs=TOL * width)
    assert sol.h_sc == pytest.approx(0.0, abs=TOL * width)


def test_V6_scaling_all_moduli_changes_nothing():
    b, a, tl, tr, tf = 1.0, 0.5, 0.008, 0.002, 0.004
    one = SC.solve(box_loop(b, a, tl, tr, tf))
    two = SC.solve(box_loop(b, a, tl, tr, tf, e_scale=2.0))
    assert one.c_sc == pytest.approx(two.c_sc, abs=1e-12)


def test_the_solver_identities_hold_on_the_two_cell_box():
    sol = SC.solve(two_cell_loop(0.3, 0.7, 0.5, 0.006, 0.003, 0.004, 0.005))
    assert sol.checks["force"] <= 1e-9 and sol.checks["node"] <= 1e-9 and sol.checks["cycle"] <= 1e-9 and sol.checks["source"] <= 1e-9


def test_a_disconnected_network_is_refused():
    pts = np.array([[0.0, 0.0], [1.0, 0.0]])
    a = SC.polyline_branch(pts, np.array([E * 0.01]), np.array([G * 0.01]), 10, 0, 1)
    b = SC.polyline_branch(pts + 5.0, np.array([E * 0.01]), np.array([G * 0.01]), 10, 2, 3)
    with pytest.raises(ValueError, match="connected"):
        SC.solve(SC.Network(4, [a, b]))


# ---------------------------------------------------------------- the 6x6 side (README section 2)
def make_K(c_sc, h_sc, k11=2.0e8, k22=3.0e8, k12=1.0e7, k66=4.0e8):
    """A 6x6 whose shear centre is (c_sc, h_sc) in the frame y = c, x = -h: k = Ks (-y_sc, x_sc) with y_sc = c_sc, x_sc = -h_sc."""
    K = np.diag([k11, k22, 1e10, 1e9, 1e9, k66]).astype(float)
    K[0, 1] = K[1, 0] = k12
    ks = K[:2, :2]
    k = ks @ np.array([-c_sc, -h_sc])
    K[0, 5] = K[5, 0] = k[0]
    K[1, 5] = K[5, 1] = k[1]
    return K


def test_shear_centre_from_6x6_inverts_the_construction():
    K = make_K(-0.1, -0.04)
    c, h = SC.shear_centre_from_6x6(K)
    assert c == pytest.approx(-0.1, abs=1e-12) and h == pytest.approx(-0.04, abs=1e-12)


def test_stiffness_offsets_are_minus_the_shear_centre_when_k12_vanishes():
    K = make_K(-0.1, -0.04, k12=0.0)
    e16, e26 = SC.stiffness_offsets(K)
    assert e16 == pytest.approx(0.1, abs=1e-12) and e26 == pytest.approx(0.04, abs=1e-12)


def test_stiffness_offsets_differ_from_the_shear_centre_by_the_k12_term():
    K = make_K(-0.1, -0.04, k12=5.0e7)
    e16, e26 = SC.stiffness_offsets(K)
    c, h = SC.shear_centre_from_6x6(K)
    assert abs(e16 + c) > 1e-3 and abs(e26 + h) > 1e-3  # the two definitions are not the same number when K12 != 0


# ---------------------------------------------------------------- the decision rule (README section 7)
@pytest.mark.parametrize(
    "c_tw,expected",
    [(-0.100, "SONATA-0R SUPPORTED"), (-0.105, "SONATA-0R SUPPORTED"), (-0.015, "shell SUPPORTED"), (-0.020, "shell SUPPORTED"), (-0.200, "NEITHER"), (0.05, "NEITHER"), (-0.060, "NEITHER")],
)
def test_station_rule_with_separable_answers(c_tw, expected):
    assert SC.classify_station(c_tw, c_S=-0.100, c_sh=-0.015, eps=0.01) == expected


def test_station_rule_not_decided_when_the_answers_are_not_separable():
    assert SC.classify_station(-0.100, c_S=-0.100, c_sh=-0.085, eps=0.01) == "NOT DECIDED"
    assert SC.classify_station(-0.100, c_S=-0.100, c_sh=-0.080, eps=0.01) == "NOT DECIDED"  # Delta = 2 eps exactly: not separable (needs Delta > 2 eps)
    assert SC.classify_station(-0.100, c_S=-0.100, c_sh=-0.079, eps=0.01) == "SONATA-0R SUPPORTED"


def test_station_rule_boundaries_are_inclusive_at_eps():
    assert SC.classify_station(-0.090, c_S=-0.100, c_sh=-0.015, eps=0.01) == "SONATA-0R SUPPORTED"
    assert SC.classify_station(-0.0899, c_S=-0.100, c_sh=-0.015, eps=0.01) == "NEITHER"


def test_band_rule():
    s, h, n, d = "SONATA-0R SUPPORTED", "shell SUPPORTED", "NEITHER", "NOT DECIDED"
    assert SC.classify_band([s] * 6 + [d] * 3) == s
    assert SC.classify_band([s] * 5 + [d] * 4) == d  # 5 of 9 is below two thirds
    assert SC.classify_band([s] * 6 + [h] + [d] * 2) == d  # an opposite station vetoes
    assert SC.classify_band([h] * 9) == h
    assert SC.classify_band([n] * 7 + [d] * 2) == n
    assert SC.classify_band([n] * 6 + [s] + [d] * 2) == d  # NEITHER is vetoed by a station that supports either model
    assert SC.classify_band([d] * 9) == d


# ---------------------------------------------------------------- V7: the yaml station (identities and the T79 lumped moments)
YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"


@pytest.mark.skipif(not YAML.exists(), reason="pinned yaml absent")
def test_V7_blade_station_identities_and_agreement_with_the_t79_lumped_moments():
    import l5tw_t79_yaml as Y  # noqa: E402

    blade = Y.load(YAML)
    st = Y.station(blade, 0.5, 2000)
    res = S.integrate(st.outline, st.stacks, st.webs)
    net = SC.network_from_section(st.outline, res, st.webs)
    sol = SC.solve(net)
    assert sol.n_cells == 3
    assert sol.checks["force"] <= 1e-3 and sol.checks["node"] <= 1e-9 and sol.checks["cycle"] <= 1e-9 and sol.checks["source"] <= 1e-9
    lump = S.integrate_lumped(st.outline, res, st.webs)
    assert sol.B[0, 0] + sol.EA * sol.ec[0] ** 2 == pytest.approx(lump.I_cc, rel=5e-3)
    assert sol.B[1, 1] + sol.EA * sol.ec[1] ** 2 == pytest.approx(lump.I_hh, rel=5e-3)
    assert sol.EA == pytest.approx(lump.EA, rel=5e-3)
