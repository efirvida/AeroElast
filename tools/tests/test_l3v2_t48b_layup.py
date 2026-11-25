"""T48b / S29: the thin-wall integrals of ``tools/l3v2_t48b_layup.py`` against closed forms on a synthetic section.

The section is a two-cell rectangular box (width a along x, height b along y, one middle web) built from straight walls
whose layers carry their own density, E1, thickness and offset from the chart line.  Mass, EA, the E1-centroid and the
principal EI about it are closed-form sums of rectangles (parallel-axis theorem); nothing here reads the blade, the
yaml or the mesh cache.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l3v2_t48b_layup as t48b  # noqa: E402

A, B = 2.0, 1.0  # box width (x) and height (y), metres
RHO_F, E_F, T_F = 2000.0, 40e9, 0.02  # flange layer
RHO_W, E_W, T_W = 1000.0, 10e9, 0.01  # web layer


def _box(top_layers, bottom_layers, rotation=0.0, shift=(0.0, 0.0)):
    """Counter-clockwise box (bottom, right web, top, left web) plus the middle web, as one segment table."""
    c, s = np.cos(rotation), np.sin(rotation)
    rot = np.array([[c, -s], [s, c]])

    def place(p):
        return rot @ np.asarray(p, float) + np.asarray(shift, float)

    web = [(RHO_W, E_W, T_W, 0.0)]
    walls = [  # (p0, p1, layers); left normal of a counter-clockwise contour points into the box
        ((0, 0), (A, 0), bottom_layers),
        ((A, 0), (A, B), web),
        ((A, B), (0, B), top_layers),
        ((0, B), (0, 0), web),
        ((A / 2, 0), (A / 2, B), web),
    ]
    parts = [t48b.layer_segments(place(p0), place(p1), layers, normal0=rot @ _left(p0, p1),
                                 normal1=rot @ _left(p0, p1)) for p0, p1, layers in walls]
    return t48b.concat_segments(parts)


def _left(p0, p1):
    t = np.subtract(p1, p0, dtype=float)
    t /= np.hypot(*t)
    return np.array([-t[1], t[0]])


def test_symmetric_two_cell_box_matches_closed_form():
    flange = [(RHO_F, E_F, T_F, 0.0)]
    r = t48b.section_integrals(_box(flange, flange))
    mass = RHO_F * T_F * 2 * A + RHO_W * T_W * 3 * B
    ea = E_F * T_F * 2 * A + E_W * T_W * 3 * B
    ei_x = 2 * E_F * T_F * A * (B / 2) ** 2 + 3 * E_W * T_W * B**3 / 12  # about the horizontal centroidal axis (y moments)
    ei_y = 2 * E_F * T_F * A**3 / 12 + E_W * T_W * 2 * B * (A / 2) ** 2  # about the vertical axis; middle web on the axis
    assert r["mass"] == pytest.approx(mass, rel=1e-12)
    assert r["ea"] == pytest.approx(ea, rel=1e-12)
    assert (r["xc"], r["yc"]) == pytest.approx((A / 2, B / 2), rel=1e-12)
    assert r["ei_lo"] == pytest.approx(min(ei_x, ei_y), rel=1e-12)
    assert r["ei_hi"] == pytest.approx(max(ei_x, ei_y), rel=1e-12)
    assert r["ei_lo"] < r["ei_hi"]


def test_offset_layers_and_unequal_flanges_move_centroid_and_ei():
    # top flange: two layers at +/- 0.01 m about the chart line (left normal of the top wall points down, into the box);
    # bottom flange: one thinner layer.  Closed form by the parallel-axis theorem, layer by layer.
    top = [(RHO_F, E_F, 0.02, +0.01), (RHO_F, 2 * E_F, 0.03, -0.01)]
    bottom = [(RHO_F, E_F, 0.01, 0.0)]
    r = t48b.section_integrals(_box(top, bottom))
    rects = [  # (weight E*t*L, y of the layer, own second moment about its y) for the y moments
        (E_F * 0.02 * A, B - 0.01, 0.0),  # +z along the left normal (down) lowers the layer
        (2 * E_F * 0.03 * A, B + 0.01, 0.0),
        (E_F * 0.01 * A, 0.0, 0.0),
        (E_W * T_W * B, B / 2, E_W * T_W * B**3 / 12),  # right web
        (E_W * T_W * B, B / 2, E_W * T_W * B**3 / 12),  # left web
        (E_W * T_W * B, B / 2, E_W * T_W * B**3 / 12),  # middle web
    ]
    w = np.array([q[0] for q in rects])
    y = np.array([q[1] for q in rects])
    yc = float((w * y).sum() / w.sum())
    ei_x = float((w * (y - yc) ** 2).sum() + sum(q[2] for q in rects))
    ei_y = (E_F * 0.02 + 2 * E_F * 0.03 + E_F * 0.01) * A**3 / 12 + E_W * T_W * 2 * B * (A / 2) ** 2
    assert r["ea"] == pytest.approx(w.sum(), rel=1e-12)
    assert r["yc"] == pytest.approx(yc, rel=1e-12)
    assert r["xc"] == pytest.approx(A / 2, rel=1e-12)
    assert r["ei_lo"] == pytest.approx(min(ei_x, ei_y), rel=1e-12)
    assert r["ei_hi"] == pytest.approx(max(ei_x, ei_y), rel=1e-12)
    assert r["mass"] == pytest.approx(RHO_F * (0.02 + 0.03 + 0.01) * A + RHO_W * T_W * 3 * B, rel=1e-12)


def test_principal_values_are_frame_independent():
    flange = [(RHO_F, E_F, T_F, 0.0)]
    base = t48b.section_integrals(_box(flange, flange))
    turned = t48b.section_integrals(_box(flange, flange, rotation=np.deg2rad(31.0), shift=(5.0, -3.0)))
    assert turned["mass"] == pytest.approx(base["mass"], rel=1e-12)
    assert turned["ea"] == pytest.approx(base["ea"], rel=1e-12)
    assert turned["ei_lo"] == pytest.approx(base["ei_lo"], rel=1e-10)
    assert turned["ei_hi"] == pytest.approx(base["ei_hi"], rel=1e-10)


def test_mask_removes_a_layer_from_mass_and_stiffness_only():
    flange = [(RHO_F, E_F, T_F, 0.0)]
    segs = _box(flange, flange)
    segs["tag"] = np.zeros(len(segs["mw"]), bool)
    segs["tag"][:1] = True  # drop the bottom flange
    r = t48b.section_integrals(segs, drop=segs["tag"])
    assert r["mass"] == pytest.approx(RHO_F * T_F * A + RHO_W * T_W * 3 * B, rel=1e-12)
    assert r["ea"] == pytest.approx(E_F * T_F * A + E_W * T_W * 3 * B, rel=1e-12)
