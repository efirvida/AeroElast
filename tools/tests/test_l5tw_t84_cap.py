"""L5 T84 step 1: the CarbonUD cap area of the yaml by direct arithmetic (tools/l5tw_t84_cap.py).

Each test names the rule it pins.  The reference values are closed forms (annulus sector, rectangle), never a stored blade number;
the stored L19 hand numbers are compared in the RESULT of the unit, not asserted here.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t84_cap as C  # noqa: E402

YAML = Path(__file__).resolve().parents[2] / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"


def circle_outline(radius: float, n: int = 401, ccw: bool = True) -> np.ndarray:
    """Open outline = a full circle minus a tiny gap (start != end), counter-clockwise or clockwise."""
    th = np.linspace(0.0, 2 * np.pi * (1 - 1e-3), n)
    if not ccw:
        th = -th
    return np.c_[radius * np.cos(th), radius * np.sin(th)]


# ---------------------------------------------------------------------------------------------- pure geometry
def test_polyline_length_unit_square_path():
    xy = np.array([[0, 0], [1, 0], [1, 1], [0, 1.0]])
    assert C.polyline_length(xy) == pytest.approx(3.0, abs=1e-12)


def test_arc_fraction_resample_is_uniform_in_arclength():
    xy = np.array([[0, 0], [1, 0], [1, 3.0]])  # lengths 1 and 3: fraction 0.25 is the corner
    r = C.resample_arc_fraction(xy, 5)
    assert r[1] == pytest.approx([1.0, 0.0], abs=1e-9)
    assert r[0] == pytest.approx([0.0, 0.0]) and r[-1] == pytest.approx([1.0, 3.0])


def test_grid_interpolation_is_linear_and_clamped_to_the_grid_ends():
    assert C.interp([0.0, 1.0], [2.0, 4.0], 0.25) == pytest.approx(2.5)
    assert C.interp([0.0, 1.0], [2.0, 4.0], 1.5) == pytest.approx(4.0)


def test_blend_of_two_identical_outlines_is_that_outline():
    xy = circle_outline(2.0)
    b = C.blend_outlines(xy, xy, 0.37, n=801)
    assert np.max(np.abs(b - C.resample_arc_fraction(xy, 801))) < 1e-12


def test_blend_weight_zero_and_one_return_the_ends():
    a, b = circle_outline(1.0), circle_outline(3.0)
    assert np.max(np.abs(C.blend_outlines(a, b, 0.0, 501) - C.resample_arc_fraction(a, 501))) < 1e-12
    assert np.max(np.abs(C.blend_outlines(a, b, 1.0, 501) - C.resample_arc_fraction(b, 501))) < 1e-12


# ---------------------------------------------------------------------------------------------- area rule
@pytest.mark.parametrize("ccw", [True, False])
def test_turning_angle_of_a_convex_arc_is_positive_for_both_orientations(ccw):
    xy = circle_outline(1.5, ccw=ccw)
    d = C.cap_turning(xy, 0.10, 0.30)  # 20 % of the circle
    assert d == pytest.approx(0.20 * 2 * np.pi, rel=2e-3)


def test_turning_angle_of_a_concave_arc_is_negative():
    """A clockwise circle with the material declared on the LEFT of travel (outside the circle): the arc is concave for the material."""
    xy = circle_outline(1.5, ccw=False)
    d = C.cap_turning(xy, 0.10, 0.30, interior_left=True)
    assert d == pytest.approx(-0.20 * 2 * np.pi, rel=2e-3)


def test_cap_area_of_an_annulus_sector_is_the_exact_annulus_area():
    """Ply grown inward from a circle of radius R over an arc of angle phi, thickness t: area = (R^2 - (R - t)^2) phi / 2 exactly."""
    R, t = 2.0, 0.09
    xy = circle_outline(R, n=2001)
    s0, s1 = 0.10, 0.30
    r = C.cap_area(t, s0, s1, xy)
    phi = (s1 - s0) * 2 * np.pi
    exact = (R**2 - (R - t) ** 2) * phi / 2
    assert r["a_off"] == pytest.approx(exact, rel=2e-3)
    assert r["width"] == pytest.approx(R * phi, rel=2e-3)
    assert r["a_flat"] == pytest.approx(t * R * phi, rel=2e-3)
    assert r["a_off"] < r["a_flat"]  # inward growth on a convex arc loses area


def test_cap_area_of_a_straight_run_is_thickness_times_width():
    xy = np.vstack([np.c_[np.linspace(0, 10, 301), np.zeros(301)], [[10.0, -4.0], [0.0, -4.0]]])
    # open polyline length 10 + 4 + 10 = 24; the straight top edge is fraction 0 .. 10/24
    f = 10.0 / 24.0
    r = C.cap_area(0.05, 0.1 * f, 0.9 * f, xy)
    assert r["a_off"] == pytest.approx(0.05 * 0.8 * 10.0, rel=1e-6)
    assert r["a_off"] == pytest.approx(r["a_flat"], rel=1e-9)


def test_cap_area_on_a_concave_arc_gains_area():
    """Clockwise circle, material on the left (outside the circle): the ply grown inward from the outline spreads outward, area = ((R + t)^2 - R^2) phi / 2."""
    R, t = 2.0, 0.09
    xy = circle_outline(R, n=2001, ccw=False)
    r = C.cap_area(t, 0.10, 0.30, xy, interior_left=True)
    phi = 0.20 * 2 * np.pi
    exact = ((R + t) ** 2 - R**2) * phi / 2
    assert r["a_off"] == pytest.approx(exact, rel=3e-3)
    assert r["a_off"] > r["a_flat"]


# ---------------------------------------------------------------------------------------------- the yaml reading
def test_yaml_cap_rows_exist_for_both_caps_and_are_carbon_ud():
    y = C.load_yaml(YAML)
    names = [c["name"] for c in C.cap_layers(y)]
    assert names == ["Spar_Cap_SS", "Spar_Cap_PS"]
    assert all(c["material"] == "CarbonUD" for c in C.cap_layers(y))


def test_yaml_station_cap_thickness_is_the_yaml_grid_value_at_a_grid_station():
    y = C.load_yaml(YAML)
    layers = C.cap_layers(y)
    grid = np.array(layers[0]["thickness"]["grid"])
    vals = np.array(layers[0]["thickness"]["values"])
    k = 24
    st = C.station_caps(y, float(grid[k]))
    assert st["caps"][0]["t"] == pytest.approx(vals[k], rel=1e-12)
    assert st["caps"][1]["t"] == pytest.approx(vals[k], rel=1e-12)  # the PS cap carries the same thickness grid


def test_yaml_station_area_is_positive_and_ordered_flat_over_offset_for_a_convex_suction_cap():
    y = C.load_yaml(YAML)
    st = C.station_caps(y, 0.50)
    ss = st["caps"][0]
    assert ss["a_flat"] > 0 and ss["a_off"] > 0
    assert ss["a_off"] < ss["a_flat"]
    assert st["carbonud_a_off"] == pytest.approx(st["caps"][0]["a_off"] + st["caps"][1]["a_off"])
    assert 0.12 < st["carbonud_a_off"] < 0.20  # order of magnitude only: the stored hand number is 0.1619


def test_yaml_station_reports_the_orientation_it_used_and_the_other_one_as_a_sensitivity():
    y = C.load_yaml(YAML)
    st = C.station_caps(y, 0.40)
    assert st["orientation"] in ("reversed", "forward")
    assert set(st["sensitivity"]) >= {"other_orientation", "linear_perimeter_blend", "pchip_grids", "yaml_width_field"}
    for v in st["sensitivity"].values():
        assert v > 0


def test_yaml_width_field_is_the_anchor_width_grid_and_the_physical_width_area_follows_from_it():
    """The anchor's own ``width`` (metres, constant 0.9 up to eta 0.796) is the literal ply width of the yaml: area = t * width_yaml - t^2/2 dtheta."""
    y = C.load_yaml(YAML)
    st = C.station_caps(y, 0.50)
    for c in st["caps"]:
        assert c["width_yaml"] == pytest.approx(0.9, abs=1e-9)
    expect = sum(c["t"] * c["width_yaml"] - 0.5 * c["t"] ** 2 * c["dtheta"] for c in st["caps"])
    assert st["sensitivity"]["yaml_width_field"] == pytest.approx(expect, rel=1e-12)
    # the tabulated start / end arcs reproduce that width to better than 1 % at this station (the gate of the unit is on the area, 1 %)
    assert st["caps"][0]["width"] == pytest.approx(0.9, rel=1e-2)
