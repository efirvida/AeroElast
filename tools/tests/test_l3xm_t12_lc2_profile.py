"""Decomposition functions of ``tools/l3xm_t12_lc2_profile.py`` on a synthetic cantilever (EB bending plus a known shear term): no mesh, no solver
(odd/tasks/l3-cross-model-multiblade.md, T12, S8)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import l3xm_t12_lc2_profile as T  # noqa: E402

L, F, EI, KGA = 100.0, 1.0e5, 2.0e9, 5.0e7


def _cantilever(n=200, z0=0.5):
    z = np.linspace(z0, L, n)
    w_eb = F / EI * (L * z**2 / 2.0 - z**3 / 6.0)
    theta = F / EI * (L * z - z**2 / 2.0)  # EB slope = dw_eb/dz
    w_sh = F * z / KGA  # Timoshenko shear deflection, constant shear angle F / KGA
    return z, w_eb, theta, w_sh


def test_bending_and_shear_are_recovered():
    z, w_eb, theta, w_sh = _cantilever()
    d = T.decompose(z, w_eb + w_sh, theta)
    # trapezoid on theta from the clamp: the 0 -> z_1 segment is first order, the rest second order in the spacing
    assert d["w_bend"][-1] == pytest.approx(w_eb[-1], rel=2e-3)
    assert d["w_shear"][-1] == pytest.approx(w_sh[-1], rel=2e-2)
    assert d["w_bend"][-1] + d["w_shear"][-1] == pytest.approx(w_eb[-1] + w_sh[-1], rel=1e-14)
    # the shear angle is constant: gamma = F / KGA on every bay but the first (the first bay averages theta with the clamp's 0)
    np.testing.assert_allclose(d["gamma"][1:], F / KGA, rtol=2e-2)
    # the bay increments add up to the profiles
    assert d["d_shear"].sum() == pytest.approx(d["w_shear"][-1], rel=1e-12)
    assert d["d_bend"].sum() == pytest.approx(d["w_bend"][-1], rel=1e-12)


def test_pure_bending_has_no_shear_and_pure_shear_no_bending():
    z, w_eb, theta, w_sh = _cantilever()
    d = T.decompose(z, w_eb, theta)
    assert abs(d["w_shear"][-1]) < 2e-2 * abs(w_sh[-1]) + 1e-3 * abs(w_eb[-1])  # trapezoid error of the root segment only
    d = T.decompose(z, w_sh, np.zeros_like(z))
    np.testing.assert_allclose(d["w_bend"], 0.0, atol=0.0)
    np.testing.assert_allclose(d["w_shear"], w_sh, rtol=1e-14)


def test_root_terms():
    z, w_eb, theta, _ = _cantilever(z0=2.0)
    d = T.decompose(z, w_eb, theta)
    assert d["theta_root"] == pytest.approx(theta[0])
    assert d["root_segment_bend"] == pytest.approx(0.5 * theta[0] * z[0])  # trapezoid from theta = 0 at the clamp
    assert d["root_rotation_carried"] == pytest.approx(theta[0] * (z[-1] - z[0]))


def test_band_increments_partition_the_tip_values():
    z, w_eb, theta, w_sh = _cantilever()
    d = T.decompose(z, w_eb + w_sh, theta)
    edges = [(a * L, b * L) for a, b in T.BANDS]
    bands = T.band_increments(z, d["w_bend"], d["w_shear"], edges)
    assert sum(b["d_bend"] for b in bands) == pytest.approx(d["w_bend"][-1], rel=1e-12)
    assert sum(b["d_shear"] for b in bands) == pytest.approx(d["w_shear"][-1], rel=1e-12)
    # theta grows toward the tip so the bending increment per band grows outboard; a constant shear angle adds F/KGA per metre,
    # i.e. the same per metre of span: the shear share of a band falls outboard
    assert bands[-1]["d_bend"] > bands[0]["d_bend"]
    assert bands[-1]["d_shear"] / bands[-1]["d_total"] < bands[0]["d_shear"] / bands[0]["d_total"]
    assert bands[-1]["d_shear"] / bands[-1]["covered_m"] == pytest.approx(F / KGA, rel=1e-2)


def test_band_beyond_the_last_station_is_empty():
    z = np.array([1.0, 2.0, 3.0])
    bands = T.band_increments(z, [0.1, 0.4, 0.9], [0.0, 0.0, 0.0], [(0.0, 2.0), (3.0, 5.0)])
    assert bands[0]["d_bend"] == pytest.approx(0.4)
    assert bands[1]["covered_m"] == 0.0 and bands[1]["d_bend"] == 0.0 and bands[1]["d_shear"] == 0.0


def test_slope_sign_is_pinned_against_the_rigid_fit_of_a_bending_section():
    """A beam along +z tipping toward +y with slope s: a section node at offset (dx, dy) moves by (0, w + s dz, -s dy), so the rigid-fit rotation
    about x is -s and theta = SLOPE_SIGN * rot_x = +s."""
    from aeroelast.postprocess.sectional import rigid_rotation_fit

    s, w0 = 0.07, 1.3
    rng = np.random.default_rng(0)
    d = rng.normal(size=(40, 3)) * [1.0, 0.3, 0.05]  # a flat section, offsets about its centre
    u = np.column_stack([np.zeros(40), w0 + s * d[:, 2], -s * d[:, 1]])
    rot = rigid_rotation_fit(d, np.zeros(3), u)
    assert rot[0] == pytest.approx(-s, rel=1e-9)
    assert T.SLOPE_SIGN == -1.0
    assert T.SLOPE_SIGN * rot[0] == pytest.approx(s, rel=1e-9)
    z, w_eb, theta, _ = _cantilever()
    assert T.measured_slope_sign(z, w_eb, -theta) == T.SLOPE_SIGN  # rot_x = -theta on a cantilever tipping toward +y
    assert T.measured_slope_sign(z, w_eb, theta) == -T.SLOPE_SIGN


def test_decompose_rejects_bad_input():
    with pytest.raises(ValueError):
        T.decompose([0.0, 1.0], [0.0, 1.0], [0.0, 1.0])  # the clamp is added by the function
    with pytest.raises(ValueError):
        T.decompose([2.0, 1.0], [0.0, 1.0], [0.0, 1.0])
    with pytest.raises(ValueError):
        T.decompose([1.0, 2.0], [0.0, 1.0], [0.0])


def test_tangent_shear_of_a_rigid_rotation_is_zero_on_a_tilted_axis_and_matches_gamma_on_a_straight_one():
    phi = 0.05
    z = np.linspace(1.0, 50.0, 30)
    cen = np.column_stack([0.02 * z, 0.1 * z, z])  # prebent and swept axis
    rot = np.tile([phi, 0.0, 0.0], (z.size, 1))
    u = np.cross(rot, cen - cen[0])  # rigid rotation about x
    ts = T.tangent_shear(cen, u, rot)
    np.testing.assert_allclose(ts["gamma_y"], 0.0, atol=1e-12)
    # straight axis: gamma_y = dw/dz + rot_x = dw/dz - theta, the function ``decompose`` reads
    zs, w_eb, theta, w_sh = _cantilever(n=60)
    straight = np.column_stack([np.zeros_like(zs), np.zeros_like(zs), zs])
    mean_u = np.column_stack([np.zeros_like(zs), w_eb + w_sh, np.zeros_like(zs)])
    rot = np.column_stack([-theta, np.zeros_like(zs), np.zeros_like(zs)])
    ts = T.tangent_shear(straight, mean_u, rot)
    d = T.decompose(zs, w_eb + w_sh, theta)
    np.testing.assert_allclose(ts["gamma_y"], d["gamma"][1:], rtol=1e-12)
    np.testing.assert_allclose(ts["eps"], 0.0, atol=1e-12)
