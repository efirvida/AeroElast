"""The tangent-frame EI must not depend on which stations are read (odd/tasks/l3-v2-closure.md T25, L32).

``SectionalExtractor.ei_from_static_response(frame="tangent")`` reads EI = M / kappa with M the moment of the tip load
about each station centroid.  The load acts on the last station of the full membership (the tip); the moment arm must
be measured to that point.  Until the L3 v2 closure the arm was measured to the last *selected* station, so passing a
``stations`` subset (as S-1 does with the 49 bay centres) shortened every arm by the gap between that station and the
tip: on a prismatic tube the extracted EI drifted from -1 % at the root to -100 % at the last station, and on the IEA 15
MW blade it read EI_flap ~4 % low mid-span.  Selecting stations is a reading choice; it must not change the physics.

The comparison window avoids the two end zones of a short box, where the reading is not a beam property: the clamped
root (+3.6 % at 0.4 m, warping and ovalisation restrained) and the load-introduction zone of the tip forces (the last
~1.5 flange widths, where equal nodal forces bend the 4 m flanges out of their plane).
"""

from __future__ import annotations

import sys

import numpy as np
import pytest

pytest.importorskip("_aeroelast", reason="Rust backend not available")

from tests.support.paths import REPO_ROOT  # noqa: E402

sys.path.insert(0, str(REPO_ROOT / "tools"))

import diagnose_s1_gj_tube as tube  # noqa: E402

from aeroelast.postprocess.sectional import SectionalExtractor  # noqa: E402

LENGTH = 24.0
#: clean window: away from the clamped root and from the tip load-introduction zone (module docstring)
WINDOW = (6.0, 14.0)


def _exact_ei(mesh, props):
    """EI about x and y of the mid-surface section at z = 0: wall strips' parallel-axis + own bending terms."""
    pts = np.array([n.coords for n in mesh.nodes if abs(n.coords[2]) < 1e-9])[:, :2]
    c = pts.mean(axis=0)
    pts = pts[np.argsort(np.arctan2(pts[:, 1] - c[1], pts[:, 0] - c[0]))]
    prop = next(iter(props.values()))
    e_mod, t = prop.material.E, prop.thickness
    ixx = iyy = 0.0
    for a, b in zip(pts, np.roll(pts, -1, axis=0), strict=True):
        seg = float(np.linalg.norm(b - a))
        m, d = 0.5 * (a + b) - c, (b - a) / seg
        ixx += t * seg * m[1] ** 2 + t * seg ** 3 / 12.0 * d[1] ** 2 + seg * t ** 3 / 12.0 * d[0] ** 2
        iyy += t * seg * m[0] ** 2 + t * seg ** 3 / 12.0 * d[0] ** 2 + seg * t ** 3 / 12.0 * d[1] ** 2
    return e_mod * ixx, e_mod * iyy


@pytest.fixture(scope="module")
def tube_readings():
    g_layer = np.full(int(round(LENGTH / tube.ES)), tube.G_UNIFORM)
    mesh, props, _zl = tube.build_tube(g_layer, "rect", tube.T_WALL, length=LENGTH)
    mesh.coords_array = np.asarray([n.coords for n in mesh.nodes], dtype=float)
    ext = SectionalExtractor(mesh, props)
    rec: dict = {}
    full = ext.ei_from_static_response(props, frame="tangent", info=rec)
    stations = np.arange(0.5, 16.0, 1.0)  # a subset that stops 8 m inboard of the tip, as S-1's bays stop short of it
    sub = ext.ei_from_static_response(props, frame="tangent", stations=stations, solutions=rec["solutions"])
    return [np.asarray(v) for v in full], [np.asarray(v) for v in sub], _exact_ei(mesh, props)


def test_station_subset_does_not_change_the_ei_read_at_a_kept_station(tube_readings):
    (z_all, fl_all, ed_all), (z_sub, fl_sub, ed_sub), _ = tube_readings
    keep = (z_sub >= WINDOW[0]) & (z_sub <= WINDOW[1])
    assert keep.sum() >= 5
    for z, fl, ed in zip(z_sub[keep], fl_sub[keep], ed_sub[keep], strict=True):
        k = int(np.argmin(np.abs(z_all - z)))
        assert abs(z_all[k] - z) < 1e-9
        assert fl == pytest.approx(fl_all[k], rel=2e-3), f"EI_flap at z={z:.2f} depends on the station subset"
        assert ed == pytest.approx(ed_all[k], rel=2e-3), f"EI_edge at z={z:.2f} depends on the station subset"


def test_subset_reading_recovers_the_exact_ei_of_a_prismatic_tube(tube_readings):
    _, (z_sub, fl_sub, ed_sub), (ei_x, ei_y) = tube_readings
    keep = (z_sub >= WINDOW[0]) & (z_sub <= WINDOW[1])
    # flap bends about x (load in y), edge about y (load in x); 1 % covers the shell's own wall-bending and the
    # mid-surface idealisation, and is 4x tighter than the bias this test was written against
    np.testing.assert_allclose(fl_sub[keep], ei_x, rtol=0.01, err_msg="EI_flap of a prismatic tube")
    np.testing.assert_allclose(ed_sub[keep], ei_y, rtol=0.01, err_msg="EI_edge of a prismatic tube")
