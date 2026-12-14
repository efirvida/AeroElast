"""L5 T31 (aero-model term) after the T45 frame fix: what ``l5tw_t31_aero_term.our_strips`` reports about the CCBlade geometry.

``BEMSolver`` hands CCBlade its own frame since T45 (x downwind: cone, ``x_az`` and ``precurve`` positive = upwind / downwind / downwind, the opposite of the deck).
T31 compares these read-backs with AeroDyn's cone (``precone + BlCrvAng``, deck sign: negative = upwind) and stored them in that sign before T45, so ``our_strips``
reports them at the deck sign: ``cone_deg`` negative = upwind, ``x_az`` positive = upwind of the old (mirrored) frame, ``precurve = -prebend``.  The weights (``cos cone``,
``z_az``, path length) are even under the mirror and are not touched.
"""

from __future__ import annotations

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t31_aero_term as M  # noqa: E402


def test_deck_sign_geometry_negates_cone_x_and_precurve_only():
    cone, x, pc = M.deck_sign_geometry(np.radians([4.0, -2.0]), np.array([-1.0, 2.0]), np.array([0.5, -3.0]))
    np.testing.assert_allclose(cone, [-4.0, 2.0], atol=1e-12)
    np.testing.assert_array_equal(x, [1.0, -2.0])
    np.testing.assert_array_equal(pc, [-0.5, 3.0])


def test_deck_sign_geometry_does_not_mutate_its_inputs():
    x = np.array([1.0, 2.0])
    pc = np.array([3.0, 4.0])
    M.deck_sign_geometry(np.zeros(2), x, pc)
    np.testing.assert_array_equal(x, [1.0, 2.0])
    np.testing.assert_array_equal(pc, [3.0, 4.0])


@pytest.fixture(scope="module")
def strips():
    import l5tw_t4_run as T4

    ba, kw, v, rpm, pitch = T4.production_bem()
    su = SimpleNamespace(T4=T4, ba=ba, kw=kw, v=v, rpm=rpm, pitch=pitch)
    tw = np.array([s.twist for s in ba.stations], float)
    return ba, M.our_strips(su, np.array([s.prebend for s in ba.stations], float), ba.r.copy(), tw)


def test_our_strips_reports_the_deck_sign_of_the_cone(strips):
    """The rigid IEA 15 MW blade leans upwind: the deck-sign cone is negative everywhere (T37: -9.64 .. -3.21 deg), as AeroDyn's ``precone + BlCrvAng``."""
    _ba, o = strips
    assert np.all(o["cone_deg"] < 0.0)
    assert o["cone_deg"].min() == pytest.approx(-9.6416, abs=0.01)
    assert o["cone_deg"].max() == pytest.approx(-3.2099, abs=0.01)


def test_our_strips_reports_precurve_and_x_az_at_the_deck_frame(strips):
    ba, o = strips
    np.testing.assert_allclose(o["precurve"][:-1], -np.asarray(ba.prebend)[:-1], atol=1e-12)  # the end station is re-interpolated by CCBlade
    assert o["x_az"][-1] > 12.0  # T42: +12.43 m at the tip in the deck-sign frame (upwind positive), the value stored before T45


def test_our_strips_weights_and_loads_are_unchanged_by_the_sign(strips):
    """The mirror leaves the quadrature (cos cone, z_az, path) and the azimuth-mean loads alone: it closes on CCBlade's own thrust and torque."""
    _ba, o = strips
    assert o["T_quad"] / o["T_ccblade"] - 1.0 == pytest.approx(0.0, abs=2e-3)
    assert o["Q_quad"] / o["Q_ccblade"] - 1.0 == pytest.approx(0.0, abs=2e-3)
    assert np.all(o["z_az"] > 0.0)
