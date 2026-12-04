"""L5 two-way T7 / S7: the displacement field of ``tools/l5tw_t7_check.py`` is read back by the production participant as intended."""

import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t7_check as C  # noqa: E402

from tests.support.openfast_bem import build_blade_aero_from_aerodyn  # noqa: E402
from tests.support.paths import DATA_DIR  # noqa: E402

AD = DATA_DIR / "reference" / "iea15mw_openfast" / "case" / "IEA-15-240-RWT_AeroDyn15.dat"
KW = {"hub_height": 150.0, "shear_exp": 0.0, "precone": -4.0, "tilt": -6.0}


def test_first_order_axial_vanishes_on_a_straight_axis_and_is_positive_when_flap_straightens_a_prebent_axis():
    z = np.linspace(0.0, 100.0, 11)
    flap = 0.01 * z**2
    np.testing.assert_allclose(C.first_order_axial(z, np.zeros_like(z), flap), 0.0, atol=1e-12)
    ax = C.first_order_axial(z, -4.0 * (z / 100.0) ** 2, flap)  # upwind prebend, downwind flap: the axis straightens, its span projection grows
    assert ax[-1] > 0.0


def test_the_field_is_read_back_by_the_production_geometry():
    if not AD.exists():
        pytest.skip(f"AeroDyn reference not present: {AD}")
    ba = build_blade_aero_from_aerodyn(AD)
    p = C.make_participant(ba, KW, 10.59, 7.56, 0.0, {"deformed_twist": True, "deformed_radius": False, "deformed_precurve": True})
    n = len(ba.stations)
    flap = np.linspace(0.0, 10.0, n)
    edge = np.linspace(0.0, -1.0, n)
    omega = np.radians(np.linspace(0.0, -3.0, n))
    u = C.displacement_field(p, flap, edge, omega, np.zeros(n))
    _, twist = p._compute_deformed_geometry(u)
    np.testing.assert_allclose(twist, p._ref_twist - omega, atol=1e-9)  # sense -1: bem twist = ref - mesh rotation
    np.testing.assert_allclose(p._compute_deformed_prebend(u), ba.prebend + flap, atol=1e-12)
