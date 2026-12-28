"""``bem.deformed_precurve`` (L5 two-way T7 / S7): the BEM receives the deformed out-of-plane axis.

In two-way the participant fed CCBlade ``(r_def, twist_def)`` and kept the reference prebend.  The out-of-plane (flap,
+ downwind) displacement of the axis reached the BEM only through the axial span shortening, so the slope and the
precurve that AeroDyn uses (``BlCrvAC``) were missing: at rated that channel is -134 % of the flexible-minus-rigid
torque delta (``odd/tasks/l5-two-way.md`` L4).  With ``deformed_precurve: true`` each strip's prebend becomes
``prebend_k + mean(u . n)`` over the strip's nodes (``n`` = the load-frame downwind axis), which the engine hands to
CCBlade as ``precurve = +prebend`` (CCBlade's ``x`` is downwind; L5 T45).  Edge/sweep is not fed (sign unresolved, L4).

Physical anchor (the mesh-free stub below, the real IEA 15 MW AeroDyn blade at the rated point, tilt -6 / precone -4):
a **rigid coning** of the blade by ``beta`` about its root, delivered as the displacement field a linear structural
solve would return, must reproduce the rigid BEM with the precone increased by ``beta`` (deck sign: a larger precone
carries the blade downwind; the engine hands CCBlade ``-precone``, whose ``x_az = -r sin(precone) + precurve
cos(precone)`` then moves downwind too).  The fed pair ``(r_def, precurve)`` is
the deformed point of the axis in the blade frame, so the equality is exact up to the terms the first-order field and
the pivot cannot carry:

* the exact rotation moves a point ``(z, y0)`` to ``(z cos b - y0 sin b, z sin b + y0 cos b)``; the field
  ``u = (-b y0, b z)`` plus the participant's shortening ``-b^2 z / 2`` reproduce it to ``O(b^2 y0, b^3 z)``;
* the pivot is the clamped root, 1 m inside the first strip, not the hub centre CCBlade's precone rotates about, which
  translates the rigid blade by ``b (Rhub - 1)`` ~ 0.06 m transversally (no load effect at zero shear, one part in
  ``(Rhub / R) sin(precone)`` through the cone);
* the cant / local-slope terms CCBlade evaluates from ``d precurve / d r`` are first order in ``b`` on both sides.

So the residual is second order, ``O(b^2)``: the tolerance is ``TOL_COEF * b^2`` with ``TOL_COEF = 3``, and the channel is what
closes the gap: the same field with the key off misses precone + ``b`` by ``O(b)`` (measured 6e-3 at ``b = 0.02``, ten
times the key-on residual of 6e-4).  Measured key-on residuals: thrust 1e-5, torque 1e-4 (``b = 0.02``); the per-strip
maximum sits at the tip strips (6e-4 of the peak load at ``b = 0.02``, 1e-3 at 0.04 -- the tip-radius rule and the
pivot, not a clean ``b^2`` power law, which is why no scaling exponent is asserted).  Strip 0 (``r = Rhub``) is left out
of the per-strip comparison: the hub-loss factor is singular there (``Np`` swings 31 -> 114 N/m for a 2e-5 m shift of
the radius) and its load is 0.7 % of the peak.
"""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

from aeroelast.core.config import BEMConfig  # noqa: E402
from aeroelast.solvers.bem import fsi_participant as fp  # noqa: E402
from aeroelast.solvers.bem.engine import BEMSolver  # noqa: E402

from tests.support.openfast_bem import build_blade_aero_from_aerodyn  # noqa: E402
from tests.support.paths import DATA_DIR  # noqa: E402

AD_PRIMARY = DATA_DIR / "reference" / "iea15mw_openfast" / "case" / "IEA-15-240-RWT_AeroDyn15.dat"
V_RATED, RPM_RATED = 10.59, 7.56
OMEGA_RADS = RPM_RATED * 2.0 * np.pi / 60.0
PRECONE_DEG = -4.0
BEM_KWARGS = {"hub_height": 150.0, "shear_exp": 0.0, "precone": PRECONE_DEG, "tilt": -6.0, "yaw": 0.0}
# ``deformed_presweep`` is pinned false: this file's subject is the flap channel, and its stub projector has no edge direction (the edge channel is
# ``test_deformed_presweep.py``'s subject; its key defaults to true since 2026-12-15).
BASE_CFG = {"wind_speed": V_RATED, "omega": OMEGA_RADS, "pitch": 0.0, "deformed_twist": False, "deformed_presweep": False}
ROOT_Z = -1.0  # the clamped root station, 1 m inside the first strip (the first strip sits at z = 0 on the deck grid)
TOL_COEF = 3.0
AZIMUTHS = (0.0, 90.0)


class _Projector:
    """``project`` is unused here; the BEM result is what the test reads."""

    def project(self, bem_result, **kwargs):  # T64: the participant also hands ``strip_lengths``
        return np.zeros((1, 3))


def _stub(cfg):
    """A participant with exactly the state ``_compute_forces`` reads: one node per strip on the reference axis."""
    if not AD_PRIMARY.exists():
        pytest.skip(f"AeroDyn reference not present: {AD_PRIMARY}")
    ba = build_blade_aero_from_aerodyn(AD_PRIMARY)
    n = len(ba.stations)
    z = ba.r - ba.hub_radius
    y0 = np.asarray(ba.prebend, dtype=float)  # mesh y = prebend: windIO x, negative upwind, y positive downwind
    coords = np.vstack([np.column_stack([np.zeros(n), y0, z]), [0.0, 0.0, ROOT_Z]])  # last node: the clamped root
    p = object.__new__(fp.BEMFSIParticipant)
    p._bem_cfg = dict(cfg)
    p._blade_aero = ba
    p._bem_solver_kwargs = dict(BEM_KWARGS)
    p._bem_solver = BEMSolver(ba, **BEM_KWARGS)
    p._projector = _Projector()
    p._span_dir = np.array([0.0, 0.0, 1.0])
    p._normal_dir = np.array([0.0, 1.0, 0.0])
    p._ref_coords = coords
    p._strip_node_indices = [np.array([k]) for k in range(n)]
    p._strip_ring_indices = [np.array([k]) for k in range(n)]
    p._ref_r = np.asarray(ba.r, dtype=float).copy()
    p._ref_twist = np.asarray(ba.twist, dtype=float).copy()
    p._twist_mesh_to_bem = -1.0
    p._strip_span = z.copy()
    p._root_span = ROOT_Z
    p._current_omega = OMEGA_RADS
    p._azimuth_offset = 0.0
    p._partner_theta = 0.0
    return p


def _coning_field(p, beta):
    """Displacement a linear solve returns for a rigid rotation ``beta`` [rad] about the root, + downwind (+y)."""
    c = p._ref_coords
    u = np.zeros_like(c)
    u[:, 1] = beta * (c[:, 2] - ROOT_Z)  # flap: along the downwind normal
    u[:, 2] = -beta * c[:, 1]  # first-order axial term of the rotation of the prebent axis
    return u


def _loads(p, u, azimuth):
    p._partner_theta = np.radians(azimuth)
    _, res = p._compute_forces(u)
    return res


def _rigid_precone_loads(p, beta, azimuth):
    kw = dict(BEM_KWARGS, precone=PRECONE_DEG + np.degrees(beta))
    return BEMSolver(p._blade_aero, **kw).compute(V_RATED, RPM_RATED, 0.0, azimuth=azimuth)


def _residual(p, beta):
    """Largest relative deviation (thrust, torque, per-strip Np, Tp over their peak) of the coned field vs precone + beta."""
    u = _coning_field(p, beta)
    worst = 0.0
    for az in AZIMUTHS:
        got = _loads(p, u, az)
        ref = _rigid_precone_loads(p, beta, az)
        worst = max(
            worst,
            abs(got.thrust / ref.thrust - 1.0),
            abs(got.torque / ref.torque - 1.0),
            float(np.max(np.abs(got.Np[1:] - ref.Np[1:])) / np.max(np.abs(ref.Np))),
            float(np.max(np.abs(got.Tp[1:] - ref.Tp[1:])) / np.max(np.abs(ref.Tp))),
        )
    return worst


def test_rigid_coning_through_the_new_path_equals_precone_plus_beta():
    beta = 0.02
    p = _stub({**BASE_CFG, "deformed_precurve": True})
    res = _residual(p, beta)
    assert res < TOL_COEF * beta**2, f"coning residual {res:.3e} exceeds {TOL_COEF} b^2 = {TOL_COEF * beta**2:.3e}"
    # the channel is what closes it: the same field with the key off misses precone + beta by O(beta)
    off = _stub({**BASE_CFG, "deformed_precurve": False})
    assert _residual(off, beta) > 5.0 * res


def test_larger_coning_stays_inside_the_second_order_band():
    p = _stub({**BASE_CFG, "deformed_precurve": True})
    off = _stub({**BASE_CFG, "deformed_precurve": False})
    beta = 0.04
    res = _residual(p, beta)
    assert res < TOL_COEF * beta**2
    assert _residual(off, beta) > 5.0 * res


def test_key_off_is_the_reference_prebend_path_bit_for_bit():
    """The key is stated: since 2026-12-28 an absent key means true (``test_absent_key_is_the_key_on``)."""
    beta = 0.02
    for cfg in ({**BASE_CFG, "deformed_precurve": False},):
        p = _stub(cfg)
        u = _coning_field(p, beta)
        r_def, twist_def = p._compute_deformed_geometry(u)
        solver, _ = p._rebuild_bem_solver(r_def, twist_def)  # HEAD's two-argument call, reference prebend
        ref = solver.compute(V_RATED, RPM_RATED, 0.0, azimuth=0.0)
        got = _loads(p, u, 0.0)
        for name in ("Np", "Tp", "thrust", "torque", "power"):
            np.testing.assert_array_equal(getattr(got, name), getattr(ref, name))
        assert p._compute_deformed_prebend(u) is None
        np.testing.assert_array_equal(solver.rotor.precurve[:-1], np.asarray(p._blade_aero.prebend)[:-1])
        assert solver.rotor.precurveTip == p._blade_aero.prebend[-1]


def test_key_on_feeds_prebend_plus_downwind_displacement_and_nothing_else():
    p = _stub({**BASE_CFG, "deformed_precurve": True})
    n = len(p._blade_aero.stations)
    u = np.zeros_like(p._ref_coords)
    u[:n, 1] = np.linspace(0.0, 5.0, n)  # flap, + downwind
    u[:n, 0] = 7.0  # edge: not fed
    u[:n, 2] = 3.0  # axial: not fed (it is r_def's business)
    pre = p._compute_deformed_prebend(u)
    np.testing.assert_allclose(pre, np.asarray(p._blade_aero.prebend) + u[:n, 1], rtol=0, atol=1e-12)
    r_def, twist_def = p._compute_deformed_geometry(u)
    solver, _ = p._rebuild_bem_solver(r_def, twist_def, prebend=pre)
    # CCBlade: precurve = +prebend (CCBlade re-interpolates the tip entry; the tip value is precurveTip)
    np.testing.assert_allclose(solver.rotor.precurve[:-1], pre[:-1], rtol=0, atol=1e-12)
    assert solver.rotor.precurveTip == pytest.approx(pre[-1], abs=1e-12)
    # downwind flap moves the tip downwind = more positive precurve (CCBlade's x, and its precurve, are positive downwind)
    assert solver.rotor.precurveTip > np.asarray(p._blade_aero.prebend)[-1]


def test_empty_strip_keeps_its_reference_prebend():
    p = _stub({**BASE_CFG, "deformed_precurve": True})
    p._strip_node_indices[3] = np.array([], dtype=int)
    u = _coning_field(p, 0.02)
    pre = p._compute_deformed_prebend(u)
    assert pre[3] == p._blade_aero.prebend[3]
    assert pre[4] != p._blade_aero.prebend[4]


def test_absent_key_is_the_key_on():
    absent, on = _stub(dict(BASE_CFG)), _stub({**BASE_CFG, "deformed_precurve": True})
    u = _coning_field(on, 0.02)
    got, ref = _loads(absent, u, 0.0), _loads(on, u, 0.0)
    for name in ("Np", "Tp", "thrust", "torque", "power"):
        np.testing.assert_array_equal(getattr(got, name), getattr(ref, name))


def test_config_key_exists_and_defaults_on():
    """The default changed from false to true on 2026-12-28."""
    assert BEMConfig.__dataclass_fields__["deformed_precurve"].default is True
    assert BEMConfig(deformed_precurve=False).deformed_precurve is False
