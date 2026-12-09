"""``bem.structural_velocity`` (L5 two-way T20 / S9): the blade's structural velocity enters the BEM inflow.

AeroDyn forms the relative inflow of a blade node as ``DisturbedInflow - BladeMotion%TranslationVel`` and projects it on
the blade axes (``SetInputsForBEMT``); without that term a flapping blade has no aerodynamic damping.  Here the strip-mean
structural velocity (rotating frame, the Newmark ``v`` of the structure) is resolved on the two directions the BEM loads
are applied on and removed from CCBlade's inflow:

* ``v_n`` along ``+Np`` (flap, downwind): ``Vx <- Vx - v_n`` (a blade moving downwind sees less axial wind);
* ``v_t`` along ``+Tp`` (the sense of rotation): ``Vy <- Vy + v_t`` (a blade moving ahead sees more tangential wind).

Metrics and tolerances, stated before measuring:

* no velocity, or a zero velocity: every array of the result is **bit-identical** to the call without the argument
  (``array_equal``; ``x - 0.0`` and ``x + 0.0`` are exact);
* a uniform ``v_n = c`` on a rotor without cone, tilt, yaw, shear or prebend (so ``Vx == Uinf`` at every station) equals
  a wind speed ``Uinf - c``: ``Np``, ``Tp``, ``alpha`` to ``rtol 1e-9``.  The two inflows differ by one rounding of
  ``Uinf - c``; 1e-9 is the slack left for CCBlade's Brent root find (``xtol`` 2e-12), not a physical bound;
* ``v_t = dOmega * r`` on the same rotor (``Vy == Omega r``) equals a rotor speed ``Omega + dOmega``: same metric,
  same ``rtol 1e-9``;
* sign (the damping sense): a uniform downwind flap velocity lowers the flap load, ``sum(dNp * v_n) < 0``, at the rated
  point (attached flow).  No magnitude is asserted: the quasi-steady ``1/2 rho c W Cl_alpha`` slope is a frozen-wake
  value the BEM (induction responds) does not reproduce, and no tolerance for that gap has been justified.
* participant: the strip velocity is the strip-mean nodal velocity projected on the load directions (1e-15 absolute: two
  dot products of exact inputs); ``bem.structural_velocity`` absent or ``false`` calls the BEM without the argument.
"""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

from aeroelast.models.blade.aerodynamics import load_blade_aero  # noqa: E402
from aeroelast.solvers.bem import fsi_participant as fp  # noqa: E402
from aeroelast.solvers.bem.engine import BEMSolver  # noqa: E402

V_INF = 10.659  # m/s, IEA 15 MW rated
OMEGA_RPM = 7.518
PITCH = 0.0
RTOL = 1e-9
FIELDS = ("Np", "Tp", "alpha", "cl", "cd", "a", "ap", "Mp")


@pytest.fixture(scope="module")
def bem(iea_blade_yaml):
    """Rotor with ``Vx == Uinf`` and ``Vy == Omega r`` at every station (no cone, tilt, yaw, shear, prebend)."""
    return BEMSolver(
        load_blade_aero(iea_blade_yaml),
        precone=0.0,
        tilt=0.0,
        yaw=0.0,
        shear_exp=0.0,
        use_prebend=False,
    )


@pytest.fixture(scope="module")
def baseline(bem):
    return bem.compute(V_INF, OMEGA_RPM, PITCH)


def _n(bem):
    return bem.blade_aero.r.size


def test_no_velocity_and_zero_velocity_are_bit_identical(bem, baseline):
    zero = (np.zeros(_n(bem)), np.zeros(_n(bem)))
    for sv in (None, zero):
        res = bem.compute(V_INF, OMEGA_RPM, PITCH, structural_velocity=sv)
        for name in FIELDS:
            assert np.array_equal(getattr(res, name), getattr(baseline, name)), name
        assert (res.thrust, res.torque, res.power) == (baseline.thrust, baseline.torque, baseline.power)


def test_hook_is_removed_after_the_call(bem, baseline):
    bem.compute(V_INF, OMEGA_RPM, PITCH, structural_velocity=(np.full(_n(bem), 1.0), np.zeros(_n(bem))))
    after = bem.compute(V_INF, OMEGA_RPM, PITCH)
    for name in FIELDS:
        assert np.array_equal(getattr(after, name), getattr(baseline, name)), name


def test_uniform_flap_velocity_equals_a_lower_wind_speed(bem):
    c = 0.7  # m/s downwind
    moving = bem.compute(V_INF, OMEGA_RPM, PITCH, structural_velocity=(np.full(_n(bem), c), np.zeros(_n(bem))))
    slower = bem.compute(V_INF - c, OMEGA_RPM, PITCH)
    for name in ("Np", "Tp", "alpha"):
        np.testing.assert_allclose(getattr(moving, name), getattr(slower, name), rtol=RTOL, atol=0.0, err_msg=name)
    assert moving.thrust == pytest.approx(slower.thrust, rel=RTOL)
    assert moving.torque == pytest.approx(slower.torque, rel=RTOL)


def test_tangential_velocity_equals_a_higher_rotor_speed(bem):
    d_rpm = 0.2
    # CCBlade's own radii: the engine evaluates the two end stations slightly inside the hub / tip radius
    # (rotor.r differs from blade_aero.r there), and Vy == Omega r holds for the radius CCBlade uses.
    v_t = d_rpm * 2.0 * np.pi / 60.0 * bem.rotor.r
    moving = bem.compute(V_INF, OMEGA_RPM, PITCH, structural_velocity=(np.zeros(_n(bem)), v_t))
    faster = bem.compute(V_INF, OMEGA_RPM + d_rpm, PITCH)
    for name in ("Np", "Tp", "alpha"):
        np.testing.assert_allclose(getattr(moving, name), getattr(faster, name), rtol=RTOL, atol=0.0, err_msg=name)


def test_downwind_flap_velocity_lowers_the_flap_load(bem, baseline):
    v_n = np.full(_n(bem), 0.5)
    moving = bem.compute(V_INF, OMEGA_RPM, PITCH, structural_velocity=(v_n, np.zeros(_n(bem))))
    assert float(np.sum((moving.Np - baseline.Np) * v_n)) < 0.0


@pytest.mark.parametrize(
    "bad",
    [
        (np.zeros(3), np.zeros(3)),  # wrong length
        (np.zeros(1),),  # not a pair
    ],
)
def test_malformed_velocity_is_rejected(bem, bad):
    with pytest.raises(ValueError, match="structural_velocity"):
        bem.compute(V_INF, OMEGA_RPM, PITCH, structural_velocity=bad)


def test_non_finite_velocity_is_rejected(bem):
    v = np.zeros(_n(bem))
    v[2] = np.nan
    with pytest.raises(ValueError, match="structural_velocity"):
        bem.compute(V_INF, OMEGA_RPM, PITCH, structural_velocity=(v, np.zeros(_n(bem))))


# --------------------------------------------------------------------------- participant

N_STRIPS = 3
NORMALS = [np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.8, -0.6]), np.array([0.0, 1.0, 0.0])]
TANGENT = np.array([-1.0, 0.0, 0.0])


class _Projector:
    _rotor_tangential_dir = TANGENT

    def _strip_load_normal(self, k):
        return NORMALS[k]

    def project(self, bem_result):
        return np.zeros((8, 3))


class _Recorder:
    def __init__(self):
        self.calls = []

    def compute(self, *args, **kwargs):
        self.calls.append((args, kwargs))
        return "result"


def _stub(cfg):
    p = object.__new__(fp.BEMFSIParticipant)
    p._bem_cfg = dict(cfg)
    p._strip_node_indices = [np.array([0, 1, 2, 3]), np.array([4, 5, 6, 7]), np.array([], dtype=int)]
    p._projector = _Projector()
    p._bem_solver = _Recorder()
    p._current_omega = 0.787
    p._azimuth_deg = lambda: 0.0
    return p


def test_strip_velocity_is_the_mean_nodal_velocity_on_the_load_directions():
    p = _stub({"structural_velocity": True})
    vel = np.zeros((8, 3))
    vel[:4] = [[1.0, 2.0, 3.0], [1.0, 4.0, 3.0], [3.0, 2.0, 5.0], [3.0, 4.0, 5.0]]  # mean (2, 3, 4)
    vel[4:] = [0.5, -1.0, 2.0]
    v_n, v_t = p._strip_structural_velocity(vel)
    np.testing.assert_allclose(v_n, [3.0, -0.8 - 1.2, 0.0], rtol=0.0, atol=1e-15)
    np.testing.assert_allclose(v_t, [-2.0, -0.5, 0.0], rtol=0.0, atol=1e-15)


@pytest.mark.parametrize("cfg", [{}, {"structural_velocity": False}])
def test_key_off_calls_the_bem_without_the_argument(cfg):
    p = _stub(cfg)
    assert p._structural_velocity_enabled() is False
    p._compute_forces(np.zeros((8, 3)), velocities=np.ones((8, 3)))
    (_, kwargs), = p._bem_solver.calls
    assert "structural_velocity" not in kwargs


def test_key_on_hands_the_strip_velocity_to_the_bem():
    p = _stub({"structural_velocity": True})
    p._compute_forces(np.zeros((8, 3)), velocities=np.tile([0.0, 2.0, 0.0], (8, 1)))
    (_, kwargs), = p._bem_solver.calls
    v_n, v_t = kwargs["structural_velocity"]
    np.testing.assert_allclose(v_n, [2.0, 1.6, 0.0], rtol=0.0, atol=1e-15)
    np.testing.assert_allclose(v_t, [0.0, 0.0, 0.0], rtol=0.0, atol=1e-15)


@pytest.mark.parametrize("bad", ["yes", 1, 0.0, None])
def test_non_boolean_key_is_rejected(bad):
    with pytest.raises(ValueError, match="bem.structural_velocity"):
        _stub({"structural_velocity": bad})._structural_velocity_enabled()
