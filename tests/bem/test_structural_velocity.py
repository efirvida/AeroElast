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

    def project(self, bem_result, **kwargs):  # T64: the participant also hands ``strip_lengths``
        return np.zeros((8, 3))


class _Recorder:
    def __init__(self):
        self.calls = []

    def compute(self, *args, **kwargs):
        self.calls.append((args, kwargs))
        return "result"


def _stub(cfg):
    p = object.__new__(fp.BEMFSIParticipant)
    p._bem_cfg = {"wind_speed": 10.59, **cfg}  # the wind speed has no default
    p._strip_node_indices = [np.array([0, 1, 2, 3]), np.array([4, 5, 6, 7]), np.array([], dtype=int)]
    p._projector = _Projector()
    p._bem_solver = _Recorder()
    p._blade_aero = None  # read only by the integration lengths, which are stubbed next (T64: ``_compute_forces`` hands them to ``project``)
    p._integration_lengths = lambda aero: np.ones(N_STRIPS)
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


def test_key_absent_is_on():
    """Default on (odd/tasks/l5-two-way.md L60, L62): an absent key reads the structural velocity."""
    p = _stub({})
    assert p._structural_velocity_enabled() is True
    p._compute_forces(np.zeros((8, 3)), velocities=np.tile([0.0, 2.0, 0.0], (8, 1)))
    (_, kwargs), = p._bem_solver.calls
    assert "structural_velocity" in kwargs


def test_key_off_calls_the_bem_without_the_argument():
    p = _stub({"structural_velocity": False})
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


# ------------------------------------------------------------------- frames at theta != 0

THETA = 0.7  # rad
AXIS = (1.0, 2.0, 2.0)  # not parallel to any strip load direction, so the rotation changes v_n and v_t


def _nodal_velocity():
    """8 nodes of O(1) rotating-frame velocity, all different (so the strip means are not trivially symmetric)."""
    rng = np.random.default_rng(20)
    return rng.uniform(-1.0, 1.0, size=(8, 3))


def _frame_stub():
    p = _stub({"structural_velocity": True})
    p._rotation_axis = AXIS
    p._partner_theta = THETA
    return p


def test_velocity_round_trips_through_the_inertial_write_at_theta_not_zero():
    """Solid writes ``R(theta) v``; the participant read returns ``v`` and the same ``(v_n, v_t)``, theta = 0.7 rad.

    The solid side is ``RotorTransforms::disps_to_inertial`` (``rotor_physics.rs:128-140``): ``out = R . u`` with
    ``R = rotation_matrix(theta)`` (``R[j][0] u0 + R[j][1] u1 + R[j][2] u2``), the same transform the Displacement
    write uses and the one applied to the velocity in ``rotor_fsi.rs``; the Rust side is tested in
    ``interface_velocity_is_rodrigues_rotation_of_the_gathered_velocity``.  ``fp._to_inertial`` is the same ``R . v``
    row-wise (``v @ R.T``), so it stands for the solid's write here.  The read is what ``run()`` applies,
    ``_displacements_from_partner`` (``R^T . v`` with ``_partner_theta``).

    Metric: max |read - v| over the 8x3 components, and max |(v_n, v_t)(read) - (v_n, v_t)(v)|; tolerance 1e-14
    absolute (two 3x3 rotations of O(1) inputs: rounding only, ~1e-16 expected).
    """
    p = _frame_stub()
    v = _nodal_velocity()
    written = fp._to_inertial(v, AXIS, THETA)  # what the solid puts on the coupling mesh
    assert np.max(np.abs(written - v)) > 0.1  # the write really rotates at this theta
    read = p._displacements_from_partner(written)
    assert np.max(np.abs(read - v)) < 1e-14
    for got, want in zip(p._strip_structural_velocity(read), p._strip_structural_velocity(v), strict=True):
        assert np.max(np.abs(got - want)) < 1e-14


def test_skipping_the_read_rotation_changes_the_strip_velocity_at_theta_not_zero():
    """Without the ``R^T`` on the read, ``v_n`` / ``v_t`` at theta = 0.7 rad differ from the rotating-frame values.

    Metric: max |(v_n, v_t)(written, unrotated) - (v_n, v_t)(v)| over the strips with nodes, which must exceed 1e-2 m/s
    for O(1) velocities (observed 0.14 for v_n, 0.24 for v_t; the round trip above is 1.1e-16); this is what makes the round-trip test above able to fail.  The strip
    without nodes is zero in both and excluded.
    """
    p = _frame_stub()
    v = _nodal_velocity()
    written = fp._to_inertial(v, AXIS, THETA)
    unrotated_n, unrotated_t = p._strip_structural_velocity(written)
    v_n, v_t = p._strip_structural_velocity(v)
    assert np.max(np.abs(unrotated_n[:2] - v_n[:2])) > 1e-2
    assert np.max(np.abs(unrotated_t[:2] - v_t[:2])) > 1e-2


# ------------------------------------------------- S10 / T25: moving structure, nobody writes the Velocity


def _moving_pair():
    previous = np.zeros((8, 3))
    current = previous.copy()
    current[3, 1] = 1e-3  # one node moved between two converged windows
    return previous, current


def test_guard_fires_when_the_structure_moves_and_the_velocity_is_all_zero():
    p = _stub({"structural_velocity": True})
    previous, current = _moving_pair()
    with pytest.raises(RuntimeError) as err:
        p._require_written_structural_velocity(previous, current, np.zeros((8, 3)))
    msg = str(err.value)
    assert "solver.rotor.send_velocity_to_precice" in msg
    assert "bem.structural_velocity" in msg
    assert "Velocity" in msg and "preCICE" in msg
    assert "false" in msg  # how to switch the exchange off


def test_guard_does_not_fire_at_the_first_window():
    p = _stub({"structural_velocity": True})
    _, current = _moving_pair()
    assert p._require_written_structural_velocity(None, current, np.zeros((8, 3))) is None


def test_guard_does_not_fire_for_an_unchanged_displacement_with_zero_velocity():
    p = _stub({"structural_velocity": True})
    _, current = _moving_pair()
    assert p._require_written_structural_velocity(current.copy(), current, np.zeros((8, 3))) is None


def test_guard_does_not_fire_with_a_nonzero_velocity():
    p = _stub({"structural_velocity": True})
    previous, current = _moving_pair()
    vel = np.zeros((8, 3))
    vel[5, 2] = 1e-300  # no tolerance: any nonzero component counts as written
    assert p._require_written_structural_velocity(previous, current, vel) is None


def test_guard_does_not_fire_when_the_key_is_false():
    p = _stub({"structural_velocity": False})
    previous, current = _moving_pair()
    assert p._require_written_structural_velocity(previous, current, None) is None
