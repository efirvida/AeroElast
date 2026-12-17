"""The force projector applies to the structure the same aerodynamic load CCBlade integrates (L5 T64, S5 S11; T63 Q3).

CCBlade's ``Np`` / ``Tp`` are forces per unit length ALONG THE BLADE (``ccblade.py`` ``distributedAeroLoads``: "force per unit length
... (N/m)").  ``bem.f90::thrustTorque`` integrates them by the trapezoid over the path length ``s`` of ``[Rhub, r_1 .. r_n, Rtip]``
(``defineCurvature``: ``ds = sqrt(d precurve^2 + d presweep^2 + d r^2)``) with zero loads at the hub and tip nodes:
``T = int Np cos(cone) ds``, ``Q = int Tp z_az ds``.  The projector used to multiply them by the radial strip width ``dr`` (midpoints
of the station radii, the first / last strip extended by a mirrored half cell): the length of the unrolled axis instead of the path
(``ds / dr = 1 / cos(prebend slope)``, 0.2 % rigid, 0.7-0.9 % at the T51 mean state) and a different end rule (+0.15..+0.34 %).
T63 measured it: ``logs/l5_twoway/t63/README.md`` Q3.

Every oracle here is CCBlade's own: ``_bem.thrusttorque`` / ``_bem.definecurvature`` on the arrays the rotor the BEM builds holds
(after its constructor's end-point adjustment); nothing of the projector's rule is used to state an expectation.

Pinned:

1. a prebent, coned blade with non-uniform loads (nonzero at the first / last station): the nodal axial resultant equals CCBlade's
   ``T`` within 1e-3, for both end layouts (stations inside ``Rhub`` / ``Rtip``; stations ON ``Rhub`` / ``Rtip``, the deck's layout);
2. the same for the torque in the definition CCBlade uses: the tangential-force-times-radius part (CCBlade's ``Q`` has no presweep
   lever), the strip tangential force times CCBlade's ``z_az``;
3. the official IEA 15 MW blade at the rated point on a prescribed deformed state (parabolic flap deflection of rated size, tip 14 m),
   ``deformed_precurve`` on, with ``deformed_load_direction`` on (nodal axial == CCBlade ``T``) and off (the load direction is the reference
   one by design, so the like-for-like is CCBlade's sum with the REFERENCE cone: the length measure is what is pinned), torque in both;
4. a straight, unconed blade whose hub / tip sit one station spacing outside the first / last station (where CCBlade's end weight equals
   the old mirrored half cell) is unchanged to round-off, also against the old rule ``sum Np dr``;
5. ``verify`` uses the same lengths as ``project``.

The official blade on the production N20 mesh at rest (item 3 of the task statement) is in ``test_production_load_conservation.py``.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

from ccblade import _bem  # noqa: E402

from aeroelast.core.mesh.cone import cone_directions, cone_mesh  # noqa: E402
from aeroelast.models.blade.aerodynamics import BladeAero  # noqa: E402
from aeroelast.solvers.bem.engine import BEMSolver  # noqa: E402
from aeroelast.solvers.bem.force_projection import ForceProjector  # noqa: E402
from tests.validation.bem import test_deformed_precurve as pc  # noqa: E402
from tests.validation.bem.test_force_projection import (  # noqa: E402
    _make_rectangular_mesh,
    _make_simple_blade_aero,
    _make_uniform_bem_result,
)
from tests.validation.bem.test_load_frame_local_tangent import (  # noqa: E402
    N_STATIONS,
    PRECONE_DEG,
    PREBEND_TIP,
    SPAN,
    _ccblade_cone,
    _prebent_blade,
    _projector,
)

TOL = 1.0e-3  # the task's bound: nodal resultant over CCBlade's integral


def _loads(blade: BladeAero, np_scale: float = 1000.0, tp_scale: float = 300.0):
    """Non-uniform loads, nonzero at the first and last station (so the end rule is exercised)."""
    bem = _make_uniform_bem_result(blade, Np_val=1.0, Tp_val=1.0)
    eta = np.linspace(0.0, 1.0, len(blade.stations))
    return dataclasses.replace(
        bem,
        Np=np_scale * (1.0 + 0.6 * np.sin(2.5 * eta) + 0.4 * eta),
        Tp=tp_scale * (1.2 - 0.5 * eta**2),
    )


def _ccblade_oracle(rotor, Np, Tp):
    """CCBlade's own ``T``, ``Q``, per-station ``z_az`` and path weights, on the arrays ``rotor`` holds."""
    zeros = np.zeros(len(rotor.r))
    curve = zeros if rotor.precurve is None else np.asarray(rotor.precurve, float)
    sweep = zeros if rotor.presweep is None else np.asarray(rotor.presweep, float)
    t, _y, _z, q, _m = _bem.thrusttorque(Np, Tp, rotor.r, curve, sweep, rotor.precone, rotor.Rhub, rotor.Rtip, rotor.precurveTip, rotor.presweepTip)
    rfull = np.concatenate(([rotor.Rhub], rotor.r, [rotor.Rtip]))
    cfull = np.concatenate(([0.0], curve, [rotor.precurveTip]))
    sfull = np.concatenate(([0.0], sweep, [rotor.presweepTip]))
    _x, _y_az, z_az, _cone, s = _bem.definecurvature(rfull, cfull, sfull, rotor.precone)
    weights = 0.5 * (s[2:] - s[:-2])  # the trapezoid, station by station (zero end loads)
    return float(t), float(q), np.asarray(z_az)[1:-1], np.asarray(weights)


def _nodal_torque_part(projector: ForceProjector, forces: np.ndarray, z_az: np.ndarray) -> float:
    """Tangential force of each strip times CCBlade's lever: the part of the torque CCBlade's ``Q`` defines."""
    t_hat = np.asarray(projector._rotor_tangential_dir)
    return float(sum(float((forces[s.node_indices] @ t_hat).sum()) * z_az[k] for k, s in enumerate(projector._strips)))


@pytest.mark.parametrize("ends_on_hub_and_tip", [False, True])
@pytest.mark.parametrize("precone_deg", [PRECONE_DEG, 0.0])
def test_nodal_thrust_and_torque_equal_ccblades_integrals_on_a_prebent_blade(ends_on_hub_and_tip, precone_deg):
    blade = _prebent_blade(PREBEND_TIP, ends_on_hub_and_tip)
    _, projector = _projector(blade, precone_deg)
    bem = _loads(blade)
    t_ccb, q_ccb, z_az, weights = _ccblade_oracle(BEMSolver(blade, precone=precone_deg).rotor, bem.Np, bem.Tp)
    forces = projector.project(bem)

    thrust = float(forces[:, 1].sum())  # the rotor axis is +y
    torque = _nodal_torque_part(projector, forces, z_az)
    assert thrust / t_ccb - 1.0 == pytest.approx(0.0, abs=TOL), f"nodal axial / CCBlade T - 1 = {thrust / t_ccb - 1.0:+.3e}"
    assert torque / q_ccb - 1.0 == pytest.approx(0.0, abs=TOL), f"nodal Qt / CCBlade Q - 1 = {torque / q_ccb - 1.0:+.3e}"
    # the integration length itself: CCBlade's trapezoid weights times Np is the strip force magnitude (the normal force of the strip)
    f_strip = np.array([forces[s.node_indices].sum(axis=0) for s in projector._strips])
    np.testing.assert_allclose(np.linalg.norm(f_strip - np.outer(f_strip @ projector._rotor_tangential_dir, projector._rotor_tangential_dir), axis=1), bem.Np * weights, rtol=1e-6)
    np.testing.assert_allclose(f_strip @ projector._rotor_tangential_dir, bem.Tp * weights, rtol=1e-6)


def test_straight_unconed_blade_with_hub_and_tip_one_spacing_outside_is_unchanged_to_round_off():
    """Uniform stations, ``Rhub`` / ``Rtip`` one spacing outside the first / last station: CCBlade's end weight is the old mirrored half cell."""
    n, r0, span = 11, 5.0, 20.0
    base = _make_simple_blade_aero(n, r0, span)
    spacing = span / (n - 1)
    blade = BladeAero(
        airfoils=base.airfoils,
        stations=base.stations,
        blade_length=span,
        hub_radius=r0 - spacing,
        rotor_radius=r0 + span + spacing,
        n_blades=3,
    )
    mesh, _ = _make_rectangular_mesh(n_span=41, n_chord=5, span_length=SPAN, chord_length=1.0)
    projector = ForceProjector(mesh, blade, span_direction=[0, 0, 1])
    bem = _loads(blade)
    dr = projector.strip_widths(bem)
    forces = projector.project(bem)
    old_rule = float(np.sum(bem.Np * dr))
    assert float(forces[:, 1].sum()) == pytest.approx(old_rule, rel=1e-12)
    assert float(forces[:, 0].sum()) == pytest.approx(float(np.sum(bem.Tp * dr)), rel=1e-12)
    t_ccb, _, _, _ = _ccblade_oracle(BEMSolver(blade).rotor, bem.Np, bem.Tp)
    assert float(forces[:, 1].sum()) == pytest.approx(t_ccb, rel=1e-9)


def test_verify_uses_the_integration_lengths_of_project():
    blade = _prebent_blade(PREBEND_TIP, ends_on_hub_and_tip=True)
    _, projector = _projector(blade, PRECONE_DEG)
    bem = _loads(blade)
    forces = projector.project(bem)
    check = projector.verify(bem, forces)
    assert check["force_error"] < 1e-8 * float(np.abs(bem.Np).sum())
    t_ccb, _, _, _ = _ccblade_oracle(BEMSolver(blade, precone=PRECONE_DEG).rotor, bem.Np, bem.Tp)
    assert check["force_bem"][1] / t_ccb - 1.0 == pytest.approx(0.0, abs=TOL)


# --------------------------------------------------------------------------------------------------
# the official blade on a prescribed deformed state
# --------------------------------------------------------------------------------------------------
TIP_FLAP = 14.0  # m, the rated size (T51 mean state: flap 14 m)


def _official_participant(cfg):
    p = pc._stub(cfg)
    ba = p._blade_aero
    n = len(ba.stations)
    mesh, _ = _make_rectangular_mesh(n_span=1200, n_chord=3, span_length=float(ba.r[-1] - ba.r[0]), chord_length=1.0)
    span, normal = cone_directions(pc.PRECONE_DEG)
    cone_mesh(mesh, pc.PRECONE_DEG, (0.0, 0.0, 0.0))
    p._projector = ForceProjector(mesh, ba, span_direction=span, normal_direction=normal)
    assert all(len(s.node_indices) for s in p._projector._strips), "every strip needs nodes for the conservation statement"
    z = ba.r - ba.hub_radius
    u = np.zeros_like(p._ref_coords)
    u[:n, 1] = TIP_FLAP * (z / z[-1]) ** 2  # parabolic flap deflection, downwind
    return p, u


@pytest.mark.parametrize("follow", [True, False])
def test_official_blade_deformed_state_nodal_resultants_equal_ccblades_integrals(follow):
    cfg = {**pc.BASE_CFG, "deformed_precurve": True, "deformed_load_direction": follow}
    p, u = _official_participant(cfg)
    forces, res = p._compute_forces(u)
    r_def, twist_def = p._compute_deformed_geometry(u)
    solver, _ = p._rebuild_bem_solver(r_def, twist_def, prebend=p._compute_deformed_prebend(u))
    t_ccb, q_ccb, z_az, weights = _ccblade_oracle(solver.rotor, res.Np, res.Tp)
    thrust = float(forces[:, 1].sum())
    torque = _nodal_torque_part(p._projector, forces, z_az)
    assert torque / q_ccb - 1.0 == pytest.approx(0.0, abs=TOL), f"nodal Qt / CCBlade Q - 1 = {torque / q_ccb - 1.0:+.3e}"
    if follow:
        assert thrust / t_ccb - 1.0 == pytest.approx(0.0, abs=TOL), f"nodal axial / CCBlade T - 1 = {thrust / t_ccb - 1.0:+.3e}"
    else:
        # key off: Np keeps the REFERENCE normal by design (T58), so the like-for-like is CCBlade's sum with the reference total cone
        cone_ref = _ccblade_cone(p._blade_aero, pc.PRECONE_DEG)
        expected = float(np.sum(res.Np * weights * np.cos(cone_ref)))
        assert thrust / expected - 1.0 == pytest.approx(0.0, abs=TOL), f"nodal axial / sum Np L cos(reference cone) - 1 = {thrust / expected - 1.0:+.3e}"
        # and the direction effect is a different, larger and named thing (T58): the downwind flap lowers the total upwind cone, so
        # CCBlade's deformed cos(cone) is larger than the reference direction's and its T is larger than the nodal axial force
        assert thrust / t_ccb - 1.0 < -TOL
    # the deformed state is a real one: a slope that matters
    assert float(np.max(np.abs(p._compute_deformed_prebend(u) - p._blade_aero.prebend))) > 0.9 * TIP_FLAP


# --------------------------------------------------------------------------------------------------
# the lengths themselves: the arrays CCBlade holds, the edge coordinate, the precone, the refusals
# --------------------------------------------------------------------------------------------------
def _swept(blade: BladeAero, tip_sweep: float) -> BladeAero:
    stations = [dataclasses.replace(st, sweep=float(tip_sweep * ((st.r - blade.r[0]) / (blade.r[-1] - blade.r[0])) ** 2)) for st in blade.stations]
    return BladeAero(airfoils=blade.airfoils, stations=stations, blade_length=blade.blade_length, hub_radius=blade.hub_radius, rotor_radius=blade.rotor_radius, n_blades=blade.n_blades)


@pytest.mark.parametrize("ends_on_hub_and_tip", [False, True])
@pytest.mark.parametrize("precone_deg", [PRECONE_DEG, 0.0])
def test_strip_lengths_are_ccblades_trapezoid_weights_with_the_edge_coordinate_and_without_the_precone(ends_on_hub_and_tip, precone_deg):
    from aeroelast.solvers.bem.force_projection import ccblade_strip_lengths

    blade = _swept(_prebent_blade(PREBEND_TIP, ends_on_hub_and_tip), 2.0)
    rotor = BEMSolver(blade, precone=precone_deg, use_presweep=True).rotor
    assert rotor.presweep is not None and np.ptp(rotor.presweep) > 1.0
    _, _, _, oracle = _ccblade_oracle(rotor, np.ones(len(rotor.r)), np.ones(len(rotor.r)))
    got = ccblade_strip_lengths(blade.r, blade.prebend, blade.sweep, blade.hub_radius, blade.tip_radius)
    np.testing.assert_allclose(got, oracle, rtol=1e-12, atol=0.0)
    # presweep lengthens the path; precone does not enter it
    flat = ccblade_strip_lengths(blade.r, blade.prebend, None, blade.hub_radius, blade.tip_radius)
    assert np.all(got >= flat - 1e-15) and np.any(got > flat + 1e-6)
    other = BEMSolver(blade, precone=precone_deg + 7.0, use_presweep=True).rotor
    np.testing.assert_allclose(_ccblade_oracle(other, np.ones(len(rotor.r)), np.ones(len(rotor.r)))[3], oracle, rtol=1e-12)


def test_projector_default_lengths_are_the_reference_blade_path_and_a_wrong_shape_is_refused():
    blade = _prebent_blade(PREBEND_TIP, ends_on_hub_and_tip=True)
    _, projector = _projector(blade, PRECONE_DEG)
    bem = _loads(blade)
    _, _, _, oracle = _ccblade_oracle(BEMSolver(blade, precone=PRECONE_DEG).rotor, bem.Np, bem.Tp)
    np.testing.assert_allclose(projector.integration_lengths(bem), oracle, rtol=1e-12)
    np.testing.assert_allclose(projector.project(bem), projector.project(bem, strip_lengths=oracle), rtol=1e-11, atol=1e-9)  # the same lengths, round-off apart
    np.testing.assert_array_equal(projector.project(bem), projector.project(bem, strip_lengths=projector.integration_lengths(bem)))
    np.testing.assert_array_equal(projector.integration_lengths(bem, oracle), oracle)
    with pytest.raises(ValueError, match="strip_lengths"):
        projector.project(bem, strip_lengths=oracle[:-1])
    with pytest.raises(ValueError, match="strip_lengths"):
        projector.verify(bem, projector.project(bem), strip_lengths=np.ones(N_STATIONS + 1))


def test_participant_hands_the_edge_coordinate_only_when_the_bem_was_handed_it():
    p = pc._stub({**pc.BASE_CFG, "deformed_precurve": True})
    ba = p._blade_aero
    swept = _swept(ba, 3.0)
    off = p._integration_lengths(swept)  # the stub's solver kwargs carry no ``use_presweep``: CCBlade got no presweep
    p._bem_solver_kwargs["use_presweep"] = True
    on = p._integration_lengths(swept)
    assert np.all(on >= off - 1e-15) and np.any(on > off + 1e-6)
    from aeroelast.solvers.bem.force_projection import ccblade_strip_lengths

    np.testing.assert_array_equal(off, ccblade_strip_lengths(swept.r, swept.prebend, None, swept.hub_radius, swept.tip_radius))
    np.testing.assert_array_equal(on, ccblade_strip_lengths(swept.r, swept.prebend, swept.sweep, swept.hub_radius, swept.tip_radius))
