"""The BEM->shell load frame takes ``Np`` along the normal to the LOCAL undeformed blade tangent (S40, D1, T62).

``odd/tasks/l3-v2-closure.md`` L102 (D1): the projector used one frame for the whole blade, the normal of the blade's
global (coned) span, so a prebent blade carried ``cos(precone)`` along the rotor axis but not the prebend slope that
CCBlade/AeroDyn put in the same factor.  CCBlade (``bem.f90::thrustTorque`` L330 and ``defineCurvature`` L166-L207)
integrates ``T = int Np cos(cone) ds`` with ``cone`` the **total** cone angle at each station: the precone plus the
local prebend slope, the mean of the two adjacent secant angles ``atan2(-d x_az, d z_az)`` of the path
``[Rhub, r_1 .. r_n, Rtip]`` (the hub node at precurve 0, the tip node at ``precurveTip``).  This test pins the rule
against CCBlade's own ``definecurvature`` as the oracle, never against the projector's code:

* every strip's net ``Np`` force is perpendicular to the local tangent ``t = (0, sin cone, cos cone)`` (coned mesh: tip
  to ``-y`` for a negative precone), in the shell's frame where ``cone`` is positive toward the downwind ``+y``: minus the
  cone of CCBlade's own frame (``x`` downwind, positive = upwind; the engine hands CCBlade ``-precone`` and ``precurve =
  +prebend``, L5 T45), which is what the oracle below converts; has magnitude ``Np L`` and the axial (rotor-axis ``+y``) component
  ``Np L cos(cone)``, ``L`` CCBlade's own trapezoid weight of the station (L5 T64: until then the radial strip width ``dr``);
* the axial resultant of the blade is ``sum Np L cos(cone)`` (the rule stated in the issue, in CCBlade's length);
* the tangential force stays on ``+x`` (the cone and the prebend are about ``x``), the torque lever is untouched;
* ``verify()`` uses the same frame;
* a straight, uncone blade is bit-identical to the old frame (``+y`` only) and a coned blade with no prebend keeps the
  old ``cos(precone)`` (the PRESERVE cases).

Synthetic mesh and BEM arrays, no mesh generator: fast.
"""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")

from ccblade import _bem  # noqa: E402

from aeroelast.core.mesh.cone import cone_directions, cone_mesh  # noqa: E402
from aeroelast.models.blade.aerodynamics import AeroStation, BladeAero  # noqa: E402
from aeroelast.solvers.bem.engine import BEMSolver  # noqa: E402
from aeroelast.solvers.bem.force_projection import ForceProjector  # noqa: E402
from tests.validation.bem.test_force_projection import (  # noqa: E402
    _make_rectangular_mesh,
    _make_simple_blade_aero,
    _make_uniform_bem_result,
)

N_STATIONS = 11
SPAN = 20.0
HUB = 3.0
PRECONE_DEG = -4.0
PREBEND_TIP = -1.5  # m, upwind, quadratic in the span like the windIO reference axis outboard
NP, TP = 1000.0, 300.0


def _prebent_blade(prebend_tip: float, ends_on_hub_and_tip: bool = False) -> BladeAero:
    """``N_STATIONS`` uniform stations with a quadratic prebend.

    By default ``Rhub`` lies below the first station and ``Rtip`` above the last one (end segments of nonzero length).
    ``ends_on_hub_and_tip=True`` is the deck's layout (IEA 15 MW: first station on ``Rhub``, last on ``Rtip``), where
    CCBlade's constructor moves the end stations inward before it builds the cone.
    """
    r0 = HUB if ends_on_hub_and_tip else HUB + 0.5
    base = _make_simple_blade_aero(N_STATIONS, r0, SPAN)
    stations = []
    for st in base.stations:
        eta = (st.r - r0) / SPAN
        stations.append(
            AeroStation(
                span_fraction=eta,
                r=st.r,
                chord=st.chord,
                twist=st.twist,
                pitch_axis=st.pitch_axis,
                prebend=float(prebend_tip * eta**2),
                airfoil=st.airfoil,
            )
        )
    return BladeAero(
        airfoils=base.airfoils,
        stations=stations,
        blade_length=SPAN,
        hub_radius=HUB,
        rotor_radius=r0 + SPAN if ends_on_hub_and_tip else r0 + SPAN + 0.5,
        n_blades=3,
    )


def _ccblade_cone(blade: BladeAero, precone_deg: float) -> np.ndarray:
    """Total cone angle at each station (rad, positive toward the downwind normal) from the CCBlade rotor the BEM builds (oracle).

    The rotor's own ``r`` / ``precurve`` / ``Rhub`` / ``Rtip`` / ``precurveTip`` (after its constructor's end-point
    adjustment) go to CCBlade's own ``definecurvature``; nothing of the projector's code is used.  CCBlade's cone is
    positive upwind (its ``x`` is downwind and the engine hands it ``-precone``, ``+prebend``); the shell frame of the
    projector is positive downwind, so the oracle returns minus CCBlade's value.
    """
    rotor = BEMSolver(blade, precone=precone_deg).rotor
    if rotor.precurve is None or not np.any(rotor.precurve):
        precurve = np.zeros(len(rotor.r))
    else:
        precurve = rotor.precurve
    r = np.concatenate(([rotor.Rhub], rotor.r, [rotor.Rtip]))
    curve = np.concatenate(([0.0], precurve, [rotor.precurveTip]))
    cone = _bem.definecurvature(r, curve, np.zeros_like(r), rotor.precone)[3]
    return -np.asarray(cone)[1:-1]


def _projector(blade: BladeAero, precone_deg: float):
    mesh, _ = _make_rectangular_mesh(n_span=41, n_chord=5, span_length=SPAN, chord_length=1.0)
    span, normal = cone_directions(precone_deg)
    cone_mesh(mesh, precone_deg, (0.0, 0.0, 0.0))
    return mesh, ForceProjector(mesh, blade, span_direction=span, normal_direction=normal)


def _strip_forces(projector: ForceProjector, forces: np.ndarray) -> np.ndarray:
    return np.array([forces[s.node_indices].sum(axis=0) for s in projector._strips])


def _ccblade_lengths(blade: BladeAero, precone_deg: float) -> np.ndarray:
    """The length CCBlade integrates each station's load over (T64): the weights ``(s_{k+1} - s_{k-1}) / 2`` of its trapezoid over the path
    ``[Rhub, r_1 .. r_n, Rtip]``, from CCBlade's own ``definecurvature`` on the arrays the rotor holds (oracle; nothing of the projector's)."""
    rotor = BEMSolver(blade, precone=precone_deg).rotor
    curve = np.zeros(len(rotor.r)) if rotor.precurve is None else rotor.precurve
    r = np.concatenate(([rotor.Rhub], rotor.r, [rotor.Rtip]))
    cfull = np.concatenate(([0.0], curve, [rotor.precurveTip]))
    s = np.asarray(_bem.definecurvature(r, cfull, np.zeros_like(r), rotor.precone)[4])
    return 0.5 * (s[2:] - s[:-2])


@pytest.mark.parametrize("precone_deg", [PRECONE_DEG, 0.0])
@pytest.mark.parametrize("ends_on_hub_and_tip", [False, True])
def test_np_rides_the_normal_to_the_local_tangent_cone_plus_prebend(precone_deg, ends_on_hub_and_tip):
    blade = _prebent_blade(PREBEND_TIP, ends_on_hub_and_tip)
    mesh, projector = _projector(blade, precone_deg)
    bem = _make_uniform_bem_result(blade, Np_val=NP, Tp_val=0.0)
    cone = _ccblade_cone(blade, precone_deg)
    assert np.ptp(cone) > np.radians(1.0), "synthetic blade must carry a spread of local cones"

    forces = projector.project(bem)
    f_strip = _strip_forces(projector, forces)
    dr = _ccblade_lengths(blade, precone_deg)
    tangent = np.stack([np.zeros_like(cone), np.sin(cone), np.cos(cone)], axis=1)

    np.testing.assert_allclose(np.linalg.norm(f_strip, axis=1), NP * dr, rtol=1e-9)
    np.testing.assert_allclose(np.einsum("ij,ij->i", f_strip, tangent), 0.0, atol=1e-8 * NP * dr.max())
    np.testing.assert_allclose(f_strip[:, 1], NP * dr * np.cos(cone), rtol=1e-9)  # axial = Np dr cos(local cone)
    np.testing.assert_allclose(f_strip[:, 0], 0.0, atol=1e-8 * NP * dr.max())
    np.testing.assert_allclose(forces[:, 1].sum(), np.sum(NP * dr * np.cos(cone)), rtol=1e-9)


def test_axial_resultant_is_not_the_global_span_cos_precone_alone():
    """The old rule (one cos(precone) for the blade) misses the prebend slope by the amount the issue names."""
    blade = _prebent_blade(PREBEND_TIP)
    _, projector = _projector(blade, PRECONE_DEG)
    bem = _make_uniform_bem_result(blade, Np_val=NP, Tp_val=0.0)
    axial = projector.project(bem)[:, 1].sum()
    dr = _ccblade_lengths(blade, PRECONE_DEG)
    old_rule = np.sum(NP * dr * np.cos(np.radians(PRECONE_DEG)))
    assert abs(axial / old_rule - 1.0) > 1e-4, "the prebend slope must move the axial resultant"
    assert axial < old_rule  # upwind prebend adds to the cone: cos(precone + slope) < cos(precone)


def test_tangential_force_stays_on_x_and_verify_uses_the_same_frame():
    blade = _prebent_blade(PREBEND_TIP)
    _, projector = _projector(blade, PRECONE_DEG)
    bem = _make_uniform_bem_result(blade, Np_val=NP, Tp_val=TP)
    forces = projector.project(bem)
    dr = _ccblade_lengths(blade, PRECONE_DEG)
    np.testing.assert_allclose(forces[:, 0].sum(), np.sum(TP * dr), rtol=1e-9)
    check = projector.verify(bem, forces)
    assert check["force_error"] < 1e-8 * np.sum(NP * dr)


def test_straight_uncone_blade_is_bit_identical_to_the_plain_rotor_normal():
    blade = _prebent_blade(0.0)
    mesh, _ = _make_rectangular_mesh(n_span=41, n_chord=5, span_length=SPAN, chord_length=1.0)
    projector = ForceProjector(mesh, blade, span_direction=[0, 0, 1])
    bem = _make_uniform_bem_result(blade, Np_val=NP, Tp_val=TP)
    forces = projector.project(bem)
    dr = _ccblade_lengths(blade, 0.0)
    f_strip = _strip_forces(projector, forces)
    assert all(projector._strip_load_normal(k) is projector._rotor_normal_dir for k in range(N_STATIONS))  # the old frame
    np.testing.assert_allclose(f_strip[:, 2], 0.0, atol=1e-10)  # no spanwise strip force: the frame is exactly (x, y)
    np.testing.assert_allclose(forces[:, 1].sum(), np.sum(NP * dr), rtol=1e-12)


def test_coned_blade_without_prebend_keeps_cos_precone():
    blade = _prebent_blade(0.0)
    _, projector = _projector(blade, PRECONE_DEG)
    bem = _make_uniform_bem_result(blade, Np_val=NP, Tp_val=0.0)
    dr = _ccblade_lengths(blade, PRECONE_DEG)
    # no prebend: the local cone is the precone at every strip (the end segments of the path too)
    np.testing.assert_allclose(_ccblade_cone(blade, PRECONE_DEG), np.radians(PRECONE_DEG), atol=1e-12)
    forces = projector.project(bem)
    np.testing.assert_allclose(forces[:, 1].sum(), np.sum(NP * dr) * np.cos(np.radians(PRECONE_DEG)), rtol=1e-9)
