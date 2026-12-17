"""Synthetic strip-theory aerodynamics for the FSI analytic ladder (case 3, torsional divergence).

The production two-way flow is ``BEMFSIParticipant`` (``src/aeroelast/solvers/bem/fsi_participant.py``): it reads the
structure's displacements, turns them into per-strip radii and twist (``_compute_deformed_geometry``: ``_section_rotation``
times ``_twist_mesh_to_bem``), rebuilds a BEM solver on that geometry (``_rebuild_bem_solver``), asks it for the strip loads
(``BEMSolver.compute``) and spreads them on the mesh (``ForceProjector.project``).  This module replaces **only** the
aerodynamic law, the ``BEMSolver`` of that pipeline, by classical steady strip theory

    L'(z) = q c a (alpha0 - theta_bem(z)),        Np = L',  Tp = 0,  Cm = 0 about the aerodynamic centre,

with ``theta_bem`` the BEM twist of the station (``AeroStation.twist``, CCBlade's sense: ``alpha = alpha0 - theta_bem``; the
production read hands it over as ``reference + _twist_mesh_to_bem * section_rotation``).  Everything else is inherited
untouched: ``run`` (the preCICE loop), ``_compute_forces``, ``_compute_deformed_geometry``, ``_section_rotation``,
``_resolve_twist_sense``, the ring grouping and ``ForceProjector.project``.

How the seam is cut.  ``BEMFSIParticipant`` names the solver class through the module global ``BEMSolver`` in two places
(``__init__``: the reference solver; ``_rebuild_bem_solver``: the deformed one).  :class:`SyntheticStripParticipant` rebinds
that global to :class:`SyntheticStripSolver` for the duration of exactly those two calls (``unittest.mock.patch.object`` on the
module), so no production file changes and no other participant in the process is affected.

What is faked (and nothing else)
--------------------------------
* The blade is a straight, untwisted, uniform wing: :func:`straight_wing_aero` builds a ``BladeAero`` programmatically
  (``AirfoilAero`` with the flat-plate placeholder outline, no polars; ``aerodynamic_center`` = the chosen fraction of chord;
  prebend, sweep and twist zero).  ``AeroStation.pitch_axis`` is set to 0.5 for the record: the projector never reads it.
* The aerodynamic-centre offset ``e`` is **not** a separate input of the law.  It is realised where the production
  projector puts the section load: ``ForceProjector.__init__`` places the load at
  ``ac_point = ring[LE] + station.airfoil.aerodynamic_center * (ring[TE] - ring[LE])`` (force_projection.py:1096-1103) and
  ``project`` balances ``M_strip = M_ac - (centroid - ac_point) x F_strip`` about the strip centroid (:1365).  With the
  leading edge at ``+x`` (the box's LE is detected by the projector's own ``_section_ends``) and the centroid on the
  elastic axis (the box is doubly symmetric), ``e = (0.5 - aerodynamic_center) * chord``: ``0.25`` gives the AC a quarter
  chord ahead of the elastic axis (divergent), ``0.75`` a quarter chord behind (stabilising).  ``Mp`` is returned as zero.
* End strips.  The projector anchors station 0 at the root of the mesh (force_projection.py:800) and gives every strip
  the width ``r_high - r_low`` (``strip_edges``), so with stations at the root and the tip the two end strips reach half a
  strip beyond the wing.  The law returns the lift per unit **production strip width** ``Np_k = L'_k * covered_k / dr_k``
  (``covered_k`` = the part of strip ``k`` inside ``[r_root, r_tip]``) so that ``Np_k * dr_k`` is the lift over the covered
  span, which is what lands on the nodes the end strip owns.
* Dynamic pressure from ``0.5 * rho * v_inf**2`` (the same ``v_inf`` and ``rho`` the production config passes).
"""

from __future__ import annotations

import functools
from unittest import mock

import numpy as np

from aeroelast.models.blade.aerodynamics import AeroStation, AirfoilAero, BladeAero
from aeroelast.solvers.bem import fsi_participant as _fsi_participant
from aeroelast.solvers.bem.engine import BEMResult
from aeroelast.solvers.bem.force_projection import strip_edges


def straight_wing_aero(
    span: float,
    chord: float,
    n_strips: int,
    aerodynamic_center: float = 0.25,
    thickness_ratio: float = 0.1,
) -> BladeAero:
    """``BladeAero`` of a straight uniform untwisted wing with ``n_strips + 1`` stations from root to tip.

    Station ``k`` sits at ``r = k * span / n_strips`` (root datum: the first station is at ``r = 0``, so the projector's anchor
    ``r_stations = r + (mesh_span_min - r[0])`` is the identity on a mesh rooted at ``z = 0``).

    L5 T64: the projector integrates each station's ``Np`` over CCBlade's trapezoid weight on the path ``[Rhub, r_0 .. r_n, Rtip]`` (hub and tip nodes
    unloaded) and no longer over the radial strip width with mirrored end cells.  The law below (:class:`SyntheticStripSolver`) is written for a
    uniform weight of one spacing at EVERY station, end stations included, so the wing's hub and tip nodes sit one spacing OUTSIDE the first and last
    station (``hub_radius = -span / n_strips``, ``rotor_radius = span + span / n_strips``): CCBlade's end weight ``(r_1 - r_hub) / 2 + (r_1 - r_0) / 2`` is then
    the spacing, equal to the old mirrored cell, and no end station is moved by CCBlade's 1 % rule (it only moves a station that sits ON ``Rhub`` /
    ``Rtip``).  The 17 ``fsi_analytic`` tests that use the law therefore test what they tested before T64.
    """
    outline = np.array(
        [[0.0, 0.0], [0.5, thickness_ratio / 2], [1.0, 0.0], [0.5, -thickness_ratio / 2]]
    )
    airfoil = AirfoilAero(
        name="flat_plate_placeholder",
        coordinates=outline,
        relative_thickness=thickness_ratio,
        aerodynamic_center=float(aerodynamic_center),
        polars=[],
    )
    r = np.linspace(0.0, span, n_strips + 1)
    stations = [
        AeroStation(
            span_fraction=float(rk / span),
            r=float(rk),
            chord=float(chord),
            twist=0.0,
            pitch_axis=0.5,
            airfoil=airfoil,
            prebend=0.0,
            sweep=0.0,
        )
        for rk in r
    ]
    return BladeAero(
        airfoils=[airfoil],
        stations=stations,
        blade_length=float(span),
        hub_radius=-float(span) / n_strips,  # T64: one spacing outside the root station, see the docstring
        rotor_radius=float(span) * (1.0 + 1.0 / n_strips),  # T64: one spacing outside the tip station
        n_blades=1,
    )


class SyntheticStripSolver:
    """Drop-in for ``BEMSolver``: steady strip theory ``Np = q c a (alpha0 - theta_bem - pitch)``.

    Same constructor keywords as ``BEMSolver`` (``rho``, ``mu``, ``precone``, ``tilt``, ``yaw``, ``hub_height``,
    ``shear_exp``; only ``rho`` is used) and the same ``compute(v_inf, omega, pitch, azimuth)`` signature and result type.
    """

    def __init__(
        self, blade_aero: BladeAero, lift_slope: float, alpha0: float, rho: float = 1.225, **ignored
    ):
        self.blade_aero = blade_aero
        self.lift_slope = float(lift_slope)
        self.alpha0 = float(alpha0)
        self.rho = float(rho)

    def compute(self, v_inf: float, omega: float, pitch: float, azimuth: float = 0.0) -> BEMResult:  # noqa: ARG002
        ba = self.blade_aero
        r = np.asarray(ba.r, dtype=float)
        chord = np.asarray(ba.chord, dtype=float)
        twist = np.asarray(ba.twist, dtype=float)
        q = 0.5 * self.rho * float(v_inf) ** 2
        alpha = self.alpha0 - twist - np.deg2rad(float(pitch))
        lift = q * chord * self.lift_slope * alpha  # N/m on the wing
        r_low, r_high = strip_edges(r)
        width = r_high - r_low
        covered = np.minimum(r_high, r[-1]) - np.maximum(r_low, r[0])
        np_ = (
            lift * covered / width
        )  # per unit production strip width (see module docstring, "End strips")
        zeros = np.zeros_like(r)
        return BEMResult(
            r=r,
            Np=np_,
            Tp=zeros.copy(),
            alpha=np.rad2deg(alpha),
            cl=self.lift_slope * alpha,
            cd=zeros.copy(),
            a=zeros.copy(),
            ap=zeros.copy(),
            thrust=float(np.sum(np_ * width)),
            torque=0.0,
            power=0.0,
            cm=zeros.copy(),
            Mp=zeros.copy(),
            cn=self.lift_slope * alpha,
            ct=zeros.copy(),
            W=np.full_like(r, float(v_inf)),
            Re=zeros.copy(),
            chord=chord.copy(),
            twist_deg=np.rad2deg(twist),
        )


class SyntheticStripParticipant(_fsi_participant.BEMFSIParticipant):
    """``BEMFSIParticipant`` whose BEM engine is :class:`SyntheticStripSolver`; nothing else is overridden but the output hook.

    Parameters
    ----------
    lift_slope, alpha0 : float
        ``a`` [1/rad] and the root angle of attack [rad] of the law.
    section_weights : {"production", "equal"}
        ``"production"`` keeps the participant's own choice (skin tributary wall length when the mesh has element
        connectivity, ``section_weights_mode``); ``"equal"`` forces the named fallback (equal nodal weights) by clearing
        ``_skin_edges`` after ``__init__``, the one sensitivity the case reports.
    dump_every : int
        Every ``dump_every``-th converged window (and the last one the caller dumps) ``_write_timestep_output`` also stores
        the nodal displacements and forces in ``<output>/state_<step>.npz`` (``0`` = never).
    """

    def __init__(
        self,
        mesh,
        blade_aero,
        bem_config,
        *,
        lift_slope: float,
        alpha0: float,
        section_weights: str = "production",
        dump_every: int = 0,
        **kwargs,
    ):
        if section_weights not in ("production", "equal"):
            raise ValueError(
                f"section_weights must be 'production' or 'equal', got {section_weights!r}"
            )
        self._law_kwargs = {"lift_slope": float(lift_slope), "alpha0": float(alpha0)}
        self._dump_every = int(dump_every)
        with self._law():
            super().__init__(mesh, blade_aero, bem_config, **kwargs)
        if section_weights == "equal":
            self._skin_edges = None
            self._ring_weight_cache = {}
            self.section_weights_mode = _fsi_participant.SECTION_WEIGHTS_EQUAL_NO_SKIN_EDGES
            self._warned_no_skin_edges = (
                True  # the choice is deliberate here, not a missing-connectivity fallback
            )

    def _law(self):
        """Context in which the module's ``BEMSolver`` name resolves to the synthetic law."""
        return mock.patch.object(
            _fsi_participant,
            "BEMSolver",
            functools.partial(SyntheticStripSolver, **self._law_kwargs),
        )

    def _rebuild_bem_solver(self, r_def, twist_def, prebend=None, presweep=None):
        with self._law():
            return super()._rebuild_bem_solver(r_def, twist_def, prebend, presweep)

    def _write_timestep_output(self, forces, displacements, bem_result, step, time):
        super()._write_timestep_output(forces, displacements, bem_result, step, time)
        if self._dump_every and step % self._dump_every == 0:
            np.savez(
                self._output_folder / f"state_{step:06d}.npz",
                time=time,
                displacements=displacements,
                forces=forces,
            )


def build_synthetic_participant(
    mesh, cfg: dict, config_file: str = "precice-config.xml"
) -> SyntheticStripParticipant:
    """Participant from a case dictionary shaped like the production ``aeroelast-bem-fsi`` YAML plus a ``synthetic`` block.

    ``bem`` / ``output`` / ``omega`` are parsed exactly as ``fsi_participant.build_from_config`` does (``omega`` scalar or the
    ``{initial, mesh, data, vertex}`` dictionary, ``_check_theta_source``); ``synthetic`` carries the law and the wing:
    ``lift_slope``, ``alpha0``, ``chord``, ``span``, ``n_strips``, ``aerodynamic_center``, ``section_weights`` and, when
    ``bem.wall_flow_realisation`` is true, ``wall`` (``e``, ``nu``, ``rho``, ``thickness``: the property of the element set
    ``walls``, as the CLI hands the projector the deck's section properties).
    """
    bem_cfg = dict(cfg.get("bem", {}))
    output_cfg = cfg.get("output", {})
    syn = cfg["synthetic"]
    omega_cfg = bem_cfg.get("omega", 0.0)
    if isinstance(omega_cfg, dict):
        omega_initial = float(omega_cfg.get("initial", 0.0))
        omega_mesh = omega_cfg.get("mesh")
        omega_data = omega_cfg.get("data", "AngularVelocity")
        omega_vertex = omega_cfg.get("vertex", [0.0, 0.0, 0.0])
        theta_data = omega_cfg.get("theta_data", "Theta")
        bem_cfg["omega"] = omega_initial
    else:
        omega_initial = float(omega_cfg)
        omega_mesh, omega_data, omega_vertex, theta_data = (
            None,
            "AngularVelocity",
            [0.0, 0.0, 0.0],
            "Theta",
        )
    _fsi_participant._check_theta_source(omega_mesh, omega_initial)
    aero = straight_wing_aero(
        syn["span"], syn["chord"], int(syn["n_strips"]), syn["aerodynamic_center"]
    )
    element_properties = None
    if bem_cfg.get("wall_flow_realisation", False):
        wall = syn["wall"]
        element_properties = {
            "walls": {
                "type": "isotropic",
                "e": float(wall["e"]),
                "nu": float(wall["nu"]),
                "rho": float(wall["rho"]),
                "thickness": float(wall["thickness"]),
            }
        }
    return SyntheticStripParticipant(
        mesh,
        aero,
        bem_cfg,
        lift_slope=syn["lift_slope"],
        alpha0=syn["alpha0"],
        section_weights=syn.get("section_weights", "production"),
        dump_every=int(output_cfg.get("dump_every", 0)),
        participant=cfg.get("participant", "Fluid"),
        config_file=cfg.get("config_file", config_file),
        coupling_mesh=cfg.get("coupling_mesh", "Fluid-Mesh"),
        displacement_data=cfg.get("displacement_data", "Displacement"),
        force_data=cfg.get("force_data", "Force"),
        output_folder=output_cfg.get("folder", "bem_fsi_results"),
        log_interval=int(output_cfg.get("log_interval", 10)),
        omega_mesh=omega_mesh,
        omega_data=omega_data,
        omega_vertex=omega_vertex,
        element_properties=element_properties,
        theta_data=theta_data,
        write_vtu=bool(output_cfg.get("write_vtu", True)),
    )
