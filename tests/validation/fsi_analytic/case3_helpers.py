"""Case 3 of the FSI analytic ladder: torsional divergence of a straight uniform cantilever wing (steady strip theory).

Frames and signs (the whole case, one place)
-------------------------------------------
* Mesh frame: span ``+z`` (root ``z = 0``), chord ``x`` with the **leading edge at +x**, thickness/lift axis ``y`` (downwind,
  the direction ``Np`` pushes).  The box is doubly symmetric, so the elastic axis (shear centre) and the section centroid are at
  ``x = y = 0``; the helper measures the shear centre instead of assuming it.
* ``theta`` of the closed form is the elastic **nose-up** twist: positive when the angle of attack rises.  A rotation about
  ``+z`` carries the leading edge (``+x``) toward ``+y`` (``z x x = y``), i.e. downwind: it **is** nose-up, ``theta = +omega_z``
  (the participant's ``_resolve_twist_sense``, fsi_participant.py:1054-1101, returns ``-1`` for the BEM twist, whose sense is
  ``alpha = alpha0 - theta_bem``).
* ``e`` is the distance of the aerodynamic centre **ahead of** (toward ``+x``) the elastic axis; ``e > 0`` diverges.

Closed form (derived here, checked by substitution in ``test_case3_closed_form.py``)
-----------------------------------------------------------------------------------
Steady strip theory, lift per unit span at the aerodynamic centre ``L' = q c a (alpha0 + theta)``; torsional equilibrium of the
elastic axis ``GJ theta'' + e L' = 0``, ``theta(0) = 0`` (clamped), ``theta'(l) = 0`` (free tip):

    theta'' + lam2 theta = -lam2 alpha0,    lam2 = q c e a / GJ

particular solution ``-alpha0``, general ``A cos(lam z) + B sin(lam z) - alpha0``; ``theta(0) = 0`` gives ``A = alpha0``,
``theta'(l) = 0`` gives ``B = alpha0 tan(lam l)``:

    theta(z) = alpha0 [cos(lam z) + tan(lam l) sin(lam z) - 1],      theta(l) = alpha0 (1 / cos(lam l) - 1)

Divergence is ``lam l = pi/2``: ``q_D = pi^2 GJ / (4 l^2 e c a)``.  Without feedback (``L' = q c a alpha0``) the same equation
gives ``theta_ow(z) = (q c e a alpha0 / GJ)(l z - z^2 / 2)``.  With ``e < 0`` (``lam2 = -mu^2``): ``theta = alpha0 [cosh(mu z) -
tanh(mu l) sinh(mu z) - 1]``, tip ``alpha0 (1 / cosh(mu l) - 1) < 0``.

Published statement checked against: the "Divergence" section of Wikipedia "Aeroelasticity" (fetched 2026-12-08), which
derives ``GJ theta'' = -M'`` with ``M' = C U^2 (theta + alpha0)``, ``theta'' + lam^2 theta = -lam^2 alpha0``,
``lam^2 = C U^2 / GJ`` and states for the clamped-free wing ``theta = alpha0 [tan(lam L) sin(lam y) + cos(lam y) - 1]``,
divergence at ``lam L = pi/2``; it cites Hodges and Pierce, *Introduction to Structural Dynamics and Aeroelasticity*,
Cambridge University Press, 2002 (doi 10.1017/cbo9780511809170), the static aeroelasticity chapter.  (``C U^2 = q c e a``.)
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from tests.validation.benchmarks.analytic_beam_helpers import E, LENGTH, NU, RHO, build_box

# --- the wing: a closed isotropic thin-walled box, root clamped -----------------------------------------------------------
SPAN = LENGTH  # 30 m, analytic_beam_helpers.LENGTH (build_box takes no length argument)
CHORD = 1.0  # box width along x [m]: the aerodynamic chord (the projector's LE/TE are the ring's x extremes)
DEPTH = 0.5  # box height along y [m]
WALL = 0.01  # wall thickness [m]
G = E / (2.0 * (1.0 + NU))
LIFT_SLOPE = 2.0 * np.pi  # a [1/rad]
RHO_AIR = 1.225  # the participant's default air_density; q = 0.5 rho v^2 is built from it


def bredt_gj() -> float:
    """Bredt-Batho torsional rigidity of the mid-surface box: ``G 4 A^2 t / p`` [N m^2]."""
    area = CHORD * DEPTH
    perimeter = 2.0 * (CHORD + DEPTH)
    return G * 4.0 * area**2 * WALL / perimeter


# --- closed form ----------------------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class Divergence:
    """The clamped-free uniform wing of the closed form: ``e`` is signed (``+`` = aerodynamic centre ahead of the axis)."""

    gj: float
    span: float
    chord: float
    e: float
    lift_slope: float
    alpha0: float

    def lam2(self, q: float) -> float:
        return q * self.chord * self.e * self.lift_slope / self.gj

    @property
    def q_divergence(self) -> float:
        """``pi^2 GJ / (4 l^2 e c a)``; only defined for ``e > 0``."""
        if self.e <= 0.0:
            raise ValueError(
                "a wing whose aerodynamic centre is not ahead of the elastic axis has no divergence pressure"
            )
        return np.pi**2 * self.gj / (4.0 * self.span**2 * self.e * self.chord * self.lift_slope)

    def q_from_ratio(self, ratio: float) -> float:
        return ratio * self.q_divergence

    def theta(self, z, q: float) -> np.ndarray:
        """Two-way elastic twist [rad], nose-up positive."""
        z = np.asarray(z, dtype=float)
        lam2 = self.lam2(q)
        if lam2 > 0.0:
            lam = np.sqrt(lam2)
            return self.alpha0 * (np.cos(lam * z) + np.tan(lam * self.span) * np.sin(lam * z) - 1.0)
        if lam2 < 0.0:
            mu = np.sqrt(-lam2)
            return self.alpha0 * (np.cosh(mu * z) - np.tanh(mu * self.span) * np.sinh(mu * z) - 1.0)
        return np.zeros_like(z)

    def theta_oneway(self, z, q: float) -> np.ndarray:
        """No-feedback twist: ``(q c e a alpha0 / GJ)(l z - z^2 / 2)``."""
        z = np.asarray(z, dtype=float)
        kappa = q * self.chord * self.e * self.lift_slope * self.alpha0 / self.gj
        return kappa * (self.span * z - 0.5 * z**2)

    def tip_amplification(self, q: float) -> float:
        """``theta_tw(l) / theta_ow(l)`` (closed forms)."""
        return float(self.theta(self.span, q) / self.theta_oneway(self.span, q))

    def discrete_strips(
        self, q: float, n_strips: int, feedback: bool = True
    ) -> tuple[np.ndarray, np.ndarray]:
        """Closed-form beam under the production strip law: piecewise-constant lift, read at the strip station.

        Stations ``z_k = k l / n`` (``k = 0..n``); strip ``k`` is ``[z_k - dr/2, z_k + dr/2] cap [0, l]``, carries
        ``L_k = q c a (alpha0 + feedback * theta_k)`` uniformly, and ``theta_k`` is the beam twist at ``z_k`` (the station).
        The beam is exact (``theta(z) = (1/GJ) int_0^l min(z, s) e L(s) ds``).  Returns the station twists ``theta_k`` and the
        strip edges ``(2, n + 1)``; :meth:`theta_at` evaluates the profile.
        """
        dr = self.span / n_strips
        z_st = dr * np.arange(n_strips + 1)
        edges = np.stack([np.maximum(z_st - dr / 2.0, 0.0), np.minimum(z_st + dr / 2.0, self.span)])
        green = _min_integral(
            z_st[:, None], edges[0][None, :], edges[1][None, :]
        )  # int_{strip k} min(z_j, s) ds
        lam2 = q * self.chord * self.e * self.lift_slope / self.gj
        rhs = lam2 * self.alpha0 * green.sum(axis=1)
        if not feedback:
            return rhs, edges
        return np.linalg.solve(np.eye(n_strips + 1) - lam2 * green, rhs), edges

    def theta_at(self, z, q: float, n_strips: int, feedback: bool = True) -> np.ndarray:
        """Profile of :meth:`discrete_strips` at arbitrary ``z``."""
        theta_k, edges = self.discrete_strips(q, n_strips, feedback)
        lam2 = q * self.chord * self.e * self.lift_slope / self.gj
        load = lam2 * (
            self.alpha0 + (theta_k if feedback else np.zeros_like(theta_k))
        )  # e L_k / GJ per unit length
        z = np.asarray(z, dtype=float)
        return (
            _min_integral(z[:, None], edges[0][None, :], edges[1][None, :]) * load[None, :]
        ).sum(axis=1)


def _min_integral(z, a, b):
    """``int_a^b min(z, s) ds`` for ``a <= b``, broadcasting."""
    lo = np.minimum(np.maximum(z, a), b)  # part of [a, b] below z is [a, lo]; above is [lo, b]
    return 0.5 * (lo**2 - a**2) + z * (b - lo)


# --- tolerances (metric: tip twist and span profile normalised by the tip value, reference: the closed form with the model's
# own measured GJ and elastic axis).  Written before the two-process runs; no band is widened to pass.
#
# One-way (projection + twist read, no feedback): 2 %.  Budget, from effects that exist before any flow is run:
#   * load placement, -dz/l: the projector gives a strip the rings of the half-open band [r_low, r_high), whose centroid sits half
#     a ring (dz/2) inboard of the station, so the loads act dz/2 inboard and the tip twist is low by dz/l = 0.625 % at 160 rings;
#   * GJ definition: the interior-slope GJ and the tip-compliance GJ of the same discrete model differ by 0.4 %;
#   * estimator: the production read (skin tributary weights) and the equal-weights fallback differ by 0.8-1.9 % of the local
#     twist on the same field; 1.0 % is allowed for the production one.
# Two-way: the same budget propagated through the closed-form feedback.  An error eps in lam2 = q c e a / GJ (or in the loads
# per unit twist) changes the tip twist by S(q/q_D) eps, S = d ln theta_tip / d ln lam2 = (x/2) sec x tan x / (sec x - 1) with
# x = (pi/2) sqrt(q/q_D) (S = 1 for the one-way limit): 1.25 / 1.68 / 2.53 / 5.04 at q/q_D = 0.2 / 0.4 / 0.6 / 0.8.  A flat 2 %
# band is also reported: near divergence it cannot be met by any model whose stiffness or load is off by more than 0.4 %.
TOLERANCE_ONE_WAY = 0.020
# Load conservation through the production projector: an algebraic identity of the minimum-norm solve (float64, 6x6 solve).
TOLERANCE_LOAD = 1.0e-9
# Two-process run against the preCICE-free fixed point of the same configuration (same projector, read, K): the coupling
# convergence limit is 1e-4 relative on Displacement and Force per window; the contraction q/q_D = 0.8 leaves at most
# 1e-4 * 0.8 / (1 - 0.8) = 4e-4 of the data, plus a settling residual below 1e-4: 2e-3 of the tip twist is the band.
TOLERANCE_DYNAMIC_VS_STATIC = 2.0e-3


def two_way_sensitivity(ratio: float, behind: bool = False) -> float:
    """``S = d ln |theta_tip| / d ln |lam2|`` of the closed form at ``q / q_ref = ratio`` (see the tolerance note above).

    ``behind``: the aerodynamic centre behind the axis (``lam2 < 0``, tip ``alpha0 (1/cosh x - 1)``).
    """
    x = 0.5 * np.pi * np.sqrt(ratio)
    if behind:
        return float(0.5 * x * np.tanh(x) / np.cosh(x) / (1.0 - 1.0 / np.cosh(x)))
    return float(0.5 * x * (1.0 / np.cos(x)) * np.tan(x) / (1.0 / np.cos(x) - 1.0))


def tolerance_two_way(ratio: float, behind: bool = False) -> float:
    """The one-way budget propagated through the feedback; never below the one-way budget itself."""
    return TOLERANCE_ONE_WAY * max(1.0, two_way_sensitivity(ratio, behind))


# --- the structure --------------------------------------------------------------------------------------------------------
def build_wing(nspan: int, nwall: int, triangles: bool = False):
    """``build_box`` with the wing's cross-section: ``(asm, mesh, indices, ring)``, root ring ``indices[0]`` clamped."""
    return build_box(nspan, nwall, width=CHORD, height=DEPTH, thickness=WALL, triangles=triangles)


class WingStructure:
    """Static linear model of a ``build_wing`` case: reduced K factorised once (the same K the assembler hands the solver)."""

    def __init__(self, case):
        self.asm, self.mesh, self.indices, self.ring = case
        self.n_dof = self.asm.dofs_count
        rows, cols, vals = self.asm._rust.assemble_k()
        self.k = coo_matrix((vals, (rows, cols)), shape=(self.n_dof, self.n_dof)).tocsc()
        fixed = (self.indices[0, :, None] * 6 + np.arange(6)).ravel()
        self.free = np.setdiff1d(np.arange(self.n_dof), fixed)
        self._lu = splu(self.k[self.free][:, self.free].tocsc())
        self.z = np.array([self.mesh.nodes[int(i)].coords[2] for i in self.indices[:, 0]])
        self.coords = self.mesh.coords_array

    def solve(self, f: np.ndarray) -> np.ndarray:
        """Full-DOF displacement for a full-DOF load vector (clamped root eliminated)."""
        u = np.zeros(self.n_dof)
        u[self.free] = self._lu.solve(f[self.free])
        return u

    def node_forces_to_dofs(self, forces: np.ndarray) -> np.ndarray:
        f = np.zeros(self.n_dof)
        f.reshape(-1, 6)[:, :3] = forces
        return f

    def displacements(self, u: np.ndarray) -> np.ndarray:
        """``(n_nodes, 3)`` translations of a full-DOF vector, in mesh node order."""
        return u.reshape(-1, 6)[:, :3].copy()

    def rigid_twist(self, u: np.ndarray, about: float = 0.0) -> np.ndarray:
        """Per-ring least-squares rigid rotation about ``+z`` through ``(about, 0)``: ``sum(x uy - y ux) / sum(x^2 + y^2)``."""
        d = self.displacements(u)[self.indices]  # (n_sec, n_ring, 3)
        x = self.ring[:, 0] - about
        y = self.ring[:, 1]
        return (d[:, :, 1] @ x - d[:, :, 0] @ y) / np.sum(x**2 + y**2)

    def tip_wall_flow_load(self, force_y: float = 0.0, torque_z: float = 0.0) -> np.ndarray:
        """:meth:`wall_flow_ring_load` on the tip ring."""
        return self.wall_flow_ring_load(-1, force_y, torque_z)

    def wall_flow_ring_load(
        self, section: int, force_y: float = 0.0, torque_z: float = 0.0
    ) -> np.ndarray:
        """Ring-``section`` nodal loads that are exact thin-wall shear flows: no section distortion is introduced.

        ``torque_z``: the uniform Bredt flow ``q = T / (2 A)`` (A the enclosed mid-surface area) along the ring, each edge's
        force ``q * length`` along its tangent shared half-and-half by its end nodes.  ``force_y``: the zero-twist shear flow
        of a transverse force, ``q_b(s) = -(V / I_x) int t y ds`` plus the closure constant that removes the twist of the cut
        cell, normalised to resultant ``force_y`` (its moment about the centroid is returned by :meth:`wall_flow_moment`).
        """
        ring = self.ring
        nxt = np.roll(ring, -1, axis=0)
        edge = nxt - ring
        length = np.linalg.norm(edge, axis=1)
        tangent = edge / length[:, None]
        area = 0.5 * np.sum(ring[:, 0] * nxt[:, 1] - nxt[:, 0] * ring[:, 1])
        q = np.full(len(ring), torque_z / (2.0 * area))
        if force_y != 0.0:
            y_mid = 0.5 * (ring[:, 1] + nxt[:, 1])
            first_moment = (
                np.cumsum(y_mid * length) - 0.5 * y_mid * length
            )  # int y ds up to the edge midpoint
            q_open = -first_moment
            q0 = -np.sum(q_open * length) / np.sum(length)
            flow = q_open + q0
            resultant = np.sum(flow * length * tangent[:, 1])
            q = q + flow * (force_y / resultant)
        edge_force = (q * length)[
            :, None
        ] * tangent  # (n_edge, 2), force of edge i, on nodes i and i+1
        node = 0.5 * (edge_force + np.roll(edge_force, 1, axis=0))
        f = np.zeros((self.coords.shape[0], 3))
        f[self.indices[section], 0] = node[:, 0]
        f[self.indices[section], 1] = node[:, 1]
        return self.node_forces_to_dofs(f)

    def wall_flow_moment(self, f_dofs: np.ndarray) -> float:
        """Moment about ``z`` of a tip-ring load vector, about the section centroid (``x = y = 0``)."""
        f = f_dofs.reshape(-1, 6)[self.indices[-1], :2]
        return float(np.sum(self.ring[:, 0] * f[:, 1] - self.ring[:, 1] * f[:, 0]))


def torsion_rigidity(structure: WingStructure, torque: float = 1.0e3) -> dict:
    """GJ of the discrete model from a tip torque: interior slope (0.2 l..0.8 l) and the global tip compliance.

    ``gj_slope``: ``T / (d theta / dz)`` fitted on the rings of ``0.2 l <= z <= 0.8 l`` (Saint-Venant interior, away from the
    clamped warping restraint and the load introduction).  ``gj_tip``: ``T l / theta(l)`` with ``theta(l)`` the least-squares
    rigid twist of the tip ring.  ``root_excess = gj_slope l / (T l / theta_tip) - 1`` is the share of the tip twist the
    clamped root removes plus the tip load-introduction adds; reported, not corrected.
    """
    u = structure.solve(structure.tip_wall_flow_load(0.0, torque))
    theta = structure.rigid_twist(u)
    z = structure.z
    span = z[-1]
    interior = (z >= 0.2 * span) & (z <= 0.8 * span)
    slope = np.polyfit(z[interior], theta[interior], 1)[0]
    return {
        "gj_slope": torque / slope,
        "gj_tip": torque * span / theta[-1],
        "theta_tip": float(theta[-1]),
        "profile": theta,
    }


def shear_centre(structure: WingStructure, force: float = 1.0e3) -> dict:
    """Elastic-axis ``x`` of the discrete model from the twist a transverse shear flow produces.

    The tip load is the zero-twist thin-wall shear flow of ``force`` along ``y`` (:meth:`WingStructure.tip_wall_flow_load`),
    whose line of action is ``x_load = M0 / force`` (``M0`` its moment about the centroid, ~0 by symmetry).  The beam twist
    rate under a transverse force at ``x_load`` is ``theta' = force (x_load - x_sc) / GJ`` (nose-up positive: the force is
    ``+y`` and the axis is behind the load when ``x_load > x_sc``), so ``x_sc = x_load - theta' GJ / force``, with the
    interior slope (0.2 l..0.8 l) and the model's own ``gj_slope``.
    """
    f = structure.tip_wall_flow_load(force_y=force)
    x_load = structure.wall_flow_moment(f) / force
    u = structure.solve(f)
    z = structure.z
    interior = (z >= 0.2 * z[-1]) & (z <= 0.8 * z[-1])
    slope = np.polyfit(z[interior], structure.rigid_twist(u)[interior], 1)[0]
    gj = torsion_rigidity(structure)["gj_slope"]
    return {"x_load": x_load, "slope": slope, "x_sc": x_load - slope * gj / force}


# --- the production aero pipeline on this wing ---------------------------------------------------------------------------
def wing_config(
    *,
    q: float,
    alpha0: float,
    n_strips: int,
    aerodynamic_center: float,
    deformed_twist: bool,
    section_weights: str = "production",
    wall_flow: bool = False,
    twist_estimator: str | None = None,
    output_folder="case3_output",
    dump_every: int = 0,
) -> dict:
    """The case dictionary (the shape of the fluid YAML of ``tools/ladder_case3_cases``) for one operating point.

    ``q`` [Pa] is carried through the production ``bem.wind_speed`` and ``bem.air_density`` (``q = rho v^2 / 2``).  Radial
    feedback and the prebend channel are off: the wing is straight and only the twist feeds back, the quantity under test.
    ``wall_flow`` is the production ``bem.wall_flow_realisation``: ``False`` leaves the projector on the minimum-norm nodal
    distribution (the production default, ``run_bem_fsi._effective_element_properties``), ``True`` hands it the walls' section
    property so the span moment is applied as Bredt-Batho wall flows.  ``twist_estimator`` is the production
    ``bem.twist_estimator``; ``None`` leaves the key absent (the production default).
    """
    estimator = {} if twist_estimator is None else {"twist_estimator": twist_estimator}
    return {
        "bem": {
            **estimator,
            "wind_speed": float(np.sqrt(2.0 * q / RHO_AIR)),
            "air_density": RHO_AIR,
            "pitch": 0.0,
            "yaw": 0.0,
            "omega": 0.0,
            "span_direction": [0.0, 0.0, 1.0],
            "normal_direction": [0.0, 1.0, 0.0],
            "hub_radius": 0.0,
            "n_blades": 1,
            "deformed_twist": bool(deformed_twist),
            "deformed_radius": False,
            "deformed_precurve": False,
            "wall_flow_realisation": bool(wall_flow),
        },
        "synthetic": {
            "lift_slope": LIFT_SLOPE,
            "alpha0": alpha0,
            "chord": CHORD,
            "span": SPAN,
            "n_strips": n_strips,
            "aerodynamic_center": aerodynamic_center,
            "section_weights": section_weights,
            "wall": {"e": E, "nu": NU, "rho": RHO, "thickness": WALL},
        },
        "output": {"folder": str(output_folder), "dump_every": dump_every, "write_vtu": False},
    }


def wing_participant(mesh, **kwargs):
    """``SyntheticStripParticipant`` on ``mesh`` for the operating point of :func:`wing_config` (``**kwargs`` as there)."""
    from tests.support.synthetic_strip_aero import build_synthetic_participant

    return build_synthetic_participant(mesh, wing_config(**kwargs))


def read_twist(participant, displacements: np.ndarray) -> np.ndarray:
    """Nose-up twist [rad] per strip as the production read gives it (``_compute_deformed_geometry``), mesh sense.

    The participant returns the BEM twist ``reference + _twist_mesh_to_bem * omega_z``; dividing by ``_twist_mesh_to_bem``
    gives back ``omega_z`` (the rotation about ``+z``), which is nose-up for this wing.  The twist feedback switch
    (``bem.deformed_twist``) only decides whether that value reaches the BEM; the read itself is always taken here, so a
    one-way participant can be read too.
    """
    cfg = participant._bem_cfg
    previous = cfg.get("deformed_twist", True)
    cfg["deformed_twist"] = True
    try:
        _, twist_def = participant._compute_deformed_geometry(displacements)
    finally:
        cfg["deformed_twist"] = previous
    return (twist_def - participant._ref_twist) / participant._twist_mesh_to_bem


def strip_stations(participant) -> np.ndarray:
    """Mesh ``z`` of the station of every strip (the projector's ``r_center``)."""
    return np.array([s.r_center for s in participant._projector._strips])


def strip_resultants(participant, forces: np.ndarray, centre=(0.0, 0.0)) -> dict:
    """Per strip: force vector, moment about the line ``x = y = centre`` at the strip's station ``z``, and node count.

    The moment is taken about the point ``(centre, z_station)`` so that a load equivalent to a force at the aerodynamic
    centre reads ``(0, 0, e F_y)``.
    """
    coords = participant._ref_coords
    out = {"force": [], "moment": [], "n_nodes": [], "z_station": strip_stations(participant)}
    for strip in participant._projector._strips:
        idx = strip.node_indices
        f = forces[idx]
        p = coords[idx] - np.array([centre[0], centre[1], strip.r_center])
        out["force"].append(f.sum(axis=0))
        out["moment"].append(np.cross(p, f).sum(axis=0))
        out["n_nodes"].append(len(idx))
    for key in ("force", "moment"):
        out[key] = np.array(out[key])
    return out


def static_flow(
    structure: WingStructure, participant, tol: float = 1e-11, max_iter: int = 2000
) -> dict:
    """Static loop through the production calls and no preCICE: ``u -> _compute_forces(u) -> K u = f`` until the twist settles.

    One pass when the participant's twist feedback is off (the loads do not depend on ``u``).  Returns the converged
    displacements, nodal forces, the production-read twist per strip and the iteration count.
    """
    u = np.zeros(structure.n_dof)
    twist = None
    iteration = 0
    while iteration < max_iter:
        iteration += 1
        disp = structure.displacements(u)
        forces, _ = participant._compute_forces(disp)
        u = structure.solve(structure.node_forces_to_dofs(forces))
        new = read_twist(participant, structure.displacements(u))
        done = twist is not None and np.max(np.abs(new - twist)) <= tol * max(
            1.0, np.max(np.abs(new))
        )
        twist = new
        if done or not participant._bem_cfg.get("deformed_twist", True):
            break
    return {
        "u": u,
        "displacements": structure.displacements(u),
        "forces": forces,
        "twist": twist,
        "iterations": iteration,
        "converged": bool(done) or not participant._bem_cfg.get("deformed_twist", True),
    }


def nodal_load_torque_beam(
    structure: WingStructure, forces: np.ndarray, gj: float, z_eval: np.ndarray, x_axis: float = 0.0
):
    """Exact 1-D torsion of the loads that were actually applied: ``theta(z) = int_0^z T(s)/GJ ds``.

    ``T(s)`` is the torque about the axis ``x = x_axis, y = 0`` of every nodal force at ``z_i > s``.  Independent of the finite-element solve: the reference
    for one-way twist that contains the projection but not the structure.
    """
    z_i = structure.coords[:, 2]
    m_i = (structure.coords[:, 0] - x_axis) * forces[:, 1] - structure.coords[:, 1] * forces[:, 0]
    zq = np.asarray(z_eval, dtype=float)
    # theta(z) = (1/GJ) sum_i m_i * min(z, z_i)   (Green's function of the clamped-free torsion rod)
    return np.array([np.sum(m_i * np.minimum(z, z_i)) for z in zq]) / gj
