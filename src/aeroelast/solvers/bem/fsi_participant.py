r"""BEM-based preCICE fluid participant with bidirectional FSI coupling.

Runs as an independent process alongside the structural solver, acting as
the "fluid" side of the preCICE coupling (equivalent to OpenFOAM in a
traditional FSI setup but using Blade Element Momentum theory instead of
solving the Navier–Stokes equations).

Bidirectional coupling overview
-------------------------------
Within each preCICE time window the implicit coupling loop (IQN-ILS)
iterates through the following sequence until force–displacement
equilibrium is achieved:

1. **Read displacements** :math:`\mathbf{u}_i` from the structural solver via
   preCICE (mapped from Solid-Mesh to Fluid-Mesh via RBF interpolation).

2. **Update the deformed blade geometry** from the displacement field.
   Two aerodynamically relevant quantities are extracted per BEM strip *k*:

   * The deformed radial position :math:`r_k^{\mathrm{def}}`, which captures
     flapwise and edgewise bending.
   * The elastic twist increment :math:`\Delta\theta_k`, which captures
     torsional deformation around the span axis.

   Chord length is assumed invariant under linear elastic deformation
   (no in-plane stretching).

3. **Rebuild the BEM solver** (CCBlade) with the deformed radii and twist
   distribution.  Airfoil polar assignment remains unchanged — each station
   retains its reference airfoil.

4. **Rebuild the force projector** on the deformed nodal positions so that
   distributed BEM loads are projected onto the *actual* deformed surface.

5. **Evaluate BEM** at the current operating conditions and project forces
   onto mesh nodes.

6. **Write forces** :math:`\mathbf{F}_i` to preCICE for the structural solver.

Steps 1–6 repeat within each time window until preCICE's convergence
criterion is satisfied (see ``precice-config.xml``,
``<relative-convergence-limit>``).

Mathematical formulation
========================

Deformed radial position
------------------------
For each BEM strip *k* with node index set :math:`\mathcal{I}_k`, the
deformed radial coordinate is the deck station radius plus the arithmetic
mean of the strip nodes' span-wise displacement, plus the second-order
shortening of the projected span under transverse bending:

.. math::

    r_k^{\mathrm{def}}
        = r_k^{\mathrm{ref}} + \bar{u}_{s,k}
          - \frac{1}{2}\int_{s_{\mathrm{root}}}^{s_k}
            \left|\frac{d\bar{\mathbf{u}}_\perp}{ds}\right|^2 ds,
    \qquad
    \bar{\mathbf{u}}_k = \frac{1}{|\mathcal{I}_k|}\sum_{i \in \mathcal{I}_k}\mathbf{u}_i

where :math:`\bar{u}_{s,k} = \bar{\mathbf{u}}_k\cdot\hat{\mathbf{e}}_s`,
:math:`\bar{\mathbf{u}}_\perp = \bar{\mathbf{u}} - \bar{u}_s\hat{\mathbf{e}}_s`,
:math:`\hat{\mathbf{e}}_s` is the unit span direction and :math:`s` the mesh span
coordinate of the strip centroids, integrated from the clamped root
(:math:`\bar{\mathbf{u}} = 0` there) with the trapezoid rule.

**Datum.**  The station radius comes from one source only, the deck
(``blade_aero.r``, hub-referenced, the same annulus the CCBlade solver and
the rigid short-circuit use); the mesh contributes only the displacement
increment.  At :math:`\mathbf{u} = 0` the deformed path therefore returns
``_ref_r`` exactly and the rigid short-circuit is a pure optimisation.  The
earlier definition, the mean span projection of the reference node cloud
carried onto the hub datum by one offset, differed from ``_ref_r`` by up to
0.6 m before any deformation (the node-cloud centroid of the end half-cells
and of strips with non-uniform mesh spacing is not the station radius;
``radii_datum_definition_bias``, issue #33 L5).  **Every radial quantity of
this class is hub-referenced**: ``_ref_r``, the ``r_def`` returned here, and
the radii handed to ``_rebuild_bem_solver``.  ``ForceProjector`` anchors its
own station grid on the mesh datum and re-anchors them internally.

**Why the second-order term.**  Under a geometrically linear structural
solve :math:`\bar{u}_s` is first order: at the rated point it is almost
entirely the prebent axis straightening under flap bending
(:math:`-\int y_0' u_y'\,ds`).  The shortening of a near-inextensible axis
under the same bending is second order and the linear solve cannot produce
it, yet at a 17 m tip deflection it is about twice the linear term with the
opposite sign, so without it the tip is fed 1.1 m *outward* while it really
moves inward.  The integral above is the moderate-rotation completion of
the inextensibility condition :math:`(1+w')^2 + (y_0'+v')^2 = 1 + y_0'^2`;
the linear part stays with the structural solve.  Reference
(``radii_linear_kinematics_axial_term``, ``docs/records/validation_closures.md``):
on BeamDyn's own geometrically exact static field under the same load the
formula reproduces BeamDyn's tip axial displacement (-1.339 m) to 0.3 % of
the second-order term.  The truncation is :math:`O(\theta^4)` in the
deflection slope.

**One-way switches.**  The two feedbacks above can be cut independently from the
``bem`` block of the case YAML: ``deformed_radius: false`` returns the reference
radius ``_ref_r`` (no displacement term and no second-order span shortening) and
``deformed_twist: false`` returns the reference twist ``_ref_twist`` (no elastic
increment).  Both default to ``true``, which is the unchanged two-way behaviour;
a one-way run (BEM loads on the structure, no deformation feedback) sets both to
``false``.  Until this was wired they were declared in ``BEMConfig`` but never read.

**Twist feedback scale** (``bem.twist_feedback_scale``, default ``1.0``, opt-in diagnostic; T19 / S9 of
``odd/tasks/l5-two-way.md``).  A finite real number that multiplies **only the elastic part** of the fed twist, so
:math:`\theta_k^{\mathrm{def}} = \theta_k^{\mathrm{ref}} + s\,\Delta\theta_k` with :math:`\Delta\theta_k` already in the
BEM's twist sense (``_twist_mesh_to_bem`` applied).  ``1.0`` is the unchanged behaviour (bit-identical: the factor is an
exact multiplication by one), ``0`` equals ``deformed_twist: false``, ``-1`` reverses the sense of the feedback
(``ref - elastic``), ``0.5`` halves it.  It is a diagnostic lever for the sign / magnitude hypothesis on the coupled
flap oscillation (T18), not a model: a value other than ``1.0`` is logged once at construction as a WARNING.  It does
not act when ``deformed_twist`` is ``false`` (the reference twist is returned before the scale could matter), and a
non-numeric, boolean or non-finite value raises ``ValueError`` at construction.  The key is read from the raw ``bem``
block of the fluid yaml by ``aeroelast-bem-fsi``; it is not a ``BEMConfig`` field, so a solid-side yaml that carries it
is rejected by the config validator.

**Structural velocity in the inflow** (``bem.structural_velocity``, default ``true``; T20 / S9, L60 and L62 of
``odd/tasks/l5-two-way.md``: without it the two-way blade has no steady state).  With the key on the participant also reads the structure's nodal ``Velocity`` on the
coupling mesh (``velocity_data``, default ``"Velocity"``; the solid must write it: ``solver.rotor.send_velocity_to_precice:
true``, and the preCICE configuration must exchange it), brings it to the rotating frame with the same rotation as the
displacement, takes the strip-mean and resolves it on the two directions the BEM loads ride on: ``v_n`` along ``+Np``
(the strip's load normal) and ``v_t`` along ``+Tp`` (the rotor tangential).  The BEM then runs on the relative inflow
``Vx - v_n``, ``Vy + v_t`` (:meth:`BEMSolver.compute`), which is how AeroDyn forms it (``DisturbedInflow -
BladeMotion%TranslationVel``) and is the source of the aerodynamic damping of flap motion.  The velocity is the
structure's rotating-frame velocity, so the rigid ``Omega r`` is not counted twice.  The torsion rate is not used (no
unsteady aerodynamics here).  A converged window in which the displacement changed with respect to the previous converged window while the
velocity read is identically zero raises ``RuntimeError`` (:meth:`_require_written_structural_velocity`; S10): nobody
writes the ``Velocity``, so the run would otherwise finish as if it were in the inflow.  Exact zeros only, no tolerance.
``false`` reads nothing; it must go together with ``send_velocity_to_precice: false`` on
the solid and a preCICE configuration without the data, or preCICE fails at initialize.

**Deformed out-of-plane axis** (``bem.deformed_precurve``, default ``true`` since 2026-12-28; S7 of
``odd/tasks/l5-two-way.md``).  With the key on, each strip's prebend is the reference prebend plus the strip-mean
displacement along the downwind load normal (flap, positive downwind), which the engine passes to CCBlade as
``precurve = +prebend`` (its frame has ``x`` downwind; :meth:`BEMFSIParticipant._compute_deformed_prebend`: derivation, sign and why the axial
shortening in ``r_def`` is not counted twice).  It is independent of ``deformed_radius`` / ``deformed_twist`` and
does not feed the edge (sweep) displacement (that is ``deformed_presweep``, below).  ``false`` gives the BEM the reference prebend; a case that
feeds no deformation to the BEM (a one-way case) sets it.

**Deformed in-plane axis** (``bem.deformed_presweep``, default ``true`` since the user decision of 2026-12-15; T50 / S7 of
``odd/tasks/l5-two-way.md``).
The edge twin of the key above.  With it on, each strip's sweep is the reference sweep plus the strip-mean displacement
toward the trailing edge (:meth:`BEMFSIParticipant._compute_deformed_presweep`: direction, sign, what is not fed), which the
engine hands CCBlade as ``presweep`` (``BEMSolver(use_presweep=True)``; ``presweepTip`` = the last strip).  The structural
velocity along the sense of rotation (``bem.structural_velocity``) already feeds the in-plane velocity; this adds the position
term ``dVx = -Omega y sin(c_u)`` only.  Independent of ``deformed_precurve`` / ``deformed_radius`` / ``deformed_twist``, so a case
that feeds no deformation to the BEM (a one-way case) sets it ``false``.  ``false``: CCBlade receives no ``presweep`` argument and
every result is bit-identical to the participant before the key existed.  The official blade's reference sweep is identically zero,
so with no displacement (a rigid step) the default changes nothing.

**Deformed load direction** (``bem.deformed_load_direction``, default ``false``, opt-in; T58 / S5 S11 of ``odd/tasks/l5-two-way.md``).
The BEM computes ``Np`` normal to the deformed blade it is given, but the projector applies it on the normal of the REFERENCE blade.
With the key on, the strip load normal ``cos(a_k) n0 - sin(a_k) span`` takes ``a_k`` of the deformed axis
(:meth:`BEMFSIParticipant._compute_deformed_load_cone`: the angle, its frame, how it composes with the precone and the reference prebend,
flap plane only).  Only the direction changes; the projector is not rebuilt (see ``_compute_forces``).  Needs ``deformed_precurve`` on, its
default (``ValueError`` at construction with ``false``).  Default false leaves every result of the participant bit-identical.

**Deformed moment axis** (``bem.deformed_moment_axis``, default ``false``, opt-in; T107 / S5 S7 S10 of ``odd/tasks/l5-two-way.md``, after T103).
The other half of the load direction: AeroDyn applies ``Mp`` about the section's own axis, the tangent of the axis whose normal ``Np`` rides, and the
projector kept it on the constant coned span axis (-0.562 pp of the flexible-minus-rigid torque delta on the N20 field, T103).  With the key on the
projector turns the ``Mp`` axis to ``cos(a_k) span + sin(a_k) n0`` with the SAME ``a_k`` the load normal rides: the deformed one when
``deformed_load_direction`` is on, the REFERENCE one otherwise (and in a rigid step), so the key also moves the rigid twin (the reference slope of the
prebend is in AeroDyn's axis too: the rigid moment share of the torque 0.288 -> 0.455 %).  Independent of ``deformed_load_direction`` (set both for AeroDyn's
rule), of ``twist_estimator`` and of ``deformed_precurve``; the angle is the axis slope, not a section-rotation estimate.  The sectional csv then ends with the
two applied angles (``load_cone[deg]``, ``moment_axis_cone[deg]``); the projector refuses the key when the BEM result has no ``Mp``.  Default false leaves every
result and every output file of the participant bit-identical.

**Section-rotation estimator** (``bem.twist_estimator``, ``box_cut`` (default) | ``flat_cut`` (the default until 2026-12-31) | ``box_skin`` | ``ring``;
T61 / S5 S11 of ``odd/tasks/l5-two-way.md``).  ``ring`` is the estimator described below, the default until T127.  ``box_skin`` reads the same affine fit on the skin
nodes of the strip's ring that lie between the outer shear-web junctions (both caps, without the nose and the trailing-edge panel; the
T53 ``skin_between_arc`` read): :meth:`BEMFSIParticipant._init_twist_estimator` fixes the nodes and the rule for strips without a junction
window once, on the reference geometry.  It is NOT the T53 ``box`` read: the web interiors are not coupling nodes, so their displacement
never reaches the participant.  ``ring`` is bit-identical to the participant before the key.
``flat_cut`` (T126) reads the rotation on the flat cut of the skin at the strip centre, a plane perpendicular to the span
(:func:`section_contour.flat_cut_rotation_operator`, :meth:`BEMFSIParticipant._init_flat_cut`): the read whose static mesh convergence
T125 measured (0.05 deg out to z 93.5 m with the production load; none at 0.95 R; L273 / L274), where the nearest-ring read carries a
read error of 0.10 - 0.13 deg at 0.8 R.  A strip with no cut reads the ring and is listed (``flat_cut_fallback_strips``).
``box_cut`` (default) reads the same cut, clipped to the walls between the outer web junctions; from one chord inboard of the web ends to the tip,
where no part of the section keeps its shape, it interpolates between the last box section and the capped tip section, so no strip there falls back on the ring (:mod:`aeroelast.solvers.bem.box_cut`,
:meth:`BEMFSIParticipant._init_box_cut`; definition, limits and criteria in ``odd/tasks/box-twist-read.md``).
The ground for the default: the airfoil polars belong to the undeformed section, and the box is the part of the section that keeps its shape; the read
neglects what a deformed trailing panel does to the air.
With the key absent, a mesh without a box (no webs, no tip cap) reads ``flat_cut`` and one without skin elements the ring, each through a named fallback
(one WARNING), and ``deformed_twist: false`` builds nothing; an estimator asked for explicitly raises where it cannot act.  The estimator really in effect is ``twist_estimator_effective`` /
``twist_estimator_reason``, and :meth:`BEMFSIParticipant.run` writes it to ``bem_twist_estimator.json`` in the output folder.

Elastic twist extraction
------------------------
The local aerodynamic twist at strip *k* on the deformed blade is:

.. math::

    \theta_k^{\mathrm{def}} = \theta_k^{\mathrm{ref}} + \Delta\theta_k

**The section rotation, not the strip cloud's chord direction.**  A BEM strip
spans several merged mesh stations (``dr ~ 2.4 m`` against ~0.63 m here), so
the principal in-plane direction of the strip's *whole* node cloud follows the
deformed arc of a bent blade instead of its chord; the elastic twist is
measured on **one section** at the strip centre: the flat cut (default) or, as
described here, the strip's physical ring (``ring``, and the strips the cut falls
back on).  The participant
receives only the three translational DOFs through the coupling, so the
rotation is recovered from the ring's in-plane displacement field
:math:`(u_x, u_y)` at :math:`(x, y)` in an orthonormal basis of the plane
perpendicular to :math:`\hat{\mathbf{e}}_s`, fitted by least squares to the
affine map

.. math::

    u_x = a_{11} x + a_{12} y + t_x, \qquad
    u_y = a_{21} x + a_{22} y + t_y.

Its antisymmetric part is the section rotation about the span axis:

.. math::

    \Delta\theta_k = \tfrac{1}{2}\,(a_{21} - a_{12}),

invariant to the in-plane origin and with the same sense as the shell's own
rotational DOF about the span axis (positive nose-up).  Each strip's ring is
bound to the projector's physical ring (``physical_ring_labels``: span-gap
single linkage joined along in-ring element edges) that holds the node nearest
the strip centre.  A fraction of the strip width is not a ring tolerance: it
merged the tip rings of the 0.25 m mesh, 0.075-0.109 m apart, into one fit, and
a fixed span gap sheared prebent rings (skew 0.0121 m) into arcs.  A ring that cannot define a 2-D
section keeps the reference twist: no second estimator is used, so nothing can
silently disagree with this one.

**Sense.**  The BEM twist angle and the mesh's rotation about the span axis are
opposite-sensed whenever ``normal = span x tangential`` (the default frame:
CCBlade's ``alpha = phi - theta``, while a positive mesh rotation turns the
chord toward the downwind axis).  The factor is derived from the configured
directions in ``_twist_mesh_to_bem``.

Force projection on deformed geometry
--------------------------------------
After obtaining the BEM distributed loads :math:`N_p(r_k)` and
:math:`T_p(r_k)` (normal and tangential force per unit span), the loads are
laid out by **one** ``ForceProjector`` built once on the **reference**
geometry.  The node-to-strip assignment, the aerodynamic-centre arm, the
pitching-moment axis and the moment-preserving distribution all stay on the
reference: re-deriving them from the current displacement every implicit
sub-iteration adds a deformation-dependent gain that breaks the coupled
contraction (``odd/tasks/coupled-divergence.md``).  The loads themselves do
follow the deformation, through the deformed BEM.

Aerodynamic pitching moment
----------------------------
The BEM solver computes a pitching-moment coefficient :math:`C_m` at each
station (from the airfoil polars evaluated at the local angle of attack).
The pitching moment per unit span is recovered from the distributed loads:

.. math::

    M_p(r_k) = \frac{\sqrt{N_p^2 + T_p^2}}{\sqrt{C_l^2 + C_d^2}}
               \;\cdot\; c_k \;\cdot\; C_m(r_k)

The first factor is the dynamic pressure per unit span
:math:`q_c = \tfrac{1}{2}\rho W^2 c`, back-calculated from the force
resultant and the aerodynamic coefficients.  This avoids requiring the
relative wind speed :math:`W` as an explicit BEM output.

The total moment on BEM strip *k* is :math:`M_p \, \Delta r_k` and acts
about the span axis :math:`\hat{\mathbf{e}}_s`.  It is passed to the
``ForceProjector`` as the target moment vector per strip, so that the
minimum-norm force distribution creates nodal forces whose net moment
about the strip centroid matches the aerodynamic pitching moment.

Strip integration length (T64)
-------------------------------
The projector is not rebuilt on the deformed ``BladeAero``; only the length
:math:`L_k`, used to convert force-per-unit-length into total strip force,
follows the BEM.  :math:`N_p` and :math:`T_p` are forces per unit length ALONG THE
BLADE, and CCBlade integrates them by the trapezoid over the path length of
:math:`[R_{hub}, r_1 \ldots r_n, R_{tip}]` (``bem.f90::thrustTorque``), so
:math:`L_k` is that trapezoid's weight of station *k*: half of the two adjacent path segments
:math:`\sqrt{\Delta r^2 + \Delta\mathrm{precurve}^2 + \Delta\mathrm{presweep}^2}`, with the hub and tip
nodes carrying no load.  ``_integration_lengths`` builds it from the very arrays the BEM was handed
(the reference blade at zero displacement, the deformed ``BladeAero`` otherwise: deformed radius,
fed prebend and sweep), so ``sum_k N_p L_k cos(cone_k)`` is the rebuilt CCBlade's ``T``.  Until T64 the
radial strip width of the reference grid rule (midpoints, mirrored half cells) was used: 0.19 % short of
CCBlade's thrust on the rigid blade, 0.7-0.9 % at 14 m of flap, partly hidden at the ends
(``logs/l5_twoway/t63/README.md`` Q3).

Checkpoint strategy
-------------------
BEM is memoryless: given a displacement field and operating conditions it
produces a deterministic force field.  The checkpoint therefore stores only
the last committed nodal forces :math:`\mathbf{F}^{n}`, managed by the
shared :class:`~aeroelast.solvers.fsi.base.Adapter` (which provides
checkpoint save/restore via preCICE's implicit-iteration protocol).  On
rollback the previous forces are restored and a fresh BEM evaluation is
performed using the new displacement iterate.

Physical assumptions and limitations
-------------------------------------
* **Linear elasticity**: chord length is invariant.  For geometrically
  nonlinear structural models the chord could be updated analogously to *r*
  and *twist*, but this is not implemented.
* **Rigid airfoil profiles**: deformation changes the angle of attack via
  twist but does not alter the airfoil shape itself.
* **Quasi-steady aerodynamics**: BEM evaluates steady-state loads at each
  implicit iteration; dynamic stall and unsteady wake effects are not
  captured.
* **Single-blade formulation**: the participant models one blade; multi-blade
  effects are handled through the BEM rotor model (rotor thrust factor *B*).
"""

from __future__ import annotations

import copy
import json
import logging
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from aeroelast.core.config import BEMConfig, require_wind_speed
from aeroelast.core.mesh.cone import cone_directions, structure_precone
from aeroelast.core.mesh.entities import ElementType
from aeroelast.core.mesh.model import MeshModel
from aeroelast.models.blade.aerodynamics import (
    AeroStation,
    BladeAero,
    load_blade_aero,
)
from aeroelast.solvers.bem import case_keys
from aeroelast.solvers.bem.box_cut import BoxCut
from aeroelast.solvers.bem.engine import BEMResult, BEMSolver
from aeroelast.solvers.bem.force_projection import (
    RING_EDGE_SLOPE,
    ForceProjector,
    ccblade_prebend_cone,
    ccblade_strip_lengths,
    coupling_elements,
    mesh_corner_edges,
)
from aeroelast.solvers.bem.section_contour import (
    box_window_mask,
    flat_cut_rotation_operator,
    ring_chord_fractions,
    ring_edge_positions,
    ring_section_rotation,
    ring_tributary_lengths,
    span_section_kinematics,
    web_junction_window,
)

logger = logging.getLogger(__name__)

#: Section-rotation weight modes (S46, user D8 of the L3 v2 closure; ``BEMFSIParticipant.section_weights_mode``).
#: ``skin_arc``: least-squares weights = tributary **skin** wall length of every ring node (the criterion of the blade
#: guards); the production mode.  ``equal_nodal_no_skin_edges``: the named, logged fallback of a mesh that carries no
#: shell element connectivity (nothing to take wall lengths from); it is never entered silently.
SECTION_WEIGHTS_SKIN_ARC = "skin_arc"
SECTION_WEIGHTS_EQUAL_NO_SKIN_EDGES = "equal_nodal_no_skin_edges"

#: ``bem.twist_estimator`` values: the ring read, the box read without the webs (T61; T53 ``skin_between_arc``) and the flat cut of the
#: skin at the strip centre (T126; the read of T125's mesh-convergence evidence), which is the default since T127 (user decision L281).
TWIST_ESTIMATOR_RING = "ring"
TWIST_ESTIMATOR_BOX_SKIN = "box_skin"
TWIST_ESTIMATOR_FLAT_CUT = "flat_cut"
#: The flat cut clipped to the walls between the outer web junctions, continued to the tip (``odd/tasks/box-twist-read.md``).
TWIST_ESTIMATOR_BOX_CUT = "box_cut"
TWIST_ESTIMATORS = (TWIST_ESTIMATOR_RING, TWIST_ESTIMATOR_BOX_SKIN, TWIST_ESTIMATOR_FLAT_CUT, TWIST_ESTIMATOR_BOX_CUT)
TWIST_ESTIMATOR_DEFAULT = TWIST_ESTIMATOR_BOX_CUT
#: ``BEMFSIParticipant.twist_estimator_effective`` only, never a value of the key: no estimator acts (``bem.deformed_twist: false``).
TWIST_ESTIMATOR_NONE = "none"
#: ``BEMFSIParticipant.twist_estimator_reason``: why the estimator in effect is the one it is (T127).
TWIST_ESTIMATOR_REASON_KEY = "bem.twist_estimator"
TWIST_ESTIMATOR_REASON_DEFAULT = "default (bem.twist_estimator absent)"
TWIST_ESTIMATOR_REASON_NO_SKIN_ELEMENTS = "fallback_no_skin_elements"
TWIST_ESTIMATOR_REASON_NO_STRIP_CUT = "fallback_no_strip_cut"
TWIST_ESTIMATOR_REASON_NO_STRIP_BOX = "fallback_no_strip_box"
TWIST_ESTIMATOR_REASON_NO_BOX = "fallback_no_box"  # key absent, no box to read: ``flat_cut``
TWIST_ESTIMATOR_REASON_ENABLED_AFTER_CONSTRUCTION = "enabled after construction: no cut built"
TWIST_ESTIMATOR_REASON_NOT_FED = "bem.deformed_twist false: the elastic twist is not fed"
TWIST_ESTIMATOR_REASON_NOT_INITIALISED = "_init_twist_estimator not run"
#: A strip ring with no junction window of its own borrows the window of the nearest ring that has one within this span distance [m]
#: (the web chord positions vary slowly along the span; the ``WINDOW_BORROW_M`` of ``tools/l5tw_t33_twist_diag.py``).
BOX_SKIN_WINDOW_BORROW_M = 1.0


def _web_elements(mesh: MeshModel) -> list:
    """Elements of the shear-web sets: ``allWebEls`` (gmsh / windIO v2 meshes) and ``*_SW`` (NuMAD stacks); empty for a mesh without them."""
    return [e for name, members in mesh.element_sets.items() if name.endswith("_SW") or name == "allWebEls" for e in members.elements]


def skin_wall_edges(mesh: MeshModel) -> np.ndarray:
    """``(E, 2)`` corner edges of the skin: every element edge except the shear webs' (positional node indices).

    The webs are the elements of the sets ``allWebEls`` (gmsh / windIO v2 meshes; ``web0``, ``web1`` are subsets of it) and
    ``*_SW`` (NuMAD stacks); a mesh without such a set has no identifiable web, so every edge is skin.  The single
    definition of the skin walls: the production twist weights (``BEMFSIParticipant._ring_weights``) and the blade guards
    (``tests.support.production_rings.skin_wall_edges``) both call it.  Until 2026-11-22 only ``*_SW`` was matched, which on
    a gmsh mesh matches nothing: the "skin" edges then included every web wall (4 junction nodes of degree 3 on a ring at
    z 19 m) and the tributary weights were skin+web ones (gmsh-official-mesher T14, L-S64).
    """
    edges = mesh_corner_edges(mesh)
    web = mesh_corner_edges(mesh, _web_elements(mesh))
    if web.size == 0:
        return edges
    n = len(mesh.nodes)
    return edges[~np.isin(edges[:, 0] * n + edges[:, 1], web[:, 0] * n + web[:, 1])]


def skin_corner_rows(mesh: MeshModel) -> np.ndarray:
    """``(E, 4)`` positional corner indices of the skin elements, ``-1`` in the fourth column of a triangle.

    The elements :func:`skin_wall_edges` takes its walls from: :func:`force_projection.coupling_elements` (no tip cap) minus the
    members of the shear-web sets (:func:`_web_elements`); the corner cycle only, other element types contribute nothing.  The
    support of ``bem.twist_estimator: flat_cut`` (T126).
    """
    web_ids = {element.id for element in _web_elements(mesh)}
    index = mesh.node_id_to_index
    rows: list[list[int]] = []
    for element in coupling_elements(mesh):
        if element.id in web_ids:
            continue
        if element.element_type in (ElementType.triangle, ElementType.triangle6):
            rows.append([*(index[node_id] for node_id in element.node_ids[:3]), -1])
        elif element.element_type in (ElementType.quad, ElementType.quad8, ElementType.quad9):
            rows.append([index[node_id] for node_id in element.node_ids[:4]])
    return np.asarray(rows, dtype=np.intp).reshape(-1, 4)


def web_junction_edges(mesh: MeshModel, full: MeshModel) -> np.ndarray:
    """``(J, 2)`` edges shared by a skin and a shear-web element (the web junction lines), as node indices of the coupling mesh ``mesh``.

    ``full`` is the shell mesh that still has its webs; ``mesh`` keeps the skin nodes, so every junction node is in both.
    """
    index = mesh.node_id_to_index
    to_coupling = np.array([index.get(node.id, -1) for node in full.nodes], dtype=np.intp)
    web = np.sort(to_coupling[mesh_corner_edges(full, _web_elements(full))].reshape(-1, 2), axis=1)
    corners = skin_corner_rows(mesh)
    cycle = np.where(corners < 0, corners[:, :1], corners)
    skin = np.sort(np.stack([cycle, np.roll(cycle, -1, axis=1)], axis=-1).reshape(-1, 2), axis=1)
    n = len(mesh.nodes)
    web = web[web[:, 0] >= 0]
    return web[np.isin(web[:, 0] * n + web[:, 1], skin[:, 0] * n + skin[:, 1])]


@dataclass
class TwistDiagnostics:
    """Counters of the strips whose twist read kept the reference twist silently (S25).

    One record per :meth:`BEMFSIParticipant._compute_deformed_geometry` call.  Counting never
    alters a twist.

    Attributes
    ----------
    twist_none : int
        Strips whose centre ring gave no section rotation (``_section_rotation`` returned
        ``None``: fewer than three nodes or a rank-deficient fit); they keep the reference twist.
    empty_strips : int
        Strips with no mesh node; they keep the reference radius and twist.
    """

    twist_none: int = 0
    empty_strips: int = 0

    def any(self) -> bool:
        """True when at least one counter is nonzero."""
        return bool(self.twist_none or self.empty_strips)

    def as_dict(self) -> dict[str, int]:
        return {"twist_none": self.twist_none, "empty_strips": self.empty_strips}

#: Frame the structural partner exchanges at the preCICE boundary: the structural
#: solver is always the corotational Rust rotor solver, which works in inertial axes.
PARTNER_FRAMES = ("inertial",)


# ---------------------------------------------------------------------------
# Rotor-frame transforms at the preCICE boundary
# ---------------------------------------------------------------------------
#
# The Rust rotor solver (``crates/aeroelast-solvers/src/petsc/fsi/rotor_fsi.rs``)
# writes its interface displacements as ``disps_to_inertial(u, theta_target)``
# = R(theta) . u and reads the fluid forces as global, applying
# ``forces_to_rotating`` = R^T . F.  R is the right-handed Rodrigues matrix of
# ``RotorTransforms::rotation_matrix`` (``rotor_physics.rs``) and theta_target
# is the END-of-window rotor angle, starting at 0.  The helpers below restate
# that matrix so the BEM participant (which works in the rotating blade frame)
# can undo it on read and apply it on write.


def _rodrigues(axis, theta: float) -> np.ndarray:
    """Right-handed rotation ``R = I + sin(t) K + (1 - cos(t)) K^2`` about ``axis``.

    Same matrix as Rust's ``RotorTransforms::rotation_matrix``; ``axis`` is
    normalised here, as Rust does.
    """
    n = np.asarray(axis, dtype=float).reshape(3)
    norm = float(np.linalg.norm(n))
    if norm <= 1e-12:
        raise ValueError("rotation axis must be non-zero")
    n = n / norm
    k = np.array([[0.0, -n[2], n[1]], [n[2], 0.0, -n[0]], [-n[1], n[0], 0.0]])
    return np.eye(3) + np.sin(theta) * k + (1.0 - np.cos(theta)) * (k @ k)


def _to_rotating(vectors: np.ndarray, axis, theta: float) -> np.ndarray:
    """Row-wise ``R(theta)^T . v``: inertial vectors to the rotating frame."""
    return np.asarray(vectors, dtype=float) @ _rodrigues(axis, theta)


def _to_inertial(vectors: np.ndarray, axis, theta: float) -> np.ndarray:
    """Row-wise ``R(theta) . v``: rotating vectors to the inertial frame."""
    return np.asarray(vectors, dtype=float) @ _rodrigues(axis, theta).T


def _parse_partner_frame(bem_config: dict) -> str:
    """Read ``partner_frame``; only ``"inertial"`` (the default) is accepted.

    The key is kept so existing YAMLs that declare ``inertial`` still load.  A
    ``rotating`` partner no longer exists: the structural solver is always the
    corotational Rust rotor solver.
    """
    frame = str(bem_config.get("partner_frame", "inertial")).strip().lower()
    if frame == "rotating":
        raise ValueError(
            "bem.partner_frame: 'rotating' is no longer supported; the structural partner is "
            "the corotational rotor solver and exchanges displacements and forces in inertial "
            "axes. Remove the key or set partner_frame: inertial"
        )
    if frame not in PARTNER_FRAMES:
        raise ValueError(f"bem.partner_frame must be one of {PARTNER_FRAMES}, got {frame!r}")
    return frame


def _check_theta_source(omega_mesh: str | None, omega_initial: float) -> None:
    """Fail when the structure's rotor angle cannot reach the participant.

    The corotational structure publishes theta on the omega mesh (decision D4); without
    that mesh the participant has no angle.  That is fine for a parked rotor
    (``omega == 0``, theta stays 0) and impossible for a spinning one.
    """
    if omega_mesh is None and omega_initial != 0.0:
        raise ValueError(
            "bem.omega: a spinning rotor needs the omega mesh to receive the rotor angle theta "
            f"from the structure (static omega={omega_initial} rad/s, no bem.omega.mesh); "
            "declare bem.omega.mesh / data / vertex and the Theta data in the preCICE config"
        )


def twist_estimator_mode(bem_config: dict) -> str:
    """``bem.twist_estimator`` (default ``box_cut``): which section-rotation estimator the configuration asks for.

    ``ValueError`` for any other value, and for an explicit ``box_skin``, ``flat_cut`` or ``box_cut`` without ``deformed_twist`` (the BEM would be
    given the reference twist, so the key would be a silent no-op); the key absent is legal there.  What a participant really reads
    also depends on its mesh: ``BEMFSIParticipant.twist_estimator_effective``.
    """
    if "twist_estimator" not in bem_config:
        return TWIST_ESTIMATOR_DEFAULT
    mode = bem_config["twist_estimator"]
    if mode not in TWIST_ESTIMATORS:
        raise ValueError(f"bem.twist_estimator must be one of {TWIST_ESTIMATORS}, got {mode!r}")
    if mode != TWIST_ESTIMATOR_RING and not bool(bem_config.get("deformed_twist", True)):
        raise ValueError(
            f"bem.twist_estimator: {mode} needs bem.deformed_twist: true -- with deformed_twist false the BEM is given the "
            "reference twist and the estimator would not act"
        )
    return mode


def follower_load_direction_enabled(bem_config: dict) -> bool:
    """``bem.deformed_load_direction`` (default ``false``): the strip load normal follows the deformed axis.

    The load can follow only an axis the BEM was given, so ``bem.deformed_precurve: false`` with this key is a ``ValueError``
    (a silent no-op would let a case believe it applies follower loads).
    """
    if not bool(bem_config.get("deformed_load_direction", False)):
        return False
    if not bool(bem_config.get("deformed_precurve", BEMConfig.deformed_precurve)):
        raise ValueError(
            "bem.deformed_load_direction: true needs bem.deformed_precurve: true -- the load direction follows the deformed "
            "out-of-plane axis the BEM is given, and without that channel the BEM sees the reference axis"
        )
    return True


def follower_moment_axis_enabled(bem_config: dict) -> bool:
    """``bem.deformed_moment_axis`` (default ``false``): the pitching moment acts about the tangent of the axis the load normal rides (T107).

    Needs no other key: with ``deformed_load_direction`` off the axis is the reference one (the rigid twin's), with it on the deformed one.  Its input, the
    BEM's ``Mp``, is checked where it is used (``ForceProjector.project``: ``ValueError`` when absent).
    """
    return bool(bem_config.get("deformed_moment_axis", False))


def _parse_rotation_axis(bem_config: dict) -> np.ndarray:
    """Read ``rotation_axis`` (default +Y, the solid's ``rotor.rotation_axis``)."""
    axis = np.asarray(bem_config.get("rotation_axis", [0.0, 1.0, 0.0]), dtype=float).reshape(3)
    norm = float(np.linalg.norm(axis))
    if norm <= 1e-12:
        raise ValueError("bem.rotation_axis must be a non-zero 3-vector")
    return axis / norm


# ---------------------------------------------------------------------------
# Main participant class
# ---------------------------------------------------------------------------


class BEMFSIParticipant:
    r"""preCICE fluid participant that computes aerodynamic forces via BEM
    with full bidirectional deformation feedback.

    On every implicit coupling iteration the participant:

    1. Reads the structural displacement field :math:`\mathbf{u}`.
    2. Extracts deformed strip radii :math:`r_k^{\mathrm{def}}` and elastic
       twist :math:`\theta_k^{\mathrm{def}}` (see module docstring for the
       mathematical formulation).
    3. Rebuilds ``BEMSolver`` and ``ForceProjector`` on the deformed geometry.
    4. Evaluates BEM and projects nodal forces.
    5. Writes forces to preCICE for the structural solver.

    Parameters
    ----------
    mesh : MeshModel
        Blade surface mesh.  Its nodes define the Fluid-Mesh vertices
        registered with preCICE.
    blade_aero : BladeAero
        Aerodynamic blade definition (airfoil polars, radial stations).
    bem_config : dict
        BEM operating conditions and solver options.  Recognised keys:

        * ``wind_speed``           – free-stream wind speed [m/s] (required, no default)
        * ``omega``                – rotor angular velocity [rad/s] (converted to RPM for CCBlade)
        * ``pitch``                – collective pitch angle [deg]
        * ``azimuth``              – blade azimuth angle [deg] (default 0)
        * ``air_density``          – ρ [kg/m³] (default 1.225)
        * ``dynamic_viscosity``    – μ [Pa·s]  (default 1.81e-5)
        * ``hub_height``           – hub centre height above ground [m]
        * ``shear_exp``            – wind shear exponent (default 0.2)
        * ``precone``              – precone angle [deg] (default 0)
        * ``tilt``                 – shaft tilt angle [deg] (default 0)
        * ``yaw``                  – nacelle yaw misalignment angle [deg] (default 0)
        * ``cone_structure``       – the mesh was coned by ``precone`` about the hub (default true); ``span_direction``
          and ``normal_direction`` are then the straight-blade vectors and rotate with the cone
        * ``span_direction``       – unit vector along blade span (default Z)
        * ``normal_direction``     – sense reference for the section normal
          the BEM *Np* rides (default Y, the fluid/downwind direction); it
          must be (nearly) parallel to that normal, it is not the axis
        * ``tangential_direction`` – optional; *Tp* follows the measured leading
          edge and a value on the opposite side raises ``ValueError`` (default:
          unset, so the sense is derived from the mesh)
        * ``partner_frame``        – optional, only ``"inertial"`` (the default) is
          accepted; ``"rotating"`` raises ``ValueError``.  The structural partner is
          the corotational Rust rotor solver: displacements are un-rotated by
          R(theta)^T on read and forces rotated by R(theta) on write, theta the
          end-of-window rotor angle
        * ``rotation_axis``        – rotor axis for that transform (default
          ``[0, 1, 0]``); must match the solid's ``rotor.rotation_axis``
    participant : str
        preCICE participant name (must match the XML config).
    config_file : str or Path
        Path to ``precice-config.xml``.
    coupling_mesh : str
        Name of the mesh provided by this participant.
    displacement_data : str
        Name of the displacement data field to read.
    force_data : str
        Name of the force data field to write.
    output_folder : str or Path
        Directory for CSV diagnostics.
    log_interval : int
        How many time windows between diagnostic log lines.
    write_vtu : bool
        ``output.write_vtu``.  ``True`` (default) writes ``<t>/fields.vtu``, ``<t>/bem_sections.vtu`` and the
        ``results.pvd`` entries every converged window; ``False`` skips those three and keeps
        ``<t>/bem_sectional.csv`` and ``bem_report.csv``.  No computed number depends on it.
    """

    #: Set by the aerodynamic dispatcher (``build_aero_participant_from_config``)
    #: when this participant is built through the generic ``aeroelast`` entry point;
    #: the dedicated ``aeroelast-bem-fsi`` CLI leaves it unset. Declared for the
    #: type checker - it is deliberately not created here.
    aero_runtime_context: object | None

    #: Skin wall edges of the section-rotation weights (S46), ``(E, 2)`` positional node indices; ``None`` = the mesh gave
    #: none (no shell element connectivity), see :meth:`_init_section_weights`.  Class-level so that a participant built
    #: without ``__init__`` reads the named fallback, never an ``AttributeError`` or an unnamed switch.
    _skin_edges: np.ndarray | None = None
    #: Which weights the section rotation reads: ``SECTION_WEIGHTS_SKIN_ARC`` or the named fallback
    #: ``SECTION_WEIGHTS_EQUAL_NO_SKIN_EDGES`` (logged as a WARNING the first time it is used).
    section_weights_mode: str = SECTION_WEIGHTS_EQUAL_NO_SKIN_EDGES
    #: What :meth:`_init_twist_estimator` built (T127): ``(estimator, reason)``, ``None`` = it never ran.  The estimator really in effect
    #: is read from it and from the current ``bem.deformed_twist`` by ``twist_estimator_effective`` / ``twist_estimator_reason``.
    _twist_estimator_built: tuple[str, str] | None = None
    #: The case file's own ``bem.twist_estimator``, ``None`` = absent (set by :meth:`_init_twist_estimator`; the provenance record writes it).
    twist_estimator_key: str | None = None
    #: ``bem.twist_estimator: box_skin`` (T61): per strip the node indices of the box read, ``None`` = that strip reads the ring.  The
    #: whole attribute is ``None`` for the other estimators.  Class-level so that a participant built without ``__init__`` reads the ring.
    _strip_box_indices: list[np.ndarray | None] | None = None
    #: Strips that read the ring although ``box_skin`` is on: no junction window, or fewer than three box nodes (fixed at construction).
    box_skin_fallback_strips: tuple[int, ...] = ()
    #: Strips of the last twist read whose box read was ``None`` (rank-deficient) and fell back to the ring.
    last_box_skin_runtime_fallbacks: int = 0
    #: ``bem.twist_estimator: flat_cut`` (T126) or ``box_cut``: per strip ``(nodes, gains)`` of
    #: :func:`section_contour.flat_cut_rotation_operator` or :meth:`box_cut.BoxCut.operator` at the strip centre, ``None`` = that strip
    #: reads the ring.  The whole attribute is ``None`` for the other estimators.
    _strip_cut_operators: list[tuple[np.ndarray, np.ndarray] | None] | None = None
    #: Strips that read the ring although ``flat_cut`` is on: no skin element is cut at the strip centre (fixed at construction).
    flat_cut_fallback_strips: tuple[int, ...] = ()
    #: Strips that read the ring although ``box_cut`` is on: no skin element is cut at the strip centre (fixed at construction).
    box_cut_fallback_strips: tuple[int, ...] = ()
    #: ``output.write_vtu``: per-window ``fields.vtu`` / ``bem_sections.vtu`` / ``results.pvd`` (L30: a 6000-window run is
    #: ~21 GB).  Class-level so that a participant built without ``__init__`` keeps the historical "write".
    _write_vtu: bool = True
    #: The per-strip integration length (m) the last :meth:`_compute_forces` handed to ``ForceProjector.project`` (T64): what the written
    #: section force and the ``L_applied`` outputs are built from.  ``None`` until a window has been computed (a bare participant).
    _applied_lengths: np.ndarray | None = None
    #: The per-strip prebend cone angle (rad) the last :meth:`_compute_forces` handed to ``ForceProjector.project`` (``bem.deformed_load_direction``), ``None`` =
    #: the projector's reference angle (T107: what the ``load_cone[deg]`` / ``moment_axis_cone[deg]`` columns of ``bem_sectional.csv`` are built from).
    _applied_load_cone: np.ndarray | None = None

    def __init__(
        self,
        mesh: MeshModel,
        blade_aero: BladeAero,
        bem_config: dict,
        participant: str = "Fluid",
        config_file: str | Path = "precice-config.xml",
        coupling_mesh: str = "Fluid-Mesh",
        displacement_data: str = "Displacement",
        force_data: str = "Force",
        output_folder: str | Path = "bem_fsi_results",
        velocity_data: str = "Velocity",
        log_interval: int = 10,
        viz_mesh: MeshModel | None = None,
        omega_mesh: str | None = None,
        omega_data: str = "AngularVelocity",
        omega_vertex: list[float] | None = None,
        element_properties: dict | None = None,
        theta_data: str = "Theta",
        write_vtu: bool = True,
    ) -> None:
        self._mesh = mesh
        self._blade_aero = blade_aero
        self._bem_cfg = bem_config
        # T139: name the keys of the ``bem`` block that no code reads (a WARNING; nothing else
        # changes).  The other blocks are named by ``build_from_config``, which sees the whole case.
        self._unread_case_keys: dict[str, list[str]] = case_keys.warn_unread_case_keys(
            {"bem": bem_config}, logger, blocks=("bem",)
        )
        follower_load_direction_enabled(bem_config)  # T58: refuse the key without the deformed precurve at construction
        if follower_moment_axis_enabled(bem_config):
            logger.info(
                "bem.deformed_moment_axis on: Mp acts about the tangent of the axis the load normal rides (%s); the sectional csv carries the applied angles (T107)",
                "the DEFORMED axis, bem.deformed_load_direction on"
                if follower_load_direction_enabled(bem_config)
                else "the REFERENCE axis, bem.deformed_load_direction off",
            )
        twist_estimator_mode(bem_config)  # T61: refuse a bad twist_estimator at construction
        if self._twist_feedback_scale() != 1.0:
            logger.warning(
                "bem.twist_feedback_scale = %g: the elastic twist fed to the BEM is scaled (diagnostic, T19); "
                "1.0 is the physical two-way behaviour",
                self._twist_feedback_scale(),
            )
        #: Counters of the last twist read (S25); all zero before the first deformed geometry.
        self.last_twist_diagnostics = TwistDiagnostics()
        self._participant_name = participant
        self._config_file = str(config_file)
        self._coupling_mesh = coupling_mesh
        self._displacement_data = displacement_data
        self._velocity_data = velocity_data
        if self._structural_velocity_enabled():
            logger.info(
                "bem.structural_velocity on: reading '%s' from the structure; BEM inflow is relative to the "
                "moving blade (T20)",
                velocity_data,
            )
        self._force_data = force_data
        self._output_folder = Path(output_folder)
        self._log_interval = log_interval
        self._write_vtu = bool(write_vtu)

        # omega preCICE read config (optional)
        self._omega_mesh: str | None = omega_mesh
        self._omega_data: str = omega_data
        # Rotor angle theta [rad] published by the structure on the omega mesh.
        self._theta_data: str = theta_data
        self._omega_vertex: np.ndarray = (
            np.asarray(omega_vertex, dtype=float) if omega_vertex is not None else np.zeros(3)
        )
        # Live omega [rad/s] — updated each time window from preCICE read or YAML fallback.
        # Converted to RPM inside _compute_forces before passing to CCBlade.
        self._current_omega: float = float(bem_config.get("omega", 0.0))

        # Reference node coordinates (n_nodes, 3) — immutable after init
        self._ref_coords: np.ndarray = mesh.coords_array.copy()
        self._n_nodes: int = self._ref_coords.shape[0]

        # -- Direction vectors (normalised once) ----------------------------
        self._span_dir = np.asarray(
            bem_config.get("span_direction", [0.0, 0.0, 1.0]),
            dtype=float,
        )
        self._span_dir /= np.linalg.norm(self._span_dir)

        self._normal_dir = np.asarray(
            bem_config.get("normal_direction", [0.0, 1.0, 0.0]),
            dtype=float,
        )
        self._normal_dir /= np.linalg.norm(self._normal_dir)

        # S39: with ``bem.cone_structure`` the mesh the participant receives was coned about the hub by the CLI
        # (``run_bem_fsi._build_mesh``), so the configured straight-blade span/normal rotate with it from the one
        # source, ``bem.precone``.  ``cone_structure: false`` (or precone 0) leaves both vectors exactly as configured.
        _cone_deg = structure_precone(bem_config)
        if _cone_deg != 0.0:
            self._span_dir, self._normal_dir = cone_directions(_cone_deg, self._span_dir, self._normal_dir)

        self._configured_tangential = bem_config.get("tangential_direction")
        self._tangential_dir = np.asarray(
            self._configured_tangential
            if self._configured_tangential is not None
            else [1.0, 0.0, 0.0],
            dtype=float,
        )
        self._tangential_dir /= np.linalg.norm(self._tangential_dir)

        # -- BEM solver keyword arguments (constant across iterations) ------
        self._bem_solver_kwargs: dict = {
            "rho": bem_config.get("air_density", 1.225),
            "mu": bem_config.get("dynamic_viscosity", 1.81206e-5),
            "precone": bem_config.get("precone", 0.0),
            "tilt": bem_config.get("tilt", 0.0),
            "yaw": bem_config.get("yaw", 0.0),
            "hub_height": bem_config.get("hub_height", 150.0),
            "shear_exp": bem_config.get("shear_exp", 0.2),
        }
        if bool(bem_config.get("deformed_presweep", True)):
            # T50: every BEM this participant builds (reference, zero-displacement and rebuilt) carries the sweep; key false adds nothing.
            self._bem_solver_kwargs["use_presweep"] = True

        # -- Reference BEM solver and projector -----------------------------
        self._bem_solver = BEMSolver(blade_aero, **self._bem_solver_kwargs)

        # ``element_properties`` carries the deck's section-property map to the
        # wall-flow moment realisation.  The CLI builds it from the same generator
        # that produced the element-bearing coupling mesh, so every wall's shear
        # stiffness ``S = G*t`` resolves and ``_ring_section_is_realisable`` accepts
        # the precomputed ring.  ``None`` (a direct caller, or a property-less mesh)
        # keeps the minimum-norm ``_distribute`` fallback.
        ref_projector = ForceProjector(
            mesh,
            blade_aero,
            span_direction=self._span_dir,
            normal_direction=self._normal_dir,
            tangential_direction=self._configured_tangential,
            element_properties=element_properties,
        )
        self._projector = ref_projector

        # -- Mesh span rotation -> BEM twist sense --------------------------
        # A positive rotation of the section about +span carries its LEADING EDGE
        # toward ``+span x leading_edge``.  The deck puts the leading edge at +x and
        # the load frame puts the downwind (normal) axis at +y, so that motion is
        # downwind: the section pitches NOSE-UP (toward stall), the angle of attack
        # RISES, and CCBlade's ``alpha = phi - theta`` therefore requires ``theta`` to
        # FALL.  The mesh rotation and the BEM twist angle are opposite-sensed and the
        # factor is -1.  ``_resolve_twist_sense`` reads the leading edge off the
        # projector, which measures it per strip against the deck's own aerofoil tables.
        self._twist_mesh_to_bem: float = self._resolve_twist_sense()

        # -- Strip-to-node mapping from the reference projector -------------
        # These index arrays define which mesh nodes belong to each BEM strip.
        # The mapping is established on the reference geometry and is used by
        # the deformed-geometry methods (radial position averaging and the
        # strip's centre-ring selection).  The projector keeps this same
        # reference assignment for the load distribution.
        self._strip_node_indices: list[np.ndarray] = [
            strip.node_indices.copy() for strip in ref_projector._strips
        ]

        # -- Reference per-strip quantities (all radial ones HUB-referenced) --
        self._ref_r: np.ndarray = blade_aero.r.copy()  # (n_strips,)
        self._ref_twist: np.ndarray = blade_aero.twist.copy()  # (n_strips,) rad
        # Mesh span coordinate (mesh datum).  Radii fed to the BEM never use it:
        # they are _ref_r plus a displacement increment (_compute_deformed_geometry).
        self._mesh_span: np.ndarray = self._ref_coords @ self._span_dir
        # Abscissa of the second-order shortening integral: the clamped root and
        # each strip's centroid on the mesh span coordinate (NaN for an empty strip).
        self._root_span: float = float(np.min(self._mesh_span))
        self._strip_span: np.ndarray = np.array(
            [self._mesh_span[idx].mean() if len(idx) else np.nan for idx in self._strip_node_indices]
        )
        # Mesh-datum strip centres and widths, from the reference projector.
        self._strip_centres: np.ndarray = np.array([s.r_center for s in ref_projector._strips])
        self._strip_widths: np.ndarray = np.array([s.dr for s in ref_projector._strips])
        # The physical ring at each strip's centre: the section the elastic
        # twist is measured on (a strip spans ~4 mesh stations, so its whole
        # node cloud is not one section).
        self._strip_ring_indices: list[np.ndarray] = self._find_strip_rings(ref_projector._strip_ring_groups)
        # The weights of the section-rotation fit over those rings: tributary skin wall length (S46).
        self._init_section_weights(mesh)

        # -- Working copy of the mesh for projector reconstruction ----------
        # A single deep copy is made at init time; subsequent iterations
        # mutate its coords_array via the setter (O(n_nodes) per call)
        # instead of creating a new deep copy every iteration.
        self._working_mesh: MeshModel = copy.deepcopy(mesh)

        # -- Full mesh with elements for surface VTU output -----------------
        # When a coupling_node_set filter is applied in the CLI, the coupling
        # mesh has no elements. viz_mesh keeps the full mesh for ParaView output.
        self._viz_mesh: MeshModel = viz_mesh if viz_mesh is not None else mesh
        # The support of ``bem.twist_estimator``: the box cuts (default), the flat cuts, the box nodes, or nothing at all for ``ring``
        self._init_twist_estimator()

        # -- Tip node index (max span coordinate) --------------------------
        # disp[-1] is NOT guaranteed to be the tip — node ordering in the
        # coupling mesh depends on the mesh generator + coupling_node_set filter.
        span_coords = self._ref_coords @ self._span_dir  # (n_nodes,)
        self._tip_node_idx: int = int(np.argmax(span_coords))

        # -- Counters and live azimuth --------------------------------------
        self._last_forces = np.zeros((self._n_nodes, 3), dtype=float)
        self._previous_iteration_forces: Optional[np.ndarray] = None
        self._window_count = 0
        self._iteration_count = 0
        # Rotating-frame displacement of the previous converged window (structural-velocity guard, S10).
        self._previous_window_displacements: Optional[np.ndarray] = None
        # CCBlade azimuth [deg] at structure angle theta = 0 (static YAML value).
        self._azimuth_offset: float = float(bem_config.get("azimuth", 0.0))

        # -- Partner frame at the preCICE boundary (T7a) ---------------------
        # The partner (Rust rotor_fsi.rs, always corotational) exchanges global
        # vectors, so displacements are un-rotated on read and forces rotated on
        # write; the transform is unconditional.
        self._partner_frame: str = _parse_partner_frame(bem_config)
        self._rotation_axis: np.ndarray = _parse_rotation_axis(bem_config)
        # Rotor angle theta [rad] read from the structure (Rust ``theta_target``, the
        # end-of-window angle it rotates forces and displacements with).  This is the only
        # source of the angle: the participant never integrates omega itself.  It is also
        # the CCBlade azimuth (see ``_azimuth_deg``).
        self._partner_theta: float = 0.0

    # -----------------------------------------------------------------------
    # Rotor-frame boundary
    # -----------------------------------------------------------------------

    def _read_rotor_state(self, adapter) -> None:
        """Read omega and theta from the omega mesh (same time level, end of window)."""
        if self._omega_mesh is None:
            return
        omega_arr = adapter.read_data(self._omega_mesh, self._omega_data)
        if omega_arr is not None and np.asarray(omega_arr).size > 0:
            previous_omega = self._current_omega
            new_omega = float(np.asarray(omega_arr).ravel()[0])
            changed = abs(new_omega - previous_omega) > 1e-6
            logger.info(
                "[BEM-FSI] ω received from preCICE: %.6f%s rad/s (window %d, iteration %d)",
                new_omega,
                f" (was {previous_omega:.6f})" if changed else " unchanged",
                self._window_count,
                self._iteration_count,
            )
            self._current_omega = new_omega
        theta_arr = adapter.read_data(self._omega_mesh, self._theta_data)
        if theta_arr is not None and np.asarray(theta_arr).size > 0:
            self._partner_theta = float(np.asarray(theta_arr).ravel()[0])

    def _require_partner_theta(self, adapter) -> None:
        """Fail at setup when the preCICE configuration does not carry the theta data."""
        try:
            adapter.precice.get_data_dimensions(self._omega_mesh, self._theta_data)
        except Exception as exc:  # preCICE raises RuntimeError for unknown data
            raise RuntimeError(
                f"the structural partner publishes the rotor angle as data '{self._theta_data}' "
                f"on mesh '{self._omega_mesh}' (the BEM takes its frame rotation and CCBlade "
                "azimuth from it), but the preCICE configuration does not declare it: add "
                f'<data:scalar name="{self._theta_data}" />, use it in both omega meshes, '
                "write it from the structure, read it here, and exchange it from the structure "
                f"(initialize=\"true\"). preCICE said: {exc}"
            ) from exc

    def _azimuth_deg(self) -> float:
        """CCBlade azimuth [deg] for the current angle: ``bem.azimuth + degrees(theta)``.

        Both CCBlade's azimuth and the structure's theta are positive rotations of the rotor
        about its shaft (see ``tests/validation/rotor/test_bem_theta_from_structure.py``).
        Same time level as the frame rotation, the end of the window: the loads computed
        here are applied to the blade at the angle the structure rotates them with.
        """
        return (self._azimuth_offset + math.degrees(self._partner_theta)) % 360.0

    def _displacements_from_partner(self, displacements: np.ndarray) -> np.ndarray:
        """Bring the read displacements into the rotating (blade) frame."""
        if len(displacements) == 0:
            return displacements
        return _to_rotating(displacements, self._rotation_axis, self._partner_theta)

    def _forces_to_partner(self, forces: np.ndarray) -> np.ndarray:
        """Express the rotating-frame forces in the partner's frame for writing."""
        if len(forces) == 0:
            return forces
        return _to_inertial(forces, self._rotation_axis, self._partner_theta)

    # -----------------------------------------------------------------------
    # Public API
    # -----------------------------------------------------------------------

    def run(self) -> None:
        """Execute the preCICE coupling loop (blocking until finalized)."""
        # Lazy import — the Adapter (and its precice dependency) are only
        # loaded when actually running, avoiding GLIBCXX errors on login nodes.
        from aeroelast.solvers.fsi.base import Adapter

        self._output_folder.mkdir(parents=True, exist_ok=True)
        self._init_root_failure_csv()
        self._write_twist_estimator_record()
        self._write_unread_case_keys_record()

        _coupling_meshes = {self._coupling_mesh: self._ref_coords}
        if self._omega_mesh is not None:
            _coupling_meshes[self._omega_mesh] = self._omega_vertex.reshape(1, 3)
            logger.info(
                "[BEM-FSI] omega preCICE read ENABLED: mesh=%s  data=%s  vertex=%s",
                self._omega_mesh,
                self._omega_data,
                self._omega_vertex.tolist(),
            )
        else:
            logger.info(
                "[BEM-FSI] omega preCICE read DISABLED "
                "(no omega_mesh configured — using static yaml omega=%.6f rad/s)",
                self._current_omega,
            )

        adapter = Adapter(
            participant=self._participant_name,
            config_file=self._config_file,
            coupling_meshes=_coupling_meshes,
        )
        if self._omega_mesh is not None:
            self._require_partner_theta(adapter)
        adapter.initialize()

        logger.info(
            "[BEM-FSI] Initialized.  Participant=%s  mesh=%s  nodes=%d  strips=%d",
            self._participant_name,
            self._coupling_mesh,
            self._n_nodes,
            len(self._strip_node_indices),
        )

        bem_result: Optional[BEMResult] = None

        while adapter.is_coupling_ongoing:
            # preCICE 3.x requires explicit checkpoint write/read guards.
            if adapter.requires_writing_checkpoint:
                adapter.store_checkpoint((self._last_forces.copy(),))

            if adapter.requires_reading_checkpoint:
                states = adapter.retrieve_checkpoint()
                self._last_forces = states[0]
                self._iteration_count += 1

            dt = adapter.dt

            # Read displacements from the structural solver (partner frame;
            # brought to the rotating frame below, once omega is current).
            displacements_read = adapter.read_data(self._coupling_mesh, self._displacement_data)
            velocities_read = (
                adapter.read_data(self._coupling_mesh, self._velocity_data)
                if self._structural_velocity_enabled()
                else None
            )

            # Live rotor speed and rotor angle from the structure.
            self._read_rotor_state(adapter)

            # From here on ``displacements`` is ROTATING-frame (blade frame):
            # the BEM geometry, disp_max, the log lines, the timestep output and
            # the bem_report.csv tip columns all use it.  With an inertial
            # partner it is R(theta_end)^T . u_read, theta_end read just above.
            displacements = self._displacements_from_partner(displacements_read)
            if len(displacements) == 0:
                disp_max = 0.0
            else:
                disp_max = float(np.max(np.linalg.norm(displacements, axis=1)))

            # BEM on (possibly deformed) geometry
            # Structural velocity (bem.structural_velocity): same partner-frame rotation as the displacement.
            velocities = None if velocities_read is None else self._displacements_from_partner(velocities_read)
            forces, bem_result = self._compute_forces(displacements, velocities=velocities)
            force_norm = float(np.linalg.norm(forces))
            if self._previous_iteration_forces is None:
                force_delta = 0.0
            else:
                force_delta = float(np.linalg.norm(forces - self._previous_iteration_forces))
            logger.info(
                "[BEM-FSI] coupling iter: window=%d iteration=%d | geometry=%s "
                "| max_disp=%.6e m | ||F||=%.6e N | ΔF_iter=%.6e N",
                self._window_count,
                self._iteration_count,
                "reference" if disp_max < 1e-12 else "deformed",
                disp_max,
                force_norm,
                force_delta,
            )
            self._previous_iteration_forces = forces.copy()

            # ``forces`` stays rotating-frame (checkpoint, _last_forces,
            # _previous_iteration_forces, output); only the written copy is
            # expressed in the partner's frame.
            adapter.write_data(
                self._coupling_mesh, self._force_data, self._forces_to_partner(forces)
            )

            adapter.advance(dt)
            converged = adapter.is_time_window_complete
            self._record_root_failures(bem_result, converged, dt)

            if converged:
                # Converged window only (never a sub-iteration: a checkpoint reload rewinds the structure).
                self._require_written_structural_velocity(
                    self._previous_window_displacements, displacements, velocities_read
                )
                self._previous_window_displacements = displacements.copy()
                self._last_forces = forces
                self._previous_iteration_forces = None
                self._window_count += 1
                iterations = self._iteration_count + 1  # the counter holds the repeated ones
                self._iteration_count = 0
                current_time = self._window_count * dt

                self._write_timestep_output(
                    forces,
                    displacements,
                    bem_result,
                    self._window_count,
                    current_time,
                )

                if self._window_count % self._log_interval == 0:
                    self._log_window(
                        bem_result,
                        displacements,
                        current_time,
                        iterations=iterations,
                    )

        adapter.finalize()
        logger.info("[BEM-FSI] Finalized after %d time windows.", self._window_count)

    def _write_twist_estimator_record(self) -> None:
        """Write ``bem_twist_estimator.json``: which section-rotation estimator this run feeds the BEM twist with, why, and the strips that read the ring instead (T127).

        One file per run, at the start: the estimator is fixed at construction.  ``key`` is the case file's ``bem.twist_estimator``
        (``null`` = absent); the csv products are unchanged.
        """
        record = {
            "key": self.twist_estimator_key,
            "effective": self.twist_estimator_effective,
            "reason": self.twist_estimator_reason,
            "fallback_strips": list(self.flat_cut_fallback_strips or self.box_skin_fallback_strips or self.box_cut_fallback_strips),
            "n_strips": len(self._strip_node_indices),
            "section_weights_mode": self.section_weights_mode,
        }
        (self._output_folder / "bem_twist_estimator.json").write_text(json.dumps(record, indent=1) + "\n")

    def _write_unread_case_keys_record(self) -> None:
        """Write ``bem_unread_case_keys.json``: the case keys no code reads (T139); no file if none."""
        unread = self.__dict__.get("_unread_case_keys") or {}
        if not unread:
            return
        record = {
            "unread": {case_keys.block_label(block): list(keys) for block, keys in unread.items()},
            "messages": case_keys.unread_messages(unread),
        }
        path = self._output_folder / "bem_unread_case_keys.json"
        path.write_text(json.dumps(record, indent=1) + "\n")

    # -----------------------------------------------------------------------
    # CCBlade root-search failures (T66)
    # -----------------------------------------------------------------------
    _ROOT_FAILURE_HEADER = "Time [s],Window,Iteration,Converged,Real-azimuth strips,Sector strips,Evaluations"
    #: ``Evaluations`` of a sub-iteration whose root search the engine could not observe (``BEMResult.root_search_observable`` False).
    _NOT_OBSERVABLE = "not observable"

    def _init_root_failure_csv(self) -> None:
        """Create ``bem_root_failures.csv`` (header only) so that "recorded, none" differs from "not recorded" (a run written before T66)."""
        csv_path = self._output_folder / "bem_root_failures.csv"
        if not csv_path.exists():
            csv_path.write_text(self._ROOT_FAILURE_HEADER + "\n")

    def _record_root_failures(self, bem_result: BEMResult, converged: bool, dt: float) -> None:
        """Record and log the strips whose CCBlade root search failed in this sub-iteration; nothing for a sub-iteration without one.

        A sub-iteration the engine could not observe (``root_search_observable`` False) gets a row with ``Evaluations`` = ``not observable`` and no strips,
        never a missing row.

        Called after ``advance``: ``converged`` is ``is_time_window_complete`` (this sub-iteration closes the window).  ``Time`` is the end time of the
        window (the ``Time [s]`` of ``bem_report.csv``), ``Window`` and ``Iteration`` are 1-based (``Step`` of ``bem_report.csv`` and the iterations
        log of preCICE; the ``coupling iter`` log lines count from 0).  The loads are not touched: they are CCBlade's own (a failed strip is zeroed when its ``phi = 0`` load is NaN).
        """
        if bem_result.root_search_observable and bem_result.n_failed_evaluations == 0:
            return
        window, iteration = self._window_count + 1, self._iteration_count + 1
        time = window * dt
        if not bem_result.root_search_observable:
            # The engine's spy saw nothing (it warned once): say so per sub-iteration, a file without rows would read as "no failure".
            with open(self._output_folder / "bem_root_failures.csv", "a") as f:
                f.write(f"{time:.6f},{window},{iteration},{int(converged)},,,{self._NOT_OBSERVABLE}\n")
            return
        real, sector = list(bem_result.failed_strips), list(bem_result.failed_sector_strips)
        logger.warning(
            "[BEM-FSI] CCBlade root search failed: t=%.6f s | window=%d | iteration=%d | converged=%s "
            "| real-azimuth strips=%s | sector-call strips=%s | evaluations=%d",
            time,
            window,
            iteration,
            converged,
            real,
            sector,
            bem_result.n_failed_evaluations,
        )
        with open(self._output_folder / "bem_root_failures.csv", "a") as f:
            f.write(
                f"{time:.6f},{window},{iteration},{int(converged)},"
                f"{';'.join(map(str, real))},{';'.join(map(str, sector))},{bem_result.n_failed_evaluations}\n"
            )

    # -----------------------------------------------------------------------
    # Deformed geometry extraction
    # -----------------------------------------------------------------------

    def _compute_deformed_geometry(
        self,
        displacements: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray]:
        r"""Extract deformed BEM strip radii and twist from nodal displacements.

        For the full mathematical derivation see the module-level docstring.

        **Algorithm summary** (per strip *k*):

        1. Deformed coordinates :math:`\mathbf{x}_i = \mathbf{X}_i + \mathbf{u}_i`.
        2. Radial position: the deck station radius ``_ref_r[k]`` plus the mean span-wise
           displacement of the strip nodes (see the module docstring's "Datum"), minus
           the second-order shortening of the span (``_span_shortening``).
        3. Elastic twist: the in-plane section rotation of the strip's centre physical
           ring (``_section_rotation``), converted into the BEM's twist sense.
        4. Deformed twist:
           :math:`\theta_k^{\mathrm{def}} = \theta_k^{\mathrm{ref}} + \Delta\theta_k`.

        ``bem.deformed_radius: false`` / ``bem.deformed_twist: false`` (default ``true``)
        return ``_ref_r`` / ``_ref_twist`` instead (one-way = both false).

        Parameters
        ----------
        displacements : ndarray, shape (n_nodes, 3)
            Nodal displacement vectors from the structural solver.

        Returns
        -------
        r_def : ndarray, shape (n_strips,)
            Deformed radial position of each BEM strip on the **hub datum** (the same
            datum as ``_ref_r``).
        twist_def : ndarray, shape (n_strips,)
            Total aerodynamic twist at each strip [rad], reference plus the elastic
            torsion increment, in the BEM's twist sense.
        """
        n_strips = len(self._strip_node_indices)
        r_def = np.empty(n_strips)
        twist_def = np.empty(n_strips)
        feed_radius = bool(self._bem_cfg.get("deformed_radius", True))
        feed_twist = bool(self._bem_cfg.get("deformed_twist", True))
        twist_scale = self._twist_feedback_scale()  # bem.twist_feedback_scale, default 1.0 (T19)

        s = self._span_dir
        u_mean = np.zeros((n_strips, 3))
        diagnostics = TwistDiagnostics()
        self.last_box_skin_runtime_fallbacks = 0
        kinematics = self._section_kinematics_table(displacements)
        for k in range(n_strips):
            idx = self._strip_node_indices[k]
            if len(idx) == 0:
                diagnostics.empty_strips += 1
                r_def[k] = self._ref_r[k]
                twist_def[k] = self._ref_twist[k]
                continue

            # Deformed radial position, first order: the deck station radius plus the
            # strip's mean span-wise displacement, so u = 0 returns _ref_r exactly (see
            # the module docstring's "Datum" paragraph).
            u_mean[k] = displacements[idx].mean(axis=0)
            r_def[k] = self._ref_r[k] + float(u_mean[k] @ s)

            # Elastic twist: the rotation of the strip's centre physical ring
            # about the span axis, taken into the BEM's twist sense (see
            # _twist_mesh_to_bem).  A degenerate ring has no measurable section
            # rotation, so that strip keeps its reference twist rather than
            # falling back to a second, disagreeing estimator.
            omega = self._strip_rotation(displacements, k, kinematics)
            if omega is None:
                diagnostics.twist_none += 1
            twist_def[k] = self._ref_twist[k] + twist_scale * (
                self._twist_mesh_to_bem * (0.0 if omega is None else omega)
            )

        self.last_twist_diagnostics = diagnostics
        if diagnostics.any() and feed_twist:
            # Fixed by the ring structure, so it repeats every sub-iteration: WARNING when the
            # counts first appear or change, DEBUG while unchanged.
            counts = tuple(diagnostics.as_dict().values())
            level = logging.DEBUG if counts == getattr(self, "_last_warned_twist_counts", None) else logging.WARNING
            self._last_warned_twist_counts = counts
            logger.log(
                level,
                "BEM twist read diagnostics: twist_none=%d empty_strips=%d (of %d strips); these "
                "strips keep their reference twist",
                diagnostics.twist_none,
                diagnostics.empty_strips,
                n_strips,
            )
        if feed_radius:
            r_def -= self._span_shortening(u_mean)
        else:
            r_def = self._ref_r.copy()  # one-way: no radial feedback (deformed_radius: false)
        if not feed_twist:
            twist_def = self._ref_twist.copy()  # one-way: no twist feedback (deformed_twist: false)
        return r_def, twist_def

    def _structural_velocity_enabled(self) -> bool:
        """``bem.structural_velocity`` (default ``True``); ``ValueError`` unless a boolean."""
        raw = self._bem_cfg.get("structural_velocity", True)
        if not isinstance(raw, bool):
            raise ValueError(f"bem.structural_velocity must be a boolean (true|false), got {raw!r}")
        return raw

    @staticmethod
    def _require_written_structural_velocity(
        previous_displacements: Optional[np.ndarray],
        displacements: np.ndarray,
        velocities: Optional[np.ndarray],
    ) -> None:
        """Stop a run whose structure moves while the ``Velocity`` it reads is identically zero (S10 of l5-two-way).

        Called once per converged window with the displacement of the previous converged window, the current one and
        the velocity read in this window (``None`` when ``bem.structural_velocity`` is false).  Raises ``RuntimeError``
        only if all three hold: a previous window exists, the displacement differs from it, and every velocity
        component is exactly ``0.0``.  No tolerance: a structure at rest has zero velocity legitimately, and any
        written velocity is nonzero somewhere.  Pure: no state, no preCICE.
        """
        if velocities is None or previous_displacements is None:
            return
        velocities = np.asarray(velocities)
        if velocities.size == 0 or np.any(velocities != 0.0):
            return
        if np.array_equal(previous_displacements, displacements):
            return
        raise RuntimeError(
            "bem.structural_velocity is on and the structure moved between converged windows, but the Velocity "
            "read from the solid is identically zero: nobody is writing it, so the structural velocity is not in "
            "the BEM inflow. Three places must agree: (1) the solid yaml `solver.rotor.send_velocity_to_precice` "
            "(true; the default only in the corotational rotor solver), (2) the fluid yaml `bem.structural_velocity`, "
            "(3) the `Velocity` data written by the solid and exchanged in the preCICE configuration (read by the "
            "fluid on the coupling mesh). To run without the exchange set `bem.structural_velocity: false` on the "
            "fluid, `solver.rotor.send_velocity_to_precice: false` on the solid, and remove the `Velocity` data "
            "from the preCICE configuration."
        )

    def _strip_structural_velocity(self, velocities: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Strip-mean structural velocity on the BEM load directions: ``(v_n, v_t)``, one value per strip (m/s).

        ``velocities`` is the rotating-frame nodal velocity, shape ``(n_nodes, 3)``.  ``v_n`` is the component along
        the direction ``Np`` is applied on (the projector's strip load normal, flap, positive downwind) and ``v_t``
        along the direction of ``Tp`` (rotor tangential, the sense of rotation), so the pair is in the frame of
        CCBlade's ``Vx`` / ``Vy``.  The mean uses the strip's reference node set with equal weights, as the strip-mean
        displacement of :meth:`_compute_deformed_geometry` does.  A strip without nodes gets zero.
        """
        n_strips = len(self._strip_node_indices)
        v_n = np.zeros(n_strips)
        v_t = np.zeros(n_strips)
        tangential = self._projector._rotor_tangential_dir
        for k, idx in enumerate(self._strip_node_indices):
            if len(idx) == 0:
                continue
            v_mean = velocities[idx].mean(axis=0)
            v_n[k] = float(v_mean @ self._projector._strip_load_normal(k))
            v_t[k] = float(v_mean @ tangential)
        return v_n, v_t

    def _twist_feedback_scale(self) -> float:
        """``bem.twist_feedback_scale`` as a float (default ``1.0``); ``ValueError`` unless a finite real number.

        Multiplies only the elastic part of the twist fed to the BEM (module docstring, "Twist feedback scale").
        Booleans are rejected: ``True`` would silently read as ``1.0``.
        """
        raw = self._bem_cfg.get("twist_feedback_scale", 1.0)
        if isinstance(raw, bool) or not isinstance(raw, (int, float, np.integer, np.floating)):
            raise ValueError(
                f"bem.twist_feedback_scale must be a finite real number, got {raw!r} ({type(raw).__name__})"
            )
        scale = float(raw)
        if not np.isfinite(scale):
            raise ValueError(f"bem.twist_feedback_scale must be a finite real number, got {raw!r}")
        return scale

    def _span_shortening(self, u_mean: np.ndarray) -> np.ndarray:
        r"""Second-order shortening :math:`\frac12\int_{root}^{s_k}|\bar{\mathbf{u}}_\perp'|^2 ds`.

        The linear structural solve carries the first-order span-wise displacement only;
        this is the term it cannot produce (module docstring, "Why the second-order
        term").  The integral runs over the strip centroids sorted along the mesh span
        coordinate, starting at the clamped root where the displacement and its slope
        vanish.  Empty strips take no part and get zero.

        Parameters
        ----------
        u_mean : ndarray, shape (n_strips, 3)
            Mean nodal displacement of each strip.

        Returns
        -------
        ndarray, shape (n_strips,)
            Non-negative shortening [m] to subtract from the first-order radius.
        """
        out = np.zeros(len(u_mean))
        valid = np.flatnonzero(np.isfinite(self._strip_span))
        if len(valid) == 0:
            return out
        order = valid[np.argsort(self._strip_span[valid])]
        s = self._span_dir
        u_perp = u_mean[order] - np.outer(u_mean[order] @ s, s)
        x = np.concatenate([[self._root_span], self._strip_span[order]])
        slope = np.gradient(np.vstack([np.zeros(3), u_perp]), x, axis=0)
        g = np.sum(slope**2, axis=1)
        out[order] = 0.5 * np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(x))
        return out

    def _compute_deformed_prebend(self, displacements: np.ndarray) -> np.ndarray | None:
        r"""Per-strip prebend of the deformed axis [m]: reference prebend plus the out-of-plane displacement.

        ``None`` when ``bem.deformed_precurve`` is false (default true), in which case the BEM keeps the
        stations' reference prebend exactly as before the key existed.

        **What is fed.**  ``prebend_k = prebend_k^ref + mean_i(u_i . n)`` over the strip's nodes, with ``n`` the
        load-frame downwind axis (``_normal_dir``): the flap displacement, positive downwind, in the same frame
        and sign as the windIO ``reference_axis.x`` / AeroDyn ``BlCrvAC`` prebend (negative upwind).  The engine
        passes ``precurve = +prebend`` to CCBlade (``engine.BEMSolver``: CCBlade's ``x`` is downwind, so the shell's
        sign is its own).  The edge component (along the chord)
        is **not** fed here (the edge has its own key, ``bem.deformed_presweep``: :meth:`_compute_deformed_presweep`) and neither
        is the axial component, which belongs to ``r_def``.  An empty strip keeps its reference prebend.

        **No double counting of the axial shortening.**  CCBlade's ``(r, precurve)`` are the two blade-frame
        coordinates of the axis point (along the coned span, and normal to it; ``x_az = -r sin(precone) +
        precurve cos(precone)``, ``z_az = r cos(precone) + precurve sin(precone)``, with CCBlade's own ``precone`` =
        ``-bem.precone``).  A material point of the
        reference axis at ``(z_k, y_k)`` (``y_k`` the prebend) sits after the deformation at

        .. math::

            z_k^{\mathrm{def}} = z_k + \bar u_{s,k} - \tfrac12\!\int_{root}^{s_k}|\bar{\mathbf u}_\perp'|^2 ds,
            \qquad
            y_k^{\mathrm{def}} = y_k + \bar{\mathbf u}_k\cdot\hat{\mathbf n},

        the first being ``r_def`` (the span coordinate; the shortening, which the linear solve cannot produce,
        lives there and only there) and the second the fed prebend.  The pair is the deformed *point*, not a
        parametrisation by arc length: ``precurve`` is a transverse coordinate and is not corrected by the
        shortening, and ``r_def`` carries no flap term beyond it, so each effect enters exactly once.  Check: a
        rigid rotation ``b`` of the blade about its root moves ``(z, y)`` to ``(z cos b - y sin b, z sin b + y
        cos b)``; the first-order field ``(-b y, b z)`` plus the shortening ``-b^2 z/2`` reproduces it to
        ``O(b^2 y, b^3 z)``, which is the same blade at precone ``+ b``
        (``tests/validation/bem/test_deformed_precurve.py``).  The BEM stays one-dimensional in ``r``: the
        loads are integrated over the path length CCBlade itself uses (``_integration_lengths``: the deformed ``r`` and the fed
        precurve / presweep), and CCBlade derives the local cone angle from ``d precurve / d r`` of the fed curve.

        Parameters
        ----------
        displacements : ndarray, shape (n_nodes, 3)
            Nodal displacements, in the same frame as ``_compute_deformed_geometry``.

        Returns
        -------
        ndarray, shape (n_strips,) or None
            Prebend per strip, in the station order of ``_blade_aero``; ``None`` when the key is off.
        """
        if not bool(self._bem_cfg.get("deformed_precurve", BEMConfig.deformed_precurve)):
            return None
        prebend = np.array([st.prebend for st in self._blade_aero.stations], dtype=float)
        n = self._normal_dir
        for k, idx in enumerate(self._strip_node_indices):
            if len(idx):
                prebend[k] += float(displacements[idx].mean(axis=0) @ n)
        return prebend

    def _compute_deformed_presweep(self, displacements: np.ndarray) -> np.ndarray | None:
        r"""Per-strip presweep of the deformed axis [m]: reference sweep plus the displacement toward the trailing edge.

        ``None`` when ``bem.deformed_presweep`` is false (default true), in which case CCBlade receives no
        ``presweep`` at all, exactly as before the key existed.  The edge twin of :meth:`_compute_deformed_prebend`.

        **What is fed.**  ``presweep_k = sweep_k^ref + mean_i(u_i . e_TE)`` over the strip's nodes, with ``e_TE`` the
        unit **trailing-edge** direction of the blade frame, orthogonal to the span ``_span_dir`` and to the downwind
        normal ``_normal_dir`` (both rotated with the cone, so this is the edge direction of the *coned* blade).  CCBlade
        and AeroDyn take the blade ``+y`` toward the trailing edge (``presweep`` / ``BlSwpAC``), so a displacement toward
        the trailing edge is positive presweep, in the same sense in CCBlade's frame and in the deck's (the T45 mirror
        leaves ``y`` where it is; ``engine.BEMSolver``).  The flap component is the other key's business
        (``deformed_precurve``) and the axial one belongs to ``r_def``; neither is fed here.  An empty strip keeps its
        reference sweep.

        **Which vector is the edge direction.**  ``self._projector._rotor_tangential_dir`` ``t``: the direction ``+Tp``
        is applied on, the sense of rotation, i.e. the **leading-edge** side (the projector measures the mesh's leading
        edge and refuses a configured ``tangential_direction`` that points away from it), hence
        ``e_TE = -(t - (t.s) s - (t.n) n) / |.|``.  The participant's own ``_tangential_dir`` is only the configured
        reference (default ``+x``, not cone-aware, its sense is not checked here) and is not used.  The cone rotates
        the blade about the mesh ``x`` axis, so on a coned blade ``t`` is the same edge axis; projecting it out of the
        rotated ``s`` and ``n`` makes the result independent of the small components a measured leading edge carries.
        ``_strip_structural_velocity`` reads the same ``t`` (``v_t``, the in-plane velocity): this is its position
        twin, ``dVx = -Omega y sin(c_u)`` with ``y`` toward the trailing edge and ``c_u`` the local lean upwind
        (``tests/validation/bem/test_deformed_presweep.py`` pins the sign against that closed form).

        **No double counting.**  ``r_def`` already subtracts the second-order shortening from the displacement
        perpendicular to the span, edge component included; no radius change is added here.  As for the flap channel,
        ``(r_def, presweep)`` are the two coordinates of the deformed point of the axis in the blade frame, and a
        rigid lag rotation ``g`` of the blade about its root (``u = g (z - z_root)`` toward the trailing edge) is
        reproduced to ``O(g^3)`` (same test).  The BEM stays one-dimensional in ``r``.

        Parameters
        ----------
        displacements : ndarray, shape (n_nodes, 3)
            Nodal displacements, in the same frame as ``_compute_deformed_geometry``.

        Returns
        -------
        ndarray, shape (n_strips,) or None
            Presweep per strip, in the station order of ``_blade_aero``; ``None`` when the key is off.
        """
        if not bool(self._bem_cfg.get("deformed_presweep", True)):
            return None
        s, n = self._span_dir, self._normal_dir
        t = np.asarray(self._projector._rotor_tangential_dir, dtype=float)
        in_plane = t - float(t @ s) * s
        in_plane = in_plane - float(in_plane @ n) * n
        norm = float(np.linalg.norm(in_plane))
        if norm <= 1e-12:
            raise ValueError(
                "bem.deformed_presweep: the rotor tangential direction has no component orthogonal to the span and the "
                f"normal ({t.tolist()}), so the trailing-edge direction is undefined"
            )
        e_te = -in_plane / norm
        presweep = np.array([st.sweep for st in self._blade_aero.stations], dtype=float)
        for k, idx in enumerate(self._strip_node_indices):
            if len(idx):
                presweep[k] += float(displacements[idx].mean(axis=0) @ e_te)
        return presweep

    def _compute_deformed_load_cone(self, deformed_aero: BladeAero) -> np.ndarray | None:
        r"""Per-strip prebend cone angle of the DEFORMED axis [rad] the load normal follows, or ``None`` (key off).

        ``None`` unless ``bem.deformed_load_direction`` is true (default false): the projector then keeps the reference angle it
        was built with and every result is bit-identical to the participant before the key existed (T58).

        **Which angle.**  ``a_k^def = ccblade_prebend_cone(r_def, prebend_def, R_hub, R_tip)[k]`` on the arrays of ``deformed_aero``
        -- the very ``r``, ``precurve`` (= reference prebend + strip-mean ``u . n``), ``Rhub`` and ``Rtip`` the rebuilt BEM hands
        CCBlade, whose ``defineCurvature`` builds its cone angle from them alone: the mean of the two adjacent secant angles
        ``atan2(d prebend, d r)`` of the path ``[Rhub, r_1 .. r_n, Rtip]``, positive toward the downwind normal ``n0`` of the shell
        (``test_deformed_load_direction.py`` pins it against CCBlade's own ``definecurvature`` on the deformed rotor).  So ``Np`` is
        normal to the deformed blade as CCBlade computed it.

        **Frame and composition.**  ``(r, precurve)`` are the two coordinates of the axis in the *coned* blade frame; the fixed
        precone is a rotation of that frame and lives in the projector's ``span`` / ``n0`` (``bem.cone_structure``), not in the angle.
        The angle REPLACES the reference ``a_k`` of :class:`ForceProjector` (the reference prebend slope is already inside the
        deformed one, because the fed prebend is reference + displacement): nothing is added on top, nothing is counted twice.  With no
        displacement it equals ``a_k`` (same function, same arrays).

        **Flap plane only.**  ``presweep`` never enters CCBlade's cone (``y_az`` is not in ``defineCurvature``'s angle), so the
        edge-plane slope of the deformed axis is not used; ``Tp`` stays on the rotor tangential.  (T52 H4d turned the in-plane force
        by the edge slope as well and moved the applied Fy 1.3 % away from OpenFAST; the flap-plane rotation alone, H4e, matched
        all three applied components within 0.63 %.)
        """
        if not follower_load_direction_enabled(self._bem_cfg):
            return None
        return ccblade_prebend_cone(
            deformed_aero.r,
            deformed_aero.prebend,
            deformed_aero.hub_radius,
            deformed_aero.tip_radius,
        )

    def _resolve_twist_sense(self) -> float:
        r"""``-1`` when a positive section rotation about :math:`+\hat{e}_s` is nose-up.

        The sense is a property of the **section frame** - where the leading edge is
        relative to the downwind axis - and not of the aerodynamic load senses.  It used
        to be read from ``normal . (span x tangential)``, which conflates the two:
        ``tangential_direction`` configures the sense of the tangential force
        :math:`T_p` (``F = N_p \hat{n} + T_p \hat{c}``), and every production case YAML
        used to set it to ``-x``.  That was the reversed sense (``z x (-x) = -y`` opposes
        ``Omega = +y``; :math:`T_p` must point toward the leading edge, see
        ``ForceProjector._resolve_tangential_sense``) and it made
        ``span x tangential = -normal``, so the old expression returned ``-1`` in
        production while the static fixtures - which never pass ``tangential_direction`` -
        returned ``+1``.  A rigid +2 deg rotation measured ``+10.63%`` of
        thrust on the production frame against ``-13.05%`` on the fixtures' frame, and
        the inverted feedback is what ran the coupled rotor away at ``t ~ 1.9 s``
        (``odd/tasks/coupled-divergence.md``).

        :class:`~aeroelast.solvers.bem.force_projection.ForceProjector` already measures
        the missing piece: ``_section_ends`` identifies the leading edge on each strip's
        station ring and ``_strip_moment_axis_sign`` records whether the strip's chord
        axis runs leading-to-trailing (``+1``) or trailing-to-leading (``-1``), arbitrated
        against the deck's own WindIO aerofoils.  The leading-edge direction is therefore
        ``-_strip_moment_axis_sign * _strip_chord_dirs``, and a positive rotation about
        ``+span`` is nose-up (``-1``) when that direction has a positive component along
        ``normal x span``, nose-down (``+1``) otherwise.  The strips are weighted by their
        width, as the projector weights its own frame resolution.

        Falls back to the configured frame's expression when there is no measurable
        section outline (no chord axis): a mesh without sections has no leading edge, and
        the caller that holds one must say which way ``T_p`` points.
        """
        chords = self._projector._strip_chord_dirs
        signs = self._projector._strip_moment_axis_sign
        weights = np.array([strip.dr for strip in self._projector._strips], dtype=float)
        n = min(len(chords), len(signs), len(weights))
        leading_edge = np.zeros(3)
        for k in range(n):
            leading_edge += weights[k] * -float(signs[k]) * np.asarray(chords[k], dtype=float)
        if n == 0 or float(np.linalg.norm(leading_edge)) <= 1e-12:
            return (
                -1.0
                if float(np.dot(self._normal_dir, np.cross(self._span_dir, self._tangential_dir)))
                > 0.0
                else 1.0
            )
        sense = float(leading_edge @ np.cross(self._normal_dir, self._span_dir))
        return -1.0 if sense > 0.0 else 1.0

    def _find_strip_rings(self, ring_groups: list[list[np.ndarray]]) -> list[np.ndarray]:
        """Assign every BEM strip the physical mesh ring nearest its centre.

        ``ring_groups`` are the projector's own per-strip physical rings (indices into
        the strip's nodes, :func:`physical_ring_labels`), so the twist is fitted on the
        same ring the wall flow is realised on and no second tolerance exists.  The ring
        is the group holding the strip node nearest the strip centre.
        """
        rings: list[np.ndarray] = []
        for k, idx in enumerate(self._strip_node_indices):
            if len(idx) == 0:
                rings.append(idx)
                continue
            anchor = int(np.argmin(np.abs(self._mesh_span[idx] - self._strip_centres[k])))
            group = next(g for g in ring_groups[k] if anchor in g)
            rings.append(idx[np.sort(group)])
        return rings

    def _init_section_weights(self, mesh: MeshModel) -> None:
        """Fix the weights of the section-rotation fit from the mesh topology (S46, D8).

        The weight of a ring node is its tributary **skin** wall length, :func:`section_contour.ring_tributary_lengths` over
        :func:`skin_wall_edges` of ``mesh``: the shell element connectivity (corner edges) minus the elements of the web sets
        ``allWebEls`` / ``*_SW``.  No node set is involved and the coupling mesh needs only its elements, which the CLI keeps
        (``run_bem_fsi._build_mesh``: the ``coupling_node_set`` subset keeps the fully contained elements).  Equal nodal
        weights step where the ring node count changes and a skin+web fit steps where a web enters (AGENTS.md "section
        rotation (twist)"); skin arc weights do neither.

        **Missing information.**  A mesh without shell element connectivity (a nodes-only mesh, a direct caller) has no wall to
        measure: ``section_weights_mode`` becomes ``SECTION_WEIGHTS_EQUAL_NO_SKIN_EDGES`` and a WARNING says so (here, and at
        DEBUG at the first read of a participant that never ran this method); the twist then equals the pre-S46 estimate, and the mode
        is an attribute every measurement can print.  A ring none of whose nodes ends an in-ring skin edge has fewer than three
        weighted nodes, so :meth:`_section_rotation` returns ``None`` for it and the existing ``twist_none`` diagnostics count
        the strip (it keeps its reference twist, loudly).  Web walls cannot be told from skin ones on a mesh whose web
        elements are in no ``allWebEls`` / ``*_SW`` set.
        """
        edges = skin_wall_edges(mesh)
        self._ring_weight_cache = {}
        if edges.size == 0:
            self._skin_edges = None
            self.section_weights_mode = SECTION_WEIGHTS_EQUAL_NO_SKIN_EDGES
            self._warn_no_skin_edges()
            return
        self._skin_edges = edges
        self.section_weights_mode = SECTION_WEIGHTS_SKIN_ARC
        logger.info("BEM twist weights: %s (%d skin wall edges)", self.section_weights_mode, len(edges))
        for ring in getattr(self, "_strip_ring_indices", []):
            self._ring_weights(np.asarray(ring))

    def _warn_no_skin_edges(self, level: int = logging.WARNING) -> None:
        """Log the named fallback once per participant (``_init_section_weights`` at WARNING; a participant that never ran it
        -- only reachable without ``__init__`` -- logs it at DEBUG on its first read)."""
        if self.__dict__.get("_warned_no_skin_edges"):
            return
        self._warned_no_skin_edges = True
        logger.log(
            level,
            "BEM section rotation: the mesh has no shell element connectivity, so there are no skin wall lengths to weight "
            "the ring fit with; falling back to equal nodal weights (section_weights_mode=%s). The twist depends on the "
            "node count of each ring.",
            SECTION_WEIGHTS_EQUAL_NO_SKIN_EDGES,
        )

    def _ring_weights(self, ring_idx: np.ndarray) -> np.ndarray | None:
        """Skin tributary lengths [m] of the nodes of ``ring_idx`` (cached per ring), ``None`` in the named fallback mode."""
        if self._skin_edges is None:
            self._warn_no_skin_edges(logging.DEBUG)  # a real participant warned (WARNING) in _init_section_weights
            return None
        ring = np.asarray(ring_idx, dtype=np.intp).ravel()
        cache = self.__dict__.setdefault("_ring_weight_cache", {})
        key = ring.tobytes()
        weights = cache.get(key)
        if weights is None:
            weights = ring_tributary_lengths(ring, self._skin_edges, self._ref_coords)
            cache[key] = weights
        return weights

    def _section_kinematics_table(
        self, displacements: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
        """Centroid-line kinematics of the strip read rings, once per displacement field (S42, T65).

        Returns ``(pos, bending, tangent)`` sorted by the span coordinate ``pos`` of the ring centroids
        (:func:`section_contour.span_section_kinematics`: the rigid rotation perpendicular to the local tangent of the
        centroid line, and that tangent).  Only rings of at least three nodes enter -- the same criterion as
        :meth:`_section_rotation` -- so an empty strip or a 2-node "ring" contributes no (NaN) centroid.  ``None`` when
        fewer than two rings remain.
        """
        rings = [np.asarray(r) for r in getattr(self, "_strip_ring_indices", []) if len(r) >= 3]
        if len(rings) < 2:
            return None
        cen = np.array([self._ref_coords[r].mean(axis=0) for r in rings])
        dis = np.array([displacements[r].mean(axis=0) for r in rings])
        theta, tangent = span_section_kinematics(cen, dis, self._span_dir)
        pos = cen @ self._span_dir
        order = np.argsort(pos, kind="stable")
        return pos[order], theta[order], tangent[order]

    def _ring_bending_rotation(
        self,
        ring_idx: np.ndarray,
        table: tuple[np.ndarray, np.ndarray, np.ndarray] | None,
    ) -> tuple[np.ndarray, np.ndarray] | tuple[None, None]:
        """Bending rotation vector [rad] (perpendicular to the local tangent) and unit tangent at ``ring_idx``.

        Linear interpolation of :meth:`_section_kinematics_table` in the span coordinate to the ring's own mean
        (exactly the table entry for a strip read ring); ``(None, None)`` without a table.
        """
        if table is None:
            return None, None
        pos, theta, tangent = table
        here = float((self._ref_coords[ring_idx].mean(axis=0)) @ self._span_dir)
        b = np.array([np.interp(here, pos, theta[:, a]) for a in range(3)])
        t = np.array([np.interp(here, pos, tangent[:, a]) for a in range(3)])
        return b, t / np.linalg.norm(t)

    def _section_rotation(
        self,
        displacements: np.ndarray,
        ring_idx: np.ndarray,
        table: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None,
    ) -> float | None:
        r"""Rotation of one physical ring about the span axis [rad].

        Delegates to :func:`section_contour.ring_section_rotation`, the one estimator (S42): the antisymmetric part
        of the ring's in-plane affine fit, with the section's rigid bending rotation (the slope of the strips'
        centroid line, :meth:`_ring_bending_rotation`) removed first so that a helical or tilted ring does not read
        bending as torsion, and the tangent of that line so that a prebent blade's rigid rotation about the span is
        not read as bending either; same sense as the shell's rotational DOF about the span axis.  The least-squares weights
        are the tributary **skin** wall lengths of the ring nodes (:meth:`_ring_weights`, S46, user D8; L31 had kept
        them equal until L5 decided); ``section_weights_mode`` names the fallback of a mesh without element connectivity.
        The bending/tangent table keeps the plain ring mean as centroid (a rigid field is exact for any point).  Returns
        ``None`` when the ring cannot define a 2-D section (fewer than three nodes, or a rank-deficient design); that
        strip then keeps its reference twist, so no second estimator can silently disagree with this one.  ``table``
        is :meth:`_section_kinematics_table` of the same ``displacements`` (built here when omitted; the caller that
        reads every strip builds it once).
        """
        if len(ring_idx) < 3:
            return None
        if table is None:
            table = self._section_kinematics_table(displacements)
        bending, tangent = self._ring_bending_rotation(ring_idx, table)
        return ring_section_rotation(
            self._ref_coords[ring_idx],
            displacements[ring_idx],
            self._span_dir,
            weights=self._ring_weights(ring_idx),
            bending=bending,
            tangent=tangent,
        )

    def _strip_rotation(
        self,
        displacements: np.ndarray,
        k: int,
        table: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None,
    ) -> float | None:
        """Section rotation [rad] of strip ``k`` under ``bem.twist_estimator``: the box read when the strip has one, else the ring read.

        ``ring``: exactly :meth:`_section_rotation` on the strip's read ring, as before the key.  ``box_skin``: the same
        estimator on the strip's box nodes (:meth:`_init_twist_estimator`); a strip without box nodes, or whose box cannot define a
        section (``None``), reads the ring and the second case is counted in ``last_box_skin_runtime_fallbacks``.  ``flat_cut``: the
        linear functional fixed by :meth:`_init_flat_cut` (the cut of the skin at the strip centre); a strip without a cut reads the
        ring (``flat_cut_fallback_strips``).  The cut is perpendicular to the span, so it takes no bending ``table``.  ``box_cut`` (default): the same
        kind of functional on the walls of the box (:meth:`_init_box_cut`).
        """
        ring = self._strip_ring_indices[k]
        cut = None if self._strip_cut_operators is None else self._strip_cut_operators[k]
        if cut is not None:
            nodes, gains = cut
            return float(np.sum(gains * displacements[nodes]))
        box = None if self._strip_box_indices is None else self._strip_box_indices[k]
        if box is None:
            return self._section_rotation(displacements, ring, table)
        omega = self._section_rotation(displacements, box, table)
        if omega is None:
            self.last_box_skin_runtime_fallbacks += 1
            return self._section_rotation(displacements, ring, table)
        return omega

    def _twist_estimator_report(self) -> tuple[str, str]:
        """``(estimator, reason)`` of what :meth:`_strip_rotation` reads and the BEM is fed NOW (T127).

        Derived at the moment it is asked from what :meth:`_init_twist_estimator` built and the current ``bem.deformed_twist``, because
        callers switch that key on a built participant (``case3_helpers.read_twist``, ``tools/l7a_common.enable_feedback``): with the
        feedback off no estimator acts (``none``); switched on over a participant built without it, nothing was built, so every strip
        reads the ring (``TWIST_ESTIMATOR_REASON_ENABLED_AFTER_CONSTRUCTION``, or the key when the case file asked for ``ring``).
        """
        built = self._twist_estimator_built
        if built is None:
            return TWIST_ESTIMATOR_RING, TWIST_ESTIMATOR_REASON_NOT_INITIALISED
        if not bool(self._bem_cfg.get("deformed_twist", True)):
            return TWIST_ESTIMATOR_NONE, TWIST_ESTIMATOR_REASON_NOT_FED
        if built[0] == TWIST_ESTIMATOR_NONE:
            explicit_ring = self.twist_estimator_key == TWIST_ESTIMATOR_RING
            return TWIST_ESTIMATOR_RING, TWIST_ESTIMATOR_REASON_KEY if explicit_ring else TWIST_ESTIMATOR_REASON_ENABLED_AFTER_CONSTRUCTION
        return built

    @property
    def twist_estimator_effective(self) -> str:
        """The section-rotation estimator really in effect: ``flat_cut``, ``ring``, ``box_skin``, ``box_cut`` or ``none`` (:meth:`_twist_estimator_report`)."""
        return self._twist_estimator_report()[0]

    @property
    def twist_estimator_reason(self) -> str:
        """Why the estimator in effect is the one it is, a ``TWIST_ESTIMATOR_REASON_*`` (:meth:`_twist_estimator_report`)."""
        return self._twist_estimator_report()[1]

    def _init_twist_estimator(self) -> None:
        r"""Fix what every strip reads under ``bem.twist_estimator``: the flat cuts (:meth:`_init_flat_cut`), the box cuts (:meth:`_init_box_cut`), the box nodes (T61, below), nothing for ``ring``.

        Sets what ``twist_estimator_effective`` / ``twist_estimator_reason`` report (``_twist_estimator_built``, T127).  With the key absent the default ``box_cut`` never
        raises: a mesh without a box (no webs, no tip cap) reads ``flat_cut``, named ``TWIST_ESTIMATOR_REASON_NO_BOX`` with one WARNING; ``deformed_twist: false`` builds nothing (``none``), and a coupling mesh without skin elements (a nodes-only mesh, a direct
        caller) reads the ring, named ``TWIST_ESTIMATOR_REASON_NO_SKIN_ELEMENTS`` with one WARNING.  A flat cut
        that finds a section at no strip centre at all is named ``ring`` too (``TWIST_ESTIMATOR_REASON_NO_STRIP_CUT``), and so is a
        ``box_skin`` with no box on any strip (``TWIST_ESTIMATOR_REASON_NO_STRIP_BOX``).

        **Box nodes** are the skin nodes of the strip's read ring whose chord fraction lies between the outer shear-web junctions of
        the ring (both caps and the two junction columns; not the nose, not the trailing-edge panel).  The junctions come from the full
        shell mesh (``viz_mesh``: the coupling mesh keeps only the skin nodes, so its webs are gone): the *full ring* is the ring's skin
        nodes plus the interior nodes of the web rows that end on its junctions (a web row is a connected component of the flat web
        edges, ``|d span| < RING_EDGE_SLOPE * length``; its interior nodes are the nodes of ``viz_mesh`` that are not coupling nodes),
        the chord fraction is :func:`section_contour.ring_chord_fractions` of the full ring, and a junction is a full-ring node of
        in-ring degree three or more over the corner edges of ``viz_mesh``.  The ring has a window iff it has exactly four junctions
        (:func:`section_contour.web_junction_window`).  Everything is evaluated on the reference geometry, once.

        **Window rule.**  A strip ring with no window of its own (a seam where it steps has three or five junctions) takes the window of
        the nearest ring of the blade that has one, by mean span coordinate, within ``BOX_SKIN_WINDOW_BORROW_M``.  **Fallback rule.**  A
        strip with no window, or fewer than three box nodes, reads the ring (:meth:`_strip_rotation`); those strips are
        ``box_skin_fallback_strips`` and a WARNING names them.  The estimator on the box nodes is :meth:`_section_rotation`, so the
        weights are the production skin tributary lengths and the bending / tangent table is the production one.  The web interiors
        are never read (their displacements are not coupled): this is not the T53 ``box`` read.

        ``ValueError`` when the mesh has no shear-web element set (no junction can exist: the key would be a silent no-op).
        """
        self._strip_box_indices = None
        self.box_skin_fallback_strips = ()
        self._strip_cut_operators = None
        self.flat_cut_fallback_strips = ()
        self.box_cut_fallback_strips = ()
        mode = twist_estimator_mode(self._bem_cfg)
        explicit = "twist_estimator" in self._bem_cfg
        self.twist_estimator_key = mode if explicit else None
        built = (mode, TWIST_ESTIMATOR_REASON_KEY if explicit else TWIST_ESTIMATOR_REASON_DEFAULT)
        if not bool(self._bem_cfg.get("deformed_twist", True)):
            # only ``ring`` or the key absent get here (twist_estimator_mode refuses the others): the reference twist is fed
            built = (TWIST_ESTIMATOR_NONE, TWIST_ESTIMATOR_REASON_NOT_FED)
            mode = TWIST_ESTIMATOR_NONE
        elif not explicit and skin_corner_rows(self._mesh).shape[0] == 0:
            mode, built = TWIST_ESTIMATOR_RING, (TWIST_ESTIMATOR_RING, TWIST_ESTIMATOR_REASON_NO_SKIN_ELEMENTS)
        elif mode == TWIST_ESTIMATOR_BOX_CUT:
            try:
                self._init_box_cut()
            except ValueError as exc:
                if explicit:
                    raise
                logger.warning("BEM twist estimator: the default box_cut cannot be used on this mesh, flat_cut is read instead (%s)", exc)
                mode, built = TWIST_ESTIMATOR_FLAT_CUT, (TWIST_ESTIMATOR_FLAT_CUT, TWIST_ESTIMATOR_REASON_NO_BOX)
        if mode == TWIST_ESTIMATOR_FLAT_CUT:
            self._init_flat_cut(skin_corner_rows(self._mesh))
            if len(self.flat_cut_fallback_strips) == len(self._strip_centres):  # every strip fell back (listed by its own WARNING)
                built = (TWIST_ESTIMATOR_RING, TWIST_ESTIMATOR_REASON_NO_STRIP_CUT)
        self._twist_estimator_built = built
        logger.log(
            logging.WARNING if built[1] == TWIST_ESTIMATOR_REASON_NO_SKIN_ELEMENTS else logging.INFO,
            "BEM twist estimator in effect: %s (%s)",
            *built,
        )
        if mode != TWIST_ESTIMATOR_BOX_SKIN:
            return
        full = self._viz_mesh
        web_elements = _web_elements(full)
        if not web_elements:
            raise ValueError(
                "bem.twist_estimator: box_skin needs the shear webs: the mesh has no web element set (allWebEls / *_SW), so no junction "
                "window exists"
            )
        coords = full.coords_array
        index_in_full = full.node_id_to_index
        to_full = np.array([index_in_full[node.id] for node in self._mesh.nodes], dtype=np.intp)
        n_full = len(coords)
        is_coupling = np.zeros(n_full, dtype=bool)
        is_coupling[to_full] = True
        span_full = coords @ self._span_dir
        web_edges = mesh_corner_edges(full, web_elements)
        length = np.linalg.norm(coords[web_edges[:, 0]] - coords[web_edges[:, 1]], axis=1)
        flat = web_edges[np.abs(span_full[web_edges[:, 0]] - span_full[web_edges[:, 1]]) < RING_EDGE_SLOPE * length]
        _, row = connected_components(coo_matrix((np.ones(len(flat)), (flat[:, 0], flat[:, 1])), shape=(n_full, n_full)), directed=False)
        in_row = np.zeros(n_full, dtype=bool)
        in_row[flat.ravel()] = True
        touches_web = np.bincount(web_edges.ravel(), minlength=n_full) > 0
        all_edges = mesh_corner_edges(full)

        def ring_window_and_fractions(ring: np.ndarray) -> tuple[tuple[float, float] | None, np.ndarray, np.ndarray]:
            """Window, chord fractions and global indices of the full ring of the (coupling-indexed) ``ring``."""
            skin = to_full[ring]
            junction = skin[touches_web[skin] & in_row[skin]]
            interior = np.flatnonzero(np.isin(row, row[junction]) & in_row & ~is_coupling)
            members = np.union1d(skin, interior)
            fractions = ring_chord_fractions(coords[members], self._span_dir)
            return web_junction_window(fractions, ring_edge_positions(members, all_edges)), fractions, members

        donors: list[tuple[float, tuple[float, float]]] = []  # (mean span, window) of every ring of the blade that has a window
        for k, groups in enumerate(self._projector._strip_ring_groups):
            for group in groups:
                ring = self._strip_node_indices[k][np.asarray(group, dtype=np.intp)]
                if len(ring) >= 3:
                    window, _, _ = ring_window_and_fractions(ring)
                    if window is not None:
                        donors.append((float(self._mesh_span[ring].mean()), window))
        boxes: list[np.ndarray | None] = []
        for strip_ring in self._strip_ring_indices:
            ring = np.asarray(strip_ring, dtype=np.intp)
            box = None
            if len(ring) >= 3:
                window, fractions, members = ring_window_and_fractions(ring)
                if window is None and donors:
                    z = float(self._mesh_span[ring].mean())
                    z_donor, window_donor = min(donors, key=lambda d: abs(d[0] - z))
                    if abs(z_donor - z) <= BOX_SKIN_WINDOW_BORROW_M:
                        window = window_donor
                if window is not None:
                    keep = ring[box_window_mask(fractions[np.searchsorted(members, to_full[ring])], window)]
                    box = keep if len(keep) >= 3 else None
            boxes.append(box)
        self._strip_box_indices = boxes
        self.box_skin_fallback_strips = tuple(k for k, box in enumerate(boxes) if box is None)
        logger.info("BEM twist estimator box_skin: %d of %d strips read the box", len(boxes) - len(self.box_skin_fallback_strips), len(boxes))
        if self.box_skin_fallback_strips:
            logger.warning(
                "BEM twist estimator box_skin: strips %s have no junction window within %.1f m (or fewer than three box nodes) and read "
                "the ring estimator",
                list(self.box_skin_fallback_strips),
                BOX_SKIN_WINDOW_BORROW_M,
            )
        if len(self.box_skin_fallback_strips) == len(boxes):  # every strip fell back (listed by the WARNING above): the ring is read
            self._twist_estimator_built = (TWIST_ESTIMATOR_RING, TWIST_ESTIMATOR_REASON_NO_STRIP_BOX)
            logger.info("BEM twist estimator in effect: %s (%s)", *self._twist_estimator_built)

    def _init_flat_cut(self, corners: np.ndarray) -> None:
        r"""Fix the flat-cut read of every strip for ``bem.twist_estimator: flat_cut`` (T126), once, on the reference geometry.

        Strip ``k`` reads :func:`section_contour.flat_cut_rotation_operator` of ``corners``, the skin elements of the coupling mesh
        (:func:`skin_corner_rows`: no shear web, no tip cap) on the plane ``X . span = _strip_centres[k]``, the strip centre of the
        projector (the station the loads are applied at and the read ring is sought at).  The read is a linear functional of the nodal
        displacements, so a twist read is one dot product per strip.

        **Height against T125.**  The projector's span datum is the LOWEST coupling node, and the root ring of the gmsh blade is not
        flat along the span, so every strip centre sits 16.4 mm below the height T125 cut at (``ref_r - hub + mean offset``; measured
        on N20 and N30, the same on every strip).  At equal height the two reads agree to 6e-13 deg; the 16.4 mm move the read by at
        most 0.010 deg on T125's field (0.005 deg at 0.8 R, 0.0004 deg at 0.6 R) against a mesh uncertainty of 0.04 deg at 0.8 R
        (``logs/l5_twoway/t126/check_t125_equality.json``; ``odd/tasks/l5-two-way.md`` L274, L276).

        **Fallback rule.**  A strip whose centre no skin element crosses (or only grazes, or whose cut is collinear) has no section there: it reads
        the ring estimator, is listed in ``flat_cut_fallback_strips`` and a WARNING names it.

        ``ValueError`` when the coupling mesh has no skin element (a nodes-only mesh: nothing to cut); only an explicit key gets here with
        such a mesh (:meth:`_init_twist_estimator`).
        """
        if corners.shape[0] == 0:
            raise ValueError(
                "bem.twist_estimator: flat_cut needs the shell connectivity of the coupling mesh: it has no skin element to cut"
            )
        operators = [
            flat_cut_rotation_operator(self._ref_coords, corners, self._span_dir, float(centre)) if np.isfinite(centre) else None
            for centre in self._strip_centres
        ]
        self._strip_cut_operators = operators
        self.flat_cut_fallback_strips = tuple(k for k, op in enumerate(operators) if op is None)
        logger.info(
            "BEM twist estimator flat_cut: %d of %d strips read the flat cut at their centre",
            len(operators) - len(self.flat_cut_fallback_strips),
            len(operators),
        )
        if self.flat_cut_fallback_strips:
            logger.warning(
                "BEM twist estimator flat_cut: no skin element is cut at the centre of strips %s; they read the ring estimator",
                list(self.flat_cut_fallback_strips),
            )

    def _init_box_cut(self) -> None:
        r"""Fix the box read of every strip for ``bem.twist_estimator: box_cut``, once, on the reference geometry.

        Strip ``k`` reads :meth:`box_cut.BoxCut.operator` at ``_strip_centres[k]``, the height ``flat_cut`` uses.  The web junction lines come
        from the full shell mesh (``viz_mesh``; the coupling mesh has lost its webs), the chordwise direction is ``normal x span``.  A strip
        whose centre the skin does not reach (strip 0 of the gmsh blades: the plane only touches the root ring) reads the ring, is
        listed in ``box_cut_fallback_strips`` and a WARNING names it.

        ``ValueError`` where the key could not act: no shear-web element set, no section with two webs, no tip cap (``TipCapEls``: without it no
        section holds its shape beyond the webs), or no strip with a box.
        """
        if not _web_elements(self._viz_mesh):
            raise ValueError(
                "bem.twist_estimator: box_cut needs the shear webs: the mesh has no web element set (allWebEls / *_SW), so there is no box"
            )
        cap = self._viz_mesh.element_sets.get("TipCapEls")
        index = self._mesh.node_id_to_index
        closed = [] if cap is None else [index[i] for element in cap.elements for i in element.node_ids if i in index]
        if not closed:
            raise ValueError("bem.twist_estimator: box_cut needs the tip cap (element set TipCapEls): beyond the webs only a closed tip holds its shape")
        box = BoxCut(
            self._ref_coords,
            skin_corner_rows(self._mesh),
            web_junction_edges(self._mesh, self._viz_mesh),
            self._span_dir,
            np.cross(self._normal_dir, self._span_dir),
            float(self._mesh_span[closed].min()),
        )
        operators = [box.operator(float(centre)) if np.isfinite(centre) else None for centre in self._strip_centres]
        self._strip_cut_operators = operators
        self.box_cut_fallback_strips = tuple(k for k, op in enumerate(operators) if op is None)
        n_read = len(operators) - len(self.box_cut_fallback_strips)
        if n_read == 0:
            raise ValueError("bem.twist_estimator: box_cut found no box at any strip centre")
        logger.info(
            "BEM twist estimator box_cut: %d of %d strips read the box (cut up to %.2f m, interpolated from there to the tip section at %.2f m)",
            n_read,
            len(operators),
            box.box_end,
            box.tip_height,
        )
        if self.box_cut_fallback_strips:
            logger.warning(
                "BEM twist estimator box_cut: no box is cut at the centre of strips %s; they read the ring estimator",
                list(self.box_cut_fallback_strips),
            )

    # -----------------------------------------------------------------------
    # BEM and projector reconstruction on deformed geometry
    # -----------------------------------------------------------------------

    def _rebuild_bem_solver(
        self,
        r_def: np.ndarray,
        twist_def: np.ndarray,
        prebend: np.ndarray | None = None,
        presweep: np.ndarray | None = None,
    ) -> tuple[BEMSolver, BladeAero]:
        r"""Construct a new ``BEMSolver`` with deformed strip radii and twist.

        Creates a new set of ``AeroStation`` objects with:

        * :math:`r_k \leftarrow r_k^{\mathrm{def}}`
        * :math:`\theta_k \leftarrow \theta_k^{\mathrm{def}}`
        * ``prebend`` (windIO ``reference_axis.x``, metres, negative upwind) <- ``prebend`` when given (the deformed
          out-of-plane axis, :meth:`_compute_deformed_prebend`), otherwise unchanged from reference;
        * ``sweep`` (metres, ``+y`` toward the trailing edge) <- ``presweep`` when given (the deformed in-plane axis,
          :meth:`_compute_deformed_presweep`), otherwise unchanged from reference.  The solver hands it to CCBlade
          only with ``bem.deformed_presweep`` on (``use_presweep`` in ``_bem_solver_kwargs``);
        * ``chord``, ``pitch_axis``, ``airfoil`` — unchanged from reference.

        A new ``BladeAero`` is assembled from these stations and passed to
        ``BEMSolver``, which internally rebuilds the ``CCBlade`` rotor object
        with the updated geometry.

        Parameters
        ----------
        r_def : ndarray, shape (n_strips,)
            Deformed radial positions [m].
        twist_def : ndarray, shape (n_strips,)
            Deformed aerodynamic twist [rad].
        prebend : ndarray, shape (n_strips,), optional
            Per-strip prebend [m] handed to CCBlade as ``precurve = +prebend`` (engine; CCBlade's frame, ``x`` downwind).  ``None``
            (default) keeps each station's reference prebend, the behaviour before ``deformed_precurve``.
        presweep : ndarray, shape (n_strips,), optional
            Per-strip sweep [m] (CCBlade's ``presweep``, ``+y`` toward the trailing edge).  ``None`` (default) keeps each
            station's reference sweep, the behaviour before ``deformed_presweep``.

        Returns
        -------
        solver : BEMSolver
            Fresh solver instance on the deformed geometry.
        deformed_aero : BladeAero
            The deformed blade definition, for callers that need the deformed
            station radii.  The force projection itself deliberately stays on the
            reference geometry (see ``_compute_forces``).
        """
        ba = self._blade_aero

        # The root station may land a few micrometres inside the hub (the second-order
        # span shortening exceeds its first-order stretch).  CCBlade's hub-loss factor
        # exp(-B/2 (r - Rhub) / (Rhub sin phi)) then turns positive-exponent, the residual
        # is NaN at the lower phi bracket and the strip's load is silently zeroed
        # ("NaNs at 0/50").  A station never sits inside the hub, so it is held at Rhub,
        # which is where the rigid path puts the root and carries a finite load.
        new_stations = [
            AeroStation(
                span_fraction=st.span_fraction,
                r=max(float(r_def[k]), float(ba.hub_radius)),
                chord=st.chord,
                twist=float(twist_def[k]),
                pitch_axis=st.pitch_axis,
                airfoil=st.airfoil,
                # The reference axis curvature is part of the reference geometry: dropping it
                # ran every coupled step on a straight blade (L5 T18: thrust -1.1 %, torque -1.9 %).
                prebend=st.prebend if prebend is None else float(prebend[k]),
                sweep=st.sweep if presweep is None else float(presweep[k]),
            )
            for k, st in enumerate(ba.stations)
        ]

        # Move Rtip with the tip station, so the tip gap Rtip - r_tip keeps its
        # undeformed value.  AeroDyn fixes its tip-loss constant at initialisation
        # from the undeformed geometry (BEMT.f90, B (zTip - zLocal) / (2 zLocal)),
        # so a deflected blade keeps its undeformed tip distance there.  A fixed
        # Rtip would instead widen (tip moving inward) or close (outward) the gap
        # of the tip strip, where the Prandtl factor is most sensitive to it.  The
        # deck's tip station sits at Rtip (gap 0, so F = 0 there on the rigid path
        # too); the max() only keeps every station at or inside Rtip, because a
        # station past it gives Prandtl factortip < 0 -> exp(+) > 1 -> acos(NaN).
        # It takes no buffer: a buffer would open a tip gap the rigid path does not have.
        # The reference is ``tip_radius``, the rigid path's own Rtip, so a zero displacement
        # rebuilds the rigid tip (T34-F4: ``rotor_radius`` can be a projection inside the tip).
        tip = int(np.argmax(self._ref_r))
        rotor_radius = max(
            ba.tip_radius + float(r_def[tip] - self._ref_r[tip]),
            float(np.max(r_def)),
        )

        deformed_aero = BladeAero(
            airfoils=ba.airfoils,
            stations=new_stations,
            blade_length=ba.blade_length,
            hub_radius=ba.hub_radius,
            rotor_radius=rotor_radius,
            n_blades=ba.n_blades,
        )

        return BEMSolver(deformed_aero, **self._bem_solver_kwargs), deformed_aero

    def _integration_lengths(self, aero: BladeAero) -> np.ndarray:
        """The length CCBlade integrates each strip's loads over, on the arrays the BEM built on ``aero`` holds (T64).

        ``ccblade_strip_lengths`` of ``aero.r``, its prebend (CCBlade's ``precurve``), its sweep when the BEM was handed one
        (``use_presweep`` of ``_bem_solver_kwargs``: the engine passes ``presweep`` to CCBlade only then), ``Rhub`` and ``Rtip``: the
        arrays ``ccblade_prebend_cone`` is evaluated on in :meth:`_compute_deformed_load_cone`, plus the edge coordinate, which is
        part of the path ``ds`` but not of the cone angle.
        """
        sweep = aero.sweep if bool(self._bem_solver_kwargs.get("use_presweep", False)) else None
        return ccblade_strip_lengths(aero.r, aero.prebend, sweep, aero.hub_radius, aero.tip_radius)

    def _compute_forces(
        self,
        displacements: np.ndarray,
        velocities: np.ndarray | None = None,
    ) -> tuple[np.ndarray, BEMResult]:
        r"""Evaluate BEM on the (possibly deformed) blade and project forces.

        ``velocities`` (rotating-frame nodal structural velocity, ``(n_nodes, 3)``) is used only with
        ``bem.structural_velocity: true``: the strip velocity of :meth:`_strip_structural_velocity` is handed
        to ``BEMSolver.compute`` as ``structural_velocity``.  Otherwise the BEM is called without the argument.

        **Pipeline:**

        1. If :math:`\max_i \|\mathbf{u}_i\| < 10^{-12}` (effectively zero
           displacement), skip geometry reconstruction and evaluate on the
           reference configuration.  This avoids unnecessary SVD and CCBlade
           rebuilds at the start of the simulation or on converged windows.

        2. Otherwise:

           a. ``_compute_deformed_geometry`` → :math:`(r^{\mathrm{def}},
              \theta^{\mathrm{def}})`.
           b. ``_rebuild_bem_solver`` → new ``BEMSolver`` with deformed
              geometry.
           c. ``BEMSolver.compute`` → distributed loads :math:`N_p, T_p`.
           d. ``ForceProjector.project`` → nodal force array, on the
              **reference** projector (see the note in the body).

        Parameters
        ----------
        displacements : ndarray, shape (n_nodes, 3)
            Nodal displacements from the structural solver.

        Returns
        -------
        forces : ndarray, shape (n_nodes, 3)
            Aerodynamic nodal forces for the current deformed BEM state, laid out
            with the reference projection geometry.
        bem_result : BEMResult
            Full BEM output (Np, Tp, alpha, Cl, Cd, integrated loads).
        """
        v_inf = require_wind_speed(self._bem_cfg.get("wind_speed"))
        # _current_omega is in rad/s (received from Solid via preCICE or YAML).
        # CCBlade expects RPM.
        import math as _math  # noqa: PLC0415

        omega = self._current_omega * 60.0 / (2.0 * _math.pi)
        pitch = float(self._bem_cfg.get("pitch", 0.0))
        # Azimuth from the structure's rotor angle (end of window), not integrated here.
        azimuth = self._azimuth_deg()
        bem_kwargs: dict = {}
        if velocities is not None and self._structural_velocity_enabled():
            bem_kwargs["structural_velocity"] = self._strip_structural_velocity(velocities)

        disp_max = float(np.max(np.linalg.norm(displacements, axis=1)))
        # T107 (bem.deformed_moment_axis): the keyword only with the key on, so every key-off call is the call of before the key existed
        axis_kwargs: dict = {"moment_axis_follows_load": True} if follower_moment_axis_enabled(self._bem_cfg) else {}

        if disp_max < 1e-12:
            # Zero displacement — use pre-built reference solver and projector
            bem_result = self._bem_solver.compute(v_inf, omega, pitch, azimuth=azimuth, **bem_kwargs)
            self._applied_lengths = self._integration_lengths(self._blade_aero)
            self._applied_load_cone = None
            forces = self._projector.project(bem_result, strip_lengths=self._applied_lengths, **axis_kwargs)
            return forces, bem_result

        # -- Deformed geometry pipeline ------------------------------------
        # The BEM geometry follows the deformation; the *projection* geometry does
        # not.  Np/Tp are evaluated on the deformed annulus and twist, but the strip
        # grid, the aerodynamic-centre arm and the pitching-moment axis stay on the
        # reference mesh.  They are properties of the blade's reference geometry,
        # and re-deriving them from the deformed surface on every sub-iteration adds
        # a deformation-dependent gain to the interface that the implicit coupling
        # cannot absorb: with the rebuild HEAD converges 39 of 500 windows, and
        # keeping the reference projector converges 500 of 500.  Pinning its
        # geometry outputs one at a time does not restore contraction - no single
        # output is the lever, their sum is (odd/tasks/coupled-divergence.md, #19).
        r_def, twist_def = self._compute_deformed_geometry(displacements)
        prebend_def = self._compute_deformed_prebend(displacements)  # None unless bem.deformed_precurve
        presweep_def = self._compute_deformed_presweep(displacements)  # None when bem.deformed_presweep is false
        rebuild_kwargs: dict = {}
        if prebend_def is not None:
            rebuild_kwargs["prebend"] = prebend_def
        if presweep_def is not None:
            rebuild_kwargs["presweep"] = presweep_def
        bem_solver, deformed_aero = self._rebuild_bem_solver(r_def, twist_def, **rebuild_kwargs)
        # T58 (bem.deformed_load_direction): the load direction, and only it, follows the deformed axis the BEM was just given.  The
        # projector is NOT rebuilt (the comment above): ``project`` receives the per-strip angle and nothing else changes.  Key off: the
        # one-argument call of before the key existed.
        load_cone = self._compute_deformed_load_cone(deformed_aero)

        # _strip_node_indices is intentionally kept as the *reference* assignment and
        # is NOT updated from the deformed geometry.  Updating it would move the
        # strip's centre ring between iterations, so the same physical section would
        # be measured against a different node set from one implicit iteration to the
        # next.  The force application now follows the same rule, which is why it
        # uses the reference projector as well.

        bem_result = bem_solver.compute(v_inf, omega, pitch, azimuth=azimuth, **bem_kwargs)
        lengths = self._integration_lengths(deformed_aero)
        self._applied_lengths = lengths
        self._applied_load_cone = load_cone
        if load_cone is None:
            forces = self._projector.project(bem_result, strip_lengths=lengths, **axis_kwargs)
        else:
            forces = self._projector.project(bem_result, prebend_cone=load_cone, strip_lengths=lengths, **axis_kwargs)
        return forces, bem_result

    # -----------------------------------------------------------------------
    # Diagnostics
    # -----------------------------------------------------------------------

    def _write_timestep_output(
        self,
        forces: np.ndarray,
        displacements: np.ndarray,
        bem_result: BEMResult,
        step: int,
        time: float,
    ) -> None:
        """Write all output for one converged time window.

        Structure mirrors the solid solver::

            {output_folder}/
              results.pvd               ← PVD time collection for fields.vtu   (write_vtu only)
              bem_report.csv            ← one row per window (global loads)
              {time}/
                fields.vtu              ← surface mesh: Force + Displacement   (write_vtu only)
                bem_sections.vtu        ← strip centroids: BEM spanwise data   (write_vtu only)
                bem_sectional.csv       ← sectional loads table

        ``dr`` (csv ``dr[m]``, vtu ``dr_m``) is the reference radial width of the strip band.  The length the loads were integrated over in
        this window (CCBlade's path weight, T64) is ``L_applied`` (csv ``L_applied[m]``, the LAST column; vtu ``L_applied_m``), and
        ``Force_section`` is built from it, so its magnitude is the strip resultant the projector applied.

        ``output.write_vtu: false`` skips the three VTU/PVD products; both CSVs are always written.
        """
        time_str = f"{time:.6g}"
        ts_dir = self._output_folder / time_str
        ts_dir.mkdir(parents=True, exist_ok=True)

        if self._write_vtu:
            self._write_fields_vtu(forces, displacements, ts_dir, time_str, time)
            self._write_sections_vtu(bem_result, ts_dir)
        self._write_sectional_csv(bem_result, ts_dir)
        self._append_global_csv(bem_result, forces, displacements, step, time, time_str)

    def _write_fields_vtu(
        self,
        forces: np.ndarray,
        displacements: np.ndarray,
        ts_dir: "Path",
        time_str: str,
        time: float,
    ) -> None:
        """Write surface VTU with Force and Displacement nodal fields."""
        try:
            import meshio
        except ImportError:
            return

        viz = self._viz_mesh
        coords = viz.coords_array  # (N_viz, 3)

        # Build node-id → index map for the viz mesh
        node_id_to_viz_idx = {node.id: i for i, node in enumerate(viz.nodes)}

        # Map coupling-mesh forces/displacements onto the viz mesh
        # (coupling nodes are a subset of viz nodes — same Node objects)
        n_viz = len(viz.nodes)
        forces_viz = np.zeros((n_viz, 3))
        disp_viz = np.zeros((n_viz, 3))
        for i, node in enumerate(self._working_mesh.nodes):
            j = node_id_to_viz_idx.get(node.id)
            if j is not None:
                forces_viz[j] = forces[i]
                disp_viz[j] = displacements[i]

        # Build cell connectivity grouped by type
        cell_blocks: dict[str, list] = {}
        for elem in viz.elements:
            conn = [node_id_to_viz_idx[n.id] for n in elem.nodes]
            n_nds = len(conn)
            if n_nds == 3:
                ctype = "triangle"
            elif n_nds == 4:
                ctype = "quad"
            elif n_nds == 6:
                ctype = "triangle6"
            elif n_nds == 8:
                ctype = "quad8"
            else:
                continue
            cell_blocks.setdefault(ctype, []).append(conn)

        meshio_cells = [(k, np.array(v)) for k, v in cell_blocks.items()]
        if not meshio_cells:
            # Fallback to point cloud if no elements
            meshio_cells = [("vertex", np.arange(n_viz).reshape(-1, 1))]

        m = meshio.Mesh(
            points=coords,
            cells=meshio_cells,  # pyright: ignore[reportArgumentType]
            point_data={"Force": forces_viz, "Displacement": disp_viz},
        )
        vtu_path = ts_dir / "fields.vtu"
        m.write(str(vtu_path))

        # Update PVD with relative path
        rel_path = f"{ts_dir.name}/fields.vtu"
        self._update_pvd(self._output_folder, "results.pvd", rel_path, time)

    def _write_sections_vtu(self, bem_result: BEMResult, ts_dir: "Path") -> None:
        """Write strip centroids VTU with spanwise BEM aerodynamic data."""
        try:
            import meshio
        except ImportError:
            return

        strips = self._projector._strips
        n_strips = len(strips)

        centroids = np.array([s.centroid for s in strips])
        dr = np.array([s.dr for s in strips])

        # Integrated force vectors at each strip centroid: ``Np`` / ``Tp`` times the length the projector integrated over in this window (T64),
        # not the radial width ``dr`` (a bare participant that never computed a window has no applied length: the radial width stands in).
        length = dr if self._applied_lengths is None else np.asarray(self._applied_lengths, dtype=float)
        F_section = np.zeros((n_strips, 3))
        for k in range(n_strips):
            F_n = float(bem_result.Np[k]) * length[k]
            F_t = float(bem_result.Tp[k]) * length[k]
            F_section[k] = F_n * self._normal_dir + F_t * self._tangential_dir

        point_data: dict[str, np.ndarray] = {
            "r_m": bem_result.r.astype(float),
            "Np_N_m": bem_result.Np.astype(float),
            "Tp_N_m": bem_result.Tp.astype(float),
            "alpha_deg": bem_result.alpha.astype(float),
            "cl": bem_result.cl.astype(float),
            "cd": bem_result.cd.astype(float),
            "a": bem_result.a.astype(float),
            "ap": bem_result.ap.astype(float),
            "dr_m": dr.astype(float),
            "Force_section": F_section,
        }
        # Optional fields — present when CCBlade version supports them
        if bem_result.cn is not None:
            point_data["cn"] = bem_result.cn.astype(float)
        if bem_result.ct is not None:
            point_data["ct"] = bem_result.ct.astype(float)
        if bem_result.W is not None:
            point_data["W_m_s"] = bem_result.W.astype(float)
        if bem_result.Re is not None:
            point_data["Re"] = bem_result.Re.astype(float)
        if bem_result.cm is not None:
            point_data["cm"] = bem_result.cm.astype(float)
        if bem_result.Mp is not None:
            point_data["Mp_Nm_m"] = bem_result.Mp.astype(float)
        if bem_result.chord is not None:
            point_data["chord_m"] = bem_result.chord.astype(float)
        if bem_result.twist_deg is not None:
            point_data["twist_deg"] = bem_result.twist_deg.astype(float)
        if self._applied_lengths is not None:
            point_data["L_applied_m"] = length.astype(float)

        cells = [("vertex", np.arange(n_strips).reshape(-1, 1))]
        # meshio's stubs want ArrayLike and ndarray is one, but they are invariant, so
        # pyright reports the arguments.  The suppression has to sit on the reported
        # lines; on the closing paren it does nothing (measured at HEAD).
        m = meshio.Mesh(
            points=centroids,
            cells=cells,  # pyright: ignore[reportArgumentType]
            point_data=point_data,  # pyright: ignore[reportArgumentType]
        )
        m.write(str(ts_dir / "bem_sections.vtu"))

    def _write_sectional_csv(self, bem_result: BEMResult, ts_dir: "Path") -> None:
        """Write sectional loads CSV for this timestep."""
        strips = self._projector._strips
        dr = np.array([s.dr for s in strips])

        names = [
            "r[m]",
            "dr[m]",
            "chord[m]",
            "twist[deg]",
            "Np[N/m]",
            "Tp[N/m]",
            "alpha[deg]",
            "cl",
            "cd",
        ]
        cols = [
            bem_result.r,
            dr,
            bem_result.chord if bem_result.chord is not None else np.zeros_like(bem_result.r),
            bem_result.twist_deg
            if bem_result.twist_deg is not None
            else np.zeros_like(bem_result.r),
            bem_result.Np,
            bem_result.Tp,
            bem_result.alpha,
            bem_result.cl,
            bem_result.cd,
        ]
        for attr, col_name in [
            ("cn", "cn"),
            ("ct", "ct"),
            ("a", "a"),
            ("ap", "ap"),
            ("W", "W[m/s]"),
            ("Re", "Re"),
            ("cm", "cm"),
            ("Mp", "Mp[N.m/m]"),
        ]:
            val = getattr(bem_result, attr, None)
            if val is not None:
                names.append(col_name)
                cols.append(val)
        if self._applied_lengths is not None:
            # last column, so that positional readers of the columns above keep working (T64)
            names.append("L_applied[m]")
            cols.append(np.asarray(self._applied_lengths, dtype=float))
        if follower_moment_axis_enabled(self._bem_cfg):
            # T107 provenance, after L_applied so that every earlier column keeps its position: the angle the load normal rode and the angle the
            # pitching-moment axis was turned by in this window (one angle: the axis is the tangent of the axis the normal is perpendicular to)
            cone = self._projector._strip_prebend_cone if self._applied_load_cone is None else self._applied_load_cone
            deg = np.degrees(np.asarray(cone, dtype=float))
            names += ["load_cone[deg]", "moment_axis_cone[deg]"]
            cols += [deg, deg]
        data = np.column_stack(cols)
        np.savetxt(
            ts_dir / "bem_sectional.csv",
            data,
            delimiter=",",
            header=",".join(names),
            comments="",
        )

    def _append_global_csv(
        self,
        bem_result: BEMResult,
        forces: np.ndarray,
        displacements: np.ndarray,
        step: int,
        time: float,
        time_str: str = "",
    ) -> None:
        """Append one row to the accumulated global loads CSV (like structural_report.csv)."""
        csv_path = self._output_folder / "bem_report.csv"
        write_header = not csv_path.exists()

        disp_mag = np.linalg.norm(displacements, axis=1)
        force_mag = np.linalg.norm(forces, axis=1)

        # Tip columns are ROTATING-frame (blade frame) displacements: with
        # the read data are always un-rotated first (T7a), so they no longer
        # match the raw preCICE (inertial) vectors.
        tip_vec = displacements[self._tip_node_idx] if len(displacements) else np.zeros(3)
        tip_disp_x, tip_disp_y, tip_disp_z = float(tip_vec[0]), float(tip_vec[1]), float(tip_vec[2])
        tip_disp_mag = float(np.linalg.norm(tip_vec))

        max_disp = float(np.max(disp_mag)) if len(disp_mag) else 0.0
        max_force = float(np.max(force_mag)) if len(force_mag) else 0.0

        CP = bem_result.CP if bem_result.CP is not None else float("nan")
        CT = bem_result.CT if bem_result.CT is not None else float("nan")
        CQ = bem_result.CQ if bem_result.CQ is not None else float("nan")
        Mb = bem_result.Mb if bem_result.Mb is not None else float("nan")

        with open(csv_path, "a") as f:
            if write_header:
                f.write(
                    "Time [s],Step,"
                    "Thrust [N],Torque [N.m],Power [W],"
                    "CT,CQ,CP,"
                    "Mb [N.m],"
                    "Max Disp [m],"
                    "Tip Disp X [m],Tip Disp Y [m],Tip Disp Z [m],Tip Disp Mag [m],"
                    "Max Nodal Force [N]\n"
                )
            f.write(
                f"{time:.6f},{step},"
                f"{bem_result.thrust:.6e},{bem_result.torque:.6e},{bem_result.power:.6e},"
                f"{CT:.6f},{CQ:.6f},{CP:.6f},"
                f"{Mb:.6e},"
                f"{max_disp:.6e},"
                f"{tip_disp_x:.6e},{tip_disp_y:.6e},{tip_disp_z:.6e},{tip_disp_mag:.6e},"
                f"{max_force:.6e}\n"
            )

    def _update_pvd(self, folder: "Path", pvd_name: str, filename: str, time: float) -> None:
        """Append a timestep entry to the PVD collection file."""
        pvd_path = folder / pvd_name

        header = (
            '<?xml version="1.0"?>\n'
            '<VTKFile type="Collection" version="0.1" byte_order="LittleEndian"'
            ' compressor="vtkZLibDataCompressor">\n'
            "  <Collection>\n"
        )
        footer = "  </Collection>\n</VTKFile>"
        entry = f'    <DataSet timestep="{time}" group="" part="0" file="{filename}"/>\n'

        if not pvd_path.exists():
            with open(pvd_path, "w") as f:
                f.write(header + entry + footer)
        else:
            with open(pvd_path, "r") as f:
                lines = f.readlines()
            valid_lines = [
                line for line in lines if "</Collection>" not in line and "</VTKFile>" not in line
            ]
            with open(pvd_path, "w") as f:
                f.writelines(valid_lines)
                f.write(entry)
                f.write(footer)

    def _log_window(
        self,
        bem_result: BEMResult,
        displacements: np.ndarray,
        current_time: float,
        iterations: int,
    ) -> None:
        """Log a diagnostic summary for this time window."""
        if len(displacements) == 0:
            tip_vec = np.zeros(3)
            max_disp = 0.0
        else:
            disp_mag = np.linalg.norm(displacements, axis=1)
            tip_vec = displacements[self._tip_node_idx]
            max_disp = float(np.max(disp_mag))
        tip_x, tip_y, tip_z = float(tip_vec[0]), float(tip_vec[1]), float(tip_vec[2])
        tip_mag = float(np.linalg.norm(tip_vec))
        logger.info(
            "[BEM-FSI] t=%.4f s | window=%d | iters=%d | T=%.2f kN "
            "| Q=%.2f kNm | P=%.2f kW "
            "| tip=(%.4f, %.4f, %.4f) mag=%.4f m | max_disp=%.4f m",
            current_time,
            self._window_count,
            iterations,
            bem_result.thrust * 1e-3,
            bem_result.torque * 1e-3,
            bem_result.power * 1e-3,
            tip_x,
            tip_y,
            tip_z,
            tip_mag,
            max_disp,
        )


# ---------------------------------------------------------------------------
# Factory helper used by the CLI
# ---------------------------------------------------------------------------


def build_from_config(
    mesh: MeshModel,
    cfg: dict,
    config_file: str | Path = "precice-config.xml",
    viz_mesh: MeshModel | None = None,
    element_properties: dict | None = None,
) -> "BEMFSIParticipant":
    """Construct a :class:`BEMFSIParticipant` from a YAML config dict.

    The dict is expected to match the schema documented in
    ``docs/records/cli-reference.md`` for ``aeroelast-bem-fsi``.

    Parameters
    ----------
    mesh : MeshModel
        Pre-built blade surface mesh (caller's responsibility).
    cfg : dict
        Parsed YAML content.
    config_file : str or Path
        Override for the preCICE XML path (takes precedence over
        ``cfg["config_file"]`` when explicitly provided).
    viz_mesh : MeshModel or None
        Full mesh kept for surface VTU output (optional).
    element_properties : dict or None
        The deck's section-property map for the coupling mesh, forwarded to the
        participant's ``ForceProjector``; ``None`` keeps the minimum-norm
        ``_distribute`` fallback.
    """
    bem_cfg = cfg.get("bem", {})
    output_cfg = cfg.get("output", {})
    # T139: every block but ``bem`` (the constructor names that one, so a participant built without
    # this factory says it too).
    other_blocks = [block for block in case_keys.READ_KEYS if block != "bem"]
    unread_outside_bem = case_keys.warn_unread_case_keys(cfg, logger, blocks=other_blocks)

    blade_file = cfg.get("blade_file")
    if blade_file is None:
        raise ValueError("'blade_file' is required in the BEM-FSI configuration.")
    require_wind_speed(bem_cfg.get("wind_speed"))

    # omega can be a scalar (constant) or a dict with initial + preCICE config:
    #   omega: 0.7917                        # constant
    #   omega:
    #     initial: 0.7917                    # used until first preCICE window
    #     mesh:   "GlobalFluidMesh"
    #     data:   "AngularVelocity"
    #     vertex: [0.0, 0.0, 0.0]
    omega_cfg = bem_cfg.get("omega", 0.0)
    if isinstance(omega_cfg, dict):
        omega_initial = float(omega_cfg.get("initial", 0.0))
        omega_mesh: str | None = omega_cfg.get("mesh")
        omega_data: str = omega_cfg.get("data", "AngularVelocity")
        omega_vertex: list[float] = omega_cfg.get("vertex", [0.0, 0.0, 0.0])
        theta_data: str = omega_cfg.get("theta_data", "Theta")
        # Normalise bem_cfg so the constructor can read omega as a float
        bem_cfg = {**bem_cfg, "omega": omega_initial}
    else:
        omega_initial = float(omega_cfg)
        omega_mesh = None
        omega_data = "AngularVelocity"
        omega_vertex = [0.0, 0.0, 0.0]
        theta_data = "Theta"
    _check_theta_source(omega_mesh, omega_initial)

    blade_aero = load_blade_aero(
        blade_file,
        default_re=float(bem_cfg.get("default_re", 1e7)),
        neuralfoil_model=bem_cfg.get("neuralfoil_model", "large"),
        hub_radius=bem_cfg.get("hub_radius"),
        n_blades=bem_cfg.get("n_blades"),
        viterna_ar=float(bem_cfg.get("viterna_ar", 17.0)),
        viterna_confidence_threshold=float(bem_cfg.get("viterna_confidence_threshold", 0.5)),
    )

    write_vtu = output_cfg.get("write_vtu", True)
    if not isinstance(write_vtu, bool):
        raise ValueError(f"output.write_vtu must be a boolean (true|false), got {write_vtu!r}")

    built = BEMFSIParticipant(
        mesh=mesh,
        blade_aero=blade_aero,
        bem_config=bem_cfg,
        participant=cfg.get("participant", "Fluid"),
        config_file=cfg.get("config_file", str(config_file)),
        coupling_mesh=cfg.get("coupling_mesh", "Fluid-Mesh"),
        displacement_data=cfg.get("displacement_data", "Displacement"),
        velocity_data=cfg.get("velocity_data", "Velocity"),
        force_data=cfg.get("force_data", "Force"),
        output_folder=output_cfg.get("folder", "bem_fsi_results"),
        log_interval=int(output_cfg.get("log_interval", 10)),
        viz_mesh=viz_mesh,
        omega_mesh=omega_mesh,
        omega_data=omega_data,
        omega_vertex=omega_vertex,
        element_properties=element_properties,
        theta_data=theta_data,
        write_vtu=write_vtu,
    )
    # the constructor found the ``bem`` block's; one record per run, bem_unread_case_keys.json
    built._unread_case_keys = {**unread_outside_bem, **built._unread_case_keys}
    return built
