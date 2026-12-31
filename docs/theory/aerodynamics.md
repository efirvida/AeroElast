# Aerodynamics

The aerodynamic model has to answer the same question at every coupling iteration: *given the blade as it is deformed
now, moving as it moves now, what is the load on each node of its skin?* A blade element momentum (BEM) model answers it at a
small fraction of the cost of a flow solver. This chapter describes the BEM, what it is told about the deformed
blade, and how its loads reach the shell mesh. It ends with what the model does not contain.

| Part | Code |
|---|---|
| BEM solution | [`engine.py`](../../src/aeroelast/solvers/bem/engine.py), a wrapper of [CCBlade](https://github.com/WISDEM/CCBlade) |
| Feedback from the structure | [`fsi_participant.py`](../../src/aeroelast/solvers/bem/fsi_participant.py) |
| Section rotation | [`section_contour.py`](../../src/aeroelast/solvers/bem/section_contour.py) |
| Loads to nodes | [`force_projection.py`](../../src/aeroelast/solvers/bem/force_projection.py) |

## The BEM

The blade is divided into radial stations. At each one, the wind and the rotation give a velocity $V_x$ normal to the
section's path and $V_y$ along it. The induction factors $a$ and $a'$ reduce the first and increase the second:

```math
\tan\phi = \frac{V_x(1-a)}{V_y(1+a')},\qquad \alpha = \phi-\theta,\qquad
W^2 = V_x^2(1-a)^2 + V_y^2(1+a')^2
```

with $\phi$ the inflow angle and $\theta$ the sum of twist and pitch. The loads per unit length are

```math
N_p = \tfrac12\rho W^2c\,(C_l\cos\phi + C_d\sin\phi),\qquad
T_p = \tfrac12\rho W^2c\,(C_l\sin\phi - C_d\cos\phi),\qquad
M_p = \tfrac12\rho W^2c^2\,C_m
```

CCBlade reduces the momentum and blade element equations to one equation in $\phi$ and solves it with a bracketing
method (Ning, 2014). It includes Prandtl's tip and hub losses, wake rotation, and Buhl's empirical relation at high
induction.

| Quantity | Symbol | Unit | Positive sense |
|---|---|---|---|
| Normal load | $N_p$ | N/m | downwind, normal to the local blade axis |
| Tangential load | $T_p$ | N/m | sense of rotation, towards the leading edge |
| Pitching moment | $M_p$ | N m/m | nose-up, about the aerodynamic centre |
| Twist and pitch | $\theta$ | rad or deg | *decreases* the angle of attack |
| Precone, tilt, prebend | | deg, deg, m | negative = upwind; the engine converts to CCBlade's own signs |
| Sweep | | m | towards the trailing edge |

**Wind.** The wind speed is constant at hub height and follows a power law above and below it, with exponent `shear_exp`.
Tilt, yaw, cone, prebend and sweep enter through the geometry. The load on the modelled blade is computed at its actual
azimuth, so shear, tilt and yaw produce a once-per-revolution load. Each azimuth is solved on its own, as if the whole
annulus saw that local wind.

**Rotor integrals.** The thrust, torque and power in the BEM reports are a different calculation: the whole rotor,
averaged over eight azimuths (one, if tilt, yaw and shear are all zero).

**Airfoil tables** are interpolated through their nodes with a cubic spline in angle of attack. CCBlade's own smoothing
spline does not pass through the table values; it remains available as `polar_interp="smoothed"` for direct users of
`BEMSolver`. If the blade file has no polars, they are computed with NeuralFoil and extended to all angles with the
Viterna method.

## What the structure tells the BEM

At each iteration the participant condenses the displacement of thousands of nodes into a few numbers per BEM strip. A
strip is the set of skin nodes nearest to one station. A bar denotes the mean over its nodes, $\mathbf s$ the span
direction, $\mathbf n$ the downwind normal and $\mathbf e_{TE}$ the direction of the trailing edge.

| Fed back | Definition | Unit | Input key in `bem` |
|---|---|---|---|
| Section twist | $\theta^{ref} - \Omega_s$, with $\Omega_s$ the elastic rotation about the span, positive nose-up | rad | `deformed_twist` |
| Radius | $r^{ref} + \bar u_s - \tfrac12\int_0^s \lvert\bar{\mathbf u}_\perp'\rvert^2 ds$ | m | `deformed_radius` |
| Precurve (flap) | prebend plus $\bar{\mathbf u}\cdot\mathbf n$ | m | `deformed_precurve` |
| Presweep (edge) | sweep plus $\bar{\mathbf u}\cdot\mathbf e_{TE}$ | m | `deformed_presweep` |
| Velocity | $V_x - \bar{\dot{\mathbf u}}\cdot\mathbf n$ and $V_y + \bar{\dot{\mathbf u}}\cdot\mathbf t$, with $\mathbf t$ the sense of rotation | m/s | `structural_velocity` |

All five were active in the validated two-way runs. For a two-way analysis, write the keys into the input file; for a
one-way analysis set all five to `false` (and, for the velocity, stop the exchange as described below). The chord and the airfoil shape never change.

The minus sign in the first row deserves a second look. An elastic nose-up rotation increases the angle of attack, while
the BEM's twist angle decreases it. The code measures on the mesh where the leading edge lies and derives the sign from
that (`_resolve_twist_sense`).

### Radius and span shortening

A blade that bends without stretching becomes shorter in projection. That shortening is quadratic in the slope, so a
linear structural solution cannot produce it. The linear displacement $\bar u_s$ even has the opposite sign on an
upwind-prebent blade, which straightens as it bends downwind. The integral in the table restores the missing term, so
that the BEM sees the correct radius (`_span_shortening`).

The node positions themselves do not contain this term. As a consequence, CCBlade's integrated torque and the torque of
the nodal forces about the shaft are two slightly different numbers for a deflected blade. State which one you report.

### Blade velocity

When the blade flaps downwind, it retreats from the wind and its angle of attack drops. The resulting load opposes the
motion: this is **aerodynamic damping**, by far the strongest damping of flap motion. Without `structural_velocity` the
two-way blade does not settle to a steady state. The key requires that the structure writes its velocity
(`solver.rotor.send_velocity_to_precice`) and that the preCICE configuration exchanges it. The run stops with an error if
the blade moves while the velocity it reads is exactly zero.

### Section rotation

Finding "the twist" of a shell section is less obvious than it sounds, because the section does not only rotate: it also
warps and changes shape. The code fits an affine map $\mathbf u = \mathbf A\mathbf x + \mathbf t$ to the in-plane
displacement of a set of skin points by least squares, weighted by wall length, and takes its antisymmetric part:

```math
\Omega_s = \tfrac12\,(A_{21}-A_{12})
```

The options of `twist_estimator` differ in the points they use.

| Estimator | Points | Valid when | Weak point |
|---|---|---|---|
| `flat_cut` | the skin, cut by a plane normal to the span at the strip centre | the mesh carries skin elements; converges better with the mesh than `ring` | includes the local bending of the trailing panel |
| `ring` | the ring of mesh nodes nearest to the strip centre | also for a node-only mesh | mesh rings are not flat, so the reading depends on the ring chosen: 0.10 to 0.13 deg of error at 0.8 R; includes the trailing panel too |
| `box_skin` | the skin between the outer shear webs | the webs exist and the question is the rotation of the structural box | without webs, near the tip, it falls back to `ring`, which causes a jump along the span |
| `box_cut` (default) | the same cut as `flat_cut`, only the walls between the outer shear webs; from one chord before the web ends to the tip, a straight line between the last box section and the capped tip | the blade has two webs and a tip cap | near the tip it is an interpolation, not a reading of each strip; ignores what the deformed panel does to the air |

As long as the section keeps its shape, they agree. Outboard of about 0.7 R on the IEA 15 MW blade they do not: the
thin trailing panel bends locally, the whole-skin estimators count part of that bending as twist, and `box_skin` and `box_cut` do not.
The difference is about 1 deg at 0.9 R to 0.95 R. The box is the default because the airfoil tables belong to a section that keeps its shape, and the box is the part that
does. [Known limits](limits.md#2-the-thin-trailing-panel-outboard) gives the evidence and what this choice leaves out.

If the file does not name an estimator and the blade has no box (no pair of webs, or no tip cap), `flat_cut` is used, with a warning; a mesh without skin elements uses `ring`. If the file does name
one that the mesh cannot provide, the run stops. A single strip that cannot use the estimator falls back to `ring` and is named in a warning. The estimator that was
really used is written to `bem_twist_estimator.json` in the output folder.

## From the BEM to the mesh

The BEM gives loads per unit length at stations; the shell needs forces at nodes. `ForceProjector` makes the transfer
strip by strip.

**1. Total load of the strip.** Each station is multiplied by the length $L_k$ that CCBlade's own trapezoidal rule gives
it along the curved blade axis (`ccblade_strip_lengths`), so both sides integrate the same load:

```math
\mathbf F_k = L_k\,(N_{p,k}\,\mathbf n_k + T_{p,k}\,\mathbf t),\qquad
\mathbf M_k = L_k\,M_{p,k}\,\mathbf s + (\mathbf x_{AC}-\mathbf x_c)\times\mathbf F_k
```

Here $\mathbf n_k$ is normal to the local axis of the blade, including its prebend, $\mathbf x_{AC}$ is the aerodynamic
centre and $\mathbf x_c$ the centroid of the strip's nodes. The formula is written for the frame of the table above, in
which a nose-up moment points along $+\mathbf s$.

**2. Forces on the nodes.** Among all sets of nodal forces with the right resultant, the code takes the smallest
(`_distribute`):

```math
\min\sum_j\lvert\mathbf f_j\rvert^2\quad\text{subject to}\quad
\sum_j\mathbf f_j=\mathbf F_k,\qquad \sum_j(\mathbf x_j-\mathbf x_c)\times\mathbf f_j=\mathbf M_k
```

**What is conserved.** The force and the moment of every strip, up to round-off. There are two exceptions: a strip with a
single node cannot carry a moment, and one with no node loses its load. The code warns in both cases; the remedy is a finer
mesh.

**What is not represented.** The forces are statically equivalent to the airfoil load, but they are not its pressure
distribution. Use them for global deflection, twist and internal forces, not for the local pressure bending of a skin
panel. The option `wall_flow_realisation` applies the twisting moment as a shear flow around the section walls. It is off
by default, because in a coupled test it changed the tip rotation strongly for a reason that has not been explained.

**The loads keep their reference direction.** The *magnitude* of the load follows the deformed blade; its *direction* and
its point of application stay those of the undeformed blade, a "dead" load. `deformed_load_direction` and
`deformed_moment_axis` make the direction and the moment axis follow the deformed blade axis. Both are off in the
validated configuration. On the IEA 15 MW blade at rated wind, switching both on changes the effect of flexibility on
torque by 1.65 percentage points of the rigid value, and on thrust by 0.88.

## What is not modelled

| Not modelled | Meaning | Matters for |
|---|---|---|
| Unsteady airfoil aerodynamics | lift follows the angle of attack instantly; no dynamic stall and no delay in attached flow | phase of once-per-revolution loads, stalled operation |
| Dynamic inflow | the wake adjusts instantly to a change of load | pitch steps, gusts, start-up |
| Skewed wake | the treatment of yaw and tilt **differs from** AeroDyn's: CCBlade has the geometric effect of skew on the velocities, but no correction of the induction across the disc | once-per-revolution loads in yaw, and to a lesser degree from tilt |
| Torsion rate | the angular velocity of the section is not used | flutter-type questions |
| Tower | no tower shadow or potential-flow effect | a load pulse once per blade passage |
| Turbulence and gusts | constant hub wind speed | load spectra, fatigue |
| Aeroelastic change of the airfoil | the polars are those of the design shape | flexible trailing edges |

The skewed-wake difference is easy to isolate. For the rigid IEA 15 MW rotor at rated speed in uniform wind, tilted by 6 deg, the torque
of one blade oscillates once per revolution as follows:

| Model | Amplitude | Phase (0 = largest with the blade up) |
|---|---|---|
| AeroElast | 0.292 MN m | 27.6 deg |
| AeroDyn, quasi-steady, skew correction off | 0.291 MN m | 27.8 deg |
| AeroDyn, quasi-steady, skew correction on | 0.163 MN m | 123.4 deg |

Without the correction the two codes agree within 0.4 % and 0.3 deg. The correction itself is worth 0.35 MN m, about 5 % of the blade's
mean torque. It cancels in the sum of three blades, so rotor torque and power are not affected; the loads of a single blade are.

The first row has been measured; see [Known limits](limits.md#4-quasi-steady-aerodynamics).

**When CCBlade finds no solution.** For some inflow conditions the equation for $\phi$ has no root in the interval that is
searched. CCBlade then loads the strip at $\phi=0$, or sets it to zero. The code does not alter that result, but it records
every occurrence in `bem_fsi_results/bem_root_failures.csv`. In the validated runs this happened only in the first second,
while the blade accelerates from rest. Check that the file has no entries in the interval you analyse.

## Further reading

- S. A. Ning, "A simple solution method for the blade element momentum equations with guaranteed convergence",
  *Wind Energy* 17(9):1327-1345, 2014, [doi:10.1002/we.1636](https://doi.org/10.1002/we.1636).
- P. J. Moriarty and A. C. Hansen, *AeroDyn Theory Manual*, NREL/TP-500-36881, 2005.
