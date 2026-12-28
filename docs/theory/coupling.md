# Coupling

The load depends on the shape of the blade, and the shape depends on the load. Two separate programs compute them. This
chapter explains how they reach an agreement within each time step, what they exchange, and how the behaviour of a
three-bladed rotor is recovered from a model with one blade.

## Two programs, one library

The structural solver and the BEM run as two processes and exchange data through
[preCICE](https://precice.org). The coupling is **partitioned**, because each side keeps its own solver, and
**implicit**, because both repeat the time step until their results agree. An explicit scheme would exchange data once
per step and let the error remain. For a light, flexible blade, whose aerodynamic damping is large, that error matters.

| Side | Program | Configured by |
|---|---|---|
| Structure ("Solid") | `aeroelast` or `aeroelast-fsi`, with solver type `LinearDynamicFSIRotor` | a YAML file |
| Aerodynamics ("Fluid") | `aeroelast-bem-fsi` | a YAML file |
| Both | preCICE | `precice-config.xml`: time step, convergence, acceleration, mapping |

The two YAML files describe the same blade. Give both the same mesh parameters and the same precone. If the blade has a
precone, set `bem.cone_structure: true` in both files; otherwise the BEM computes a coned rotor and the structure a
straight one.

## What is exchanged

Vectors cross the interface in **fixed** (inertial) axes. Each side converts to its rotating frame with the *same* rotor
angle, which the structure publishes.

| Data | From, to | Unit | Frame | Mapping in the validated cases |
|---|---|---|---|---|
| `Force` | BEM to structure | N per node | fixed | conservative: the sum is preserved |
| `Displacement` | structure to BEM | m | fixed axes, elastic part only | consistent |
| `Velocity` | structure to BEM | m/s | fixed axes, elastic part only | consistent |
| `AngularVelocity` | structure to BEM | rad/s | scalar about the rotor axis | one point at the hub |
| `Theta` | structure to BEM | rad | scalar, angle at the *end* of the step | one point at the hub |

"Elastic part only" means that the rigid rotation $\omega r$ is not included; the BEM adds it from `AngularVelocity`. The
BEM derives its azimuth from `Theta` and never integrates the speed itself, so the two sides cannot drift apart. The
structure writes `Theta` only if the preCICE configuration declares it, and a BEM that reads the rotor speed from the
structure refuses to start without it.

When both sides build the same mesh, their interface nodes coincide and nearest-neighbour mapping is exact. For different
meshes choose another preCICE mapping, and check the total force on both sides.

## One time step

1. Both sides save their state: displacement, velocity, acceleration, rotor speed and angle.
2. The structure fixes the mean rotor speed and the end angle of the step.
3. **Iterate:**
   - the BEM reads displacement and velocity, updates its geometry, computes the loads and writes the forces;
   - the structure reads the forces, turns them into its rotating frame, adds the inertial loads and the weight, solves
     one linear system, and writes displacement and velocity;
   - preCICE checks convergence. If the step has not converged, it computes a better guess, and both sides return to the
     saved state.
4. After convergence, the structure updates the rotor speed if it is free, rebuilds its rotation-dependent matrices if
   necessary, and writes the results.

The structural part is the loop `RotorFsiSolver::run` in
[`rotor_fsi.rs`](../../crates/aeroelast-solvers/src/petsc/fsi/rotor_fsi.rs); the aerodynamic part is
`BEMFSIParticipant.run` in [`fsi_participant.py`](../../src/aeroelast/solvers/bem/fsi_participant.py). The BEM has no
memory, so its saved state is just the last force.

The strips, the aerodynamic centre and the moment axis of the load projection stay on the undeformed mesh during the
iterations. This is deliberate: when they followed the deformation, the iteration stopped converging.

## Convergence and acceleration

Convergence is a matter of the preCICE configuration, not of AeroElast. These are the settings of the validated two-way
runs of the IEA 15 MW blade, and a good starting point:

| Setting | Value | Comment |
|---|---|---|
| Scheme | `parallel-implicit` | both sides compute at the same time |
| Time step | 0.01 s | 0.45 deg of rotation at 7.56 rpm |
| Convergence | relative change below $10^{-6}$, for `Displacement` **and** for `Force` | both must hold |
| Iterations per step | at most 30 | |
| Acceleration | IQN-ILS on `Displacement` | |
| Initial relaxation | 0.5 | used for the first iteration of a step |
| Columns kept | 20, none from earlier steps | a failed step cannot spoil the following ones |
| Filter | QR2, limit $10^{-2}$ | removes nearly dependent columns |
| Preconditioner | `residual-sum` | |

**What IQN-ILS does.** One pass through both solvers maps the interface displacement $\mathbf x$ to
$\tilde{\mathbf x} = \mathcal S(\mathcal F(\mathbf x))$. The converged state is the fixed point where the residual
$\mathbf r = \tilde{\mathbf x} - \mathbf x$ vanishes. Plain repetition may converge slowly or diverge. IQN-ILS collects the
changes of $\mathbf r$ and $\tilde{\mathbf x}$ from previous iterations as the columns of two matrices $\mathbf V$ and
$\mathbf W$, and uses them to approximate a Newton step:

```math
\mathbf x^{k+1} = \tilde{\mathbf x}^{k} + \mathbf W^k\boldsymbol\alpha,
\qquad \boldsymbol\alpha = \arg\min_{\boldsymbol\alpha}\lVert\mathbf V^k\boldsymbol\alpha + \mathbf r^k\rVert
```

**Reaching the iteration limit is not an error for preCICE.** It accepts the step and goes on. Look at the preCICE
iterations log before you trust a result. In the validated runs, the steps that did not converge all lay in the first
0.65 s, where the load is applied suddenly; `force_ramp_time` makes the start gentler.

## Three blades from one

The structural model contains one blade. The BEM accounts for the presence of the others in its induction, but the
structural output refers to the modelled blade.

If the rotor turns at constant speed in a wind that does not change in time, all blades go through the same cycle, one
third of a period apart. The power of a three-bladed rotor is then the sum of three samples from the history of one blade:

```math
P_{rotor}(t) = P(t) + P\!\left(t-\tfrac{T}{3}\right) + P\!\left(t-\tfrac{2T}{3}\right),\qquad T=\frac{2\pi}{\omega}
```

The torque follows the same rule, since the two are proportional at constant speed. The sum matters: multiplying one blade
by three gives the correct *mean*, but it also triples the once-per-revolution oscillation, which cancels in a balanced
three-bladed rotor.

The code applies the rule to power, torque and thrust ([`rotor.py`](../../src/aeroelast/solvers/fsi/rotor.py), `_phase_sum`).
In `rotor_performance.csv` it gives the columns `... Rotor Equivalent [W]` and the coefficients `Cp`, `Cq` and `Ct`. To obtain
the rotor torque in N m, apply the rule to the single-blade torque column, or divide the equivalent power by $\omega$.

The rule is **valid** when

- the speed is constant,
- the start-up transient has decayed, so that each revolution repeats the last,
- the blades are identical, with the same pitch.

It is **not valid** during start-up, in gusts, for a rotor with one damaged or mis-pitched blade, or for motions in which
the blades interact through the hub. Until the history covers $2T/3$, the code uses the current value for the missing
samples. The history holds 6000 steps, which is 60 s at a step of 0.01 s; with a much smaller step it can be shorter than
$2T/3$, and the fallback then stays active.

> `Cp`, `Cq` and `Ct` are **rotor** coefficients: the load of all blades over the full rotor disc. The force, torque and other
> power columns of `rotor_performance.csv` belong to the *modelled* structure: with one blade, `Aero Thrust` and `Aero Torque`
> are the load of one blade. Multiply their mean by the number of blades to compare with rotor data. The BEM's own report,
> `bem_report.csv`, refers to the whole rotor.
>
> The number of blades is taken as 3 and is written in the column `Blade Count [-]`. The case file has no input for it: only
> code that builds the solver itself can set `n_blades` in `solver_params["performance"]`. If the mesh already contains the
> complete rotor, divide the three coefficients and the rotor-equivalent powers by three. In files written by earlier versions
> the coefficients contain the load of one blade only.

## Limits

- The time step is the same on both sides and constant during a run.
- Motions in which the blades exchange energy through the hub, and all whole-turbine modes, are outside a one-blade model.
- Start-up is numerical, not physical: by default the full load acts on a blade at rest. Discard the transient, or use the
  ramps.

## Further reading

- J. Degroote, K.-J. Bathe and J. Vierendeels, "Performance of a new partitioned procedure versus a monolithic procedure in
  fluid-structure interaction", *Computers & Structures* 87(11-12):793-801, 2009.
- The [preCICE documentation](https://precice.org/docs.html), in particular the pages on acceleration and convergence.
