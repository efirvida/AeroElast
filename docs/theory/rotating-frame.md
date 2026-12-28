# The rotating frame

If the blade were described in fixed axes, its mesh would turn through a full circle every few seconds and its stiffness
matrix would change at every step. In axes that turn with the rotor, the blade stands still and only its elastic
deformation remains. That deformation is described by a constant stiffness matrix. The price is a set of inertial terms,
which this chapter derives and places in the equation of motion.

The time loop is in [`rotor_fsi.rs`](../../crates/aeroelast-solvers/src/petsc/fsi/rotor_fsi.rs), the individual terms in
[`rotor_physics.rs`](../../crates/aeroelast-solvers/src/petsc/fsi/rotor_physics.rs), and the set-up and the reports in
[`rotor.py`](../../src/aeroelast/solvers/fsi/rotor.py).

## Kinematics

Let $\mathbf n$ be the unit vector of the rotor axis, $\mathbf c$ a point on it, and $\theta(t)$ the rotor angle. A node
with reference position $\mathbf X$ and elastic displacement $\mathbf u$, both in rotating axes, is at
$\mathbf c + \mathbf R(\theta)(\mathbf X + \mathbf u - \mathbf c)$ in fixed axes. The rotation is given by Rodrigues'
formula,

```math
\mathbf R(\theta) = \mathbf I + \sin\theta\,\mathbf N + (1-\cos\theta)\,\mathbf N^2,
\qquad \mathbf N\mathbf a = \mathbf n\times\mathbf a
```

(`RotorTransforms::rotation_matrix`). Vectors change frame at the boundary of the solver:

| Quantity | Unit | Frame outside | Frame inside | Conversion |
|---|---|---|---|---|
| Aerodynamic force | N | fixed | rotating | $\mathbf R^T\mathbf F$ |
| Displacement | m | fixed | rotating | $\mathbf R\mathbf u$ on output |
| Structural velocity | m/s | fixed axes, without the rigid rotation $\omega r$ | rotating | $\mathbf R\dot{\mathbf u}$ on output |
| Gravity | m/s² | fixed | rotating | $\mathbf R^T\mathbf g$ |

## Equation of motion

Differentiating the position twice and moving the inertial terms to their natural side gives

```math
\mathbf M\ddot{\mathbf u} + (\mathbf C + \mathbf G)\,\dot{\mathbf u}
+ (\mathbf K + \mathbf K_G + \mathbf K_{SP})\,\mathbf u
= \mathbf F_{aero} + \mathbf F_{cf} + \mathbf F_{eul} + \mathbf F_g
```

| Term | Meaning | Depends on | Evaluated at |
|---|---|---|---|
| $\mathbf K$ | elastic stiffness | the mesh | reference geometry |
| $\mathbf K_G$ | stiffening by centrifugal tension | $\omega^2$ | reference geometry |
| $\mathbf K_{SP}$ | spin softening | $\omega^2$ | |
| $\mathbf G$ | Coriolis | $\omega$ | |
| $\mathbf C$ | Rayleigh damping | tangent stiffness and mass | |
| $\mathbf F_{cf}$ | centrifugal load | $\omega^2$ | reference geometry |
| $\mathbf F_{eul}$ | Euler force, only if $\dot\omega\neq0$ | $\dot\omega$ | deformed geometry |
| $\mathbf F_g$ | weight, once-per-revolution in this frame | $\theta$ | |
| $\mathbf F_{aero}$ | from the coupling partner | everything | see [Aerodynamics](aerodynamics.md) |

Everything on the left is solved implicitly.

### Mass

The rotor solver assembles a consistent mass matrix, and the time integrator lumps it to a diagonal: each entry is the
sum of the absolute values of its row (`lump_reduced_mass_diag` in
[`setup.rs`](../../crates/aeroelast-solvers/src/petsc/fsi/setup.rs)). The inertial forces use one mass $m_i$ per node,
the row sum of its translational row.

## Centrifugal load and spin softening

A node of mass $m$ at the distance vector $\mathbf r_\perp$ from the axis feels an outward force $m\omega^2\mathbf r_\perp$.
With $\mathbf P = \mathbf I - \mathbf n\mathbf n^T$, the projector onto the rotor plane, and the *deformed* position,

```math
\mathbf F = m\,\omega^2\,\mathbf P(\mathbf X + \mathbf u - \mathbf c)
= \underbrace{m\,\omega^2\,\mathbf P(\mathbf X - \mathbf c)}_{\mathbf F_{cf}}
+ \underbrace{m\,\omega^2\,\mathbf P\,\mathbf u}_{-\mathbf K_{SP}\mathbf u}
```

The second part grows with the displacement, like a spring with negative stiffness. Moved to the left-hand side it is the
**spin softening** matrix, with one $3\times3$ block per node:

```math
\mathbf K_{SP} = -\omega^2\, m\,(\mathbf I - \mathbf n\mathbf n^T)
```

It is diagonal when the rotor axis coincides with a mesh axis, and has off-diagonal entries otherwise
(`build_ksp_vals`). It acts in the rotor plane, so it lowers the edgewise frequencies. A flapping motion along the axis
does not feel it.

The two parts must not be counted twice. The code therefore evaluates $\mathbf F_{cf}$ at the reference position when
spin softening is on (the default), and at the deformed position when it is off.

> Switching `include_spin_softening` off also removes the Coriolis matrix, because both are installed by the same
> routine (`apply_ksp`), whatever `include_coriolis` says. The solver logs a warning when `include_coriolis` is still on.

## Stress stiffening

Centrifugal tension resists bending, as in a taut string. Two steps produce the corresponding matrix
([`prestress.rs`](../../crates/aeroelast-solvers/src/petsc/elasticity/prestress.rs), `CentrifugalPrestress`):

1. **Find the tension.** Solve the static problem $\mathbf K\mathbf u_0 = \mathbf F_{cf}$ with the root clamped, and
   recover the membrane stress in each element,
   $\boldsymbol\sigma = (A\boldsymbol\varepsilon_0 + B\boldsymbol\kappa_0)/h$. Because this is an equilibrium
   solution, the tension at each station carries all the mass outboard of it.
2. **Assemble the stiffness.** With $\mathbf B_G$ the matrix of displacement gradients and $\tilde{\mathbf S}$ the stress
   repeated for the three displacement components,

```math
\mathbf K_G = \sum_e\int_{A_e} h\,\mathbf B_G^T\,\tilde{\mathbf S}\,\mathbf B_G\,\mathrm dA
```

This stiffens flapwise bending most. For a rotating blade both matrices are needed: leaving one out shifts the
frequencies in one direction only.

**When the matrices are rebuilt.** $\mathbf K_G$ and $\mathbf K_{SP}$ scale with $\omega^2$. After each converged time step
the code compares $\omega^2$ with its value at the last rebuild and rebuilds when the relative change reaches 0.5 % within
ten steps of that rebuild, or 0.3 % later (`omega_rebuild_rel_high`, `omega_rebuild_rel_low`;
`omega_changed_significantly`). `kg_update_interval` can restrict the check for $\mathbf K_G$ to every $N$-th step. At
constant speed the matrices are built once and the factorisation is reused.

**Two options, both off by default.** `kg_use_deformed_coords` assembles $\mathbf K_G$ on the mean deformed shape. In a
test with a frozen load it led to divergence after several rebuilds, so leave it off. `use_corotational_kt` rebuilds the
elastic tangent in corotated element axes. The validated coupled results use neither.

## Coriolis

A node that moves with velocity $\dot{\mathbf u}$ in the rotating frame feels the force
$-2m\boldsymbol\omega\times\dot{\mathbf u}$. On the left-hand side this is a matrix with a positive sign,

```math
\mathbf G_i = +2\,m_i\,\omega\,\mathbf N
= 2m_i\begin{pmatrix}0&-\omega_z&\omega_y\\ \omega_z&0&-\omega_x\\ -\omega_y&\omega_x&0\end{pmatrix}
```

(`build_coriolis_matrix`). It is antisymmetric, so it does no work: it couples flap and span motion without adding or
removing energy. Because it is part of the implicit system, it places no limit on the time step.

## Damping

Structural damping is of Rayleigh type,

```math
\mathbf C = \eta_m\,\mathbf M + \eta_k\,(\mathbf K + \mathbf K_G + \mathbf K_{SP}),
\qquad
\zeta(\omega_n) = \frac{\eta_m}{2\omega_n} + \frac{\eta_k\,\omega_n}{2}
```

The stiffness part uses the current tangent and is refreshed whenever the tangent changes
(`with_rayleigh_damping` in
[`dynamic_newmark.rs`](../../crates/aeroelast-solvers/src/petsc/elasticity/dynamic_newmark.rs)).

You can give the coefficients, or a damping ratio at two modes $i$ and $j$. In the second case the code computes the
frequencies of the *non-rotating* blade and solves

```math
\eta_k = \frac{2(\zeta_i\omega_i-\zeta_j\omega_j)}{\omega_i^2-\omega_j^2},\qquad
\eta_m = \frac{2\,\omega_i\omega_j(\zeta_j\omega_i-\zeta_i\omega_j)}{\omega_i^2-\omega_j^2}
```

(`compute_rayleigh_auto` in [`solvers.rs`](../../crates/aeroelast-py/src/solvers.rs)). The ratio is correct at those two
frequencies only. Between them it is lower, and above them it grows with frequency.

| `solver.damping` in the input | Result |
|---|---|
| section absent, no `eta_m` or `eta_k` | no structural damping |
| section present without coefficients | two-mode formula: $\zeta = 0.02$ at modes 1 and 2 unless changed |
| `eta_m` and/or `eta_k` given | those values |
| `enabled: false` | no structural damping |

Aerodynamic damping is a separate matter. It comes from the blade velocity in the inflow, not from $\mathbf C$; see
[Aerodynamics](aerodynamics.md#blade-velocity).

## Time integration

The equation is integrated with Newmark's method. With the default $\beta=1/4$, $\gamma=1/2$ it is the
average-acceleration rule: second-order accurate, unconditionally stable for a linear system, and free of numerical
damping. The new displacement solves

```math
\big[\mathbf K_t + a_0\mathbf M + a_1(\mathbf C+\mathbf G)\big]\mathbf u_{n+1}
= \mathbf F_{n+1} + \mathbf M(a_0\mathbf u_n + a_2\dot{\mathbf u}_n + a_3\ddot{\mathbf u}_n)
+ (\mathbf C+\mathbf G)(a_1\mathbf u_n + a_4\dot{\mathbf u}_n + a_5\ddot{\mathbf u}_n)
```

with $\mathbf K_t = \mathbf K+\mathbf K_G+\mathbf K_{SP}$ and

```math
a_0=\frac{1}{\beta\Delta t^2},\quad a_1=\frac{\gamma}{\beta\Delta t},\quad a_2=\frac{1}{\beta\Delta t},\quad
a_3=\frac{1}{2\beta}-1,\quad a_4=\frac{\gamma}{\beta}-1,\quad a_5=\frac{\Delta t}{2}\Big(\frac{\gamma}{\beta}-2\Big)
```

Acceleration and velocity follow from

```math
\ddot{\mathbf u}_{n+1} = a_0(\mathbf u_{n+1}-\mathbf u_n) - a_2\dot{\mathbf u}_n - a_3\ddot{\mathbf u}_n,\qquad
\dot{\mathbf u}_{n+1} = \dot{\mathbf u}_n + \Delta t\,[(1-\gamma)\ddot{\mathbf u}_n + \gamma\ddot{\mathbf u}_{n+1}]
```

(`NewmarkStepper::step`). The matrix on the left stays constant while $\omega$ and $\Delta t$ do, so it is factorised once
by a direct LU solver and reused. The coupled loop always uses LU; the input `solver_type` does not change that. PETSc
options can select the LU package, for example `PETSC_OPTIONS="-pc_factor_mat_solver_type mumps"`.

Since the method has no numerical damping, a load applied suddenly at $t=0$ excites high-frequency motion that only
$\mathbf C$ and the aerodynamics remove. `force_ramp_time` and `omega_ramp_time` soften the start.

## Rotor speed

| Input | Rotor speed |
|---|---|
| `omega` only | constant |
| `omega` and `omega_ramp_time` | linear ramp from zero, then constant |
| `moment_of_inertia` | from the torque balance, starting at `omega` |
| both | ramp first, then torque balance |

The torque balance is $I\dot\omega = \tau_{aero} + \tau_{g} + \tau_{shaft}$. The shaft torque is positive when it drives
the rotor, so a generator is negative. Inertial forces of the rotating frame are excluded because they do not accelerate
the rotor.

> With a one-blade model, $\tau_{aero}$ and $\tau_g$ are those of **one blade**. Give one blade's share of
> `moment_of_inertia` and `shaft_torque`.
>
> `moment_of_inertia: auto` computes the inertia of what is in the mesh, $\sum_i m_i r_i^2$ with the nodal masses of the time
> loop (`_compute_estimated_inertia`). For a one-blade model that is one blade, as the torque balance needs, but **without the
> hub and the drivetrain**. To include them, give a number: the blade plus one third of the rest for a three-bladed rotor.

Within a time step the speed is constant and equal to its mean over the step, $\bar\omega = \omega + \dot\omega\Delta t/2$,
and the angle advances by $\bar\omega\Delta t$ (`kinematics_over_step`).

Between steps, $\omega$ is updated with $\omega \leftarrow \omega + \Delta t (\tfrac32\dot\omega_n - \tfrac12\dot\omega_{old})$
(`update_from_torque`). This has the form of the second-order Adams-Bashforth rule, but the stored $\dot\omega_{old}$ is
one step older than that rule requires. The update is therefore **first-order accurate**: halve the time step to check a
run in which the speed varies.

Two further classes, `TableOmega` and `FunctionOmega`, exist in
[`corotational.py`](../../src/aeroelast/solvers/fsi/corotational.py), but the coupled loop cannot follow a prescribed speed
history. The solver stops with `NotImplementedError` if it is given one; only a table that repeats a single speed is accepted,
as a constant.

## Limits

- The structure is linear around the *undeformed* blade. Only the centrifugal tension enters the stiffness; the
  aerodynamic load does not. [Known limits](limits.md) gives the size of the effect.
- The root is clamped to a hub that turns at a prescribed or computed speed. Drivetrain and tower flexibility are absent.
- At very high speed $\mathbf K_{SP}$ can cancel the stiffness. That is a real instability of the linear model, and the
  code does not check for it.
- The rotor loop runs as a single process. Parallelism comes from threads in the assembly and in the solver library.

## Further reading

- M. Géradin and D. Rixen, *Mechanical Vibrations: Theory and Application to Structural Dynamics*, 3rd ed., Wiley, 2015.
- H. Goldstein, C. Poole and J. Safko, *Classical Mechanics*, 3rd ed., Addison Wesley, 2002, chapter 4.
- N. M. Newmark, "A method of computation for structural dynamics", *Journal of the Engineering Mechanics Division*,
  ASCE, 85(EM3):67-94, 1959.
