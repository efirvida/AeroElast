# Solvers: from the code to the equations

This page is for readers of the source. It lists which function implements which equation of the time integration and of the static solvers, and states where the
source of a formula has not been checked. The model itself is explained in [Rotating frame](../theory/rotating-frame.md), and the elements in
[Shell element formulations](shell-elements.md).

## 1. Where each solver is

| Analysis | Python class | Computed by |
|---|---|---|
| Linear static | `StaticLinearSolver` | [`static_linear.rs`](../../crates/aeroelast-solvers/src/petsc/elasticity/static_linear.rs): conjugate gradients preconditioned with a full LU factorisation, that is, a direct solution |
| Nonlinear static | `StaticNonlinearSolver` | the Newton loop in [`static_nonlinear.py`](../../src/aeroelast/solvers/elasticity/static_nonlinear.py), internal force and tangent in Rust |
| Modal | `ModalSolver` | [`modal.rs`](../../crates/aeroelast-solvers/src/petsc/elasticity/modal.rs), SLEPc |
| Transient, not coupled | `DynamicNewmarkSolver` | the loop in [`dynamic_newmark.py`](../../src/aeroelast/solvers/elasticity/dynamic_newmark.py), PETSc |
| Coupled, not rotating | `LinearDynamicFSISolver` | [`linear_elastic.rs`](../../crates/aeroelast-solvers/src/petsc/fsi/linear_elastic.rs) |
| The same with stress stiffening | `StressStiffenedFSISolver` | [`stress_stiffened.rs`](../../crates/aeroelast-solvers/src/petsc/fsi/stress_stiffened.rs) |
| Coupled rotor | `LinearDynamicFSIRotorSolver` | [`rotor_fsi.rs`](../../crates/aeroelast-solvers/src/petsc/fsi/rotor_fsi.rs), [`rotor_physics.rs`](../../crates/aeroelast-solvers/src/petsc/fsi/rotor_physics.rs) |

## 2. Newmark integration

`NewmarkStepper` in [`dynamic_newmark.rs`](../../crates/aeroelast-solvers/src/petsc/elasticity/dynamic_newmark.rs) advances all coupled solvers. The solver
without coupling has its own loop in Python with the same equations:

```text
a0 = 1/(beta dt^2)   a1 = gamma/(beta dt)   a2 = 1/(beta dt)
a3 = 1/(2 beta) - 1  a4 = gamma/beta - 1    a5 = (dt/2)(gamma/beta - 2)

K_eff   = K_t + a0 M + a1 C
rhs     = F_{n+1} + M (a0 u + a2 v + a3 a) + C (a1 u + a4 v + a5 a)
K_eff u_{n+1} = rhs
a_{n+1} = a0 (u_{n+1} - u) - a2 v - a3 a
v_{n+1} = v + dt [ (1 - gamma) a + gamma a_{n+1} ]
```

The defaults are `beta = 0.25`, `gamma = 0.5`. A run from rest starts with the acceleration that satisfies the equation of motion at the first instant.

| | Without coupling | Coupled, not rotating | Rotor |
|---|---|---|---|
| `K_t` | `K` | `K`, or `K + K_G` with stress stiffening | `K + K_G + K_SP` |
| `C` | `eta_k K + eta_m M` | `eta_k K_t + eta_m M` | `eta_k K_t + eta_m M + G` |
| Mass | consistent | lumped | lumped |

In the coupled solvers the stiffness part of the damping follows the current `K_t` and is refreshed with it (`with_rayleigh_damping`). `K_eff` is factorised by a direct LU solver
(`KSPPREONLY` with `PCLU`) and the factors are reused until `K_t` or the step changes. The input `solver_type` does not alter this.

## 3. Terms of the rotating frame

`n` is the unit vector of the axis, `w = omega n`, `X` the reference position measured from the hub centre.

| Term | Code | Expression |
|---|---|---|
| Rotation | `RotorTransforms::rotation_matrix` | `R = I + sin(theta) N + (1 - cos(theta)) N^2`, `N a = n x a` |
| Centrifugal load | `rotor_physics.rs` | `m omega^2 (I - n n^T) X`; at the deformed position when spin softening is off |
| Spin softening, left side | `build_ksp_vals` | `K_SP = -omega^2 m (I - n n^T)`: a full 3 x 3 block per node, zero for the rotations |
| Coriolis, left side | `build_coriolis_matrix` | `G = +2 m [w]_x`, where `[w]_x a = w x a`; the corresponding *force* is `-2 m w x v` |
| Euler force | `rotor_physics.rs` | `-m alpha n x (X + u)`, only when the speed changes |
| Stress stiffness | `CentrifugalPrestress` in [`prestress.rs`](../../crates/aeroelast-solvers/src/petsc/elasticity/prestress.rs) | see below |

`G` is part of the implicit system, not a force from the previous iteration. `K_SP` is diagonal only when the rotor axis is a mesh axis.

**Centrifugal stress stiffness.**

```text
1. f_cf  = nodal centrifugal load on the undeformed mesh
2. K u   = f_cf      on the free degrees of freedom; K is factorised once
3. sigma = (A eps + B kappa)/h   at the centre of each element, in Pa
4. K_G   = assemble_geometric_k(sigma)      multiplies by h internally
```

The tension comes from an equilibrium, so it contains the load of everything outboard. With `kg_use_deformed_coords` only step 4 uses the mean deformed shape. That option is off by default: in
a test with a frozen load it diverged after several rebuilds, while without it the motion decayed at the rate expected from the damping.

**Rotor speed.** `alpha = (tau_aero + tau_gravity + tau_shaft)/I`. The update of speed and angle, and its order of accuracy, are described in
[Rotating frame](../theory/rotating-frame.md#rotor-speed).

## 4. Stress-stiffened solver without rotation

After each converged step (or every `update_interval` steps) the membrane stress is recovered from the displacement, `K_G` is assembled from it, and the next
step uses

```text
K_t = K + K_G(sigma_n)
```

There is one linear solution per iteration of the coupling and no Newton iteration. This is a linearised scheme with a frozen tangent. It is **not** the updated-Lagrangian procedure of Bathe's
*Finite Element Procedures*, section 6.3, which the header of the Python file names, and it does not check nonlinear equilibrium. It has not been validated.

## 5. Nonlinear static solver

The default scheme iterates `f_int(u) - lambda F = 0` with the consistent total-Lagrangian tangent of the elements (`assemble_kt`), in load steps that are halved when an iteration fails. The element
expressions are those of Ko, Lee and Bathe (2017b). The older scheme `ul` adds linear increments without checking equilibrium. It is kept only to repeat old results.

## 6. In-plane integration

All membrane terms, in-plane shear included, are integrated with the same 2 x 2 rule in the quadrilateral. There is **no** selective reduced integration, no drilling penalty and no hourglass stiffness; earlier versions had them. See
[Shell element formulations](shell-elements.md#26-what-this-element-does-not-contain).

## 7. What has not been checked against a source

- The Newmark equations are standard, and their implementation is tested against the exact recursion of a discrete model
  (`tests/validation/fsi_analytic/test_case1_integrator_mass.py`). The original paper was not consulted.
- The terms of the rotating frame were derived for this project and are tested against the rotating beam equation
  (`tests/validation/fsi_analytic/test_case2_rotating_operator.py`). The books below treat the same terms; the equations were not compared line by line.
- The equation of the frozen-tangent scheme has no published source in the code.

## References

- N. M. Newmark, "A method of computation for structural dynamics", *Journal of the Engineering Mechanics Division*, ASCE, 85(EM3):67-94, 1959.
- M. Géradin and D. Rixen, *Mechanical Vibrations: Theory and Application to Structural Dynamics*, 3rd ed., Wiley, 2015.
- H. Goldstein, C. Poole and J. Safko, *Classical Mechanics*, 3rd ed., Addison Wesley, 2002, chapter 4.
- Y. Ko, P.-S. Lee and K.-J. Bathe, "The MITC4+ shell element in geometric nonlinear analysis", *Computers & Structures* 185:1-14, 2017 (2017b),
  [doi:10.1016/j.compstruc.2017.01.015](https://doi.org/10.1016/j.compstruc.2017.01.015).
- K.-J. Bathe, *Finite Element Procedures*, Prentice Hall, 1996.

The complete bibliography is in [`references.yaml`](../validation/references.yaml).
