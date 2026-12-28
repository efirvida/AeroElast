# Conventions in the code

Most wrong results in this code turned out to be a unit, a sign or a frame. This page lists the conventions that a developer meets. For input
and output files see [Units, axes and signs](../reference/units-and-frames.md).

## Stiffness is integrated through the thickness

A shell section relates forces per unit length to strains. The membrane matrix is therefore the laminate matrix $\mathbf A$, in **N/m**, not a modulus in Pa.

| Quantity | Where | Unit |
|---|---|---|
| $\mathbf A$, membrane | `cm` in Rust (`MaterialSpec`, `ShellConstitutive`), `Laminate.a_matrix()` in Python | N/m |
| $\mathbf B$, coupling | `cb_coupling`, `b_matrix()` | N |
| $\mathbf D$, bending | `cb`, `d_matrix()` | N m |
| Transverse shear | `cs`, `cs_matrix()` | N/m |

For an average stress divide by the thickness: $\bar{\boldsymbol\sigma} = \mathbf A\boldsymbol\varepsilon/h$. Comments in the
code call the membrane matrix `Cm()`, after a method that the element classes used to have; it means the same matrix, in N/m.

`Laminate.cs_matrix()` contains a shear correction. The elements do not use it: their shear field needs no correction factor, so they take the
uncorrected integral (`cs_uncorrected`).

## Geometric stiffness takes a stress

`assemble_geometric_k` and `MeshAssembler.assemble_geometric_stiffness` expect the membrane **stress in Pa**, as
$[\sigma_{xx}, \sigma_{yy}, \sigma_{xy}]$ in the axes of each element, and multiply by the thickness themselves. If you pass a force per unit length,
the thickness is applied twice, the result is wrong by the factor $h$ in metres, and nothing warns you. The element function `compute_k_sigma_global` is one level
lower and does expect the force per unit length.

For the stiffening by rotation give `omega` and `free_dofs` instead of a stress. The method then solves a static problem to find the
tension, and it cannot do that without knowing which degrees of freedom are held.

## Composite stress belongs to a ply

In a laminate the strain varies linearly through the thickness and the stress jumps from ply to ply. `StressRecovery` finds
the ply at the requested height and returns the stress of *that ply*.

- `TOP` and `BOTTOM` are the outer faces of the outermost plies, `MIDDLE` is $z=0$.
- On the boundary between two plies the **upper** one is taken. In a laminate with an even number of plies `MIDDLE` is such a boundary.
- A section given only by its $\mathbf A$, $\mathbf B$ and $\mathbf D$ matrices has no ply stress; the request raises an error.

## Order of the components

| Array | Order |
|---|---|
| Shell strain and stress, element level | $[xx, yy, xy]$, with engineering shear strain $\gamma_{xy} = 2\varepsilon_{xy}$ |
| Stress arrays in `StressRecovery` | $[xx, yy, zz, xy, yz, zx]$; the entries $zz$, $yz$, $zx$ are zero in a shell |

The in-plane shear is therefore at index 2 in the first and at index 3 in the second.

## Degrees of freedom

A shell node has six: $u, v, w, \theta_x, \theta_y, \theta_z$, all in global axes. The rotations form a right-handed rotation vector. Node $i$ occupies `6*i` to
`6*i + 5`, where `i` is the *row* of the node (`mesh.node_id_to_index`), not its identifier.

Two families are defined, in `MeshAssembler._FAMILY_PROPERTIES` in [`assembler.py`](../../src/aeroelast/core/assembler.py):

| `ElementFamily` | Unknowns per node | Use |
|---|---:|---|
| `SHELL` | 6 | everything |
| `PLANE` | 2 | plane stress kernels, tested on their own. A case file with this family is refused |

Never write 6 where `dofs_per_node` is available.

**Reduced and full vectors.** Solvers remove the supported degrees of freedom. Vectors named `_red` have only the free ones, and `free_dofs` maps
them to the full numbering. The Rust loops and the checkpoints work with reduced vectors.

## Frames

| Data | Axes |
|---|---|
| Mesh, matrices, `u`, `v`, `a` inside the rotor solver | rotating |
| Everything that crosses preCICE | fixed |
| Gravity in the input | fixed |

$\mathbf R(\theta)$ takes a vector from the rotating to the fixed axes, $\mathbf R^T$ back. At $\theta=0$ the two coincide, so **a
test at angle zero cannot find a frame error**. Test at another angle, and with an axis that is not a mesh axis.

## Signs that are easy to get wrong

| Quantity | Rule |
|---|---|
| Coriolis | on the left-hand side the matrix is $+2m\,\omega\mathbf N$; the *force* is $-2m\,\boldsymbol\omega\times\dot{\mathbf u}$ (`build_coriolis_matrix`) |
| Spin softening | $\mathbf K_{SP} = -\omega^2 m(\mathbf I - \mathbf n\mathbf n^T)$, a full $3\times3$ block per node unless the rotor axis is a mesh axis |
| Centrifugal force | evaluated on the undeformed mesh while spin softening is on; otherwise the effect is counted twice |
| Twist | elastic rotation is positive nose-up and raises the angle of attack; the twist angle of the BEM lowers it |
| Precone, tilt, prebend | negative = upwind; `BEMSolver` converts to the signs of CCBlade, so do not convert before calling it |
| Rotor speed | rad/s in the coupled files, **rpm** for `BEMSolver` |

## Torque: say which one

The torque integrated by CCBlade and the torque of the nodal forces about the shaft differ slightly for a deflected blade, because the BEM uses
the shortened radius and the nodes of a linear model do not show it. Name the one you report and never compare one with the other. See
[Aerodynamics](../theory/aerodynamics.md#radius-and-span-shortening).
