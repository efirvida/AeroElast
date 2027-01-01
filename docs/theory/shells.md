# Shells and laminates

A wind turbine blade is a closed, thin-walled tube. A beam model condenses each cross-section into a few stiffness
numbers. A shell model keeps the walls: the spar caps, the webs, the sandwich panels and the bond lines appear as
themselves, and so do effects that a beam cannot show, such as a section that changes shape or a panel that bends
locally.

This chapter summarises the elements and the laminate model. The full derivations, with the correspondence between code
and published equations, are in [shell elements](../formulations/shell-elements.md) and
[materials](../formulations/materials.md).

## Kinematics

Both shell elements follow Reissner-Mindlin theory: a straight line through the thickness stays straight, but not
necessarily normal to the surface. A point at the normalised thickness coordinate $t$ moves by

```math
\mathbf u(r,s,t) = \sum_i h_i\,\mathbf u_i + \frac{t}{2}\sum_i a_i h_i\,(\boldsymbol\theta_i\times\mathbf V_i)
```

where $h_i$ are the shape functions, $a_i$ the thickness and $\mathbf V_i$ the normal at node $i$. Every node carries six
unknowns, in global axes:

| Unknown | Symbol | Unit | Sense |
|---|---|---|---|
| Displacement | $u, v, w$ | m | along global $x, y, z$ |
| Rotation | $\theta_x, \theta_y, \theta_z$ | rad | right-handed rotation vector about global $x, y, z$ |

With the element normal along local $z$, the transverse shear strains are $\gamma_{xz} = w_{,x} + \theta_y$ and
$\gamma_{yz} = w_{,y} - \theta_x$.

## The two elements

Low-order shell elements *lock*: they become far too stiff when they are thin (shear locking) or curved and distorted
(membrane locking). The MITC family avoids this by evaluating selected strains at a few tying points and interpolating
those values, in place of the strains that follow from the displacements directly.

| | MITC4+/D | MITC3+ |
|---|---|---|
| Shape | quadrilateral, 4 nodes | triangle, 3 nodes |
| Unknowns | 24 | 18, plus 2 internal bubble rotations that are condensed out |
| Membrane strain | assumed field with 5 tying points | constant strain triangle |
| Transverse shear | assumed field, sampled on the 4 edges | assumed field with 6 tying points |
| Surface integration | $2\times2$ Gauss | 3 points |
| Drilling rotation | a strain term, no parameter | a penalty |
| Code | [`mitc4.rs`](../../crates/aeroelast-core/src/elements/mitc4.rs) | [`mitc3.rs`](../../crates/aeroelast-core/src/elements/mitc3.rs) |

Blade meshes are mostly quadrilaterals. Triangles fill transitions.

### Drilling rotation

The rotation about the shell normal has no stiffness in classical shell theory. It needs one where walls meet at an
angle, for instance where a web joins a spar cap: there the drilling rotation of one wall is the bending rotation of the
other. The two elements solve this differently.

- **MITC4+/D** adds a drill-membrane strain to the membrane strain. Its stiffness follows from the material law, so there
  is nothing to tune. The strain is measured about the normal at the centre of each element, as published. On a curved
  surface that normal differs from the one of the surface at the nodes, and the term then also resists a part of the bending
  rotation: coarse curved meshes are too stiff, and very thin ones can lock. See
  [chapter 1 of the validation report](../validation-report/01-elements.md#why-the-quadrilateral-starts-so-stiff).
- **MITC3+** adds a penalty on the drilling strain with stiffness $k_d = 0.01\, G h\, s$, where $G h$ is the in-plane shear
  stiffness of the section and $s$ is the input `drilling_scale` (1 by default). The factor is a numerical choice: small enough
  not to stiffen a curved mesh, large enough to remove the free rotation.

## Laminates

A composite wall is a stack of plies. Classical lamination theory integrates the ply stiffness $\bar Q$, rotated to the
element axes, through the thickness:

```math
A_{ij} = \sum_k \bar Q_{ij}^{(k)}(z_{k+1}-z_k),\qquad
B_{ij} = \frac12\sum_k \bar Q_{ij}^{(k)}(z_{k+1}^2-z_k^2),\qquad
D_{ij} = \frac13\sum_k \bar Q_{ij}^{(k)}(z_{k+1}^3-z_k^3)
```

| Matrix | Links | Unit |
|---|---|---|
| $A$ | membrane strain to membrane force | N/m |
| $B$ | curvature to membrane force, and strain to moment | N |
| $D$ | curvature to moment | N m |

$B$ is zero for a stack that is symmetric about the reference surface. The code is in
[`laminate.rs`](../../crates/aeroelast-core/src/materials/laminate.rs), `Laminate::new`.

**Transverse shear.** For a laminate of several plies the shear stiffness is computed from the equilibrium shear stress
through the thickness (`compute_shear_stiffness`), which matters for sandwich panels with a soft core. MITC4+/D applies no
further correction: for a single ply it removes the usual factor 5/6 and uses the plain $Gh$.

**Fibre direction.** Ply angles are measured from the span. The blade cases set `span_direction` to $+z$; without it, the
fibre axis would follow the first edge of each element.

## Reference surface and offsets

The nodes of a shell mesh lie on a *reference surface*, which need not be the middle of the wall. If the laminate's
mid-plane is offset from the nodes by a distance $z_0$, the stiffness must be moved to the reference surface:

```math
B' = B - z_0 A,\qquad D' = D - 2z_0B + z_0^2A
```

(`to_shell_constitutive_with_offset` in the same file). On a closed blade section the choice also changes the enclosed
area, and therefore the torsional stiffness.

The blade mesher avoids the question. By default (`skin_reference: mid`) it moves each node inward from the outer surface
to the mid-surface of the local laminate, so no offset is needed. With `skin_reference: oml` the nodes stay on the outer
surface ([`gmsh_blade.py`](../../src/aeroelast/core/mesh/gmsh_blade.py)). In a coupled run the fluid and the structural
input must use the same setting, because they describe the same surface.

## Mass

The elements provide a consistent mass matrix. The coupled time integration lumps it to a diagonal by row sums; see
[Rotating frame](rotating-frame.md#mass).

## Limits

- **Linear elasticity.** Strains and rotations are small and the material does not degrade. Failure criteria are
  evaluated after the solution and do not feed back into it.
- **Thin walls.** Through-thickness normal stress is neglected. Thick root laminates and adhesive joints are represented
  only approximately.
- **Panels that bend by many thicknesses** are outside linear plate theory even where the blade as a whole is not. This
  happens in the trailing-edge panels near the tip; see [Known limits](limits.md#2-the-thin-trailing-panel-outboard).
- **Mesh convergence depends on the quantity.** A mesh that is fine enough for the tip deflection is not automatically
  fine enough for the section twist. Refine and compare the quantity you intend to report.
