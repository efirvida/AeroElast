# 3. Structural analyses

- [Which analysis](#which-analysis)
- [Supports](#supports)
- [Loads](#loads)
- [Material](#material)
- [Frequencies](#frequencies)
- [Linear statics](#linear-statics)
- [Statics with large rotations](#statics-with-large-rotations)
- [Transient analysis](#transient-analysis)

## Which analysis

| Question | `solver.type` |
|---|---|
| At which frequencies does the parked blade vibrate? | `Modal` |
| How far does it bend, while the deflection stays small? | `LinearStatic` |
| The same, for large rotations of a simple structure | `NonlinearStatic` |
| How does the rotating blade respond to the wind? | `LinearDynamicFSIRotor`, see [page 4](04-rotor-with-bem.md) |

A deflection is "small" when the rotations are: below roughly 10 % of the length for a cantilever. Beyond that the linear result is
too large, and it misses the axial shortening.

`Modal` and the static types need no time settings.

## Supports

```yaml
boundary_conditions:
  dirichlet:
    - nodeset: RootNodes
      value: 0.0
```

This **fixes all the degrees of freedom** of the nodes, displacements and rotations. There is no hinge or roller yet: the key
`components` is accepted and ignored. A value other than zero has no effect in a static analysis.

A structure without support is singular; a modal analysis then needs at least enough supports to prevent rigid motion.

## Loads

**A force on a set of nodes.** The value is the *total*, shared equally by the nodes:

```yaml
loads:
  nodal:
    - nodeset: TipNodes
      value: [0.0, 100000.0, 0.0]            # N
    - nodeset: TipNodes
      value: [0.0, 0.0, 0.0, 0.0, 0.0, 5.0e4]  # the last three are moments, N m
```

"Equally per node" is not "equally per area". Where the mesh is finer, more nodes take more load. Near the load the result
depends on this; further away it does not.

**A moment** given this way is applied to the rotation of each node. To twist a whole section, use a pair of forces instead.

**Weight, or any acceleration:**

```yaml
boundary_conditions:
  dirichlet:
    - {nodeset: RootNodes, value: 0.0}
  body_forces:
    - value: [0.0, -9.81, 0.0]               # m/s2, multiplied by the density
```

Pressure on a surface has no key. Write it as forces on node sets, or use Python.

**Direction.** For a blade: $x$ towards the leading edge, $y$ downwind, $z$ from root to tip. See
[Units and frames](../reference/units-and-frames.md).

## Material

**A blade.** Leave the `material` block out. The program reads the layup of every element from the blade file: plies, thicknesses,
angles and material constants. Two details matter:

- Fibre angles are measured from `elements.span_direction`. For a blade it is $z$, and that is the default.
- If you write a `material` block, it replaces all the laminates by one material without a warning.

At the start of the run, check the line that says how many element sets have composite properties. Then compare the mass of the blade, which
a modal analysis prints in its log (`mass check`), with the value you know. The example blade has 67.0 t.

**Anything else.** One material and one thickness:

```yaml
material:
  type: isotropic
  name: steel
  E: 2.1e11          # Pa
  nu: 0.3
  rho: 7850.0        # kg/m3
elements:
  family: SHELL
  thickness: 0.002   # m
```

`type: orthotropic` takes three values each for `E`, `G` and `nu`. Different thicknesses or layups in one structure that is not a blade need
[Python](../reference/python-api.md).

## Frequencies

```yaml
solver:
  type: Modal
  num_modes: 10
```

The frequencies are those of the structure at rest, without rotation, load or damping. Rotation raises the first flapwise frequency
of the 15 MW blade from 0.518 to 0.541 Hz at rated speed; the coupled solver includes that effect, this one does not.

A blade with a precone or tilt has the same frequencies, because only its orientation differs.

[Page 1](01-first-run.md) shows how to recognise flapwise and edgewise modes.

## Linear statics

[Page 1](01-first-run.md#now-a-load) has the example. The program prints the node with the largest $z$ coordinate and stores the
displacement of all nodes in `<output.folder>.h5`. For a structure that does not extend along $z$, ignore the printed node and read
the file. [Outputs](05-outputs.md#static-analysis) has the few lines that do it.

Stresses of a static result are computed [from Python](../reference/python-api.md#stress-and-paraview-output).

## Statics with large rotations

A steel strip, 1 m long, 0.1 m wide and 2 mm thick, clamped at one end and pushed sideways by 28 N at the other. Save this as
`strip.yaml` in an empty directory:

```yaml
mesh:
  source: generator
  generator:
    type: SquareShapeMesh
    params: {width: 1.0, height: 0.1, nx: 20, ny: 2}
material: {type: isotropic, name: steel, E: 2.1e11, nu: 0.3, rho: 7850.0}
elements: {family: SHELL, thickness: 0.002}
solver:
  type: NonlinearStatic
  continuation_steps: 8
  diagnostics: true
boundary_conditions:
  dirichlet:
    - {nodeset: left, value: 0.0}
loads:
  nodal:
    - {nodeset: right, value: [0.0, 0.0, 28.0]}
output: {folder: strip}
```

It runs in a few seconds. The log shows the load factor rising to 1 and the Newton iterations of each step:

```text
[Newton] lambda=1.00000 its=6 |R|=2.146e-04
```

| | Sideways, m | Along the strip, m |
|---|---:|---:|
| `LinearStatic` | 0.658 | 0.000 |
| `NonlinearStatic` | 0.475 | -0.148 |
| `NonlinearStatic`, 80 × 8 elements | 0.479 | -0.151 |
| thin rod, exact | 0.494 | -0.161 |

The linear result is 39 % too large, and it does not see that the tip moves towards the clamp. The shell stays about 3 % below the thin rod, partly because a wide strip held along its whole
width is stiffer than a rod: the linear shell too is 1 % stiffer. Comparisons with an independent shell code are in
[chapter 1 of the report](../validation-report/01-elements.md#large-rotations).

If a step does not converge, the program halves it. If it uses up `continuation_max_steps`, it stops with an error; it does not
return a partial result. Increase `continuation_steps` first.

**Not on a whole blade yet.** The method works, but thin skins make it very slow: on the coarse example mesh, with the 100 kN tip force,
the first of eight load steps had not converged after a quarter of an hour. No result on a blade has been validated.

## Transient analysis

**`LinearDynamic` does not work at present.** It accepts a case and finishes without an error, but it ignores the loads of the case,
and every displacement in its result is zero. Do not use it.

For the motion of a blade in time, use the [coupled rotor solver](04-rotor-with-bem.md). It is a different program part and it has been
validated.

Next: [Rotor with BEM](04-rotor-with-bem.md).
