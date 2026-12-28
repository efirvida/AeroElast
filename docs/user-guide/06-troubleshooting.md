# 6. Troubleshooting

Problems with building and importing the program are on the [installation page](../getting-started/installation.md#troubleshooting).

## A case does not start

| Message | Cause and remedy |
|---|---|
| `GmshBladeMesh: state the mesh sizing …` | give `chord_divisions` or `element_size`. A misspelled key gives the same message |
| `BladeMesh needs a windIO 2.x yaml` | the blade file is in version 1. Get the newer file of the turbine |
| `bem.wind_speed is required` | add it to the `bem` block |
| `bem.omega: a spinning rotor needs the omega mesh` | write `omega` as a block, as in the [example](../../examples/rotor_bem_coupled/fluid.yaml) |
| `the coned structure needs bem.hub_radius > 0` | with a precone, give the hub radius |
| `solver.rotor.rotation_center … disagrees with the hub` | set it to `[0, 0, -hub_radius]` |
| `bem.precone … cannot be applied to a RotorMesh` | use `GmshBladeMesh`, or `cone_structure: false` |
| `got an unexpected keyword argument` | a misspelled key in `solver.rotor`, `damping`, `newmark` or `bem` of the structure file |
| `Node set '…' not found in mesh` | the message lists the names that exist |
| `Material configuration is required` | every mesh except a generated blade needs a `material` block |
| `The key 'thickness' is missing` | `SHELL` with a `material` block needs `elements.thickness` |
| `SHELL elements have three or four nodes` | set `quadratic: false` in the mesh parameters and refine the mesh instead |
| `the supports let the structure move as a rigid body` | fix more node sets or more [components](03-structural-analyses.md#supports) |
| `cannot apply a prescribed displacement other than zero` | only `LinearStatic` can; write `value: 0.0` |
| `PETSc error 71` in a modal analysis of a flat plate | on some flat meshes of rectangles the rotation about the normal has no stiffness, and the modal solver finds a singular matrix; use `triangular: true`, or another division of the mesh. Curved and folded shells such as blades are not affected |
| `elements.family: PLANE is not available` | the two-dimensional elements were removed; use `SHELL` with a thickness |

**A setting has no effect.** Probably it is misspelled, stands in the wrong block, or is one of the
[keys without effect](../reference/configuration.md#keys-without-effect). Look for `Unknown keys in the case file` near the start of the log:
one warning lists them all.

## The coupled run waits for ever

Both logs end near *Setting up primary communication*. One program waits for the other.

1. Is the other still meshing? With 20 divisions this takes minutes.
2. Has it failed? Read the end of its log.
3. Do both run in the same directory, and does `exchange-directory` in the preCICE file point to it?
4. Is there an old `precice-run/` from an interrupted run? Stop both programs, delete it, start again.

## The coupled run stops

| Message | Cause and remedy |
|---|---|
| `PRECICE COUPLING STOPPED (PEER DISCONNECTED)` | the *other* program failed. Its log has the reason |
| `the preCICE configuration does not declare it` (`Theta`) | exchange `Theta` and `AngularVelocity`, as in the [example](../../examples/rotor_bem_coupled/precice-config.xml) |
| `the Velocity read from the solid is identically zero` | the structure does not write its velocity. Switch it on in all three files, or off in all three; see [one-way coupling](04-rotor-with-bem.md#one-way-coupling) |
| preCICE complains about unknown data or an unused mesh | names in the YAML and XML files differ |

## The result looks wrong

| Symptom | Look at |
|---|---|
| the blade bends upwind, or the torque is negative | signs of `precone` and `tilt`, `rotation_axis: [0, 1, 0]`, `normal_direction: [0, 1, 0]` |
| thrust in the first step differs from the rigid rotor | operating point; `shear_exp` is 0.2 if you leave it out; one blade or [the rotor](05-outputs.md#one-blade-or-the-rotor) |
| rotor speed off by a factor of about ten | rad/s and rpm |
| loads fall by half at once | normal in the first second: [the sudden start](../../examples/rotor_bem_coupled/README.md#what-you-should-see) |
| the blade never settles | `structural_velocity` is off, or there is no `damping` block |
| `Cp` is enormous | `postprocess.flow_velocity` is missing; the default is 1 m/s |
| two different values at the same time in a report | output of two runs in one file |
| stress is zero in most rows | steps without stress recovery; see [Outputs](05-outputs.md#structural_reportcsv) |
| loads jump after a restart | mesh, supports or blade file changed since the first part; see [Restart](05-outputs.md#restart) |
| number of blades or hub radius is not the one of the case | the blade file decides; a warning names both values |
| the tip moves outward although the blade bends | [a property of the linear model](../theory/limits.md#1-no-geometric-nonlinearity) |

When nothing explains a result, go down one level: the rigid rotor, then one-way coupling, then two-way. The step at which it goes wrong
tells you where to look.

## Many warnings about the root search

`CCBlade root search failed` is usual in the first second of a coupled run. Later it means that a section works outside the range in which
the BEM equation has a solution. Look at `bem_root_failures.csv` for the strips and times, and at `alpha[deg]` in `bem_sectional.csv` for these strips.

## Too slow

| Cause | Remedy |
|---|---|
| ParaView files in every step | `output.write_vtu: false` in the fluid file |
| stresses in every step | `stress_output_interval: 50` or more |
| `renumber` missing | `renumber: rcm` |
| 15 iterations per step after the start | see [Did it converge?](04-rotor-with-bem.md#did-it-converge) |
| more threads do not help | expected: much of the time goes into parts with one thread. Run several cases side by side with few threads each |

## Report a problem

Include the input files, the complete logs of both programs, `precice-Solid-iterations.log`, and the output of

```bash
python -c "import aeroelast; print(aeroelast.__version__)"
```
