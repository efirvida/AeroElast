# 4. Rotor with BEM

One blade is modelled with shells and rotates. A blade element momentum (BEM) model computes the load on the deformed blade. The two run
as separate programs and exchange data through [preCICE](https://precice.org) until they agree in every time step.

- [Run the example](#run-the-example)
- [The three files](#the-three-files)
- [What must agree](#what-must-agree)
- [Signs and axes](#signs-and-axes)
- [Two-way and one-way coupling](#two-way-and-one-way-coupling)
- [Time step, duration and damping](#time-step-duration-and-damping)
- [Did it converge?](#did-it-converge)
- [Your own rotor](#your-own-rotor)
- [Before you use a result](#before-you-use-a-result)

## Run the example

```bash
cd examples/rotor_bem_coupled
./run.sh
```

Three minutes later there are 20 time steps of 0.01 s. The [example page](../../examples/rotor_bem_coupled/README.md) lists the numbers to expect,
explains the violent start, and gives the changes that lead to the validated run.

`run.sh` does nothing more than start two commands in the same directory:

```bash
aeroelast-fsi solid.yaml     > solid.log 2>&1 &
aeroelast-bem-fsi fluid.yaml > fluid.log 2>&1 &
wait
```

The order does not matter. Each program builds its mesh and then waits for the other. If one fails, the other waits for ever, so a
script should stop it; `run.sh` does.

While it runs, watch it with `tail -f fluid.log`, or in another terminal with `aeroelast-monitor results/`.

## The three files

**`solid.yaml`**, the structure. Beyond what you know from [page 1](01-first-run.md):

```yaml
bem:
  precone: -4.0
  hub_radius: 3.97
  cone_structure: true
```

The blade is built straight and then tilted by the precone about the hub. In this file the block does only that.

```yaml
solver:
  type: LinearDynamicFSIRotor
  rotor:
    omega: 0.7916813487046279              # rad/s = 7.56 rpm
    rotation_axis: [0.0, 1.0, 0.0]
    rotation_center: [0.0, 0.0, -3.97]     # the hub, one hub radius below the blade root
    gravity: [0.0, 0.0, 0.0]
```

Centrifugal load, its stiffening effect, spin softening and Coriolis are on by default. So is gravity: this case switches it off, as the
validated one does.

```yaml
coupling:
  participant: Solid
  config_file: precice-config.xml
  coupling_mesh: Solid-Mesh
  write_data: Displacement
  read_data: Force
  boundaries: [allOuterShellNods]
```

The aerodynamic force acts on the skin, not on the webs inside.

**`fluid.yaml`**, the aerodynamics: the operating point, the attitude of the rotor and what the BEM learns from the deformed blade.
The rotor speed is a block and not a number, because speed *and angle* come from the structure at every step:

```yaml
bem:
  wind_speed: 10.59
  shear_exp: 0.0          # uniform wind; if you leave it out you get 0.2
  tilt: -6.0
  omega:
    initial: 0.7916813487046279
    mesh: GlobalFluidMesh
    data: AngularVelocity
    vertex: [0.0, 0.0, 0.0]
```

**`precice-config.xml`**: which data go where, the time step, the duration and the convergence limits. For a similar case, copy it and
change `time-window-size` and `max-time`.

To start from nothing, print complete files:

```bash
aeroelast-fsi --template > solid.yaml
aeroelast-bem-fsi --template > fluid.yaml
```

There is no template for the preCICE file; take the one of the example. All keys are explained in the
[configuration reference](../reference/configuration.md).

## What must agree

The two programs cannot check each other. If they describe different blades, the run gives a wrong answer and no message.

| Item | In `solid.yaml` | In `fluid.yaml` |
|---|---|---|
| the mesh: every parameter of the generator | `mesh.generator.params` | `mesh.generator.params` |
| cone | `bem.precone`, `bem.hub_radius`, `bem.cone_structure` | the same three keys |
| hub centre | `solver.rotor.rotation_center: [0, 0, -hub_radius]` | |
| rotor speed at the start | `solver.rotor.omega` | `bem.omega.initial` |
| rotor axis | `solver.rotor.rotation_axis` | `bem.rotation_axis` (default is `[0, 1, 0]`) |
| structural velocity | `solver.rotor.send_velocity_to_precice` | `bem.structural_velocity`, and `Velocity` in the preCICE file |
| names of meshes and data | `coupling.*` | top level |

Number of blades and hub radius for the *aerodynamics* are read from the blade file. Edit that file, not `fluid.yaml`, to change them.

## Signs and axes

$z$ runs along the blade, $y$ points downwind, $x$ towards the leading edge. **Precone and tilt are negative** for the usual upwind
machine that leans away from the wind, as in OpenFAST input files. Pitch and twist are positive when they reduce the angle of attack.
Rotor speed is in rad/s in both files.

Across the interface, forces and displacements are in fixed axes. In the reports they are in axes that turn with the blade. The
complete table is in [Units and frames](../reference/units-and-frames.md).

## Two-way and one-way coupling

**Two-way** is the default: the BEM sees the twist, the radius, the flapwise and the edgewise position, and the velocity of the
deformed blade.

### One-way coupling

The structure responds to the loads of the *rigid* blade. It is useful to separate causes: what does flexibility change? Four
edits:

1. in `fluid.yaml`, switch off what the BEM sees:

   ```yaml
   bem:
     deformed_twist: false
     deformed_radius: false
     deformed_precurve: false
     deformed_presweep: false
     structural_velocity: false
   ```

2. in `solid.yaml`: `solver.rotor.send_velocity_to_precice: false`;
3. in `precice-config.xml`: delete every line that contains `"Velocity"`;
4. nothing else. Keep the implicit scheme; it needs fewer iterations now.

With these edits thrust and torque in `bem_report.csv` stay at the rigid values from the first step, 2.489 MN and 20.00 MN m for the example, while
the blade deflects.

Without `structural_velocity` there is no aerodynamic damping. Only the structural damping calms the blade, so a one-way run takes
longer to settle.

### Free rotor speed

By default the speed is prescribed. With `solver.rotor.moment_of_inertia: auto` it follows from the balance of the aerodynamic torque of
the modelled blade and `shaft_torque`. This is available and has not been validated.

## Time step, duration and damping

**Time step.** It is `time-window-size` in the preCICE file and holds for both programs. The integration is stable for any step, so
accuracy decides: use at least 20 steps per period of the fastest motion that matters. 0.01 s gives 190 steps per flapwise period of the
15 MW blade, and is the only value that was validated.

**Duration.** The load is applied suddenly to a blade at rest. The blade overshoots and then settles; the example blade needs about 10 s
to come within 2 % of its final load. Discard that part. For periodic loads (shear, tilt, gravity) continue until two successive revolutions are equal; one takes 7.9 s here.
A ramp makes the start gentler:

```yaml
solver:
  rotor:
    force_ramp_time: 2.0      # s
```

**Structural damping** is of Rayleigh type and is *off* unless you write the block:

```yaml
solver:
  damping:
    zeta: 0.03                # at the two modes below
    mode_i: 1
    mode_j: 2
    num_modes: 10
```

The program finds the two frequencies and derives the coefficients, which it prints at the start. Between them the damping is close to
`zeta`; above them it *grows* with frequency:

| Mode of the example blade | Frequency, Hz | Damping ratio |
|---|---:|---:|
| 1st flap | 0.52 | 0.030 |
| 1st edge | 0.68 | 0.030 |
| 2nd flap | 1.48 | 0.043 |
| 6th mode | 3.88 | 0.099 |

For flapwise motion the wind provides most of the damping. The value of `zeta` matters for edgewise motion, for transients and for one-way runs. It does
not change a steady deflection. The value 0.03 is that of the validated run, not a property of the turbine: use measured values
if you have them.

## Did it converge?

preCICE does **not** stop when a time step fails to converge. It accepts the step and continues. So look:

```bash
tail precice-Solid-iterations.log
```

```text
  TimeWindow  TotalIterations  Iterations  Convergence  QNColumns  DeletedQNColumns  DroppedQNColumns
    19     227       8       1       7       1       0
    20     235       8       1       7       0       0
```

*Convergence* must be 1. A 0 with 30 iterations is a step that did not converge.

| What you see | What to do |
|---|---|
| a few failures in the first second | usual with a sudden start. Exclude that time or use a force ramp |
| failures later on | do not use the result. Halve the time step |
| iterations rising steadily | the same; also check that the two meshes are equal |
| 8 to 15 iterations at the start, about 5 later | normal |

`precice-Solid-convergence.log` has the residual of every iteration.

**Converged coupling is not a converged mesh.** Repeat the run with another `chord_divisions` before you rely on a number.

Also open `bem_fsi_results/bem_root_failures.csv`. It lists the steps in which the BEM found no solution for some section. It should have no
entries in the time you analyse.

## Your own rotor

1. Get a windIO 2.x file of the turbine. Run a [modal analysis](01-first-run.md) of its blade and compare mass and frequencies with
   the published ones.
2. Check the BEM alone with a rigid rotor ([Python, ten lines](../reference/python-api.md#rotor-aerodynamics)). Compare thrust and power with a
   known operating point.
3. Copy the example and change, in both files, the blade file, `precone` and `hub_radius`; in `solid.yaml` also `omega` and
   `rotation_center`, in `fluid.yaml` the operating point.
4. Run a few steps with 8 divisions. Is the thrust of the first step close to that of step 2?
5. Then 20 divisions and the full duration, on a computer that can be left alone: the 15 MW blade needs about five hours for 60 s. Set
   `output.write_vtu: false` in `fluid.yaml` before, or it writes one set of fields per step.

Each program is one process with several threads. Limit the threads if you run several cases on one machine
([how](../reference/command-line.md)).

## Before you use a result

What was compared with OpenFAST is one rotor, at its rated point, in steady uniform wind, and there the *mean* loads and
deflections. Two points are important enough to repeat here:

- the structure is linear, so it misses part of the nose-down twist that comes with large bending. The blade then carries too much load: at the rated point of
  this rotor the thrust is 4.9 % and the tip flap deflection 9.7 % larger than in OpenFAST;
- the twist given to the BEM is that of the box between the shear webs. The bending of the thin trailing panel, outboard of 70 % of the radius, is left out,
  because linear theory gives it wrongly. Run the case again with `twist_estimator: flat_cut`, which includes it, to see how much it matters.

[Known limits](../theory/limits.md) gives the numbers and a checklist.

**CFD instead of BEM.** The structure side does not know who computes the force. An OpenFOAM participant can take the place of the BEM: it needs
its own preCICE configuration and the preCICE adapter. This has been used, not validated, and there is no example here.

Next: [Outputs](05-outputs.md).
