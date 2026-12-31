# IEA 15 MW rotor coupled to a BEM

One blade of the rotor, modelled with shells, turns at 7.56 rpm in a uniform wind of 10.59 m/s, its rated point. A blade element
momentum (BEM) model computes the load on the *deformed* blade, and the two programs repeat every time step until they agree.

| File | |
|---|---|
| [`solid.yaml`](solid.yaml) | structure: mesh, rotation, damping, output |
| [`fluid.yaml`](fluid.yaml) | aerodynamics: wind, rotor geometry, what is fed back |
| [`precice-config.xml`](precice-config.xml) | exchange, time step, convergence |
| [`run.sh`](run.sh) | starts both programs and waits |
| [`clean.sh`](clean.sh) | deletes the output |

You need `pyprecice` and CCBlade; see the [installation page](../../docs/getting-started/installation.md).

## Run

```bash
cd examples/rotor_bem_coupled
./run.sh
```

It takes about three minutes: one for the meshes and two for 20 time steps of 0.01 s. From another terminal, `tail -f fluid.log`
shows one line per time step. When `run.sh` ends well it prints

```text
Finished. See results/, bem_fsi_results/ and precice-Solid-iterations.log
```

## What you should see

`bem_fsi_results/bem_report.csv` has one row per time step, for the whole rotor:

| Time, s | Thrust, MN | Torque, MN m | Tip deflection downwind, m | Thrust with 20 divisions, MN | Tip deflection with 20 divisions, m |
|---:|---:|---:|---:|---:|---:|
| 0.01 | 2.386 | 17.33 | 0.011 | 2.384 | 0.011 |
| 0.10 | 1.311 | 5.34 | 0.795 | 1.308 | 0.794 |
| 0.20 | 0.909 | 3.71 | 1.812 | 0.909 | 1.803 |

**Why does the thrust fall by more than half?** The run starts with a blade at rest and the full load on it. The blade is thrown
downwind, at 10 m/s at the tip after 0.2 s, so the outer part moves almost as fast as the wind and has little load. This is a
numerical start-up, not a physical one. In the long run described below the blade swings out and settles within about ten seconds.

**Did it converge?** The fourth column of `precice-Solid-iterations.log`, `Convergence`, must be 1. Here it is in all 20 steps, after 8
to 22 iterations.

**Warnings about "CCBlade root search failed"** are expected in this run. In the first second some tip sections see a wind for
which the BEM equation has no solution. They are listed in `bem_root_failures.csv`. In the long run the last entry is at 0.52 s; an entry
in the time you analyse would be a reason to stop and look.

To look at the blade, open `results/results.pvd` (the deformed structure, with stresses) or `bem_fsi_results/results.pvd` (the forces)
in ParaView.

## From the example to the validated run

This example is too coarse and too short for results. Two settings lead to the configuration that was compared with OpenFAST:

| File | Line | Example | Validated |
|---|---|---|---|
| `solid.yaml` **and** `fluid.yaml` | `chord_divisions` | 8 | 20 |
| `precice-config.xml` | `max-time` | 0.2 | 60 |

Three more keep the output small: `write_interval: 2.0` in `solid.yaml`, `write_vtu: false` and `log_interval: 100` in
`fluid.yaml`.

That run takes four to five hours on one node of a cluster. Its loads and deflections become steady: 2.29 MN thrust, 19.5 MN m torque
and 15.0 m tip deflection in the BEM report at 60 s. How far these values can be trusted is the subject of [Known limits](../../docs/theory/limits.md); read it
before you use them.

## If it does not run

| Symptom | Cause |
|---|---|
| `results/ or bem_fsi_results/ exists` | output of an earlier run. Keep it elsewhere, or run `./clean.sh` |
| one log stops at "Setting up primary communication" | the other program has failed or is still meshing: read its log |
| `No module named 'ccblade'` or `'precice'` | not installed |
| a run uses all the cores | set `OMP_NUM_THREADS`, `RAYON_NUM_THREADS` and `OPENBLAS_NUM_THREADS` |

More in [Troubleshooting](../../docs/user-guide/06-troubleshooting.md). The full explanation of the case is in
[Rotor with BEM](../../docs/user-guide/04-rotor-with-bem.md).
