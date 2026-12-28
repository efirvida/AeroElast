# 5. Outputs

- [Where files go](#where-files-go)
- [Static analysis](#static-analysis)
- [Modal analysis](#modal-analysis)
- [Coupled run: structure](#coupled-run-structure)
- [Coupled run: aerodynamics](#coupled-run-aerodynamics)
- [One blade or the rotor?](#one-blade-or-the-rotor)
- [preCICE files](#precice-files)
- [ParaView](#paraview)
- [Restart](#restart)

## Where files go

Into the directory where you start the command. `output.folder` is relative to it. (`aeroelast-bem-fsi` first changes to the
directory of its input file.)

**The report files of a coupled run are appended to, never replaced.** A second run in the same directory continues the old table. Move or
delete the old output first; `run.sh` of the example refuses to start otherwise.

## Static analysis

| File | Content |
|---|---|
| `static_tip_displacement.csv` | the node with the largest $z$: `node_id`, position `x,y,z` and displacement `ux,uy,uz` in m |
| `<output.folder>.h5` | all nodes: `nodes`, (N, 3) in m; `displacements`, 6 N values |

```python
import h5py

with h5py.File("static_results.h5") as f:
    x = f["nodes"][:]
    u = f["displacements"][:].reshape(-1, 6)   # ux, uy, uz [m], rotations [rad]
```

There is no ParaView file; [write one from Python](../reference/python-api.md#stress-and-paraview-output).

## Modal analysis

| File | Content |
|---|---|
| `modal_frequencies.csv` | `mode`, `frequency_hz`, `period_s`, `omega_rad_s`, and `eff_mass_…_pct`: share of the free mass moving in x, y, z and turning about the axes through the origin, in % |
| `modal_modes.npy` | array (degrees of freedom, modes), six per node |
| `modal_results/mode_01.vtu`, … | shapes, scaled so that the largest displacement is 1: `U`, its components, rotations |
| `modal_results/modal_results.pvd` | all shapes in one file; the "time" is the frequency |

## Coupled run: structure

In `output.folder` (`results` by default). Displacements and velocities are in the axes that **turn with the blade**.

### `rotor_performance.csv`

One row per time step.

| Column | Unit | Refers to |
|---|---|---|
| `Time [s]`, `Angle [deg]`, `Speed [RPM]`, `Omega [rad/s]`, `Alpha [rad/s2]` | | rotor angle since the start, speed, acceleration |
| `Aero Thrust [N]` | N | **modelled blade** |
| `Aero Torque [Nm]` | N m | **modelled blade**, positive when the wind drives it |
| `Inertial Torque [Nm]`, `Gravity Torque [Nm]`, `Total Torque [Nm]` | N m | modelled blade |
| `Non-Aero Torque [Nm]` | N m | total minus aerodynamic |
| `Aero Power [W]`, `Total Power [W]` | W | **modelled blade**; repeated as `… Single Blade [W]` |
| `Aero Power Rotor Equivalent [W]`, `Total Power Rotor Equivalent [W]` | W | **rotor**: sum of the blades, each at its own azimuth |
| `Blade Count [-]` | | blades in that sum, `solver.rotor.n_blades` |
| `Structural Efficiency` | | opposing torque over aerodynamic torque, between 0 and 1 |
| `Cp`, `Cq`, `Ct`, `TSR` | | **rotor**; need `postprocess.flow_velocity` and `fluid_density` |
| `Aero Torque X/Y/Z [Nm]`, `Total Torque X/Y/Z [Nm]` | N m | modelled blade, fixed axes |
| `Max Displacement [m]`, `Deformed Radius [m]` | m | largest nodal displacement; largest distance from the rotor axis |

### `structural_report.csv`

One row per time step, for the modelled structure.

| Column | Unit | Meaning |
|---|---|---|
| `Time [s]`, `TimeStep` | s | |
| `Max Disp [m]`, `Max Disp X/Y/Z [m]` | m | the largest nodal displacement and its components |
| `Max Disp Node`, `Max Disp Pos (x;y;z)` | m | where. The node can change from row to row: this is not a time history of the tip |
| `Max Vel [m/s]`, `Max Acc [m/s2]` | | largest nodal values, without the rotation |
| `VonMises TOP/MID/BOT [Pa]`, `… Node` | Pa | largest value on the outer, middle and inner face of the wall |
| `Sigma1 TOP [Pa]`, `Sigma1 TOP Node` | Pa | largest principal stress there |
| `Applied Force [N]` | N | norm of all nodal forces taken together, **not** their resultant |

**Stress columns contain 0, and node -1, in the steps without stress recovery.** With `stress_output_interval: 50` only every fiftieth row
has values. Drop the rows with node -1 before you plot.

### Checkpoints: `<time>/`

Every `output.write_interval` seconds.

| File | Content |
|---|---|
| `fields.vtu` | the deformed mesh with the fields below |
| `state.npz` | what a restart needs |
| `deformed_mesh.h5` | only with `save_deformed_mesh: true` |

| Field | Unit | Axes |
|---|---|---|
| `U`, `UX`, `UY`, `UZ`, `UMAG` | m | rotating |
| `ROT`, `ROTX`, … | rad | rotating |
| `VEL`, `ACC` | m/s, m/s² | rotating |
| `F_AERO`, `F_INERTIAL`, `F_GRAVITY`, `F_TOTAL` | N per node | **fixed** |
| `TOP_`, `MID_`, `BOT_` + `sigma_xx`, `sigma_yy`, `sigma_xy`, `von_mises`, `sigma_1`, `sigma_2`, `tau_max` | Pa | local axes of the element |
| the same + `epsilon_xx`, … | | strain, local axes |

`results.pvd` lists all checkpoints. `rotor_restart_state.csv` holds the rotor angle and speed of every step; keep it for a restart. The file
`interface_coords.csv`, next to the input file, lists the nodes of the coupling surface.

## Coupled run: aerodynamics

In `output.folder` of the fluid file (`bem_fsi_results` by default).

### `bem_report.csv`

One row per time step, **for the whole rotor**.

| Column | Unit | Meaning |
|---|---|---|
| `Time [s]`, `Step` | s | time since the start of *this* run |
| `Thrust [N]`, `Torque [N.m]`, `Power [W]` | | integrals of the BEM over all blades, averaged over the azimuth |
| `CT`, `CQ`, `CP` | | coefficients |
| `Mb [N.m]` | N m | bending moment at the root of one blade |
| `Max Disp [m]` | m | as received from the structure |
| `Tip Disp X/Y/Z [m]`, `Tip Disp Mag [m]` | m | displacement of the outermost node, rotating axes: x edgewise, y downwind, z outward |
| `Max Nodal Force [N]` | N | |

### `<time>/bem_sectional.csv`

Written in every time step. One row per blade station, for the modelled blade at its present azimuth.

| Column | Unit | Meaning |
|---|---|---|
| `r[m]` | m | radius on the deformed blade |
| `dr[m]` | m | width of the strip |
| `L_applied[m]` | m | length by which `Np` and `Tp` are multiplied to give the force. Use this one to integrate, not `dr` |
| `chord[m]`, `twist[deg]` | | twist including the elastic part |
| `Np[N/m]`, `Tp[N/m]` | N/m | load normal to the blade axis (downwind) and tangential (with the rotation) |
| `Mp[N.m/m]` | N m/m | pitching moment, nose-up |
| `alpha[deg]`, `cl`, `cd`, `cm`, `cn`, `ct` | | angle of attack and coefficients |
| `a`, `ap` | | axial and tangential induction |
| `W[m/s]`, `Re` | | relative wind speed, Reynolds number |

With `deformed_moment_axis: true` there are two more columns, `load_cone[deg]` and `moment_axis_cone[deg]`.

### Other files

| File | Content |
|---|---|
| `<time>/fields.vtu` | `Force` (N per node) and `Displacement` (m) on the undeformed blade, rotating axes |
| `<time>/bem_sections.vtu` | the columns of `bem_sectional.csv` as points along the blade, and the force of each strip |
| `results.pvd` | all `fields.vtu` |
| `bem_root_failures.csv` | sections and times for which the BEM found no solution. Only a header line: there were none |
| `bem_twist_estimator.json` | how the section twist was read from the shell, and which strips needed the fallback |
| `bem_unread_case_keys.json` | input keys that nothing reads. The file exists only if there are any |

The first three are written only with `write_vtu: true`, in **every** time step: about 1 MB each on the coarse example mesh, so 6000 steps
fill several gigabytes.

### `BEMStandalone`

Computes the loads of the rigid rotor once and puts them on the mesh, without preCICE. It writes `bem_global_loads.csv` (thrust, torque and power
of the rotor) and `bem_sectional_loads.csv` into `output.folder`. It then stops with the error `'MeshElement' object has no attribute
'connectivity'` while it writes the ParaView file. The two tables are complete and correct.

## One blade or the rotor?

| File | Thrust, torque, power | Coefficients |
|---|---|---|
| `bem_report.csv` | rotor | rotor |
| `rotor_performance.csv` | one blade, except the columns `Rotor Equivalent` | rotor |
| `structural_report.csv`, `fields.vtu` | one blade | |

Three times the blade thrust of `rotor_performance.csv` is close to the thrust of `bem_report.csv`, but not equal: 2.421 and 2.384 MN in the first step of
the example. The first is the sum of nodal forces on the blade at its present azimuth. The second is an integral of the BEM along the deformed
axis, averaged over the azimuth. Say which one you report, and compare like with like. [More on this](../theory/coupling.md#three-blades-from-one).

## preCICE files

| File | Content |
|---|---|
| `precice-Solid-iterations.log` | iterations of every time step; *Convergence* 1 = converged |
| `precice-Solid-convergence.log` | residual of every iteration |
| `precice-Solid-watchpoint-tip.log` | force (N on that node), displacement and velocity of one node, in **fixed** axes. For a rotating blade the edgewise and radial components mix as it turns |
| `precice-run/` | connection files; safe to delete when nothing runs |

## ParaView

Open `results/results.pvd` for the structure. The mesh is already deformed, so do not warp it. Colour it by `TOP_von_mises`, or by `U` with the
component *Y* for the flapwise deflection.

Open `bem_fsi_results/results.pvd` for the loads. This mesh is undeformed: apply *Warp By Vector* with `Displacement`. The filter *Glyph* with
`Force` shows the nodal forces. They are statically equivalent to the aerofoil load; they are not a pressure distribution.

## Restart

The structure can continue from its last checkpoint. The BEM has no memory and just continues with it.

1. Before the *first* run: set `write_interval` above 0 and `save_deformed_mesh: false` in `solid.yaml`.
2. Move `bem_fsi_results` elsewhere. The BEM counts time from zero in every run and would overwrite its folders.
3. In `solid.yaml` set `start_from: latestTime`. Leave `results/` where it is.
4. In `precice-config.xml` set `max-time` to the *remaining* time.
5. Start the two commands by hand; `run.sh` refuses to run on existing output.

The structure log then says `Restored from checkpoint at t = …`, and its reports continue at that time. In `bem_report.csv` of the second part add
the restart time to `Time [s]`.

> **With `save_deformed_mesh: true`, the default, a restart gives a wrong result.** The program takes the deformed mesh for the undeformed one
> and then adds the deformation again. In a test the thrust jumped by 25 % at the restart.

Next: [Troubleshooting](06-troubleshooting.md).
