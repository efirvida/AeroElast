# Configuration reference

Every key of the input files, with its default as the code has it now.

- [Structure file](#structure-file): `aeroelast`, `aeroelast-fsi`
- [Aerodynamics file](#aerodynamics-file): `aeroelast-bem-fsi`
- [preCICE file](#precice-file)
- [Mesh generators](#mesh-generators), used by both
- [Keys without effect](#keys-without-effect)

**How to read the tables**

- *Default*: the value used when the key is absent. *required* means that the case is refused or fails without it. `null` means
  "not set"; the text says what happens then.
- *Validated*: the value in the coupled run of the IEA 15 MW rotor on which the validation rests. A dash means that this run does
  not set the key, so the default applies or the key plays no part.
- *no effect*: the key is accepted, so that older files still load, and nothing reads it.

**Paths.** The blade file, the mesh file and the preCICE file are looked up relative to the input file. Output goes to the
directory you start the command from (`aeroelast-bem-fsi`: the directory of its input file). Start each command in the directory
of its case and the two are the same.

**Misspelled keys.** An unknown key is an error in `solver.rotor`, `solver.newmark`, `solver.damping`, `mesh.file`,
`mesh.export_parts` and in the `bem` block of the structure file. In the aerodynamics file it gives a warning and is listed in
`bem_unread_case_keys.json`. In every other block of the structure file, the parameters of the mesh generator included, it is ignored and
one warning at the start lists all such keys with their place. The `params` of a node set and the mesh parameters of the aerodynamics
file are not checked.

---

## Structure file

### `mesh`

| Key | Type | Default | Unit | Validated | Meaning |
|---|---|---|---|---|---|
| `mesh.source` | `file` or `generator` | required | | `generator` | where the mesh comes from |
| `mesh.file.path` | path | required with `file` | | — | mesh written by this code: `.h5`, `.hdf5`, `.pkl` |
| `mesh.file.format` | `auto`, `hdf5`, `pickle` | `auto` | | — | set it only when the extension misleads |
| `mesh.generator.type` | see [Mesh generators](#mesh-generators) | required with `generator` | | `GmshBladeMesh` | which generator |
| `mesh.generator.params` | mapping | `{}` | | | parameters of that generator |
| `mesh.renumber` | `rcm`, `simple` or null | `null` | | `rcm` | node order. `rcm` makes the factorisation faster and changes no result. Always use it for a blade |
| `mesh.output_file` | path | `null` | | — | also write the mesh. Format from the extension: `.vtk`, `.vtu`, `.msh`, `.inp`, `.h5`, `.obj`, `.stl` |
| `mesh.node_sets` | list | `null` | | — | extra node sets, see below |
| `mesh.export_parts.enabled` | bool | `false` | | — | write each blade of a `RotorMesh` to its own file |
| `mesh.export_parts.format` | extension | `stl` | | — | format of those files |
| `mesh.export_parts.output_dir` | path | `mesh_parts` | | — | their directory, relative to the input file |

Each entry of `mesh.node_sets`:

| Key | Type | Default | Meaning |
|---|---|---|---|
| `mesh.node_sets[].name` | string | required | name to use in boundary conditions, loads and coupling. An existing name is kept and the entry is skipped |
| `mesh.node_sets[].criteria_type` | `all`, `coordinate`, `box`, `distance`, `direction` | required | how nodes are chosen |
| `mesh.node_sets[].on_surface` | bool | `false` | keep only nodes on the surface |
| `mesh.node_sets[].params` | mapping | `null` | arguments of the criterion |

| Criterion | `params` |
|---|---|
| `all` | none |
| `coordinate` | `axis` (`x`, `y`, `z`), `value`, `mode` (`near`, `greater`, `less`; default `near`), `tol` (1e-6 m, for `near`) |
| `box` | `x_range`, `y_range`, `z_range`, each `[min, max]`; an absent one does not restrict |
| `distance` | `point`, `radius`, `mode` (`inside`, `outside`; default `inside`) |
| `direction` | `point`, `direction`, `method` (`axial` or `radial`; default `axial`), and `distance`, `range` or, for `radial`, `angle` in rad; `mode` as above |

### `material`

Leave the block out for a blade mesh: the laminates come from the blade file. If you write it, it replaces them.

| Key | Type | Default | Unit | Meaning |
|---|---|---|---|---|
| `material.type` | `isotropic`, `orthotropic` | `isotropic` | | |
| `material.name` | string | `Material` | | label |
| `material.E` | number or `[E1, E2, E3]` | required | Pa | Young's modulus |
| `material.nu` | number or `[nu12, nu23, nu31]` | required | | Poisson's ratio |
| `material.G` | `[G12, G23, G31]` | required for `orthotropic` | Pa | shear moduli |
| `material.rho` | number | required | kg/m³ | density |

### `elements`

| Key | Type | Default | Unit | Validated | Meaning |
|---|---|---|---|---|---|
| `elements.family` | `SHELL` | `SHELL` | | `SHELL` | the only family. `PLANE`, found in old files, is refused: a flat shell loaded in its own plane is in plane stress |
| `elements.thickness` | number | `null` | m | — | shell thickness; needed for `SHELL` with a `material` block |
| `elements.span_direction` | vector | `[0, 0, 1]` for a blade or rotor mesh without `material`, `null` otherwise | | `[0, 0, 1]` | axis from which the fibre angles are measured. It turns with the cone |
| `elements.shear_correction` | number | `null` | | — | **no effect** on a solution. Used only when a uniform isotropic shell is exported to CalculiX (then 5/6 if null) |
| `elements.drilling_scale` | number | `null` | | — | **no effect** on a solution. As above (then 1.0 if null) |

### `solver`

| Key | Type | Default | Unit | Validated | Used by | Meaning |
|---|---|---|---|---|---|---|
| `solver.type` | see below | `LinearDynamicFSI` | | `LinearDynamicFSIRotor` | all | which analysis. Always write it |
| `solver.num_modes` | int | `6` | | — | `Modal` | number of modes. For a CalculiX export too |
| `solver.continuation_steps` | int | `null` = 8 | | — | `NonlinearStatic` | initial number of load steps. Use 16 to 32 for a blade |
| `solver.continuation_max_steps` | int | `null` = 64 | | — | `NonlinearStatic` | most load steps, halved ones included |
| `solver.diagnostics` | bool | `null` = false | | — | `NonlinearStatic` | one line per load step in the log |
| `solver.total_time` | number | `null` | s | — | `LinearDynamic` | end time. In a coupled run the preCICE file decides; a different value here only gives a warning |
| `solver.time_step` | number | `null` | s | — | `LinearDynamic` | time step; as above |
| `solver.use_critical_dt` | bool | `false` | | — | `LinearDynamic` | derive the step from the highest frequency |
| `solver.safety_factor` | number in (0, 1] | `0.8` | | — | `LinearDynamic` | factor on that step |
| `solver.stress_output_interval` | int ≥ 1 | `null` = 1 | windows | `50` | rotor | recover stresses every N time windows. Recovery can take longer than the solution; raise it for long runs. A checkpoint always has stresses |
| `solver.nl_initial_increment` | number | `null` | | — | CalculiX export | first increment of the nonlinear step in the `.inp` file |
| `solver.nl_min_increment` | number | `null` | | — | CalculiX export | smallest increment |
| `solver.nl_max_increment` | number | `null` | | — | CalculiX export | largest increment |
| `solver.nl_max_increments` | int | `null` | | — | CalculiX export | most increments |
| `solver.solver_type` | string | `auto` | | `direct` | none | **no effect**: every solver factorises directly. A warning unless `direct` or `auto` |
| `solver.atol` | number | `null` | | — | none | **no effect**, with a warning |
| `solver.rtol` | number | `null` | | — | none | **no effect**, with a warning |
| `solver.stol` | number | `null` | | — | none | **no effect**, with a warning |
| `solver.max_it` | int | `null` | | — | none | **no effect**, with a warning |
| `solver.continuation` | bool | `null` | | — | none | **no effect**, with a warning |
| `solver.diagnostics_every` | int | `null` | | — | none | **no effect**, with a warning |
| `solver.debug_interface` | bool | `false` | | — | none | **no effect**, with a warning |

| `solver.type` | Analysis | Status |
|---|---|---|
| `Modal` | natural frequencies and shapes | validated |
| `LinearStatic` | linear statics | validated |
| `NonlinearStatic` | statics with large rotations | validated on strips and beams, not on a blade |
| `LinearDynamicFSIRotor` | rotating blade coupled through preCICE | validated at one operating point with the BEM |
| `LinearDynamicFSIRotorCorotational` | another name for the same solver | as above |
| `LinearDynamicFSI` | non-rotating structure coupled through preCICE | available, not validated |
| `StressStiffenedDynamicFSI` | the same, stiffness updated with the stress | available, not validated |
| `BEMStandalone` | loads of the rigid rotor on a mesh | loads agree with the validated engine; see [Outputs](../user-guide/05-outputs.md#bemstandalone) |
| `LinearDynamic` | transient without coupling | constant loads applied suddenly; checked on a cantilever, not on a blade |
| `AeroFSI`, `BEMFSI` | aerodynamic participant from `aeroelast` | experimental; use `aeroelast-bem-fsi` |

When the file has a `bem` or an `aero` block and no `solver.type`, the type becomes `BEMFSI` or `AeroFSI`.

**From Python only.** The nonlinear static solver has the further options `scheme` (`newton`, the default, or `ul`), `newton_rtol`
(1e-5), `newton_etol` (1e-10) and `newton_max_it` (25). In a YAML file they are ignored, with a warning; see
[Python API](python-api.md#nonlinear-static).

#### `solver.newmark`

| Key | Type | Default | Validated | Meaning |
|---|---|---|---|---|
| `solver.newmark.beta` | number | `0.25` | `0.25` | 0.25 with gamma 0.5: average acceleration, stable for any step, no numerical damping |
| `solver.newmark.gamma` | number | `0.5` | `0.5` | above 0.5 it damps high frequencies and lowers the accuracy to first order |

#### `solver.damping`

For the coupled solvers and `LinearDynamic`. Rayleigh damping, $\mathbf C = \eta_k\mathbf K + \eta_m\mathbf M$. **Without this block a coupled run has no structural damping.** With it, and
without `eta_m` and `eta_k`, the two coefficients follow from a modal analysis at the start.

| Key | Type | Default | Unit | Validated | Meaning |
|---|---|---|---|---|---|
| `solver.damping.enabled` | bool | `true` | | `true` | `false`: no structural damping |
| `solver.damping.zeta` | number | `0.02` | | `0.03` | fraction of critical damping at both reference modes |
| `solver.damping.zeta_1` | number | `null` | | — | separate value at `mode_i` |
| `solver.damping.zeta_2` | number | `null` | | — | separate value at `mode_j` |
| `solver.damping.mode_i` | int | `1` | | `1` | first reference mode, counted from 1 |
| `solver.damping.mode_j` | int | `2` | | `2` | second reference mode |
| `solver.damping.num_modes` | int | `6` | | `10` | modes computed to find them |
| `solver.damping.eta_m` | number | `null` | 1/s | — | mass coefficient. Setting either coefficient switches the automatic choice off, and the other is then 0 |
| `solver.damping.eta_k` | number | `null` | s | — | stiffness coefficient |

#### `solver.rotor`

For `LinearDynamicFSIRotor`.

| Key | Type | Default | Unit | Validated | Meaning |
|---|---|---|---|---|---|
| `solver.rotor.omega` | number | `0.0` | rad/s | `0.7916813487046279` | rotor speed (7.56 rpm); the target of the ramp when there is one |
| `solver.rotor.omega_ramp_time` | number | `0.0` | s | `0` | linear rise from zero to `omega`; 0 = full speed from the start |
| `solver.rotor.n_blades` | int | `null` = 3, or 1 for a `RotorMesh` | | — | blades that the modelled structure stands for. Affects rotor power, `Cp`, `Ct` and `Cq` in the report, not the motion |
| `solver.rotor.rotation_axis` | vector | `[1, 0, 0]` | | `[0, 1, 0]` | rotor axis. **A blade mesh needs `[0, 1, 0]`; always write it** |
| `solver.rotor.rotation_center` | point | `[0, 0, 0]` | m | `[0, 0, -3.97]` | hub centre. The blade root is at z = 0, so write `[0, 0, -hub_radius]` |
| `solver.rotor.gravity` | vector | `[0, 0, -9.81]` | m/s² | `[0, 0, 0]` | in fixed axes. **On by default**; the validated run has no weight |
| `solver.rotor.moment_of_inertia` | number, `auto` or null | `null` | kg m² | `null` | null: prescribed speed. A number or `auto` (from the mesh): the speed follows from the torque of the *modelled* blade |
| `solver.rotor.shaft_torque` | number | `0.0` | N m | — | torque on the shaft in the free-speed case, positive with the rotation; a generator is negative |
| `solver.rotor.include_centrifugal` | bool | `true` | | `true` | centrifugal load |
| `solver.rotor.include_geometric_stiffness` | bool | `true` | | `true` | stiffening by centrifugal tension |
| `solver.rotor.include_spin_softening` | bool | `true` | | `true` | spin softening. `false` also removes the Coriolis term |
| `solver.rotor.include_coriolis` | bool | `true` | | `true` | Coriolis term |
| `solver.rotor.include_euler` | bool | `true` | | `true` | Euler force; zero at constant speed |
| `solver.rotor.force_ramp_time` | number | `0.0` | s | `0` | linear rise of the aerodynamic force; use it for a gentler start |
| `solver.rotor.force_max_magnitude` | number | `null` | N | — | upper limit of the aerodynamic force **on each node**; a safety net for CFD coupling. Leave it off: a limit that acts changes the result |
| `solver.rotor.send_omega_to_precice` | bool | `true` | | `true` | write the live speed. `false` writes the initial value in every window |
| `solver.rotor.send_velocity_to_precice` | bool | `null` = true | | — | write the structural velocity. Must agree with `bem.structural_velocity` and the preCICE file |
| `solver.rotor.velocity_write_data` | string | `Velocity` | | — | its preCICE name |
| `solver.rotor.omega_mesh_name` | string | `GlobalSolidMesh` | | — | preCICE mesh of one vertex that carries the rotor speed |
| `solver.rotor.omega_write_data` | string | `AngularVelocity` | | — | preCICE name of the rotor speed |
| `solver.rotor.omega_rebuild_rel_high` | number | `0.005` | | — | relative change of ω² that rebuilds the rotation-dependent matrices soon after a rebuild |
| `solver.rotor.omega_rebuild_rel_low` | number | `0.003` | | — | the same, later than ten steps after a rebuild |
| `solver.rotor.ksp_omega_threshold` | number | `1e-4` | rad/s | — | smallest speed used as the reference of those relative changes; keeps them finite near standstill |
| `solver.rotor.kg_update_interval` | int | `0` | windows | `0` | check the stress stiffness only every N windows; 0 = no such restriction |
| `solver.rotor.kg_use_deformed_coords` | bool | `false` | | `false` | stress stiffness on the deformed shape. Led to divergence in a test: leave it off |
| `solver.rotor.kg_deflection_rebuild_rel_high` | number | `0.01` | | — | rebuild threshold of that option |
| `solver.rotor.use_corotational_kt` | bool | `false` | | `false` | elastic tangent in corotated element axes; not validated |
| `solver.rotor.kt_coro_update_freq` | int | `1` | windows | `1` | how often that tangent is rebuilt |
| `solver.rotor.radius` | number | `null` | m | — | rotor radius at the start; null = measured on the mesh. The coefficients in the report always use the deformed radius |
| `solver.rotor.fluid_density` | number | `null` | kg/m³ | — | old place of `postprocess.fluid_density`; still read, with a warning |
| `solver.rotor.flow_velocity` | number | `null` | m/s | — | old place of `postprocess.flow_velocity`; still read, with a warning |
| `solver.rotor.force_jump_factor` | number | `1000.0` | | — | **no effect** |
| `solver.rotor.transform_displacement_to_inertial` | bool | `true` | | — | **no effect**: displacements are always sent in fixed axes |

### `boundary_conditions` and `loads`

| Key | Type | Default | Unit | Validated | Meaning |
|---|---|---|---|---|---|
| `boundary_conditions.dirichlet[].nodeset` | string | required | | `RootNodes` | nodes to fix |
| `boundary_conditions.dirichlet[].value` | number | `0.0` | m, rad | `0.0` | imposed displacement or rotation. Other than 0 only with `LinearStatic`; the other solvers stop with an error |
| `boundary_conditions.dirichlet[].components` | list | `null` | | — | what to fix: 0, 1, 2 the displacements along x, y, z; 3, 4, 5 the rotations about x, y, z. `null` = all of them |
| `boundary_conditions.body_forces[].value` | vector | required | m/s² | — | acceleration; multiplied by the density of the material. `[0, 0, -9.81]` is the weight. Static solvers and `LinearDynamic` only |
| `loads.nodal[].nodeset` | string | `null` | | — | the total is shared equally by the nodes of the set |
| `loads.nodal[].node` | int | `null` | | — | a single node instead. Give exactly one of the two |
| `loads.nodal[].value` | list | required | N, N m | — | `[Fx, Fy, Fz]`, or six values with moments for a shell. Static solvers and `LinearDynamic` only |

### `coupling`

| Key | Type | Default | Unit | Validated | Meaning |
|---|---|---|---|---|---|
| `coupling.participant` | string | required | | `Solid` | name in the preCICE file |
| `coupling.config_file` | path | required | | `precice-config.xml` | preCICE file |
| `coupling.coupling_mesh` | string | required | | `Solid-Mesh` | mesh this participant provides |
| `coupling.boundaries` | list | required | | `[allOuterShellNods]` | node sets of the wetted surface |
| `coupling.write_data` | string or list | `[Displacement]` | | `Displacement` | name of the displacement. Only the first name is used |
| `coupling.read_data` | string or list | `[Force]` | | `Force` | name of the force. Only the first name is used |
| `coupling.force_ramp_time` | number | `null` = 0 | s | — | force ramp of the **non-rotating** solvers. The rotor solver reads `solver.rotor.force_ramp_time` |
| `coupling.force_max_cap` | number | `null` | N | — | **no effect** |

`coupling_mesh`, `write_data` and `read_data` may also stand in a block `coupling.interface`.

### `output`

| Key | Type | Default | Unit | Validated | Meaning |
|---|---|---|---|---|---|
| `output.folder` | path | `results` | | `results` | output directory; for static cases the name of the `.h5` file |
| `output.write_interval` | number | `0.0` | s | `2.0` | time between checkpoints (fields and restart data); 0 = none. Use a multiple of the time step |
| `output.start_from` | `startTime`, `latestTime`, `firstTime` | `startTime` | | `startTime` | `startTime`: from rest; `latestTime`: from the last checkpoint; `firstTime`: from rest, at the time of the first checkpoint. See [Restart](../user-guide/05-outputs.md#restart) |
| `output.start_time` | number | `0.0` | s | — | time label of a start from rest |
| `output.save_deformed_mesh` | bool | `true` | | `false` | write the deformed mesh with each checkpoint, for other programs. A restart does not read it |
| `output.deformed_mesh_scale` | number | `1.0` | | — | factor on the displacement in the checkpoint geometry. Display only: leave it at 1 |
| `output.write_initial_state` | bool | `true` | | — | checkpoint at t = 0 of `LinearDynamic`; the coupled solvers write none |
| `output.write_vtk` | bool | `true` | | `true` | **no effect** |
| `output.vtk_file` | path | `null` | | — | **no effect** |

### `postprocess`

| Key | Type | Default | Unit | Validated | Meaning |
|---|---|---|---|---|---|
| `postprocess.fluid_density` | number | `null` = 1.225 | kg/m³ | `1.225` | only for `Cp`, `Cq`, `Ct` of the rotor report |
| `postprocess.flow_velocity` | number | `null` = 1.0 | m/s | `10.59` | the same. **Without it the coefficients are meaningless** |
| `postprocess.watchpoint_file` | path | `null` | | — | preCICE watch-point file to plot at the end |
| `postprocess.plots` | mapping | `null` | | — | `displacement: file.png` and `force: file.png`, from that file |

`fluid_density` and `flow_velocity` may also stand in a top-level block `performance`; the validated run does this.
`postprocess.watchpoint_files` is filled from the preCICE file and is not read from YAML.

### `bem` in the structure file

The structure of a coupled run reads three keys. They must be the same as in the aerodynamics file.

| Key | Type | Default | Unit | Validated | Meaning |
|---|---|---|---|---|---|
| `bem.precone` | number | `0.0` | deg | `-4.0` | cone of the blade, negative = tip upwind. Single-blade meshes only |
| `bem.hub_radius` | number | `0.0` | m | `3.97` | the cone turns about `[0, 0, -hub_radius]`. Required, above zero, with a precone |
| `bem.cone_structure` | bool | `true` | | `true` | `false`: straight structure, precone in the aerodynamics only |

The block accepts all the keys of a rotor. The others matter only for `BEMStandalone`, and have the defaults of the
[aerodynamics file](#bem), with these differences:

| Key | Default | Note |
|---|---|---|
| `bem.wind_speed` | `null` | required for `BEMStandalone` |
| `bem.omega` | `0.0` | a number in **rpm** here; in the aerodynamics file it is in rad/s |
| `bem.polar_source` | `yaml` | **no effect** |
| `bem.include_pitching_moment` | `true` | **no effect**: the moment is always applied |

---

## Aerodynamics file

### Top level, `mesh` and `output`

| Key | Type | Default | Unit | Validated | Meaning |
|---|---|---|---|---|---|
| `participant` | string | `Fluid` | | `Fluid` | name in the preCICE file |
| `config_file` | path | `precice-config.xml` | | `precice-config.xml` | preCICE file |
| `coupling_mesh` | string | `Fluid-Mesh` | | `Fluid-Mesh` | mesh this participant provides |
| `displacement_data` | string | `Displacement` | | `Displacement` | preCICE name |
| `velocity_data` | string | `Velocity` | | — | preCICE name |
| `force_data` | string | `Force` | | — | preCICE name |
| `blade_file` | path | required | | IEA 15 MW | windIO file with chord, twist, aerofoils and polars |
| `mesh.source` | `generator`, `file` | `generator` | | `generator` | as in the structure file |
| `mesh.file.path` | path | required with `file` | | — | mesh written by this code. A precone is applied to it too, so save the straight blade |
| `mesh.file.format` | string | `auto` | | — | |
| `mesh.generator.type` | string | `BladeMesh` | | `GmshBladeMesh` | |
| `mesh.generator.params` | mapping | `{}` | | | the same as in the structure file |
| `mesh.generator.coupling_node_set` | string | `null` | | `allOuterShellNods` | keep only these nodes. Without it the shear webs also receive load |
| `mesh.output_file` | path | `null` | | — | write the mesh |
| `mesh.export_parts.enabled` | bool | `false` | | — | as in the structure file |
| `mesh.export_parts.format` | string | `stl` | | — | |
| `mesh.export_parts.output_dir` | path | `mesh_parts` | | — | |
| `output.folder` | path | `bem_fsi_results` | | `bem_fsi_results` | output directory |
| `output.log_interval` | int | `10` | windows | `100` | time windows between summary lines in the log |
| `output.write_vtu` | bool | `true` | | `false` | ParaView files in **every** time window. Set `false` for long runs; the CSV files are always written |

### `bem`

**Operating point and rotor**

| Key | Type | Default | Unit | Validated | Meaning |
|---|---|---|---|---|---|
| `bem.wind_speed` | number | required | m/s | `10.59` | at hub height, constant in time |
| `bem.shear_exp` | number | `0.2` | | `0.0` | power-law exponent. **The default is sheared wind**; 0 = uniform |
| `bem.pitch` | number | `0.0` | deg | `0.0` | collective pitch, positive to feather. It does not turn the structure |
| `bem.yaw` | number | `0.0` | deg | `0.0` | |
| `bem.tilt` | number | `0.0` | deg | `-6.0` | negative = rotor facing up, for an upwind machine |
| `bem.precone` | number | `0.0` | deg | `-4.0` | negative = tip upwind |
| `bem.cone_structure` | bool | `true` | | `true` | the coupling mesh is coned too. The same as in the structure file |
| `bem.hub_radius` | number | `0.0` | m | `3.97` | centre of the cone, `[0, 0, -hub_radius]`. The same as in the structure file. The *radii* of the aerodynamics come from the hub diameter in the blade file, not from this key; a different value gives a warning |
| `bem.hub_height` | number | `150.0` | m | `150.0` | matters only with shear |
| `bem.n_blades` | int | `3` | | `3` | **not used**: the number of blades is read from the blade file. A different value gives a warning |
| `bem.azimuth` | number | `0.0` | deg | — | azimuth of the modelled blade when the rotor angle is zero; 0 = up |
| `bem.air_density` | number | `1.225` | kg/m³ | `1.225` | |
| `bem.dynamic_viscosity` | number | `1.81206e-05` | Pa s | `1.81206e-05` | for the Reynolds number |

**Rotor speed.** `bem.omega` is a block for a spinning rotor. A plain number (rad/s) is accepted only when it is 0, a parked rotor.

| Key | Type | Default | Unit | Validated | Meaning |
|---|---|---|---|---|---|
| `bem.omega` | block or number | `0.0` | rad/s | block | |
| `bem.omega.initial` | number | `0.0` | rad/s | `0.7916813487046279` | until the first value arrives |
| `bem.omega.mesh` | string | `null` | | `GlobalFluidMesh` | one-point preCICE mesh. Required for a spinning rotor |
| `bem.omega.data` | string | `AngularVelocity` | | `AngularVelocity` | preCICE name of the speed |
| `bem.omega.theta_data` | string | `Theta` | | — | preCICE name of the rotor angle |
| `bem.omega.vertex` | point | `[0, 0, 0]` | m | `[0, 0, 0]` | position of that point; any value with nearest-neighbour mapping |

**Deformation seen by the aerodynamics.** All on for two-way coupling. For one-way coupling set the first five to `false`; see
[One-way coupling](../user-guide/04-rotor-with-bem.md#one-way-coupling).

| Key | Type | Default | Validated | Meaning |
|---|---|---|---|---|
| `bem.deformed_twist` | bool | `true` | `true` | elastic twist |
| `bem.deformed_radius` | bool | `true` | `true` | spanwise position, with the shortening due to bending |
| `bem.deformed_precurve` | bool | `true` | `true` | flapwise deflection of the axis |
| `bem.deformed_presweep` | bool | `true` | `true` | edgewise deflection. `false` also removes the sweep of the undeformed blade |
| `bem.structural_velocity` | bool | `true` | — | wind relative to the moving blade: the aerodynamic damping. Needs `Velocity` in the preCICE file |
| `bem.twist_estimator` | `box_cut`, `flat_cut`, `ring`, `box_skin` | `box_cut` | `box_cut` | how the section rotation is read from the shell. Without a box in the mesh the default becomes `flat_cut`, with a warning. Compare with `flat_cut` to see how much the trailing panel matters. [Theory](../theory/aerodynamics.md#section-rotation) |
| `bem.twist_feedback_scale` | number | `1.0` | — | factor on the elastic twist. A diagnostic: only 1 is physical |
| `bem.deformed_load_direction` | bool | `false` | — | the load turns with the deformed axis. Needs `deformed_precurve` |
| `bem.deformed_moment_axis` | bool | `false` | — | the pitching moment acts about the axis the load is normal to |
| `bem.wall_flow_realisation` | bool | `false` | `false` | pitching moment as shear flow around the section instead of the smallest nodal forces. Not understood in coupled runs: leave it off |

**Directions**

| Key | Type | Default | Validated | Meaning |
|---|---|---|---|---|
| `bem.span_direction` | vector | `[0, 0, 1]` | `[0, 0, 1]` | root to tip of the straight blade; the cone is added by the code |
| `bem.normal_direction` | vector | `[0, 1, 0]` | `[0, 1, 0]` | downwind |
| `bem.tangential_direction` | vector | `null` | — | null = derived from the other two |
| `bem.rotation_axis` | vector | `[0, 1, 0]` | — | rotor axis; the same as `solver.rotor.rotation_axis` |
| `bem.partner_frame` | `inertial` | `inertial` | — | the only value: data cross the interface in fixed axes |

**Polars.** Used only for aerofoils without a polar in the blade file.

| Key | Type | Default | Validated | Meaning |
|---|---|---|---|---|
| `bem.default_re` | number | `10000000.0` | `10000000.0` | Reynolds number |
| `bem.neuralfoil_model` | string | `large` | `large` | size of the NeuralFoil network |
| `bem.viterna_ar` | number | `17.0` | `17.0` | aspect ratio in the Viterna extension to all angles |
| `bem.viterna_confidence_threshold` | number | `0.5` | `0.5` | NeuralFoil values below this confidence are replaced by the extension |

---

## preCICE file

The full format is in the [preCICE documentation](https://precice.org/configuration-overview.html). These settings decide whether
a run is right; the [example](../../examples/rotor_bem_coupled/precice-config.xml) shows them in place.

| Setting | Validated | Meaning and when to change it |
|---|---|---|
| `time-window-size` | `1e-2` s | also the time step of the structure |
| `max-time` | `60` s | duration of this run. After a restart it counts from the restart |
| coupling scheme | `parallel-implicit` | an explicit scheme leaves the error of each step in the solution |
| `max-iterations` | `30` | a window that reaches it is **accepted**, not refused: check the iterations log |
| `relative-convergence-measure` | `1e-6` on `Displacement` and on `Force` | keep both |
| acceleration | `IQN-ILS` on `Displacement` | |
| `initial-relaxation` | `0.5` | lower it if the first windows diverge |
| `max-used-iterations` | `20` | |
| `time-windows-reused` | `0` | above 0 saves iterations, but one bad window can spoil the next |
| `filter` | `QR2`, limit `1e-2` | |
| mapping of `Force` | `nearest-neighbor`, `conservative` | exact when both meshes are the same. For different meshes use a radial basis function mapping |
| mapping of motions | `nearest-neighbor`, `consistent` | as above |
| `Velocity` | exchanged | required by `bem.structural_velocity: true` |
| `AngularVelocity`, `Theta` | exchanged with `initialize="true"` | required for a spinning rotor |
| `GlobalSolidMesh`, `GlobalFluidMesh` | one point each | the first name is fixed in the rotor solver, the second is `bem.omega.mesh` |
| `m2n:sockets` | `exchange-directory="."` | both participants must reach the same directory |
| `watch-point` | at the tip | time history of one node; a cheap way to follow the run |

---

## Mesh generators

The parameters go into `mesh.generator.params`.

### `GmshBladeMesh`

One blade from a windIO 2.x file. The recommended generator.

| Key | Type | Default | Unit | Validated | Meaning |
|---|---|---|---|---|---|
| `GmshBladeMesh.yaml_file` | path | required | | IEA 15 MW | blade file |
| `GmshBladeMesh.chord_divisions` | number ≥ 4 | `null` | | `20` | elements along the local chord. Give this or `element_size`; without either the case is refused |
| `GmshBladeMesh.element_size` | number | `null` | m | — | uniform size instead. Not used when `chord_divisions` is given |
| `GmshBladeMesh.span_aspect` | number | `1.0` | | `1.0` | spanwise over chordwise size. 2 was rejected by the mesh quality check on the 15 MW blade |
| `GmshBladeMesh.h_range` | `[min, max]` | `[0.05, 0.25]` | m | `[0.05, 0.25]` | limits of the size with `element_size`. Not used with `chord_divisions` |
| `GmshBladeMesh.skin_reference` | `mid`, `oml` | `mid` | | `mid` | shell on the middle of the laminate, or on the outer surface |
| `GmshBladeMesh.web_min_thickness` | number or null | `0.001` | m | `0.001` | least laminate thickness at the free end of a shear web; null = as in the blade file. Built from Python, the class has no floor |
| `GmshBladeMesh.tip_cap` | bool | `true` | | — | close the open tip |
| `GmshBladeMesh.min_band_elements` | int | `2` | | — | least number of elements across a material band |
| `GmshBladeMesh.min_band_fraction` | number or null | `1.0` | | — | bands narrower than this fraction of the element size are exempt; null = none is |
| `GmshBladeMesh.eta_bounds` | `[lo, hi]` | `[0, 1]` | | — | mesh only this part of the span |

### `BladeMesh`

The same mesher under an older name. It takes `yaml_file`, `chord_divisions`, `element_size`, `span_aspect`, `h_range`,
`min_band_elements`, `min_band_fraction`, `skin_reference` (default `mid` in a case file) and `include_webs`, and in the structure file
also `tip_cap`. Two differences: without a size it builds 20 divisions, and it has no `web_min_thickness`.

| Key | Type | Default | Meaning |
|---|---|---|---|
| `BladeMesh.yaml_file` | path | required | blade file |
| `BladeMesh.element_size` | number | `null` | without a size: 20 divisions |
| `BladeMesh.chord_divisions` | number | `null` | |
| `BladeMesh.span_aspect` | number | `null` = 1 | |
| `BladeMesh.skin_reference` | `mid`, `oml` | `mid` | |
| `BladeMesh.tip_cap` | bool | `true` | |

### `RotorMesh`

All the blades, straight. A precone cannot be applied to it. Its shell lies on the **outer** surface of the skin: it has no
`skin_reference`.

| Key | Type | Default | Unit | Meaning |
|---|---|---|---|---|
| `RotorMesh.yaml_file` | path | required | | blade file |
| `RotorMesh.n_blades` | int | `3` | | |
| `RotorMesh.hub_radius` | number | `null` | m | null = from the blade file |
| `RotorMesh.element_size` | number | `null` | m | without a size: 20 divisions |
| `RotorMesh.chord_divisions` | number | `null` | | |
| `RotorMesh.span_aspect` | number | `null` = 1 | | |

Also accepted: `hub_diameter`, `rotor_diameter` (other ways to give the hub radius) and `include_webs`.

### Simple shapes

| Key | Type | Default | Unit | Meaning |
|---|---|---|---|---|
| `SquareShapeMesh.width` | number | required | m | rectangle in the xy plane, centred on x = 0, from y = 0 |
| `SquareShapeMesh.height` | number | required | m | |
| `SquareShapeMesh.nx` | int | required | | elements along x |
| `SquareShapeMesh.ny` | int | required | | elements along y |
| `SquareShapeMesh.quadratic` | bool | `false` | | not for shells: it stops with an error |
| `SquareShapeMesh.triangular` | bool | `false` | | |
| `BoxSurfaceMesh.center` | point | required | m | surface of a box |
| `BoxSurfaceMesh.dims` | vector | required | m | |
| `BoxSurfaceMesh.nx` | int | required | | |
| `BoxSurfaceMesh.ny` | int | required | | |
| `BoxSurfaceMesh.nz` | int | required | | |
| `BoxSurfaceMesh.quadratic` | bool | `false` | | as above |
| `BoxSurfaceMesh.triangular` | bool | `false` | | |
| `MultiFlapMesh.n_flaps` | int | required | | flaps on a common base, in the xy plane |
| `MultiFlapMesh.flap_width` | number | required | m | |
| `MultiFlapMesh.flap_height` | number | required | m | |
| `MultiFlapMesh.x_spacing` | number | required | m | |
| `MultiFlapMesh.base_height` | number | `0.05` | m | |
| `MultiFlapMesh.nx_flap` | int | `4` | | |
| `MultiFlapMesh.ny_flap` | int | `20` | | |
| `MultiFlapMesh.nx_base_segment` | int | `10` | | |
| `MultiFlapMesh.ny_base` | int | `2` | | |
| `MultiFlapMesh.quadratic` | bool | `false` | | as above |

The node sets of each generator are listed in [Meshes](../user-guide/02-meshes.md#node-sets).

---

## Keys without effect

| File | Keys | What you see |
|---|---|---|
| structure | `solver.atol`, `rtol`, `stol`, `max_it`, `continuation`, `diagnostics_every`, `debug_interface`, `solver_type` | one warning that names them |
| structure | `solver.rotor.force_jump_factor`, `solver.rotor.transform_displacement_to_inertial` | nothing |
| structure | `coupling.force_max_cap`, `output.write_vtk`, `output.vtk_file` | nothing |
| structure | `mesh.generator.coupling_node_set` | nothing; the wetted surface is `coupling.boundaries` |
| structure | `elements.shear_correction`, `elements.drilling_scale`, `solver.nl_*` | nothing; used by the CalculiX export only |
| structure | `bem.polar_source`, `bem.include_pitching_moment` | nothing |
| aerodynamics, `BEMStandalone` | `bem.n_blades` | a warning when it differs from the blade file, which decides |
| aerodynamics | any key that is not listed on this page, for example `bem.include_pitching_moment` | a warning, and `bem_unread_case_keys.json` |

**Refused.** These keys and values existed once and stop the program with an explanation: solver type `LinearDynamicFSIRotorInertial`;
`solver.probes`; `solver.rotor.precice_displacement_mode`; `solver.rotor.kg_deflection_rebuild_rel_low`; blade files in windIO 1.x or
Excel format; the mesh parameters `n_samples`, `airfoil_spacing`, `span_grading`, `airfoil_dir`, `refine_tip`, `max_bay_length` and
`laminate_per_row` of `BladeMesh`.
