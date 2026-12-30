# aeroelast-fsi CLI Reference

Command-line interface for running FEM shell FSI simulations coupled with
OpenFOAM via preCICE. All simulation parameters are defined in a single YAML file.

For mesh generation (`aeroelast mesh blade|rotor|hub|nacelle|tower|turbine`)
see [mesh-cli.md](mesh-cli.md).

## Installation

```bash
cd AeroElast
pip install -e .
```

This registers the `aeroelast-fsi` command globally.

---

## Quick Start

```bash
# 1. Generate a template configuration
aeroelast-fsi --template > simulation.yaml

# 2. Edit simulation.yaml with your parameters

# 3. Validate the configuration
aeroelast-fsi simulation.yaml --validate

# 4. Preview what will run (no execution)
aeroelast-fsi simulation.yaml --preview

# 5. Run the simulation
aeroelast-fsi simulation.yaml
```

---

## Command Reference

### Synopsis

```
aeroelast-fsi [config.yaml] [OPTIONS]
```

### Options

| Flag | Short | Description |
|------|-------|-------------|
| `config` | | Path to YAML configuration file (positional) |
| `--template` | `-t` | Print a complete template YAML to stdout |
| `--generator NAME` | `-g NAME` | Include a mesh generator template (`SquareShapeMesh`, `BoxSurfaceMesh`, `MultiFlapMesh`, `RotorMesh`) |
| `--list-generators` | | List available mesh generators with node set names |
| `--validate` | | Validate config syntax and semantics without running |
| `--preview` | `-p` | Print the parsed configuration tree and exit |
| `--view` | | Open interactive 3D mesh viewer |
| `--workdir DIR` | `-w DIR` | Set working directory (default: current directory) |
| `--verbose` | `-v` | Enable DEBUG-level logging |

### Usage Examples

```bash
# Print template with BoxSurfaceMesh generator example
aeroelast-fsi --template --generator BoxSurfaceMesh > simulation.yaml

# List generators and their default node sets
aeroelast-fsi --list-generators

# Validate config (exits 0 = valid, 1 = errors)
aeroelast-fsi simulation.yaml --validate

# Preview parsed config without running
aeroelast-fsi simulation.yaml --preview

# Run from a different working directory
aeroelast-fsi simulation.yaml --workdir /path/to/case/solid

# Verbose logging (DEBUG level)
aeroelast-fsi simulation.yaml -v

# Visualize mesh interactively
aeroelast-fsi simulation.yaml --view
```

---

## Configuration File Reference

The YAML configuration has 8 top-level sections. Required sections are marked
with **(R)**, optional with **(O)**.

```yaml
mesh:                  # (R) Mesh definition
material:              # (R) Material properties
elements:              # (R) Element type
solver:                # (R) Solver and time integration
boundary_conditions:   # (R) Dirichlet BCs
coupling:              # (O) preCICE FSI coupling — required for FSI solvers
output:                # (O) Checkpointing and restart
postprocess:           # (O) Automatic plot generation
```

---

### `mesh` — Mesh Configuration **(R)**

Loads a mesh from file or generates one programmatically.

#### From file (recommended for production)

```yaml
mesh:
  source: "file"
  file:
    path: "propeller_volumetric.h5"   # .h5, .hdf5, .pkl, .pickle
    format: "auto"                     # "auto" | "hdf5" | "pickle"
```

#### From generator (for testing / parametric studies)

```yaml
mesh:
  source: "generator"
  generator:
    type: "BoxSurfaceMesh"          # See generators table below
    params:
      center: [0, 5.0, 0]
      dims: [1.0, 10.0, 1.0]
      nx: 4
      ny: 20
      nz: 4
      quadratic: false
```

#### Common mesh options

```yaml
mesh:
  # ...source config above...

  renumber: "rcm"             # (O) Reverse Cuthill-McKee reordering — reduces solver bandwidth
  output_file: "mesh.vtk"    # (O) Write mesh to file (.vtk, .vtu, .msh, .inp, .h5, .obj, .stl)

  # (O) Create node sets from geometric criteria
  node_sets:
    - name: "coupling_surface"
      criteria_type: "all"
      on_surface: true

    - name: "fixed_base"
      criteria_type: "direction"
      params:
        point: [0, 0, 0]
        direction: [0, 1, 0]
        method: "radial"
        distance: 0.03
        mode: "inside"
```

#### Available Mesh Generators

| Generator | Description | Default Node Sets |
|-----------|-------------|-------------------|
| `SquareShapeMesh` | 2D rectangular mesh | `left`, `right`, `top`, `bottom`, `corners` |
| `BoxSurfaceMesh` | 3D box surface (shell) | `left`, `right`, `top`, `bottom`, `front`, `back` |
| `MultiFlapMesh` | Multiple flaps on a base strip | `bottom`, `flaps_left`, `flaps_right`, `flaps_top` |
| `RotorMesh` | Wind turbine rotor from blade YAML | `RootNodes_blade_N`, `allOuterShellNods_blade_N` |

#### Generator Parameters

<details>
<summary><b>SquareShapeMesh</b></summary>

```yaml
params:
  width: 0.1          # Width in X [m]
  height: 1.0         # Height in Y [m]
  nx: 4               # Elements in X
  ny: 26              # Elements in Y
  quadratic: true     # Quadratic elements (8/9-node quads)
  triangular: false   # Triangulate into triangles
```
</details>

<details>
<summary><b>BoxSurfaceMesh</b></summary>

```yaml
params:
  center: [0, 5.0, 0]       # Center [x, y, z]
  dims: [1.0, 10.0, 1.0]    # Dimensions [dx, dy, dz]
  nx: 5
  ny: 20
  nz: 5
  quadratic: false
  triangular: false
```
</details>

<details>
<summary><b>MultiFlapMesh</b></summary>

```yaml
params:
  n_flaps: 5
  flap_width: 0.1
  flap_height: 1.0
  x_spacing: 2.0
  base_height: 0.05
  nx_flap: 4
  ny_flap: 26
  nx_base_segment: 10
  ny_base: 2
  quadratic: true
```
</details>

<details>
<summary><b>RotorMesh</b></summary>

```yaml
params:
  yaml_file: "IEA-15-240-RWT.yaml"   # Path to blade YAML (relative to config)
  n_blades: 3
  hub_radius: null                     # null = use blade definition
  element_size: 0.25                   # Target element size [m]
  n_samples: 300                       # Airfoil discretization samples
```
</details>

#### Node Set Criteria Types

| Type | Description | Required `params` |
|------|-------------|-------------------|
| `"all"` | All nodes (use `on_surface: true` for surface only) | None |
| `"coordinate"` | Nodes matching coordinate criteria | `axis`, `value`, `tolerance` |
| `"box"` | Nodes inside a bounding box | `min`, `max` (3D points) |
| `"distance"` | Nodes within distance of a point | `point`, `distance` |
| `"direction"` | Nodes relative to a direction from a point | `point`, `direction`, `method`, `distance`, `mode` |

---

### `material` — Material Definition **(R)**

#### Isotropic material

```yaml
material:
  type: "isotropic"
  name: "Steel"
  E: 2.1e11        # Young's modulus [Pa]
  nu: 0.3          # Poisson's ratio [-]   (valid range: -1 < ν < 0.5)
  rho: 7850.0      # Density [kg/m³]
```

#### Orthotropic material

```yaml
material:
  type: "orthotropic"
  name: "CFRP"
  E: [1.4e11, 1.0e10, 1.0e10]          # [E1, E2, E3] [Pa]
  G: [5.0e9, 3.8e9, 5.0e9]             # [G12, G23, G31] [Pa]
  nu: [0.28, 0.40, 0.28]               # [ν12, ν23, ν31]
  rho: 1600.0
```

---

### `elements` — Element Configuration **(R)**

```yaml
elements:
  family: "PLANE"          # "PLANE" | "SHELL"
  # thickness: 0.001       # Required only for "SHELL"
  # span_direction: [0, 0, 1]  # Fibre reference axis of composite plies
```

`span_direction` orients composite plies along the blade span. For `BladeMesh`/`RotorMesh` cases
without a `material` section (composite from the blade YAML) it defaults to `[0, 0, 1]`; without
it the fibre would follow quad edge 0->1, which is chordwise on `BladeMesh` (about 90 deg from z).
Isotropic cases ignore it and keep it unset. Set it explicitly for a different span axis.

| Family | Description | Mesh Type |
|--------|-------------|-----------|
| `PLANE` | 2D plane stress/strain (quad/tri) | 2D |
| `SHELL` | 3D shell elements (requires `thickness`) | 3D surface |

---

### `solver` — Solver Configuration **(R)**

#### Solver types

| Type | Class | Description |
|------|-------|-------------|
| `LinearStatic` | `LinearStaticSolver` | Static analysis |
| `LinearDynamic` | `LinearDynamicSolver` | Transient dynamics (no coupling) — standalone, no preCICE |
| `LinearDynamicFSI` | `LinearDynamicFSISolver` | FSI with preCICE coupling |
| `LinearDynamicFSIRotor` | `LinearDynamicFSIRotorSolver` | FSI in rotating frame with inertial forces |

#### Basic solver configuration

```yaml
solver:
  type: "LinearDynamicFSI"
  total_time: 5.0           # Total simulation time [s]
  time_step: 0.001          # Time step [s]
  solver_type: "auto"       # "auto" | "direct" | "iterative"

  newmark:                  # (O) Newmark-β time integration
    beta: 0.25              # 0.25 = constant average acceleration (default)
    gamma: 0.5              # 0.5 = no numerical damping (default)

  damping:                  # (O) Rayleigh damping  C = η_k·K + η_m·M
    eta_m: 1.0e-4           # Mass proportional coefficient  [s⁻¹]
    eta_k: 1.0e-4           # Stiffness proportional coefficient  [s]

  use_critical_dt: false    # (O) Auto-calculate critical ∆t from mesh
  safety_factor: 0.8        # (O) Multiplier for critical ∆t
  debug_interface: false    # (O) Verbose preCICE data exchange logging
  stress_output_interval: 1 # (O) Rotor FSI: recover stresses every N preCICE windows (default 1; checkpoints still force it)
```

> **Note:** If `total_time` and `time_step` are omitted for FSI solvers, they are
> auto-read from the preCICE XML config (`<max-time>` and `<time-window-size>`).

#### Numerical damping (Newmark HHT-α)

For simulations with high-frequency oscillations, increase numerical damping:

```yaml
  newmark:
    beta: 0.3025     # (0.5 + γ)² / 4 — unconditionally stable
    gamma: 0.6       # > 0.5 introduces numerical dissipation
```

#### Rotor configuration

Required when `type: "LinearDynamicFSIRotor"`. Controls rotating reference frame
physics and omega dynamics.

```yaml
solver:
  type: "LinearDynamicFSIRotor"
  rotor:
    # --- Rotation kinematics ---
    omega: 158                  # Initial angular velocity [rad/s]
    rotation_axis: [0, 1, 0]   # Unit vector for rotation axis
    rotation_center: [0, 0, 0] # Center of rotation [m]

    # --- Ramp-up ---
    omega_ramp_time: 1.0e-3    # Linear ramp from 0 → omega [s] (0 = instantaneous)
    force_ramp_time: 1.0e-3    # Ramp for aerodynamic forces [s]

    # --- Inertial forces ---
    include_centrifugal: true          # Centrifugal stiffening
    include_coriolis: true             # Coriolis forces
    include_euler: true                # Euler forces (angular acceleration)
    include_geometric_stiffness: true  # Geometric stiffness (stress stiffening)
    include_spin_softening: true       # Spin softening effect
    gravity: [0.0, 0.0, -9.81]        # Gravity in global frame [m/s²]

    # --- Dynamic omega (computed from aerodynamic torque) ---
    moment_of_inertia: null   # null = constant omega
                              # "auto" = compute I from mesh, then update ω each step
                              # <float> = use given I [kg·m²]
    resistive_torque: 0.0     # Generator/brake torque [N·m]
                              # DEPRECATED: use shaft_torque instead.
                              # If both are set, shaft_torque takes precedence.
    shaft_torque: 0.0         # External shaft torque [N·m]
                              # Positive = drives rotation (e.g. motor)
                              # Negative = resists rotation (e.g. generator)

    # --- preCICE omega feedback ---
    send_omega_to_precice: true  # Write ω as "AngularVelocity" on GlobalSolidMesh
                                 # so CFD can update mesh rotation speed

    # --- preCICE interface velocity ---
    send_velocity_to_precice: true   # Default true: write the nodal structural velocity as
    velocity_write_data: "Velocity"  # "Velocity" on the coupling mesh (see below)

    # --- Displacement transform ---
    transform_displacement_to_inertial: true  # Convert rotating-frame displacements
                                              # to inertial frame for preCICE

    # --- Force limiting (stability) ---
    force_max_magnitude: null    # null = disabled. Max force per node [N]
    force_jump_factor: 1000.0    # Reject forces > factor × previous step

    # --- Aerodynamic estimates (initial force cap) ---
    fluid_density: 1.225     # [kg/m³]
    flow_velocity: 10.0      # [m/s]
    radius: null              # Rotor radius [m], null = auto from mesh
```

##### Omega Modes

The solver selects an omega provider based on the combination of `moment_of_inertia`
and `omega_ramp_time`:

| `moment_of_inertia` | `omega_ramp_time` | Behavior |
|----------------------|-------------------|----------|
| `null` | `0` | **ConstantOmega** — fixed ω throughout |
| `null` | `> 0` | **RampedOmega** — linear ramp 0 → ω, then constant |
| `"auto"` or `<float>` | `0` | **ComputedOmega** — ω updated from torque balance |
| `"auto"` or `<float>` | `> 0` | **RampedComputedOmega** — ramp, then torque-driven |

When `moment_of_inertia: "auto"`, the solver computes $I$ from the mesh mass
distribution around the rotation axis. Then at each time step:

$$\alpha = \frac{\tau_{aero} - \tau_{gen}}{I}, \quad \omega^{n+1} = \omega^n + \Delta t \cdot \alpha$$

When `send_omega_to_precice: true`, the computed $\omega$ is written as a scalar
`"AngularVelocity"` on a single-vertex mesh `"GlobalSolidMesh"` at the rotation
center. The CFD solver reads this to update overset mesh rotation. This is handled
internally — it does **not** need to be listed in `coupling.write_data`.

`send_velocity_to_precice` (default `true` for `LinearDynamicFSIRotor`, `false` for the
stress-stiffened solver) writes the interface velocity every sub-iteration.
The built-in BEM participant reads it with `bem.structural_velocity` (fluid yaml, default
`true`) and forms its inflow relative to the moving blade, which supplies the aerodynamic
damping of flap motion; without it the rated two-way blade does not reach a steady state.
The three places go together: the preCICE configuration must declare `Velocity`, use it in
both coupling meshes, write it from the solid, read it in the fluid and exchange it
Solid → Fluid, or preCICE fails at initialize. To switch the exchange off, set both keys
to `false` and remove the data from the preCICE configuration.

---

### `boundary_conditions` — Boundary Conditions **(R)**

```yaml
boundary_conditions:
  dirichlet:
    - nodeset: "base_nodes"     # Mesh node set name
      value: 0.0                # Prescribed displacement

    - nodeset: "symmetry_plane"
      value: 0.0
      components: [2]           # (O) Fix only Z-direction (DOF index 2)

  # (O) Distributed body forces
  body_forces:
    - value: [0, -9810, 0]      # Force per unit volume [N/m³]
```

The `nodeset` name must match either:
- A built-in node set from the mesh generator, or
- A node set created in `mesh.node_sets`

The `components` field selects specific DOFs:
- 2D (PLANE): `[0]` = X, `[1]` = Y
- 3D (SHELL): `[0]` = X, `[1]` = Y, `[2]` = Z

---

### `coupling` — preCICE FSI Coupling **(O)**

Required for `LinearDynamicFSI` and `LinearDynamicFSIRotor` solvers.

```yaml
coupling:
  participant: "Solid"                   # Participant name in precice-config.xml
  config_file: "../precice-config.xml"   # Path (relative to YAML file)
  coupling_mesh: "Solid-Mesh"            # Mesh name in preCICE config

  write_data:
    - "Displacement"
  read_data:
    - "Force"

  boundaries:                            # Node sets that form the coupling surface
    - "turbine"

  # (O) Force limiting for stability
  force_max_cap: 1.0e6           # Max force per node [N]
  force_ramp_time: 0.01          # Ramp time for forces [s]
```

> **Note:** The `AngularVelocity` data exchange (rotor → CFD) is handled internally
> by the solver when `rotor.send_omega_to_precice: true`. It does not appear here.

---

### `output` — Output & Checkpointing **(O)**

```yaml
output:
  folder: "results"              # Output directory
  write_interval: 1.0e-3        # Checkpoint interval [s] (0 = disabled)
  start_from: "startTime"       # "startTime" | "latestTime" (for restart)
  start_time: 0.0               # Initial time when start_from="startTime"
  deformed_mesh_scale: 1.0       # Scale factor for displacements in output
  save_deformed_mesh: true       # Save deformed mesh at each checkpoint
  write_vtk: true                # Write VTK files
  vtk_file: "mesh.vtk"           # VTK filename
  write_initial_state: true      # Write state at t=0
```

#### Restart from Checkpoint

To resume a simulation that was interrupted:

```yaml
output:
  start_from: "latestTime"      # Auto-find latest checkpoint in folder
  folder: "results"
```

The runner searches `output.folder` for the latest checkpoint and resumes from it.

---

### `postprocess` — Post-Processing **(O)**

```yaml
postprocess:
  watchpoint_file: "precice-Solid-watchpoint-Flap-Tip.log"

  plots:
    displacement: "displacement.png"
    force: "force.png"
```

If `watchpoint_file` is omitted but preCICE config has `<watch-point>` entries,
the runner auto-discovers watchpoint log files.

---

## Stress and Strain Post-Processing

Stress and strain fields are computed by `StressRecovery` after the solve and
written as VTU arrays in the output folder.  The following details are useful
when interpreting results or extending the pipeline.

### Voigt component layout

All stress/strain arrays use the standard 6-component Voigt notation:

| Index | Shell |
|-------|-------|
| 0 | σ_xx |
| 1 | σ_yy |
| 2 | σ_zz = 0 (plane stress) |
| 3 | τ_xy |
| 4 | τ_yz = 0 |
| 5 | τ_zx = 0 |

Shell elements use a plane-stress constitutive model; components at indices 2,
4, 5 are identically zero.

### Through-thickness location (shells)

The `location` parameter controls the evaluation point on the shell thickness:

| Value | z offset | Use case |
|-------|----------|----------|
| `MIDDLE` (default) | 0 | Membrane state |
| `TOP` | +h/2 | Maximum bending stress (compression side) |
| `BOTTOM` | −h/2 | Maximum bending stress (tension side) |

### BEM force projection mesh requirements

When using a BEM aerodynamic participant (`aeroelast-bem`), each BEM strip
must contain **at least two** coupling-mesh nodes.  A strip with a single node
cannot represent the aerodynamic pitching moment as a force couple; `M_strip` is
dropped and a `WARNING` is emitted.  To suppress the warning, refine the mesh
radially so that each BEM station spans at least two nodes.

### BEM geometry sign convention (`bem.precone`, `bem.tilt`)

Both keys follow the deck convention (OpenFAST `PreCone` / `ShftTilt`, windIO prebend): **negative = upwind**
(IEA 15 MW: `precone: -4`, `tilt: -6`). Write them that way; the BEM engine converts to CCBlade's own frame
(`x` downwind: positive = upwind) at its single hand-off, so no case YAML needs a sign change. Derivation and
the reason (the pre-T45 engine ran the x-mirror of the machine): `docs/records/formulations/teoria_formulacion_fsi_rotor.md` section 2.6.

### BEM deformation feedback keys (`bem.deformed_*`)

What the BEM participant takes from the structure each coupling step, one key per channel (fluid yaml, `bem:` block):

| key | default | channel |
|---|---|---|
| `deformed_twist` | `true` | elastic section rotation added to the twist |
| `deformed_radius` | `true` | strip radii follow the deformed nodes |
| `deformed_precurve` | `false` | flap (out-of-plane) axis displacement as CCBlade `precurve` |
| `deformed_presweep` | `true` | edge (in-plane) axis displacement toward the trailing edge as CCBlade `presweep` |
| `deformed_load_direction` | `false` | the strip load normal `Np` follows the deformed flap-plane axis the BEM is given (follower loads); needs `deformed_precurve: true` |
| `deformed_moment_axis` | `false` | the pitching moment `Mp` acts about the tangent of the axis the load normal rides (AeroDyn's rule), the reference axis or, with `deformed_load_direction`, the deformed one; no other key needed |
| `twist_estimator` | `flat_cut` | which section-rotation estimator feeds the BEM twist: `flat_cut` (default since T127: the flat cut of the skin at the strip centre), `ring` (opt-in, the whole read ring) `box_skin` (opt-in, the skin between the outer shear-web junctions) or `box_cut` (opt-in, the flat cut between those junctions, continuous to the tip); an explicit `flat_cut`, `box_skin` or `box_cut` needs `deformed_twist: true`; the estimator in effect is written to `bem_twist_estimator.json` |

`deformed_presweep` defaults to `true` (user decision 2026-12-15; `odd/tasks/l5-two-way.md` S7, T50 / T51). It is independent of the
other three keys, so a case that feeds **no** deformation to the BEM (a one-way case: `deformed_twist: false`, `deformed_radius: false`)
must also set `deformed_presweep: false`, as it sets `structural_velocity: false`; otherwise the edge displacement of the shell reaches
the BEM. `false` hands CCBlade no `presweep` argument at all (the path before the default). The reference sweep of the official
IEA-15-240-RWT windIO v2 blade is identically zero, so with no displacement (a rigid run) the default changes nothing.

`deformed_load_direction` (opt-in, `odd/tasks/l5-two-way.md` T58) changes only the **direction** the projector applies `Np` in. The BEM already
computes `Np` normal to the deformed blade it receives, but the projector applies it on the normal of the reference blade,
`cos(a_k) n0 - sin(a_k) span` with `a_k` the prebend part of CCBlade's cone angle of the *undeformed* axis. With the key on, `a_k` is replaced
(not added to) by the same quantity evaluated on the deformed `r` / `precurve` the rebuilt BEM was handed, `ccblade_prebend_cone(r_def, prebend_def,
Rhub, Rtip)`; the fixed precone stays in `span` / `n0` (the coned structure) and the reference prebend slope is already inside the deformed one, so
nothing is counted twice. Flap plane only (CCBlade's cone is built from the flap-plane coordinates; `presweep` does not enter it), `Tp` stays on the
rotor tangential, and the projector (strips, weights, widths) is not rebuilt, which is why the implicit coupling keeps its contraction. Without
`deformed_precurve: true` the participant raises `ValueError` at construction. Default `false` is bit-identical to the participant before the key.

`deformed_moment_axis` (opt-in, `odd/tasks/l5-two-way.md` T107, after T103) completes the follower rule: AeroDyn (BEM_Mod 1) applies `Mp` about the section's own axis, the tangent
of the same axis whose normal `Np` rides, while the projector keeps `Mp` on the constant coned span axis. With the key on, the `Mp` axis is `cos(a_k) span + sin(a_k) n0` with the SAME
`a_k` the load normal uses: the deformed one when `deformed_load_direction: true`, the **reference** one otherwise, so the key also acts in a rigid step and on a rigid twin (the
reference prebend slope is part of AeroDyn's axis: the rigid moment share of the torque goes 0.288 -> 0.455 %). Both keys together are AeroDyn's rule for the two loads. The angle
is the slope of the axis from the strip-mean translations (the rigid part of the section's flap-plane rotation), not an estimate of the section rotation, so it does not depend on
`twist_estimator`; toe and the twist about the span rotate neither the load nor the axis. The aerodynamic-centre arm, the weights and `Tp` do not change. The thrust is untouched (the
moment is realised as couples of zero resultant); the nodal torque moves by the shaft component of `Mp`. With the key on, `bem_sectional.csv` ends with the two applied angles
(`load_cone[deg]`, `moment_axis_cone[deg]`, after `L_applied[m]`) and the participant logs the option at construction; the projector raises `ValueError` if the BEM result has no `Mp`
(the option would act on nothing). Default `false` is bit-identical in forces and in every output file. Tests: `tests/validation/bem/test_deformed_moment_axis.py`; measurement and the
coupled re-measurement design: `logs/l5_twoway/t107/README.md`.

`twist_estimator` (`odd/tasks/l5-two-way.md` T61, T126, T127) chooses how the section rotation of each strip (the elastic twist added to the BEM twist) is read. **Key absent = `flat_cut`**
(the default since T127, user decision L281): the skin elements of the coupling mesh (no shear web, no tip cap) are cut by the plane perpendicular to the span at the strip centre, and the rotation
is the antisymmetric part of the in-plane affine fit over that cut, a linear functional of the nodal displacements fixed once on the reference geometry. A strip whose centre no skin element crosses
(or only grazes, or whose cut is collinear) has no section there: it **reads the `ring` estimator**, is logged at WARNING and kept in `flat_cut_fallback_strips`. With the key absent the default never
raises: a coupling mesh without skin elements (a nodes-only mesh) reads the ring on every strip through a named fallback (`fallback_no_skin_elements`, one WARNING), and `deformed_twist: false`
builds nothing (`none`). An **explicit** `flat_cut` raises `ValueError` in both of those cases. `ring` and `box_skin` are opt-in. `ring` is the estimator that was the default before T127,
bit-identical to the participant before the key: the antisymmetric part of the in-plane affine fit over the whole read ring,
weighted by the tributary skin wall length. `box_skin` fits the same estimator, with the same weights and the same bending / tangent table, on the skin nodes of the ring that lie **between the outer
shear-web junctions** (both caps; not the nose, not the trailing-edge panel). It is **not** the box read (caps plus webs) of `logs/l5_twoway/t53/`: the web interiors are not coupling nodes
(`coupling_node_set: allOuterShellNods`), so their displacements never reach the participant. The junction window (exactly four junctions of in-ring degree >= 3 on the ring completed with its web
rows, as a chord-fraction interval) is read once on the reference geometry from the full shell mesh (`viz_mesh`). A ring with no window of its own borrows the window of the nearest ring that has
one within 1.0 m of span; a strip with none (or with fewer than three box nodes, or whose box fit is rank-deficient) **falls back to the `ring` read**; the construction-time fallback strips are
logged at WARNING and kept in `box_skin_fallback_strips`, the run-time ones counted in `last_box_skin_runtime_fallbacks`. A value other than `flat_cut` / `ring` / `box_skin`, an explicit
`flat_cut` or `box_skin` with `deformed_twist: false`, an explicit `flat_cut` on a coupling mesh without skin elements, and `box_skin` on a mesh without a shear-web element set (`allWebEls` /
`*_SW`) raise `ValueError` at construction.

`box_cut` (opt-in, `odd/tasks/box-twist-read.md`) reads the cut of `flat_cut`, clipped to the skin walls between the outer web junctions. It stops one local chord inboard of the web ends; from there to the
tip the rotation is interpolated linearly in the span coordinate between that section and the section closed by the tip cap, because no part of a section without webs keeps its shape. A strip whose centre no skin
element crosses (strip 0) reads the `ring` and is kept in `box_cut_fallback_strips`. It raises `ValueError` with `deformed_twist: false`, without a shear-web element set or two webs, and without the element set `TipCapEls`.

The estimator really in effect is `twist_estimator_effective` with its `twist_estimator_reason`, and the run writes it at start to **`bem_twist_estimator.json`** in the output folder (`key`: the
case file's value, `null` = absent; `effective`; `reason`; `fallback_strips`; `n_strips`; `section_weights_mode`). `effective` is `ring` instead of the estimator asked for when every strip fell back
(`fallback_no_strip_cut`, `fallback_no_strip_box`, `fallback_no_skin_elements`), and `none` when `deformed_twist` is `false` (the reference twist is fed).

---

## Complete Examples

### Example 1: FSI shell flap (2D plate in 3D flow)

```yaml
mesh:
  source: "generator"
  generator:
    type: "BoxSurfaceMesh"
    params:
      center: [0, 0.5, 0]
      dims: [0.1, 1.0, 0.001]
      nx: 4
      ny: 20
      nz: 1

material:
  type: "isotropic"
  name: "Rubber"
  E: 4.0e6
  nu: 0.3
  rho: 3000.0

elements:
  family: "SHELL"
  thickness: 0.001

solver:
  type: "LinearDynamicFSI"
  # total_time and time_step auto-read from preCICE config

  newmark:
    beta: 0.25
    gamma: 0.5

  damping:
    eta_m: 1.0e-4
    eta_k: 1.0e-4

boundary_conditions:
  dirichlet:
    - nodeset: "bottom"
      value: 0.0

coupling:
  participant: "Solid"
  config_file: "../precice-config.xml"
  coupling_mesh: "Solid-Mesh"
  write_data: ["Displacement"]
  read_data: ["Force"]
  boundaries: ["left", "right", "top", "bottom", "front", "back"]

output:
  folder: "results"
  write_interval: 0.1
  start_from: "startTime"
```

### Example 2: Rotor with fixed omega

```yaml
mesh:
  source: "file"
  file:
    path: "propeller_volumetric.h5"
  renumber: "rcm"
  node_sets:
    - name: "turbine"
      criteria_type: "all"
      on_surface: true
    - name: "base_nodes"
      criteria_type: "direction"
      params:
        point: [0, 0, 0]
        direction: [0, 1, 0]
        method: "radial"
        distance: 0.0265
        mode: "inside"

material:
  type: "isotropic"
  name: "FSI_Test_LightSemiFlexible"
  E: 1.0e10
  nu: 0.30
  rho: 600.0

elements:
  family: "SHELL"

solver:
  type: "LinearDynamicFSIRotor"
  total_time: 0.15
  time_step: 1.0e-6
  solver_type: "auto"
  newmark:
    beta: 0.3025
    gamma: 0.6
  damping:
    eta_m: 30.0
    eta_k: 5.0e-5
  rotor:
    omega: 158
    send_omega_to_precice: false
    transform_displacement_to_inertial: true
    rotation_axis: [0, 1, 0]
    rotation_center: [0, 0, 0]
    include_geometric_stiffness: true
    include_centrifugal: true
    include_euler: true
    include_coriolis: true
    gravity: [0.0, 0.0, -9.81]
    force_ramp_time: 5.0e-4

boundary_conditions:
  dirichlet:
    - nodeset: "base_nodes"
      value: 0.0

coupling:
  participant: "Solid"
  config_file: "../precice-config.xml"
  coupling_mesh: "Solid-Mesh"
  write_data: ["Displacement"]
  read_data: ["Force"]
  boundaries: ["turbine"]

output:
  folder: "results"
  write_interval: 1.0e-3
  start_from: "latestTime"
```

### Example 3: Rotor with dynamic omega (computed + sent to CFD)

```yaml
mesh:
  source: "file"
  file:
    path: "propeller_volumetric.h5"
  renumber: "rcm"
  node_sets:
    - name: "turbine"
      criteria_type: "all"
      on_surface: true
    - name: "base_nodes"
      criteria_type: "direction"
      params:
        point: [0, 0, 0]
        direction: [0, 1, 0]
        method: "radial"
        distance: 0.0265
        mode: "inside"

material:
  type: "isotropic"
  name: "FSI_Test_LightSemiFlexible"
  E: 1.0e10
  nu: 0.30
  rho: 600.0

elements:
  family: "SHELL"

solver:
  type: "LinearDynamicFSIRotor"
  total_time: 0.15
  time_step: 1.0e-5
  solver_type: "auto"
  newmark:
    beta: 0.3025
    gamma: 0.6
  damping:
    eta_m: 30.0
    eta_k: 5.0e-5
  rotor:
    omega: 158
    omega_ramp_time: 1.0e-3
    force_ramp_time: 1.0e-3
    moment_of_inertia: "auto"       # Compute I from mesh → dynamic ω
    send_omega_to_precice: true     # Write ω to GlobalSolidMesh → CFD
    shaft_torque: 0                 # External shaft torque [N·m] (+drives, -resists)
    transform_displacement_to_inertial: true
    rotation_axis: [0, 1, 0]
    rotation_center: [0, 0, 0]
    include_geometric_stiffness: true
    include_centrifugal: true
    include_euler: true
    include_coriolis: true
    gravity: [0.0, 0.0, -9.81]

boundary_conditions:
  dirichlet:
    - nodeset: "base_nodes"
      value: 0.0

coupling:
  participant: "Solid"
  config_file: "../precice-config.xml"
  coupling_mesh: "Solid-Mesh"
  write_data: ["Displacement"]
  read_data: ["Force"]
  boundaries: ["turbine"]

output:
  folder: "results"
  write_interval: 1.0e-5
  start_from: "startTime"

postprocess:
  watchpoint_file: "precice-Solid-watchpoint-Flap-Tip.log"
  plots:
    displacement: "desplazamientos_rotor.png"
    force: "fuerzas_rotor.png"
```

---

## Validation and Debugging

### Validation checks (`--validate`)

The validator performs these checks:

- YAML syntax is valid
- All required sections are present
- Material properties are physically valid (E > 0, -1 < ν < 0.5, ρ > 0)
- Element family is recognized
- SHELL elements have `thickness` defined
- Solver type is recognized
- Rotor config is present when solver type is `LinearDynamicFSIRotor`
- preCICE config file exists and is parseable
- `total_time` and `time_step` are defined (or available from preCICE config)
- All referenced node sets exist in the mesh

### Mesh analysis output

When running with FSI coupling, the runner automatically logs:

1. **Mesh quality report** — aspect ratios
2. **Edge length statistics** — min/max/mean/median/std
3. **RBF support radius guidance** — for each coupling boundary:
   - Nearest-neighbor spacing (min/max/mean)
   - Bounding box
   - Recommended support radius: `4 × mean_spacing` or `3 × max_spacing`

### preCICE peer disconnect

If the CFD side crashes or disconnects, the runner catches the error and prints:

```
preCICE peer (Fluid) disconnected unexpectedly.
Possible causes:
  - The fluid solver crashed
  - The fluid solver finished first
Check the fluid solver logs for errors.
```

Set `FEM_SHELL_DEBUG_TRACEBACK=1` for the full traceback.

---

## Environment Variables

| Variable | Description |
|----------|-------------|
| `FEM_SHELL_DEBUG_TRACEBACK` | Set to `1` to print full tracebacks on preCICE errors |

---

## Workflow: From Python Script to YAML

If you have an existing `solid.py` simulation script, convert it to YAML by
mapping each section:

| Python | YAML |
|--------|------|
| `load_mesh("file.h5")` | `mesh.source: "file"`, `mesh.file.path: "file.h5"` |
| `mesh.renumber_mesh(algorithm="rcm")` | `mesh.renumber: "rcm"` |
| `mesh.create_node_set_by_geometry(...)` | `mesh.node_sets: [...]` |
| `Material(name, E, nu, rho)` | `material: {type: isotropic, ...}` |
| `model_config["solver"]["rotor"]` | `solver.rotor: {...}` |
| `DirichletCondition(dofs, 0.0)` | `boundary_conditions.dirichlet: [{nodeset: "...", value: 0.0}]` |
| `coupling: {...}` in model_config | `coupling: {...}` top-level section |
| `problem = Solver(mesh, model_config)` | Automatic from `solver.type` |
| `problem.solve()` | Automatic |

Run `aeroelast-fsi --validate` after conversion to verify correctness.
