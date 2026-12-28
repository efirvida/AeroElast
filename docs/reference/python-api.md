# Python API

A YAML file is enough for most work. Python is useful for a parameter study, for an option that YAML does not offer, and to use the
results without going through files.

- [Run a case file](#run-a-case-file)
- [Build a model by hand](#build-a-model-by-hand)
- [Each solver](#each-solver)
- [Stress and ParaView output](#stress-and-paraview-output)
- [Blade mesh](#blade-mesh)
- [Rotor aerodynamics](#rotor-aerodynamics)

## Public names

| Import from `aeroelast` | |
|---|---|
| Cases | `run_from_yaml`, `FSIRunner`, `FSISimulationConfig` |
| Meshes | `MeshModel`, `Node`, `NodeSet`, `ElementSet`, `MeshElement`, `ElementType`, `SquareShapeMesh`, `BoxSurfaceMesh`, `MultiFlapMesh`, `BladeMesh`, `RotorMesh`, `RotorHubMesh`, `load_mesh`, `write_mesh` |
| Materials | `IsotropicMaterial`, `OrthotropicMaterial` |
| Conditions | `DirichletCondition`, `BodyForce` |
| Solvers | `ModalSolver`, `LinearStaticSolver`, `LinearDynamicFSIRotorSolver`, `LinearDynamicFSISolver`, `StressStiffenedFSISolver`, `LinearDynamicSolver` |
| Stress | `StressRecovery`, `StressResult`, `StrainResult` |
| Failure criteria | `tsai_wu_failure_index`, `hashin_failure_indices`, `max_stress_failure_index`, `evaluate_ply_failure`, `FailureMode`, `FailureResult` |
| Elements | `ElementFamily` |

Which of these are validated: see the [table of solver types](configuration.md#solver).

## Run a case file

```python
import numpy as np
from aeroelast import run_from_yaml

solver = run_from_yaml("static_tip_load.yaml")
u = np.asarray(solver.u).reshape(-1, 6)      # one row per node: ux, uy, uz, rx, ry, rz
print(u[:, 1].max())
```

To change a case in a loop, load it, edit it, and give the configuration to the runner:

```python
from aeroelast import FSIRunner, FSISimulationConfig

config = FSISimulationConfig.from_yaml("modal.yaml")
params = config.mesh.generator.params
params["yaml_file"] = "/path/to/blade.yaml"  # absolute: a configuration object has no directory of its own
for n in (8, 12, 20):
    params["chord_divisions"] = n
    runner = FSIRunner(config)
    runner.run()
```

## Build a model by hand

A strip of steel, 1 m long, clamped at one end:

```python
from aeroelast import DirichletCondition, ElementFamily, IsotropicMaterial, SquareShapeMesh
from aeroelast.core.bc import NodalLoad

mesh = SquareShapeMesh(width=1.0, height=0.1, nx=20, ny=2).generate()
model = {
    "elements": {
        "element_family": ElementFamily.SHELL,
        "material": IsotropicMaterial(name="steel", E=2.1e11, nu=0.3, rho=7850.0),
        "thickness": 0.002,
    },
    "solver": {"num_modes": 4},
}

def clamp(solver):
    dofs = solver.get_dofs_by_nodeset_name("left")
    solver.add_dirichlet_conditions([DirichletCondition(dofs, 0.0)])

def tip_force(solver, total):
    nodes = solver.get_nodeids_by_nodeset_name("right")
    index = mesh.node_id_to_index            # row of each node
    solver.add_nodal_loads(
        [NodalLoad([6 * index[n] + 2], [total / len(nodes)]) for n in nodes]   # +2: uz
    )
```

A shell node has six degrees of freedom, `6 * index` to `6 * index + 5`: three displacements and three rotations.

## Each solver

### Modal

```python
from aeroelast import ModalSolver

modal = ModalSolver(mesh, model)
clamp(modal)
frequencies, shapes = modal.solve()          # Hz; one column per mode
print(frequencies)                           # [ 1.68 10.62 30.09 32.92]
```

### Linear static

```python
from aeroelast import LinearStaticSolver

linear = LinearStaticSolver(mesh, model)
clamp(linear)
tip_force(linear, 28.0)
u = linear.solve()                           # tip: uz = 0.658 m
```

### Nonlinear static

```python
from aeroelast.solvers.elasticity import StaticNonlinearSolver

options = {"continuation_steps": 8, "newton_rtol": 1e-6}
nonlinear = StaticNonlinearSolver(mesh, {**model, "solver": options})
clamp(nonlinear)
tip_force(nonlinear, 28.0)
u = nonlinear.solve()                        # tip: uz = 0.475 m
```

| Option | Default | Meaning |
|---|---|---|
| `continuation_steps` | `8` | initial number of load steps |
| `continuation_max_steps` | `64` | most load steps, halved ones included |
| `diagnostics` | `False` | one log line per step |
| `scheme` | `"newton"` | `"ul"` is an older scheme without equilibrium iterations, kept to reproduce old results |
| `newton_rtol` | `1e-5` | residual relative to the load |
| `newton_etol` | `1e-10` | energy tolerance |
| `newton_max_it` | `25` | iterations per step |

The last four cannot be given in a YAML file. The solver raises an error if it does not reach the full load.

### Coupled solvers

`LinearDynamicFSIRotorSolver` and the other coupled solvers need a mesh, a blade model and a running partner. Start them from a case
file; [the coupled example](../user-guide/04-rotor-with-bem.md) shows how.

## Stress and ParaView output

```python
import meshio
from aeroelast import StressRecovery

fields = StressRecovery(linear.domain, linear.u).compute_nodal_stresses_all_layers_dict()   # Pa

cells = {}
for element in mesh.elements:
    cells.setdefault(element.element_type.name, []).append(element.node_ids)
data = {"U": linear.u.reshape(-1, 6)[:, :3], "von_mises_top": fields["TOP_von_mises"]}
meshio.Mesh(mesh.coords_array, list(cells.items()), point_data=data).write("strip.vtu")
```

The solvers have shortcuts for a file and for one layer:

```python
linear.write_results("strip.vtk", include_stresses=True)
top = linear.compute_stresses(location="top")          # nodal; top.sigma_xx, top.von_mises, ...
strain = linear.compute_strains(location="top")
```

## Blade mesh

```python
from aeroelast.core.mesh.gmsh_blade import GmshBladeMesh

generator = GmshBladeMesh("IEA-15-240-RWT.yaml", chord_divisions=20, web_min_thickness=0.001)
mesh = generator.generate(renumber="rcm")
print(mesh.node_count, list(mesh.node_sets))
mesh.write_mesh("blade.vtu")
```

Two defaults differ from those of a case file: without `web_min_thickness` there is no floor on the web thickness, and without
`chord_divisions` the size is a uniform 0.25 m.

## Rotor aerodynamics

```python
from aeroelast.models.blade.aerodynamics import load_blade_aero
from aeroelast.solvers.bem.engine import BEMSolver

blade = load_blade_aero("IEA-15-240-RWT.yaml")
rotor = BEMSolver(blade, precone=-4.0, tilt=-6.0, shear_exp=0.0)
out = rotor.compute(v_inf=10.59, omega=7.56, pitch=0.0)     # m/s, rpm, deg
print(out.thrust, out.torque, out.power)                    # N, N m, W, whole rotor
print(out.r, out.Np, out.Tp, out.alpha)                     # along the span
```
