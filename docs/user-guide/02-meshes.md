# 2. Meshes

- [Where a mesh comes from](#where-a-mesh-comes-from)
- [A blade mesh](#a-blade-mesh)
- [How fine?](#how-fine)
- [Node sets](#node-sets)
- [Look at it first](#look-at-it-first)

## Where a mesh comes from

| `mesh.generator.type` | Mesh | Use |
|---|---|---|
| `GmshBladeMesh` | one blade from a windIO 2.x file, webs included | every blade analysis |
| `BladeMesh` | the same blade, older name, fewer options | old input files |
| `RotorMesh` | all the blades of the rotor | a parked or spinning rotor without precone; not validated |
| `SquareShapeMesh`, `BoxSurfaceMesh`, `MultiFlapMesh` | plate, box, flaps on a base | tests and small studies |

With `source: file` the mesh is read from a file that this code wrote earlier (`mesh.output_file: blade.h5`). Prefer the generator for
composite blades: a mesh file carries the geometry and the sets, but not the laminates, so the case then needs a `material` block.

The blade file must be windIO version 2. Older files are refused. The [IEA reference
turbines](https://github.com/IEAWindSystems) publish theirs in this format.

## A blade mesh

```yaml
mesh:
  source: generator
  generator:
    type: GmshBladeMesh
    params:
      yaml_file: blade.yaml
      chord_divisions: 20
      span_aspect: 1.0
      skin_reference: mid
      web_min_thickness: 0.001
  renumber: rcm
```

**`chord_divisions` or `element_size`.** The chord of a blade changes by a factor of ten from the widest station to the tip. With `chord_divisions: 20` there are 20
elements along the chord *everywhere*, so elements shrink towards the tip. With `element_size: 0.25` they have the same
size in metres everywhere: fine at the wide stations and coarse at the tip, where the deflection and most of the aerodynamic
load are. We recommend `chord_divisions`. You must choose one: the program refuses to guess.

**`span_aspect`** is the length of an element along the span divided by its width along the chord. Keep 1. Elongated elements save
time, but the mesher's quality check rejects a value of 2 for the 15 MW blade.

**`skin_reference`.** The blade file describes the *outer* surface. A shell element represents the *middle* of a wall. `mid` moves the
mesh inward by half the laminate thickness, which is right for the structure. `oml` leaves it on the outer surface; on the 15 MW
blade this makes the flapwise tip deflection about 15 % smaller at rated load. In a coupled case use the same value on both sides.

**`web_min_thickness`.** In the blade file the shear webs become thinner and thinner until they vanish near the tip. The last elements would
be a few tenths of a millimetre thick, so soft that a rotating blade becomes unstable there. The floor, 1 mm, thickens only the
core of those few elements and leaves the rest of the blade as it is. `null` switches it off.

**`renumber: rcm`** orders the nodes so that the matrices are compact. It saves time and changes no result.

## How fine?

A mesh is fine enough *for a quantity* when a finer one no longer changes that quantity by an amount that matters to you. It may be fine enough
for the first frequency and useless for the twist near the tip.

For the 15 MW blade:

| Quantity | 8 divisions | 20 divisions | Comment |
|---|---|---|---|
| nodes | 11 095 | 38 485 | |
| frequencies 1 to 4 | within 0.4 % of 20 divisions | converged | |
| section deflection at 114.8 m, tip force | +1.5 % | converged | |
| mass, low frequencies, deflections | | less than 1 % change from 15 to 30 divisions | [report](../validation-report/03-blade-structure.md#configuration) |
| frequencies above about 4 Hz | | check for yourself | |
| section twist outboard of about 0.9 R | | **not converged** | [known limits](../theory/limits.md#2-the-thin-trailing-panel-outboard) |

So 20 is a good working value for blades of this kind. Check it again for another blade or another quantity:

```python
from aeroelast import FSIRunner, FSISimulationConfig

config = FSISimulationConfig.from_yaml("modal.yaml")          # run it in the directory of the case
for n in (12, 16, 20, 24):
    config.mesh.generator.params["chord_divisions"] = n
    runner = FSIRunner(config)
    runner.run()                                              # note the quantity you need
```

Plot the quantity against $1/n$. Three points on a flattening curve are evidence; two equal numbers are not. When you compare two
cases, use the same mesh for both.

The number of nodes grows with $n^2$, and memory and time grow at least as fast.

## Node sets

Supports, loads and the coupling surface refer to nodes by the name of a set.

| Generator | Sets |
|---|---|
| `GmshBladeMesh`, `BladeMesh` | `RootNodes`, `TipNodes`, `allOuterShellNods` (the skin), `allWebNods` (the shear webs) |
| `RotorMesh` | the same with `_blade_1`, `_blade_2`, … at the end |
| `SquareShapeMesh` | `left`, `right`, `bottom`, `top`, `all`, `surface` |
| `BoxSurfaceMesh` | `left`, `right`, `front`, `back`, `bottom`, `top`, `all` |
| `MultiFlapMesh` | `bottom`, `flaps_left`, `flaps_right`, `flaps_top`, and one set per side of each flap (`flap1_left`, …) |

Make your own from the geometry. This one takes the skin nodes at 60 % to 62 % of the span:

```yaml
mesh:
  node_sets:
    - name: section_60
      criteria_type: box
      params:
        z_range: [70.2, 72.5]     # m
```

The other criteria are in the [reference](../reference/configuration.md#mesh). The program prints how many nodes each new set has. Zero means
that the criterion is wrong.

## Look at it first

A blade mesh takes a minute; a coupled run takes hours. Look at the mesh before:

```yaml
mesh:
  output_file: blade.vtu      # open it in ParaView
```

At the start of every run the program prints the number of nodes and elements, the size and the aspect ratio of the elements,
and the dimensions of the mesh. Check that the blade has the length you expect.

To write a mesh without an analysis, for example the outer surface for a flow solver:

```bash
aeroelast mesh blade blade.yaml --out blade.stl --no-webs --chord-divisions 20
```

Next: [Structural analyses](03-structural-analyses.md).
