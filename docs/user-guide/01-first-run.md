# 1. First run

We compute the natural frequencies of a 117 m blade, then its deflection under a tip force. Two commands, about a minute each. You
need the basic installation and no preCICE knowledge.

## Run it

```bash
cd examples/blade_static_modal
aeroelast modal.yaml --validate
aeroelast modal.yaml
```

The first command only reads the file and reports mistakes. The second one runs six steps and announces each of them: mesh, material,
model, solver, supports, solution. Most of the time goes into the mesh.

The result is a table:

```text
  Mode   Freq [Hz]   Ux%    Uy%   Uz%    Rx%    Ry%   Rz%   Type
     1      0.5162    1.0   21.6   0.0   77.4    3.3   0.4     Rx
     2      0.6842   25.2    0.7   0.0    2.7   82.7   4.5     Ry
     3      1.4756    0.0   10.9   0.0   11.1    0.0   2.8     Rx
     4      2.0740   10.7    0.0   0.0    0.1    7.9   3.3     Ux
     5      2.8516    0.1    6.6   0.0    3.3    0.1   2.2     Uy
     6      3.8847    0.5    1.1   0.0    0.5    0.2   5.0     Rz
```

(The columns *Period* and *ω* are left out here. In a narrow terminal the program shortens the numbers; `modal_frequencies.csv` has
them in full.)

**How to read it.** The percentages say how much of the blade's mass moves in each direction. The blade lies along $z$, $y$ points
downwind and $x$ towards the leading edge. A mode with a large `Uy` is therefore flapwise, one with a large `Ux` edgewise. Modes 1
and 3 are the first two flapwise modes, 2 and 4 the first two edgewise ones. `Rx`, `Ry` and `Rz` are rotations about the axes at the
root: a flapwise mode turns about $x$.

**Is it right?** The [example page](../../examples/blade_static_modal/README.md#frequencies) compares these values with a converged
mesh and with a beam model of the same blade. The coarse mesh is within 0.4 % of the converged one for the first four modes.

## The input, block by block

```yaml
mesh:
  source: generator
  generator:
    type: GmshBladeMesh
    params:
      yaml_file: ../../tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml
      skin_reference: mid
      chord_divisions: 8
      span_aspect: 1.0
      web_min_thickness: 0.001
  renumber: rcm
```

The mesh is built from the blade definition, a [windIO](https://github.com/IEAWindSystems/windIO) file, version 2. `chord_divisions` is the one
number to think about: how many elements lie along the chord at every station. 8 is coarse. [Meshes](02-meshes.md) explains the
others.

```yaml
elements:
  family: SHELL
  span_direction: [0.0, 0.0, 1.0]
```

The blade is made of shells. There is no `material` block, because the blade file contains the laminates. `span_direction` says that
their fibre angles are measured from the blade axis.

```yaml
solver:
  type: Modal
  num_modes: 6

boundary_conditions:
  dirichlet:
    - nodeset: RootNodes
      value: 0.0
```

What to compute, and where the blade is held. The mesher creates the node set `RootNodes`; the condition fixes its displacements
and rotations.

## Look at the shapes

Open `modal_results/modal_results.pvd` in [ParaView](https://www.paraview.org), press *Apply*, add the filter *Warp By Vector* with
the field `U`, and set its scale to 10. Move through "time" to go from mode to mode; the time is the frequency.

## Now a load

`static_tip_load.yaml` is the same file with another solver type and a force:

```yaml
solver:
  type: LinearStatic

loads:
  nodal:
    - nodeset: TipNodes
      value: [0.0, 100000.0, 0.0]
```

```bash
aeroelast static_tip_load.yaml
```

100 kN at the tip, downwind. The blade bends by 8.15 m. The [example page](../../examples/blade_static_modal/README.md#tip-load) shows how
to read the deflection of a whole section from `static_results.h5`, and why that is better than one node at the tip.

## Try it yourself

1. Set `chord_divisions: 12` and run `modal.yaml` again. How much do the frequencies change?
2. Turn the force to `[100000.0, 0.0, 0.0]`, edgewise. The blade is about twice as stiff in that direction.
3. Add the weight of the blade instead of the tip force:

   ```yaml
   boundary_conditions:
     dirichlet:
       - {nodeset: RootNodes, value: 0.0}
     body_forces:
       - value: [0.0, -9.81, 0.0]     # m/s2, a horizontal blade
   ```

Next: [Meshes](02-meshes.md).
