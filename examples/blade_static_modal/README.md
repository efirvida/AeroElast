# IEA 15 MW blade: frequencies and tip deflection

A composite blade, 117 m long, clamped at the root and not rotating. The geometry and the laminates come from the
[windIO file](../../tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml) of the reference turbine.

| File | Analysis |
|---|---|
| [`modal.yaml`](modal.yaml) | first six natural frequencies and mode shapes |
| [`static_tip_load.yaml`](static_tip_load.yaml) | deflection under a flapwise force of 100 kN at the tip |

## Run

```bash
cd examples/blade_static_modal
aeroelast modal.yaml
aeroelast static_tip_load.yaml
```

Each takes about a minute, most of it for the mesh, and about 2 GB of memory. The mesh has 8 elements along the chord, 11 095 nodes and
11 834 elements. **It is for learning.** For results, set `chord_divisions: 20` in both files (38 485 nodes, 3 to 4 minutes each).

## Frequencies

`modal.yaml` prints a table and writes it to `modal_frequencies.csv`:

| Mode | This example, Hz | 20 divisions, Hz | Validated, Hz | Reference beam, Hz | Shape |
|---:|---:|---:|---:|---:|---|
| 1 | 0.5162 | 0.5181 | 0.5182 | 0.5071 | 1st flap |
| 2 | 0.6842 | 0.6843 | 0.6844 | 0.6934 | 1st edge |
| 3 | 1.4756 | 1.4805 | 1.4807 | 1.4809 | 2nd flap |
| 4 | 2.0740 | 2.0661 | 2.0653 | 2.1366 | 2nd edge |
| 5 | 2.8516 | 2.8603 | | | 3rd flap |
| 6 | 3.8847 | 3.8547 | | | |

*Validated* and *Reference beam* are from the [validation report](../../docs/validation-report/03-blade-structure.md#frequencies); the
beam is the BeamDyn model of the turbine.

**What the coarse mesh costs.** The first four frequencies are within 0.4 % of the converged ones, less than the difference
between shell and beam (up to 3.4 %). Frequencies are forgiving. Twist, stress and the loads of a coupled run are not, so do not
conclude from this table that 8 divisions are enough.

To see the shapes, open `modal_results/modal_results.pvd` in ParaView and apply *Warp By Vector* with the field `U`. The "time" of
the file is the frequency.

## Tip load

`static_tip_load.yaml` prints the displacement of the outermost node:

```text
│ Node ID │       X │       Y │        Z │       Ux │       Uy │       Uz │
│       0 │ -0.0004 │ -3.9439 │ 117.0051 │ 0.172792 │ 8.153219 │ 0.617339 │
```

The blade bends 8.15 m downwind (+y). It starts from -3.94 m, because it is built with a curve towards the wind.

This one node is a poor measure: a force on the last section also bends the thin skin there. The mean of a section slightly further
inboard is a better one. It needs the displacement of all nodes, which is in `static_results.h5`:

```python
import h5py, numpy as np

with h5py.File("static_results.h5") as f:
    x = f["nodes"][:]
    u = f["displacements"][:].reshape(-1, 6)     # ux, uy, uz, rx, ry, rz
section = abs(x[:, 2] - 114.8) < 0.25
print(u[section, 1].mean())                      # 7.316
```

| At z = 114.8 m | uy, m | Against the validated shell |
|---|---:|---:|
| this example | 7.316 | +1.2 % |
| 20 divisions | 7.211 | -0.2 % |
| validated shell | 7.228 | |
| reference beam | 7.361 | +1.8 % |

The [validation report](../../docs/validation-report/03-blade-structure.md#deflections) uses 1 MN; the analysis is linear, so its values are divided by
ten here. The test spreads its force over the tip a little differently.

The model is **linear**. At 8 m, 7 % of the length, a real blade would already deflect a little less.

## Next

[First run](../../docs/user-guide/01-first-run.md) explains the input line by line. The
[coupled example](../rotor_bem_coupled/README.md) lets the same blade rotate in the wind.
