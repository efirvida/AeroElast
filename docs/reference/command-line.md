# Command-line reference

| Command | What for |
|---|---|
| [`aeroelast`](#aeroelast) | run a structural analysis; export a mesh or a CalculiX model |
| [`aeroelast mesh`](#aeroelast-mesh) | write blade, rotor, nacelle, tower or turbine meshes |
| [`aeroelast-fsi`](#aeroelast-fsi) | run the structure side of a coupled case; print template files |
| [`aeroelast-bem-fsi`](#aeroelast-bem-fsi) | run the aerodynamics side of a coupled case |
| [`aeroelast-monitor`](#aeroelast-monitor) | watch a coupled run in the terminal |
| [`aeroelast-reconstruct-csv`](#aeroelast-reconstruct-csv) | repair a rotor report from the checkpoints |
| [`fem-shell-aero-fsi`, `fem-shell-aero-report-info`](#experimental-commands) | experimental aerodynamic participant and its report |

Every command prints its options with `--help`. They return 0 on success and another number on failure.

**Start the command in the directory of the case.** The input files may name other files relative to themselves, but the output is
written relative to the directory you are in. For the same reason avoid `--workdir` with `aeroelast` and `aeroelast-fsi`: it moves
only the files of a modal analysis.

**Threads.** The program uses all the cores of the machine. To limit it:

```bash
export OMP_NUM_THREADS=4 RAYON_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
```

## `aeroelast`

```text
aeroelast CASE.yaml [options]
aeroelast mesh ...
```

| Option | Default | Meaning |
|---|---|---|
| `CASE.yaml` | | input file; see [Configuration](configuration.md#structure-file) |
| `--template`, `-t` | | print a complete coupled blade case |
| `--validate` | | read the file, report problems, stop. Returns 1 if there are any |
| `--preview`, `-p` | | print a summary of the case and stop |
| `--workdir DIR`, `-w` | current directory | directory for the modal results; see the note above |
| `--verbose`, `-v` | off | detailed log |
| `--export-ccx FILE.inp` | | write the case as a CalculiX model and stop. Only the first nodal load is exported |
| `--ccx-quadratic` | off | in that export, eight-node elements with every ply, instead of four-node elements with an equivalent material |

`--validate` checks the file, not the mesh: a wrong node-set name appears only in the run.

If the case is an aerodynamic one (type `BEMFSI` or `AeroFSI`, or a `bem` or `aero` block without a type), the command
hands it over to the experimental participant. Use `aeroelast-bem-fsi` instead.

**Mesh export with options.** An older way to do what `aeroelast mesh` does:

| Option | Default | Meaning |
|---|---|---|
| `--export-mesh FILE` | | write the mesh; format from the extension |
| `--export-parts-dir DIR` | | write each blade of a rotor to its own file |
| `--export-parts-format EXT` | `stl` | format of those files |
| `--mesh-generator NAME` | required here | `BladeMesh`, `RotorMesh` or `RotorHubMesh` |
| `--blade-yaml FILE` | required here | windIO 2.x blade file |
| `--n-blades N` | `3` | |
| `--hub-radius R`, `--hub-diameter D`, `--rotor-diameter D` | from the blade file | m; ways to give the hub radius |
| `--hub-length L`, `--hub-connector-radius R`, `--hub-nose-radius R` | from the rest | m; `RotorHubMesh` only |
| `--element-size H` | | m, uniform size |
| `--chord-divisions N` | `20` if no size is given | elements along the local chord |
| `--span-aspect A` | `1` | spanwise over chordwise size |
| `--renumber NAME` | | `simple` or `rcm` |

`--airfoil-dir`, `--n-samples`, `--span-grading` and `--airfoil-spacing` belong to an earlier mesher and are refused.

## `aeroelast mesh`

```text
aeroelast mesh blade   BLADE.yaml --out blade.vtu
aeroelast mesh rotor   BLADE.yaml --out rotor.vtu --n-blades 3
aeroelast mesh nacelle [BLADE.yaml] --out nacelle.stl
aeroelast mesh tower   [BLADE.yaml] --out tower.stl
aeroelast mesh turbine BLADE.yaml --out-dir meshes/
```

These meshes are for looking at and for use in other programs, for example as walls of a flow simulation. The skin lies on the outer
surface. A structural case builds its own mesh, on the middle of the laminate.

**All but `turbine`**

| Option | Default | Meaning |
|---|---|---|
| `--out FILE`, `-o` | required | output file; format from the extension |
| `--format EXT` | `stl` | format when the file name has no extension |
| `--quiet` | off | no messages |

**`blade` and `rotor`**

| Option | Default | Meaning |
|---|---|---|
| `--n-blades N` | required for `rotor` | |
| `--hub-radius R` | from the blade file | m, `rotor` only |
| `--chord-divisions N` | `20` if no size is given | elements along the local chord |
| `--element-size H` | | m, uniform size instead |
| `--span-aspect A` | `1` | spanwise over chordwise size |
| `--no-webs` | off | only the outer surface |
| `--renumber NAME` | | `simple` or `rcm` |

**`nacelle`**: a hub cap, a cylinder and a rear cap in one body.

| Option | Default | Meaning |
|---|---|---|
| `--radius R` or `--diameter D`, `--length L` | from the file | m; required without a file |
| `--axis X,Y,Z` | `0,1,0` | direction of the body |
| `--n-circ N`, `--n-axial N`, `--n-tip N`, `--n-tail N` | `32`, `12`, `6`, `6` | elements around, along, on the front and the rear cap |
| `--flat-tail` | off | flat end instead of the rear cap |
| `--no-caps` | off | leave the ends open |

**`tower`**

| Option | Default | Meaning |
|---|---|---|
| `--height H`, `--base-diameter D`, `--top-diameter D` | from the file | m; required without a file (the last is optional) |
| `--n-circ N`, `--n-axial N` | `32`, `20` | elements around and along |
| `--element-size H` | | m, instead of `--n-axial` |
| `--no-caps` | off | leave the ends open |

**`turbine`**: one file per blade, one for the nacelle, one for the tower. The rotor centre is the origin.

| Option | Default | Meaning |
|---|---|---|
| `--out-dir DIR`, `-d` | required | |
| `--format EXT` | `stl` | |
| `--prefix TEXT` | none | start of the file names |
| `--n-blades N` | from the file | |
| `--chord-divisions`, `--element-size`, `--span-aspect` | as for `blade` | size of the blade mesh |
| `--webs` | off | include the shear webs |
| `--rotor-axis X,Y,Z` | `0,1,0` | |
| `--tower-offset X,Y,Z` | from the file | m; tower top relative to the rotor centre |
| `--tower-base-z Z`, `--overhang L`, `--distance-tt-hub L` | from the file | m; other ways to place the tower |
| `--tower-element-size H` | | m |
| `--tower-n-axial N`, `--tower-n-circ N` | `20`, `32` | |
| `--nacelle-n-circ N`, `--nacelle-n-axial N`, `--nacelle-n-tip N`, `--nacelle-n-tail N` | `32`, `12`, `6`, `6` | |
| `--nacelle-diameter D`, `--nacelle-length L`, `--nacelle-flat-tail` | from the file, off | |
| `--renumber NAME`, `--quiet` | | as above |

`--n-samples` and `--span-grading` are still listed by some components and are refused.

## `aeroelast-fsi`

The same solver as `aeroelast`, with the template tools. Both run structural and coupled cases.

| Option | Default | Meaning |
|---|---|---|
| `CASE.yaml` | | input file |
| `--template`, `-t` | | print a complete case |
| `--generator NAME`, `-g` | `GmshBladeMesh` | with `--template`: a case for this mesh generator |
| `--list-generators` | | list the generators and their node sets |
| `--validate` | | also compares the times with the preCICE file |
| `--preview`, `-p` | | print a summary |
| `--view` | | build the mesh and show it in a window; needs a display |
| `--workdir DIR`, `-w` | current directory | see the note at the top |
| `--verbose`, `-v` | off | detailed log |
| `--export-ccx FILE.inp` | | as for `aeroelast` |

## `aeroelast-bem-fsi`

Start it together with the structure side; each waits for the other.

| Option | Default | Meaning |
|---|---|---|
| `CASE.yaml` | | input file; see [Configuration](configuration.md#aerodynamics-file) |
| `--template` | | print a complete case |
| `--workdir DIR` | directory of the input file | the program really changes to this directory: output and preCICE files land there |
| `--log-level LEVEL` | `INFO` | `DEBUG`, `INFO`, `WARNING` or `ERROR` |

## `aeroelast-monitor`

```bash
aeroelast-monitor results/
```

| Argument | Default | Meaning |
|---|---|---|
| `DIR` | required | directory that contains the report: the output folder of the structure |
| `--csv-name FILE` | `rotor_performance.csv` | another file with a header line and one row per time |
| `--refresh-interval S` | `0.5` | s |

Keys: `q` quit, `l` logarithmic axis, `r` reset, `n` next page of the legend, `1` to `5` switch a curve, `?` help. It only reads
files, so it cannot disturb the run.

## `aeroelast-reconstruct-csv`

Merges `rotor_performance.csv` with the times found in the checkpoints. Where only a checkpoint exists, the row has the time, angle and
speed, and the loads stay empty.

| Argument | Default | Meaning |
|---|---|---|
| `DIR` | required | output folder of the structure |
| `--config FILE`, `-c` | | read the folder from this input file if `DIR` does not exist |
| `--output FILE`, `-o` | `DIR/rotor_performance_reconstructed.csv` | |
| `--verbose`, `-v` | off | |

## Experimental commands

`fem-shell-aero-fsi` runs an aerodynamic participant with a choice of models (`bem`, `vlm`, `sharpy`), and
`fem-shell-aero-report-info DIR` describes the reports it writes (`--json`, `--report NAME`, `--fields`). They are not validated. The input that
`fem-shell-aero-fsi --template` prints does not describe a working coupled rotor. For a rotor with BEM use `aeroelast-bem-fsi`.

## Old names

`fem-shell-fsi`, `fem-shell-bem-fsi`, `fem-shell-monitor` and `fem-shell-reconstruct-csv` start the commands of the same name with
`aeroelast-`.
