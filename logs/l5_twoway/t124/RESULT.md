# T124 result: the trailing-edge fill rule

Static, linear, no coupled run. Meshes N20_S20 and N30_S30 (T119's builder). Loads: L0 = T119's common load, L1 = the same strips per unit area. Reads: R0 = production ring, R1 = flat cut (T123). Twist = increment from eta 0.25, deg. Two meshes are not a convergence proof. No statement on agreement with OpenFAST (L264).

## 1. Rule

Full reasoning: `DESIGN.md` (written before the code, `design_sha256.txt`).

A trailing-edge element is *bare* when it has only coating, or when its outermost structural layer lies under another structural layer elsewhere in the mesh (its outer skin is missing).
- Only coating: it takes the neighbour's cell as is, as before.
- Coating plus reinforcement: it keeps its layers and gets the layers it lacks from the neighbour, scaled by `max(0, 1 - own / skin)`: its own structural thickness over that of the neighbour's outer skin. On this blade the strip's structural thickness becomes max(reinforcement, skin).
- Core and inner skin of the neighbour are not counted in the factor, but are copied with it, so that the strip is continuous with the coating-only fill (DESIGN.md, addendum 1).

There is no tuned threshold, but the onset (reinforcement as thick as the outer skin) and the linear blend are modelling choices, not blade data. On the IEA-15 the onset is eta 0.757; inboard of it the cell is left untouched.

**User decision (2026-12-24, "U"):** rule U, as implemented, stays. Rule X (the neighbour's full laminate over the whole strip from eta 0.3) is not implemented and is recorded as a model sensitivity.

### Sensitivity to rule X

Measured by the verifier (VERIFICATION.md section 2), not by this unit: N20_S20, K_eff, production load, flat cut at the exact height, twist increment from eta 0.25 in deg; 678 strip elements take the neighbour's laminate.

| state | 0.8 R | 0.95 R |
|---|---|---|
| before | -1.963 | -4.228 |
| U (implemented) | -1.823 | -4.128 |
| X | -1.744 | -4.071 |

- X moves 0.8 R by a further 0.079 deg and 0.95 R by 0.057 deg. That is more than half of the fix's own effect at 0.8 R and above the 0.05 deg convergence band. One mesh only.
- Levels differ from section 4 because section 4 interpolates between strips.
- With U the strip stays 3 - 5 times softer than its neighbour in chordwise bending over eta 0.70 - 0.78.

## 2. Tests

| step | evidence |
|---|---|
| RED, unchanged source | `tests_red.out`: 5 failed, 24 passed |
| GREEN | `tests_green.out`: 29 passed |
| mutants (scratch copies, `src/` not touched) | `mutants.out`: 6 of 6 killed (always full skin; threshold; trace strip as source; old criterion; no seam test; any missing layer) |

One of the six new tests (a seam element that has its outer skin is not given the core and inner skin beside it) passes on the old source too: it is a guard.
One bound was corrected while the fix was still a scratch draft: "no step above 5 %" was arbitrary and failed on the *untouched* part (0.05 mm of taper on 3 mm is 5.2 %). It now says no step above the taper of the untouched part.

**Second round** (VERIFICATION.md, named changes): three tests added.

| behaviour | first-round source | now |
|---|---|---|
| core in the neighbour: not counted, copied with the factor | already right, not pinned | pinned; both surviving mutants die |
| inner skin in the neighbour: not counted, copied with the factor | RED (it was counted) | fixed |
| two layers of one name in the strip | RED (one was lost) | fixed, both kept |

`tests_red_round2.out`: 2 failed, 30 passed. `tests_green_round2.out`: 32 passed. `mutants_round2.out`: 9 of 9 killed.

**No laminate changed in the second round.** N20_S20, N30_S30 and element size 0.25 were rebuilt with the final source: nodes, connectivity, offsets, normals, areas and the laminate of every element, core slivers included, are identical to the first measurement (`identity_round2.py`, `identity_round2.out`). The before / after tables of section 4 therefore stand and were not re-measured.

## 3. Elements changed

| mesh | changed / skin elements | eta | thickness before -> after [mm] | gelcoat-only elements: total / changed |
|---|---|---|---|---|
| N15_S30 | 148 / 38057 | 0.758 - 0.816 | 1.01..3.00 -> 2.92..3.35 | 614 / 0 |
| N20_S15 | 78 / 24577 | 0.759 - 0.816 | 1.00..2.97 -> 2.91..3.21 | 326 / 0 |
| **N20_S20** | 100 / 33119 | 0.759 - 0.816 | 1.00..2.96 -> 2.91..3.20 | 424 / 0 |
| N20_S25 | 120 / 40024 | 0.758 - 0.816 | 1.01..3.00 -> 2.91..3.24 | 518 / 0 |
| N20_S30 | 144 / 49002 | 0.758 - 0.816 | 1.01..3.00 -> 2.91..3.24 | 612 / 0 |
| **N30_S30** | 146 / 70722 | 0.758 - 0.816 | 1.00..3.00 -> 2.91..3.20 | 658 / 0 |
| N40_S30 | 148 / 93567 | 0.758 - 0.816 | 1.00..3.00 -> 2.91..3.22 | 684 / 0 |
| element size 0.25 | 60 / 21109 | 0.758 - 0.816 | 1.0..3.0 -> 2.9..3.0 (range of the elements listed) | 0 filled by the old rule |

N20_S20 and N30_S30 are confirmed on the built meshes; the others come from old and new rule applied to the literal cells of the stored meshes (`seven_meshes.py`, `es025_check.py`), where the old rule reproduces the stored thickness of every skin element of the seven.

- "Unchanged" for the gelcoat-only elements means the same cell object. The exception foreseen in DESIGN.md (a gelcoat-only element fed by a trace strip) does not occur.
- Strip continuity on the built meshes outboard of eta 0.70: largest D22 step between neighbours x73 -> x1.16; largest thickness step 1.94 -> 0.29 mm; thinnest 1.00 -> 2.91 mm.
- **Remaining small step:** 0.29 mm at eta 0.8152 (last rows). There the yaml's reinforcement narrows, its foam filler reaches the strip, and the strip takes that sliver of core from its neighbour. The old fill did the same for gelcoat-only elements.
- **The element-size 0.25 mesh had the strip too.** The entry L51 of `gmsh-chord-scaled-mesh.md` expected that mesh to be unaffected by the fill; true for the gelcoat-only fill, not for this fix.

## 4. Before / after

Gate: "before" reproduces T123's stored profiles (R0 and R1, L0 and L1, K and K_eff, 72 heights) to 1.4e-12 deg and T119's tips to 1e-13 m. Backward errors below 5e-17.

Twist, production load L0, before -> after:

| mesh | read | operator | 0.6 R | 0.8 R | z 95.5 m | 0.95 R |
|---|---|---|---|---|---|---|
| N20_S20 | ring | K | -0.275 -> -0.275 | -2.044 -> -1.906 | -2.464 -> -2.250 | -3.955 -> -3.850 |
| N20_S20 | ring | K_eff | -0.272 -> -0.272 | -2.056 -> -1.889 | -2.974 -> -2.396 | -4.186 -> -4.086 |
| N20_S20 | flat cut | K | -0.274 -> -0.274 | -1.997 -> -1.860 | -2.465 -> -2.248 | -3.959 -> -3.853 |
| N20_S20 | flat cut | K_eff | -0.272 -> -0.272 | -2.008 -> -1.841 | -2.989 -> -2.395 | -4.195 -> -4.096 |
| N30_S30 | ring | K | -0.275 -> -0.275 | -1.910 -> -1.780 | -2.419 -> -2.207 | -3.901 -> -3.798 |
| N30_S30 | ring | K_eff | -0.273 -> -0.273 | -1.934 -> -1.770 | -3.038 -> -2.384 | -4.169 -> -4.071 |
| N30_S30 | flat cut | K | -0.275 -> -0.275 | -1.957 -> -1.831 | -2.421 -> -2.213 | -3.906 -> -3.803 |
| N30_S30 | flat cut | K_eff | -0.273 -> -0.273 | -1.983 -> -1.822 | -3.030 -> -2.390 | -4.181 -> -4.082 |

z 94, 95, 96, 97 m and load L1: `tables.md`. The largest change is at z 95 m under K_eff, 0.69 - 0.78 deg.

| mesh | operator | tip flap [m] (L0) | tip edge [m] (L0) | blade mass [kg] |
|---|---|---|---|---|
| N20_S20 | K | 14.4641 -> 14.4631 (-0.007 %) | -1.4710 -> -1.4705 (-0.035 %) | 68190.96 -> 68192.83 (+1.9) |
| N20_S20 | K_eff | 14.2316 -> 14.2308 (-0.006 %) | -1.4424 -> -1.4420 (-0.027 %) | |
| N30_S30 | K | 14.4551 -> 14.4541 (-0.007 %) | -1.4690 -> -1.4686 (-0.030 %) | 68213.32 -> 68215.20 (+1.9) |
| N30_S30 | K_eff | 14.2269 -> 14.2261 (-0.006 %) | -1.4394 -> -1.4391 (-0.020 %) | |

These tip changes hold for the rated load. Under the S-2 edge tip load the edge deflection moves by -0.17 % (verifier).

N30_S30 minus N20_S20, K_eff, before -> after:

| read, load | 0.8 R | z 95 m | z 95.5 m | 0.95 R |
|---|---|---|---|---|
| flat cut, L0 | +0.025 -> +0.020 | -0.059 -> -0.007 | -0.041 -> +0.004 | +0.015 -> +0.014 |
| flat cut, L1 | -0.008 -> -0.007 | -0.108 -> -0.042 | -0.084 -> -0.028 | -0.073 -> -0.073 |
| ring, L0 | +0.122 -> +0.119 | -0.103 -> -0.030 | -0.064 -> +0.013 | +0.017 -> +0.016 |

Cross-check: the verifier's own fill (threshold rule, L1, K_eff, flat cut) gave -2.402 / -2.431 at z 95.5 m on N20_S20 / N30_S30; this rule gives -2.388 / -2.416.

## 5. What this does not solve

- The coreless 2 - 5 mm skins outboard of eta 0.816, a property of the blade definition. The mesh difference at 0.95 R does not move.
- The ring read's own mesh difference at 0.8 R (0.12 deg, K_eff, L0) does not move: it belongs to the ring's weights (L266).
- Not measured here: the seven-mesh spread, the panel mode at z 95.3 m, buckling, and the nonlinear solve with this rule.
- No physical anchor was run by this unit after the fix. The verifier ran some (section 8).
- Inboard of eta 0.757 the strip stays softer than its neighbour (chordwise D22 ratio down to 0.19 at eta 0.757) but never below 25 N m. Rule X would remove that; its effect is not small (section 1).
- A blade whose reinforcement never lies under a skin anywhere is not recognised and keeps its strip as defined.

## 6. Mesh cache

- `tests/support/v2_blade.py` hashes the bytes of `gmsh_skin.py` (and its sibling sources) into the key. A mesh built with other bytes has another key and cannot be served.
- **Final key, element size 0.25:** `v2blade-8bb11a38771e8008bc771eeb`, built once in the shared cache after the last source edit.
- Nothing was removed. Orphaned in the shared cache: `v2blade-077490331d0e3e7f0e7aaac8` and `v2blade-e975ab3a063eaab8a402f580` (N20_S20, N30_S30 before the fix); `v2blade-bbec9dac48ff0c2727d84ad4` and `v2blade-37a4e7c01bb04ff47260cf5c` (the same meshes, first-round source).
- N20_S20 and N30_S30 are cold in the shared cache for the final source and will be rebuilt on first use (N20: 96 s on the login node).
- The production generator (`core/mesh/gmsh_blade.py`) has no disk cache.
- Stored *products* are not protected by the key: T120's ring files, T119 / T123 loads and fields, and any run directory hold meshes with the defect. T123's `match` (1e-6 m) refuses them on a new mesh, because 151 / 220 nodes move by up to 1.09 mm (mid-surface of the thicker strip).

## 7. Suite

| command | first round | final source |
|---|---|---|
| `check.sh quick` | OK, 75 passed, 1 xfailed | OK, 75 passed, 1 xfailed |
| `check.sh full --only`, 12 mesh modules | **FAIL**: 107 passed, 1 new skip | **OK**: 111 passed |

The first-round FAIL was the skip alone: `test_v2_blade.py::test_full_cached_mesh_has_what_v1_consumers_read` needs the element-size 0.25 mesh in the shared cache. It was built there after the last source edit, and the test now runs. Outputs: `quick_round2.out`, `full_only_round2.out`.

These are software checks. They say nothing about the physical anchors. The full suite was not run and no registry was touched.

## 8. To be re-measured (not done by this unit)

**The validation store will not flag any of this.** Its digest (`tools/validation_matrix.py:4622`, `sources_digest`) hashes only the test files and does not see the mesher; `check` reports 0 errors. Staleness has to be written down by hand.

Selected by reading which files build this mesh, not by running them:

- **v2 blade anchors** (element size 0.25 by default): S-1, S-2, S-4, S-7, V-02, V-03, V-05.
- **One-way runs:** S-5 and S-6.
- **L3 closing tables** that quote S-1 GJ and S-7.
- **Validation-store groups:** 5, 20, 23, 27, 32, 34, 37, 38, 39, 40, 41, 42, 69, 72. Groups 18, 36 and 73 also match a text search for the builders; whether they use the full blade was not checked.
- **Other blade tests:** rated twist, twist mechanism, deloading, section frame tear, IEA-15 blade validation, wall-flow activation, load-frame projection, `test_bem_fsi_deformed_geometry.py` (known red), `test_blade_section_torsion_stiffness.py`, `test_sectional_tangent_frame.py`, `test_sectional_box_mask_v2_real.py`. Several are known-red; their entries may change.
- **L5:** every twist number outboard of about 0.75 R, static and coupled: the N20 and N30 coupled runs with their D, E and W rows, the N20 / N30 mesh reading, and the static studies T119 - T123.
- **Documents that quote affected numbers:** the T5b verdict and L51 of `gmsh-chord-scaled-mesh.md`, `blade_mesh_size_rule.md` for twist outboard, and the twist-gap statements in the conventions table of `AGENTS.md`.

### Anchors already measured by the verifier

Source: VERIFICATION.md section 5. Element size 0.25, stored before / after meshes, same command. Not comparable with the N20 values in the store.

| anchor | before | after | verdict |
|---|---|---|---|
| S-7 torsion ratio | 1.1782 | 1.1761 | red, same |
| S-1 GJ, mean abs. error | 8.78 % | 8.41 % | red, same |
| S-1 EI_edge | 7.30 % | 7.19 % | red, same |
| S-1 EI_flap / EA | 5.22 / 7.00 % | 5.23 / 7.01 % | red, same |
| S-2 LC1 / LC2 tip | -4.81 / +1.58 % | -4.79 / +1.58 % | pass, same |
| S-2 LC4 tip | -5.11 % | -5.12 % | red, same |
| S-2 LC3 tip edge (not asserted) | +10.65 % | +10.46 % | - |
| V-03, V-05 mass | +0.153 % | +0.155 % | pass, same |

The "after" mesh is the first-round one, whose laminates are identical to the final source's. Not run: S-4, V-02, and the known-red twist, load-frame and wall-flow tests.

## 9. Process notes

- Jobs: 11799601 (before, on the unchanged source) and 11799616 (after), `sequana_cpu_dev`, 12 tasks, one at a time. `src/` was edited only after the first ended. The pending CFD jobs do not import `aeroelast` (scripts read).
- `design_strip_N30_S30.md` shows a jump at eta 0.816 for every candidate rule. That is an artefact of the design script, which looks one element away and finds no laminate in the last row. The implemented rule passes through it; `strip_after_N30_S30_nd0/nd1.md` are the built mesh.
- `read` first refused the after-case because the participant lists its coupling nodes in another order. The guard now compares the set, not the order; the ring read still matches the production read to 1e-12 deg.
- The old source is kept at `$SCRATCH/tmp/t124/gmsh_skin_before.py`; `patch.py` turned it into the first-round source (`f7b9eb23...`). Final hashes: `final_sha256.txt`.
- Second round: source edited with only the CFD jobs pending; no SLURM job was needed. Nothing was committed by the worker.
