# T124 independent verification (read-only)

**Recommendation: commit after named changes.** The fill rule does what DESIGN.md says and I found no defect on the repository's blades. The rule needs no code change. The changes are one missing test, additions to the re-measure list, and wording in RESULT.md. **Do not repeat coupled runs yet**: the choice between the implemented rule (U) and "extend the skin" (X) moves the 0.8 R twist by a further 0.08 deg, and nobody had measured that.

Source checked: `gmsh_skin.py` sha256 `f7b9eb23...`; pre-fix file `ee3b527a...` from `git show HEAD:`. Repository files, index and shared mesh cache were not modified. My scripts and outputs are in `$SCRATCH/tmp/t124_verify/`.

## Verdict per item

| item | verdict |
|---|---|
| 1. Diff confined, does what DESIGN.md says | CONFIRMED for the repository's blades; three latent edge cases |
| 2. Scaling physically defensible | CONFIRMED as a hinge repair; not shown to be the best model of a built edge |
| 3. Tests | CONFIRMED; core and inner-skin handling is not pinned |
| 4. Numbers | CONFIRMED |
| 5. Cache and suite | CONFIRMED; the skip hides nothing |
| 6. Re-measure list | REFUTED as complete |
| 7. Overstatements | a few, minor |

## 1. The diff

- **Scope:** only `fill_te_coating_cells` and its two helpers changed, plus a moved import and docstrings. It is called for skin cells only. Web laminates, materials, normals, areas, nodes and connectivity are identical before and after on N20_S20 and N30_S30.
- **Elements touched:** every changed element is on the seam, within 0.01 of arc, had `glass_uni` and no triax before, and keeps its own layers. None is inboard of eta 0.758. Root and leading edge are untouched.
- **Layer order:** correct. From inside to outside: glass_uni, (foam), glass_triax, gelcoat, the same order as the neighbour. Ply angles are carried over (all 0 in this blade). The mid-plane offset equals -h/2. Pressure and suction sides change symmetrically (50/50 and 73/73).
- **Other blades (not reported by the worker):** zero elements change on the stored IEA-22 (0.177 m) and IEA-3.4 (0.1 m) meshes. Their chord-scaled meshes were not in the cache, so those are not checked.

Edge cases, run synthetically:

| case | result |
|---|---|
| zero-thickness outer skin in the strip | handled |
| band with no laminate neighbour; reinforcement never under a skin | left as is, as documented |
| neighbour also has an **inner skin** | it counts as "missing": a 3 mm reinforcement beside a 2 mm outer skin is still topped up, and gets core and inner skin too. Contradicts "nothing changes where the reinforcement is as thick as the skin" |
| **two layers with the same name** in the strip | one is silently dropped (`have` is keyed by name) |
| **core sliver** in the neighbour | copied, scaled; this happens on 2 - 6 elements per mesh near eta 0.815 |

The inner-skin case occurs on none of the meshes I checked (no changed element has more than two structural layers).

## 2. Physics of the rule

My own laminate code, N30_S30, nd 1 side. D11 / D22 in N m:

| eta | before h, D11 / D22 | after | neighbour | after / neighbour D22 |
|---|---|---|---|---|
| 0.342 | 31.0 mm, 1.04e5 / 4.03e4 | same | 33.0, 1.21e5 / 4.96e4 | 0.81 |
| 0.706 | 4.76, 259 / 107 | same | 6.76, 772 / 343 | 0.31 |
| 0.756 | 3.13, 65.8 / 27.9 | same | 5.13, 316 / 139 | 0.20 |
| 0.780 | 1.97, 15.8 / 6.75 | 3.00, 56.4 / 24.6 | 3.97, 134 / 61 | 0.40 |
| 0.795 | 1.24, 3.23 / 1.46 | 3.00, 48.9 / 25.8 | 3.25, 62.3 / 33.2 | 0.78 |
| 0.814 | 1.02, 0.59 / 0.42 | 2.92, 40.1 / 24.3 | 2.94, 41.1 / 25.0 | 0.97 |
| 0.819 on | equal to the neighbour | same | same | 1.00 |

- **Continuity:** the largest D22 step falls from x64 (N20) / x69 (N30) to x1.16; the worker's x73 is the same finding with a slightly different row selection. The remaining 0.29 mm step at eta 0.815 is the neighbour's own (0.27 mm there), not made by the rule.
- **Thickness as the measure:** sensible for the hinge. Chordwise moduli of the two glasses are nearly equal (17.0 and 16.6 GPa), so D22 stays flat. Spanwise they differ (44.6 and 28.7 GPa), so D11 drifts smoothly from 57 to 40.
- **Stiffer than the neighbour?** Practically no: at most 2 % in D11, except one N30 element at 8 %, both near the core sliver.
- **What it leaves:** the strip is still 3 - 5 times softer than its neighbour in chordwise bending over eta 0.70 - 0.78.

**Rule X measured** (N20_S20, same loads, my flat cut; 678 strip elements take the neighbour's full laminate), twist in deg:

| load, operator | state | 0.7 R | 0.8 R | z 95.5 m | 0.95 R |
|---|---|---|---|---|---|
| L0, K_eff | before | -0.774 | -1.963 | -2.989 | -4.228 |
| | U (implemented) | -0.775 | -1.823 | -2.395 | -4.128 |
| | X | -0.757 | -1.744 | -2.328 | -4.071 |
| L1, K_eff | U / X | -0.771 / -0.754 | -1.809 / -1.731 | -2.389 / -2.322 | -4.097 / -4.039 |

X moves 0.8 R by a further 0.075 - 0.079 deg in all four load / operator cases, more than half of what the fix itself does and above the 0.05 deg convergence band.

**Engineering judgement (not sourced):** in a bonded trailing edge the outer skins normally run to the edge, with the reinforcement laid against them, so X is closer to a built blade. U is the smaller intervention: it respects the yaml inboard and repairs only the defect. I consider U defensible, with moderate confidence that X is the more realistic one. The choice is the user's and should be made with the 0.08 deg in view.

## 3. Tests

- Pre-fix source: the same 5 tests fail, 24 pass. Fix: 29 pass. Four fail because the trace strip is not filled. The fifth (unsupported band) fails because the old rule used the trace strip as a source. All are the right reason.
- The no-jump requirement, "gelcoat-only takes the neighbour's own cell object" and "thick part keeps its own cell object" are really pinned.

| my mutant | result |
|---|---|
| no scaling; ratio over all structural layers; non-TE bands filled | killed (2 tests each) |
| own thickness including coating; wrong layer order (two variants); own extra layers dropped; highest neighbour index | killed |
| **core thickness counted as missing** | **survives**, 29 pass |
| **core not copied** | **survives**, 29 pass |

The survivors change 2 - 6 elements per mesh (by up to 0.004 mm and 0.44 mm).

## 4. Numbers

- **Counts and mass:** 100 / 146 elements, eta 0.758 - 0.816, +1.87 kg on both meshes. Element size 0.25: 60 elements, +1.87 kg.
- **Gelcoat-only claim:** I re-ran old and new rule on N15_S30, N20_S20, N30_S30 and element size 0.25: no gelcoat-only element differs. For the other four meshes I only read the stored `seven_meshes.json`, which agrees.
- **Twist:** my own cut reproduces the worker's flat-cut values at z 94, 95 and 95.5 m to 0.001 deg, before and after. At 0.8 R and 0.95 R I cut at the exact height and the worker interpolates between strips: levels differ by up to 0.04 and 0.11 deg, changes by up to 0.03 deg. The ring values I checked only through the stored gate (agreement with the production read below 1e-12 deg).
- **Tips:** the tabulated changes match the job logs. They hold for the rated load only: under the S-2 edge tip load the edge deflection moves -0.17 %, not -0.03 %.

Against the T123 verifier's fill (its stored fields, L1, same cut), difference this rule minus that one, deg:

| mesh, operator | 0.8 R | z 95.5 m | 0.95 R |
|---|---|---|---|
| N20_S20 K / K_eff | +0.003 / -0.005 | +0.011 / +0.013 | +0.009 / +0.009 |
| N30_S30 K / K_eff | +0.002 / -0.006 | +0.012 / +0.014 | +0.009 / +0.008 |

Not materially different. T123's seven-mesh "filled" spreads are therefore a fair preview for this rule, not a measurement of it.

## 5. Cache and suite

- **Cache claim true:** the key hashes the bytes of `gmsh_skin.py`. The new element-size 0.25 key is absent from the shared cache, the old one is present.
- **The FAIL is only the skip described:** 107 passed, 1 skipped. That test loads with `generate=False` and skips on a cold cache. The same skip appeared when the fill was first introduced (L51 of `gmsh-chord-scaled-mesh.md`).
- **Building the mesh once in the shared cache is legitimate** and hides nothing. Re-run the gate afterwards; do not add the skip to the registry. The test checks structure only, so its pass says nothing about physics.

**Anchors, measured by me:** element size 0.25, stored before / after meshes, same command. Not comparable with the N20 values in the store.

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

Known-red entries on this mesher that I did not run: V-02 (3), BeamDyn p20 modal (3), rated twist (3), twist mechanism (2), deformed-geometry twist (1), load-frame (3), wall-flow (1). The twist ones are the likeliest to move. S-4 was not run either.

## 6. Re-measure list

Missing from RESULT.md section 8:
- **Store group 5** (`test_blade_iea15mw_mesh_convergence.py`): builds this blade and has 2 measured rows.
- **Store group 20** (anchor beam): RESULT.md leaves it "not checked". It does build the full blade; 4 measured rows.
- **Tests outside its list:** `test_bem_fsi_deformed_geometry.py` (known red), `test_blade_section_torsion_stiffness.py`, `test_sectional_tangent_frame.py`, `test_sectional_box_mask_v2_real.py`.
- **S-5 and S-6** one-way runs, and the L3 closing tables that quote S-1 GJ and S-7.

**The store will not flag any of this.** `sources_digest` in `tools/validation_matrix.py:4622` hashes only the test files, and `check` reports 0 errors now. Groups 38 - 42 carry the digest of an empty input. Staleness must be written down by hand.

Flag at once as stale:
1. Every L5 twist number outboard of about 0.75 R, static and coupled, including the W rows and the N20 / N30 mesh-dependence reading of W2.
2. The T5b verdict in `gmsh-chord-scaled-mesh.md` ("the gelcoat hinge was the scatter cause; with it fixed ... twist converges"): the hinge was only partly fixed.
3. L51 there: the expectation that the 0.25 m mesh is unaffected.
4. The twist-gap statements in the `AGENTS.md` conventions table (0.8 R and 0.95 R).

The S-1, S-2, S-7 and mass classes do not look endangered, from the table above.

## 7. Overstatements in RESULT.md

- "There is no threshold constant": true, but the onset (reinforcement = skin thickness) and the linear blend are modelling choices, not data.
- Option X is described only as changing "about 53 m of span". Its effect at 0.8 R was not measured, and it is not small.
- "Inboard of eta 0.757 the reinforcement is at least as thick as the skin": true here, but with an inner skin in the neighbour the code compares against both skins.
- Section 7 does not say that no physical anchor was run after the fix.
- Section 8 reads as a full list; it is not.

Fairly stated: two meshes are no convergence proof, the coreless skins remain, the 0.95 R mesh difference does not move, the ring's 0.12 deg at 0.8 R does not move.

## Findings by severity

1. **High (decision, not defect):** U or X is worth 0.08 deg at 0.8 R (N20_S20).
2. **Medium:** re-measure list incomplete, and the store cannot detect the staleness.
3. **Medium:** core and inner-skin handling in `_top_up` (`gmsh_skin.py`) is untested; the inner-skin case contradicts the docstring.
4. **Low:** duplicate layer names lose a layer.
5. **Low:** wording in RESULT.md.

## Named changes before the commit

1. Add a test with a core layer and an inner skin in the neighbour that fixes the intended behaviour, or state it as a known limit in the docstring.
2. Complete section 8 with the items above and note that the store digest does not see the mesher.
3. Add the X measurement and the anchor table to RESULT.md, or point to this report.
4. Build the element-size 0.25 mesh in the shared cache and re-run `check.sh full --only`.

## Evidence needed before coupled runs are repeated

1. The user's choice between U and X.
2. The seven-mesh spread with the chosen rule, K and K_eff, at 0.8 R and outboard.
3. A decision on the coreless skins outboard of eta 0.816: the 0.95 R mesh spread is unchanged by this fix.
4. The ring read's own 0.12 deg mesh difference at 0.8 R (K_eff, L0), which this fix does not touch.
5. S-4 and V-02 on the new mesh.

## Not checked

- Buckling, the nonlinear solve and any coupled effect with this rule.
- X on any mesh other than N20_S20.
- One of my commands was refused by the safety hook because a search pattern resembled a key-file path; I dropped that search, and nothing here depends on it.
