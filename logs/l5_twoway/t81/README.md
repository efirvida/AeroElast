# L5 T81 (odd/tasks/l5-two-way.md T78 -> user approval 2026-12-19 "Pruebas 1 a 4 (recomendado)", L193 (2)): is the W2 (0.8 R twist) mesh dependence a property of the RING READ or of the STRUCTURE?

Written 2026-12-19 BEFORE any number of this task was computed. Sections 1-6 are the PRE-SET and are never edited afterwards; the RESULT is appended below as a new dated section (section 7 onwards).
Binding spec: `odd/tasks/l5-causal-study.md` section H.2 test 3 (quoted verbatim in 2), with section 0 item 7, C.3 (W2 row), E and J. Reasoning and reading task: no solve, no coupled run, no Rust rebuild,
no edit of the feature document or the study. It does NOT change the production estimator (that default is the user's open decision, AGENTS.md "section rotation (twist)") and proposes NO new band.

## 1. What is read (and what is not)

Every number of this task names its mesh, its run and its read definition.

| mesh | run | stored field read (shell-node mean over the snapshots 54 / 56 / 58 / 60 s: `X`, `U`, `strips`) | ring structure of the mesh |
|---|---|---|---|
| N20 | 11790528 | `logs/l5_twoway/t64/long/means.npz` | `logs/l5_twoway/t33/structure_n20.npz` (T33 build; same mesh, proven by gate G3) |
| N30 | 11791945 | `logs/l5_twoway/t69/long/means.npz` | `logs/l5_twoway/t33/structure_n30.npz` (same, gate G3) |
| N15 | 11792236 | `logs/l5_twoway/t70/long/means.npz` | `logs/l5_twoway/t81/structure_n15.npz`, built here by the production participant of the run's own case (T33 `build_structure`, SLURM `sequana_cpu_dev`, `--ntasks=8`, no solve) |

* PRIMARY DATA SET (the one the PRE-SET reading is made on): per-ring reads RE-COMPUTED on those stored mean fields with the T33 tool (`tools/l5tw_t33_twist_diag.py`: `Mesh`, `Readers`, `ring_reads`, unmodified), code of the
  snapshot `$SCRATCH/tmp/l5_t69/snap` (HEAD 1d906bfa, the snapshot of the N30 and N15 runs; the N20 run is the snap60 revision, equal for the quantities that matter by the assumption carried from T69 README 1.2: the gate G2 is the
  evidence, not the assumption). Estimators: `skin_arc` = the PRODUCTION read (`BEMFSIParticipant._section_rotation`, skin wall-length weights, mesh sense, deg) on EVERY physical ring of the blade (`Mesh.groups`: the projector's
  physical rings with >= 3 skin nodes, z >= 36.5 m, blade frame, reference z), and `box` (webs + skin between the outer web junctions, T33). Why recomputed and not `t33/profiles.json`: the W2 values of this task
  (-2.1863 / -2.0692 deg) are runs 11790528 / 11791945 (corrected projector, T64); `t33/profiles.json` holds the fields of the OLDER runs 11780239 (N20) / 11781412 (N30), and N15 has no ring data at all.
* CROSS-CHECK DATA SET (reported next to it, NOT a second reading): the same arithmetic (4.1-4.4) on the stored `logs/l5_twoway/t33/profiles.json` (`meshes.n20/n30.rings`, `.strips`), i.e. the study's literal wording of test 3.
  If the two data sets fall on different sides of a pre-set threshold, that is REPORTED as such; the reading stays the primary one (pre-set here).
* Not read: any other estimator (`equal`, `skin_web`, `slab*`, `skin_arc_cw`), any other strip, any other row, the loads (BEM) side, any N40 field.

## 2. The PRE-SET (copied verbatim from the study; sources `odd/tasks/l5-causal-study.md`, lines given)

Section H.2, test 3, line 473 (the whole table row, verbatim):

| 3 | **W2 ring sampling on stored profiles** (+ N15 mesh build if allowed): ring-averaged read over +-1 chord on `t33/profiles.json` N20 / N30; box read at the strip; N15 ring map | H-C vs real mesh dependence of the panel mode | ring-averaged read: abs(N20 - N30) at 0.8 R <= **0.05 deg** (from 0.136); box read <= 0.01 deg; if >= 0.1 deg remains, the TE-mode amplitude itself depends on N (T35: 141.8 -> 150.8 -> 181.0 mm) | stored data, minutes; N15 mesh build minutes, no solve | one comparison, then stop |

The H.2 table header (line 469, columns of that row):

| # | test | hypotheses separated | predicted outcome (numbers / signs written beforehand) | cost | stop rule |

Section E, "Checks on stored fields", lines 330-336 (verbatim):

Checks on stored fields, no run needed:
(a) per-ring production profile at N20 / N30 near z 90-97 m from `logs/l5_twoway/t33/profiles.json`: apply a ring-averaged read (mean over +-1 chord, 7-9 rings) and compare with the
single-ring read (T33's option 2, "not measured"); (b) `skin_arc` vs `box` at N20 / N30 at the strip (stored, 0.0044 deg); (c) the ring-count / node-count regularity map of
`structure_n{20,30}.npz` for the 3-5 rings the strip interpolation touches; (d) the interpolation weight (0.948) against nearest-strip reads. N15 ring data would need a mesh build
(minutes, no solve), listed in §H as part of test 3.

---------------------------------------------------------------------------------------------------------------------------------------------------------------

Section 0 item 7, lines 42-43 (verbatim):

7. **W2 is a ring-read artefact on a feature, not a structural convergence failure.** The strip at r/R 0.801 (z about 93 m) sits at the foot of the trailing-edge-panel onset (z 93-95.5 m)
   in a ring-irregular zone; the box read changes by 0.004 deg N20 -> N30 [T33 L101]; the rigid-slab read behaves differently again (-2.395, -2.406, -2.575 deg for N15, N20, N30

Section C.3, the W2 row, line 194 (verbatim):

| W2 0.8 R | +0.221 | slab gap +0.001 = -0.375 + 0.395 (cancellation) | +0.395 | -0.019 | ring - slab **+0.220 (99 %)** | L3 o3: pointwise twist at z >= 90 not converged, mesh band 0.2 deg at z 90-100 [L3 L134] | the band equals the gap | the production read is a point read on the TE onset |

## 3. Definitions (fixed here, before any number; "N20 - N30" always means first minus second, as in T33, compared by absolute value)

3.1 Strip. The production strips are the 53 BEM strips (0-based index); strip 39 (`ref_r` 97.09 m, r/R 0.803, blade z about 93 m) carries the interpolation weight 0.948 of the W2 row, strip 38 the rest
(`C5.at_rR` at r/R 0.8 on the rigid twin's `r_m`, the T64 table definition; study E).

3.2 "+-1 chord average": WHICH RINGS. Per mesh m: `z_c(m)` = mean blade z of the strip-39 production centre ring of that mesh (own ring; `Mesh.Xb[ring, 2].mean()` of the T33 tool); `c(m)` = the chord of strip 39,
column `chord[m]` of row 39 of `strips` in the run's `means.npz`. The window is `W(m) = {every physical ring i of the mesh (T33 `Mesh.groups`) : |z_i - z_c(m)| <= c(m)}`, boundary included. EVERY ring of the window is used,
regular or irregular (no exclusion by junction count or node count); a ring whose read is NaN is dropped from the mean and the number dropped is reported. The study's "7-9 rings" is NOT used as a definition (it is not an
operational one: the rings are spaced of order 0.15 m in z and one chord is about 2.8 m); the literal "+-1 chord" is.

3.3 WEIGHTS. `A(m) = (1 / |W|) sum_{i in W} skin_arc_i` : equal weight per ring ("ring-averaged read", study E (a)), `skin_arc` = the production read of ring i [deg, mesh sense]. SENSITIVITY (reported, not compared with any
threshold): `A_z(m)` with weights equal to the z-tributary length of each ring (half the distance to each neighbouring physical ring, the two outer halves cut at `z_c -+ c`).

3.4 QUANTITIES COMPARED WITH THE PRE-SET (primary data set only): `D_avg = A(N20) - A(N30)`. `b(m)` = the `box` read of the strip-39 centre ring (single ring, "the box read at the strip"), `D_box = b(N20) - b(N30)`.
REPORTED, not compared: `s(m)` = `skin_arc` of the strip-39 centre ring and `D_single = s(N20) - s(N30)` (the "from 0.136" quantity of the pre-set).

3.5 ROW MAPPING (reported, not compared): `A_38(m)` by 3.2-3.3 centred on strip 38 (its own `z_c`, its own chord); `W2_avg(m)` = the linear interpolation at r/R 0.8 of the 53-strip production profile in which strips 38 and 39 are
replaced by `A_38`, `A_39` (the other strips keep their own-ring `skin_arc`), `C5.at_rR` on the rigid twin's `r_m`; reported N20 - N30 against the stored W2 difference (-2.1863 - (-2.0692) = -0.1171 deg).

3.6 RING MAP (c), reported, no criterion, no reading. Per mesh (N15, N20, N30): number of physical rings; `z_c`, `c`, the z of strip 38, the z of the r/R 0.8 point (0.8 x 120.97 - 3.97 = 92.806 m); `|W|`; min / median / max
ring spacing in z inside the window; rings of the window inside the trailing-edge-panel onset zone [93.0, 95.5] m (T33 / T35 "z 93-95.5 m"); in z 90-95 m the number of rings, of changes of the skin-node count between
neighbouring rings (T33 definition) and of rings without exactly 4 junctions of two webs; `z_c - 93.0`; the three rings nearest to `z_c` (offset from `z_c`, skin-node count, junction count).

3.7 N15 is a convergence point only (L185 (2)): `A`, `b`, `s`, `A_z`, `W2_avg` are reported for it and the differences N15 - N20 and N30 - N15 are printed; NO criterion applies to them and nothing is read from them.

## 4. Gates (all must pass; a failing gate is reported as failed and the numbers it guards are not read; tolerances fixed here)

* G1 stored W2 reproduction. (i) The row `W2` `ours` of `logs/l5_twoway/{t64,t69,t70}/long/rebase/table.json` equals the stated -2.1863 (N20, run 11790528) / -2.0692 (N30, run 11791945) to <= 5e-5 deg (N15 run 11792236: -2.0868, L189,
  reported). (ii) W2 recomputed from the `strips` of the same `means.npz` (`C5.elastic_twist_mesh_deg` with the rigid twin's `twist_ref_deg` and `twist_mesh_to_bem`, then `C5.at_rR(r_m, ., 0.8)`: the T64 table definition) agrees
  with (i) to <= 1e-3 deg (one tenth of the tightest threshold of the pre-set, 0.01 deg; the means file averages the snapshots 54-60 s and the table the per-window last-revolution set, so equality to the last digit is not expected).
  The rigid twins `t5f/rigid_cone_N20.json`, `t69/rigid_cone_N30_t69.json`, `t70/rigid_cone_N15_t70.json` must agree on `r_m` and `twist_ref_deg` to <= 1e-12 (same blade). DISCLOSURE: while looking for the W2 definition I had
  printed that recomputation (-2.1864 / -2.0693 / -2.0869 deg, 1.4e-4 from the table) before fixing the 1e-3; the tolerance follows the stated rule, not that number.
* G2 re-read closure. The production `skin_arc` re-read on each of the 53 strip centre rings of the stored field against the run's own csv-mean twist (`Mesh.csv_twist_deg()`, the `strips` of the same file): max over the strips
  <= 2e-3 deg per mesh (T33 closure participant / csv on its runs: 0.0011 / 0.0010 deg).
* G3 mesh identity. N20, N30: `X` of the T64 / T69 means equals `X` of the T33 means (`t24/tight60_false_means.npz`, `t28/means.npz`), same shape, to <= 1e-9 m, so the T33 ring structure is that of these meshes. N15: 23070 shell
  nodes and 19803 coupling nodes (T70 README G-M), and the one-to-one map within 1e-6 m that `build_structure` enforces (it raises otherwise).
* G4 chord. `chord[m]` of strip 39 identical in the three `means.npz` to <= 1e-9 m.
* G5 index convention. In `t33/profiles.json`, `meshes.n20.strips.deg.skin_arc[39] - meshes.n30.strips.deg.skin_arc[39]` equals `compare.skin_arc.own_ring.diff_deg[39]` to <= 1e-12 and rounds to -0.136 (the "from 0.136").

## 5. READING RULE (fixed; applied once: one comparison, then stop)

Quantities: `D_avg` and `D_box` of the primary data set (3.4). Each pre-written prediction is judged on its own, as written (boundaries included: `<= 0.05`, `<= 0.01`, `>= 0.1` deg; full precision, printed to 4 decimals):
* P-avg HELD iff `|D_avg| <= 0.05 deg`; REFUTED otherwise. P-box HELD iff `|D_box| <= 0.01 deg`; REFUTED otherwise.
* READING: (R-a) both held: the single-ring N20 - N30 difference at the strip is a property of the ring sampling (H-C), the averaged read does not depend on N beyond 0.05 deg. (R-b) `|D_avg| >= 0.1 deg`: "the TE-mode
  amplitude itself depends on N" (pre-written). (R-c) `0.05 < |D_avg| < 0.1`: the pre-set assigns NO reading ("between the two pre-written outcomes, not decided by the pre-set"). (R-d) `|D_avg| <= 0.05` and `|D_box| > 0.01`:
  the box prediction is refuted and the pre-set assigns no further reading. (R-b) takes precedence over the box status, which is then reported separately.
* STOP RULE (verbatim above): one comparison, then stop. No other window, weighting, estimator or strip is tried after a number is seen; the sensitivities of 3.3 and 3.5 are printed but never compared with a threshold.
* No band, tolerance, anchor, row verdict, registry or production default is created, changed or proposed by this task.

## 6. Declared in advance

* NOT SHOWN whatever the numbers: convergence of the TE-panel mode amplitude (needs N40, T35); anything about W1, W3, D1-D3, F1, E1; any estimator other than `skin_arc` and `box`; that +-1 chord is the "right" averaging length
  (only this one is read); mesh convergence of any W2 value (N15 is a point only); the production estimator.
* Disclosure of what I had seen before writing this file: the study and T33 README text (their stored N20 - N30 numbers: -0.1161 at 0.8 R, box +0.0044), the structure of `t33/profiles.json` (a print of its keys also showed the
  stored +-1.5 m neighbourhood arrays of the OLD runs and the own-ring comparison arrays), and the G1 recomputation of 4. No window average, no box difference of the primary set, no ring map and no W2_avg had been computed.
* Environment and cost: `scripts/aeroenv.sh`; `TMPDIR=$SCRATCH/tmp/l5_t81`; login node for the arithmetic (minutes of numpy; the T33 `profiles` stage took ~45 s for two meshes); the N15 structure build on `sequana_cpu_dev`
  with `--ntasks=8` only (`scripts/slurm/l5_t81_build_n15.sbatch`, T33 build code, no solve). Tool `tools/l5tw_t81_ring_sampling.py`, tests `tools/tests/test_l5tw_t81_ring_sampling.py`, written test-first
  (RED then GREEN reported in the RESULT section). Allowed edit surfaces only: `logs/l5_twoway/t81/`, `tools/l5tw_t81*.py`, `tools/tests/test_l5tw_t81*.py`, `scripts/slurm/l5_t81*.sbatch`. Nothing committed or pushed.

---------------------------------------------------------------------------------------------------------------------------------------------------------------

## 7. RESULT (appended 2026-12-19; sections 1-6 above are byte-identical to what was written before any number: `head -c 13916 README.md | md5sum` = 82e29031b04599866f9b51abd4ccbe3d, recorded before the first number)

Nothing of the pre-set was changed after a number was seen; the pre-set tolerances, window, weights and reading rule were applied as written, once.

### 7.1 What was run (observed)

* Tests, test-first. RED (`scripts/aeroenv.sh python -m pytest tools/tests/test_l5tw_t81_ring_sampling.py -q -p no:cacheprovider -x`, before `tools/l5tw_t81_ring_sampling.py` existed): `ModuleNotFoundError: No module named 'l5tw_t81_ring_sampling'`,
  1 error during collection, 0 tests run. GREEN (same file, tool written): 22 passed in 1.51 s, first run (no test or limit edited between the two). `scripts/aeroenv.sh ruff check` of the two files: All checks passed. No existing file was touched (nothing to PRESERVE).
* N15 structure: SLURM 11793455 (`sequana_cpu_dev`, `--ntasks=8`, `scripts/slurm/l5_t81_build_n15.sbatch`, snapshot `$SCRATCH/tmp/l5_t69/snap`): COMPLETED 0:0, 00:03:33; 23070 shell / 19803 coupling nodes, 512 physical rings (of any size), the one-to-one map of
  `build_structure` passed (it raises otherwise); `production_skin_edges_inside_full_mesh` false as in the T33 structure files of N20 and N30. No solve.
* Reads (login node, one process per mesh, `reads --tag n20|n30|n15`): 25.3 s / 29.2 s / not timed (N15). Physical rings with >= 3 nodes, z >= 36.5 m: N20 522, N30 775, N15 401 (the 522 / 775 are the counts of `t33/profiles.json`).
* Gates and the comparison: `scripts/aeroenv.sh python -u tools/l5tw_t81_ring_sampling.py gates` exit 0 (ALL PASS), then `... result` exit 0 (`gates.json`, `result.json`, `result.md`).

### 7.2 Gates (README 4), all PASS

| gate | value | tolerance |
|---|---|---|
| G1 rigid twins agree (r_m, twist_ref_deg: N30, N15 vs N20) | 0 | 1e-12 |
| G1 (i) stored table W2 vs stated: N20 -2.18626 (run 11790528) / N30 -2.06921 (run 11791945) | +4.38e-05 / -5.98e-06 | 5e-05 |
| G1 (ii) W2 recomputed from the means `strips` (T64 table definition) vs stored table: N20 -2.18640 / N30 -2.06935 / N15 -2.08693 (stored N15 -2.08679, L189) | -1.401e-04 / -1.413e-04 / -1.431e-04 | 1e-03 |
| G2 production re-read of the 53 strip rings vs the run's csv-mean twist, max | N20 1.332e-03 / N30 1.337e-03 / N15 1.545e-03 deg | 2e-03 |
| G3 `X` of the T64 / T69 means vs the T33 means | 2.84e-14 / 2.84e-14 m | 1e-9 |
| G3 N15 shell / coupling nodes | 23070 / 19803 (equal) | exact |
| G4 chord of strip 39 across the three means | 0 (2.7870 m) | 1e-9 |
| G5 own-ring strip-39 difference of `t33/profiles.json` vs its `compare` entry; rounds to -0.136 | 0; 0 | 1e-12 |

Note: G1 (ii) reproduces W2 from the stored `strips` (the csv path); the ring re-read the reading is made on closes to the same csv at the strips to 1.3-1.5e-3 deg (G2), and its own W2 row (own rings, no averaging) is -2.1854 / -2.0684 / -2.0860 deg
(N20 / N30 / N15), N20 - N30 = -0.1170 against the stored -0.1171.

### 7.3 The ONE comparison (README 5; PRIMARY data set = production `skin_arc` and `box` re-read on the stored mean fields of runs 11790528 N20 and 11791945 N30; N20 - N30, deg, mesh sense)

| quantity | N20 | N30 | N20 - N30 | pre-set | status |
|---|---|---|---|---|---|
| D_avg: +-1 chord average of `skin_arc` (equal ring weights; window z_c +- 2.7870 m about strip 39; 40 / 59 rings, no NaN) | -2.3496 | -2.3552 | **+0.0056** | <= 0.05 | HELD |
| D_box: `box` read of the strip-39 ring | -1.9272 | -1.9287 | **+0.0015** | <= 0.01 | HELD |

**READING (R-a): the predictions HELD: the single-ring N20 - N30 difference at the strip is a property of the ring sampling (H-C); the averaged read does not depend on N beyond 0.05 deg.** Stop rule applied: one comparison, nothing else tried.

### 7.4 Reported, not compared with any threshold

| quantity | value | note |
|---|---|---|
| D_single: single-ring `skin_arc` at strip 39 (the "from 0.136") | -0.1369 (s: N20 -2.2572, N30 -2.1202) | the quantity the average replaced; `t33/profiles.json` (older runs) -0.1359 |
| D_avg_z: z-tributary weights | +0.0167 (A_z: N20 -2.3159, N30 -2.3326) | below 0.05 as well |
| W2 row with strips 38 / 39 replaced by their averages | N20 -2.2725, N30 -2.2766, difference +0.0041 | the stored W2 difference is -0.1171; the averaged row is a different observable: its LEVEL is 0.087 / 0.208 deg more negative than the own-ring row (A - s: -0.092 N20, -0.235 N30) |
| CROSS-CHECK on the stored `t33/profiles.json` (runs 11780239 / 11781412, the study's literal wording) | D_avg +0.0062, D_box +0.0020, D_avg_z +0.0172, D_single -0.1359 | same reading (R-a); the two data sets agree |
| N15 (run 11792236; a convergence point only, NO criterion, nothing read from it) | A -2.2916, b -1.8995, s -2.1412, W2_avg row -2.2220 | N15 - N20 / N30 - N15: A +0.0580 / -0.0636; b +0.0277 / -0.0292; s +0.1160 / +0.0209; W2_avg row +0.0505 / -0.0546 |

Ring map (README 3.6; no criterion; `result.md` has the whole table). Rings in the window |W|: N20 40, N30 59, N15 32 (spacing median 0.140 / 0.098 / 0.168 m): the study's "7-9 rings" is not what +-1 chord contains. z_c - 93.0 m: +0.138 / +0.105 / +0.117; the strip-39 centre ring
sits 0.1 m inside the onset start of the trailing-edge panel (93.0-95.5 m), and 17 / 27 / 14 rings of the window lie inside the onset zone (N20 / N30 / N15), i.e. the window straddles the onset. z 90-95 m: skin-node-count changes 13 / 17 / 9, rings without exactly 4 junctions
10 / 40 / 2 (the first two are the T33 counts). The three rings nearest the strip centre have 10, 18, 4 junctions at N20, 12, 12, 12 at N30 and 4, 4, 4 at N15: the N20 and N30 strip rings are irregular, the N15 one is regular.

### 7.5 What this does and does not show

* Shown (under the pre-set, N20 vs N30, `skin_arc` and `box` only): over +-1 chord around strip 39 the production read agrees between the two meshes to 0.0056 deg (0.0167 with z weights) while the single ring at the strip differs by 0.137 deg; the box read of the strip ring agrees to 0.0015 deg.
  The N20 - N30 W2 difference (-0.117 deg) is therefore carried by which ring is read at the strip, not by a change of the N20 / N30 field that the averaged read sees.
* NOT SHOWN: (a) that the TE-panel mode converges (T35 N20 -> N30 -> N40: 141.8 -> 150.8 -> 181.0 mm; no N40 here); (b) mesh independence of the averaged read in general: with N15 the averaged read moves +0.058 / -0.064 deg (and the box read +0.028 / -0.029) between consecutive meshes, so the
  N20 - N30 agreement of 0.0056 deg is a two-mesh statement, N15 carries no criterion and nothing is read from it; (c) that +-1 chord is the right averaging length (one window tried); (d) anything about W1, W3, D1-D3, F1, E1, the loads side or q0 (no gap to q0 is computed here; the averaged row has a different level than the production row);
  (e) that the structure, away from this read, converges (T33 / T35 stand as they are); (f) the production estimator: unchanged, not proposed to change, no band proposed.
* Code and data caveat: the N20 run is the snap60 revision, the reads use the snapshot of the N30 / N15 runs (HEAD 1d906bfa); G2 (re-read vs the run's own csv, 1.3e-3 deg) is the evidence that the read is the same for all three, not the assumption.

### 7.6 Open questions (for the user, not decided here)

1. The averaged read at N15 differs from N20 by +0.058 deg and from N30 by +0.064 deg in opposite sense (box 0.028 / 0.029): the pre-set covers only N20 - N30. Is a three-mesh statement of the averaged read wanted (the data are stored; it would be a second reading, so it needs your go-ahead)?
2. The single-ring read is on a ramp of the TE onset in all three meshes (A - s -0.092 / -0.235 / -0.150 deg): which read definition W2 should have (ring at the strip, averaged window, box_skin) is the production-estimator decision that is yours; this task proposes none.

### 7.7 Files

`logs/l5_twoway/t81/`: this README, `gates.json`, `result.json`, `result.md` (generated tables), `rings_{n20,n30,n15}.json` (every ring read), `structure_n15.{npz,json}`, `t81_build_n15-11793455.out`, `log_entry_proposed.md`. Tool `tools/l5tw_t81_ring_sampling.py`, tests
`tools/tests/test_l5tw_t81_ring_sampling.py`, `scripts/slurm/l5_t81_build_n15.sbatch`. Scratch outside the tree: `$SCRATCH/tmp/l5_t81/` (job TMPDIR `job-11793455`, the README md5 record), not cleaned. Nothing committed or pushed (`logs/` is git-ignored: `git add -f` is needed).
