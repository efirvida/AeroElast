# L5 T129 (odd/tasks/l5-two-way.md L285): PRE-SET of the two coupled follower runs on the corrected mesher, flat cut, N20 and N30

**Specs.** S5 (rows), S6 (mesh), S11, S21. **Decision implemented.** User, 2026-12-26: "Correr follower N20 y N30" (S21, L285), after accepting the T128 table as the closing table.
**Status.** Written before any coupled run of this task exists; never edited after its hash is taken (`preset_sha256.txt`, `preset_time.txt`). The rule is the parent's. Corrections go to a new hashed addendum, written before the number they concern is read.

## 1. Question

With the load applied as a follower load (AeroDyn's rule: the normal force rides the normal of the deformed flap-plane axis and the pitching moment acts about its tangent), what is every row of the accepted closing table (T128), on the same meshes, code and read as the production runs? The answer is a second column beside T128's, not a new table: which load direction is production is the user's decision and is not taken here.

## 2. Two runs, one difference

| run | mesh | case | dead-load partner (T126, production) |
|---|---|---|---|
| fol_n20 | N20 | `cases/l5_twoway_rated/t126_cut_n20` + the two lines `deformed_load_direction: true`, `deformed_moment_axis: true` under `bem:` (T107's lines, byte for byte) | `cut_n20-11800099` |
| fol_n30 | N30 | `cases/l5_twoway_rated/t126_cut_n30` + the same two lines | `cut_n30-11800097` |

* **"Follower" here is T107's complete option (both keys), not T68's direction alone.** `fol_n20` equals the case of run 11796547 (T107) plus the one line `twist_estimator: flat_cut` (checked: `solid.yaml` and `precice-config.xml` identical).
* **Code: the frozen T126 code** (commit 137b3dff, `src/aeroelast` of `$SCRATCH/tmp/l5_t126/snap`, the T34 `.so` md5 8d1ae33a...), not HEAD: a follower run and its partner differ by the two case lines and by nothing else. The job proves the imports, the keys and the two follower switches (`fp.follower_load_direction_enabled`, `fp.follower_moment_axis_enabled`, both True) before launching.
* **Mesh the code builds** (the job prints it): `GmshBladeMesh yaml=IEA-15-240-RWT.yaml sizing=chord-scaled chord_divisions=N span_aspect=1 min_band_elements=2 min_band_fraction=1 skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True web_min_thickness=0.001`, fluid and solid alike, corrected mesher (f7f18809), no environment override. Convergence evidence: the same as the T128 table carries, no more (`odd/tasks/gmsh-chord-scaled-mesh.md`, T125 for the twist, linear statics); two meshes are a difference, not a convergence proof.
* **Estimator**: `flat_cut` (explicit key in the case), fed read.
* **Rigid twins**: one per mesh from the run's own `case/fluid.yaml` (so with the same two keys, as T107 requires), by `tools/l5tw_t128_read.py rigid` on the frozen code. They are listed beside the dead-load twins of T128; a difference between them is reported, not assumed zero.

## 3. Rows, references, classes: T128's, unchanged

Every row, definition, reference (OpenFAST BeamDyn style 0R, `logs/l5_twoway/t92/closing_table.json`), band and class is that of `logs/l5_twoway/t128/RESULT.md` (L216's classes through `tools/l5tw_t92_pred.row_class`): P1 - P3, R1 - R3, F1, E1 at 5 %; D1 - D3 nodal (flexible minus rigid, in pp of rigid, nodal resultants at X + U) by the 0.2 pp resolution, CCBlade's integral as the diagnostic; W1, W2 diagnostic at 5 %; W3 listed, not classed (L274). Nothing is added, widened or re-referenced. Mesh statement per row: T128's (`d_mesh` and S6: 1 % on values, 0.2 pp on deltas).

Reported per row and mesh: the follower value, its gap and class; the dead-load value, gap and class of T128; follower minus dead; whether the class changed.

## 4. Known before the runs, and the prediction

Pre-fix mesher, ring read, N20 only (so not the configuration of this task):

| row | dead (L216, run 11790528) | follower, both keys (T107, run 11796547) | follower - dead |
|---|---|---|---|
| D1 nodal (pp) | -4.3363 | -2.7068 | +1.6295 |
| D2 nodal (pp) | -4.3355 | -2.7060 | +1.6295 |
| D3 nodal (pp) | -11.159 | -10.2731 | +0.886 |

T107 also recorded: P1 - P3, R1 - R3, E1, W1 without a class change; no row closed against 0R; D1 above 0R by +1.135 pp.

**Prediction for this task** (the pre-fix shift carried to the T128 values): follower minus dead = +1.63 pp on D1 / D2 nodal and +0.89 pp on D3 nodal, at N20 and at N30. That would put D1 / D2 at about -2.51 / -2.49 pp (gap about +1.33 / +1.35 pp against 0R: `resolved+`, from `resolved-` at -0.30 / -0.28) and D3 at about -9.90 / -9.87 pp (gap about +2.5 pp, from +1.64 / +1.67). In words: the follower is predicted to WIDEN both gaps of the accepted table, D1 / D2 by changing sign.

* **HIT**: the measured follower minus dead is within 0.2 pp (the resolution of S5, no new tolerance) of the predicted shift, per row and mesh. **MISS** otherwise; a miss is reported with its size and its cause as NOT SHOWN unless a measurement shows it.
* No prediction is made for P, R, F, E, W rows beyond "no class change", which is T107's observation on another mesher and read.

## 5. Health gates, before any reading

Those of T126 (`logs/l5_twoway/t126/README.md` section 4), with this task's names: SLURM COMPLETED 0:0 with `fluid exit 0, solid exit 0`, `T129 PROOF OK`, `T129 <case> COMPLETE` and a case-diff line ending in `True`; `tools/l5tw_t61_health.py --windows 6000` against run 11790528; drift of power, thrust and torque over the last two revolutions <= 1e-4; `bem_root_failures.csv` present (header only = "recorded, none"; absent = unknown, never zero); the `flat_cut` line of `fluid.log` with the same fallback strips as the partner run (N20 none, N30 strip 0). A run that fails one is reported with its numbers and none of its rows is read.

## 6. What the result may and may not say

* It may say what each row is under the follower load on these two meshes, and whether a class changes against the accepted table.
* It may not choose the production load direction, change a default, a band or a class, or call a row nearer to OpenFAST "more correct".
* "Nearer" or "farther" names its baseline in the same sentence (the dead-load partner on the same mesh).
* Nothing is said about 0.95 R (W3 listed only).
* The dead-load partners were run on 2026-12-25 with the same snapshot code; the follower runs use a new snapshot directory holding the same `src/aeroelast` (proved equal to commit 137b3dff by the job, and to the T126 snapshot by `diff -r` at preparation).
