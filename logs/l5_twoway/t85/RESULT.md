# L5 T85 RESULT (2026-12-20): trailing-edge-panel mesh dependence, patch series N20 / N30 / N40, N50 rejected by the mesher gate

Pre-set: `README.md` sections 0-6 (md5 of the file at the first job: `preset_md5.txt`; the first 21138 bytes are unchanged, an addendum was appended after them). Tool `tools/l5tw_t85_panel.py` (`result` -> `result.json`), tests `tools/tests/test_l5tw_t85_panel.py` (19 passed, `tests_green3.out`). Nothing in `src/`, `tests/`, the mesher or any production default changed; no coupled run.

## 1. What ran (only the README section 4 jobs)

All patch jobs: `scripts/slurm/l5_t85_patch.sbatch`, `--ntasks=8` only, `ETA_LO=0.72` (`eta_bounds` (0.72, 1.0), z 84.23-117.01 m), `GmshBladeMesh` chord-scaled, `span_aspect` 1, `min_band_elements` 2, `min_band_fraction` 1, `web_min_thickness` 0.001, `tip_cap` True, 8 requested modes, snapshot `$SCRATCH/tmp/l5_t51/snap`, tree c9b97f12, no mesher env override (`env overrides that reach the mesher: []` in every job output). Only N differs.

| case | job | partition | state | elapsed | output | json |
|---|---|---|---|---|---|---|
| C0 full blade N20 (`--eta-lo 0`) | 11793520 (chain, 2nd case; 11793503 earlier run 1, absolute metric, 5:36) | sequana_cpu_dev | COMPLETED | 7:40 chain (full20 case 5:26) | `t85_c1-11793520.out` | `patch_full20.json` |
| C1 patch N20 | 11793520 (1st case; 11793507 run 1, 2:07) | sequana_cpu_dev | COMPLETED | 2:13 case | same | `patch_p20.json` |
| C2 patch N30 | 11794246 | sequana_cpu_dev | COMPLETED | 5:43 | `t85_p30-11794246.out` | `patch_p30.json` |
| C3 patch N40 | 11794266 | sequana_cpu_dev | COMPLETED | 12:32 | `t85_p40-11794266.out` | `patch_p40.json` |
| C4 patch N50 | 11794247 | sequana_cpu | FAILED (exit 1) in 1:36 | mesher quality gate: `MeshQualityError ... {'non_positive_jacobian': 0, 'ar_above_limit': 1, 'quad_max_angle_above_limit': 0, 'min_angle_below_limit': 0}` | `t85_p50-11794247.out` | none |
| C5 patch N60 | not submitted | | | | | README 4: "N60 if the N50 job fits and its mesh passes the gate"; the N50 mesh did not pass |

Submission: `submit2.log` (p40 was refused by `AssocMaxSubmitJobLimit` while p30 and p50 were queued, and resubmitted once p30 had completed). A failed mesh gate is reported, not worked around (README 4; T60 precedent). No retry: the mesher is deterministic and no setting was to be changed.

## 2. Gates (README 5), `result.json` `gates`

| gate | value | reference | rel | tol | verdict |
|---|---|---|---|---|---|
| G1 te_95, patch N20 vs stored full N20 (T60) | 1.5250 (`patch_p20.json`) | 1.5321 | -0.46 % | 2 % | PASS |
| G1 tip_skin, patch N20 | 1.31017 | 1.31023 | -0.005 % | 2 % | PASS |
| G1 te_95, patch N30 vs stored full N30 (T60) | 1.4721 (`patch_p30.json`) | 1.4788 | -0.45 % | 2 % | PASS |
| G1 tip_skin, patch N30 | 1.24447 | 1.2447 | -0.019 % | 2 % | PASS |
| G2 K_eff peak panel displacement, patch N20 vs full N20 (box-relative, see section 5) | 384.62 mm | 385.61 mm (`patch_full20.json`) | -0.26 % | 3 % | PASS |
| G3 C0 te_95 vs stored T60 N20 | 1.5321306 | 1.5321306 | 0 | 1e-3 | PASS |
| G4 quality gate, N20 / N30 / N40 | the mesher built the mesh | | | | PASS |
| G4 quality gate, N50 | rejected (`ar_above_limit` 1) | | | | **FAIL**: no N50 numbers exist |
| G4 "no negative pivot message", patch N40 | the job prints no pivot count (the patch command does not record `Solver.negative_pivots`); `patch_p40.json` lowest factor 0.5992 and second 1.0555 (web_end) | | | | **NOT OBSERVABLE; derived: K + K_G has one direction of negative curvature (lambda 0.5992 < 1 < 1.0555), K_eff = K + K_G + K_SP is indefinite** (stored full N40: 0.5985, T39 / T40; L103 one negative pivot at z 112.0-112.5 m) |

G1 on N40 is not graded (README 5 names N20 and N30). For the record, patch N40 against the stored band-only value (an upper bound, T39 / T40, no lobe): te_95 1.4013 vs 1.4151 (-1.0 %); tip_skin 1.18915 vs 1.1892 (-0.01 %); web_end 0.5992 vs 0.5985 (+0.1 %).

## 3. Result table (meshes: patch of `GmshBladeMesh`, `eta_bounds` (0.72, 1.0), N chord divisions as in section 1; `result.json` `patch_table`; amplitude = peak |normal displacement of the loaded TE-region nodes minus that of the cap nodes of their own 1 m slab| under 1 kPa x tributary area, z 94.0-96.5 m, 1 mm = 1e-3 m)

| N | nodes / elements (patch) | te_95 lambda | step | tip_skin lambda | step | lowest lambda (family) | A_K [mm] | step | A_Keff [mm] | step | A_Keff / A_K | amplifier 1/(1-1/lambda_te95) | te_95 lobe, elements per half-wave span x chord |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 20 (`patch_p20.json`) | 14754 / 15224 | 1.5250 | | 1.3102 | | 1.3102 (tip_skin) | 166.51 | | 384.62 | | 2.310 | 2.905 | 35.1 x 9.7 |
| 30 (`patch_p30.json`) | 31076 / 31783 | 1.4721 | -3.47 % | 1.2445 | -5.01 % | 1.2238 (web_end) | 169.75 | +1.9 % | 413.61 | +7.5 % | 2.437 | 3.118 | 46.3 x 15.3 |
| 40 (`patch_p40.json`) | 83739 / 85159 | 1.4013 | -4.81 % | 1.1892 | -4.44 % | 0.5992 (web_end, K_eff indefinite) | 175.60 | +3.4 % | 470.40 | +13.7 % | 2.679 | 3.492 | 122.7 x 20.5 |
| 50 | gate rejected (job 11794247) | | | | | | | | | | | | |
| full N20 control (`patch_full20.json`) | 38485 / 39667 | 1.5321 | | 1.3102 | | 1.3102 | 170.81 | | 385.61 | | 2.258 | 2.879 | 35.1 x 9.7 (T60) |

Observed facts on the lobe columns: between N30 and N40 the te_95 lobe is refined 2.65 x along the span (46.3 -> 122.7 elements) and 1.33 x across the chord (15.3 -> 20.5): N40 is not a uniform refinement of the N30 patch at the panel (the median edges are 0.034 m span x 0.065 m chord at N40, 0.090 x 0.089 at N30; the README 1.1 already records the non-uniformity of N40 outboard of z 95 m). Peak locations: K and K_eff peak at z 95.26-95.39 m at every N (`rel_z_of_max`).

## 4. Comparison with the README's predicted series (section 2 last paragraph and 1.3, flat-plate error law, te_95 only)

| N | predicted | patch measured | measured / predicted - 1 | predicted step | measured step |
|---|---|---|---|---|---|
| 20 | 1.532 | 1.5250 | -0.5 % | | |
| 30 | 1.446 | 1.4721 | +1.8 % | -5.6 % | -3.47 % |
| 40 | 1.417 | 1.4013 | -1.1 % | -2.0 % | -4.81 % |
| 50 | 1.404 | no mesh (gate) | | -0.9 % | |

The levels agree within 2 %; the shape does not: the law predicts the steps shrinking (-5.6, -2.0, -0.9 %), the patch measures -3.47 then -4.81 %, i.e. the second step is LARGER than the first. The pre-set "if the plate law holds ... the patch te_95 series is 1.532 / 1.446 / 1.417 / 1.404" is not met beyond N30 (not met at N40 as a step, met at 1.1 % as a level). N40 is non-uniform (section 3), so the law (uniform scale s = N / 20) is not exactly the series it is compared to; that is a limit of the comparison, not a reading.

## 5. The reading the pre-set rules select (README 2, `read_hypotheses`, applied literally; the finest pair is N30-N40, ratio 1.33 >= 1.25)

* **H-R: NOT DECIDED.** |step lambda| on the finest pair is 4.81 % >= 3 %: no plateau within the meshes available (an earlier pair also moved, 3.47 %). The rule also requires the K_eff amplitude to settle: it does not (+7.5 %, +13.7 %).
* **H-B: NOT SUPPORTED.** It requires every |step lambda| < 3 % from the first pair; the steps are 3.47 % and 4.81 %. Its second prediction does hold on both pairs: A_Keff ratio / (amplifier ratio x A_K ratio) - 1 = -1.7 % (N20-N30) and -1.8 % (N30-N40), inside 10 % (`result.json` `reading.H-B.follows`). Both statements are reported; the rule needs both.
* **H-L: not tested by these runs** (README 2). The traction is a pressure x tributary area, independent of node count and of the BEM strips, and the K-only response moves +1.9 % / +3.4 % with the mesh while the K_eff response moves +7.5 % / +13.7 %.
* The box twist at 0.95 R step below 0.02 deg: NOT COMPUTED, NOT SHOWN (README 2, 6).
* Order of lambda_te_95 and Richardson limit: `order_te_95_last3` is null in `result.json`: `observed_order` returns none because the second step (0.0708) is larger than the first (0.0529): no order p > 0 gives a step ratio d1/d2 below 1 for N20 / N30 / N40; no limit is given.

Consequence: the pre-set rules select NO hypothesis. The lowest-factor te_95 series did not settle within N20-N40 (-3.47 %, -4.81 %), N50 does not exist, so "refine the panel until lambda and the amplitude settle" has not been shown to terminate on the available meshes, and the "mesher matter or physics" question stays open by the pre-set rule. The directional facts reported with their sources: lambda_te_95 and lambda_tip_skin both fall at every step (te_95 1.5250 -> 1.4721 -> 1.4013; tip_skin 1.3102 -> 1.2445 -> 1.1892), the amplitude under K_eff grows faster than lambda alone predicts at N40 (amplifier 2.905 -> 3.492, +20 %; A_Keff +22 %), and the K-only panel response is nearly mesh-stable (+1.9 %, +3.4 %).

## 6. Caveats (each is a fact about the runs, not a reading)

1. **Metric changed after run 1 (post-hoc, declared).** The pre-set says "peak and rms normal displacement of the loaded nodes". Run 1 (jobs 11793503 / 11793507, `run1_absolute_metric/`) used it: K_eff peak 390.75 mm (patch N20) against 509.87 mm (full N20), G2 -23.4 % vs 3 %: FAIL. The cause is geometric: the loaded nodes' absolute displacement includes the cantilever deflection of the whole blade under the traction (K only: 172.6 vs 307.4 mm; the patch is clamped at z 84.2 m, the full blade at the root), which is not a panel quantity. The tool then took the loaded-node displacement minus the mean displacement of the cap nodes of its own 1 m slab (`panel_relative`, test `test_panel_relative_removes_the_slab_rigid_motion_of_the_box`: RED `tests_red2.out`, GREEN `tests_green2.out`); on that metric G2 passes (-0.26 %). The decision was taken after seeing the failed gate: it is not in the pre-set. Sensitivity (the absolute values, all three patch meshes, `max_abs_normal_mm` in each json): the verdicts are the same (H-R NOT DECIDED, H-B NOT SUPPORTED; amplitude steps +7.4 % / +13.6 %; follows -1.8 % / -1.9 %), because both rules are decided by the lambda clauses. With the absolute metric G2 fails, so under the pre-set metric the amplitude is not read at all.
2. **N40 K_eff is indefinite** (lambda_web_end 0.5992 < 1, derived, section 2 G4 row): its static response is that of an indefinite operator; the web-end mode at z 112 m is far from the panel (z 95.3 m), but the N30-N40 amplitude step is read from it. N30 has lambda_web_end 1.2238 (positive definite K_eff, derived from lambda > 1).
3. **N40 is anisotropic at the panel** (section 3): its step is not a single scalar refinement.
4. **The patch is an approximation of the whole blade** (README 4): closes within 0.5 % in lambda at N20 / N30 (G1) and 0.26 % in the response at N20 (G2); N40 has no full-blade counterpart with the same lobe (stored band-only value only).
5. N50 absent: the README expected N50 to give a 3rd point after N40 with a smaller step; the mesher's quality gate refused it (`ar_above_limit` 1, one element); the T60 precedent (N > 30 out of range for ring-based BEM quantities; `odd/tasks/gmsh-chord-scaled-mesh.md`) is the same family of limit.

## 7. NOT SHOWN (README 6 unchanged, plus)

That lambda_te_95 converges to a value in the N20-N40 range or beyond; that the amplitude under the smooth traction is mesh-converged; anything about N50 and N60; the box twist step at 0.95 R; the pivot count of the N40 patch (derived from lambda only); the physical validity of w / h about 27 (README 6). No S5 row, band, tolerance, anchor or registry is touched; no verdict is issued on a row.

## 8. Decisions that remain with the user

* A mesher change (the README 4 sizing rule from the buckling half-wave, or any local refinement option) would change the element sizes of the panel regions of every blade and every L3 anchor on a chord-scaled mesh (S-2, S-4, S-7, V-02, G-C twist) would be re-measured; it is NOT made and NOT proposed as a result: the pre-set rules read neither H-R nor H-B.
* Whether another uniform refinement point (the gate refuses N50 on the patch at the production mesher settings; changing a sizing option to pass it is a mesher decision) is worth its cost, or whether the linear model at w / h about 27 is accepted as the formulation limit (the nonlinear response was never computed, T56 B).
