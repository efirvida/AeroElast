# L5 T89 RESULT (2026-12-20): G1 (strip report) and G2 (patch N40, span_aspect 1.35) of `logs/l5_twoway/t88/STUDY.md` section G

Pre-set: `README.md` (sha256 `preset_sha256.txt`, verified unchanged after both tests: `sha256sum -c` OK). STUDY.md sha256 `a71af14e...44e4c7`, unchanged. Mesher, gates, bands, anchors, registries: untouched. No S5 row gets a verdict. Every number below names its mesh (patch of `GmshBladeMesh`, `eta_bounds` (0.72, 1.0), N chord divisions, `span_aspect` as stated, `min_band_elements` 2, `min_band_fraction` 1, `web_min_thickness` 0.001, snapshot `$SCRATCH/tmp/l5_t51/snap`, no mesher env override: `{}` in every output) and its file.

## 1. G1: the `clean_source` strip report (first mesher stage only; no mesh, no solver)

Method: `g1_clean_report.py` runs the production path `gmsh_blade_from_config(...)._arrays()` and stops when `clean_source` returns (in-process wrapper, no file edited); the arguments the mesher passed are in each json (`clean_source_call`): `tau` 0.25, mode mid, `snap` 0.4, `max_strip_ar` 5.0, `min_band` 2, `shorten_rows` True, `min_band_fraction` 1.0, `size` = c/N and `size_s` = c/N (AR 1); `h` 0.10435 / 0.07826 / 0.06261 m at N30 / N40 / N50. Case files built by `make_case` are byte-identical to the stored T85 ones (`cmp`, N30 / N40 / N50). Each call 20 s of wall time of which `clean_source` 0.06-0.08 s (`g1_n*.out`). Raw: `g1_n30.json`, `g1_n40.json`, `g1_n50.json`; clauses tabulated by `g1_summary.py` -> `g1_summary.out`.

| | N30 (`g1_n30.json`) | N40 (`g1_n40.json`) | N50 (`g1_n50.json`) | prediction (STUDY.md 165, README 4) |
|---|---|---|---|---|
| stations / `n_bands_kept` / `n_bands_merged` | 86 / **0** / 15 | 87 / **2** / 13 | 89 / **2** / 13 | kept at N40 and N50, NOT at N30 |
| kept pair(s) | none | {`seam0`, `layer/TE_reinforcement_SS/end_nd_arc`} and {`layer/TE_reinforcement_PS/start_nd_arc`, `seam1`} | the same two | the TE-reinforcement end line against the TE seam, both sides: **met** (no other pair kept anywhere) |
| the same two pairs at N30 in the merged `bands` list | merged, s 95.580-116.385 m, max gap 22.44 mm | | | context: thin and persistent at N30 too, but not kept |
| `min_gap_m` [mm] | | **6.190** | **6.190** | in [5.4, 8]: **met** at N40 and N50 (both entries) |
| `max_gap_m` [mm] | | 24.54 | 13.46 | not a clause |
| onset `s_from_m` [m] (z = eta L, L 117.01) | | **95.573** | **95.610** | in [95.0, 95.9]: **met** |
| end `s_to_m` [m] | | 115.698 | 115.286 | not a clause |
| intervals of the entry | | 47 | 47 | |
| `row_limits` over the entry's intervals [m] | | min 0.03095, max 0.05356; 41 of 47 intervals in [0.031, 0.04] | min 0.03095, max 0.04121; 42 of 47 | all intervals in [0.031, 0.04]: **NOT met as written** (README 4: "over the intervals of the entry", bounds inclusive, "about" not widened): the minimum is 0.050 mm below 0.031, the maximum 13.56 mm (N40) / 1.21 mm (N50) above 0.04 |

Facts about the row-limit misses (context, not clauses): every interval outside [0.031, 0.04] lies at s 114.15-115.70 m, the outboard end of the strip (N40: 0.03098-0.03095 at 114.15-115.15, 0.04121 and 0.05356 at 115.15-115.70; N50: the same up to 115.29); over the te_95 region the limit is 0.0338 / 0.0336 / 0.0335 / 0.0334 m at s 95.57-96 / 96-97 / 97-98 / 98-99 (identical at N40 and N50, `g1_summary.out`), inside the stated range. The README noted beforehand that 5 x the lower stated gap (5.4 mm) is 0.027 m, below 0.031: the two stated ranges are not both satisfiable at that end.

**Reading the pre-set rules select: the C2 mechanism is CONSISTENT** (the predicted pair is kept at N40 and N50 and is not kept at N30; no other pair is kept; the "mechanism wrong" conditions of STUDY.md 165 are both absent). Tabulated beside it: `min_gap_m`, onset and N50 clauses met; the `row_limits` clause not met as written.

What G1 adds beyond the clauses (derived, D; each from the files named):
* The row side of the 20-30 % gap of STUDY.md C2 closes: the strip pins the rows at `5 x gap` = 0.0334-0.0338 m over z 95.57-99 (`g1_summary.out`), and the stored N40 mesh has median span edge 0.0337 m over the te_95 lobe (`patch_p40.json` `lobe_te_95`) and 32.5-33.5 mm at z 95.6-100 (STUDY.md C2): equal within 1-4 %. Which of the two (strip cap or `min_row_fraction` bound) is "the" cause is not separated: the cap equals 0.5 c/N at those z (STUDY.md C2), both are the same rule.
* The width side stays open: the gap implied by the limit (limit / 5) over z 95.57-99 is 6.67-6.76 mm; the stored mesh measures a 5.4-5.5 mm strip (STUDY.md C2, `arith/anch.out`, `arith/perim.out`): the cleaned chart gap is 21-25 % larger than the mesh strip (the mesh strip is 18-20 % narrower), and STUDY's perimeter estimate 7.7-9.7 mm is 14-45 % above the cleaned gap. So the quantitative gap is moved, not closed: the report's chart gap lies between the two earlier estimates. Why the strip in the 3D mesh is narrower than the chart gap is not shown (G: chart length vs mapped mid-surface edge length).
* The minimum gap 6.19 mm sits at the outboard end (s 114.7 m), so `min_gap_m` is not the gap at the te_95 lobe; the clause is graded as written on the entry.
* The N50 rejection: not addressed by G1 (STUDY.md 166); the strip is kept at N50 too, with the same gaps and the same rows near the lobe.
* The first N40 call was run once to the terminal and once more to store `g1_n40.out` (seconds); the printed numbers of both calls are identical (`min_gap 6.19 mm`, row limits 0.030949619015136924-0.05356150897821891). The stored json is the second call.

## 2. G2: patch N40 with `span_aspect` 1.35 (job 11794501)

Job: `scripts/slurm/l5_t89_patch.sbatch`, `sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t89_ar135 --export=ALL,TAG=ar135,N=40,ETA_LO=0.72,SPAN_ASPECT=1.35` (`submit.log`; accepted at the first submission, no `AssocMaxSubmitJobLimit`, one job, no resubmission, the script not edited while the job was queued or running), `sequana_cpu_dev`, **COMPLETED 0:0, elapsed 00:07:47** (`sacct`; tool `elapsed_s` 405 s; MaxRSS 3.86 GB), output `t89_ar135-11794501.out`, result `patch_ar135.json`. Config gate: the printed `describe` reads `chord_divisions=40 span_aspect=1.35 min_band_elements=2 min_band_fraction=1 ... eta_bounds=(0.72, 1.0) tip_cap=True web_min_thickness=0.001`; `env overrides that reach the mesher: []`. **Q-gate: the mesher built the mesh (41097 nodes, 41849 elements, z 84.23-117.01 m) with its quality gate unchanged: PASS** (the gate raises otherwise). The G2 case file differs from the stored T85 p40 case file in the single line `span_aspect: 1.0` -> `1.35` (`preserve_case_files.out`). The job header shows no tree id (`git: command not found` on the compute node, a difference to T85's header); the tool run is the working-tree `tools/l5tw_t85_panel.py` (sha256 `53185e16...` in `submit_hashes.txt`) on HEAD d7c3ebcd, mesher files identical to the snapshot's.

### 2.1 The te_95 factor against the pre-written predictions (`g2_summary.out`; all lambda are the lowest te_95-family factor by the tool's family rule, no shape correlation; reference values read from `patch_p20/p30/p40.json` of T85)

| mesh | te_95 lambda | step from N30 | file |
|---|---|---|---|
| patch N20, AR 1 | 1.525047 | | `t85/patch_p20.json` |
| patch N30, AR 1 | 1.472095 | | `t85/patch_p30.json` |
| patch N40, AR 1 | 1.401265 | -4.8115 % | `t85/patch_p40.json` |
| **patch N40, AR 1.35** | **1.443364** | **D = -1.9517 %** | `patch_ar135.json` |

d1 = lambda_20 - lambda_30 = 0.05295; d2 = lambda_30 - lambda_G2 = 0.02873; **d2/d1 = 0.5426** (AR 1: 1.34). lambda_G2 is +3.0044 % above the AR 1 value.

| pre-written statement (README 4, intervals inclusive) | condition | status |
|---|---|---|
| chord-only effect small and plate-like | -2 <= D <= -1 | **MET** (D -1.952; 0.048 pp inside the lower edge) |
| span-dominated | -0.5 <= D <= 0 | not met |
| chord-dominated | D <= -3 | not met |
| mesher topology (strip and grading) carries the anomalous part | lambda_G2 >= 1.02 lambda_40 AND d2/d1 < 1 | **MET** (1.443364 >= 1.42929; 0.5426 < 1). README wrote the threshold as 1.42933 from the rounded 1.4013; the full-precision threshold is 1.42929; same outcome |

D is in none of the unclassified gaps ((-1, -0.5), (-3, -2), > 0).

**Reading the pre-set rules select, applied literally:** two pre-written statements are met as written and, by the rule fixed in the README before any number existed (the bins overlap: the topology interval lambda >= 1.42929 contains the whole plate-like bin), **all met statements are reported and none is selected**: chord-only plate-like (H-R) and mesher topology are both compatible with lambda_G2 = 1.4434; the span-dominated and chord-dominated statements are not met. The series N20, N30, N40(AR 1.35) = 1.5250, 1.4721, 1.4434 shrinks regularly (steps -3.47 %, -1.95 %), where the AR 1 series does not (-3.47 %, -4.81 %).

Arithmetic answer to the question of STUDY.md 169 (premise: the AR 1.35 mesh differs from N30 in the chord size only; not additive by construction): of the -4.8115 % of N30 -> N40 (AR 1), the chord refinement at the N30 rows accounts for -1.9517 % (**40.6 %**); the remaining -2.8598 pp (**59.4 %**) comes with changing the span rows from 0.090 m to the doubled 0.034 m and the strip (cannot be split further by G2, as STUDY.md 170 says).

### 2.2 The other quantities (`g2_summary.out`; amplitudes box-relative, T85 metric, 1 kPa x tributary area, z 94.0-96.5 m, K and K_eff = K + K_G + K_SP)

| mesh | nodes / elements | te_95 | tip_skin | web_end | lowest lambda (family, z of its mode) | A_K [mm] | A_Keff [mm] | A_Keff / A_K | te_95 lobe: median span x chord edge [m] (span / chord) | elements per half-wave span x chord (stored convention) |
|---|---|---|---|---|---|---|---|---|---|---|
| N20 AR 1 (`patch_p20.json`) | 14754 / 15224 | 1.5250 | 1.3102 | absent | 1.3102 (tip_skin, 113.118) | 166.51 | 384.62 | 2.310 | 0.1252 x 0.1360 (0.92) | 35.1 x 9.7 |
| N30 AR 1 (`patch_p30.json`) | 31076 / 31783 | 1.4721 | 1.2445 | 1.2238 | 1.2238 (web_end, 112.236) | 169.75 | 413.61 | 2.437 | 0.0905 x 0.0891 (1.02) | 46.3 x 15.3 |
| N40 AR 1 (`patch_p40.json`) | 83739 / 85159 | 1.4013 | 1.1892 | 0.5992 | 0.5992 (web_end, 112.232) | 175.60 | 470.40 | 2.679 | 0.0337 x 0.0647 (0.52) | 122.7 x 20.5 |
| **N40 AR 1.35 (`patch_ar135.json`)** | **41097 / 41849** | **1.4434** | **1.2025** | **0.6902** | **0.6902 (web_end, 112.232)** | **171.53** | **429.59** | **2.504** | **0.0903 x 0.0653 (1.38)** | **46.3 x 20.3** |

* **Lobe geometry as designed:** the AR 1.35 lobe has N30's span rows (median span edge 0.0903 m against 0.0905 m, 46.3 against 46.3 elements per half-wave) and N40's chord rows (0.0653 against 0.0647 m; 20.3 against 20.5): a chord-only refinement of the N30 lobe, element aspect (span / chord medians) 1.38. The lobe's median span edge 0.0903 m, not 0.034 m, is the only observation of the premise "the strip is not kept at AR 1.35" (STUDY.md 169): rows over the lobe are not capped at 0.034 m. **The `clean_source` report at AR 1.35 was NOT obtained** (G1 as written covers AR 1 at N30 / N40 / N50): the premise remains derived from the keep rule of C1, supported by that effect only. The integral row count across the lobe (STUDY.md B1) is NOT COMPUTED (the tool stores no mesh); the stored-convention count is given.
* Peak panel displacement (A_Keff) sits at z 95.34 m (95.26-95.39 m at the AR 1 meshes). K_eff peak against the other meshes: +3.86 % vs N30, -8.68 % vs N40 AR 1 (N30 -> N40 AR 1: +13.73 %; N20 -> N30: +7.54 %). K-only peak: +1.05 % vs N30, -2.32 % vs N40 AR 1 (N30 -> N40 AR 1: +3.45 %). A_Keff / A_K: 2.504 against 2.437 (N30) and 2.679 (N40 AR 1). The traction is the same pressure x tributary area (area 7.4537 m2, resultant 7453.6 N at AR 1.35; 7497 N at N40 AR 1, 7411 N at N30, `t88/arith/platelaw.out`).
* tip_skin lowest lambda 1.2025: -3.37 % vs N30 (N30 -> N40 AR 1: -4.44 %). No pre-written rule applies to it.
* The lowest eigenvalue of the AR 1.35 patch is a web-end mode, lambda 0.6902 < 1 at z 112.232 m (8 nodes, 2.4 x 6.1 elements per half-wave; second web_end mode 1.1815): `K + K_G` has a direction of negative curvature (derived, as in T85: the patch tool records no pivot count), so the K_eff of this mesh is indefinite and the K_eff amplitude is read from an indefinite operator, exactly as at N40 AR 1 (0.5992). The web-end value moved 1.2238 (N30) -> 0.6902 (AR 1.35) -> 0.5992 (AR 1): not a function of the te_95 rows alone and not convergent; no statement about it is made here.
* T85's gates G1-G3 (patch against full blade at N20 / N30, C0) do not apply to this mesh; none was run. The hypothesis rules `read_hypotheses` (H-R, H-B) are not applied to the single AR 1.35 point (README 4).

## 3. What remains undecidable (and what these two tests do not show)

* **Rows versus strip** (STUDY.md 170): both change together between AR 1.35 and AR 1 at N40; G2 gives the sum of their effect (-2.86 pp of -4.81 %), not the split. Separating them needs an option that switches the strip rule (M1) or a uniform refinement path (M3); neither exists, none was asked.
* **Plate-like chord refinement versus mesher topology:** the two met statements overlap; lambda = 1.4434 is compatible with both, and only the first reading (-1.95 % for the chord at the N30 rows, the plate-like bin) is a quantity measured here; whether the remaining -2.86 pp is element resolution of the doubled rows (an H-R effect) or the strip is not decided. G1 shows the strip exists and pins the rows at N40 / N50 but says nothing about its stiffness effect.
* Whether the strip is kept at AR 1.35 (premise of G2; not observed).
* A single value of `span_aspect`: no dependence on it, no order, no limit, no converged lambda; the series N20 / N30 / N40(AR 1.35) has three points of three different refinement types.
* The patch is an approximation of the whole blade (T85 caveat 4); no full-blade N40 AR 1.35 counterpart; the N40-type web-end mode makes K_eff indefinite on this mesh too (A_Keff caveat above).
* Nothing about N50 beyond its strip report (no N50 mesh exists), nothing about the coupled quantities (N30 -> N40 never run coupled), no S5 row.
* The integral row count across the lobe and the element-level aspect ratios, min angles and Jacobians of this mesh: NOT COMPUTED / NOT STORED (the tool keeps no mesh; only the lobe's median edges).

## 4. Evidence of the tool change (test-first)

`tools/l5tw_t85_panel.py`: `make_case(..., span_aspect=None)` (refuses non-finite or <= 0 before writing anything; the key is written only when the option is given), `patch --span-aspect` (default None) and `patch --out-dir` (default `logs/l5_twoway/t85`, the old hard-coded directory: without it the job would have written into the read-only T85 directory). RED `tests_red.out` (3 failed, 20 passed: `make_case() got an unexpected keyword argument 'span_aspect'`, `Namespace has no attribute 'span_aspect'`), GREEN `tests_green.out` (23 passed = the 19 existing + 4 new), PRESERVE: the 19 existing tests pass in the same file; the byte-for-byte test of the default case file; the parser-defaults test; `preserve_case_files.out`: `make_case` without the option reproduces byte for byte the stored T85 case files p20 / p30 / p40 / p50 / full20. Ruff on the two changed files and the two scripts: all checks passed.

## 5. Files and scratch

`README.md`, `preset_sha256.txt`, `g1_clean_report.py`, `g1_n{30,40,50}.json` / `.out`, `g1_summary.py` / `.out`, `cases/{g1_n30,g1_n40,g1_n50,ar135}/case/solid.yaml`, `patch_ar135.json`, `t89_ar135-11794501.out`, `submit.log`, `submit_hashes.txt`, `tests_red.out`, `tests_green.out`, `preserve_case_files.out`, `g2_summary.py` / `.out`, `RESULT.md`, `log_entry_proposed.md`. Scratch outside the worktree (named for removal by the parent): `$SCRATCH/tmp/l5_t89/{g1,diff.31Fs,job-11794501}`.
