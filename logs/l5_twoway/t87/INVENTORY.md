# L5 T87: inventory of everything derived from the style-2 SONATA output (no runs)

Written 2026-12-20, tree HEAD `f43e53f8`. Question (user, 2026-12-20, verbatim): "¿Abro la tarea para adoptar la tabla SONATA con cutoff_style 0 como pala de referencia, re-midiendo las referencias de L3 que dependen de ella?" -> "Primero un inventario sin corridas". This file is the inventory. **It decides nothing**: no verdict, no recommendation to adopt or not, no band, anchor, store row, registry entry, tool, test, source or deck touched.

## 0. How it was made, and its limits

* Read only: the feature document from the top to `## Log` plus Log entries L200 and L203 (`odd/tasks/l5-two-way.md:1768`, `:1778`); (disclosure: the `sed` range I used to print L200 also displayed the first 3000 characters of the adjacent L201 and L202 lines; nothing from them is used here except numbers that are also in the T85 / T86 task lines and in `logs/l5_twoway/t86/RESULT.md`); `logs/l5_twoway/t84/{README,RESULT}.md` and its stored json; the L3 documents named in the request: `thesis-validation-plan.md` in full; `l3-closure.md`, `l3-v2-closure.md`, `validation-l3-b3-audit.md` by grep of every SONATA line (9 / 48 / 9) plus targeted reads; `l3-cross-model-multiblade.md` NOT opened (its content is carried by `docs/validation_cross_model.md`, which I grepped and read at the cited lines, see N11); `l3-outboard-section-stiffness.md` and `l5-causal-study.md` by grep; tools, scripts, `tests/`, `docs/validation/`, `src/` by bounded grep; `$SCRATCH/l5_twoway/**` blade files by sha256 (find, maxdepth 6).
* Arithmetic only, in `logs/l5_twoway/t87/inventory_arith.py` (output `arith.out`, 1 s, login node): deck / style-2 / style-0 diagonals at the 26 deck stations, from three stored tables. It reproduces T84's `new / old SONATA` means (EA 1.0847, EI_edge 1.0543, EI_flap 1.0814, GJ 1.0143 over eta 0.25-0.65; `RESULT.md:41`). Mapping of the deck-frame diagonals: K[3,3] = EI_edge, K[4,4] = EI_flap (checked against the stored L3 ratios at eta 0.50 / 0.80: SONATA-2026 / deck flap 0.880 / 1.000, edge 0.927 / 0.819, `l3-outboard-section-stiffness.md:171`; `arith.out` rows 0.50 and 0.80 give 0.881 / 0.999 and 0.937 / 0.811 on the raw diagonals).
* No job, no solver, no SONATA, no OpenFAST, no BeamDyn, no test, no rebuild. One by-product: `logs/l5_twoway/t87/__pycache__/` (created by an import of the arithmetic module; inside the allowed surface, not removed because deleting is not allowed).
* Labels: **(S)** a number quoted from a stored file; **(M)** measured by T84 and stored; **(D)** derived by arithmetic in this unit, never measured; **(NE)** NOT ESTIMABLE WITHOUT A RUN. Mesh: every SONATA table is mesh 400 (SONATA's own mesh), every shell number N20 (AGENTS.md rule 9 applies to any later re-measurement; nothing here is a new number on a mesh).
* "Style-2 table" = the SONATA output of `tools/l7n_sonata.py` (cutoff_style never passed, SONATA default 2). "Style-0 table" = `logs/l5_twoway/t84/sonata_style0_table.json` (27 stations, 26 on the deck grid, base variant only).

## 1. Provenance

### 1.1 Who calls SONATA (every `Blade(...)` call found in `tools/`, `scripts/`, `src/`, `tests/` and the one-off scripts under `logs/chord_scaled/` and `logs/l3*/`; every caller except G5 omits `cutoff_style`)

| id | caller | evidence | style | what it produced |
|---|---|---|---|---|
| G1 | `tools/l7n_sonata.py` (IEA-15 v2 yaml, 26 deck stations, mesh 400, variants `base` and `noadh`) | `tools/l7n_sonata.py:44-49` (`Blade(name=..., filename=yaml_path, flags=flags, stations=[eta])`, no `cutoff_style`); T84 cause: `logs/l5_twoway/t84/RESULT.md:36` | 2 (default) | A01-A06 |
| G2 | `tools/l3xm_t9_sonata.py` (generalised copy: IEA-22, IEA-3.4, IEA-15 probes) | `tools/l3xm_t9_sonata.py:3`, `:131` | 2 (default) | A17-A20 |
| G3 | `tools/l3_w1_sonata_export.py`, `tools/l3_w1_sonata_variants.py` (single-station geometry / TE variants, 2026 and 2021 SONATA) | `tools/l3_w1_sonata_export.py:16`; `tools/l3_w1_sonata_variants.py:22` | 2 (default) | A16 |
| G4 | `tools/l3_w2_sonata_cap.py` (cap area per material, 2026 and 2021 SONATA) | `tools/l3_w2_sonata_cap.py:27`; `logs/chord_scaled/w2/run_sonata.sh` | 2 (default, "same in 2021 and 2026", `l3-outboard-section-stiffness.md:153`) | A16 |
| G6 | one-off scripts of the L3 T3 / T4 runs | `logs/chord_scaled/t2/run_t3.py:11`, `logs/chord_scaled/t3/mats.py:5`, `logs/chord_scaled/t4/mats2021.py:7` | 2 (default) | A16 |
| G5 | `tools/l5tw_t84_sonata.py` (explicit style) | `tools/l5tw_t84_sonata.py:43`, `:52` | 0 and 2 (control) | `logs/l5_twoway/t84/` (NOT a style-2 artefact of the old kind; the style-0 table and the style-2 control areas) |

Station 0.55 note: with style 2 SONATA fails at 0.545 / 0.549 / 0.550 / 0.551 (`Geom2d_BSplineCurve::InsertKnots`, `logs/l3v2/p7n71/sonata/status.json:22`, `sonata_extra/status.json`) and every table built from it carries a linear interpolation of 0.50 and 0.555 there (`tools/l7n_bd.py:45-63`, `tools/l5tw_t3_blade.py:5`). The `noadh` variant (`split_quads=True`) built 0.55 directly (26 of 26 ok, `sonata_noadh/status.json`). The style-0 table built 0.55 directly (`RESULT.md:37`).

### 1.2 Artefacts derived from the style-2 output (21 groups)

Counted per stored product or per product family with one provenance. File / directory counts are inside the row.

| id | artefact | path | derived how (evidence) |
|---|---|---|---|
| A01 | SONATA station files, base | `logs/l3v2/p7n71/sonata/eta_*` (26 dirs: 24 ok, 0.55 FAILED, 0.70 cached) | G1 via `logs/l3v2/p7n71/sonata.sbatch:13`; `sonata/status.json` (yaml sha af51499e, mesh 400) |
| A02 | probes around the failing station | `logs/l3v2/p7n71/sonata_extra/` (4 dirs: 0.555 ok, 0.545 / 0.549 / 0.551 failed) | G1; `sonata_extra/status.json` |
| A03 | SONATA station files, `noadh` (TE adhesive cells deleted) | `logs/l3v2/p7n71/sonata_noadh/` (26 dirs, all ok) | G1 variant `noadh`; `sonata_noadh/status.json` |
| A04 | S14 section table, base (K, M, 26 deck stations, 0.55 interpolated) | `logs/l3v2/p7n71/sections/sonata_yaml.json` | `tools/l7n_tables.py:57` |
| A05 | S14 section table, `noadh` | `logs/l3v2/p7n71/sections/sonata_noadh.json` | `tools/l7n_tables.py:57` |
| A06 | shear-centre / tension-centre tables | `logs/l3v2/p7n71/sections/centres_deck_sonata.json`, `centres_deck_noadh.json` (2 files) | `tools/l7n_tables.py:68` |
| A07 | BeamDyn on A04 / A05 term-swapped variants (L3 T71) | `logs/l3v2/p7n71/{bd_main,bd_comp,bd_main_noadh,bd_comp_noadh}.json`, `bemtwist.json`, `report_*.txt` (the last two come from `tools/l7n_bemtwist.py` / `tools/l7n_report.py`, which the consumer grep lists; their contents were not opened) | `tools/l7n_bd.py:30-31`, `logs/l3v2/p7n71/bd.sbatch:15-17` (12 tasks, limit 19 min) |
| A08 | L3 phase-7 products that read A04 / A05 (T72, T73, T80) | `logs/l3v2/p7p72/`, `p7q73/`, `p7w80/` | `tools/l7p_recon.py:97`, `tools/l7q_report.py:70-75`, `tools/l7w_bd.py:65` |
| A09 | the L5 reference blade (BeamDyn blade file, K and M of the same run) | `logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat` (sha256 `7fd81ce3...`) | `tools/l5tw_t3_blade.py:3-5`, `:24` from A04; T84 gate G-C0 rebuilds it byte for byte (`RESULT.md:17`) |
| A10 | OpenFAST flexible decks and runs on A09 | `$SCRATCH/l5_twoway/`: 39 directories carry `7fd81ce3` (t3 8 = flex + 7 sanity, t38 15, t38b 6, t44 6 = the q0 ladder, t52 3, t5d 1) | `tools/l5tw_t3_run.py:97` default `--blade`; sha256 of every `*BeamDyn_blade*.dat` (find maxdepth 6, T87) |
| A11 | OpenFAST rigid twins on A09 (stiffness x1e3, mass = the table's M) | `$SCRATCH/l5_twoway/`: 107 directories carry `fc143a7d` (t3 1, t31 9, t38 47, t38b 11, t44 37, t80 2). Check: K = 1e3 x A04 K to 0.0 and M = A04 M to 0.0 (T87 arithmetic). Decks with `CompElast 1` ignore the file: which of the 107 run BeamDyn was not tabulated | `tools/l5tw_t3_run.py:5`; `logs/l5_twoway/t3/report.md:38` |
| A12 | BeamDyn-standalone copies of A09 | `$SCRATCH/l5_twoway/`: 255 directories carry `d5e9f816` (K, M identical to A04 to 0.0): t15 5, t17 5, t22 5, t23 5, t24 5, t27 10, t28 10, t52 58, t53 61, t5d 14, t5f 5, t68 5, t75 6, t76 8, t82 48, t84 5 (`bd_old`, the control) | `tools/l5tw_t53_bd.py:34`, `tools/l5tw_t76_read.py:35`, `tools/l5tw_t84_bd.py:24` |
| A13 | q0 reference products (OpenFAST + A09, DT ladder, Richardson) | `logs/l5_twoway/t44/dt_refs5.json` (`q0_last`, e.g. power 15.2548 line 20), `dt_refs.json`, `decks_ref_*.json`, `means.json`; `logs/l5_twoway/t47/`; `logs/l5_twoway/t3/{means,means_raw}.json`, `report.md`, `table.md` | `tools/l5tw_t47_rebase.py:25-37` (SPEC and RIGID rows); `odd/tasks/l5-two-way.md:36`, `:104`, `:107` |
| A14 | BeamDyn same-load products (stored results) | `logs/l5_twoway/t5d/cross_bd.json`, `t5f/cross_n20.json`, `t14/*`, `t2/run/*sonata*`, `t52/{cross_t51,cross_t51_dt001,probe,recip,decomp*}.json`, `t53/*`, `t68/bd_*.json`, `t75/` (BeamDyn job FAILED, "negative scale"), `t76/bd_m5.json`, `t82/{table,bd_variants}.json`, `t84/bd_old.json` | scripts and tools of A12 (`tools/l5tw_t2_run.py:3`, `l5tw_t5d_cross.py:5`, `l5tw_t5f_cross.py:4`, `l5tw_t14_run.py:4`, `l5tw_t52_probe.py:5`, `l5tw_t75_read.py:114`, `l5tw_t76_read.py:35`) |
| A15 | T79 section tables with a SONATA column | `logs/l5_twoway/t79/{tables.md,clt_stations.json,eb_reproduction.json,RESULT.md}` | `tools/l5tw_t79_report.py:25`, `tools/l5tw_t79_eb.py:25` |
| A16 | L3 w1 / w2 / T3 / T3b / T4 SONATA logs (2026 and 2021 versions) | `logs/chord_scaled/w1/{metrics.txt,geom_*,factors_e80.txt,webcut_*}`, `w2/*.log`, `t2/{run_t3.py,cmp.py}`, `t3b/`, `t4/{s2026.log,s2021.log}`. The raw outputs `$SCRATCH/tmp/{t3,t3b,t4,w2}` no longer exist (N02) | `odd/tasks/l3-outboard-section-stiffness.md:86` (T3 first run), `:108` (T3b), `:136-154` (T4 / T9 cap areas), `:170-176` (W1) |
| A17 | IEA-15 cross-model BD + SONATA | `logs/l3xm/t2/blades/blade_{adh,noadh}.dat`, `logs/l3xm/t2/results.json`, `logs/l3xm/iea15/N20/ei_sonata/` | `tools/l3xm_blade.py:245-247`, `tools/l3xm_t13_ei_sonata.py:35-40`, `tools/l3xm_t2_run.py:5-11` (reads A01-A05) |
| A18 | IEA-22 SONATA tables and BD blades | `logs/l3xm/iea22/sonata/{base,noadh}` (34 + 34 station dirs), `iea22/bd/iea22/N20/bd_prep/blades/blade_{adh,noadh}.dat`, `iea22/N20/ei_sonata/` | G2; `tools/l3xm_blade.py:278-280`, `:297` |
| A19 | IEA-3.4 SONATA tables and BD blades | `logs/l3xm/iea34/sonata/{base,noadh}` (21 + 21), `iea34/t16/sonata/base` (19), `iea34/bd/iea34/N20/bd_prep/blades/blade_{adh,noadh}.dat`, `iea34/N20/ei_sonata/`, `logs/l3xm/t19/` | G2; `tools/l3xm_t13_ei_sonata.py:40-41`, `tools/l3xm_t19_bd.py:46` |
| A20 | refined SONATA sets of the cross-model blades | `logs/l3xm/t24/sonata/` (8 status files, 185 station dirs; S* = 141 stations IEA-22, 115 IEA-3.4), `logs/l3xm/t9/sonata/` (33 station dirs, probes and pins) | G2; `docs/validation_cross_model.md:856` |
| A21 | numbers and verdict texts that quote A01-A20 | see section 2, rows D18-D29 (documents, one store-row note, tools tests) | -- |

Counts: 21 groups; 8 style-2 caller files in 5 rows (G1-G4, G6) plus the T84 control caller G5.

### 1.3 Beam references that do NOT come from our SONATA runs (checked by arithmetic on the stored files unless stated)

| id | reference | where | source / evidence |
|---|---|---|---|
| O01 | upstream IEA-15 BeamDyn blade (the "deck") | `tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat` (26 stations) | shipped with the turbine; its provenance is "SONATA/ANBA4" (`tests/IEA15MW/validation papers/github-IEA-15-240-RWT/ReleaseNotes.md:25`; `l3-outboard-section-stiffness.md:44`); it is the arbiter of S-1, S-2, S-7, V-03, V-05 (`validation-l3-b3-audit.md:541`, `docs/validation/contract.yaml:2242`). NOT our driver's output (see 1.4 for whether it is style-2-like) |
| O02 | upstream IEA-15 ElastoDyn blade | `tests/IEA15MW/reference/IEA-15-240-RWT_ElastoDyn_blade.dat` (sha `d36381fc`, same file in `of_bd_modal/ed_blade.dat`) | upstream deck; "the ElastoDyn arbiter" of S-4 (`AGENTS.md:172`). No ElastoDyn blade file derived from SONATA was found (N06) |
| O03 | BeamDyn static reference results (S-2) | `tests/IEA15MW/bd_static/LC*-p*/blade.dat`: K = deck K to 0.0 (T87 arithmetic, sha `5103f4e3`) | deck |
| O04 | BeamDyn / OpenFAST modal references (S-4) | `tests/IEA15MW/of_bd_modal/bd_blade.dat`: K = deck K to 0.0 (sha `606be173`); the other `of_bd_modal/*` and `bd_freevib/*` blades are synthetic uniform / box beams (2 stations) or the deck with ONE diagonal modified (`eiek13A/B`: one bending diagonal x0.95 / x0.91 on average, the other three diagonals identical to the deck; `eiek13c0` = the deck), checked by diagonal ratios in T87 | deck |
| O05 | the deck-based OpenFAST decks of L5 | `$SCRATCH/l5_twoway/openfast/{flex,rigid}` (L9), `t3/common`, `t38/deck_*`, `t3/sanity/static_deck_*`: shas `fd21470e`, `90ca4de6`, `bbc76b78` (deck, deck x1e3) | `odd/tasks/l5-two-way.md:36` (T3 "deck vs SONATA reference deltas side by side") |
| O06 | BeamDyn-standalone deck copies | 15 + `l5_oneway/bd_t3prod` 3 + `l7c/{bd,bd_orig,explore_a}` 25 directories, sha `4bf3d63e` (K = deck to 0.0) | `$SCRATCH/l5_twoway/t76/bd_m5/deck_*`, `t52/bd-probe-*`, `$SCRATCH/l7c`, `$SCRATCH/l5_oneway`; the `l7c` and `l5_oneway` files were searched with maxdepth 5 only |
| O07 | independent thin-wall laminate integral of the yaml (T79) | `logs/l5_twoway/t79/clt_stations.json` | `tools/l5tw_t79_yaml.py:77`; no SONATA, no shell, no deck (`logs/l5_twoway/t79/RESULT.md`); style-0 / CLT ratios in `logs/l5_twoway/t84/RESULT.md:43-44` |
| O08 | CalculiX solid sections and shell parity | `logs/chord_scaled/w1/solid_filler_3d.txt`, `logs/l3v2/p7p72`, `ccx_s7_parity_n20.json`, `logs/l3xm/**/ccx*` | own S8R / C3D20R models of the yaml; NOT SONATA. (The L3 comparisons AGAINST SONATA are A-rows.) |
| O09 | analytic and published references | `tests/validation/benchmarks`, D-Tube, UL elastica, Ko 2017, Zhou et al. 2025 (Energy 336:138488), Gaertner 2020 Table 5-2 | `AGENTS.md:176`, `docs/validation/rows/`, `odd/tasks/thesis-validation-plan.md:23`, `l3-closure.md:1587` |
| O10 | OpenFAST AeroDyn rigid references of L4 | `$SCRATCH/l5_twoway/openfast/rigid` (deck x1e3) | `odd/tasks/l4-bem-rigid-closure.md` has no SONATA line (grep count 0) |

### 1.4 Is the upstream deck itself style-0-like? (arithmetic, stored tables only; `arith.out`)

Ratios of the three 26-station tables (deck frame diagonals; mean of per-station ratios; EA / EI_edge / EI_flap / GJ / mass):

| band | style-2 / deck | style-0 / deck | style-0 / style-2 |
|---|---|---|---|
| eta 0.25-0.65 (D) | 0.986 / 0.884 / 0.931 / 0.938 / 0.968 | 1.070 / 0.932 / 1.007 / 0.951 / 1.021 | 1.085 / 1.054 / 1.081 / 1.014 / 1.055 |
| eta 0.20-0.85 (D) | 0.989 / 0.872 / 0.956 / 0.951 / 0.971 | 1.059 / 0.919 / 1.019 / 0.964 / 1.016 | 1.071 / 1.054 / 1.066 / 1.014 / 1.046 |

Station values (D; style-2 / deck | style-0 / deck; EA, EI_edge, EI_flap, GJ, mass):

| eta | style-2 / deck | style-0 / deck |
|---|---|---|
| 0.30 | 0.974 0.818 0.911 0.905 0.935 | 1.058 0.852 0.990 0.914 0.983 |
| 0.40 | 0.982 0.862 0.906 0.931 0.959 | 1.073 0.904 0.986 0.942 1.016 |
| 0.50 | 0.989 0.937 0.881 0.906 0.982 | 1.077 1.021 0.950 0.918 1.044 |
| 0.60 | 0.991 0.940 0.879 0.905 0.987 | 1.069 0.979 0.939 0.918 1.039 |
| 0.80 | 0.991 0.811 0.999 0.962 0.979 | 1.022 0.851 1.023 0.974 1.001 |

Reading as arithmetic, not as a verdict (D): over eta 0.30-0.80 the deck's EA is 1-3 % above the style-2 EA and 2-7 % below the style-0 EA; the deck's EI_flap is 10-14 % above the style-2 value at 0.30-0.60 and 1-6.5 % above the style-0 value there, and equals the style-2 value at 0.80 (2 % below style 0); the deck mass is 1.3-7 % above style 2 over 0.30-0.60 and 1.6-4.2 % below style 0 over 0.40-0.60 (1.8 % above style 0 at 0.30). So neither table reproduces the deck in all four stiffnesses and the mass. Stored evidence beside it: SONATA 2021 (default style 2) reproduces deck EA 1.004 and flap 1.001 at eta 0.50 (`l3-outboard-section-stiffness.md:171`), and loses 9.0 % of the CarbonUD area at 0.50 (`:152`); L19 concluded "the deck reproduces SONATA's reduced cap" (`:154`, inferred). Nothing in the repository states which `cutoff_style` the deck was made with (N01).

## 2. Dependents

Columns: what consumes which artefact; direction / size if the style-0 table replaced it; label. "T84 ratios" = style-0 / style-2 (section 1.4, last column).

### 2.1 L5 rows (S5 closing table, `tools/l5tw_t47_rebase.py:25-37`; `logs/l5_twoway/t74/budget.md` row set)

Already measured against the corrected OpenFAST q0 BESIDE q0, q0 not replaced (T84, `RESULT.md:60-87`, `result_numbers.json` `verdicts`). The reference side (OpenFAST + A09) is the only SONATA-dependent side: our shell runs do not read SONATA (section 3, X01).

| id | row | consumes | change under style 0 | label / evidence |
|---|---|---|---|---|
| D01 | P1 power, P2 torque, P3 thrust (flexible, vs OpenFAST flexible q0) | A13 (flex ladder on A09) | production: P1 / P2 -0.13 -> -0.18 % (PASS, PASS), P3 +1.91 -> +2.13 % (PASS, PASS); colours unchanged in the four configurations | **M**, `RESULT.md:67-68`, `result_numbers.json` P1-P3 |
| D02 | R1-R3 rigid power, torque, thrust vs OpenFAST rigid | A11 (rigid twin: A09 mass, K x1e3), `dt_refs5.json` rigid keys (`:65`) | none measured. The only measured pair, SONATA x1e3 vs deck x1e3, differs by 0.000 % in 4 printed digits (resolution about 0.03 %) with a mass difference <= 1.4 %. T84 reused the stored rigid runs with the OLD mass. Effect of the style-0 mass (+5.5 % in 0.25-0.65, D) on the rigid means: **NE** (expected below that resolution, not shown) | `logs/l5_twoway/t3/report.md:36-38`, `table.md:13`; `RESULT.md:60` |
| D03 | D1-D3 flexible-minus-rigid thrust, power, torque (nodal reported, CCBlade diagnostic) | A13 (flex and rigid q0) | nodal D1 +9.45 -> +10.79 % RED -> RED, D2 +9.43 -> +10.77 RED -> RED, D3 -8.31 -> -9.72 RED -> RED (production); CCBlade-integral D1 / D2 -4.99 -> -3.83 PASS -> PASS, D3 -12.28 -> -13.62 RED -> RED; other three configurations RED -> RED | **M**, `RESULT.md:69-70`, `result_numbers.json` D1-D3 |
| D04 | F1 tip flap | A13 | production -5.86 % RED -> -0.22 % PASS; box_skin -1.09 -> +4.84 PASS; follower -7.82 -> -2.29 PASS; both -3.51 -> +2.28 PASS. Linear term -7.56 -> -2.23 % (BDlin), nonlinear +2.21 -> +1.87 % | **M**, `RESULT.md:51-52`, `:71` |
| D05 | E1 tip edge | A13 | production -8.64 % RED -> -3.43 % PASS; box_skin -5.70 -> -0.33; follower -7.94 -> -2.69; both -5.01 -> +0.41 (all PASS). Linear term -4.22 -> +1.04 %, nonlinear -2.41 -> -2.77 % | **M**, `RESULT.md:53-54`, `:72` |
| D06 | W1 / W2 / W3 twist at 0.6 / 0.8 / 0.95 R | A13 | production -56.54 -> -58.00 %, -9.18 -> -13.04 %, +17.76 -> +13.95 %, all RED -> RED; the twist ladder is not in the asymptotic regime (observed order 0.20 / 0.57 / 0.29, `RESULT.md:61`) | **M**, `RESULT.md:73-75` |
| D07 | Z1-Z4, Z7-Z9 as stored (ours vs Zhou's own numbers) | none (reference = the paper) | none; listed only so that every Z row is accounted for (the OpenFAST-based attribution of Z5 / Z6 is D08) | see X06 |
| D08 | Z5 / Z6 attribution (ours-minus-OpenFAST part of the Zhou-configuration delta; T73 / T86 band swaps) | A10 (T38 `flex_bem_lc`: BeamDyn profiles `TDxr`, `TDyr`, `RDzr` of the SONATA blade, tilt 0 / precone 0, loose DT 0.01) and the OpenFAST Zhou-configuration references `flex_bem*` | the "OpenFAST side" of the pp attributions (+1.934 pp thrust part, W1 + W2 -1.4668 pp, flap -0.3731 pp) is a style-2 product. Direction by the T84 q0 result: the flexible OpenFAST tip flap / edge fall (-5.66 % / -5.40 % of the old q0 in the T3 configuration, M) but this is another configuration (tilt -6 / precone -4, DT -> 0): **NE** for the Zhou configuration | `odd/tasks/l5-two-way.md:147` (T86: the +1.934 pp part, -1.4668 / -0.3731 pp), `:133` (T73), `:131` (T71); `logs/l5_twoway/t86/RESULT.md:5` (the profiles come from `$SCRATCH/l5_twoway/t38/flex_bem_lc/run.out`) |
| D09 | T38 coupled flexible OLAF campaign (flex_w1, w1z, w2, w4, w8, w8z) and its twins | A10 (15 dirs t38 + 6 t38b), A11 | `+0.5537 pp (16 %)` fluid term vs the `+3.3883 pp` delta gap and the twin-vs-coupled offsets `-1.020 / -0.735 pp` were measured on the style-2 flexible blade; the deformation that feeds the twins is style-2: **NE** | `odd/tasks/l5-two-way.md:98`; the flexible OLAF job durations are in `logs/l5_twoway/t38/README.md:653-654` |

### 2.2 L5 structure-side studies (all read A09 / A12 / A13 or the loads of runs measured with them)

| id | unit | consumes | change under style 0 | label / evidence |
|---|---|---|---|---|
| D10 | T68 per-row linear / nonlinear terms (F1 lin -7.56 %, E1 lin -4.22 %) and T5d / T5f / T14 / T52 / T53 decompositions that quote BDlin / BDnl on the t51 / t64 fields | A12, A14 | t64 field: measured (D04 / D05). Other fields (t51 for T52 / T53, N30 of T5f / T14): same-shape loads would see the BDlin tip scale by the t64 factor, **flap 0.9476, edge 0.9450 (D)** (new / old BDlin on t64, `result_numbers.json`); the T52 H-E1a closure terms (+9.114 % structure / loads / closure split, `odd/tasks/l5-two-way.md:112`) move by these factors on the structure part only; the BDnl and closure parts: **NE** | **D** with M inputs (`arith.out` section 2); `RESULT.md:51-54` |
| D11 | T74 non-mesh uncertainty budget, "reference uncertainty" rows | A13 | the budget rows compare u_row against the gap to q0; the gaps of F1 / E1 changed (D04 / D05); the reference ladder uncertainty is 0.00078 m on the corrected flap (`RESULT.md:61`); the budget was not recomputed by T84 (its README lists only the T68, T79 and T82 tools as imported); a recomputation would be a login-node read | S, `odd/tasks/l5-two-way.md:134` |
| D12 | T75 flap-stiffness swap (BeamDyn K55 x f on A09) | A12 | its BeamDyn job FAILED ("negative scale", `logs/l5_twoway/t75/job-t75_bd-11792328_FAILED_negative_scale.out`); the swap's f is directly comparable to the style-0 EI_flap factor 1.081 (0.25-0.65) / 1.066 (0.20-0.85) (D); I did not read T75's calibrated f | `tools/l5tw_t75_bd.py:154-174`; `odd/tasks/l5-two-way.md:135` |
| D13 | T76 parked / rotating BeamDyn section profiles (deck vs SONATA, L180 shell / SONATA -7.43 .. -7.61 %) | A12, A14 (`t76/bd_m5.json`) | flap term of the same loads: BDlin tip x0.9476 -> shell - BDlin -2.23 % (M, t64 field, rotating); parked and K_G split: shell / SONATA with the centrifugal part +0.53 pp (S) unchanged by construction; modal and static products of the parked case: **NE** (the T76 products were not recomputed) | `odd/tasks/l5-causal-study.md:118`; `tools/l5tw_t76_read.py:35`, `:191` |
| D14 | T79 section arbiter, SONATA column, and the reproduced Euler-Bernoulli tips (shell / SONATA -8.145 % flap, -4.101 % edge) | A15, A04 | style-0 / T79 integral over 0.25-0.65: EA 0.995, EI_edge 0.928, EI_flap 0.940, GJ 0.970 (was SONATA / CLT 0.869 flap, 0.880 edge, 0.950 GJ) (S, `RESULT.md:43`); EB tips with the reference scaled by the t64 BDlin factors: flap -3.07 %, edge +1.48 % (D) against the measured same-load M -2.36 % / +1.10 % of q0 new (`arith.out`); the "SONATA-right branch" of the T79 pre-set was not met at any station with the old table: the style-0 numbers are stored (S), a re-read of that branch is a login-node recomputation | `odd/tasks/l5-two-way.md:139`; `logs/l5_twoway/t79/RESULT.md:100` |
| D15 | T82 discretisation sensitivity of q0 (order_elem, refine, Gauss count; W3 not settled in order) | A12 (`bd` 48 dirs) | the sensitivity of the corrected blade to its own discretisation: **NE** (the T82 variants were run on A09 only; the corrected-table gate G-B1 / G-C1 are at q0 settings) | `odd/tasks/l5-two-way.md:143`; `logs/l5_twoway/t82/README.md:124` |
| D16 | Earlier one-way gate and cross-applications: T2 (shell vs BD SONATA and deck), T5d, T5f, T14 (twist split: SONATA K44 vs shell GJ, off-diagonals zeroed), T15, T17, T22, T23, T24, T27, T28 | A12 (45 dirs t15 .. t28), A14 | historic: values quote the old table (e.g. T14 "torsion 9 %, shear-centre / bend-twist pair 96 %", `odd/tasks/l5-two-way.md:54`). Torsion part: GJ +1.4 % (0.20-0.85, D), the coupling pair k16 / k26 of the style-0 table was not compared: **NE** | `tools/l5tw_t14_core.py:3`, `tools/l5tw_t2_run.py:3-9` |
| D17 | T47 re-base and T30 / T31 splits (rigid r0..r8, s_flap, s_radius, s_twist; the delta-gap closure) | A11, A13 | the q0 re-base is replaced beside by T84 (D01-D06); T31 / T30 splits use fc143a7d rigid decks (9 dirs t31) and the style-2 flex field: **NE** | `odd/tasks/l5-two-way.md:89-90`, `:107` |

### 2.3 L3 side (anchors, residuals, declared deltas)

The L3 anchors S-1, S-2, S-4, S-7, V-02, V-03, V-05 are measured against the upstream deck and ElastoDyn (O01-O04), not against A01-A09. What depends on the style-2 output is the SONATA arbitration layer, listed here.

| id | item | consumes | direction / size under style 0 | label / evidence |
|---|---|---|---|---|
| D18 | L3 residuals shell vs SONATA (the T78 numbers: EI_flap 1.096, EI_edge 1.095, GJ 0.951, EA 1.076 over 0.20-0.85) | A04 | divided by the style-0 / style-2 band means 1.0661 / 1.0537 / 1.0136 / 1.0706: **EI_flap 1.028, EI_edge 1.039, GJ 0.938, EA 1.005** (D); via the deck ratios 1.025 / 1.037 / 0.935 / 1.005 (D). Band mean of per-station ratios; per-station values move more (B2 of the causal study lists 1.07-1.22 inboard) | **D**, `odd/tasks/l5-causal-study.md:21`, `:112-113`; `arith.out` section 2 |
| D19 | L3 S-1 residual texts R3 / R4 and the known-red tests they explain: `test_edgewise_ei_matches_beamdyn`, `test_flapwise_ei_within_band`, `test_gj_distribution_matches_beamdyn`, `test_ea_clt_distribution_matches_beamdyn` (S-1 EI_edge 8.57 %, EA 7.00 %, GJ 12.58 %) | A16, A04 (text) | the tests read the deck (O01); only the stated causes cite SONATA. R4 "deck under-represents the yaml spar cap about 9 % at 0.50 (SONATA layer-end rounding)" is now a stated parameter of the driver (style 2); style-0 / deck EA is 1.070 (0.25-0.65, D) against the shell / deck EA +7.00 % (S): same sign and size | **D** + S, `odd/tasks/l3-v2-closure.md:16-19`; `scripts/known-red-full.txt:29-32`; `l3-outboard-section-stiffness.md:154`, `:186` |
| D20 | L3 declared D1 outboard GJ (TE adhesive closure (a), torque / power +0.54 %, thrust +0.90 %) and D2 outboard EI_edge (torque -0.006 %), thesis-plan L4 / L10 / L11 statements | A16 (SONATA 2026 and 2021 vs deck vs solid at eta 0.5 / 0.8) | the GJ and EI_edge ratios SONATA / deck move by the stored table: at 0.50 GJ 0.906 -> 0.918, EI_edge 0.937 -> 1.021; at 0.80 GJ 0.962 -> 0.974, EI_edge 0.811 -> 0.851 (D, raw diagonals). The torque / power sensitivities (+0.54 % / +0.90 %, -0.006 %) come from scaling the shell GJ / EI_edge route (L22) and are not SONATA-derived; the CAUSE attribution ("TE closure carries ~15 % of GJ at 0.80": SONATA with the adhesive deleted 0.815 vs solid 0.810, `l3-outboard-section-stiffness.md:173`) is a style-2 product, and whether it survives style 0 is **NE** (no style-0 `noadh` table) | **D**, `odd/tasks/thesis-validation-plan.md:42`, `:79`, `:85`; `l3-outboard-section-stiffness.md:171`, `:182` |
| D21 | L3 v2 T71 / L117 "deck vs SONATA input question": C = BD(SONATA) - BD(deck) tip twist -20.1 % (deck -2.474 deg, SONATA full 6x6 -2.972 deg, diagonals only -2.469, deck + SONATA k16 / k26 -2.755, as written -6.30) | A04, A05, A07 | GJ-only scaling of the diagonals-only value: x1 / 1.0136 (D); the full-6x6 value is carried by the couplings (20 % of the twist), whose style-0 values were not compared: **NE** | `odd/tasks/l3-v2-closure.md:2045-2049`; `docs/validation/rows/34-blade_s7_torsion.yaml:31` |
| D22 | store row 34 (S-7) note and `contract.yaml:67`: "theta_BD / theta_ref66: deck 0.9568, SONATA own adhesive 1.0066, SONATA yaml as written 1.2203" | A04, A05 (via A07) | the anchor value 17.64 % is the deck's; only the note quotes SONATA. Own-adhesive 1.0066 / 1.0136 = 0.9931 (D, GJ-only); as written 1.2203: **NE** (no style-0 `noadh` table exists) | **D** / NE, `docs/validation/contract.yaml:67`, `docs/validation/rows/34-blade_s7_torsion.yaml:31` |
| D23 | T72 / L118 shear-centre shift ("shell - SONATA = a + b lever", D_F, D_E at z 55 / 70 / 85 / 100) | A04, A06, A08 | the SONATA shear-centre values come from K coupling terms (k16, k26) of the style-2 table; no comparison of the style-0 couplings exists: **NE** | `odd/tasks/l3-v2-closure.md:2058-2077`, `:1556`; `tools/l7p_recon.py:97` |
| D24 | T73 / T80 (L120, L133): taper slope of D_F / D_E vs shell; S-7 decomposition BD theta ratios | A08 | as D21 / D23: **NE** | `odd/tasks/l3-v2-closure.md:1557`, `:1564`; `tools/l7w_bd.py:65` |
| D25 | the `noadh` family (SONATA "yaml as written"): A03, A05, A07 `*_noadh`, `centres_deck_noadh`, SON-w of the cross-model tables | A03 | no style-0 `noadh` exists. The base-variant T84 factors do not transfer by arithmetic (the TE adhesive cells are the variable): **NE** | `logs/l3v2/p7n71/sonata_noadh/status.json`; `docs/validation_cross_model.md:46` |
| D26 | L3 closure documents' own statements that quote SONATA numbers: `l3-outboard-section-stiffness.md` (L12-L23: SONATA 2026 vs 2021 vs deck vs solid), `l3-v2-closure.md` (S14 / S16, `:586-596`, `:697-705`, `:2336-2361`), `l3-closure.md:46-47` (T6 "cap chamfer (SONATA convention)", T9) | A16, A04 | text only; no code reads it. The stored statement "SONATA loses ~9 % of the cap by rounding the layer ends" is now a parameter statement (T84) | S, listed lines |

### 2.4 Cross-model (IEA-22, IEA-3.4, IEA-15 as a cross-blade)

| id | item | consumes | direction / size | label / evidence |
|---|---|---|---|---|
| D27 | C3 criterion "shell within 5 % of at least one SONATA variant" and the cross-blade verdict table (IEA-15 pass with LC3 inside 5 % of SON-a only; IEA-22 LC2 +7.49 %; IEA-3.4 LC2 +29.79 %) | A17-A20 | IEA-15 only, linear-stiffness bound: BD tips scale by the EI factor, so the shell / SON-a tips (LC1 -5.93, LC3 -4.82, LC4 -9.11 %, `docs/validation_cross_model.md:269`, `:977`) move to LC1 -0.7 .. +0.3 %, LC4 -4.1 .. -3.1 %, LC3 +0.3 .. +0.7 % (D: transfer ratios 0.9476 or 1/1.0661 for flap, 1/1.0537 for edge; order of magnitude only, the load shapes differ from the t64 field). LC2 +0.16 % is a three-term compensation (+10.15 / -5.47 / -3.81): **NE**. IEA-22 and IEA-3.4: no area measurement exists (N04): **NE** | **D** / NE, `docs/validation_cross_model.md:268-269`, `:986-990`, `:1002` |
| D28 | `tools/tests` that read A04 / A09 as fixtures (8 files): `test_l5tw_t3_blade.py:23`, `test_l5tw_t14_core.py:14`, `test_l5tw_t14_run.py:17`, `test_l5tw_t2_gate.py:19`, `test_l5tw_t75_core.py:18`, `test_l5tw_t79_eb.py:21`, `test_l5tw_t82_disc.py:21`, `test_l5tw_t84_gate.py:70-90` | A04, A09 | these tests would fail or need re-pinning if the stored files were REPLACED (the T84 gate tests assert that the loader gives the stored `sonata_yaml.json` to 0.0). They are in `tools/tests`, which `scripts/check.sh` does not select (`pyproject.toml:151`: `testpaths = ["tests"]`) | S |
| D29 | prose pointers: `AGENTS.md:192` "The linear-stiffness difference against SONATA/BeamDyn belongs to L3"; `odd/tasks/l5-two-way.md` L200 / L203 open decisions (a)-(c) | -- | statements of an open decision; no number | S |

Counts of this section: 29 dependent rows (D01-D29): measured by T84 against the corrected q0: D01, D03, D04, D05, D06 (5); derived by arithmetic here (labelled D, with M or S inputs): D10, D13, D14, D18, D19, D20, D21 (diagonal part), D22, D27 (partly) (9); NOT ESTIMABLE WITHOUT A RUN as the whole or the main part: D02, D08, D09, D12, D15, D16, D17, D23, D24, D25 (10); no change or text only: D07, D11, D26, D28, D29 (5). (Some rows carry both a D part and an NE part; they are counted where their main statement sits.)

## 3. What does NOT depend on the style-2 output (the blast radius)

| id | item | why / evidence |
|---|---|---|
| X01 | our shell runs and every coupled N20 run (T5, T51, T61, T64, T68 x3, T71, T77): fields, loads, twist reads, F1 / E1 / W shell values | the shell is built from the yaml through the mesher; no `SONATA` import in `src/` (the only hit is the docstring of `src/aeroelast/models/blade/numad/mesh_gen/windio2_basis.py:1`, a material and frame convention read from the SONATA c067e7a SOURCE, `docs/windio2-input.md:710-725`; not its output and not the layer-end construction). The shell carries the yaml area: shell / CLT EI_flap 0.999, EI_edge 0.992 (0.25-0.65, T79, `odd/tasks/l5-two-way.md:139`). The 4 coupled runs of 4:43-5:29 h (`AGENTS.md:220`) do NOT need to be repeated |
| X02 | the pytest suite `tests/` and the whole known-red registry as inputs | `grep -ril sonata tests/` finds only `tests/IEA15MW/validation papers/.../ReleaseNotes.md`; no test under `tests/` reads A01-A14 (`grep` for `sonata_yaml`, `p7n71`, `blade_sonata`, `l7n_bd`, `l5tw_t3_blade`: 0 hits). The suite tests that read `logs/l5_twoway/t*` (`tests/validation/bem/test_twist_estimator_box_skin_t53.py:28-30`) read shell strips, not SONATA values |
| X03 | `scripts/known-red-full.txt` (24 entries) and `known-red-quick.txt` (0 entries): the entries and their results do not change; only explanation texts of D19 cite SONATA | `scripts/known-red-full.txt`; no hand edit |
| X04 | validation-matrix store rows 3-73 and the contract: references are the deck, analytic, CalculiX, papers; the only SONATA text is the row-34 note (D22) and the labels "BeamDyn 6x6 deck ... (SONATA/ANBA4)" that name the upstream deck (`docs/validation/contract.yaml:2242`, `:2261`, `:2281`, `:2299`, `:2318`) | `grep -in sonata docs/validation/{rows,groups.yaml,references.yaml,gaps.yaml,adjudications}`: only row 34 |
| X05 | anchors S-0, S-1, S-2, S-3, S-4, S-5, S-6, S-7 (value), V-01, V-02, V-03, V-05 | references: deck / ElastoDyn / OpenFAST on the deck / analytic / papers: `AGENTS.md:168-175`, `validation-l3-b3-audit.md:541` (decision (b): the BeamDyn deck is the arbiter), `tests/IEA15MW/{bd_static,of_bd_modal}` K = deck to 0.0 (O03, O04); `docs/validation_closures.md` and `docs/validation_results_v01_v02_v04.md` have no SONATA mention (grep) |
| X06 | Zhou rows Z1-Z4 and Z7-Z9 (our values against the paper's numbers) | `logs/l5_twoway/t71/README.md:52-57`, `:63`; reference = Zhou et al. 2025; the Z7 / Z8 spread rule uses the paper's two codes |
| X07 | L4 (rigid BEM vs AeroDyn) | `odd/tasks/l4-bem-rigid-closure.md`: 0 lines mention SONATA; the rigid OpenFAST of L4 is the deck x1e3 (O10); the rigid means are blade-input independent within 0.03 % (`logs/l5_twoway/t3/report.md:38`) |
| X08 | L1 / L2 element and solver anchors (`odd/tasks/l1-l2-closure.md`), S-0, S-3, K_G / prestress tests, Ko 2017, D-Tube, UL elastica, CalculiX parity (O08) | no SONATA input |
| X09 | the deck-based OpenFAST references (O05) and the deck BeamDyn standalone runs (O06, 15 + 28 dirs) | K = deck to 0.0 |
| X10 | the T84 outputs themselves (style-0 table, style-0 blade `logs/l5_twoway/t84/IEA-15-240-RWT_BeamDyn_blade_sonata_style0.dat`, `of_style0/`, `$SCRATCH/l5_twoway/t84/style0`) | style 0; they stand beside A09 / q0, nothing replaced (`RESULT.md:110-112`) |
| X11 | mesh convergence evidence of the shell (N15 / N20 / N30 / N40, T85 patch series) | shell only |

Counts: 11 groups of items that do not depend on it.

## 4. NOT FOUND (provenance or effect I could not establish; nothing guessed)

| id | what | where I looked |
|---|---|---|
| N01 | the `cutoff_style` (or any SONATA setting) with which the upstream deck was generated | `tests/IEA15MW/validation papers/github-IEA-15-240-RWT/ReleaseNotes.md`, `l3-outboard-section-stiffness.md:44`, `:103` (candidate commits 0790d49, c43a67a; no run script of NREL in the repository) |
| N02 | the raw outputs of the 2026-11 SONATA runs T3 / T3b / T4 / W2 (`$SCRATCH/tmp/{t3,t3b,t4,w2}`): the directories do not exist; summaries survive in `logs/chord_scaled/{t2,t3b,t4,w1,w2}` | `ls $SCRATCH/tmp`; `$SCRATCH/tmp/sonata-src/{SONATA,anba4}` exists again (restored by T84, `README.md` 2a) |
| N03 | whether the "SONATA 0.3.6" of the IEA-22 / IEA-3.4 runs is the c067e7a pin of T84 and has the same `cutoff_style` default | `tools/l3xm_blade.py:297` gives "SONATA 0.3.6 + ANBA4"; `tools/l3xm_t9_sonata.py:131` passes no style; the commit of that env is not recorded there |
| N04 | the CarbonUD / spar-cap area deficit of IEA-22 and IEA-3.4 under style 2 (T84 measured IEA-15 only; L19 says the loss scales with t^2 of the cap, whose thickness for those blades I did not read) | `logs/l5_twoway/t84/sonata_areas_style*.json` (IEA-15 only) |
| N05 | style-0 or any other-style table of the `noadh` variant and of the stations 0.545 / 0.549 / 0.551 / extra stations | none stored (T84 built the base variant, 27 stations) |
| N06 | any ElastoDyn blade file derived from SONATA | `grep -l 'ElastoDyn_blade\|ed_blade' tools scripts`: all read the upstream ElastoDyn deck (`tools/l5_twoway_openfast_deck.py`, `l3xm_t9_ed_case.py`, ...); none writes one from a SONATA table |
| N07 | which of the 107 `fc143a7d` rigid decks actually run BeamDyn (CompElast 2) and which ignore the blade file (the `rigid_ed_*` and `twin_*` of T38 use ElastoDyn blades by their own README) | `tools/l5tw_t38_fluid_term.py:257-261` states the structure per name (`rigid_ed_*` = ElastoDyn blades, `twin_*` = ElastoDyn rigid blade with the deformed shape); I did not tabulate deck by deck |
| N08 | files deeper than maxdepth 6 under `$SCRATCH/l5_twoway` and other `$SCRATCH` locations (`tmp/`, `fem-shell-*` worktrees, `studies/`, `ladder/`, `l7g`, `valid_jobs`): `l5_oneway`, `l7c` (maxdepth 5) hold only deck files; `l7g`, `ladder`, `studies`, `tools_validacion`, `valid_jobs` held no blade file (maxdepth 5); `tmp/`, the worktrees and deeper levels were not searched | bounded finds only |
| N09 | the style-0 values of the couplings (k16, k26, K34 ...) against the style-2 and deck ones: stored in `sonata_style0_table.json`, not compared in T84 or here (only the four diagonals and the mass were) | `RESULT.md:41-44` |
| N10 | run durations of many original jobs (T14, T15, T17, T22-T24, T27, T28, T52 BeamDyn groups, T53, T68 reads, T75, the IEA-22 / IEA-3.4 BeamDyn jobs 11765216 / 11765218 / 11765558 / 11765568 / 11765570 / 11765574, the T38 `flex_bem*` runs, T44 flex ladder DT 0.01 .. 0.00125) | the READMEs and `.out` files read record an end time or nothing; see section 5 |
| N11 | `odd/tasks/l3-cross-model-multiblade.md` (70 kB) was not opened; the cross-model facts above come from `docs/validation_cross_model.md` (grep and targeted reads) and `tools/l3xm_*.py`. Counting its 80 SONATA lines is not done | `grep -c -i sonata odd/tasks/l3-cross-model-multiblade.md` = 80 |

Counts: 11 NOT FOUND items.

## 5. Cost of re-measuring what is not yet re-measured (original commands / jobs, durations recorded in the stored files; nothing submitted)

Already paid by T84 (not in the total): SONATA areas 11793510 (4 min 03 s), SONATA 27-station table 11793515 (4 min 44 s), OpenFAST ladder 11794318 (8 min 56 s, 3 DT) and 11794250 (16 min 09 s, DT 0.00125), BeamDyn standalone 4 s per blade (`RESULT.md:100-107`): 4 jobs, 33 min 52 s.

| id | what it would re-measure (dependent) | command / job that produced the original | recorded duration | jobs |
|---|---|---|---|---|
| C01 | `noadh` style-0 table, 26 stations (D25, D22, D21, D23, D24, D27) | `tools/l7n_sonata.py ... noadh` (login node run, `logs/l3v2/p7n71/sonata_noadh-login.out`); the T84 equivalent is `scripts/slurm/l5_t84_tables.sbatch` | sum of the 26 station times in `sonata_noadh/status.json`: 269 s; T84 base table job took 4 min 44 s | 1 |
| C02 | q0 rigid twin ladder with the style-0 mass (D02) | OpenFAST DT 0.01 / 0.005 / 0.0025 / 0.00125 rigid: 11785711 (2:41), 11785702 (5:12), 11785681 (10:08), 11785720 (21:41) (`logs/l5_twoway/t44/README.md:389`, `:449`) | 39 min 42 s | 4 |
| C03 | stored DT 0.01 flexible and rigid references (`t3`) on the style-0 blade (D01-D06 "stored" set) | `tools/l5tw_t3_run.py decks` + `openfast` on the login node | 132 CPU-s flex + 99 CPU-s rigid (`logs/l5_twoway/t3/report.md:24`) | 0 (2 login runs) |
| C04 | T5d AeroDyn-output flexible rerun (T3 configuration, the loads of T5d / T5f cross-applications) (D10, D16) | `openfast run.fst` in `$SCRATCH/l5_twoway/t5d/of_flex` | 132 CPU-s (`logs/l5_twoway/t5d/README.md:9`) | 0 (1 login run) |
| C05 | OpenFAST DT 0.00125 rerun with the AeroDyn pitching moment on the style-0 blade (T52 H-E1a closure terms, D10) | job 11788372 (`sequana_cpu`) | 22 min (`logs/l5_twoway/t52/README.md:135`) | 1 |
| C06 | T73 band swaps with corrected OpenFAST profiles (D08 on the q0 configuration) | job 11792295 (`sequana_cpu_dev`) | 4 min 12 s (`odd/tasks/l5-two-way.md:133`) | 1 |
| C07 | T86 band swaps on the Zhou 0 / 0 field (needs a style-0 Zhou-configuration OpenFAST run first, not in this table: extended set) | job 11794326 (`sequana_cpu_dev --ntasks=4`) | 6 min 35 s (`logs/l5_twoway/t86/RESULT.md:9`) | 1 |
| C08 | BeamDyn same-load reads on other stored fields: T76 BD job 11792315 (parked + rotating, deck and SONATA) | `scripts/slurm/l5_t76_bd.sbatch` | 23 s (start 17:53:39, end 17:54:02, `logs/l5_twoway/t76/job-t76_bd-11792315.out`) | 1 |
| C09 | T82 discretisation variants on the style-0 blade (D15) | job 11793465 (`sequana_cpu_dev --ntasks=4`) | 2 min 10 s wall (98.7 s of BeamDyn; `logs/l5_twoway/t82/job-t82_bd-11793465.out`, `README.md:124`) | 1 |
| C10 | T5f cross-application (BeamDyn on the N20 loads of 11774343) (D10, D16) | job 11774869 (`sequana_cpu_dev`) | 9 min 32 s (`logs/l5_twoway/t5f/README.md:9`) | 1 |
| C11 | T2 one-way gate (shell + BeamDyn SONATA and deck) (D16) | job 11771630 (`sequana_cpu --ntasks=8`) | 8 min 34 s, includes the shell run (`logs/l5_twoway/t2/report.md:3`; the BeamDyn part is not separated) | 1 |

Total recorded, C01-C11: **12 jobs and 3 login-node runs; about 1 h 38 min of job time** (4.5 + 39.7 + 22 + 4.2 + 6.6 + 0.4 + 2.2 + 9.5 + 8.6 = 97.7 min; durations are added, not overlapped, although some could run together) **plus about 6 min of login CPU** (C03 3.9 + C04 2.2 min).

Extended set, durations recorded, NOT in the total above because it is the Zhou-configuration chain and needs a user choice: the T38 coupled flexible OLAF runs `flex_w8` 11785568 (8 h 59 min 07 s) and `flex_w8z` 11785569 (10 h 03 min 05 s) (`logs/l5_twoway/t38/README.md:653-654`): 2 jobs, 19 h 02 min; the packed job 11782896 that held flex_w1 / w1z / w2 / w4 and 7 more cases hit its 12 h limit (11 tasks, `README.md:376`, TIMEOUT 12:00:15 elapsed); the style-0 `flex_bem_lc` run behind T86's profiles has no recorded duration (N10).

Dependents that would need re-measurement but whose original duration is not in a file I read (N10): T14 (jobs 11774941 N20, 11774954 / 11774962 N30), T15, T17, T22-T24, T27, T28, T52 BeamDyn groups (11788384 / 94 / 405 / 449 / 473 / 492 / 511 / 531), T53 (login), T68 reads, T75 (BeamDyn job 11792328 FAILED), IEA-22 / IEA-3.4 BeamDyn jobs and SONATA station sets (A18-A20: per-station SONATA times in `status.json` sum to about 482 s for `iea34/*`, 2200 s for `t24/sonata`, 306 s for `t9/sonata`; the `iea22/sonata` status files use another layout and were not summed). The four shell coupled runs (X01) are NOT in the cost: they do not depend on the table.

## 6. Open points for the user (questions, not decisions)

* **Q1 Scope of "reference blade".** The L3 anchors (S-1, S-2, S-4, S-7, V-02, V-03, V-05) are against the upstream deck, not against any SONATA table (X05). Adopting style 0 would move the L5 reference (q0, D01-D06; already measured beside q0) and the L3 arbitration layer (D18-D26). Is the intent to replace q0 and the L3 "SONATA arbiter" text, or only q0? (L200 (a), L203 (a).)
* **Q2 Is the upstream deck style-2-like or style-0-like?** Arithmetic (section 1.4): over eta 0.30-0.80 the deck EA sits within 1-3 % above style 2 and 2-7 % below style 0; the deck EI_flap is above both at 0.30-0.60 (style 2 x1.10-1.14, style 0 x1.01-1.07); the deck mass lies between them at 0.40-0.60. Nothing stored says which setting NREL used (N01), and the deck table carries no material areas (`logs/l5_twoway/t84/README.md` section 1). Is the deck's provenance to be pursued (it needs NREL's SONATA input, outside this repository), or is the deck simply "another table" for the L3 arbitration?
* **Q3 Per-station mass clause.** Style 0: eta 0.55 +5.76 % against the yaml mass (0.76 pp over the worker's own 5 % clause, `RESULT.md:15-16`); style-0 / deck mass 1.058 at 0.55 and 1.044 at 0.50 (D); the old table also failed the clause (-6.5 % at 0.30, mean 2.91 %). The L3 mean rule passes with style 0 (2.48 %). Is the per-station clause kept, dropped, or restated?
* **Q4 Station 0.55.** With style 2 SONATA fails at 0.545-0.551 and the old table interpolates 0.55 from 0.50 and 0.555; with style 0 it builds 0.55 directly. Does the user want the interpolation retained for comparability with the old table, or the direct station used?
* **Q5 `noadh` variant, IEA-22, IEA-3.4.** Are the "yaml as written" table, SON-w and the other two blades in the scope of an adoption task (cost and NE items in sections 2.4 and 5), or does the adoption cover the IEA-15 base table only?
* **Q6 Rigid twin mass.** The rigid reference (R1-R3, and the rigid half of D1-D3) carries the old SONATA mass (style 0 has +5.5 % more mass than the old table over 0.25-0.65, D). The only measured pair shows no dependence at 4 digits (0.000 %, mass difference <= 1.4 %). Re-run it (C02, 4 jobs, 39 min) or keep the stored rigid runs?
* **Q7 Mesh of the SONATA tables.** The style-0 table is SONATA mesh 400 everywhere; the 400 -> 1200 convergence (within 0.5 %) was shown on style-2 meshes (`l3-outboard-section-stiffness.md:86`). AGENTS.md rule 9 asks for convergence evidence for the quantity reported. Is a style-0 mesh check wanted before adoption?
* **Q8 Couplings.** The T84 comparison covers the four diagonals and the mass. The shear-centre / bend-twist terms k16 / k26 drive the L3 twist attribution (D21, D23, D24; deck -2.474 vs SONATA -2.972 deg). Should they be compared (arithmetic on stored tables, no run) before any L3 re-measurement is scoped?
* **Q9 Zhou configuration.** B26 of the causal study ("Zhou's blade is deck-like, not SONATA-like": tip flap deck 14.15 / SONATA 14.57 / Zhou 13.86 m, tip edge -1.285 / -1.520 / -1.22..-1.27 m) is measured on the style-2 flexible blade (D08). The T84 corrected q0 in the T3 configuration lowers the OpenFAST tip flap by 5.66 % and the edge by 5.40 %; applied as a ratio to the Zhou-configuration values that would give about 13.7 / -1.44 m (D, order of magnitude only: another tilt, cone and time scheme). Is the Zhou-configuration chain (T38 flex_bem_lc, T71, T73, T86) in scope of the re-measurement, given its cost (section 5, extended set)?
* **Q10 Residual terms of L200.** After style 0 the F1 linear term is -2.23 % (0.23 pp beyond the pre-set +-2 % line) and the nonlinear terms moved 0.34 / 0.36 pp (band 0.3 pp), both unattributed (`RESULT.md:89-97`, L200 (b)). Does an adoption task wait for their reading, or proceed with them declared open?

## 7. Counts

| item | count |
|---|---|
| style-2 SONATA caller files | 8 files in 5 rows (G1-G4, G6), plus 1 control caller (G5) |
| style-2-derived artefact groups | 21 (A01-A21); `$SCRATCH` decks: 39 flexible + 107 rigid + 255 BeamDyn-standalone directories |
| other-source references | 10 (O01-O10) |
| dependents (rows) | 29 (D01-D29): 5 measured by T84, 9 derived by arithmetic, 10 not estimable without a run, 5 no change / text only |
| items that do not depend | 11 (X01-X11) |
| NOT FOUND | 11 (N01-N11) |
| re-measurement rows | 11 (C01-C11): 12 jobs + 3 login runs, about 1 h 38 min of job time recorded (+ 6 min login CPU); extended Zhou-chain set 19 h 02 min (2 jobs) recorded plus unrecorded items (N10) |
| open questions | 10 (Q1-Q10) |

## 8. Files of this unit

`INVENTORY.md` (this file), `log_entry_proposed.md`, `inventory_arith.py` (arithmetic, reads three stored tables and `t84/result_numbers.json`), `arith.out` (its output). Nothing else was written; `logs/l5_twoway/t87/__pycache__/` is a by-product of an import.
