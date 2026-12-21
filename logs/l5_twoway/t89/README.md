# L5 T89 (odd/tasks/l5-two-way.md T6, S5 S6): the two minimal tests G1 and G2 of `logs/l5_twoway/t88/STUDY.md` section G, exactly as written there

Written 2026-12-20 BEFORE any number of this unit existed (before the first G1 call, before the tool change, before any job). Sections 0-6 are the PRE-SET and are never edited afterwards; results go to `RESULT.md` (a new file). `sha256` of this file at the time of the first run: `preset_sha256.txt`.

## 0. Provenance

* Spec read: `odd/tasks/l5-two-way.md` from the top to `## Log` (S1-S19, tasks, T6) and Log entries L201 (T85) and L205 (T88) only.
* `logs/l5_twoway/t88/STUDY.md` read in full. **sha256 of STUDY.md at this moment: `a71af14e9b14206d67c3c6cae01ea746984f39b2967b84d8f0d0d2f53a44e4c7`** (committed in 8431801b). Line numbers below are those of that file.
* Also read: `logs/l5_twoway/t85/README.md` and `RESULT.md`, `tools/l5tw_t85_panel.py` and its tests, `scripts/slurm/l5_t85_patch.sbatch`, the mesher (`src/aeroelast/models/blade/numad/mesh_gen/gmsh_skin.py`: `chord_sizes`, `clean_source`, `generate_skin_mesh`, `generate_mesh_gmsh`; `src/aeroelast/core/mesh/gmsh_blade.py`: `GmshBladeMesh`, `gmsh_blade_from_config`), AGENTS.md, `.pi/skills/fem-shell/SKILL.md`.
* User decision 2026-12-20 (verbatim): question "¿Corro las pruebas mínimas del panel del borde de fuga propuestas por T88?", answer "G1 y G2 (recomendado)" (G1: "reporte de franjas del mallador en N30/N40/N50 (segundos)"; G2: "un parche N40 con span_aspect 1.35 (7–10 min), con predicciones ya escritas"). Standing preference (verbatim): "antes cualquier diagnostico estudia bien lo que sucede, porque seguir rodando casos a o loco solo nos hace perder tiempo".
* Scope: G1 and G2 and nothing else. No G3, no G4, no M1-M5, no change of the mesher, of any gate, band, anchor, registry or store row, no change under `src/`, `crates/`, `tests/`, `odd/tasks/`; other `logs/l5_twoway/*` directories are read-only. No S5 row gets a verdict.

## 1. The two tests, verbatim from STUDY.md

STUDY.md lines 159-161:

> ## G. Minimal discriminating tests, NOT run
> 
> Each: the one question, predictions written now, cost, whether a mesher change is needed. None changes a gate or a band.

STUDY.md lines 163-166 (G1):

> **G1. Read the strip report of the mesher's own 2D cleaning (no gmsh, no mesh, no solver; seconds on the login node; needs the user's OK because it executes the first stage of the mesher; no mesher change).**
> * Question: which line pair is the kept strip at N40 (the `kept` list of `clean_source`: lines, `min_gap_m`, onset z, `row_limits`), and is it kept at N30 and N50?
> * Predictions: mesher-topology (C2): kept at N40 (and N50), NOT at N30; `min_gap_m` between 5.4 and 8 mm; `s_from_m` at z about 95.0-95.9 (`TE_reinforcement_*` end line against the TE seam); `row_limits` about 0.031-0.04 m. If the kept strip is another pair, or N30 also keeps it, the mechanism of C2 is wrong and the anisotropy needs a different cause. H-R / H-B / H-L predict nothing here.
> * Cost: seconds to a minute. It would close the 20-30 % gap of C2 and name the element of the N50 rejection only if combined with the metrics (the metrics themselves need the mesh: not available by this test).

STUDY.md lines 168-171 (G2):

> **G2. One patch at N40 with `span_aspect` about 1.35 (existing YAML option, one job; the tool has to pass `span_aspect` to `make_case`: a tool change, not a mesher change).**
> * Question: of the -4.81 % of te_95 N30 -> N40, how much is the chord refinement alone (rows at N30's 0.090 m; by C1 the strip is not kept because `0.5 c/N AR` = 0.045 m > `5 g` = 0.028-0.040 m), and how much is the row doubling / strip.
> * Predictions relative to lambda(N30) = 1.4721 and lambda(N40, AR 1) = 1.4013: chord-only effect small and plate-like (H-R, isotropic effective refinement): **-1 to -2 %** (law step at the effective refinement 1.48 -> 1.71, `platelaw.out`, applied to the measured N30); span-dominated (span rows carry the error): **0 to -0.5 %**; chord-dominated: **<= -3 %**; if the mesher topology (strip and grading) carries the anomalous part, the AR 1.35 value lies **2 % or more above** 1.4013 and the series N20, N30, N40(AR 1.35) shrinks regularly (d2/d1 < 1). Cannot separate rows from strip (both disappear together); that needs an option to switch the strip rule (G, M1 below).
> * Cost: one `sequana_cpu_dev` job `--ntasks=8`, T85's N40 patch took 12:32; this mesh has about half of its nodes (D: rows not doubled above z 95.5), estimate 7-10 min by the T85 times (5:43 for 31k nodes, 12:32 for 84k); risk: the quality gate refuses it (N24, N25, N50 precedent) and the result is then "rejected", reported as such.

STUDY.md line 180:

> **Not requiring any mesher change: G1, G2, G3, G4.** Needing one: separating the row doubling from the strip, a uniform refinement beyond N40, N50.

## 2. The configuration each test will build (read from the code at tree d7c3ebcd; the T85 snapshot has the same mesher files, `cmp` identical for `gmsh_skin.py` and `gmsh_blade.py`)

**Common (the T85 patch configuration).**
* Case file: `make_case(base, ., n, eta_lo = 0.72)` of `tools/l5tw_t85_panel.py` on the base `$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724/case/solid.yaml`: the generator block is `GmshBladeMesh` with `yaml_file` = `tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml` (the official windIO v2 blade), `skin_reference` mid, `chord_divisions` N, `eta_bounds` [0.72, 1.0] (z 84.23-117.01 m), `span_aspect` 1.0 (G2: the one value changed), `web_min_thickness` 0.001, `h_range` [0.05, 0.25] (unused with `chord_divisions`). Keys the YAML does not set take the `GmshBladeMesh` defaults: `min_band_elements` 2, `min_band_fraction` 1.0, `tip_cap` True (acts only in `generate`, after the mesher stages), `element_size` 0.25 (unused with `chord_divisions`). The case files built here are compared byte by byte with the stored T85 ones (`logs/l5_twoway/t85/cases/p{30,40,50}/case/solid.yaml`) before they are used.
* Mesher call (`GmshBladeMesh._arrays` -> `generate_mesh_gmsh`): `RowLoft(topology, end_spacing=0.1)` (spacing 1.0, tip_spacing 0.5, tip_length 12, end_length 1.0), `le_landmark` True, `tau` 0.25, `snap` 0.4, mode "mid", `max_strip_ar` 5.0, `structured=True`, `min_q` 0.4, `structured_options` none (`patch_rows` 1, `optimize` Relocate2D x 5, scope patches, `even_steps` 4, `min_count` = `min_band_elements` = 2, `min_band_fraction` 1.0).
* Sizing (`chord_sizes`): chordwise size c(eta)/N, spanwise size `span_aspect` * c(eta)/N, c(eta) the PCHIP of the yaml `outer_shape.chord`. `h` = the maximum of both sizes over 801 samples of the patch window.
* `clean_source(src, h, tau=0.25, mode="mid", size=c/N, snap=0.4, max_strip_ar=5.0, size_s=AR c/N, min_band=2, shorten_rows=True, min_band_fraction=1.0)` with `min_row_fraction` = 0.5 (its default; **not reachable from the YAML**). Kept-strip rule (`gmsh_skin.py:311-336`): a thin stretch (gap < `tau` * size = 0.25 c/N) of a pair of lines is kept as a strip iff on every interval of the stretch `5 * min(gap_left, gap_right) >= 0.5 * size_s`; then `row_limits` of those intervals = `5 * gap`; otherwise it is merged and imposes nothing. Note that the spanwise size `size_s` (AR c/N) enters this rule: it is why AR 1.35 changes the keep decision (STUDY.md C1, G2).
* **Environment overrides: none.** `grep os.environ|getenv` over `src/aeroelast/models/blade` and `src/aeroelast/core/mesh` finds nothing; `grep V2_BLADE src` finds nothing. The job script prints `env overrides that reach the mesher: [...]` as T85 did (T85: empty).
* Environment: `scripts/aeroenv.sh`, `PYTHONPATH=$SNAP/src:$PWD` with `SNAP=$SCRATCH/tmp/l5_t51/snap` (the snapshot of T85: same `aeroelast`, same extension), `TMPDIR` under `$SCRATCH/tmp/l5_t89/`.

**G1 specifically.** For N = 30, 40, 50 (AR 1.0, patch (0.72, 1.0)): the script `logs/l5_twoway/t89/g1_clean_report.py` builds the case file as above, builds `GmshBladeMesh` through `gmsh_blade_from_config` exactly as `build_shell_from_run_case` does, calls its `_arrays()` (the production path), and wraps `gmsh_skin.clean_source` IN-PROCESS (no file of the mesher is edited): the wrapper calls the real function with the arguments the mesher passes, stores the arguments, the `Cleaned.report` (`kept`, `bands`, ...), `Cleaned.stations` and `Cleaned.row_limits`, and stops the run with a sentinel exception. The second mesher stage (`mesh_chart_structured`), gmsh, the 3D mapping, the quality gate, the webs and the solver are never reached: no mesh, no solver. Raw outputs: `logs/l5_twoway/t89/g1_n{30,40,50}.json` and `.out`. Login node, seconds.

**G2 specifically.** One case: patch N = 40, `span_aspect` = 1.35 (the value of the user's answer, "about 1.35" of STUDY.md; not tuned, no second value), everything else as the T85 patch N40 (`patch_p40.json`: same base, same snapshot, `--nev` 8 default, same T85 stages: 8 lowest buckling factors of `K_G phi = nu K phi` with families and lobes, then the smooth traction 1 kPa x tributary area on the TE-region nodes z 94.0-96.5 m, K and K_eff, box-relative metric). Chord size c/40, spanwise size 1.35 c/40 (= c/29.6, 1.2 % coarser than the N30 rows c/30). One job `scripts/slurm/l5_t89_patch.sbatch`, `--ntasks=8` only, `sequana_cpu_dev`, `--time=00:19:00` (T85 N40: 12:32; this mesh has fewer nodes, STUDY estimate 7-10 min), outputs under `logs/l5_twoway/t89/`. The tool change that lets the job pass the option and write there (`--span-aspect`, `--out-dir`; defaults unchanged) is made test-first in `tools/l5tw_t85_panel.py`; no change to the mesher.

## 3. Gates (a failing gate is the result; nothing is relaxed, retried with another value, or worked around)

* **Q-gate (G2): the mesh must pass the mesher's quality gate UNCHANGED** (`DEFAULT_LIMITS`, raised as `MeshQualityError` inside `generate_skin_mesh`). If it refuses the AR 1.35 N40 mesh (N24, N25, N50 precedent, STUDY.md C4), that refusal is the result of G2: no `lambda`, no amplitude, no reading; I do not change the value, the gate or any option and do not resubmit.
* **Run gate (G2):** the job must reach the end (`patch_<tag>.json` with `elapsed_s`). A timeout, an out-of-memory kill or a crash is reported with its output as the result; no resubmission to a longer partition on my own.
* **Config gate (G2):** the `describe` line printed by the job must read `chord_divisions=40 span_aspect=1.35 ... eta_bounds=(0.72, 1.0) ... web_min_thickness=0.001`; if not, the number is not read.
* **Case-file gate (G1 and G2):** the case files built here for N30 / N40 / N50 at AR 1 are byte-identical to the stored T85 ones; the G2 case file differs from the stored T85 p40 one in the line `span_aspect` only.
* The T85 gates G1-G3 (patch against full blade at N20 / N30, C0 control) do not apply to the AR 1.35 mesh (no full-blade counterpart); T85's G4 (quality gate passes; pivot count not observable for patches) does. Nothing else is gated.

## 4. Reading rules and the interpretation fixed BEFORE any number exists

STUDY.md leaves the following open; each is fixed here by the rule given, not by the outcome.

**G1.**
* *"The kept strip" (STUDY.md 164-165).* Predicted pair, derived from the yaml names (`logs/l5_twoway/t88/arith/anch.out`) and the line naming of `source_from_topology` (`"/".join(identity)`): a `kept` entry whose two line names are {`seam0`, `layer/TE_reinforcement_SS/end_nd_arc`} or {`layer/TE_reinforcement_PS/start_nd_arc`, `seam1`} (two entries expected, one per side of the TE seam, STUDY.md C2). Any `kept` entry with another pair of names is "another pair" and is listed with its numbers; it falsifies nothing by itself unless the predicted pair is absent at N40.
* *"N30 also keeps it".* = the predicted pair (either side) appears in the N30 `kept` list. Other kept pairs at N30 are listed, not read against the prediction. What the merged `bands` list holds for the same pair at N30 is reported as context.
* *Numeric clauses*, tested on each entry of the predicted pair separately, **bounds inclusive, no tolerance added to "about"**: `min_gap_m` in [5.4, 8] mm; onset `s_from_m` in [95.0, 95.9] m ("z about 95.0-95.9"; `s_from_m` is `eta * L` with L = 117.01 m, the same `z = eta L` STUDY.md uses, 93.6 -> 95.9 for the reinforcement taper); `row_limits` over the intervals of the entry in [0.031, 0.04] m. A value outside is reported as "not met as written" with its distance to the bound; "about" is not widened afterwards. Pointer, not a rule: `row_limits` = 5 x gap, so a gap of 5.4 mm gives 0.027 m, below the stated 0.031: the two clauses are not both satisfiable at the lower end of the stated gap range; each is reported on its own.
* *N50 (parenthesis "and N50").* A separate clause: kept at N50 or not. Only the two conditions of STUDY.md 165 ("another pair" at N40, or N30 keeps it) declare the mechanism of C2 wrong; a miss of the numeric clauses or of the N50 clause is reported as that miss, it is not read as "mechanism wrong".
* *Reading selected:* "C2 mechanism consistent" iff the predicted pair is kept at N40 and not at N30; the five numeric/N50 clauses are tabulated beside it. "C2 mechanism wrong" iff the predicted pair is absent from the N40 `kept` list, or is in the N30 list. The 20-30 % gap of STUDY.md C2 (g = 7.7-9.7 mm from the ring perimeter vs 5.4-5.5 mm in the mesh) is closed or not by `min_gap_m`, reported against both.
* The element of the N50 rejection is NOT obtainable by G1 (STUDY.md 166); not attempted.

**G2.** Quantities: `lambda_G2` = lowest te_95-family factor of the AR 1.35 patch (same tool rule as T85 `lowest_by_family(., "te_95")`, family by the tool's own classification, no shape correlation); reference `lambda_30` = 1.4721 (`patch_p30.json`, full precision read from the file) and `lambda_40` (AR 1) = 1.4013 (`patch_p40.json`), `lambda_20` = 1.5250 (`patch_p20.json`). `D` = 100 (`lambda_G2` / `lambda_30` - 1) [%]. The pre-written predictions, as numeric intervals (inclusive):
  * chord-only, plate-like (H-R): -2 <= D <= -1;
  * span-dominated: -0.5 <= D <= 0;
  * chord-dominated: D <= -3;
  * mesher topology (strip + grading) carries the anomalous part: `lambda_G2` >= 1.02 x 1.4013 = 1.42933 AND `d2/d1` < 1, with `d1` = `lambda_20` - `lambda_30` = 0.0529 and `d2` = `lambda_30` - `lambda_G2`, the series ordered by N (20, 30, 40), as D2 of STUDY.md orders it (d2/d1 = 1.34 for AR 1); `d2/d1` < 1 <=> `lambda_G2` > 1.4192.
  * **Fixed interpretation of gaps and overlaps:** (i) the bins leave D in (-1, -0.5), in (-3, -2) and D > 0 unclassified: a value there is reported as "in no pre-written bin" and selects nothing; (ii) the bins are not mutually exclusive: the topology clause (`lambda_G2` >= 1.42933, i.e. D >= -2.91 %) contains the whole plate-like and span-dominated bins, and the chord-dominated bin (D <= -3 %, `lambda_G2` <= 1.42794) does not meet it. Where more than one pre-written statement is met as written, **all are reported as met and none is selected** (STUDY.md 170: "Cannot separate rows from strip (both disappear together)"). Nothing else is inferred from a number than what the bins say (a value in -3 < D < -2.91 meets no clause at all).
  * *The question of STUDY.md 169* ("of the -4.81 % ... how much is the chord refinement alone ... and how much is the row doubling / strip"): answered by arithmetic only, as chord-alone share = D / (-4.81 %) and remainder = 1 - that share, both with their N30 -> N40(AR 1) total (1.4013 / 1.4721 - 1 = -4.81 %). This assumes the AR 1.35 mesh differs from N30 in chord size only (it also has span rows 1.2 % coarser than N30's, and no strip IF the keep rule of C1 holds for AR 1.35): the share is an estimate under that premise, not a measurement of each factor, and not additive by construction. **The premise "the strip is not kept at AR 1.35" (STUDY.md 169) is NOT observed in this unit**: G1 as written covers AR 1.0 at N30 / N40 / N50; the job builds the mesh but the tool does not record the `clean` report. It stays a derived premise (C1), and the reading of G2 carries it.
  * Other quantities reported (no pre-written rule): lowest eigenvalue and the family / z of its mode; the `tip_skin` and `web_end` factors; the box-relative peak displacement with K and with K_eff and their ratio against T85's N20 / N30 / N40 values; the te_95 lobe (extent, median span and chord edges, elements per half-wave in the stored convention `extent / median edge`); the element aspect ratio as the lobe's median span edge / median chord edge (0.92 / 1.02 / 0.52 at N20 / N30 / N40 AR 1, STUDY.md C3). The integral row count across the lobe (STUDY.md B1, from the stored mesh) is not available (the tool stores no mesh): reported as NOT COMPUTED.
  * N40 AR 1.35 is also read against the T85 pre-set hypothesis rules? **No**: those rules are about the series N20 / N30 / N40 / N50 of the AR 1 meshes; this single AR 1.35 point is not a member of that series and `read_hypotheses` is not applied to it.

## 5. Procedure (each step is run once)

1. Write this file; `sha256sum README.md > preset_sha256.txt`.
2. G1: three calls of `scripts/aeroenv.sh python logs/l5_twoway/t89/g1_clean_report.py --n N` (N = 30, 40, 50), login node, `TMPDIR=$SCRATCH/tmp/l5_t89/g1`.
3. Tool change test-first: RED (`tests_red.out`), GREEN (`tests_green.out`), PRESERVE (the 19 existing tests, same file; default `make_case` and parser defaults pinned by tests; the default case file against the stored T85 case files byte for byte).
4. G2: `sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t89_ar135 --export=ALL,TAG=ar135,N=40,ETA_LO=0.72,SPAN_ASPECT=1.35 scripts/slurm/l5_t89_patch.sbatch`, one submission; on `AssocMaxSubmitJobLimit` resubmit that one job when a slot frees (the queue holds none of my jobs when this is written); wait with a blocking condition; the job script is not edited while the job is pending or running.
5. `RESULT.md` and `log_entry_proposed.md`.

## 6. NOT SHOWN, whatever the numbers

That the strip is the (only) cause of the N40 anomaly (G2 cannot separate rows from strip; the option that would is M1, not available and not asked); whether the strip is kept at AR 1.35 (not observed); a converged lambda; anything about N50 beyond its `clean_source` report (no mesh exists); any coupled quantity; any S5 row. No band, tolerance, anchor, registry or gate is touched.
