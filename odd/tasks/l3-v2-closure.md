# L3 v2 closure: diagnose, fix or declare every blade residual above 5 % (gmsh N20, official windIO v2)

L3 was closed on 2026-11-14 with D1-D4 declared (thesis-validation-plan.md:42-47). That closure was measured on the
earlier meshes and revision. The v2 numbers of L-S86 (2026-11-23) postdate it and nobody re-declared them. This plan
re-closes L3 on the current pipeline in one working day, so L5 (FSI) can start. It does not reopen settled physics.

## Specs

- S1 (user, verbatim, 2026-11-24): "haz un plan detallado para cerrar estos gams de una vez que llevamos un mes y no logramos llegar a la validacion FSI entonces escribe un plan para cerrar mejorar o justificar estas diferencias moyores de 5% diagnosticarlas resolverlas si tienen solucion o justificarlas(documentarlas) si fueran diferencias fisicas de modelo. y poder avanzar, HOY tenemros que resolver esto para ir a FSI"
- S2 (user, verbatim, 2026-11-24): "nota que te hablo de todos los que en la tabla anterior supera el 5% de diferencia"
- S3 (scope, derived from S2: the rows of the v1-vs-v2 table above 5 % on v2, L-S86). Each one ends either *fixed* (below 5 %, with
  an independent reason) or *declared* (cause, independent evidence, torque/power/thrust sensitivity, verdict):

  | id | residual (v2 gmsh N20) | band | cause already diagnosed | where |
  |---|---|---|---|---|
  | R1 | S-1 GJ 12.58 % | 5 % | D1: deck carries a TE adhesive wedge the yaml and the shell do not (verdict a). Plus an undiagnosed jump 10.85 -> 12.58 % when ring recovery moved from z strips to gmsh rows (L-S72) | l3-outboard-section-stiffness.md L23, L25, L29, L30; gmsh-official-mesher.md L-S72 |
  | R2 | S-7 torsion ratio 1.086 (8.60 %) | 5 % | same D1 deficit seen globally; metric fixed (D4) | l3-outboard-section-stiffness.md L20, L25, L30, L34 |
  | R3 | S-1 EI_edge 8.57 % | 5 % | D2: deck TE filler stiffness; shell and three section solvers agree outboard (verdict a) [the SONATA-2026 numbers behind it are style 2; style 0 beside them: see L135] | l3-outboard-section-stiffness.md L21, L25, L30, L32 |
  | R4 | S-1 EA 7.00 % | 5 % | deck under-represents the yaml spar cap ~9 % at eta 0.50 (SONATA layer-end rounding [a style-2 parameter; style 0 beside it: see L135]), verdict a; plan says "EA: no torque path, declared" | thesis-validation-plan.md:22; l3-outboard-section-stiffness.md L19, L25 |
  | R5 | V-02 1F 7.17 %, 1E 6.88 % | 5 % | reference problem: NREL/TP-5000-75698 is the v1.0 blade, the yaml/decks are v1.1; dropped from L3 2026-10-26 ("Darla de baja (recomendado)"); mesh-converged (L-S80) | l3-closure.md L12 (2); levels.yaml:98-100 |
  | R6 | S-2 edgewise tip ratio: v1 10.26 %, **v2 value not read** | ? | unknown on v2 | to measure in T0 |

- S4 (physics discipline, AGENTS.md 1-8): no band is widened; a residual is *declared* only with a named cause, an
  independent cross-check and a measured sensitivity on the current revision; negative results are reported. The 5 %
  ceiling (levels.yaml:13-14) and the closure rule (thesis-validation-plan.md:22: "every remaining red gets its
  torque/power sensitivity measured and is declared as a limitation") are the criterion, written before measuring.
- S5 (standing decision, l3-outboard-section-stiffness.md L27, verbatim): "Quedarnos con el yaml tal cual (recomendado)"
  -- the shell follows the yaml; the deck's TE closure is not added. This plan does not re-open it unless the user does
  (decision D-A in T6).
- S6 (time box): one day. Every task has its budget; a task that overruns stops and goes to the user as a decision,
  it does not grow.

## Tasks

| id | S | route | budget | status | commit |
|---|---|---|---|---|---|
| T0 | S3 | inline | 30 min | done (L3) |  |
| T1 | S3 R1, S4 | inline script, SLURM 11758265/66 | 2 h | done (L6, L30, L31) | e74bb9e |
| T2 | S3 R1-R4, S4 | SLURM 11758267 (calibrate+base) -> 68 V1, 69 V2 | 1 h | done (L8, L10, L11) |  |
| T3 | S3 R4 | inline | 30 min | done (L12, L25) |  |
| T4 | S3 R5 | inline | 20 min | done (L4; corrected by L26) |  |
| T5 | S3 R6 | SLURM 11758270 (S-2 tip class) | 30 min | done (L5, L7) | e74bb9e |
| T6 | S3, S4, S5 | user decision | 15 min | superseded (L24, S13) |  |
| T7 | S1 | inline | 1 h | open (closure text) |  |
| T8 | S1 | inline | 30 min | superseded (L5 handoff, L36) |  |

### T0 -- baseline on HEAD (30 min)

- `tools/validation_matrix.py contract --level L3 --rows` and the same for L1, L2, L4: which verdicts are stale and why.
- Read the v2 S-2 rows (group 39) for the edgewise ratio (R6) and the S-1 rows (group 38) at HEAD.
- Record revision, environment, SLURM ids in the Log. Output: the R1-R6 table with HEAD values, nothing else.

### T1 -- is the GJ jump 10.85 -> 12.58 % harness or physics? (2 h, the only open diagnosis)

L-S72 changed how rings are recovered (z strips -> gmsh rows) and GJ moved +1.7 pp with no physics change. Also open:
"row z-spread up to 0.15 m exceeds ~0.1 m tip ring pitch".
- Same mesh, same revision, three GJ extractions per station: (a) gmsh rows (current harness), (b) z strips (old
  harness), (c) the independent Bredt/St-Venant evaluation on the same yaml section (l3-outboard-section-stiffness.md).
  Mid-span (eta 0.3-0.7) and outboard (0.8-0.95) separately.
- Acceptance written now: if (a) and (b) differ by > 1 pp where (c) sides with one, the other is a harness defect ->
  fix the harness, re-measure S-1 (SLURM, --ntasks only). If (a) ~ (b) within 1 pp at stations and the 12.58 % mean
  comes from which stations enter the mid-span mean, document the mean definition and keep 12.58 %.
- Either way R1's *cause* stays D1; T1 only decides which number is the true residual.

### T2 -- re-measure the D1/D2/EA sensitivities on HEAD (1 h)

The L22 sensitivities (+0.54 % torque, +0.90 % thrust for GJ; -0.006 % for EI_edge) were taken at revision 1f6ab2b,
before the centrifugal K_G static-solve fix (T17, +10 % flap rotating), the BEM prebend/polar change (L4 T7), the
pretwist sign fix and the gmsh node weld. They are not citable for v2.
- Re-run `tools/l3_w6_scale.py` + `tools/l3_w6_run.py` (L22 recipe: rated one-way, 10.59 m/s, 7.56 rpm, pitch 0, gmsh
  chord-scaled N20 AR 1) at HEAD: base, GJ scaled to the deck (V1), EI_edge scaled (V2), EA scaled (V3 -- new, to give
  R4 a number instead of "no torque path"). SLURM `--ntasks=1`, `sequana_cpu_dev`, 2-3 min each.
- Output: torque, power, thrust, tip flap/edge/twist deltas per variant vs base. Acceptance (from the closure rule):
  a residual is declarable when its sensitivity on torque/power is below 1 %; above 1 % it goes to T6 as a decision.

### T3 -- EA (R4): independent evidence (30 min)

- Already measured (L-S83): layup mass 67 740 kg vs yaml 67 015 kg (+1.08 %); thin-wall EA vs deck +2.9..+10.4 % over
  eta 0.25-0.8. Pair it with T2's V3 sensitivity and with S-4 rated (centrifugal stiffening path, 1F 1.77 %, passes):
  EA's only route into the rotor response is the centrifugal stretch, and S-4 measures it.
- Output: the R4 declaration paragraph.

### T4 -- V-02 (R5): close as a reference limitation (20 min)

- No physics work: the reference describes a different blade revision (v1.0 vs v1.1) and the rows are already off L3.
  The substitute evidence for the same quantity is S-4 parked vs the official v1.1 deck: 1F 2.24 %, 1E 1.25 %, 2F 0.04 %.
- Output: R5 paragraph in the closure; group 32 keeps its rows on no level (the `check` warning stays, explained).

### T5 -- S-2 edgewise ratio on v2 (R6) (30 min)

- If T0 finds it below 5 %: nothing to do. If above: it is the static face of R3 (EI_edge, D2) -- show it with the
  T2 V2 variant (does scaling EI_edge to the deck bring the edge tip to the beam?). If V2 closes it, it is declared
  with D2; if not, it is a new finding reported to the user, not absorbed.

### T6 -- user decisions (15 min, the only stop)

Present the R1-R6 table with: residual at HEAD, cause, cross-check, sensitivity (T2), proposed verdict. Two decisions:
- D-A: accept D1/D2 as deck-model differences again on v2 (S5 holds) **or** reopen S5 and add the TE adhesive to the
  shell (l3-closure.md T7, predicted +5..7 pt GJ at eta 0.7-0.9: closes R1/R2 and moves R3; cost 1-2 days, outside today).
- D-B: accept the L3 v2 closure and open L5.

### T7 -- write the closure (1 h)

- `docs/records/validation_closures.md`: L3 v2 section, one row per R1-R6 (number, cause, evidence path, sensitivity, verdict).
- `odd/tasks/thesis-validation-plan.md`: L3 re-closed on v2 with the date, revision and the user's verbatim acceptance.
- Store: `gaps.yaml` / `levels.yaml` limitations for D1, D2, EA, V-02 with the T2 numbers; `contract` verdicts restamped
  only where the residual is `same`; `tools/validation_matrix.py check` 0 errors.
- Thesis text: one paragraph per declared limitation (what differs, why, how much it costs on torque/power).

### T8 -- open L5 one-way (30 min)

- Confirm L1, L2, L4 contract status (T0) so L5's implicit `requires` (all lower levels, levels.yaml:18-19) holds.
- Next session starts at l5-one-way.md T1 (BeamDyn under the S-5 AeroDyn loads) and the S8 twist-estimator decision.

### Out of today (recorded, not done)

- Store debt (no number moves): groups 68-70/72 residual patterns, group 7 id, 15 stale re-derive groups + group 60
  target (L-S86, L-S88). After L5 starts.
- l3-closure.md T6 (cap chamfer) and T7 (TE closure): only if D-A reopens S5.
- `tools/l5_s1_ea_gj_diag.py` sweeps `GMSH_STRIP_M`, which no longer has an effect (L-S72/L-S75).

## Specs, phase 2 (the harness repair, user decision 2026-11-24: "el arnes completo necesitamos cerrar la validacion
## competa hoy y llegar hasta el FSI")

- S7 (one configuration for everything compared): every v2 blade anchor is measured on the **same** mesh configuration as
  the rotor/BEM sensitivity campaign it is compared against: gmsh chord-scaled **N20 AR 1** (`V2_BLADE_CHORD_DIVISIONS=20`;
  identical cache key to the explicit `chord_divisions=20, span_aspect=1.0` the w6 tooling uses, verified L13). Under the
  new AGENTS.md rule 9 this mesh is not normative by itself: it carries convergence evidence for the ring-based quantities
  (N15-N30) and the closure must **show** convergence for the quantities it reports (T16: N15/N20/N30 for the cheap
  sectional and mass channels, N15/N20 for the modal ones).
- S8 (traceability, precondition of rule 9): every v2 validation prints the mesh it actually built (`mesh.v2_info`: mesher,
  element size or N, AR, skin reference, cache key) and the `V2_BLADE_*` environment overrides in force. A number that
  cannot be traced to a configuration is not evidence.
- S9 (S-7 measures the same physics as S-1): the torque is applied about the **ring normal**, as S-1 does, never about the
  global z axis -- on a pre-bent blade those are different load cases (L14). The twist estimator is
  `section_contour.ring_section_rotation` over the gmsh rings, weighted by **skin wall length**
  (`ring_tributary_lengths` over `_skin_wall_edges`), which is the weighting the blade guards already use because equal
  weights step where the ring node count changes (AGENTS.md "section rotation (twist)"). This is a structural anchor and is
  **not** the production BEM twist, which keeps equal nodal weights until L5 decides (S8 of the L3 closure, user L31):
  this task does not touch `BEMFSIParticipant._section_rotation`. The asserted band is **0.2-0.85** of the tip z, the same
  band as S-1, so the ratio stays out of the region where the FE static-torsion GJ is 7-9 pp softer than Bredt (L6); the
  old 0.3-0.9 band is printed for continuity, never asserted.
- S10 (S-2 measures what BeamDyn gives): the asserted tip metric is the **arc-weighted tip-ring mean**, not a single
  `argmax z` node, because the reference is a reference-axis point and the tip ring is twisted and non-planar (L16; the two
  differ by 0.02 % on LC3 today, so nothing is hidden by the change). One load distribution per physical case, in both the
  tip and the station test: **`arc`** for the 1 MN tip force (it is applied over the tip ring's arc) and **`area`** for the
  5 kN/m distributed load. The 0.25 m z-slab half-width is justified only for element-size meshes, so on N20 it is
  re-justified by measurement (T16 prints the station mean at half-widths 0.15/0.25/0.35) or the station metric moves to
  the eta-row ring mean.
- S11 (one reference per quantity): blade mass is validated against **one** reference, the official v1.1 BeamDyn deck M11
  integral over the reference-axis arc length (~66 997 kg), in both V-03 and V-05; the IEA tabular xlsx figure
  (67 921 kg) becomes a printed cross-check with its revision stated, because V-03 and V-05 cannot validate the same
  quantity against two references 1.4 % apart (L16). V-03's root-reaction check is kept but labelled for what it is: an
  equilibrium self-check against the same assembled M, not a validation against a reference.
- S12 (an anchor does not assert what its own audit rejects): S-4 asserts the arbiter the B3-2 audit names (ElastoDyn,
  `validation-l3-b3-audit.md:999`) and **prints** the rated BeamDyn 1E that the same audit calls an in-plane artefact;
  parked BeamDyn targets stay asserted. The hub-radius and precone mismatch is recorded in the docstring with its measured
  size (hub 3.97 vs 0: 1F +0.214 %, 1E +0.121 %, 2F +0.077 %, K10.4). V-02 identifies modes by **shape**
  (`classify_modes`, as S-4) instead of nearest frequency, and its 2F `xfail` is replaced by an explicit printed residual
  with the v1.0-vs-v1.1 reference limitation named; V-02 stays dropped from L3 (T4) -- this only stops it from hiding a red.

## Tasks, phase 2

| id | S | route | status | commit |
|---|---|---|---|---|
| T11 | S8 | inline (shared surface) | done (L17) | d7dfa7c |
| T12 | S10 | writer | done (L17) | d7dfa7c |
| T13 | S9 | writer | done (L17, L47, L49) | 2d72106 |
| T14 | S12 | writer | done (L17, L26) | e25c8f2 |
| T15 | S11 | writer | done (L17) | afd2759 |
| T16 | S7, S10 | inline + SLURM | done (L18-L20, L26, L44, L45, L49) | f2c738e |
| T17 | S7-S12 | store re-measure + closure | open (store + closure) |  |

### T11 -- mesh identity in every v2 validation (S8)
One helper in `tests/support/v2_blade.py` (e.g. `mesh_identity(mesh) -> str`) that renders `v2_info` plus the `V2_BLADE_*`
overrides, printed once per test module or class fixture in the seven v2 blade validations. No number changes.

### T12 -- S-2 (S10) | T13 -- S-7 (S9) | T14 -- S-4 and V-02 (S12) | T15 -- V-03 and V-05 (S11)
Each writer: read this document until `## Log`, implement its spec, keep every existing assertion that the spec does not
change, and report which `S#` it covered. Tests must fail for the right reason before they pass: the numbers these fixes
move are re-measured in T16, so a writer does **not** hand-tune a band to make its test green (S4). Store rows are not
edited by hand (S4, AGENTS.md): T17 re-derives them.

### T16 -- measure everything on one configuration, with convergence (S7)
SLURM, `V2_BLADE_CHORD_DIVISIONS=20`, `--ntasks=1`, TMPDIR under `$SCRATCH/tmp`: the seven anchors on N20, plus the
convergence evidence rule 9 now demands (N15/N20/N30 on the sectional and mass channels; N15/N20 on the modal ones), plus
the S-2 slab-width sweep (S10) and the w6 base/V1/V2 already measured on N20 (L8, L10, L11).

### T17 -- store and closure (S7-S12)
`tools/validation_matrix.py regression --group` per group, residuals recorded as measured (never `--write` over a moved
residual), the L3 v2 closure written into `docs/records/validation_closures.md` and `odd/tasks/thesis-validation-plan.md`, the
limitations D1/D2/EA/V-02 into the store, `check` at 0 errors, then L5 opens.

## Specs, phase 3 (brackets B and C, user decision 2026-11-24: "pues manda a implementar el solver de seccion para
## cerrar B y C y lanza BeamDym todo eso lo puedes hacer en paralelo")

- S14 (section tables, the interface between T19 and T20): one JSON per source, `logs/l3v2/sections/<source>.json`:
  `{"source": str, "provenance": str, "eta": [n], "z_m": [n], "K": [n][6][6], "M": [n][6][6], "notes": [str]}`, with
  `eta`/`z_m` **exactly the station grid of the official deck** `tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat`
  and K, M in **that deck's frame and DOF ordering**, so a blade file can be rewritten station by station. Sources:
  * `deck` -- the official deck, parsed as is (the identity case for the round trip of S15);
  * `sonata_yaml` -- SONATA run on the yaml (exports under `logs/chord_scaled/w1/`, tool `tools/l3_w1_sonata_export.py`):
    full 6x6 where the export carries it; if it carries only scalars, say so in `notes` and build the 6x6 as for
    `shell_yaml`;
  * `shell_yaml` -- our shell's own S-1 extraction on the N20 mesh (`compute_s1_v2` with `V2_BLADE_CHORD_DIVISIONS=20`):
    EA, EI_flap/EI_edge (elastic centre, principal axes), GJ, mass per length, interpolated onto the deck stations and
    **substituted into the deck's 6x6 by a consistent transform** (decompose the deck K at each station into elastic-
    centre / principal-axis form, replace the four diagonal stiffnesses, recompose back to the reference frame). The
    deck's shear stiffnesses, couplings, offsets and principal angle are kept and that is written in `notes`: this source
    isolates the four stiffnesses, nothing else.
  Also written: `logs/l3v2/sections/compare.json` + a printed table of EA, EI_flap, EI_edge, GJ, mass per station and
  source, ratios to the deck, and the mean over eta 0.2-0.85 and 0.8-0.95 -- the section-level check of our extraction
  against an independent section solver on the same yaml (L25: EA +7 % vs SONATA 0.99, outboard GJ ~14 pp).
- S15 (BeamDyn runner, with a verification gate before any new number): a blade-file writer from an S14 table plus the
  existing static pipeline (`tools/bd_static_reference.py` build/run/post, `tools/openfast-env/bin/beamdyn_driver`, same
  driver settings as `tests/IEA15MW/bd_static`: p60, the 1e-4 / 2e-4 load scales, linear, LC1-LC4, tip and station
  outputs). **Gate:** fed the `deck` table, the writer + pipeline must reproduce the committed
  `tests/IEA15MW/bd_static/LC*-p60-*/result.json` tip and station values to 1e-6 relative. If the gate fails, no variant
  result is reported. Variant outputs go to a new tree `logs/l3v2/bd_variants/<source>/`, never into
  `tests/IEA15MW/bd_static/`.
- S16 (the decomposition, closes S13 for the static channels): for LC1-LC4 (tip-ring mean and the station node) and for
  the S-7 twist integral:
  B = shell3D - BD(shell_yaml) (beam reduction + extraction consistency, same input);
  X = BD(shell_yaml) - BD(sonata_yaml) (two section solvers on the same yaml: our extraction checked);
  C = BD(sonata_yaml) - BD(deck) (yaml vs deck through an independent section solver).
  shell3D - BD(deck) = B + X + C exactly; every term is reported, none is tuned.

## Tasks, phase 3

| id | S | route | status | commit |
|---|---|---|---|---|
| T19 | S14 | writer (sections) | partial (L27, L28, L34; X vs C needs SONATA 6x6) | f2c738e |
| T20 | S15 | writer (BeamDyn writer + gate + runs) | done (L27, L28, L34) | f2c738e |
| T21 | S16 | inline, after T19+T20 | partial (B and X+C only, L34) | f2c738e |

## Specs, phase 4 (user decision 2026-11-24, verbatim: "ok vamos a eso despues de pasar todos los arreglos al flujo de
## produccion. y re comprobar todo lo corregido para evaluar si puede haber quedado algo fuera, por lo que quiero que
## reanalisses todo nuevamente con una profundidad mayor. Luego cerramos cualquier nuevo hallazgo, cerramos lo faltante
## e incluimos todo en L5")

- S17 (order of work, from the request): (1) carry every fix with a production consequence into the production flow;
  (2) re-check everything corrected today; (3) a deeper re-analysis for anything left out; (4) close the new findings;
  (5) close what is still missing (CalculiX parity on N20, store, closure text); (6) everything enters L5 -- **in a new
  session** (user, 2026-11-24: "pero L5 lo vamos a lanzar en otra sesion"): this session ends with the L5 handoff
  written, not with L5 started.
- S18 (what "a fix with a production consequence" means here, interpretation stated so the user can correct it): a
  defect found today whose *mechanism also lives in a production code path*, not a validation harness. Candidates:
  the all-node rigid fit that reads in-plane skin/TE distortion as twist (L31), if the production BEM twist uses it;
  the same moment-arm / station-selection pattern (L32), wherever production uses it; the mesh rule (AGENTS.md rule 9):
  every production entry point builds a mesh demonstrated converged for what it reports and states it. **Not** a fix:
  adding the TE adhesive (a model extension; S5 stands unless the user reopens it).
- S19 (depth of the re-analysis): adversarial, read-only, per area, with path:line evidence; every claim made today is
  re-checked against the code and the numbers, including my own changes (T11-T25) and my own tools; a finding is
  reported with its measured or bounded effect, and nothing is closed on a reading alone.

## Tasks, phase 4

| id | S | route | status | commit |
|---|---|---|---|---|
| T26 | S18, S19 | explore: production twist path and every production rigid-fit consumer | done (L37) |  |
| T27 | S18, S19 | explore: production mesh configuration of every entry point (rule 9) | done (L38) |  |
| T28 | S19 | explore: adversarial re-audit of T11-T25 (tests, tools, BeamDyn substitution) | done (L42) |  |
| T29 | S18, S19 | explore: same bug patterns elsewhere + store rows built on the biased extractor | done (L39) |  |
| T30 | S17 | inline: carry the production fixes (after T26-T29 and the user's twist-definition decision) | T30a done (L41, L48); twist definition awaiting user (L43) | e5a300e, c685f89, f2c738e |
| T31 | S17 | inline + SLURM: re-check, CalculiX N20 parity, store, closure, L5 | done (L89, closed) | this commit |

## Log

- L1 (2026-11-24) User request, verbatim: see S1 and S2.
- L2 (2026-11-24) Evidence map compiled from l3-outboard-section-stiffness.md, l3-closure.md, thesis-validation-plan.md,
  levels.yaml, gmsh-official-mesher.md L-S72/L-S80/L-S83/L-S86 (explorer mwuldbd2-2-fb4w). Gap found: the 2026-11-14
  L3 closure predates the v2 numbers; no user acceptance of the v2 values exists; the L22 sensitivities predate T17
  (centrifugal K_G), L4 T7 (BEM prebend/polars), the pretwist fix and the node weld.
- L3 (2026-11-24, T0, HEAD 3f637b9, scripts/aeroenv.sh) Baseline. Stored v2 values (rows at 88f985a/92515f2, 2026-11-23;
  88f985a..HEAD touches src/ only by the ruff style commit fb21050, no number moves): R1 S-1 GJ 12.5776 %, R3 EI_edge
  8.5733 %, R4 EA 7.0049 % (rows/38, mean |rel err| over 0.2-0.85 tip z, 49 bay centres; EI_flap 4.8803 %, mass 3.428 %);
  R2 S-7 1.08596 (rows/34:23-28; its tolerance text still quotes 0.909073, stale); R5 V-02 1F 7.1728 / 1E 6.8826 %
  (rows/32, off L3, levels.yaml:97-100); **R6 not measured on gmsh**: rows/39 LC3 is `not_measured`, its only v2 figure
  (+12.09 %, 2026-11-03) is on the retired mesher; the test prints both tip-node and tip-ring mean (metric chosen by the
  maintainer: ring mean, contract.yaml ~3075). gaps.yaml has no D1/D2/EA/V-02 entry (to write in T7).
  `contract --rows` (logs/check/l3v2_t0_contract_L{1..4}.txt, 4 min): L1 stale 159, L2 stale 83, L3 undecided 4 / stale 22 /
  unaudited 7 / absent 2, L4 stale 35 / unaudited 2; over ceiling 0 everywhere because the verdicts still carry v1 numbers
  at 64976d8; stale-by commits are mostly style/docs (fb21050, 2da4bc1, 8fe1260). **Finding:** the S-1 and S-2 v2 tests
  call `build_v2_blade(0.25)` with no `chord_divisions` (unless V2_BLADE_CHORD_DIVISIONS is set), i.e. the gmsh es 0.25
  mesh, not the chord-scaled N20 of this plan's title; T1 runs both meshes to settle which one the stored numbers are.
  T2 plan correction: in tools/l3_w6_run.py V3 = GJ+EI_edge, there is no EA variant; EA is bounded instead by the
  `radius_only` BEM case (deformed strip radius, rigid twist) added to the run, since the strip radius is EA's only
  route into the rotor; `W6_FACTORS` lets the run use a calibration re-derived at HEAD (logs/chord_scaled/w6v2/).
- L4 (2026-11-24, T4 draft, R5) V-02 is declared a reference limitation, not a model residual: NREL/TP-5000-75698
  tabulates the v1.0 blade while the yaml and the OpenFAST decks are v1.1 (l3-closure.md L12 (2)); the rows were dropped
  from L3 by the maintainer on 2026-10-26 and stay on no level (levels.yaml:97-100); the shell frequencies are
  mesh-converged (L-S80). The same quantity against the v1.1 deck is S-4 parked (group 40, L-S86): 1F 2.24 %, 1E 1.25 %,
  2F 0.04 %, all under 5 %. Verdict: no physics action; group 32 keeps its `check` warning, explained by this entry.
- L5 (2026-11-24, T5 + T1 partial, HEAD 3f637b9) **S-2 v2 measured** (SLURM 11758270, 2 min 15 s, env
  V2_BLADE_CHORD_DIVISIONS unset): LC1 -4.8398 %, LC2 tip +4.9455 %, LC4 -4.8106 %, **LC3 edge tip +10.8674 % (ring mean
  +10.84 %, node vs ring +0.02 %)**, 4 passed (LC3 printed only). LC1/LC4 reproduce the stored rows to 4 decimals, so the
  stored S-1/S-2 v2 numbers are the plain gmsh es 0.25 mesh (`build_v2_blade(0.25)`, no chord scaling), not N20.
  R6 = +10.87 % > 5 %: T5 diagnostic submitted (tools/l3v2_t5_lc3_beam.py, SLURM 11758273: Euler-Bernoulli tip
  compliance with the shell's own S-1 EI vs the deck EI; flap/LC2 as control).
  T1 default mesh (SLURM 11758265): (a) gmsh rows 12.5776 % (= stored R1 exactly; mid 0.3-0.7 7.16 %, outboard
  0.8-0.95 14.51 %, all signed negative = shell softer); (b) 0.25 m z strips 10.8430 % (= the old 10.85 %; mid 6.04 %,
  outboard 20.76 %). Same mesh, same solve: the 10.85 -> 12.58 jump is the ring definition alone (harness), and (a)/(b)
  differ by > 1 pp in both bands, in opposite directions. Which one is right is decided by (c) thin-wall (N20 job 11758266).
- L6 (2026-11-24, **T1 RESULT**, HEAD 3f637b9, SLURM 11758265 default / 11758266 N20, tools/l3v2_t1_gj_rings.py) GJ by
  three independent routes, same mesh and same solve per column (mean |rel err| vs the BeamDyn deck; every station negative
  = the shell is softer than the deck):

  | mesh | band | (a) gmsh rows | (b) 0.25 m z strips | (c) thin-wall Bredt |
  |---|---|---|---|---|
  | es 0.25 (the stored S-1 mesh) | 0.2-0.85 (31 bays) | **12.58 %** | 10.84 % | - |
  | es 0.25 | mid 0.3-0.7 | 7.16 % | 6.04 % | - |
  | es 0.25 | outboard 0.8-0.95 | 14.51 % | 20.76 % | - |
  | gmsh N20 AR 1 | 0.2-0.85 (31 bays) | 12.01 % | **12.10 %** | - |
  | gmsh N20 | mid 0.3-0.7 | 6.40 % | 6.69 % | - |
  | gmsh N20 | outboard 0.8-0.95 | 17.89 % | 16.69 % | - |
  | gmsh N20, 13 common eta stations 0.25-0.85 | mean | 10.00 % | 9.54 % | **8.00 %** |
  | gmsh N20, common stations | mid 0.3-0.7 | 7.09 % | 7.06 % | 5.69 % |
  | gmsh N20, common stations | outboard 0.8-0.95 | 20.31 % | 21.22 % | 13.48 % |

  Verdict against the acceptance written in T1: **no harness defect is provable, and R1 is physics.** (i) On the N20 mesh
  the two ring definitions agree to 0.09 pp, so the ring code is not biased; the 1.73 pp spread exists only on the plain
  es 0.25 unstructured mesh, where z strips and gmsh rows disagree in opposite directions per band (rows softer mid,
  strips softer outboard) -- i.e. the 10.85 -> 12.58 jump is this mesh's ring/bay sensitivity, not a change of physics and
  not a wrong estimator. (ii) The independent thin-wall Bredt route, which never touches the FE extraction, keeps the same
  sign and order at every station (mid 5.7 %, outboard 13.5 %), so the deck really is stiffer in torsion than the yaml
  section: D1 stands. (iii) New finding, reported not absorbed: outboard of eta 0.85 the FE static-torsion GJ is 7-9 pp
  softer than Bredt on the same section (eta 0.90: -19.8 / -18.2 vs -8.6 %; eta 0.95: -20.8 / -34.3 vs -11.7 %), so part
  of the outboard deficit is extraction-side (short bays at the tip taper, and the single-cell Bredt ignores the webs).
  That does not change R1's verdict; it bounds how much of the outboard number is trustworthy, and it is L5-irrelevant
  (the BEM reads twist, not GJ). **Number kept: R1 = 12.58 % on the stored es 0.25 mesh (= the stored row, reproduced),
  12.0-12.1 % on N20.** No re-measurement of group 38 is needed.
- L7 (2026-11-24, **T5 RESULT**, R6, SLURM 11758273, tools/l3v2_t5_lc3_beam.py) Euler-Bernoulli tip compliance
  (delta ~ int (L-z)^2/EI dz) with the shell's own S-1 EI vs the deck EI, same mesh as S-2: edgewise predicts **+15.83 %**
  tip excess, flapwise **+2.97 %**. Measured S-2: LC3 edge **+10.87 %**, LC2 flap +4.95 %. Reading: R6 is the static face
  of R3 (EI_edge, D2) -- the sectional edgewise deficit alone already over-predicts the measured edge excess, so nothing
  unexplained is left to find (the beam estimate ignores the shear and bend-twist coupling the shell carries, both of
  which stiffen the response; the flap channel shows the same bracket in the other direction). Verdict: declared with D2,
  not a new finding. Note R6's metric: node and tip-ring mean differ by 0.02 %, so the metric choice is immaterial here.
- L8 (2026-11-24, T2 partial, SLURM 11758267, calibration re-derived at HEAD into logs/chord_scaled/w6v2/factors.json)
  Base rated one-way on gmsh N20 AR 1 (10.59 m/s, 7.56 rpm, pitch 0): rigid torque 20.695 MN m, thrust 2.5255 MN; the
  deformed geometry costs torque -6.63 % and thrust -12.60 %. Split into the two production feedback channels:
  **twist_only** (elastic twist, rigid radius) -4.75 % torque / -10.92 % thrust; **radius_only** (deformed strip radius,
  rigid twist) -2.18 % torque / -2.20 % thrust. Tip: flap 18.68 m, edge 1.73 m, twist 3.27 deg; strip radius change
  -1.289 m at worst (bending shortening dominates; max_dr 0). V1 (GJ) and V2 (EI_edge) pending.
- L9 (2026-11-24, **configuration audit**, user instruction mid-session, verbatim: "segun entendi se usaron
  configuraciones viejas del mallador para los resultados. esto apunta que antes de correr cualquier analisis hay que
  hacer una revision detallada de la configuracion del analisis, para saber que estamos comparando") Audit of what mesh
  every v2 blade validation actually builds, vs the reference mesh AGENTS.md declares ("Reference mesh: gmsh chord-scaled
  N20 AR 1", converged N15-N30):

  | consumer | mesh actually built | reference? |
  |---|---|---|
  | S-1 (38), S-2 (39), S-4 (40), S-7 (34), V-02 (32), V-03 (41), V-05 (42) | `build_v2_blade(0.25, skin_reference="mid")`: gmsh, **element size 0.25, no chord scaling**, AR default | **no** |
  | `tools/l3_w6_*.py`, `l3_torque_sensitivity.solve_rated`, the BEM/rotor sensitivity campaign | `chord_divisions=20, es_range=(0.05,0.25)`, AR 1 | yes |

  `V2_BLADE_CHORD_DIVISIONS` is the only switch that would move the tests onto the reference mesh, and **nothing in
  tests/, tools/, scripts/ or any sbatch sets it** (only `tests/support/test_v2_blade.py:159`, its own unit test). So the
  whole stored v2 L3 structural set was measured on a non-reference mesh, while the aero/rotor sensitivity tooling it is
  compared against was measured on the reference one. Two consequences, both measured today, not assumed:
  (i) the number moves: S-1 GJ 12.58 % (es 0.25) vs 12.01 % (N20); (ii) the es 0.25 mesh is the ill-behaved one -- the
  ring definition swings it by 1.73 pp there and by 0.09 pp on N20 (L6).
  Re-measuring on the reference mesh needs **no code change**: `cache_key` drops the element size when `chord_divisions`
  is set and ignores `es_range` (v2_blade.py:105-125), so `V2_BLADE_CHORD_DIVISIONS=20` reproduces exactly the arrays the
  w6 tooling uses, and they are already in `$SCRATCH/tmp/v2_blade_cache` (61 entries; T1's N20 job loaded them).
  Scope of a re-measure: groups 38, 39, 34, 40, 41, 42 (and 32 off-level) -- it invalidates the rows that pass too, not
  only the reds. Cost: S-1 ~6 min, S-2 ~3 min, S-7/V-03/V-05 small, **S-4 ~25-30 min** (the dominant one). Decision D-C
  goes to the user in T6.
- L10 (2026-11-24, **T2 V1 RESULT**, SLURM 11758268, 2 min 42 s) GJ scaled to the deck (V1, outboard of eta 0.6, cap
  +25 %), rated one-way on gmsh N20 AR 1 vs base: **torque +0.707 %, power +0.707 %, thrust +1.055 %** (deformed case);
  the whole effect sits in the twist channel (twist_only +0.728 % torque, radius_only +0.009 %), as expected. Tip elastic
  twist 3.2675 -> 2.8215 deg (-0.446 deg, the stiffer blade untwists less); tip flap 18.685 -> 18.659 m, edge unchanged.
  Comparison with the pre-T17 figure it replaces (L22, revision 1f6ab2b): +0.54 % torque, +0.90 % thrust -- same order,
  ~30 % larger at HEAD. Against the T2 acceptance (declarable below 1 % on torque/power): **torque/power pass at 0.71 %;
  thrust is 1.06 %, above the 1 % line** and is reported as such, not rounded down.
- L11 (2026-11-24, **T2 V2 RESULT**, SLURM 11758269, 2 min 50 s) EI_edge scaled to the deck (V2, LE/TE zone outboard of
  eta 0.6): **torque -0.0245 %, power -0.0245 %, thrust -0.0840 %** vs base; twist_only -0.0665 %, radius_only +0.0493 %
  (the two channels nearly cancel). Tip edge 1.7342 -> 1.7214 m (-0.74 %), flap 18.685 -> 18.579 m, twist 3.2675 ->
  3.1617 deg. L22's figure it replaces was -0.006 %: same order, still negligible. Acceptance: **declarable** (far below
  1 % on torque/power and on thrust).
- L12 (2026-11-24, **T3 RESULT**, R4 = EA 7.00 %) EA has no variant in `tools/l3_w6_run.py` (V3 there is GJ+EI_edge, the
  plan's "V3 = EA" was wrong), and a pure EA scale is not reachable by scaling ply moduli (E1 moves EI with EA). EA is
  therefore bounded by its only route into the rotor, the BEM strip radius, measured directly today:
  (i) the **entire** radius channel costs -2.178 % torque / -2.203 % thrust (L8), and that channel is dominated by
  bending shortening, not by axial stretch (dr in [-1.289, 0] m: every strip moves inboard, which an axial-stiffness error
  cannot produce); (ii) the channel is nearly insensitive to outboard stiffness changes of the size of these residuals
  (radius_only moves +0.009 % for V1 and +0.049 % for V2), so a 7 % EA error cannot move torque by anything near 1 %;
  (iii) the centrifugal-stretch path EA governs is measured independently by S-4 rated, which **passes** at 1F 1.77 %,
  1E 1.34 %, 2F 0.06 % (group 40, L-S86); (iv) independent section evidence (L-S83): layup mass 67 740 vs yaml 67 015 kg
  (+1.08 %), thin-wall EA vs deck +2.9..+10.4 % over eta 0.25-0.8, i.e. the deck under-represents the yaml spar cap
  (SONATA layer-end rounding), which is the same cause as D1/D2 on a different channel. Not isolated and said so: the
  axial-stretch sub-part of the radius channel was not separated from the bending part, so (i) is an upper bound, not the
  EA sensitivity itself. Verdict: **declared** (cause named, independent cross-check, bounded sensitivity below 1 % on
  torque/power).
- L13 (2026-11-24, user instruction, verbatim: "no mandes la remedicion completa a lo loco revisa cuidadosamente cada
  validacion para verificar que estemos midiendo lo que queremos medir en todos los aspectos n osolo con la malla")
  The three N20 re-measure jobs (11758303/04/05) were cancelled before running. AGENTS.md rule 9 rewritten first: no
  mesh is declared normative any more; the rule is that every physical analysis runs on a mesh demonstrated converged
  **for the quantity it reports**, that a mesh converged for one quantity is not converged for another, that all numbers
  compared against each other must come from the same mesh configuration, and that the configuration the code will
  actually build (including env overrides) is read and stated before running. The old numbers (0.5 m rejected, N15-N30)
  stay as evidence in docs/records/blade_mesh_size_rule.md and odd/tasks/gmsh-chord-scaled-mesh.md, not as the rule.
  Verified before any re-measure: `V2_BLADE_CHORD_DIVISIONS=20` yields the identical cache key to the explicit
  `chord_divisions=20, span_aspect=1.0` call the w6 tooling uses (6a32ea374cd4...), and both meshes are already cached,
  so moving the tests onto N20 regenerates nothing.
- L14 (2026-11-24, **per-validation audit, S-1 (38) and S-7 (34)**, explorer mwuohelr-2-oyau, read-only) Beyond the mesh,
  these aspects do not measure what the anchor claims, every one with path:line evidence in the explorer handoff:
  * **S-7 applies its torque about the global z axis** (1000 N m wall shear flow about (0,0,1), test :47) while **S-1
    applies its about the ring normal**. On a pre-bent blade those are different load cases, so S-7's ratio and S-1's GJ
    are not the same physics; the pre-bend projects part of the global-z torque into bending.
  * **S-7's twist estimator is a third estimator**: 40 equal-z slices over the whole blade, rigid fit about the slice node
    mean with **equal nodal weights over skin and web nodes**, rotation about **global z** (`tools/run_s7_torsion.py:138`).
    It is neither S-1's ring-normal measure nor production `ring_section_rotation`. AGENTS.md's twist convention says the
    weighting choice moves rated torque -0.56 % / thrust -1.10 %, so this is not a free choice. Which estimator S-7
    validates has to be decided before its number means anything.
  * **S-7's band 0.3-0.9 x 117.0 m is hard-coded** and reaches outboard of eta 0.85, i.e. into the region where the FE
    static-torsion GJ is 7-9 pp softer than Bredt (L6). The ratio therefore mixes the model difference it wants to report
    with an extraction artefact. S-1's band stops at 0.85 and sits just at the edge of it.
  * **S-1 reads EI about the station centroid against an elastic-centre principal-axes reference**, and the code states
    bend-twist coupling is not removed. Same name, not strictly the same quantity.
  * **Stale store text, group 34**: rows/34:20 and contract.yaml:56 quote 0.909073 measured "on the OML skin" while the
    test now builds `skin_reference="mid"`; groups.yaml:1090-1125 still says "+-30 %", "measured 6.04 %" and "force
    couples" although the load is now wall shear flow and the bound is 0.05. To be re-derived from a real run, never
    hand-edited.
  * Neither test prints the mesh it built, so a stored number cannot be traced to a mesh. Printing `mesh.v2_info` is the
    cheapest fix and it is a precondition of the new rule 9.
- L15 (2026-11-24, **per-validation audit, S-4 (40) and V-02 (32)**, explorer mwuohpgu-4-dth8, read-only)
  * **V-02 is unsalvageable as written, on two counts, not one.** Besides the v1.0-vs-v1.1 reference (R5, L4), the test
    matches each mode by **nearest frequency** (`_closest`, test:100-103) with **no shape classification at all**, over
    only 10 modes: a local panel mode can land nearer than the intended beam mode and nobody would see it. 2F sits behind
    an `xfail` at >= 5 %, i.e. a hidden red. The 2F justification quotes a 6.33 % measurement from an es 0.25 mesh of
    2026-09-30 that no longer exists. Verdict: T4 stands and is reinforced -- V-02 stays dropped, and it must not be
    re-measured as if a new mesh could fix it.
  * **S-4 asserts a target its own audit rejects:** the rated BeamDyn 1E is called an "in-plane artefact" and excluded in
    `odd/tasks/validation-l3-b3-audit.md:999`, yet the test asserts it (test:44-47). The same audit says ElastoDyn decides
    pass/fail, but the test only prints ElastoDyn. The test's "same as v1, read its docstring" points at
    `tests/test_iea15mw_s4_rotating_modal.py`, which no longer exists.
  * S-4 mode identification is sounder than V-02's (`classify_modes`: rigid-section projection per span bin, family
    dominance >= 2x, 12 modes, raises when too few are found), but it has no MAC check and its thresholds were calibrated
    on the es 0.25 mesh -- so moving the mesh re-opens the classifier, it does not just move a number.
  * **Hub radius: verified, not a new defect.** `validation-l3-b3-audit.md:1225-1231, 1357-1362` (K10.4): the shell runs
    with `rotation_center=0` (root on the axis) while the MBC3 reference carries HubRad 3.97 m and PreCone -4 deg, and the
    measured effect of hub 3.97 vs hub 0 is **1F +0.214 %, 1E +0.121 %, 2F +0.077 %**. Known, quantified, below the
    residuals it would explain. It stays a recorded configuration mismatch.
- L16 (2026-11-24, **per-validation audit, S-2 (39), V-03 (41), V-05 (42)**, explorer mwuohemm-3-crwg, read-only)
  * **S-2's tip metric is a single `argmax z` node** (`run_s2_static_cases.py:124`) on a twisted, non-planar tip ring,
    compared against the BeamDyn **reference-axis** tip point. The tip-ring mean is computed and only printed (today they
    differ by 0.02 % on LC3, L7, so the fix is free and the metric becomes defensible).
  * **LC4 is two different load cases in the two tests that share its name**: the tip-node test distributes the 5 kN/m
    with `equal` shares, the station test with `area` (s2:86-95 vs 212-224). LC2/LC3 have the same split (`equal` at the
    tip, `arc` at the station). One distribution has to be chosen before the numbers are comparable.
  * **The asserted station metric is a z-slab mean of half-width 0.25 m, hard-coded**, and justified only for element-size
    meshes (0.25/0.177/0.15). It does not scale with a chord-scaled mesh, so on N20 it must be re-justified, not assumed.
  * **V-03 and V-05 validate the same quantity (blade mass) against two references 1.4 % apart**: V-03 uses the IEA
    tabular xlsx 67 921 kg, V-05 the v1.1 BeamDyn deck M11 integral ~66 997 kg. A shell mass can pass one and fail the
    other. The xlsx revision was not verified; given R5 it may be the v1.0 blade.
  * **V-03's reaction check is tautological**: both sides come from the same assembled M, so it verifies equilibrium, not
    a reference; its tip band [1.2, 4.0] m has no stated origin (S-2 LC1 is the real gravity comparison at -2.2315 m).
  * **V-05 is named "structural properties" but only compares mass**; EA/EI/GJ live in S-1. The anchor claim exceeds
    what the test measures.
  * LC2 is a linear-vs-linear comparison at ~82 m of tip deflection on a 117 m blade (~70 % of span): internally
    consistent as a linear-stiffness check, and it must never be read as physical behaviour. That is already why the LC2
    tip is not asserted.
  * No v2 validation prints the mesh it built (`mesh.v2_info` is available and unused) in any of the seven tests, so no
    stored number can be traced to a configuration. That is a precondition of the new AGENTS.md rule 9.
- L17 (2026-11-24, **T11-T15 DONE inline**, HEAD 3f637b9 + working tree) The four writers for T12-T15 could not run: the
  `gentle-ai-worker` role failed four times with `Model "pi-claude/claude-sonnet-5-5:high" not found` before taking a
  single turn. Harness unavailability, not a task failure; not retried. Everything was implemented inline instead.
  * **T11 (S8)**: `tests/support/v2_blade.py` now records the resolved sizing on `mesh.v2_info` (mesher, element size,
    chord divisions, AR, eta bounds, collapse) and exposes `mesh_identity(mesh)`, which renders it with the `V2_BLADE_*`
    overrides in force. All seven v2 blade validations print it once per mesh build. Verified: with
    `V2_BLADE_CHORD_DIVISIONS=20` it prints `mesher=gmsh chord N=20 AR=1 skin=mid nodes=38485 elements=39648
    cache=6a32ea374cd4c40d env={'V2_BLADE_CHORD_DIVISIONS': '20'}`.
  * **T13 (S9, S-7)**: torque now applied about the **tip ring's own plane normal** (SVD, oriented along the root->tip
    span vector), the same construction as `tools/run_s1_sectional.py:216-232`, and the delivered moment about that
    normal is printed; estimator replaced by `ring_section_rotation` over the **production rings**
    (`tools/production_rings.ring_profile`) weighted by **skin wall length** (`mesh_corner_edges` restricted to
    `allOuterShellEls`); asserted band **0.2-0.85 of the tip z** from the mesh's own z range, legacy 0.3-0.9 printed.
  * **T12 (S10, S-2)**: asserted tip metric is the **arc-weighted tip-ring mean** (single argmax-z node printed with the
    node-vs-ring delta, plus the unweighted ring mean); **one distribution per case** (`arc` for the 1 MN tip force,
    `area` for the 5 kN/m), identical in the tip and the station test; the station test prints the slab-mean at
    half-widths 0.15/0.25/0.35 m so the 0.25 m choice is shown, not assumed.
  * **T15 (S11, V-03/V-05)**: both now assert blade mass against the **one** reference, the official v1.1 BeamDyn deck
    M11 integral (~66 997 kg); the IEA tabular 67 921 kg is printed as a cross-check with its revision declared
    unestablished; V-03's reaction test renamed `test_root_reaction_equilibrium_self_check` and printed as a self-check,
    not a validation; V-03's unexplained [1.2, 4.0] m tip band replaced by a printed comparison against the BeamDyn LC1
    value S-2 asserts (-2.2314828 m); V-05's docstring now says it compares mass only and points at S-1 for EA/EI/GJ.
  * **T14 (S12, S-4/V-02)**: S-4 asserts **both arbiters** (ElastoDyn deciding, per `validation-l3-b3-audit.md:999`,
    which until now was printed only while BeamDyn was asserted -- the inverse of the audit's rule), with the **rated
    BeamDyn 1E printed only** as the audit's in-plane artefact, and the hub-radius/precone mismatch recorded in the
    docstring with its measured size (K10.4). V-02 identifies 1F/1E/2F **by shape** via `classify_modes` over 14 modes
    (a classification failure raises; `_closest` could return a local panel mode) and its 2F **`xfail` is gone**: the
    residual is printed and asserted. V-02 stays dropped from L3.
  * Gate: `ruff check` clean on everything touched; `pytest --collect-only tests/validation/blade/v2/` collects 34 tests.
    No band, tolerance or expected value was widened or moved (S4).
  * **Expected reds until T16 measures them**: S-7 (load case, estimator and band all changed, the stored 1.086 cannot
    survive), S-2 tip rows (metric and distribution changed), V-03 mass (reference changed by 1.4 %), S-4 (ElastoDyn now
    decides: the stored shell values sit ~-4.6 % on 1F, ~-5.0 % on 1E and ~-8.0 % on 2F against ElastoDyn, so 2F at
    least is expected red), V-02 2F (xfail removed over a converged ~6 % gap).
- L18 (2026-11-24, T16 submitted) SLURM, `V2_BLADE_CHORD_DIVISIONS` the only knob: **N20** 11758335 (S-1, S-7, V-05),
  11758336 (S-2, V-03), 11758337 (S-4, V-02, bigmem 2 h); **convergence evidence for rule 9** on the sectional/mass/
  torsion channels at **N15** 11758338 and **N30** 11758339. The w6 rotor sensitivities (base/V1/V2) are already on N20
  (L8, L10, L11), so for the first time every compared number shares one configuration.
- L19 (2026-11-24, **T16 partial RESULTS**, HEAD 3f637b9 + the T11-T15 repair, `V2_BLADE_CHORD_DIVISIONS` the only knob)
  * **S-7 repaired, and the residual is bigger, not smaller** (SLURM 11758335, N20): ratio **1.151334 (15.13 %)** over
    0.20-0.85 z_tip (397 production rings; legacy band 0.30-0.90: 1.120657, printed; tip twist 0.3145 deg, 697 rings,
    34 NaN). The stored number was 1.08596 (8.60 %). Two measured causes, both from the repair: the tip ring normal is
    **[0.000964, -0.09805, 0.995181]**, i.e. **9.8 deg off the global z** the old test used, so the old load case put
    ~1.5 % of the torque into bending instead of torsion and read the rest with a different estimator; and the delivered
    moment about that normal is now exact (1000.000 N m of 1000 requested). **Reading: the repaired S-7 agrees with S-1
    instead of under-reporting it** -- a 12.0 % GJ deficit (D1) integrated from the root gives a 15.1 % twist excess,
    which is the physically coherent pair, and the old 8.60 % was an artefact of the wrong axis and estimator.
  * **S-1 on N20** (same job): GJ **12.0134 %**, EI_edge **8.8743 %**, EA **7.0168 %**; EI_flap and mass pass.
  * **V-05 mass on N20**: 67 103.9 kg vs the official v1.1 deck integral 66 996.9 kg = **+0.1598 %** (bound 5 %), and
    **V-03 now asserts the same reference** (S11), so the 1.4 % disagreement between the two mass anchors is gone.
  * **Convergence of the sectional channels** (rule 9 evidence, S7): N15 -> N20 moves GJ 11.8134 -> 12.0134 % (+0.20 pp),
    EI_edge 8.5108 -> 8.8743 % (+0.36 pp), EA 6.9771 -> 7.0168 % (+0.04 pp), V-05 mass 0.1238 -> 0.1598 % (+0.04 pp).
    N30 was **OOM-killed** on `sequana_cpu` (83 953 nodes, 4.27 GB at the kill, SLURM 11758339) and resubmitted to
    `sequana_cpu_bigmem` (11758346); S-7 runs separately at N15/N20/N30 (11758342/43/44) after its fix.
  * **S-7 bug found and fixed during T16** (not a result, a defect of the new code): the production root ring sits at a
    slightly negative z (mid-surface inset), which is inboard of every BeamDyn station, so `beam_twist_profile_deg`
    raised `IndexError`. The beam profile is now evaluated only on the rings of the band.
- L20 (2026-11-24, **convergence closed for the sectional and torsion channels**, rule 9 evidence) Same tests, same
  code, `V2_BLADE_CHORD_DIVISIONS` 15 / 20 / 30 (SLURM 11758338, 11758335/43, 11758358/59; N30 needed `--ntasks=8`
  after two OOM kills at 4.27 GB with one task):

  | channel | N15 | N20 | N30 | N20 -> N30 |
  |---|---|---|---|---|
  | S-1 GJ | 11.8134 % | 12.0134 % | 11.6189 % | -0.39 pp (non-monotone, band +-0.4 pp) |
  | S-1 EI_edge | 8.5108 % | 8.8743 % | 9.1221 % | +0.25 pp (monotone, slowing) |
  | S-1 EA | 6.9771 % | 7.0168 % | 6.9998 % | -0.02 pp |
  | V-05 / V-03 mass vs deck | +0.1238 % | +0.1598 % | pass | - |
  | **S-7 ratio** | 1.160991 | 1.151334 | **1.150932** | **-0.04 pp: converged** |

  Every red sits well outside the 5 % line at all three meshes, so no verdict depends on the mesh; the mesh moves each
  number by at most 0.4 pp. S-7 is converged to 0.04 pp.
- L21 (2026-11-24, **T18 first pass**, tools/l3v2_t18_section_to_response.py, SLURM 11758376) Beam-theory response from
  the shell's own S-1 properties vs from the deck's, same stations. **S-7: the GJ deficit predicts +19.36 % twist excess,
  measured +15.13 %**: the sectional deficit alone over-explains the global red by 4.2 pp, the same pattern as LC3 (L7:
  predicted +15.83 %, measured +11.93 %). The bending integrals came out NaN because one EI station is invalid; fixed
  (invalid stations dropped on both sides alike) and resubmitted as 11758388.
- L22 (2026-11-24, user, verbatim) "ahi tenemos una osa importante estas diferencias que estamos midiendo es contra
  BeamDyn que es otro metodo numerico que reduce la pala a una viga. Segun entiendo hasta ahora podemos medir la diferencia
  entre los dos modelos, pero con ninguno de los dos modelos podemos decir cual es mas fisicamente coherente con la
  realidad." Already recorded by the store as a standing gap: `docs/validation/gaps.yaml:209` `experimental_validation`,
  "Every reference in this suite is a code, a closed form or a published model; none is a measurement." And sharper for
  this blade: the IEA 15 MW RWT is a reference design that was never built, so no measurement of it can exist.
- L23 (2026-11-24, **T18 RESULT**, SLURM 11758388, N20; one invalid EI station at z 115.798 dropped on both sides)
  Beam response from the shell's own sections vs from the deck's, Euler-Bernoulli on a straight axis on both sides:

  | case | predicted by sections | measured shell vs BeamDyn | unexplained |
  |---|---|---|---|
  | LC1 gravity flap | -0.57 % (deck mass) / -2.14 % (shell mass both sides) | -4.75 % | -4.2 / -2.6 pp |
  | LC2 tip force flap | +2.34 % | +3.42 % | +1.1 pp |
  | LC3 tip force edge | +16.55 % | +11.93 % | -4.6 pp (sections over-explain) |
  | LC4 uniform flap | -1.16 % | -5.23 % | **-4.1 pp** |
  | S-7 tip torque | +25.95 % (was +19.36 % with the tip station in) | +15.13 % | not usable, see below |

  Readings: (i) **the sign flip between LC2 (+) and LC4 (-) is explained** by the EI_flap profile: the shell is stiffer
  than the deck inboard and softer outboard, and a tip force weights the outboard compliance while a distributed load
  weights the inboard one. (ii) **About 3-4 pp of the distributed-flap stiffness excess (LC1, LC4) is NOT explained by
  the sections**: it is a response-level difference between the shell and the beam reduction, with candidates not
  measured here (BeamDyn's curved, pre-bent reference axis vs a straight-axis integral; where the line load acts relative
  to the shear centre; the section deforming in its own plane, which a beam cannot do). (iii) **The S-7 prediction is
  not robust**: it moved from +19.4 % to +26.0 % when one tip station was dropped, because int dz/GJ is dominated by the
  razor tip where GJ -> 0; it must be restricted to the asserted band before it can explain anything. The earlier claim
  "S-7 is quantitatively explained" (reply after L21) is withdrawn until that is done.
- L24 (2026-11-24, user, verbatim) "si para mi esta claro que si comparamos modelos vs modelos debe haber diferencias,
  pero solo podemos ocnsiderar estas diferencias como aceptables cuando descartemos cualquier error de implementacion o
  configuracion de los modelos. porque podemos estar aceptando errores de modelo o de implementacion como diferencias
  entre modelos." **This becomes the acceptance criterion (S13) and supersedes the "declare" proposals made earlier in
  this session for D1/D2/EA/S-7/LC3/LC4**: none of them is declared until its implementation and configuration
  brackets are measured.
- S13 (derived from L24, the acceptance rule for every model-vs-model residual): a residual
  `shell(yaml) - BeamDyn(deck)` is accepted as a model difference only after it is decomposed and each part measured:
  (A) **implementation** -- our shell vs another shell code (CalculiX) on the same mesh, layup and load: must agree
  within the solver tolerance, otherwise it is our bug; (B) **model form** -- shell vs a beam built from the *same* input
  (section properties computed from the yaml, not the deck); (C) **input/configuration** -- that beam vs BeamDyn on the
  deck. Only (B) may be accepted as a difference between models, and only (C) may be declared as a difference between the
  yaml and the deck. Element-level verification that exercises the same physics (L1/L2, including the red MITC4 thin
  twisted-beam benchmark) is part of (A). Inventory of what exists per bracket: explorer mwuqwfew-9-h9qn.
- L25 (2026-11-24, **S13 inventory**, explorer mwuqwfew-9-h9qn, read-only) What exists per bracket:
  * **A (shell vs CalculiX, same mesh/layup/load)**: S-7 `tools/ccx_s7_torsion_gmsh.py` shell/ccx 0.9946 (es 0.25, pre-repair
    load case); S-2 static T10 ccx S8R LC1 0.00 %, LC4 -0.01 %, LC2 -0.55 % (v1 meshes, es 0.25); modal
    `test_blade_ccx_parity.py` 0.005-0.12 % (v2 yaml, es 0.25); unit-force reads L-S31 (<1 % tip). **None on N20 and
    none after today's repair; nothing for the S-1 sectional channels.** ccx 2.20 at `venv/bin/ccx`.
  * **C (yaml vs deck, through an independent section solver)**: SONATA 2026 on the yaml: **GJ/deck 0.904 (eta 0.5),
    0.957 (eta 0.8); EI_edge/deck 0.927 / 0.819; EA/deck 0.99** (`l3-outboard-section-stiffness.md:171`). SONATA 2021
    gave EI_edge ~1.02, so the C evidence itself depends on the section-solver version.
  * **B (shell vs a beam from the same yaml)**: no in-house beam takes 6x6 from the yaml; BeamDyn driver exists
    (`tools/openfast-env/bin/beamdyn_driver`, `tools/bd_static_reference.py`) but no blade.dat built from SONATA output.
  * Element: the red MITC4 thin twisted-beam benchmark (t/L 2.7e-4, 90 deg over 12 m) is judged an unlikely contributor
    (blade walls 10-50 mm, gentle twist, <1 % shell-vs-ccx on the blade) -- **inference, not measured**; its ccx S8R
    arbiter is stale. L1 159 / L2 83 rows stale (by 2da4bc1, fb21050, 8fe1260), none over the ceiling.
  Reading against S13: **mid-span GJ and EI_edge are consistent with C** (yaml softer than the deck by about what the
  shell reads); **outboard GJ is not** (SONATA: yaml only 4.3 % softer at eta 0.8, the shell reads ~18-20 %), so ~14 pp
  sit in A or B -- the same region where FE GJ is 7-9 pp below Bredt; **EA is not either** (SONATA: yaml EA = deck, the
  shell reads +7 %). The EA estimator was checked for the classic hoop-constrained-A11 error and is clean
  (`laminate_a11_eff` = 1/(A^-1)[0,0], hoop-free, `tools/run_s1_sectional.py:94-101`), so the +7 % is unexplained:
  **EA, declared earlier in this session, is withdrawn as a suspect.**
- L26 (2026-11-24, **S-4 and V-02 on N20**, SLURM 11758337, 36 min) vs BeamDyn: parked 1F **+2.19 %**, 1E **-1.29 %**,
  2F **-0.02 %** (from the V-02 shape-identified families, same mesh/solver at omega 0); rated 1F **+1.72 %**, 1E -1.38 %
  (printed), 2F **-0.13 %**. vs ElastoDyn: parked 1E -7.39 %, rated 1F -4.49 %, 1E -7.55 %, 2F -8.01 % (failed as
  asserted in T14). V-02 by shape: labels flap, edge, flap, edge, flap, torsion, edge, local x7; 1F 7.22 %, 1E 6.84 %,
  **2F 10.75 %** vs the v1.0 report.
  **Finding that proves L24 on a real case:** the V-02 2F used to be 1.5539 Hz (6.33 %, "converged shell-vs-beam validity
  limit") with `_closest`, i.e. the mode nearest the 1.659 Hz reference. Identified by shape it is **1.4807 Hz**, which
  matches BeamDyn's parked 2F (1.4809 Hz) to 0.02 %. The old number was a **different mode**, picked because it sat
  nearest the target; the "validity limit" explanation in the test docstring (and the es 1.0/0.5/0.25 "convergence"
  quoted there) was built on a misidentified mode. A harness error had been accepted as a model difference for weeks.
  For S-4 the picture is coherent under S13: shell vs ccx 0.005-0.12 % (A, es 0.25), shell vs BeamDyn 0.02-2.2 %, and
  ElastoDyn 6.5-8.7 % above *both* -- an assumed-modes (Rayleigh-Ritz on a polynomial basis) upper bound, a property of
  that reference model.
- L27 (2026-11-24, **T19/T20 implementation, inline**) Writers unavailable again: `gentle-ai-worker` model missing
  (L17) and `jd-fix-agent` is reserved for Judgment Day dispatches; not retried. Format map by explorer
  mwur2zcb-a-kbas. **No SONATA 6x6 exists on disk**: the w1 exports are section geometry only, so `sonata_yaml` (the
  independent split of X from C) needs a new SONATA stiffness run in the sonata conda env and is **not done today**.
  What is done instead, without trusting any new solver: `tools/l3v2_beamdyn.py`.
  * Substitution (S14 `shell_yaml`): per station, EA, the elastic-centre offset and the principal frame V of the Schur
    bending block are separated; EA, EI_flap (lo), EI_edge (hi) and GJ about the shear centre are replaced by the shell's
    S-1 ratios, offsets/V/shear/couplings kept, M scaled by the mass ratio. **Identity check: substituting the deck's own
    values returns the deck to 1.03e-11 relative** (bound 1e-10).
  * Writer: **the blade file written from the deck table is byte-identical to the official file** (checked by string
    equality), so the writer adds nothing.
  * Gate (S15) submitted: SLURM 11758403, LC1-LC4 at p60, scale 1e-4, nodes 53-61, against the committed
    `tests/IEA15MW/bd_static/LC*-p60-s0.0001-nodes/result.json` (1e-6). Shell variant: SLURM 11758404 (S-1 on N20 ->
    table -> LC1-LC4). With these two, B = shell3D - BD(shell sections) and X+C = BD(shell sections) - BD(deck) are
    measured; X and C are not separated until a SONATA stiffness run exists.
- L28 (2026-11-24, **GATE PASS + B and X+C measured**, SLURM 11758403/04, N20)
  * Gate: the deck through the new writer + pipeline reproduces the committed BeamDyn LC1-LC4 tip and node results with
    **0.000e+00** difference (blade file round trip 0.000e+00). The new code is verified; every variant number below is
    a section-property effect, not a pipeline effect. One BeamDyn static case takes < 30 s.
  * BeamDyn with the shell's own S-1 sections (shell_yaml, deck geometry/shear/couplings kept), linear, scale 1e-4:

    | case | BD(deck) | BD(shell sections) | X+C = BD(shell)/BD(deck)-1 | shell3D (T16) | B = shell3D/BD(shell)-1 | total |
    |---|---|---|---|---|---|---|
    | LC1 tip uy | -2.231483 | -2.222170 | -0.42 % | -2.125401 | **-4.36 %** | -4.75 % |
    | LC1 node 56 | -2.158325 | -2.149606 | -0.40 % | -2.059756 | **-4.18 %** | -4.57 % |
    | LC2 tip uy | 82.273278 | 84.482981 | +2.69 % | 85.086446 | +0.71 % | +3.42 % |
    | LC2 node 56 | 73.611629 | 74.950014 | +1.82 % | 72.280511 | **-3.56 %** | -1.81 % |
    | LC3 tip ux | 34.469441 | 40.099099 | **+16.33 %** | 38.581434 | -3.79 % | +11.93 % |
    | LC3 node 56 | 31.903817 | 36.613680 | +14.76 % | 34.851023 | -4.81 % | +9.24 % |
    | LC4 tip uy | 9.062631 | 8.974504 | -0.97 % | 8.588775 | **-4.30 %** | -5.23 % |
    | LC4 node 56 | 8.632019 | 8.532157 | -1.16 % | 8.235775 | -3.47 % | -4.59 % |

    (1+B)(1+X+C) reproduces the total exactly. Reading: **LC3 is a section-property red** (X+C +16.3 %); **LC1 and LC4 are
    not** (X+C only -0.4 / -1.0 %): their red is B. The straight-axis hypothesis of L23 is ruled out, since BeamDyn
    carries the curved, pre-bent axis. B is a consistent **-3.5 to -4.8 %** (the 3D shell is stiffer than a beam made
    of its own extracted sections) everywhere except the LC2 tip.
- L29 (2026-11-24, **T22: the S-1 extraction itself reads EI low**, tools/l3v2_t22_ei_extraction_check.py, login node
  < 1 min) S-1 static-response extraction (N20) vs the thin-wall section integral of the same yaml on the same raw N20
  mesh (`l3_w6_scale.thin_wall`, no FE response involved), shell/thin-wall - 1 [%]:

  | eta | 0.20 | 0.30 | 0.40 | 0.50 | 0.60 | 0.70 | 0.80 | 0.85 | 0.90 | 0.95 |
  |---|---|---|---|---|---|---|---|---|---|---|
  | EA | -3.6 | -1.7 | -1.6 | -1.5 | -1.5 | -1.5 | -1.2 | -2.0 | -1.7 | -3.3 |
  | EI_flap | -1.7 | -1.5 | -3.6 | -3.8 | -4.0 | -5.3 | -7.7 | -8.6 | -13.6 | -22.3 |
  | EI_edge | -18.6 | -8.4 | -5.8 | -5.5 | -7.8 | -6.8 | -11.2 | -14.2 | -16.3 | -23.7 |
  | GJ | -17.6 | -6.0 | -1.2 | +0.3 | -0.5 | -4.5 | -6.9 | -2.0 | -12.3 | -10.3 |

  Means over 0.2-0.85: EA -1.72, **EI_flap -3.97**, EI_edge -9.01, GJ -3.37 %. **Two independent measurements agree:**
  the S-1 EI_flap extraction sits ~4 % below the section integral, and a beam built from the S-1 sections is ~4 % softer
  than the 3D shell (B, L28). The simplest consistent reading is that **the S-1 static-response extraction under-reads
  the shell's bending stiffness by ~4 % mid-span and by 9-24 % outboard of eta 0.85** -- an error of our extraction
  harness, not a difference between models, exactly the case L24 warned about. Not yet proven: thin-wall is itself a
  model (single wall, no shear lag, no section distortion), so for EI_edge, where the wide TE panels carry real shear
  lag, part of the 9 % may be physics the shell has and thin-wall lacks. The decisive check is the extractor on a
  prismatic thin-walled tube/box shell whose EI is exact.
- L30 (2026-11-24, **tip refinement result**, the purpose of the gmsh mesher; tools/l3v2_t1_gj_rings.py, SLURM 11758406/
  08/07) S-1 GJ by static torsion (gmsh rows), signed vs the deck, per tip station, against the mesh-independent thin-wall
  Bredt value of the same section:

  | eta | N15 (23 070 nodes) | N20 (38 485) | N30 (83 953) | Bredt |
  |---|---|---|---|---|
  | 0.75 | -21.8 | -21.4 | -22.1 | -18.4 |
  | 0.80 | -25.9 | -28.4 | -28.6 | -23.1 |
  | 0.85 | -9.0 | -12.2 | -8.8 | -10.4 |
  | 0.875 | -23.7 | -21.1 | **-16.2** | -14.0 |
  | 0.90 | -24.7 | -19.8 | **-10.3** | -8.6 |
  | 0.925 | -19.1 | -10.4 | +2.9 | -5.9 |
  | 0.95 | -20.6 | -20.8 | -36.9 | -11.7 |

  Readings: (i) **refinement does what the gmsh mesher was built for between eta 0.85 and 0.9**: the extraction
  converges onto the independent Bredt value (eta 0.9: gap 16 -> 11 -> 1.7 pp; eta 0.875: 10 -> 7 -> 2 pp). So the
  outboard GJ "deficit" of N20 is largely **unconverged extraction**, not physics and not the yaml. (ii) **Outboard of
  eta ~0.925 the extraction does not converge** -- it scatters more as the mesh refines (+2.9, -36.9 %): the stations sit
  inside the load-introduction zone of the tip torque (the St-Venant end effect decays over about one section depth,
  which near the tip is of the order of the remaining span), so the static-torsion reading there is ill-posed whatever
  the mesh. Those stations are not evidence; the asserted S-1 band stops at 0.85 and is unaffected. (iii) At eta
  0.75-0.80 a **stable 4-5 pp gap** to Bredt remains at all three meshes: not resolution; candidate the all-node fit
  distortion bias (T23 running) or Bredt's own single-wall limits.
- L31 (2026-11-24, **T23 RESULT + section-solver cross-check**, SLURM 11758410, N20; `logs/chord_scaled/w1/metrics.txt`)
  * All-node vs box-node fit (caps + webs; same solves), each vs the thin-wall integral of the same section, mean over
    0.2-0.85: **EI_flap -3.97 -> -3.79 %** (no change: the -4 % flap under-read is NOT the distortion bias; hypothesis
    rejected), EI_edge -9.01 -> -9.91 % (no change), **GJ -3.37 -> -0.50 %** (the all-node fit carries ~3 pp of
    distortion bias in torsion; with the box fit our FE GJ agrees with the independent Bredt integral to 0.5 % on
    average). Box GJ at eta 0.9 is +65 % (few box nodes inside the tip load-introduction zone, L30): not evidence.
  * Independent section solvers on the same yaml (metrics.txt, GJ/deck): **eta 0.8: SONATA-2026 with its own TE
    adhesive 0.957, SONATA without adhesive 0.815, solid 3D section (ccx) bonded 0.810, our Bredt ~0.77, our shell
    (box fit) ~0.80.** The yaml defines `adhesive` only as a material (`IEA-15-240-RWT.yaml:1087`); **no blade layer uses
    it**, so "with adhesive" is SONATA's own addition and the deck's (D1 as originally stated holds). Four methods that
    model the yaml as written agree at ~0.80; the adhesive accounts for the rest. That is S13 satisfied for GJ at
    eta <= 0.85: extraction checked against an analytic integral (box fit, 0.5 %), input difference identified and
    cross-checked by three independent section models.
  * The same file shows the section solvers do **not** agree with each other at the 5 % level elsewhere: eta 0.5 GJ
    0.68 (SONATA no adhesive) / 0.90 (SONATA-2026) / 0.94 (solid) / 0.98 (SONATA-2021); EI_flap 0.88 (SONATA) vs 1.07
    (solid); EI_edge at 0.8 is 0.81-0.85 in every model, adhesive or not -- so the edge deficit is not the adhesive.
    These solvers cannot arbitrate EI to 5 %, and any C statement for EI has to carry that spread.
  * Consequence for S-1: GJ must be read with the box fit (the all-node reading carries a measured ~3 pp harness bias).
    The remaining S-1 GJ red with the box fit is estimated ~8.5 % over 0.2-0.85 (Bredt-vs-deck mean 8.0 % times the
    -0.5 % box-vs-Bredt), concentrated at eta 0.6-0.85 and explained by the deck's adhesive. To be measured, not quoted.
- L32 (2026-11-24, **IMPLEMENTATION ERROR FOUND AND FIXED in the S-1 EI extractor**, the case L24 asked to rule out)
  * T25 (tools/l3v2_t25_ei_prismatic.py): the extractor on a **prismatic** rectangular tube (4 x 2 m, t 0.02 m, L 24 m,
    isotropic, exact EI from the mid-surface strips) read EI_flap **-1 % at the root drifting to -100 % at the last
    station**, EI_edge -5 % mean: a method bias, not a blade property.
  * Cause: `SectionalExtractor._ei_tangent_frame` (`src/aeroelast/postprocess/sectional.py`) measured the moment arm
    of the tip load to `tip_c = cen[-1]`, the centroid of the last **selected** station, while the load acts on the last
    station of the **full** membership (`ei_from_static_response` loads `membership[sts[-1]]`). Any `stations=` subset
    -- S-1 passes the 49 bay centres, which stop ~1.2 m short of the tip -- shortened every arm by that gap:
    M_read/M_true = (L - d - z)/(L - z), worst near the tip, ~4 % mid-span on the blade. GJ has no arm (constant torque),
    which is why it never showed this drift. The global-frame path (`M = load * (L - zs)` with L from all stations) was
    already right.
  * Fix: the arm is measured to the loaded station's centroid, taken before the selection (5 lines).
  * Test, RED -> GREEN: `tests/software/test_ei_tangent_moment_arm.py` (station subset must not change the EI read at a
    kept station; subset reading must recover the exact EI of the prismatic tube to 1 % in the clean window 6-14 m):
    **2 failed on HEAD's sectional.py, 2 passed with the fix** (8.6 s / 9.0 s). Before the fix the subset read EI_flap
    8.68e9 at z 3.38 m against 1.228e10 with all stations (-29 %); after it, flap is **+0.36 %** of exact from 4 to 15 m
    and edge **+0.07 %** mean -- the method is right, only the arm was wrong.
  * Physical end zones seen on the tube and kept out of the test window: the clamped root (+3.6 % at 0.4 m) and the
    tip load-introduction zone (~1.5 flange widths, equal nodal forces bending the 4 m flanges out of plane).
  * **Consequence: every EI number taken with `frame="tangent", stations=...` is biased low by the arm error**: S-1
    EI_flap and EI_edge (groups 38 and earlier), the B and X+C split of L28, T18's predictions and T22's EI rows. The
    production solvers and the FSI path do not use this extractor. Re-measured with the fix: S-1 N20 SLURM 11758419,
    BeamDyn shell-sections variant 11758420. Shared-code tests (`test_box_kinematics.py`,
    `test_s1_station_independence.py`, `test_sectional_tangent_frame.py`) + `check.sh quick` running (job-11).
  * GJ with the box fit (L31) re-measured on N20 before this fix (SLURM 11758418): **S-1 GJ 12.01 -> 9.46 %**.
- L33 (2026-11-24) Shared-code check after the L32 fix: `test_box_kinematics.py`, `test_s1_station_independence.py`,
  `test_sectional_tangent_frame.py`, `test_ei_tangent_moment_arm.py` **22 passed** (105 s); `scripts/check.sh quick`
  **OK** (ruff clean, 75 passed, 1 xfailed; logs/check/quick-20261124T112304.log). Committed alone as **334b69b**
  `fix(sectional): measure the tangent-frame EI moment arm to the loaded tip station` (Risk item 3: shared extractor
  whose EI numbers the validation store consumes).
- L34 (2026-11-24, **re-measured with the fixed extractor**, SLURM 11758419 S-1 / 11758420 BeamDyn, N20)
  * S-1 (mean |rel err| 0.2-0.85 vs the deck): **EI_flap 4.45 -> 5.03 %** (the arm bug had been hiding a flap red: the
    shell is ~4.5 % stiffer than the deck in flap, ratio 1.045, and the low bias cancelled it), **EI_edge 8.87 ->
    7.75 %** (ratio 0.945), GJ (box fit) 9.46 % (ratio 0.899), EA 7.02 % (no arm, unchanged; ratio 1.064), mass passes.
  * BeamDyn decomposition, B = shell3D / BD(shell sections) - 1, X+C = BD(shell sections) / BD(deck) - 1:

    | case | X+C tip | B tip | X+C node 56 | **B node 56** | total node 56 |
    |---|---|---|---|---|---|
    | LC1 gravity | -2.21 % | -2.61 % | -2.16 % | **-2.46 %** | -4.57 % |
    | LC2 flap tip force | -2.40 % | +5.96 % | -2.62 % | **+0.84 %** | -1.81 % |
    | LC3 edge tip force | +11.50 % | +0.38 % | +10.50 % | **-1.14 %** | +9.24 % |
    | LC4 distributed | -3.59 % | -1.70 % | -3.65 % | **-0.98 %** | -4.59 % |

    Readings: (i) **B fell from -4 % to within +-2.5 % at the interior station for every case**: a beam built from the
    shell's own (now correctly extracted) sections reproduces the 3D shell, so the reduction to a beam is not where the
    reds come from. (ii) The reds are now section-property differences carried by X+C, with the expected signs: the
    shell is stiffer in flap (LC1/LC4 under-deflect, LC2 too) and softer edgewise (LC3 over-deflects +10.5 %).
    (iii) The LC2 **tip** B of +6 % is the tip load-introduction zone (a 1 MN load into the razor tip; the shell gains
    12.8 m between node 56 and the tip, the beam 9.5 m) -- the same reason the LC2 tip was never asserted. Tip values are
    not evidence of the beam reduction; the station values are.
  * S13 status for the static channels: A (extraction exact on a prismatic tube: flap +0.36 %, edge +0.07 %; GJ box vs
    Bredt 0.5 %) and B (+-2.5 % at the station) measured; **X vs C not separable** without a SONATA 6x6 (none on disk;
    and SONATA versions disagree among themselves by up to 30 pp on GJ at eta 0.5, L31).
- L35 (2026-11-24, user, verbatim) "ok vamos a eso despues de pasar todos los arreglos al flujo de produccion. y re
  comprobar todo lo corregido para evaluar si puede haber quedado algo fuera, por lo que quiero que reanalisses todo
  nuevamente con una profundidad mayor. Luego cerramos cualquier nuevo hallazgo, cerramos lo faltante e incluimos todo en
  L5". Phase 4 specs S17-S19 and tasks T26-T31 written from it.
- L36 (2026-11-24, user, verbatim) "pero L5 lo vamos a lanzar en otra sesion". S17 (6) amended: L5 starts in a new session from a handoff written here.
- L37 (2026-11-24, **T26 RESULT**, explorer mwussbk9-b-hq9d, read-only) Production twist path:
  `BEMFSIParticipant._section_rotation` (`src/aeroelast/solvers/bem/fsi_participant.py:948-986`) is an **equal-weight,
  all-node affine fit** (plain lstsq, antisymmetric part) over every node of the physical ring -- skin, TE panels, caps
  and webs (`_find_strip_rings :930-946`, `physical_ring_labels`). It is an unweighted copy of
  `section_contour.ring_section_rotation`; the twist enters the BEM at `_compute_deformed_geometry :836-838` when
  `bem.deformed_twist` is true; the radius uses the mean strip displacement, not a fit. No other production consumer
  (Rust `rotor_fsi.rs`, `fsi/*.py`, `ForceProjector`) fits a section rotation. **So the production twist is exposed to the
  distortion bias of L31, structurally more than the all-node rigid fit (it also follows node density).** Recorded
  comparisons of definitions exist only on the **2026-10 es 0.25 mesh** (C5 `core-torsion.md:113-131`; T19
  `l3-closure.md:868-891`): chord vs production +0.46 % torque / +1.71 % thrust, box +0.25 % / +0.77 %, skin+web arc
  -0.56 % / -1.10 %; tip strips erratic. Under rule 9 those numbers are **not comparable** with today's N20 evidence, and
  `l3_torque_sensitivity.ring_rotations` finds the box by a name rule (SPAR/_SW) that v2 meshes do not have (their box
  comes from `box_node_mask` -> `_v2_box_element_sets`), so its box definition would be empty on v2. No definition is
  decided as physically right: `core-torsion.md:99-103` says the aerodynamic twist is the chord-line rotation and the
  beam-equivalent twist is the box rotation. **Needed before the user can choose: the four definitions (equal-weight,
  skin-arc, box, chord) measured on v2 N20 at rated, with torque/thrust per definition.**
- L38 (2026-11-24, **T27 RESULT**, explorer mwussbl4-c-0a88, read-only) Production mesh configuration:
  * **Trap found:** `BladeMesh`/`RotorMesh`/`BladeModel` default to chord-scaled N20 AR 1 when no sizing is given
    (`core/config.py:316,338`, `core/mesh/generators.py:1073,1163-1165`), but a YAML with `type: GmshBladeMesh` and no
    sizing keys builds a **uniform 0.25 m** mesh: `runner.py:764` and `cli/run_bem_fsi.py:294` pass
    `element_size=params.get("element_size", 0.25)` and `GmshBladeMesh.__init__` defaults `element_size=0.25`,
    `chord_divisions=None` (`gmsh_blade.py:225-236`). Same mesher, two defaults, chosen by which key names the generator
    -- the production twin of the test-side trap of L9.
  * No `V2_BLADE_*` or sizing environment variable is read in `src/`; the L5 cases (`cases/l5_oneway_rated/*`,
    `cases/l5_twoway_rated/*`, solid and fluid, smoke included) set chord-scaled N20 AR 1 explicitly and agree.
  * Element-size 0.25 cases (not N20): ab_test, frontiersin_2025_yaw*, ch6_prepared_cases, yaw smoke, parked_v50,
    convergence_b1_b2 fluid files (paired with N20 solids). None >= 0.3; the registry (`scripts/mesh-size-debt.txt`) holds
    no production case. Stale comments "element_size = 0.5 m" in three `*_h_coarse.yaml` headers that set N20.
  * **Production logs no mesh identity** (runner prints node/element counts only, `runner.py:194, 535-568`); cheapest
    place: `GmshBladeMesh.generate` / `_arrays` (`gmsh_blade.py:254-260`), where the resolved sizing is known.
  * **Convergence evidence for what L5 reports** (`odd/tasks/gmsh-chord-scaled-mesh.md`, N10-N40): modal, S-2 ring
    means, LC3, S-7 and rated flap deflection converged from N15-N20 (< 0.3-0.4 %); rated twist r <= 90 m +-0.03 deg;
    r 97-107 m ~1.5 % (above the 1 % criterion); **tip twist r >= 110 m not converged and not well defined** (ring
    merging below N40); **no N-sequence for absolute rated torque, power or thrust**. Under rule 9 the L5 quantities need
    that sequence before they are evidence.
- L39 (2026-11-24, **T29 RESULT**, explorer mwussbmz-e-r759, read-only) Same patterns elsewhere:
  * Moment arm: `_ei_tangent_frame` is the only extractor with an arm; the global-frame path, GJ and EA have none. Every
    caller passing `stations=` to the tangent path was biased before 334b69b; **production: none**. Store rows affected:
    **only group 38**, rows `s1_sectional_edgewise_ei` and `s1_sectional_flapwise_ei` (and their pending twins in
    `docs/validation/_pending/63-v2_blade_sectional_distribution/`). Documents quoting the biased EI as evidence:
    this file (R3, L18, L21, L23, L28, L29 -- L32/L34 carry the fixed values), `l3-outboard-section-stiffness.md`
    (:10, :164, :183, :201, :205), `thesis-validation-plan.md:22,44-46`, and older tasks (l3-closure, beamdyn-arbiter-
    midsurface, blade-input-audit, gmsh-official-mesher L-S86). The L31 all-vs-box EI comparison used the same arm for
    both fits, so its *difference* (-3.97 vs -3.79 %) is not affected; its absolute values are.
  * Nearest-value mode matching, **still present**: `tests/test_iea15mw_sx_campbell_cross.py:56-60,66,77` (`_match`:
    nearest MBC3 frequency at the same rpm, then asserted) and `tools/v02_modal_convergence.py:46` (the old V-02 logic;
    it produced the 1.4866/1.5452/1.5539 Hz "convergence" quoted in the V-02 2F docstring, now known to be a wrong mode).
  * All-node rigid fits: `section_twists_deg` default `all` in ~10 tools; production twist is the equal-weight ring
    fit (L37). Two references: only the printed xlsx cross-check remains in V-03; the v1 file
    `test_blade_iea15mw_validation.py:15,107-113` quotes 65 250 kg from TP-75698 (v1.0), assertion status unread.
- L40 (2026-11-24, submitted) Rule-9 convergence of the rated loads L5 will report: `tools/l3_w6_run.py base` with
  `W6_N` 15/20/30 (SLURM 11758436/37/38); twist definitions a/b/c/d on v2 N20 with the BEM loads per definition
  (`tools/l3v2_t30_twist_definitions.py`, SLURM 11758439) for the production twist decision.
- L41 (2026-11-24, **T30a production fix: no silent mesh, and the mesh is logged**) The trap of L38 is closed in
  production. New `aeroelast.core.mesh.gmsh_blade.gmsh_blade_from_config(yaml_file, params, default_skin)`: a YAML
  `GmshBladeMesh` block **must state `element_size` or `chord_divisions`** (ValueError citing rule 9 otherwise); the
  two production entry points (`FSIRunner._gmsh_blade_generator`, `cli/run_bem_fsi._build_mesh`) call it instead of
  injecting `element_size=0.25`, each keeping its surface default (runner `_blade_skin_reference` -> mid, BEM-FSI ->
  oml); the duplicate `_gmsh_sizing_kwargs` / `_GMSH_SIZING_KEYS` of `run_bem_fsi.py` are removed. `GmshBladeMesh.describe()`
  renders the resolved configuration and **`generate()` logs it with the node and element counts** (rule 9 traceability
  in production; there was none). Blast radius checked before the change: **155 YAMLs use GmshBladeMesh, 0 omit the
  sizing**, so no case changes behaviour. Test RED -> GREEN: `tests/software/test_gmsh_blade_from_config.py` (collection
  error on HEAD, 5 passed with the fix: refusal, uniform, chord-scaled, skin precedence, the logged line). Entry-point
  tests + quick gate running (job-14).
- L42 (2026-11-24, **T28 RESULT**, explorer mwussblz-d-j66j, adversarial re-audit of today's changes) Verdicts:
  * **Correction of my own number (L19):** the tip-ring normal [0.00096, -0.09805, 0.99518] is **5.6 deg** off the global
    z axis (arccos 0.99518), not 9.8 deg -- 0.098 is a sine. The torque fraction lost to bending by the old global-z load
    is 1 - cos 5.6 deg = **0.48 %**, not "~1.5 %". The repaired S-7 number (1.1513) is unaffected; the explanation of
    why the old 8.60 % was low must not lean on the 9.8 deg figure.
  * S-7 residual defects: (i) torque about the tip-ring normal but rotation read about global z with a constant-M
    reference: the beam twist about z is int M (n.t)/GJ, so the reference over-states by up to 1 - n.t ~ 0.5 %;
    (ii) `ring_profile` takes every physical ring (`min_nodes=1`) while the guards drop partial gmsh fragments
    (`min_nodes=3`, web-edge-excluded weights); fragments at z 27.4-27.8 sit in the band; (iii) `_band_ratio` drops NaN
    rings while the docstring says "never dropped".
  * V-02: the docstrings and the 2F assertion message still call 2F a "converged ~6 % shell-vs-beam validity limit" --
    false since L26 (the 6.33 % was a wrong mode).
  * S-4: ElastoDyn asserted first hides the BeamDyn assertion when red; and the AGENTS.md S-4 anchor numbers
    (-1.4 / -5.6 / -1.7 % vs ElastoDyn) are es 0.25 / OML, a different configuration from the v2 mid-surface N20 run.
  * `l3v2_beamdyn.py`: the shell GJ ratio is taken against K55 but applied to the shear-centre GJ (~0.6 % at eta 0.5;
    torsion channel only, no LC1-LC4 number moves). The shell EI is read about untwisted global axes while the deck's
    lo/hi are principal (estimated < 1 % at eta >= 0.2).
  * `l3v2_t1_gj_rings.py`: the Bredt column's bands were normalised by its own last station (eta 0.95), not the tip, so
    its json band means are on shifted bands. **L6's table is unaffected**: its common-station means (8.00 / 5.69 /
    13.48 %) were computed by eta from the per-station table, not from those bands.
  * `l3v2_t18_section_to_response.py`: superseded by the BeamDyn decomposition (its MEASURED values predate the arm fix).
  * `mesh_identity` omits min_band_elements / min_band_fraction / eta_bounds (two N20 meshes with different band rules
    print alike but for the cache prefix).
  * Correct as written: S-2 load distributions and tip metric; V-03/V-05 one mass reference; V-02 omega = 0 is truly
    parked; the arm fix 334b69b in every caller; the B and X+C arithmetic of L28/L34 (recomputed to +-0.02 pp).
  * Small and stated: LC4 integrates q over the projected z (117.0 m) where BeamDyn uses arc length (117.149 m), ~0.1 %.
- L43 (2026-11-24, **T30 RESULT: twist definitions on v2 N20**, SLURM 11758439, rated one-way 10.59 m/s / 7.56 rpm /
  pitch 0, deformed radius, production wall flow, 50 strips; `tools/l3v2_t30_twist_definitions.py`)

  | definition | torque vs production | thrust vs production | twist r/R 0.5 / 0.7 / 0.85 / 0.95 / tip [deg] |
  |---|---|---|---|
  | a production (equal-weight, all ring nodes) | 0 | 0 | -0.079 / -0.674 / -3.070 / -4.416 / -3.267 |
  | b chord line (LE-TE vector) | **+3.449 %** | **+7.011 %** | -0.030 / -0.550 / -1.407 / -2.805 / -4.770 |
  | c box (caps + webs, `box_node_mask`) | +0.133 % | +1.485 % | -0.144 / -0.656 / -2.045 / -2.510 / -10.326 |
  | d skin arc (guards' weighting) | -0.603 % | -0.860 % | -0.083 / -0.691 / -3.232 / -4.733 / -3.285 |

  Rigid: torque 20.695 MN m, thrust 2.5255 MN. Readings: (i) inboard of r/R 0.7 all four agree within 0.12 deg;
  (ii) **at r/R 0.85 they spread from -1.4 to -3.2 deg**, and that spread moves rated torque by up to **3.4 %** and
  thrust by up to **7.0 %** -- far more than the 0.46 % / 1.71 % recorded for chord on the 2026-10 es 0.25 mesh (C5),
  which under rule 9 was not comparable anyway; (iii) the three structural readings (a, c, d) agree within 0.74 % torque
  / 2.3 % thrust; the chord line is the outlier because it follows the trailing edge, which deforms in its own plane
  (a camber change the other three average out); (iv) the tip strip is not evidence in any definition (box -10.3 deg).
  **This is the largest single open sensitivity of L5 and it is a definition, not a bug**: the BEM needs the rotation of
  the airfoil's chord reference, and with a deforming section no ring fit is exactly that. User decision; recorded for
  the L5 handoff.
- L44 (2026-11-24, **rated loads, rule-9 sequence, partial**, SLURM 11758436/37; 11758438 N30 running) Deformed rated
  one-way, production twist: N15 (23 070 nodes) torque 19.3858 MN m, thrust 2.21551 MN, tip flap 18.7386 m, tip twist
  3.3587 deg; N20 (38 485) torque 19.3230 (**-0.32 %**), thrust 2.20726 (**-0.37 %**), flap 18.6846 (-0.29 %), twist
  3.2675 deg (-2.7 %). Rigid identical. Torque, thrust and flap move < 0.4 % N15 -> N20; tip twist does not meet 1 %.
- L45 (2026-11-24, **rated loads, rule-9 sequence, complete**, SLURM 11758438, `logs/l3v2/rated/base_n30.json`) N30
  (83 953 nodes): torque 19.3696 MN m (**+0.24 %** from N20), thrust 2.21348 MN (**+0.28 %**), tip flap 18.6417 m
  (-0.23 %), tip twist 2.2548 deg (**-31 %**). N15 -> N20 -> N30 is not monotone for torque and thrust (-0.32 %, +0.24 %):
  scatter of +-0.3 %, inside the 1 % criterion, so **rated torque, thrust and flap tip are converged from N15** on the
  chord-scaled mesh; **tip twist is not** (3.36 / 3.27 / 2.25 deg), consistent with L38 (tip rings merge below N40). The
  r/R <= 0.9 strips agree within ~0.1 deg across N. Quick gate after T30a: 75 passed, 1 xfailed
  (`logs/check/quick-20261124T114854.log`).
- L46 (2026-11-24, **S-7 after the L42 repairs, found red**, `logs/l3v2/t32_S7_n{15,20,30}.out`, uncommitted test) With
  rotation about the local tangent, tip torque about the ring normal and the reference M int (n.t)/GJ: N20 ratio
  **1.177009** over 0.20-0.85 (32 rings, 0 NaN; legacy 0.30-0.90: 1.121724) -- up from 1.1513, while L42 bounded the
  reference correction at ~0.5 %. **N15 and N30 crash** before the ratio (`IndexError: index -1 is out of bounds for
  axis 0 with size 0`, traceback line 32 of each log). Both are open: the +2.3 pp move is unexplained and the
  test is not usable across the N sequence.
- L47 (2026-11-24, **S-7 decomposition measured**, `tools/l3v2_s7_decompose.py`, `logs/l3v2/s7_decompose_n{15,20}.{out,json}`,
  one solve per N on the production strip rings, 16 reading combinations) Band 0.20-0.85, N20 (N15 within 0.17 pp):
  * axis (tangent vs global z): **0.04 pp**; n.t reference on/off: **0.43 pp**; arc length ds = dz/t_z: **0.07 pp**;
    per-ring vs z-trapezoid mean: **0.96 pp**. Every reading choice together moves the ratio < 1.5 pp: **the L42 repairs
    did not cause a red, and none is a sign, frame or unit error.**
  * Correction of L46: S-7 was already red before the repairs (1.1513 is 15 % against the 5 % bound). The 1.1513 ->
    1.177 move is the ring set (397 physical rings, fragments included -> 50 production strip rings), i.e. how many rings
    of each span region enter an unweighted mean; the legacy 0.30-0.90 band moved only +0.1 pp.
  * The physics, per ring (tangent, n.t, dz): ratio ~1.07-1.08 at z/z_tip 0.5-0.6, rising to 1.11-1.18 at 0.7-0.9;
    inboard of 0.3 the twist is < 5e-4 deg/kN m and the ratio reaches 1.3-2.3 (transition region, near-zero
    denominator) -- the 0.20 band edge puts that region into the asserted mean. **The red is the shell-vs-BeamDyn
    torsional stiffness gap already found by T1 (L6: 8-13 %), not a harness defect.**
  * Test repaired (uncommitted): beam query clamped at z = 0 (the N15/N30 IndexError, the L19 regression) and the arc
    factor 1/t_z; the asserted per-ring mean and the band are **not** changed. Re-run: N20 login node, N15 SLURM 11758479,
    N30 SLURM 11758480 (`logs/l3v2/t47_S7_n*.out`).
- L48 (2026-11-24, **independent verification of e5a300e (Risk item 3)**, gentle-ai-verify mwutwmde-2-pcqv) Callers,
  surface defaults, key forwarding (probe: identical constructor attributes over 8 param sets; `eta_bounds` is now also
  forwarded, an addition) and blast radius (155 YAMLs / 155 blocks / 0 without sizing) **pass**. **Fail: six existing
  tests went red** (four spies patched `runner.GmshBladeMesh`, which the runner no longer builds; two locked in the
  removed 0.25 default), green at e5a300e^. Fixed in c685f89 (patch target moved to `gmsh_blade`; the two tests are now
  refusal tests): 20 passed over the entry-point tests. Follow-up, not changed: `core/config.py:327`
  `GmshBladeMeshParams.element_size = 0.25` still advertises the default (typed params, not on the runner path).
- L49 (2026-11-24, **S-7 repaired test, N sequence**, `logs/l3v2/t47_S7_n{15,20,30}.out`; N15 SLURM 11758479, N20 login
  node, N30 SLURM 11758497 with `--ntasks=8` -- two N30 attempts with `--ntasks=1` were OOM-killed at ~1 min 45 s on
  sequana_cpu and on sequana_cpu_bigmem; the N30 S-7 solve peaks at 8.6 GB RSS, which needs the memory of 8 CPUs)
  Ratio over 0.20-0.85 (32 rings, 0 NaN): N15 **1.177725**, N20 **1.176294**, N30 **1.176409**; legacy 0.30-0.90:
  N20 1.120772, N30 1.119876. The IndexError is gone at every N and **the S-7 number is converged in N (0.12 pp)**. It
  stays red against the 5 % bound: the shell is 7-18 % softer in torsion than the BeamDyn K55 along the span (L47).
  Whether the bound or the band is the right contract is an accuracy question for the closure, not a harness defect.
- L50 (2026-11-24, **reconciliation**, explorer mwuv5cyh-3-c5m6) Task tables brought in line with the Log; the
  uncommitted harness work of T11-T30 committed in work units d7dfa7c, 2d72106, e25c8f2, afd2759, f2c738e, e74bb9e.
  **Open for T31**, in order: (1) L42 residuals not yet fixed -- V-02 docstrings/2F message still say "converged ~6 %
  limit"; S-4 asserts ElastoDyn before BeamDyn; AGENTS.md S-4 anchor numbers are es 0.25 / OML; S-7 `_band_ratio`
  docstring says NaN rings are never dropped; `mesh_identity` omits min_band_* / eta_bounds; `config.py:327` default
  0.25 (L48); (2) nearest-frequency matching still in `tests/test_iea15mw_sx_campbell_cross.py:56-77` (L39);
  (3) CalculiX N20 parity (S13 A); (4) SONATA 6x6 to split X from C, or record the gap (L34); (5) store groups 38 and
  40 plus S-7/S-2 re-measured by group, no `--write` over a moved residual (T17); (6) closure text and the documents
  quoting the biased EI (L39); (7) L5 handoff: rated torque/thrust/flap converged from N15 (L45), tip twist not; the
  twist definition (L43) is the user's decision.
- L51 (2026-11-24, user decisions, verbatim) Twist definition: "vamos a cerrar aqui todo lo que no tiene que ver con
  FSIluego vamos a eso en otra sesion" -- the twist definition (L43) moves to the FSI session; this session closes only
  the non-FSI work. S-7 red: "Primero paridad CalculiX N20" -- before deciding the S-7 contract, measure whether the
  same N20 mesh in CalculiX gives the same torsional response (shell model vs beam reference).
- L52 (2026-11-24, **CalculiX N20 parity of S-7**, `tools/l3v2_ccx_s7_parity.py`, SLURM 11758519 (16 tasks, 12 min 37 s,
  ccx_i8 S8R per-ply composite), `logs/l3v2/ccx_s7_parity_n20.{json}`, `logs/l3v2/ccx_s7_n20.out`) Same N20 mesh, same
  section, clamp and tip-torque force vector (43 nodes, 1000.000 N.m about the ring normal), same reading; 0 nodes
  without a ccx displacement. Band 0.20-0.85 (32 rings): shell/beam **1.17629**, ccx/beam **1.17434**, shell/ccx
  **1.00061**; band 0.30-0.90: 1.12077 / 1.12344 / 0.99759. **Our shell solver reproduces CalculiX within 0.25 %**; the
  S-7 red (shell 17.6 % softer than the BeamDyn K55) belongs to the shell model of this blade vs the beam reference
  section, not to the solver, the load or the reading (L47). Consistent with T1 (L6: GJ 8-13 % below K55). The S-7
  contract (bound/band, or a documented reference limitation) is the closure decision S-7 was waiting for.
- L53 (2026-11-24) T17 store re-measure of groups 38 and 40 delegated (worker mwuvgzt2-5-d5ek, timed out while waiting);
  its SLURM jobs 11758523 (t17_g38) and 11758524 (t17_g40) are running.
- L54 (2026-11-24) T17 jobs 11758523 / 11758524 (`logs/l3v2/t17_store.sbatch`, `regression --group G --json`, no scope)
  **timed out at 2 h with empty json and empty stderr**, although the S-1 file runs in 3 min (11758419) and the S-4
  set in 32 min (11758451); g40 also printed `git: command not found` (no `scripts/aeroenv.sh` around git). Nothing
  written to the store. Re-running group 38 with `--scope` on the login node (900 s timeout) to see whether the hang
  is the tool or the group's default scope.
- L55 (2026-11-24) Native review (RDD on): assess over 334b69b..HEAD = 28 paths / 2761 lines, review due (high, the
  BEM-FSI CLI process boundary). START with lenses risk + reliability stopped at preflight with
  `lens_context_budget_exceeded` (no authority created). The provider requires smaller candidates; a committed-only
  review covers base..HEAD, so the production units (e5a300e, c685f89, f75e6fb) cannot be reviewed alone without
  rewriting history. Independent gentle-ai-verify already covered e5a300e (L48). Human decision.
- L56 (2026-11-24, user, verbatim) "puedes reordenar la rama si quieres. Una cosa creo que en la ultima revision
  encontraste nuevos problemas de implementacion y los corregiste lo cual mejoro un poco mas la respuesta fisica. Aun
  asi creo que si encontraste estos problemas, ahora que estan corregidos deberias hacer una nueva revision profunda.
  Hay que dejar todo fisicamente conssitente y confiable para poder ir al FSI de lo contrario cuando combinemos dos
  modelos fisicos diferentes diferentes con posibles errores de interpolacion no vamos a saber donde estan los
  problemas". Branch reordered (only unpushed commits after origin 3f637b9): the production slice is now 334b69b,
  e5a300e, c685f89, f75e6fb (was c05f540); later hashes rewritten in this file. Phase 5 specs S20-S22 and tasks T32-T36.
- L57 (2026-11-24, **T17 group 38, scoped**, login node 5 min, `regression --group 38 --scope
  tests/validation/blade/v2/test_v2_iea15mw_s1_sectional.py`, N20, `logs/l3v2/t17_g38_login.out`) 5 rows CHANGED, source
  digest unchanged, **not written**: edgewise EI 8.5733 -> 7.7531 % (arm fix 334b69b), flapwise EI 4.8803 -> 5.0264 %,
  mass 3.428 -> 3.9696 %, GJ 12.5776 -> 9.4567 %, EA 7.0049 -> 7.0168 %. The 2 h timeout of L54 is the unscoped group
  (default scope = all the group's source files), not the tool. Every moved row needs its cause named before a write
  (mass +0.54 pp and GJ -3.12 pp are not explained by the arm fix, which touches EI only).

## Specs, phase 5 (L56)

- S20 (goal, from the request): before FSI, everything the structural side hands to the coupling must be physically
  consistent and trustworthy, so that a discrepancy in the coupled model can be located; "combinemos dos modelos
  fisicos diferentes ... con posibles errores de interpolacion".
- S21 (deep re-review): a new adversarial, read-only review of the state **after** today's fixes, by area, path:line
  evidence, every claim checked against code and numbers; a finding states its measured or bounded effect. Areas:
  (a) the structural validation harness and its references (S-1..S-7, V-02/03/05) as it stands now; (b) the production
  quantities the coupling exchanges -- section kinematics read from the shell (twist, displacement, deformed radius),
  loads written onto the shell (force projection, moments, root reaction), frames and signs; (c) the interpolation /
  mapping between BEM strips and shell rings in both directions (conservation of force and moment, consistency of
  the station sets, ring/strip mismatch, tip and root ends); (d) the store rows and documents that quote numbers.
- S22 (close): every new finding is fixed or recorded with its effect before L5; moved store rows are written only
  with a named cause; the native review covers the production slice (334b69b..f75e6fb) as its own candidate.

- S23 (user decision L70, superseding L64): the production BEM -> shell load stays as it is (Bredt wall flow for the
  span moment, equal-weight residual); the all-skin realisation gap (~1.4 % rated torque at N30, L69) is carried into L5
  as a load-introduction model-uncertainty band.
- S24 (user decision L64): the rigid and deformed BEM paths use one Rtip, max(station r); L4 rows that move are
  re-measured with the cause named.
- S25 (T36, from T35-F2/F6): an empty strip, a strip whose wall-flow realisation falls back to the minimum-norm
  `_distribute`, a skipped unrealisable ring, and a strip whose twist ring gives None are counted and reported (log
  line per projection/twist read with the counts, plus a queryable counter on the projector / participant), never
  silent; the numbers produced do not change.

## Tasks, phase 5

| id | S | route | status | commit |
|---|---|---|---|---|
| T32 | S22 | native review of the production slice in worktree `.worktrees/review-prod` (f75e6fb) | done (L58) | review-83050aa0bb0268e1 |
| T33 | S21 a, d | explore: harness + references + store/doc numbers after the fixes | done (L59) | |
| T34 | S21 b | explore: production section kinematics and loads, frames, signs | done (L59) | |
| T35 | S21 c | explore: BEM strip <-> shell ring mapping, conservation, ends | done (L59) | |
| T36 | S22 | inline: fix or record each finding; T17 store writes with named causes; L5 handoff | done (L84-L89) | this commit |
| T37 | S21 b, c | writer: measure BEM -> shell conservation on the production N20 mesh (force, shaft torque, thrust, root flap moment, per strip; T34-F1/F2/F5, T35-F2) | done (L61) | ecea972 |
| T38 | S21 c | writer: rated one-way N15/N20/N30 with skin-area load weighting vs production (T35-F1, F3) | done (L62); production load choice awaiting user | fde5847 |
| T39 | S21 a | SLURM: S-1 at HEAD on N15/N30 (T33-2), jobs 11758717/18 | done (L63) | |
| T40 | S23 | closed without code change: production load kept, all-skin gap carried as an L5 band (L70) | done (L69-L70) | 2b0b8e0 |
| T42 | S25 | worker: counters + log for the silent strip paths; tests | done (L71) | f1497fe |
| T43 | S22 | SLURM: store group 39 (S-2) on N20 (T33-1 rule 9): 11759047 timed out (L73), 11759268 stale tip pattern (L74), 11759277 measured (L75), 11759290 written (L76) | done | 4af9e08, 9c457f1 |
| T41 | S24 | inline: one Rtip = max(station r) on the rigid and deformed BEM paths; L4 re-measure with named cause | done (L66-L68) | 417b0f3 |
| T44 | S2 (plan), S7 | worker: EI_flap torque/power/thrust sensitivity on N20 (the LC4 tip red, L75) | done (L77) | f38b1d6 |
- L58 (2026-11-24, **T32 native review of the production slice: approved**, lineage review-83050aa0bb0268e1, worktree
  `.worktrees/review-prod` at f75e6fb, base 3f637b9, lenses risk + reliability, 10 files / +299 -38; authority burned by
  the acknowledgement) Three non-blocking findings, handled: R3-001 a blank `element_size:` / `chord_divisions:` (None)
  passed the refusal and was forwarded as None -- fixed (None counts as absent), RED 4 failed -> GREEN; R3-002
  `eta_bounds` is now forwarded where the entry points used to drop it -- no tracked YAML sets it (git grep), so no
  case changes, pinned by a test; R3-003 the log test used a stand-in mesh -- `MeshModel.node_count` / `elements_count`
  are properties (`core/mesh/model.py:879,884`), pinned. 15 passed (from_config + runner entry tests).
- L59 (2026-11-24, **phase-5 deep re-review results**, explorers mwv2euyz-6 (T33), mwv2ev7g-7 (T34), mwv2ev85-8 (T35),
  read-only, no shell -- every effect below is quoted or bounded, not measured, unless marked)
  * **T35-F1 (highest for FSI): strip loads reach the shell by a minimum-norm, equal-weight-per-node distribution over
    every node of the ~2.3 m band, webs included** (`force_projection.py:837-922, 990-1058`): not pressure-equivalent,
    and the pattern follows mesh density, which changes with N. Measured earlier (gmsh-chord-scaled-mesh.md L31-L32,
    N20): skin-area-weighted load with the same resultants gives twist 3.26 vs 5.63 deg and distortion 141 vs 261 mm at
    r 106.6 m; never adopted. Candidate cause of the non-converging tip twist (L45) and of the twist-definition spread
    (L43), since in-plane distortion is what the definitions disagree on.
  * **T34-F1: shaft torque / root moment conservation BEM -> nodes not demonstrated at HEAD**; `verify()` checks force
    only; an old un-attributed -3.4 % power residual (`test_force_projection_load_frame.py`) was never re-measured on
    the production mesh. T34-F5: the BEM integral thrust/torque are azimuth-averaged, the applied loads are at the
    current azimuth (tilt -6 gives a 1P term); compare against sum Np dr of the same result.
  * T34-F2: precone -4 deg in the BEM, none in the shell, no cos(precone) in the projector (<= 0.24 %, CCBlade not
    checked). T34-F3: deformed out-of-plane position never fed to the BEM precurve (tip ~1.3 m, ~1 % of r).
    **T34-F4: Rtip differs between the zero-displacement path (rotor_radius 120.675) and the deformed path (gap 0 to
    the 120.97 tip station)**: one-way vs rigid comparisons carry a tip-loss difference.
  * T35-F3: the tip strip reads a merged ~1900-node group over z 115.9-117.0 at N20 (not a section). T35-F2/F6: an
    empty strip, a None twist, a no-ring fallback are silent (no counter); conservation tests run only on es 0.25 and
    the moment test at 1 %. T35-F4: displacement and load transfers are not adjoint (no W = 1/2 sum f.u interface check).
  * T33-1: the group-38 moves of L57 are mostly the **mesh change es 0.25 -> N20** (stored rows were es 0.25 at
    88f985a, no mesh identity) plus the box GJ fit (L31, -2.56 pp); the arm fix explains only part of the EI moves.
    Group 39 (S-2) is still es 0.25: rule-9 mismatch across store groups. T33-2: EI_flap 5.0264 % flips pass -> fail
    inside the mesh scatter; no post-fix EI N-sequence. T33-3: S-1 box GJ (deficit ~10 %) and S-7 skin (~15 %) are the
    same stiffness read by two estimators, production a third: report a range, not two confirmations. T33-4: S-7 per-ring
    mean is sampling-dependent; a global scalar at 0.85 would be rule-3 conform. T33-5/6: S-1 global vs principal axes
    (~0.2-0.3 pp), arc vs z (<= 0.25 %), harness fragilities with no number affected.
  * Found correct: frames R/R^T Python <-> Rust, twist units and sense, hub datum 3.97 on both sides, per-strip force
    and moment realisation exact by construction, one-way vs two-way identical except T34-F4, S-2 loads/BCs, V-03/V-05.
- L60 (2026-11-24) **T34-F4 confirmed**: `load_blade_aero(IEA-15 v2)` gives rotor_radius 120.67532 (rotor diameter / 2,
  the coned-and-prebent projection) while the last station is r 120.97 (hub 3.97 + 117): the zero-displacement / rigid
  BEM path runs with stations 0.29 m beyond Rtip; the deformed path uses Rtip >= max(r). L4 closed on the rigid path.
- L61 (2026-11-24, **T37 result**, `logs/l3v2/t37_conservation_n20.json`, N20 38485 nodes, rated 10.59 m/s 7.56 rpm
  pitch 0, azimuth 0, no solve) The BEM -> node transfer conserves every resultant: force -2e-13 %, shaft torque vs
  sum Tp r dr -3.5e-4 % (vs the strip AC arm 1e-12 %), root flap moment vs sum Np (r - rhub) dr -7.8e-4 %. **T34-F1
  closed**: the old -3.4 % power residual does not exist at HEAD. T35-F2 did not occur at N20 (0 empty strips, 0
  distribute fallback, 0 None twist rings); the silent paths still have no counter. The nodal load vs the BEM *integral*
  differs by thrust +1.16 %, torque +0.92 %, flap moment +1.47 %: that is T34-F5 (applied load at the current azimuth,
  integral azimuth-averaged), so a one-way/two-way comparison must use sum Np dr of the same azimuth, never the
  integral. T34-F2: precone is 0 in this geometry, the projector exercised no cone (no-cone thrust path 843422 vs
  841839 N, 0.19 %, inside the L59 bound).
- L62 (2026-11-24, **T38 result**, `tools/l3v2_t38_skin_area.py`, `logs/l3v2/rated/{prodrecheck,skinarea}_n{15,20,30}.json`;
  production recheck reproduces base_n*.json to every printed digit) Skin-area weighting keeps every strip resultant
  and unloads the webs. Deformed BEM, rigid 20.695 MN m / 2.5255 MN:

  | N | torque prod / skin (MN m) | thrust prod / skin (MN) | twist 0.85 prod / skin (deg) | 0.95 | tip | distortion max to 0.95 (mm) |
  |---|---|---|---|---|---|---|
  | 15 | 19.386 / 19.756 | 2.2155 / 2.2822 | 3.09 / 1.99 | 4.28 / 3.38 | 3.36 / 3.58 | 151 / 120 |
  | 20 | 19.323 / 19.695 | 2.2073 / 2.2702 | 3.07 / 2.16 | 4.42 / 3.48 | 3.27 / 3.65 | 154 / 114 |
  | 30 | 19.370 / 19.638 | 2.2135 / 2.2574 | 3.00 / 2.42 | 4.35 / 3.70 | 2.25 / 2.25 | 158 / 110 |

  * **The load distribution is a ~2 % rated-load decision**: skin vs production at N20 torque +1.92 %, thrust +2.85 %;
    twist at r/R 0.85 -0.9 deg (-30 %), section distortion -26 %. Flap tip moves <= 0.04 %, edge tip <= 0.6 %.
  * **It does not explain the non-converging tip twist (L45)**: tip twist falls to 2.25 deg at N30 under both loads,
    so the tip value is a tip-group artefact (T35-F3, merged ~1900-node group at z 115.9-117.0), not a load effect.
  * Convergence in N: production torque spread 0.33 % (N15-N30, non-monotone), twist 0.85 within 0.09 deg; skin-area
    torque drifts monotonically -0.60 %, twist 0.85 +0.42 deg (+21 %) from N15 to N30, i.e. not converged at N30
    for that quantity. Skin-area is the physically closer reading (aero pressure acts on the skin, webs carry none),
    but neither is the chordwise Cp distribution; which load becomes production is a user decision (rule 1: no
    independent reference arbitrates it at L3).
- L63 (2026-11-24, **T39 result**, SLURM 11758717 N15 4:55 / 11758718 N30 18:29, both COMPLETED 0:0,
  `logs/l3v2/t36_S1_n{15,30}.out`) S-1 mean |rel err| 0.2-0.85 vs the BeamDyn deck, N15 / N20 (L34) / N30:
  EI_flap 4.95 / 5.03 / 5.37 % (pass / fail / fail), EI_edge 7.43 / 7.75 / 7.93 %, GJ box 9.53 / 9.46 / 9.19 %,
  EA 6.98 / 7.02 / 7.00 %, mass 3.68 / - / 3.41 % (pass). EI_flap drifts monotonically **away** from the deck with
  refinement (the shell is stiffer in flap than the deck, L34 ratio 1.045), so its 5 % verdict is not a scatter flip
  (T33-2) but a converged ~5.4 % flap excess; EI_edge drifts the same way, GJ and EA are converged. Rule 9: the
  S-1 rows must be quoted at one N with this sequence as their convergence evidence.
- L64 (2026-11-24, **user decisions on L62 and L60**, answers to the two questions, verbatim choices) "Área de piel
  (recomendado)" for the production BEM -> shell load; "Unificar a max(r) (recomendado)" for Rtip (T34-F4). Opens
  S23/T40 and S24/T41.
- L65 (2026-11-24, **correction to L59 T35-F1 and to the L64 question**) Production does not spread the whole strip
  load uniformly: `realise_section_load` (`force_projection.py:1061`) carries each ring's span moment as the Bredt
  multi-cell wall flow (webs included, `element_properties` given by the CLI, `fsi_participant.py:486-498`), and only
  the residual force and transverse moment go through the equal-weight `_distribute`. T38 `skin-area` replaced both
  (wall flow discarded, all six resultants skin-weighted), so L62's +1.9 % torque mixes two effects. The question put
  to the user described only the second. T40 is held until the split is measured: `--load skin-residual` (wall flow
  kept, residual skin-weighted), SLURM 11759030/31/32 N15/N20/N30, `logs/l3v2/rated/skinresid_n*.json`.
- L66 (2026-11-24, **T41**) RED `tests/validation/bem/test_bem_tip_radius.py`: rigid `Rtip` 120.67532 vs last station
  120.97, zero-displacement rebuild 120.97 vs rigid 120.675 (2 failed, 1 passed). Fix: `BladeAero.tip_radius =
  max(rotor_radius, max r)` (`models/blade/aerodynamics.py`), used by `BEMSolver` (`engine.py` Rtip) and as the
  reference of `_rebuild_bem_solver`; `rotor_radius` unchanged, so rotor area / Cp normalisation do not move. GREEN:
  3 new + test_bem_engine + test_bem_participant_rotor_frame, 70 passed. L4 rows re-measure: background check.
- L67 (2026-11-24, **T41 independent verify**, gentle-ai-verify mwvfoulp-2-c727, Risk item 3) S24 PASS: only a
  `BladeAero` with `rotor_radius < max r` moves (the windIO v2 loader path: rigid BEM in fsi_participant, standalone,
  validation.py:897); Cp/Cq/TSR normalisation read `rotor_radius` and do not move; the L4 OpenFAST parity blade
  (`tests/support/openfast_bem.py:344`) has `rotor_radius == max r`, so those rows cannot move. Coverage gap closed
  with a non-zero tip-displacement test (4 passed); stale `Rtip` labels in `tools/l4_t5_options.py`,
  `tools/l4_t3_pitchshift.py`, `tools/l3v2_t37_conservation.py` fixed. Rows that can move: V-01 and every rigid-path
  number built from the v2 yaml (L4 measurement pending, background job).
- L68 (2026-11-24, **T41 L4 re-measure**) `check.sh full --only` V-01 + BEM parity/polars/torque-sense/prebend/
  load-frame: 69 passed, 1 xfailed (`logs/check/full-only-20261124T221644.log`); 12 parity ids flagged `now-runs` (stale
  known-red entries, re-derived with `--record`). Store group 59 (`regression --write`, cause T41 Rtip 120.675 ->
  120.97, `logs/l3v2/t41_g59_regression.out`): rated thrust 2.1036 -> 1.9032 %, rated torque 2.8754 -> 2.6269 % (both
  closer to the reference), Cp/Ct curve rows move <= 4e-4 pp; `check` 351 rows, 0 errors.
- L69 (2026-11-24, **T38 split result**, `--load skin-residual`, SLURM 11759030 N15, login N20, 11759037 N30 (11759032
  OOM at 8 GB on dev, rerun with --ntasks=8), `logs/l3v2/rated/skinresid_n{15,20,30}.json`; the tool's "rigid" torque is
  20.6951 MN m before and after T41 at 4 decimals (presumably the zero-displacement deformed path, which already used
  Rtip 120.97; not confirmed in the code), so all three variants share one Rtip). Deformed torque (MN m) / twist r/R 0.85 (deg) /
  distortion max to 0.95 (mm):

  | N | production (Bredt + equal residual) | Bredt + skin residual | all skin (no Bredt) |
  |---|---|---|---|
  | 15 | 19.386 / 3.09 / 151 | 19.556 (+0.88 %) / 2.64 / 183 | 19.756 (+1.91 %) / 1.99 / 120 |
  | 20 | 19.323 / 3.07 / 154 | 19.415 (+0.47 %) / 2.87 / 181 | 19.695 (+1.92 %) / 2.16 / 114 |
  | 30 | 19.370 / 3.00 / 158 | 19.339 (-0.16 %) / 3.07 / 175 | 19.638 (+1.39 %) / 2.42 / 110 |

  * The residual weighting is a coarse-mesh effect: Bredt + skin residual converges onto production (+0.88, +0.47,
    -0.16 %; twist 0.85 within 0.07 deg at N30). T35-F1 as stated (equal weight over webs) has no effect at N30.
  * The whole ~1.4-1.9 % of "all skin" comes from replacing the Bredt wall flow of the span moment by a skin-weighted
    minimum-norm couple; and "all skin" is not converged in N (torque -0.6 %, twist 0.85 +0.43 deg N15->N30), so by
    rule 9 it cannot be quoted at N30. Production is converged (torque 0.33 %, twist 0.85 0.09 deg).
  * Neither realisation is pressure-equivalent (aero pressure acts normal to the skin; Bredt is a tangential wall
    traction, the minimum-norm couple circle-tangential): the gap is a load-introduction (Saint-Venant) sensitivity of
    the section reading, ~1.4 % rated torque at N30, not a defect of one of them. L64's "area de piel" was answered on
    L62's incomplete description (L65); recommendation revised: keep production, carry the gap as a model-uncertainty
    band into L5. T40 held for the user.
- L70 (2026-11-24, **user decision on L69**, verbatim choice) "Mantener producción + banda en L5 (recomendado)".
  Supersedes L64's first answer; S23 rewritten; T40 closed without code change. L5 carries: rated torque production
  vs all-skin +1.39 % (N30), thrust +1.99 %, twist r/R 0.85 3.00 vs 2.42 deg, as the load-introduction band.
- L71 (2026-11-24, **T42**, worker mwvgzvvz-4-pihs + verify mwvhn812-5-e7zr, Risk item 3) S25 PASS.
  `ProjectionDiagnostics` (empty_strips, distribute_fallbacks, skipped_rings) on `ForceProjector.last_projection_diagnostics`,
  `TwistDiagnostics` (twist_none, empty_strips) on `BEMFSIParticipant.last_twist_diagnostics`; `realise_section_load`
  takes an optional `diagnostics=None`. Forces bit-identical with and without the collector (tested over the five
  branches); RED 9/12 -> GREEN. Verify advisory adopted: the counts are fixed by the strip structure and repeat every
  sub-iteration (production N20 has 6/492 unrealisable ring sections, so `skipped_rings` > 0 there), so the line is a
  WARNING when the counts first appear or change and DEBUG while unchanged (RED 2 -> GREEN, 82 passed with
  test_force_projection + rotor_frame). Not counted (init-only, outside S25): a None chord axis
  (`force_projection.py:652`). test_wall_flow_activation.py: the same 3 known-red ids (known-red-full.txt:30-32) fail
  at pristine HEAD and with the change.
- L72 (2026-11-24, **handoff, session closed by the user**: "si solo falta eso creo que seguiremos mañana porque eso
  puede demorar bastante") Open: **T43** SLURM 11759047 (store group 39, S-2 v2 on N20, `regression --json`, no write;
  `logs/l3v2/t17_g39.{out,json,err}`; queued on sequana_cpu_bigmem behind the user's ALM/ASM jobs). Then **T36**:
  (1) read T43; group 39 has never been measured on v2 (`measured = not_measured`), write it only with the cause
  named (first v2 N20 measurement); (2) record as L5 limitations with their bounds: T34-F3 deformed precurve not fed to
  the BEM (~1 % r), T35-F3 merged tip group (do not quote tip twist; use r/R <= 0.95), T35-F4 load/displacement
  transfers not adjoint (no W interface check), T33-3 GJ range (box 9.2-9.5 %, S-7 skin ~15 %), T33-4 S-7 per-ring
  sampling, the L70 load-introduction band (torque +1.39 %, thrust +1.99 %, twist 0.85 3.00 vs 2.42 deg), the T34-F5
  rule (compare sum Np dr at the same azimuth); (3) T31 close (`tools/validation_matrix.py check`), L5 handoff.
  Resume: this file from "## Specs, phase 5" + `squeue -u $USER` / `sacct -j 11759047`.
- L73 (2026-11-25, user: "continuamos cerrando todo la validacion para llegar a L5") **T43 timed out again** (SLURM
  11759047, 1:30:01 TIMEOUT, empty json/err). Root cause of this and of L54: groups 38-44, 59, 72 declare no
  `source_files`, so `regression` without `--scope` built an empty scope and `capture_prints` called pytest with no
  path, which collects the whole suite from the repository root. L57 already showed `--scope` works; the tool now
  refuses an empty scope like `extract` does (`group G declares no source file; pass --scope`), RED (ran pytest with
  scope '') -> GREEN in `tools/tests/test_validation_matrix.py`. `logs/l3v2/t17_store.sbatch` takes `SCOPE` and `REV`
  (compute nodes have no git: the `git: command not found` of 11758524/11759047). Rerun 11759268, sequana_cpu_dev,
  scope `tests/validation/blade/v2/test_v2_iea15mw_s2_static_prescribed.py`, N20.
- L74 (2026-11-25) 11759268 COMPLETED in 8:49 (`logs/l3v2/t17_g39_stalepattern.json`): the three interior-station rows
  `changed` (LC1 4.6547 -> 4.5669 %, LC2 +0.1292 pp, LC4 -0.0705 pp) and both asserted tip rows `unmapped` (0 printed
  residuals). Cause: d7dfa7c (T12, S10) rewrote the tip print as "shell tip-ring mean (arc-weighted) X ... ; single
  argmax-z node ...", and the group 39 pattern still expected one token after `shell` and a line ending in `)`; the
  pattern tests passed because they fed the pre-T12 line. Tests now feed the current f-string (RED 2 -> GREEN), the
  pattern bounds the first clause with `[^;]` so the node diagnostics are never read as a residual. Also red in
  `tools/tests/test_validation_matrix.py` (full file 184 passed / 2 failed, 9 min): the T41 and T42 test files were
  under `tests/validation/` with no group -> declared `out_of_scope` with their reason (GREEN); the other red,
  `test_every_group_re_derives_to_the_rows_on_disk` (15 stale groups 15-36), is the store debt recorded under "Out of
  today" (L-S86), not touched by this change. `check` 351 rows, 0 errors. Commit 4af9e08. Native review of the
  candidate: START blocked at `candidate-view` (`checkout-index` 10 s timeout on Lustre), no lineage created, no retry.
- L75 (2026-11-25, **T43 group 39 measured on N20**, SLURM 11759277 9:55, `logs/l3v2/t17_g39.json`, current pattern)
  first v2 N20 measurement of the S-2 rows, mesh + S10 metric + S10 load distribution changed together vs the stored
  v1 es 0.25 node values (not separable from this run): LC1 tip 4.8398 -> 4.7539 %, **LC4 tip 4.8106 -> 5.2287 %
  (pass -> FAIL, bound 5 %)**, LC2 tip 3.4193 % and LC3 edge tip 11.9294 % informational, stations LC1 4.5669 /
  LC2 1.8083 / LC4 4.5904 %. Cause of LC4 already measured (L34 corrected decomposition): (1 + X+C)(1 + B) - 1 with
  X+C -3.59 % (sections: the shell is stiffer in flap than the deck, the converged EI_flap excess of S-1, 4.95 /
  5.03 / 5.37 % at N15/N20/N30, L63) and B -1.70 % (beam reduction, inside the +-2.5 % station band). It is the
  static face of the S-1 EI_flap red, not a new mechanism. Missing for its declaration (plan S2): an EI_flap
  sensitivity on rated torque/power/thrust (T2 measured GJ, EI_edge, EA only) -> T44. The LC4 v2 test is in no
  known-red registry (the registry still names the deleted v1 file).

### T44 -- EI_flap sensitivity on N20 (plan S2, the LC4 tip red of L75)

Same recipe as T2/L22 (`tools/l3_w6_scale.py` + `tools/l3_w6_run.py`: rated one-way 10.59 m/s, 7.56 rpm, pitch 0,
gmsh chord-scaled N20 AR 1, production load and twist), one new variant V4: the shell's flap stiffness scaled to the
deck's EI_flap over the span (the same per-eta scaling V2 applies to EI_edge, on the min principal EI), every other
stiffness unchanged (print the per-eta EI_edge/GJ/EA ratios of V4 vs base to show it). Output: torque, power, thrust,
tip flap/edge, twist r/R 0.85 deltas of V4 vs base, with base reproducing the L8/L10 base to its printed digits.
Acceptance (closure rule): declarable with D1 when the torque/power sensitivity is below 1 %; above 1 % it goes to the
user. No band, no test, no store row is changed by T44.
- L76 (2026-11-25) Group 39 written: SLURM 11759290 (8:19, `regression --group 39 --scope <S-2 v2 file> --write`,
  N20, `logs/l3v2/t17_g39_write.json`), 5 measurements + source digest, cause recorded in L75 (first v2 N20
  measurement; mesh, tip metric and load distribution changed together). LC4 tip 5.2287 % is stored as measured,
  i.e. a red, undeclared until T44. `check` 351 rows, 0 errors. Known-red re-derivation for the v2 S-2 file:
  SLURM 11759298 (`logs/l3v2/t17_knownred.sbatch`, `check.sh full --only <file> --record`).
- L77 (2026-11-25) (1) **Native review of 4af9e08 + 9c457f1, approved** (user: "reintentala"): lineage
  review-a0b3ed60727778ef, worktree `.worktrees/review-prod` detached at 9c457f1, committed-only base 11b3ece, lens
  reliability, authority burned by the acknowledgement. (2) **T44 result** (worker mww5arzz-2-c35z, commit f38b1d6,
  SLURM 11759292 base 3:28 / 11759293 V4 3:03, N20 AR 1, rev 9c457f1, `logs/l3v2/t44_*.json`): base reproduces
  `logs/chord_scaled/w6v2/base.json` to every stored digit. V4 = shell EI_flap scaled to the deck min(K44, K55) over
  r/R 0.20-0.95 (spar-cap E1 in a flap-lever zone, thin-wall calibration): rated torque / power **-0.319 %**, thrust
  -0.291 %, tip flap +5.26 %, tip edge +3.34 %, twist r/R 0.85 -0.0016 deg; the effect rides the deformed-radius
  channel (-0.356 %), twist channel +0.008 %. Caveat: the cap ply carries EA and EI_edge too, so V4 also moves EA
  (0.92-0.98) and EI_edge (-1..-2 %); GJ exactly 1.000; the FE EI_flap ratio is not measured (thin-wall only).
  Reading: the EI_flap excess and its LC4 tip face (5.23 %) cost < 1 % torque/power -> declarable with D1 under the
  closure rule. (3) Known-red: SLURM 11759298 (`check.sh full --only <S-2 v2 file> --record`, 1 failed 7 passed,
  `logs/check/full-only-20261125T102251.log`) recorded `test_dominant_component_matches_beam[LC4_distributed]` (v2) in
  `scripts/known-red-full.txt`, 32 entries outside the scope kept.
- L78 (2026-11-25, user, closure question answered "No cerrar todavía", then verbatim) "me gustaria otro ciclo de
  revision profunda para descartar bugs de implementacion nuevamente, o errores no fisicos de modelo". Opens phase 6
  (S26-S27, T45-T48). T31 stays open.

## Specs, phase 6 (L78)

- S26 (scope, from the request): a new adversarial read-only cycle whose only goal is to rule out (a) implementation
  bugs and (b) non-physical modelling errors -- an input, frame, unit, convention or discretisation choice that makes
  the shell differ from the blade it claims to model -- behind every residual of the L3 v2 table (L77 and the closure
  question: GJ 9.5 %, EI_edge 7.75 %, EA 7.0 %, EI_flap 5.0-5.4 %, mass 3.4-3.7 %, S-2 LC4 tip 5.23 %, LC3 edge tip
  11.9 %, S-4 rated 1E -5.6 %). A residual is a deck-model difference only after this cycle finds no such cause.
  It does not repeat phases 4-5 (L37-L42, L59): those findings are inputs, and each explorer states which earlier
  claim it re-checks and which premise nobody verified before.
- S27 (evidence rule, as S19): path:line for every claim; each finding carries its measured or bounded effect on one
  table residual, or says which measurement would bound it; nothing is closed on a reading alone. The sign pattern of
  the residuals is itself evidence: mass +, EA +, EI_flap + while EI_edge -, GJ - (one input error that would produce
  this pattern must be looked for explicitly).

## Tasks, phase 6

| id | S | route | status | commit |
|---|---|---|---|---|
| T45 | S26 b, S27 | explore: windIO v2 -> shell model inputs (layup, ply thickness/angle, material frame, reference surface, webs, TE/LE, density) | done (L79, read-only) | - |
| T46 | S26 a b, S27 | explore: element and assembly on the N20 blade mesh (MITC4/D on warped/twisted/razor-TE elements, ABD, drilling, root BC; the KO2017 twisted-beam red) | done (L79, read-only) | - |
| T47 | S26 a, S27 | explore: references and comparison harness (BeamDyn deck K/M frames and labels, eta/arc grids, S-1 extractor, S-2/S-4 load and mode matching, w6 V1-V4 and BD substitution tools, store patterns of every v2 group) | done (L79, read-only) | - |
| T48a | S28 | writer: S-1 deck reference of the same load case (GJ compliance, EI frame) + re-measure N15/N20/N30 | done (L81) | d8a6fc1 |
| T48b | S29 | writer: no-FE layup measurements (cap width, section integrals vs deck/ED, gelcoat, offset Steiner) | done (L80) | 3d6c785 |
| T48c | S30 | writer: composite closed-section verification with a known ABD (multi-ply, sandwich, thickness step) | done (L82) | c26ce97 |
| T49a | S31 | worker: new store group for the T48c closed-section test (analytic reference), rows by `extract` | done (L85) | 1401cef |
| T49 | S26 | inline: record T48a-c, store with named causes, re-ask the closure | done (L87) | this commit |
- L79 (2026-11-25, **phase 6 audit results**, explorers mww6m6nl-3 (T45), mww6uai0-4 (T46), mww70afn-5 (T47),
  read-only, nothing executed: every effect below is an estimate until T48 measures it)
  * **No single input error produces the whole sign pattern** (T45). Mass/EA/EI_flap + would follow from caps too
    wide; EI_edge/GJ - look like a separate TE/LE and missing-physics effect.
  * **T47-1 (harness defect): S-1 compares the shell GJ (pure end torque, all other resultants zero) with raw deck
    K66** (`tools/beam_reference.py:123`, `test_v2_iea15mw_s1_sectional.py:70`), not with the stiffness of the same
    load case; `tools/l3v2_beamdyn.py:decompose` already has the shear-free `gj_sc`. Estimated GJ -9.5 -> ~-8 %
    (0.6 % inboard, 4.9 % at eta 0.8). The same raw K66 feeds the w6 V1 target (sensitivity slightly overstated).
  * **T47-2 (harness defect): the EI read uses global X as the edge axis** (`src/aeroelast/postprocess/sectional.py`
    `_ei_tangent_frame`), while the deck frame follows the twist (8.5 deg at z 24 -> -2 deg at z 95); estimated
    EI_edge ~0.5 pp low, EI_flap ~0.2 pp high over the band, 1-2.5 pp inboard. Same sign as the residuals, small.
  * T47-3: ElastoDyn as a third reference: ED mass +3.7..4.7 % and ED flap +2.5..14 % above the deck at the same
    stations, i.e. the shell's mass and flap excess are the size of the ED-deck gap; ED edge is above the shell by
    8-11 %, so EI_edge -7.75 % is real against both. T47-4: w6 V2 target is raw K44 (V2 overstated, still << 1 %).
    T47-5: "S-4 rated 1E -5.6 %" (AGENTS, vs ElastoDyn) has no store row; vs BeamDyn p20 the shell is -1.4 / -1.5 %
    (parked/rated). T47-6: S-2 load-arc and metric differences <= 0.15 % on LC4. T47-7: store patterns of 38, 40
    match by hand; 41, 42, 44, 59, 71 unconfirmed; 72 has no pattern.
  * T45-1 (unverified premise): nd_arc -> metre map on our own loft vs the yaml physical widths (cap 0.9 m, LE 0.8,
    TE 0.75); x % perimeter error scales mass/EA/EI_flap by ~x %. T45-2: no layup-integral baseline (sum rho t ds,
    E1 t ds, E1 t y^2 ds) against the deck: this separates X from C without SONATA. T45-5: gelcoat 1 mm over the
    perimeter ~2.8 % mass, unknown whether the deck includes it. T45-4: webs end at the cap mid-surface, ~+0.3-0.5 %
    mass double count. T45-3 / T46-1: node-averaged inset at thickness steps, laminates centred on their own nodes,
    no offset constitutive (`laminate.rs:272` never called): Steiner term lost on the transition ring, < ~1 % EI.
  * T46: element and assembly found correct (Qbar, ABD limits, W blocks, mass, drilling, root clamp set); premise
    never verified: a multi-ply laminate with a known ABD on a closed section, and a thickness step with the inset.
    S-4 1E vs ED is reproduced by sqrt(EI/m) of the S-1 residuals. KO2017 twisted beam: passes on main (0.01-0.25 %),
    so the AGENTS "Suite state" note is stale (not edited mid-session).

## Specs, phase 6b (T48, from L79)

- S28 (one load case on both sides): every S-1 deck reference is the stiffness of the load case the shell
  extraction applies, from the deck's full 6x6 at the station: GJ = 1/(K^-1)_66 when the shell applies a pure torque
  with every other resultant zero; EI_flap/EI_edge read in the **same frame** on both sides (the deck's twisted
  principal frame, or the shell's frame applied to the deck -- one of them, stated); EA likewise if the shell
  extraction is a pure axial force. Raw K66/K44/K55 stay printed beside the asserted value. The band (5 %) does not
  move; the numbers are re-measured on N15/N20/N30 (SLURM) and reported as measured (red stays red). Existing
  consumers of `tools/beam_reference.py` keep their behaviour (new function or optional argument, never a changed
  default); a production default in `src/aeroelast/postprocess/sectional.py` does not change.
- S29 (no-FE layup evidence, read-only tool): per eta 0.2-0.95 from the windIO v2 topology the mesher uses: (a) the
  metre width of the spar caps, LE and TE reinforcement on our loft vs the yaml `width:` values; (b) sum rho t ds,
  sum E1 t ds and the E1-weighted principal EI about the E1-centroid (thin-wall, from skin and web cells), with and
  without the gelcoat layer, vs deck M11 / K33 / elastic-centre principal EI, vs the shell S-1 values (L63, N20) and
  vs ElastoDyn; (c) the web-cap overlap mass; (d) the Steiner term sum A_k e_k^2 lost at thickness steps from the
  cached N20 arrays, as a fraction of section EI. Output a table, nothing asserted.
- S30 (closed-section composite verification): a new reference test, closed-form thin-wall beam theory as the
  independent reference: a circular (or rectangular) prismatic tube with (i) a multi-ply unsymmetric-in-angle
  laminate with known ABD, (ii) a sandwich with a soft core, (iii) two laminates of different thickness around the
  circumference built with the same node inset as `tests/support/v2_blade.py`; extract EA, EI, GJ with the S-1
  extractor; tolerance written down with its justification (thin-wall error bound h/R) before running; mesh
  convergence shown (rule 9).
- L80 (2026-11-25, **T48b result**, worker mww7imoj-7, `tools/l3v2_t48b_layup.py`, 21 s, `logs/l3v2/t48b_layup.json`;
  layers at their true depth below the OML, webs trimmed to the cap inner face; shell values from
  `logs/l3v2/sections/shell_s1_raw.json` (N20); signed band means over eta 0.2-0.85, vs the deck)

  | | shell N20 | layup (gelcoat) | layup (no gelcoat) | ElastoDyn | shell / layup |
  |---|---|---|---|---|---|
  | mass | +3.23 % | +1.35 % | -2.28 % | +3.94 % | +1.90 % |
  | EA | +6.52 % | +6.14 % | +5.94 % | - | +0.36 % |
  | EI_flap | +5.33 % | +4.18 % | +4.06 % | +8.71 % | +1.12 % |
  | EI_edge | -4.66 % | -2.78 % | -3.51 % | +2.17 % | -1.82 % |

  * **The yaml layup itself differs from the deck by most of each residual**, with no FE: EA +6.1 of +6.5 pp, EI_flap
    +4.2 of +5.3 pp, EI_edge -2.8 of -4.7 pp. So the bulk is C (yaml vs deck), not our model; what the shell adds over
    its own layup (FE + mesh + modelling) is EA +0.4, EI_flap +1.1, EI_edge -1.8, mass +1.9 pp.
  * T45-1 ruled out: loft widths vs yaml caps 1.003, LE 1.004 (TE 1.036, peak 1.077 at eta 0.3).
  * Of the shell-over-layup gap: web-cap overlap +0.39 % mass (of 1.9 pp); the mesh plane off the true laminate plane
    +0.65 % EI_flap (of 1.1 pp), +0.04 % edge; the Steiner term proper is negligible (0.007 %).
  * Gelcoat is 3.6 pp of mass; the deck matches neither variant, so it does not settle whether the deck includes it.
  * Side finding: `tools/yaml_ei_independent.py` places the caps on the OML (EI_flap 6.35e9 vs 5.24e9 at eta 0.5,
    ~+17 %); its "4 %" docstring covers only the thin skin. Not used by any asserted row (to confirm in T49).
- L81 (2026-11-25, **T48a result**, worker mww7imgq-6, commit d8a6fc1, SLURM 11759352 N15 2:47 / 11759354 N20 4:23 /
  11759353 N30 13:48, `logs/l3v2/t48a_S1_n{15,20,30}.out`) S-1 deck references now of the shell's load case:
  GJ = 1/(K^-1)[5,5] (pure torque, was raw K66), EI_edge/EI_flap = 1/(K^-1)[3,3]/[4,4] (moment about one axis, axial
  force zero, K45 kept; was the elastic-centre principal eigenvalue), EA stays raw K33 (the shell EA is a uniform
  axial strain with zero curvature). **T47-2 refuted**: the deck 6x6 is in global-aligned axes, not the twisted frame
  (K45 principal angle -12 deg at z 17-23 matches the mesh chord angle -13/-11 deg), so no rotation; `sectional.py`
  untouched. Mean |rel err| 0.2-0.85, N15 / N20 / N30, before (reproduces L63) -> after: EI_flap 4.95/5.03/5.37 ->
  4.94/4.97/5.36; EI_edge 7.43/7.75/7.93 -> 7.25/7.58/7.76; **GJ 9.53/9.46/9.19 -> 8.26/8.16/7.98**; EA 7.02 unchanged;
  mass 3.68/3.97/3.41 passes. Signs unchanged. EI_flap converges on the red side (5.36 at N30). Tests: 7 new fast tests
  (`tests/support/test_s1_load_case_reference.py`, RED ImportError/TypeError -> GREEN), 18 passed with
  test_v2_sectional; `check.sh quick` OK. Store group 38 must be re-measured with this reference (T49).
- L82 (2026-11-25, **T48c result**, worker mww7imp7-8, commit c26ce97, `tests/validation/blade/v2/test_composite_closed_section_abd.py`
  33 passed in 243 s) Tubes built with the blade's own `v2_blade.mesh_from_raw` + `_inset`, S-1 extractors, closed-form
  thin-wall reference from the ABD (EA = 2 pi R / a11, GJ = 2 pi R^3 / a66, EI ~ pi R^3 / a11; step wall: smeared
  annular-sector integral + Bredt); tolerance written before the run (2 % discretisation + per-laminate thin-wall bound).
  Finest-mesh errors: [0/45/-45/90] EA -0.15, EI +0.44, GJ -0.25 %; [+30/-30] <= 0.25 %; [+30]4 EA/GJ <= 0.21 %;
  sandwich (E_core/E_face 1e-3) <= 0.25 %; **thickness step (48 / 6 mm) with the blade inset: EA +0.47, EI_flap -0.10,
  EI_edge -0.91, GJ -1.06 %**, and its uniform control GJ -1.12 %. **The element, the laminate assembly and the
  inset are verified on closed composite sections to ~1 %**: T45-3 / T46-1 cannot carry the residuals. The test is
  sensitive: the same step tube with nodes on the OML misses EI_flap by +3.5 %.
  Side observations for the blade (not measured on it): (i) the flexure transient of these composite tubes lasts far
  longer than ~3R (EI_edge -16.7 / -0.9 / +0.74 % at L = 32 / 64 / 96 R), relevant to how far from a load or a
  property change an S-1 station must be; (ii) element aspect matters: EI_flap +0.08 / +2.7 / +13 % at dz = 1 / 2 / 4
  times the circumferential size -- the blade uses AR 1, but the TE strips reach aspect 31-84 (T46), so the TE share of
  EI_edge is the place to look for the -1.8 pp the shell adds over its layup (L80).
- L83 (2026-11-25) The T48c file is under `tests/validation/` with no group, so
  `test_the_real_store_status_reports_no_pending_migration` is red again (same class as L74). It compares against an
  independent closed-form reference, so it becomes a group, not an `out_of_scope` entry (S31, T49a).

- S31 (store entry for T48c): a new group in `docs/validation/groups.yaml` for
  `tests/validation/blade/v2/test_composite_closed_section_abd.py`, reference kind the one the store uses for
  closed-form theory (copy an existing analytic group's declaration; the reference and its source are the formula and
  the citations in `tests/support/composite_tube.py`), its residual pattern in `residual-patterns.json` tested against
  the test's real print (as the group 39 tests do), rows derived with `tools/validation_matrix.py extract` (never
  hand-written), placed on level L2 or L3 in `levels.yaml` as the store's existing element-verification groups are;
  `check` 0 errors and the status test green. If the test prints no parsable residual, add a print through the
  existing assertion helper without changing any tolerance.
- L84 (2026-11-25, **store group 38 measured with the T48a reference**, SLURM 11759366 5:32, scope the S-1 v2 file,
  N20, no write, `logs/l3v2/t17_g38.json`; reproduces L81 N20) stored (es 0.25 at 88f985a, no mesh identity) -> now:
  EI_edge 8.5733 -> 7.5774 %, EI_flap 4.8803 -> 4.9663 %, mass 3.428 -> 3.9696 %, **GJ 12.5776 -> 8.1623 %**,
  EA 7.0049 -> 7.0168 %. Causes, each measured: mesh es 0.25 -> N20 (T33-1, rule 9; the mass move +0.54 pp is inside
  the N scatter 3.68 / 3.97 / 3.41 % of L63/L81, and EA moves 0.01 pp); EI moment-arm fix 334b69b (L57: EI_edge
  8.57 -> 7.75 %); box GJ fit (L31, -2.56 pp, L57: 12.58 -> 9.46 %); T48a same-load-case reference (L81: GJ
  9.46 -> 8.16 %, EI_edge 7.75 -> 7.58 %, EI_flap 5.03 -> 4.97 %). L57's open question (mass +0.54 pp and GJ -3.12 pp
  not explained by the arm fix) is answered by the mesh change and the box fit. Write deferred until T49a finishes
  (both write `docs/validation` digests).
- L85 (2026-11-25, **T49a**, worker mww8upo5-9, commit 1401cef) Store group 73 `composite_closed_section_abd`, kind
  analytical (as groups 49-51; Jones 4.3, Reddy 3.3, Bredt in the label and provenance note), level L2, 28 rows by
  `extract --write` (not_measured), 6 tests declared non_validation with reasons, pattern 73 pinned by two real prints.
  The test now asserts through `assert_relative_error` with `tol` from a `CASE_TOLERANCES` table equal to
  TOL_DISC + thin-wall bound to 1e-12 (a new no-FE test ties them); 34 passed, 11 store tests passed, `check` 379 rows
  0 errors. Writes chained (digest file shared): group 38 SLURM 11759368 (cause L84), then group 73 11759369 (first
  measurement).
- L86 (2026-11-25) Store written: group 38 SLURM 11759368 (4:07, 5 changed, causes L84), group 73 SLURM 11759369
  (5:07, 28 new_baseline + 6 declared non-validation, first measurement); `sources.json` digests restamped by the tool;
  `check` 379 rows, 0 errors. Known-red for the S-1 v2 file already lists EA, EI_edge, GJ (`known-red-full.txt:43-45`),
  which is what N20 measures (L81: 3 failed, 2 passed), so no re-derivation. Phase 6 closed: no implementation bug
  behind the residuals; one harness defect fixed (T48a); the residuals are mostly yaml-vs-deck (L80); the shell adds
  EA +0.4, EI_flap +1.1, EI_edge -1.8, mass +1.9 pp over its own layup, with measured candidates (web-cap overlap
  0.4 pp mass, mesh plane 0.65 pp flap, TE strips aspect 31-84 for edge).
- L87 (2026-11-27, **T49, closure table after phase 6**, inline, nothing executed; every number below is already in
  L10-L12, L77, L80-L86, all on gmsh chord-scaled N20 AR 1 (rule 9: S-1 N15/N20/N30 in L81, sensitivities on N20))

  | residual (N20) | value | cause (measured) | torque / power | thrust | reading |
  |---|---|---|---|---|---|
  | GJ (S-1, same load case) | -8.16 % | yaml layup vs deck + TE closure of the deck (D1); T48a harness fix 9.46 -> 8.16 | +0.71 % (V1, L10; upper bound: raw-K66 target, T47-1) | +1.06 % (V1) | declare; thrust above the 1 % line, reported as is |
  | EI_edge | -7.58 % | yaml vs deck -2.8 pp (L80), shell over layup -1.8 pp (TE strip aspect, candidate) | -0.025 % (V2, L11) | -0.084 % | declare |
  | EA | +7.02 % | yaml vs deck +6.1 pp, shell +0.4 pp (L80) | radius channel bound << 1 % (L12) | << 1 % | declare (no torque path) |
  | EI_flap | +4.97 % (N30 5.36) | yaml vs deck +4.2 pp, mesh plane +0.65 pp (L80) | -0.32 % (V4, L77) | -0.29 % | declare (red on N30 side) |
  | S-2 LC4 tip | 5.23 % | EI_flap face | inside V4 | | declare with EI_flap |
  | S-2 LC3 edge tip | 11.9 % | informational, EI_edge face | inside V2 | | declare with EI_edge |
  | mass | +3.97 % | gelcoat/web-cap overlap (L80) | | | pass |
  | S-4 1E vs BeamDyn | -1.4 / -1.5 % | | | | pass (vs ElastoDyn -5.6 %: ED-deck gap, T47-3) |

  Phase 6 verdict (S26): no implementation bug and no non-physical modelling error behind any residual; one harness
  defect found and fixed (T48a); the element, laminate and inset verified on closed composite sections to ~1 % (T48c,
  group 73). The residuals are the yaml layup against the deck (C) plus <= 1.9 pp of shell-over-layup, each named.
  Every torque/power sensitivity is below 1 %; the GJ thrust sensitivity (1.06 %, upper bound) is the one item above
  the 1 % line. Closure question re-asked to the user (T31, T36 close with this answer).
- L88 (2026-11-27, user, closure question) "Remedir V1 antes de cerrar" (re-run V1 against the T48a reference so the
  GJ thrust figure stops being an upper bound, then close). Opens S32 / T50.

- S32 (V1 against the same-load-case GJ): the W6 calibration takes its deck GJ target from an option
  `W6_GJ_REF=load_case` = 1/(K^-1)[5,5] per deck station, then interpolated (the shell side, `thin_wall`, is a Bredt
  pure-torque GJ); the default stays raw K66 so `logs/chord_scaled/w6/`, `w6v2/` reproduce; the factors file records
  `gj_ref`. Base and V1 re-run in the same job on N20 AR 1 at one revision; torque, power, thrust and tip twist reported
  as measured against the 1 % declaration line, nothing rounded.

| id | S | route | status | commit |
|---|---|---|---|---|
| T50 | S32 | inline + SLURM dev: `W6_GJ_REF` option + test, calibrate, base + V1 | done (L89) | a6f4768 |
- L89 (2026-11-27, **T50 result**, SLURM 11761756 dev 9:49, rev a6f4768, N20 AR 1, `logs/l3v2/t50/`) Calibration with
  `W6_GJ_REF=load_case`: deck GJ targets 0.955-0.990 of raw K66 at eta 0.65-0.95, fG 1.06-1.27 (was 1.10-1.28), V1 GJ/deck
  1.000 at every calibrated station, edge/flap/EA untouched. **Base reproduces `logs/chord_scaled/w6v2/base.json` to
  every stored digit** (same command, same mesh). V1 vs base, deformed: **torque +0.599 %, power +0.599 %, thrust
  +0.891 %** (raw-K66 V1, L10: +0.707 / +0.707 / +1.055 %); twist_only +0.617 % torque / +0.913 % thrust,
  radius_only +0.007 % / +0.008 %; tip twist 3.2675 -> 2.9122 deg (-0.355 deg; was -0.446). The GJ residual is
  declarable on torque, power **and** thrust (all < 1 %); L87's upper-bound caveat is resolved. Scope as L10: GJ
  scaled outboard of eta 0.6 only (the twist that moves torque lives there).
  **L3 v2 CLOSED (user L88: re-measure V1, then close)** with declared limitations, all on N20 AR 1, each with cause and
  sensitivity: GJ -8.16 % (torque/power +0.60 %, thrust +0.89 %), EI_edge -7.58 % (-0.025 % / -0.084 %), EA +7.02 %
  (radius channel << 1 %), EI_flap +4.97 % and S-2 LC4 tip 5.23 % (-0.32 % / -0.29 %), S-2 LC3 edge tip 11.9 %
  (informational, inside V2); causes: yaml layup vs BeamDyn deck (L80) plus <= 1.9 pp shell over its own layup, no
  implementation bug (phase 6). Mass, S-4 vs BeamDyn pass. T31, T36, T49, T50 closed. Next: thesis step 4 (L5 one-way),
  odd/tasks/l5-one-way.md.
- L90 (2026-11-27, user, verbatim) "te atreves a hacer otra iteracion completa de revision? en cada iteracion encontramos
  problemas, entonces creo que podriamos hacer una nueva". Parent: phases 4-5 found implementation bugs, phase 6 only a
  harness defect (convergence of the audited scope), so a new cycle must aim where nobody audited. Scope offered, user
  chose "Puntos ciegos + cadena L5 (recomendado)". Opens phase 7 (S33-S34, T51-T54). L3 v2 stays closed unless a finding
  moves one of its rows.

## Specs, phase 7 (L90)

- S33 (scope): an adversarial read-only cycle over what phases 4-6 did not verify: (a) the blind spots phase 6 left:
  store residual patterns of groups 41, 42, 44, 59, 71 unconfirmed and 72 without a pattern (T47-7); the TE strips of
  aspect 31-84 as the unmeasured candidate for the -1.8 pp EI_edge the shell adds over its layup (L80, L82); the S-4
  rotating pipeline with the Rust K_G (static-solve prestress, spin softening, mode matching); (b) the one-way chain L5
  consumes, which no L3 row sees: BEM strip loads -> shell nodal forces (projection, frames, tilt/precone/pitch, units,
  force and moment conservation), the production section-rotation estimator (S8, equal nodal weights), the deformed
  geometry fed back to the BEM (strip radius, twist sign, prebend/precone), and the rated run harness. Each explorer
  names which earlier claim it re-checks and which premise nobody verified.
- S34 (evidence rule, as S19/S27): path:line for every claim; each finding carries its measured or bounded effect on a
  stored row or on rated torque/power/thrust/tip twist, or names the measurement that would bound it; nothing is
  closed on a reading alone.

## Tasks, phase 7

| id | S | route | status | commit |
|---|---|---|---|---|
| T51 | S33 a, S34 | explore: store patterns 41/42/44/59/71/72 and the S-4 rotating pipeline (Rust K_G, prestress, mode matching) | done (L91, read-only) | - |
| T52 | S33 b, S34 | explore: BEM loads -> shell nodal forces (projection, frames, conservation, units, radius) | done (L91, read-only) | - |
| T53 | S33 a b, S34 | explore: section rotation estimator, deformed geometry fed back to the BEM, TE strip aspect (twist and EI_edge) | done (L91, read-only) | - |
| T54 | S33 S34 | inline: record T51-T53, specs for the measurements, closure | done (L91 record, L92 specs, L123 closure) | see L123 |
- L91 (2026-11-27, **phase 7 audit results**, explorers mwzpwpcx-1 (T51), mwzpwpdq-2 (T52), mwzpwped-3 (T53), read-only,
  nothing executed; effects are estimates until measured; parent spot-check: `cases/l5_*/*/fluid.yaml` set no
  `wall_flow_realisation`, `run_bem_fsi.py:205` defaults it off)
  * **P7-1 (T52-F1, confirmed): L3 sensitivities and L5 production use different torsion realisations.** The W6/V1-V4
    harness runs `solve_rated(..., wall_flow=True)` (`tools/l3_w6_run.py:36`); every L5 case runs the min-norm
    `_distribute`. The switch alone moved tip twist -0.311 deg of ~-3.2 (L37, l5-one-way); `run_bem_fsi.py:196`
    documents an unattributed case where it moves twist +2.58 -> -27.4 deg (`gaps.yaml` moment_realization_over_delivers).
    No realisation was ever compared with a physical chordwise pressure. Effect on the L87/L89 sensitivities ~+-10 %
    relative; on L5 the choice is a modelling decision still open.
  * P7-2 (T52-F2): the L3 rated harness load is not the L5 load (AeroDyn polars, 50 stations, no tilt/precone, no K_G;
    L5: windIO polars, 53 stations, -6/-4, K_G). Tip twist nearly agrees (3.27 vs 3.2-3.4 deg) by cancellation; the
    spanwise twist is not compared. Bound on the L3 sensitivities 5-25 % relative.
  * **P7-3 (T52-F3): precone reaches the BEM, the structure is straight.** No coned-blade centrifugal flap relief
    (~omega^2 sin c int mu r^2 dr, estimate ~9 MN m vs ~64 MN m thrust root moment, ~14 %, not measured). One-way vs
    BeamDyn under identical loads is unaffected (L42 both coneless); any comparison against OpenFAST with precone
    (S-5, step 5 two-way) is.
  * P7-4 (T52-F5): no test asserts nodal torque = BEM torque at the production load; the existing frame test bounds
    thrust at 2 % and power > 0 only (`test_force_projection_load_frame.py:119,673-690`); the L37 prebend bug would pass.
  * P7-5 (T52-F9): the S-5 AeroDyn loads sum (76.7, 827.9) kN vs BEM (104.7, 849.9) kN: 27-36 % gap in tangential force,
    frame or operating point of `s5_ad_blade1_loads.csv` unexplained in the log read.
  * P7-6 (T53-F3): twist is the affine fit about global +z; at the rated tip slope (~0.3 rad) torsion about the
    deformed axis reads ~cos(phi) low, estimate 0.1-0.2 deg outboard, 0.2-0.4 % torque, 0.4-0.8 % thrust. L47's 0.04 pp
    was measured on S-7 (small deflection) and does not transfer. P7-7 (T53-F4): bending rotation leaks through ring
    tilt (sweep, edge x prebend slope), estimate <= 0.1 deg; no test applies a bending rotation to production rings.
    P7-8 (T53-F6): ring at the mesh strip centre, twist assigned at the deck r (datums up to 0.6 m apart), <= 0.07 deg.
  * **P7-9 (T51-F3, rule 9): S-4 v2 rows were measured on es 0.25** (`ELEMENT_SIZE=0.25`, N20 only if
    `V2_BLADE_CHORD_DIVISIONS` is exported); L87/L89 put "S-4 vs BeamDyn passes" beside N20 residuals. Defect by rule 9.
    P7-10 (T51-F1): S-1 does not predict S-4: sqrt(EI/m) of the S-1 residuals gives 1E -5.7 % vs BeamDyn, S-4 measures
    -1.25/-1.34 % (parked/rated); 1F +0.5 % predicted vs +2.24/+1.77 %. Either S-1 EI_edge is biased (the L82 flexure
    transient) or the residuals sit where the modes are insensitive.
  * **P7-11 (T53-F1/F2): L80/L82's "TE strips of aspect 31-84" are from the old numad meshes**; the gmsh path gates
    max_ar 10 (`gmsh_skin.py:1429-2052`), the only stored N20 metric is p100 7.31 on a pre-current mesh; aspect falls as
    1/N, and EI_edge moves 0.5 pp over N15-N30 (L81), so the TE share of the -1.8 pp is <= 0.5 pp. L80/L82's candidate is
    withdrawn until measured on the current N20 mesh.
  * Store hygiene (T51): rated-1E row of group 40 still `asserted: true` though the test only prints it (F2);
    group 41 row says xlsx reference while the test asserts the deck integral, 41 and 42 now the same comparison (F4);
    group 71 prints "0.0000%" for every residual < 5e-7 so `same` cannot discriminate (F5); `assert_residual_below` has
    no abs (F6, no current caller affected); group 72 hand-driven, unmeasured (F8); dead `compute_centrifugal_prestress`
    in mitc4/mitc3 (F7). Clean by reading: patterns 41/42/44/59/71 vs prints, reference constants, S-4 omega/axis/K_SP
    sign/free_dofs/K_G h, Np/Tp frame, strip widths, Mp axis, twist sign, radius datum, one-way switches.
  * Not checked: Coriolis absent from `assemble_rotating` (1E second order, unbounded); mode classifier on a twisted
    blade; polar Cm reference point vs windIO AC; CCBlade trapezoid vs projector midpoint end weights; TE closure code;
    ring planarity.
- L92 (2026-11-27, user) measurement blocks chosen: "A: define L5 (recomendado)", "B: integridad de la tabla L3",
  "C: prepara el paso 5" (all three). Opens S35-S37, T55-T57. Production code (`src/`, `crates/`) is not changed by
  any of them: a measurement that exposes a defect is reported, not fixed (fix is a separate decision).

## Specs, phase 7b (measurements, L92)

Common to S35-S37: every number names its mesh (gmsh chord-scaled N20 AR 1 unless stated) and revision; base and
variant run with the same command in the same job; nothing asserted by widening a band; SLURM per AGENTS.md
(`--ntasks=N` only, TMPDIR under `$SCRATCH/tmp`; `sequana_cpu_dev` admits one job per user at a time, so only T55 uses
it; T56/T57 use `sequana_cpu`/`sequana_cpu_bigmem`); outputs under `logs/l3v2/p7{a,b,c}/`.

- S35 (block A, defines L5; P7-1, P7-2, P7-4, P7-6, P7-7):
  (a) rated one-way on the **L5 production load** (windIO polars, 53 stations, tilt -6 / precone -4, K_G as the L5
  T3 rerun builds it; reuse the `production_loads` recipe of `tools/l5_oneway_bd_parity.py` and the deformed-geometry
  BEM evaluation of `tools/l3_w6_run.py`) with the min-norm distribution and with the wall-flow realisation: spanwise
  elastic twist, tip twist, tip flap/edge, rigid/deformed/twist_only/radius_only torque, power, thrust; both twist
  curves against the BeamDyn twist under the same loads where the L5 tooling already produces it (state the source);
  (b) V1 (`W6_GJ_REF=load_case`, factors `logs/l3v2/t50/factors.json`) on the same production load, both
  realisations, to re-state the GJ sensitivity of L89 in the L5 configuration;
  (c) a test asserting at the rated production load that the nodal resultants the projector hands to the shell equal
  the BEM integrals: sum F along the rotor axis vs T/3 and sum of (r x f) about the rotor axis vs Q/3, with the cos(cone)
  term and the strip integration rule stated; tolerance justified before running; RED is a finding, reported;
  (d) a test applying a rigid bending rotation u = phi ex x (X - X0) and u = phi ey x (X - X0) (phi of the rated tip
  slope order) to the production rings and reading `BEMFSIParticipant._section_rotation`: expected 0; the read value
  is the leak, reported per strip;
  (e) re-read the rated twist about the local deformed tangent (option already in `tools/l3v2_s7_decompose.py` or an
  equivalent) vs the production global-z fit, and the torque/thrust/power delta of feeding that twist to the BEM.
- S36 (block B, L3 table integrity; P7-9, P7-10, P7-11, store hygiene):
  (a) S-4 v2 file re-run with `V2_BLADE_CHORD_DIVISIONS=20`, print the mesh identity and mode labels; 1F/1E/2F parked
  and rated vs BeamDyn and ElastoDyn as the test prints them; then store group 40 through
  `tools/validation_matrix.py regression --group 40` with the cause "mesh es 0.25 -> N20 (rule 9)" (L86 precedent);
  (b) element aspect on the current N20 cache mesh (`element_metrics` or the gate's own metric): distribution, TE
  strips, and the share of the section EI_edge integral carried by elements of aspect > 5 at eta 0.2-0.85;
  (c) a 1D beam (Rayleigh-Ritz or FE) of 1F/1E/2F parked with the shell S-1 EI(z), m(z) (N20,
  `logs/l3v2/sections/shell_s1_raw.json`) vs the same with the deck EI/m, and the cumulative int (m_shell - m_deck) dz
  per span band, to say whether S-1 and S-4 are consistent;
  (d) store hygiene through the tool, never hand-written numbers: group 40 rated-1E comparison not asserted;
  group 41 reference = the deck integral the test asserts (or declared duplicate of 42); `assert_residual_below` takes
  abs (a test for a negative residual) and prints `.3e` when the bound is < 1e-4 (no tolerance moves), with the
  regression of every group whose digest that changes (44, 59, 71) written only as `same`.
- S37 (block C, prepares step 5; P7-3, P7-5): (a) BeamDyn (the L5 deck, same rated loads) with precone -4 and 0:
  tip flap/edge/twist and root flap moment, which bounds the missing coned-blade centrifugal relief of the straight
  shell; plus the analytic omega^2 sin(c) int mu r^2 dr from the deck mass; (b) frame and operating point of
  `s5_ad_blade1_loads.csv` vs the BEM strip loads (the 27-36 % tangential gap of L6): same frame? same rpm/wind/pitch?
  state the cause with numbers.

| id | S | route | status | commit |
|---|---|---|---|---|
| T55 | S35 | worker (block A) | done (L93) | see L93 |
| T56 | S36 | worker (block B) | done (L94) | see L94 |
| T58 | S35 c d | inline + SLURM: store entry (group or declared) for the two P7 RED tests, `check.sh full --only <file> --record` known-red | done (L122): both green, nothing to register | 865f7afb (measured) |
| T59 | S38 | explore + worker: wall-flow skipped strips on the production coupling mesh, cause, RED-first fix, re-measure | steps 1-2 done (L100, L101); step 3: D3 decided L102, fix = T63 (S41) done L105 (reconciled L123) | f9764ce (step 1); step 2 see L101 |
| T60 | S39 | explore (design map) then worker: coned shell structure, RED-first, re-measure | implemented opt-in, measured L100; D1/D2 decided L102, committed via T61 (L103), D1 by T62 (L104) (reconciled L123) | 8cbd939e |
| T57 | S37 | worker (block C) | done (L95) | see L95 |
| T61 | S39, D2 | inline: revert the post-result widening, commit T60 opt-in implementation with its RED conservation test | done (L103) | see L103 |
| T62 | S40 | worker: load frame from the local undeformed tangent (cone + prebend), RED-first, re-measure S35 (c) and the coned shell vs BeamDyn | frame + conservation done (L104); BeamDyn re-measure unsettled -> T64 | see L104 |
| T64 | S40 | worker: why BeamDyn moves -1.8 % tip flap under the S40 loads while the root moment moves 0.1 % (load mapping to BeamDyn suspected, rule 4) | done (L106): physical, mapping correct | tools in the T64 commit |
| T63 | S41 | worker: ring grouping robust to the slope threshold and node order, read ring on it, RED-first, re-run S35 (a)/(b) both realisations | done (L105), committed with L107 | see L107 |
| T65 | S42 | worker: tilt-aware section rotation estimator (z regressor), RED-first, re-measure S35 both realisations | done (L109, verified L111); guard (c) -> T68 | see L109 |
| T66 | S43 | worker: diagnose shell vs linearised BeamDyn tip edge +17-18 % and twist -20/-23 % (L106) | done (L110), remainders named | tools/l7k_*.py |
| T67 | S47 | worker: flap->edge cross compliance shell vs BeamDyn, converged BeamDyn twist, remainders re-stated | done (L113); BD precone harness defect open | tools/l7l_*.py |
| T68 | S44 | worker: re-anchor guard (c) to an independent S42 reference, NaN-twist test | done (L112) | see L112 |
| T70 | S47 | worker: fix the BeamDyn driver load frame at precone != 0 (L113 ii), RED-first on a closed-form case, rerun the precone -4 BD rows and re-state T67 at precone -4 | done (L115) | tools/l7c_cone_beamdyn.py, tools/l7m_*.py |
| T71 | S48 | worker: twist remainder: (1) shear-centre / elastic-axis of the shell sections vs the deck 6x6 vs an independent cross-section solve of the yaml layup; (2) S8 weights mesh independence N15/N20/N30; (3) attribution or open | done (L117): C (a); shell vs SONATA shear centre (b) open | tools/l7n_*.py |
| T72 | S48 | worker: shear-centre arbiter independent of the mid-surface shell and of SONATA: CalculiX solid segments of the yaml layup (L44 workflow) at z 55/70/85/100, D_F and D_E; then name the physical cause of the shell vs SONATA gap (mid-surface offset of thick laminates, TE closure) or keep it open | done (L118): taper (Resal) cause, magnitude and z >= 90 open | tools/l7p_*.py |
| T73 | S49 | worker: CalculiX solid on the true yaml loft z 55-85, taper slope of D_F and D_E vs the shell | done (L120): tip-lever justified, low-lever residual open | tools/l7q_*.py |
| T74 | S50 | worker: rated deformed-vs-rigid torque/power/thrust convergence N15/N20/N30 (production, both realisations) | done (L121): globals converged at N20 (C1, C2), non-monotone; z >= 90 profile band declared | tools/l7r_*.py |
| T75 | S51 | worker: thickness-scaling isolating variant (constant membrane stiffness) shell vs solid, z 71-81 window of L120 | done (L125): criterion not met (0/12), caps-only s = 0.25 leaves the residual unchanged, all-laminate s < 1 confounded (GJ premise fails); residual open | tools/l7s_*.py |
| T76 | S52 | worker: web-cap junction and TE adhesive isolating variants shell vs solid, z 71-81 window, s = 1 | done (L127): TE adhesive ruled out, junction geometry (W2) removes 16-26 % only (not the cause), webs-removed variant inconclusive (GJ premise fails, solid not length-converged); residual open; rated tip-twist effect 0.05-0.06 deg (1.5-2.2 %) | tools/l7t_*.py |
| T77 | S53 a b | worker A: prebend fallback guard (RED-first) + o1 ring-centre vs deck r measurement | done (L130) | see L130 |
| T78 | S53 c d | worker B: store hygiene o5 + T7/T17 closure text | partial (L131): 28/29 unmapped and 72 declared (test-side change needed); R2 S-7, groups 34/42, `write_measurement` index defect open | see L131 |
| T79 | S53 e | inline: L3 closure statement (o2 declared), hand-off to L5 | done (L134): L3 v2 closed with declared residuals; write_measurement index defect fixed | fc95af9d, closure commit |
| T80 | S54 | worker: decompose the S-7 global torsion gap (17.64 %) vs the S-1 sectional GJ gap (8.16 %) | done (L133): attributed (R1 accumulated from the root, residual 0.4-1.8 pp), not our implementation (ccx 0.06 %) | tools/l7w_*.py |
| T69 | S46, S45 | worker: skin wall-length weights in production twist, RED-first, re-measure S35 + anchors | done (L114, L114b-d) | 546acf7 |
- L93 (2026-11-27, **T55 block A**, worker mwzqceu9-4, rev 3289464, gmsh N20 AR 1 skin=mid (cache b2eef6e47cbe93c9,
  38485 nodes; production coupling mesh 33091 skin nodes, vertex subset), K+K_G+K_SP 7.56 rpm, gravity off, structure
  without precone; SLURM 11761787 base / 11761788 V1, `logs/l3v2/p7a/`). Production load F = (99.16, 836.90) kN/blade.
  (a) min-norm vs wall-flow: tip twist -3.213 vs -2.710 deg; flex-minus-rigid torque -3.17 vs -4.18 %, thrust -7.78 vs
  -9.34 %; **wall-flow skips 26 of 53 strips on the production coupling mesh** (8 of 50 in the W6 harness), so its
  profile is irregular (-3.75 deg at z 105, -2.71 at the tip): not usable in production as built. BeamDyn under each
  realisation's own load: tip -3.43 / -3.26 deg; shell min-norm reproduces L42 (tip -3.213 vs -3.214, mid-span shell
  0.5-0.9 deg less twist than BeamDyn); tip flap -2.0 %, tip edge +11 % vs BeamDyn. (b) **V1 in the L5 configuration:
  torque/power +0.29 % (min-norm), +0.36 % (wall-flow); thrust +0.68 / +0.70 %; tip twist +0.31 deg** -- below L89's
  W6-harness +0.60 / +0.89 %, the GJ declaration holds in the production configuration. (c) **Conservation test RED**
  (`tests/validation/bem/test_production_load_conservation.py`): nodal torque vs Q/3 +0.069 % (passes); nodal axial force
  vs T/3 +0.628 % after cos(precone), bound 0.5 % written before the run; the nodal distribution conserves the strip
  integral exactly; the gap is the straight shell taking the whole Np along the rotor axis while the load-weighted cone
  (precone + prebend slope) is -7.2 deg (cos 0.9921), plus 0.25 % trapezoid vs midpoint. (d) **Bending-leak test RED**
  (`test_section_rotation_bending_leak.py`, phi 0.3 rad, bound 0.05 deg/strip): ex 0.105 deg, ey 0.868 deg (planar-ring
  formula -phi slope/2 confirmed); on the rated deflection field the estimate is <= 0.14 deg at the tip strip,
  0.05-0.06 deg at z 90.7-114.6 m (~4 % of tip twist). (e) twist about the local deformed tangent (5-strip window):
  max 0.13 deg at z <= 112 m, tip -3.21 -> -3.92 deg (tip tangents noisy); torque -0.09 %, thrust -0.44 % if fed to the BEM.
- L94 (2026-11-27, **T56 block B**, worker mwzqcev5-5, rev 3289464, gmsh N20 AR 1). (a) **S-4 on N20** (SLURM 11761772,
  4 passed, 36 min; labels 11761784): vs BeamDyn p20 parked 1F +2.19 %, 1E -1.29 %, 2F -0.02 %; rated 1F +1.72 %, 1E
  -1.38 % (printed only), 2F -0.13 %; vs ElastoDyn 1E -7.39 / -7.55 %. Group 40 written (11761773, 5 changed, cause
  "mesh es 0.25 -> N20 (rule 9)"); P7-9 closed. (b) **Aspect on the current N20 mesh: p50 1.13, p99 3.38, max 5.91, 0
  elements > 10**; AR > 5 carries 0.000 % of EI_edge/EI_flap in eta 0.2-0.85; P7-11 confirmed, L80/L82's TE-aspect
  candidate withdrawn; the -1.8 pp shell-over-layup EI_edge stays unattributed (AR > 3 could add <= 0.41 pp, stiff
  side). (c) 1D EB beam with the S-1 EI/m (`tools/l7b_beam.py`): 1D shell vs BeamDyn 1E -0.73 % vs 3D S-4 -1.29 %
  (agree within 0.6 pp); 1D shell vs 1D deck -4.30 %, of which -3.2 pp from eta 0-0.4, the root zone where the L82
  flexure transient biases S-1; mass excess sits at eta 0.4-0.8 (+435 -> +612 kg cumulative). P7-10: S-1 and S-4 are
  consistent once the 1D method bias is removed; S-1 EI_edge near the root is the suspect reading. (d) group 40 rated 1E
  `info_only`; group 41 reference = BeamDyn deck integral 66996.9 kg, N20 baseline 67103.9 kg (0.1598 %, 11761805);
  `assert_residual_below` compares |residual| (8 tests); the `.3e` print for tiny bounds was implemented and **reverted by
  the parent**: it changes the digest of ~10 groups (12, 18, 24, 25, 28, 29, 30, 57, 58, 71) with identical residuals,
  which the store rule does not allow to restamp silently -- deferred (T51-F5 stays open). `check` 379 rows 0 errors.
  Open: `contract.yaml` verdicts of rows 40/41 still quote es 0.25 / xlsx; group 41 has 3 stale non-validation
  declarations; groups 28/29 `unmapped` (pre-existing, not confirmed). A worker `coherence` probe rewrote 11 row files and
  restored them from HEAD; the parent checked `git status`: only 40, 41, groups.yaml changed.
- L95 (2026-11-27, **T57 block C**, worker mwzqcevt-6, rev 3289464, login node, `logs/l3v2/p7c/`). (a) **Cone sign
  corrected: an upwind precone (-4) pushes the tip downwind, the centrifugal flap moment ADDS to the thrust moment**
  (P7-3 said relief, and ~9 MN m: both wrong). BeamDyn driver (no-load case reproduces full OpenFAST to 0.02 %), production
  loads: precone -4 vs 0 tip flap 17.945 vs 17.526 m (+2.4 %), edge +1.6 %, twist -3.585 vs -3.622 deg, root flap moment
  63.70 vs 59.86 MN m (+6.4 %); centrifugal moment 4.34 MN m (point-mass analytic 4.57). **Full OpenFAST with aero,
  precone -4 vs 0: tip flap +3.7 %, twist -3.711 vs -3.398 deg, root moment +7.5 %, thrust -0.38 %, torque/power
  +0.81 %** -- about a third of the OpenFAST flex-minus-rigid power delta (-2.47 %, plan L9). The straight shell
  cannot reproduce that part in step 5. (b) **P7-5 explained: frame sign, not physics.** L6 mapped the S-5 csv with the
  pre-T11 chord angle (+BlTwist): (76.79, 827.93) kN. In the current frame the csv gives (97.43, 825.04) kN; production
  BEM (99.16, 836.90) is +1.7 % edge / +1.4 % flap over it, -1.1 % / +0.8 % vs the matched OpenFAST rigid twin. Side
  finding: the S-5 csv comes from an ElastoDyn deck (no torsion) and is near-rigid (-2.7 % / -0.6 % vs rigid), while the
  BeamDyn-flex deck gives (77.6, 730.5) kN (-22 % edge, -12 % flap vs rigid): S-5 loads are effectively rigid-blade loads.
- L96 (2026-11-27) Verification (Risk item 3, shared helper; gentle-ai-verify mwzspj26-7, read-only, AST scan): 188 real
  call sites of `assert_residual_below` in 37 files, 178 non-negative by construction, 10 divide abs(.) by a signed
  reference that is positive at every site (evidence per site in the verifier report); **no current outcome changes**
  with e595419. Hardening advisory (not done): `/abs(ref)` at those 10. Open: the two P7 RED tests sit under
  `tests/validation/bem/` with no store group (the store-status test goes red, L83 class) and are not in the known-red
  registry -> T58.
- L97 (2026-11-27, user, closure decisions after phase 7b) torsion realisation: "Arreglar wall-flow antes de L5"; precone:
  "no se q es el precono" (concept explained, question re-asked); bending leak: "Decidirla junto con S8 en L5
  (recomendado)" (P7-7 joins the S8 production-twist decision in L5, no change now).

- S38 (wall-flow before L5, L97): find why the wall-flow realisation skips 26 of 53 strips on the production coupling
  mesh (8 of 50 in the W6 harness, L93), RED-first test on the production coupling mesh that the realisation covers
  every strip it can physically cover (or names each skipped strip and why), fix, then re-run S35 (a)/(b) with both
  realisations against BeamDyn under the same loads; the choice for L5 is made from those numbers. The unattributed
  `gaps.yaml` moment_realization_over_delivers case (+2.58 -> -27.4 deg) is part of the diagnosis.
- L98 (2026-11-27, user, after the tilt/precone explanation) precone: "Shell cónico (recomendado)".

- S39 (coned shell, L98): the rotor structure is built with each blade at the deck precone (-4 deg, about the hub,
  rotating with the rotor; distinct from the -6 deg shaft tilt) so that BEM, shell and OpenFAST share one geometry:
  the centrifugal load, K_G/K_SP and the BEM load projection act on the coned blade; the deformed geometry returned to
  the BEM is measured relative to the coned reference (no double cone). Acceptance: the S35 (c) conservation test
  passes on the axial force with the cone in the structure (bound unchanged); BeamDyn precone -4 vs the coned shell
  under the same loads (S37 a numbers as reference: centrifugal flap moment 4.34 MN m, tip flap +2.4 %); precone 0
  cases (S-4, the v2 L3 tests, Zhou-secondary) unchanged bit-for-bit. Design (mesh rotation vs frame rotation, where
  precone enters the config) mapped by an explorer before any write.
- L99 (2026-11-27, **T59/T60 maps**, explorers mwztbbm5-8 (T59), mwztbbmt-9 (T60), read-only)
  * **Correction of L93 (a) and of the premise the user decided on in L97**: "wall-flow skips 26 of 53 strips" is a unit
    error. `skipped_rings` counts rings (`force_projection.py:1388`; the log text says "of %d strips", `:970-977`);
    a strip holds ~9 physical rings (L71: 6/492 unrealisable on N20); `distribute_fallbacks=0` in the wall-flow run
    (`logs/l3v2/p7a/base.json:2359`), so no strip fell back to min-norm. The irregular wall-flow twist profile
    (-3.75 deg at z 105, -2.71 at the tip) is therefore not explained by skipped strips; it stays open. Skip conditions
    as coded: < 3 nodes (excluded, not counted, `:517-558`), no closed cell (`ring_section` ValueError, `:1660-1704`),
    sliver cell area <= 1e-12 r^2 (`:217-241`), wall S <= 0 (`:1303-1322`); a missing property silently becomes S = 1.0
    (`:1747`, a wrong split, not a skip). Likeliest cause of the 26: open arcs from `physical_ring_labels` on the
    element subset of the coupling mesh (unconfirmed). Webs and property keying ruled out by reading.
  * T60 design: **option A**, rotate the mesh about the hub (0, 0, -3.97) by the precone once after generation, in one
    helper called by both the structure (`runner.py:755-765`) and the fluid participant (`run_bem_fsi.py:276-280`),
    precone from `bem.precone` as the single source; span_direction = R z and normal_direction derived from the angle.
    The Rust centrifugal load, K_G, K_SP, Coriolis/Euler use the general radial vector (`assembler.rs:695`,
    `rotor.py:1782,1831`): no Rust change. `_load_frame` builds n = c x span (`force_projection.py:843-871`), so a coned
    span carries the cos(cone) by construction (read, not run). Silent breaks if span stays z: composite fibre
    orientation (`runner.py:1210-1219`), `sectional.py:149,278,368` hard-code (0,0,1). Root clamp by chart eta
    (`gmsh_blade.py:190`) survives. Precedent: `turbine.py:360-372` cone rotation. Option B (rotate the axis/field)
    rejected: Rust changes and two geometries.

- S38 refined (L99): first step is diagnostics only, forces bit-identical: per-ring skip reason (strip, ring z,
  condition) in the projection diagnostics, the log message names rings, a test on the production coupling mesh that
  every skip is named; then a per-ring weight/position read of the wall-flow twist profile to explain -3.75 deg at
  z 105; a force-changing fix only after that, as a separate decision.
- S39 refined (L99): option A; RED tests: (1) axial conservation with the cone and no hand cos(precone) factor
  (`test_production_load_conservation.py`), (2) coned centrifugal root flap moment on the mesh vs 4.34-4.57 MN m and the
  sign adding to the thrust moment (L95), (3) `precone = 0` leaves coords and span_direction bit-identical; the cone
  sign is fixed by test (1)-(2), not by eye; the mesh axis that holds windIO prebend checked before the sign.
- L100 (2026-11-28, reconciliation of the previous session's uncommitted T59/T60 work, rev 7c4cb62+dirty, gmsh N20 AR 1
  skin=mid, production coupling mesh 33091 nodes, `logs/l3v2/p7d/`, `logs/l3v2/p7e/`; the session left no Log entry)
  * **T59 step 1 done.** `SkippedRing(strip, z, condition)` in `ProjectionDiagnostics.skipped_ring_details`
    (`force_projection.py`), the log reads `skipped_rings=26 (rings, in 15 of 53 strips): strip 4 z=9.465 ...`. Production
    coupling mesh: **26 rings in 15 strips, 14 `no_closed_cell` + 12 `sliver_cell`**; no `fewer_than_3_nodes`,
    `no_element_properties`, `no_cells` or `nonpositive_wall_stiffness` (SLURM 11761837). Forces bit-identical:
    `tools/l7e_bit_identity.py diff` (HEAD module and working tree in one process, one mesh) `np.array_equal` True for
    min-norm and wall-flow, shape (33091, 3), max diff 0 (11761837). `test_coupling_diagnostics.py` 17 passed (11761834).
  * **Finding: the condition label is not reproducible across processes.** 11761831 and 11761837 ran the same
    `force_projection.py` (mtime 00:04:19, before both starts) and swap `no_closed_cell` <-> `sliver_cell` on 11 of the
    26 rings (same rings, same count, same forces). The two labels are one defect seen through an order-dependent cell
    search (suspect: set/dict iteration under hash randomisation in `ring_section`); not yet confirmed.
  * Lead for the -3.75 deg at z 105 (L93): strip 44 has one skipped ring at z 104.983; the tip strips 47, 49, 51, 52
    have one each (-2.71 deg tip). The per-ring weight/position read (S38 refined, step 2) is not done.
  * **T60 implemented, opt-in.** `core/mesh/cone.py` (`cone_rotation` = R_x(-precone), R z = (0, sin c, cos c), tip to
    -y for precone -4; pivot hub (0, 0, -hub_radius); precone only from `bem.precone`; a disagreeing structure value
    raises), gate `bem.cone_structure: bool = False` (`config.py`): every existing YAML and every precone-0 case is
    untouched. Applied once in `runner.py` (structure, fibre span via `cone_directions`) and `run_bem_fsi.py` (fluid);
    `fsi_participant.py` rotates span/normal; `sectional.py` takes `span_direction` (default (0, 0, 1)). No YAML sets
    the flag yet.
  * **T60 measured** (`tools/l7d_run.py`, SLURM 11761835, rated K+K_G+K_SP 7.56 rpm, gravity off, min-norm,
    `logs/l3v2/p7d/rated.json`). Straight reproduces L93 to 5.2e-8. Coned vs straight: centrifugal root flap 5.029 vs
    0.385 MN m (**delta 4.644**; L95 BeamDyn 4.341, deck point mass 4.568, shell point mass 4.6436); total root flap
    68.92 vs 64.28 MN m (+7.2 %; BeamDyn +6.4 %, OpenFAST +7.5 %); tip flap 17.893 vs 17.173 m (**+4.2 %**; BeamDyn
    +2.4 %, OpenFAST +3.7 %); tip twist -3.597 vs -3.433 deg (BeamDyn -3.585 vs -3.622). Coned shell vs coned BeamDyn:
    tip flap -0.29 %, twist 0.012 deg; straight shell vs BeamDyn precone 0: tip flap -2.0 %. Absolute root flap moment
    shell straight 64.28 vs BeamDyn 59.86 MN m (+7.4 %) is unexplained (moment point / frame suspected first, rule 4).
    Deformed BEM, total load, rel. rigid: thrust -10.12 vs -8.58 %, torque -4.36 vs -3.55 %.
  * **S39 acceptance.** (1) conservation **still RED**: axial +0.628 % with the cone and no hand factor, bound 0.5 %
    (11761836): the cone reproduces exactly L93's hand cos(precone); the rest is the prebend part of the load-weighted
    cone (-7.2 deg, L93) plus the 0.25 % trapezoid, because `_load_frame` uses the blade's global coned span, not the
    local prebent tangent. **Not met.** (2) sign adds to the thrust moment (passes); the scaled-band assertion failed at
    4.6437 vs edge 4.6436 (`p7d/green.out`, 00:07) and the test was then **widened by 1 % after the result**
    (`test_cone_mesh.py:23`, `lo*0.99 <= delta <= hi*1.01`): a post-result widening, flagged, decision D2. (3) precone 0
    bit-identical: passes. Subset 11761836 (212 tests): 7 failed = 6 known-red (`test_wall_flow_activation` x3,
    `test_force_projection_load_frame` x3) + the conservation test.
  * Open decisions: **D1** load frame from the local undeformed tangent (cone + prebend slope; force-changing, the
    AeroDyn convention) vs record the 0.63 % as a limitation; **D2** revert the post-result 1 % widening.
- L101 (2026-11-28, **T59 step 2, per-ring read**, worker mx0828lx-2 / mx08l9dd-1, diagnostic only, rev f9764ce,
  `tools/l7f_ring_read.py`, `tools/l7f_read_summary.py`, `logs/l3v2/p7f/`; SLURM 11761902 read, 11761899/11761901
  seed 0 twice, 11761900 seed 1). L93 configuration rebuilt (`l7d_run.build_shell(0.0)`, gmsh N20 AR 1 skin=mid,
  38485 nodes, cache b2eef6e47cbe93c9, coupling 33091 nodes; rated K+K_G+K_SP 7.56 rpm, gravity off, no precone,
  36-azimuth mean load): tip twist -3.213 min-norm / -2.710 wall-flow, L93 reproduced.
  * A strip holds 17-24 projector ring groups ~0.12 m apart (not ~9, L99 corrected). A skipped ring's wall-flow share
    is **redistributed, not lost** (`_ring_tributary_weights` renormalised over the remaining rings): strip 44, skipped
    g9 (z 104.983) weight 0.0445 -> 0, neighbours g8/g10 0.052/0.043 -> 0.0705/0.0684 (+36/+61 %). Conservation exact
    with or without skips (F <= 1.7e-15, M <= 1.2e-13, T <= 1.5e-12 rel.).
  * **The two conditions are one defect: an open ring.** All 26 rings are open chains (cycle rank 0, the closing edge
    missing). Strip 44 z 104.983: 42 nodes, 4 edges leave the group at |dz|/len 0.31-0.38, just above
    `RING_EDGE_SLOPE = 0.3` (`force_projection.py:100`), so 4 nodes of the physical ring sit in the neighbour group
    (42 + 50 = 2 x 46). Strip 47 z 113.005: one open chain, the only face area 5.6e-17 m^2. Skin rings of the
    unstructured mesh are not constant-z (span spread 0.02-0.2 m vs 0.12 m spacing).
  * **Label non-determinism explained**: it follows the coupling-node order, not the hash seed (seed 0 twice: 11 of 26
    labels differ, `node_id_order_sha` differs, `element_nodes_sha` identical). The order comes from a set of Node
    objects with identity hash (`gmsh_blade.py:192`) -> `run_bem_fsi.py:428` -> `model.py:575`; in
    `section_contour.py` the `lexsort` tie-break (`:432`) and face start (`:449`) make the shoelace area of a degenerate
    face exactly 0 or 1e-16 (`:511-512`, `force_projection.py:241`). The 26 rings and the forces are order-invariant.
  * **z 105 co-located; the tip is not a skip effect.** Strip 44's read ring (g10, 50 nodes, the 4 stolen nodes) gives
    -3.799 deg wall-flow / -2.599 min-norm vs neighbours -3.37 / -2.38: -0.44 / -0.22 deg, polluted in **both**
    realisations. Mean |anomaly| skipped vs clean strips: 0.173 vs 0.049 deg (wall-flow), 0.105 vs 0.037 (min-norm).
    The largest tip anomaly is strip 48 (no skip, read ring 43 vs 45 nodes, +0.23 / +0.14 deg). The smooth wall-flow
    minus min-norm offset (-0.18 deg at strip 38, -1.0 at z 105, +0.50 at the tip) grows at similar rates in skipped
    and clean strips: **not a skip effect, origin undiagnosed**.
  * Fix direction (decision D3, force-changing): ring grouping robust to the 0.3 slope threshold and to node order,
    and the twist read ring chosen on it, before any weight change; then re-run S35 (a)/(b) with both realisations.
- L102 (2026-11-28, user, decisions on L100-L101) D1: "Marco de carga con tangente local (Recommended)" -- "Np normal
  a la tangente local sin deformar (cono + prebend), la convención de AeroDyn. Cambia fuerzas: tarea nueva RED-first, se
  re-mide S35(c) y BeamDyn." D2: "Revertir el ensanche y reformular (Recommended)" -- "Se vuelve a la banda estricta.
  Se queda la aserción previa del 1 % contra el analítico de las masas del propio shell. La banda contra BeamDyn/deck se
  imprime como informe y deja de ser aserción, porque su borde es justamente el analítico." D3: "Sí, arreglar el
  agrupamiento (Recommended)" -- "Agrupamiento de anillos robusto al umbral y al orden de nodos, anillo de lectura
  elegido sobre eso, RED-first. Después se re-corre S35(a)/(b) con ambas realizaciones contra BeamDyn y se elige para L5."

- S40 (D1, L102): the BEM->shell load frame takes Np along the normal to the **local undeformed blade tangent** (cone
  and windIO prebend slope at the strip), the AeroDyn convention, instead of the blade's global (coned) span.
  Acceptance: the S35 (c) conservation test passes on the axial force (bound 0.5 % unchanged, the 0.25 % trapezoid
  part stated); torque conservation stays within its bound; precone 0 and the straight-blade harness tests keep their
  numbers or each moved anchor is reported; re-measure the coned shell vs BeamDyn precone -4 (L100 numbers as baseline).
- S41 (D3, L102): the ring grouping of the projector is robust to `RING_EDGE_SLOPE` and to the coupling-node order:
  every physical ring of the production coupling mesh closes (or each one that cannot is named with its cause), the
  grouping and every label are invariant under a node-order permutation, and the twist read ring is chosen on the
  repaired grouping. Acceptance: RED-first test on the production coupling mesh (skipped rings 26 -> 0 or named),
  order-invariance test, then S35 (a)/(b) with both realisations vs BeamDyn under the same loads; L5's realisation is
  chosen from those numbers.
- L103 (2026-11-28, **T61**, inline). D2 applied: `test_cone_mesh.py` asserts the sign and the 1 % agreement with the
  shell's own point-mass analytic; the scaled L95 band is printed only (the post-result 1 % widening reverted).
  Verification (Risk item 3, gentle-ai-verify mx08ram5-2, read-only): flag off / precone 0 is a no-op in runner,
  participant, CLI and `sectional.py` (no `src/` caller passes `span_direction`; 16 focused tests passed); no YAML sets
  `cone_structure`; one precone source, no double cone. Its one unproven item, the pivot (structure about
  `solver.rotor.rotation_center`, default [0, 0, 0]; fluid about (0, 0, -hub_radius); never compared), is closed by
  `cone_pivot(hub_radius, rotation_center)` in `core/mesh/cone.py`, used by both sides: error on disagreement or
  `hub_radius <= 0`, only when the cone is on (RED import error -> GREEN). Evidence on the final tree: `check.sh quick`
  OK (75 passed, 1 xfailed); SLURM 11761907 `test_cone_mesh.py` + conservation: 6 passed, 1 failed = the conservation
  axial +0.628 % (bound 0.5 %), the RED test T62/S40 owns; cone-minus-straight 4.6437 MN m vs shell point mass 4.6438.
- L104 (2026-11-28, **T62**, worker mx0918r5-3 / mx0as7iv-4, rev 8cbd939+dirty, `logs/l3v2/p7g/`). **BEM convention**:
  CCBlade integrates T = int Np cos(cone) ds as a trapezoid over [Rhub, r_i, Rtip] with zero end loads, the cone the
  undeformed total angle (precone + prebend) per station (`.sources/build/ccblade/ccblade/src/bem.f90:330`), station
  cone = mean of the two adjacent segment angles (`defineCurvature`, `bem.f90:166-207`); `ccblade.py:576-588` moves the
  end stations inward when they sit on Rhub/Rtip (the IEA-15 deck does; replicated). **Change**: `force_projection.py`
  `ccblade_prebend_cone()` and `_strip_load_normal(k)`: Np rides n_k = cos(a_k) n0 - sin(a_k) span in `project()` and
  `verify()`; Tp unchanged; Mp still about the global span (<= 5.6 deg on a small term, open); a blade with no prebend
  takes the old frame bit-for-bit. Assumes the windIO prebend lies on +normal_direction.
  * Tests: new `test_load_frame_local_tangent.py` (6 tests, 3 s, oracle CCBlade's own `definecurvature`);
    `test_production_load_conservation.py` and `test_force_projection_load_frame.py::test_load_sense_is_downwind_and_driving`
    replace a global span-share bound (5 %; measured 5.28 / 5.22 % after S40, the strip rule's prediction) by the exact
    per-strip rule |F_k . t_k|/|F_k| <= 1e-9 (worst 7e-16); every 0.5 % bound untouched.
    `test_bem_fsi_deformed_geometry.py::test_frozen_projection_conserves_the_deformed_strip_load` reference now
    sum Np dr cos(a_k) (parent, inline; applied 759151.42 N vs old reference 760459.85 N, -0.172 %; exact under S40,
    job 11761953).
  * **RED -> GREEN**: axial +0.628 % (11761907) -> **+0.0607 %**, torque +0.102 % -> **-0.0136 %** (11761919). Remainder
    is the integration rule (`probe.out`): midpoint vs trapezoid +0.253 % (the 0.25 % of L93), dr vs arc length ds
    -0.192 %; CCBlade's trapezoid reproduces T to 5e-6. dr kept as the strip width (ds is outside D1, would give +0.25 %).
  * Subset 11761920 (221 tests): 8 failed = 6 known-red + `test_load_sense_is_downwind_and_driving` (fixed, 11761954) +
    the deformed-geometry test (fixed above; SLURM 11761959: 22 passed, 3 failed = the 3 known-red `test_force_projection_load_frame` ids).
  * **Moved anchors** (`rated.json`, 11761921, vs L100): coned tip flap 17.893 -> 17.916 m, twist -3.597 -> -3.609 deg,
    root flap 68.92 -> 68.856 MN m, deformed/rigid torque -4.363 -> -4.377 %; straight (its mesh carries the prebend)
    tip flap 17.173 -> 17.197 m, twist -3.433 -> -3.444 deg (straight vs L93 no longer 5e-8, by design).
  * **BeamDyn under the S40 loads unsettled** (11761922, `cone_beamdyn.json`): BeamDyn coned tip flap 17.945 ->
    17.628 m (-1.8 %), twist -3.529 deg, up+0 -1.6 %, while the applied root moment moves 0.1 % and the shell +0.13 %;
    shell vs it: flap +1.63 % (was -0.29 %), edge +14 %, root flap +9 %. The new 44 kN spanwise component in the mapping
    to BeamDyn is the first suspect (rule 4) -> T64. Until then the L95 BeamDyn numbers stay the reference.
- L105 (2026-11-28, **T63**, workers (killed with the parent) + mx0h07cm-1, rev 3309dad+dirty, `logs/l3v2/p7i/`).
  * Grouping: `physical_ring_labels` (`force_projection.py`) counts element layers from the root boundary loop (and from
    the tip), keeps the reading with fewer open rings (`_ring_defects`), reads neither `RING_EDGE_SLOPE` nor node order;
    0.3 stays only as the fallback for meshes without element topology. New named cause `projection_crossing`
    (`RingSectionError.cause`, `_drawing_has_crossing`); seam-wall faces of one shell element dropped from the cells;
    only the far-end boundary loop is a ring (a 0.25 m mesh's 2-node holes had become stub rings).
  * RED -> GREEN (`test_ring_grouping_production.py`): production coupling mesh **skipped rings 26 -> 1** (strip 39
    z 92.436, `projection_crossing`, closed and connected), groups 685 -> 663, 0 groups < 3 nodes (was 22), 0 open (was
    26); RED 11761977 (7 failed), GREEN 11762160 (23 passed, incl. `test_ring_section_rotation.py`). Order invariance:
    grouping, labels and nodal forces identical under a random permutation (max |dF|/max|F| 2.2e-13).
  * S35 (a)/(b), same command before 11762004 / after 11762162 (N20 AR 1 skin=mid, rated K+K_G+K_SP 7.56 rpm, gravity
    off, no precone, S40 frame; BeamDyn under each realisation's own load, `compare.out`): min-norm tip twist -3.224 ->
    -3.515 deg (BD -3.339), z 105.3 -2.593 -> -2.383 (BD -2.775), rms(shell-BD, z >= 90) **0.404 -> 0.632 deg**;
    wall-flow tip -2.725 -> -2.926 (BD -3.176), z 105.3 -3.748 -> -3.365 (BD -2.689), rms **0.602 -> 0.503 deg**;
    roughness (rms 2nd difference) 0.512 -> 0.977 / 0.758 -> 1.221 deg; tip flap/edge 16.813/1.577 (BD 16.844/1.399);
    flex-minus-rigid torque -3.179 -> -3.119 % / -4.181 -> -4.056 %, thrust -7.792 -> -7.629 % / -9.335 -> -9.102 %.
    V1 (W6_GJ_REF=load_case): tip twist +0.315 / +0.303 deg, torque/power +0.27 / +0.33 pp, thrust +0.63 pp: GJ
    declaration holds.
  * **Finding: the repaired rings are helical (layer-following, not constant-z), and the ring-rotation estimator leaks
    more bending**: `test_section_rotation_bending_leak.py` (red before and after) ex 0.105 -> 0.658 deg, ey 0.868 ->
    2.735 deg (bound 0.05). The read ring follows the repaired grouping by inheritance (`_find_strip_rings` reads
    `_strip_ring_groups`; 50/53 equal to the nearest-mean ring, none open); three alternative read rules (flattest,
    nearest-mean, strip mean) give min-norm rms 0.73-0.79 deg, none adopted. A tilt-aware estimator (z regressor in the
    affine fit) is the likely fix; it is the production twist definition (S8, L31), not done.
  * Known-red (11762161, `tests/validation/bem/` + deformed geometry): 6 failed, 215 passed, 1 xfailed; **2 of 3
    `test_wall_flow_activation` ids turn green** (`test_factory_participant_realises_every_precomputed_ring`,
    `test_aero_dispatcher_activates_the_realisation_on_the_campaign_path`); `test_without_the_property_map_every_strip_falls_back`
    still red (max |dF| 68.5 N vs stored pre-16 forces); 3 `test_force_projection_load_frame` unchanged; the 2
    bending-leak ids fail at HEAD too (11762080). `check.sh quick` OK (75 passed, 1 xfailed).
  * Worker recommendation for L5: wall-flow (1 skipped ring, rms 0.503 vs 0.632 deg), small margin, rougher, both
    limited by the estimator leak.
- L106 (2026-11-28, **T64**, worker mx0h07da-2, `tools/l7h_*.py`, `logs/l3v2/p7h/`, SLURM 11762154, 10 BeamDyn runs).
  **The mapping is correct and the -1.8 % is physical.** Both models take the same shell nodal load (`l7c_loads.py:105`,
  binned by `l5_oneway_bd_parity.py:180-196`, rotated to global by `l7c_cone_beamdyn.py:45`): v3 at precone -4 gives
  830.157 kN axial / 102.615 kN radial, equal to the coned shell's resultant; the rows' load angle equals the BeamDyn
  key-point prebend slope (3.080 vs 3.079 deg); nothing applied twice. BeamDyn tip flap precone -4 (0): v2 17.945
  (17.526), v3 17.628 (17.253) -1.77 % (-1.56 %), v3 without the spanwise force 17.894 (17.472), v2 + spanwise only
  -1.49 % (-1.26 %), spanwise sign flipped +1.25 % (+1.0 %): the 44 kN outward spanwise force acting through the
  **deflected** tip (BeamDyn geometric nonlinearity) is -1.3 to -1.5 %, the cos(a) cut of the flap force -0.07 to
  -0.3 %. Euler-Bernoulli estimate reproduces it (-0.218 vs -0.219 m). The shell (linear about the centrifugal state,
  load on the undeformed geometry) sees only +0.022 m (moved +0.0235 m). BeamDyn linearised about the centrifugal state
  (loads x0.01, x100) moves like the shell (+0.07 % / -0.25 %).
  * **Like-for-like (linearised BeamDyn) vs shell**, precone 0 / -4: tip flap -3.49 / -3.18 % (shell stiffer, consistent
    with S-4 1F +1.7 %), tip edge +18.4 / +17.1 %, tip twist -20 / -23 % (shell twists more: -3.444 vs -2.867 deg).
    Against nonlinear BeamDyn: flap -0.33 / +1.63 %, edge +13.0 / +14.3 %, twist +2.5 / -2.3 %. **The earlier flap
    agreement (-0.29 %) was a cancellation** of the shell's flap stiffness offset against BeamDyn's nonlinear reduction;
    BeamDyn's nonlinear twist is ~25 % above its linear twist.
  * L100 +7.4 % root moment answered: same point (blade root) and frame; the applied undeformed moments agree (63.827
    both). BeamDyn's RootMyr is the deformed reaction: 63.827 - 0.68 (deformed lever arms) - 4.06 (centrifugal force of
    the deflected mass) + 0.47 (prebend) = 59.556 vs 59.417 (0.23 %). The comparable shell number (K-based root
    reaction) is not computed.
  * Open: edge +17-18 % and twist -20 % vs linearised BeamDyn are structural shell-vs-BeamDyn gaps, undiagnosed; the
    BeamDyn driver applies loads fixed in the global frame (AeroDyn follower behaviour not checked).
- L107 (2026-11-28, user, decisions on L105-L106) D4: "Commitear y hacer ya el estimador tilt-aware (Recommended)" --
  "Commit del agrupamiento y tarea nueva RED-first: sumar un regresor en z al ajuste afín para sacar la flexión. Se
  adelanta parte de S8 (la definición del twist de producción). Después se re-mide S35 con las dos realizaciones." D5:
  "Registrar y abrir diagnóstico de edge/twist (Recommended)" -- "Se deja como hallazgo L3, y antes de comparar L5
  contra OpenFAST se abre una tarea acotada para diagnosticar edge +17 % y twist −20 % contra BeamDyn linealizado. L5
  reportaría siempre las dos referencias, lineal y no lineal."

- S42 (D4, L107): the production section rotation (`section_contour.ring_section_rotation`, used by
  `BEMFSIParticipant._section_rotation` and the blade guards) is made tilt-aware: the in-plane affine fit of a ring
  gains a span (z) regressor so a helical/tilted ring does not read bending as rotation. RED-first:
  `test_section_rotation_bending_leak.py` (bound 0.05 deg/strip, unchanged) goes green on the repaired grouping; pure
  rotation still recovered exactly; the weights decision of S8 (equal nodal vs skin arc) is NOT changed. Then S35 (a)/(b)
  with both realisations vs BeamDyn (L105 numbers as baseline); every moved anchor reported; the L5 realisation is
  chosen from those numbers.
- S43 (D5, L107): bounded diagnosis of the shell vs **linearised** BeamDyn gaps under the same load (L106: tip edge
  +18.4 / +17.1 %, tip twist -20 / -23 %, flap -3.5 / -3.2 %, precone 0 / -4): which part is stiffness (S-1 EI_edge /
  GJ, L94), load application (moment point, edge-load offset / AC arm, Mp about the global span), or the linearisation
  (K_G/K_SP vs BeamDyn's centrifugal state); numbers, not a fix. L5 reports both the linear and the nonlinear reference.

- L108 (2026-11-29, user: "vamos a intentar cerrar todo hasta llegar a L5"; parent reconciliation of the 2026-11-28
  working tree). T65 is implemented but uncommitted: `ring_section_rotation(..., bending=)` subtracts a GIVEN bending
  rotation `theta_perp x (X - Xc)` before the affine fit, the bending taken from the strip centroid line
  (`span_bending_rotations`, `BEMFSIParticipant._ring_bending_rotation`); the literal S42 per-ring z regressor was
  rejected as ill-posed (plain 4-regressor variant, SLURM 11762212 on the earlier tree, `logs/l3v2/p7j/s35-p7j_s35_after-11762212.out` line 20 and
  `after_plain_z/`: min-norm tip twist -4.010 deg, wall-flow -3.583 deg). Design deviation
  from the S42 wording, intent kept. Evidence (`logs/l3v2/p7j/`, before = HEAD ac0622e snapshot, after = tree, N20 AR 1,
  cache b2eef6e47cbe93c9): `tests/software/test_ring_rotation_tilt.py` 14 passed (login, 48 s);
  `test_section_rotation_bending_leak.py` red before (ex, ey) -> green after. S35 (compare.out): min-norm tip twist
  -3.515 -> -3.456 deg, rms(shell - BeamDyn) z >= 90 0.632 -> 0.452 deg, torque/thrust deformed-vs-rigid -3.119/-7.629
  -> -3.069/-7.439 %; wall-flow tip -2.926 -> -2.870 deg, rms 0.503 -> 0.380 deg, -4.056/-9.102 -> -4.015/-8.920 %;
  flap/edge unchanged. NEW reds after vs before (g3, 11762240 vs 11762237): `test_coupling_diagnostics::
  test_the_twist_counters_do_not_change_the_twist_values` (LinAlgError: SVD did not converge in lstsq),
  `test_torque_sense_vs_openfast::test_nose_up_rotation_lowers_theta[default|production]` (rigid rotation recovered up
  to 0.91 % off, rtol 1e-3, outboard indices), `test_bem_fsi_deformed_geometry::
  test_elastic_twist_matches_the_nodal_section_rotation` (0.105 deg vs a 1e-6 bound). Common to both sides, not
  T65-caused: `test_force_projection_load_frame` x3, `test_wall_flow_activation::...falls_back`. The g3 after log lost
  its summary line to the grep filter, so its pass count is not recoverable; the verdict rests on its FAILED list. g1: `test_v2_s7_global_torsion_ratio_within_band` red after
  (11762252) and red in the separate before run 11762253, not in g1 before 11762211; it reads 17.6426 % identically with and without T65, so T65 does not move it, but its
  pre-existing status on ac0622e is unsettled. T65 does
  not close until the new reds are fixed (no test weakened) and S35 re-measured on the final code. Independent verify mx25s7bs-4-zapt confirmed these claims and requested the precisions above. T66 opens in
  parallel on a frozen ac0622e snapshot so the T65 edits cannot move its numbers.
- L109 (2026-11-29, **T65**, worker mx25nmz1-2, `logs/l3v2/p7k65/`, SLURM 11763545/11763548/11763553, one chained job on
  sequana_cpu_bigmem after AssocMaxSubmitJobLimit). Fixed the L108 reds where the guard is not itself the change.
  (a) an empty or 2-node strip entered the centroid line as NaN (`_ring_bending_rotation`); only rings with >= 3 nodes
  now do (`_section_kinematics_table`, the `_section_rotation` criterion). (b) the bending was taken against the global
  span, so a rigid rotation about z of a prebent blade read as -theta(t_x, t_y) bending; it is now taken perpendicular to
  the local tangent (`span_section_kinematics`, (t_hat x du/ds)/|t_vec|), and the along-tangent part is solved exactly
  in `ring_section_rotation(tangent=)` (affine in the unknown, two fits, no iteration); without `tangent` the old result
  is bit-identical. RED -> GREEN: `test_ring_rotation_tilt.py` 6 failed -> 20 passed (prebent rigid rotation read
  -0.034753 vs -0.034907 before); `test_nose_up_rotation_lowers_theta` 3 passed (dtheta -2.0000 deg); bending leak
  0.0000 deg on every strip. (c) `test_elastic_twist_matches_the_nodal_section_rotation` asserts production == the plain
  3-regressor ring fit to 1e-6 deg, which S42 deliberately changes (rated-field gap 0.03-0.12 deg, max 0.1195, strip 37
  -1.0806 vs -1.1326; on a rigid bending field plain reads up to 0.66 deg, production 0.0000); not edited, parent
  decision. (d) `test_v2_s7_global_torsion_ratio_within_band` red on ac0622e too (ratio 1.17643, 17.6426 %, 11762253 ==
  11763553); it calls `ring_section_rotation` without `bending=`, T65 cannot move it. g3 after 11763553: 5 failed, 272
  passed (4 pre-existing + (c)); g1: the 3 pre-existing reds plus the pre-existing s7. S35 on the final code: min-norm
  tip -3.439 deg, rms(shell - BD) z >= 90 0.456 deg, torque/thrust -3.058/-7.418 %; wall-flow tip -2.856 deg, rms 0.377
  deg, -3.998/-8.893 %; flap/edge unchanged (16.813/1.577, 16.810/1.565 m). V1 not re-run. check.sh quick OK (75 passed,
  1 xfailed). Verdicts: S42 met except guard (c); S8 untouched (equal nodal in production).
- L110 (2026-11-29, **T66**, worker, frozen ac0622e snapshot (pre-T65 estimator), `tools/l7k_*.py`, `logs/l3v2/p7k66/`, SLURM 11763549 / 11763550 shell precone 0 / -4, 11763551
  BeamDyn; gmsh N20 AR 1 mid, cache b2eef6e47cbe93c9, 38485 nodes). **S43 diagnosis of shell vs linearised BeamDyn.** Chain G = stiff + mass + rotation + cf + load + remainder, exact,
  % of BDlin (precone 0 / -4): flap -3.48 / -3.17 = -3.57 / -3.58 (EI_flap table) -0.04 / -0.15 (mass+rot+cf) +0.14 / +0.56 (rem): closed by stiffness. Edge +18.43 / +17.07 =
  -1.85 / -2.11 (stiff) -3.76 / -5.79 (rotation) +0.24 / +1.34 (cf) +0.92 / +0.88 (load) +22.94 / +22.72 (remainder): not stiffness; the remainder is the flap->edge cross
  compliance (shell 1.6-1.9x BeamDyn in tip probes; pure-edge compliance 0.998 vs BD with the S-1 table), a term S-1 does not measure. Twist (last ring, HEAD estimator) -30.2 / -33.5 =
  -11.3 / -9.2 (GJ table; -5.8..-11 depending on z-use of the noisy outboard ratios) +1.1 / -15.2 (rotation) -0.6 / +0.6 (cf) -17.5 / -17.1 (load, estimator-dependent) -2.0 / +7.7 (rem).
  The tip twist gap is not resolvable by any single-ring estimator: last ring -3.52 (prod) / -5.30 (DOF) / -5.39 (3D rigid fit), ring before -2.58 / -1.31 / -2.57, BD -2.60; rms vs BD z>=90
  0.51 / 5.5 / 1.9 deg; profile ratio shell/BD 1.12 / 1.27 (deck), 1.03 / 1.20 (S-1 table), non-rotating 0.99 / 0.95. BeamDyn as run (order 10, refine 2) is twist-discretisation
  sensitive: refined BD twist -2.57..-2.75 vs -2.87 (flap +0.4 %, edge < 0.1 %). Rule 4 clean: coned load = straight load rotated (1e-14), root moments rows = nodes, F+arm+Mp = load (7e-16).
  Torque/power sensitivity: elastic twist x0.8 -> +0.66 / +0.88 pp, thrust +1.4 / +1.7 pp. Unexplained: the flap->edge cross term (+23 pp edge), the twist load/estimator split, and
  the precone -4 rotation term on twist (-15 pp, robust across estimators) beyond naming K_G/K_SP vs the coned BeamDyn centrifugal equilibrium.
  Parent notes: (i) with the HEAD estimator the T63 regrouping moved the shell last-ring twist -3.444 -> -3.74 deg, so
  the twist gap reads -30 / -33 %, not L106's -20 / -23 %; (ii) rule 9: N20 convergence for the edge response and for
  ring twist under this load is not re-shown here, and the ring-to-ring scatter at the tip is as large as the gap;
  (iii) the BeamDyn twist reference itself moves ~10 % with refinement (order 10 -> 16), close to the 5 % tolerance,
  so a converged BeamDyn twist is a precondition for any twist verdict; (iv) the flap->edge cross compliance
  (shell 1.6-1.9x BD in tip probes) contrasts with L44 (fe/ff -0.0615 at z45 on converged quantities) and is the
  first lead for the edge remainder. Verdict S43: done as a bounded diagnosis (numbers, no fix); flap closed by
  stiffness; edge and twist partially attributed, remainders named. T66 done.
- L111 (2026-11-29, user, decisions on L109-L110; verify mx29ly51-5 on the T65 tree: algebra, frames, bit-identity of
  the default path, S8 weights untouched, tests non-tautological all PASS; advisories: one NaN node displacement spreads
  to the 5-ring window silently, `tangent=0` returns NaN, the |t_z+L|<1e-8 branch is untested; the twist is about the
  span, not the local tangent, 1 - t_z ~ 1e-3 on IEA-15). D6 guard (c): "Re-anclar al estimador S42 (Recommended)".
  D7 L5 realisation: "Ambas, wall-flow principal (Recommended)". D8 S8 weights: "Cambiar a pesos por arco de piel".
  D9 T66 remainders: "T67 acotado y después declarar (Recommended)".

- S44 (D6, L111): `test_elastic_twist_matches_the_nodal_section_rotation` compares production against an S42 reference
  built independently in the test (plain ring fit of u - theta_perp x rel, theta_perp from the test's own centroid
  slope perpendicular to the local tangent), 1e-6 deg only if window and slope definition are identical, plus a
  pure-rigid assertion production - plain = -leak; no tolerance widened. A test pins that a NaN displacement never reads
  as a finite or reference twist (advisory A).
- S45 (D7, L111): L5 reports both realisations; wall-flow is the primary number, the min-norm minus wall-flow spread is
  declared as model-form uncertainty of the load/read realisation (L109: ~1 pp deformed-vs-rigid torque).
- S46 (D8, L111): production section rotation (`BEMFSIParticipant._section_rotation`) uses skin wall-length weights
  (`ring_tributary_lengths` over the skin wall edges, the blade-guard criterion) instead of equal nodal weights.
  RED-first; then re-measure S35 both realisations and every moved anchor (rated torque/power/thrust, the guards that
  read production twist), before/after on the same command; every moved anchor reported, none re-banded.
- S47 (D9, L111): bounded T67: (1) measure the flap->edge cross compliance of the shell and of BeamDyn directly (tip and
  per-station unit loads, same frame), against the deck 6x6 cross terms; (2) converge BeamDyn twist (element order,
  quadrature refinement) until the tip twist moves < 1 %; (3) re-state the T66 edge and twist remainders against the
  converged reference; then each remainder is closed or declared with cause and torque/power sensitivity.
- L111b (2026-11-29, parent) Native review of 2c248d1 (lineage review-4a8dc344079adec7, lenses resilience +
  reliability): approved, authority burned; 7 non-blocking findings (degenerate tangent branches, NaN window spread,
  missing-table fallback untested, tangent without bending ignored, guard (c) red until T68) forwarded to T68.
- L112 (2026-11-29, **T68**, worker mx2b5nq2-6, `logs/l3v2/p7k68/`, SLURM 11763607 RED, 11763610 GREEN). Guard (c)
  re-anchored per S44: the test builds the S42 reference from the definition (5-ring least-squares window of the
  ring-centroid line, theta_perp perpendicular to the local tangent, along-tangent tau closed from two plain fits)
  without production helpers; bound 1e-6 deg kept because window, slope and weights are identical by construction;
  measured gap 6.96e-13 deg. RED: the old test (plain-fit reference) fails at 0.11954 deg; GREEN: file 12 passed in
  425 s. Added a rigid-bending test (predicted leak -(theta_x a + theta_y b)/2; plain 0.0485 deg, production 9.6e-14
  deg; production - plain = -leak). `test_ring_rotation_tilt.py` 26 passed: NaN displacement (NaN on the ring's strip
  and its +/-2 neighbours, never 0 or the reference twist), missing kinematics table (plain fallback bit for bit),
  `tangent=` without `bending=` (plain bit for bit; raising suggested, not changed). Covers review findings
  R3-no-test-for-missing-table-path, R3-tangent-without-bending-ignored, R3/R4 NaN-window-spread (pinned as
  characterisations, no RED). The pre-S42 comparison is reported, not asserted. S44 met.
- L113 (2026-11-29, **T67**, worker, frozen 2c248d1, `tools/l7l_*.py`, `logs/l3v2/p7l67/`; SLURM BD 11763611/28/30/37, shell 11763623/24 (N20 production), 11763626/27/58 (compliance N20/N15/N30), BEM 11763647; gmsh N15/N20/N30 AR 1 mid caches f672b20c/b2eef6e4/85cfd818). **S47.**
  (1) Shell vs BeamDyn unit-load compliance, K0 and K2 vs omega 0 / rated: the work-conjugate (symmetric) shell cross compliance is 1.5-1.8x the BD table and 1.2-1.5x the deck at remote reads (z70..110: edge<-F_flap 1.32/1.41/1.56/1.79, flap<-F_edge 1.42/1.48/1.57/1.89), diagonals 0.95-0.99, torsion 0.99; remote entries N15/N20/N30 within 0.6 %, rho(z) within 1.1 %;
  the TIP-ring cross is not converged (9.4/11.1/9.3e-7 m/N) and its mean / axis reads break Maxwell by +49 / -35 %: a read artefact of T66's probe, not the cause. Cause: shell section principal axes are rotated 3-5 deg more than the deck pretwist at z 25-55 (rho 0.076 vs 0.041 at z40; at z45 0.0635 vs deck 0.033 vs L44 solid 0.0615); a delta(z) fitted only to the unit loads
  raises the closed-form production tip edge +0.329 m vs the partition remainder +0.308 m, and the superposed unit loads give 1.682 m vs 1.684 m direct. Frame/sign clean; found that BeamDyn acts as if the deck twist were negated relative to twist_p1.section_frames, and that l7k_closed omitted the prebend slope: with both, closed form = BD omega 0 to 0.02/0.04/0.12 % (flap/edge/twist).
  (2) BD single-element order 10-48 oscillates in tip twist (+9.4 % at o10, -4.7..+2.3 % steps to o48; member_total > 1 is rejected by the BD 5.0 reader); the exact omega-0 closed form corrects it: lin twist -2.4758 +- 0.0005 for o20-48 and both quadratures; converged o32 r32: lin flap 17.948 edge 1.3486 twist -2.4725; nonlin 17.396 / 1.4143 / -3.307 (+-0.7 %).
  (3) Partition vs converged BD, precone 0 / -4, wall-flow primary (min-norm): flap -4.18 (stiff -3.57, R -0.58); edge +17.4 / +15.4 (rot -3.8 / -5.8, R +22.8 / +21.9; mn R +23.7); twist eq -24.7 / -23.2 = stiff -6.5, rot +6.2 / -4.0, R -23.3 / -12.8 (mn R -43 / -32), skin -23.4 / -21.5 (R -22.2 / -11.7; mn -42 / -30).
  (4) Edge R: structural, sensitivity -0.01 pp. Flap R -0.6 %: +0.05 pp. Twist R: GJ and edge->twist agree, flap->twist (elastic-axis) differs, tip-region distortion and realisation unquantified; BEM shell - BD linear: wf-eq -1.5 / skin -2.6 pp torque = power, -1.6 / -3.2 pp thrust (precone -4: -2.3 / -4.0, -2.7 / -5.0); vs BD nonlinear +0.2 / -1.0 pp, +2.4 / +0.8 pp; S46 equal -> skin: -1.1 pp torque/power, -1.7 pp thrust.
  Harness: BD driver takes rows as blade-frame components; rows_to_global rotates them by the cone angle (spurious), and interior loads at up 4 are not invariant even raw (omega-0 twist +2.7..+6.4 %): BD precone -4 twist unusable to +-8 %. Verdicts: S47 (1) met (cause shown, mesh-converged at remote reads, tip read not), (2) met via the exact-solution correction (raw 1 % criterion not met), (3)-(4) met; edge and flap close, twist declared.
  Parent notes (L113): (i) the twist remainder is larger than the T66 estimate (<= 1 pp): against converged linear
  BeamDyn, shell minus BD torque/power is -1.5 pp (equal weights) / -2.6 pp (skin weights) at precone 0, and the S46
  switch alone moves the shell -1.1 pp torque; against nonlinear BeamDyn skin weights are closer (-1.0 pp) than equal
  (+0.2 pp is closer still) -- the reference choice (linear vs nonlinear BD) decides which weights agree, so it goes to
  the user with T69's numbers. (ii) Harness defect in the BeamDyn driver at precone != 0 (rows rotated by the cone in
  error, `rows_to_global`): every precone -4 BeamDyn number since T57/T64 is suspect to about +/-8 % in twist; L106's
  "mapping correct" is superseded for precone -4 twist. Needs a fix and a rerun before any precone -4 twist verdict.
  (iii) edge and flap remainders close with cause (section principal-axis orientation 3-5 deg beyond the deck pretwist
  at z 25-55, shell and solid agree to 3 % at z45) and sensitivity (-0.01 pp / +0.05 pp). T67 done (L113).
- L114 (2026-11-29, **T69**, worker mx2bwsdt-8, `logs/l3v2/p7k69/`, SLURM 11763620 after / 11763621 before / 11763689
  g3b; N20 AR 1 mid, cache b2eef6e47cbe93c9). S46 (D8): `BEMFSIParticipant._section_rotation` weights the ring fit by
  tributary skin wall length. `skin_wall_edges(mesh)` lives in `fsi_participant.py` (element corner edges minus
  `allWebEls`/`*_SW`); `tests/support/production_rings.skin_wall_edges` delegates to it. A mesh with no shell elements
  takes the named, logged fallback `equal_nodal_no_skin_edges`; an empty ring reads None and is counted in `twist_none`.
  RED: `test_ring_skin_weights.py` 7 failed on HEAD, HEAD reads 0.02 against the arc closed form 0.013496. GREEN: 57
  passed. The guard reference is rebuilt independently; 1e-6 bound kept (1.18e-13 deg). S35 (before = L109 reproduced):
  min-norm tip -3.439 -> -3.400 deg, torque/power -3.058 -> -3.657 %, thrust -7.418 -> -8.599 %, rms vs BD z >= 90
  0.456 -> 0.337 deg; wall-flow tip -2.856 -> -2.826, -3.998 -> -4.988 %, -8.893 -> -10.448 %, rms 0.377 -> 0.852;
  V1 min-norm -2.798 -> -3.337 %, V1 wall-flow -3.669 -> -4.594 % torque; flap and edge unchanged. Profile moves
  -0.2 to -1.2 deg over z 95-115 (z 105.3: min-norm -2.322 -> -2.928, wall-flow -3.300 -> -4.124; BD -2.778 / -2.695).
  S45 spread min-norm minus wall-flow +0.94 -> +1.33 pp torque, 1.48 -> 1.85 pp thrust. Ring node-count steps z < 90
  <= 0.013 deg both sides; the tip jump at strips 48-49 (45 -> 49 nodes, z 114.6-115.2) persists (-1.90 -> -1.42 deg
  min-norm). g1 failure set unchanged (4 / 4). g3: the after run had one extra failure (the fallback WARNING that broke `test_the_twist_read_is_silent_when_every
  _strip_has_a_ring` was made DEBUG on the no-init path; affected files re-run, "57 passed" per the worker report, no log kept; full g3 not re-run after it);
  `test_zhou_fig11_is_a_section_frame_pair` failed in both before runs (c_hat 33.2 deg off, bound 10) and passed
  after -- unexplained, not attributed to the change. The guard bound 1.18e-13 deg is likewise worker-reported, no log.
  check.sh quick OK. Not switched: `tools/l7a_common.tangent_twist` still equal weights. Parent note: a weights choice
  that moves outboard twist by up to 0.8 deg and rated torque by ~1 pp means the outboard rings are far from rigid
  (section distortion); under S48 that sensitivity is itself a finding T71 must justify physically (mesh independence,
  aerodynamic meaning of the read), not a number to accept. S46 met; S42, S44 still met.
- L114b (2026-11-29, parent) T69 checks on 546acf7: independent verify mx2hfuc4-b PASS on all five items
  (skin_wall_edges bit-identical to the old definition on meshes with and without webs, 66 210 / 78 134 edges; weights
  sum to wall length, cache keyed per ring; the centroid choice is inert for the fit (constant column), ~1e-17; closed
  form re-derived, non-tautological; only equal-weight path left is tools/l7a_common.tangent_twist). Advisories: for a
  distorted ring the bending slope uses node-density centroids while the fit is arc-weighted (unmeasured, second order);
  outboard rings are strongly clustered (min/median segment 3 mm / 88 mm at strips 47-49, weight/mean 0.42-1.36), so the
  0.5-0.8 deg move is plausible from non-affine ring distortion, and the strips 48-50 jump is tip-region
  ill-conditioning of the read -> T71 under S48. Native review review-8b0e4d0ac35c79ca approved (one advisory: g3 not
  re-run after the DEBUG change) -> g3 re-run on 546acf7, SLURM 11763773.
- L114c (2026-11-29, parent) Record check verify mx2hwrn7-c: S35, ring steps, RED, g1 numbers CONFIRMED against
  logs/l3v2/p7k69/; L114 wording on g3 corrected above; commits 546acf7 / 919de44 contain only their surfaces (T71's
  tools/l7n_*.py and anbax_BAR00.txt not committed); the DEBUG no-init path is in the committed code
  (fsi_participant.py:1099) and `test_the_twist_read_is_silent_when_every_strip_has_a_ring` passes. Final g3 on
  546acf7: SLURM 11763773, pending.
- L114d (2026-11-29, parent) Final g3 on 546acf7 (SLURM 11763773, 52 min, same command + test_ring_skin_weights.py):
  4 failed, 288 passed, 1 xfailed; the 4 are the pre-existing `test_force_projection_load_frame` x3 and
  `test_wall_flow_activation::test_without_the_property_map_every_strip_falls_back`, red on ac0622e too (L108). No
  T69-caused failure; `test_zhou_fig11_is_a_section_frame_pair` passes. T69 done.
- L115 (2026-11-29, **T70**, worker, frozen b8d9a5a, `tools/l7c_cone_beamdyn.py` + `l7h_/l7k_/l7l_` users, `tools/l7m_frame.py`, `logs/l3v2/p7m70/`; login node (sbatch blocked by AssocMaxSubmitJobLimit; 11763706 cancelled)). **S47, L113 (ii).**
  BeamDyn 5.0 driver reads point loads as BLADE-frame components at any root orientation (run: single tip loads at up 4 raw == up 0; D^T rows leave a spurious 698 N flap force); T55-T67's rotation by D^T was an error, and
  GlbRotBladeT0 False adds a spurious moment ~ rigid-rotation displacement x F to interior loads (edge force eta 0.65: twist -0.036 -> -0.573 deg), reduced to sin(cone) r F off-node with T0 True.  Fix (one helper,
  `set_root_orientation`): blade-frame rows, GlbRotBladeT0 True, GlbPos = hub D[2], rows snapped onto GLL nodes with the blade-frame offset moment; the rated no-load state is bit-identical.  RED -> GREEN `l7m_frame.py`:
  omega-0 up 4 vs up 0 prod rows 6.4e-2 -> 3e-7 (twist), CLOSED 6.25e-2 -> 1.14e-3 (same as up 0), 10 FAIL -> 0; `--legacy` rebuilds the old RED.  Converged BD (o32 r32) precone -4: lin 18.704 / 1.4046 / -2.834 (corr.),
  nonlin 18.075 / 1.466 / -3.577 (T67 -2.37 / -3.32).  Partition precone -4 wf: flap -4.22 (R -0.56), edge +15.7 (R +21.9), twist eq G -11.7 (R -20.4; was -23.2 / -12.8), skin -10.1 (R -19.4), mn R -38; BEM sensitivity shell - BD lin
  -1.8 / -3.5 pp torque (was -2.3 / -4.0), vs nonlin -0.1 / -1.8.  Earlier: L95 cone -4 vs 0 tip flap +2.4 -> +3.9 %, root moment +6.4 -> +7.2 % (full OpenFAST +3.7 / +7.5 %), centrifugal moment 4.34 unchanged; L104/L106 -1.77 -> -1.55 %
  (precone 0 -1.56); L110 twist gap -33.5 -> -21.3 %.  Verdict S47: T70 met; edge/flap closed, twist declared at -20 % remainder in both precones.
  Parent note (L115): every BeamDyn number at precone != 0 before this entry was produced with the defective mapping
  (rows rotated by D^T, GlbRotBladeT0 False); the table above supersedes them. The precone -4 twist remainder
  (-20 %) now matches precone 0 (-23 %), so the twist limitation is one finding at both cones. T70 done.
- L116 (2026-11-29, user, on the parent's proposal to freeze and pick the weights closest to BeamDyn), verbatim:
  "estamos asumiendo a beamdym como la referencia top, mientras que beamdm tambien es un modelo numerico incluso mas
  simplificado que el nuestro. l oque hay que hacer es tener la validacion fisica mas aceptable no ajustar para machear
  1:1 con beamdym si son diferentes pero nuestro modelo tiene una represenacio fisica mejor se justifica y se escribe.
  lo que no podemos presentar son diferencias que no sean justificables o asumidas como correctas. No podemos aceptar
  errores que peudan ser de implementacion o formulacion de nuestro codigo. pero si podemos aceptar diferencias entre
  modelos numericos si la fisica lo justifica, es por eso que hemos estado iterando sobre los mismos resultados, no para
  lograr un 1:1 con beandym o elastodym". Parent: the recommendation to choose the S8 weights by proximity to BeamDyn
  is withdrawn; D8 (skin arc weights) stands and T69 continues.

- S48 (L116, criterion for closing step 4): BeamDyn/ElastoDyn are numerical models, not ground truth. Every shell vs
  BeamDyn difference that remains must be (a) shown NOT to be an implementation or formulation error of our code, by a
  reference with the same physics as the shell or a closed form, and (b) attributed to a named physical difference
  between the models, justified and written. Choices of definition (e.g. S8 weights) are justified physically (mesh
  independence, aerodynamic meaning), never by agreement with BeamDyn. An unjustified difference is not declared; it
  stays open.
- L117 (2026-11-29, **T71**, worker mx2h5n9s-a, frozen 88a1771 (src = 2c248d1), `tools/l7n_*.py`, `logs/l3v2/p7n71/`,
  SLURM ccx 11763767/68/69; SONATA 2026 on the repo yaml at the 26 deck stations, 0.55 interpolated (SONATA fails
  there); BeamDyn = T70 harness o32 r32). S48. Metric D_F = -phi_F'/phi_M' (chordwise shift of a flap tip force with
  zero local twist rate; equals -y_sc of a 6x6 to ~0.01 m). D_F (m) at z 55/70/85/100: shell N20 -0.03/-0.01/+0.08/
  +0.20; CalculiX S8R same mesh and load -0.03/-0.01/+0.08/+0.20; shell Maxwell read -0.11/-0.05/+0.09/+0.21; SONATA
  (own TE adhesive) +0.05/+0.09/+0.16/+0.14; SONATA yaml as written +0.23/+0.24/+0.26/+0.19; deck +0.08/+0.10/+0.15/
  +0.12. (a) for our code: CalculiX reproduces the shell (D_F <= 0.006 m, GJ_eff 2 %, D_E <= 0.01 m); N15/N20/N30
  agree <= 0.01 m at z >= 70 (z 40-55 not converged). Edge force -> twist at z 55-70: shell 20-24 % below BeamDyn for
  every 6x6, CalculiX reproduces the shell, cause not traced. BeamDyn linear tip twist: deck -2.474, SONATA full 6x6
  -2.972 (+20.1 %), SONATA diagonals only -2.469 (-0.2 %), deck + SONATA k16/k26 -2.755 (+11.4 %), SONATA yaml as
  written -6.30 (+155 %); shell wall-flow -3.083 (equal) / -3.051 (skin). C = BD(SONATA) - BD(deck) -20.1 %, carried by
  the shear-centre terms k16/k26 (11-12 pp), mass (5 pp), other couplings (3 pp); BEM -0.33 / -0.66 pp torque/thrust;
  verdict (a): input difference, deck vs SONATA on the yaml, no code involved (which is right for the yaml is not
  decided). Shell - BD(SONATA): tip -3.7 % but the profile differs (z 60: +0.01 vs -0.20 deg; z 100: -2.9 vs -2.0 deg;
  ratio z >= 90 1.09, rms 0.92 deg; skin weights 1.30): a local shear-centre gap of 0.08-0.27 m at z 55-85 compensates
  at the tip; BEM -1.19 / -0.91 pp (equal), -2.30 / -2.56 pp (skin); verdict (b) OPEN: implementation cleared, physical
  cause not named. S8 weights, production rated twist, wall-flow, N15/N20/N30: tip equal -3.18/-3.08/-3.20, skin
  -3.20/-3.05/-3.09; N15 vs N30 at z >= 90 equal 0.48 deg (17 %), skin 0.24 deg (7.7 %) (min-norm 21.8 % vs 5.6 %);
  successive differences equal 0.29 -> 0.51 deg (diverging), skin 0.36 -> 0.24; ring roughness lower with skin. The
  skin read is the mesh-converging definition (S48 physical justification of D8); the twist PROFILE z >= 90 is not
  converged to 5 % with either, N20 is an outlier at z 105-114 (rule 9 finding for L5), the tip scalar converges within
  4 %. Parent: the shear-centre gap is the last open S48 item of step 4; arbiter needed with physics independent of
  both the mid-surface shell and SONATA's 2D section.
- L118 (2026-11-29, **T72**, worker mx2ie6xo-d, frozen 70597b5 for the shell, `tools/l7p_*.py`, `logs/l3v2/p7p72/`
  (report.md), SLURM 11763788/92/808/821/827/839, CalculiX C3D20R ccx_i8_pardiso). S48. Solid of the yaml layup (T9d
  tool). D_F (m) z 55/70/85/100: solid closed TE (SONATA adhesive) +0.068/+0.083/+0.161/+0.147; solid yaml as written
  +0.40 (not length-converged)/+0.083/+0.176/+0.198; shell N20 -0.029/-0.009/+0.081/+0.204; SONATA own adhesive
  +0.053/+0.086/+0.163/+0.141; SONATA as written +0.233/+0.239/+0.263/+0.192; deck +0.077/+0.096/+0.149/+0.121;
  tapered solid, tip lever -0.367/-0.199/-0.018/+0.086. Solid convergence: length 8 -> 16 chords <= 0.0042 m,
  thickness <= 0.0004 m, in-plane <= 0.0026 m (GJ_eff +0.8..+1.8 % over length, less converged). Section D_E: solid
  matches deck and SONATA <= 2 %. Cause tests: mid-surface offset <= 0.017 m (not the cause); TE closure dominates the
  solid (z55 0.324 as written -> 0.068 closed; the yaml lists the adhesive but no bonded-TE layer, so the as-written TE
  is ill-posed and the adhesive-closed models represent the blade), the shell is insensitive to it (<= 0.035 m).
  Cause found: non-prismatic taper (cap-inclination / Resal shear, M dlnH/dz) that a prismatic-6x6 beam cannot carry:
  shell - SONATA = a + b * lever, a 0.02-0.05 m, b -0.0030..-0.0040 /m (D_F), -0.009 /m (D_E z 55-70, the L117 20-24 %
  edge-to-twist gap), mesh-stable N15/N20/N30; at the 54 m tip lever -0.17 m (D_F), -0.50 m (D_E). The independent
  tapered solid agrees in sign and linearity (zero at lever 0) with a slope 1.4-2.2x the shell's (its loft is
  approximate). Verdict: (a) not our code (S8R, lever-0 agreement with SONATA <= 0.05 m); (b) justified at z 55-85 by
  the taper term, the shell being the better physics there; still open: the taper-slope magnitude (needs a solid on the
  true yaml loft), the solid edge-force taper run for D_E, and z >= 90 (shell profile unconverged, L117). BEM
  sensitivity unchanged from L117 (shell - BD(SONATA) -1.2 / -0.9 pp equal, -2.3 / -2.6 pp skin, torque/thrust).
- L119 (2026-11-29, user, decisions on L117-L118) D10 taper magnitude: "T73: sólido sobre el loft real (Recommended)".
  D11 twist profile z >= 90: "Converger los escalares globales (Recommended)".

- S49 (D10, L119): a CalculiX solid on the TRUE yaml loft (the same outer geometry and layup the shell is built from,
  not an approximate loft) over z 55-85, flap and edge tip loads at several levers, gives the taper slope b of D_F and
  D_E; compared with the shell (L118 b = -0.0030..-0.0040 /m D_F, -0.009 /m D_E); length/thickness/in-plane
  convergence shown. If the solid slope matches the shell within its convergence band, the shell vs BD(SONATA) twist
  difference at z 55-85 is justified (taper/Resal, shell = better physics); otherwise the residual is named or open.
- S50 (D11, L119, rule 3): the production one-way rated deformed-vs-rigid torque, power and thrust (wall-flow primary,
  min-norm secondary, skin weights, S40 load frame) on gmsh chord-scaled N15, N20, N30 AR 1; convergence of these global
  scalars stated (trend and N20-N30 change); if converged, L5 reports them and the tip twist, and the z >= 90 twist
  profile is declared with its mesh band.
- L120 (2026-11-30, **T73**, worker mx2mpunu-e, snapshot 39d0ab9 src, `tools/l7q_*.py`, `logs/l3v2/p7q73/` (report.md),
  SLURM 11763872/76/89/90/94 (solid), 11763873/84 (shell), CalculiX C3D20R). S49. Solid on the true yaml loft (template
  re-evaluated at every z from `skin_points`, per-cell ply laws, web layers, adhesive-closed TE band), z 62-90, windows
  71-76-81 (yaml topology constant only for z 52-94, TE flat-back below z 62, so L118's 55-70 window is not
  reproducible); shell re-run on the same windows N15/N20/N30. Geometry equivalence: shell OML nodes 0.024 mm and solid
  0.0003 mm from the yaml section; laminate thickness 0.05 mm; mid-surface to ply mid-line 0.6 mm; webs 0.05 mm. Window
  71-81, levers 10-41 m, D_F = a + b * lever: solid b -0.0028..-0.0030 /m (length 20/24/38 m +/-0.0002; tmax, h/2, z
  <= 1e-5), a +0.125..+0.130 m; shell b -0.0037..-0.0041, a +0.165..+0.174 (N15-N30, two reads); taper gap vs the
  prismatic reconstruction at the tip lever: solid -0.122..-0.126 m, shell -0.117..-0.123 m (bands overlap, 4-5 %).
  D_E matches within the read band. T72 x1.4-2.2 explained: its affine loft scaled the chord about the centroid and
  inclined the webs (yaml webs at constant x +/-0.35 m): height-only -0.0028 (= true loft), chord-only -0.0034, sum
  -0.0064. Verdict: taper term justified at the tip lever (shell = better physics than a prismatic beam); OPEN: slope
  ratio solid/shell 0.74 (0.68-0.81) with a +0.04 m shell section-level offset at lever 0 (GJ agrees 1.8 %), shell -
  solid D_F up to +0.037 m for levers < 25 m; excluded: junction geometry, TE band, ply law, tilt, length, thickness,
  in-plane, z resolution; missing: a shell-kinematics isolating variant for the 80 mm cap laminates. Parent note: since
  CalculiX S8R reproduces our shell (L117), a shell-vs-solid residual is shared by two independent shell
  implementations, i.e. shell-theory kinematics, not our implementation; naming it still needs the isolating variant.

- L121 (2026-11-30, **T74**, parent, frozen snapshot 39d0ab9 src first on PYTHONPATH (printed `aeroelast.__file__`),
  `tools/l7r_run.py` = `tools/l7a_run.py` with shell AND coupling mesh at chord division N, `tools/l7r_report.py`,
  `logs/l3v2/p7r74/` (report.txt, s50.sbatch), SLURM 11763849/50/87/88/95 (11763868 N30 OOM at 298 s, rerun as 87).
  S50. Meshes gmsh chord-scaled AR 1: N15 23070 nodes (cache f672b20c), N20 38485 (b2eef6e4), N30 83953 (85cfd818);
  rigid torque 19996330 N m and rigid thrust 2488962 N identical on the three meshes (spread 0). Criterion declared in
  the report docstring before reading: C1 |d30 - d20| <= 5 % |d30|, C2 <= 1/4 of the min-norm minus wall-flow spread at
  N30, C3 monotone (Richardson only if C3). d = deformed/rigid - 1, N15/N20/N30:
  base wall-flow torque (= power) -4.63/-4.99/-4.87 %, thrust -10.12/-10.45/-10.31 %; base min-norm torque
  -3.54/-3.66/-3.64 %, thrust -8.50/-8.60/-8.59 %; V1 wall-flow torque -4.25/-4.59/-4.48 %, thrust -9.48/-9.80/-9.67 %;
  V1 min-norm torque -3.23/-3.34/-3.32 %, thrust -7.86/-7.96/-7.96 %. C1 and C2 hold for every quantity, realisation and
  variant (worst: wall-flow torque N20-N30 +0.11 pp = 2.3-2.5 % of d30 vs a 1/4 spread of 0.29-0.31 pp). C3 fails
  everywhere: N20 overshoots (N15->N20 -0.35 pp, N20->N30 +0.11 pp), so no Richardson estimate; the mesh band is the
  observed N20-N30 difference, not an extrapolated error. N15 fails C1 for wall-flow torque (7.2-7.6 %): N15 is a
  convergence point only. Tip: flap 16.81/16.79 m (N20/N30, 0.1 %), edge 0.1 %; tip twist wall-flow base -2.83/-2.87 deg
  (1.4 %), V1 -2.52/-2.52 (0.0 %), min-norm base -3.40/-3.49 (2.6 %), V1 -3.09/-3.14 (1.6 %).
  Twist profile z >= 90 (53 strips, strip z matched within 0.32 m): NOT converged pointwise. Spread over N15/N20/N30 max
  0.87-0.91 deg at z 114.6 (25-35 % of |tip|), mean 0.17-0.29 deg; by band: z 90-100 max 0.15-0.18 deg, z 100-110 max
  0.24-0.48 deg, z 110-tip max 0.87-0.91 deg. N20 is the roughest profile (rms second difference wall-flow 1.00 vs
  0.41/0.43 deg for N15/N30; min-norm 0.73 vs 0.31/0.29); N20 and N30 agree to 0.01 deg at z 105.3 but differ 0.19 deg at
  z 111.15. BeamDyn under the same binned loads moves <= 0.08 deg between N, so the profile scatter is the shell
  section-rotation read, not the load. Verdict on S50/D11: the global scalars L5 consumes (torque, power, thrust deltas
  and tip twist) are converged at N20 within the declared criteria, band +/-0.11 pp torque and +/-0.14 pp thrust
  (wall-flow), +/-0.02 / +/-0.01 pp (min-norm), tip twist +/-0.05 deg; the z >= 90 twist profile is declared with a mesh
  band of 0.2 deg (z 90-100), 0.5 deg (z 100-110) and 0.9 deg (z 110-tip), and L5 must not compare it pointwise at a
  tighter level. Open, not blocking L5: the N20 profile roughness (candidate: ring node-count steps of the wall-flow read
  at z >= 100, cf. the open-ring-chain finding in memory); `revision` reads "unknown" in the N20 and N15-V1 JSONs because
  it records the cwd HEAD, not the snapshot, which the printed `aeroelast.__file__` fixes.

- L122 (2026-11-30, **T58**, parent, HEAD 865f7afb, `scripts/check.sh full --only` on the two S35 c/d files, log
  `logs/check/full-only-20261130T090345.log`, 3 passed in 396 s). Both P7 tests written RED in L93 are now GREEN, with
  their bounds unchanged (0.5 %, 0.05 deg/strip): conservation F_axial/(T/3) - 1 = +0.0607 % (coned structure, no hand
  factor; was +0.628 % in L93, S40 load frame L104), Q_nodal/(Q/3) - 1 = -0.0206 % (L104 -0.0136 %; the move stays far
  inside the bound and was not attributed); bending leak ex and ey max 0.0000 deg (tilt-aware estimator T65, L109;
  was 0.105 / 0.868 deg). Nothing to add to known-red; no store group: both are pass/fail guards with written bounds,
  not residual rows, so the store entry S35 c/d asked for is declared "not needed, guarded by the tests".

- L123 (2026-11-30, **T54 phase 7 closure**, parent, from the read-only map of explorer mx37zg6l-1 over L91-L122).
  Disposition of the L91 audit: P7-1 torsion realisation -> both reported, wall-flow primary, spread as model-form
  uncertainty (D7/S45, L111, L114); P7-2 L5 load -> re-measured (L93, GJ declaration holds); P7-3 precone -> coned shell
  opt-in `bem.cone_structure` (T60/T61, L100-L103) and BeamDyn frame (T70, L115); P7-4 conservation -> green (L104,
  L122); P7-5 S-5 AeroDyn 27-36 % -> frame sign, +1.7/+1.4 % in the current frame (L95); P7-6 global-z twist ->
  superseded by T65/T69 (L109, L114); P7-7 bending leak -> 0.0000 deg (T65, L109, L122); P7-9 S-4 on es 0.25 -> N20
  rows (L94); P7-10 S-1 vs S-4 -> declared, root zone (L94); P7-11 TE aspect -> withdrawn by measurement (L94).
  Rated global scalars converged at N20 (L121). Rows T59/T60 reconciled (decisions in L102, work in T61-T63).
  STILL OPEN after phase 7 (none was closed by a reading): (o1) P7-8 ring at strip centre vs deck r, bounded <= 0.07 deg
  in L91, never measured; (o2) twist remainder shell vs BeamDyn: taper (Resal) justified at the tip lever (L120), slope
  ratio solid/shell 0.74 and the +0.04 m lever-0 offset unexplained, shell-kinematics isolating variant missing; (o3)
  z >= 90 twist profile declared with mesh band 0.2/0.5/0.9 deg, N20 roughness unattributed (L121); (o4) -1.8 pp
  EI_edge shell over layup unattributed (L94); (o5) store hygiene: contract.yaml verdicts of groups 40/41 still quote
  es 0.25 / xlsx, group 41 three stale declarations, groups 28/29 unmapped, group 72 unmeasured, `.3e` digest change
  deferred (T51-F5), dead `compute_centrifugal_prestress` (F7); (o6) known reds: `test_force_projection_load_frame` x3,
  `test_wall_flow_activation::...falls_back`, `test_v2_s7_global_torsion_ratio_within_band` 17.64 % (pre-T65), all
  pre-existing at ac0622e (L114d); (o7) T7 and T17 closure text. Whether o1-o4 are declared residuals of L3 or block
  the L3 closure is a user decision (L116 criterion: accepted only if the physics justifies it).

- L124 (2026-11-30, user, decision on the L123 open items) "Seguir atacando o2" (option text: "Hacer la variante que
  aísla la cinemática de cáscara (laminados de 80 mm) antes de cerrar L3.").

- S51 (o2, L124): isolate whether the L120 shell vs solid residual (slope b ratio solid/shell 0.74, +0.04 m shell offset
  at lever 0, D_F up to +0.037 m for levers < 25 m) is thick-laminate kinematics. Same window (z 71-81 of the true yaml
  loft), same levers (10-41 m), same solid (C3D20R, L120 tooling `tools/l7q_*.py`) and same shell (gmsh N15/N20/N30)
  as L120; the only change is a thickness scale s in {1, 0.5, 0.25} applied to every laminate (all plies, webs
  included) with every ply in-plane stiffness scaled by 1/s, so the membrane stiffness A = Q h, hence the section GJ and
  EI of a thin-walled closed section, stays constant while the wall thickness (transverse shear, through-thickness
  kinematics, wall-line offsets) shrinks; s = 1 must reproduce L120 (the regression point). Variant C: the same scaling on
  the spar-cap laminates only, s = 0.25, to say whether the caps carry the residual. Solid through-thickness convergence
  shown at every s (as L120: elements per laminate, tmax). Criterion written before running: the residual is named
  "thick-laminate kinematics" if |b_shell - b_solid| and the lever-0 offset both fall monotonically with s and at
  s = 0.25 are <= 1/4 of their s = 1 values; otherwise it is not thickness and stays open with the measured trend. Report
  also the section GJ of shell and solid at each s (must stay within L120's 1.8 % agreement, else the constant-A premise
  failed) and the implication for the rated tip twist (which model L5 should trust at 80 mm caps).

- L125 (2026-11-30, **T75**, worker mx38h67x-2-n2mw, snapshot of `src` = 39d0ab9 = HEAD src at `$SCRATCH/tmp/p7s75/head/src`,
  `tools/l7s_*.py` (`l7s_scale` / `l7s_loft` / `l7s_shellcomp` / `l7s_report`, l7q files untouched, nothing under `src/` or `tests/`),
  `logs/l3v2/p7s75/` (report.md, report_s51.txt, summary_s51.json, config.md, jobs.txt), SLURM shell 11764046 (s1) / 72 (s0.5) / 82 (s0.25) / 98 (C),
  solid 11764068 (s1 x2) / 77 (s0.5 x2) / 84 (s0.25 x2) / 11764100 (C base; its tmax 0.00375 run hit the 19 min limit) / 11764117 (C tmax 0.00375, sequana_cpu) /
  11764114 (s0.25 z 66-86 and in-plane h/2); 11764115 was an empty job (relative path, 0 s). CalculiX C3D20R ccx_i8_pardiso). S51. Configuration built (printed
  before the first run, `config.md`): shell = L120 call (gmsh chord-scaled mid-surface N15/N20/N30, keys f672b20c/b2eef6e4/85cfd818, straight blade, K0, rings 71/76/81,
  loads at 86-117, levers 10/14/24/34/41 m, reads mean and skin-weight); solid = L120 base (62:71:22,71:81:20,81:90:22 elements, hchord 0.036 = 0.124 m, qg 0.01, qt 0.05,
  59.5k elements). Scaling in the tool only: shell raw arrays copy (ply thickness x s, E1, E2, G12 / s, E3 / G13 / G23 / nu unchanged, isotropic plies as orthotropic, offset x
  laminate ratio; checked: membrane A <= 8e-10, D = s^2, shear = s, offset = -h/2 to 7e-15 m), solid `l7q_geom.Lev` wrapped (cells and webs); TE adhesive unscaled; solid tmax
  scaled with s (3 elements in the cap ply at every s; convergence = half tmax, 6). Regression s = 1: BITWISE equal to L120 (shell blocks N15/N20/N30, solid base and tmax 0.015:
  max relative difference 0): solid b_F -0.0028 / -0.0029 (area / oml), a_F +0.1247 / +0.1265; shell b_F -0.0037..-0.0041, a_F +0.165..+0.174; GJ shell vs solid -1.8..+0.1 %.
  Per s (D_F over levers 10-41 m, ranges over shell N x 2 reads, solid area / oml; `report.md` has the table, D_E in `report_s51.txt`): s = 1 |b_sh - b_so| 0.0008-0.0013, lever-0
  offset |a_sh - a_so| 0.039-0.049 m, GJ shell 8.39-8.46e7 (work-conjugate 8.34-8.37e7) vs solid 8.54 / 8.43e7; s = 0.5 shell b -0.0008..-0.0026, a +0.085..+0.144, solid -0.0025 /
  -0.0024, +0.130 / +0.126, |db| 0.0001-0.0018, offset 0.002-0.045, GJ dev -1.2..+3.4 %; s = 0.25 shell b +0.0015..+0.0090, a -0.211..+0.043, solid -0.00076 / -0.00073, +0.078 / +0.075,
  |db| 0.0022-0.0098, offset 0.032-0.289, GJ shell 7.3-8.7e7 (work-conjugate 5.7-6.4e7) vs solid 9.2 / 8.9e7 (dev -8.5..-20 %); C (caps only, s = 0.25) shell b -0.0040..-0.0043, a +0.175..+0.185,
  solid -0.0030 / -0.0032, +0.138 / +0.141, |db| 0.0008-0.0013, offset 0.034-0.047, GJ dev +1.6..+3.7 %. Solid through-thickness (half tmax): |db| <= 1e-5, |da| <= 0.0002 m, GJ <= 0.05 %
  at every s and in C (converged); in-plane at s = 0.25 (z 66-86): db -0.00012, da +0.0055 m, GJ +0.7 % (s = 1: 1e-5, <= 0.0005); length at s = 0.25 (z 62-90 vs 66-86): db -0.00035 / -0.00046,
  da +0.013 / +0.017 m, GJ +4.7 / +5.4 % (s = 1: -0.00013 / -0.00010, +0.005 / +0.002, -0.9 / +0.1 %): the solid is NOT length-converged at s = 0.25. VERDICT (S51 criterion unchanged,
  12 combinations N x read x solid read declared before reading, docstring of `l7s_report.py`): 0/12 satisfy it (|db| alone 0, offset alone 0; same with the half-tmax solid and for D_E):
  |db| (N20 mean, area) 0.00097 -> 0.00128 -> 0.00782 and offset 0.0445 -> 0.0262 -> 0.2193 m for s = 1 -> 0.5 -> 0.25, ratios s0.25/s1 1.8-12.1 and 0.67-7.4, so not "thick-laminate
  kinematics"; the residual (slope ratio 0.74, lever-0 offset +0.04 m) stays OPEN. Premise: GJ shell vs solid within 1.8 % holds at s = 1 (1.83 % max = L120's 1.8 %), FAILS at s = 0.5
  (3.4 %), s = 0.25 (8.5-20 %) and marginally in C (1.6-3.7 %): at s = 0.25 the wall bending stiffness goes as s^2 (1/16), the section distorts under the shell's ring-distributed loads
  and the reads split (shell N20 mean vs skin-weight GJ 7.9 vs 8.4e7, solid area vs oml 9.2 vs 8.9e7), so the all-laminate points s < 1 are confounded and cannot say more than "not
  monotone". Variant C, the cleaner test (caps 80 -> 20 mm at constant A, nothing else touched), leaves the residual unchanged (|db| ratio 0.94-1.12, offset ratio 0.87-0.95, 0/12 reach 1/4):
  the cap laminates and their 80 mm kinematics do not carry it. Implication for L5: no ground to call the shell wrong at 80 mm caps (the +0.04 m D_F offset acts at levers < 25 m, the tip lever
  agrees 4-5 %, L120; the solid's junction sensitivity a -0.025 m is of the same size); a D_F offset dD changes the window twist by dD * F_out * L / GJ = 4.8e-9 rad per N of flap force outboard
  of z 81 for dD = 0.04 m (0.27 deg per MN); the rated outboard force and the tip-twist sum were not evaluated. Not tested: kinematics of the web-to-cap junction (shell shared nodes vs
  bonded solid), skin laminates other than the caps (s = 0.5 lowers some offsets non-monotonically), a solid with a rigid-end-free load introduction matched to the shell's ring loads.

- L126 (2026-11-30, user, after L125) "Probar unión alma-cap y adhesivo TE" (option text: "Una variante más (T76) sobre la
  misma ventana para los dos candidatos no probados, antes de declarar.").

- S52 (o2, L126): the two candidates L125 left untested, on the L120/L125 window (z 71-81 true yaml loft, levers 10-41 m,
  shell gmsh N15/N20/N30, solid C3D20R with the L120 through-thickness and length settings), at s = 1 only (no thickness
  scaling, so the section is not distorted). Baseline = L125 s = 1 (bitwise L120). Variants, each applied to BOTH models
  identically: (W) webs removed (web ply stiffness x 1e-3; the skin stays a closed single cell): if the residual lives in
  the webs or the web-cap junction (shell web spans the cap mid-surfaces, the solid web abuts the cap inner faces, i.e.
  one cap thickness shorter), it must vanish here; (W2) solid only: webs extended to the cap mid-surfaces (web height =
  the shell's), to test the junction geometry directly; (A) TE adhesive stiffness x 0.01 and x 100 in the solid, and
  the matching change of the shell's TE closure laminate if the shell models one (state what the shell has at the TE).
  Criterion written before running: a candidate is named the cause if in its variant both |b_shell - b_solid| and the
  lever-0 offset fall to <= 1/4 of their baseline values, with shell vs solid GJ agreeing within 2 % in that variant
  (like-for-like premise); a variant whose residual stays within 3/4..4/3 of baseline rules the candidate out; anything
  between is "partial" with its fraction. Report also the rated tip-twist effect of the residual (0.27 deg/MN of flap
  force outboard of z 81, L125) evaluated with the rated BEM flap distribution of L121 (N20, wall-flow and min-norm).

- L127 (2026-11-30, **T76**, worker mx3cwhsa-3-t8xw, snapshot of `src` = 39d0ab9 = HEAD src b2c4b0e8 at `$SCRATCH/tmp/p7t76/head/src`,
  `tools/l7t_*.py` (`l7t_scale` / `l7t_loft` / `l7t_shellcomp` / `l7t_report` / `l7t_twist` / `l7t_facts`; l7q and l7s files, `src/`, `tests/` untouched),
  `logs/l3v2/p7t76/` (report.md, report_s52.txt, summary_s52.json, config.md, facts.txt, jobs.txt), SLURM shell 11764151 (base) / 11764160 (webs x 1e-3), solid 11764153 (base; its second run
  hit the 19 min limit) / 11764165 (W1e3, base_t20, W2_t20) / 11764176 (A0.01, A100, W2_t10) / 11764215 (base_t20_l20, W2_t20_l20, W1e3_t15) / 11764226 (W1e3_l20, rerun); 11764158 cancelled before starting;
  CalculiX C3D20R ccx_i8_pardiso). S52. Configuration built (stated before the first run, `config.md`): shell = L120 call (gmsh chord-scaled mid-surface N15/N20/N30, caches f672b20c/b2eef6e4/85cfd818, straight blade, K0,
  rings 71/76/81, loads at 86-117, levers 10/14/24/34/41 m, reads mean and skin-weight, 6-dof shell elements, NO through-thickness elements, 5/6 shear factor); solid = L120 base (62:71:22,71:81:20,81:90:22 elements, hchord 0.036 = 0.124 m, qg 0.01, qt 0.05,
  cap column 12 / 13 / 16 element layers at tmax 0.03 / 0.02 / 0.01). Shell at the TE: SS and PS skins close in ONE shared node line (518 / 671 / 993 nodes at N15 / N20 / N30), no layup uses the yaml adhesive, no filler: there is NO shell counterpart of the TE adhesive,
  the shell of the A variants is the baseline shell. Shell web: end nodes shared with the skin and moved by the mid-surface inset (40.6 mm = half the 81.18 mm cap laminate), so the web spans the skin mid-surfaces (z 76: 0.676 / 0.701 m); solid web: bonded on the cap INNER face
  (0.594 / 0.619 m, 0.082 m = one cap thickness shorter); solid TE: adhesive-closed band (0.5 mm film at the band tip, 8.4 mm at its outer end, z 76). Variants in the tool only: W = every ply modulus of the web laminates x 1e-3 in both models (shell: raw arrays copied, 6468 web layups of N20 rewritten
  with `<material>__w0p001` copies; solid: web layers), W2 = solid web grid-line ends moved to the skin mid-surface node of the foot columns (nearest level 0.5043 of the depth at tmax 0.02 and 0.01; tmax 0.03 would give 0.622 and was not used; the skin elements of the foot strip are kept, the first web
  elements overlap the inner half of the cap in the 22 mm footprint), A = yaml adhesive E, G x 0.01 and x 100. Regression: shell base N15/N20/N30 and solid base BITWISE equal to L125 s = 1 (max relative difference 0). Evaluation declared before reading (`config.md`, `l7t_report.py` docstring; S52 criterion and
  thresholds unchanged): 12 combinations shell N x shell read x solid read on D_F, ratio variant / baseline of the same combination and solid mesh (W2 baseline = `base_t20`, tmax 0.02), named iff all 12 <= 1/4 (both |db| and offset) and GJ within 2 %, ruled out iff all 12 in 3/4..4/3, else partial.
  Per variant (D_F over levers 10-41 m, ranges over N x shell read x solid read; |b_sh - b_so| / lever-0 offset; ratio to baseline; GJ shell mean read vs solid area / oml): baseline shell b -0.00406..-0.00370, a +0.165..+0.174, solid b -0.00289..-0.00281, a +0.1247..+0.1265, |db| 0.0008-0.0013,
  offset 0.039-0.049 m, GJ 8.39-8.46e7 vs 8.54 / 8.43e7 (-1.8..+0.1 %); W: shell b -0.0052..-0.0032, a +0.39..+0.43, solid -0.0068..-0.0052, +0.41..+0.44, |db| 0.0000-0.0036 (x0.04-4.03), offset 0.0005-0.046 (x0.01-1.15), GJ shell 6.44-6.49e7 vs 6.38 / 6.04e7 (+1.0..+7.4 %), 12/12 partial;
  W2: solid b -0.00308..-0.00304, a +0.1349..+0.1358, |db| 0.0006-0.0010 (x0.74-0.84), offset 0.029-0.039 (x0.75-0.80), GJ 8.41 / 8.27e7 (-0.3..+2.0 %), 11 ruled out + 1 partial (N30 mean / area at 0.74 / 0.75); A x 0.01: solid b -0.00300..-0.00293, a +0.131..+0.132, |db| x0.86-0.91, offset x0.84-0.88,
  GJ 8.45 / 8.34e7 (-0.8..+1.1 %), 12/12 ruled out; A x 100: solid b -0.00287..-0.00276, a +0.124..+0.126, |db| x1.02-1.06, offset x1.01-1.02, GJ 8.55 / 8.44e7 (-1.9..0.0 %), 12/12 ruled out. Solid convergence: W2 tmax 0.02 -> 0.01 |db| 0, |da| 0.0001 m, GJ -0.04 %; W2 length 38 -> 20 m db -0.00015 / -0.00013,
  da +0.006 / +0.0035, GJ -0.75 / +0.30 % (baseline -0.00013 / -0.00010, +0.005 / +0.002, -0.9 / +0.1 %; with the 20 m solids W2 ratios 0.67-0.79 / 0.69-0.77); W through-thickness 0.03 -> 0.015: db +1e-5, GJ -0.03 %, W length 38 -> 20 m: db -0.0014 / -0.0019, da +0.016 / +0.017 m, GJ +0.8 / +3.7 %: NOT length-converged,
  the W verdict changes with the solid length (ratios 1.77-6.58 / 0.05-1.77). VERDICT (S52 criterion unchanged): TE adhesive RULED OUT (both variants, GJ premise holds); web-cap junction geometry (W2) NOT the cause: it removes 16-26 % of |db| and 20-25 % of the offset (partial by the literal 12/12 rule), far from 1/4; webs (W) INCONCLUSIVE: the GJ premise fails
  (up to 7.4 %, solid area vs oml 5.6 %) and the solid is not length-converged without webs (same confounding as the L125 s < 1 points), so the variant cannot name or exclude the webs. Neither candidate is named: the residual (slope ratio about 0.74, lever-0 offset +0.04 m of D_F) stays OPEN; W2 and A are measured negatives, W a null.
  Rated tip-twist effect (L121 N20 base, BeamDyn driver inputs of the binned BEM resultants, flap 835 293 N / edge 99 160 N, outboard of z 81: flap 412 116 N, edge 31 422 N; d_theta = -(L / GJ) sum dD_F F_y + (L / GJ) sum dD_E F_x over the five-lever fits, window z 71-81 only, mesh sense, L125's 0.273 deg/MN reproduced): the baseline residual changes the tip twist by
  -0.052..-0.062 deg (flap -0.057..-0.063, edge +0.001..+0.005) = 1.84-2.21 % of the wall-flow tip twist (-2.826 deg) and 1.52-1.84 % of the min-norm one (-3.400 deg), N20 mean / area -0.0625 deg in both; the lever-dependence of the residual (dD_F at lever 41 m -0.002..+0.006 m) halves the constant-offset
  reading of L125 (0.112 deg); with the variants: W2 -0.037..-0.048, A x 0.01 -0.043..-0.053, A x 100 -0.044..-0.058, W -0.060..-0.133 (not interpretable). Implication for L5: the residual of this window moves the rated tip twist by 0.05-0.06 deg, of the order of the N20-N30 mesh band (1.4 % / 2.6 %); the residual of the other windows
  was not measured, so the whole-span effect is not bounded by this number. Process notes: the account admitted one queued job at a time and a baseline-size solid run took 784 s on sdumont6272 (315 s in L125; 340-375 s on sdumont6248/49), so the remaining runs went in three 36-task dev jobs of three 12-cpu srun steps; W1e3_l20 failed once in an MPI/PMI initialisation of its step and was rerun alone.

- L128 (2026-11-30, user, after L127 and the failed START over the whole branch range) "si hay cosas que revisar
  revisalas . si ya crees que no se necesita otra iteracion de revision entonces cierra todo para dejar limpio el camino
  a L5".

- L129 (2026-11-30, parent) Native review, phase 7 src commits one candidate each (worktree `.worktrees/review-prod`,
  committed-only, base = the commit's parent). Already reviewed earlier: 334b69b..f75e6fb (L58), 2c248d1 (L111b), 546acf7
  (L114). (1) 3309dad (Np along the local tangent), escalated item 6, lenses risk + reliability: **approved**, lineage
  review-e225c5a54732f482, authority burned; advisories: R3-silent-zero-prebend-fallback (`ccblade_prebend_cone` returns
  zeros silently on a prebend shape mismatch, and a blade without `prebend` silently takes the single-frame path,
  `force_projection.py:193-194`), R3-prod-tests-self-referential (the per-strip tangent check uses the projector's own
  `_strip_prebend_cone`; the prebend sign is checked only on the synthetic mesh vs CCBlade, never on the IEA-15
  coupling mesh), R3-beamdyn-mapping-unverified (closed since by T64/T70, L106/L115), R3-frozen-check-import-side-effects
  (`tools/l7g_frozen_check.py` runs at import). (2) ac0622e (topological ring grouping), escalated item 6, lenses
  reliability + resilience: **approved**, lineage review-b9420e67e84ad677, burned; advisories: quadratic mid-side nodes
  grouped apart from their ring corners (`force_projection.py:331-336`, production meshes are linear), synthetic tests
  miss the far-end reading / one-element cell drop / projection_crossing paths, the production-mesh fixture
  hard-asserts 33091 nodes with no skip marker and no mesher env. (3) 8cbd939 (coned shell, opt-in): **review
  unavailable**, START failed before any lineage (candidate-view `git checkout-index` timeout 10 s on Lustre, the known
  /scratch issue); not retried. (4) 417b0f3 (one Rtip): assess medium, not due. f1497fe, f9764ce (diagnostics, forces
  bit-identical) and 1f34d84 (sizing guards) are the same class, not due.

- S53 (L128, L3 closure; o2 declared, not attributed): (a) R3-silent-zero-prebend-fallback: a prebend whose shape does
  not match the stations, or a blade object without `prebend` on the production path, raises a named error instead of
  silently zeroing (RED first; the production IEA-15 path unchanged bit-for-bit); plus one assertion on the real IEA-15
  coupling mesh that the prebend offset lies on the +normal_direction side the projector assumes (closes the sign gap of
  R3-prod-tests-self-referential with an independent read of the mesh geometry, not `_strip_prebend_cone`). (b) o1
  (P7-8): measure the ring-at-strip-centre vs deck r offset bounded <= 0.07 deg in L91 on the production N20 coupling
  mesh at rated load, as an effect on rated torque/thrust/tip twist; declare it with its number. (c) o5 store hygiene:
  contract.yaml verdicts of groups 40/41 restated from their current rows (N20, official yaml), group 41's three stale
  declarations, groups 28/29 mapped or declared unmapped with the reason, group 72 measured or declared with the reason;
  `tools/validation_matrix.py check` clean; the `.3e` digest (T51-F5) and dead `compute_centrifugal_prestress` (F7)
  either done or declared out of the L3 scope with a one-line reason. (d) T7 and T17 closure text from their current rows.
  (e) L3 closure statement: every L3 row with its reference, mesh and band; o2 declared as an open residual (shell vs
  solid on the true loft: taper justified at the tip lever, slope ratio 0.74 and +0.04 m lever-0 offset unattributed;
  thickness, cap thickness, TE adhesive excluded, web-cap junction geometry ~1/5; rated tip-twist effect -0.05..-0.06
  deg in the z 71-81 window, L127); o3/o4 declared with their bands (L121, L94); 8cbd939 review unavailable stated; the
  remaining advisories listed as L5 follow-ups.

- L130 (2026-11-30, **T77**, worker mx3htluf-4-go0y, S53 a b, snapshot src = HEAD 55ca7971, `tools/l7u_run.py`,
  `tools/l7u_report.py`, `logs/l3v2/p7u77/` (red.txt, config.md, report.txt, l7u_N20.json), SLURM 11764291 (bit identity,
  dev) / 11764294 (o1)). (a) R3-silent-zero-prebend-fallback closed: `ccblade_prebend_cone` raises `PrebendShapeError` on
  `prebend.shape != r.shape`; `ForceProjector(prebend=...)` reads `blade_aero.prebend` by default and raises
  `MissingPrebendError` if absent, `prebend=None` declares a straight blade. RED on HEAD 12 failed / GREEN 15 passed
  (`tests/validation/bem/test_prebend_guard.py`, 18 tests; 26 with `test_load_frame_local_tangent.py`). All 65
  `ForceProjector(` call sites pass a real `BladeAero` (shape always equal), none relies on the silent path. Production
  nodal forces bit-identical (min-norm and wall-flow `np.array_equal` True, N20 coupling mesh). Sign gap of
  R3-prod-tests-self-referential closed from mesh geometry: ring-centroid offset along `_normal_dir` -3.990 m at the tip
  vs `BlCrvAC` -4.0 m, worst gap 0.061 m outboard of z 60. Same-class gap left: `engine.py:281` ignores a mismatched
  prebend in the BEM solver. `check.sh quick` OK; touched-file failures all known-red. (b) o1/P7-8 measured on N20 at
  rated load: ring minus deck z max 0.240 m (L91 estimated 0.6 m), strip centre = deck station exactly; twist shift max
  0.020 deg min-norm / 0.032 deg wall-flow (bound 0.07 deg holds), tip twist unchanged to 0.0007 deg; rated torque
  +0.002 / +0.004 pp, thrust +0.005 / +0.009 pp, below the L121 mesh band except min-norm thrust (same order as its
  0.01 pp band). o1 declared with these numbers.

- L131 (2026-11-30, **T78**, worker mx3htlvp-5-cd48, HEAD 55ca7971, `logs/l3v2/p7v78/` (reg_g28/29/40/41.json,
  g72_pytest.out, closure_T7_T17.md), SLURM 11764274/75/76/77/307; nothing under src/tests/tools). (c) Group 40:
  `write_measurement` (`tools/validation_matrix.py`) indexes `row["comparisons"]` by the index among asserted comparisons,
  so the 3289464 write put the N20 rated-2F block (0.1325 %) on the info-only rated-1E comparison; block moved by hand
  (digest unchanged), rated 1E `not_measured`; do not `--write` group 40 until the tool is fixed. contract.yaml 40
  restated from the N20 rows (parked 1F +2.19 / 1E -1.29 / 2F -0.02 %, rated 1F +1.72 / 2F -0.13 %), `audited_rev`
  55ca7971, all five digests `same`. Group 41: `same` 0.1598 %, declarations fixed (2 tests renamed at afd27591), arbiter
  = group 42's BeamDyn deck mass. Groups 28/29: 25 same + 12 unmapped / 2 same + 3 unmapped, unmapped causes declared
  (`assert_relative_error` prints nothing; residual multiplicity; unit in the `atol` print), unclaimed tests declared in
  `non_validation_tests`. Group 72: no residual pattern, declared; direct pytest 6 passed (skin mass +0.007 / -0.001 /
  -0.001 % vs 0.5 %). `check` 379 rows 0 errors; `contract --level L3` stale 22 -> 19, trusted 3. T51-F5 declared outside
  L3 (no L3 residual below 1.5e-4); T51-F7 located at `crates/aeroelast-core/src/elements/mitc4.rs:3011`, `mitc3.rs:1596`,
  deletion already scheduled `odd/tasks/l5-one-way.md:496`. (d) T7/T17 closure text in
  `logs/l3v2/p7v78/closure_T7_T17.md`: T7 R1 GJ 8.16 %, R3 EI_edge 7.58 %, R4 EA 7.02 %, R5 V-02 (reference limitation,
  substitute S-4 parked vs BeamDyn), R6 S-2 LC4 5.23 % declared; **R2 S-7 not closed** (store row 8.596 % at 92515f2,
  pre-S9; the repaired test reads 17.64 %, converged in N, known red; absent from the L87/L89 declared list). T17 open:
  group 34 (S-7) re-measure, group 42 still quotes es 0.25 (0.1527 % vs 41's 0.1598 % at N20), groups 38/39 run id
  `unknown`, the `write_measurement` index defect.

- L132 (2026-11-30, user, on R2 S-7 found open by T78 (store 8.596 % pre-S9, repaired test 17.64 %)) "Investigarlo aparte"
  (option text: "Abrir una tarea propia para S-7 antes de cerrar L3."). Parent: dc5e0f6 assessed medium, not due.

- S54 (R2, L132): S-7 (`tests/validation/blade/v2/test_v2_iea15mw_s7_torsion.py`, group 34) applies the same tip
  wall-shear-flow torque about the ring normal and reads over the same band (0.2-0.85 z_tip) as S-1, yet its mean
  theta_shell/theta_beam is off 17.64 % while S-1's sectional GJ is off 8.16 % (R1). Decompose the gap on gmsh N20 (state
  the mesh; N15/N30 only where a step's convergence is in question): (i) the S-7 ratio as the test reads it (reproduce
  17.64 %, sign stated); (ii) the same shell twist against theta = M int (n.t)/GJ_shell(z) dz with GJ_shell(z) the
  shell's own S-1 extraction profile (`tools/run_s1_sectional.py`): if this ratio is 1 within 2 pp, S-7 is R1
  accumulated with a different weighting and the 8.16 vs 17.64 difference is the weighting (show it); otherwise the
  remainder is a global effect, read per z-band (root warping restraint near the clamp, taper/Resal coupling of L118-L120,
  bend-twist coupling under pure torque: report the tip flap/edge displacement under the torque); (iii) an independent
  shell (CalculiX S8R on the same mesh/layup, the L117 workflow) for the same tip torque, so the remainder is not our
  implementation; (iv) BeamDyn on the SONATA 6x6 (the L117 BD(SONATA)) as a second beam reference for the same load.
  Criterion written before running: the gap is attributed when the named terms close it to within 2 pp of the measured
  ratio; each term carries its number. The test tolerance (5 %) is not touched; the store row of group 34 is re-measured
  to the current reading (a moved anchor recorded as moved, never widened) only after the decomposition.

- L133 (2026-11-30, **T80**, worker mx3l6u3n-6-0d12, snapshot of `src` = HEAD 2a6199f3 at `$SCRATCH/tmp/p7w80/head/src` (every job printed `aeroelast.__file__`), `tools/l7w_*.py`
  (`l7w_decompose` / `l7w_ccx` / `l7w_bd` / `l7w_report`; nothing under `src/`, `tests/`, `docs/validation`, `odd/`), `logs/l3v2/p7w80/` (report.md, config.md, jobs.txt, s54.sbatch, N15|N20|N30),
  SLURM decompose 11764489 (N15) / 11764423 (N20) / 11764486 (N30), ccx 11764425, BD 11764426 (first set) / 11764491 (8 variants + 1-D; 11764485 crashed after its BD cases in a stamp line, unused)).
  S54. Configuration built (stated before the first run, `config.md`): `build_v2_blade(0.25, skin_reference="mid")` of the S-7 test with `V2_BLADE_CHORD_DIVISIONS` 20 (N15 / N30 for the terms in
  question), gmsh chord-scaled AR 1, min band 2/1.0, 38485 nodes (cache b2eef6e4), 1000 N.m wall shear flow on the tip ring about the ring normal, clamped root, linear static; CalculiX S8R same mesh and
  force vector; BeamDyn T70 harness (order 32, refine 32, omega 0, +-M) with the vector M n in the BD frame. (i) S-7 as the test reads it: **1.176426 = +17.64 %** (sign: shell twists MORE than the BeamDyn
  deck, i.e. is softer), 32 rings, 0 NaN; N15 1.178330, N30 1.175126; the S-1 extraction of the same job reads 8.1623 % (signed -8.09 %; N15 8.28, N30 8.01), as stored. (ii) theta_shell / (M int (n.t) dz /
  GJ_shell(z)) with GJ_shell the S-1 profile of the same mesh, the S-7 integrator and weights: **1.0019** (N15 1.0058, N30 0.9982), within 2 pp: **S-7 is R1 accumulated with a different weighting**.
  Decomposition of the 17.64 pp (band means of theta_x/theta_ref66, exact telescoping): T1 +1.00 reference (S-7 reads raw K66, S-1 reads 1/(K^-1)[5,5]; not a named term); T2 +17.78 S-1 GJ deficit integrated
  from the root (z < 0.2 z_tip +13.32, 0.2-0.85 +4.46); T3 -1.14 S-7 ring reading minus the S-1 integral (z < 0.2 -5.17, 0.2-0.6 +3.78, 0.6-0.85 +0.25). Chain 8.16 -> 8.09 signed -> +1.70 compliance
  (convexity) -> +1.83 K66 -> +7.17 accumulation with the unweighted ring mean -> -1.14 estimator -> 17.64. The weighting is the root band: theta_ref66 grows 331-fold across 0.2-0.85, the rings are uniform in
  z, 8.17 pp of the 17.64 are accumulated in z < 0.2 z_tip (theta < 2.5e-4 deg, GJ_shell 0.12-0.72 of the deck there, not read by S-1). N15 / N20 / N30: T2 +17.25 / +17.78 / +18.34, T3 -0.42 / -1.14 / -1.83.
  (iii) CalculiX S8R: shell/ccx **1.000620** over 0.2-0.85 (ccx/beam 1.174457; 0.30-0.90 0.9976), per band within 0.5 pp, tip edge / flap 1.3 / 1.7 % apart: not our implementation. (iv) BeamDyn,
  theta_BD / theta_ref66: deck 0.9568, SONATA own adhesive 1.0066, SONATA yaml as written 1.2203; shell/BD 1.2468 / 1.1924 / 1.0166, the last a coincidence of opposite band terms (shell excess in z < 0.2,
  as-written excess in 0.2-0.85); 1-D integrals vs the deck K66: SONATA 1.054, as written 1.244; couplings k16/k26 move the BD ratio 0.9 pp; tip flap / edge under the torque are millimetric in every code
  (shell -1.22 / +0.71 mm, BD -0.70..-1.26 / +0.86..+1.08 mm). Criterion (written before the run): the named terms (S-1 GJ integrated with the S-7 weighting, per-band global effects, ccx, BD) close the gap
  to within 2 pp: unexplained 0.42 / 1.14 / 1.83 pp at N15 / N20 / N30 (T1 outside the list: +0.58 / -0.14 / -0.83): **attributed**, with three reservations: the closure is an aggregate of terms that do not
  close per band (-5.2 root vs +3.8 in 0.2-0.6 at N20; root removed the S-7 reading is +12.5 % against the S-1 integral +7.4 %, the 5 pp being skin-weighted ring fit vs the caps+webs box fit); the margin shrinks
  with N (0.17 pp at N30) because the S-1 root-station GJ is not converged in N; the taper/Resal term was not isolated (bounded by T3b/T3c and the BD couplings, <= 4 pp / <= 1 pp). Reading for L5: no
  implementation defect and no global torsion effect beyond S-1; the 17.64 % is not a stiffness gap (twist-weighted 12.6 %, value at 0.85 z_tip 15.6 %, root-removed rate 12.5 %, none within 5 %); S-7's
  band should not be read as the S-1 band; the reference moves 1 pp (K66 vs 1/(K^-1)) and 5 / 24-29 pp (deck vs SONATA vs SONATA as written, the L117 D1 input question, undecided). The store row of
  group 34 is NOT re-measured here (T17: re-measure to the current reading after this decomposition, never widened).

- L134 (2026-11-30, parent, **T79**, S53 e; HEAD 841f277e + the uncommitted store work of this entry; regression jobs SLURM
  11764586 (g40), 11764587 (g34, g42), 11764588 (g38, g39), `logs/l3v2/p7x79/`). **L3 v2 CLOSED for the thesis with declared
  residuals** (user L128: "cierra todo para dejar limpio el camino a L5"). `tools/validation_matrix.py contract --level L3`
  still reports L3 open, because it requires nothing open; the reds below are declared, not passed (L4 precedent,
  thesis-validation-plan L5). Mesh, unless stated: gmsh chord-scaled N20 AR 1 (`V2_BLADE_CHORD_DIVISIONS=20`) on the official
  windIO v2 yaml, convergence evidence `odd/tasks/gmsh-chord-scaled-mesh.md` (N15-N30) and L19/L121 here. Band 5 %
  (maintainer rule 2026-10-16) unless stated.

  | group / row | reference (arbiter) | mesh of the stored block | band | margin | contract |
  |---|---|---|---|---|---|
  | 5 mesh_convergence | CalculiX, same mesh | 7dfe78d (not re-measured in phase 7) | 1 % / 5 % | 0.51 % / **13.98 % red** | undecided |
  | 20 anchor_beam | BeamDyn deck EA, GJ; ElastoDyn FlpStff, EdgStff (identity of the input) | 16fce45 | 1 % / 2 % | 0.002 / 0.005 / 1.92 / 1.80 % | trusted |
  | 23 ccx.0-4 | CalculiX S8R, same mesh | 73b2b19 (not re-measured in phase 7) | 5 % | 0.01-0.12 % | trusted |
  | 23 beamd.3 / .4 / .5 / .6 / .7 | BeamDyn | 73b2b19 | 5 % | 2.11 / 2.54 / **7.07** / **5.05** / not printed | trusted / trusted / rejected / undecided / undecided |
  | 34 S-7 | BeamDyn deck K55, own torsion integral | moved anchor: stored 8.596 % (92515f2, pre-S9); N20 at HEAD 17.64 % | 5 % | **17.64 % red** | rejected @841f277e, attributed (L133) |
  | 38 S-1 EI_edge / EI_flap / m / GJ / EA | BeamDyn 6x6 at the elastic centre | N20, restamped 841f277e | 5 % | **7.58** / 4.97 / 3.97 / **8.16** / **7.02** | rejected / trusted / trusted / rejected / rejected |
  | 39 S-2 LC1 / LC2 / LC3 / LC4 tip | BeamDyn p60 | N20, restamped 841f277e (LC2, LC3 info-only) | 5 % | 4.75 / - / - / **5.23** | rejected / undecided / rejected / rejected |
  | 39 S-2 interior station lc1 / lc2 / lc4 | BeamDyn node 56 | N20, restamped 841f277e (lc3 info-only) | 5 % | 4.57 / 1.81 / 4.59 | no verdict |
  | 40 S-4 parked 1F / 1E / 2F, rated 1F / 1E / 2F | BeamDyn modal p20 (OpenFAST v5 MBC3) | N20, restamped fc95af9d (rated 1E info-only) | 5 % | +2.19 / -1.29 / -0.02, +1.72 / - / -0.13 (2.1888 / 1.2940 / 0.0159, 1.7196 / - / 0.1325) | trusted @55ca7971 |
  | 41 V-03 mass | BeamDyn deck integral 66,996.9 kg | N20 | 5 % | 0.1598 % | trusted @55ca7971 |
  | 42 V-05 mass | same deck integral | moved anchor: stored 0.1527 % (88f985a); N20 at HEAD 0.1598 % | 5 % | 0.1598 % | trusted @841f277e |
  | 72 iea15 / iea22 / iea34 skin mass | windIO yaml laminate, analytical | not in the store (unaudited); direct pytest L131 | 0.5 % / 1 % | +0.007 / -0.001 / -0.001 % | no verdict |

  Declared residuals (each with its number; none is a pass): **R1** S-1 GJ / EI_edge / EA red (deck provenance, the L117 D1
  input question deck vs SONATA vs yaml as written, undecided; GJ route sensitivity at rated: torque +0.599 %, thrust
  +0.891 %, tip twist 3.2675 -> 2.9122 deg, L89 V1). **R2** S-7 17.64 %: R1 accumulated from the root (theta_shell / S-1 GJ
  integral 1.0019; shell/ccx 1.00062; unexplained 1.14 pp at N20), not a stiffness gap, its band not to be read as the S-1
  band (L133). **S-2** LC4 5.23 % and LC1 rejected inside the band (contract text, unchanged in phase 7). **o1** ring-centre
  vs deck r: twist shift <= 0.020 / 0.032 deg (bound 0.07), torque +0.002 / +0.004 pp, thrust +0.005 / +0.009 pp (L130).
  **o2** shell vs solid on the true loft, z 71-81 window: slope ratio ~0.74 and lever-0 offset +0.04 m unattributed; taper
  justified at the tip lever (4-5 %); thickness scaling (0/12), cap thickness, TE adhesive (12/12) excluded; web-cap junction
  geometry ~1/5 (16-26 %); rated tip-twist effect -0.052..-0.062 deg (1.5-2.2 %), whole-span effect not bounded (L125, L127).
  **o3** twist profile at z >= 90 not converged pointwise: mesh band 0.2 / 0.5 / 0.9 deg at z 90-100 / 100-110 / 110-tip;
  global scalars converge at N20 (torque +-0.11 pp, thrust +-0.14 pp, tip twist +-0.05 deg) (L121). **o4** -1.8 pp EI_edge
  shell vs layup unattributed, AR > 3 bounded at 0.41 pp (L94). **Groups 5 and 23** were not re-measured on N20 in phase 7:
  their numbers are on the meshes named in the table. **Review**: 8cbd939 (T60 opt-in coned shell) native review unavailable
  (START failed before any lineage, `git checkout-index` 10 s timeout on Lustre, not retried, L129); 3309dad and ac0622e
  approved with advisories; 417b0f3 and dc5e0f6 medium, not due.

  Store work of this entry: `write_measurement` index defect fixed (`compare_row` keeps each asserted comparison's own
  position in `comparisons`; RED on 841f277e, GREEN with the fix,
  `tools/tests/test_validation_matrix.py::test_regression_write_puts_the_measurement_on_the_asserted_comparison_after_an_info_only_one`);
  groups 38 and 39 restamped (`same`, `--write`); groups 34 and 42 MOVED, not written (store rule 19), restated in
  `contract.yaml` and the row notes/history. Group 40 re-read and written with the fixed tool (SLURM 11764586,
  all five `same`, each block on its own comparison, run stamp fc95af9d whose `src` equals 841f277e). Real-store tools tests: see
  carried items. `tools/validation_matrix.py check`: 379 rows, 535 comparisons, 0 errors, 2 warnings (groups 27, 32 on no level).

  Carried to L5 (follow-ups, not L3 blockers): S8 production-twist definition (L97); o2 whole-span effect; o3 band for any
  pointwise twist comparison; the deck vs SONATA input question (L117 D1); how a re-baseline of a repaired test (G34) and a
  moved mesh anchor (G42) is recorded in the store; groups 28/29 unmapped (test-side change); store drift: the real-store
  tools tests `test_every_group_re_derives_to_the_rows_on_disk` and `test_the_real_store_status_reports_no_pending_migration`
  are red at 841f277e (clean worktree) with the identical set as on this tree: 18 groups whose rows no longer match their
  tests (15, 16, 18, 20, 22-28, 31, 32, 34, 36, 46, 52, 57) and a contract target `viterna_manual.closed_form` that is no
  row or node (`logs/l3v2/p7x79/realstore_2tests{,_base841}.log`), pre-existing, re-derived per group, never in bulk;
  `engine.py:281` ignores a mismatched prebend in the BEM solver (L130); advisories R3-frozen-check-import-side-effects,
  quadratic mid-side nodes grouped apart from ring corners (`force_projection.py:331-336`, production meshes linear),
  synthetic-test gaps (far-end reading, one-element cell drop, projection_crossing), 33091-node fixture without a skip
  marker; known reds o6 (`test_force_projection_load_frame` x3, `test_wall_flow_activation::...falls_back`, L123). Declared
  outside L3: T51-F5 (`.3e` digest) and T51-F7 (dead `compute_centrifugal_prestress`, deletion scheduled in
  `odd/tasks/l5-one-way.md`).

- L135 (2026-12-21, T8 part (b) of `odd/tasks/sonata-style0-adoption.md`; documentation entry written by a worker; no run, nothing re-measured by this entry, no entry above is rewritten). The SONATA-2026 numbers this document quotes (R1-R4 of the Specs table, S14 / S16 at `:586-596` and `:697-705`, L133 and L134) are `cutoff_style` 2 numbers (SONATA's default, never overridden by the driver, T84 / L200 of `odd/tasks/l5-two-way.md`) and stay as written, history (style 2). The style-0 table was built and the dependents re-measured; both sets follow, nothing replaced. Mesh: SONATA 400, shell N20, style 0 = T2 replicate 1; sources `logs/sonata_style0/t5/RESULT.md` (feature document L13), `t6/RESULT.md` (L16), `t8/REPORT.md` (L20). DECLARED UNCERTAINTY of the style-0 IEA-15 numbers, carried by reference (L11 of `odd/tasks/sonata-style0-adoption.md`; see also its L6, L8, L10): style-0 EI_edge is not mesh-converged at eta 0.45-0.50 (+1.41 % from SONATA mesh 300 to 400, +1.95 % from 400 to 500), eta 0.1 run-to-run scatter K 1.26e-5, net mesh mass excess within 0.5 % of M11 at 22 of 26 stations (0.10 +1.65 %, 0.20 +1.21 %) with its stiffness effect unmeasured, `noadh` unscreened, SONATA mesh 400 throughout; the shell is ONE mesh (N20) and nothing is mesh-converged. STYLE 2 -> STYLE 0 (same metric as each quoted sentence): (a) `:586-596` (S14 C): "SONATA 2026 on the yaml: GJ / deck 0.904 (eta 0.5), 0.957 (eta 0.8); EI_edge / deck 0.927 / 0.819; EA / deck 0.99" -> style 0 GJ 0.917 / 0.967, EI_edge 1.011 / 0.857, EA 1.077 / 1.022 (and EI_flap 0.880 / 1.000 -> 0.949 / 1.024); the same passage's "SONATA 2021 gave EI_edge ~1.02" is a different SONATA / ANBA4 commit and filler (report E8) and no inference is drawn from the two numbers side by side. (b) `:697-705` (S16, eta 0.8): "SONATA-2026 with its own TE adhesive 0.957, without adhesive 0.815, solid 3D bonded 0.810" -> style 0 0.967 with, 0.826 without (0.826 vs 0.815 is 1.1 %, inside the solid's own 1.2 %: the solid does not decide between the styles; `noadh` unscreened, no convergence evidence), the solid 0.810 is unchanged (stored, own mesh); "eta 0.5 GJ 0.68 (SONATA no adhesive) / 0.90 (SONATA-2026) / 0.94 (solid)": style 0 `noadh` 0.683, base 0.917 (raw K, T5 section 3), solid 0.943. (c) R3 / R4 (D19): R3 "S-1 EI_edge 8.57 %: deck TE filler stiffness": style 0 / deck EI_edge 0.919 (0.20-0.85), 1.021 at 0.50, shell / SONATA EI_edge 1.095 -> 1.039; R4 "S-1 EA 7.00 %: deck under-represents the yaml spar cap ~9 % at 0.50 (SONATA layer-end rounding)": the ~9 % is a style-2 parameter (CarbonUD -9.3 .. -7.3 % of the yaml, style 0 -0.28 .. +0.23 %, T2 mesh05 / T6 N04), style 0 / deck EA 1.059 (0.20-0.85) and 1.077 at 0.50 against shell / deck 1.064 / 1.089, shell / SONATA EA 1.076 -> 1.005; the inference that the deck carries the reduced cap stays an inference (N01); the registry explanations and test results are unchanged (X03). (d) L133 / L134 (S-7 BD ratio deck / own adhesive / as written 0.9568 / 1.0066 / 1.2203; 1-D SONATA 1.054, as written 1.244): style 0 0.9568 / 0.9949 / 1.2028, 1-D 1.0407 / 1.2245 (T5 D22; the style-2 control of the same job reproduced L133's numbers: PASS); couplings move the BD ratio 0.86 pp in the control. The S-7 anchor value 17.64 %, its band, the attribution terms of L133 / L134 and the S-1 GJ deficit of R1 (shell vs the deck) are deck-referenced and are NOT changed; the shell / SONATA GJ residual over 0.20-0.85 is 0.951 -> 0.938 (farther from 1) and the outboard (0.70-0.80) is the same in both (0.805-0.863). No independent arbiter exists for the BeamDyn S-7 ratio (CalculiX S8R equals the shell). Row-34 note and `docs/validation/contract.yaml` carry the same style-0 sentence as free text (values, band, verdict, digest unchanged; `tools/validation_matrix.py check` before and after identical). THE REPORT'S READING, quoted with its stated strength (`logs/sonata_style0/t8/REPORT.md` section 4.4, feature document L20; the worker's reading of the evidence, not an adoption, and the user's S2 rule, which of the three represents the physics, stays with the evidence): (1) style 2 is rejected as a representation of the yaml layer content on the spar-cap area evidence (strong: 7-9 % of the cap lost by a tool parameter, three independent references, closed-form cause; the deck inheriting that deficit in EA and EI_flap is moderate, inferred through one reproduction, N01); (2) style 0 is closest in cap area, EA and mass (strong for cap area and EA on IEA-15, moderate for mass); (3) the evidence does NOT support a single best table for all four stiffnesses: style 0 EI_flap is 0.940 of the independent thin-wall integral at 0.25-0.65 and 0.884 at 0.50 / 0.60 (cause not identified, not the cap area), its EI_edge carries about 2 % of unconverged mesh at 0.45-0.50, and GJ separates none of the three. The two measurements that would decide it do not exist: an independent 2D / 3D section solve of EI_flap and EI_edge at 0.25 / 0.40 / 0.50 / 0.60, and a 2021-pipeline SONATA run at `cutoff_style` 0 or NREL's own SONATA input (N01, Q2). Open questions Q1-Q10 of the feature document stay open and are not resolved here (Q1 whether style 0 replaces the SONATA reference text and q0, Q2 / N01 the deck's own `cutoff_style`, Q7 mesh evidence, Q10 the residual F1 linear term); adoption of the style-0 table is the user's decision, and no verdict, anchor, band, tolerance, registry entry or closure of this document is changed to style 0 by this entry.
