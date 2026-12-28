# L3 closure: blade structure, sensitivity first

Step 2 of `odd/tasks/thesis-validation-plan.md` (L3, IEA 15 MW official blade). Store `docs/validation/`, tool
`tools/validation_matrix.py`. Model history and diagnosis of the reds: `odd/tasks/blade-input-audit.md` Handoff 10.

## Specs

- S1 (user, verbatim): "vamos con L3"
- S2 (user decision, option chosen verbatim): "1. Sensibilidad primero (recomendado)" — "Re-medir las stale y auditar las pendientes. Para cada red, medir su efecto en torque/potencia con BEM rígido y twist perturbado (barato, no depende de L5). Si el efecto es chico, se declara como limitación. Si es grande, recién ahí se toca el modelo (cierre TE fiel, T37)."
- S3 (thesis plan step 2 acceptance): 5 %; every remaining red gets its torque/power sensitivity measured and is declared as a limitation (EA: no torque path, declared).
- S4 (repository physics discipline): no pass band widened; a moved anchor is a finding; `regression --write` never over a moved residual without reporting it.
- S6 (user L4, verbatim): "si hay opcion de mejorar el modelo hay que mejorarlo. Las formas modales son muy importantes porque luego voy a necesitar hacer analisis de frecuencias en rotacion para ver como esas viraciones modifican o no la se~nal de torque. una pala 10% mas blanda (no se contra que referencia) hace que sus oscilaciones sean diferente 10% diferentes a la respuesta fisica"
- S7 (user L5/L6): second blade from the official repositories to tell model defects from solver-core defects; option chosen verbatim: "1. IEA-3.4 antes de T6 (recomendado)".
- S8 (user choice for core-torsion C5, verbatim): "Cajón para validar L3; el BEM se decide en L5 (recomendado)" — S-7, S-1 GJ and twist vs Zhou are measured with the box rigid fit; the BEM feedback twist is decided at L5 with the C5 numbers.
- S9 (user choice, verbatim): "Importar ambos; Campbell contra BeamDyn p20 (recomendado)" — `sx_campbell` re-pointed to BeamDyn p20 per rpm, `sx_mesh_convergence` with its artifact regenerated at HEAD.
- S10 (user, verbatim): "recuerda que puedes usar las dos palas ademas de ejemplos teoricos para comprobar los analisi hechos" — every L3 analysis is checked on IEA-15 and IEA-3.4 plus a closed-form case.
- S11 (user choice, verbatim): "Arreglar la introducción de carga primero (recomendado)" — "Tracción de borde equivalente en trabajo, ponderada por longitud de arco, y media del anillo también por arco. Primero se valida en el tubo que converja al refinar; después se re-corren las dos palas y recién ahí van los veredictos."
- S12 (user choice, verbatim, supersedes the metric of L12(4) and the cure of S11): "Estación interior vs nodo BeamDyn (recomendado)" — BeamDyn exports the displacement of a node 2-3 tip chords inboard; it is compared with the shell's arc-weighted ring mean at that same z, on both blades.
- S13 (user choice, verbatim, after P2 refuted in T10c-station): "LC1+LC4 en estación; LC2/LC3 diagnóstico (Recomendado)" — S-2 asserts LC1 and LC4 at the interior station vs BeamDyn p60 with K3 5 %; LC2 / LC3 are printed as diagnostics with the reason (point-load introduction without MPC, P2 refuted) written in the test and the store.
- S14 (user choice, verbatim): "Una corrida es 0.0625 de LC1/LC4 (Recomendado)" — same predeclared rule one mesh level finer; outside 5 % -> rejected, crossing again -> stays undecided.
- S15 (user, verbatim, session 19): "vamos con a y b, y lo demas dejalo bajo tu criterio." — (a) twist read with the box (caps + webs) rigid fit in S-7 and S-1 GJ; (b) EI_edge extractor checked against an extractor-free energy measure; the rest (guards, group 23 verdicts, LC4) at the parent's criterion.
- S16 (user, verbatim, session 19): "luego dime como estamos en vistas a poner esto en produccion para hacer analisis fsi de turbinas eolicas para ver la influencia de la deformacion en el torque"
- S17 (user choices, verbatim, session 21): "0.95 (el de la predicción T8) (Recomendado)" and "Falla: 'no identificable' (Recomendado)" — group 23 BeamDyn p20 rows pair by the combined MAC (Hungarian); a pair is identified when the MAC of the BeamDyn mode's dominant family vector (bending for F/E, twist for T) is >= 0.95; below it the row fails as not identifiable (store undecided), otherwise the 5 % frequency bound is asserted.
- S5 Done means: `contract --level L3` closed, or every open entry listed with its cause and, for reds on a torque path, its measured torque/power sensitivity.

## Starting state (2026-10-26, HEAD 332c69f, `contract --level L3 --rows`, `logs/check/l1l2/contract-L3-start.txt`)

L3 [open]: undecided 10, stale 15, unaudited 9, absent 2; gaps 1 blocking (`rotating_modal_shift`).
Stale rows carry `audited_rev 9f72c6b` (before the cap-arc / nd_arc geometry commits e6327ec, 028d717 and T40
d81931b/a4b3ca2). Known reds (blade-input-audit Handoff 10 / T25): S-7 1.0717, S-1 GJ 10.74 %, S-1 EI_edge 8.01 %,
S-1 EA 6.68 %, S-2 LC1 uy 5.26 %, LC4 uy 5.48 %, V-02 1F/1E reference conflict. In: S-4 (1F/1E/2F within 2.4 %),
masses, rated tip twist 1.044 x Zhou.

Torque paths: twist (S-7, S-1 GJ, rated twist vs Zhou); edgewise (S-1 EI_edge, S-4 1E); flapwise (S-1 EI_flap,
S-2, S-4 1F); EA none (declare); mass (V-03, V-05).

## Tasks

- T1 | S2 S4 | parent, SLURM | done (store pass 1, 2026-10-27; see "Store pass 1 result") | Re-measure stale groups at HEAD (`regression --group G --scope <row nodes>`, no `--write`): 38 S-1, 34 S-7, 39 S-2, 40 S-4, 41 V-03, 42 V-05, 32 V-02, 20 anchor beam; restamp unchanged rows, report moved ones.
- T2 | S2 S4 | parent | split into T12 (group 5) and T13 (group 23 + Bernardi); S-2 LC2/LC3 in T10 | Audit group 23 (CCX parity, Bernardi, Escalera) and group 5 (mesh convergence) rows; decide S-2 LC2/LC3 undecided.
- T12 | S4 S10 | parent, SLURM | in progress: 6281be1 (residuals print first; `tools/diagnose_g5_mode7.py` MAC vs frequency pairing); predictions `logs/check/l3/g5/PREDICTION.md` P1-P5; SLURM 11625834 (MAC) done: mode 7 is a pairing artefact (section "T12 RESULT"); test to pair by MAC before 11625835 starts | (worktree `wt/l3-g5`, branch l3/g5-mode7 from 4b29bc2) Group 5: the residual lines never print because the coarse->medium monotonicity assertion fails first on CCX mode 7 (0.89 / 1.01 / 1.01 %, T29, `logs/check/t29/g5-11623984.log`). Print the residuals before that assertion (no bound moved), then audit mode 7: which mode it is, whether the AE/CCX pairing is right, and why its gap plateaus; prediction written before the run.
- T13 | S4 S10 L12(3) | worker, SLURM | in progress: worker commits on l3/g23-bernardi-p20 (pairing fix RED->GREEN `test_matched_pairs_order.py`; Bernardi -> `test_blade_modal_frequencies_match_beamdyn_p20` rows .3-.7 = 2E 3F 1T 3E 4F, 1F/1E/2F left to S-4; 11 rows undecided; CCX binary is 2.20 not 2.23, label made version-neutral; static row has no BeamDyn twin); SLURM 11625842, `logs/check/l3/g23/PREDICTION.md`; USER: static CCX row non-validation?, known-red re-record if a p20 row is red | (worktree `wt/l3-g23`, branch l3/g23-bernardi-p20 from 4b29bc2). Inventory (contract --rows): 5 CCX modal rows `.0-.4` + 1 CCX static, unaudited; 8 Bernardi rows `.0-.7`, undecided. **Audit finding (before any run):** `_matched_pairs` (test file :329) sorts the Hungarian pairs by gap and returns the n smallest, so row `.k` is the k-th best-matching pair, not mode k+1: the 5 CCX rows are the best 5 of 10, a selection biased to green (the defect T29 removed from group 5); pairing is by frequency only (group 5 T12 tests whether that swaps near-degenerate modes). BeamDyn p20 parked references: `tests/IEA15MW/of_bd_modal/` (`iea-p20-r0-h0-dt0.005-F1000`, tools `tools/of_bd_blade_modal.py`, `tools/bd_rotating_freevib.py`, S-4 test `tests/test_iea15mw_s4_rotating_modal.py`). | Group 23: re-point the Bernardi rows to BeamDyn p20 modes (L12 (3)); audit the CCX parity rows (modes 0-4, static) and give them a second arbiter (BeamDyn p20) where the quantity allows it.
- T14 | S4 | parent | prediction written (section "T14 delta-f prediction"); run pending | Delta-f centrifugal (L15 item 2): write the prediction (HubRad 3.97 m share of the parked->rated shift, per mode) before any run.
- T3 | S5 | parent | done: gap bounded with both S-4 rows; shift delta-f 7-13 % below BeamDyn noted | Gap `rotating_modal_shift`: its cause was "no row"; group 40 rows exist, link them and set the status.
- T4 | S2 S3 | parent | done: twist +0.34 %, flap -0.34 %, edge 0.005 % torque | Sensitivity tool: rigid BEM at rated with the twist distribution perturbed by each red's effect; torque/power deltas.
- T9 | S7 S4 | parent/worker | in progress: (a) d7d000e, (b) 188c997, (c) S-1 + modes measured 94237f7; modes refuted; H6 held (secondary), audit fix b9192df, yaml Bredt 0630e71; mesh Bredt 863ff38 (mesh = yaml), H7 refuted, FE torsionally soft 0.65-0.85 (twist integral); element vs distortion open (Handoff 4) | Second blade IEA-3.4-130 before T6 (T17 of blade-input-audit; v1 yaml at IEAWindSystems commit 824f8d6, 2 webs, glass caps, SONATA 6x6 = same chain as the 15; ANBA mass structural only, issue #5): (a) pre-register the expected signed biases (EA, EI_flap, EI_edge, GJ outboard, 1F/1E/2F) from the IEA-15 diagnosis; (b) ingest + input/mesh audit (clamps the 15 never binds); (c) S-1 section vs its SONATA 6x6 and S-4 modes vs its OpenFAST deck; (d) T6/T7 must then improve both blades. BECAS blades (10, 22: 3 webs) out of this task. [2026-12-21: the SONATA convention / numbers here are `cutoff_style` 2; style 0 beside them, see L35]
- T6 | S6 S4 | parent/worker | pending | Cap chamfer (SONATA convention, blade-input-audit Handoff 8 item 1): write the prediction (EA, EI_flap, S-2 LC1/LC4, 1F) first, section check vs the SONATA PDF, then the FE anchors. Target: flap -5.5 % and EA +6-9 % reds. [2026-12-21: the SONATA convention / numbers here are `cutoff_style` 2; style 0 beside them, see L35]
- T7 | S6 S4 | parent/worker | pending | Faithful T37 TE closure (bond-line keypoint + solid closure; Handoff 9 item 3, predicted +5..7 pt GJ at 0.7-0.9): prediction, section check, then S-7 / S-1 GJ / torsional mode. One rule at a time, after T6.
- T8 | S6 | worker + parent | done (section "T8 RESULT"); prediction written (section "T8 prediction"); extraction from the existing .lin, shell modes es 0.25 on login | Mode-shape rows: MAC per mode (1F 1E 2F 2E 1T, parked and rated) of our modes vs BeamDyn p20 mode shapes; frequencies alone do not pin the shapes the rotating torque analysis needs.
- T10 | S10 S4 S11 S12 | parent, SLURM | in progress (branch l3/pass2-s2-ring; a 9814a37, b e8a922b, c-tube 958df43; c-station pending, Handoff 6; step 4 test drafted uncommitted in this worktree (`TestS2InteriorStation`, `tests/support/s2_station.py` + 8 unit tests green), committed only after P1/P2; BeamDyn node `result.json` must be copied into `tests/IEA15MW/bd_static/*-nodes/`) | S-2 tip-ring-mean metric (S12: interior station, predeclared in "T10c-station predeclaration"): (a) closed-form tube, ring mean vs Timoshenko and node-vs-ring spread under the S-2 load introduction; (b) node / ring mean on both blades at es 0.25 / 0.125, IEA-3.4 BeamDyn static LC1-LC4 as its reference; (c) test asserts the ring mean LC1-LC4 vs BeamDyn p60, LC2/LC3 verdicts, store rows.
- T11 | S9 | parent | pending (own session, after the full suite 11625665) | Import `sx_mesh_convergence` (artifact regenerated at HEAD) and `sx_campbell` re-pointed to BeamDyn p20 per rpm into the L3 store.
- T15 | S15 S8 S10 | worker | done: box option, P2 refuted on the 15 (section "T15/T16 RESULT") | (a) Box kinematics: `rigid_rotation_fit` on the box nodes (element sets containing SPAR or ending in _SW, as `tools/l3_twist_integral.py box_region`) for the S-1 GJ twist rate (`tools/run_s1_sectional.py ea_gj_from_static_response`), the S-1 tangent-frame EI (`sectional.py _ei_tangent_frame`) and S-7 (`section_twists_deg`); all-node kept as an option and printed beside. Closed forms first (Bredt tube, prismatic), then both blades at es 0.25. Prediction in "T15/T16 prediction".
- T16 | S15 S10 | worker (with T15) | done: edge energy 1.0002 (P4), flap 0.937 (P5), torsion energy tip-dominated | (b) Extractor-free energy check from the same solves: W_FE = 1/2 F.u (tip edge, tip flap, pure torque) vs W_beam = integral M^2/(2 EI_ref) ds (T^2/(2 GJ_ref)) with the BeamDyn 6x6, both blades; plus the closed-form tube. Reported per load case, not asserted until the predictions are checked.
- T17 | S16 | parent | answered in chat (session 19) | Production-readiness assessment for FSI torque studies, after T15/T16.
- T18 | S15 | parent | done: group 23 verdicts, LC3/LC2, stale rows restamped, g5 audited; guards re-pin waits on T19; merge integration in this session | Parent's criterion: frame-tear guard to the current mesh signature (root tear healed), axis check limited to identifiable rings with the reason written; group 23 verdicts (`regression --group 23 --write`) and merge of l3/g5-mode7 + l3/g23-bernardi-p20; S-2 LC4 left undecided with its trend (no es 0.0625 rerun).
- T21 | S6 S17 | parent, SLURM | done (session 21, branch l3/t21-mac-pairing; test dd400ed, tooling 01d3106 + 73b2b19, store/registry in the closing commit; section "T21 RESULT") | Group 23 BeamDyn p20 rows paired by MAC against the T8 eigenvectors (fixture from `logs/check/l3/t8/bd-parked.npz`), not by frequency; then re-verdict .5-.7.
- T19 | S15 | parent/worker | done (session 20, branch l3/t19-ring-fit; section "T19 RESULT"; production twist unchanged by user decision L31, left to L5/C5) | Node-count-independent ring fit (arc-length weighted) for the section rotation: guards' monotone step (T18), C6 tip strips, production BEM twist. Prediction first; after T15/T16.
- T5 | S3 S5 | parent | done: declaration section "L3 DECLARATION" | Declare the remaining reds with cause and sensitivity; `contract --level L3`; decide model work (T37) only if a sensitivity is large.

## Session 10 notes

- T1 jobs: `regression` for groups 23+5 (11625012), 34 (in 11625009), 32+20 (in 11625011); scopes in
  `logs/check/l3/scope-<g>.txt`, outputs `logs/check/l3/reg-<g>.json|.err`. Groups 38-42 declare no residual
  pattern (`regression` exits 2: "declares no residual patterns"), so they run as plain pytest on the row nodes
  (`logs/check/l3/pyt.sbatch`): 40 S-4 11625023, 38 S-1 11625024, 39+41+42 11625025; outputs `pyt-<g>.txt`,
  to be compared by hand with the values stored in `docs/validation/rows/<g>-*.yaml`.
- T4 design change: the production two-way coupling feeds back to the BEM only the deformed strip radius and the
  elastic twist (`fsi_participant.py` `_compute_deformed_geometry`; no precurve/presweep), so the sensitivity
  perturbs those two channels. Tool `tools/l3_torque_sensitivity.py` (one rated shell solve under the rigid
  production loads, as `test_bem_fsi_deformed_geometry.py::fsi`; then rigid-geometry BEM per correction).
  Job 11625022 (dev) with provisional inputs: twist ratio 1.0717 (S-7), flap error +5.26 % (S-2 LC1, sign to be
  confirmed by T1), edge error +8.01 % (S-1 EI_edge mid-span). Known from the existing test (one-way): twist alone
  -0.81 % power, deformed radii +0.85 % power (prebend straightening).

- T1 partial (332c69f): S-1 38: EI_flap, mass pass; EI_edge, GJ, EA fail (known reds). S-2 39 official, signed vs
  BeamDyn p60: LC1 uy -5.26 % (fail), LC2 uy -2.5 % (pass), LC3 ux +10.26 % (edgewise ratio test passes), LC4 uy
  -5.48 % (fail): our blade is STIFFER in flap and softer edgewise. V-03 41, V-05 42 pass. S-7 34: regression
  `changed` 7.2496 -> 7.1712 % (the documented T40 move, 1.0725 -> 1.0717, not new).
- T4b first run (11625022, provisional flap sign +5.26 %, wrong): rated one-way, tip elastic twist +3.758 deg
  (BEM sense, toward feather), dr -0.814..0 m; deformed vs rigid torque -4.40 %, thrust -9.09 %; twist alone
  -3.18 % torque, radius alone -1.36 %. Removing the S-7 twist excess (/1.0717): torque +0.34 % = 7.4 % of the
  flexible-minus-rigid torque delta. Edge channel (+8 %): +0.004 % (negligible). Flap re-run with the measured
  sign (-5.48 %, LC4) and edge +10.26 %: 11625034. Observation for L5 (not chased here): the production radius
  only shortens (dr <= 0) on a blade prebent upwind; the deformed-geometry test docstring says the radii grow.

- T4b signed run (11625034): flap error -5.48 % (LC4, ours stiffer), edge +10.26 % (LC3). Removing each red from its
  channel, rated one-way, torque (= power at fixed rpm) vs the deformed blade / as a fraction of the
  flexible-minus-rigid torque delta (-4.40 % of rigid): twist (S-7 /1.0717) +0.340 % / -7.4 %; flap (radius with
  u_y x 1/(1-0.0548)) -0.343 % / +7.5 %; edge +0.005 % / -0.1 %. The two torque-path reds cancel to ~0.00 % (sum of
  the separate cases, the combined case not run); the cancellation is coincidental, so each is declared on its own.
  Thrust: twist +0.59 %, flap -0.33 %. JSON `logs/check/l3/sensitivity-signed.json`.
- T1 done: S-4 40 all pass vs BeamDyn p20, values identical to T25 (parked 1F +2.33, 1E +0.56, 2F +0.20 %; rated 1F
  +1.85, 1E +0.44 %); the ElastoDyn MBC3 comparison (not asserted) reads -4.4..-7.8 %. Group 23: 11 same, 5 unmapped
  (escalera static deflection, bernardi 4-7: no residual printed). Group 5: unmapped, test exit 1 (the mode-6 gap
  finding of T25). Groups 32/20: see `reg-32.json`, `reg-20.json`.

## Handoff 1 (2026-10-26, session 10 close, ~175 k context)

**Resume.** Read this file only (Specs, Session 10 notes); logs in `logs/check/l3/`. Engram is down.
**Decision taken (user L4): improve the model (T6, T7) and add mode shapes (T8); declaration only for what stays red after them.** Superseded: threshold for "small" sensitivity. Parent recommendation: declare both reds (S-7 torsion,
S-2 flap) with no model work: each moves rated torque by 0.34 % (one order below the 5 % acceptance) and they
cancel; the 7.4 % share of the flexible-minus-rigid delta is stated in the declaration so L5 can carry it.
**Next, in order.** 0. Session 11: T9 (IEA-3.4: pre-registered biases first), then T6, T7 on both blades, then T8; items 1-3 below can run alongside. 1. Restamp the stale rows whose values did not move (S-1 mass/EI_flap, S-4 x2, V-03, V-05,
anchor beam 20, V-02 32 if `same`), record moved ones as findings (S-7 7.25 -> 7.17 %, T40). 2. T3: group 40 rows
exist -> `rotating_modal_shift` gap to `bounded` with the rows listed. 3. T2: group 23 unmapped rows and group 5
need a printed residual or a manual verdict; S-2 LC2 (-2.5 %, in) and LC3 (+10.26 %, the edgewise ratio test
passes with a different band: read it before deciding). 4. T5: declarations with the sensitivity numbers above
(EA: no torque path), then `contract --level L3`.

## T9 IEA-3.4-130 (session 11, 2026-10-26)

**Inputs and provenance (checked before any run).** Clone `$SCRATCH/IEA-3.4-130-RWT` (HEAD aacff39, windIO 2.1).
- yaml v1 = `824f8d6:yaml/IEA-3.4-130-RWT.yaml` (2025-09-26); BeamDyn deck `openfast/IEA-3.4-130-RWT_BeamDyn_Blade.dat`,
  21 stations, last touched in a42ea70 (2020-11-09, "BD input files, webs thick min 20 mm"); that commit also adds
  `yaml/figures/blade_section_*.png` (SONATA-style section plots, like the IEA-15 PDFs) and edits the yaml.
- The v2.1 yaml at HEAD embeds `structure/elastic_properties` = the same deck (K33, K66, mass 0.0 % at 0.1-0.9), not
  a recomputation; the `six_x_six` in a42ea70 is a 2-point placeholder. The deck is the only 6x6 of this blade.
- **The pair is consistent:** layer-by-name diff a42ea70 -> 824f8d6 finds no physical change in the blade (layup,
  webs, materials, outer shape): only `TE_reinforcement` (one ud layer, width 0.8 m, midpoint TE) split into
  `_SS`/`_PS` (0.4 m each, start/end at TE; equivalent), cap names capitalised, airfoil digits, paint fvf/fwf
  (cost only). An index-based diff first showed x5 thickness changes: an artefact of the inserted layer.
- Issue #5 ("ANBA mass structural only") concerns the TUM spreadsheet (ANBA) vs the ElastoDyn file, not the deck;
  the windIO model was a NREL conversion at the blade-structure level. ElastoDyn (PreComp, WISDEM) vs the deck:
  mass -3..+5 % mid-span, EI_flap +2.5..+26 %, EI_edge +6..+16 %: PreComp is not an arbiter here.
- Trap found: `tools/beam_reference.load_beamdyn_blade`/`load_elastodyn_blade` default `blade_length=117.0`
  (IEA-15); every 3.4 call has to pass its axis length (63.0 m in the yaml reference axis; deck eta is arc length).

**T9a pre-registration (written before any IEA-3.4 shell run).** Signed %, ours vs the deck, S-1 metric (mid-span
0.2-0.85, mean signed; mean |rel| in brackets for the 15), es 0.25, mid-surface skin, same code as the 15 at 1902eed.
Scaling rule: the cap-chamfer convention (blade-input-audit Handoff 8 item 1) removes ~t^2 per cap end pair, so
`dEA/EA ~ 2 E_cap t^2 / EA_deck`. Over eta 0.2-0.8 it gives **IEA-15 +7.8 %** (measured EA +6.56) and **IEA-3.4
+4.8 %** (glass ud E1 42 GPa, t 30-63 mm, w 0.8 m, cap EA share 68-94 %): ratio r = 0.62 for chamfer-driven metrics.

| metric | IEA-15 at HEAD | mechanism (15 diagnosis) | IEA-3.4 prediction | refuted if |
|---|---|---|---|---|
| EA(CLT) | +6.56 (6.68) | cap chamfer convention | **+4.8, band +3.3..+6.3** | >= +6.5 (systematic, not chamfer) or <= +2 |
| EI_flap | +3.8 (4.53; signed from 11622464, HEAD prints only mean abs) | chamfer + cap position | **+2.4 (r x 3.8), band 0..+4.5** | >= +5 or < -1 |
| EI_edge | -1.89 (8.01) | TE solid closure absent (T37 sonata_wedge +6.9 pt) | **-2, band -7..+3; mean abs scatter 5-9** | > +4 or < -10 |
| GJ 0.3-0.6 / 0.6-0.85 | -5.6 / -13.0 | TE solid region outboard (Bredt per wall) | **negative in both bands, outboard worse; -2..-10 / -5..-18** | either band >= -1 |
| mass | +2.26 (3.54) | foam/TE bands | **-3..+3** | outside +-4 |
| S-4 parked 1F / 1E / 2F vs BeamDyn modal | +2.33 / +0.56 / +0.20 | follows EI_flap, mass | **+1.4 / +0.5 / 0, each +-1.5** | 1F >= +3 or <= -1; 1E outside +-2 |

What each outcome discriminates. (i) EA and EI_flap scale with r (both within band): the flap/EA reds are the
chamfer convention, turbine-specific, and T6 applies to both blades. (ii) EA at ~ +6.5 % or more on a glass-cap blade:
a systematic bias of our section (mesher/CLT), T6 alone will not close it. (iii) GJ negative with the same outboard
shape: the TE closure (T7) is a modelling convention shared by both SONATA decks; GJ near 0 on the 3.4: the 15's
deficit is turbine-specific (its TE band geometry). (iv) Any metric off by the same % on both blades regardless of
r: suspect the solver core / extraction (but L1/L2 closed and S-4 within 2.4 % bound that). (v) Mesher or reader
clamps, guards or warnings that fire on the 3.4 and never on the 15: T9b findings, listed before any anchor.
Mesh: the 3.4 chord is 0.68-0.76 of the 15 at equal eta, so es 0.25 is coarser per chord; run 0.25 and 0.15 and
trust 0.15 if any S-1 metric moves > 1 pt.

**T9b ingest (188c997).** Vendored `tests/IEA-3.4-130-RWT.yaml` (824f8d6) and `tests/IEA34/reference/` (BeamDyn
blade + driver deck, 824f8d6 = a42ea70 bytes; Apache 2.0). Reader clamps the IEA-15 never binds, each fixed with a
RED test (`tests/software/mesh/test_yaml_materials_optional.py`, 4 passed; `check.sh quick` 75 passed):
(1) `Xt/Xc/S` required on every material (3.4 `resin`, `steel` lack them; unused by the blade) -> NaN;
(2) isotropic `G` required (`resin`, `steel`) -> E/(2(1+nu)); (3) `fiber_orientation` required on every layer
(absent on most 3.4 layers; the yaml path never consumes `fabricangle`, stackdb sets ply angle 0) -> 0 deg;
(4) exactly two `shell` components (15: outer + inner skin; 3.4: one) -> one or two.
Checked harmless: missing `ply_t` (triax, biax, ud) falls back to 1 mm, but `nPlies` is a float
(`continuous_layers`), so thickness is exact. Still name-driven (substring matching in `_add_components`): caps
`spar`+`ss`/`ps`, webs by `fore`/`rear` in the layer's `web` key (3.4: `Web_aft_*` belong to `fore_web` -> group 1,
keypoint b; `Web_rear_*` -> group 2, c); the input audit (mesh vs yaml) is the check that the mapping is right.
Input audit es 0.25 (`logs/check/l3/t9/audit-es025/`, 13592 nodes): 0.6 clean; 0.3: 42 fails (Shell_skin ply
1.41 vs 1.44 mm, chord -1.5 %, one cap-edge element where the yaml has balsa); 0.9 / 0.97: the ud layer missing in
the LE/TE panels, axial sum(Ex t ds) -26 % / -72 %, mass -54 %, 0 webs vs 2 at 0.97. **Cause: partial-span layers,
which the IEA-15 does not have (all its layers span 0-1).** 3.4: caps and webs on grid 0.1-0.94, LE/TE reinforcement
and all fillers on 0.1-0.8, each ending at a nonzero thickness (fillers 7-13 mm at 0.8). The mesh drops a layer
outside its grid (WISDEM convention, thickness 0); the audit's yaml side uses `np.interp`, which holds the end value:
the outboard fails are an audit artefact (fix: zero outside the layer grid), to confirm against the mesher rule at
the grid ends (abrupt or over one bay). Root 0-0.1: skin only (triax 65 -> 20 mm, paint), deck EA 11.3 -> 4.7 GN.

**T9c-2 result (worker, not committed yet; `tools/l3_s4_blade.py`, `tools/bd_rotating_freevib.py` beam `iea34`).**
Parked, Hz: ours es 0.25 0.7369 / 0.9485 / 2.1929, es 0.15 0.7364 / 0.9470 / 2.1936; BeamDyn iea34 p20 0.7565 /
0.9869 / 2.2703 (p15-p30 within 0.5 %; load and dt halved move <= 0.001 Hz; fit residual 0.25 vs 0.038 on the 15,
from unfitted modes above 8 Hz, a 14 Hz band leaves the three unchanged). **Signed vs BeamDyn (es 0.15): 1F -2.66,
1E -4.04, 2F -3.38 %. Pre-registration refuted** (+1.4 / +0.5 / 0): every mode is low, opposite to the 15. Same
code on the IEA-15 reproduces +2.33 / +0.56 / +0.20 % (job 11625095). Mode labels: shell beam-fraction 1.000
(1F, 1E, 2F, 2E, 3F), BeamDyn by dominant tip channel; no swap. Jobs: BD 11625092/113/147/173/174/214, shell
11625093/94/95.

**T9c-1 S-1 result (`tools/l3_s1_blade.py`, c2db0be; jobs IEA-15 11625089, 3.4 es 0.25 11625230, es 0.15 11625231).**
Same code on the IEA-15 reproduces the stored S-1 exactly (EI_edge -1.89 (8.01), GJ -10.74, EA +6.56 (6.68), mass
+2.26 (3.54)) and gives the signed EI_flap at HEAD: **+3.87 (4.53)**. IEA-3.4, signed mid-span (mean |rel|):

| metric | predicted | es 0.25 | es 0.15 | verdict |
|---|---|---|---|---|
| EA(CLT) | +4.8 (+3.3..+6.3) | +4.31 (4.33) | +4.38 (4.39) | **held** -> chamfer scaling r confirmed, outcome (i) |
| EI_flap | +2.4 (0..+4.5) | +0.76 (3.59) | +1.45 (3.48) | **held** |
| EI_edge | -2 (-7..+3), scatter 5-9 | -1.37 (4.70) | -1.82 (4.72) | **held** (scatter 4.7, just under) |
| mass | -3..+3 | +1.43 (2.34) | +1.49 (2.38) | **held** |
| GJ 0.3-0.6 / 0.6-0.85 | -2..-10 / -5..-18 | -13.9 / -31.8 | -13.4 / -32.2 | sign held, **magnitude refuted** (0.2-0.3: -60.6) |

The mid-span sections cannot explain the modes (EI_flap +1.5 and mass +1.5 give 1F ~ 0, measured -2.7). Outside
0.2-0.85 (es 0.15, signed % per station): EI_flap -19..-31 at 0.04-0.11 and EI_edge -18..-26 at 0.08-0.18 with EA
and mass within -5..+3; EI_edge -21 at 0.81-0.83; EA +48..+60 and mass +34..+43 at 0.93-0.95; EI -38..-100 at
0.96-1.0 (free-end curvature, not a section value). Same code on the IEA-15 root: EI_flap -2..-6, EI_edge -4..-14:
the 3.4 root deficit is not a generic extraction artefact.

**Post-hoc hypothesis H6 (not pre-registered; to be tested with a written prediction).** The 3.4 layers start and
end abruptly at their grid ends (caps 9.9 mm at 0.1 and 2 mm at 0.94; LE/TE reinforcement and fillers 1-17 mm at 0.1
and 7-13 mm at 0.8; webs at 0.1/0.94). The deck has 21 stations every 0.05 eta and BeamDyn interpolates linearly, so
the beam smears every start/end over 3.15 m (0.05-0.10, 0.80-0.85, 0.90-0.95), where it is stiffer and heavier than
the shell step. The shell sees the step at the grid end. That matches the station pattern above and the sign of
all three modes; the IEA-15 has no partial-span layer, so it never showed it. Not yet separated from: shear lag at
the abrupt cap start (real shell physics a beam lacks), and the GJ deficit (-29 % mean; torsion couples little
into 1F/1E).

**H6 pre-registration (session 12, written before any ramped run).** Correction to the premise: the shell does
not see a step. `update_internal_structure` (`yaml_to_blade.py:602`) resamples every layer onto the 50-point
reference-axis grid with zero outside its own grid, and the laminate is linear between grid stations, so the shell
already ramps over one grid interval: 0.0833-0.10, 0.80-0.8175, 0.94-0.955 (~1 m). The deck ramps over 0.05-0.10,
0.80-0.85, 0.90-0.95 (3.15 m). Prior from a decoupled Euler-Bernoulli beam on the deck scaled by the S-1 station
ratios (`tools/l3_beam_station_ratio.py`, es 0.15 json): all ratios <= 0.955 give 1F/1E/2F -3.4 / -5.4 /
-3.8 % (measured -2.66 / -4.04 / -3.38): the station deficits do explain the modes, mostly the root 0-0.20
(-2.8 / -3.6 / -2.3). Compared at the deck stations themselves (ours interpolated, no deck interpolation),
EI_flap is -20.9 at 0.05 and EI_edge -20.6 at 0.15, where no layer ends in either model: H6 cannot close those.
H6 bands set to ratio 1 (upper bound): +2.4 / +1.7 / +2.6; bands bridged between their neighbours (realistic):
+0.8 / +0.6 / +1.6. Ramped yaml (`tools/l3_h6_ramp_yaml.py` -> `logs/check/l3/t9/h6/`, never in tests/): each partial-span layer and web
becomes the deck's linear interpolation across each deck interval that contains its grid end (zero at 0.05,
yaml value at 0.10; yaml value at 0.80, zero at 0.85; t(0.90) to zero at 0.95), other keys held at their end.

| quantity (es 0.15, signed vs BeamDyn) | now | H6 predicts | refuted if |
|---|---|---|---|
| 1F / 1E / 2F shift | | **+0.8 / +0.6 / +1.6** | any shift < 0, or above +2.9 / +2.2 / +3.1 (bound + 0.5) |
| 1F / 1E / 2F after | -2.66 / -4.04 / -3.38 | -1.9 / -3.5 / -1.8 | (follows) |
| S-1 EI_flap, EI_edge at 0.0583-0.0917 | -19..-31 | rise toward the 0.0417 / 0.11 neighbours | no rise |
| S-1 at 0.0417 and EI_edge at 0.11-0.18 | -19, -18..-26 | unchanged within 2 pt (no layer end) | moves > 2 pt |
| S-1 EI_edge 0.81-0.83 | -21 | closes to the 0.75-0.78 level | stays below -10 |
| S-1 mass / EA 0.93-0.95 | +34..+43 / +48..+60 | shrink (less cap and web past 0.90) | grow |

If H6 holds as predicted it is real but secondary, and the modes stay 1.5-3.5 % low: the lever is the root
section 0.04-0.18, where mass and EA agree (+0.4 / +0.8 at 0.05) and EI_flap does not (-21). Same EA and mass,
less EI points at the axis about which the deck states EI (elastic centre vs reference axis, a parallel-axis
term EA d^2) before the material: candidate H7, to check on the deck's 6x6 off-diagonals at 0.0-0.15.

**H6 result (session 12; jobs modes 11625285, S-1 11625286, es 0.15; yaml `logs/check/l3/t9/h6/`).** Modes,
signed shift vs the unramped run: **1F +0.83, 1E +0.52, 2F +0.98 %** (predicted +0.8 / +0.6 / +1.6): held. Vs
BeamDyn now -1.84 / -3.55 / -2.43 %: H6 is real and secondary. S-1 rows: 0.0594-0.0927 EI_flap -23/-31/-29 ->
-16/-22/-22 and EI_edge +0.7..+1.3 pt (rise: held); EI_edge 0.81-0.83 -21.5/-21.7 -> +1.3/-0.7 (held); mass / EA
0.93-0.95 +43/+34 / +60/+48 -> +7/+4 / +11/+5 (held). **Refuted row: 0.0417 EI_flap -19.2 -> -10.9** (8.3 pt;
also 0.026 +2.3, 0.11 +6.7, 0.13 +3.6) while mass and EA there stay within 0.2 pt: the S-1 EI_flap of a root
station is not a local section value (the response extraction carries the neighbouring cap start), so the
"-21 % at 0.05 with EA and mass agreeing" that motivated H7 is partly the cap-start step. EI_edge 0.11-0.18
unchanged (-26..-20: held, this deficit is real and not H6). Side effects: mid-span EI_edge -1.82 -> +0.22 (the
0.80-0.85 stations), GJ 0.6-0.85 -32.2 -> -35.1, EI_flap 0.91-0.93 +8/-5 -> -10/-26 (free-end extraction zone).

**Audit fix (b9192df, 4 RED tests then 28 passed; rerun `logs/check/l3/t9/audit-es025-zero/`, job 11625287).**
Fails per station 0.3 / 0.6 / 0.9 / 0.97: 42 / 0 / 26 / 7 -> 42 / 0 / 14 / 0. The 0.97 artefact is gone. Left
at 0.9: caps 3.09 vs 3.01 mm (+2.7 %, tol 1 %) on every cap element, and F5 mass +1.2 % / axial +1.8 %: the mesh
samples each layer on the 50-point reference-axis grid (0.87, 0.905) and loses the yaml's own taper knots in
between. Real, small, mesher-side; the 0.3 fails are unchanged and still to read.

**Bredt of the yaml section (0630e71, `tools/l3_bredt_yaml.py`, worker; `logs/check/l3/t9/bredt/`).** Thin-wall
multi-cell, G12 t walls, mid-line offset by t/2 (outer mould line in brackets), vs BeamDyn GJ_sc (K66 condensed
over the shear strains). IEA-3.4: 0.2 -0.1 (+6.4), 0.3 -5.6, 0.4 -9.2, 0.5 -9.0, 0.6 -8.6, 0.7 -6.5, 0.8 -6.6,
0.85 -3.2 %: **the deck GJ is reachable from the yaml geometry** (it lies between the offset and the outer-line
Bredt); our shell FE is -13 / -32 % in the bands, well below. TE cell exterior wall = 61 % (0.5) / 55 % (0.8) of
the flexibility, LE cell 28-30 %, box 1-5 %, each web 4-6 %. IEA-15 control: -1.4 / -4.7 / -12.0 / -19.4 % at
0.3 / 0.5 / 0.7 / 0.8 (outboard a thin wall misses SONATA's solid TE fill), TE share 51 / 68 %.

**Mesh Bredt (session 13, Handoff 3 item 1; `tools/l3_bredt_mesh.py`, selftest: thin circle -0.0003 %, two cells =
`multicell_bredt`).** Same graph Bredt as `tools/bredt_gj.py model_bredt` on the S-1 element row (es 0.15, mid surface,
wall G t = A66), at the yaml-Bredt stations; FE = S-1 GJ (`s1-iea34-es0.15.json`) interpolated at the row z. FE vs
deck there: 0.3 -53, 0.4 -4.7, 0.5 -6.9, 0.6 -15, 0.7 -29, 0.8 -43, 0.85 -41 %.
**Prediction (written before the run).** (1) 3.4 mesh / yaml Bredt within +-5 % at 0.3-0.85 (same mid line; on the 15
the mesher A66 is within 1 % of the yaml stack, T27, and cell areas cost 2-3 pt). Then FE / mesh Bredt is -10..-35 %
at 0.6-0.85 and the outboard deficit is element or extraction, not section. Refuted if mesh / yaml < -5 % at
0.6-0.85 (mesher side: TE closure, offset; T7). (2) At 0.3 the FE -53 % is extraction (mesh Bredt near the yaml).
(3) IEA-15 control (es 0.25): mesh / yaml within +-5 % at 0.3-0.8, FE / mesh within +-10 pt.
**Result (jobs 3.4 11625341, 15 11625338; `logs/check/l3/t9/bredt/mesh-iea*.json`, `bm34c-*.log`).** Section = every
element the plane z crosses (a row picked by centroid z fails on the 3.4: its node rings are not at constant z, the
plane cuts the neighbouring rows, first runs left 0.28 / 0.78-0.80 open; the 15's rows are planar, same numbers both
ways). All stations close as 3 cells, no open wall. % vs deck GJ_sc at the row z:

| eta | 0.2 | 0.25 | 0.3 | 0.35 | 0.4 | 0.5 | 0.6 | 0.7 | 0.75 | 0.8 | 0.82 | 0.85 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3.4 mesh Bredt | -2.8 | -9.8 | -10.9 | -9.0 | -8.2 | -8.2 | -8.2 | -6.7 | -6.7 | -8.2 | -13.1 | -4.0 |
| 3.4 mesh / yaml | -3.1 | | -5.3 | | +0.7 | +0.9 | +0.8 | +0.3 | 0.0 | -2.3 | | -1.2 |
| 3.4 FE / mesh | | -67 | -44 | -14 | +4.8 | +4.7 | -2.7 | -17.7 | -21.0 | -32.7 | -32.0 | -31.1 |
| 15 mesh / yaml | | | +0.2 | | | 0.0 | | +0.4 | | +11.4 | | |
| 15 FE / mesh | | | -1.5 | | | -0.6 | | -4.2 | | +12.7 | | |

TE-cell share of the flexibility, mesh / yaml: 0.54-0.62 / 0.55-0.62 on the 3.4 (equal); 15 at 0.8 0.58 / 0.68.
Verdicts: (1) **held**: our 3.4 section is the yaml section in torsion (within 1 % at 0.4-0.85, -3..-5 % at
0.2-0.3), so the mesher (TE closure, offset) is not the 3.4 outboard GJ deficit; the deficit of the S-1 FE GJ
against its own section grows smoothly from -3 % (0.6) to -18 / -21 / -33 % (0.7 / 0.75 / 0.8) and stays there:
**element or extraction, and 3.4-specific** (the 15's FE tracks its section within 4 pt to 0.7). (2) **held**: at
0.25-0.35 the mesh Bredt is -9..-11 % and the FE -22..-71 %, the inboard extraction swing seen on the 15 (T39).
(3) **held to 0.7, refuted at 0.8**: the 15 mesh is +11 % over the yaml Bredt there, with a stiffer TE cell (share
0.58 vs 0.68); the 15's FE follows its mesh (+12.7 vs deck +1.5), so at 0.8 the IEA-15 S-1 GJ is near the deck by a
mesh-vs-yaml TE difference, not by agreement (the yaml Bredt is -19 % there; SONATA's solid TE fill). Not chased.
The T40 extractor was proven on prismatic tubes only (T39/T40, residual 3-14 % on long or oblique tubes from section
distortion); a short, thin tip section of the 3.4 is outside what it was proven on.
**Next (element vs extraction, no derivative):** the S-7-style integral on the 3.4: FE twist increment over
0.6-0.85 under the same shear-flow tip torque vs the integral of T / GJ of the mesh Bredt. Ratio ~1: the FE is
torsionally right and the S-1 station derivative is wrong there (extraction); ratio ~1.2-1.3: the FE is soft
(element, then a tapered closed-form tube through MITC4 at es 0.15).
**Result (worker, `tools/l3_twist_integral.py`; jobs 3.4 11625348, 15 11625349; `logs/check/l3/t9/twist/`).** Same
T40 shear-flow tip torque and linear rigid-rotation fit (`rigid_rotation_fit`, lstsq, so no large-angle bias) at every
mesh station; integrand T / (GJ t_z) (rate per arc length); mesh Bredt every 0.5 m (all closed); delivered torque
about the tangent 0.991-1.000e6 (3.4) / 0.962-1.000e6 (15) over 0.3-0.9. FE delta-theta / integral:

| band | 3.4 / mesh Bredt | 3.4 / deck | 15 / mesh Bredt | 15 / deck |
|---|---|---|---|---|
| 0.3-0.6 | 1.014 | 1.116 | 1.002 | 1.054 |
| 0.4-0.6 | 0.982 | 1.078 | 1.000 | 1.056 |
| 0.6-0.85 | **1.314** | 1.434 | 0.952 | 1.069 |
| 0.7-0.85 | **1.380** | 1.506 | 0.932 | 1.050 |

3.4 slices (0.05): 0.55 1.025, 0.60 1.043, 0.65 1.176, 0.70 1.237, 0.75 1.281, 0.80 1.530 (0.85-0.95 tip-affected:
1.09, 1.79; 0.25-0.35 inboard 2.67, 1.36). 15 slices 0.98-1.03 at 0.3-0.75, 0.93 / 0.88 at 0.75-0.85.
**Verdict: pre-registered "FE soft" reading holds** (1.31 over 0.6-0.85); the S-1 station derivative is right there
(its -18..-33 % is the same softness), and right at 0.4-0.6 for both blades. Caveat: the twist is a least-squares
rigid fit over all section nodes, so in-plane section distortion (no diaphragms; thin, tapered outboard 3.4 section)
reads as twist: "soft" = element stiffness **or** section distortion, not yet split. The 15 does not show it
(0.93-1.0), so it is specific to the 3.4 outboard geometry (chord ~2 m, TE cell area 0.09-0.14 m2 at 0.7-0.8).

**H7 on the deck side (session 13, Handoff 3 item 2; read of the 3.4 deck 6x6, no run).** The S-1 reference is
already the elastic-centre principal value (`beam_reference.load_beamdyn_blade` `ei_*_ec`: Schur complement of K33,
diagonalised). At 0.05 / 0.10 / 0.15 / 0.20 the elastic centre sits 0.14 / 0.42 / 0.51 / 0.40 m from the reference
axis along the edge direction (K23/EA; flap offset <= 0.04 m), so raw K44 is 1-15 % above the principal edge value
(6.66 vs 5.50e9 at 0.15) and that term is already removed; principal axes turn <= 11 deg (hi/lo 1.2-2.3), worth
<= 2 % on EI_edge. **H7 cannot explain the root EI_edge -20..-26 %: the deficit is ours (section or extraction).**
Next for the root: a yaml-side EI (line integral of E t about the elastic centre, as `t37_section_compare` does on
the mesh) at 0.05-0.20, to split section from extraction the way the Bredt pair does for GJ.

## Handoff 2 (2026-10-26, session 11 close, ~180 k context)

**Resume.** Read section "T9 IEA-3.4-130" only. Engram still down. Logs `logs/check/l3/t9/`, sbatch
`logs/check/l3/t9/job.sbatch` (runs "$@"); 3.4 jobs take 3-5 min (S-1) and ~10 min (modes) on `sequana_cpu`.
**State.** T9a/b done; T9c measured: S-1 sections as predicted (EA chamfer scaling holds on a glass-cap blade, so
T6 applies to both); GJ much worse than predicted; parked modes -2.7 / -4.0 / -3.4 % vs BeamDyn (refuted).
**Next, in order.** 1. Test H6 with a prediction written first: a "deck-equivalent" copy of the 3.4 yaml (under
`logs/check/l3/t9/`, never in tests/) where every partial-span layer ramps linearly to zero over the adjacent deck
interval (0.05-0.10, 0.80-0.85, 0.94-0.95) instead of stepping; re-run `tools/l3_s4_blade.py` es 0.15 and
`tools/l3_s1_blade.py`. H6 predicts 1F/1E/2F move toward 0..+1.5 % and the 0.04-0.18 / 0.81-0.83 EI deficits close.
If the modes stay low: shear lag at the cap start, then the GJ deficit. 2. Fix the input audit's yaml side: a layer
is zero outside its grid (`np.interp` holds the end value today); RED test with a partial-span layer, then re-run the
3.4 audit (the 0.9/0.97 fails should vanish; the 0.3 ones stay to read). 3. GJ: per-band Bredt of the 3.4 section
(`tools/bredt_gj.py` lives on `fix/cap-arcs`) vs K66 before blaming the TE closure; the 3.4 has a 0.8 m ud TE band.
4. Then T6/T7 on both blades (S6), T8. Uncommitted: `tests/IEA34/bd_freevib/` (generated inputs, rebuilt by
`tools/bd_rotating_freevib.py build --beam iea34`; kept untracked as for the IEA-15).

## Handoff 3 (2026-10-26, session 12)

**State.** Handoff 2 items 1-3 done (H6 held and secondary; audit fixed; yaml Bredt). The two blades agree on
the mid-span section signs (EA, EI_flap, EI_edge, mass, GJ outboard-worse), so T6/T7 apply to both; they differ
in the modes, and the beam check (`tools/l3_beam_station_ratio.py`) puts that in the 3.4 root sections, not in
the eigen solve. **Next, in order.** 1. Mesh-side Bredt on our 3.4 section (generalise `tools/bredt_gj.py`
`model_bredt` from `fix/cap-arcs`): mesh Bredt ~ yaml Bredt with FE low -> element or GJ extraction (then a
closed-form thin tube through the FE extraction); mesh Bredt ~ FE -> mesher TE closure / offset = T7. 2. Root
0.04-0.18: EI_edge -20..-26 is real (H6-proof); check the deck 6x6 axis (elastic centre vs reference axis,
off-diagonals at 0.0-0.20) before our section (H7, weakened for EI_flap by the refuted row). 3. Then T6/T7 on
both blades, T8.

## Handoff 4 (2026-10-26, session 13 close, ~165 k context)

**Resume.** Read section "T9 IEA-3.4-130" from "Mesh Bredt (session 13" to this handoff. Engram: `l3/t9/mesh-bredt`.
**State.** Handoff 3 items 1-2 done: the 3.4 mesh is the yaml section in torsion (Bredt within 1 %); H7 refuted on
the deck side (root EI_edge deficit is ours); the 3.4 FE is torsionally soft at 0.65-0.85 by 1.2-1.5x against its
own section with no derivative (twist integral), the 15 is not. Commits 863ff38 (mesh Bredt) and the twist integral.
**Next, in order.** 1. Split element vs section distortion on the 3.4 at 0.65-0.85 (prediction first): (a) the
least-squares fit residual per station (distortion makes it grow outboard) and the twist fitted on the box nodes
only (caps + webs) vs all nodes; (b) a tapered closed-form tube through MITC4 at es 0.15 with the 3.4 outboard
perimeter, wall G t and taper (extend `tools/diagnose_s1_gj_tube.py` / `tests/test_s1_gj_tube.py`); (c) element
quality of the 3.4 outboard rows (aspect ratio, warp of the quads at the TE / LE, es 0.15 vs 0.10). 2. Root
0.04-0.18 EI_edge: yaml-side EI (line integral E t about the elastic centre) vs mesh vs FE. 3. Then T6/T7 on both
blades, T8. The 15 at 0.8: mesh Bredt +11 % over yaml (stiffer TE cell), noted, not chased.

## Store action map (session 13, explore; built from docs/validation/*.yaml and validation_matrix.py logic)

All 34 L3 rows are blade structure only (no BEM/FSI file in L1-L3 `depends_on`; to confirm with
`git log 4809427..HEAD -- <depends_on>`). Row files were re-measured at d5d0fd2 but `contract.yaml` verdict notes cite
older values, so **14 of 15 stale rows changed value: new verdict, never restamp** (`validation-l3-b3-audit.md:23`);
only group 20 (identity) is a pure restamp. The full suite (`check.sh -q`) prints no residuals: values come from
`regression --group G --scope S` (groups 5, 20, 23, 32, 34) and `pytest -s` / `tools/run_*` (38-42).
Next action per non-trusted row (K3: > 5 % by >= 1 pp rejected; within 1 pp of 5 % without es 0.125 undecided):
- S-1 (38): EI_edge 8.01 rejected; EI_flap 4.53 in band -> es 0.125 then verdict; mass 3.54 trusted; GJ 10.18 rejected; EA 6.68 rejected.
- S-2 (39): LC1 5.26, LC4 5.48 -> es 0.125 then verdict; LC2 (2.54 row) and LC3 (+17 % edgewise) undecided: USER (metric: tip node vs ring spread 9-11 %).
- S-4 (40): parked 2.33/0.56/0.20, rated 1.85/0.44/0.06 -> new verdicts trusted; then gap `rotating_modal_shift` -> bounded with both row ids.
- V-03 (41) 1.14 trusted; V-05 (42) +0.23 trusted (sign flipped); S-7 (34) 7.25 rejected.
- V-02 (32) 7.09 / 8.84 vs TP-75698 (v1.0 blade): USER (v1.1 source or drop).
- Anchor beam (20): pure restamp after `regression --group 20`.
- Group 23: mass vs Escalera = UTD conversion (disowned): USER keep/drop; CCX modes 0-4 (0.01-0.12 %) and static (0.37 %) audit then second arbiter (BeamDyn p20 modes, `tools/bd_static_reference.py`); Escalera DLC 1.4 (xfail 13.2 %): USER drop/pin; Bernardi modes undecided: USER drop / re-point to p20.
- Group 5 mesh convergence: fails its own 5 % at the finest mesh (high modes): finding, USER before audit.
- Absent `sx_mesh_convergence`, `sx_campbell` (ElastoDyn targets): import or out of scope; Campbell re-point to p20 per rpm.
Single/no arbiter (28): S-1 x5, S-7, V-02 x2, V-03, group 5, group 23 x16, 2 absent. CalculiX can be a second arbiter
only for S-7 (`tools/ccx_blade_twist_arbitration.py` at es 0.25, not its 1.0 default; `test_blade_ccx_parity.py`
torsion); S-1 are section integrals (no FE). USER: does the official BeamDyn deck count as `reference_model`
(it does in 39, 40, 42 but is `published numerical` in 34, 38)? That alone settles S-1/S-7 arbitration.
`test_blade_ccx_parity.py` (6 static cases vs CCX) has no row nor group. L3 cannot print CLOSED with rejected rows:
it closes by S5 (every open entry listed with cause and torque sensitivity).
Missing capability rows (tolerances to fix before measuring): MAC per mode parked/rated vs BeamDyn p20 eigenvectors
(to generate) and CCX (`postprocess_ccx_modal.py:201`); 1T and 2E frequencies; centrifugal shift delta-f; Campbell 3-11
rpm vs p20; blade-only transient vs BeamDyn dynamic driver; damping per mode vs deck mu; ply stress if used; rated
twist vs Zhou (group 27, on no level): USER.
Procedure: verdicts are hand entries in `contract.yaml` (target, class, verdict, audited_rev, files, arbiters, note);
values by `regression --group G [--scope S] --write`; new rows: test, `extract --group G --write`, `regression --write`,
plus `groups.yaml`, `residual-patterns.json`, `levels.yaml`; gate `contract --level L3 --rows`.

## Store pass 1 result (2026-10-27, session 14, logs/check/l3/store-pass1/)

Measured at d50d64a / f1c9e91 (f1c9e91 touches only FSI/BEM, no L3 `depends_on`). Verdicts in `contract.yaml`:
- S-1 (es 0.25 / 0.125, mean |rel|): EI_edge 8.01 / 8.34 rejected; EI_flap 4.53 / 4.86 **trusted** (0.14 pp
  margin, refinement moves toward the ceiling); mass 3.54 / 3.64 trusted; GJ 10.74 / 10.70 rejected (signed -10.7,
  shell soft everywhere; was 10.18 before d81931b/a4b3ca2); EA 6.68 / 6.83 rejected. Arbiter -> reference_model.
- S-2 vs BeamDyn p60: LC1 -5.26 / -5.28 rejected; LC4 -5.48 / -5.90 rejected; LC2 node -2.54 / -3.56 and LC3 node
  +10.26 / +11.44 (ring mean +9.01 / +9.78) undecided until the test asserts the ring mean (pass 2). **Finding:** refinement
  moves every S-2 case away from BeamDyn, so the residual is not discretisation.
- S-4 parked +2.33 / +0.56 / +0.20 %, rated +1.85 / +0.44 / +0.06 % (1F/1E/2F) trusted. Centrifugal shift parked -> rated
  7-13 % below BeamDyn (1F -8.1 %, half of it the MBC3 HubRad 3.97 m): gap `rotating_modal_shift` bounded, delta-f row is pass 2.
- S-7 1.07171 (7.17 %) rejected, arbiter reference_model. V-03 -1.14 % trusted (xlsx, still single arbiter). V-05 +0.23 % trusted.
- Group 20 restamped (identity, margins same). V-02: group 32 removed from L3 (`levels.yaml`). Group 23: the two Escalera/UTD
  tests declared `non_validation_tests` and their rows removed by `extract --group 23 --write` (14 rows left).
- Not touched (pass 2 / user): group 23 CCX audit + second arbiter, Bernardi -> p20, group 5 (prints no residual; finding),
  the two absent sx files, S-2 ring-mean metric, missing capability rows (MAC, 1T/2E, delta-f, Campbell).

## Handoff 5 (2026-10-27, session 14 close)

**Resume.** Read "Store pass 1 result" and this handoff; Engram `l3/store-pass1`. Branch l3/core-torsion merged to main
(this session's PR); the full suite never completed on it (SLURM 11625408 / 11625463 TIMEOUT at 4 h, 73 % / 71 %, no
failures beyond the three known reds up to there): a full suite on main with `--time` 8 h is pending and is the first
check of the next session (crates/ changed: rotor_fsi.rs, rotor_physics.rs).
**Next, pass 2, in order.** 1. S-2 ring-mean metric (L12 (4)): the test asserts the tip-ring mean for LC1-LC4, then
LC2/LC3 verdicts (LC3 ring +9.78 % at es 0.125 -> rejected). 2. Bernardi rows -> BeamDyn p20 modes (L12 (3)). 3. Group
23 CCX rows: audit, second arbiter p20. 4. Group 5 prints no residual: make it print, then audit (finding: fails its own
5 % at the finest mesh). 5. Absent sx_mesh_convergence / sx_campbell: import or declare out of scope (USER). 6. Capability
rows: delta-f centrifugal shift (ours 7-13 % below BeamDyn), MAC per mode vs p20, 1T/2E, Campbell. Then T5 (declare reds
with torque sensitivity), T6/T7 model work per core-torsion.md.

## T10a prediction (written before the run, 2026-10-27, session 15, at 4b29bc2)

Closed-form check of the S-2 metric on prismatic thin-wall tubes (`tools/s2_ring_metric_tube.py`, the S-2 load
introduction of `tools/run_s2_static_cases.py`: tip force split equally over the tip-ring nodes, root ring clamped, es
0.25, L 117 m, isotropic wall). Reference: Timoshenko cantilever `P L^3 / (3 EI) + P L / (G A_s)` with the thin-wall
mid-line EI (exact segment integral) and A_s the walls parallel to the load (rect) or A/2 (circle). Cases: rect 4 x 2 m,
t 0.02, load along the 2 m (flap-like) and along the 4 m (edge-like); circle of the same perimeter, one direction.
Prediction: tip-ring mean within 1 % of the closed form in every case; the first-ring node (`argmax z`, the metric the
test used) within 1 % of the ring mean, and the ring max-min spread of the load-direction displacement < 2 %.
Refuted if the ring mean misses 1 %: then the ring mean is not the beam-equivalent translation and the L12(4) metric
needs a different estimator (finding, back to the user). A node-vs-ring spread > 1 % on a prismatic tube means local
load introduction alone produces the blade's 9-11 % node-vs-ring spread order, not the blade section.

## T10a RESULT (2026-10-27, login, `tools/s2_ring_metric_tube.py`, logs `logs/check/l3/t10a/L20.log`, `L117.log`, `L117-sv.log`)

| tube (L 117 m, 1 MN) | tip ring mean vs closed form | node `argmax z` vs ring | ring 1 depth inboard | Saint-Venant tip |
|---|---|---|---|---|
| rect flap (load normal to the 4 m walls) | **+1.241 %** | -1.654 % | -0.181 % | -0.424 % |
| rect edge (load normal to the 2 m walls) | +0.080 % | -0.390 % | -0.312 % | -0.308 % |
| circle | -0.274 % | -0.005 % | -0.279 % | -0.279 % |

L 20 m (0.1 MN): tip ring mean +322 % (flap), +74 % (edge), +0.40 % (circle); 2 depths inboard +2.8 / -0.01 / -0.25 %.
**Prediction refuted for the flat-walled tube.** A tip force split equally over the ring pushes flat walls out of
their plane (no end diaphragm); the tip ring mean carries that plate bending (~0.55 m on the 4 m flange, independent
of L), which decays within about one section depth (Saint-Venant). The circle (no flat wall normal to the load) holds
the prediction. The `argmax z` node is a corner of the rect tube: close to the beam by luck, not by construction.
Estimator `saint_venant_tip` (`tools/run_s2_static_cases.py`): ring means at 1, 1.5, 2, 2.5, 3 x the tip-ring extent
inboard, cubic in z, evaluated at the tip: within 0.43 % of the closed form in all three; its residual equals the
inboard rings' uniform -0.2..-0.4 % (element / thin-wall), not the estimator. Consequence for L12(4): the tip-ring mean
is the beam-equivalent for distributed loads (LC1, LC4) but not for the tip loads (LC2, LC3) on a flat-walled section;
T10b measures the size of that term on both blades before the metric goes back to the user.

## T10b prediction (written before any blade number, 2026-10-27, session 15; jobs 11625682-85 + BeamDyn 3.4 chained)

`tools/s2_ring_metric_blade.py` on IEA-15 and IEA-3.4, es 0.25 / 0.125: node, tip-ring mean, `sv` (rings 1-3 tip chords
inboard) and `sv_far` (3-6 chords); IEA-3.4 reference: BeamDyn v5 p60 static, scales 1e-4 / 2e-4
(`tools/bd_static_reference.py --blade iea34`). Tip chord 0.50 m (15, tip ring 16 nodes), 0.20 m (3.4, 12 nodes).
P1 (estimator stable): `sv_far / sv - 1` within 1 % in every case, blade and mesh; else the decay is longer than the
tip chord and `sv` is not admissible on that blade (finding).
P2 (distributed loads): LC1 and LC4 tip-ring mean within 0.5 % of `sv` (no load introduction at the tip).
P3 (tip loads): LC2 and LC3 tip-ring mean above `sv` (same sign as the tube), by the local term; node vs `sv` moves with
the node's position on the ring, so the known node-vs-ring 9-11 % (LC2) is mostly that local term.
P4 (both blades): the 3.4 shows the same signs as the 15 for P2-P3. No verdict vs BeamDyn is predicted here; the S-2
verdicts are written after the metric decision (L12(4) revisited with these numbers).
BeamDyn linearity gate (as K9): the two scales agree within 0.1 % per case, else that case has no 3.4 reference.

## T10b RESULT (2026-10-27; SLURM 11625682-85 shell, 11625690 BeamDyn 3.4; `logs/check/l3/t10b/*.json|log`,
`logs/check/bd_static/iea34/*/result.json`; tube refinement `logs/check/l3/t10a/L20-es*.log`)

Signed error vs BeamDyn p60, node / tip-ring mean / sv (`saint_venant_tip`):

| blade es | LC1 gravity | LC2 tip flap | LC3 tip edge | LC4 distributed |
|---|---|---|---|---|
| 15, 0.25 | -5.26 / -5.04 / -5.33 | -2.54 / +1.83 / +0.41 | +10.26 / +9.01 / +8.49 | -5.48 / -5.06 / -5.76 |
| 15, 0.125 | -5.28 / -5.07 / -5.18 | -3.56 / +3.09 / +0.94 | +11.44 / +9.78 / +9.02 | -5.90 / -5.46 / -5.74 |
| 3.4, 0.25 | +1.96 / +1.96 / +1.96 | +18.25 / +20.78 / +20.64 | +5.94 / +4.91 / +4.78 | -0.02 / +0.23 / +0.23 |
| 3.4, 0.125 | +2.04 / +2.05 / +2.05 | +15.37 / +19.18 / +17.59 | +6.92 / +6.30 / +5.97 | -0.50 / -0.27 / -0.41 |

BeamDyn 3.4 linearity gate: scales 1e-4 / 2e-4 agree within 0.04 % (LC2), < 0.001 % otherwise: PASS.
- P1 **refuted**: `sv_far / sv` reaches -2.5 % (15 LC4 0.125), -1.9 % (15 LC3), +1.6 % (3.4 LC2 0.125). The arithmetic
  ring mean steps where the ring node count changes (20 -> 26 nodes on the 15; same mechanism as core-torsion C6), and
  the cubic extrapolation amplifies the steps. `sv` is not admissible on the blades as built.
- P2 partly held: LC1 / LC4 ring vs sv within 0.3 % except 15 LC4 es 0.25 (+0.74 %).
- P3 held on both blades: LC2 / LC3 ring above sv in all 8 (+0.1..+2.1 %), and the node-vs-ring spread grows with
  refinement (15 LC2 node -2.5 -> -3.6 %, ring +1.8 -> +3.1 %). P4 held (same signs on the 3.4).
- Theory (tube L 20, es 0.25 -> 0.125): circle tip-ring mean +0.40 -> +1.00 % vs closed form, node vs ring -0.89 ->
  -1.26 %, ring 2 depths inboard -0.25 -> -0.04 %. Equal nodal forces are point loads on a Reissner-Mindlin shell
  (local deflection log-singular): the tip-ring term grows under refinement while the interior converges. This is a
  candidate cause of the pass-1 finding "refinement moves every S-2 case away from BeamDyn" for the tip-load cases;
  LC1 (consistent body force) moves 0.02 pp only.
- **Verdicts do not depend on the metric** (15, es 0.125, K3): LC1 rejected (5.07-5.28), LC2 in band (0.94-3.56),
  LC3 rejected (9.0-11.4), LC4 rejected (5.46-5.90) under node, ring and sv. The metric moves LC2 / LC3 by up to 4 pp.
- **Second-blade finding**: IEA-3.4 LC2 (tip flap) +15..+21 % softer than its BeamDyn, while its LC1 / LC4 flap agree
  within 2 %; the 15 shows the opposite pattern (distributed flap stiff 5-6 %, tip flap in band). Tip loads weight the
  outboard stiffness, distributed loads the inboard: the 3.4 outboard flap is soft (cf. T9c modes refuted). Not chased.
- Slice note: commit 9814a37 is 322 authored lines; the other 1852 are generated BeamDyn inputs (precedent: the 15's
  s1e-4 decks are tracked, other scales are not).

## T10c prediction (written before the run, 2026-10-27, session 15)

Load introduction (`tools/run_s2_static_cases.py`): tip load `distribution: arc` = uniform line traction on the free tip
edge (nodal forces by arc-length weight, `ring_arc_weights`); LC4 `distribution: area` = uniform surface traction per
slice (tributary-area nodal forces), included because its equal per-node forces are the same point-load defect.
Metric: arc-weighted tip-ring mean. Tube (L 20, es 0.25 -> 0.125): circle arc mean within 0.3 % of the closed form at
both sizes and moving < 0.2 pp between them (converges; equal-split moved +0.6 pp); rect flap keeps a local flange
term (physical for a line load on a free flat wall) but moves < 0.5 % of itself between sizes. Blades (T10c run):
arc tip mean moves < 0.5 pp between es 0.25 and 0.125 in LC2 / LC3 (equal-split ring moved 1.3 pp on the 15 LC2).
Refuted if the circle still drifts > 0.2 pp: then the line traction is not the cure and the metric goes back to the user.

## T10c RESULT, tube (2026-10-27, login; logs `logs/check/l3/t10a/L20-arc-es*.log`, `L117-sv.log`, `L117-es0125.log`)

**Prediction refuted, and the T10b mechanism with it.** On a uniformly spaced ring the arc-weighted line traction gives
exactly the equal nodal split (identical numbers to 6 digits), so the circle's +0.40 -> +1.00 % at L 20 is not a
point-load singularity. Reading: any edge load not tangent to the wall has an out-of-plane component on the free edge
(uniform y-traction on a circle: normal part ~ sin theta); its transverse-shear edge layer is of order t (0.02 m) and
es 0.25 / 0.125 do not resolve it, so the tip-ring value is mesh dependent under any non-tangent edge load.
L 117, es 0.25 -> 0.125, vs closed form:

| tube | tip ring | ring 1 depth inboard | ring 2 depths inboard |
|---|---|---|---|
| rect flap | +1.24 -> **+1.54** | -0.18 -> +0.10 | -0.43 -> -0.15 |
| rect edge | +0.08 -> **+0.29** | -0.31 -> -0.11 | -0.31 -> -0.12 |
| circle | -0.27 -> -0.09 | -0.28 -> -0.10 | -0.28 -> -0.10 |

Interior rings at >= 2 section depths converge to the closed form (error / 3 per halving); the tip ring on flat walls
grows. Without MPC (no rigid tip coupling) and without a shear-flow (wall-tangent) tip traction, the converging
comparison is at an interior station against BeamDyn's own displacement at that station. LC4 `area` weighting and
`ring_arc_weights` stay (they remove the node-count steps of T10b on non-uniform blade rings); not yet run on blades.

## Handoff 6 (2026-10-27, session 15 close, ~200 k context)

**Resume.** Worktree `/scratch/leahk/eduardo.donestevez/wt/l3-pass2`, branch `l3/pass2-s2-ring` (3 commits on origin/main
4b29bc2). Run with `export PYTHONPATH=$PWD/src` and the main checkout's `scripts/aeroenv.sh`; `src/_aeroelast/*.so` is a
symlink to the venv build (ignored). Read T10a/T10b/T10c sections above; Engram `l3/t10-s2-metric`.
**First check:** full suite SLURM 11625665 (8 h, main tree 3185da6 = origin/main, log
`fem-shell/logs/check/full-slurm-11625665.log`): compare with `scripts/known-red-full.txt`; no maturin rebuild while it runs.
**Next, T10c-station (S12), in order.**
1. Predeclare (before any number): station set 2 and 3 tip chords inboard (15: z ~ 116.0 / 115.5; 3.4: ~ 62.6 / 62.4);
   shell arc-weighted ring mean interpolated linearly in z between the two bracketing rings; tolerance 5 % (K3);
   convergence gate: es 0.25 -> 0.125 moves < 0.5 pp (tube: interior error / 3 per halving).
2. `tools/bd_static_reference.py`: option to set `NNodeOuts` / `OutNd` (beam.dat lines 82-83, <= 9 nodes) and the
   `N#TDxr, N#TDyr` channels; read the output nodes' initial z from the SumPrint `.sum`; pick the p60 GLL nodes nearest
   the stations. New dirs (`-nodes` suffix), never overwrite. Run LC1-LC4, 15 and 3.4, scales 1e-4 / 2e-4 (dev, ~4 min).
3. `tools/s2_ring_metric_blade.py`: add the arc ring mean at the BeamDyn node z (keep node / ring / sv for the record);
   use `distribution: arc` (tip) and `area` (LC4) or keep equal: decide in the predeclaration (interior should not care;
   measure both on the tube first, L 117, cheap). SLURM both blades, es 0.25 / 0.125 (~25 min).
4. Test `tests/test_iea15mw_s2_static_prescribed.py`: assert the station comparison for LC1-LC4 (official), docstring
   with the T10 history; `utd` param unchanged. Then store: K3 verdicts LC1-LC4, `regression --group 39`, and a new
   3.4 S-2 row is NOT added without asking (second-blade evidence stays in this doc unless the user wants rows).
Known so far (T10b, metric-independent at es 0.125): 15 LC1 rejected, LC2 in band, LC3 rejected (+9..+11 %), LC4
rejected; 3.4 LC2 +15..+21 % soft (tip flap) while its LC1 / LC4 agree within 2 %: second-blade finding for T9 / T6.
Then the priority list of L15 continues: delta-f centrifugal (HubRad), then twist (S8 box) re-measure, modes, T6/T7.

## T10c-station predeclaration (written before any station number, 2026-10-27, session 16, at c5bf453)

**Stations.** BeamDyn p60 single member, Gauss quadrature: its output nodes are the GLL FE nodes (checked in the run:
node 61 must reproduce `TipTD*`). Rule: the two GLL nodes nearest the tip whose tip distance is >= 2 tip chords (tip
chord = `tip_ring_scale`, 0.499 m on the 15, 0.199 m on the 3.4; T10c tube: interior rings >= 2 depths converge).
Geometry only (GLL in arc length, before any run): 15 nodes 57 / 56 at ~1.41 / 2.16 m (2.8 / 4.3 chords); 3.4 nodes 58 /
57 at ~0.44 / 0.76 m (2.2 / 3.8 chords). Nodes 53-61 are written for the profile; the station z is the node's initial z
from the BeamDyn reference mesh (VTK at init), not the GLL estimate.
**Shell metric.** Arc-weighted ring mean (`ring_mean_at(weighting="arc")`), linear in z between the two rings that
bracket the BeamDyn node z. Component: uy for LC1 / LC2 / LC4, ux for LC3; BeamDyn node uy = `N#TDxr`, ux = -`N#TDyr`
(same frame map as the tip). Linear response: displacement / scale, scales 1e-4 and 2e-4 must agree (gate as T10b).
**Load introduction.** Primary: tip `distribution: arc`, LC4 `area` (defined tractions, independent of the ring node
count that stepped in T10b). Secondary, same job: `equal` for LC2 / LC3 / LC4, to test that an interior station does not
care (Saint-Venant). LC1 is a body force (one run).
**Gates and tolerance.** Verdict per case on the 15 at es 0.125 with K3 (5 %; within 1 pp of 5 % stays undecided only if
es 0.25 -> 0.125 crosses the band). Convergence gate: the station error moves < 0.5 pp between es 0.25 and 0.125; a case
that fails it is a finding, not a verdict. The two stations must agree within 0.5 pp (a residual load-introduction
term would show as a station dependence); both are reported, the verdict uses the inner one (more chords from the tip).
**Predictions (from T10b, before any station number).** P1: arc vs equal at the stations within 0.3 pp in every case
(both blades, both sizes). P2: the convergence gate holds for all four cases on both blades (tip ring moved up to 1.3 pp
on the 15 LC2). P3: the 15 verdicts do not change: LC1 about -5.1..-5.3 rejected, LC2 within +-2 % in band, LC3 about
+8.5..+9.5 rejected, LC4 about -5.5..-5.8 rejected. P4: the 3.4 keeps LC2 at +15..+21 % (outboard flap soft) and LC1 /
LC4 within 2 %. Refutation of P1 or P2 sends the metric back to the user before any verdict is written.

## T12 RESULT, MAC diagnostic (SLURM 11625834, 32 min, CCX 2.20; `wt/l3-g5/logs/check/l3/g5/diag-11625834.log`, `mac.json`)

CCX modes 7 and 8 swap order between 0.5 and 0.35 m: at 0.5 m CCX 7 (4.179 Hz) is the 2nd edgewise mode (x 0.92, MAC 0.94
with AE 7); at 0.35 / 0.25 m the edgewise mode is CCX 8 (4.183 / 4.179 Hz, x 0.90 / 0.86) and CCX 7 is a y-translation mode
whose rotations are ~98 % about the span axis. The frequency pairing keeps CCX 7 <-> AE 7 (edgewise) with MAC 0.32 / 0.15: the
"0.89 / 1.01 / 1.01 %" is a pairing artefact. By shape: edgewise mode +0.89 / +0.39 / +0.25 % (converges); the y/torsion-
rotation mode +8.64 / +4.61 % at 0.35 / 0.25 m with MAC 0.63 -> 0.83 (the slow mode of the docstring, order ~1.4); at 0.5 m
its partner is not identifiable (best MAC 0.625, AE 10 +41 %). Modes 1-6 pair identically both ways (MAC >= 0.92 at 0.25 m;
mode 6 0.78 at 0.5 m), gaps 1-5 <= 0.14 % at 0.25 m, mode 6 +1.84 / +1.34 / +0.98 %. CCX 9-10: MAC 0.12-0.87, y + span
rotation, likely local shell modes.
Predictions: P1 refuted (H1 holds: pairing), P2 refuted as worded (CCX 7 is not one physical mode across meshes; the
edgewise mode is), P3 n/a, P4 held (0.625 -> 0.829). P5 pending (11625835). Consequence (predeclared): the test pairs by
shape. Caveat: CCX 2.20, not 2.23.

## T10c-station RESULT (2026-10-27, session 18; shell 11625753/54/55/74 at 8bc5ce7, BeamDyn nodes 11625750; `tools/s2_station_compare.py`, `logs/check/l3/t10c-station/{iea15,iea34}-compare.json`)

Signed % shell (arc ring mean, linear in z) vs BeamDyn p60 node; BeamDyn scales 1e-4 / 2e-4 agree (<= 3.9e-4 rel).
Inner (verdict) station: 15 node 56 (z 114.845, 4.32 chords), 3.4 node 57 (z 62.239, 3.82 chords); outer: 15 node 57,
3.4 node 58. Gates: conv = |es 0.25 - es 0.125|, stations = |inner - outer| at es 0.125, arc-eq at the inner station.

| blade case | es 0.25 | es 0.125 | conv (< 0.5) | stations (< 0.5) | arc-eq (< 0.3) |
|---|---|---|---|---|---|
| 15 LC1 | -4.883 | -4.894 | 0.01 | 0.05 | - |
| 15 LC2 | -1.416 | -1.932 | **0.52** | 0.43 | 0.13 |
| 15 LC3 | +6.601 | +6.731 | 0.13 | **0.55** | 0.03 |
| 15 LC4 | -4.728 | -5.046 | 0.32 | 0.21 | 0.10 |
| 3.4 LC1 | +1.990 | +2.086 | 0.10 | 0.10 | - |
| 3.4 LC2 | +5.466 | +4.464 | **1.00** | **4.06** | 0.16 |
| 3.4 LC3 | +2.443 | +3.123 | **0.68** | **0.66** | 0.01 |
| 3.4 LC4 | -0.836 | -0.818 | 0.02 | 0.09 | 0.18 |

Profile (es 0.125, primary): 15 LC2 -4.18 (node 53, 10.6 chords) -> -1.93 (56) -> +4.28 (tip); 15 LC3 +4.50 -> +6.73 ->
+9.84; 3.4 LC2 +0.94 / +1.70 / -0.28 (nodes 53-55, 8-14 chords) -> +4.46 (57) -> +20.7 (tip); distributed LC1 / LC4 flat
within 0.2-0.7 pp from 10 chords to the tip on both blades.
**Predictions.** P1 held but for one cell (3.4 LC4 outer station es 0.25, 0.43 pp). **P2 refuted** (15 LC2, 3.4 LC2,
3.4 LC3; the tip-load cases move 0.5-1 pp with refinement at every station, 8-14 chords included). P3: LC1 refuted
(-4.89, inside the band by 0.11 pp, predicted rejected), LC2 held (in band), LC3 held in kind (rejected) at +6.7 not
+8.5..+9.5, LC4 at the edge (-5.05; es 0.25 -> 0.125 crosses the band: undecided by the rule). **P4 refuted:** the 3.4
LC2 +15..+21 % lives in the last ~1.5 m (2 chords); at >= 8 chords it is within +-1.7 %, so it is a tip-zone effect, not
an outboard flap stiffness deficit.
**Consequence (predeclared):** P2 is refuted, so the metric goes back to the user; no verdict, test or store row is
written. Distributed loads (LC1, LC4) pass every gate on both blades; the tip point loads (LC2, LC3) do not converge to
0.5 pp and keep a station dependence 2-4 chords inboard (no MPC / rigid tip coupling, L18).

## T14 delta-f prediction (written before any delta-f run, 2026-10-27, session 17)

Inputs (no new run): shell S-4 pass 1 (1F/1E parked +2.33 / +0.56 %, rated +1.85 / +0.44 %; parked vs BD p20 MBC3
0.507083 / 0.693376 Hz, rated 1F vs MBC3 0.532003 Hz with HubRad 3.97 m and PreCone -4 deg) and the BeamDyn driver p20
(`validation-l3-b3-audit.md` K10.3-K10.5: rated hub 0 1F 0.530605 / 1E 0.699413, hub 3.97 1F 0.531731; driver parked within
0.03 % of MBC3). Arithmetic: shell 1F shift 0.5419 - 0.5189 = 0.0229 Hz; BeamDyn shift MBC3 (hub 3.97) 0.0249, driver hub
3.97 0.0248, driver hub 0 0.0236 Hz.
- P1: the pass-1 "1F -8.1 %" mixes configurations (shell rotates about 0, MBC3 about HubRad 3.97). Like with like (hub 0
  both sides) the 1F shift is about -3 % (in band); the hub radius carries about 70 % of the gap, not half.
- P2: 1E's shift is ~0.006 Hz while its parked error is +0.56 % = 0.004 Hz, so a relative delta-f on 1E is ill-conditioned
  (shell shift ~0.003 Hz, about -50 %). The Southwell coefficient K = (f_r^2 - f_p^2) / Omega^2 does not cure it (K is
  proportional to f_r - f_p). A 1E shift verdict at 5 % needs each side's parked and rated error below ~0.15 %; otherwise
  1E is declared not resolvable as a shift and its centrifugal evidence is the absolute rated 1E (row 40, +0.20 %, trusted).
  The delta-f / K row is for 1F and 2F, hub 0 both sides (`tools/of_bd_southwell.py`); predicted 1F within 5 %.
- P3: precone -4 deg is not modelled; K10.4 bounds its effect below 0.06 % on 1F/2F (no row needed).
Run to confirm: shell parked + rated at es 0.25 / 0.125, Southwell K for 1F/1E/2F vs the driver p20 hub 0 (same rpm 7.56).

## T14 RESULT, es 0.25 (2026-10-27, session 18; no new run: shell `logs/check/l3/store-pass1/pyt-s4.txt`, driver p20 hub 0 / 3.97 `validation-l3-b3-audit.md` "B3-2.2 K10.3-K10.5 RESULT")

Omega = 7.56 rpm; K = (f_r^2 - f_p^2) / Omega^2 (Omega in Hz). Shell / BeamDyn - 1:

| mode | delta-f vs hub 0 | delta-f vs hub 3.97 | K vs hub 0 | parked / rated error |
|---|---|---|---|---|
| 1F | **-3.11 %** | -7.55 % | **-0.94 %** | +2.36 / +2.12 % |
| 1E | -10.56 % | -21.74 % | -10.12 % | +0.54 / +0.44 % |
| 2F | -4.06 % | -8.13 % | -3.89 % | +0.22 / +0.14 % |

P1 held: like with like the 1F shift is -3.1 % (in band) and the hub radius carries 59 % of the -7.55 % gap (predicted
~70 %, "not half" held). K removes the parked offset: 1F -0.9 %. P2: 1E is -10.6 %, not ~-50 % (size refuted); by the
predeclared rule it is still not resolvable as a shift (parked and rated errors 0.54 / 0.44 % > 0.15 %), so its
centrifugal evidence stays the absolute rated 1E (row 40, trusted). 2F -4.1 % (K -3.9 %), in band with 0.9 pp margin.
es 0.125 confirmation: SLURM 11626148 (`logs/check/l3/t14/`, worktree rev in `revision`).

## Session 19: reading of the finished jobs (2026-10-28, no new run; job numbers not trusted, outputs found by name and date)

**Full suite** (main checkout, branch check/sources-guard, snapshot bd3e73f+dirty, `logs/check/full-20261028T052002.log`):
20 failed, 1630 passed, 44 skipped, 5 h 21; all 20 recorded by `--record` into `scripts/known-red-full.txt` (uncommitted).
Against the a9ca498 registry: out `test_blade_mesh` x2 (re-pinned bd3e73f) and CCX tip axial x2 (now pass); in
`test_blade_section_frame_tear` x2 and `test_blade_section_torsion_stiffness`. These three are **not regressions**: the
a9ca498 run had no `.sources/` and skipped them (c778dd4); they were red already on 2026-10-19/22 (`docs/records/validation_closures.md:1867`,
guard docstring). Same values in the 3185da6 and bd3e73f runs and standalone (`logs/check/l3-guards/frame-axis.log`): deterministic.
- tear signature: root tear gone (0 free edges at z 9.55 / 11.94; 34 at 9.55 on 2026-10-22), tip 4 edges at z 112.22 (in the
  r > 111 m band already excluded by section 22.10). The guard pins a mesh that no longer exists.
- ring chord axis vs declared twist 12.73 deg at z 11.70 only (neighbours 7.6-8.3 deg; median 0.52): z 9.5-13 m is the
  circular (r/L 0.02) -> SNL-FFA-W3-500 (r/L 0.15) blend, a near-round ring whose SVD axis is ill-conditioned (the guard
  accepts any ring with sv ratio > 1.2). Extent and pitch split pass (max 4.1 % / 1.2 % at z 9.79).
- pure-torque twist: one non-increasing step at z 9.551, same blend zone; magnitude not printed (root steps are ~3e-5).
None of the three touches a station used by S-1 (mid-span), S-2 or S-7 (tip); they need a guard update, a user decision.

**T14 es 0.125** (SLURM t14-s4-es0125, rev 4e27c8d, 3 passed): parked +2.34 / +0.52 / +0.31 %, rated +2.09 / +0.43 / +0.23 %
(1F / 1E / 2F vs BD p20). Shift vs driver p20 hub 0 (rpm 0 / 7.56 rows of K10.3): 1F delta-f -3.27 % (es 0.25 -3.11), K -1.13 %
(-0.94); 2F -4.74 % (-4.06), K -4.49 % (-3.89); 1E -10.56 % (-10.56), K -10.13 %. 1F converged in band; 2F in band at 0.26 pp
from 5 % and moving out with refinement (finding, same direction as S-2); 1E unchanged and still not resolvable by the
predeclared rule (parked / rated errors 0.52 / 0.43 % > 0.15 %). All three shell shifts are below BeamDyn: the shell
centrifugal stiffening is 1-5 % weaker in K (1F, 2F), cause not diagnosed.

**S14 es 0.0625 LC1/LC4**: no result. Two runs OOM-killed (473158 nodes, MaxRSS 29.9 GB with `--ntasks=4`). LC4 stays
undecided by the S14 rule; extrapolation from es 0.25 / 0.125 (-4.728 / -5.046, monotone outward) gives -5.15..-5.36, i.e.
rejected under any monotone convergence, but that is not the predeclared measurement. LC1: -4.883 / -4.894 (conv 0.01 pp,
does not cross): in band by the predeclared rule, margin 0.11 pp.

**T12 group 5** (`wt/l3-g5/logs/check/l3/g5/test-11625835.log`, 0f5215e + T12 diff, 1 failed in 22 min): P5 held. MAC pairing
gaps at 0.25 m: modes 1-5 <= 0.14 %, mode 6 0.98 %, mode 7 4.61 % (bound 5 %), mode 8 0.25 % but MAC 0.779 < 0.8 ->
"not identifiable", the only failure. Low-mode worst 0.076 % (bound 1 %), high-mode worst 4.61 % (bound 5 %).

**T13 group 23** (`wt/l3-g23/logs/check/l3/g23/job-11625842.out`, CCX 2.20, 16 passed 7 xfailed): CCX modes 1-5 (true order
after the pairing fix) 0.05 / 0.05 / 0.01 / 0.05 / 0.12 % (prediction held). BeamDyn p20 rows: 2E -2.11, 3F -2.54,
**1T +1.59**, 3E -1.32, 4F -3.06 % (all in band by > 1.9 pp; prediction held except sign of 1T, predicted -3 %).
**1T finding:** the first torsion frequency matches BeamDyn within 1.6 % (shell slightly stiff), while S-1 GJ reads -10.7 %
and S-7 +7.2 %. A 10 % global GJ deficit would put 1T ~5 % low. The static torsion reds are therefore the twist
measurement, not the shell's torsional stiffness: consistent with core-torsion C3 (3.4 outboard 1.3x = all-node rigid fit)
and with S8 (box fit for S-7 / S-1 GJ).

Slice boundary (session 19): l3/pass2-s2-ring stops at 4d1419e (S-2 station tools, T10-T14 docs; its own PR). T15/T16 code goes on
the stacked branch l3/box-kinematics (worktree `wt/l3-box`), reviewed as its own slice.

## T15/T16 prediction (written before any box or energy number, session 19, at a604bcb)

Basis: C3 (box vs all-node, FE / mesh-Bredt: 15 at 0.6-0.85 0.952 -> 1.018, 0.7-0.85 0.932 -> 1.032, 0.3-0.6 1.002 -> 0.971;
3.4 0.6-0.85 1.314 -> 0.926), group 23 1T +1.59 % vs BeamDyn p20, S-4 1E +0.52 %, 2E -2.11 %, 3E -1.32 %, S-1 EI_edge signed -1.89
(mean |rel| 8.01) %, the T9 section integral of EI_edge (-1.6..+11 %, consistent with 1E).
- P1 (tube / prismatic): box and all-node agree within 0.5 % where the section does not distort (tube: box = all nodes by
  construction is not available, so the prismatic extrusion is the check: box within 2 % of its Bredt, as C4 0.982).
- P2 (15, GJ): box GJ signed mid-span moves from -10.7 % toward zero by 3-7 pt outboard of 0.6 and by < 3 pt inboard; mean
  |rel| 10.7 -> 5-8 %. S-7 ratio 1.0717 -> 0.99-1.04.
- P3 (15, energy torsion): W_FE / W_beam under pure torque within 0.96-1.04 (1T +1.6 % says the integrated GJ is not 10 % soft).
- P4 (15, edge): W_FE / W_beam for the tip edge load within 0.97-1.03 (1E +0.5 %); box EI_edge mean |rel| < 5 %, signed -3..+2 %.
- P5 (15, flap): W_FE / W_beam tip flap 0.93-0.97 (shell ~5 % stiffer: EI_flap +4.9, S-2 LC1/LC4 -5, 1F +2.3 %): a control
  that the energy measure sees a known real difference.
- P6 (3.4): box removes the outboard 1.3x torsional softness (C3); its W torsion within 0.95-1.08 of its BeamDyn deck.
Consequences (predeclared): P2+P3 held -> the torsion reds are the measure, S-1 GJ / S-7 move to the box reading with the
history in the docstrings, T7 stays parked. P3 refuted (W torsion < 0.95) -> the shell is torsionally soft for real, T7 is
back. P4 refuted -> EI_edge is a stiffness difference, not the extractor. No bound moves in any case.

## T18 guard step diagnosis (session 19, login 130 s, 4.0 GB; `logs/check/l3/t15/guard_step.py|log`, es 0.25, the guard's pure-torque realisation)

Canonical copy of this document moves to branch l3/box-kinematics (`wt/l3-box`) from here on.
Per-station twist step read three ways around the root blend (ring nodes / box nodes in brackets):
z 9.551 (65 -> 80 / 11 -> 27): affine-all -3.3e-4, rigid-all +5.6e-4, rigid-box -4.3e-4; z 11.939 (102 -> 92 / 49 -> 41):
+5.7e-4 / -6.0e-4 / +2.7e-4; smooth rows z 12.2-13.5: +3.0e-4 / +1.2e-4 / +4.2e-4. Every estimator jumps by the order of the
true increment exactly where the ring node count changes, with inconsistent signs: the guards' non-monotone step at z 9.551
is a ring-topology artefact of the per-station fit (as C6 at the tip: 0.1-0.34 deg at node-count changes), not a stiffness
defect. The monotone assertion at single-station resolution tests estimator noise there. The fix is a node-count-independent
ring fit (arc-length weighting, C6 open item), which also feeds the production BEM twist (`_section_rotation`): T19.
**Box-fit finding:** rigid-box degenerates outboard of z ~ 109.7 m (41 non-increasing steps 109.7-117, nonsense cumulative
total): the box (caps + webs) becomes ill-conditioned near the tip; the >= 6-node rule does not catch it. S-1 (0.2-0.85 R)
and S-7 (0.3-0.9 R) bands end before it; check the T15 band stations, and the box option needs a conditioning guard.

## T15/T16 RESULT (session 19; SLURM t15-iea15 8 min, t15-iea34 3 min, dev; login: polar inertia; `logs/check/l3/t15/*.log|json`)

es 0.25, mid-surface, S-1 mid-span 0.2-0.85 signed % (mean |rel| %), all nodes | box; W_FE / W_beam with the full deck 6x6 at
eta_max 1.0 (decoupled in brackets); distributed loads (tip-force rows contaminated by load introduction, kept for the record).

| quantity | IEA-15 all | IEA-15 box | IEA-3.4 all | IEA-3.4 box |
|---|---|---|---|---|
| EI_edge | -1.89 (8.01) | -3.05 (7.07) | -1.37 (4.70) | -2.40 (8.66) |
| EI_flap | +3.87 (4.53) | +4.03 (4.74) | +0.76 (3.59) | +1.02 (3.21) |
| GJ | -10.74 | -9.65 | -28.93 | -21.29 (0.6-0.85: -31.8 -> -11.4; 0.2-0.3 -61 / -51) |
| S-7 band ratio | 1.0717 | 1.0766 | 1.3869 | 1.5186 |
| W dist edge | 1.0002 (1.147) | | 1.0954 (1.287) | |
| W dist flap | 0.9367 (0.975) | | 1.0070 (1.048) | |
| W tip torque | 0.954 (tip-dominated: deck GJ falls 100x in the last 5 %) | | 2.39 | |

Polar mass inertia about the mass centroid, shell vs deck (`polar_inertia.py`, no solve): IEA-15 mid-span -0.01 %, 0.6-1.0 -3.3 %;
IEA-3.4 mid-span +4.4 %, 0.6-1.0 -2.1 %. Mass +2.4 / +1.8 %.
**Predictions.** P1 held (closed forms). **P2 refuted** (15: box moves GJ by 1.1 pt, S-7 unchanged). P3 not evaluable (tip-dominated).
**P4 held** (edge energy 1.0002: the integral edgewise stiffness equals the deck's; the S-1 8 % is per-station scatter of the curvature
extractor, signed mean -1.9 %). **P5 held** (flap 0.937: the instrument sees the known ~6 % stiffer flap). P6 partly (3.4 box removes
the outboard 1.3x; inboard 0.2-0.3 GJ -51..-61 % remains; 3.4 edge energy 1.095 is root-weighted, consistent with its known
root EI_edge deficit 0.04-0.18).
**1T re-read.** I_p does not explain GJ -10 % vs 1T +1.6 %. The 1T row pairs by frequency only inside a three-mode cluster at
4.1-4.4 Hz (group 5 MAC: two shell modes with ~99 % span rotation; the torsion-like one converges slowly, 1-4.6 % vs CCX at
0.25 m). Without MAC vs the BeamDyn p20 shapes (T8) the 1T row is not an arbiter of GJ.
**Consequences (predeclared).** Torsion: the measure hypothesis is rejected for the 15 (box = all); with C3 (FE = its own mesh
section within 3-5 %) the GJ deficit lives in the section representation (TE closure, T7), not in the element or the fit: T7 is
back after T8 pins 1T. Edge: S-1 EI_edge red is the extractor; declare it with the energy ratio as the extractor-free evidence.
Flap: real ~+6 % stiffness (T6). No bound moved. The parent's message of session 19 that "torsion is the measurement" is
retracted for the 15.

## L3 DECLARATION (T5, S5; 2026-10-28, session 19, at 64976d8; contract `logs/check/l3/close/contract-final.txt`)

`contract --level L3`: trusted 16, rejected 7, undecided 2, unarbitrated 1, absent 2, gap 1 bounded; nothing over the 5 % ceiling that
is trusted; L1 and L2 CLOSED (L2's 83 stale rows came from `levels.yaml` making it depend on all of `postprocess/`; narrowed, no
verdict touched). L3 closes by S5 (declared, not by the store printing CLOSED). Torque/power sensitivity from T4 (rigid BEM, rated).

| open entry | value | cause (evidence) | torque / power sensitivity | declared as |
|---|---|---|---|---|
| S-7 global torsion ratio | 1.0717 (7.17 %) rejected | section representation (TE closure), not the element or the fit: box fit leaves 15 GJ -10.7 -> -9.7 % (T15), FE reproduces its own mesh section within 3-5 % (C3) | twist +0.34 % | limitation; model fix T7 |
| S-1 GJ | -10.74 % signed rejected | same as S-7 | twist +0.34 % | limitation; T7 |
| S-1 EA | +6.7..6.8 % rejected | layup integral +6-9 % over the 6x6 inside the yaml (cap chamfer, T6) | none (no torque path) | limitation |
| S-1 EI_edge | 8.0 (signed -1.9) % rejected | extractor scatter: edgewise energy W_FE / W_BeamDyn = 1.0002 (T16); S-4 1E +0.5 % | edge 0.005 % | limitation, extractor-free evidence |
| S-1 EI_flap | 4.5 % trusted (thin margin) | shell ~6 % stiffer flap, real: energy 0.937 | flap -0.34 % | limitation |
| S-2 LC1 / LC4 | -5.26 / -5.48 % rejected | same flap stiffness (station: -4.89 in band, -5.05 undecided at es 0.25 -> 0.125; trend outward) | flap -0.34 % | limitation; T6 |
| S-2 LC3 | +10.3 / +11.4 % rejected | point-load introduction + edge tip stiffness (no MPC) | edge 0.005 % | limitation |
| S-2 LC2 | -2.5 / -3.6 % undecided | point load not converged at the station (0.52 pp, 3.4 twin 4 pp) | flap -0.34 % | undecided with cause |
| group 5 mesh convergence | high mode 4.61 % undecided | CCX version/pairing (mode 8 MAC 0.779); order ~1.4 | none | undecided; es 0.125 CCX not run |
| V-03 mass | -1.14 % trusted, single arbiter (xlsx) | V-05 vs the deck (+0.23 %) is the second look | mass in all of the above | unarbitrated, accepted |
| sx_mesh_convergence, sx_campbell | absent | S9: own session (T11) | none | out of this close |
| rotating_modal_shift gap | bounded | delta-f 1F -3.3, 2F -4.7 (moving out), 1E -10.6 not resolvable | centrifugal stiffening 1-5 % weak | bounded, cause not diagnosed |
Accepted: S-4 1F/1E/2F parked +2.33/+0.56/+0.20 %, rated +1.85/+0.44/+0.06 % (re-measured es 0.25 today, identical); group 23 CCX 1-5 <= 0.12 %,
BeamDyn p20 2E/3F/1T/3E/4F -2.1..+1.6 %, all trusted; masses +2.4 % shell vs deck. Guards `frame_tear` x2 and pure-torque step stay red (ring node-count
artefact, T19). Largest single torque effect of any L3 red: twist +0.34 %, definition 0.25-0.46 % (C5), against a 5 % acceptance.
Open code work, not L3 acceptance: T19 (node-count-independent ring fit), T6, T7, T8 (MAC vs p20), T11.

## L4 DIAGNOSIS AND STATE (session 19, 2026-10-28; turbinesFoam `aerodyn-olaf` jobs are another project, not read)

- The 20 stale rows came from fsi_participant.py (8290dc2, f1c9e91, f767814) and models/blade (188c997, a4b3ca2) commits; the rigid BEM did not change:
  re-run with OpenFAST available (23 passed, 1 xfailed, 16 s), group 11 residuals moved <= 0.011 pp.
- `OPENFAST_BIN` was unset in the login environment, so 12 AeroDyn parity tests SKIPPED (the full-suite known-skip registry lists 12); `scripts/aeroenv.sh` now
  points at `/scratch/leahk/eduardo.donestevez/openfast-5.0.0-dp/bin/openfast`. The next full suite will report them as now-runs.
- The 3 undecided spanwise rows were an azimuth-sampling defect of the reference reader (alpha/Cn from the last row while thrust/torque were revolution means;
  alpha varies 2.3-6.6 deg over a revolution with the 6 deg tilt). Fixed (32bd208, RED/GREEN `tests/software/test_openfast_bem_parser.py`); e_alpha 4.2 / 3.3 /
  4.6 % (8 / 9 / 12 m/s) converged in dt, mean|dCn| 1.5-1.7 %: trusted, 12 m/s thin. Bounds unchanged.
- L4 now: trusted 10, regression_pin 3, unarbitrated 10 (the V-01 rows, single arbiter Gaertner / WISDEM CCBlade), over ceiling 0. Declared: the second look at the same BEM is
  group 11 against AeroDyn (rotor performance at 8 / 9 / 12 m/s within 0.45 %, yaw/shear 0.35 %, repo polars 1.2-2.2 %), a different operating set from the V-01 rated/curve rows.
- Deferred by the user (L28): re-measuring closed L3 rows after the TE closure (T7) changes the mesh; correction proceeds from here.

## T8 prediction (written before any mode-shape number, session 19, main 246382f)

Scope (S6: the rotating-frequency analysis of the torque signal needs the shapes, not only the frequencies). Reference: BeamDyn p20 single member,
official v1.1 deck, eigenvectors of the state-space blade block already on disk (`logs/check/of_bd/bp20_0/case.1.lin`, parked; `bp20_7.56`, 12 .lin, MBC3 collective,
rated) - no OpenFAST run. Shell: es 0.25 mid-surface, parked and rated 7.56 rpm, eigenvectors saved. Compare on the BeamDyn GLL nodes: section-mean
translations u_x, u_y and the section twist (rigid fit, all-node and box), BeamDyn axes -> shell by (x, y, z) -> (-y, x, z) (`tools/bd_static_reference.py` header).
Metric: MAC on the (u_x, u_y) vector (bending) and on the twist vector separately, plus the combined vector with rotation scaled by the local chord/2; modes paired by
the Hungarian algorithm on MAC (`tests/support/modal_pairing.py`), frequency gap reported beside. Bound: MAC >= 0.95 (the 5 % rule translated; not a thesis tolerance, flagged).
- P1: 1F 1E 2F 2E 3F, parked: MAC >= 0.98 each (frequencies within 2.4 %, same families, EI_edge energy 1.0002).
- P2: rated: MAC within 0.02 of parked for the same modes (centrifugal loading changes shapes weakly at 7.56 rpm).
- P3: 1T: the combined-vector MAC is the weakest of the set, 0.80-0.95; the shell's 1T carries more flap/edge translation than BeamDyn's (the shell cluster at 4.1-4.4 Hz has
  two modes with ~99 % span rotation, group 5 MAC), so the 1T +1.6 % frequency match is not a shape match. If MAC(1T) < 0.80 the 1T row is declared not an arbiter of GJ.
- P4: 3E and 4F, parked: MAC 0.90-0.98.
Consequences (predeclared): P1 refuted (bending MAC < 0.95) -> shapes differ in the EI distribution, which matters directly for the rotating torque analysis (S6) and goes to
the user before anything else. P3 held -> 1T and the torsion-coupled modes are the ones the TE closure option (user decision, TE closed by default) can move: they get
re-measured after it. No bound is moved; rows are added to the store only after the user fixes the MAC tolerance.

## T8 RESULT (session 19, closed here by the user; `logs/check/l3/t8/RESULT.md`, tool `tools/l3_mode_shapes.py`, 6 unit tests)

BeamDyn p20 eigenvectors read from the existing `.lin` (no OpenFAST run, frequency gate 6e-12); shell es 0.25 parked (2.5 min) and rated (12 min), login.
Predictions: P1 HELD (bending MAC >= 0.992 for 1F 1E 2F 2E 3F, rated >= 0.989), P2 HELD for those, P3 HELD (1T combined 0.848 / 0.810), P4: 3E held, 4F refuted.
**Findings.**
1. Flexural shapes match BeamDyn: the rotating torque analysis (S6) can rely on 1F 1E 2F 2E 3F shapes.
2. **1T by shape is 3.8044 Hz vs 4.0937 Hz = -7.07 % parked** (twist MAC 0.990): about -14 % effective GJ, extractor-free. This confirms the torsional softness measured statically
   (S-1 GJ -10.7 %, S-7 +7.2 %) and settles the T15 question: not the fit, not the element: the section representation. T7 (TE closure) is justified.
3. **Group 23 rows .5 (1T), .6 (3E), .7 (4F) were mispaired by frequency** (the +1.59 % "1T" compared BeamDyn 1T with the shell's 3E): verdicts trusted -> rejected / undecided /
   undecided in contract.yaml, with a CORRECTED note. Group 23 now: 7 trusted, 1 rejected, 2 undecided. The test must pair by MAC (follow-up T21).
4. BeamDyn has one 4F mode (4.84 Hz); the shell splits it over 4.32/4.63/4.70 Hz (bending MAC 0.766/0.924/0.901; 4.52 in the first note was the stale build).
5. **Stale binary trap:** `PYTHONPATH=<repo>/src` in the main checkout selected `src/_aeroelast/*.so` of 2026-09-25 over the venv build (2026-10-26); the first rated numbers were wrong
   (1F +4.50 % instead of +1.85 %). The stale file was moved to `*.stale-20260925` and replaced by a symlink to the venv build (git-ignored). Worktrees were not affected.
Not done: the IEA-3.4 (no p20 `.lin`; S10 incomplete for modes), store rows for MAC (tolerance not fixed by the user), rated driver-hub comparison.

## T19 prediction (written before any arc-weighted number, session 20, at c6af735)

Estimator: a physical ring's section rotation stays the antisymmetric part of its in-plane affine fit, now weighted by each
node's tributary wall length `w_a = 1/2 sum l_ab` over the ring's wall-graph edges (skin + webs, the edges `ring_section`
already enumerates). Its continuum limit is the wall-length integral, which does not depend on where the mesher puts nodes.
One function, shared by production (`_section_rotation`), the guards (torsion stiffness, frame tear) and the anchor-beam
report. The S-1 / S-7 slice rigid fits are not touched (closed L3 rows, L28).
- P1 (closed form): circle of radius R, tangential field `u_t = R theta0 (1 + a cos s)`, a = 0.5, nodes graded 1:4 around
  the ring. Weighted: theta0 within 1e-3 relative at n >= 48, and two node counts / gradings agree within 1e-3. Unweighted:
  off by > 5 %. A rigid rotation is exact (1e-12) for both.
- P2 (pure-torque guard, IEA-15 es 0.25, the guard's own solve): the unweighted fit reproduces T18 (-3.3e-4 at z 9.551).
  The weighted fit has no non-increasing step over z < 111 m; at the node-count changes z 9.551 / 11.939 its step lies
  within +-50 % of the neighbouring smooth increments (~3e-4 rad).
- P3 (GJ per station, 20-100 m): median GJ_static / GJ_ref moves by < 2 % (0.987), and the range 0.569-1.263 narrows
  (single-station rates amplify the sampling noise).
- P4 (production BEM twist, the C6 rated field `logs/check/core-torsion/tip/disp.npy`): the per-ring rotation between
  z 112 and 117 has no reversal at node-count changes (deviation from the local trend < 0.03 deg, against 0.1-0.34 deg in
  C6). Rated deformed torque and thrust change by <= 0.15 % against the unweighted twist (C6: smoothing the last 3 strips
  moved Q -0.05..-0.13 %). Mid-span strips move by < 0.05 deg.
- P5 (P7 production test): its independent reference becomes an arc-weighted fit written in the test. The nose-down
  assertion holds, and the tip twist moves from -1.5112 deg by < 0.2 deg.
Consequences (predeclared): P2 held -> the guards assert monotonicity with the production estimator, and the T18 re-pin
(tear signature, axis check on identifiable rings) follows as its own commit. P2 refuted -> the step is a real difference in
in-plane distortion between rings, not sampling: reported, guard left red with that cause. |dQ| > 0.3 % -> a finding against
the T4 twist sensitivity (+0.34 %), and the L3 declaration's twist line is restated. No bound moves in any case.

## T19 RESULT (session 20, 2026-10-28; login only; logs `logs/check/l3/t19/{guards,production,skin}/`)

Shared estimator `section_contour.ring_section_rotation` + `ring_tributary_lengths`, edges `force_projection.mesh_corner_edges`
(deduplicated: a ring edge has an element on each side except on the end rings). Same pure-torque solve for P2/P3, the C6 rated
field `disp.npy` for P4/P5; the equal-weight path reproduces the old guard fit and the old production twist to round-off.
- **P1 held** (closed form, graded circle): arc 1.0003 / 1.00004 theta0 (n 48 / 96); equal weights 1.065 / 1.036.
- **P2 refuted at z 9.551, held at 11.939.** Skin+web arc fit keeps the one non-increasing step at 9.551 (-4.05e-4, equal
  -3.32e-4; ring 65 -> 80 nodes) and smooths 11.939 (+5.71e-4 -> +2.39e-4). **H-web held** (written after P2, tested on the same
  solve): a shear web enters at z 9.551 (18 web nodes, 36 at 9.790); wall length 14.80 -> 18.95 -> 22.98 m. The skin-only arc fit
  has no step there (1.82e-4 -> 2.03e-4 -> 2.35e-4). The step is a change of the wall graph, not node sampling.
- **P3:** GJ_static / GJ_ref over 20-100 m, 446 intervals: equal weights median 1.0386 (range 0.397-1.534); skin+web arc 1.0203
  (0.575-1.099); skin arc 0.914 (0.546-0.986). Narrowing held; the "0.987" base of the prediction was the 2026-10-22 mesh, not
  this tree. The skin reading (-8.6 % median) sits next to the S-1 GJ red (-10.7 %); the guard asserts no bound against the deck.
- **P4 refuted on the effect, held on the sampling.** Production with skin+web arc weights on the C6 field: rated torque
  -0.564 %, thrust -1.10 % (band <= 0.15 %, finding threshold 0.3 %), mid-span strips up to 0.10 deg, tip strips up to 1.10 deg;
  ring deviation from the local trend at node-count changes 0.178 -> 0.036 deg (band 0.03). The equal-weight estimator is also
  offset (~0.3 deg at z ~ 113) wherever the nodes are unevenly spread around the section, not only stepped.
- **P5 refuted:** tip elastic twist -3.7576 (equal) -> -4.5721 deg (arc), 0.81 deg. The -1.5112 deg quoted in the P7 test
  docstring belongs to an earlier field (stale text; the test's assertions are exact invariances and pass).
- **Anchor-beam arbiter** (`test_blade_twist_anchor_beam`, BeamDyn K66 beam under the same aero load): tip beam -1.7765 deg,
  shell ring -4.9746 (skin and skin+web: the 16-node tip ring has no web; ratio 2.80); 105 m -3.70 vs -1.74. No estimator of the
  ring brings the shell to the beam; the arc weighting does not move the shell toward it.
- **Decision (user, L31): production BEM twist unchanged** (equal nodal weights), because the definition of the twist fed back to
  the BEM is S8's L5 decision (C5) and the arbiter does not support the change; the -0.56 % torque / -1.10 % thrust and the
  0.81 deg tip move are the data for that decision. The guards read the skin arc fit (`_skin_wall_edges`).
- **Guards** (login, es 0.25): `test_blade_section_torsion_stiffness` green (monotone over the whole span). `test_blade_section_frame_tear`
  re-pinned (T18): tear signature = one interior tear, 4 free edges at z 112.2245 (root tear healed); axis bound asserted outboard of
  the yaml circular blend (z >= 0.15 L = 17.55 m, read from `airfoil_position`): max 2.87 deg over 595 stations, blend reported (12.73
  deg at 11.70). Two tests green. **New red, finding:** the tear bracket now runs and fails on the shoelace area at z 112.224
  (0.42357 outside [0.42618, 0.44395]) while extent, xmin, xmax and hull area stay inside: the tip tear moves the ordered-ring area
  (a torn ring's angular order, or real geometry; not separated). r > 111 m is already outside the trusted band (22.10).
  `test_blade_twist_anchor_beam` 2 passed.
- No bound moved. Known-red registry re-derived for the T19 files only with the new `check.sh full --only ... --record`
  (16fce45; 12 tests, 7 min, `logs/check/full-only-20261028T174811.log`): torsion guard and frame invariants out, the tear test
  stays with its new cause, 17 entries outside the scope kept. Store group 20 restamped (4 residuals same, aabebf2).

## T21 prediction (written before the test change and any run, session 21, at 8ce950f)

From the T8 eigenvectors already on disk (`logs/check/l3/t8/compare.json`, parked, fit A, no new run): the combined-MAC Hungarian pairing is the same
over 8, 10 (the test's `N_SEARCH`) and 12 shell modes for BeamDyn modes 4-7 and the same for 8 from 10 modes up; fit B (box) gives the same pairs.
Predicted rows of `test_blade_modal_frequencies_match_beamdyn_p20` (S17 rule):
- .3 2E -> shell 4, -2.11 %, bend MAC 0.993: pass. .4 3F -> shell 5, -2.54 %, bend 0.995: pass (both unchanged from the frequency pairing).
- .5 1T -> shell 6 (3.8044 Hz), -7.07 %, twist MAC 0.990: identified, FAIL on the 5 % bound (rejected, as the T8 CORRECTED note).
- .6 3E -> shell 7 (4.1588 Hz), -5.05 %, bend 0.973: identified, FAIL by 0.05 pp (undecided band, no es 0.125 run).
- .7 4F -> shell 9 (4.6340 Hz), -4.35 %, bend 0.924 < 0.95: FAIL as not identifiable (undecided).
Refuted if the test fixture (`build_blade_mesh`, not the S-4 `_build_assembly`) gives other pairs or frequencies off T8 by more than 0.1 %.
Then: `known-red-full.txt` gains .5-.7 via `check.sh full --only ... --record`; store group 23 rows .5-.7 re-measured with `regression --group 23`.

## T21 RESULT (session 21, 2026-10-28; SLURM 11627035 regression, 11627065 `check_sbatch.sh full --only ... --record` at 67d82b1, 11627068 `regression --group 23 --write` at 73b2b19; `logs/check/l3/t21/`)

Prediction held on every row; the login dry run of the fixture path (`fixture_dry.log`, 164 s, 4.4 GB, mesh 33,827 nodes) gave the T8 frequencies and pairs exactly.
- .3 2E -2.11 %, .4 3F -2.54 %: same as before (pairs unchanged), restamped with the five CCX rows (test file changed, residuals `same`).
- .5 1T: shell mode 6, twist MAC 0.990, **7.0664 %** (was 1.5907 % by frequency): rejected, red.
- .6 3E: shell mode 7, bending MAC 0.973, **5.046 %** (was 1.3173 %): 0.05 pp over, undecided, red.
- .7 4F: shell mode 9, bending MAC 0.924 < 0.95: **not identifiable** (S17), red; the row's measurement is `not_printed` (no residual is printed, regression `unmapped`), the old 3.0599 % withdrawn.
- `known-red-full.txt` gains .5-.7 (partial re-derivation, 39 tests: 3 failed, 29 passed, 7 xfailed). `validation_matrix check` 0 errors; `contract --level L3`: trusted 12, undecided 4, rejected 8, stale 1 (anchor beam, by T19 6a6ad35), unarbitrated 1, absent 2.
- Tooling defects found on the way (no git on compute nodes): `check_sbatch.sh` did not forward `--only` (01d3106); `head_revision` crashed without git, now reads the submission snapshot (73b2b19, RED->GREEN, 2 tests).
- Pre-existing, not T21 (fail identically at 67d82b1): 6 reds in `tools/tests/test_validation_matrix.py` (real-store coherence: groups 4/5/6 rows differ from extraction, group 7 comparison moved :345 -> :340, `depends_on` misses `src/aeroelast/core/mesh.py` for dtube); `tools/tests/` is in no `check.sh` selection. Refresh with `validation_matrix coherence`, own session.
- Slice: T21 adds about 300 authored lines on top of the unpushed T19 branch; push/merge are the user's.

## Handoff 7 (2026-10-28, session 20 close)

Branch `l3/t19-ring-fit` (11 commits on top of main c6af735 + the 3 unpushed session-19 commits; push/merge are the user's).
T19 closed (section "T19 RESULT"); `check.sh --only` added (16fce45, b8e7796) and documented in AGENTS.md.
Next session: **T21** (group 23 BeamDyn p20 rows paired by MAC against the T8 eigenvectors, fixture from
`logs/check/l3/t8/bd-parked.npz`, then re-verdict rows .5-.7; section "T8 RESULT" item 3). Re-measure only the touched tests
with `scripts/check.sh full --only <file> --record` and the store with `regression --group 23`.
Open, not T21: tear bracket red on the shoelace area at z 112.224 (T19 RESULT); stale -1.5112 deg in the P7 test docstring
(current equal-weight tip -3.7576 on the C6 field); production twist definition waits for L5/C5.

## Log

- L1 (2026-10-26, session 10) User: "vamos con L3"
- L2 (2026-10-26, session 10) User chose option 1 "Sensibilidad primero (recomendado)" over "Arreglar el modelo primero" and "Solo declarar".
- L3 (2026-10-26, session 10) User: "revisa si se esta ejecutando bien para no perder el tiempo". Parent: jobs healthy; flap sign corrected (ours stiffer), signed sensitivity re-run.
- L4 (2026-10-26, session 10) User: S6 verbatim. Parent: the "10 % softer" is S-2 LC3 static tip-edge (point load, undecided row) and S-1 EI_edge 8 % (mid-span extraction), both vs the BeamDyn/SONATA 6x6; the edgewise dynamics agree (S-4 1E +0.56 / +0.44 % vs BeamDyn, a 10 % EI error would move 1E ~5 %). Model reds with diagnosed causes: flap/EA (cap chamfer, T6), torsion (TE solid closure, T7). Mode shapes are not in the store: T8.
- L5 (2026-10-26, session 10) User: "en algun momento te sugeri utilizar otra pala del repositorio oficial de NREL y comparar tambien para ver si son defectos de modelo o de implementacion del core de solucion". Parent: suggested 2026-10-23 (blade-input-audit L9), inventoried as T17, parked behind T18 (windIO v2 importer), never run. A SONATA-chain blade (3.4) tells systematic-vs-turbine-specific and doubles the evidence for T6/T7; core is bounded by L1/L2 closed, S-4 within 2.4 %, and the section-only PDF check; SONATA convention vs physics needs a BECAS blade (3 webs, not supported).
- L6 (2026-10-26, session 10) User chose "1. IEA-3.4 antes de T6 (recomendado)" over "3.4 y además una pala BECAS" and "T6/T7 primero".
- L7 (2026-10-26, session 11) User: "seguimos con L3, T9". Parent: deck/yaml pairing checked consistent (section T9), T9a pre-registered before any 3.4 run; T9b reader fixes; T9c sections held, modes refuted, H6 recorded (Handoff 2).
- L8 (2026-10-26, session 12) User: Handoff 2 items 1-4 in order, verbatim: "1. Probar H6 con la predicción escrita antes: una copia del yaml con las capas en rampa en vez de escalón, y volver a correr modos y S-1. 2. Corregir la auditoría para que una capa valga cero fuera de su grilla, test primero. 3. Bredt de la 3.4 contra el GJ del deck antes de culpar al cierre del borde de fuga. 4. Recién después, T6 y T7 sobre las dos palas." Then asked whether the two blades behave consistently and whether the inconsistencies are model, solver or element; parent: model conventions and reference sampling, solver core unlikely, torsion still open between mesher, extraction and element.
- L9 (2026-10-26, session 13) User: "continuamos". Parent: Handoff 3 items 1-2 (mesh Bredt, H7 deck check), then the twist integral (worker); Handoff 4.
- L10 (2026-10-26, session 13) User, verbatim: "recuerda que no es que yo quiera arreglar el modelo de una u otra pala, yo quero que aeroelast sea cientificamente confiable para el proposito que te di". Parent: the blades are instruments to find code defects; the 3.4 outboard torsional softness (1.3x its own section) is a core-reliability question (element or section-distortion measure), which is why Handoff 4 item 1 comes before any blade-model work. Also asked for one PR of l3/twist-p1 to main.
- L11 (2026-10-26, session 13) User: "si, eso que me estas proponiendo es lo que yo crei que estavamos haciendo desde que desarrolle el store de pruebas de validacion" and "ok puedes empezar con eso en paralelo?". Parent: L3 is closed from the store contract (restamp stale, audit unaudited, decide undecided, second arbiter CalculiX where single, missing capability rows such as mode shapes); store snapshot 2026-10-26: L1 closed (157 trusted), L2 closed (79), L3 open (undecided 10, stale 15, unaudited 9, absent 2, 28 single/no arbiter, 1 blocking gap), L4 open (20 stale), L5 open and blocked (unaudited 11, absent 8; one row touches coupling code). Core-torsion findings in `odd/tasks/core-torsion.md`. Read-only action map launched (explore).
- L12 (2026-10-26, session 13) User decisions on the store action map, verbatim choices: (1) BeamDyn deck class: "reference_model en todas (recomendado)"; (2) V-02: "Darla de baja (recomendado)"; (3) group 23: "Bajarlas; Bernardi re-apuntado a p20 (recomendado)"; (4) S-2 metric: "Media del anillo de punta (recomendado)". Parent: pass 1 (measure at HEAD without --write, es 0.125 runs in the 1 pp band, new K3 verdicts, deck reclassified, V-02 and UTD/Escalera rows dropped, group 20 restamp, gap rotating_modal_shift bounded) by a worker; pass 2 (S-2 ring-mean metric, Bernardi -> p20, missing capability rows) after.
- L13 (2026-10-27, session 14) User: "ya terminaron las tareas del hpc vamos a continuar cerrando l3". Parent: read the 12 pass-1 jobs, ran the S-1 metric dump at es 0.25 / 0.125 and `regression --write` for groups 20 and 34, wrote the pass-1 verdicts, bounded `rotating_modal_shift`, applied the L12 drops (section "Store pass 1 result").
- L14 (2026-10-27, session 14) User: "si mezcla todo y vamos a otra sesion"; chose "Mergear ya (recomendado: dejo la falta escrita)" over running the full suite first. Parent: merged l3/core-torsion with the incomplete full suite recorded (Handoff 5).
- L15 (2026-10-27, session 15) User: "dame un orden de prioridad a resolver de los reds de L3". Parent: order 0 full suite, 1 S-2 ring mean, 2 delta-f centrifugal (HubRad), 3 twist definition then S-7/GJ re-measure, 4 modes (group 5, MAC, 1T/2E, Campbell), 5 T6 then T7, 6 EI_edge (extractor vs W), 7 store hygiene, 8 T5.
- L16 (2026-10-27, session 15) User: "ok vamos a correr la suite completa, para dejar el estado actual, pero como son 8h parado podemos hacer otras cosas en paralelo, dime cuales?". Parent: full suite already running (SLURM 11625665, 8 h, 3185da6 = origin/main tree); parallel work only in a separate worktree, no maturin rebuild (shared venv `_aeroelast`).
- L17 (2026-10-27, session 15) User: "si" + S10; decisions S8, S9. Parent: worktree `../wt/l3-pass2` on branch l3/pass2-s2-ring from origin/main 4b29bc2; T10, T11 added. Finding: the S-2 "shell" value is `argmax(z)`, the first tip-ring node in mesh order (`tools/run_s2_static_cases.py:119`), an arbitrary material point, while the tip load is split equally over the ring.
- L18 (2026-10-27, session 15) Parent: T10b numbers and the metric question; user chose S11. The solver has no MPC / rigid tip coupling, so BeamDyn's axis point load cannot be reproduced exactly; the line traction is the non-singular substitute.
- L19 (2026-10-27, session 15) Parent: S11 cure refuted on the tube (T10c); user chose S12. Session closed at ~200 k with Handoff 6.
- L20 (2026-10-27, session 16) User, verbatim: "1. Revisar el resultado de la suite completa contra scripts/known-red-full.txt. 2. Hacer la comparación en estación interior siguiendo el Handoff 6, en las dos palas, y recién ahí pasarla al test y escribir los veredictos. 3. Después sigue la lista de prioridades: Δf centrífugo (HubRad), re-medir el twist con el cajón, modos, T6/T7. La importación de los sx (T11) va en su propia sesión." Parent: full suite 11625665 still running (1 h 27 min of 8 h at session start), item 2 started in the worktree meanwhile; station rule predeclared.
- L21 (2026-10-27, session 17) User asked what to run in parallel while SLURM 11625665 (full suite) and 11625754/56 (T10c-station es 0.125) run; parent listed: station test draft (T10 step 4), group 5 residual print + audit, Bernardi -> p20, group 23 audit + second arbiter, delta-f prediction, worktree hygiene. User, verbatim: "ok haz todo eso". Parent: the `sx` question was already answered (S9, T11 in its own session per L20); the station test is drafted against S12 but not committed until P1/P2 hold (L20: test after the comparison).
- L22 (2026-10-27, session 17) User, verbatim: "mira  aver si puedes mover tareas a otras colas". Parent: multi-partition requests are refused (partition set in the association); `--test-only` estimates a new equivalent job at 31/10-27/11 on the other partitions vs today 17:56-19:56 for the queued bigmem jobs, so nothing moved; a hedge copy of t10cs-iea34-es0125 went to `sequana_cpu_dev` (11625874, 20 min, own output `iea34-es0125dev.json`); if it completes, the bigmem twin 11625756 is cancelled. The v14asm jobs (turbinesFoam, other project) were not touched.
- L23 (2026-10-27, session 17) User, verbatim: "si a las 3 desiciones que tenia que tomar". Decisions: (1) the group 23 static CCX row (`test_blade_static_tip_deflection_matches_ccx`) is declared non-validation (its load matches no BeamDyn case; S-2 covers static); (2) a p20 row of group 23 above 5 % stays red and `known-red-full.txt` is re-recorded (`check.sh full --record`), no xfail; (3) the S-2 station test keeps the BeamDyn scale 1e-4 vs 2e-4 linearity gate at 0.1 %.
- L24 (2026-10-27, session 18) User, verbatim: "podemos hacerlo en esta sesion" (pass 2 resumed here after the full-suite review of 11625665 and the check gate fix, branch check/sources-guard). Parent: read T10c-station (section "T10c-station RESULT"): P2 refuted, metric back to the user; user chose S13 and S14.
- L25 (2026-10-28, session 19) User, verbatim: "vamos a continuar la validacion. ya terminaron todos los jobs que mandamos, vamos a analizarlos, no te ffies en los numeros de jobs poruqe los estuve moviendo de colas para que terminaran. no quiero que lances mas ningun job salvo que sea estrictamente necesario ya hemos medido demasiado y no arreglado nada, estoy seguro que podemos tener conclusiones precisas con todas las mediciones y diagnosticos que se han hecho". Parent: read every output by name and date, no job launched (section "Session 19").
- L26 (2026-10-28, session 19) User, verbatim: "vamos con a y b, y lo demas dejalo bajo tu criterio." and "luego dime como estamos en vistas a poner esto en produccion para hacer analisis fsi de turbinas eolicas para ver la influencia de la deformacion en el torque". Parent: S15, S16, T15-T18; prediction written before any run.
- L27 (2026-10-28, session 19) User, verbatim: "vamos por partes, Cierra L3, y vamos a limpiar el codigo mezclando y eliminando los worktrees. luego de eso volvemos a lo que hay que hacer para decidir". Parent: L3 declared (section above); branches merged into l3/integration, 41 worktrees removed with logs archived in logs/check/worktree-archive/, 4 unmerged experiment branches kept (cap-arcs, input-T30, s1-gj-metric, te-closure-T37).
- L28 (2026-10-28, session 19) User: closed measurements are deferred until after T7 (5 h of simulation), correct forward from here unless a more significant change appears; TE closed by default with the flat-back cut as an option for the external CFD; "te doy el OK para seguir el plan". Parent: L4 diagnosed and restamped, spanwise rows fixed (section above).
- L29 (2026-10-28, session 19) User: "vamos a cerrar T8 aqui y luego en otra vamos a T19". Parent: T8 closed with the corrected rerun; group 23 rows .5-.7 withdrawn; T19 next session.
- L30 (2026-10-28, session 20) User: "ahora vamos a cerrar t19". Parent: branch l3/t19-ring-fit from main c6af735; prediction "T19 prediction" written before any number; measured on login from existing instruments (no SLURM, L25).
- L31 (2026-10-28, session 20) User chose "Producción sin cambios; arco-piel en guards (Recomendado)" over production with skin-only or skin+web arc weights, after P2 (web entry, H-web) and P4 (dQ -0.56 %, anchor beam -1.78 vs shell -4.97 deg at the tip). Parent: participant reverted, guards on skin arc, T18 re-pin, section "T19 RESULT".
- L32 (2026-10-28, session 20) User asked for `check.sh` scoped re-recording ("no quiero tener que esperar 5h para ver si 4 tests pasan"); parent: `--only` (16fce45, fix b8e7796), registry re-derived for the T19 files. User: "ok entonces cerramos aqui. actualiza el @AGENTS.md y voy para otra sesion con el T21". Parent: AGENTS.md updated, Handoff 7.
- L33 (2026-10-28, session 21) User, verbatim: "vamos a validar T21 e intentar cerrarlo". Parent: offline 10x8 MAC pairing from the T8 eigenvectors (table in "T21 prediction"); asked the MAC threshold and the below-threshold action. User chose "0.95 (el de la predicción T8) (Recomendado)" and "Falla: 'no identificable' (Recomendado)" (S17).
- L34 (2026-10-28, session 21) Parent: T21 closed (section "T21 RESULT"); the prediction held on all rows.
- L35 (2026-12-21, T8 part (b) of `odd/tasks/sonata-style0-adoption.md`; documentation entry written by a worker; no run, nothing re-measured by this entry, no entry above is rewritten). The statements of this document that quote SONATA (T6 "cap chamfer (SONATA convention)", the T9 IEA-3.4 SONATA 6x6 "same chain as the 15") describe `cutoff_style` 2, SONATA's default never overridden by the driver (T84 / L200 of `odd/tasks/l5-two-way.md`); they stay as written, history (style 2). The closure of L3 (D1-D4 declared 2026-11-14, store pass 1 of L12) was measured against the BeamDyn deck and is NOT re-declared or changed by this entry. With `cutoff_style` 0 the SONATA tables were rebuilt and the dependents re-measured; sources `logs/sonata_style0/t6/RESULT.md` and `PART4.md` (feature document L16, L18), `t5/RESULT.md` (L13), `t8/REPORT.md` (L20); SONATA mesh 400, shell stored N20. STYLE 2 -> STYLE 0: spar-cap (CarbonUD / `ud` cap layers) area against the yaml at eta 0.25 / 0.40 / 0.50 / 0.60 / 0.80, IEA-15 -8.22 / -9.38 / -9.01 / -8.26 / -3.70 % -> -0.01 / +0.09 / -0.20 / -0.28 / -0.43 %; IEA-3.4 -5.50 / -5.52 / -4.71 / -4.37 / -3.52 % -> +0.03 / +0.10 / +0.62 / +0.14 / -0.23 % (cap layers; the material reading of `ud` includes the LE / TE reinforcements and is not the cap deficit). IEA-3.4 C3 shell vs BD + SONATA (SON-a / SON-w): LC2 +29.79 / +29.74 -> **+31.82 / +31.78 (wider)**, **LC3 +5.94 / +2.23 (a SON-w-only pass) -> +9.46 / +5.78 (fails under both variants)**, LC1 +7.33 / +8.65 -> +7.22 / +8.50, LC4 +4.35 / +4.32 -> **+7.26 / +7.23 (wider)**, mass +1.22 / +1.96 -> -1.09 / -0.38, modes inside 5 % in both. IEA-15 numbers and the L3 section-stiffness ratios: see L36 of `odd/tasks/l3-outboard-section-stiffness.md` and L135 of `odd/tasks/l3-v2-closure.md`; cross-blade tables: the "Style-0 SONATA addendum" of `docs/validation_cross_model.md`. DECLARED UNCERTAINTY of the style-0 IEA-15 numbers, carried by reference (L11 of `odd/tasks/sonata-style0-adoption.md`; see also its L6, L8, L10): style-0 EI_edge is not mesh-converged at eta 0.45-0.50 (+1.41 % from SONATA mesh 300 to 400, +1.95 % from 400 to 500), eta 0.1 run-to-run scatter K 1.26e-5, net mesh mass excess within 0.5 % of M11 at 22 of 26 stations (0.10 +1.65 %, 0.20 +1.21 %) with its stiffness effect unmeasured, `noadh` unscreened, SONATA mesh 400 throughout; the shell is ONE mesh (N20) and nothing is mesh-converged. Q7 caption of every IEA-22 / IEA-3.4 style-0 number: SONATA mesh 400, one build per station, no mesh-convergence, no replicate / reproducibility and no mass-screen evidence at style 0 for these blades (not estimable); the L11 uncertainty of the IEA-15 reference is the only measured one and does not transfer to them. THE REPORT'S READING, quoted with its stated strength (`logs/sonata_style0/t8/REPORT.md` section 4.4, feature document L20; the worker's reading of the evidence, not an adoption, and the user's S2 rule, which of the three represents the physics, stays with the evidence): (1) style 2 is rejected as a representation of the yaml layer content on the spar-cap area evidence (strong: 7-9 % of the cap lost by a tool parameter, three independent references, closed-form cause; the deck inheriting that deficit in EA and EI_flap is moderate, inferred through one reproduction, N01); (2) style 0 is closest in cap area, EA and mass (strong for cap area and EA on IEA-15, moderate for mass); (3) the evidence does NOT support a single best table for all four stiffnesses: style 0 EI_flap is 0.940 of the independent thin-wall integral at 0.25-0.65 and 0.884 at 0.50 / 0.60 (cause not identified, not the cap area), its EI_edge carries about 2 % of unconverged mesh at 0.45-0.50, and GJ separates none of the three. The two measurements that would decide it do not exist: an independent 2D / 3D section solve of EI_flap and EI_edge at 0.25 / 0.40 / 0.50 / 0.60, and a 2021-pipeline SONATA run at `cutoff_style` 0 or NREL's own SONATA input (N01, Q2). Open questions Q1-Q10 of the feature document stay open and are not resolved here (Q1 whether style 0 replaces the SONATA reference text and q0, Q2 / N01 the deck's own `cutoff_style`, Q7 mesh evidence, Q10 the residual F1 linear term); adoption of the style-0 table is the user's decision, and no verdict, anchor, band, tolerance, registry entry or closure of this document is changed to style 0 by this entry.
