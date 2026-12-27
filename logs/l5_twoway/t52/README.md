# L5 T52 (S5, S11): diagnosis of the E1 tip-edge red (ours -1.418 m vs OpenFAST q0 -1.560 m)

Written BEFORE the measurement of each step (a step's section 1-2 text is frozen when its job is submitted; md5 of this file is printed by the job logs).
No tolerance, band, anchor or stored reference is changed. A disagreeing result or a null is the deliverable. Documentation / post-processing tools only; `src/` untouched.

## 0. What was read before this text (disclosure)

Stored numbers seen while planning, NOT produced by this task: run 11780239 cross-application (`logs/l5_twoway/t24/tight60_false_cross.json`: shell coned under our loads -1.4345 m,
BeamDyn SONATA nl under our loads -1.5376 m, under AeroDyn (DT 0.01) loads -1.5029 m, shell under AeroDyn loads -1.4012 m), OpenFAST DT 0.01 tip edge -1.5665 m, q0 -1.5602 m (`logs/l5_twoway/t44/dt_refs5.json`),
T51 coupled ours -1.4180143 m (`logs/l5_twoway/t51/table.json`, row "tip edge m, axis read z 117"), L110 shell tip edge 1.639 m and loads resultant (99160, 830157, 102615) N (`logs/l3v2/p7k66/shell_pm4.json`).
NOT seen before this text: BeamDyn or shell under the T51 mean loads, anything with the DT 0.00125 AeroDyn loads, any tip probe, any load-component split.

## 0.1 Mesh and configuration the code builds (AGENTS rule 9)

- ONE mesh for every number of this task: N20 chord-scaled, the mesh of the T51 run 11786724 (`$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724/case/solid.yaml`):
  GmshBladeMesh yaml=IEA-15-240-RWT.yaml (windIO v2), skin_reference mid, chord_divisions 20, span_aspect 1.0, h_range [0.05, 0.25], web_min_thickness 0.001, min_band_elements 2,
  tip_cap True (the line `describe()` prints in every job log), 38485 nodes, rcm renumber, coned -4 about the hub (cone_structure true), hub radius 3.97 m, rated 7.56 rpm, gravity off.
  Rebuilt through `tools/l5tw_t5f_cross.build_shell_from_run_case`, the path the runner takes; the guard "run mesh vs coned shell max distance" must be <= 1e-6 m (T22 value 1.4e-14).
- Convergence evidence for THIS quantity: none is added here. The tip edge on N20 is `NOT mesh-converged-shown` (L110 (ii), L5 T51 NOT shown): all terms are N20 and compared on N20 only; the conclusions are
  statements about the N20 mesh. The N20 -> N30 behaviour of the structure share (-6.75 % -> -6.69 %, run 11778983 vs 11780174, L77) is quoted as the only available evidence.
- Metric (ONE definition, row E1 of the T6 draft): the tip edge displacement of the reference axis read at z = 117 (`l5tw_t5d_core.extrapolate_to`, linear continuation of the last two 0.5 m slabs / quadrature points), BeamDyn blade frame `TDyr`
  sign (negative = toward the trailing edge in the tool sign; every ratio below is sign-free). The OpenFAST reference is the tip node `B1TipTDyr`, Richardson value q0 = -1.5602187915 m (uncertainty 1.1e-4 m).
  The read-definition difference between "profile extrapolated to z 117" and "tip node" is measured as its own term (H-E1a, t4), not assumed zero.
- The T51 mean loads: `logs/l5_twoway/t51/means.npz` (field F, last whole revolution, 4 snapshots 54/56/58/60 s, rotor frame, coned coordinates).
  AeroDyn loads for the "loads" term: the OpenFAST DT 0.00125 run of T44 (`$SCRATCH/l5_twoway/t44/ref_dt00125/flex/run.out`, the run closest to q0: tip edge -1.56094 m vs q0 -1.56022 m), mean over the last whole revolution,
  through the production projector (`l5tw_t5f_cross`). It is NOT q0 loads (q0 is a Richardson value of the tip edge only); the difference is the term t5 below.
  OpenFAST deck: Gravity 0.0 (`run.fst`), tilt -6, precone -4, UA_Mod 3, ModCoupling 3, SONATA BeamDyn from the same yaml.

## 1. H-E1a: closure / bookkeeping of the tip-edge gap, one definition, one mesh, the T51 run

Quantities (tip edge, BeamDyn frame, m; all from ONE job: `tools/l5tw_t5f_cross.py` on the T51 means, then `tools/l5tw_t52_decomp.py`):

| symbol | definition |
|---|---|
| O  | T51 coupled ours, axis read z 117 (T51 table row), -1.4180143 m |
| S  | shell static, K_eff u = f_ours + f_cf, coned, under the T51 mean loads (`shell.cone-4_ours`) |
| B  | BeamDyn SONATA nonlinear, root coned 4, rated omega, under the same loads (`bd.up4_ours_nl`) |
| A  | BeamDyn SONATA nonlinear under the AeroDyn DT 0.00125 loads (`bd.up4_ad_nl`) |
| P  | OpenFAST DT 0.00125 BeamDyn profile (`B1N001..051_TDyr` means) extrapolated to z 117 (the BeamDyn read definition) |
| T  | OpenFAST DT 0.00125 tip node `B1TipTDyr` |
| Q  | q0 = -1.5602187915 m |

Gap G = O - Q (positive = our magnitude smaller). Telescoping terms (they sum to G exactly, by construction of the list; the residual is what they leave over for structure + loads):
t0 = O - S (coupled vs static shell, our side); t1 = S - B (STRUCTURE); t2 = B - A (LOADS: our loads vs AeroDyn loads on the SAME BeamDyn); t3 = A - P (static mean-load cross-application vs OpenFAST's own BeamDyn run, same read);
t4 = P - T (read definition: profile at z 117 vs tip node); t5 = T - Q (DT 0.00125 vs Richardson).
CLOSURE RESIDUAL R = t0 + t3 + t4 + t5 (everything that is neither a structure difference nor a load difference). The user's three-term wording "structure (ours vs BeamDyn under our loads), loads (BeamDyn under our loads vs OpenFAST),
residual" is also printed: structure' = t0 + t1, loads' = t2 + t3 + t4 + t5, and then the residual is 0 by construction (not informative); the informative form is the one above.
Also printed for provenance: the same chain on the stored run 11780239 (DT 0.01 loads and reference), and the L77 ratio definitions (structure = S/B - 1; load = S/S_ad - 1 with S_ad the shell under the AeroDyn loads).

Reading (pre-set):
- |R| <= 1 % of |Q| (0.0156 m): the "remainder about -3.3 %" was bookkeeping; the gap is structure t1 + loads t2 (+ negligible closure).
- |R| > 1 % of |Q|: an unexplained share of size R is reported as such, with its terms (which of t0, t3, t4, t5 carry it). It is attributed only if a term is itself a read definition (t4) or a reference-DT effect (t5), which are measured; t3 (static
  mean-load cross-application vs the coupled dynamic run) would stay "named, not shown": candidates (not tested here) are the mean of a nonlinear response vs the response to the mean, AeroDyn's local load directions vs the production projector, 1P dynamics. Gravity is excluded by the deck (Gravity 0.0).
- The structure term t1 is split in the report into linear (S - BeamDyn lin) and nonlinear (BeamDyn lin - nl; the shell has no geometric nonlinearity, declared T11 / L25) so that H-E1b can be compared with the right part.
Planning-pass check (verify, not trust): the chain quoted in L124 (-6.75 structure, +1.57 load, "remainder about -3.3") takes its first two numbers from run 11778983 (L77) and the gap from run 11780239; its "load" is the response of the SAME shell to the
load difference, not an additive term of the S - B - A - P telescope. The tool prints both so the mismatch is a number, not an opinion.

## 1.1 Amendment before any number of H-E1a exists (job 11788368)

The first submission (job 11788368, `t52_cross`, 10 s, COMPLETED but the python step died) stopped at `KeyError: 'AB1N001Mm'` in `l5tw_t5d_defs.of_means`: the DT 0.00125 run of T44 does not write the AeroDyn pitching moment
(`Mm`, `Cl`, `Cd`, `Cm`, `Theta`, `Phi`, `Curve` are in the T5d deck only). No result was produced. Decision (no number involved): re-run the SAME deck with the same binary, changing ONLY the AeroDyn node output list
(the 7 lines of `$SCRATCH/l5_twoway/t5d/of_flex/AeroDyn15.dat`, the only difference between the T5d and the T44 AeroDyn files, checked with `diff`), into `$SCRATCH/l5_twoway/t52/of_dt00125/flex`, `scripts/slurm/l5_t52_openfast.sbatch`.
Identity gate (pre-set): the tip edge `B1TipTDyr` mean over the last whole revolution of the new run must equal the stored DT 0.00125 value (-1.5609446568 m, `dt_refs5.json`) within 1e-4 m, else the rerun is not the T44 run and its loads are not used.
Sensitivity (pre-set, secondary): the same H-E1a decomposition with the AeroDyn loads of the DT 0.01 run of T5d (`$SCRATCH/l5_twoway/t5d/of_flex`, the stored reference loads) is also written; the two differ only in A, P, T. The primary is DT 0.00125.

## 2. H-E1b: mechanism of the structural share (tip probes, load split, sign convention) -- written before the job is submitted

Product: `tools/l5tw_t52_probe.py`, one job, ONE mesh (the run-case mesh of section 0.1, coned -4, K_eff = K + K_G + K_SP rotating 7.56 rpm about +y through (0, 0, -3.97), gravity off),
shell = linear static solve (`K_eff u = f + f_cf`), BeamDyn = the SONATA blade of S3 (`logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat`, the T5d / T5f BeamDyn) and, for the sign-convention table only, the stock deck blade
(`IEA-15-240-RWT_BeamDyn_blade.dat` of `IEA15_DECK_DIR`, the BeamDyn of L110 / `tools/l7k_bd.py`), root coned 4 deg, rated omega, QuasiStaticInit, the T5f settings. "lin" = BeamDyn at load scale 0.01 around the
no-load (centrifugal) state, response rescaled (`l5tw_t5d_cross.bd_total`), the operating point K_eff linearises. Reads: the tip edge of the axis at z 117 (section 0.1) and, as a second read, the mean of the tip nodes (z >= 116.99).
All responses below are INCREMENTS over the no-load state unless "total" is written. Sign: BeamDyn blade frame, edge = `TDyr` (negative = toward the trailing edge in the tool sign); every ratio is sign-free.

### 2.1 Tip probes (the two compliance ratios)

A tip force of 1000 N at the BeamDyn reference-axis point of the tip, along BD x (flap, +) and along BD y (edge). Shell: minimum-norm nodal forces over the TipNodes with zero moment about that point
(`l7k_shell.min_norm`, the T66 rule); BeamDyn: one point-load row at eta = 1. Compliances C_ab = response a per force b (m / N). Ratios shell / BeamDyn:
r_ee = C_edge<-edge, r_ef = C_edge<-flap (the cross compliance of L110), and for the record r_ff, r_fe.
Gates (pre-set): shell reciprocity |C_ef - C_fe| / |C_ef| <= 1e-6 (K_eff is symmetric and the two forces share one point and one distribution: a violation is a CODE defect of the probe or of K_eff); BeamDyn lin reciprocity within 5 % (reported, not a gate).

### 2.2 Rated load split and the prediction

The T51 mean loads (section 0.1) as blade-frame nodal forces split by direction into the flap component (BD x), the edge component (BD y) and the axial component (z); each keeps its own moment about the reference axis (the moment
arm is part of the nodal forces). Each component is applied alone to the shell (K_eff) and to BeamDyn lin (SONATA). E_f, E_e, E_a = BeamDyn lin tip-edge increments of the three components; shell counterparts e_f, e_e, e_a.
Superposition gate (pre-set): sum of the three components within 2 % of the response to the whole load, for both structures.
Consistency gate (pre-set): the shell total here (no-load + increment of the whole load) equals the `shell.cone-4_ours` tip edge of H-E1a (`cross_t51.json`) within 1e-5 m.
Measured structural shares on these loads: M_lin = S - B_lin (shell minus BeamDyn lin, totals), M_full = S - B_nl (H-E1a t1), M_nl = B_lin - B_nl.
PREDICTION from the two ratios and the rated load split: P_lin = (r_ee - 1) E_e + (r_ef - 1) E_f (the axial component and the moment-induced parts carry ratio 1 by assumption: not predicted).
Pre-set reading, the comparison being for the LINEAR share because compliance ratios of a linear operator cannot predict BeamDyn's geometric nonlinearity (the shell has none, declared T11 / L25; M_nl is reported with its own size and is NOT addressed here):
- |P_lin - M_lin| <= 30 % of |M_lin|: the linear share is the shell-vs-BeamDyn compliance difference (edge stiffness and flap -> edge cross compliance, T66 / L110: of these L110 closed only the edge stiffness, it left the cross term unexplained); this is a model difference, not a defect.
- otherwise: P_lin does not explain the share; the unexplained part M_lin - P_lin is reported with its size and named "not shown".
Secondary (reported, not the criterion): P_lin against M_full, and the direct per-component shares (e_f - E_f, e_e - E_e, e_a - E_a), which are measurements, not predictions.
What would point to a code defect: a gate above failing; a shell total here not equal to H-E1a's; a shell edge response that changes with the read definition (axis z 117 vs tip-node mean) by more than 1 % of the response.
What would point to a read-definition issue: the axis-vs-tip-node read moving the shell/BeamDyn ratio by more than 2 pp.

### 2.3 Sign convention: L110 (shell LARGER, +17 %) against L77 (shell SMALLER, -6.7 %)

Facts established by reading, not measured here: L110 compares the shell with the STOCK DECK BeamDyn blade (`tools/l7k_bd.py`, deck variant) under the L106 production rigid-BEM rated load (resultant 830 kN
in y, `logs/l3v2/p7k66/loads_pm4.npz`), reading the tip nodes; L77 / T24 compare with the SONATA BeamDyn (`--sonata`) under the mean loads of the COUPLED flexible run (resultant 737 kN in y). Two factors differ (BeamDyn blade, load case), a third could (read).
Measurement: the 2 x 2 table, tip edge shell / BeamDyn lin - 1 and shell / BeamDyn nl - 1 in %, for load in {L106 rigid-BEM (loads_pm4.npz mapped on the mesh of 0.1, guard <= 1e-6 m), T51 coupled mean} and BeamDyn in {stock deck, SONATA},
read {axis z 117, tip-node mean}. Pre-set reading: the cell (L106, deck, lin, tip-node) reproduces L110's +17.07 % within 3 pp (else the L110 number is not reproduced on this tree and the table says so); the main effect of a factor is the mean of its two single-factor moves;
a factor "explains the sign" if its main effect is >= 50 % of the difference between the cells (L106, deck) and (T51, SONATA). Directions: the shell tip-edge increment has the same sign as BeamDyn's in every cell (else a frame defect).
If L106 cannot be mapped (guard) the table is reduced to the T51 loads (deck vs SONATA) and the L110 cell is reported as NOT reproduced; no substitute load is built.

### 2.4 Amendment before the H-E1b job is submitted: the load-mapping guard

Reading `logs/l3v2/p7k66/loads_pm4.npz` against the T51 means on the login node (no mesh built, no displacement): the L106 file has 5394 nodes (z 9.4 .. 111.7 m, up to 0.070 m away) that do not coincide with the run-case mesh,
and ALL of them carry zero load (norm of the load on those nodes / total = 0.0). The guard of section 2.3 ("<= 1e-6 m") is therefore applied to the nodes that CARRY a load (distinct mesh node within 1e-6 m for every loaded node,
and the resultant unchanged by the mapping), and the number of unloaded nodes off the mesh is recorded; the same rule is used for the T51 means. Nothing else of 2.3 changes.

## 2.5 Added before the H-E1b job is submitted: H-E1a-root, is t3 a load-transfer difference or a response difference?

t3 = A - P (BeamDyn nl under the AeroDyn mean loads minus OpenFAST's own BeamDyn tip edge, same read) is the one term of H-E1a that is neither structure nor loads by construction. Stored evidence read before this text: on run 11780239 with the DT 0.01 loads it is +0.0637 m
(A = -1.5029 m against OpenFAST -1.5665 m, `tight60_false_cross.json` and `t5d/of_flex`), i.e. it exists on the stored pair, so it is not an artefact of the DT 0.00125 re-run.
Measurement (same job as H-E1b, same BeamDyn SONATA blade, same rotating coned settings): the BeamDyn root reactions `RootMxr` (edge moment) and `RootMyr` (flap moment) of the nonlinear static run under (i) the AeroDyn loads of the OpenFAST run
(`--of-run`, through the production projector exactly as `l5tw_t5f_cross`), (ii) the T51 mean loads, against the mean (last whole revolution) `B1RootMxr`, `B1RootMyr` of the SAME OpenFAST run (the l7c_cone_openfast comparison: BeamDyn driver and OpenFAST root loads share the BeamDyn root frame).
Frame sanity (pre-set): flap `Myr` of (i) within 2 % of OpenFAST's (the flap moment is the thrust, already compared in T5d / T22 within ~2 %); if not, the edge comparison is not interpreted.
Reading of the edge moment, dM = (M_BD(AD loads) - M_OF) / |M_OF|:
- |dM| <= 1 %: the loads handed to BeamDyn reproduce OpenFAST's root reaction; t3 is then a RESPONSE difference (static response to the mean loads vs the mean of the coupled dynamic response, or BeamDyn solver state), named, not shown further.
- |dM| >= 2 %: the projection / frame of the AeroDyn loads carries a share of t3; the size of that share is NOT inferred from dM (no sensitivity measured here), only that the load transfer differs by dM.
- 1 % < |dM| < 2 %: inconclusive, reported as such.
Not measured: the dynamic mean-of-nonlinear effect itself (no OpenFAST run with a mean-load static BeamDyn state is available), 1P.

## 2.6 Amendment AFTER job 11788405 (probe), before the job named here: the reciprocity gate FAILED

Job 11788405 (all other gates passed): the pre-set gate of 2.1, shell reciprocity |C_ef - C_fe| / |C_ef| <= 1e-6, gave 1.647e-02 (FAIL, recorded as such in `probe.json` / the job log). The read of 2.1 is the axis displacement at z 117 (slab fit and extrapolation), while the force is
distributed over the TipNodes: a read that is not work-conjugate to the load, so the 1.6 % need not be an asymmetry of K_eff. It might also be one. Not reinterpreted; settled by the work-conjugate form on the SAME probe forces and the SAME K_eff
(`tools/l5tw_t52_recip.py`, one job, section 2.6 text frozen at submission):
- W_ef = f_edge . u(f_flap), W_fe = f_flap . u(f_edge) (nodal vectors over all DOFs); asymmetry a_W = |W_ef - W_fe| / max(|W_ef|, |W_fe|); and the matrix asymmetry a_K = ||K_eff - K_eff^T||_F / ||K_eff||_F.
- a_W <= 1e-8 and a_K <= 1e-10: K_eff is symmetric to solver precision; the 1.6 % of the gate is the read definition (the compliance reads of H-E1b are not work-conjugate), no code defect shown in K_eff. The probe ratios keep their sizes, quoted with that 1.6 % as read uncertainty.
- a_K > 1e-10 or a_W > 1e-8: K_eff (or its solve) is NOT symmetric: a code finding, reported with its size; the probe ratios are then not used as clean compliances.

## 3. RESULTS (written after the jobs; the pre-set texts above were not changed after their jobs were submitted, only appended)

Jobs (all COMPLETED 0:0 unless noted; products in this directory): 11788368 (first cross, died at `KeyError AB1N001Mm` before any number, section 1.1), 11788372 OpenFAST DT 0.00125 re-run with Mm (22 min, sequana_cpu; identity gate PASS: tip edge -1.5609446568 m, difference to
the stored value 0.0, bit-identical), 11788394 `cross_t51.json` (primary), 11788384 `cross_t51_dt001.json` (secondary, DT 0.01 loads), 11788405 `probe.json` (H-E1b), 11788449 `recip.json` (section 2.6). Decompositions: `decomp.{json,md}` (primary),
`decomp_dt001.{json,md}` (secondary). Mesh of every number: N20 run-case mesh, 38485 nodes / 39667 elements, coned -4, guard 1.4e-14 m (job logs). Snapshot: `$SCRATCH/tmp/l5_t51/snap` (git archive 4e8b57f4 + the T34 .so).

### 3.1 H-E1a (primary: AeroDyn loads and OpenFAST of DT 0.00125, reference q0), m and % of |q0| = 1.56022 m

| term | m | % of q0 |
|---|---|---|
| t0 coupled ours - shell static (O - S) | -0.00002 | -0.001 |
| t1 STRUCTURE shell - BeamDyn nl under our loads (S - B) | +0.10276 | +6.586 |
|   of which linear (S - BeamDyn lin) | +0.06521 | +4.180 |
|   of which BeamDyn geometric nonlinearity (BeamDyn lin - nl; the shell has none) | +0.03755 | +2.407 |
| t2 LOADS BeamDyn nl: our loads - AeroDyn loads (B - A) | -0.02298 | -1.473 |
| t3 BeamDyn nl under AeroDyn mean loads - OpenFAST's own BeamDyn profile (A - P) | +0.06318 | +4.050 |
| t4 read definition, profile at z 117 - tip node (P - T) | -0.00001 | -0.000 |
| t5 DT 0.00125 - Richardson q0 (T - Q) | -0.00073 | -0.047 |
| GAP G = O - Q (-1.41801 - (-1.56022)) | +0.14220 | +9.114 |
| CLOSURE RESIDUAL R = t0 + t3 + t4 + t5 | +0.06243 | +4.001 |

Arithmetic check G - sum(t) = 0. Reading (pre-set): |R| = 4.00 % of |q0| > 1 %: the "remainder" was NOT bookkeeping; it is an unexplained share of +0.0624 m, carried by t3 (the other three terms sum to -0.0008 m); the read definition (t4) and the DT (t5) are measured and negligible.
Secondary (AeroDyn loads and OpenFAST of DT 0.01): t2 -0.01788, t3 +0.06365, t5 -0.00630 (the DT artefact of the stored reference), R +0.05733 (3.67 %), same reading. Stored run 11780239 on the same telescope: G +0.12571 (8.06 %), t1 +0.10310 (6.61 %), t2 -0.03472,
t3 +0.06365, t5 -0.00630, R +0.05732. The L77 ratio definitions on the T51 loads: structure -6.757 %, load +1.564 % (L77 N20: -6.75 / +1.57, run 11778983), i.e. the planning numbers are reproduced, and they are not additive terms: the L124 chain
"-6.75 + 1.57 + remainder -3.3" closed only because the remainder was a plug; its size (3.3 % of the DT 0.01 reference, 3.7 % of q0) is now the measured t3 (+ DT artefact).
t3 is not edge-specific: the same static-cross-application-vs-OpenFAST closure on the tip FLAP is +0.458 m (BeamDyn nl under AeroDyn loads 14.545 m, OpenFAST 15.003 m; 3.05 %, `cross_t51.json`).
H-E1a-root (section 2.5): root reactions, OpenFAST (mean, last revolution) | BeamDyn nl under the AeroDyn loads | under our loads, MN m: edge Mxr 6.0846 | 5.9751 | 5.9845; flap Myr 54.106 | 53.749 | 54.772.
dM(edge) = -1.80 %, dM(flap) = -0.66 % (frame sanity PASS, <= 2 %): by the pre-set rule the edge reading is INCONCLUSIVE (1 % < |dM| < 2 %); no share of t3 is attributed to load transfer, and none is excluded.

### 3.2 H-E1b

Gates: shell total here vs `cross_t51.json` 3.9e-14 m PASS; superposition shell 3.0e-14, BeamDyn lin 6.0e-4 (limit 2e-2) PASS; load mapping T51: 33091 loaded nodes, 1.4e-14 m, resultant kept; L106: 33091 loaded nodes at 0.0 m, 5394 unloaded nodes off the mesh, resultant kept (99160, 830157, 102615) N.
Reciprocity gate (2.1) FAILED: 1.647e-02 (limit 1e-6). Settled by 2.6 (job 11788449): work-conjugate asymmetry a_W = 1.9e-10 (limit 1e-8), matrix asymmetry a_K = 1.7e-17 (limit 1e-10): K_eff is symmetric; the 1.6 % is the axis read, which is not
work-conjugate to the tip force. The compliance ratios below carry that 1.6 % as read uncertainty (BeamDyn lin reciprocity of the same read: 0.86 %).

Tip compliances (m/N, tip forces 1000 N, increments) and ratios shell / BeamDyn:

| | C_ee | C_ef (edge <- flap) | C_ff | r_ee | r_ef | r_ff | r_fe |
|---|---|---|---|---|---|---|---|
| shell | 3.754e-5 | -1.564e-6 | 7.479e-5 | | | | |
| BeamDyn SONATA (S3) | 3.953e-5 | -1.632e-6 | 7.936e-5 | 0.9495 | 0.9587 | 0.9424 | 0.9348 |
| BeamDyn stock deck | 3.361e-5 | -0.857e-6 | 7.699e-5 | 1.1170 | 1.8254 | 0.9714 | 1.7616 |

Against the SONATA blade the shell is STIFFER (smaller compliance) by 5 % in edge, 4 % in the cross term, 5.8 % in flap: the cross compliance is not 1.6-1.9 times. The 1.6-1.9 of L110 is reproduced against the STOCK DECK blade (1.83 / 1.76 here).
Rated load split on BeamDyn SONATA lin (increments, tip edge m): edge component E_e = -0.7409, flap component E_f = -0.6867, axial E_a = +0.0030. PREDICTION P_lin = (r_ee - 1) E_e + (r_ef - 1) E_f = +0.06577 m against the measured linear share
M_lin = S - B_lin = +0.06521 m (ratio 1.009, |P - M| = 0.9 % of M): WITHIN 30 % (pre-set). Against the full share M_full = +0.10276 m (secondary) P is 64 %: outside, the rest is M_nl = +0.03755 m (BeamDyn geometric nonlinearity, not addressed by compliance ratios).
Direct per-component shares (shell - BeamDyn lin, increments): flap component +0.0390, edge component +0.0297, axial -0.0012 m (the sum differs from M_lin by the no-load centrifugal difference 0.0015 m and the BeamDyn superposition defect 0.0009 m).

Sign convention, tip edge shell / BeamDyn - 1 in % (probe.json `table_2x2_excess_pct`; axis read z 117 | tip-node mean):

| load | BeamDyn | lin, axis | lin, tip node | nl, axis | nl, tip node |
|---|---|---|---|---|---|
| L106 rigid-BEM rated (resultant y 830 kN) | stock deck | +16.91 | +17.01 | +12.03 | +12.12 |
| L106 | SONATA | -4.49 | -4.42 | -5.74 | -5.66 |
| T51 coupled mean (resultant y 734 kN) | stock deck | +15.71 | +15.80 | +10.71 | +10.80 |
| T51 | SONATA | -4.40 | -4.32 | -6.76 | -6.69 |

(the L106 / deck / lin / tip-node cell +17.01 % reproduces L110's +17.07 % within 0.1 pp; the T51-SONATA nl cell -6.69 % reproduces L77's -6.69 / -6.75 %.) Main effects on lin (axis): BeamDyn model -20.76 pp, load -0.55 pp, difference between the two named cells -21.31 pp:
the BeamDyn model explains 97 % of the sign flip, the load case 3 %; the read (axis z 117 vs tip nodes) moves any cell by <= 0.1 pp; all shell and BeamDyn edge responses have the same direction (negative, toward the trailing edge). The stock-deck BeamDyn deflects LESS in edge than SONATA
(T51 loads, nl: -1.281 vs -1.521 m); L110's "shell larger" is a statement about the deck blade, L77's "shell smaller" about the SONATA blade (S3: SONATA arbitrates). No frame or sign defect.

### 3.3 What the evidence says, and what it does not

- Of the 9.11 % gap: STRUCTURE 6.59 % = 4.18 % linear shell-vs-SONATA compliance (predicted to 0.9 % from two tip-probe ratios and the rated load split: the shell is 4-6 % stiffer than the SONATA beam, the same offset as the flap F1 share, r_ff 0.942 against F1 structure -5.45 %) + 2.41 % geometric
  nonlinearity the linear shell lacks; LOADS -1.47 % (our loads deflect MORE than the AeroDyn loads, so they reduce the gap); UNEXPLAINED +4.00 % = t3, a property of the reference side of the method (BeamDyn static under AeroDyn mean loads falls short of OpenFAST's own BeamDyn by 4.05 % in edge, 3.05 % in flap).
  This points to a MODEL DIFFERENCE (shell linear stiffness vs SONATA; missing geometric nonlinearity; both already declared: S-2 +8.1 %, T11 / L25) plus a reference-side closure that is not attributed; NOT to a code defect (K_eff symmetric, superposition, coupled = static to 2e-5 m,
  mapping guards) and NOT to a read-definition issue (t4 and the tip-node read < 0.1 %, sign-convention contradiction resolved as BeamDyn model).
- NOT shown: the cause of t3 (candidates untested: mean of the nonlinear response vs response to the mean load, dynamic / inertial effects of the coupled run, 1P; gravity is excluded by the deck, Gravity 0.0); how much of t3 is load transfer (root edge moment -1.80 %, inconclusive);
  mesh convergence of any term (N20 only; the structure share -6.75 / -6.69 % at N20 / N30 of L77 is the only evidence); BeamDyn discretisation of the tip edge here (order 10, refine 2, as T5f; L110 found edge < 0.1 % sensitive); the tip-probe ratios are for tip forces and carry 1.6 % read uncertainty;
  that the agreement of P_lin with M_lin (0.9 %) is not partly fortuitous (the two direct component shares, +0.0390 and +0.0297 m, are not the two terms of the prediction, +0.0284 and +0.0374 m; only their sums agree); a nonlinear shell (M_nl);
  the sensitivity of torque / power to any of this beyond T48 (-0.02 pp thrust, -0.06 pp torque for the whole tip-edge gap).

# FOLLOW-UP (2026-12-15): attribute or bound t3 = BeamDyn static under the AeroDyn mean loads minus OpenFAST's own BeamDyn (+0.06318 m tip edge, 4.05 % of q0; tip flap +0.458 m, 3.05 %)

Rules as above: no tolerance, band, anchor or stored reference changed; every test's reading is written here BEFORE its measurement; tests in order cheapest first; stop at the first hypothesis that closes the term within 1 % of q0
(edge 0.0156 m; flap 1 % of its own q0, 14.9992 m -> 0.150 m); nulls are reported. t3 is quoted as A - P (A static BeamDyn nl under the AeroDyn loads, P OpenFAST's BeamDyn profile read at z 117), edge and flap, from `cross_t51.json` / `decomp.json`.

## 4.0 What the static case contains (read from the files of job 11788394, `$SCRATCH/l5_twoway/t52/bd-11788394/up4_ad_x1/`, not measured)

- BeamDyn driver, `DynamicSolve True`, `t_final = dt = 0.01`, and the value read is the FIRST output row = the `QuasiStaticInit` solution (static equilibrium with centripetal accelerations, `twist_p1.pick_row`); the primary file is the OpenFAST `BeamDyn.dat`
  line for line except `SumPrint`, `OutFmt` (ES16.8) and one extra channel (`diff` against `of_dt00125/flex/BeamDyn.dat`): order_elem 10, quadrature 2 (trapezoidal), refine 2, the SONATA blade file.
- Rotation: `RootVel(4) = 0.791681348705` rad/s (= 7.56 rpm) about the global x axis; hub: `GlbPos = 3.97 * D[2] = (-0.27693, 0, 3.96033)`; cone: `GlbDCM = D` (4 deg, `GlbRotBladeT0 True`); gravity 0 0 0; no `DistrLoad`, no `TipLoad`.
- Loads: blade-frame nodal loads of the production projector, binned to 0.5 m slabs (`bin_rows`), then moved onto the 11 GLL nodes of the order-10 element by NEAREST node with the lever-arm moment (`l7c_cone_beamdyn.snap_rows_to_nodes`):
  point loads, 11 rows (first rows: eta 0, 0.033, 0.108, 0.217, ...); resultant force and moment about any point conserved, the spanwise distribution is lumped.
- OpenFAST (decks of `of_dt00125/flex`): the same BeamDyn input; ElastoDyn: no blade DOFs, `GenDOF False`, fixed `RotSpeed 7.56`, `PreCone -4`, `HubRad 3.97`, `ShftTilt -6`, gravity 0 (`run.fst`), steady uniform wind 10.59 m/s, `PLexp 0`, no tower, ModCoupling 3. The loads reach BeamDyn as a DISTRIBUTED load
  mapped from the 50 AeroDyn nodes (not as 11 point loads); the only azimuth dependence is the 6 deg tilt (skewed inflow, 1P).
Differences already visible: (a) point-loads at 11 nodes vs distributed loads; (b) 1P from tilt vs a mean-load static state; (c) the inertial state of both is the rotating, coned, prebent blade, both with `QuasiStaticInit` (the dynamic states in OpenFAST then evolve from it).

## 4.1 Group 1 (BeamDyn only, loads of the primary pipeline = those of H-E1a, DT 0.00125 run; one job, `tools/l5tw_t52_static.py`)

Base case (gate): the static case rebuilt by the new tool must reproduce A of `cross_t51.json` (edge -1.49777 m, flap 14.5454 m) to 1e-6 m, else the tests are not run on the same case.

H1a: rotation on / off. Same rows, `RootVel(4)` = 0.791681348705 versus 0 (the hub position and cone unchanged). Readings (pre-set): (i) rotation is applied in the static case iff the no-load tip flap changes by >= 0.1 m (centrifugal flap);
(ii) BOUND: E_rot = (tip value with rotation) - (without); if |E_rot| < |t3| (edge 0.0632 m; flap 0.458 m) then even the complete absence of the inertial loads could not account for t3, and H1 is excluded as the cause; if |E_rot| >= |t3| H1b decides.
H1b: static versus steady dynamic. The same case run with the driver's dynamic solve (`t_final` 6 s, `dt` 0.005) under the same constant rows and rotation; D = (mean of the tip value over the last 2 s) - (first row, the static solution).
Readings: |D| <= 0.1 % of q0 (edge 0.0016 m; flap 0.015 m): the static solution is the steady dynamic state, H1 and the BeamDyn-side part of H3 are null; |D| >= 1 % of q0: the static case lacks a dynamic / inertial effect and D is the size of that share;
in between: partial, D reported. The residual oscillation is reported (peak-to-peak over the last 2 s) so the mean can be judged.
H2a: root reactions, six components. OpenFAST means (last whole revolution) `B1RootFxr, Fyr, Fzr, Mxr, Myr, Mzr` of the DT 0.00125 run against the BeamDyn static `RootF*r, RootM*r` of the base case. d_k = (BD - OF) / max(|OF_k|, 1 % of the norm of its vector (forces or moments)).
Reading: all six |d_k| <= 0.5 %: the loads handed to BeamDyn reproduce OpenFAST's root reaction (load transfer closed at the root, the remaining difference is in the spanwise distribution or in the response); any force |d_k| >= 1 %: the load MAGNITUDE differs; any moment alone >= 1 %: the spanwise distribution
differs; 0.5-1 %: inconclusive. (Nothing is inferred about the size of a share from a root d; that is the job of H2b.)
H2c: lumping. The same rows applied with nearest-node lumping (base, production) versus consistent (shape-function) lumping onto the same 11 GLL nodes: F_j = N_j(eta) F, M_j = N_j(eta) (M + lever_j x F), exactly the energy-consistent nodal loads a distributed load would produce in an order-10 Lagrange element, resultant and moment about any point conserved.
Reading: the change of the tip value dL = (consistent) - (nearest): |dL| >= 1 % of q0 and of the sign that moves A toward P: lumping closes t3 (its size is dL); |dL| <= 0.1 % of q0: lumping null.

## 4.2 Group 2 (needs two new OpenFAST runs, written before they were made): H2b applied load as BeamDyn actually receives it, and H3 steady versus unsteady

Two OpenFAST runs, DT 0.01, 60 s, ModCoupling 3, the decks of `$SCRATCH/l5_twoway/t5d/of_flex` (the stored DT 0.01 reference, AeroDyn node outputs with Mm) with ONLY these changes: `OutFmt` of `run.fst` "ES16.8E3" (the deck's ES10.3E2 quantises a steady tip edge to 1e-3 m),
BeamDyn `OutList` extended by `RootAppliedFxr, Fyr, Fzr, Mxr, Myr, Mzr` (BeamDyn's own applied loads mapped to the root, distributed + point) and the blade-node channels `DFxr, DFyr, DFzr, DMxr, DMyr, DMzr` (applied distributed force / moment at the 51 blade nodes);
R0 = unchanged physics (shaft tilt -6, 1P from the skewed inflow); R1 = `ShftTilt 0` (steady uniform wind, no shear, no tower, gravity 0, precone -4 kept: the rotor is axisymmetric, so every blade quantity is steady).
Gates (pre-set): R0 tip edge within 1e-4 m of the stored DT 0.01 value (-1.5665209 m, `dt_refs5.json` values[0]) = identity with the stored reference; R1 steady: peak-to-peak of the tip edge over the last revolution <= 1e-4 m; for both, the integral of DF / DM
(trapezoid in arc length over the 51 nodes, `trapezoid_weights`) equals `RootApplied` within 0.3 % (force and moment vectors, floor-normalised as in H2a), else (iii) below is not interpreted.
Per run X in {R0, R1}: P_X = OpenFAST BeamDyn profile read at z 117 (edge, flap), A_X = BeamDyn nl static under the AeroDyn mean loads of X through the production projector (the H-E1a pipeline, the same code as group 1), t3_X = A_X - P_X.
H3 reading: t3_R0 must reproduce the stored +0.0637 m (edge) within 1e-3 m (else the pipeline differs). If |t3_R1| <= 1 % of q0: the term is carried by the azimuthal variation of the coupled run (1P: mean of the nonlinear / dynamic response against the response to the mean load) and H3 closes it,
its size being t3_R0 - t3_R1; if |t3_R1 - t3_R0| <= 0.1 % of q0: the term is a steady-state difference, H3 null (the tilt-driven 1P does not matter); otherwise partial with that share.
H2b, on R1 (clean) and R0:
(i) applied-load closure: OpenFAST mean `RootApplied{F,M}xr` against the resultant force and root moment (about the root point, all components) of the rows our static case applies (before and after the nearest-node snap): the closure rule of H2a.
(ii) spanwise: cumulative applied force from the tip at eta 0.2, 0.4, 0.6, 0.8, 0.9, 0.95: OpenFAST DF integrated against our rows; report the largest relative difference (relative to the root value); no reading beyond the number, it feeds (iii).
(iii) replacement: the OpenFAST applied distribution of X (DF, DM at the 51 nodes, `rows_from_distributed`) applied in the same driver case, nearest-node lumping (the production lumping) and consistent lumping: A_DF. Reading by `term_reading` against P_X:
closes (|A_DF - P_X| <= 1 % of q0): the AeroDyn -> BeamDyn load transfer of our pipeline (projector, frames, mapping) is what t3 measures; null (change <= 0.1 % of q0 relative to t3_X): with the exact loads OpenFAST's BeamDyn receives, the static BeamDyn still falls short: the term is not in the load transfer.

## 4.3 Group 1 RESULT (job 11788473, `static_group1.json`; base gate PASS: the rebuilt static case reproduces A of `cross_t51.json` to 0.0 m)

t3 in this section's sign: A - P, edge +0.06318 m, flap -0.45804 m (A = 14.5454 m, P = 15.0035 m).
- H1a: rotation IS applied (no-load tip flap +1.1451 m with rotation). E_rot = with - without rotation, under the AeroDyn loads: edge +0.03586 m, flap -0.3008 m. Both are SMALLER than the terms (0.0632 m, 0.458 m): by the pre-set bound H1 is EXCLUDED as the cause
  (the complete absence of the inertial loads would move the edge by 0.036 m, less than the term, and in the wrong direction for the flap). Verdict: excluded.
- H1b: INVALID, not a reading. The dynamic driver run (6 s, dt 0.005) under the constant rows did not stay at the static state: tip edge -1.498 -> -1.31 (t = 0.5 s) -> -0.11 (t = 2 s) -> +0.28 (t = 3 s) -> -1.61 m (t = 6 s), root edge force -88 -> +124 -> -41 kN: the swing follows the rotation of the blade
  through a load that does not turn with it (the driver's point loads are constant external loads, not loads rotating with the root). The pre-set rule would print "closes" (D = +0.716 m); that is the signature of a mis-specified test, not of a missing inertial effect, and the number is not used.
  The steady-dynamic question is asked correctly by the OpenFAST run R1 of 4.2, where the loads rotate with the blade. (Recorded here, not hidden: the unusable value D edge +0.71606 m, flap +0.96124 m in `static_group1.json` `H1b`.)
- H2a (root reactions, OpenFAST mean vs BeamDyn static, d = (BD - OF) / max(|OF|, 1 % norm)): Fxr +0.42 %, Fyr +0.24 %, Fzr +9.96 %, Mxr -1.80 %, Myr -0.66 %, Mzr -0.84 %. Pre-set reading: a force differs by >= 1 %: "the load MAGNITUDE differs", and the offender is the axial force:
  Fzr OpenFAST 1.1915e6 N, BeamDyn static 1.3101e6 N (+118.6 kN). The blade files of both are the same properties (1898 numbers of the distributed block identical, max difference 0.0; the headers differ only in the damping flag, irrelevant to a static state).
- H2c (lumping): consistent instead of nearest-node lumping moves the tip edge by dL = -0.01067 m and the flap by +0.1701 m: t3 edge +0.06318 -> +0.05251 m, flap -0.45804 -> -0.28798 m. Pre-set reading: PARTIAL for both (edge 17 % of the term, flap 37 %), neither closes (edge residual 0.0525 m = 3.4 % of q0).
  Nothing else changed; the root reactions under consistent lumping are the same as under nearest (Fzr 1.31035e6).
Stop rule: nothing closed within 1 % of q0, so the next tests run.

## 4.4 H4 (POST HOC: the outputs of 4.3 point to the axial force), pre-set before it is measured

Observation (4.3): the one root component that is off by more than 1 % is the axial force Fzr, +118.6 kN (+9.96 %). An axial tension that is 10 % too high stiffens the blade (geometric stiffening, K_G), so BeamDyn-static would deflect LESS than OpenFAST in both edge and flap, the
sign and order of t3 (edge +4.05 %, flap -3.05 %); the flap and the edge being affected alike is what the term does. The axial root force is the sum of an inertial part (centrifugal reaction of the coned, prebent blade) and the axial component of the applied load.
Group 2 therefore also measures, in the same job (the OpenFAST runs R0 / R1 of 4.2 carry `RootApplied*`; the BeamDyn driver cases get the same channels added to the primary file, by wrapping `twist_p1.tune_deck`, nothing else changed):
H4a (inertial part): I = RootFzr - RootAppliedFzr (and x, y) of OpenFAST (mean of the last revolution) versus the same difference of the BeamDyn static case. Reading: |I_BD - I_OF| <= 1 % of |I_OF| (floor-normalised): the inertial state is the same, the Fzr gap
is the applied axial load; >= 3 %: the inertial / centrifugal state differs (a different H1: not the rotation switch but what the rotating blade carries: mass, hub radius, coned geometry); between: inconclusive.
H4b (applied part): BeamDyn's own `RootApplied{F,M}xr` of the static case against OpenFAST's, closure rule of H2a (all six within 0.5 %: closed; any force >= 1 %: magnitude differs).
H4c (closing test, only the axial component touched): the rows' axial force Fz (column 3 of the rows) scaled by s = OpenFAST RootAppliedFzr / BeamDyn-static RootAppliedFzr (moments and the other components unchanged), static case run again: A_c, t3_after = A_c - P; reading by `term_reading` (<= 1 % of q0 closes; change <= 0.1 % of q0 null).
Sensitivity (not a reading): the same with Fz set to zero, to give dA / d(axial applied force).
If H4 closes the term, the axial applied force of OUR pipeline (production projector: the rotor-plane-normal load projected onto the coned, prebent blade) differs from what AeroDyn hands BeamDyn; that is a property of OUR side of the comparison (the shell twin receives the same
projected load), and its effect on the structure and loads shares is quantified by running the shell twin with the corrected axial component (README 4.5, written then).

## 4.5 Amendments after the first run of group 2 (job 11788492 died in `H4c` before writing; nothing of it is a result, but three facts were read from its log and from the OpenFAST files, written here BEFORE the re-run)

Facts read (not yet readings): (1) the OpenFAST blade-node channels `B1N###_DF*r`, `DM*r` are ALL ZERO in the run.out of R0 and R1 (this build does not populate them): H2b(ii) and (iii) of 4.2 cannot be done and are dropped; (2) the BeamDyn DRIVER writes all `RootApplied*`
channels as zero, so the applied load of the static case is taken from the rows it is given (`row_resultants`, the driver applies them exactly: the rows are on the GLL nodes and the snap conserves force and moment) and H4b is H2b(i) of 4.2; (3) the R1 tip edge is not steady over the last revolution
(mean -1.581 m, min / max -1.607 / -1.556 m): residual blade vibration at 60 s, so the steadiness gate of 4.2 (p2p <= 1e-4 m) FAILS and is reported as failed. H3 is then read with that limitation: R1 removes the tilt-driven 1P, not the ringing.
Also read: OpenFAST `RootApplied` (R1, mean) Fxr 728.76 kN, Fyr -99.89 kN, Fzr -84.74 kN; our rows' resultant in the same (blade) frame has Fz about +35 kN (the `H2b(i)` print: max |d| 142.6 % on a force). The axial applied force differs by about 120 kN, the size of the 118.6 kN difference of the reaction Fzr of H2a.
H4a is evaluated as written in 4.4 with the applied force of the static case = the rows' resultant (sign convention of the two sides is checked by the result itself: if the conventions were opposite the inertial parts could not agree).
New post hoc hypothesis, pre-set here before any run of it, H4d (follower loads): AeroDyn's section loads are perpendicular to the DEFORMED local axis (the blade orientation reaches AeroDyn from BeamDyn); our projector builds them perpendicular to the UNDEFORMED local tangent (`force_projection.py`: "Np is normal to the local undeformed blade tangent", the projector "is built once on the reference
geometry") and the static case applies them as fixed-direction loads in the root frame. A blade that bends downwind by a slope theta turns a thrust F into an axial component -F sin(theta) toward the root: 720 kN x sin(6.7 deg) = 84 kN is the size seen in OpenFAST's RootAppliedFzr.
Test (BeamDyn only): fixed-point iteration, rows_k = R(theta_{k-1}) rows_0 (force and couple of every row rotated by the minimal rotation taking the undeformed tangent into the deformed tangent of the previous static solution, at the row's eta; deformed tangent from `deck.qp + TDr` along the 51 nodes), static case A_k, until |A_k - A_{k-1}| <= 1e-4 m (at most 6 iterations).
Readings: (a) the follower rows' resultant against OpenFAST's RootApplied (closure rule of H2a): all six <= 0.5 %: the follower picture reproduces what BeamDyn receives in OpenFAST; (b) `term_reading` of t3 after (<= 1 % of q0 closes), edge and flap, against P of the same OpenFAST run.
If (a) and (b) hold, the term is on OUR side of the comparison (the coupled shell run applies undeformed-direction loads, as does our static cross-application); then 4.6 (group 3, written before it runs) measures the shell twin with the same rotation.

## 4.6 RESULT of group 2 (job 11788511, `static_group2.json`; OpenFAST runs 11788484: R0 identity gate PASS (tip edge -1.566520897 m vs stored -1.566520895, 2e-9), R1 steady gate FAIL: p2p 0.0504 m (residual ringing), so R1 removes the tilt-driven 1P only)

- H2b(i) applied load, OpenFAST `RootApplied` against our rows' resultant (R0 | R1): Fx +0.47 | +0.48 %, Fy +0.15 | +0.15 %, **Fz +142.6 | +142.3 %** (OpenFAST -83.6 | -84.7 kN, ours +35.6 | +35.8 kN: a 119 kN difference), Mx -1.14 | -1.15 %, My +0.04 %, Mz -21 % (torsion, 0.1 % of My, sign differs).
  Pre-set reading: force MAGNITUDE differs; the offender is the axial component only. (The OpenFAST blade-node channels `DF*`, `DM*` are zero in this build: spanwise distribution not observable; the first group-2 job died before writing, section 4.5.)
- H4a inertial part (RootF - RootApplied), BeamDyn static vs OpenFAST: Fx -0.016 %, Fy +0.60 %, Fz -0.014 % (1.27477e6 vs 1.27459e6 N): SAME inertial state (pre-set <= 1 %). The rotating, coned, prebent blade carries the same centrifugal axial force in both; the whole Fzr gap of H2a (+118.6 kN) is the applied axial force. H1 stays null.
- H4c (rows' axial force scaled by s = -2.35 so that its resultant equals OpenFAST's RootAppliedFzr; moments and the other force components untouched): t3 edge +0.06366 -> +0.00184 m, flap -0.45998 -> -0.00900 m: pre-set reading CLOSES for both (<= 1 % of q0: 0.12 % and 0.06 % of q0); R1: edge +0.06464 -> +0.00174, flap -0.46463 -> -0.00588 m.
  Sensitivity (axial force set to zero): edge -0.01802 m, flap +0.13063 m (so the axial force is worth about 0.15 m of tip flap per 36 kN removed; the 119 kN difference is worth about 0.06 m / 0.46 m).
- H4d (follower rotation by the BeamDyn slope, force AND couple, flap and edge planes): converges in 3 iterations, max slope 16.8 deg; applied Fz -86.3 kN (-3.1 % against OpenFAST: the follower picture reproduces the axial applied force), but Fy -1.32 % further from OpenFAST (-97.2 vs -98.5 kN: the edge-plane rotation turns the tangential force, which OpenFAST's does not show)
  and Mx -3.1 %; t3 edge +0.06366 -> +0.03827 m, flap -0.45998 -> -0.18581 m: pre-set reading PARTIAL (R1 the same: +0.03878, -0.18677).
- H3 (tilt 0 against tilt -6, same pipeline): t3 R0 +0.06366 m, R1 +0.06464 m (change +0.00098 m <= 0.1 % of q0): pre-set reading NULL for edge and flap (flap -0.45998 -> -0.46463 m). With the steady gate failed this reads: removing the tilt-driven 1P does not change the term; it is not the 1P or the mean of the nonlinear unsteady response.
Stop rule: H4c closes the term within 1 % of q0 (a closing test with the OpenFAST axial resultant, not yet a mechanism: H4d reproduces the axial applied force within 3 % but closes 40-60 %).

## 4.7 Group 3 (written before it ran): the mechanism restricted to the flap plane (H4e, post hoc) and the effect on OUR side (shell twin)

H4d turned the tangential force too (Fy -1.3 % away from OpenFAST) because it used the full tangent rotation; the quantity OpenFAST's applied Fz points to is the flap-plane slope (normal force of the section turned by the flap slope). H4e: the same fixed-point iteration with only the rotation about the edge axis,
theta(z) = arctan(s0(z) + d(flap displacement)/dz) - arctan(s0(z)), s0 = the prebend slope of the key points (BD frame, `flap_slope`); BeamDyn (AeroDyn loads of the DT 0.00125 run, the loads of H-E1a) and the shell twin.
Readings, pre-set: (a) A_e (BeamDyn static, AeroDyn loads, flap-plane follower): the applied resultant against OpenFAST's RootApplied of the DT 0.00125 run is NOT available (that run has no `RootApplied`); use R0 of 4.2 for the applied check (closure rule of H2a) and the DT 0.00125 run for the table;
`term_reading` of t3 after: closes (<= 1 % of q0) = the flap-plane follower picture is the mechanism of the term; partial = part of it; null = not. (b) Shell twin on our side: S_e = the shell (K_eff of the production solver, T51 mean loads, coned) with every nodal force rotated by theta(z of the node) from the shell's own flap axis profile, 3 iterations;
B_e = BeamDyn nl under the T51 loads with the same rotation; A_e as above. Updated telescope with O_e = O + (S_e - S) (the coupled run is NOT re-run: an estimate of what a follower-load coupled run would give, from the static twin), S_e, B_e, A_e, and the same P, T, Q.
Reading: the follower correction matters for a share of the table if it moves it by >= 0.1 % of q0 (0.0016 m for the edge); the closed table of 4.8 prints both versions side by side. If t3_e <= 1 % of q0, the 4.00 % "closure" residual is not a reference-side closure but a model-side term our coupled run does not carry.

## 4.8 RESULT of group 3 (job 11788531, `static_group3.json`; the readings of 4.7 applied unchanged) and verdict on t3

- H4e (BeamDyn static, AeroDyn loads of the DT 0.00125 run, flap-plane follower rotation, converged in 3 iterations): A -1.49777 -> -1.54066 m, t3 edge +0.06318 -> +0.02029 m (1.30 % of q0), flap -0.45804 -> -0.18612 m (1.24 % of its q0): pre-set reading PARTIAL for both (68 % and 59 % of the term), just outside the 1 % line.
  Check on R0 (the run with `RootApplied`): follower rows' applied FORCES against OpenFAST's: Fx -0.17 %, Fy +0.15 %, Fz -0.63 % (-84.18 vs -83.65 kN), i.e. the flap-plane follower reproduces all three applied force components within 0.63 %; t3 on R0: edge +0.06366 -> +0.02041, flap -0.45998 -> -0.18637 m (the same partial).
  The applied MOMENT rows of every check (H2b(i), H4d, this one) are NOT interpreted: `row_resultants` takes the moment about the root with UNDEFORMED positions, BeamDyn's `RootApplied` moments use the deformed ones (a 84 kN axial force at 9 m of lateral displacement is 0.8 MN m, 1.4 % of My); the d of Mx, My, Mz in 4.6 and above is a definition mismatch, not a finding.
- H4c (axial resultant scaled to OpenFAST's: closes both rows to 0.12 % / 0.06 % of q0 and R1 the same) and H4e (the mechanistic follower, 68 % / 59 %): the term is the AXIAL APPLIED FORCE. The measured quantity that closes it is OpenFAST's own `RootAppliedFzr` (-83.6 kN) against our +35.6 kN; the mechanism that reproduces that force within 0.63 % without being told it is the rotation of the section loads with the
  deformed flap slope (loads perpendicular to the DEFORMED local axis, the AeroDyn convention; our projector builds them perpendicular to the UNDEFORMED tangent). What is left after the mechanism (0.0203 m edge, 0.186 m flap) is NOT attributed: candidates not tested here: the spanwise distribution of the axial force (OpenFAST's is unobservable, DF channels are zero), twist/torsion moment (Mz sign differs, 112 kN m),
  the 0.47 % excess of our Fx, the ringing mean of OpenFAST's own run (R1 p2p 0.050 m).
- H1 (inertial loads / rotation): null (bound 0.036 m < 0.063 m; same inertial axial force to 0.014 %). H2 root reactions: the only force that differs is Fzr, through the applied axial force; the lumping (H2c) takes 17 % / 37 % of the term (consistent lumping), not the cause. H3 (1P / mean of nonlinear): null (tilt 0 changes t3 by 0.00098 m). H1b invalid as a test (see 4.3).
- The term is on OUR side of the comparison: our coupled run applies the aerodynamic section loads perpendicular to the undeformed tangent (`force_projection.py`), so it carries a tip-axial force of the wrong sign and ~120 kN too large against what OpenFAST applies. Quantified on the static twin (the coupled run is NOT re-run; O_e = O + (S_e - S) is an estimate):

| edge, m (% of q0) | unrotated loads (as H-E1a) | flap-plane follower loads |
|---|---|---|
| gap G = O - q0 | +0.14220 (9.114) | +0.14790 (9.479, estimate) |
| t1 structure, shell - BeamDyn nl under our loads | +0.10276 (6.586) | +0.15416 (9.881) |
| t2 loads, BeamDyn nl: our loads - AeroDyn loads | -0.02298 (-1.473) | -0.02580 (-1.654) |
| t3 BeamDyn nl under AeroDyn loads - OpenFAST's BeamDyn | +0.06318 (4.050) | +0.02029 (1.301) |
| t0 + t4 + t5 | -0.00076 (-0.049) | -0.00076 (-0.049) |
| closure residual R | +0.06243 (4.001) | +0.01954 (1.252) |

  The 4.00 % residual is therefore mostly NOT a reference-side closure: 2.75 pp of it is the follower term, which BeamDyn-under-follower-loads carries and our linear shell does not, and it moves into the STRUCTURE share (6.59 -> 9.88 %), not out of the gap (9.11 -> 9.48 %, the estimated O_e is 0.0057 m smaller than O).
  Caveat on the shell column: the linear shell has K_G from the centrifugal state only; the follower rotation changes only the direction of its loads, not the geometric stiffening by the applied tension (BeamDyn's softening by the smaller tension), so S_e carries the smaller part of the effect and the true model-side term is larger than S_e - S shows; the nonlinear shell (T56) is the instrument for that.
  FLAP row (same chain, tip flap, m (% of q0 14.9992)): unrotated: gap -0.9292 (-6.195), t1 -0.8001 (-5.334), t2 +0.3246 (+2.164), t3 -0.4580 (-3.054); follower: gap -1.2003 (-8.002, estimate), t1 -1.3612 (-9.075), t2 +0.3427 (+2.285), t3 -0.1861 (-1.241). The flap structure share F1 of the table (-5.3 %) grows to -9.1 % once BeamDyn carries the follower loads: the previous "structural, shell stiffer" reading of F1
  contained about 3.7 pp of a load-direction effect, which the shell cannot show.
- NOT shown: the spanwise distribution of OpenFAST's applied axial force (DF / DM zero in this build); what closes the remaining 1.3 % (0.0203 m edge, 0.186 m flap); the effect on a coupled run with follower loads (not run; the estimate is the static twin, with the K_G caveat); the effect on rotor thrust / torque / power and on the flex-minus-rigid deltas (not measured: T48's sensitivities
  were computed for the edge-gap, not for this term); mesh convergence (N20 only); the root-moment check of any applied load (undeformed-position definition); R1 not steady (gate failed, ringing p2p 0.050 m); the mean of OpenFAST's tip edge includes that ringing in both references.
