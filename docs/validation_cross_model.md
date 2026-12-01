# Cross-model spread of the blade structural models

Every reference in L3 is a numerical model: the IEA reference turbines were never built, so no measurement exists. This
document puts our shell next to every other official or independent model of the same blade and separates the two kinds
of difference:

- **same input, different solver** (code verification): our shell vs CalculiX on the same mesh, layup and load;
- **different input or formulation** (model difference): the windIO yaml layup vs the BeamDyn deck vs the ElastoDyn
  tables, beam vs shell, full 6x6 vs assumed modes.

Agreement with CalculiX says the solver solves the problem it is given; it says nothing about the mesh, the materials or
the layup being the right description of the blade. That question is answered only by the spread between models.

Feature document: `odd/tasks/l3-cross-model-multiblade.md` (specs S1-S7, tasks T1-T11). Evidence: `logs/l3xm/t{1,2,3}/`
(not tracked; scripts `tools/l3xm_t*.py`).

## IEA-15-240-RWT (official windIO v2 yaml, BeamDyn v1.1 deck)

Models:

| column | model | input | mesh / discretisation |
|---|---|---|---|
| shell | aeroelast MITC4/MITC3 shell | windIO v2 yaml layup | gmsh chord-scaled N20 AR 1, 38 485 nodes (converged N15-N30, `odd/tasks/gmsh-chord-scaled-mesh.md`) |
| CCX | CalculiX S8R/S6 composite shell | same yaml, same nodes | same N20 corners, quadratic midsides |
| BD deck | OpenFAST v5 BeamDyn, official 6x6 deck | `IEA-15-240-RWT_BeamDyn_blade.dat` | p20 modal, p60 static |
| BD SON-a | BeamDyn, SONATA+ANBA4 6x6 of the yaml, SONATA's own TE adhesive | same yaml | same harness as BD deck |
| BD SON-w | BeamDyn, SONATA 6x6 of the yaml as written (`noadh`) | same yaml | same harness |
| ED | OpenFAST v5 ElastoDyn, 2 flap + 1 edge assumed modes | official ED blade file | modal (MBC3) / time-marched to steady state |

Signed % vs the BD deck (absolute values in the evidence files):

| quantity | shell | CCX | BD SON-a | BD SON-w | ED | other |
|---|---|---|---|---|---|---|
| mass | +0.16 | - | -1.75 | -2.05 | +2.25 | IEA xlsx +1.38 |
| parked 1F | +2.19 | +2.22 | -0.88 | -0.84 | +7.12 | |
| parked 1E | -1.29 | -1.32 | -1.96 | -2.12 | +6.77 | |
| parked 2F | -0.02 | -0.04 | +0.65 | +0.12 | +8.84 | |
| parked 2E | -3.34 | -3.41 | -2.28 | -2.84 | n/a (no 2nd edge DOF) | |
| rated 7.56 rpm 1F | +1.72 | +1.73 | n/a (BD rotating fails) | n/a | +6.5 | |
| rated 1E | -1.38 | -1.31 | n/a | n/a | +6.7 | BD rated 1E printed-only |
| rated 2F | -0.13 | -0.17 | n/a | n/a | +8.6 | |
| S-2 LC1 gravity tip | -4.75 | -4.79 | +1.25 | +0.92 | **-12.58** | |
| S-2 LC2 tip flap force | +3.42 | +4.01 | +3.25 | +3.55 | n/a (no static solve / load input) | |
| S-2 LC3 tip edge force | **+11.93** | **+12.28** | **+17.60** | **+19.39** | n/a | |
| S-2 LC4 distributed flap | -5.23 | -5.24 | +4.27 | +4.49 | n/a | |
| S-1 EI_flap (0.2-0.85 mean) | +5.3 | - | - | - | +8.7 | yaml layup alone +4.2 |
| S-1 EI_edge | -4.7 | - | - | - | +2.2 | yaml layup alone -2.8 |
| S-1 EA | +6.5 | - | - | - | n/a (no axial DOF) | yaml layup alone +6.1 |
| S-1 GJ (mean abs) | 8.16 | - | - | - | n/a (no torsion DOF) | |
| S-7 tip-torque twist, band 0.2-0.85 vs the BD deck run | +24.7 | +22.7 | +5.2 | +27.5 | n/a (no torsion DOF) | the S-7 test reads +17.6 (shell) / +17.4 (CCX) against its own K66 integral, which the BD deck run undershoots by 4.3 % (T80, L133) |

Shell vs the same-input models (solver check and beam-vs-shell on one input):

| quantity | shell vs CCX | shell vs BD SON-a | shell vs BD SON-w |
|---|---|---|---|
| mass | - | +1.94 | +2.26 |
| parked 1F / 1E / 2F / 2E | -0.03 / +0.03 / +0.02 / +0.08 | +3.09 / +0.68 / -0.66 / -1.08 | +3.06 / +0.85 / -0.14 / -0.51 |
| rated 1F / 1E / 2F / 2E | -0.01 / -0.07 / +0.04 / -0.35 | n/a | n/a |
| S-2 LC1 / LC2 / LC3 / LC4 | +0.03 / -0.57 / -0.31 / +0.02 | -5.93 / +0.16 / -4.82 / -9.11 | -5.62 / -0.13 / -6.25 / -9.31 |

Readings:

1. **Solver.** Shell and CalculiX on the same problem agree within 0.08 % on parked modes, 0.35 % on rated modes and
   0.6 % on S-2 (whole-field max deviation 2.3 %, LC2). CalculiX includes spin softening in its perturbation step and
   matches the shell with K_SP (1E +0.07 %), not without it (+1.5 %). This closes the solver, not the model.
   Caveat (S4): the CalculiX numbers exist on N20 only; S8R and MITC4 discretise differently, so the agreement is
   shown on one mesh, not as a convergence trend.
2. **The official representations disagree among themselves.** Mass spans 65.6-68.5 t (SONATA -2.1 % to ED +2.3 %);
   ElastoDyn sits 6.5-8.8 % above BeamDyn in every frequency and 12.6 % below it in gravity tip deflection (its own
   tables as an Euler-Bernoulli beam give -8.2 %, the 3-mode basis another -4.75 %, `logs/l3xm/t1/report.md`).
3. **Edgewise tip load: the deck is the outlier.** Every yaml-derived model (shell, CCX, both SONATA variants) is 12-19 %
   softer than the BD deck under a tip edge force; the shell is the stiffest of them.
4. **Flap: the shell is stiffer than SONATA where the load weights the root.** Under a tip flap force the shell matches
   SONATA within 0.2 %, but under the distributed load (-9.1 %) and gravity (-5.9 %, with 1.9 % more mass) it deflects
   less: root-weighted flap stiffness of the shell exceeds SONATA's. Not attributed yet.
5. **Frequencies:** the shell sits inside the SONATA-deck band except 1F (+3.1 % vs SONATA, +2.2 % vs deck); ED is outside
   every other model by 6-9 %.
6. **Torsion has the widest input spread.** Two SONATA readings of the same yaml differ by 22 pp in tip-torque twist
   (+5.2 % and +27.5 % vs the deck run); the shell (+24.7 %) lies inside that band, near the yaml-as-written reading.
   Which reading is the yaml's intent is the open D1 question (l3-v2-closure L117).

L5 one-way rated rows (odd/tasks/l5-one-way.md L7, HEAD a8cb874, N20, shell vs BD linear; recorded before the phase 6-7
fixes of l3-v2-closure, so not on this table's configuration and to be re-measured in L5): tip flap -2.2 % (AeroDyn loads)
/ -2.1 % (production BEM loads); tip edge -27 % / -34 % (RED); tip twist -2.8 % / -12.0 %. ElastoDyn: S-5 out-of-plane tip
16.10 m vs shell 16.16 m (+0.37 %) on the retired es 0.25 mesh only.

## IEA-22-280-RWT (official windIO v2.0 yaml, BeamDyn deck)

Input: `tests/IEA22MW/reference/upstream/IEA-22-280-RWT.yaml`; OpenFAST decks `tests/IEA22MW/reference/openfast/` (the yaml
and six OpenFAST files are byte-identical to 7c3cf5df, `source.json`). Blade length 137.8 m (shell, windIO), BeamDyn
deck reference axis 138.2035 m, rated 7.0611 rpm (yaml; 7.0611 rpm x TipRad 142 m = 105.0 m/s = the yaml maximum tip
speed). Same columns and conventions as the IEA-15 section; signed % are against the BD deck unless stated.

**Mesh configuration (stated once, AGENTS.md rule 9).** Every shell and CalculiX number below is on one mesh: gmsh
chord-scaled N20, AR 1, `min_band` 2/1.0, skin on the mid-surface (`V2_BLADE_CHORD_DIVISIONS=20`), 50 075 corner nodes,
51 603 quads + 146 triangles (S8R / S6 in CCX), quality gate passed. Convergence evidence is the C2 study of L13
(`logs/l3xm/iea22/convergence/result.json`, N15 / N20 / N30 = 34 067 / 50 075 / 98 965 nodes): every quantity changes
< 1 % (mass +0.158 / +0.091 %; modal N15->N20 <= +0.293 % (parked and rated); S-2 N20->N30 <= 0.284 %; S-1 band means
N20->N30 <= 0.353 %; S-7 ratio -0.319 %). CalculiX exists on N20 only (as on IEA-15).

**Load scaling (S5).** S-2 loads are the IEA-15 loads times `s2_factors` (`logs/l3xm/iea22/s2_scaled_loads.json`; the
factor makes each case's BD-deck tip deflection the same fraction of the blade length as on IEA-15): LC1 0.705941
(g = 6.92528 m/s^2), LC2 1.030406 (1.030406 MN), LC3 1.027547 (1.027547 MN), LC4 0.907973 (4.53987 kN/m). The factors
come from the deck driver (p60) at scale 1e-4; scale 2e-4 changes the response by <= 5.3e-5 (linear).

Models (differences from the IEA-15 table only):

| column | model | evidence (job; revision) |
|---|---|---|
| shell | MITC4/MITC3, N20 above | modal 11765019 / 11765020, S-2 / S-1 / S-7 11765019 (HEAD 96e1127f plus the then-uncommitted `tools/l3xm_blade.py` IEA-22 constants, L13); `logs/l3xm/iea22/N20/` |
| CCX | S8R/S6 composite, same N20 corners, linear CENTRIF + PERTURBATION for rated | 11765198 (rev 362c4349); `logs/l3xm/iea22/N20/ccx/job_logs/report_ccx.log` |
| BD deck | OpenFAST v5 BeamDyn, `IEA-22-280-RWT_BeamDyn_Blade.dat`, p20 modal, p60 static | 11765213 (modes, mass), 11765004 (static) |
| BD SON-a / SON-w | BeamDyn with the SONATA 6x6 of the yaml, own adhesive / `noadh`; 30 deck stations, station 0.034483 interpolated (below) | 11765216 / 11765218; `logs/l3xm/iea22/bd/iea22/N20/report_bd/results.json` |
| ED | OpenFAST v5 ElastoDyn, 2 flap + 1 edge assumed modes, parked, gravity only (ShftTilt +-90, PreCone 0, CompAero 0) | 11765208; `logs/l3xm/iea22/ed/RESULT.md` |

Signed % vs the BD deck (absolute values in the evidence files; ED values computed from `ed/.../compare.json` and the
deck run):

| quantity | shell | CCX | BD SON-a | BD SON-w | ED | other |
|---|---|---|---|---|---|---|
| mass | -0.88 | - | -1.97 | -2.21 | -0.47 | tabular source not in the repository |
| parked 1F | -1.98 | -1.98 | -1.99 | -1.78 | +2.91 | |
| parked 1E | -2.54 | -2.47 | -0.60 | -0.57 | +4.65 | |
| parked 2F | -1.62 | -1.62 | -1.90 | -1.62 | **+214.44** (artefact, reading 2) | |
| parked 2E | -2.59 | -2.53 | -1.18 | -1.14 | n/a (no 2nd edge DOF) | |
| rated 7.06 rpm 1F / 1E / 2F / 2E | 0.407451 / 0.512302 / 1.083065 / 1.466408 Hz | 0.407436 / 0.514070 / 1.083985 / 1.485984 Hz | n/a (BD rotating modal fails on IEA-15, not attempted here) | n/a | n/a (ED rated not run) | no deck reference: absolute values |
| S-2 LC1 gravity tip | +3.45 | +3.45 | +4.45 | +3.97 | +8.66 | |
| S-2 LC2 tip flap force | **+17.24** | **+17.21** | +9.07 | +9.07 | n/a (no static solve / load input) | |
| S-2 LC3 tip edge force | +4.52 | +4.43 | +8.31 | +8.93 | n/a | |
| S-2 LC4 distributed flap | +2.42 | +2.43 | +7.32 | +7.32 | n/a | |
| S-1 EI_flap (0.2-0.85 mean), principal / load-case reference | -1.32 / -1.53 | - | - | - | not measured on IEA-22 | |
| S-1 EI_edge | -3.56 / -3.12 | - | - | - | not measured | |
| S-1 EA | -0.40 / -0.40 | - | - | - | n/a (no axial DOF) | |
| S-1 GJ (signed mean; mean abs 8.02 / 5.18) | -5.41 / -1.23 | - | - | - | n/a (no torsion DOF) | |
| S-1 mass/length | +0.43 / +0.43 | - | - | - | - | |
| S-7 ratio vs the deck K66 integral, band 0.2-0.85 | +18.51 | not run | not run | not run | n/a (no torsion DOF) | the test tolerance is 5 %: `within_tolerance` False |

Deck absolute values (parked, Hz): 1F 0.386700, 1E 0.519225, 2F 1.066371, 2E 1.493473; mass 82 816.3 kg (138.2035 m
axis); S-2 at the scaled loads: LC1 -2.628 m, LC2 +96.900 m, LC3 +40.597 m, LC4 +10.674 m. Shell N20: parked 0.379036 /
0.506016 / 1.049128 / 1.454866 Hz; mass 82 085.6 kg; LC1-LC4 -2.7188 / +113.604 / +42.433 / +10.933 m.

Shell vs the same-input models (solver check and beam-vs-shell on one input):

| quantity | shell vs CCX | shell vs BD SON-a | shell vs BD SON-w |
|---|---|---|---|
| mass | - | +1.11 | +1.36 |
| parked 1F / 1E / 2F / 2E | -0.005 / -0.076 / -0.001 / -0.056 | +0.01 / -1.95 / +0.29 / -1.42 | -0.21 / -1.98 / 0.00 / -1.46 |
| rated 1F / 1E / 2F / 2E | +0.004 / -0.344 / -0.085 / **-1.317** | n/a | n/a |
| S-2 LC1 / LC2 / LC3 / LC4 | +0.001 / +0.028 / +0.088 / -0.003 | -0.96 / **+7.49** / -3.50 / -4.56 | -0.50 / **+7.49** / -4.05 / -4.57 |

Shell-vs-CCX check values: MAC >= 0.9994 per family; whole-field max relative difference <= 7.1e-3; CCX force balance
<= 6.2e-4; CCX LC1 reaction/g 81 976 kg vs shell mass 82 085.6 kg (-0.134 %, the IEA-15 -0.20 % pattern, unresolved).

N/A list, with reasons (S2: an empty cell carries its reason):

| quantity | model | reason |
|---|---|---|
| LC2-LC4, S-1 EA, GJ, S-7 | ED | no static solve and no external load input without aero (ElastoDyn_Registry.txt:783-788, only TipMass); no axial DOF; no elastic torsion DOF (as on IEA-15, L4) |
| parked 2E | ED | one edgewise mode DOF only |
| rated modes | BD (deck, both SONATA) | BD rotating modal fails on IEA-15 (BD_CheckRotMat DBDSQR, `validation-l3-b3-audit.md:605`); not attempted on IEA-22 |
| rated modes | ED | the T8c run was parked only |
| S-7, S-1 | CCX, BD SON-a/-w | not run on IEA-22 (T8b: modes and S-2; T8a: modes, mass, S-2); the S-7 row compares with the deck's K66 integral, not with a BD twist run |
| S-1 EI_flap/EI_edge | ED | the ED blade data against the deck EI was not computed on IEA-22 |
| mass | "other official source" | IEA-22 tabular source is not in the repository |
| L5 one-way rows | all | not run on IEA-22 |

S-7 band: the 0.2-0.85 band is inherited from IEA-15; its reason (FE torsion GJ artefact outboard of eta 0.85) and the
tip cut of the deck are not checked on this blade (`report_ccx.log` TODO list). The legacy 0.3-0.9 band reads +12.89 %
(printed only).

Readings:

1. **Solver.** Shell and CalculiX agree within 0.076 % on parked modes, 0.344 % on rated 1F/1E/2F and 0.088 % on S-2
   (field 7.1e-3); rated 2E differs by -1.317 %, the only pair above 1 % (IEA-15 rated 2E: -0.35 %). Not diagnosed:
   both models are linear about the centrifugal preload (shell K + K_G + K_SP, CCX CENTRIF + PERTURBATION). The shell
   rated 2E changes 0.139 % N15->N20 and 0.028 % N20->N30, so mesh convergence of the shell does not explain it;
   CalculiX has N20 only. Interpretation: a spin-softening / geometric-stiffness treatment difference for edge modes at
   this radius is a candidate, unmeasured.
2. **ED is mode-shape limited.** The ED 2F of 3.353 Hz against the shell's 1.049 Hz is an artefact of the official
   BldFl2Sh polynomial: a Ritz solve on the file's own polynomials gives 3.4244 Hz and a tip of -4.1142 m at 9.81 m/s^2
   (`eb_check.json`); the same check on IEA-15 reproduces T1 (1.608 Hz). ED is 11.4 % more flexible than its own
   Euler-Bernoulli beam on IEA-22 (IEA-15: 4.75 % stiffer), and ED vs the BD deck flips sign between blades
   (LC1 +8.66 % on IEA-22, -12.58 % on IEA-15). Interpretation: on both blades the ED row is not a structural reference.
3. **SONATA station 0.034483.** SONATA fails at that deck station (and 0.032; `UnboundLocalError OriPnt` in
   `set_BSplineLst_to_Origin2`, not diagnosed); the 6x6 there is interpolated linearly between 0.030 and 0.036 (L117
   rule, `bd_prep/provenance.json`); the other 29 deck stations are direct. Six-station comparison with the deck
   (`sonata/sixbysix_vs_deck.txt`): EA 0.94-0.97, K44 0.92-0.93, K55 0.91-0.97, GJ 0.97-1.02, mass/length 0.97-0.985
   (outliers at eta 0.897: K44 0.82, K55 0.86, GJ 0.89); `noadh` within ~1 % of the own-adhesive variant. Interpretation:
   the interpolation touches one of 30 stations and is not expected to move the modal or S-2 numbers by the spread seen
   (unmeasured).
4. **LC2: tip-region term of the shell, on both blades.** Shell LC2 tip 113.604 m vs the EB beam built with the shell's
   own EI(z) 104.599 m (+8.61 %); IEA-15 85.086 m vs 77.245 m (+10.2 %, `l3-cross-model-multiblade.md` L17, IEA-15 value
   from the same decomposition). The excess accumulates in the outer 15 % of the span (0.85-1 L holds 101.5 % of the
   shear and 56.9 % of the bending on the S-1 stations; `lc2_profile/result.json`). BeamDyn applies a point load on a
   beam node and does not have this term. CalculiX reproduces it (113.572 vs 113.604 m), so it is shell kinematics, not
   a solver artefact. The +17.24 % LC2 gap to the deck is the product of three factors: shell-EI beam vs deck-EI beam +9.01 %, shell FE
   over its own EB beam +8.6 %, deck-EI beam vs the BD driver -0.97 % (`s2_attribution/result.json`).
   The same term exists on IEA-15 (+10.2 %), where LC2 vs SONATA reads +0.16 %; why LC2 vs SONATA differs between blades
   is not measured (shell EI vs SONATA EI station by station).
5. **Torsion and GJ.** The S-7 ratio and the S-1 GJ band mean depend on the reference frame: GJ -5.41 % (principal) vs
   -1.23 % (load-case); S-7 +18.51 %. Not attributed.

### IEA-22 vs criterion (feature document L9, criteria C1-C4 as written)

C3 is read as the parent reading in L9 (a quantity passes when the shell is within 5 % of at least one SONATA variant).
No band is widened; a failure is a finding. This subsection is not the cross-blade verdict (T11).

| criterion | result on IEA-22 | numbers |
|---|---|---|
| C1 solver (shell vs CCX, same mesh, <= 1 %, parked, rated, each S-2) | **fails** | rated 2E -1.317 %; all other pairs <= 0.344 % (parked <= 0.076 %, S-2 <= 0.088 %). IEA-15 max 0.57 % |
| C2 mesh (< 1 % N20->N30, modal N15->N20) | passes for the shell on every quantity (CCX on N20 only) | max modal N15->N20 +0.293 % (parked 1E), static N20->N30 <= 0.353 % (S-1 EI_edge, principal), S-7 -0.319 %, S-2 <= 0.284 % |
| C3 shell vs BD+SONATA within 5 % (mass, parked 1F/1E/2F/2E, LC2, LC3) | **fails on LC2**; the rest passes | mass +1.11 / +1.36; 1F +0.01 / -0.21; 1E -1.95 / -1.98; 2F +0.29 / 0.00; 2E -1.42 / -1.46; LC3 -3.50 / -4.05; **LC2 +7.49 / +7.49** (SON-a / SON-w, both above 5 %) |
| C3 sign-reported cases (LC1, LC4) | shell deflects less than SONATA (stiffer) | LC1 -0.96 / -0.50; LC4 -4.56 / -4.57 (IEA-15: -5.93 / -5.62 and -9.11 / -9.31) |
| C4 shell inside [min, max] of {deck, SON-a, SON-w, ED} | out: parked 1E, parked 2E, LC2 | 1E 0.506016 Hz is 1.95 % below the lowest model (SON-a 0.516102); 2E 1.454866 Hz is 1.42 % below the lowest (SON-a 1.475875); LC2 113.604 m is 7.49 % above the largest (SON-w 105.692). Inside: mass, 1F (0.006 % above the lowest, SON-a), 2F (0.289 % above the lowest, SON-a), LC1, LC3, LC4. IEA-15 out set: 2E, LC4 |

Reading of C4 (interpretation): "extrapolable" requires the same set out, with the same sign, on every blade. On IEA-22
the set is {1E (below), 2E (below), LC2 (above)}; IEA-15 was {2E (below), LC4 (below the deflection range)}. Only 2E
is common and has the same sign. ED enters the ranges on mass, 1F, 2F and LC1 only; with the ED 2F artefact removed
the out set does not change (2F is inside either way). The IEA-3.4 numbers (T10) and the cross-blade verdict (T11) are not part of this section.

Findings carried from L15, L17, L18 (not criterion changes):

- ED 2F is a polynomial artefact (reading 2); ED does not enter C1-C3.
- SONATA interpolated at deck station 0.034483 (reading 3); effect on the numbers unmeasured.
- The LC2 tip-region term is on both blades (IEA-22 +8.61 %, IEA-15 +10.2 %); it is part of every shell-vs-beam LC2/LC3
  number, so the C3 LC2 failure compares a shell under a tip-ring load with a beam under a nodal load (L17). The part
  of the IEA-22 gap not given by this term, i.e. shell EI vs SONATA EI, is not measured.
- LC2 is confirmed by CalculiX (shell vs CCX +0.028 %): the +7.49 % against SONATA is not a solver problem.
- The shell is stiffer than SONATA under LC1 and LC4 on both blades measured so far (L9: a systematic feature to be
  attributed if it holds on IEA-3.4; not attributed).

Log-vs-file check: no Log number disagrees with its result file. Two evidence files are stale on one cell: the T8c
`ed/RESULT.md` and `compare.md` print `n/a (T8a)` for the BD-deck columns of parked modes and mass (the deck run came
afterwards), and `N20/mass/table.md` prints the SONATA mass as empty; the values here are read from `report_bd/results.json`.

L5 one-way rows are not available for IEA-22.

## IEA-3.4-130-RWT

Pending (T9, T10).
