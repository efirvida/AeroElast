# Cross-model spread of the blade structural models

Every reference in L3 is a numerical model: the IEA reference turbines were never built, so no measurement exists. This
document puts our shell next to every other official or independent model of the same blade and separates the two kinds
of difference:

- **same input, different solver** (code verification): our shell vs CalculiX on the same mesh, layup and load;
- **different input or formulation** (model difference): the windIO yaml layup vs the BeamDyn deck vs the ElastoDyn
  tables, beam vs shell, full 6x6 vs assumed modes.

Agreement with CalculiX says the solver solves the problem it is given; it says nothing about the mesh, the materials or
the layup being the right description of the blade. That question is answered only by the spread between models.

Feature document: `odd/tasks/l3-cross-model-multiblade.md` (specs S1-S17, tasks T1-T21). Evidence: `logs/l3xm/t{1,2,3}/`
(not tracked; scripts `tools/l3xm_t*.py`).

**CalculiX reference law (from L36, S14).** Every CCX number in the three sections below is measured with the shell's
through-thickness law: `write_ccx_mesh(through_thickness="plane_stress")` (E3 x 1e-3 in the four E3-writing branches, nu13 / nu23
unchanged; writer commit b573879d, T18a; the writer default stays `"3d"`). Why: CalculiX expands S8R shells to 3D elements, so E3,
nu13 and nu23 enter its in-plane stiffness; on IEA-3.4 (nu = 0.49 materials) that made C1 fail by a model-definition difference,
not a solver error (IEA-3.4 reading 8 (b, continued), T16b, L33). The previous 3D-law CCX values are kept in each CCX table as
"3D law (before L36)". Shell, BeamDyn, SONATA and ElastoDyn numbers are unchanged. The one CCX number not rerun is the IEA-15
S-7 torsion cell (3D law, marked).

Max |shell vs CCX| in %, 3D law (before L36) -> plane stress (L36); sources: the three `report_ccx.log` of
`logs/l3xm/<blade>/N20/ccx_ps/job_logs/` and the 3D-law `report_ccx.log` / `table.md` cited in each section; this is a table of
numbers, not the cross-blade verdict (T11):

| family | IEA-15 | IEA-22 | IEA-3.4 |
|---|---|---|---|
| parked 1F/1E/2F/2E | 0.077 (2E) -> 0.142 (2E) | 0.076 (1E) -> 0.051 (2E) | 1.856 (1E) -> 0.631 (2E) |
| rated 1F/1E/2F/2E | 0.347 (2E) -> 0.270 (2E) | 1.317 (2E) -> 1.220 (2E) | 1.889 (1E) -> 0.502 (2E) |
| S-2 LC1-LC4 | 0.568 (LC2) -> 0.761 (LC2) | 0.088 (LC3) -> 0.337 (LC2) | 1.769 (LC1) -> 0.866 (LC2) |
| C1 (<= 1 %) | pass -> pass | fails (rated 2E) -> fails (rated 2E) | fails (5 of 8 modes, 3 of 4 S-2) -> passes (12 of 12) |

## IEA-15-240-RWT (official windIO v2 yaml, BeamDyn v1.1 deck)

Models:

| column | model | input | mesh / discretisation |
|---|---|---|---|
| shell | aeroelast MITC4/MITC3 shell | windIO v2 yaml layup | gmsh chord-scaled N20 AR 1, 38 485 nodes (converged N15-N30, `odd/tasks/gmsh-chord-scaled-mesh.md`) |
| CCX | CalculiX S8R/S6 composite shell, through-thickness law `plane_stress` (L36; before: 3D law) | same yaml, same nodes | same N20 corners, quadratic midsides |
| BD deck | OpenFAST v5 BeamDyn, official 6x6 deck | `IEA-15-240-RWT_BeamDyn_blade.dat` | p20 modal, p60 static |
| BD SON-a | BeamDyn, SONATA+ANBA4 6x6 of the yaml, SONATA's own TE adhesive | same yaml | same harness as BD deck |
| BD SON-w | BeamDyn, SONATA 6x6 of the yaml as written (`noadh`) | same yaml | same harness |
| ED | OpenFAST v5 ElastoDyn, 2 flap + 1 edge assumed modes | official ED blade file | modal (MBC3) / time-marched to steady state |

CCX evidence (L36 rerun, law `plane_stress`, writer commit b573879d, harness aecfe01d): static 11766072, parked 11766100, rated
11766102, report 11766130; `logs/l3xm/iea15/N20/ccx_ps/iea15/N20/{s2_ccx,modal_ccx_parked,modal_ccx_rated,rootcheck}/result.json` and
`ccx_ps/job_logs/report_ccx.log`, which prints "CCX through-thickness law of the deck writer: `plane_stress`". Mesh: 38 485 corner
nodes, 39 485 S8R + 163 S6, as for the shell; the rerun's mesh string carries the current cache key `45fcb27e0f0b27e5` against the
shell's stored `b2eef6e47cbe93c9` (same mesher, counts, sizing and env; the T17 baseline rerun on the current mesh reproduced the
stored 3D-law CCX fields to 0.0 m, L35). 3D law (before L36): job 11764927, `logs/l3xm/iea15/N20/{s2_ccx,modal_ccx_parked,modal_ccx_rated}/result.json`,
`logs/l3xm/iea15/N20/report_ccx/table.md`.

Signed % vs the BD deck (absolute values in the evidence files; CCX columns recomputed from the `result.json` against the deck values
of `report_ccx.log`):

| quantity | shell | CCX (plane stress, L36) | CCX 3D law (before L36) | BD SON-a | BD SON-w | ED | other |
|---|---|---|---|---|---|---|---|
| mass | +0.16 | - | - | -1.75 | -2.05 | +2.25 | IEA xlsx +1.38 |
| parked 1F | +2.19 | +2.19 | +2.22 | -0.88 | -0.84 | +7.12 | |
| parked 1E | -1.29 | -1.37 | -1.32 | -1.96 | -2.12 | +6.77 | |
| parked 2F | -0.02 | -0.07 | -0.04 | +0.65 | +0.12 | +8.84 | |
| parked 2E | -3.34 | -3.47 | -3.41 | -2.28 | -2.84 | n/a (no 2nd edge DOF) | |
| rated 7.56 rpm 1F | +1.72 | +1.71 | +1.73 | n/a (BD rotating fails) | n/a | +6.5 | |
| rated 1E | -1.38 | -1.35 | -1.31 | n/a | n/a | +6.7 | BD rated 1E printed-only |
| rated 2F | -0.13 | -0.21 | -0.17 | n/a | n/a | +8.6 | |
| S-2 LC1 gravity tip | -4.75 | -4.75 | -4.79 | +1.25 | +0.92 | **-12.58** | |
| S-2 LC2 tip flap force | +3.42 | +4.21 | +4.01 | +3.25 | +3.55 | n/a (no static solve / load input) | |
| S-2 LC3 tip edge force | **+11.93** | **+12.47** | **+12.28** | **+17.60** | **+19.39** | n/a | |
| S-2 LC4 distributed flap | -5.23 | -5.21 | -5.24 | +4.27 | +4.49 | n/a | |
| S-1 EI_flap (0.2-0.85 mean) | +5.3 | - | - | - | - | +8.7 | yaml layup alone +4.2 |
| S-1 EI_edge | -4.7 | - | - | - | - | +2.2 | yaml layup alone -2.8 |
| S-1 EA | +6.5 | - | - | - | - | n/a (no axial DOF) | yaml layup alone +6.1 |
| S-1 GJ (mean abs) | 8.16 | - | - | - | - | n/a (no torsion DOF) | |
| S-7 tip-torque twist, band 0.2-0.85 vs the BD deck run | +24.7 | not rerun (L36) | +22.7 | +5.2 | +27.5 | n/a (no torsion DOF) | the S-7 test reads +17.6 (shell) / +17.4 (CCX, 3D law, not rerun) against its own K66 integral, which the BD deck run undershoots by 4.3 % (T80, L133) |

CCX absolute values, plane stress (3D law before L36 in brackets; shell N20 for reference). Parked 0.518196 / 0.683906 / 1.479889 /
2.062334 Hz (0.518319 / 0.684208 / 1.480343 / 2.063671; shell 0.518182 / 0.684404 / 1.480665 / 2.065270). Rated 7.56 rpm 0.541100 /
0.689971 / 1.504824 / 2.081478 Hz (0.541225 / 0.690274 / 1.505520 / 2.083084; shell K + K_G + K_SP 0.541152 / 0.689775 / 1.506059 /
2.075853, without K_SP 0.541809 / 0.700689 / 1.506139 / 2.079511). S-2 tips LC1-LC4 -2.1255 / +85.7393 / +38.7673 / +8.5907 m (-2.1247 /
+85.5721 / +38.7024 / +8.5874; shell -2.1254 / +85.0864 / +38.5814 / +8.5888 m).

Shell vs the same-input models (solver check and beam-vs-shell on one input):

| quantity | shell vs CCX (plane stress, L36) | shell vs CCX, 3D law (before L36) | shell vs BD SON-a | shell vs BD SON-w |
|---|---|---|---|---|
| mass | - | - | +1.94 | +2.26 |
| parked 1F / 1E / 2F / 2E | -0.003 / +0.073 / +0.052 / +0.142 | -0.026 / +0.029 / +0.022 / +0.077 | +3.09 / +0.68 / -0.66 / -1.08 | +3.06 / +0.85 / -0.14 / -0.51 |
| rated 1F / 1E / 2F / 2E | +0.010 / -0.028 / +0.082 / -0.270 | -0.014 / -0.072 / +0.036 / -0.347 | n/a | n/a |
| S-2 LC1 / LC2 / LC3 / LC4 | -0.003 / -0.761 / -0.479 / -0.022 | +0.034 / -0.568 / -0.313 / +0.016 | -5.93 / +0.16 / -4.82 / -9.11 | -5.62 / -0.13 / -6.25 / -9.31 |

Shell-vs-CCX check values (`ccx_ps/job_logs/report_ccx.log`; 3D law in brackets, `report_ccx/table.md`): MAC on corner-node translations,
same family, parked 1.0000 on all four and rated 1.0000 / 1.0000 / 0.9998 / 0.9998 (3D: 2F and 2E 0.9999), best-MAC shell mode = same-family
shell mode in 12 of 12 pairs; whole-field max relative difference 5.2e-4 / 2.69e-2 / 2.04e-2 / 2.2e-3 (LC1-LC4; 3D 6.6e-4 / 2.29e-2 /
1.67e-2 / 2.1e-3); CCX force balance -1.2e-16 (LC2), -1.2e-16 (LC3), 1.1e-3 (LC4: the 654.3 N applied on the 64 clamped root nodes,
never reaching the structure; 3D 2.0e-7 on LC3, the rest equal); CCX LC1 reaction/g 66 972.2 kg vs shell mass 67 103.9 kg (-0.196 %, equal
under both laws).

Readings:

1. **Solver.** Shell and CalculiX (plane-stress law, L36) on the same problem agree within 0.142 % on parked modes (2E),
   0.270 % on rated modes (2E) and 0.761 % on S-2 (LC2); whole-field max deviation 2.7 % (LC2). Under the 3D law the same maxima
   were 0.077 / 0.347 / 0.568 % and 2.3 %: the law does not tighten IEA-15 (5 of the 12 pairs get smaller, 7 larger; rated 1F, LC1 and
   LC4 change sign) and every pair is inside C1's 1 % under both. LC1 / LC2 -0.003 / -0.761 % equal the E3-soft probe of T17
   (L35). CalculiX includes spin softening in its perturbation step and matches the shell with K_SP (1E -0.028 %; 3D -0.072 %),
   not without it (+1.553 %; 3D +1.509 %). This closes the solver, not the model.
   Caveat (S4): the CalculiX numbers exist on N20 only; S8R and MITC4 discretise differently, so the agreement is
   shown on one mesh, not as a convergence trend.
2. **The official representations disagree among themselves.** Mass spans 65.6-68.5 t (SONATA -2.1 % to ED +2.3 %);
   ElastoDyn sits 6.5-8.8 % above BeamDyn in every frequency and 12.6 % below it in gravity tip deflection (its own
   tables as an Euler-Bernoulli beam give -8.2 %, the 3-mode basis another -4.75 %, `logs/l3xm/t1/report.md`).
3. **Edgewise tip load: the deck is the outlier.** Every yaml-derived model (shell, CCX, both SONATA variants) is 12-19 %
   softer than the BD deck under a tip edge force; the shell is the stiffest of them.
4. **Flap: the shell is stiffer than SONATA where the load weights the root.** Under a tip flap force the shell matches
   SONATA within 0.2 %, but under the distributed load (-9.1 %) and gravity (-5.9 %, with 1.9 % more mass) it deflects
   less: root-weighted flap stiffness of the shell exceeds SONATA's. Not attributed to a cause; measured later (T13, L21): shell / SON-a flap EI band means 1.144 (0.2-0.5 L) and 1.068 (0.5-0.85 L).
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
| CCX (plane stress, L36) | S8R/S6 composite, through-thickness law `plane_stress`, same N20 corners, linear CENTRIF + PERTURBATION for rated | static 11766008, parked 11766053, rated 11766054, report 11766057 (writer b573879d, harness aecfe01d); `logs/l3xm/iea22/N20/ccx_ps/iea22/N20/{s2_ccx,modal_ccx_parked,modal_ccx_rated,rootcheck}/result.json`, `ccx_ps/job_logs/report_ccx.log` (prints "CCX through-thickness law of the deck writer: `plane_stress`"); 50 075 corner nodes, 51 603 S8R + 146 S6; mesh-string cache key `968177c1813ac8c5` (current) against the shell's stored `eceb7ebfac77d90c`, same counts, sizing and env (`logs/l3xm/iea22/t17/SUMMARY.md`; L35: the baseline rerun reproduced the stored fields to 0.0 m) |
| CCX, 3D law (before L36) | S8R/S6 composite, same N20 corners, linear CENTRIF + PERTURBATION for rated | 11765198 (rev 362c4349); `logs/l3xm/iea22/N20/ccx/job_logs/report_ccx.log` |
| BD deck | OpenFAST v5 BeamDyn, `IEA-22-280-RWT_BeamDyn_Blade.dat`, p20 modal, p60 static | 11765213 (modes, mass), 11765004 (static) |
| BD SON-a / SON-w | BeamDyn with the SONATA 6x6 of the yaml, own adhesive / `noadh`; 30 deck stations, station 0.034483 interpolated (below) | 11765216 / 11765218; `logs/l3xm/iea22/bd/iea22/N20/report_bd/results.json` |
| ED | OpenFAST v5 ElastoDyn, 2 flap + 1 edge assumed modes, parked, gravity only (ShftTilt +-90, PreCone 0, CompAero 0) | 11765208; `logs/l3xm/iea22/ed/RESULT.md` |

Signed % vs the BD deck (absolute values in the evidence files; ED values computed from `ed/.../compare.json` and the
deck run; CCX columns recomputed from the `result.json` against the deck values below, because the `report_ccx.log` modal tables print
`n/a` for the deck columns of this blade):

| quantity | shell | CCX (plane stress, L36) | CCX 3D law (before L36) | BD SON-a | BD SON-w | ED | other |
|---|---|---|---|---|---|---|---|
| mass | -0.88 | - | - | -1.97 | -2.21 | -0.47 | tabular source not in the repository |
| parked 1F | -1.98 | -2.01 | -1.98 | -1.99 | -1.78 | +2.91 | |
| parked 1E | -2.54 | -2.57 | -2.47 | -0.60 | -0.57 | +4.65 | |
| parked 2F | -1.62 | -1.66 | -1.62 | -1.90 | -1.62 | **+214.44** (artefact, reading 2) | |
| parked 2E | -2.59 | -2.64 | -2.53 | -1.18 | -1.14 | n/a (no 2nd edge DOF) | |
| rated 7.06 rpm 1F / 1E / 2F / 2E | 0.407451 / 0.512302 / 1.083065 / 1.466408 Hz | 0.407281 / 0.513548 / 1.083436 / 1.484514 Hz | 0.407436 / 0.514070 / 1.083985 / 1.485984 Hz | n/a (BD rotating modal fails on IEA-15, not attempted here) | n/a | n/a (ED rated not run) | no deck reference: absolute values |
| S-2 LC1 gravity tip | +3.45 | +3.52 | +3.45 | +4.45 | +3.97 | +8.66 | |
| S-2 LC2 tip flap force | **+17.24** | **+17.63** | **+17.21** | +9.07 | +9.07 | n/a (no static solve / load input) | |
| S-2 LC3 tip edge force | +4.52 | +4.68 | +4.43 | +8.31 | +8.93 | n/a | |
| S-2 LC4 distributed flap | +2.42 | +2.50 | +2.43 | +7.32 | +7.32 | n/a | |
| S-1 EI_flap (0.2-0.85 mean), principal / load-case reference | -1.32 / -1.53 | - | - | - | - | not measured on IEA-22 | |
| S-1 EI_edge | -3.56 / -3.12 | - | - | - | - | not measured | |
| S-1 EA | -0.40 / -0.40 | - | - | - | - | n/a (no axial DOF) | |
| S-1 GJ (signed mean; mean abs 8.02 / 5.18) | -5.41 / -1.23 | - | - | - | - | n/a (no torsion DOF) | |
| S-1 mass/length | +0.43 / +0.43 | - | - | - | - | - | |
| S-7 ratio vs the deck K66 integral, band 0.2-0.85 | +18.51 | not run | not run | not run | not run | n/a (no torsion DOF) | the test tolerance is 5 %: `within_tolerance` False |

Deck absolute values (parked, Hz): 1F 0.386700, 1E 0.519225, 2F 1.066371, 2E 1.493473; mass 82 816.3 kg (138.2035 m
axis); S-2 at the scaled loads: LC1 -2.628 m, LC2 +96.900 m, LC3 +40.597 m, LC4 +10.674 m. Shell N20: parked 0.379036 /
0.506016 / 1.049128 / 1.454866 Hz; mass 82 085.6 kg; LC1-LC4 -2.7188 / +113.604 / +42.433 / +10.933 m. CCX, plane stress (L36): parked
0.378914 / 0.505870 / 1.048622 / 1.454119 Hz, rated 0.407281 / 0.513548 / 1.083436 / 1.484514 Hz, LC1-LC4 -2.7207 / +113.987 / +42.499 /
+10.941 m; 3D law (before L36): parked 0.379054 / 0.506401 / 1.049136 / 1.455678 Hz, rated 0.407436 / 0.514070 / 1.083985 / 1.485984 Hz,
LC1-LC4 -2.7188 / +113.572 / +42.396 / +10.933 m. CCX preload step (plane stress, omega^2 0.546772 rad^2/s^2): tip uz 0.12816 m, ux 0.0523271 m.

Shell vs the same-input models (solver check and beam-vs-shell on one input):

| quantity | shell vs CCX (plane stress, L36) | shell vs CCX, 3D law (before L36) | shell vs BD SON-a | shell vs BD SON-w |
|---|---|---|---|---|
| mass | - | - | +1.11 | +1.36 |
| parked 1F / 1E / 2F / 2E | +0.032 / +0.029 / +0.048 / +0.051 | -0.005 / -0.076 / -0.001 / -0.056 | +0.01 / -1.95 / +0.29 / -1.42 | -0.21 / -1.98 / 0.00 / -1.46 |
| rated 1F / 1E / 2F / 2E | +0.042 / -0.242 / -0.034 / **-1.220** | +0.004 / -0.344 / -0.085 / **-1.317** | n/a | n/a |
| S-2 LC1 / LC2 / LC3 / LC4 | -0.068 / -0.337 / -0.156 / -0.078 | +0.001 / +0.028 / +0.088 / -0.003 | -0.96 / **+7.49** / -3.50 / -4.56 | -0.50 / **+7.49** / -4.05 / -4.57 |

Shell-vs-CCX check values (plane stress, `ccx_ps/job_logs/report_ccx.log`; 3D law in brackets, `N20/ccx/job_logs/report_ccx.log`): MAC >= 0.9994
per family (parked 1.0000 on all four, rated 0.9998 / 1.0000 / 0.9994 / 0.9999; the same bound in 3D); whole-field max relative difference
<= 5.9e-3 (LC2; 3D <= 7.1e-3, LC3); CCX force balance <= 6.2e-4 (LC4: the 387.0 N applied on the 65 clamped root nodes; equal in 3D); CCX LC1
reaction/g 81 976.0 kg vs shell mass 82 085.6 kg (-0.134 %, the IEA-15 -0.20 % pattern, unresolved; equal under both laws).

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

1. **Solver.** Shell and CalculiX (plane-stress law, L36) agree within 0.051 % on parked modes, 0.242 % on rated 1F/1E/2F and
   0.337 % on S-2 (LC2; field 5.9e-3); rated 2E differs by -1.220 %, the only pair above 1 % (3D law before L36: -1.317 %, the others
   <= 0.344 %; IEA-15 rated 2E: -0.270 %, 3D -0.347 %). Both models are linear about the centrifugal preload (shell K + K_G + K_SP, CCX
   CENTRIF + PERTURBATION). The shell rated 2E changes 0.139 % N15->N20 and 0.028 % N20->N30, so mesh convergence of the shell does not
   explain it; CalculiX has N20 only. T14 (feature document L21): removing K_SP closes ~23 % of the 3D-law gap, the remainder is a
   centrifugal-stiffening (K_G-type) difference specific to the edge modes under rotation (CCX 2.2x the shell K_G on 2E), and its untested
   interpretation was that CalculiX's 3D expansion may carry through-thickness / rotary-inertia centrifugal terms. **Plane stress does not
   change it materially:** the pair moves by 0.097 points (CCX 1.485984 -> 1.484514 Hz, shell 1.466408 Hz unchanged), 7 % of the gap, and
   stays above 1 %; the parked 2E pair is +0.051 %, so the gap appears only under rotation (pair change parked -> rated 1.27 points). The
   through-thickness constitutive part of that interpretation is therefore not the cause; the rotary-inertia / K_G-isolating variant was
   not run.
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
   beam node and does not have this term. CalculiX reproduces it (113.987 m with plane stress, 113.572 m with the 3D law, vs
   113.604 m), so it is shell kinematics, not a solver artefact. The +17.24 % LC2 gap to the deck is the product of three factors: shell-EI beam vs deck-EI beam +9.01 %, shell FE
   over its own EB beam +8.6 %, deck-EI beam vs the BD driver -0.97 % (`s2_attribution/result.json`).
   The same term exists on IEA-15 (+10.2 %), where LC2 vs SONATA reads +0.16 %; why LC2 vs SONATA differs between blades
   was not measured when this reading was written; T13 (L21) measured it (IEA-22 chain +8.61 / +0.73 / -1.75 = +7.49 %, IEA-3.4 reading 4).
5. **Torsion and GJ.** The S-7 ratio and the S-1 GJ band mean depend on the reference frame: GJ -5.41 % (principal) vs
   -1.23 % (load-case); S-7 +18.51 %. Not attributed.

### IEA-22 vs criterion (feature document L9, criteria C1-C4 as written)

C3 is read as the parent reading in L9 (a quantity passes when the shell is within 5 % of at least one SONATA variant).
No band is widened; a failure is a finding. This subsection is not the cross-blade verdict (T11).

| criterion | result on IEA-22 | numbers |
|---|---|---|
| C1 solver (shell vs CCX, same mesh, <= 1 %, parked, rated, each S-2) | **fails** | rated 2E -1.220 %; all other pairs <= 0.337 % (parked <= 0.051 %, rated 1F/1E/2F <= 0.242 %, S-2 <= 0.337 %); plane-stress CCX (L36). IEA-15 max 0.761 %. 3D law (before L36): rated 2E -1.317 %; all other pairs <= 0.344 % (parked <= 0.076 %, S-2 <= 0.088 %); IEA-15 max 0.57 % |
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
  of the IEA-22 gap not given by this term, i.e. shell EI vs SONATA EI, was not measured at that time; T13 (L21) did (+0.73 % EI side, -1.75 % BeamDyn over its own EB beam).
- LC2 is confirmed by CalculiX (shell vs CCX -0.337 % with plane stress, +0.028 % with the 3D law): the +7.49 % against SONATA is not a solver problem.
- The shell is stiffer than SONATA under LC1 and LC4 on both blades measured so far (L9: a systematic feature to be
  attributed if it holds on IEA-3.4; not attributed).

Log-vs-file check: no Log number disagrees with its result file. Two evidence files are stale on one cell: the T8c
`ed/RESULT.md` and `compare.md` print `n/a (T8a)` for the BD-deck columns of parked modes and mass (the deck run came
afterwards), and `N20/mass/table.md` prints the SONATA mass as empty; the values here are read from `report_bd/results.json`.

L36 rerun against the feature document: the plane-stress S-2 LC1 / LC2 shell-vs-CCX values -0.068 / -0.337 % equal L35's E3-soft numbers (T17); the `report_ccx.log` modal tables print `n/a` in the BD-deck columns (stale TODO), the deck percentages above are computed here; the rerun's mesh-string cache key differs from the shell's (same counts, see the models table).

L5 one-way rows are not available for IEA-22.

## IEA-3.4-130-RWT (windIO v2.1.1 yaml with the TE reinforcement width read in metres, BeamDyn deck)

Input: the official `tests/IEA34/reference/upstream/IEA-3.4-130-RWT.yaml` (windIO 2.1.1, IEAWindSystems/IEA-3.4-130-RWT commit
fa44294b, sha256 2a25f800) is **not** the input of any number below. Its `TE_reinforcement_PS/SS` carry `width 0.4` plus placeholder
`nd_arc` arrays that span the whole perimeter; the shell mesher read the arrays and ignored `width` (shell mass +43.3 % over the deck as
read, +25.8 % with 0.4 taken as a normalised arc; `logs/l3xm/iea34/t10a/table.md`). The input of every shell, CCX and SONATA number is
`tests/IEA34/reference/derived/IEA-3.4-130-RWT_tewidth_m.yaml` (sha256 533658ea; user decision S11: `width` honoured as 0.4 m of arc
about the TE; two hunks, official lines 539 and 551-552; provenance and the windIO 2.1.1 schema reference in
`tests/IEA34/reference/derived/provenance.json`). The mesher now stops with `WindIOWidthError` on the official file (S12). OpenFAST decks:
`tests/IEA34/reference/openfast/` (upstream fa44294b; the BeamDyn files in `v5/` carry only the OpenFAST v5 format fixes,
`v5/conversion.json`). Blade length 63.0 m (shell, windIO), BeamDyn deck reference axis 63.0947 m, hub radius 2.0 m, rated 11.6339 rpm
(yaml; 11.6339 rpm x TipRad 64.9085 m = 79.08 m/s, below the yaml limit 80 m/s: a bound, not an equality). Same columns and conventions as
the IEA-15 section; signed % are against the BD deck unless stated.

**Mesh configuration (stated once, AGENTS.md rule 9).** Every shell and CalculiX number below is on one mesh: gmsh chord-scaled N20, AR 1,
`min_band` 2/1.0, skin on the mid-surface (`V2_BLADE_CHORD_DIVISIONS=20`), 29 426 corner nodes, 30 087 quads + 122 triangles (S8R / S6 in
CCX), quality gate passed (max AR 5.13, min corner angle 15.3 deg, max quad angle 146.2 deg; `N20/mesh_quality/result.json`). Convergence
evidence is the C2 study of T10b (`logs/l3xm/iea34/convergence/result.json`, `table.md`; N15 / N20 / N30 = 16 765 / 29 426 / 66 173 nodes):
**converged for** mass (+0.054 / +0.076 %), parked and rated 1F/1E/2F/2E (N15->N20 <= 0.180 %), S-2 LC1-LC4 (N20->N30 <= 0.234 %) and the S-1
EI_flap / EI_edge / EA / mass-per-length band means (N20->N30 <= 0.567 %). **Not converged**: the S-1 GJ band mean (principal / load-case
shell-over-deck minus 1: N15 +1.5 / +7.1 %, N20 -14.8 / -10.9 %, N30 -13.0 / -8.7 %; N15->N20 -16.1 / -16.8 %, N20->N30 +2.21 / +2.43 %) and the
S-7 ratio (1.688 / 1.712 / 1.778; N15->N20 +1.46 %, N20->N30 +3.82 %). Torsion therefore appears below only as "not converged (L25), not
compared": no torsion percentage enters any table or criterion of this section (AGENTS.md rule 9). CalculiX exists on N20 only. The N20 mesh
identity string carries two cache keys: `bd2cac2d` (mass, S-1, S-7, mesh quality: 11765412) and `065dda06` (S-2 11765425, parked modal, S-2 attribution, CCX,
T13, T12); node, element and section counts are equal, T10b's S-2 job at N15 carries a third key (`0a951bc2`), and L25 records the cached N15 and N20 arrays as
identical (not re-verified here).

**Load scaling (S5).** S-2 loads are the IEA-15 loads times `s2_factors` (`N20/s2_shell/result.json`, `tools/l3xm_blade.py`): LC1 1.176699
(g = 11.54342 m/s^2), LC2 0.223052 (223.052 kN), LC3 0.303730 (303.730 kN), LC4 0.611569 (3.05784 kN/m); each makes the BD-deck tip
deflection the same fraction of the blade length as on IEA-15 (deck driver p60, scale 1e-4; scale 2e-4 within 3.9e-4, LC2 the worst).
**Like with like (checked):** `bd/iea34/N20/report_bd/table.md` and the `table` rows of its `results.json` are at the **unit load** (the IEA-15
nominal loads: LC2 +198.613 m = 3.15 L); the key `s2_tip_at_scaled_load_m` holds the tips at the scaled loads. The shell and CCX S-2 are at
the scaled loads, so every S-2 number below is scaled with scaled, from `s2_tip_at_scaled_load_m`. The signed % of BD SON-a / SON-w against the
deck are the same at either load (one factor per case for the three variants; `tools/tests/test_l3xm_t13_ei_sonata.py` checks tip(scaled) =
tip(unit) x `s2_factors` to 5e-4 for all three variants and four cases).

Models (differences from the IEA-15 table only):

| column | model | evidence (job; revision) |
|---|---|---|
| shell | MITC4/MITC3, N20 above | mass, S-1, S-7, mesh quality 11765412; rated modal 11765414; S-2 11765425 (all rev 78769e8a); parked modal 11765474 (rev 03ed4f65, rerun); S-2 attribution 11765477 (rev 8aba3125); N15 / N30 11765406-09, 11765417, 11765438; `logs/l3xm/iea34/N20/`, `convergence/` |
| CCX (plane stress, L36) | S8R/S6 composite, through-thickness law `plane_stress` (writer b573879d, harness aecfe01d), same N20 corners; S-2, parked and rated modes (rated as on IEA-15/22) | static 11766007, parked 11766024, rated 11766036, report 11766052; `logs/l3xm/iea34/N20/ccx_ps/iea34/N20/{s2_ccx,modal_ccx_parked,modal_ccx_rated,rootcheck}/result.json`, `ccx_ps/job_logs/report_ccx.log` (prints "CCX through-thickness law of the deck writer: `plane_stress`"); 29 426 corner nodes, 30 087 S8R + 122 S6, mesh-string cache key `065dda06aad3fc05` = the shell's; ccx 417 s parked / 649 s rated / 889 s static, 16 OMP |
| CCX, 3D law (before L36) | S8R/S6 composite, same N20 corners; S-2, parked and rated modes (rated: linear `*STATIC` `CENTRIF` + `*STEP, PERTURBATION`, as on IEA-15/22) | S-2 11765524 (rev 7bacfb29; identity equal to `s2_shell`), `N20/ccx/iea34/N20/s2_ccx/result.json`. **Parked and rated modes**: 11765548 (rev 7bacfb29, rc 0, sequana_cpu_bigmem, 32 tasks; ccx 294 s parked / 462 s rated, 8 OMP; both `result.json` carry the same mesh string as the shell, 29 426 nodes, 30 087 S8R + 122 S6), `N20/ccx/iea34/N20/modal_ccx_{parked,rated}/result.json`, `N20/ccx/job_logs/report_ccx.log`; the first run 11765541 was OOM-killed (rc -9) |
| BD deck | OpenFAST v5 BeamDyn, `IEA-3.4-130-RWT_BeamDyn_Blade_v5.dat`, p20 modal, p60 static | modal 11765564, static 11765571 (rev 7bacfb29); T10b static 11765415 (rev 78769e8a) gave the same four tips (control +0.0000 %) |
| BD SON-a / SON-w | BeamDyn with the SONATA 6x6 of the `width_m` yaml, own adhesive / `noadh`; 21 stations (eta 0-1, step 0.05), all 21 solved for both variants | SONATA 11765529 / 11765532; BD SON-a static 11765558, modal 11765568; SON-w modal 11765570, static 11765574 (rev 7bacfb29); `logs/l3xm/iea34/bd/iea34/N20/report_bd/results.json`, `sonata/` |
| ED | OpenFAST v5 ElastoDyn, 2 flap + 1 edge assumed modes, parked, gravity only (ShftTilt +-90, PreCone 0, CompAero 0) | 11765526 (LC1) and `ed_modal_0` on the login node (parked modes); `logs/l3xm/iea34/ed/RESULT.md`. `RESULT.md` prints "n/a (T10c BD worker)" for the deck cells of parked modes and mass: stale, the deck values below come from `report_bd/results.json` |
| T13 / T12 | shell EI vs SONATA EI and the LC2 profile of the shell | 11765650, mass per band 11765672 (HEAD b8dff553 plus the then-uncommitted `tools/l3xm_t13_ei_sonata.py` IEA-3.4 entries; the sbatch `rev` field was empty); `N20/ei_sonata/`, `N20/lc2_profile/`, `t10d/t10d_extra.json` |

Signed % vs the BD deck (absolute values in the evidence files; ED parked values computed from `ed/RESULT.md` and the deck run):

| quantity | shell | CCX (plane stress, L36) | CCX 3D law (before L36) | BD SON-a | BD SON-w | ED | other |
|---|---|---|---|---|---|---|---|
| mass | -1.20 | - (reaction/g -0.14 vs shell, below) | - (same) | -2.39 | -3.10 | +1.06 | tabular source not in the repository |
| parked 1F | -5.57 | -5.80 | -4.58 | -1.34 | -0.72 | +5.71 | |
| parked 1E | -4.98 | -5.34 | -3.18 | -1.43 | -2.00 | +4.90 | |
| parked 2F | -3.57 | -3.76 | -2.86 | -1.47 | -0.75 | +6.97 | |
| parked 2E | -5.50 | -6.09 | -4.11 | -1.33 | -2.02 | n/a (no 2nd edge DOF) | |
| rated 11.63 rpm 1F / 1E / 2F / 2E | 0.752351 / 0.950176 / 2.234976 / 2.935142 Hz | 0.751818 / 0.947722 / 2.231519 / 2.920474 Hz | 0.759741 / 0.968474 / 2.251341 / 2.980450 Hz | n/a (BD rotating modal fails on IEA-15, not attempted here) | n/a | n/a (ED rated not run) | no deck reference: absolute values |
| S-2 LC1 gravity tip | +9.92 | +10.41 | +8.01 | +2.42 | +1.17 | **-12.62** | |
| S-2 LC2 tip flap force | **+31.33** | **+32.48** | **+30.65** | +1.19 | +1.22 | n/a (no static solve / load input) | |
| S-2 LC3 tip edge force | +9.34 | +10.12 | +7.71 | +3.21 | +6.96 | n/a | |
| S-2 LC4 distributed flap | +6.72 | +7.18 | +5.35 | +2.26 | +2.30 | n/a | |
| S-1 EI_flap (0.2-0.85 mean), principal / load-case reference | -0.53 / -0.86 | - | - | - | - | not measured on IEA-3.4 | |
| S-1 EI_edge | -1.28 / -0.65 | - | - | - | - | not measured | |
| S-1 EA | +3.92 / +3.92 | - | - | - | - | n/a (no axial DOF) | |
| S-1 mass/length | +0.92 / +0.92 | - | - | - | - | - | |
| S-1 GJ | not converged (L25), not compared | - | - | - | - | n/a (no torsion DOF) | |
| S-7 ratio | not converged (L25), not compared | not run | not run | not run | not run | n/a (no torsion DOF) | |

Deck absolute values (parked, Hz): 1F 0.756966, 1E 0.992149, 2F 2.270779, 2E 3.079039; mass 14 424.0 kg (63.0947 m axis); S-2 at the scaled
loads: LC1 -1.2016 m, LC2 +44.3010 m, LC3 +18.5605 m, LC4 +4.8799 m (`report_bd/results.json`). Shell N20: parked 0.714799 / 0.942775 /
2.189727 / 2.909839 Hz; mass 14 250.6 kg; LC1-LC4 -1.3208 / +58.1812 / +20.2946 / +5.2077 m (`N20/modal_shell`, `N20/mass`,
`N20/s2_shell`). CCX, plane stress (L36): parked 0.713052 / 0.939210 / 2.185469 / 2.891600 Hz, rated 0.751818 / 0.947722 / 2.231519 / 2.920474 Hz (`N20/ccx_ps/iea34/N20/modal_ccx_{parked,rated}/result.json`; parked vs the deck, computed here from the deck values above: -5.80 / -5.34 / -3.76 / -6.09 %); S-2 -1.3266 / +58.6897 / +20.4386 / +5.2303 m. CCX, 3D law (before L36): parked 0.722260 / 0.960600 / 2.205842 / 2.952438 Hz, rated 0.759741 / 0.968474 / 2.251341 / 2.980450 Hz (`N20/ccx/iea34/N20/modal_ccx_{parked,rated}/result.json`; vs the deck -4.58 / -3.18 / -2.86 / -4.11 %); S-2 -1.2978 / +57.8779 / +19.9912 / +5.1408 m. BD SON-a: parked 0.746859 / 0.977966 / 2.237348 / 3.038007 Hz, mass
14 079.4 kg, S-2 -1.2306 / +44.8280 / +19.1563 / +4.9904 m; SON-w: 0.751499 / 0.972274 / 2.253821 / 3.016893 Hz, 13 977.0 kg, -1.2156 /
+44.8430 / +19.8515 / +4.9921 m. ED: parked 0.800204 / 1.040741 / 2.429122 Hz, mass 14 576.9 kg (63 m integral), LC1 -1.049927 m at g 11.5434 m/s^2.

Shell vs the same-input models (solver check and beam-vs-shell on one input; S-2 as signed ratio of tip magnitudes):

| quantity | shell vs CCX (plane stress, L36) | shell vs CCX, 3D law (before L36) | shell vs BD SON-a | shell vs BD SON-w |
|---|---|---|---|---|
| mass | - (CCX LC1 reaction/g 14 230.0 kg vs shell 14 250.6 kg: -0.144 %, equal under both laws) | - (same) | +1.22 | +1.96 |
| parked 1F / 1E / 2F / 2E | +0.245 / +0.380 / +0.195 / +0.631 | **-1.033** / **-1.856** / -0.731 / **-1.443** | -4.29 / -3.60 / -2.13 / -4.22 | -4.88 / -3.03 / -2.84 / -3.55 |
| rated 1F / 1E / 2F / 2E | +0.071 / +0.259 / +0.155 / +0.502 | -0.973 / **-1.889** / -0.727 / **-1.520** | n/a | n/a |
| S-2 LC1 / LC2 / LC3 / LC4 | -0.441 / -0.866 / -0.705 / -0.433 | **+1.77** / +0.52 / **+1.52** / **+1.30** | +7.33 / **+29.79** / +5.94 / +4.35 | +8.65 / **+29.74** / +2.23 / +4.32 |

Shell-vs-CCX check values, plane stress (L36; `N20/ccx_ps/job_logs/report_ccx.log`, `rootcheck.log`): whole-field max relative difference
0.47 / 2.54 / 1.44 / 1.40 % (LC1-LC4; IEA-22 <= 0.59 %, IEA-15 2.7 % on LC2); CCX reaction balance -1.4e-7 (LC2), -2.2e-7 (LC3), +9.5e-4 (LC4: 183.6 N
short of the 192 656.0 N applied = the 183.6 N applied on the 62 clamped root nodes). 3D law (before L36; `t10d/t10d_extra.json`, computed from the stored S-2
fields): 2.18 / 2.28 / 2.94 / 2.82 %; reaction balance 6.4e-6 (LC2), 1.5e-6 (LC3), -9.5e-4 (LC4: 183.3 N short; the load on the 62 clamped root nodes is 183.6 N,
`ccx/job_logs/rootcheck.log`). The plane-stress law closes the tips (<= 0.866 %) but not the fields: LC2-LC4 stay at 1.4-2.5 % of the maximum shell displacement
(not located).
Shell-vs-CCX modal check values, plane stress (`N20/ccx_ps/job_logs/report_ccx.log`): MAC on corner-node translations, same family, parked 1.0000 / 1.0000 / 1.0000 / 0.9999 and rated 1.0000 / 1.0000 / 0.9999 / 0.9999 (1F / 1E / 2F / 2E; >= 0.9999 everywhere; 3D law, `N20/ccx/job_logs/report_ccx.log`: parked 0.9999 / 0.9998 / 0.9999 / 0.9995, rated 0.9999 / 0.9998 / 0.9998 / 0.9996), and the best-MAC shell mode is the same-family shell mode in 8 of 8 pairs (both laws); CCX rated preload (linear `*STATIC` CENTRIF, omega^2 = 1.48426 rad^2/s^2) tip uz +0.0203392 m, ux -0.0140442 m (3D law +0.0200 m, -0.0156 m). The `BD deck` columns of those logs read `n/a` (the logs have no deck values for this blade): the deck comparison above is computed here.

N/A list, with reasons (S2: an empty cell carries its reason):

| quantity | model | reason |
|---|---|---|
| LC2-LC4, S-1 EA, GJ, S-7 | ED | no static solve and no external load input without aero (ElastoDyn_Registry.txt:783-788, only TipMass); no axial DOF; no elastic torsion DOF (as on IEA-15, L4) |
| parked 2E | ED | one edgewise mode DOF only |
| rated modes | BD (deck, both SONATA) | BD rotating modal fails on IEA-15 (BD_CheckRotMat DBDSQR, `validation-l3-b3-audit.md:605`); not attempted on IEA-3.4 |
| rated modes | ED | the T10c run was parked only |
| S-1 GJ, S-7 | shell | not converged at N30 (L25): not compared with any model |
| S-1, S-7 | CCX, BD SON-a/-w | not run on IEA-3.4 (CCX: S-2 and modes; BD: modes, mass, S-2) |
| S-1 EI_flap/EI_edge | ED | the ED blade data against the deck EI was not computed on IEA-3.4 |
| mass | "other official source" | IEA-3.4 tabular source is not in the repository |
| L5 one-way rows | all | not run on IEA-3.4 |

Readings:

1. **Solver (S-2 and modes).** With the plane-stress CCX law (L36) shell and CalculiX agree within 0.866 % on S-2 (LC1 -0.441 / LC2 -0.866 / LC3 -0.705 /
   LC4 -0.433 %; the shell tip is smaller, i.e. the shell is stiffer), within 0.631 % on the parked modes (1F +0.245 / 1E +0.380 / 2F +0.195 / 2E +0.631 %) and within 0.502 %
   on the rated modes (+0.071 / +0.259 / +0.155 / +0.502 %; `N20/ccx_ps/job_logs/report_ccx.log`, MAC >= 0.9999 between the same families): the shell is stiffer than CCX on all twelve
   pairs, and none exceeds the 1 % of C1. **3D law (before L36):** S-2 LC1 +1.77 / LC2 +0.52 / LC3 +1.52 / LC4 +1.30 % (shell deflects more), parked -1.033 / -1.856 / -0.731 / -1.443 %,
   rated -0.973 / -1.889 / -0.727 / -1.520 % (`N20/ccx/job_logs/report_ccx.log`, MAC >= 0.9995), five of the eight modes and three of the four S-2 cases above 1 % (the edge modes most,
   1.4-1.9 %). The law removes the failure: the largest pair went from 1.889 % to 0.866 % and every sign flipped (3D: shell below CCX in frequency and above it in tip;
   plane stress: the opposite). The whole-field difference went from 2.2-2.9 % (3D) to 0.47 / 2.5 / 1.4 / 1.4 % (LC1-LC4; IEA-22 <= 0.59 %, IEA-15 2.7 % on LC2), so the tips agree better than the fields
   on LC2-LC4 (not located). Both solve one mesh and one layup, and CCX / shell give LC2 +32.48 / +31.33 % over the deck (3D CCX +30.65 %), so the +31 % is not a MITC4 artefact. Under the 3D law the shell
   moved away from CCX under refinement (N20->N30 LC1 +0.234 %, LC2 +0.089 %, LC3 +0.163 %, LC4 +0.126 %, all increasing |tip|); with plane stress the shell is the stiffer one, so the same growth of |tip| goes
   toward CCX (not measured: CCX N30 was not run, so this is one mesh, not a convergence trend). Reading 8 (T16, T16b) is the diagnosis of the 3D-law gap: the through-thickness law of S8R.
2. **ED is mode-shape limited, with the IEA-15 sign.** ED vs BD deck LC1 -12.62 % (IEA-15 -12.58 %, IEA-22 +8.66 %); ED parked modes are
   +4.9..+7.0 % over the deck and +10.4..+11.9 % over the shell, mass +1.06 % over the deck. Unlike IEA-22 there is no 2F artefact: ED 2F 2.4291 Hz
   agrees with a Ritz solve of its own polynomials (2.4110 Hz; `ed/eb_check.json`). The ED run is 5.38 % stiffer than its own Euler-Bernoulli beam
   (IEA-15 4.75 % stiffer, IEA-22 11.4 % more flexible). The ED length BldFlexL is 62.9085 m, 0.0915 m shorter than the yaml (PreCone -3 deg).
   Interpretation: on all three blades the ED row is not a structural reference.
3. **SONATA against the deck.** At the 21 SONATA stations (eta 0-1, step 0.05) against the deck 6x6 interpolated there (eta 0.1-0.9 in the summary,
   `sonata/sixbysix_vs_deck.txt`) the SONATA / deck diagonal ratio is, for
   SON-a (SON-w): K55 (flap) 0.901-1.052 (0.901-1.052), K44 (edge) 0.864-1.073 (0.823-1.052), GJ 0.943-1.050 (0.932-1.050), mass/length 0.923-1.048
   (0.923-1.013); EA 0.987-1.010 at the six printed stations. SON-w differs from SON-a in the edge direction (the adhesive stiffens the TE). SONATA
   solved all 21 stations for both variants, so no station is interpolated (IEA-22 had one).
4. **LC2: the shell is ~+30 % over SONATA on the same yaml; the T13 chain puts it on the EI-ratio factor in the outer 15 % of the span, and T16 (reading 8) shows that factor is mostly a reference-sampling and extraction difference, not a shell section deficit.** The T13
   chain on the shell stations (`N20/ei_sonata/table.md`, `result.json`; the identity checks to 2e-16):

   | LC | vs | FE_shell / EB_shell | EB_shell / EB_SONATA | EB_SONATA / BD_SONATA | = FE_shell / BD_SONATA |
   |---|---|---|---|---|---|
   | LC2 (flap EI) | SON-a | 1.0811 (+8.11 %) | 1.3349 (+33.49 %) | 0.8993 (-10.07 %) | 1.2979 (+29.79 %) |
   | LC2 | SON-w | +8.11 % | +33.41 % | -10.04 % | +29.74 % |
   | LC3 (edge EI) | SON-a | +8.32 % | +3.45 % | -5.46 % | +5.94 % |
   | LC3 | SON-w | +8.32 % | -0.28 % | -5.35 % | +2.23 % |

   For comparison (same tool, `logs/l3xm/{iea15,iea22}/N20/ei_sonata/result.json`), LC2 SON-a: IEA-15 +10.15 / -5.47 / -3.81 = +0.16 %; IEA-22
   +8.61 / +0.73 / -1.75 = +7.49 %. **The factor that carries the +30 % in this chain is the EI-side ratio (+33.5 %)**, a ratio of two Euler-Bernoulli beams on the T13 stations and not a measured section deficit (reading 8). The shell-only excess over its own EB beam
   (+8.11 %, the tip-region term of the shell, as on IEA-22 +8.6 % and IEA-15 +10.2 %; `N20/lc2_profile`: of the shell LC2 deflection 86.7 %
   is bending and 13.3 % shear, the outer 15 % of the span holds 73.7 % of the bending and 101.4 % of the shear) and the BeamDyn tip above its own EB beam
   (-10.07 %) pull the other way and cancel most of each other.

   *Where along the span.* The LC2 EB tip of the shell EI minus that of SON-a, per band (0-0.1, 0.1-0.2, 0.2-0.5, 0.5-0.85, 0.85-1 L; positive = the
   shell is the more flexible one there): +0.424, +0.388, -0.054, -0.266, **+13.010** m (sum +13.502 m); EB tips 53.816 m (shell) vs 40.314 m
   (SON-a). So 96 % of the EI-side excess is in 0.85-1 L; split inside it (z 53.55-56, 56-58, 58-60, 60-62, 62-63 m): 0.57, 0.68, 3.31, 6.26, 2.19 m, i.e.
   11.8 of 13.0 m (90 %) from the last 5 m (`t10d/t10d_extra.json`). Station ratio shell / SON-a flap EI by band: 0-0.1 L 0.776 (0.526-1.097), 0.1-0.2 L
   0.817 (0.589-0.962), 0.2-0.5 L 1.010, 0.5-0.85 L 1.019, 0.85-1 L **0.630 (0.245-0.937)**; the last five stations (z 58.7-62.5 m) read
   0.554 / 0.626 / 0.660 / 0.394 / 0.245. Edge: 0.843, 0.774, 1.092, 1.022, 0.772. SON-a / deck flap in the same bands is 1.021, 0.971, 0.988, 0.970, 1.000: **SONATA on
   the same yaml agrees with the deck where the shell does not**, so the T10b finding (shell flap EI / deck 0.54-0.81 at z 2.7-11.4 m and 0.24-0.9 beyond
   z 51 m) is the shell's, not the deck's, at the deck's own 21 stations (reading 8: the SONATA reference between them is the largest single factor of the 0.85-1 L ratio); mid-span (0.2-0.85 L) the shell is 1-2 % stiffer than SONATA in flap. The inboard 0-0.2 L deficit adds only +0.81 m to
   LC2 but it is the weight of the frequencies (reading 6).

   *The beam-model factor.* BD+SONATA tips 44.83 m against 42.52 m for an EB beam on its own native stations (-5.16 %) and 40.31 m on the shell stations
   (-10.07 %): the shell stations end at z 62.53 m, 0.47 m short of the tip, and hold EI constant beyond, which costs the EB beam of the deck / SONATA 5.2 %
   (IEA-22 0.09 %, IEA-15 0.30 %), and BD is a further 5.2 % above its own EB beam at native stations (IEA-22 1.66 %, IEA-15 3.5 %). The chain above uses one grid for
   both EB beams, so the EI-side ratio is like with like; with SON-a at its native stations it reads +26.6 % instead of +33.5 % (`t10d/t10d_extra.json`). Either way the EI side is
   26-34 points of a +30 % difference.

5. **Is the EI deficit a yaml / mesher reading difference? Not a missing layer; unresolved otherwise.** Mass per span band, shell vs
   SON-a / SON-w / deck (`N20/ei_sonata/mass_profile.json`, kg per band): 0-0.1 L 3529.5 vs 3567.6 / 3567.6 / 3582.9 (-1.1 / -1.1 / -1.5 %); 0.1-0.2 L 2148.0 vs
   2138.2 / 2138.1 / 2292.8 (+0.5 / +0.5 / -6.3 %); 0.2-0.5 L 4860.3 vs 4703.9 / 4643.1 / 4889.2 (+3.3 / +4.7 / -0.6 %); 0.5-0.85 L 3012.7 vs 2946.2 / 2908.1 /
   2938.4 (+2.3 / +3.6 / +2.5 %); 0.85-1 L 184.4 vs 180.6 / 177.4 / 176.2 (+2.1 / +4.0 / +4.6 %). Where the shell flap EI is 0.63-0.82 of SONATA's (0-0.2 L, 0.85-1 L) it holds
   the same material as SONATA (-1.1 % and +0.5 % inboard, +2.1 / +4.0 % outboard) and 1.5 % less to 4.6 % more than the deck (-6.3 % in 0.1-0.2 L); the TE reinforcement reading
   was settled by total mass in T10a (-1.20 %).
   So the EI deficit is a stiffness-per-mass difference. What would produce it was not tested: candidates are the placement of a layer relative to the section axes
   (a thickness or ply-angle reading that conserves mass), cross-section distortion of a thin shell section under the tip load, which a beam 6x6 does not carry, and
   the sectional extraction on the last stations where the chord goes to zero (the tip slope is 17.7 m/m; the EB integrand there is a small-moment ratio). The extraction
   cannot be the whole story: the FE tip itself is +31 % over the deck and CCX reproduces it (57.878 m with the 3D law, 58.690 m with plane stress, +32.48 % over the deck; shell 58.181 m). A separate check would be the shell EI from a pure moment load on a straight section;
   not run. The mesher is not changed. **Read with reading 8 (T16):** the reference sampling (0.738) and the extraction (0.842) account for most of the 0.85-1 L ratio, so "the EI deficit" of this reading is partly a reference and measurement difference; the "not a missing layer" result stands (plane-cut CLT of the mesh vs SONATA flap 0.969-1.166 at z >= 53 m except 0.471 at z 59.22 m).
6. **Frequencies: the shell is below every beam model (deck, SON-a, SON-w) and ED on all four parked modes; plane-stress CCX is a further 0.2-0.6 % below the shell (3D-law CCX was 0.7-1.9 % above it).** Shell vs SON-a -4.29 / -3.60 / -2.13 / -4.22 %, vs SON-w -4.88 /
   -3.03 / -2.84 / -3.55 %, with +1.2 / +2.0 % more mass: on 1F that is a modal stiffness (f^2 x mass) about 7-8 % below SONATA's. Interpretation, not measured: the
   inboard 0-0.2 L flap and edge EI deficit of reading 4 (0.77-0.84 of SONATA) carries little LC2 deflection (+0.81 m) but much of the bending-mode energy. The IEA-22 shell was
   below SONATA on 1E and 2E (-1.95 / -1.42 % vs SON-a), the IEA-15 shell was +3.09 % on 1F and -1.08 % on 2E. Not attributed further. T16 (reading 8) splits the inboard 0-0.2 L ratio into section 1.096 / 0.971 (the CLT section of the mesh is not softer than SONATA's) and FE response 0.718 / 0.833 (the FE section reads softer than the CLT of its own mesh); CalculiX parked modes are also below the deck, SON-a and SON-w on all four modes, with the 3D law and with plane stress (C4 observation).
7. **Torsion.** The shell GJ band mean and the S-7 ratio change by 16 % (GJ, N15->N20) and 3.8 % (S-7, N20->N30), so no torsion number is compared here. The
   cause of the non-convergence was not investigated (L25).

8. **T16 diagnosis (L32): where the "+30 %" and the CalculiX gap come from.** Diagnosis only (S13): mesher, solvers and bands unchanged. CalculiX values in this reading are the 3D-law ones (before L36) unless stated; the plane-stress rerun is summarised at the end of (b, continued). Files: `logs/l3xm/iea34/t16/` (index `SUMMARY.md`; results `ei/`, `ei_fields/`, `ccx_gap/`, `shear/`, `ccx_s4/`, `geometry/`, `sonata/`; commit 245d5531; SLURM 11765756 / 11765764 / 11765787 dev, the rest on the login node; mesh cache `065dda06`, N20).
   *(a) Flap EI in 0.85-1 L.* The shell / SON-a flap EI ratio of reading 4 (0.630 arithmetic) is 0.590 as a geometric band mean, and factorises exactly per station as sampling x section x extraction x FE response (`ei/table.md`, geometric [arithmetic]):

   | band (z/L) | total | sampling | section | extraction | FE response |
   |---|---|---|---|---|---|
   | 0-0.1 | 0.750 [0.776] | 0.970 | 1.096 | 0.982 | 0.718 |
   | 0.1-0.2 | 0.804 [0.817] | 0.993 | 0.971 | 1.001 | 0.833 |
   | 0.2-0.5 | 1.009 [1.010] | 0.995 | 1.041 | 0.997 | 0.977 |
   | 0.5-0.85 | 1.016 [1.019] | 0.982 | 1.051 | 0.989 | 0.996 |
   | 0.85-1 | **0.590 [0.630]** | **0.738** [0.824] | 0.987 [1.016] | **0.842** [0.877] | 0.961 [0.964] |

   - *Sampling* (0.738): the reference of reading 4 is the 21-station deck / SONATA set interpolated linearly at the shell stations. SONATA run at 19 extra stations (eta 0.02-0.13 and 0.875-0.995, `sonata/etas.txt`, own-adhesive variant only; `noadh` not run, submit limit) differs from that interpolation by +2.2 / +24.6 / +9.7 % at z 57.60 / 58.69 / 59.50 m, reads 0.928 / 0.844 / 0.848 / 0.770 of it at z 54.22 / 55.39 / 56.47 / 60.62 m, and 0.459 and 0.199 of it (2.2x and 5.0x lower) at the last two stations z 61.59 and 62.53 m (`ei/table.md`, column "sampling").
   - *Section* (0.987): the plane-cut classical-laminate EI (CLT) of the mesh against SONATA at the same 40 stations (no interpolation) reads 0.969-1.166 for z >= 53 m except 0.471 at z 59.22 m (the cap / web end at z 59.2; `ei/table.md`, last block); chord mesh / yaml 0.998-1.013 except 1.034 (z 5.97 m) and 1.054 (z 59.69 m) (`geometry/table.md`).
   - *Extraction* (0.842): S-1 applied to a perfect beam carrying the mesh's own CLT EI reads 0.842 of it in the band (station z 58.69 m: 0.392; that station straddles the cap / web end).
   - *FE response* (0.961): the FE section against the CLT of its own mesh.
   - *Excluded by measurement:* a missing or misplaced layer and the section geometry (section factor and chord above), mesh resolution (the converged N15 / N20 / N30 of C2).
   - *LC2 Euler-Bernoulli tips* (`ei/table.md`, m, scaled load, tip = blade length): deck 21 stations 42.515; SONATA 40 stations linear 48.349 / log 50.149; CLT of the mesh 49.256; shell extracted (T13) 53.816; FE shell 58.181; FE CCX 57.878. Dividing those file values: reference sampling +13.7 % (linear) to +18.0 % (log) over the deck-21 beam; FE over the beam of its own CLT +18.1 %, over the extracted one +8.1 % (the T12 tip term). L32 states it as ~+14-18 % reference sampling and ~+18-20 % FE over its own beam: the "+30 %" is not a section deficit of the shell.
   - *Root side:* in 0-0.2 L the FE section reads softer than the CLT of its own mesh (response 0.718 / 0.833, above). In `ei_fields/table.md` (EI re-read from the stored LC2 fields, flap, band mean) CCX reads 0.809 / 0.883 of SON-a linear against the shell 0.776 / 0.817, so CCX is also below SONATA there; CCX / CLT is not tabulated.
   - *IEA-22:* the tip collapse there is also mostly sampling (0.475 of 0.642 total in 0.85-1 L, `ei_iea22_contrast/table.md`) but is not separable from the section factor (1.356), because SONATA exists only at the deck stations. The IEA-22 section is not restated.

   *(b) Shell vs CCX on S-2 (+1.77 / +0.52 / +1.52 / +1.30 %): partial.* Excluded: mesh identity (the raw cache arrays of the shell and CCX S-2 runs are identical, `ccx_gap/table.md`), the deck / laminate translation (30 209 elements, 22 432 sections, 0 ply differences against the mesh), load and boundary conditions (nodal loads equal, force balance of the CCX runs 1.5e-6 .. 9.5e-4 on LC2-LC4), the shear-correction factor (5/6 vs 1.0 gives identical tips, `shear/`; `mitc4.rs:704` per L32), a thick shell alone (L32; `ccx_gap/table.md` lists t / edge up to 0.97 in 0-0.05 L); CCX S4 / S3 on the same mesh is unusable as a third reference (+98.6 .. +144.9 % from the shell, +101.6 .. +148.0 % from S8R, `ccx_s4/result.json`). Located: the bending part of the LC1 and LC4 tip gaps lies in 0-0.2 L (LC1 +0.0234 m, 150 % in 0.1-0.2 L; LC4 +0.0614 m) and CCX reads the flap EI 5.2 % / 8.2 % higher than the shell in 0-0.1 / 0.1-0.2 L (shell / CCX 0.951 / 0.924, `ei_fields/table.md`): S8R is 5-8 % stiffer than MITC4 in flap EI in 0-0.2 L, on this blade only (IEA-22 shows no such gap). For LC2 and LC3 most of the +0.303 m tip gap is not bending (+0.164 and +0.390 m, `ccx_gap/table.md`). Open, untested: the transverse-shear laminate treatment, the translation of nu13 / nu23 (the CCX writer sets nu13 = nu31), and the soft balsa core (G 16.7 MPa) under 48-65 mm root laminates (a hypothesis). Proposed next run: CCX LC1 with nu13 = nu23 = nu12; no mesher change is suggested. The modal gaps (parked / rated, 0.7-1.9 %) are of the same sign; they were not separately located.

   *(b, continued) T16b (L33): the CalculiX gap is the through-thickness constitutive law of S8R.* CalculiX expands each
   S8R shell into 3D elements, so E3, nu13 and nu23 enter its in-plane stiffness; the shell is plane stress. IEA-3.4 has
   near-incompressible materials (biax, paint, adhesive, balsa, foam nu = 0.49; IEA-22 nu ~ 0.3). LC1, N20, mesh
   `065dda06` (`logs/l3xm/iea34/t16b/SUMMARY.md`, `report/table.md`; SLURM 11765796-11765836 dev): baseline shell/CCX
   +1.769 %; nu13 = nu23 = nu12 +2.167 % (wrong way: the writer's reciprocity-scaled nu13 is not the cause); G13 = G23 =
   G12 deck byte-identical; balsa/foam G13, G23 x10 in both models +1.760 % (transverse shear excluded); **E3 x1e-3 in
   CalculiX (plane-stress limit, x1e-4 identical) -0.441 %**, i.e. 125 % of the gap closed; E3 soft on the core only +1.064 %,
   on every non-core material -0.046 %. The shell itself is insensitive to all of these (<= 0.03 %). Remainder: the shell
   is 0.44 % stiffer than plane-stress CalculiX, untested; a lead is root-region mesh convergence (whole-blade shell LC1
   tip N20 -> N30 +0.23 %, CalculiX not run at N30; a clamped 0-0.2 L segment is not a clean discriminator). Consequence
   for C1 on IEA-3.4: the CalculiX reference as written (3D constitutive law) is not the shell's constitutive model for
   these materials, so the C1 failure measures a model-definition difference, not a solver error.

   **Update (L36-L38, T18b): the reference was changed and the C1 failure is gone.** The CCX writer now has `through_thickness="plane_stress"`
   (T18a, b573879d; its cards equal the T16b `e3_soft` rewrite byte for byte) and every CCX row of the three blades was rerun on the N20 meshes
   (`logs/l3xm/<blade>/N20/ccx_ps/`). IEA-3.4: shell vs CCX is -0.441 / -0.866 / -0.705 / -0.433 % on S-2 and <= 0.631 % on the modes, 12 of 12 pairs inside C1's 1 %
   (max 0.866 %, LC2); the LC1 value equals the T16b E3-soft number (-0.441 %), so the writer reproduces the probe and the 0.44 % remainder above is the same one (shell stiffer than
   CCX; the lead, root-region mesh convergence, is still untested). The earlier 3D-law gap (+1.77 % LC1, up to 1.9 % on modes) was therefore a model-definition difference, not a solver difference. The
   location of the gap in the 0-0.2 L flap EI (`ei_fields`, S8R 5-8 % stiffer than MITC4) was derived on the 3D-law fields and was not redone on the plane-stress ones. The item "not yet checked"
   in T16b (does E3-soft CCX move IEA-22 / IEA-15) is answered by T17 (L35) and the L36 rerun: IEA-22 LC1 / LC2 -0.068 / -0.337 %, IEA-15 -0.003 / -0.761 %, both equal to the rerun; the
   largest movement of the max pair is IEA-3.4 itself (1.889 % -> 0.866 %; IEA-22 1.317 % -> 1.220 %, IEA-15 0.568 % -> 0.761 %).

### T19 IEA-3.4 gap diagnosis (S15: is it the input or the reference?)

Diagnosis only: no mesher, solver, criterion or band was changed. Same mesh configuration as above throughout (gmsh chord-scaled N20, AR 1, skin mid, the `width_m` yaml, 29 426 corner nodes, mesh cache `065dda06aad3fc05` = the shell / CalculiX one; convergence evidence is the C2 study of this section: modes N15->N20 <= 0.180 %, S-2 N20->N30 <= 0.234 %, EI / EA / mass band means <= 0.567 %). SONATA = own-adhesive variant at 40 stations (T10c 21 + T16 19). Tools `tools/l3xm_t19_*.py`, outputs `logs/l3xm/t19/` (untracked, as every `logs/` file; BeamDyn cases under `bd/runs*/`, tables in `*/table.md`). SLURM (dev): sections 11766194; pure moment / axial 11766196 (first version, overwritten) and 11766203 (the kept one); BeamDyn variants 11766200 (A), 11766201 (B2), 11766204 (C), 11766205 (D); 11766197 failed at start (BeamDyn read the deck's `station_total` 21 for a 51-station file; the tool now rewrites the count) and was resubmitted as 11766201. Login node: `modal_attrib`, `topology`, `geometry_root`. Pipeline control: the deck 6x6 rewritten by the tool reproduces the recorded deck exactly (modes 0.756966 / 0.992149 / 2.270779 / 3.079039 Hz, LC tips equal to `report_bd/results.json`).

**Verdict.** (1) **Not the input.** The mesher's reading of the yaml (layup, arcs, webs, TE, pitch axis, twist sign, units) reproduces the section the beam references were built from: the plane-cut CLT section of the mesh is *stiffer* than SONATA (a BeamDyn beam carrying the mesh's EI sits 1.9-3.3 % above SONATA on the four modes, 1.7-4.4 % below it on the tips), not softer. (2) **The gap is born in what the FE does beyond its own section, plus the beam references' own sampling.** Beam with its own CLT section vs shell FE: modes -3.4..-6.2 %, tips +6.9..+16.1 %. By span band (a BeamDyn beam fed the shell's S-1 EI in one band only): 0-0.2 L carries the modal gap (1F -5.7 %) and LC1 / LC4; 0.85-1 L carries LC2 (+20.3 %); 0.2-0.85 L is slightly stiffer than SONATA. (3) **The torsion non-convergence does not bear**: torsion scaled to the S-7-equivalent 0.584 moves the four modes by <= 0.36 %, LC1 / LC2 / LC4 by <= 0.05 % and LC3 by +1.43 %. Remainder not explained: why the FE section is 0.48-0.66 of its own CLT in flap at z 2.7-7.1 m (below).

**Measured contributions** (shell FE N20 = `N20/modal_shell`, `N20/s2_shell`; BeamDyn = the p20 / p60 harness of the cross-model table, S-2 at the scaled loads; signed %, ratio of two measured values; `bd/report/table.md`, the "ladder" blocks):

| # | factor (what changes between the two values) | 1F | 1E | 2F | 2E | LC1 | LC2 | LC3 | LC4 |
|---|---|---|---|---|---|---|---|---|---|
| R1 | reference sampling: SON-a 21 st -> SON-a 40 st (BD) | -0.69 | -0.54 | -1.28 | -1.10 | +1.37 | **+13.70** | +2.09 | +1.00 |
| R2 | reference tip handling: 40-st SONATA sampled on the shell stations (last 62.53 m, value held 0.47 m to the tip) | -0.05 | -0.10 | -0.03 | -0.06 | -0.15 | **-9.83** | -1.60 | -1.94 |
| I1 | input: the mesh's plane-cut CLT EI instead of SONATA's (BD, 40 st) | +1.89 | +3.24 | +2.60 | +3.27 | -3.84 | -1.69 | -4.40 | -3.35 |
| F1 | FE beyond its own CLT section: shell FE / BD with CLT EI | **-5.41** | **-6.12** | -3.37 | **-6.23** | **+10.10** | **+16.11** | +8.54 | +6.90 |
|  | total: shell FE / BD SON-a 21 st (= cross-model table) | -4.29 | -3.60 | -2.13 | -4.22 | +7.33 | +29.79 | +5.94 | +4.35 |
| B0 | the shell S-1 EI in 0-0.2 L only (BD, base = R2 grid) | **-5.70** | -4.37 | -3.57 | -2.53 | **+10.22** | +1.61 | +2.65 | +5.82 |
| B1 | ... in 0.2-0.85 L only | +0.63 | +2.61 | +1.40 | +2.18 | -1.14 | -0.48 | -3.95 | -1.25 |
| B2 | ... in 0.85-1 L only | -0.01 | 0.00 | -0.12 | -0.01 | +0.27 | **+20.25** | +3.30 | +4.53 |
| B | shell S-1 EI and mass in every band (BD, base = R2 grid) | -5.70 | -2.71 | -2.94 | -1.13 | +10.78 | +21.40 | +1.99 | +9.11 |
| F2 | what the beam with the shell's EI and mass does not carry: shell FE / that BD | +2.26 | -0.27 | +2.17 | -1.99 | -4.28 | +4.28 | +3.41 | -3.43 |
| T1 | torsion: son40 with the torque stiffness x 0.85 (shell S-1 GJ band mean -14.8 %) | 0.00 | -0.04 | -0.03 | -0.08 | -0.01 | +0.01 | +0.36 | +0.01 |
| T2 | ... x 0.584 (= 1 / S-7 ratio 1.712) | -0.02 | -0.16 | -0.12 | -0.36 | -0.02 | +0.05 | +1.43 | +0.05 |
| T3 | ... x 0.50 | -0.02 | -0.22 | -0.18 | -0.52 | -0.03 | +0.07 | +2.01 | +0.07 |
| T4 | EA x 1.0392 (the S-1 EA(CLT) band mean) on son40 | +0.08 | +0.26 | +0.04 | +0.45 | -0.16 | -0.10 | -1.29 | -0.11 |

R1 x I1 x F1 = total exactly (e.g. 1F 0.9931 x 1.0189 x 0.9459 = 0.9571). R1 is the BeamDyn reference at more stations: SONATA at 19 extra stations (eta 0.02-0.13, 0.875-0.995) lowers its modal and raises its tip numbers, which *narrows* the modal gap by 0.5-1.3 points and takes the LC2 "+30 %" to +14.1 % over SON-a 40 st (T16 reading 8 estimated 14-18 points from EB integrations; this is the BeamDyn value). R2 is the same fact seen from the other side: the beam LC2 depends by 9.8 % on whether the tip stations exist (the shell stations stop 0.47 m short), which is why the "+31 %" moves between +14 and +31 % with the reference construction. B0-B2 are not additive in the modes (frequency is a global quantity) but nearly so (1F -5.70 + 0.63 = -5.1 vs -5.18 for all bands). The modal gap of the shell against every beam model is therefore: not input (I1 has the opposite sign), not sampling (R1 has the opposite sign), but F1 (-3.4..-6.2 %), located by B0 in 0-0.2 L; the S-2 excess of the shell is F1 (+6.9..+16.1 %) located in 0-0.2 L for LC1 / LC4 (B0) and in 0.85-1 L for LC2 (B2, which is the extraction + sampling of T16 reading 8, not a section deficit), plus R1 / R2.

**First question: the 3D input** (`sections/table.md`, `puremoment/table.md`, `topology/table.md`, `geometry_root/table.md`). Per station, mesh CLT section against SONATA at the 40 SONATA stations (geometric band means; deck linear at the same stations in `sections/`), then the shell FE:

| band (z/L) | 0-0.1 | 0.1-0.2 | 0.2-0.5 | 0.5-0.85 | 0.85-1 |
|---|---|---|---|---|---|
| CLT / SONATA mass per length | 1.020 | 0.984 | 1.033 | 1.022 | 0.985 |
| CLT / SONATA EA | 1.021 | 0.985 | 1.055 | 1.037 | 0.989 |
| CLT / SONATA EI flap | 1.101 | 0.962 | 1.035 | 1.055 | 1.013 |
| CLT / SONATA EI edge | 1.024 | 0.973 | 1.108 | 1.062 | 1.013 |
| SONATA / deck EI flap / edge / GJ / mass | 0.99 / 1.01 / 1.04 / 0.96 | 0.99 / 1.08 / 1.04 / 0.94 | 0.98 / 0.93 / 1.01 / 0.96 | 0.97 / 0.94 / 0.99 / 1.00 | 0.67 / 0.66 / 0.67 / 1.12 |
| FE pure tip moment / CLT, flap / edge | 0.668 / 0.854 | 0.816 / 0.788 | 0.968 / 0.966 | 0.996 / 0.960 | 0.451 / 0.865 (tip load introduction; tip-force reading 0.809 / 0.907) |
| FE pure moment / FE tip force (S-1), flap / edge | 0.948 / 1.029 | 0.978 / 1.031 | 0.993 / 0.990 | 1.011 / 0.976 | 0.557 / 0.953 |
| shell S-1 EI / SONATA (linear, 40 st), flap / edge | 0.771 / 0.848 | 0.807 / 0.763 | 1.008 / 1.091 | 1.016 / 1.015 | 0.728 / 0.841 |
| shell S-1 mass / SONATA; EA(CLT S-1) / SONATA | 1.019; 1.019 | 1.007; 1.007 | 1.034; 1.056 | 1.016; 1.032 | 0.940; 0.913 |

- *Excluded by measurement.* **Twist sign and units**: all three yamls store the twist in degrees and the reader converts with `np.deg2rad` (`windio.py:178`); the principal-axis angle of the mesh section equals SONATA's flap-axis angle minus the yaml twist with RMS 1.84 deg (max 5.32 deg, 37 stations with EI edge / flap > 1.1), the opposite sign gives 22.15 deg. **Pitch axis / offsets**: the elastic-centre vector of the mesh against the 6x6 under the best of the 16 signed permutations x twist signs: RMS 0.055 m (max 0.152 m, 38 stations; chord 2.6-4.3 m), mass centre 0.061 m; the largest offsets differ at z 3.8-6.3 m (CLT 0.24-0.53 m, SONATA 0.21-0.44 m, deck 0.18-0.42 m). The shear centre is not extracted from the shell (SONATA and deck differ by 0.01-0.12 m, mostly inboard; no shell value, so no comparison). **Mass, EA, geometry**: the mass per length and EA ratios above are 0.98-1.06, with no unit factor; the mesh section against the yaml over the 66 single-z rings of z <= 14 m reads chord 0.974-0.998 and depth 0.968-1.010 (the 0.975 at the root is the mid-surface offset of the 64.5 mm laminate); the T16 reading of +5.3 % depth at 5.97 m is a 646-node ring spanning z 5.1-6.8 m (the five multi-z rings are at z 4.0, 6.0, 8.4, 11.2, 11.7 m). **Connectivity**: 136 free edges (62 root ring, 43 tip ring, 24 web start at z 6-9 m, 7 web end at 57-60 m), 0 coincident node pairs: no tear. **Extraction**: a pure tip moment (uniform M, no shear; same stations and fit as S-1) reads EI within 0.95-1.03 of the tip-force S-1 in 0-0.85 L, so the moment gradient / shear is not the cause of the root reading.
- *Where the shell is softer, and in which property.* Mass is +0.7..+3.4 % over SONATA in 0-0.85 L (no missing layer; -6 % in the tip band where the shell stations are fewer), EA +0.7..+5.6 %, mid-span EI +0.8..+9 %: **the shell is not softer than SONATA in any band mean of 0.2-0.85 L** (single stations: shell edge 0.77-0.79 at z 51-52 m, where the CLT edge also reads 0.82 at z 50.4 m: a layer end). It is softer in two places: **0-0.2 L, flap and edge** (S-1 EI 0.77-0.81 flap, 0.76-0.85 edge of SONATA; per station 0.59-0.60 flap at z 4.7-7.1 m and 0.71-0.75 edge at 4.7-7.1 m; against the CLT of its own mesh 0.67 / 0.85 and 0.82 / 0.79, 0.48-0.66 at z 2.7-7.1 m) and **0.85-1 L** (reference sampling and extraction, T16). The first is the one that sets the modal gap (B0). It is a property of the FE structure, not of the extraction: a pure moment reads the same, the CLT EI of the mesh is *above* SONATA's at z 1.9-5.7 m (flap 1.08-1.19, edge 1.02-1.06; 0.92-0.97 flap and 0.91-1.00 edge at 6.3-7.6 m, where the web starts), and CalculiX reads the same softness (T16 `ei_fields`, 3D-law fields: 0.809 / 0.883 of SONATA in 0-0.1 / 0.1-0.2 L against the shell's 0.776 / 0.817); it is not a missing layer or a tear (mass +0.7..+3 %, topology above). The station displacement field departs from plane sections there and relaxes with the distance to the clamp (warping residual of u_z: 0.61 at 0.58 m, 0.41 at 4.7 m, 0.21 at 7.1 m, 0.07 at 9.9 m; `puremoment/table.md`), a root end effect (restrained warping) that a beam model does not carry. Edge root deficits exist on the other blades too (shell S-1 / SON-a edge, 0-0.1 / 0.1-0.2 L: IEA-15 0.949 / 0.845, IEA-22 0.795 / 0.753, IEA-3.4 0.843 / 0.774; flap: 1.007 / 0.977, 1.004 / 0.990, 0.776 / 0.817), so the flap root deficit is what is specific to IEA-3.4. **Cause of the 0.48-0.66 not established**: candidates (not tested) are the root end effect of the clamp acting on a thick laminate with no web in z < 6.3 m, and the station membership at the multi-z rings of z 4.0 and 6.0 m; the FE axial response read the same way is noise at z < 14 m (EA FE / CLT 0.55-5.9, `puremoment/table.md`; the S-1 axial channel is documented as reference-only, `run_s1_sectional.py:119`) and settles nothing. The integrated effect does not depend on the extraction: the BeamDyn beam carrying the extracted EI reproduces the shell FE modes to -2.2 / +0.3 / -2.1 / +2.0 % (F2 above), and it is the FE that is below its own CLT beam by F1.
- *First-order check of the band split* (`modal_attrib/table.md`, uncoupled Euler-Bernoulli modes, 1500 elements, L = 63 m; the EB is not a reference: son40 is +0.7 / +1.5 / +3.5 / +3.6 % above BeamDyn on the same 6x6): shell S-1 EI and mass against son40, EI term by band for 1F / 1E / 2F / 2E in 0-0.1, 0.1-0.2 L: -1.96 / -1.51 / -1.68 / -1.32 and -1.90 / -1.85 / -1.18 / -1.06 percent; the strain-energy share of 0-0.2 L is 39 / 39 / 27 / 30 %; mass terms <= 0.7 % everywhere. EB with the shell's S-1 properties gives 0.7036 / 0.9523 / 2.2264 / 3.0854 Hz (shell FE 0.7148 / 0.9428 / 2.1897 / 2.9098: -1.6 / +1.0 / +1.7 / +6.0 %; the 2E is the one the uncoupled beam does not reproduce).

**Second question: the reference side.** The deck and SONATA 6x6 sampling can produce the tip part of the S-2 difference and not the modal part. R1 / R2: BeamDyn LC2 moves by +13.7 % when SONATA is run at 19 more stations and by -9.8 % when its stations stop 0.47 m short of the tip; the modes move by -0.5..-1.3 % (R1) and <= 0.1 % (R2) and with the sign that narrows the gap. The deck against SONATA is -1.3..-1.5 % on the modes and +1.2..+3.2 % on the tips (cross-model table). Resampling the references can lift LC2 of the beam to 51.0 m (shell FE 58.18 m, +14.1 %) but cannot lower the shell-below-beam modal gap, which the shell FE carries at -3.6 / -3.1 / -0.9 / -3.2 % against the 40-station SONATA beam (son40 -> shell FE).

**Third question: torsion.** (a) The S-1 GJ is not a station-wise measurement on this blade: NaN at z < 11 m (no box nodes), then shell / SONATA 0.27-4.5 (4.51 at 11.4 m, 0.27 at 16.9 m, 1.0 at 24-31 m, 0.63 at 46-48 m, 1.3-3.0 at 50-56 m), so the band mean -14.8 % averages a scatter of an order of magnitude; the S-7 ratio (1.688 / 1.712 / 1.778 at N15 / N20 / N30) disagrees with it (1 / 1.712 = 0.58 against 0.85). (b) The lowest mode that the shell classifier labels "mixed" (the torsion-containing family) reads 5.7497 / 5.6794 / 5.5452 Hz at N15 / N20 / N30 (-1.2 %, -2.4 %) while the four modes compared read <= 0.30 % over the same N (`N*/modal_shell`): the unconverged torsion lives in other modes. (c) T1-T3 above: the effect of an unconverged GJ on the four modes and tips is <= 0.52 % (GJ x 0.5) and 0.36 % at the S-1 mean (x 0.85), with LC3 (+2.01 / +0.36 %) the only sensitive tip; the N20 -> N30 GJ change (+2.2 %) acts on the modes by <= 0.012 % (linear scaling of T1), more than two orders below the gap. In the BeamDyn variants the torsion-containing modes 6-8 move by -5.0 / -11.6 / -8.5 % (GJ x 0.584), the shell's three lowest "mixed" modes sit at 5.68 / 5.90 / 6.44 Hz, below BeamDyn's modes 6-8 (6.74 / 7.88 / 8.59 Hz, son40; not a mode-by-mode match), which points to a softer torsion in the shell, with no effect on modes 1-4. Not located: why the shell GJ / S-7 do not converge (not needed for the four modes or S-2).

**Not explained / open.** (i) The 0.48-0.66 flap EI of the FE section against its own CLT at z 2.7-7.1 m (cause not established; the root clamp end effect and the multi-z rings are candidates; the integrated effect is what F1 measures). (ii) F2: the beam carrying the shell's EI and mass is still 2.2 / 0.3 / 2.2 / 2.0 % off the shell on the modes and 3.4-4.3 % on the tips (shear and the tip-region term of T12 are in BeamDyn's 6x6 and are not the shell's); not attributed. (iii) EA +3.9 % (T4) moves LC3 by -1.3 %, so the EA reading of the shell and its elastic-centre offsets matter at that level; not pursued. (iv) The IEA-15 / IEA-22 counterpart of B0-B2 and F1 was not run (S15 is IEA-3.4 only). (v) CCX was not rerun with any variant: its gap to the shell stays <= 0.866 % (C1).

### T20 IEA-3.4 root end effect (S17)

Diagnosis only: no mesher, solver, criterion or band was changed, and none of the variants below is a production model. Question (S17): is the 0.48-0.66 flap EI of the shell FE against the plane-cut CLT of its own mesh at z 2.7-7.1 m (T19, open item (i)) a root clamp end effect (restrained warping at the fully clamped root ring)? Mesh configuration as T19 throughout (gmsh chord-scaled N20, AR 1, skin mid, the `width_m` yaml, 29 426 corner nodes, mesh cache `065dda06aad3fc05`; convergence evidence is the C2 study above). Tools `tools/l3xm_t20_rootclamp.py` (variants), `tools/l3xm_t20_extraction_bias.py`, `tools/l3xm_t20_report.py` (tables), outputs `logs/l3xm/t20/` (untracked; `report.md` holds every table, `<variant>/result.json` the numbers). SLURM (dev, `--ntasks=2`): base 11766403; `rigid_uz` 11766412; `ext5` and `ext10` 11766427; `rigid_u` and `rigid_uth` 11766439. 11766417 ran an earlier `ext5` (overwritten) and failed its second step (`ext2`, a 2.6 m extension, IndexError: 1 station in the extension region; not rerun); 11766411 was cancelled before it started. Login node (short, 4-30 k DOF or no solve): the prismatic tubes, the taper tubes and the extraction bias.

**Variants.** Every one changes the root support of the same mesh and measures the T19 pure tip moment (uniform M, no shear; same stations, same rigid-fit rotation, same local quadratic window, the CLT of the same mesh): flap EI = M / kappa per station.
- *Pipeline control* (`base`, own reduced-system solve with the production clamp): flap / edge EI equal the T19 `puremoment` result to 5e-9 / 4e-10 (max over 49 stations), parked modes equal the stored `N20/modal_shell` (0.714799 / 0.942775 / 2.189727 / 2.909839 Hz), the S-2 tips equal `N20/s2_shell` (LC1 -1.32077, LC2 58.18120 m).
- (a1) `ext5` / `ext10`: the 62-node root ring extruded inboard by 41 / 81 rows of 0.1275 m = 5.23 / 10.33 m (2.1 / 4.1 root diameters; root diameter 2.53 m; root edges 0.128-0.129 m, so the new quads have aspect 0.99-1.00), the layup / normal / offset of the root-band element on each edge copied, the clamp on the new root ring (+2 542 / +5 022 nodes and elements). **The mesh of the original portion is unchanged**: 0 of the 29 426 original nodes missing bit-identical in the extended mesh, the 30 209 original elements are the same, and the CLT of the extended mesh at the 49 stations equals the base one to 3e-15 (the plane cuts see the same elements), so every FE / CLT is the same quantity on the same mesh. The mid-surface coordinates are pre-applied (the mesh identity line reads `skin=oml`; equal to `mid` for the original nodes).
- (a2) `rigid_uz`, `rigid_u`, `rigid_uth`: the clamp does not restrain the section warping. The 62 root nodes are constrained only through weighted rigid-body projections (null-space elimination, no penalty; weights = the tributary A11 of the ring, which are uniform within 0.3 % at the root): `rigid_uz` u_x = u_y = 0 and rotations 0, u_z only through its rigid-plane projection (3 equations, 59 free u_z combinations); `rigid_u` the 6 rigid-body equations on the ring translations (180 free combinations), rotations 0; `rigid_uth` also the rotations free except their mean (the weakest support: no local edge clamp). The reaction is a traction distributed as weight x rigid mode instead of a nodal clamp.
- (b) station membership, on the base solutions: (b1a) the multi-z bays dropped, (b1b) replaced by the nearest single-z bay, (b2) membership by node z (slabs of +-0.1 and +-0.3 m about the 49 yaml bay centres for z <= 20 m, T19 bays beyond). A bay is flagged multi-z when its nodes span > 0.3 m in z: the selected ones are z 5.53 and 8.58 m (and 18.3, 31.2, 59.5 m); the other stations of 2.7-7.1 m are single-z bays.
- Controls added (not asked by S17, they discriminate what the variants cannot): the extraction bias on a perfect CLT beam; prismatic tubes built from the section of the mesh ring at z 2.7, 3.7, 4.7 m (same circumferential nodes and layups, 12 m long, clamped at one end, pure couple at the other: `tube_z*`); and the same tube with an isotropic taper of +-3 / +-6 % of the section size per metre (`taper_z4.7_s*`, 8 m).

**Verdict.** (a) **The root clamp is not the cause: excluded by measurement.** Moving the clamp 5.2 or 10.3 m inboard does not raise the FE / CLT in 0-0.2 L; relaxing the warping restraint lowers it. (b) **Station membership and the extraction explain at most a few per cent**, not the deficit. The deficit exists only in the non-prismatic blade: a prismatic tube of the same section reads FE / CLT 1.01-1.04 (flap), so it is not a property of the section, the laminate or the shell element. **Not located**: what in the blade's variation along z (0-0.2 L) produces it (below).

**(a) FE / CLT flap EI per station, pure tip moment** (the CLT is the one of the same mesh; edge in the band-mean table; `logs/l3xm/t20/report.md`):

| z m | base | ext5 | ext10 | rigid_uz | rigid_u | rigid_uth |
|---|---|---|---|---|---|---|
| 0.58 | 1.109 | 1.111 | 1.110 | 1.075 | 1.071 | 1.063 |
| 1.52 | 0.907 | 0.871 | 0.866 | 0.816 | 0.798 | 0.726 |
| 2.67 | 0.662 | 0.640 | 0.634 | 0.605 | 0.590 | 0.520 |
| 3.66 | 0.557 | 0.540 | 0.535 | 0.514 | 0.502 | 0.447 |
| 4.73 | 0.481 | 0.469 | 0.467 | 0.451 | 0.444 | 0.412 |
| 5.53 | 0.498 | 0.487 | 0.485 | 0.470 | 0.465 | 0.443 |
| 7.09 | 0.566 | 0.551 | 0.551 | 0.532 | 0.528 | 0.516 |
| 8.58 | 0.866 | 0.869 | 0.869 | 0.873 | 0.873 | 0.866 |
| 9.88 | 0.988 | 1.016 | 1.017 | 1.055 | 1.064 | 1.087 |

| geometric band mean, flap / edge | base | ext5 | ext10 | rigid_uz | rigid_u | rigid_uth |
|---|---|---|---|---|---|---|
| 0-0.1 L | 0.668 / 0.854 | 0.651 / 0.806 | 0.648 / 0.795 | 0.622 / 0.843 | 0.611 / 0.829 | 0.566 / 0.699 |
| 0.1-0.2 L | 0.816 / 0.788 | 0.819 / 0.770 | 0.819 / 0.768 | 0.824 / 0.777 | 0.825 / 0.775 | 0.828 / 0.757 |
| z 2.7-7.1 m | 0.549 / 0.781 | 0.534 / 0.715 | 0.531 / 0.704 | 0.512 / 0.754 | 0.503 / 0.740 | 0.466 / 0.614 |

The ratio in 0-0.2 L does not go up in any variant: the minimum over 2.7-7.1 m is 0.481 (base), 0.469 / 0.467 (clamp 5.2 / 10.3 m away; the extension length has converged: 0.469 -> 0.467), 0.451 / 0.444 / 0.412 (weaker supports); the edge ratio falls 0.781 -> 0.704 with the clamp moved. The 0.1-0.2 L flap band mean is 0.816 -> 0.819 (+0.4 %), 0.824, 0.825, 0.828 (+1.5 % at the most): inside the 0.1-0.2 L band the flap mean does not move by more than 2 % in any variant. The sign is the opposite of the hypothesis: the nearer and the stiffer the clamp, the higher the ratio (restraint adds some stiffness, 3 % for a clamp 10 m away, 15 % for the weakest support; the lower values of `rigid_uth` near the root include the compliance of the support itself, which the station fit reads). The extension itself is prismatic and exact: in the stations of the extension (z -8.6 .. -1.3 m of `ext10`) FE / CLT is 1.001-1.002 flap and edge (the circular root section carries its CLT).

**Warping residual of u_z** (T19 `section_distortion`, flap pure moment; relative RMS of the departure from a plane; the value at the clamp itself is a ratio of two small numbers):

| z m | base | ext5 | ext10 | rigid_uz | rigid_u | rigid_uth |
|---|---|---|---|---|---|---|
| -5 (inside the extension) | - | 0.30 | 0.03 | - | - | - |
| -2 | - | 0.11 | 0.05 | - | - | - |
| 0.58 | 0.61 | 0.22 | 0.13 | 0.98 | 0.98 | 0.99 |
| 2.7 | 0.54 | 0.30 | 0.20 | 0.71 | 0.73 | 0.79 |
| 4.7 | 0.42 | 0.29 | 0.23 | 0.46 | 0.47 | 0.50 |
| 7.1 | 0.21 | 0.18 | 0.15 | 0.22 | 0.22 | 0.23 |
| 9.9 | 0.07 | 0.06 | 0.06 | 0.08 | 0.08 | 0.08 |

Part of the residual of T19 is clamp-born (0.61 -> 0.13 at 0.58 m with the clamp 10 m away; it is 0.03-0.05 inside the extension, away from both ends), but 0.23 remains at 4.7 m and 0.15 at 7.1 m (55-70 % of the base value) and the EI ratio does not move with it: the warping that relaxes with the distance from the clamp is not what lowers the EI. Releasing the warping at the clamp (`rigid_*`) makes the residual larger (0.98 at 0.58 m, 0.46 at 4.7 m) and the ratio smaller. The in-plane distortion measure of the same function (RMS in-plane displacement over the planar u_z amplitude) is 1.6-3.5 over 0.6-7.1 m in the base blade against 0.07-0.24 in the prismatic tubes (below): the section of the real blade ovalizes under bending and the prismatic ones do not; the extension lowers it to 0.4-2.6 (`ext10`) and not to the tube level.

**Parked modes and S-2 tips** (K only, 12 modes and the S-4 classifier for the modes; the T10b scaled S-2 loads, ring reading, m; same mesh and loads as the stored production values). The `ext*` rows are models of a longer blade (a diagnostic, not comparable with the production row except through the last column); the `rigid_*` rows are the same blade with a different support:

| variant | 1F / 1E / 2F / 2E Hz | vs base % | LC1 / LC2 / LC3 / LC4 vs base % | same, tip relative to the z = 0 section (rigid fit of the original root ring) |
|---|---|---|---|---|
| base | 0.714799 / 0.942775 / 2.189727 / 2.909839 | - | -1.3208 / 58.181 / 20.295 / 5.208 m | - |
| ext5 | 0.680178 / 0.857357 / 2.075507 / 2.682614 | -4.8 / -9.1 / -5.2 / -7.8 | +10.9 / +1.0 / +4.5 / +5.1 | +0.52 / +0.09 / +0.75 / +0.33 |
| ext10 | 0.643430 / 0.782509 / 1.939276 / 2.465498 | -10.0 / -17.0 / -11.4 / -15.3 | +25.4 / +2.2 / +8.9 / +11.0 | +0.65 / +0.11 / +0.86 / +0.40 |
| rigid_uz | 0.710590 / 0.936701 / 2.187372 / 2.897034 | -0.6 / -0.6 / -0.1 / -0.4 | +0.9 / +0.2 / +0.4 / +0.7 | same |
| rigid_u | 0.709291 / 0.933838 / 2.185331 / 2.890751 | -0.8 / -1.0 / -0.2 / -0.7 | +1.3 / +0.3 / +0.6 / +0.9 | same |
| rigid_uth | 0.702045 / 0.905632 / 2.164723 / 2.825666 | -1.8 / -3.9 / -1.1 / -2.9 | +3.4 / +0.5 / +2.1 / +2.0 | same |

The extension adds length, mass and compliance (it is not the blade): its tips are only meaningful against the z = 0 section, and there the blade portion deflects by +0.1 / +0.1 % (LC2) and +0.5-0.9 % (LC1, LC3; the extension's own gravity and the tip force acting through a longer lever are in those) of the production value with the clamp 5-10 m away: the stiffness of the blade portion itself does not change with its support. LC4 puts its 60 slices over the production span (nodes of the extension carry no load), but the tributary area of the 62 original root nodes includes the extension elements; that share is not separated from the +0.33 / +0.40 % of LC4 in the last column. The `rigid_*` supports are softer than the clamp by 0.1-0.8 % on the modes (`rigid_uth` -1.1..-3.9 %) and +0.2-0.9 % on the tips (+0.5-3.4 % for `rigid_uth`), in the direction that would widen, not close, the shell-beam gaps of T19 (modes -3.4..-6.2 %).

**(b) Station membership and extraction** (`logs/l3xm/t20/report.md`, "(b)" and `extraction_bias/table.md`). FE / CLT flap at 4.73 m: bays as T19 0.481, multi-z bays dropped 0.474, replaced by single-z bays 0.476, node-z slabs +-0.1 m 0.457, +-0.3 m 0.469; the minimum over z 2.6-7.2 m is 0.481 / 0.474 / 0.476 / 0.457 / 0.469. The deficit stations 2.67, 3.66 and 4.73 m are single-z bays (110-126 nodes) and read the same in all five memberships (0.66-0.71, 0.53-0.56, 0.46-0.48); the 5.53 m station is the multi-z bay (403 nodes spanning 5.09-6.11 m) and reads 0.47-0.54; the clean station at 7.09 m moves from 0.566 to 0.545-0.632 with the membership of its neighbour (the fit window is +-2.7 m), the largest membership effect measured (+0.07). The T19 curvature extraction (local quadratic over +-2.7 m) applied to the rotation of a perfect beam with the CLT EI of the mesh reads 1.004 / 1.001 / 0.977 / 0.942 / 0.937 / 1.016 / 0.981 at z 0.58 / 1.52 / 2.67 / 3.66 / 4.73 / 5.53 / 7.09 m (edge 0.976-1.020): a window bias of at most 6 % where EI falls fastest, against FE / CLT of 0.48-0.66. Not extraction.

**Controls: prismatic tubes and taper** (`tube_z*`, `taper_z4.7_s*`; same layups and circumferential discretization as the ring they repeat, clamp at one end and pure couple at the other, stations 1.6 m inside both ends):

| section of the ring at z m | taper per m | FE / CLT flap | FE / CLT edge | warping residual (middle) | base blade at that z (flap / edge) |
|---|---|---|---|---|---|
| 2.73 | 0 | 1.012-1.014 | 0.986-0.988 | 0.01 | 0.662 / 0.911 |
| 3.73 | 0 | 1.028-1.030 | 0.969-0.970 | 0.02 | 0.557 / 0.779 |
| 4.65 | 0 | 1.040-1.042 | 0.950-0.951 | 0.02 | 0.481 / 0.722 |
| 4.65 | +0.03 | 1.023-1.036 | 0.938-0.949 | 0.07 | |
| 4.65 | +0.06 | 0.970-1.022 | 0.903-0.940 | 0.15 | |
| 4.65 | -0.03 | 1.028-1.042 | 0.937-0.950 | 0.03 | |
| 4.65 | -0.06 | 0.976-1.052 | 0.889-0.958 | 0.04 | |

The shell FE carries the plane-cut CLT of these sections within 1-4 % (flap) / 1-5 % (edge) when the section is prismatic, so the CLT (the laminate A11, the mid-surface geometry, the material axes) and the shell element are consistent at the sections where the blade reads 0.48-0.66. An isotropic cone of 3-6 % per metre (read ad hoc from the principal extents of the mesh rings, not stored: the real section grows about 6 % / m along its major axis over 2.3-4.4 m and shrinks about 7-8 % / m along its minor axis over 4.4-7.8 m) reduces the ratio only to 0.97-1.02 flap and 0.89-0.95 edge, not to 0.5.

**Measured / not established.** Measured: (a) the clamp (position and warping restraint) does not set the 0-0.2 L deficit and relaxing it deepens it; (b) membership and extraction move it by at most 0.07 (membership at the neighbour station) and 6 % (window bias); the FE section is not softer than its CLT in a prismatic setting (tubes 1.01-1.04) nor under an isotropic taper of 3-6 % per metre (0.97-1.02). Not established: **what in the blade between z 1.5 and 7.1 m makes the FE section 0.48-0.66 of its CLT**: only the real variation along z reproduces it, and the ovalization of the section (1.6-3.5 against 0.07-0.24 in the tubes) accompanies it; the candidates left untested are the wall-thickness / layup taper (the 64 mm root build-up drops along z; a thickness-varying tube was not built), the anisotropic circle-to-airfoil transition (major axis growing, minor axis shrinking: the isotropic cone is not that), and the twist and the web start (z 6.3 m; no tube of a section with webs was built); no tube or loft of those was run because each needs a layup or a lofted section built outside the mesher. The integrated effect is still F1 of T19 (B0: 0-0.2 L carries the modal gap and LC1 / LC4); the T20 supports do not move it by more than the 0.1-3.9 % above. The per-station FE EI is read from the rigid-fit rotation of a distorting section; the integrated rotation of the tip under the pure couple against its CLT integral was not compared (the F1 chain of T19 is the integrated measure). Not run: a clamp that is an RBE3-type (area-averaged) constraint other than the rigid-body projections above; `ext2` (1 diameter); CalculiX on any variant; IEA-15 / IEA-22 counterparts.

### T22 IEA-3.4 root deficit candidates (S18)

Diagnosis only: no mesher, solver, criterion or band was changed, none of the models below is a production model, and the C4 verdict is not touched. Question (S18): which feature of the real root (wall / layup taper, circle-to-airfoil transition, twist, web start at 6.3 m) makes the shell FE flap EI 0.48-0.66 of the plane-cut CLT of its own mesh at z 2.7-7.1 m (T19 open item (i), T20 "not located")? Method: structured quad lofts hand-built from the cached raw arrays of the real mesh, each switching one feature of the real root on over a prismatic control, the same pure tip couple (uniform M, no shear), the same 49 stations, rigid-fit rotation and local quadratic window as T19 / T20, FE flap EI against the CLT of the *same* hand-built mesh. Tools `tools/l3xm_t22_root.py` (models, definitions in its docstring and `MODELS`), `tools/l3xm_t22_report.py` (tables), outputs `logs/l3xm/t22/` (untracked; `report.md` holds every table, `<f>/<model>.json` the numbers).

**Mesh configuration.** Real blade: as T19 / T20 (gmsh chord-scaled N20, AR 1, skin mid, the `width_m` yaml, 29 426 nodes, 30 209 elements, cache `065dda06aad3fc05`; root ring 62 nodes, edge 0.128 m; convergence evidence is the C2 study of the T19 section). Hand-built lofts: clamp at z = 0 (all 6 DOF of the root ring), couple at z = 17 m, circumferential grid of nc = 62 f nodes per ring (uniform in the windIO arc between the four web attach arcs, the same with and without webs), row height dz = 6.3 / (48 f) m (0.131 m at f = 1: aspect ~1, the web starts on a row boundary), f = 1 / 1.5 / 2 the refinements. Size without webs: 8 122 nodes / 8 060 elements (f = 1), 18 135 / 18 042 (f = 1.5), 32 240 / 32 116 (f = 2); with both webs from 6.3 m (`x4_all`, `x5`): 10 363 / 10 438, 23 055, 41 260 / 41 407. The hand-built `x4_all` rings reproduce the real contour at the same z: principal extents within 0.012 m at z 0.66-9.97 m (e.g. 3.053 / 2.465 against 3.051 / 2.477 m at 4.73 m, 3.925 / 1.791 against 3.929 / 1.787 m at 9.97 m), centroid within 0.075 m (0.638 / 0.144 against 0.618 / 0.141 at 7.09 m), principal angle within 2.1 deg at z >= 4.73 m (at z <= 2.76 m the section is near circular, extent ratio <= 1.04, and the angle is ill-defined). SLURM (dev, `--ntasks=2`, revision 02017bd7, all `rc=0`): real blade, pure flap couple, 11766511 (`--variant base --what pm`); build-only check of seven models, 11766547 (`--dry`); f = 1 and f = 1.5 of 14 models (`ctl c1_layup c2_shape c3_twist c3b_centre c4_web ctl74 c4b_web c4b_web0 x1_shape_layup x2_loft x3_loft_layup x4_all x5_shape_layup_web`) 11766548 and 11766555; `c2c_shape_centre x2_t4 x2_h` at f = 1 11766576; `c3c_lin c3d_quad` at f = 1 and f = 1.5 plus `c2c_shape_centre x2_t4 x2_h` at f = 1.5, job A 11766577; the straight-centre-line leans `l_x05 l_x10 l_x20 l_y10` at f = 1 and `l_x10 l_y10` at f = 1.5, job F 11766582; the in-plane diaphragm probe, job G 11766586; **f = 2 of `ctl c1_layup c2_shape c3b_centre c3_twist`, job B 11766593, and of `x2_loft x3_loft_layup x4_all`, job C 11766600** (`list_B.txt`, `list_C.txt`; B and C are the f = 2 convergence runs, 5 and 3 models, 8 of the 23 models). `list_D.txt` / `list_E.txt` (f = 2 of `c4_web ctl74 c4b_web x1_shape_layup x5_shape_layup_web c2c_shape_centre`) were never submitted. The `report.md` stored with the runs lists the f = 2 column as empty; it predates B and C, and the f = 2 values below are the lines of the B / C `.out` files, equal to the output of `tools/l3xm_t22_report.py` run on all JSONs (the other tables of that output are identical to the stored ones).

**Verdict.** (0) **The deficit is real flexibility of the blade, not a local extraction artefact**: the section rotation integrated between two stations (rigid-fit rotation about x, no curvature window) exceeds the CLT integral of M / EI by a factor 1.975 over z 2.67-7.09 m (equivalent EI 0.506) and 1.117 over 7.09-14.10 m. (1) **Excluded as the cause by measurement** (FE / CLT band mean 2.7-7.1 m within 0.03 of the prismatic control, which reads 1.04, the T20 tube reading): layup and wall taper alone, twist alone, shear-web start alone. (2) **What carries it is the non-prismatic geometry of the root**: the circle-to-airfoil shape change and the centre-line path of the section, each about 0.2 below the control, together 0.60 (the real loft 0.61, all features 0.62-0.63 against the real blade 0.553). (3) **Mechanism (interpretation, supported by the probe below)**: in-plane distortion (ovalization) of the unstiffened non-prismatic wall; with rigid in-plane diaphragms the deficit disappears. A plane-cut CLT and a beam reference (SONATA, BeamDyn) assume a rigid, undistorted section, so they do not carry it; T19 already recorded that CalculiX reads the same softness. (4) **Not attributed**: the real blade stays 0.066-0.080 below the all-features loft.

**(0) Integrated rotation, real blade** (job 11766511, N20 real mesh, pure flap couple; `report.md` section (0); FE / CLT = measured rotation increment over the integral of M / EI_CLT dz, equivalent EI ratio = its inverse):

| z from-to m | FE dtheta rad | CLT integral rad | FE / CLT | equivalent EI ratio |
|---|---|---|---|---|
| 0.58-3.66 | 5.798e-04 | 4.442e-04 | 1.305 | 0.766 |
| 3.66-7.09 | 1.818e-03 | 8.917e-04 | 2.039 | 0.490 |
| 2.67-7.09 | 2.081e-03 | 1.054e-03 | 1.975 | 0.506 |
| 0.58-14.10 | 6.037e-03 | 4.592e-03 | 1.315 | 0.761 |
| 7.09-14.10 | 3.639e-03 | 3.257e-03 | 1.117 | 0.895 |

The same quantity on the hand-built models (f = 1, z 2.67-7.09 m) is 0.960 for the control (equivalent EI 1.042, equal to its station reading), so the integral and the per-station EI are consistent on the real blade (0.506 against the band mean 0.553 and minimum 0.481) and on the models.

**Candidates, one by one** (FE / CLT flap, mean over the stations z 2.7-7.1 m, hand-built meshes; the three f columns are the refinement study, min, integrated equivalent EI over 2.67-7.09 m and the in-plane ovalization measure of T19 `section_distortion` at z 4.73 m are f = 1; `-` = not run at that f):

| model (what it switches over the prismatic control `ctl`) | f = 1 | f = 1.5 | f = 2 | min (f = 1) | integrated equiv. EI | ovalization z 4.73 m |
|---|---|---|---|---|---|---|
| real blade (N20 real mesh) | 0.553 | | | 0.481 | 0.506 | 2.84 |
| `ctl` (constant section of the ring at z 4.7 m) | 1.042 | 1.041 | 1.040 | 1.042 | 1.042 | 0.10 |
| `c1_layup` (real laminate of the nearest real skin element at every z) | 1.014 | 1.013 | 1.012 | 0.950 | 1.004 | 0.45 |
| `c3_twist` (yaml twist about the centroid) | 1.041 | 1.040 | 1.040 | 1.036 | 1.041 | 0.11 |
| `c4_web` (both webs from 6.3 m) | 1.041 | 1.040 | - | 1.041 | 1.038 | 0.11 |
| `c4b_web` (same on the z 7.4 m section; control `ctl74` 1.011 / 1.016) | 1.023 | 1.025 | - | 1.021 | 1.021 | 0.18 |
| `c4b_web0` (webs from z = 0) | 1.024 | 1.026 | - | 1.021 | 1.024 | 0.13 |
| `c2_shape` (real contour at every z, yaml twist removed, centre fixed) | 0.803 | 0.800 | 0.797 | 0.687 | 0.764 | 1.10 |
| `c3b_centre` (real centroid path c(z) - c(zr), section constant) | 0.815 | 0.813 | 0.813 | 0.783 | 0.808 | 1.29 |
| `l_x05` / `l_x10` / `l_x20` (straight centre line, dx/dz = 0.05 / 0.10 / 0.20) | 0.988 / 0.865 / 0.620 | - / 0.862 / - | - | 0.950 / 0.755 / 0.434 | 0.991 / 0.868 / 0.604 | 0.39 / 0.70 / 0.98 |
| `l_y10` (dy/dz = 0.10) | 0.883 | 0.878 | - | 0.745 | 0.872 | 0.33 |
| `c3c_lin` / `c3d_quad` (real centre line, linear / quadratic fit) | 0.825 / 0.870 | 0.822 / 0.868 | - | 0.691 / 0.744 | 0.828 / 0.878 | 0.73 / 0.64 |
| `c2c_shape_centre` (shape + centre path) | 0.604 | 0.599 | - | 0.497 | 0.559 | 2.11 |
| `x2_loft` (real loft: shape + twist + centre) | 0.613 | 0.609 | 0.606 | 0.508 | 0.569 | 1.96 |
| `x2_t4` (`x2_loft`, every ply thickness x 4) | 0.876 | 0.874 | - | 0.820 | 0.861 | 0.49 |
| `x2_h` (`x2_loft`, contour amplitude over the z 4.7 m section x 0.5) | 0.912 | 0.911 | - | 0.872 | 0.903 | 1.13 |
| `x1_shape_layup` (`c2_shape` + real layup) | 0.592 | 0.574 | - | 0.377 | 0.492 | 6.66 |
| `x5_shape_layup_web` (`x1` + webs from 6.3 m) | 0.802 | 0.807 | - | 0.719 | 0.747 | 1.79 |
| `x3_loft_layup` (`x2_loft` + real layup) | 0.669 | 0.647 | 0.646 | 0.580 | 0.579 | 1.96 |
| `x4_all` (`x3` + webs from 6.3 m: every feature) | 0.629 | 0.633 | 0.619 | 0.539 | 0.578 | 2.38 |

Per-station profile (f = 1.5; real blade first), z 2.67 / 3.66 / 4.73 / 5.53 / 7.09 / 8.58 m: real 0.662 / 0.557 / 0.481 / 0.498 / 0.566 / 0.866; `x2_loft` 0.751 / 0.625 / 0.534 / 0.482 / 0.652 / 0.865; `x4_all` 0.711 / 0.605 / 0.549 / 0.567 / 0.734 / 0.915.

**Convergence of the f study** (band mean of the table, max - min over the f that ran): `ctl`, `c3_twist` 0.001; `c1_layup`, `c3b_centre` 0.001-0.003; `c2_shape` 0.005; `c3c`, `c3d`, `l_x10`, `l_y10`, `x2_t4`, `x2_h` <= 0.005; `x2_loft` 0.008 (f = 2 0.606); `c4`, `c4b`, `c2c`, `x5` <= 0.005; **`x1_shape_layup` 0.018, `x3_loft_layup` 0.023, `x4_all` 0.014** (0.629 / 0.633 / 0.619: not monotone; f = 1.5 to 2 is 2.2 %). Those three are the models with the real layup on a non-prismatic wall; their band means are therefore known to about +-0.02, not to the 1 % of S4, and every reading below rests on differences of 0.1 or more. `l_x05` / `l_x20`, the min, the integrated EI and the ovalization measure are f = 1 only. Models with only one f marked `-` at f = 2 were not run there (D / E never submitted).

**Readings, each against the table** (measured unless marked):
- *Layup and wall taper alone (`c1_layup`)*: 1.012-1.014 against the control 1.040-1.042. The one place it moves is z 7.09 m (min 0.950 at f = 1 and 1.5, 0.934 at f = 2) and beyond the band (0.83-0.86 at z 9.88 m, outside the 2.7-7.1 m band). Excluded as the cause of the 2.7-7.1 m deficit; thickness x 4 on the loft raises 0.613 to 0.876 (`x2_t4`), so a thicker wall reduces the deficit, as a thin-wall distortion mechanism would.
- *Twist alone (`c3_twist`)*: 1.040-1.041; `x2_loft` 0.613 against `c2c_shape_centre` 0.604, twist adds nothing. Excluded.
- *Shear-web start alone (`c4_web`, `c4b_web`, `c4b_web0`)*: 1.041 (control 1.042), 1.023-1.026 (control `ctl74` 1.011-1.016), 1.024-1.026. Excluded as the cause in the prismatic setting. In the non-prismatic ones the web is not neutral: `x5` over `x1` raises 0.592 to 0.802 (+0.21) and `x4_all` over `x3_loft_layup` lowers 0.669 to 0.629 (-0.04); the interaction depends on the family and is not a monotone web effect.
- *Circle-to-airfoil shape change (`c2_shape`)*: 0.797-0.803, min 0.650-0.687 (f = 2 / f = 1). A pure shape change with a fixed centre line and no twist is enough to take the ratio 0.24 below the control.
- *Centre-line path (`c3b_centre`)*: 0.813-0.815 on a constant section: the sweep / pitch-axis path alone lowers it by 0.23. Straight leans of the same kind: `l_x05` / `l_x10` / `l_x20` 0.988 / 0.865 / 0.620 (the deficit grows with slope, 0.05 / 0.18 / 0.42 below the control), `l_y10` 0.883. This candidate was not in the S18 list; it is the one the real blade's centroid motion (about -0.6 m in x over 0.66-7.09 m) supplies.
- *Shape + centre (`c2c_shape_centre`)*: 0.599-0.604, min 0.471-0.497; the deficits of the two add roughly (0.239 + 0.227 against 0.438 measured). The real loft (`x2_loft`) 0.606-0.613, min 0.474-0.508; `x2_h` (half the contour excursion from the z 4.7 m section) 0.912, the deficit falls with the amplitude of the shape change.
- *All features (`x4_all`)*: 0.619-0.633, min 0.536-0.549, integrated equivalent EI 0.578. The real blade is at 0.553, min 0.481, integrated 0.506.

**Mechanism probe: rigid in-plane diaphragms** (job G 11766586, f = 1, `--diaphragm K`: on every K-th ring u_x, u_y restricted to an in-plane rigid motion, translation + rotation about z; a probe, not a candidate; FE / CLT flap band mean 2.7-7.1 m, min in parentheses):

| model | no diaphragm | K = 8 rows (1.05 m) | K = 4 rows (0.53 m) | K = 8 over the control with K = 8 |
|---|---|---|---|---|
| `ctl` | 1.042 (1.042) | 1.113 (1.112) | - | 1.000 |
| `c3b_centre` | 0.815 (0.783) | 1.107 (1.106) | - | 0.995 |
| `l_x10` | 0.865 (0.755) | 1.109 (1.108) | - | 0.997 |
| `x2_loft` | 0.613 (0.508) | 1.053 (1.021) | 1.132 (1.103) | 0.947 |
| `x4_all` | 0.629 (0.539) | 1.022 (0.966) | 1.098 (1.050) | 0.919 |

With the diaphragms the deficit goes: `c3b_centre` and `l_x10` read the control, `x2_loft` reads 1.053 (0.947 of the K = 8 control) and `x4_all` 1.022 (0.919) at K = 8, and 1.132 / 1.098 at K = 4 (no control run at K = 4). The diaphragm also stiffens the prismatic control itself (1.042 to 1.113), so the constraint is not neutral; the comparison is the last column. The ovalization measure (RMS in-plane displacement over the planar u_z amplitude, T19 `section_distortion`, flap couple, f = 1, z 2.67 / 4.73 / 7.09 m) is 0.15 / 0.10 / 0.07 in the control, 2.43 / 2.84 / 3.50 in the real blade and 1.73 / 1.96 / 2.54 in `x2_loft`; across the table, models with ratio >= 0.98 have <= 0.45 at 4.73 m and every model with ratio <= 0.87 has >= 0.64, but in between the order is not strict (`x2_t4` 0.876 with 0.49, `l_y10` 0.883 with 0.33), so it accompanies the deficit and does not rank it. **Interpretation**: the softness is the in-plane distortion of the unstiffened, non-prismatic shell wall under the bending couple (flattening / ovalization that a changing section and a moving centre line make larger than in a tube); it is outside what a plane-cut CLT or a beam 6x6 with a rigid section can carry, which is a modelling limit of the reference, not an error of the shell. The probe shows the diaphragms remove it; it does not show which physical stiffener (frames, a bulkhead at the root, the sandwich core) the real root has, nor that the CLT or SONATA are wrong where they assume none.

**Measured / not established.** Measured: the integrated rotation of the real blade is 1.975 times its CLT integral over 2.67-7.09 m; layup / wall taper, twist and web start each leave the prismatic control at 1.01-1.04; the shape change and the centre-line path each lower it by 0.2 and together by 0.44, in a hand-built loft whose rings match the real contour within 0.012 m; the diaphragms remove the loft's deficit; the band means of the three layup models carry +-0.02 of mesh sensitivity. Open: (i) **the remainder** between `x4_all` (0.619-0.633, integrated 0.578) and the real blade (0.553, 0.506), 0.066-0.080 in the ratio, 12-14 % of the real value, largest at z 7.09 m (0.715-0.734 against 0.566) next to the web start; not attributed (untested differences between the two: gmsh unstructured mesh against the structured loft, the web node construction of the loft that interpolates linearly between the attach nodes, the laminate lookup by nearest element, mid-surface offsets at the junctions). (ii) f = 2 exists for 8 of 23 models; for the web models, `x1`, `c2c` and the leans the refinement study stops at f = 1.5 (or f = 1). (iii) `x1` and `x3` at the f spread 0.018-0.023. (iv) The diaphragm probe is at f = 1 and K = 8 / 4 only; no physical stiffening was modelled; the mechanism is an interpretation. (v) IEA-15 / IEA-22 counterparts, CalculiX on a hand-built model and the effect of the ovalization on the integrated F1 of T19 were not run.

### IEA-3.4 vs criterion (feature document L9, criteria C1-C4 as written)

C3 is read as the parent reading in L9 (a quantity passes when the shell is within 5 % of at least one SONATA variant). No band is widened; a
failure is a finding. This subsection is not the cross-blade verdict (T11).

| criterion | result on IEA-3.4 | numbers |
|---|---|---|
| C1 solver (shell vs CCX, same mesh, <= 1 %, parked, rated, each S-2) | **passes** (12 of 12 pairs, plane-stress CCX, L36) | S-2 LC1 -0.441, LC2 -0.866, LC3 -0.705, LC4 -0.433 %; parked 1F +0.245, 1E +0.380, 2F +0.195, 2E +0.631 %; rated 1F +0.071, 1E +0.259, 2F +0.155, 2E +0.502 % (`N20/ccx_ps/job_logs/report_ccx.log`); max 0.866 % (LC2), the shell stiffer than CCX on all twelve. IEA-15 max 0.761 %, IEA-22 fails on rated 2E only (-1.220 %). 3D law (before L36): **fails on S-2 and on the modes**: S-2 LC1 +1.77, LC3 +1.52, LC4 +1.30 %, LC2 +0.52 %; parked 1F -1.033, 1E -1.856, 2E -1.443 % fail and 2F -0.731 % passes; rated 1E -1.889, 2E -1.520 % fail, 1F -0.973 and 2F -0.727 % pass (`N20/ccx/job_logs/report_ccx.log`); 5 of 8 modes and 3 of 4 S-2 cases exceed 1 %; IEA-15 max 0.57 %, IEA-22 rated 2E only |
| C2 mesh (< 1 % N20->N30, modal N15->N20) | passes for the shell on mass, modes, S-2, S-1 EI/EA/mass; **fails on torsion** (S-1 GJ band mean, S-7 ratio); CCX on N20 only | max modal N15->N20 -0.180 % (parked 2E), S-2 <= 0.234 % (LC1), S-1 band means <= 0.567 % (EI_flap, principal); GJ N20->N30 +2.21 / +2.43 %, N15->N20 -16.1 / -16.8 %; S-7 ratio +3.82 % (N20->N30) |
| C3 shell vs BD+SONATA within 5 % (mass, parked 1F/1E/2F/2E, LC2, LC3) | **fails on LC2**; the rest passes under the L9 reading | mass +1.22 / +1.96; 1F -4.29 / -4.88; 1E -3.60 / -3.03; 2F -2.13 / -2.84; 2E -4.22 / -3.55; LC3 +5.94 / +2.23 (above 5 % against SON-a, inside against SON-w: a pass only through one variant); **LC2 +29.79 / +29.74** |
| C3 sign-reported cases (LC1, LC4) | the shell deflects **more** than SONATA (softer) | LC1 +7.33 / +8.65; LC4 +4.35 / +4.32 (IEA-15: -5.93 / -5.62 and -9.11 / -9.31; IEA-22: -0.96 / -0.50 and -4.56 / -4.57) |
| C4 shell inside [min, max] of {deck, SON-a, SON-w, ED} | out on 8 of 9 quantities: parked 1F, 1E, 2F, 2E (below) and LC1, LC2, LC3, LC4 (above) | 1F 0.714799 Hz is 4.29 % below the lowest (SON-a 0.746859); 1E 0.942775 is 3.03 % below (SON-w 0.972274); 2F 2.189727 is 2.13 % below (SON-a 2.237348); 2E 2.909839 is 3.55 % below (SON-w 3.016893); LC1 1.3208 m is 7.33 % above the largest (SON-a 1.2306); LC2 58.1812 m is 29.74 % above (SON-w 44.8430); LC3 20.2946 m is 2.23 % above (SON-w 19.8515); LC4 5.2077 m is 4.32 % above (SON-w 4.9921). Inside: mass (14 250.6 kg in [13 977.0, 14 576.9]). IEA-15 out set: 2E, LC4; IEA-22: 1E, 2E, LC2. CCX does not enter C4 (defined on the shell) and changes nothing in the set; observation, recomputed with the plane-stress CCX of L36 (`N20/ccx_ps/iea34/N20/modal_ccx_parked/result.json`): CCX on the same mesh lies below the lowest of {deck, SON-a, SON-w} on all four parked modes (1F 0.713052 Hz, -4.53 % vs SON-a; 1E 0.939210, -3.40 % vs SON-w; 2F 2.185469, -2.32 % vs SON-a; 2E 2.891600, -4.15 % vs SON-w; vs the deck -5.80 / -5.34 / -3.76 / -6.09 %), and 0.2-0.6 % below the shell (shell vs CCX +0.245 / +0.380 / +0.195 / +0.631 %). With the 3D law (before L36) the numbers were 0.722260 / 0.960600 / 2.205842 / 2.952438 Hz, -3.29 / -1.20 / -1.41 / -2.14 % vs the lowest beam model (vs the deck -4.58 / -3.18 / -2.86 / -4.11 %) and the shell sat a further 0.7-1.9 % below CCX: the second half of that observation no longer holds, the first (CCX below the beam models) does |

Reading of C4 (interpretation): on IEA-3.4 every dynamic and every static quantity lies on the flexible side of the whole model range; the ED row does not
set any of these limits except the upper end of the three parked modes it has and the lower end of LC1, so removing ED does not change the out set
(1F, 1E, 2F, 2E, LC1-LC4 are out against the deck and the two SONATA variants alone). The CalculiX parked modes are also below all three beam models (C4 row), so the below-the-beam-models sign of the dynamic out set is shared by the S8R model (with plane stress CCX is 0.2-0.6 % below the shell; with the 3D law the shell was 0.7-1.9 % below CCX); that is an observation, not a diagnosis. The IEA-15 and IEA-22 out sets are {2E, LC4} and {1E, 2E, LC2}; the cross-blade
comparison is T11 and is not made here.

Findings (not criterion changes):

- LC2 is +31.33 % over the deck and +29.8 % over SONATA on the same yaml; in the T13 chain the EI-side ratio carries it, 96 % of the EB excess in 0.85-1 L (reading 4); T16 shows that ratio is mostly reference sampling and extraction (reading 8), not a shell section deficit. The deck is not
  the cause: SONATA agrees with the deck in flap EI over the same bands (reading 4), and the T10b open question (yaml or deck) is answered as "neither: the same-yaml
  beam analysis and the deck agree, the shell differs".
- The shell holds the same mass per band as SONATA (reading 5) where its flap EI is 0.63-0.82 of SONATA's; T16 (reading 8) attributes the 0.85-1 L part to reference sampling (0.738) and extraction (0.842) with the section itself in agreement (0.987), and the inboard 0-0.2 L part to the FE response (0.718 / 0.833); a layer-placement reading is excluded.
- Shell vs CCX with the plane-stress law (L36): <= 0.866 % on every S-2 case and mode, whole-field 0.47-2.5 % (reading 1); with the 3D law it was above 1 % on LC1, LC3, LC4 and five of the eight modes, with a whole-field difference of 2-3 %. T16 / T16b (reading 8): the cause was the through-thickness law of S8R on nu = 0.49 materials, not MITC4 vs S8R. The IEA-15 / IEA-22 level of solver agreement (S-2 and parked modes <= 0.9 %) now holds on this blade; the IEA-22 rated 2E gap (-1.220 %) has no counterpart here (rated 2E +0.502 %).
- The shell is softer than SONATA under LC1 and LC4 here (+7.3..+8.7 %, +4.3 %), opposite to IEA-15 and IEA-22.
- Torsion is not mesh-converged on this blade at N30 (L25): GJ, S-7 and the torsion rows are not compared; the cause is not investigated.
- ED LC1 -12.62 % vs the deck has the IEA-15 sign, not the IEA-22 one; the ED row is not a structural reference.
- CCX parked and rated modes, plane stress (11766024, 11766036; writer b573879d): 0.071-0.631 % below the shell on all eight modes, MAC >= 0.9999, and below all three beam models on the parked modes; C1 passes on all eight (reading 1). The previous 3D-law bullet (11765548, rev 7bacfb29) said "below the shell", but its table has CCX above the shell on all eight (shell vs CCX -0.727..-1.889 %): that wording was wrong; the 3D-law C1 failed on five of the eight modes.

Log-vs-file check (feature document, IEA-3.4 entries L23-L28, against the result files): every quoted number agrees with its file except wording: (a) L25 gives the shell
flap EI / deck as "0.54-0.81 at z 2.7-11.4 m": `N20/s2_attribution/result.json` reads 0.54-0.81 at z 2.7-7.1 and 11.4 m but 0.84 and 0.91 at z 8.6 and 9.9 m; (b) "0.24-0.9 beyond
z 51 m" reads 0.245-0.938 (z 52-62.5 m; 0.938 at z 56.5 m, 0.915 at 52.1 m). L27's "unit-load S-2" is right: the `table.md` rows are at the unit load, the scaled tips are in
`s2_tip_at_scaled_load_m` (the signed % are equal). `ed/RESULT.md` prints "n/a (T10c BD worker)" for the deck cells of parked modes and mass (stale; read from `report_bd/results.json`). The
`todo` entries of the IEA-3.4 `Blade` in `tools/l3xm_blade.py` (`bd_modes_parked`, `bd_mass_kg`, `sonata`) and the printed `[TODO iea34]` lines of `report_ccx.log` still say the BD and SONATA
runs do not exist: stale since T10c (the 11765548 `report_ccx.log` still prints them and `n/a` for the BD-deck columns of its modal tables). L32 (T16) against `logs/l3xm/iea34/t16/`: the chain 0.590 = 0.738 x 0.987 x 0.842 x 0.961 and every EB tip, the 5-8 % S8R / MITC4 flap EI gap (0.951 / 0.924), the CCX modal gaps and MAC agree with their files; three wordings differ: (a) "SONATA at 19 extra stations in 0.9-0.995 eta is 18-26 % lower" is not one range in `ei/table.md`: the per-station sampling factor reads +24.6 % (z 58.69 m), +9.7 % (59.50 m) and +2.2 % (57.60 m) above the interpolation and 0.770, 0.459, 0.199 below it at z 60.62, 61.59, 62.53 m (band mean 0.738 geometric, 0.824 arithmetic); (b) "CLT vs SONATA flap 0.97-1.17 for z >= 53" omits z 59.22 m, 0.471 (the cap / web end); (c) "chord 1.00 +- 0.01" has two outliers, 1.034 (z 5.97 m) and 1.054 (z 59.69 m); (d) "CCX S4/S3 100-145 % off" reads +98.6 .. +144.9 % from the shell; (e) "in both codes" for the 0-0.2 L softness is tabulated only as CCX / SON-a 0.809 / 0.883 (CCX / CLT is not).

L36 rerun against the feature document and the parent's read: every shell-vs-CCX value above is recomputed from the `result.json` files of `N20/ccx_ps/` and equals the `report_ccx.log` tables; the plane-stress S-2 LC1 / LC2 values -0.441 % (IEA-3.4), -0.068 / -0.337 % (IEA-22) and -0.003 / -0.761 % (IEA-15) equal L35's E3-soft numbers. One wording of L35 disagrees with the files: "under E3-soft every measured pair is within C1's 1 %, all with CCX slightly stiffer" - the S-2 shell/CCX values are negative on every case of every blade, i.e. the CCX tip is the larger one and CCX is the slightly more flexible model (the shell is stiffer; consistent with L33's remainder). The `report_ccx.log` modal tables print `n/a` in the BD-deck columns (stale TODO); the deck percentages above are computed here. The 3D-law LC4 reaction balance prints `-9.5e-4` in this document before L36 while its log reads `+9.515e-04` (sign of the previous text); the plane-stress log reads `+9.531e-04`.

L5 one-way rows are not available for IEA-3.4.

## Cross-blade verdict (T11, criterion C1-C4 of L9)

Criterion as approved in feature document L9 (S7) before any IEA-22 number, applied as written; C3 with the parent reading of L9 (a quantity passes when the shell is within 5 % of at least one SONATA variant, so a pass can rest on one variant). No band is widened or reinterpreted. Every number is on the N20 chord-scaled mesh of its blade section (AGENTS.md rule 9; mesh, convergence and job evidence in those sections); IEA-3.4 torsion (S-1 GJ, S-7) is not converged and enters no comparison. **C1 uses the plane-stress CalculiX reference (L36-L39).** That reference was adopted after the IEA-3.4 3D-law failure, by user decision (L36), because CalculiX's 3D law is not the shell's constitutive model on nu = 0.49 materials (T16b, L33); it did not tighten every pair (IEA-15 max 0.568 -> 0.761 %). The 3D-law C1 results stay in the blade sections: IEA-15 pass (max 0.568 %), IEA-22 fails on rated 2E (-1.317 %), IEA-3.4 fails (5 of 8 modes, 3 of 4 S-2 cases; max 1.889 %).

| criterion | IEA-15 | IEA-22 | IEA-3.4 |
|---|---|---|---|
| C1 shell vs CCX, same mesh, <= 1 % (plane-stress CCX) | **pass**: max 0.761 % (S-2 LC2); parked <= 0.142 %, rated <= 0.270 % | **fail**: rated 2E -1.220 %; every other pair <= 0.337 % (parked <= 0.051 %, rated 1F/1E/2F <= 0.242 %) | **pass** (12 of 12): max 0.866 % (S-2 LC2); parked <= 0.631 %, rated <= 0.502 % |
| C2 shell mesh < 1 % (N20->N30; modal N15->N20) | **pass** (N15-N30, `odd/tasks/gmsh-chord-scaled-mesh.md`; CCX on N20 only) | **pass**: modal <= 0.293 %, S-2 <= 0.284 %, S-1 <= 0.353 %, S-7 -0.319 % (CCX N20 only) | **fail on torsion only**: S-1 GJ N20->N30 +2.21 / +2.43 %, N15->N20 -16.1 / -16.8 %; S-7 +3.82 %. Pass for mass, modes <= 0.180 %, S-2 <= 0.234 %, S-1 EI/EA <= 0.567 % |
| C3 shell vs BD+SONATA <= 5 % (mass, parked modes, LC2, LC3), SON-a / SON-w | **pass**: mass +1.94 / +2.26, 1F +3.09 / +3.06, 1E +0.68 / +0.85, 2F -0.66 / -0.14, 2E -1.08 / -0.51, LC2 +0.16 / -0.13, LC3 -4.82 / -6.25 (SON-a only) | **fail on LC2: +7.49 / +7.49**; rest pass: mass +1.11 / +1.36, modes -1.98..+0.29, LC3 -3.50 / -4.05 | **fail on LC2: +29.79 / +29.74**; rest pass: mass +1.22 / +1.96, modes -4.88..-2.13 (1F -4.29 / -4.88), LC3 +5.94 / +2.23 (SON-w only) |
| C3 sign-reported, LC1 / LC4 (SON-a / SON-w) | shell **stiffer**: LC1 -5.93 / -5.62, LC4 -9.11 / -9.31 | shell **stiffer**: LC1 -0.96 / -0.50, LC4 -4.56 / -4.57 | shell **softer**: LC1 +7.33 / +8.65, LC4 +4.35 / +4.32 |
| C4 shell inside [min, max] of {deck, SON-a, SON-w, ED} | **2 of 9 out**: 2E below (-0.51 % vs SON-w, lowest), LC4 below (-5.23 % vs deck, lowest) | **3 of 9 out**: 1E below (-1.95 %), 2E below (-1.42 %), LC2 above (+7.49 %) | **8 of 9 out**: 1F -4.29, 1E -3.03, 2F -2.13, 2E -3.55 % (below); LC1 +7.33, LC2 +29.74, LC3 +2.23, LC4 +4.32 % (above); mass inside |
| *Sensitivity, not the criterion (T19, T21):* C3 / C4 with SON-a run at 40 stations (son40) added to the beam set | not run (no 40-station SONATA) | not run (SONATA exists at the deck stations only) | C3 vs son40: 1F -3.62, 1E -3.07, 2F -0.86, 2E -3.16, LC3 +3.77 (pass); **LC2 +14.14 (fail)**; LC1 +5.87, LC4 +3.32 (softer). C4: **same 8 of 9 out, same signs**; distance to the range 1F -3.62, 2F -0.86, 2E -3.16, LC1 +5.87, LC2 +14.14, LC4 +3.32 % (son40 sets the limit), 1E -3.03, LC3 +2.23 % (SON-w 21 st still sets it); mass not recomputed |

Sources: C1 `ccx_ps/job_logs/report_ccx.log` of each blade and the L36 top table; C2, C3, C4 the "vs criterion" subsections (IEA-22, IEA-3.4) and the IEA-15 tables above (IEA-15 C4 distances computed here from the shell-vs-SONATA and shell-vs-deck columns).

**Verdict, per blade (S7 as rewritten by feature document L48: "extrapolable" = the same method, applied to each blade against its own reference models, puts aeroelast close to the reference on every blade; the blades are not compared with each other).** Tests C1-C3 of L9, bands unchanged:

| blade | C1 vs CalculiX same mesh (<= 1 %) | C2 mesh (< 1 %) | C3 vs BeamDyn + SONATA (<= 5 %) | validated on this blade? |
|---|---|---|---|---|
| IEA-15 | pass (max 0.761 %) | pass | pass (LC3 inside 5 % of SON-a only) | **yes** |
| IEA-22 | 11 of 12 pairs; rated 2E -1.220 % fails | pass | pass except **LC2 +7.49 %** | **no**: one rated edge mode vs CalculiX, LC2 vs the beams |
| IEA-3.4 | pass (max 0.866 %) | pass except torsion (not compared) | pass except **LC2 +29.79 %** (+14.14 % against SON-a at 40 stations, T21); modes -2.1..-4.9 % pass, LC3 inside 5 % of SON-w only (+3.77 % vs SON-a at 40 stations) | **no**: LC2 vs the beams |

Reading: **against the same-physics reference (CalculiX shell on the same mesh) aeroelast is validated on all three blades** (<= 0.866 % on every S-2 case and every parked mode, 11 of 12 rated modes, 35 of 36 pairs overall; the exception is the IEA-22 rated 2E, a centrifugal K_G difference, T14). **Against the beam references it passes on mass, the four parked modes and LC3 on all three blades, and fails on LC2 (tip flap load) on IEA-22 and IEA-3.4.** The LC2 gap is not a shell section deficit: it is the tip-region term of the shell over any beam (+8-10 % on all three blades, CalculiX reproduces it, T12), the beam-reference station sampling at the tip (T16, T19 R1: +13.7 % on IEA-3.4) and, on IEA-3.4, the root section distortion of the non-prismatic loft that a rigid-section beam cannot carry (T22). Those are limits of the beam references for this quantity, which is a finding, not a pass: C3 is not reinterpreted. The per-blade C4 range check stays as information (out sets: IEA-15 {2E, LC4}, IEA-22 {1E, 2E, LC2}, IEA-3.4 {1F, 1E, 2F, 2E, LC1-LC4}).

History: the T11 verdict (L40) read "extrapolable" as C4 of L9 ("the same quantities out, with the same sign, on every blade") and found it NOT MET: only 2E below is common and LC4 changes sign. L48 withdrew that cross-blade definition; the comparison is kept below because the blade-to-blade observations remain true.

**T19 update (S16, L43; numbers `logs/l3xm/t19/bd/report/table.md`, rows "BD SON-a (21 st, recorded)", "son40" and "TOTAL son40 -> shell FE"; same N20 mesh, cache `065dda06aad3fc05`).** The verdict above is unchanged and is still read on the criterion as written: the 21-station references of every blade. T19 measured on IEA-3.4 what part of the gap the beam reference itself carries, by running SON-a at 40 stations (the deck 21 plus 19 at eta 0.02-0.13 and 0.875-0.995). That reference reduces every IEA-3.4 distance and removes none: the C4 out set keeps its eight members and their signs (sensitivity row of the table), LC2 still fails C3 (+29.79 -> +14.14 %), and LC3 passes C3 against SON-a too (+5.94 -> +3.77 %), so the IEA-3.4 LC3 pass no longer rests on one variant. The reading is not used for the verdict because it exists on one blade only (IEA-15 has no 40-station SONATA, and IEA-22 SONATA exists at the deck stations only): mixing reference constructions across blades would compare unlike numbers. What T19 adds to the verdict: on IEA-3.4 the shell-below-beam modal gap is **not** input (the mesh's plane-cut CLT EI read by BeamDyn moves the modes up by 1.9-3.3 %) and **not** reference sampling (40 stations narrow it by 0.5-1.3 points); it is the shell FE response beyond its own section (F1: modes -3.4..-6.2 %, tips +6.9..+16.1 %), located in 0-0.2 L for the modes and for LC1 / LC4 (B0) and in 0.85-1 L for LC2 (B2, extraction and tip sampling). The torsion non-convergence does not bear on any compared quantity (GJ x 0.584 moves the modes <= 0.36 %, LC1 / LC2 / LC4 <= 0.05 %, LC3 +1.43 %). The cause of the 0-0.2 L deficit (FE flap EI 0.48-0.66 of its own CLT at z 2.7-7.1 m) is not established and is the subject of T20 (S17).

Common to the three blades (interpretation marked as such):
- **Tip-region term of the shell over its own EB beam**: LC2 FE / EB(shell EI) = +10.2 % IEA-15, +8.6 % IEA-22, +8.1 % IEA-3.4 (T12, L17; IEA-3.4 reading 4, `lc2_profile`); same place (outer 15 % of the span, 95-101 % of the shear), same sign; CalculiX reproduces it (IEA-22 113.987 vs 113.604 m). Interpretation: a shell kinematics effect of a ring load on a vanishing section that a BeamDyn nodal load lacks; it is inside every shell-vs-beam LC2/LC3 number.
- **LC2 shell vs SONATA is a sum of three terms with blade-dependent signs** (T13, L21; shell/EB x EB-shell/EB-SONATA x EB-SONATA/BD-SONATA): IEA-15 +10.15 / -5.47 / -3.81 = +0.16 %; IEA-22 +8.61 / +0.73 / -1.75 = +7.49 %; IEA-3.4 +8.11 / +33.49 / -10.07 = +29.79 %. The IEA-15 pass is a compensation (L21), not evidence of agreement (interpretation).
- **ED is not a structural reference** (mode-shape limited): ED vs deck LC1 -12.58 % / +8.66 % / -12.62 %; ED vs its own EB beam 4.75 % stiffer / 11.4 % more flexible / 5.38 % stiffer; IEA-22 ED 2F +214 % is a polynomial artefact (IEA-22 reading 2, IEA-3.4 reading 2). Removing ED leaves the C4 out sets unchanged on IEA-22 and IEA-3.4.
- **Beam-reference station sampling at the tip** (T16, L32): BeamDyn sits above its own EB beam by 3.5 % (IEA-15), 1.66 % (IEA-22), 5.2 % (IEA-3.4 native stations), and the shell stations stop short of the tip, costing the EB reference 0.30 / 0.09 / 5.2 % (IEA-3.4 reading 4). On IEA-3.4 it explains most of the 0.85-1 L flap-EI ratio (0.590 = sampling 0.738 x section 0.987 x extraction 0.842 x FE response 0.961) and ~14-18 points of the +30 % LC2 (EB estimate; T19 measured it in BeamDyn: SON-a 21 -> 40 stations moves LC2 by +13.70 %, the modes by -0.5..-1.3 %); on IEA-22 the tip collapse is also mostly sampling (0.475 of 0.642) but not separable (SONATA exists only at the deck stations).

Blade-specific:
- **IEA-3.4 3D-law CCX gap, resolved by plane stress**: CCX S-2 +0.52..+1.77 % and modes 0.7-1.9 % off the shell with the 3D law came from S8R's through-thickness law on nu = 0.49 materials (T16b, L33: E3 x 1e-3 closes LC1 +1.769 -> -0.441 %; non-core only -0.046 %). IEA-15/22 carry almost no such material, so the law moves their max pair by <= 0.4 points (T17, L35; L39 table). Remainder: the shell is 0.44 % stiffer than plane-stress CCX on LC1, untested.
- **IEA-22 rated 2E -1.220 %** (IEA-15 -0.270 %, IEA-3.4 +0.502 %): a centrifugal-stiffening K_G-type difference specific to edge modes under rotation (T14, L21: CCX 2.2x the shell K_G on IEA-22, 1.6x on IEA-15; removing K_SP closes ~23 %); plane stress moves it by 0.097 points, so the through-thickness part of the interpretation is excluded; the K_G / rotary-inertia variant was not run (IEA-22 reading 1).
- **Shell vs SONATA under LC1/LC4**: stiffer by 0.5-9.3 % (IEA-15, IEA-22), softer by 4.3-8.7 % (IEA-3.4). IEA-3.4's inboard 0-0.2 L FE section is softer than the CLT of its own mesh (FE response 0.718 / 0.833, T16 `ei`), a candidate for the sign; T19 tested it on IEA-3.4: BeamDyn carrying the shell S-1 EI in 0-0.2 L only moves LC1 by +10.22 % and LC4 by +5.82 % (B0), so the IEA-3.4 LC1 / LC4 softness is born there (measured on IEA-3.4 only; not attributed on IEA-15/22: T13 shows shell/SON-a flap EI 1.144 / 1.068 in 0.2-0.85 L on IEA-15).
- **Frequencies vs SONATA**: 1F +3.09 % (IEA-15), +0.01 % (IEA-22), -4.29 % (IEA-3.4); IEA-3.4 1F vs SON-w -4.88 % is 0.12 points inside the 5 % band. Not attributed.

Open items that limit the verdict:
- IEA-3.4 torsion (S-1 GJ, S-7) not converged at N30 (L25), cause not investigated: C2 fails there and no torsion comparison exists for that blade; T19 measured that it does not bear on the compared quantities (GJ x 0.584: modes <= 0.36 %, LC3 +1.43 %, other tips <= 0.05 %); IEA-22 S-7 reads +18.51 % against the 5 % test tolerance (outside C1-C4, band inherited from IEA-15).
- Whole-field shell/CCX differences (1.4-2.7 %: IEA-15 LC2, IEA-3.4 LC2-LC4) exceed the tip gaps (<= 0.87 %) and are not located; CCX exists on N20 only on all blades (no N30, so the 0.44 % IEA-3.4 remainder is untested).
- T16 `ei_fields` (S8R 5-8 % stiffer than MITC4 in flap EI over 0-0.2 L on IEA-3.4) was derived on 3D-law fields and not redone on plane stress.
- IEA-15 LC2 shell/CCX -0.761 % (largest S-2 pair, grew from 0.568 % under plane stress) is inside C1 but unexamined; IEA-22 rated 2E K_G variant not run.
- C3 is read as "within 5 % of at least one variant" (parent reading, L9): under "both variants" IEA-15 LC3 (-6.25 % vs SON-w) and IEA-3.4 LC3 (+5.94 % vs SON-a) would also fail.
- IEA-3.4 0-0.2 L: FE flap EI 0.48-0.66 of the CLT of its own mesh at z 2.7-7.1 m (T19 F1 / B0), cause not established (root clamp end effect and the multi-z rings of z 4.0 / 6.0 m are untested candidates; T20, S17); T19 F2 (the beam with the shell's EI and mass still 2.0-2.3 % off on three modes, 3.4-4.3 % on the tips) not attributed; the IEA-15 / IEA-22 counterparts of the T19 ladder (R1, F1, B0-B2) were not run.
- No beam reference exists for rated modes (BeamDyn rotating modal fails, ED rated not run) and L5 one-way rows are IEA-15 only and pre-fix; IEA-22 SONATA station 0.034483 is interpolated (effect unmeasured).
