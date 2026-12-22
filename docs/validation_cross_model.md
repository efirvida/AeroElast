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
No band is widened; a failure is a finding. This subsection is not the cross-blade verdict (T11). **[2026-12-21: every SONATA number of this subsection is a `cutoff_style` 2 number, kept as written (history, style 2); style 0 beside it in the section "Style-0 SONATA addendum" at the end of this document.]**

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

### T23 IEA-3.4 torsion mesh convergence (S20)

Diagnosis only: no production code, mesher, solver, criterion or band was changed, and none of the models below (rigid in-plane diaphragms) is a production model. Question (S20, L50: "sin eso ningun resultado de 3.4 seria confiable"): why does the IEA-3.4 shell torsion (S-1 GJ band mean -16 % N15->N20 / +2.2 % N20->N30, S-7 ratio 1.688 / 1.712 / 1.778, lowest torsion-family "mixed" mode 5.7497 / 5.6794 / 5.5452 Hz) not converge while modes 1-4, S-2 and EI / EA do (<= 0.6 %), is it the response or the extraction, where does it live, what is the cause, and does the cause reach the compared quantities. Method: the S-7 tip-torque solve of the test (1000 N.m wall shear flow at the tip ring about its own normal, clamped root, called unchanged) re-run on N15 / N20 / N30 and on a new N40, with readings that need no station fit next to the S-7 one, the same displacement field read by four section-rotation estimators for S-1, the membrane strain of every element, the Bredt twist rate of the mesh's own walls, and rigid in-plane diaphragms as a mechanism probe. Tools `tools/l3xm_t23_torsion.py` (solve and readings), `tools/l3xm_t23_s1gj.py` (S-1 GJ, four estimators), `tools/l3xm_t23_diaphragm.py` (diaphragm probe), `tools/l3xm_t23_report.py` (every table below; `logs/l3xm/t23/report.md`, `report.json`), `tools/l3xm_t23_probe.py` (API read); outputs `logs/l3xm/t23/` (untracked; `N<N>/result.json`, `fields.npz`, `elements.npz`, `N<N>/s1gj/`, `N<N>/diaphragm/`, `xm/`, `mq/`, `jobs/`).

**Mesh configuration (rule 9).** Every number of this section is on gmsh chord-scaled meshes of the `width_m` yaml (`tests/IEA34/reference/derived/IEA-3.4-130-RWT_tewidth_m.yaml`), AR 1, `min_band` 2 / 1.0, eta (0, 1), skin on the mid-surface, `V2_BLADE_CHORD_DIVISIONS` = N: N15 16 765 nodes / 17 382 elements (cache `0a951bc2ccd681d9`), N20 29 426 / 30 209 (`065dda06aad3fc05`), N30 66 173 / 67 351 (`92f70fd3daf51a6f`), **N40 115 285 / 116 856 (`8491fdc843d5a03e`), new here**. N40 passes the quality gate (`logs/l3xm/t23/mq/iea34/N40/mesh_quality/result.json`, job 11766719): max aspect ratio 5.06, min corner angle 11.4 deg, max quad angle 147.3 deg, 0 violations, 196 triangles. The torsion tool reproduces the stored T10b S-7 ratios (1.6877, 1.7123, 1.7777) to the digit shown, and the diaphragm tool's base solve reproduces W of the torsion tool to 1.4e-13 (N20) and 1.8e-13 (N30). The mesh cache keys of N15 / N20 differ from the T10b ones by the T15 digest (arrays identical, L25). All numbers compared with each other (N15-N40 columns) come from these four meshes. SLURM (the jobs listed are the ones whose output is used, all `rc=0`; `sequana_cpu_dev` for N15 / N20, the N30 torsion and S-1 jobs, `sequana_cpu` for the other N30 and the N40 jobs; `--ntasks=1` unless stated; N40 needs 12 tasks: the first N40 torsion attempt at 1 task was OOM-killed, 11766733, as was S-1 N30 at 1 task, 11766740; also failed or cancelled and re-run: S-1 N40 11766739 (read the torsion result before it existed), zone-variant jobs 11766751 / 11766757 / 11766758 (zone names mis-parsed, fixed), 11766735 and the first modal / S-2 N40 submission 11766755 / 11766756 / 11766785 (argument order)): probe 11766662; torsion N20 11766673, N15 11766681, N30 11766685, N40 11766738 (12 tasks, 1328 s); S-1 GJ N20 11766708, N15 11766717, N30 11766759 (8 tasks), N40 11766783 (12 tasks); diaphragm N20 11766731, N15 11766737, N30 11766734, zone variants N20 11766776, N15 11766781, N30 11766782, N40 11766784 (12 tasks); N40 mesh quality 11766719; N40 parked modes 11766791 and S-2 11766792 (16 tasks). Tree revision d0004a13 plus the untracked T23 tools.

**Verdict.** (1) **S-1 GJ is extraction; the S-7 ratio and the torsion modes are the response itself, through a small inboard part of it.** The S-7 ratio's N-dependence is **response**, not extraction: the production rings read the dense-ring profile of their own solve to 0.04-0.07 % mean (0.25-0.49 % max), swapping the ring z set of one N for another's changes the band mean by <= 0.2 %, and the same z set (that of N15) read on the four profiles gives 1.687 / 1.715 / 1.776 / 1.766 (N15 / N20 / N30 / N40): the mean follows the mesh, not the sampling. The S-1 GJ non-convergence and its scatter (0.27-6.5 of the deck) are **extraction**: on one displacement field the S-1 box-node rigid fit gives -16.1 % N15->N20 and +2.2 % / +1.1 % afterwards (band std 1.08 / 0.35 / 0.43 / 0.46), while the same field read with the all-node rigid fit, the affine fit of the BEM rotation and the skin-weighted production ring gives -0.9 / -0.9 / -0.6 % N15->N20 and <= 2.1 % afterwards. The response itself, read without any station fit, **converges**: W = 1/2 f.u 80.067 / 79.702 / 79.422 / 79.359 J (-0.455, -0.352, -0.079 %), the twist increment over the S-7 band 12.6-53.5 m +/-0.56 % (-0.156 / +0.558 / -0.068 %), the lowest torsion-family mode 5.7497 / 5.6794 / 5.5452 / 5.5542 Hz (N30->N40 +0.16 %). The membrane strain energy of the S-7 band is not a convergent measure here (+1.7 / +4.2 / +1.5 %: it contains the hoop-strain energy of the distortion and of the local concentrations below); the twist increment is. What does not converge, until N40, is the **small twist accumulated inboard of the band** (theta at z = 12.6 m +2.2 / +6.1 / -1.5 %, at 20 m +2.6 / +5.5 / -1.0 %, at 30 m +1.5 / +2.4 / +0.2 %; 0.62e-5 rad in the deck against 2.4-2.6e-5 in the shell, 1.2 % of the 53.5 m twist), which the S-7 mean over equally weighted rings amplifies: the non-monotone sequence 1.688 / 1.712 / 1.778 / **1.766** (N30->N40 -0.63 %) is the mean over 17 rings, nearly all of whose weight sits where the deck twist is smallest. (2) **Where**: the N-dependence lives along the span at 6-25 m (0.1-0.4 L); there the FE twist rate is 2.3-9 times the Bredt rate of the mesh's own walls at 2-12.6 m (e.g. 4-6 m 1.76 against 0.24e-6 rad/m, deck 0.28) and 1.5-2.1 times at 12.6-20 m (12.6-16 m 5.2 against 2.5, deck 2.3), falling to 1.1-1.3 at 20-30 m and 1.0-1.1 at 30-45 m, where every band is also N-stable within 1.6 %; around the section it is a **hoop (circumferential) strain** in the thick aft panels: the area-weighted rms circumferential strain is as large as the shear strain at 16-20 m (4.2 against 4.2e-6) and moves +7-8 % N15->N20 where shear moves <= 0.1 %. (3) **Cause**: **in-plane distortion of the unstiffened non-prismatic wall under torsion** (the mechanism T22 found for flexure), confirmed by the diaphragm probe: with rigid in-plane diaphragms every 1 m at 2-62 m the S-7 band mean is 1.032 / 1.031 / 1.045 / 1.044 against 1.688-1.777 without them, and the inboard twist (diaphragms at 2-30 m) is 0.585 / 0.579 / 0.593 / 0.594e-5 rad at 12.6 m against the deck 0.617e-5 and the shell's own 2.38-2.58e-5; its N-spread over N15-N40 falls from 9.5 % to 2.3 % at z = 13 m, 8.2 % to 1.4 % at 20 m, 4.3 % to 1.1 % at 30 m. **Excluded by measurement**: element quality (N20 and N30 have the same min angle, 15.3 deg, and N30 the lower max aspect ratio, 3.78 against 5.13, yet N20->N30 is the largest step; no free edge in 9-13 m at any N and no triangle in 9-12.6 m at N20 / N30), the property resolution (gelcoat-only area share 5.08 / 5.10 / 5.12 % at 30-53.5 m and 0 below 30 m, mean 1/A66 within 0.1 % at 13-53.5 m, Bredt in-band twist increment -0.35 / -0.74 / -0.10 %, so no thin or soft layer is resolved differently per N), the ring sampling and multi-z rings (above), the estimator weights (equal-weight and skin-weight readings of theta at 30 m differ <= 0.9 percentage points in trend). **Not identified**: why the distortion twist (base minus diaphragms, 1.89 / 1.96 / 2.13 / 2.08e-5 rad at 13 m) rises +3.6 / +8.3 % to N30 and falls -2.0 % at N40, and the mechanism of a separate local strain concentration at the aft thickness step (below). (4) **Bearing**: the non-converging quantities (the inboard twist offset, the box-fit GJ, the local strain concentration) are not inputs of any compared number, and the compared ones were measured directly on the same meshes: parked 1F / 1E / 2F / 2E move <= 0.30 % N15->N30 and the N40 values are 0.714 / 0.942 / 2.187 / 2.904 Hz (N30->N40 +0.02 / +0.01 / -0.02 / +0.09 %); S-2 LC1-LC4 <= 0.23 % N20->N30 and -0.013 / +0.069 / +0.069 / +0.002 % N30->N40. The S-7 ratio on N40 is 1.766, +76.6 % against the +/-5 % band as on N20 (1.712, +71.2 %): **a mesh on which torsion converges does not change the torsion verdict**; the shell is softer than the deck in torsion because of section distortion, which a rigid-section beam cannot carry.

**Global measures (fit-free) and the S-7 reading** (M = 1000 N.m; `report.md` sections 1-2; % columns are consecutive-N changes):

| quantity | N15 | N20 | N30 | N40 | N15->N20 | N20->N30 | N30->N40 |
|---|---|---|---|---|---|---|---|
| W = 1/2 f.u [J] | 80.067 | 79.702 | 79.422 | 79.359 | -0.455 | -0.352 | -0.079 |
| membrane strain energy, 0.95-1.0 L [J] (95 % of W) | 79.807 | 79.565 | 79.302 | 79.277 | -0.304 | -0.331 | -0.031 |
| membrane strain energy, 0.2-0.85 L [J] (1.4 % of W) | 1.1082 | 1.1276 | 1.1751 | 1.1928 | +1.749 | +4.214 | +1.504 |
| tip-ring rotation, skin weights [deg] | 10.030 | 10.027 | 9.982 | 9.985 | -0.033 | -0.444 | +0.033 |
| twist increment 12.6-53.5 m, FE [1e-5 rad] (deck 144.45) | 201.83 | 201.52 | 202.64 | 202.50 | -0.156 | +0.558 | -0.068 |
| theta at 12.6 m [1e-5 rad] (deck 0.617) | 2.382 | 2.434 | 2.582 | 2.544 | +2.165 | +6.101 | -1.489 |
| theta at 20 m [1e-5 rad] (deck 3.548) | 7.836 | 8.041 | 8.483 | 8.399 | +2.612 | +5.498 | -0.995 |
| theta at 30 m [1e-5 rad] (deck 14.89) | 21.85 | 22.17 | 22.71 | 22.67 | +1.453 | +2.445 | -0.185 |
| theta at 53.5 m [1e-5 rad] (deck 144.33) | 203.08 | 202.73 | 204.03 | 203.87 | -0.170 | +0.638 | -0.078 |
| S-7 ratio, 27 production rings, 0.2-0.85 L | 1.6877 | 1.7123 | 1.7777 | 1.7664 | +1.461 | +3.816 | -0.632 |
| S-7 mean on all section rings (419 / 547 / 835 / 1114 rings) | 1.6029 | 1.5987 | 1.6506 | 1.6460 | -0.262 | +3.251 | -0.278 |
| lowest torsion-family mode, parked [Hz] | 5.7497 | 5.6794 | 5.5452 | 5.5542 | -1.223 | -2.359 | +0.162 |

W is **not** a mid-span torsion measure on this blade: 95.3 % of the membrane energy sits in 0.95-1.0 L, whose shell is gelcoat-only (1.5 mm, A66 9.4e6 N/m) over the whole arc, and the tip twist of 10 deg under 1000 N.m is made there (the deck reads 46 deg at its razor-tip station), so W and the tip rotation converge while the band does not have to. The in-band increment, FE / deck 1.397 / 1.395 / 1.403 / 1.402, and FE / Bredt of the mesh's own walls 1.164 / 1.167 / 1.182 / 1.182, are the mid-span torsion measures; the Bredt walls are themselves 1.200 / 1.196 / 1.187 / 1.186 times the deck's twist (input difference, N-stable). The lowest "mixed" mode of N40 is labelled `local` by the classifier (the next two, 5.717 and 6.056 Hz, are `mixed`: N30 5.766 and 6.080, -0.85 / -0.40 %).

**S-7 is response, not sampling** (`report.md` section 6; mean of theta_FE / theta_deck over 0.2-0.85 L; row = mesh whose profile is read, column = mesh whose 17 production-ring z are used):

| profile \ z set | N15 | N20 | N30 | N40 | 17 uniform z | 400 uniform z |
|---|---|---|---|---|---|---|
| N15 | 1.6874 | 1.6845 | 1.6883 | 1.6887 | 1.7758 | 1.7200 |
| N20 | 1.7151 | 1.7120 | 1.7156 | 1.7161 | 1.8030 | 1.7474 |
| N30 | 1.7760 | 1.7730 | 1.7770 | 1.7776 | 1.8713 | 1.8118 |
| N40 | 1.7655 | 1.7619 | 1.7662 | 1.7669 | 1.8565 | 1.7981 |

The production-ring z of the four meshes agree to 0.2 m (14.3, 16.7, 19.1, 21.5, 23.9, 26.2, 28.7, 31.1, 33.4, 35.9, 38.2, 40.6, 43.0, 45.4, 47.7, 50.1, 52.5 m at N30), so the column spread (the sampling) is <= 0.2 % and the row spread (the mesh) 5 %. The ring-uniform mean over all section rings (-0.26 / +3.25 / -0.28 %) moves like the 27-ring one from N20 on.

**S-1 GJ is extraction** (`l3xm_t23_s1gj.py`, same mesh, torque and stations as the stored S-1, `box` reproduces the stored GJ to 0.0e+00; band 0.2-0.85 L, 29 stations, GJ / deck):

| estimator on one displacement field | statistic | N15 | N20 | N30 | N40 | N15->N20 [%] | N20->N30 [%] | N30->N40 [%] |
|---|---|---|---|---|---|---|---|---|
| box rigid fit (S-1) | mean | 1.0151 | 0.8516 | 0.8704 | 0.8803 | -16.11 | +2.21 | +1.14 |
| box rigid fit (S-1) | std over stations | 1.085 | 0.350 | 0.435 | 0.457 | | | |
| all-node rigid fit | mean | 0.7515 | 0.7445 | 0.7292 | 0.7298 | -0.94 | -2.05 | +0.09 |
| affine (BEM) fit, equal weights | mean | 0.7140 | 0.7077 | 0.6979 | 0.7004 | -0.88 | -1.39 | +0.35 |
| skin-weighted production ring | mean | 0.7133 | 0.7091 | 0.7004 | 0.7006 | -0.59 | -1.23 | +0.03 |
| skin-weighted production ring | std over stations | 0.139 | 0.143 | 0.150 | 0.148 | | | |
| skin-weighted production ring | band integral GJ_eff / deck | 0.7193 | 0.7202 | 0.7148 | 0.7147 | +0.13 | -0.75 | -0.02 |

The box fit has no box node at the first five or six stations (z <= 5.6 m; 35 box nodes at the sixth, z 6.0 m, at N30) and its GJ is NaN at z <= 9.9 m (9 stations at N15 / N20, 7 at N30) and at the four tip stations; in the band its station values run 0.27-6.54 (N15), 0.27-1.82 (N20), 0.25-2.12 (N30) of the deck against 0.36-0.84 for the production ring, whose profile is the same at every N (0.80-0.84 at 24-45 m, 0.4-0.5 at 12-18 m, 0.55 beyond 50 m). The S-1 stations are z slabs holding 72-137 (N15), 96-151 (N20), 140-248 (N30) nodes, up to 215 / 403 / 610 at the web-entry station (z 5.5-6 m); in the band a slab is typically two rings (132 nodes at N20, 12.6-16 m, against 66 per ring in the dense-ring table), so the box subset mixes two z positions; the box count per station jumps 60-169 between neighbours. A GJ read from the section rotation of the ring (not of a box subset of a slab) is smooth and converged to <= 1.2 % per step on the mean and 0.75 % on the band integral.

**Where along the span** (`report.md` sections 3 and 5; twist rate [1e-6 rad/m] under 1000 N.m, FE = difference of the dense-ring skin-weighted theta over the band, Bredt = median ring rate of the mesh's own multi-cell walls, BD = deck; area-weighted rms membrane strain [1e-6], ss along the span, cc circumferential, sc shear):

| z band [m] | FE N15 / N20 / N30 / N40 | Bredt N20 | BD | rms cc N15 / N20 / N30 / N40 | rms sc N15 / N20 / N30 / N40 |
|---|---|---|---|---|---|
| 4-6 | 1.32 / 1.76 / 1.71 / 1.75 | 0.24 | 0.28 | 0.111 / 0.111 / 0.107 / 0.107 (4-6.3 m) | 0.433 / 0.434 / 0.439 / 0.438 |
| 8-10 | 3.04 / 3.11 / 3.48 / 3.14 | 0.61 | 0.55 | 1.26 / 1.32 / 1.54 / 1.41 | 1.55 / 1.57 / 1.70 / 1.63 |
| 10-12.6 | 2.53 / 2.63 / 2.77 / 2.91 | 1.13 | 1.16 | 3.31 / 3.54 / 5.07 / 6.94 (local, below) | 1.92 / 1.99 / 2.44 / 4.27 (local) |
| 12.6-16 | 4.97 / 5.20 / 5.69 / 5.53 | 2.48 | 2.31 | 4.03 / 4.28 / 4.38 / 4.36 | 2.39 / 2.44 / 2.50 / 2.50 |
| 16-20 | 9.41 / 9.60 / 9.92 / 9.94 | 6.30 | 5.37 | 3.93 / 4.23 / 4.26 / 4.33 | 4.25 / 4.25 / 4.22 / 4.24 |
| 20-30 | 11.2-17.0 (20-25, 25-30), all N within 2.5 % | 9.9-15.7 | 8.9-13.8 | 4.16 / 4.48 / 4.58 / 4.69 | 7.87 / 7.86 / 7.87 / 7.88 |
| 30-53.5 | all N within 2.1 % per band | | | 6.07 / 5.99 / 6.65 / 6.75 (30-40) | 13.5 / 13.5 / 13.4 / 13.4 (30-40) |

Outboard of 30 m the shell and the Bredt rate of its own walls agree to 1-11 % up to 50 m (1.37 at 50-53.5 m) and every column is within 2.1 % per band; at 2-25 m the FE rate is 1.1-9 times the thin-wall rate (largest at 4-8 m, 1.8e-6 against 0.24e-6 rad/m, where the absolute twist rate is of the order of 1e-6 rad per metre) and the circumferential strain is of the order of the shear strain. A hoop strain of the size of the shear strain is the signature of a section that does not keep its shape.

**Diaphragm probe** (`l3xm_t23_diaphragm.py`; same mesh, same load, same K; the nodal (u_x, u_y) of the physical ring nearest to z = 2, 3, ..., 62 m ("all", 60-61 rings) or 2-30 m ("inboard", 29 rings) restricted to the in-plane rigid motions of that ring by elimination, u = Z u_red, no penalty; u_z and the nodal rotations stay free, so warping and the torsion itself are unconstrained; the section rotation is the reduced coordinate of the diaphragm ring, no estimator; theta in 1e-5 rad):

| quantity | N15 | N20 | N30 | N40 | N15->N20 | N20->N30 | N30->N40 |
|---|---|---|---|---|---|---|---|
| W all diaphragms [J] (base 80.067 / 79.702 / 79.422 / 79.359) | 75.588 | 75.481 | 75.096 | 75.029 | -0.142 | -0.510 | -0.089 |
| S-7 band mean, all diaphragms (production-ring z of each N) | 1.0318 | 1.0314 | 1.0450 | 1.0437 | -0.037 | +1.319 | -0.129 |
| theta at 12.6 m, inboard diaphragms (base 2.382 / 2.434 / 2.582 / 2.544; deck 0.617) | 0.5852 | 0.5787 | 0.5929 | 0.5935 | -1.104 | +2.456 | +0.098 |
| theta at 20 m, inboard diaphragms (base 7.836 / 8.041 / 8.483 / 8.399; deck 3.548) | 3.5111 | 3.4869 | 3.5312 | 3.5344 | -0.691 | +1.270 | +0.091 |
| theta at 30 m, inboard diaphragms (base 21.85 / 22.17 / 22.71 / 22.67; deck 14.89) | 15.543 | 15.473 | 15.507 | 15.648 | -0.454 | +0.219 | +0.912 |
| distortion twist at 13 m, base minus inboard, skin-weighted ring (reading ring z 12.97-12.99 m) | 1.894 | 1.963 | 2.125 | 2.083 | +3.6 | +8.3 | -2.0 |
| distortion twist at 20 m | 4.292 | 4.508 | 4.916 | 4.836 | +5.0 | +9.1 | -1.6 |
| distortion twist at 30 m | 6.245 | 6.608 | 7.125 | 7.080 | +5.8 | +7.8 | -0.6 |

The in-plane distortion is what makes the shell 1.7 times the deck's twist in the S-7 band (1.69-1.78): with it suppressed the band mean is 1.03-1.05, inside the 0.95-1.05 limit of the test. It also carries the unconverged part of the inboard twist: with the same twist read by the S-7 estimator at fixed rings the N15-N40 spread of theta is 9.5 % (13 m), 8.2 % (20 m), 4.3 % (30 m) without diaphragms and 2.3 %, 1.4 %, 1.1 % with the inboard ones. Diaphragms limited to 2-9 m, 9-13 m or 13-30 m (N15-N30, `result_skin.json`) each remove 54-93 % of the excess twist (base minus inboard) at 13 m (2-9 m: 88-91 %, 9-13 m: 92-93 %, 13-30 m: 54 %) and 57-80 % at 20 m, so the distortion is not carried by one place: it is a section-wide mode of the 2-30 m wall that a ring constraint anywhere in it suppresses. The remaining N-dependence with diaphragms (<= 2.5 % per step at 12.6 m, <= 1.3 % at 20 m, <= 0.9 % at 30 m, 0.1 % N30->N40 at 12.6 and 20 m) is at the level of the 0.6e-5 rad that the reading itself spans.

**A local strain concentration that does not converge and does not move the twist** (`report.md` section 10; element membrane energy from the Rust centroid strain, circumferential strain from the nodal translations in the element plane, which reproduces the Rust trace to 1.3 % rms and the Mohr radius to 0.3 % rms of the radius): the hottest element at 9-13 m, N15 / N20: 0.87 / 0.89 mJ at the aft end of the section (z 12.4 / 11.9 m, x -2.68 / -2.69 m, y 0.02 m, laminate 40-42 mm), cc 13 / 14e-6; N30 / N40: **8.25 / 40.7 mJ** at z 10.64 / 11.44 m, (x, y) (-2.62, 0.79) / (-2.53, 0.78) m, element area 0.0167 / 0.0090 m2, laminate 43.5 / 46.1 mm, **cc -62 / +203e-6**; energy of the whole 9-13 m band 46.9 / 52.2 / 104.9 / 184.7 mJ (0.2 % of W at N40); the same sign pattern alternates over three neighbours at N30 (cc -22 / +21 / -62e-6 at x -2.41 / -2.52 / -2.62 m, z 10.63 m). It sits at the aft end of the thick laminate of the suction-side aft panel (43-49 mm), where it meets a 12-15 mm closing wall (elements at x -2.71 ... -2.92 m running from y 0.72 to 0.1 m, read here as the blunt trailing-edge face; the geometry is inferred from the centroids, not from the yaml), a thickness ratio 3.0-4.1 across one element edge (43.5 to 14.5 mm at N30, 46.1 to 13.2 mm at z 11.4 m, 49 to 12 mm at 12.5 m). The same element chain at N15 / N20 reads cc -11 to -14e-6 along z 10-13 m. A second one, at z 50.1-50.3 m (x -0.6 / -0.9 m, y -1.2 m, laminate 8.6-8.8 mm), reads 133 / 144 / 185 / 223e-6 (+8 / +28 / +20 %). At 12.6-40 m the rms circumferential strain moves -0.6 / +1.6 / +2.4 / +1.6 % and the shear strain -0.1 / +0.6 / +0.2 / -0.2 % N30->N40 (bands 12.6-16, 16-20, 20-30, 30-40 m); at 8-10 m cc moves -8.3 %, at 40-53.5 m +4.5 %. These concentrations carry 0.2 % of W, leave the twist profile unchanged within the figures above (theta at 12.6 m N30->N40 -1.5 %, with diaphragms +0.1 %), and are a **stress / strain read-out** problem (local stresses at the TE thickness step are not converged at N40), not a stiffness one. Their mechanism was not isolated: a hand-smoothed thickness step and a mesh without the closing-wall corner were not run.

**Compared quantities on the converged-torsion mesh** (`xm/iea34/N40/`, same tools and configuration as T10b; parked modes 11766791, S-2 11766792): parked 1F / 1E / 2F / 2E [Hz] N20 0.714799 / 0.942775 / 2.18973 / 2.90984, N30 0.713748 / 0.941457 / 2.18742 / 2.90111, **N40 0.713871 / 0.941522 / 2.186923 / 2.903635** (N30->N40 +0.017 / +0.007 / -0.023 / +0.087 %; N20->N40 -0.13 / -0.13 / -0.13 / -0.21 %); the fifth flap mode 4.5471 -> 4.5514 Hz (+0.09 %). S-2 tips (shell, T10b scaled loads) LC1 / LC2 / LC3 / LC4: N20 -1.32077 / 58.1812 / 20.2946 / 5.20768, N30 -1.32386 / 58.2328 / 20.3276 / 5.21423, **N40 -1.32369 / 58.27279 / 20.34169 / 5.21436 m** (N30->N40 -0.013 / +0.069 / +0.069 / +0.002 %; N20->N40 +0.22 / +0.16 / +0.23 / +0.13 %). Reading: none of the four modes or four tips moves by more than 0.23 % between N20 and N40, inside the 1 % of S4, so no IEA-3.4 number of the L3 table changes on the mesh where the torsion measures agree; the T19 scaling test (GJ x 0.584: modes <= 0.36 %, LC1 / LC2 / LC4 <= 0.05 %, LC3 +1.43 %) bounds what an error of the size of the torsion non-convergence could do to them, and the largest torsion step is +0.56 % in the in-band twist increment (+6.1 % in the 0.6e-5 rad inboard offset), about 70 times smaller than the 41.6 % of that test (T1 had already put the N20->N30 GJ change, +2.2 %, at <= 0.012 % on the modes).

**What this does and does not change.** (i) The C2 failure of S-1 GJ is an extraction defect of the box fit (it reads a box subset of a multi-ring slab); the C2 failure of S-7 is a real, non-monotone N-dependence of the small inboard twist that the 17-ring mean amplifies, and it closes at N40 (N30->N40 -0.63 %, below the 1 % of S4; N20->N30 +3.82 % stays as recorded). Neither changes a compared quantity. (ii) The IEA-3.4 shell torsion is 1.7 times the deck's in the S-7 band on every N from 15 to 40 and the cause is section distortion, not mesh resolution. (iii) The ring-based torsion readings (dense-ring GJ band mean 0.7133 / 0.7091 / 0.7004 / 0.7006 of the deck) are the ones that can be used as converged; the stored S-1 GJ (box) cannot. **Not done**: a mesh with the aft thickness step smoothed or the closing-wall corner rounded (the local concentrations remain unattributed); N50 (about 190 000 nodes; N40 already needed 12 tasks); zone variants of the diaphragm probe at N40; CalculiX torsion on any N; a Castigliano / reciprocity decomposition of the inboard twist by element; the IEA-15 / IEA-22 counterparts of the diaphragm probe (their torsion converges, so the probe was not needed to answer S20).

### IEA-3.4 vs criterion (feature document L9, criteria C1-C4 as written)

C3 is read as the parent reading in L9 (a quantity passes when the shell is within 5 % of at least one SONATA variant). No band is widened; a
failure is a finding. This subsection is not the cross-blade verdict (T11). **[2026-12-21: every SONATA number of this subsection is a `cutoff_style` 2 number, kept as written (history, style 2); style 0 beside it in the section "Style-0 SONATA addendum" at the end of this document.]**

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

### T24 LC2 review on IEA-22 and IEA-3.4 (S19: how much of the C3 LC2 gap is reference construction, shell tip-region kinematics and section response?)

Diagnosis only: no production code, mesher, solver, criterion or band was changed, and the as-written C3 results (LC2 +7.49 % on IEA-22, +29.79 % on IEA-3.4, shell ring-mean tip over BD + SONATA own adhesive) stay in the verdict tables. Every shell number is on the N20 chord-scaled gmsh mesh of its blade (AR 1, skin mid): IEA-22 `v2 mesh: mesher=gmsh chord N=20 AR=1 min_band=2/1.0 eta=(0.0, 1.0) skin=mid nodes=50075 elements=51749 sections=44327 cache=968177c1813ac8c5`, IEA-3.4 `v2 mesh: mesher=gmsh chord N=20 AR=1 min_band=2/1.0 eta=(0.0, 1.0) skin=mid nodes=29426 elements=30209 sections=22432 cache=065dda06aad3fc05` (the IEA-22 cache key is not the `eceb7ebfac77d90c` of T7-T13: `cache_key` includes a digest of the mesher sources, which changed in between; the two cache files have the same size, 15 214 481 bytes, and the own as-written solve of this study reproduces the stored S-2 field of T7 with a maximum difference of 0.0 m over all nodes; IEA-3.4 is the same key as T19). All BeamDyn numbers are the OpenFAST v5 BeamDyn driver, p60 unless an order is named, load scale 1e-4 (linear response times the T7 load factor, the harness of `l3xm_t2_run` / `l3xm_t19_bd`), on the own-adhesive SONATA 6x6 (SON-a); SON-w differs from SON-a on LC2 by +0.01 % (IEA-22) and +0.03 % (IEA-3.4) in the recorded runs, so SON-w was not rerun at the refined stations. The load is the T7 scaled one (LC2 1.0304 MN on IEA-22, 223.05 kN on IEA-3.4: the BD-deck tip is 0.703 of the blade length, as on IEA-15); both models are linear, which is what makes the comparison legitimate and what makes the tip rotations printed below (several rad) a property of the load, not of either model. Tools `tools/l3xm_t24_{stations,lc2,doc}.py`; outputs `logs/l3xm/t24/` (untracked, as every `logs/` file; `<blade>/report/{result.json,table.md}` hold every number below). SLURM (sequana_cpu, `--ntasks` only: the dev partition allows one submitted job per user and the T23 worker held it): SONATA 11766666-71 (IEA-22 mid / quarter, IEA-3.4 uniform / tip) and 11766703-04 (IEA-22 tip band); shell FE + CLT 11766679 (IEA-22), 11766680 (IEA-3.4); CLT of the IEA-22 tip stations 11766711; BeamDyn 11766689 (IEA-22, sets L0-L2 and their variants, S* variants superseded), 11766718 (IEA-22, sets L3 and the S* variants), 11766690 (IEA-3.4), 11766706, 11766720, 11766736 (element order), 11766712, 11766748-49, 11766769-70 (band-limited EI and shell-grid sampling); N30 readings 11766766-67 (the first N30 attempts, 11766746 / 11766747, were killed by memory / cancelled by me and are not used).

**Verdict.** The two C3 LC2 failures are not the same finding. **IEA-22: the +7.49 % is reference construction, not a shell deficit.** SONATA at the 30 deck stations puts the BeamDyn LC2 tip at 105.684 m; refined to 141 stations it is 112.066 m (+6.04 %; the last two refinements change it by +0.32 / -0.42 %, and the BeamDyn element order scatters it by 1.7 % peak to peak). Against that reference the shell reads +1.37 % with the as-written ring-mean reading and -1.40 % with the reading and the load made equal to BeamDyn's (resultant through the reference axis, no couple, read at the axis): inside the 5 % band either way. **IEA-3.4: +29.79 % = +15.04 % reference sampling x +3.70 % shell reading and load x +8.79 % remainder.** The remainder is a finding that stays outside 5 %: the shell with a beam-consistent load reads 56.106 m against 51.572 m of the converged beam, and it survives the BeamDyn element-order scatter (+7.00 .. +8.96 % over p40-p150, still rising with the order). It is the FE flexing more than the plane-cut section of its own mesh carries (+12.38 % over a beam with the CLT EI of the mesh), partly cancelled by that section being stiffer than SONATA (-3.19 %). Where: substituting the shell S-1 EI into the beam raises the LC2 tip by +9.05 % through 0.85-1 L alone, +1.43 % through 0-0.2 L (the root deficit) and -0.82 % through 0.2-0.85 L, and at 0.8-0.85 L the shell is within +1.12 / +0.63 % of the converged beam while at the tip it is +8.79 %. C3 and its band are not reinterpreted: LC2 stays failed on both blades as written; what changes is what the number is made of (see the next table and the open items).

**Measured contributions** (LC2, tip flap component, T7 scaled load; shell N20; BeamDyn p60; the chain of each column is a continued product of ratios of two measured tips, so the factors multiply to the total exactly; a positive factor adds to the shell-over-beam gap; `S*` = the finest SONATA set of the blade, 141 stations on IEA-22 and 115 on IEA-3.4, `l3xm_t24_stations.py`):

| # | factor (what changes between the two values) | IEA-22 % | IEA-3.4 % |
|---|---|---|---|
| a1 | reference sampling: BD SON-a as written (30 deck / 21 deck stations) -> S* (BD, same order) | +6.04 | +15.04 |
| a2 | shell tip reading: arc-weighted ring mean -> rigid-fit translation of the tip ring at the reference axis (BeamDyn's tip node), as-written load | +2.03 | +2.90 |
| a3 | shell load introduction: as-written ring load (resultant at the arc centroid, couple about the axis) -> same resultant through the reference axis, no couple (BeamDyn's load), both read at the axis | +0.77 | +0.78 |
| b | shell FE (a2, a3 applied) over a beam carrying the plane-cut CLT EI of its own mesh (BD, S*): what the FE does beyond its section (tip region, T12; root end, T20 / T22) | +4.39 | +12.38 |
| c | section response: the BD beam with the mesh CLT EI over BD S* with SONATA's EI (flap and edge principal EI scaled station by station) | -5.55 | -3.19 |
|  | total: shell FE as written / BD SON-a as written (= cross-model table, C3) | +7.49 | +29.79 |

The same total with the shell's own S-1 EI (extracted from its response, T13) as the section, on the shell station grid with the tip 6x6 held from the last shell station (`l3xm_t19_bd` `son_shellz_ei` construction):

| # | factor | IEA-22 % | IEA-3.4 % |
|---|---|---|---|
| b' | shell FE (a2, a3 applied) over the BD beam carrying the shell S-1 EI on the shell grid | +3.22 | +0.96 |
| c' | section response as extracted: BD with the shell S-1 EI over BD with SONATA on the same stations and extent (substituted in 0-0.2 / 0.2-0.85 / 0.85-1 L alone: IEA-22 +0.4 -3.8 -1.0; IEA-3.4 +1.4 -0.8 +9.0) | -4.43 | +9.67 |
| g | shell station grid: S* sampled at the shell S-1 stations, tip 6x6 held, over S* cut at the last shell station, tip held | +0.05 | -0.74 |
| e | tip extent: S* cut at the last shell station (0.34 m / 0.47 m short of the tip), 6x6 held to the tip, over S* | -0.10 | -1.01 |
| a1 | reference sampling (as above) | +6.04 | +15.04 |
| a2 + a3 | shell reading and load (as above) | +2.81 | +3.70 |
|  | total | +7.49 | +29.79 |

Euler-Bernoulli view of the same gap (the T12 / T13 construction, EI held beyond the stations, `eb_tip`): IEA-22: shell FE (a2, a3 applied) over EB(shell S-1 EI) +5.64 % (T12, as-written reading: +8.61 %), EB(shell S-1 EI) over EB(SONATA on the shell stations, tip held) -4.59 %, that over EB(SONATA S*) -0.79 %, EB(SONATA S*) over BD S* -1.40 %, product -1.40 % = shell FE (a2, a3 applied) / BD S*; IEA-3.4: shell FE (a2, a3 applied) over EB(shell S-1 EI) +4.26 % (T12, as-written reading: +8.11 %), EB(shell S-1 EI) over EB(SONATA on the shell stations, tip held) +9.01 %, that over EB(SONATA S*) -2.58 %, EB(SONATA S*) over BD S* -1.73 %, product +8.79 % = shell FE (a2, a3 applied) / BD S*.

**(a) Reference construction.**

*Station density, converged for LC2 on the beam side* (SON-a, p60, `l3xm_t24_stations.py`; L0 reproduces the recorded as-written run to 1e-16, IEA-22 as the deck blade file with its failed station 0.034483 interpolated between 0.03 and 0.036, IEA-3.4 as the 21 deck stations):

| set | IEA-22 stations | IEA-22 tip [m] | change % | IEA-3.4 stations | IEA-3.4 tip [m] | change % |
|---|---|---|---|---|---|---|
| as written (L0w for IEA-22) | 30 | 105.6838 |  | 21 | 44.8280 |  |
| L1: IEA-22 deck + midpoints (0.5 failed); IEA-3.4 deck + T16 (= T19 son40) | 57 | 112.1802 | +6.15 | 40 | 50.9714 | +13.70 |
| L2: IEA-22 quarter points + T8a extras; IEA-3.4 uniform 0.0125 | 118 | 112.5432 | +0.32 | 99 | 51.4941 | +1.03 |
| L3: + tip band 0.8-1 at 1/232 (IEA-22) / 0.00625 (IEA-3.4) | 141 | 112.0664 | -0.42 | 115 | 51.5719 | +0.15 |

The IEA-22 L0 -> L1 step starts from the recorded value 105.684 m (the bare 29-station L0 reads 105.579 m: the interpolated 0.034483 matters by 0.1 %). Both blades change by less than 1 % between the last two refinements (IEA-22 +0.32 / -0.42 %, IEA-3.4 +1.03 / +0.15 %); the 21 -> 40 step of T19 (+13.70 %) and the IEA-22 30 -> 57 step (+6.15 %) are the sampling the as-written C3 carries. *BeamDyn's own discretisation is the limit of this reference*: the finest set, LC2 tip [m] against the element order (one member, Gauss quadrature, as every harness run here):

| set | p40 | p60 | p80 | p100 | p120 | p150 |
|---|---|---|---|---|---|---|
| IEA-22 L3 | 111.158 | 112.066 | 113.015 | 111.951 | 112.198 | 112.505 |
| IEA-3.4 L3 | 51.493 | 51.572 | 51.726 | 51.946 | 52.124 | 52.434 |

IEA-22 scatters by 1.7 % peak to peak without a trend (p80 113.015, p100 111.951); IEA-3.4 rises monotonically, p60 -> p150 +1.67 %, +0.6 % over the last 30 orders, not saturated: the reference carries about 1-2 % of discretisation uncertainty on LC2 that the station refinement does not remove (SONATA's flap EI falls by three orders of magnitude from 0.9 L to the tip: 4.7e6 -> 1.5e3 N m^2 on IEA-3.4, 1.5e8 -> 4.2e4 on IEA-22). The chain above is at p60 on both sides (the as-written reference is a p60 run), so its factors are consistent; the gap against the beam is not known better than that. Gap of the consistent shell reading against S* at p40 / p60 / p150: IEA-22 -0.59 / -1.40 / -1.78 %, IEA-3.4 +8.96 / +8.79 / +7.00 %.

*Tip extent.* The shell S-1 stations stop 0.34 m (IEA-22, z 137.46) and 0.47 m (IEA-3.4, z 62.53) short of the tip, where the chord is 0.4 m / 0.2 m. With S* the beam is almost insensitive to it (cut at the last shell station and held: -0.10 % IEA-22, -1.01 % IEA-3.4, factor e). T19's R2 (-9.83 % on IEA-3.4) is a sampling artefact of the coarse reference, not of the tip: the same operation (the SONATA set sampled at the shell stations, its own tip station at eta 1) gives, reproducing T19's 45.961 m exactly on L1:

| set | IEA-22 on the shell grid % | IEA-3.4 on the shell grid % |
|---|---|---|
| L1 | -0.24 | -9.83 |
| L2 | -0.26 | -9.43 |
| L3 | +0.04 | -1.04 |

so the -9.8 % exists on the 40- and 99-station IEA-3.4 sets and vanishes (-1.0 %) when the tip band has SONATA stations every 0.00625 eta: the BeamDyn LC2 tip is dominated by the last half metre, where a linear interpolation of the 6x6 between stations 0.005 eta apart (0.3 m) over-estimates the EI. The shell cannot be sampled the way the beam is; this is why a beam fed with shell-station properties is not a reference.

*Load introduction and the point where the tip is read.* BeamDyn's load is a nodal force on the tip node, which is on the reference axis, and its tip reading is that node's translation. The shell load is 1 force spread over the tip ring with arc weights (40 nodes on IEA-22, 43 on IEA-3.4), whose resultant sits at the ring's arc centroid, -0.096 m (IEA-22, 24 % of the 0.4 m tip chord) and -0.048 m (IEA-3.4, 24 % of 0.2 m) from the axis in the chord direction: a couple about the axis of -98.8 kN m / -10.7 kN m that BeamDyn does not have, and the S-2 metric (arc-weighted ring mean of uy) averages points that the tip twist moves by metres (ring uy 106.3 .. 127.5 m on IEA-22, 53.3 .. 66.0 m on IEA-3.4). Readings of the same field and the consistent load (`axis`: the ring weights corrected by w (1 + kappa (x - xbar)) so that the force sum is the load and the couple about the axis is zero, 1e-11 N m; weights between -1.0 % and +6.2 % of the load; `axisu` the same on uniform ring weights):

| IEA-22 / IEA-3.4, tip uy [m] | as-written load | axis load | axis load, uniform ring weights |
|---|---|---|---|
| ring mean, arc weights (S-2 test, C3) | 113.604 / 58.181 | 110.896 / 56.270 | 111.035 / 56.322 |
| single node of maximum z (the `node` reading of `s2_shell`) | 107.970 / 56.181 | 108.704 / 54.874 | 108.559 / 54.644 |
| rigid-fit translation of the tip ring at the reference axis (BeamDyn's tip node) | 111.343 / 56.541 | 110.497 / 56.106 | 110.589 / 56.152 |

The reading moves the shell by +2.03 / +2.90 % (a2) and the load by +0.77 / +0.78 % (a3); how the force is distributed over the ring at equal resultant and couple moves the axis reading by +0.08 / +0.08 %, so the remaining tip-ring load introduction is a 0.1 % effect. The mesh convergence of the new readings, N20 -> N30 (98 965 / 66 173 nodes; the N30 mesh of IEA-22 is `98965 elements=101119 sections=90651 cache=ab41d876d9730303`, IEA-3.4 `66173 elements=67351 sections=51359 cache=92f70fd3daf51a6f`): IEA-22 ring mean -0.17, at axis -0.23, axis load at axis -0.22 %; IEA-3.4 ring mean +0.09, at axis -0.06, axis load at axis -0.06 %, all inside the 1 % of C2 (the as-written ring-mean tip: T7 / T10b).

**(b) Shell tip-region kinematics over its own beam, and the additional reading at 0.8-0.85 L.** The T12 excess of the shell over its Euler-Bernoulli beam (+8.6 % IEA-22, +8.1 % IEA-3.4, as-written reading, EI of the shell S-1) is +5.64 % and +4.26 % once load and reading are BeamDyn's, and +3.22 % and +0.96 % against a BeamDyn beam carrying the same shell EI (b'): part of the T12 term was the load introduction and the reading, part the shear and coupling that BeamDyn's 6x6 already carries (BD over its own EB: +1.41 % / +1.76 %). Additional reading, labelled as such and not replacing the C3 tip value: the shell displacement at the reference axis (rigid fit of every ring, consistent load, N20) against BeamDyn S* at the FE nodes of the p60 element nearest to 0.5-1 L (the BD node z is the yaml z; the shell value is interpolated between its rings), and against the BeamDyn beam with the mesh CLT EI:

| z/L | IEA-22 FE / BD S* % | IEA-22 FE / BD CLT % | IEA-3.4 FE / BD S* % | IEA-3.4 FE / BD CLT % |
|---|---|---|---|---|
| 0.500 / 0.500 | -3.06 | +1.15 | +10.05 | +12.95 |
| 0.702 / 0.702 | -3.96 | +0.51 | +3.26 | +8.18 |
| 0.792 / 0.792 | -3.62 | +0.56 | +1.12 | +6.28 |
| 0.851 / 0.851 | -3.90 | +0.66 | +0.63 | +5.37 |
| 0.902 / 0.902 | -4.62 | +0.79 | +0.28 | +4.53 |
| 0.955 / 0.955 | -5.41 | +1.04 | +2.85 | +6.22 |
| 0.982 / 0.982 | -5.43 | +1.42 | +3.61 | +6.35 |
| 0.997 / 0.997 | -3.35 | +2.87 | +7.15 | +10.41 |
| tip (C3 point, axis reading) | -1.40 | +4.39 | +8.79 | +12.38 |

At 0.8-0.85 L the shell is -3.62 / -3.90 % (IEA-22) and +1.12 / +0.63 % (IEA-3.4) of the converged beam at the FE nodes nearest to 0.8 L and 0.85 L (0.792 L and 0.851 L). The tip-region term over the beam with the shell's own CLT section, the ratio of its tip value to its 0.85 L value, is +3.70 % on IEA-22 and +6.65 % on IEA-3.4. On IEA-3.4 the shell also reads +10.05 % at 0.5 L (the 0-0.2 L root deficit of T19 / T22, which the 0.85 L value has already given back); on IEA-22 the shell is -3.06 .. -5.41 % along 0.5-0.95 L (stiffer than SONATA over the whole span, the section term c) and its tip excess brings it back to -1.40 %.

**(c) Section response, EI of the shell against SONATA along the span** (T13 / T19 numbers re-read at the converged SONATA stations; band geometric means of the flap EI, z/L bands 0-0.1 / 0.1-0.2 / 0.2-0.5 / 0.5-0.85 / 0.85-1):

| ratio | IEA-22 | IEA-3.4 |
|---|---|---|
| mesh CLT / SONATA S* | 1.017 1.027 1.064 1.070 1.103 | 1.097 0.968 1.038 1.039 1.030 |
| shell S-1 / SONATA S* (at the shell stations) | 0.995 1.005 1.072 1.051 1.062 | 0.771 0.815 1.011 1.029 0.849 |

The 0.85-1 L ratio of the shell S-1 EI to SONATA depends on the SONATA set it is read against (arithmetic band mean as T13 / T16 print it, geometric mean as T19; L0 reproduces T13's 0.843 and T16's 0.630 exactly):

| SONATA set (stations IEA-22 / IEA-3.4) | IEA-22 S-1 / SONATA arith (geo) | IEA-3.4 S-1 / SONATA arith (geo) | IEA-22 CLT / SONATA geo | IEA-3.4 CLT / SONATA geo |
|---|---|---|---|---|
| L0 (29 / 21) | 0.843 (0.642) | 0.629 (0.589) | 1.135 | 1.114 |
| L1 (57 / 40) | 1.064 (1.039) | 0.762 (0.728) | 1.137 | 1.013 |
| L2 (118 / 99) | 1.077 (1.045) | 0.778 (0.741) | 1.115 | 1.023 |
| L3 (141 / 115) | 1.104 (1.062) | 0.882 (0.849) | 1.103 | 1.030 |

IEA-22: T13 read the outer band at 0.843 (shell S-1 over SONATA at the deck stations) and called it an extraction artefact at the vanishing tip; against S* it is 1.104, so the collapse was the deck-station reference (linear interpolation of a falling EI between stations 4.6 m apart), not the shell. The CLT of the mesh is +10.3 % stiffer than SONATA in 0.85-1 L and +7.0 % in 0.5-0.85 L: the section response c (-5.55 % on the tip) is a stiffer shell than SONATA, not a softer one, and it is what keeps the IEA-22 shell below the converged beam. IEA-3.4: the shell S-1 EI is 0.771 / 0.815 of SONATA in 0-0.2 L (root, T22) and 0.849 in 0.85-1 L, while the CLT of the mesh is 1.030 there: the 0.85-1 L deficit is the extraction (T16), but the FE does flex more than its CLT section there (b +12.38 %, band 0.85-1 L alone +9.05 %). Bands 0-0.2 / 0.2-0.85 / 0.85-1 L of the S-1 substitution on IEA-22: +0.41 / -3.85 / -1.01 % (the stiffer mid-span shell EI carries it, as T13 found); IEA-3.4: +1.43 / -0.82 / +9.05 % (T19 B0-B2: +1.61 / -0.48 / +20.25 on the 40-station grid).

**Answer to S19, per blade (LC2, N20; BeamDyn S* p60; the C3 value stays as written).**

| | IEA-22 | IEA-3.4 |
|---|---|---|
| C3 as written: shell ring mean / BD SON-a, deck stations | +7.49 % | +29.79 % |
| reference construction: sampling (a1), shell reading + load (a2 + a3) | +6.04 %, +2.81 % | +15.04 %, +3.70 % |
| shell as written reading / converged beam S* | +1.37 % | +12.82 % |
| **shell with beam-consistent load and reading / converged beam S*** | **-1.40 %** | **+8.79 %** |
| ... against the order scatter of the beam (p40 .. p150) | -2.23 .. -0.59 % | +7.00 .. +8.96 % |
| shell tip-region and FE beyond its CLT section (b) | +4.39 % | +12.38 % |
| section response (c) | -5.55 % | -3.19 % |

**Not explained / open.** (i) The BeamDyn reference is not converged in element order on IEA-3.4 (p60 -> p150 +1.7 %, still rising) and scatters by about 1.7 % on IEA-22; a refined reference would need several elements or a different discretisation of the tip band, which this study did not try, so the remainder is a range, not a single number (table above). (ii) The IEA-3.4 remainder b is the shell beyond its CLT section: T22 left the 0-0.2 L deficit unattributed (12-14 %), and the tip-region part here is of the same size as the part the 0.85 L reading already contains (+5.4 % against the CLT beam at 0.85 L); no run here separates root from tip inside b except the band substitution (root +1.4, tip +9.1 on the extracted EI). (iii) The tip-ring rotations of the linear solution are several rad (as-written load: -19 rad about z on IEA-22; axis load: -1.8 rad): both the shell and BeamDyn are linear at a load that bends the blade by 0.7 of its length, so these are the S-5 scaled loads' property and say nothing on a physical tip; the comparison is valid as a linear one only. (iv) SON-w at the refined stations, the IEA-15 counterpart (no ladder, SONATA at the deck stations only, where C3 LC2 reads +0.16 % and, by the IEA-22 result, may contain the same sampling compensation) and CalculiX with the consistent load were not run. (v) The BeamDyn nodes read here are at z = eta L of the yaml (the p60 reference mesh gives z = eta_GLL L to 5e-6 m on both blades), so the interior comparison needs no z mapping; the BeamDyn reference-axis arc is 0.3 % longer than L on IEA-22 and is used only for the mass. (vi) The IEA-22 S* has 141 stations because SONATA fails at 0.034483 (deck station), 0.032 and 0.5 (`OriPnt` / OCC `InsertKnots`); BeamDyn interpolates across them.

## Cross-blade verdict (T11, criterion C1-C4 of L9)

Criterion as approved in feature document L9 (S7) before any IEA-22 number, applied as written; C3 with the parent reading of L9 (a quantity passes when the shell is within 5 % of at least one SONATA variant, so a pass can rest on one variant). No band is widened or reinterpreted. Every number is on the N20 chord-scaled mesh of its blade section (AGENTS.md rule 9; mesh, convergence and job evidence in those sections); IEA-3.4 torsion (S-1 GJ, S-7) is not converged and enters no comparison. **C1 uses the plane-stress CalculiX reference (L36-L39).** That reference was adopted after the IEA-3.4 3D-law failure, by user decision (L36), because CalculiX's 3D law is not the shell's constitutive model on nu = 0.49 materials (T16b, L33); it did not tighten every pair (IEA-15 max 0.568 -> 0.761 %). The 3D-law C1 results stay in the blade sections: IEA-15 pass (max 0.568 %), IEA-22 fails on rated 2E (-1.317 %), IEA-3.4 fails (5 of 8 modes, 3 of 4 S-2 cases; max 1.889 %). **[2026-12-21: every SONATA number of this subsection is a `cutoff_style` 2 number, kept as written (history, style 2); style 0 beside it in the section "Style-0 SONATA addendum" at the end of this document.]**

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

**T23 / T24 update (S19, S20; not a reinterpretation of C2 or C3).** T23: on IEA-3.4 the compared quantities stay converged to N40 (parked modes <= 0.09 %, S-2 tips <= 0.07 % from N30; N40 passes the quality gate); the torsion non-convergence is the S-1 GJ station-fit extraction, plus a small inboard twist that the S-7 ring mean amplifies (1.688 / 1.712 / 1.778 / 1.766 at N15-N40, closing at N40), and the shell torsion is softer than the deck because of in-plane section distortion (rigid diaphragms take S-7 to 1.03-1.04), not because of the mesh. T24: against a BeamDyn reference built like the shell case (SONATA at 141 / 115 stations converged for LC2, load resultant through the axis, deflection read at the axis), the LC2 gap is **-1.40 % on IEA-22** (inside 5 %) and **+8.79 % on IEA-3.4** (outside; the BeamDyn element order is not converged there, p40 -> p150 gives +7.0..+9.0 %). C3 as written (deck-station references) is unchanged in the table above; whether the converged, consistently loaded reference becomes the C3 reference is a user decision (feature document L51).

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


## Style-0 SONATA addendum (2026-12-21; `odd/tasks/sonata-style0-adoption.md` T6 and T8 part (b))

Every SONATA number in the sections above (the SON-a / SON-w columns of the three blade sections, the C3 tables, the cross-blade verdict, the T13 / T19 / T24 texts) was built with the SONATA default `cutoff_style` 2, which the driver never overrode (T84, L200 of `odd/tasks/l5-two-way.md`). They are kept as written and are history (style 2). The SONATA tables of the three blades were rebuilt with `cutoff_style` 0 (passed explicitly and read back) at new paths and the C3 comparison and the T13 chain were re-measured; both sets of numbers are below, side by side. Nothing above is replaced, no verdict of the sections above is changed by this addendum, and no band, tolerance, anchor or registry entry is moved. Sources: `logs/sonata_style0/t6/RESULT.md` and `PART4.md` (feature document L16 and L18), `logs/sonata_style0/t8/REPORT.md` section 5.4 (L20); the style-2 column was reproduced by controls that all PASSED (style-2 rebuild of 3 + 3 stations K and M max rel 0.0; the style-2 BeamDyn control equals the stored `report_bd`; the style-2 T13 control exact, max rel 0.0).

Configuration (read from the jobs, not assumed): SONATA c067e7a + ANBA4 9204862, SONATA mesh 400, `--cutoff-style` explicit and read back; shell = the stored N20 field of each blade, not re-run (IEA-15 38485, IEA-22 50075, IEA-3.4 29426 nodes); BeamDyn p20 modal / p60 static through `tools/l3xm_t2_run.py` unmodified; IEA-15 station set = T2 replicate 1 (26 stations), IEA-22 34 stations, IEA-3.4 21 stations; criterion as above (5 %, a pass may rest on one variant; LC1 / LC4 sign-reported). DECLARED UNCERTAINTY of the style-0 IEA-15 numbers, carried by reference (L11 of `odd/tasks/sonata-style0-adoption.md`; see also its L6, L8, L10): style-0 EI_edge is not mesh-converged at eta 0.45-0.50 (+1.41 % from SONATA mesh 300 to 400, +1.95 % from 400 to 500), eta 0.1 run-to-run scatter K 1.26e-5, net mesh mass excess within 0.5 % of M11 at 22 of 26 stations (0.10 +1.65 %, 0.20 +1.21 %) with its stiffness effect unmeasured, `noadh` unscreened, SONATA mesh 400 throughout; the shell is ONE mesh (N20) and nothing is mesh-converged. Q7 caption of every IEA-22 / IEA-3.4 style-0 number: SONATA mesh 400, one build per station, no mesh-convergence, no replicate / reproducibility and no mass-screen evidence at style 0 for these blades (not estimable); the L11 uncertainty of the IEA-15 reference is the only measured one and does not transfer to them.

**C3, shell (stored N20) vs BeamDyn + SONATA, % (SON-a / SON-w), style 2 (as in the tables above) -> style 0:**

| quantity | IEA-15 | IEA-22 | IEA-3.4 |
|---|---|---|---|
| C3 verdict (this addendum's reading of the rule above) | pass -> pass | **fail LC2 -> fail LC2** | **fail LC2 -> fail LC2 and LC3** |
| **LC2** | +0.16 / -0.13 -> **+4.87 / +4.55** (0.13 pp inside the 5 % band for SON-a; the style-2 value was a three-term compensation) | **+7.49 / +7.49 -> +10.68 / +10.67 (gap grows)** | **+29.79 / +29.74 -> +31.82 / +31.78 (gap grows)** |
| **LC3** | -4.82 / -6.25 -> -0.40 / -1.87 (the style-2 both-variant failure disappears) | -3.50 / -4.05 -> -1.76 / -2.25 | **+5.94 / +2.23 (a SON-w-only pass) -> +9.46 / +5.78 (fails under both variants)** |
| LC1 (sign) | -5.93 / -5.62 -> -4.00 / -3.72 (shell stiffer) | -0.96 / -0.50 -> **+1.22 / +1.64 (sign flips: shell softer)** | +7.33 / +8.65 -> +7.22 / +8.50 |
| LC4 (sign) | -9.11 / -9.31 -> -3.68 / -3.90 | -4.56 / -4.57 -> -0.84 / -0.85 | **+4.35 / +4.32 -> +7.26 / +7.23 (softer in both, wider)** |
| mass | +1.94 / +2.26 -> -0.30 / +0.00 | +1.11 / +1.36 -> -0.47 / -0.25 | +1.22 / +1.96 -> -1.09 / -0.38 |
| modes 1F / 1E / 2F / 2E | inside 5 % in both | inside 5 % (\|x\| <= 1.73) | inside 5 % in both (1F SON-w -4.88 -> -4.99 %, 0.01 pp from the band) |

Readings of numbers, no preference between the tables (S2): the style-2 LC2 failures of IEA-22 and IEA-3.4 do NOT change class under style 0 and widen; the stored attribution of those LC2 gaps (shell tip-region term, tip sampling, the IEA-3.4 root distortion, T12 / T16 / T22 above) does not depend on the style and is not contradicted. The sentence of the Cross-blade verdict section "against the beam references it passes on mass, the four parked modes and LC3 on all three blades" holds for style 2 only: under style 0 the IEA-3.4 LC3 fails under both variants (BD edge tip -3.21 %); IEA-15 LC3 passes under both. The L9 clause "shell stiffer than SONATA on all three blades is a systematic feature" reads, under style 0, IEA-15 stiffer, IEA-22 LC1 softer / LC4 stiffer, IEA-3.4 softer: not systematic (stated, not decided). BeamDyn style-0 tips against the deck (`report_bd`, IEA-15): LC1 -0.79 / -1.08, LC2 -1.38 / -1.08, LC3 +12.38 / +14.06, LC4 -1.60 / -1.38 %.

**T13 chain (the three-term LC2 / LC3 decomposition quoted above), SON-a: FE_shell / EB_shell x EB_shell / EB_SONATA x EB_SONATA / BD_SONATA in %, style 2 (= the stored result, reproduced exactly by the control) -> style 0 (`t6/PART4.md`):**

| blade, case | style 2 | style 0 |
|---|---|---|
| IEA-15 LC2 | +10.15 / -5.47 / -3.81 = +0.16 | +10.15 / **-0.83** / -4.00 = **+4.87** |
| IEA-15 LC3 | +7.59 / -4.78 / -7.10 = -4.82 | +7.59 / -0.17 / -7.27 = -0.40 |
| IEA-22 LC2 | +8.61 / +0.73 / -1.75 = +7.49 | +8.61 / +3.73 / -1.75 = **+10.68** |
| IEA-22 LC3 | +14.63 / -0.74 / -15.19 = -3.50 | +14.63 / +1.28 / -15.39 = -1.76 |
| IEA-3.4 LC2 | +8.11 / +33.49 / -10.07 = +29.79 | +8.11 / +35.84 / -10.24 = **+31.82** |
| IEA-3.4 LC3 | +8.32 / +3.45 / -5.46 = +5.94 | +8.32 / +6.93 / -5.50 = **+9.46** |

Only the EB-stiffness factor moves (the shell-side factor is identical in both styles; the beam-model residual moves 0.0-0.2 pp). The IEA-15 LC2 "compensation" statement above ("the IEA-15 pass is a compensation (L21), not evidence of agreement") is a style-2 statement: in the L21 sense the style-0 +4.87 % is not a compensation (-0.83 and -4.00 are each smaller than the net), a reading of numbers with no threshold. Band means of shell / SON-a principal flap EI over 0.5-0.85 L, style 2 -> style 0: IEA-15 1.068 -> 1.012, IEA-22 1.046 -> 1.015, IEA-3.4 1.019 -> 0.990 (closer to the shell on IEA-15 and IEA-22, farther on IEA-3.4). The derived values of the inventory against the measured IEA-15 style 0 (no tolerance was written, no pass / fail): LC4 -4.1 .. -3.1 vs -3.68 / -3.90 inside; LC1 -0.7 .. +0.3 vs -4.00 / -3.72, missed by 3.30 / 3.02 pp; LC3 +0.3 .. +0.7 vs -0.40 / -1.87, missed by 0.70 / 2.17 pp (the arithmetic ignored mass and couplings).

**Spar-cap (CarbonUD / `carbon_uniax` / `ud` cap layers) area against the yaml cap area (N04), SONATA mesh 400, deficit = cells / yaml A_off - 1, style 2 -> style 0, at eta 0.25 / 0.40 / 0.50 / 0.60 / 0.80:** IEA-15 -8.22 / -9.38 / -9.01 / -8.26 / -3.70 % -> -0.01 / +0.09 / -0.20 / -0.28 / -0.43 % (equals T84's); IEA-22 -6.22 / -6.04 / no value / -4.86 / -2.86 % -> -0.41 / +0.53 / +0.15 / +0.02 / -0.30 % (the style-2 eta 0.50 build failed, `InsertKnots`; the 0.25 / 0.40 layer reading is not identified, the material reading stands); IEA-3.4 (cap layers) -5.50 / -5.52 / -4.71 / -4.37 / -3.52 % -> +0.03 / +0.10 / +0.62 / +0.14 / -0.23 %. No tolerance was written for IEA-22 / IEA-3.4: no pass / fail. Lost area / t^2 is 1.48-1.99 under style 2 on all three blades and |x| <= 0.23 under style 0 (the L19 t^2 statement, nothing more claimed).

THE REPORT'S READING, quoted with its stated strength (`logs/sonata_style0/t8/REPORT.md` section 4.4, feature document L20; the worker's reading of the evidence, not an adoption, and the user's S2 rule, which of the three represents the physics, stays with the evidence): (1) style 2 is rejected as a representation of the yaml layer content on the spar-cap area evidence (strong: 7-9 % of the cap lost by a tool parameter, three independent references, closed-form cause; the deck inheriting that deficit in EA and EI_flap is moderate, inferred through one reproduction, N01); (2) style 0 is closest in cap area, EA and mass (strong for cap area and EA on IEA-15, moderate for mass); (3) the evidence does NOT support a single best table for all four stiffnesses: style 0 EI_flap is 0.940 of the independent thin-wall integral at 0.25-0.65 and 0.884 at 0.50 / 0.60 (cause not identified, not the cap area), its EI_edge carries about 2 % of unconverged mesh at 0.45-0.50, and GJ separates none of the three. The two measurements that would decide it do not exist: an independent 2D / 3D section solve of EI_flap and EI_edge at 0.25 / 0.40 / 0.50 / 0.60, and a 2021-pipeline SONATA run at `cutoff_style` 0 or NREL's own SONATA input (N01, Q2).

**Not done / not re-measured here (kept at their style-2 numbers above):** the refined SONATA sets and everything that reads them (`logs/l3xm/t24/sonata`, the T24 LC2 chain on 141 / 115 stations with its converged-reference numbers IEA-22 -1.40 % and IEA-3.4 +8.79 %, T19 `son40` with IEA-3.4 LC2 +14.14 %): a parent decision recorded for the user to overrule (L18 (c); scope `logs/sonata_style0/t6/A20_SCOPE.md`; the trigger is the user's open decision whether the converged, consistent reference becomes C3's, L51 of `odd/tasks/l3-cross-model-multiblade.md`); the style-0 mesh convergence and reproducibility of IEA-22 / IEA-3.4 (Q7); the shell side of every study (the stored N20 / N30 fields are reused). Open questions Q1-Q10 of the feature document stay open and are not resolved here (Q1 whether style 0 replaces the SONATA reference text and q0, Q2 / N01 the deck's own `cutoff_style`, Q7 mesh evidence, Q10 the residual F1 linear term); adoption of the style-0 table is the user's decision, and no verdict, anchor, band, tolerance, registry entry or closure of this document is changed to style 0 by this entry.
