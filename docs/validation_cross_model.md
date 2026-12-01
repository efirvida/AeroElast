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

## IEA-22-280-RWT

Pending (T7, T8).

## IEA-3.4-130-RWT

Pending (T9, T10).
