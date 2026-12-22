# L5 causal study (T78): why the open rows are open, from what is already stored

Opened 2026-12-19 on the user's request (L193 of `odd/tasks/l5-two-way.md`, S5 S6 S11 S15). Reasoning task: no SLURM job, no run, no rebuild, no edit of any tool,
test or source. Everything below is reading plus arithmetic on stored products (json / md / npz under `logs/l5_twoway/`, `logs/l3v2/`, L3 documents) on the
login node, in calls of seconds. No tolerance, band, anchor, registry or pre-set reading is touched or reinterpreted, and no row receives a verdict here:
a row is "explained by X with evidence Y" or "not explained", nothing more. This document does not close T6 or L5.

Conventions. Every number carries a source: `[Lnnn]` = entry of `odd/tasks/l5-two-way.md`; `[T68 §x]` = `logs/l5_twoway/t68/README.md` section; `[L3 Lnnn]` =
`odd/tasks/l3-v2-closure.md`; `[T38]`, `[T71]`, `[T73]`, `[T76]` = the README or product of that task. Basis tags: **M** measured (with its pointer), **D** derived
(arithmetic shown or reproducible from the named stored files), **G** guessed (no arithmetic behind it). Sign convention for every gap: **gap = ours - reference**, in the
row's own signed variable; the words say who is larger. "q0" = the artefact-free OpenFAST + SONATA-BeamDyn reference of T44 / T47 (Richardson from DT 0.005 / 0.0025 / 0.00125).
Mesh: N20 = merged gmsh chord-scaled N20 (run 11790528, snapshot snap60, 60 s); N30 = run 11791945; N15 = run 11792236 (a convergence point only, L185 (2)).
Nothing is mesh-converged (L189 (f)).

---------------------------------------------------------------------------------------------------------------------------------------------------------------

## 0. Conclusions first

1. **F1, E1 and a large part of W1 are not separate defects. They are L3's section-stiffness residuals seen against a different arbiter.** L3 closed the shell against the
   official BeamDyn deck; L5's q0 uses a BeamDyn blade built by SONATA from the same yaml (S3, S6). On the same yaml the three disagree: over eta 0.2-0.85, with the diagonal
   6x6 entries, EI_flap shell / deck 1.044, SONATA / deck 0.956, so shell / SONATA **1.096**; EI_edge 0.953, 0.872, **1.095** [D, `logs/l3v2/sections/shell.json`,
   `logs/l3v2/p7n71/sections/sonata_yaml.json`, `logs/l3v2/bd_variants/deck_table.json`]. [2026-12-21: these SONATA numbers are `cutoff_style` 2; style 0 beside them in section K at the end of this document.] An Euler-Bernoulli integral of those sections under the production strip loads predicts
   shell / SONATA tip flap **-8.15 %** (measured, same loads, parked: -8.14 %; rotating: -7.43 .. -7.61 % [T76 `report_m5.md`, L180]) and tip edge from the tangential load
   alone **-4.10 %** (measured linear term -4.2 % [L180]) [D, §C]. Nothing in the F1 / E1 linear terms needs a new mechanism.
2. **Sign mismatch 1 (E1, and the whole "L3 is closed" reading).** L3 says the shell is *softer* than the deck in edge (S-1 EI_edge -7.58 %, same-load deflection +14.7 %);
   L5 says the shell is *stiffer* than SONATA (E1 linear term -4.2 %, same-load deflection -4.9 %). Both are true: ours sits between the two BeamDyn blades
   (edge increments under the run loads: deck -1.187 m, ours -1.361 m, SONATA -1.432 m [D, `logs/l5_twoway/t76/bd_m5.json`, `shell_m5.json`]); L3's anchors (S-1, S-2, S-4) and its closure table are all against
   the deck; the shell-vs-SONATA flap and edge deflections first appear in L5 (L9: -3.99 % / -5.94 %); L3's X term was "not separable" (L3 L34) and its deck-vs-SONATA input
   question stays "undecided" (L3 L117, L134).
3. **Sign mismatch 2 (D1 / D2).** The deformation difference alone predicts ours LESS negative than OpenFAST (+0.70 pp [T68 §3.4]); the observed gap is MORE negative (-0.37 pp).
   The row is the difference of a +0.70 and a -1.10 pp term, and the -1.10 pp "aero response" sits inside quantities that move D1 by 1-2 pp for definition reasons (load
   direction +1.93 pp, nodal radial-force term -1.00 pp, OpenFAST-own reconstruction miss -0.38 .. -0.61 pp, q0 extrapolation order 0.15 pp). D1 / D2 are definition-limited,
   not run-limited; more coupled runs cannot resolve a 0.37 pp gap inside a 0.4-0.6 pp definition spread [§C, §D].
4. **Sign mismatch 3 (W1).** S-7 says the shell twists MORE than the beam under torque (17.64 %, attributed to the GJ deficit, shell softer: sign inferred from that attribution [L3 L134]); W1 says ours twists LESS (+0.514 deg, less nose-down). The
   GJ ratio shell / SONATA is >= 1 inboard (1.03-1.10 at eta 0.3-0.6 [D]) and explains at most 0.02-0.05 deg of W1's 0.223 deg linear term; T14 had split it 9 % torsion /
   96 % shear-centre-bend-twist pair [L34]. Same-load twist increments show the shell at 0.6 R is half of BOTH BeamDyn blades (shell -0.227, deck -0.493, SONATA -0.457 deg
   [D, T76 products]): the input difference deck-SONATA is not the cause; L3 L118 had already named the taper (Resal / cap-inclination) term a prismatic 6x6 cannot carry.
5. **Sign mismatch 4 (corrections vs gaps).** Every key that makes our chain more OpenFAST-like WIDENS the D gaps: gap D1 (pp) production -0.37, box_skin +0.75, follower +1.56,
   both +2.95; D3: +1.01, +3.11, +1.47, +3.50 [T68 §9.2 values]. D3's production proximity to q0 is partly a cancellation of an inboard twist deficit (+1.33 pp via W1 + W2
   bands) and an outboard twist overshoot (-0.77 pp via W3) [T73 table].
6. **D3 is not an independent row.** Replacing our flap, edge and twist by OpenFAST's moves D3 by -0.927 pp of the +1.012 pp gap (91.6 %, additive to 0.002 pp) [T73 / T68 §3.4].
7. **W2 is a ring-read artefact on a feature, not a structural convergence failure.** The strip at r/R 0.801 (z about 93 m) sits at the foot of the trailing-edge-panel onset (z 93-95.5 m)
   in a ring-irregular zone; the box read changes by 0.004 deg N20 -> N30 [T33 L101]; the rigid-slab read behaves differently again (-2.395, -2.406, -2.575 deg for N15, N20, N30
   [D, `long/spread.json`]). The strip table reproduces the W2 differences to 0.012 deg [D, §E].
8. **Zhou.** Z8 (tip edge) = structure (deck-like blade, the L3 EI_edge residual: predicted +8.2 % deflection, proxy measured +7.0 %) + loads (+3.5 % .. +10.6 %), bracketing the
   14.1 % gap; Z7 agreement is a cancellation (+4.7 % loads, -3.1 % structure); Z5 / Z6 split into ours-minus-OpenFAST (**+1.93 / +0.21 pp**) and OpenFAST-minus-Zhou
   (**-0.43 / +1.32 pp**): the power gap Z6 is NOT between our chain and OpenFAST's [D from T38 + T71, §F].
9. **Never done:** the section arbiter for the yaml as written (shell vs SONATA vs deck against an independent thin-wall integral, station by station); AeroDyn run on OUR
   deformed geometry (the reverse of the instrument); OpenFAST's own D rebuilt from its own node outputs; the discretisation sensitivity of q0 itself [§G].
10. **Honest limit:** the geometric nonlinearity (F1 +2.2 %, E1 +2.4 %, W1 +0.24 deg, W2 +0.40, W3 +0.45, axial tip -1.5 m) and the second-order axial shortening are the
    formulation limit of a linear shell and are measured only through BeamDyn (nonlinear minus linear). No cheap test separates them further; whether to declare is the user's [§H].

Ranked hypotheses (one mechanism, rows explained with the right sign; details §D): see §D.3.

---------------------------------------------------------------------------------------------------------------------------------------------------------------

## A. The open rows

Gap = ours - reference. "Fraction" = gap / |reference|. N20 unless the column says otherwise. D rows: NODAL definition at X + U (the reported one, L169 b), flexible and rigid
in the same definition, in % of rigid. F1 / E1: reference-axis read at z = 117 m (blade frame). W: production ring estimator, linear interpolation at r/R, twist fed to the BEM
minus reference twist, mesh sense (nose-down negative). Zhou rows: CCBlade's integral (not nodal), run 11792251, Zhou configuration (tilt 0, precone 0, gravity on), N20, ONE mesh.

| row | definition | ours (N20) | reference | gap = ours - ref, who is larger | fraction | mesh / run | N30 gap | N15 gap (point) |
|---|---|---|---|---|---|---|---|---|
| D1 | flex-minus-rigid power, % of rigid, nodal | -4.3363 | q0 -3.9618 (stored -2.7261) | **-0.3745 pp**: ours loses MORE power when flexible | -9.45 % | N20, 11790528 | -0.3869 | -0.152 |
| D2 | same, torque | -4.3355 | q0 -3.9618 (stored -2.7170) | **-0.3737 pp**: ours loses MORE torque | -9.43 % | same | -0.3861 | -0.151 |
| D3 | same, thrust | -11.159 | q0 -12.1715 (stored -11.7799) | **+1.0125 pp**: ours loses LESS thrust | +8.32 % | same | +0.9695 | +1.334 |
| F1 | tip flap, axis read z 117, m (+ downstream) | +14.120 | q0 +14.999 (stored 15.035) | **-0.879 m**: ours deflects LESS | -5.86 % | same | -0.930 | -0.739 |
| E1 | tip edge, axis read z 117, m (- toward LE) | -1.4255 | q0 -1.5602 (stored -1.5665) | **+0.135 m**: ours is LESS toward the leading edge (smaller magnitude) | +8.63 % | same | +0.135 | +0.126 |
| W1 | twist 0.6 R, deg | -0.3946 | q0 -0.9081 | **+0.514 deg**: ours is LESS nose-down | +56.5 % | same | +0.512 | +0.505 |
| W2 | twist 0.8 R, deg | -2.1863 | q0 -2.4071 | **+0.221 deg**: ours is LESS nose-down | +9.17 % | same | +0.338 | +0.320 |
| W3 | twist 0.95 R, deg | -4.3225 | q0 -3.6706 | **-0.652 deg**: ours is MORE nose-down | -17.8 % | same | -0.639 | -0.358 |
| Z5 | flex-minus-rigid thrust, % of rigid, CCBlade integral | -11.5427 | Zhou -13.0435 (Table 6, computed) | **+1.501 pp**: ours loses LESS thrust | +11.5 % | N20, 11792251 | not run | not run |
| Z6 | flex-minus-rigid power, same | -6.8471 | Zhou -8.3799 | **+1.533 pp**: ours loses LESS power | +18.3 % | same | not run | not run |
| Z8 | tip edge, axis read z 117, m | -1.3919 | Zhou "Present" -1.22 (ALM-GEBT -1.27) | **-0.172 m**: ours is MORE toward the LE (larger magnitude) | -14.1 % | same | not run | not run |
| Z9a | tip torsion, production tip strip (r 120.97 m), deg | -3.7636 | Zhou -3.60 (ALM-GEBT -3.77) | **-0.164 deg**: ours is MORE nose-down | -4.54 % | same | not run | not run |
| Z9b | tip torsion, rigid-slab fit extrapolated to z 117 | -3.3320 | -3.60 | **+0.268 deg**: ours is LESS nose-down | +7.44 % | same | not run | not run |
| Z9c | tip torsion, last slab z 116.79 | -3.3156 | -3.60 | **+0.284 deg**: ours is LESS nose-down | +7.90 % | same | not run | not run |

Sources: D, F, E, W at N20: [T68 §1, §9.2], N30: [L188 (c), (d)], N15: [L189 (c), (e)] (rounded to the digits printed there); Z rows [T71 §10.3, L190]. Gaps recomputed here
from those values (arithmetic only). Context carried with the rows, not read as verdicts: P1-P3 are -0.13 / -0.13 / +1.91 % and R1-R3 -0.34 / -0.34 / +0.21 % from q0; the
CCBlade-integral diagnostic gaps are D1 / D2 +0.198 pp, D3 +1.494 pp at N20 and +0.184 / +1.458 at N30 [L188 (d)]; the three-mesh uncertainty test (u = |d1|, resolved iff
|gap| > 2u): D1 / D2 NOT RESOLVED against mesh, D3, F1, E1, W1, W2, W3 resolved with a caveat [L189 (c)]; non-mesh uncertainty (stationarity, 1P leakage, window, coupling
residual, repeatability) is >= 178 times smaller than every gap (|gap / u_row| 178 .. 6706 [L191 (e)]). **Noise and run-to-run scatter are not the open question.**

Read-window facts that matter below: F1 / E1 are the mean of four snapshots 54 / 56 / 58 / 60 s (2 s = 0.252 rev apart, residual 1P leakage 0.88 % [D: |sin 2phi / (4 sin phi/2)|]);
W rows are every 4th window of the last revolution; D / P rows the 794 windows of the last revolution; the snapshot spread of the tip flap is 0.002 m, of the slab twist at
0.8 R <= 0.003 deg at all three meshes [D, `logs/l5_twoway/{t70,t64,t69}/long/spread.json`].

---------------------------------------------------------------------------------------------------------------------------------------------------------------

## B. Model-difference inventory

Three chains. **OURS** = windIO v2 yaml -> gmsh chord-scaled MITC4+/D shell (mid-surface, composite plies, tip cap, web floor 1 mm), rotating Newmark with Coriolis, static
centrifugal K_G + K_SP, clamped coned root at hub radius 3.97 m, Rayleigh damping zeta 0.03, gravity off, `kg_use_deformed_coords false`; CCBlade steady BEM per azimuth on the
deformed geometry (precurve = prebend + flap displacement, presweep = edge displacement (default on since 7735daa5), radius with second-order shortening, twist = reference + ring
estimator on the skin wall-length weights), force projector with CCBlade path weights (T64), implicit preCICE coupling in a 0.01 s window, tol 1e-6, loads in fixed reference-blade
directions [case YAMLs `cases/l5_twoway_rated/*`; AGENTS.md; L152; L172-L175]. **OpenFAST (q0)** = ElastoDyn hub (rotor speed fixed 7.56 rpm, all DOFs off) + BeamDyn GEBT blades
(SONATA-derived 6x6 on the same yaml with SONATA's own TE adhesive, 50 key points, one member, order 10, trapezoidal quadrature refine 2, QuasiStaticInit, rhoinf 0, tight
ModCoupling 3) + AeroDyn BEMT (Wake_Mod 1, BEM_Mod 1 legacy NoSweepPitchTwist, Skew_Mod 1 Glauert redistribution, AoA34 true, UA_Mod 3, DBEMT 0, tip / hub loss, TanInd,
AIDrag, TIDrag), uniform 10.59 m/s (PLexp 0), tilt -6, precone -4, pitch 0, tower and wake off, gravity 0; q0 = first-order Richardson to DT -> 0 [`tools/l5_twoway_openfast_deck.py`;
`/scratch/.../l5_twoway/t44/ref_dt00125/flex/{BeamDyn,run.fst,AeroDyn15}.dat`; L3, L127-L130, L137-L138]. **Zhou** = LL-FVW (Vatistas core, 50 stations, 12-rev wake, 6 deg step) +
Beddoes-Leishman + GEBT, loose per-step coupling, cone 0 / tilt 0, 7.55 rpm, pitch NOT STATED, gravity ON, blade data "IEA report [56] + repository [57]" without version
[L98].

"Sign" = predicted sign of the row variable's gap, ours - reference, when only that difference acts. "Size" is the estimate and its basis.

### B.1 Structure

| id | difference (ours vs OpenFAST / Zhou) | rows | sign | size and basis |
|---|---|---|---|---|
| B1 | Section stiffness: shell sections vs SONATA 6x6 of the same yaml (band 0.2-0.85, diagonal): EI_flap 1.096, EI_edge 1.095, GJ 0.951, EA 1.076 (shell / SONATA); vs deck 1.044 / 0.953 / 0.901 / 1.064; SONATA / deck 0.956 / 0.872 / 0.951 / 0.989 | F1, E1, W1, D3, Z7, Z8 | F1 -, E1 +, W1 + (part), D3 + | EB with production loads: tip flap -8.15 %, tip edge (Tp only) -4.10 % **D**; measured -7.43 .. -7.61 % and -4.2 % **M** [T76; L180] |
| B2 | Where the section difference sits (shell / SONATA, diagonal K, station values) : EI_flap 1.07 (eta 0.25), 1.18 (0.3), 1.19 (0.4), 1.22 (0.5), 1.21 (0.6), 1.06 (0.65), 1.01 (0.7), 1.00 (0.75-0.8), 1.01 (0.85); EI_edge 1.08, 1.12, 1.15, 1.14, 1.13 (0.6), 1.135 (0.65), 1.13 (0.7), 1.09 (0.75), 1.03 (0.8), 1.06 (0.85); GJ 0.92 (0.25), 1.04, 1.07, 1.09, 1.03 (0.6), 0.94 (0.65), 0.86 (0.7), 0.82 (0.75), 0.84 (0.8), 0.94 (0.85) | F1, E1, W1 | same | flap: the whole difference is inboard of eta 0.65 (18-22 % at eta 0.3-0.6, none beyond 0.7); edge: 10-15 % over eta 0.25-0.75; T76's segment table says "MOSTLY inboard" (shares 0.52-0.77) **M**; ratios **D** |
| B3 | Shear-centre / bend-twist coupling and taper: shell shear-centre shift D_F shell -0.03 / -0.01 / +0.08 / +0.20 m vs SONATA +0.05 / +0.09 / +0.16 / +0.14 m at z 55 / 70 / 85 / 100 [L3 L117]; "shell - SONATA = a + b lever", b -0.003 .. -0.004 /m, cause: cap-inclination / Resal shear of a non-prismatic blade that a prismatic 6x6 cannot carry [L3 L118] | W1, W2, D3 | W1 + | W1 linear term +0.223 deg, 96 % of the structural pair (T14) **M** [L34, L180] |
| B4 | Mass: shell +4 % (S-1 mass +3.97 %, V-03 +4.12 % vs deck); the centrifugal base state differs (BD base flap +1.145 m, edge -0.060 m) | F1 | - (more centrifugal relief toward downwind) | +0.046 m = 4 % of the BD base **D**, 5 % of the F1 gap; wrong sign for F1 (compensates) |
| B5 | Geometric nonlinearity: shell linear (K + K_G + K_SP), BeamDyn GEBT nonlinear. BDlin - BDnl: flap +0.331 m, edge +0.038 m, twist 0.6 / 0.8 / 0.95 R -0.239 / -0.395 / -0.448 deg | F1 +, E1 +, W1 +, W2 +, W3 +, D3 | + in every signed variable | measured **M** [L180, T68 §7.2]; hand check -integral(w' v'') gives -0.051 / -0.080 / -0.085 deg = 21 % / 20 % / 19 % of it **D**, so most of the twist nonlinearity is NOT this term (pre-twist rotation of the principal axes, frame factors: **G**, untested) |
| B6 | Second-order axial shortening: shell tip axial +0.896 m (first-order prebend coupling +0.886 m, no shortening), OpenFAST -0.609 m; shortening -1/2 integral w'^2 = -1.37 m (shell profile), -1.54 m (OpenFAST profile). Hand check, parabola w = delta (z/L)^2: 2 delta^2 / (3 L) = 1.12 m at delta 14 m, 117 m | D1 / D2 lever, W-band radius | D1 / D2 -0.40 pp if OpenFAST's axial profile is put on our lever | **M** [T68 §3.2, §7.3, instrument V4]; hand check **D** (within 20 % of the measured) |
| B7 | Centrifugal stiffening: shell K_G from its own membrane state vs BeamDyn linearised about its centrifugal base. Run-load case, shell / SONATA tip flap: parked K -8.14 %, K + K_G -7.71 %, K_eff -7.61 % | F1 | + small | centrifugal part +0.53 pp **M** [T76 §2, §4] |
| B8 | Gravity: off in both (S5); Zhou ON. T32: means move <= 0.1 pp / 0.015 MW / 0.014 m; on-minus-off tip edge +0.012 m | Z8 | 0 on means | **M** [L106; T38 §4.3] |
| B9 | Damping / time integration: shell Rayleigh 3 %, Newmark 0.25 / 0.5, window 0.01 s; BeamDyn gen-alpha rhoinf 0 with stiffness-proportional mu | none on steady means | 0 | drift last vs previous revolution <= 4.4e-6 **M** [L191 (b), T74] |
| B10 | Root and hub: shell clamped at the coned root, rotation centre (0, 0, -3.97); ElastoDyn HubRad 3.97, BD root coned 4 deg | none expected | 0 | hub radius refuted as a cause (stations 0.000 m, centroids -0.12 / -0.10 %) **M** [L124] |
| B11 | Reference blade is the SONATA one by user decision (S3, S6: "SONATA arbitrates the structural model, deck = OpenFAST input difference"); the deck run also exists (flex tip flap 14.58 m, edge -1.324 m, tip rotation -3.711 deg, DT 0.01, L9) | F1, E1 | see B1 | ours vs deck: flap -3.2 %, edge 7.7 % LARGER; vs SONATA: flap -5.9 %, edge 8.6 % SMALLER **D** (deck at DT 0.01, artefact on flap / edge <= 0.4 % by the stored-q0 comparison) |

### B.2 Aerodynamic response, loads and frames

| id | difference | rows | sign | size and basis |
|---|---|---|---|---|
| B12 | BEM: CCBlade steady (smoothed-spline polars from the yaml, Prandtl, Buhl) vs AeroDyn BEMT with UA_Mod 3 (steady state converges to static polars: means differ 0.05 %, L8-L9) | P, R rows, D | 0 .. small | rigid R1 / R2 / R3 -0.34 / -0.34 / +0.21 % vs q0 **M**; identical-geometry aero gap thrust -0.21, power +0.18 pp (T44, CCBlade definition, old projector) **M** [L127-L130] |
| B13 | Skewed-wake correction (none in CCBlade, Skew_Mod 1 in AeroDyn): +0.012 % thrust, +0.020 % torque; polar interpolation bounded +0.18 / +0.71 % moving away | P rows | 0 | **M** [L4 closure line 56-59] |
| B14 | Load direction: production applies the BEM loads along the FIXED reference-blade directions; AeroDyn applies them in the local frame of the deformed BeamDyn node (follower). Follower (opt-in) ADDED to ours: D1 +1.93 pp, D3 +0.46 pp, F1 -2.1 %, W1 magnitude +3.8 %, E1 magnitude +0.8 % | D1-D3, F1, W1 | the absence of the follower in production contributes D1 -1.93 pp (the gap's sign, 5x its size), D3 -0.46 (opposite), F1 +0.28 m (opposite), E1 and W1 +0.01 (same, negligible); with it on D1 overshoots q0 by +1.56 pp | **M** [L181, T68 §9.4]. First-principles check: the span component of a follower normal load is sum Np theta dz = **126.8 kN** per blade (theta from the BDlin flap slope, 0.148 / 0.238 / 0.303 at 0.6 / 0.8 / 0.95 R); measured shift of the root axial resultant +36.4 -> -78.0 kN = -114 kN, OpenFAST -83.65 kN [T63, L151] **D** |
| B15 | Nodal definition of D: torque and thrust as the resultant of nodal forces at X + U; the radial-force x tangential-offset term Qr (flexible -0.926 %, rigid +0.113 % of Q) and the lever offset (+0.4025 pp, of which span shortening +0.361) | D1-D3 | Qr -1.00 pp, lever +0.40 pp on D2 (nodal minus CCBlade -0.571) | **M** [L176 (e)]. Hand check: Qr ~ integral Np theta abs(v) dz = 0.115 MN m per blade = 1.8 % of Q; the measured change under the follower is +1.46 pp **D** |
| B16 | OpenFAST's own D rebuilt with our weights and levers (reference geometry) from ITS per-node loads misses its RtAero channels: D3 -0.467 pp, D1 -0.61 pp (-0.38 pp with the post-hoc total lever); thrust / torque inside 1 % | D1-D3 | reconstruction minus actual negative | **M**, gate G-B4 FAILED for all variants [T68 §3.5, `loads.md`]; AeroDyn node positions / orientations are not stored (NOT FOUND) |
| B17 | q0 extrapolation: the finest run (DT 0.00125) carries a first-order artefact; carrier minus q0 = +0.153 pp in D1 / D2, +0.048 pp in D3 (gate 0.05: FAIL); the replacement rule `2 q(0.00125) - q(0.0025)` passes by construction | D1 / D2 | gap vs carrier is -0.53 pp instead of -0.37 | **M** [T68 §3.2]; the Richardson "uncertainty" 0.0011 pp is an internal difference of two extrapolations, not a bound on the order assumption |
| B18 | Stored (DT 0.01) reference carries the Omega GammaPrime time-step artefact: D1 stored -2.726 vs q0 -3.962 (1.23 pp); thrust delta -11.78 vs -12.17 | all D vs stored | - | **M** [L127-L130, L137-L138] |
| B19 | Frames: tilt -6 / precone -4 identical; the old x-mirror frame was fixed (T45); azimuth means unaffected, per-azimuth 1P was | D means: none | 0 | **M** [L124-L134] |
| B20 | Twist hand-off: our ring estimator returns the rotation in the TILTED section plane (= rotation about the span axis x 1 / cos(flap slope): 1.00-1.01 inboard, 1.04-1.07 outboard of 95 m); OpenFAST's reference is BeamDyn RDzr; AeroDyn's own Theta exceeds RDzr by 0.176 deg at 0.95 R, 93 % of it = 1 / cos(slope) | W3 | W3 - | 0.17 deg of the 0.652 deg gap if the reference were AeroDyn's Theta **M** [L123 T41; T68 §3.4 item 2] |
| B21 | Ring estimator reads the TE-panel mode (K_G amplifies the aero-driven panel residual x2, panel at >= 75 % of its linear buckling load) | W2, W3, W1 (+0.094) | W2 +, W3 - | ring - box_skin: W3 -0.993 deg, W2 -0.298 deg (T68 sign), W1 +0.094 deg **M** [T68 §3.6]; ring - slab at W2 +0.220 **M** [L180] |
| B22 | Tip load introduction: CCBlade end rule (tip strip half weight), shell tip ring distorted by the cap; row reads at z = 117 m are a linear continuation 0.21 m beyond the last slab | F1, E1, Z9 | 0 at the 1e-4 level for F1 / E1 | G-B0b: profile tip equals the row to 0.0000 m **M**; Z9 strip read "not shown as physics" [T64 verifier] |
| B23 | Mean row definitions: OpenFAST output channels B1TipTDxr / TDyr (root frame), B1 N RDzr, RtAeroPwr / Mxh / Fxh (AeroDyn, hub frame, deformed nodes); ours as in §A | all | see B15-B16 | - |
| B24 | Coupling scheme: implicit within the window (1e-6) vs tight DT-dependent with artefact removed in q0; fixed-geometry twin vs coupled differs 0.13 / 0.18 pp (BEM), 0.8-1.4 pp (OLAF) | D | 0.1-0.2 pp | **M** [T38 §11.4] |
| B25 | Fluid: BEM vs OLAF on the same BeamDyn structure (Zhou configuration, old projector): thrust delta moves +0.15 (2 D) / -0.26 pp (Zhou's settings), power +2.23 / -0.08 pp; tip edge by -0.086 / -0.039 / +0.039 m (<= 20 % of the 0.19 m gap), flap +-0.25 m | Z5, Z6, Z8 | set-dependent | **M** [T38 §4.3, §7, L135]; excluded as the explanation of the delta rows, not decided for the rigid ones |

### B.3 Zhou-specific and what the references share

| id | difference | rows | sign | size and basis |
|---|---|---|---|---|
| B26 | Zhou's blade is deck-like, not SONATA-like: OpenFAST + BEM tip edge in the Zhou configuration: official deck -1.285 m, SONATA -1.520 m, Zhou -1.22 / -1.27; tip flap deck 14.15 m, SONATA 14.57 m, Zhou 13.86 | Z7, Z8 | Z8 -, Z7 + (vs deck-like) | **M** [T38 §7 row "tip edge" / "tip flap"] |
| B27 | Zhou's GEBT frequencies (Table 3): 1F 0.523, 1E 0.665, 2F 1.475, 2E 2.124, 1T 4.072 Hz vs BD deck (OpenFAST v5, 15 / 30 el) 0.5053 / 0.5023, 0.6946 / 0.6995, 1.4793, 2.1398, 4.07 / 4.03 | Z rows | 1F +3.5 %, 1E -4.3 % vs the BD deck | **M** [L98, B3-2 handoff]; the frequencies alone predict the WRONG sign for Z8 (1E lower than ours would give a larger edge deflection for Zhou) |
| B28 | Loads: our flexible power is +3.48 % and thrust +2.31 % above Zhou's tables; the digitised Zhou load lines integrate to 14.096 MW / 2.2207 MN (our run 15.59 MW), reading errors flagged; Mp unpublished | Z8, Z9 | Z8 - | edge deflection ~ tangential load: +3.5 % .. +10.6 % **D** |
| B29 | Pitch NOT STATED: +-0.5 deg moves rigid thrust +-3 % (-6.07 % per deg), power -0.24 % per deg | Z1-Z4 | either | **M** [L4 closure, T38] |
| B30 | Averaging / station / reference axis NOT STATED by Zhou: window of Table 4 / 6, torsion station ("tip"), the axis the section rotates about | Z9 | - | three torsion reads disagree by up to 0.45 deg **M** [T71 §10.4] |
| B31 | What Zhou's two codes share: GEBT and the same blade data; they differ in the fluid model only. Their spread (0.24 m flap, 0.05 m edge, 0.17 deg torsion) is a fluid-model spread, not a structural uncertainty | Z7-Z9 | - | **D** from [L98] |

---------------------------------------------------------------------------------------------------------------------------------------------------------------

## C. Decomposition: structure + loads + coupling amplification + reference definition

Rule: gap = (shell - BDlin: linear section stiffness) + (BDlin - BDnl: nonlinearity the shell lacks) + (BDnl - OpenFAST: loads and closure), same loads, N20, run 11790528,
rotating 7.56 rpm [T68 §7.2, L180]. The L3 columns are PREDICTIONS made here from stored L3 products; "SIGN" says whether the L3 residual, taken alone, has the sign of the
measured term.

### C.1 Tip flap F1 (gap -0.879 m, -5.86 %)

| term | measured | L3-based prediction | sign | what remains |
|---|---|---|---|---|
| linear section stiffness | **-1.134 m (-7.56 %)** [L180]; parked same-load -7.4 .. -8.1 %, rotating -7.05 .. -7.61 % [T76] | L3 vs deck: S-1 EI_flap +4.97 %, S-2 LC4 -5.23 %, LC1 -4.75 % (shell deflects less); T76 on the run mesh: shell / deck -4.0 %. Deck -> SONATA: -4.3 % (L9 had +3.9 % tip flap more flexible). Sum -8.1 % (D) | match | 0 .. 0.7 pp; EB from sections -8.15 % (D) |
| nonlinearity | **+0.331 m (+2.2 %)** [L180] | none in L3 (linear anchors) | opposite to the gap (partial compensation) | measured only through BeamDyn |
| loads + closure | -0.077 m (-0.51 %) [L180] | L4 / R1-R3: loads +2.5 % (flap root-moment ratio 1.0254) | - | load-normalised compliance ratio 0.918 |
| coupling amplification | n/a | follower -2.1 %, box_skin +4.8 %: moves F1 by loads, not stiffness (B5 of T68: box loads +6 % over OpenFAST's, compliance ratio 0.93) [T68 §9.5] | - | the box / both PASS of F1 is a loads overshoot against the same stiffness |
| reference definition | z = 117 read: 0.000 m [G-B0b]; mass +4 % -> +0.05 m (wrong sign, D) | - | - | none |

**How much the L3 residuals predict: ~100 %, sign matches** (L3 vs deck -4 %, deck vs SONATA -4.3 %; measured -7.4 .. -7.6 %). One piece is not reconciled: L9 measured
shell / SONATA = -3.99 % (one-way gate, old projector, pre-merge mesh) against -7.4 % now. L9's reference was BeamDyn at scale 1 = geometrically NONLINEAR (L11 correction, T76 §1);
against the nonlinear SONATA the current loads give (shell - BDnl) = -1.134 + 0.331 = -0.803 m = -5.4 % of BDnl 14.922 m [D], which leaves 1.4 pp to L9's number (projector, mesh,
loads). T76's own reconciliation: the parked uniform-load shell / deck ratio on the run mesh, -3.99 %, is +1.23 pp from L3's LC4 -5.23 %.

### C.2 Tip edge E1 (gap +0.135 m, ours smaller in magnitude, -8.63 %)

| term | measured | L3-based prediction | sign | remains |
|---|---|---|---|---|
| linear section stiffness | **+0.066 m (-4.22 %, 49 % of the gap)** [L180] | L3 vs deck: EI_edge -7.58 %, S-2 LC3 +10.5 % (node 56), +11.95 % (L9 tip): shell SOFTER, deflects MORE. Deck vs SONATA: SONATA 20.6 % more flexible (same-load increments, D) / +17.7 .. +19 % (T3 entry of the L5 log, L9). Product: shell / SONATA = 1.147 / 1.206 - 1 = -4.9 % (D, last stored grid point, not the z = 117 read); EB (Tp only) -4.10 % | **L3 alone has the OPPOSITE sign**; with the deck -> SONATA step it matches | EB gives the term to 0.1 pp but the Tp-only integral is 0.63 m of 1.43 m: the rest is flap-load coupling through the pre-twist (G: the match is partly fortuitous) |
| nonlinearity | **+0.038 m (-2.4 %, 28 %)** [L180] | none | same sign as the gap | BeamDyn only |
| loads + closure | **+0.031 m (-2.0 %, 23 %)** [L180] | edge moment ratio ours / OpenFAST 1.0059 (loads equal); the 2 % is BDnl under our loads (-1.529 m) vs OpenFAST under its own (-1.560 m): axial load component (-83.6 kN vs +36 kN, L151), closure | same | T52's old 4.0 % closure dropped to 2.0 % on the corrected projector |
| coupling amplification | follower magnitude +0.8 %, box +3.2 % (loads 39 % / compliance 61 %); best configuration -5.01 % (RED by 0.009 pp) [T68 §9.3] | - | - | - |

**How much the L3 residuals predict: 100 % of the linear term in magnitude only after changing arbiter; as L3 states them (vs deck) they predict the opposite sign.** This is the
clearest instance of the reference-choice issue (B11). Remaining: nonlinearity + closure, 51 %.

### C.3 Twist rows W1, W2, W3 (production ring read, deg)

| row | gap | linear (shell slab - BDlin) | nonlinearity (BDlin - BDnl) | loads | read definition | L3-based prediction | sign | remains |
|---|---|---|---|---|---|---|---|---|
| W1 0.6 R | +0.514 (slab +0.470, ring - slab +0.044) | +0.223 (47 %) | +0.239 (51 %) | +0.008 | ring - box_skin +0.094 (18 %) | GJ shell / SONATA 1.03-1.10 inboard -> +0.02 .. +0.05 deg (D); shear-centre / taper term (L117-L118): shell less nose-down by 0.2 deg at z 60 (tip-force case, NOT the rated loads); T14: torsion 9 %, coupling pair 96 % | GJ term: match, small. **S-7 (+17.6 % more twist) has the opposite sign** | 80 % of the linear term (coupling / taper) has no L3 anchor at the rated loads (NOT FOUND) |
| W2 0.8 R | +0.221 | slab gap +0.001 = -0.375 + 0.395 (cancellation) | +0.395 | -0.019 | ring - slab **+0.220 (99 %)** | L3 o3: pointwise twist at z >= 90 not converged, mesh band 0.2 deg at z 90-100 [L3 L134] | the band equals the gap | the production read is a point read on the TE onset |
| W3 0.95 R | -0.652 (slab gap -1.432) | slab read -1.734 (121 % of the slab gap; the slab read includes the TE panel) | +0.448 | -0.146 | ring - slab +0.782; **ring - box_skin -0.993 (152 % of the gap)** | L3: GJ -8 % predicts ours MORE nose-down by 8 % x 3.4 = -0.27 deg (D); o2 rated tip-twist effect -0.05 .. -0.06 deg | ring part: match; **global part: the box read sits +0.041 deg from BDlin (no GJ signature) and +0.342 vs OpenFAST** | box remainder +0.342 = linear +0.041 + nonlinearity +0.448 + loads -0.146 |

Notes. (i) Deck vs SONATA is NOT the twist reference problem: under the run loads the twist increments at r/R 0.5 / 0.6 / 0.7 / 0.8 / 0.9 / 0.95 are deck -0.259 / -0.493 / -0.909 /
-1.577 / -2.286 / -2.603 deg and SONATA -0.236 / -0.457 / -0.909 / -1.670 / -2.511 / -2.926 deg; shell (rigid-slab read) -0.093 / -0.227 / -0.708 / -1.975 / -4.933 / -4.527 [D,
`logs/l5_twoway/t76/{bd_m5,shell_m5}.json`, increments, K_eff]. Inboard the shell is 36-50 % of both beams, at 0.8 R 119-125 % of them, outboard the slab read is the TE panel.
(ii) The W3 TE-panel part: a rotation of a thin prestressed panel near buckling (lambda_1 1.31-1.54 [T39, L159]), read by the ring estimator and not by the box.
(iii) Mesh: W2 only changes N20 -> N30 (+0.117 deg); in the three-mesh reading all three W rows are non-monotone (L189), W3 by 0.29 deg at N15 (point only).

### C.4 D3 (gap +1.0125 pp): downstream of the structure rows

| channel replaced by OpenFAST's (nodal, pp, variant minus ours) | D1 / D2 | D3 |
|---|---|---|
| flap (F1) | -0.447 | -0.238 |
| edge (E1) | -0.118 | -0.022 |
| twist whole span | +0.270 | -0.667 |
| of which inboard / W1 / W2 / W3 bands | -0.017 / -0.234 / -0.139 / +0.659 | -0.100 / -0.840 / -0.493 / +0.766 |
| axial profile on the lever | -0.401 | 0 (no lever in thrust) |
| all four (V5) | -0.703 | -0.926 |
| gap (replay V0, S5 value) | -0.396 (-0.374) | +1.020 (+1.012) |
| residual after V5 (aero response) | **-1.099** | +0.094 |

[T68 §3.4; T73 table]. D3: the deformation terms sum to 91.6 % of the S5 gap with the gap's sign; twist is 65 % of it: inboard deficit (W1 + W2 + inboard bands close 1.43 pp)
minus outboard overshoot (W3 -0.77 pp). **D3 is the consequence of F1 + the W rows (B1 / B3 / B5 / B21), not an independent row; what is left (+0.085..+0.094 pp) is
below the 0.2 pp resolution (L185 (1)).** First-principles scaling of one term: the linear-flap-only swap to SONATA's BDlin changes D3 by -0.302 pp, D1 / D2 -0.571 pp,
torque / power -0.60 %, thrust -0.34 % [T76 §6]; scaling L178's flap swap by the linear share gives -0.307 / -0.576, within 1.7 % / 0.8 % (so the flap channel is linear in the
amplitude, D).

### C.5 D1 / D2 (gap -0.374 pp): not downstream

Feeding OpenFAST's whole deformation to our chain moves D1 to -5.061 pp, 1.10 pp farther from q0 (-3.962) than ours is. Sign of the structure-driven term: **+0.70 pp (ours
would be less negative); observed: -0.37 pp.** Structure rows therefore cannot explain D1 / D2 with the right sign. The -1.10 pp residual is whatever differs between "our
BEM + projector + nodal definition" and "AeroDyn + OpenFAST outputs" at identical deformation. What is known about its pieces (all N20, nodal, pp of D1):

| piece | value | basis |
|---|---|---|
| load direction (lambda 0 -> 1), at OUR field / at OpenFAST's field | +1.895 / +2.108 | M [T68 §7.4 / §3.4]; lambda* where D1 crosses q0: 0.21 (ours) / 0.52 (OpenFAST's deformation); D3 never crosses |
| nodal radial-force term Qr | -1.0001 (production) -> +0.4088 (follower) | M [L176, T68 §9.4] |
| lever offset (shortening) | +0.4025 (production); changes by +0.431 under the follower | M [L176 (e), T68 §9.4] |
| OpenFAST's own D rebuilt in our definition from its node loads | D1 -0.61 (-0.38 post hoc) | M, gate FAILED [T68 §3.5] |
| q0 extrapolation order | 0.153 (carrier - q0) | M [T68 §3.2] |
| CCBlade vs AeroDyn on identical geometry | thrust -0.21, power +0.18 | M [T44, L127-L130], old projector, CCBlade definition |
| mesh N20 -> N30 / N15 -> N20 | -0.012 / -0.223 | M [L189] |
| non-mesh noise | u_row <= 2e-3 pp (gap / u >= 178, L191 (e)); T77 repeat 8.4e-6 pp | M [L191] |

The residual (-1.10) is of the size of the Qr term alone (-1.00; a coincidence of size, not shown to be the same quantity: Qr is measured on our field, the residual on OpenFAST's deformation) and smaller than the load-direction lever (1.9-2.1). With the follower fully on the residual changes SIGN
(+1.01 at lambda = 1, T68 §7.4). **The row lives in the definition and the load direction: its sign flips inside the definition spread.**

---------------------------------------------------------------------------------------------------------------------------------------------------------------

## D. Cross-row consistency

### D.1 Signs observed (ours - reference)

F1 -, E1 +, W1 +, W2 +, W3 -, D1 -, D2 -, D3 +, Z5 +, Z6 +, Z7 - (0.6 %), Z8 -, Z9a -, Z9b +, Z9c +.

### D.2 Matrix

Entry = sign of the mechanism's contribution to (ours - reference) when the mechanism is present in the reference and missing or different in ours (+ / - / 0 / ?). "ok" = the sign
of the observed gap; "NO" = the opposite sign; a number is the measured or derived contribution. H-A section stiffness shell vs SONATA (B1, B2); H-B geometric nonlinearity and
second-order shortening missing in the linear shell (B5, B6); H-C production ring estimator reads the TE-panel mode (B21; contribution = production minus the like-for-like box read,
measured by the box_skin key); H-D follower load direction missing in production (B14); H-E definition of nodal D and of the reference (B15-B17); H-F taper / shear-centre coupling
a prismatic 6x6 cannot carry (B3, reference side); H-G BEM vs AeroDyn on identical geometry (B12, B13); H-H mesh; H-I noise / repeatability; H-J Zhou's blade is deck-like and his loads differ (B26, B28).

| row (observed) | H-A | H-B | H-C | H-D | H-E | H-F | H-G | H-H | H-I | H-J |
|---|---|---|---|---|---|---|---|---|---|---|
| F1 (-) | - ok (-1.13 m linear) | + NO (+0.33 m) | - ok (-0.68 m via loads, T61 box +0.677 m) | + NO (+0.28 m) | 0 | 0 | 0 | 0 (-0.36 %) | 0 | - ok (Z7: shell 3.1 % too stiff vs his loads) |
| E1 (+) | + ok (+0.066 m) | + ok (+0.038 m) | + ok (+0.046 m, box) | + ok (+0.011 m) | 0 | 0 | 0 | 0 | 0 | - (Z8: ours softer than a deck-like blade) |
| W1 (+) | + ok, small (GJ 0.02-0.05 deg of +0.22) | + ok (+0.239 deg) | + ok (+0.094) | + ok (+0.015) | 0 | + ok (T14: pair 96 %; L118 taper) | 0 | 0 | 0 | ? |
| W2 (+) | ? (slab: cancellation) | + ok (+0.395) | + ok (+0.220, 99 %) | ? | 0 | ? | 0 | yes (+0.117 deg N30 - N20) | 0 | ? |
| W3 (-) | + NO (box +0.041) | + NO (+0.448) | - ok (-0.993, 152 %) | ? | 0 | 0 | 0 | 0 (+0.013) | 0 | ? |
| D3 (+) | + ok (deformation +0.93 pp; F1 + W bands 91.6 %) | + ok (inside the +0.93) | - NO (-2.10 pp: it hides the gap) | - NO (-0.46) | +-0.47 (B16) | + ok | 0 (+0.094) | 0 (+-0.04) | 0 | ? |
| D1 / D2 (-) | + **NO** (deformation +0.70) | + NO (inside the +0.70) | - ok (-1.12 pp, 3x the gap) | - ok (-1.93 pp, 5x the gap) | +-0.4 .. 1.0 (Qr -1.00, lever +0.40, recon -0.61, q0 order 0.15) | ? | -0.21 .. +0.18 | 0 (inside u) | 0 | ? |
| Z5 (+) | + ok (through the D3 bands, D) | + ok | ? | ? | n/a | + | 0 | not run | 0 | ?: OpenFAST - Zhou -0.43 |
| Z6 (+) | + ok, small (ours - OpenFAST +0.21) | + | ? | ? | n/a | + | 0 | not run | 0 | + ok (OpenFAST - Zhou +1.32) |
| Z8 (-) | - ok vs a deck-like blade (L3 EI_edge), + vs SONATA | + NO | 0 | ? | 0 | 0 | 0 | not run | 0 | - ok (structure +7.0 % + loads +3.5 .. +10.6 %) |
| Z9a / b / c (-, +, +) | ? | + (b, c ok) | a: - ok, b / c: 0 | ? | n/a | ? | 0 | not run | 0 | ? (Mp unpublished) |

Reading the D1 / D2 line: the production gap -0.374 pp is the sum of at least four terms of size 0.7-1.9 pp with mixed signs (+0.70 deformation, -1.12 ring read, -1.93 missing
follower, +-1 definition). **No term "explains" it; it is what is left when they cancel.** The same four terms for D3: +0.93, -2.10, -0.46, +-0.47.

### D.3 Ranking (rows whose observed sign the mechanism reproduces by ITSELF; size from the cell; M = measured, D = derived)

| rank | hypothesis | rows explained (share of the gap) | rows it contradicts or leaves | basis |
|---|---|---|---|---|
| 1 | H-A section stiffness shell vs SONATA (B1 / B2) = L3's X term against another arbiter | F1 (129 %), E1 (49 %), W1 (small), D3 (through F1 + W: 30 % by the flap swap alone), Z7, Z8 (vs a deck-like blade) | D1 / D2 (+0.70 vs observed -0.37), W3 (box +0.041) | F1 / E1 **M + D** (EB within 0.7 / 0.1 pp), T76 **M** |
| 2 | H-C ring estimator reads the TE-panel mode | W2 (99 %), W3 (152 %), F1 (77 % via loads), D1 / D2 (sign, 3x), W1 (18 %), E1 (34 %) | D3 (-2.10 pp, hides +1.01) | T68 / T61 **M**, T33 **M** |
| 3 | H-B geometric nonlinearity + shortening missing | E1 (28 %), W1 (51 %), W2 (+0.395 inside a cancellation), D3 (inside +0.93), Z5 / Z6 | F1 (+0.33), W3 (box: +0.448 exceeds the +0.342), D1 / D2; the simple kinematic estimate reproduces 21 % of the twist term | BeamDyn nl - lin **M**, hand check **D** |
| 4 | H-F taper / shear-centre coupling absent from a prismatic 6x6 (the reference side) | W1 (47 % linear term), W2 slab, D3 | not re-measured at the rated loads | L3 L117-L118, T14 **M** |
| 5 | H-D load direction (follower missing) | D1 / D2 (sign, 5x), E1, W1 (negligible) | F1 (+0.28), D3 (-0.46); closes nothing; no lambda closes D1 and D3 together | **M** coupled and replay |
| 6 | H-E definition of D and of the reference | D1 / D2 (spread +-0.4 .. 1.0 vs gap 0.37), part of D3 | structure rows | components **M**, no total (G-B4 failed) |
| 7 | H-J Zhou blade deck-like + Zhou loads | Z8, Z7, Z6 (OpenFAST - Zhou 1.32) | Z9 | T38 **M** |
| 8 | H-G BEM vs AeroDyn | R rows <= 0.34 %, <= 0.2 pp of anything | - | old projector, CCBlade definition **M** |
| 9 | H-H mesh | W2 only | D1 / D2 inside u; every other row <= 1 % / 0.043 pp | L188-L189 |
| 10 | H-I noise, repeatability | nothing (gap / u >= 178; 17 of 17 rows hold) | - | L191 |

**Rows no hypothesis explains alone:** D1 / D2 (the structure-driven term has the opposite sign, the remaining terms overshoot), Z9 (three reads, unpublished station and Mp), and the
1.4 pp between L9's shell / SONATA tip flap and the nonlinear-reference number of today. W3's box remainder (+0.342 deg) is a sum of terms measured on BeamDyn (+0.448 nonlinearity,
-0.146 loads / closure, +0.041 linear), explained only through BeamDyn.

---------------------------------------------------------------------------------------------------------------------------------------------------------------

## E. W2 alone: why the 0.8 R twist oscillates with N (-2.087, -2.186, -2.069 deg at N15 / N20 / N30)

What the row is: the production strip twist (ring estimator, skin wall-length weights, strip centre ring) interpolated at r/R 0.8 = 96.776 m (hub datum) between BEM strips 38
(94.53 m) and 39 (96.90 m) with weight 0.948 on strip 39 [D]. It is NOT a band mean: the "0.8 R band" is T73's swap band (0.7-0.875 R), not the row.

Stored strip table (`means.npz` `strips`, BEM total twist, deg; differences to N20) [D]:

| strip (r/R) | 37 (0.762) | 38 (0.781) | **39 (0.801)** | 40 (0.821) | 41 (0.840) | 42 (0.860) | 43 (0.879) |
|---|---|---|---|---|---|---|---|
| N20 twist | 0.158 | 0.093 | **0.374** | 1.019 | 0.688 | 1.135 | 1.668 |
| N15 - N20 | -0.016 | +0.009 | **-0.116** | -0.235 | -0.022 | -0.037 | -0.091 |
| N30 - N20 | -0.024 | +0.013 | **-0.137** | +0.035 | -0.004 | +0.020 | +0.023 |

The BEM twist sense is opposite to the mesh sense, so -0.116 / -0.137 correspond to W2 differences of +0.109 / +0.129 deg after the 0.948 / 0.052 interpolation; the stored W2
differences are +0.099 (N15 - N20) and +0.117 (N30 - N20) [L189 (c), L188 (c)]: **the strip table reproduces the row to 0.012 deg, so W2 is strip 39's read** [D].

Mechanisms, each with what the stored evidence says:

1. **Position of the strip on the feature.** The TE-panel local mode sets in at z 93-95.5 m with a mesh-dependent onset (TE panel residual 43 -> 141 mm between r/R 0.803 and 0.822 at
   N20 and N30; 141.8 -> 150.8 -> 181.0 mm at N20 / N30 / N40) [T33 L101, T35 L102]; the foam core ends at z 95.4 m (the linear buckling mode, lambda_cr 1.545 / 1.490 / 1.415 for
   N20 / N30 / N40 [T39]); strip 39 is at z about 93 m (92.9 by r - 3.97, 93.1 by T33's bookkeeping), about 2.4 m inboard of the core end. The N20 profile steps from -1.680 to -2.216 deg between r/R 0.783 and 0.803 (N30: -1.693 to -2.080):
   slope 0.22 deg/m (N20) / 0.16 deg/m (N30) at the strip. A 0.5 m shift of the onset moves the read by 0.08-0.11 deg, the size of the oscillation [D].
2. **Ring irregularity.** z 90-95 m has 13 (N20) / 17 (N30) changes of the skin node count between neighbouring rings and 10 / 40 rings without exactly four junctions; the N20
   production profile reverses and jumps 0.13 deg within 0.14 m (z 92.30-92.71 m); its roughness (rms second difference) is 0.071 deg at N20 against 0.031 at N30 [T33 L101]. N20 is
   the rough mesh: it is the extreme of the three values. N15's roughness is NOT FOUND (no N15 ring structure stored).
3. **The estimator, not the field.** At 0.8 R the webs agree between N20 and N30 to 0.01 deg, the caps to 0.04 deg, the box read changes by +0.0044 deg (0.23 %), `skin_arc` (production)
   by -0.116 deg (-5.7 %) [T33 §1, §2 table]. The rigid-slab read of the coupled runs, at the same station: -2.395 / -2.406 / -2.575 deg for N15 / N20 / N30 [D, `long/spread.json`
   group 54-60 s]: a different pattern (flat then -0.17), i.e. the oscillation of the production read is not a property of the displacement field; the field converges in
   flap, webs and caps to 0.2-0.3 % [T33 §1].
4. **Why W1 and W3 do not oscillate (N20 -> N30)**: both stations sit on regular rings (0.6 R z 68.6 m and 0.95 R z 110.95 m: four junctions, regular, on both meshes) [T33 L101], away from
   the onset; W1 N20 - N30 0.0017 deg, W3 0.0113 deg. In the three-mesh reading W1 and W3 are also non-monotone (N15 W3 is 0.29 deg from N20) but N15 is a point only [L189]. W3's
   large N15 value is a strip-47 / tip-strip effect (dN15 -0.347 at r/R 0.957, +0.415 at strip 48) [D].
5. **Sampling noise is not the cause**: snapshot-group spread of the slab twist at 0.8 R 0.002-0.003 deg [D]; repeatability 2e-6 deg [L191].

Checks on stored fields, no run needed:
(a) per-ring production profile at N20 / N30 near z 90-97 m from `logs/l5_twoway/t33/profiles.json`: apply a ring-averaged read (mean over +-1 chord, 7-9 rings) and compare with the
single-ring read (T33's option 2, "not measured"); (b) `skin_arc` vs `box` at N20 / N30 at the strip (stored, 0.0044 deg); (c) the ring-count / node-count regularity map of
`structure_n{20,30}.npz` for the 3-5 rings the strip interpolation touches; (d) the interpolation weight (0.948) against nearest-strip reads. N15 ring data would need a mesh build
(minutes, no solve), listed in §H as part of test 3.

---------------------------------------------------------------------------------------------------------------------------------------------------------------

## F. Zhou rows

### F.1 Tip edge Z8 (-0.172 m, ours 14.1 % larger in magnitude toward the leading edge) and Z7 (-0.59 %)

1. **Zhou's blade is deck-like, not SONATA-like.** OpenFAST + BEM in the Zhou configuration gives tip edge -1.285 m (official deck blade) and -1.520 m (SONATA blade) against Zhou
   -1.22 / -1.27 (ALM-GEBT); ours -1.392 m lies between the two BeamDyn blades [M, T38 §7; T71]. Flap: deck 14.15, SONATA 14.57, Zhou 13.86, ours 13.78 m.
2. **L3 predicts the structure part with the right sign.** EI_edge -7.58 % (shell softer than deck) -> deflection +8.2 % [D: 1 / (1 - 0.0758) - 1]; T38's static proxy of our shell
   under Zhou's digitised loads (chord frame) gives -1.3059 m = **+7.0 %** against his -1.22, i.e. "the shell keeps 0.086 m" while "his loads remove 0.131 m of the 0.217 m (60 %)"
   [M, T38 §4.3, old projector, reading errors flagged]. Flap: our shell under his loads 13.43 m vs 13.86 (shell 3.1 % too stiff), L3 EI_flap +4.97 % -> -4.7 % [D].
3. **Loads.** Our flexible power is +3.48 % and thrust +2.31 % above his tables (Z4, Z3); the digitised loads integrate to 14.096 MW against our 15.59 (+10.6 %). Edge deflection
   follows the tangential load (the frame choice moves it 0.136 m); so the load term is +3.5 % .. +10.6 % of 1.22 m = 0.04-0.13 m [D]. Structure 0.086-0.093 m + loads 0.04-0.13 m =
   0.13-0.22 m brackets the 0.172 m gap. Flap: loads +4.7 % (14.07 vs 13.43) minus structure -3.1 % = +0.5 %: **the flap agreement is a cancellation**, not a validation of either term [M, T38].
4. **Fluid model is not the carrier**: BEM -> OLAF on our shell under the twin loads changes the edge by -0.086 / -0.039 / +0.039 m, at most 20 % of the 0.19 m gap [M, T38].
5. **Gravity and azimuth.** Our gravity vector rotates with the blade (blade up at theta = 0); the revolution mean does not depend on the start azimuth, the 1P phase does; ours on-minus-off
   tip edge +0.012 m [T32]; Zhou states the edge is "dominated by gravity" (1P) and gives no averaging window for Table 4: NOT FOUND whether his mean is over the 1P cycle.
   Our 1P edge amplitude is 1.274 m (peak-to-peak 2.55 m) against a mean of -1.406 m [T71 §10.4], so an unaveraged or phase-biased "mean" of his could differ by up to 1.3 m (**G**: nothing says his is
   unaveraged): the row cannot be read finer than his averaging unless that is known.
6. **Configuration.** Zhou: cone 0, tilt 0 (stated); ours matches (ZHOU00); both gravity ON. The deck blade in the coned configuration (L9, DT 0.01) gives tip edge -1.324 against ours
   -1.4255: ours 7.7 % LARGER, the same sign as Z8 [D].
7. **Frame / sign.** Zhou's edge is positive toward the trailing edge, -1.22 = toward the LE; ours -1.392 toward the LE: same direction. The tool prints the relative error of a negative
   reference with the opposite sign (L192 (c)); the gap above is hand-computed.
8. **Frequencies alone give the WRONG sign** (B27): Zhou's 1E 0.665 Hz is 4.3 % below the BD deck's 0.6946 and 3.0 % below ours (0.6856 Hz [D from L134 -1.29 %]), which would make his edge deflection LARGER than ours at equal loads. So the edge gap is not a stiffness story in Zhou's own frequencies; it is the loads and the unstated blade file (frequency set lies between the IEA report 0.642 Hz and the BD deck 0.695 Hz).
   **Z8 = structure (deck-like, L3 sign) + loads (+3.5 .. +10.6 %), within the digitisation error; no unexplained remainder is shown.**

Shared structure. Zhou's two codes share GEBT and the blade data, so their 0.05 m edge spread bounds the fluid model only: ours is 3.4 spreads away, the structural uncertainty of
his reference is NOT FOUND (no stiffness table in the paper).

### F.2 Z5 / Z6: why +1.5 pp in both, same sign

Decomposition using OpenFAST + SONATA BeamDyn in the SAME Zhou configuration (T38, loose coupled DT 0.01 = the scheme that carries no time-step artefact in the coned case,
L127-L130; gravity off; delta thrust / power -13.477 / -7.058 pp, BeamDyn x1e3 as rigid [T38 §11.4]) and our T71 run (-11.5427 / -6.8471 pp) [D]:

| quantity | ours - OpenFAST(loose, Zhou config) | OpenFAST - Zhou | total gap (T71) |
|---|---|---|---|
| Z5 thrust delta | **+1.934 pp** | -0.433 pp | +1.501 pp |
| Z6 power delta | **+0.211 pp** | +1.322 pp | +1.533 pp |

* Z5's ours-minus-OpenFAST part (+1.93) is the same quantity as D3 in CCBlade's definition (+1.494 N20, +1.458 N30, coned): our chain loses less thrust than OpenFAST + SONATA in both
  configurations. Zhou's value (-13.04) coincides with OpenFAST's tight-coupled value (-13.09, T38), which carries the DT artefact (scheme term +0.354 pp); the artefact-free loose value differs from Zhou by -0.43 pp. **Z5 is D3 seen in another configuration, not an independent row** [D].
* Z6's ours-minus-OpenFAST part (+0.21) is of the size of D1's CCBlade-definition diagnostic (+0.198 N20, +0.184 N30; below the 0.2 pp resolution). The remaining +1.32 pp is
  OpenFAST-BEM versus Zhou: OLAF with Zhou's own wake / regularisation moves the twin only by -0.075 pp (BEM -7.242 -> OLAF -7.167, Zhou -8.380) [M, T38 §11.3]; the rest is blade
  data, his code or scheme, none of which this repository can measure. **Z6 is not a gap between our chain and OpenFAST's.**
* Why the two gaps differ in sign from D1 / D2 in the nodal definition: Z5 / Z6 are CCBlade's integral; the nodal tools are coned-only (`PRECONE_DEG = -4`, T71 §2). In the CCBlade
  definition the coned D1 / D2 gap is +0.198, so Z6 (+0.21 vs OpenFAST) and D1 (+0.198) agree in sign and size.
* Caveats: T38's OpenFAST loose value is a coupled run at DT 0.01 of a different date, the Richardson extrapolation was not repeated for the Zhou configuration (NOT FOUND); the old-
  projector T32 gap shrank +2.341 -> +1.501 (thrust) and +3.388 -> +1.533 (power) between T32 and T71 (the sum of 17 src files, the `.so` and the presweep key, not shown to be the projector).

### F.3 Z9 (tip torsion)

Three reads of one quantity disagree by up to 0.45 deg (-3.76 / -3.33 / -3.32); Zhou's station, axis and Mp are unpublished (our Mp = 0 flips the sign, +1.69 deg, T38 §4.3), so the row
supports "the production strip read lands near Zhou", not "the torsion agrees" (T71 §10.4). The production strip read contains the TE-panel response (16-29 %, T36) that the box read
does not (4 %); no box read exists for the straight mesh (NOT FOUND).

---------------------------------------------------------------------------------------------------------------------------------------------------------------

## G. Audit of the diagnostics T32 - T77

Source: the task lines of `odd/tasks/l5-two-way.md` and the READMEs named there. "Prediction before" = a written prediction or pre-set reading before the number existed, as the task
line says ("-" = not stated in the line I read; I did not open every pre-set). "Discriminates" = the outcome separated hypotheses, "describes" = restated the gap.

| task | hypothesis tested | prediction before | outcome discriminates? | ruled out for good |
|---|---|---|---|---|
| T32 | gravity explains the Zhou delta / edge gaps | - (S15: needed for the same model) | yes | gravity on the means (<= 0.1 pp, 0.014 m) |
| T33 | field or read at 0.8 R | - | yes (field agrees, read does not) | structure-field mismatch at 0.8 R |
| T34 | HEAD reproduces the L5 numbers; suite | yes (1e-4) | bookkeeping | commit drift |
| T35 | TE-panel mode converges with refinement | gate: proxy must close | yes (does NOT converge N20-N40) | "it is a pure ring artefact" |
| T36 | cause of the TE-mode growth (H1 load, H2 operator, H3 panel, H4 mesh) | hypotheses listed | partly (loads on the panel + K_G x2) | node weighting of the rule |
| T37 | load introduction as a pressure law | - | describes (none converges) | pressure-law introduction |
| T38 | fluid model (BEM vs OLAF) explains Zhou | pre-set rules 13.4 / 14.3 / 14.4 | yes for the delta rows (DOES NOT); NOT DECIDED for rigid | fluid model for Z5 / Z6 / edge |
| T39 | TE panel near buckling | - (the 1 / (1 - 1/lambda) comparison is in the result: 2.83 predicted vs 1.99 measured) | yes (K_G alone x2) | K_SP |
| T40 | independent arbiter (CalculiX) | decision gates | yes, then the user declared | prestress sign / units |
| T41 | 0.95 R twist attribution | - | yes (ring read -0.984) | box vs BeamDyn: +0.036 |
| T42 / T45 | frame sign defect | - | yes (real defect, fixed) | hub radius |
| T43 / T48 / T49 | sensitivity of twist / edge gaps | pre-set README | sensitivity only | none |
| T44 | mechanism of the aero-model gap | variant order stated (UA first, skew / AoA34 only if UA did not move it) | yes (DT artefact) | UA / skew / AoA34 as the carrier |
| T46 / T51 | coupled effect of frame fix / presweep | **yes** (expectation confirmed) | yes | presweep sign |
| T52 / T53 | E1 / W3 diagnoses | - | partly | edge reading definition |
| T56 / T60 | TE panel physical? buckling factor | pre-set Part A / B | partly (B not evaluated) | a code defect (none shown) |
| T57 / T58 / T59 | follower loads close E1 / axial resultant | yes (T59 pre-set reading) | yes (E1 refuted in sign; axial +36 -> -78 kN) | follower as the E1 cause |
| T61 | box_skin estimator | yes (expectation (ii)) | yes (F1 passes by loads, D away) | box_skin as a closure |
| T62 / T63 / T64 / T66 | NaN strips; G1; ds / dr | partly | yes (T63 found a real defect) | NaN strips in the read window |
| T65 | D in the nodal definition | no pre-set README (disclosed) | yes (D1-D3 RED nodal) | the CCBlade-definition PASS as a result |
| T67 | pinned torque sense | - | yes (stale pin) | projector defect |
| T68 | per-row re-diagnosis, three coupled runs, BeamDyn same-load terms | pre-set, gates | yes for structure terms; the three coupled runs confirmed replays (D1 +1.93 vs +1.89; box transplant 0.05 pp) | loads as the carrier of F1 / E1; deck-SONATA for twist |
| T69 / T70 / T77 | N30 / N15 / repeat | pre-set mesh rule | confirmed T28 (L97, 2026-12-11) | mesh for every row but W2; run-to-run |
| T71 | Zhou rows on the corrected projector | pre-set rows | describes | none |
| T72 | double count in a tool | - | defect fix | - |
| T73 | sensitivity of D to each row | pre-set bands, gates | yes (D3 91 % deformation; D1 / D2 not) | structure as the carrier of D1 / D2 |
| T74 | non-mesh uncertainty | pre-set | yes (gap / u >= 178) | noise |
| T75 / T76 | E1 / W1 / D1 inner term; flap 7.4 % and L3 | pre-set | **T76 product answers H-A** (not read in its README) | - |

**The loop, frankly.** Since L5 opened, each coupled run re-measured the same eight rows with a different key or mesh and described the same gaps again: at least nine N20 coupled
runs since T46 (T46, T51, T59, T61, T64, T68 x3, T77) plus N15 / N30 (4-8 h each). The ones that discriminated were not runs: T33 (read vs field), T44 (a reference artefact), T63 (a real
defect), T68 §7 (BeamDyn under identical loads, which put the gaps on the structure side and located the loads as innocent), T73 (D3 91 % deformation, D1 / D2 not) and T76's stored
product (F1 = L3's section residual seen against SONATA). Redundant: T69 / T70 / T77 re-measured what T28 had already shown on 2026-12-11 (means and deltas 0.031 / 0.045 pp
inside, tip flap 0.346 %, twist outside) and ended with the same classification (W2 only); the T68 box / follower / both runs reproduced the replay and transplant predictions to 0.05 pp
and 2 %; the three N20 repeats of D1-D3 with different keys made the D gaps grow without a hypothesis that predicted them. In the task lines I read, the pre-sets are of readings and gates; a written
mechanism-and-sign prediction before the numbers appears in T46 / T51 (sign and size of the frame / presweep effect, "negative, within factor 3" confirmed), T59 and T61 (pre-set
expectations) and in T76 (H-A .. H-D, written after L180's numbers, as its section 1 discloses; deck / SONATA flap predicted -3.8 +- 1.5 pp, measured -4.14 %). **Never tested at all:** (1) the section arbiter for the yaml (L3 left
"deck vs SONATA vs yaml as written" undecided, then L5 took SONATA as reference without asking whether the shell or SONATA is right for the yaml); (2) the reverse swap, AeroDyn on OUR
geometry, which would separate "aero response" from hand-off and definition; (3) OpenFAST's own D rebuilt from its own node outputs (G-B4 failed, then the work moved on); (4) the
discretisation of q0 itself (T3 states the static twist depends on BeamDyn order / refine; its size is NOT FOUND); (5) the first-principles size of the nonlinear twist term (this document's
hand check captures 21 %); (6) a consistency test of L3 against L5 (this document's §0 item 2 took seconds). T75 and T76 were stopped mid-work and committed as left (L192).

---------------------------------------------------------------------------------------------------------------------------------------------------------------

## H. What can be closed now, and the minimal test plan

### H.1 With existing evidence (explained / not explained; no verdict is issued)

| row | explained by | evidence | not explained |
|---|---|---|---|
| F1 | shell sections 9.6 % stiffer in EI_flap than SONATA's (L3 +4.97 % vs deck, deck-SONATA -4.3 %), partly offset by missing nonlinearity (+2.2 %) | EB -8.15 % vs measured -7.4 .. -7.6 % (D, M); T76 | which section model is right for the yaml (L3 D1 input question); 1.4 pp to L9's -3.99 % (L9's reference was nonlinear BeamDyn) |
| E1 | linear 49 % (shell stiffer than SONATA by 4-5 %), nonlinearity 28 %, loads / closure 23 % | L180; EB -4.10 % (D) | the arbiter question again; loads / closure |
| W1 | linear 47 % (shear-centre / taper, T14 96 % pair), nonlinearity 51 % | L180, L117-L118 | the size of the linear term at the rated loads (no L3 anchor) |
| W2 | production ring read at the TE onset (read definition 99 % of the gap; box 0.004 deg, slab differs) | T68, T33, strip table (D) | N15 ring data |
| W3 | ring read of the TE panel -0.993 (152 %); box remainder = nonlinearity +0.448 (131 %) + loads -0.146 | T68 | W3 reference discretisation (T3) |
| D3 | F1 + E1 + W deformation terms 91.6 % (twist 65 %) | T68, T73 | +0.085 .. 0.094 pp (below 0.2 pp) |
| D1 / D2 | NOT explained: structure term has the opposite sign; the aero residual -1.10 pp is bracketed by definition levers, not attributed | §C.5 | everything |
| Z5 | same mechanism as D3 (+1.93 vs OpenFAST, -0.43 OpenFAST-Zhou) | D from T38 + T71 | convergence in the Zhou configuration |
| Z6 | OpenFAST vs Zhou +1.32 pp; ours vs OpenFAST +0.21 (< 0.2 pp resolution) | D from T38 + T71 | Zhou's blade / code |
| Z7 / Z8 | cancellation (flap); structure (deck-like blade, L3 sign) + loads (edge) | T38 §4.3, §7 | digitisation error, Zhou's averaging |
| Z9 | definitions: three reads disagree by 0.45 deg, Mp unpublished | T71 | - |

**The honest conclusion on the formulation limit.** The geometric nonlinearity (B5: F1 +2.2 %, E1 +2.4 %, W1 +0.24 deg, W2 +0.40, W3 +0.45; axial position B6 -1.5 m) cannot be tested
cheaply: CalculiX NLGEOM fails on the real layup (T10 / T13, L22), the TL path "was not usable as is" (T8 / T11 -> L25), and the only nonlinear numbers are BeamDyn's. T11 (L25) decided
to declare it with the BeamDyn nl - lin sensitivity. The evidence here supports reading it as a formulation limit of a linear shell, with the sensitivities in C.4; not diagnosing it
further is consistent with L25. The D1 / D2 rows are definition-limited (B15-B17); a further coupled run does not reduce a definition spread. Whether to declare either is the user's.

### H.2 Test plan (at most five, ordered by information per cost; predictions written now)

| # | test | hypotheses separated | predicted outcome (numbers / signs written beforehand) | cost | stop rule |
|---|---|---|---|---|---|
| 1 | **Section arbiter on the yaml as written**: per-station EI_flap, EI_edge, GJ of the yaml laminate by an independent thin-wall CLT integral (the tools of L3 B3-2, `laminate_a11`, `l3-outboard-section-stiffness.md` L14-L19), compared with `shell.json`, `sonata_yaml.json`, `deck_table.json` at eta 0.25-0.85 | H-A (which of shell / SONATA / deck is right), the L3 D1 input question, Z7 / Z8 | if the shell is right: shell within +-3 % of CLT at eta 0.25-0.65 in both EI, SONATA 8-12 % below in flap (0.88-0.91 of the deck), deck 4-5 % below the shell; if SONATA is right: shell +9 .. +12 % above CLT; if neither: all three spread > 5 % and the arbiter question stays | stored / analytic, hours of reading, no run | report the three ratios; do not choose; the user decides which reference stands |
| 2 | **AeroDyn on OUR mean geometry** (reverse swap) with node-output channels: OpenFAST fixed-geometry twin (T31 / T38 tooling) fed our mean deformation field, flex and rigid; output AeroDyn node loads, positions, Theta; rebuild RtAero by hand | H-E (definition) vs H-G (aero response) vs hand-off artefact, D1 / D2 / D3, Z6 | if the -1.10 pp residual is aero / definition: D1(AeroDyn on our field) = ours(V0) + 1.10 = **-3.26 +- 0.25** and D3 = ours - 0.09 = **-11.25 +- 0.2**; if it is a hand-off artefact: D1 within 0.2 of **-4.36**; reconstruction of its own RtAeroMxh from its own nodes to <= 0.05 pp (the gate G-B4 failed at 0.4-0.6) | OpenFAST minutes on the login node (T38 twins: 100-130 CPU-s each), no coupled run of ours | if D1 lands within 0.25 of -3.26: attribute to aero response / definition, stop coupled runs for D1 / D2; if within 0.2 of -4.36: audit the instrument, not the chain; else report unresolved |
| 3 | **W2 ring sampling on stored profiles** (+ N15 mesh build if allowed): ring-averaged read over +-1 chord on `t33/profiles.json` N20 / N30; box read at the strip; N15 ring map | H-C vs real mesh dependence of the panel mode | ring-averaged read: abs(N20 - N30) at 0.8 R <= **0.05 deg** (from 0.136); box read <= 0.01 deg; if >= 0.1 deg remains, the TE-mode amplitude itself depends on N (T35: 141.8 -> 150.8 -> 181.0 mm) | stored data, minutes; N15 mesh build minutes, no solve | one comparison, then stop |
| 4 | **q0's own discretisation**: BeamDyn standalone under the stored loads (T68 chain, 29 s per read) with order_elem / refine / element-count variants, plus the DT -> 0 order check on the stored runs | reference uncertainty of F1 / E1 / W3 | F1 / E1 change <= 0.5 %, W3 <= 0.05 deg; if W3 > 0.15 deg the 0.95 R reference is discretisation-limited (T3: static twist depends on order / refine because GJ falls to 7e4 N m^2 at the tip) | seconds .. minutes, login node | one table |
| 5 | **T73 recipe on the T71 (Zhou) field** with OpenFAST's Zhou-configuration profiles (needs a tool extension for the 0 / 0 mesh): band swaps of flap / edge / twist | Z5 = D3 mechanism | W1 + W2 bands move thrust delta by -1.0 .. -1.5 pp against the +1.93 pp ours-minus-OpenFAST part; flap swap -0.2 .. -0.3 pp (**G**, by analogy with D3's -1.33 and -0.24) | a 4-minute static replay job after a tool change (outside this task's surfaces) | only if the user wants Z5 closed beyond "same as D3" |

**Why no coupled run is needed.** Every question above is separated by a stored-data, analytic or static / twin computation: the structure terms by same-load BeamDyn vs shell
(already measured), the sections by the CLT arbiter, D's definition by the reverse swap, W2 by per-ring profiles. A coupled N20 run takes 4-5 h and re-measures the same rows; the
only thing a coupled run could add (the response of the structure to a corrected load direction) was predicted by the replay to 2 % (T68 R1). Nothing cheaper separates "nonlinear
shell term" from "linear stiffness" for the twist rows: that is the formulation limit, not a test.

---------------------------------------------------------------------------------------------------------------------------------------------------------------

## I. NOT FOUND (and what was assumed instead: nothing)

* Zhou's pitch, blade data (source, version, stiffness table), torsion station and reference axis, pitching moment, averaging window of Tables 4 / 6, whether Table 4 is the fixed or
  surge case [L98, T71 §4].
* AeroDyn node positions, orientations (`Theta`, TDzr per node) and per-node output of the q0 runs (T68 §4.3, §5 item 4); hence OpenFAST's D cannot be rebuilt in our definition.
* q0-style Richardson reference in the Zhou configuration (only DT 0.01 loose / tight, T38); the artefact-free OpenFAST + deck reference in the coned configuration (T47: "no
  artefact-free value").
* The q0 discretisation sensitivity (BeamDyn order / refine / DTBeam) of the twist at 0.95 R (T3 only says it depends).
* L3 anchors at the rated loads for the twist (S-7 and L117 are pure torque / tip-force cases); the shell's own full 6x6 / shear-centre profile on the current N20 (only D_F at four
  stations, pre-merge mesh, L117); a per-station thin-wall CLT EI_flap table (L3 "composite verification ~1 %" and EI_edge CLT +0.4 % are means).
* Ring-level data at N15; the box read on the N15 and Zhou-configuration meshes; mesh evidence for any Zhou row.
* Polars: which polar set the L5 case reads (the case points `blade_file` at the windIO yaml; L4 measured deck polars +0.28 / +0.39 % and yaml polars +1.76 / +1.40 % vs AeroDyn
  at the time; R1-R3 are -0.34 / +0.21 % now); not re-checked here.
* A nonlinear shell (CalculiX NLGEOM on the real layup fails; TL path unusable).
* Converged lambda_cr of the TE panel (T60, L163).
* The N20 root-search record (L188 (f)).

## J. Reproducing the arithmetic of this document (read-only, login node, seconds)

Environment: `scripts/aeroenv.sh python -I <script>`; the scripts were scratch files under `/tmp`, not kept; they read only these stored products:
`logs/l3v2/sections/shell.json` (`K`, `eta`), `logs/l3v2/p7n71/sections/sonata_yaml.json`, `logs/l3v2/bd_variants/deck_table.json` (26 stations, 6x6 K in the BeamDyn frame;
flap = K[4][4], edge = K[3][3], GJ = K[5][5]); `logs/l5_twoway/t64/long/means.npz` (`strips`: r, dr, chord, twist, Np, Tp ...; the three meshes: t70 N15, t64 N20, t69 N30);
`logs/l5_twoway/t68/bd_t64.json` (BeamDyn linear / nonlinear profiles, `z`); `logs/l5_twoway/t76/{bd_m5,shell_m5}.json`; `logs/l5_twoway/{t70,t64,t69}/long/spread.json`.
Method: (1) band means of ratios of diagonal K entries over eta 0.2-0.85; (2) Euler-Bernoulli tip deflection `int_0^L (L - z) M(z) / EI(z) dz` with `M(z) = sum_{s > z} f_s w_s (z_s - z)`,
f = Np (flap, K55) or Tp (edge, K44), w = dr, z = r - 3.97, L = 117 m; it reproduces T76's flap numbers (-8.15 / -4.01 / -4.31 vs -8.14 / -4.00 / -4.31 %); (3) -integral(w' v'') and
sum Np theta dz from the BDlin profiles; (4) twist increments at r/R from T76's `inc` arrays; (5) the strip-table differences of §E and the 0.948 interpolation weight; (6) gap
arithmetic of §A and §F.2. Nothing was written under `logs/` or any source tree.


---------------------------------------------------------------------------------------------------------------------------------------------------------------

## K. The SONATA numbers of sections 0-J beside the `cutoff_style` 0 table (added 2026-12-21, T8 part (b) of `odd/tasks/sonata-style0-adoption.md`; this document has no Log, so this dated section is the append-only record)

Sections 0-J are history and are NOT rewritten. Every SONATA number in them (B1 / B2 / B3, the section residuals 1.096 / 1.095 / 0.951 / 1.076, the Euler-Bernoulli tip -8.15 %, the same-load BeamDyn terms, the F.2 Zhou-blade statements) is a `cutoff_style` 2 number: SONATA's default, never overridden by the driver (T84, L200 of `odd/tasks/l5-two-way.md`). The style-0 table was built and the dependents re-measured (feature document L12-L19); both sets follow, with the source of each. Mesh / configuration: N20 shell field of run 11790528 as stored (`t64`), SONATA mesh 400, style 0 = T2 replicate 1, one load mesh, nothing mesh-converged. DECLARED UNCERTAINTY of the style-0 IEA-15 numbers, carried by reference (L11 of `odd/tasks/sonata-style0-adoption.md`; see also its L6, L8, L10): style-0 EI_edge is not mesh-converged at eta 0.45-0.50 (+1.41 % from SONATA mesh 300 to 400, +1.95 % from 400 to 500), eta 0.1 run-to-run scatter K 1.26e-5, net mesh mass excess within 0.5 % of M11 at 22 of 26 stations (0.10 +1.65 %, 0.20 +1.21 %) with its stiffness effect unmeasured, `noadh` unscreened, SONATA mesh 400 throughout; the shell is ONE mesh (N20) and nothing is mesh-converged.

| quantity quoted in sections 0-J | style 2 (as quoted above) | style 0 | basis, source |
|---|---|---|---|
| B1 shell / SONATA over 0.20-0.85: EI_flap / EI_edge / GJ / EA | 1.096 / 1.095 / 0.951 / 1.076 | 1.027 / 1.039 / **0.938** / 1.005 (GJ moves away from 1) | M, T5 D18 (L13) |
| F1 linear section-stiffness term (of the old q0, N20 `t64`) | -7.56 % (-1.134 m) | -2.23 % (-0.335 m); 0.23 pp beyond the +-2 % line (Q10) | M, T4 D10 (L15) |
| F1 nonlinear term; E1 linear / nonlinear | +2.21 %; -4.22 % / -2.41 % | +1.87 %; +1.04 % / -2.77 % (nonlinear terms moved 0.34 / 0.36 pp, outside the 0.3 pp band, unattributed) | M, T4 D10 |
| shell / SONATA tip flap, same loads (rotating; parked) | -7.61 % (-8.14 %) | -2.29 % (-2.49 %) | M, T4 D13 |
| deck / SONATA tip flap | -4.14 % | **+1.38 % (sign changes)** | M, T4 D13 |
| Euler-Bernoulli tip, shell / SONATA flap; edge | -8.145 %; -4.101 % | -2.345 %; -0.173 % (principal axes -8.440 / -2.823 -> -2.719 / +1.612) | R, T4 D14 |
| one-way gate (C11) shell / SONATA tip flap; edge; SONATA / deck tip flap | -3.99 %; -5.94 %; +3.91 % | +1.09 %; -1.04 %; -1.32 % | M, T4 C11 |
| 0.95 R twist gap shell / SONATA | about +20 % (wall_flow +26.5 %) | **still about +20 %** (wall_flow +20.4 %; `min_norm` +3.5 -> -1.2 %; coned pair `ours` nonlinear +32.0 -> +27.8 %, linear +50.3 -> +44.4 %): not closed by the table | M, T4 (L15) |
| B3 shear-centre / bend-twist: BeamDyn tip twist, full 6x6 (deg); C = BD(SONATA) - BD(deck) | -2.972; -20.1 % | -3.146; **-27.2 %** (shear-centre terms 11.4 -> 17.9 pp) | M, T5 D21 (L13) |
| band means shell / SONATA principal EI over 0.5-0.85 L (T13 chain, IEA-15) | flap 1.068 | flap 1.012 | M, T6 PART4 (L18) |
| the L5 rows against OpenFAST q0 (production, N20; ruler 100 (ours / ref - 1), band 5 %) | F1 -5.86 % RED, E1 -8.64 % RED; D1 / D2 / D3 nodal +9.45 / +9.43 / -8.31 % RED; W1 / W2 / W3 -56.54 / -9.18 / +17.76 % RED | **F1 -0.22 % PASS, E1 -3.43 % PASS**; **D1 / D2 / D3 nodal +10.78 / +10.76 / -9.71 % RED (farther)**; **W1 / W2 / W3 -58.00 / -13.04 / +13.95 % RED (W1, W2 farther; W3 closer, still RED)**; P1-P3 and R1-R3 PASS in both | M, T3 (L12); F1 closes by cancellation (linear -0.335 + nonlinear +0.280 + closure +0.023 m), the F1 / E1 PASS is a reading against a reference with the declared uncertainty, not a closure |
| Zhou configuration, OpenFAST + loose BEM tips (T7 R3, last revolution) flap / edge / twist | 14.4952 m / -1.5100 m / -3.7040 deg | 13.6756 m / -1.4308 m / -3.8307 deg (the study's own F.2 values come from T38 and are not re-read here) | M, T7 (L17) |
| Z5 thrust: part A (ours - OpenFAST) / part B (OpenFAST - Zhou), pp | +1.9345 / -0.4337 | +1.9431 / -0.4423 (unchanged at the 0.2 pp resolution) | R, T7 |
| Z6 power: D; part A / part B, pp | -7.0580; +0.2109 / +1.3218 | -6.7780; **-0.0691 (sign crosses) / +1.6019 (moved 0.28 pp)** | R, T7; prediction of the T7 README missed for Z5 D change, Z6 change and the Z6 part-A level |
| T86 band swaps (carrier `flex_bem_lc`): flap swap D3 / D1; whole twist D3 / D1; W2 D3 | -0.3731 / -0.5545; -1.1156 / -0.0599; -0.6792 | **+0.0292 / +0.0559 (flap swap crosses the resolution)**; **-1.5530 / -0.2999 (moved, larger)**; -0.8811 (moved) | R, T7 C07 |
| the six 8 D coupled-term rows (terms w8 / w8z; verdict) | all DOES NOT | tip flap **NOT DECIDED** (w8z term +0.0688 m vs gap +0.0652 m, 3.6 mm over, no resolution written for tip rows); delta_thrust / delta_power / flexible power / tip edge / tip twist DOES NOT; both delta rows moved 0.20-0.44 pp against the pre-set < 0.2 pp expectation | R, T7 (L19) |

What these side-by-side numbers are: arithmetic on re-measured tables, with the sources named; the study's causal readings ("explained by X with evidence Y") are NOT re-derived here and none is updated to style 0. In particular: the study's statement that the L3 residuals predict "~100 %, sign matches" (L3 vs deck -4 %, deck vs SONATA -4.3 %, measured -7.4 .. -7.6 %) is a style-2 statement; under style 0 deck / SONATA is +1.38 % (sign changes) and shell / SONATA -2.29 %, and no reading is drawn here. The Z5 / Z6 attribution stays OPEN (L19; the split moves 0.0-0.3 pp with the blade swap in one set and 0.7-2.9 pp with the choice of OpenFAST wake set; no cause shown). Not done: the T5d / T14 / T15 / T17 / T22-T24 / T27 / T28 cross-applications, the T47 re-base, the T30 / T31 splits, C05 (D10's factor predicts only their BeamDyn structure part, D, unmeasured); no flexible ladder, BeamDyn standalone or N30 on the adopted blade; the shell side was not re-run; no stiffness-only or mass-only swap (so which blade property moves Z6 is not shown). THE REPORT'S READING, quoted with its stated strength (`logs/sonata_style0/t8/REPORT.md` section 4.4, feature document L20; the worker's reading of the evidence, not an adoption, and the user's S2 rule, which of the three represents the physics, stays with the evidence): (1) style 2 is rejected as a representation of the yaml layer content on the spar-cap area evidence (strong: 7-9 % of the cap lost by a tool parameter, three independent references, closed-form cause; the deck inheriting that deficit in EA and EI_flap is moderate, inferred through one reproduction, N01); (2) style 0 is closest in cap area, EA and mass (strong for cap area and EA on IEA-15, moderate for mass); (3) the evidence does NOT support a single best table for all four stiffnesses: style 0 EI_flap is 0.940 of the independent thin-wall integral at 0.25-0.65 and 0.884 at 0.50 / 0.60 (cause not identified, not the cap area), its EI_edge carries about 2 % of unconverged mesh at 0.45-0.50, and GJ separates none of the three. The two measurements that would decide it do not exist: an independent 2D / 3D section solve of EI_flap and EI_edge at 0.25 / 0.40 / 0.50 / 0.60, and a 2021-pipeline SONATA run at `cutoff_style` 0 or NREL's own SONATA input (N01, Q2). Open questions Q1-Q10 of the feature document stay open and are not resolved here (Q1 whether style 0 replaces the SONATA reference text and q0, Q2 / N01 the deck's own `cutoff_style`, Q7 mesh evidence, Q10 the residual F1 linear term); adoption of the style-0 table is the user's decision, and no verdict, anchor, band, tolerance, registry entry or closure of this document is changed to style 0 by this entry.
