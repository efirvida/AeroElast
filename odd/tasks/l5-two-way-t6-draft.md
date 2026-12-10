# L5 two-way T6 closure — DRAFT skeleton (not a decision, not a closure)

Drafted 2026-12-10 from odd/tasks/l5-two-way.md (T6, S5-S6; Log entries L3-L4, L9, L22-L25, L29, L32-L36, L59-L65, L68-L76), documentation only,
no run, no number invented. Every number below is quoted from the L# in its row. It is NOT part of odd/tasks/l5-two-way.md: the
parent merges it, or discards it, after the key decision.

Open at drafting: (1) the K_G(u) key `kg_use_deformed_coords` (T21/T24) is undecided, user L75 chose "C: medir más antes de decidir",
replicates running; (2) the T22 N30 cross-application (11780174) and the Zhou-configuration run (S5 secondary) are pending (L76).
Cells that depend on them read `PENDING (key)`, `PENDING (cross N30)`, `PENDING (Zhou)`; a sensitivity the document never measured reads
`NOT MEASURED`; `n/s` = not stated in the cited entry (the number exists only in a table file, not read for this draft).

Mesh and case of every number (AGENTS physics discipline 9): merged gmsh mesh, `chord_divisions` 20 (33091 nodes / 33138 elements,
`span_aspect` 1, tip_cap True, web_min_thickness 0.001) and 30 (70681 coupling nodes); coned (CONE=true), bem.structural_velocity on,
deformed_precurve true, 60 s / 6000 windows. Convergence evidence: S6 band in L74 (N20 vs N30). Reference: OpenFAST + SONATA BeamDyn
[deck] (L3), 5 % relative ceiling (thesis-validation-plan S3; L65 applies it to means, deltas, tip flap/edge and twist), mesh band
1 % / 0.2 pp (S6).

## (A) Key-independent declarations (write now)

- A1 | twist at 0.8 R is not mesh-converged in either read and is not a validation datum at either mesh | L74, L32. N20 -> N30,
  (N20 - N30)/|N30|: production 0.8 R -6.5 % (-2.182 -> -2.048 deg) [T5f: +6.6 %, 0.134 deg]; rigid-slab 0.6 / 0.8 / 0.95 R
  +1.6 / +8.7 / +7.8 % [T5f: -1.5 / -8.6 / -7.9 %]. The rigid-slab 0.8 R "PASS" at N20 (-0.06 %, L65; -0.71 %, L32) is RED at N30
  (+9.4 %, L74; +8.7 %, L32): L65 names it cancellation of two opposite errors (nonlinearity -0.401 vs structure +0.346 deg), not
  agreement. Production 0.6 R (+0.43 %) and 0.95 R (+0.32 %) are inside the band (L74). The same pattern repeats in two independent
  N20/N30 pairs (T5f pre-merge, T22 merged). Caveat (L74): one run per mesh; key-true tip-Y scatter about 1e-3 (L73).
- A2 | the 0.6 R twist gap is split, not closed | T14 (L34, f42157ec), L32, L65. Coned N20, rigid-slab read gap -0.483 deg (T14 task
  line): BeamDyn geometric nonlinearity 51 %, linear structure 47 % (L32); on the merged mesh the cross-application gives -0.476 deg,
  "about half nonlinearity, half linear structure" (L65). Linear-structure part (BeamDyn SONATA lin - shell lin, same T5f mean loads),
  rigid-slab N20 / N30 -0.228 / -0.230 deg: torsional stiffness 9 / 10 %, shear-centre + bend-twist pair 96 / 94 % (pair converged, its
  split not: +-0.075 deg N20-N30); load introduction 0.000; preload +0.006, closure +0.005 deg (L34, shares exceed 100 % by those two).
  Torsion is a tie (shell GJ / SONATA K66 0.98-1.06; shell / Bredt 0.98-1.02). The offset is the shear-centre one (SONATA K16/K26 moves
  BeamDyn -0.330 deg, shell shows ~27 % of it; K16/K26 scaled to the shell fraction closes 93-95 %). ~80 % builds between z 30 m and
  0.6 R. The beam reference is not an arbiter; the l3-v2 solid sits ~70 % of the way from SONATA to the shell (estimate, NOT measured
  at z 30-69). Parent reading (L34): nonlinearity (51 %, T8) + shell-vs-SONATA shear-centre position (47 %, model form).
- A3 | geometric nonlinearity is DECLARED with the BeamDyn nl - lin sensitivity (T11 decided, L25) | BeamDyn nl - lin on N20 loads,
  channel a, rotating: tip flap -0.826 m, twist at 0.95 R -0.794 deg (L25, from L22/L24). In the coned two-way tip-flap chain
  BeamDyn nl is -0.330 of the +0.934 m gap (L32, T5f N20) and -0.328 of +0.949 (L65). Support: our TL path is verified against the exact
  elastica (Sze strip, alpha 4: +0.01/-0.02 % at nx 128, L25) and against ccx on the isotropic proxy (rotating tip flap 1.766 vs
  1.816 m, -2.7 %, L23); our linear shell agrees with ccx linear at N20 within 0.1 % / 0.035 deg (L22). Open, declared: the TL flap
  softening is 22-28 % larger than ccx NLGEOM and its twist increment 35 % smaller at 0.8-0.95 R, which is right is not established
  (L24); ccx NLGEOM does not converge on the real layup (L22); the real-blade rated nonlinear solve is blocked by the thin outboard
  TE panel response (L16, L25). Rotating twist parked -> rotating is OPEN in the ccx comparison (L22).
- A4 | the flap / precurve channel is needed and stays on; the edge channel is not fed | T4 (L4), T7 (L8, opt-in key), T4b (L36).
  Static one-way, % of rigid (thrust / torque): AeroDyn channel +2.61 / +3.33, our BEM on the OpenFAST field +2.27 / +2.32; without the
  channel our two-way would report about -4.8 % torque vs OpenFAST -2.5 % (L4). Coned two-way N20 pre-merge mesh (L36): ON / OFF P 15.346 /
  15.025 MW, T 2.2265 / 2.1839 MN; channel +2.03 % torque/power, +1.71 % thrust of rigid (61 % / 65 % of AeroDyn); flex-minus-rigid
  Q/P ON -3.065 pp (+12.6 % rel RED), OFF -5.091 pp (+87 % RED); structure feedback ON - OFF: tip flap +0.114 m, twist 0.95 R
  -0.05 / -0.06 deg, no verdict change. Not attributed (three changes at once, N20 only). Edge/sweep not fed (S7): AeroDyn edge
  channel (1.3 m) +0.69 / +0.89, ours -0.67 / -2.05, sign disagrees (L4, unresolved).
- A5 | structural velocity in the BEM inflow is the default; guarded | T20 (L59, L62, L63), T25 (L68), S10. Without it the coupled flap
  oscillation grows (N15 +0.0301 +- 0.0017 /s, L59; no steady value at N20, L45); with it the N20 60 s run settles (revolution
  means equal to 6 digits, sigma -0.0043 +- 0.0044 /s, L62) and no L32 verdict changes. Default switched on by the user rule "el valor
  por defecto es el que mejores resultados fisicamente entregue" (L60, L63); one-way cases keep both keys false. Not shown: the CCBlade
  "NaNs at" lines placed in time (start-up hypothesis, L59, L62, L63); inertial and stress-stiffened solvers keep it off, not
  measured (L63). Guard (L68): RuntimeError if the displacement changes and the Velocity read is exactly 0.0; unit tests + a 50-window
  smoke only; not exercised firing in a coupled run; a Velocity lagging by a window would fire it spuriously.
- A6 | T5 (L27) is superseded | T5d (L29): the T5 cases ran a straight shell under the coned BEM (bem.cone_structure unset). T5f (L32)
  is the L5 measurement; L29's diagnosis chains (straight, N20) stay as diagnostics only, and L65 repeats the flap chain on the coned
  merged mesh. L65 also gives T23 minus T15 (same mesh, SV off, no web floor): power -0.06 %, thrust -0.13 %, flex-rigid power -0.06 pp.
- A7 | T13 (ccx-preCICE two-way) is future work | deferred in L22: ccx NLGEOM fails on the real layup and ccx linear rotating twist
  disagrees with shell and BeamDyn (parked -> rotating shift at 0.95 R: shell +0.675, BeamDyn +0.72, ccx -0.2 deg).
- A8 | the real-model rated nonlinear solve is future work | odd/tasks/nl-rotating-blade.md (T8; user L33 "Desarrollar el solver ahora",
  own document L35). Its status is whatever that document says; not re-read for this draft. L5 declares A3 meanwhile.
- A9 | the user's L33 condition and T14 (facts only; the user decides whether it is met) | L33 verbatim: "Atacar el twist 0.6 R antes".
  T14 (L34) split the gap (A2) and located its source (shear-centre offset, ~80 % built z 30 m-0.6 R). It did not reduce it: production
  0.6 R twist is still RED, -0.387 vs -0.909 deg (-57.4 %, L65; -57.2 % at N30, L74), and about half of the gap (BeamDyn
  nonlinearity) can be closed only by the T8 solver (L33, L34). The other half is model form with an arbiter not available (A2).

## (B) Verdict table per S5 quantity

Reference = OpenFAST + SONATA BeamDyn [deck] (L32, L65). Ours N20 = run 11778983, N30 = 11779446 (both key true, T22 snapshot for N30),
key-false N20 = 11779467 (L69). Band = 5 % relative unless stated. Rigid twin (same N20 mesh, 11779448; N30 identical, L74): 2.4890 MN /
19.9963 MN m / 15.8307 MW (L65). Key-false column: L69 gives percentages relative to the key-true run for means and twist; the flex-minus-rigid
rows are absolute. One draw per column; the key-true column carries a scatter about 1e-3 in tip Y (L73) and L69 mixes snapshots (L72): do
not use the key-false column to decide the key before the T24 replicates are read.

| id | quantity | reference | ours N20 (key true) | ours N30 (key true) | key-false N20 | verdict |
|---|---|---|---|---|---|---|
| V1 | mean power | 15.311 [15.351] MW (L32) | 15.3418 MW, +0.20 % [-0.06] PASS (L65) | +0.16 % PASS (L74) | 15.3926 MW, +0.33 % vs key true, PASS (L69) | PASS |
| V2 | mean torque | 19.340 MN m (L3) | 19.3787 MN m, +0.20 % PASS (L65) | +0.16 % PASS (L74) | +0.33 % vs key true, PASS (L69) | PASS |
| V3 | mean thrust | 2.184 [2.186] MN (L32) | 2.2253 MN, +1.88 % [+1.81] PASS (L65) | +1.81 % PASS (L74) | 2.2358 MN, +0.47 % vs key true, PASS (L69) | PASS |
| V4 | flex-minus-rigid power / torque | -2.726 / -2.717 % [-2.469 / -2.461] | -3.089 %, RED +13.3 / +13.7 % rel (L65) | power -3.131 %, RED +14.8 % rel (L74) | -2.767 %; vs SONATA PASS (+1.5 / +1.9 % rel), vs deck RED (L69) | PENDING (key) |
| V5 | flex-minus-rigid thrust | -11.780 % [-11.723] | -10.593 %, RED -10.1 % rel (L65) | -10.649 %, RED (L74) | -10.172 %, RED (L69) | RED (both sides) |
| V6 | tip flap, axis read z 117 | 15.035 m; deck 14.583 (tip node) | 14.086 m, RED -6.31 %; node 13.991 RED -6.94 %, deck PASS -4.06 % (L65) | 14.029 m, RED -6.69 % (L74) | 14.183 m, RED (L69) | RED (both sides) |
| V7 | tip edge, axis read | 1.567 m; deck 1.324 (node) | 1.422 m, RED -9.21 %; node 1.427 RED, deck RED +7.78 % (L65) | RED -9.27 % (L74) | 1.434 m, RED (L69) | RED (both sides) |
| V8 | twist 0.6 R, production | -0.909 deg (OpenFAST RDzr, L32) | -0.387, RED -57.4 % (L65) | RED -57.2 % (L74) | -0.380, RED (L69) | RED (both sides); gap split in A2 |
| V9 | twist 0.8 R, production | -2.409 deg | -2.182, RED -9.4 % (L65) | -2.048, RED -15.0 % (L74) | -2.146, RED (L69) | RED; not a validation datum (A1) |
| V10 | twist 0.95 R, production | -3.672 deg | -4.312, RED +17.5 % (L65) | RED +17.8 % (L74) | -4.268, RED (L69) | RED (both sides) |
| V11 | twist 0.6 R, rigid-slab | -0.909 deg | -0.432, RED -52.4 % (L65) | n/s (band +1.6 %, L74) | n/s | RED at N20; not converged (A1) |
| V12 | twist 0.8 R, rigid-slab | -2.409 deg | -2.407, PASS -0.06 %, cancellation (L65) | RED +9.4 % (L74) | n/s | not a validation datum (A1) |
| V13 | twist 0.95 R, rigid-slab | -3.672 deg | -5.396, RED +47.0 % (L65) | n/s (band +7.8 %, L74) | -5.019, +7.0 % vs key true (L69) | RED at N20; not converged (A1) |
| V14 | Zhou secondary row | rigid 2.53 MN / 16.11 MW, flexible 2.20 MN / 14.76 MW, tip flap 13.86 m, edge -1.22 m, torsion -3.60 deg (L76, test_blade_rated_twist.py:71-85, cone / tilt 0) | PENDING (Zhou) | PENDING (Zhou) | PENDING (Zhou) | PENDING (Zhou) |

Side by side: T5f (pre-merge mesh, L32) gives the same verdict for every row above and the same N20-N30 pattern; "no L32 verdict changes" (L65).
Mesh band N20 -> N30 (S6, L74): INSIDE for means (power +0.043 %, thrust +0.062 %, torque +0.043 %), flex-minus-rigid (power 0.042 pp,
thrust 0.056 pp), tip flap (axis +0.41 %, node +0.42 %), tip edge (axis +0.06 %, node +0.12 %), twist 0.6 R +0.43 % and 0.95 R +0.32 %;
OUTSIDE for production twist 0.8 R and every rigid-slab twist (A1). Key-false vs key-true against the same band (L69): means and tip
flap/edge inside, the three deltas and every twist outside.

Cause, sensitivity and evidence per row (same ids):

| id | cause (as written) | torque / power sensitivity | evidence |
|---|---|---|---|
| V1-V3 | none needed (PASS) | n/a | L65, L74, L69, L32 |
| V4 | channel needed: OFF gives -5.091 pp (+87 % RED); the remaining excess "carries the L4 BEM-vs-AeroDyn channel shortfall (our BEM gives ~61-70 % of AeroDyn's torque effect, cause open)" (L36 parent). Aero model alone -0.06 pp, field the rest (L29, straight N20) | this IS the thesis quantity. Channel +2.03 % of rigid torque/power (L36). Key: +0.32 pp (L69, one pair of runs; scatter L73) | L36, L4, L29, L65, L69 |
| V5 | not attributed in the coned run: channel gives 65 % of AeroDyn's thrust effect, three changes at once (L36); straight shares L29 (cone 52 %, structure 39 %, aero 21 %) are superseded by T5f | torque/power: NOT MEASURED. Thrust: channel +1.71 % of rigid (L36) | L36, L29 |
| V6 | shell ~7 % stiffer in flap than linear BeamDyn SONATA (L3 model-form residual, S-2 +8.1 %), not the coupling; N20 gap +0.934 m: closure +0.460, load -0.315, BeamDyn nl -0.330, structure +1.127, coupled vs static -0.008 (L32); merged mesh +0.949 m: +0.460, -0.289, -0.328, +1.127, -0.021 (L65). N30 split: PENDING (cross N30) | NOT MEASURED in the coned run. Closest: structure swap +0.14 pp of the torque delta (L29, straight, superseded); structure feedback <= 0.11 m flap, 0.06 deg twist, no verdict change (L36) | L32, L65, L29, L36 |
| V7 | no dominant cause (structure +45 %, cone +29 %, nl +34 %, load -41 %, closure +31 %; L29, straight N20); coned edge not decomposed (L65 splits only flap and 0.6 R twist) | NOT MEASURED. Closest: edge channel 1.3 m AeroDyn +0.89 %, ours -2.05 % torque, sign disagrees, not fed (L4) | L29, L65, L4 |
| V8 | nonlinearity (BeamDyn) about half; linear structure about half = shear-centre / bend-twist pair 96 %, torsion 9 % (A2) | NOT MEASURED. Closest: twist swap -0.52 pp, radius swap -0.26 pp of the torque delta (L29, straight, superseded) | L65, L32, L34, L29 |
| V9 | components cancel, read-dependent (L29, straight); not mesh-converged (L74) | NOT MEASURED (same L29 note as V8) | L29, L74 |
| V10 | read-dominated (L29, straight N20: production vs rigid-slab read differ at 0.95 R; ours -3.939 vs -4.518 there); N20 rigid-slab -5.396 / N30 band +7.8 % (L74) | NOT MEASURED (same L29 note as V8) | L29, L65, L74 |
| V11-V13 | read artefacts of the rigid-slab fit: opposite errors cancel at 0.8 R (L65); not converged (L74) | NOT MEASURED | L65, L74, L32 |
| V14 | PENDING (Zhou) | PENDING (Zhou) | L76 |

## (C) What is still needed to close

- C1 | K_G(u) key (T21/T24) | user L75 chose "measure more": replicates 11780166, 11780167 (1e-6, key true), 11780168 (1e-6, key false), 11780169,
  11780170 (1e-4, key false), read per the L73 verdicts (logs/l5_twoway/t24/divergence.md:113-120) over windows 301-400 against
  11779467. Decides: which column of V4, V6-V10, V13 is the L5 number, and the V4 verdict. Open from L69 (a) the two runs differ
  from window 11, before the step-663 rebuild (L73: a 5e-8 seed gives a burst in all six key-true runs, not explained), (b) 0.32 pp from a 0.15 % change of ||K_G|| unexplained, (c) one
  mesh, one point, 60 s. Decision is the user's (L75); no default change before it.
- C2 | T22 cross-application at N30 | 11780174 (L76, `--run-case-solid`, coupling mesh from the run's own generator params). Decides V6
  cause at N30 and whether the +1.127 m structure term holds across the band (the +1.127 m term: L32, L65).
- C3 | Zhou secondary row (V14) | rigid twin (key-independent) queued, flexible Zhou run (ZHOU00=true, CONE=false, tilt/precone 0)
  waits for C1 (L76). Decides V14 and whether the Zhou comparison is a verdict row or a declaration.
- C4 | torque/power sensitivities marked NOT MEASURED (V5-V13) | thesis-validation-plan S3 asks for them "where it can move the thesis
  quantity". Decision (user): measure (the twist-feedback scale key of T19 exists, L49, L55; no torque read exists for it in this
  document) or declare as not measured. The draft does not choose.
- C5 | 0.6 R twist (L33) | facts in A9; the user decides whether T14 satisfies "atacar el twist 0.6 R antes"; the nonlinear half waits for the T8
  solver (nl-rotating-blade.md).
- C6 | twist definition for L5 | production keeps equal nodal weights until L5 decides (AGENTS.md "section rotation (twist)"); V8-V13
  show the read matters at 0.8 R and 0.95 R (A1, L74). Decision (user); not taken here.
- C7 | step 4 one-way gate (S2) | T1 done (L7); T2 "done, gate NOT closed" (L9: flap PASS; edge RED +11.95 % / -5.94 % (deck / SONATA); twist 0.95 R RED
  +28.5 % / +26.5 %; profile RED 53.7 % / 48.9 %; twist cause not isolated). Close or declare with L9 as written, on the user's go-ahead.
- C8 | bookkeeping after C1-C7 | status lines of T6, T22, T24 and thesis-validation-plan T4/T5 are the parent's to edit; this draft changes
  none.
