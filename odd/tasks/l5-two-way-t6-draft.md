# L5 two-way T6 closure — DRAFT (decided state of L84 / L85; not part of odd/tasks/l5-two-way.md)

Status 2026-12-11: the skeleton of 2026-12-10 (A, B, C kept) is brought to the state decided in L84 / L85: K_G key = reference coordinates
(`kg_use_deformed_coords` false), the L5 N20 number is run 11780239 (1e-6 limit, 60 s). Documentation only, no run, no number computed
here: every number is quoted from the Log entry (L#) or the file named in its cell/row. The parent merges it into odd/tasks/l5-two-way.md
or discards it; this file changes no task line.

Pending, and only this: T26 (flexible Zhou-configuration run, fills V14), T27 (twist-feedback 0 run, fills the torque / power
sensitivity of V8-V10), T28 (N30 run with the key false, fills the column `ours N30 (key false)` and the key-false N20-N30 band).
T29 (L5 case files and docs) changes no number here. Cells read `PENDING (T26)`, `PENDING (T27)`, `PENDING (T28)`; a sensitivity the
document never measured reads `NOT MEASURED`; `n/s` = not stated in the cited entry or file (named in the cell).

Mesh and case of every number (AGENTS physics discipline 9): merged gmsh mesh, `chord_divisions` 20 (33091 nodes / 33138 elements,
`span_aspect` 1, tip_cap True, web_min_thickness 0.001) and 30 (70681 coupling nodes); coned (CONE=true) except the Zhou rows (cone / tilt 0),
bem.structural_velocity on, deformed_precurve true, 60 s / 6000 windows. Convergence evidence: S6 band in L74 (N20 vs N30), measured with
the key TRUE at the preCICE limit of the time (11778983 vs 11779446); the key-false band is T28. Reference: OpenFAST + SONATA BeamDyn
[deck] (L3), 5 % relative ceiling (thesis-validation-plan S3; L65 applies it to means, deltas, tip flap/edge and twist), mesh band
1 % / 0.2 pp (S6).

## (A) Declarations (A1-A9 key-independent unless labelled; A10 the key)

- A1 | twist at 0.8 R is not mesh-converged in either read and is not a validation datum at either mesh | L74, L32. N20 -> N30,
  (N20 - N30)/|N30|: production 0.8 R -6.5 % (-2.182 -> -2.048 deg) [T5f: +6.6 %, 0.134 deg]; rigid-slab 0.6 / 0.8 / 0.95 R
  +1.6 / +8.7 / +7.8 % [T5f: -1.5 / -8.6 / -7.9 %]. The rigid-slab 0.8 R "PASS" at N20 (-0.06 %, L65; -0.71 %, L32) is RED at N30
  (+9.4 %, L74; +8.7 %, L32): L65 names it cancellation of two opposite errors (nonlinearity -0.401 vs structure +0.346 deg), not
  agreement. Production 0.6 R (+0.43 %) and 0.95 R (+0.32 %) are inside the band (L74). The same pattern repeats in two N20/N30 pairs
  (T5f pre-merge, T22 merged): they are independent of each other as meshes, but both are key TRUE, so they are not evidence about the key. Caveat (L74): one run per mesh; key-true tip-Y scatter about 1e-3 (L73).
  All A1 numbers are key TRUE (11778983 / 11779446, L74). Key-false N20 rigid-slab 0.6 / 0.8 / 0.95 R: -0.423 / -2.362 / -5.017 deg,
  -53.47 % RED / -1.94 % PASS / +36.65 % RED (logs/l5_twoway/t24/tight60_false_report.md:15-17); key true: L65 calls the 0.8 R PASS "two opposite errors,
  nonlinearity -0.401 vs structure +0.346 deg ... not agreement"; key false: the chain at tight60_false_report.md:95 gives nonlinearity
  -0.409 vs structure +0.341 deg at 0.8 R (rigid-slab read, N20, run 11780239). Key-false N20-N30 band: PENDING (T28).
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
  0.6 R twist is still RED, -0.387 vs -0.909 deg (-57.4 %, L65; -57.2 % at N30, L74; key false N20 -0.379, -58.30 %,
  tight60_false_report.md:18), and about half of the gap (BeamDyn
  nonlinearity) can be closed only by the T8 solver (L33, L34). The other half is model form with an arbiter not available (A2).

- A10 | the K_G(u) key is reference coordinates (`kg_use_deformed_coords` false) | L84 (a), L83, L56, L46, L55, L28, L81, L85; user choice
  "Referencia (false) (Recomendado)" (L84). Evidence of L84 (a) as written: the only test with a known answer is one-way N15 frozen
  loads 30 s: key false decays at -0.1010 +- 0.0025 /s against Rayleigh -0.1015 (L56); key true blows up after the 4th rebuild
  (> 1e6 m at 21.84 s, L46). Key true also died in the scale -1 run (L55) and at N30 before the 589508f9 filter (L28); key false in
  none. At N20, 1e-6, 60 s both are stable (L81). Formulation: with key true K_G is the only operator on X0 + u; the prestress that
  feeds it, K, K_SP, M and the loads stay on X0 (solvers.md:178-198, L70). Direction (a comparison across configurations, not one
  run: +0.052 % is the fixed-load dK_G effect on tip flap of L83, merged N20, from the coupled pair 11780238 / 11780239; -0.826 m is
  BeamDyn nl - lin of L25, pre-merge N20, channel a, rotating): opposite sign and "~1 % of the size" (L84's own wording; no ratio is
  computed here), so key true does not supply the geometric nonlinearity (L84). Mechanism of L83: the key effect is a local torsional effect at z ~93-116 m (r/R 0.8-0.99): dK_G
  changes the local twist by -0.34 deg at z 100 m, -0.27 at 107 m, +0.24 at 116 m (94-105 % of the dynamic twist change there),
  dalpha -0.2 to -0.3 deg, load at r/R 0.86-0.92 down 3-4 % (97 % of the integrated load change), hence tip flap -0.73 %, edge
  -0.84 %, thrust -0.48 %, torque -0.36 %; ||dK_G||/||K_G|| 0.217 %; the -0.73 % is the load path (fixed-load static effect of dK_G:
  tip flap +0.052 %, edge -0.160 %), a decomposition from the runs, not a computed closed loop (L83). Effect measured at 1e-6, 60 s
  (key true minus key false, % of |false|): power / torque -0.357 %, thrust -0.482 %, flex-rigid power delta -0.348 pp, thrust delta
  -0.433 pp, tip flap -0.728 %, tip edge -0.848 %, twist 0.6 / 0.8 / 0.95 R -2.20 / -1.72 / -0.86 % (L81;
  logs/l5_twoway/t24/tight60_table.md:9-23). NOT established (as written in L83, L84, L81): an independent K_G(u) reference (none exists
  in the repo); whether the local modes and the 2.4 rad rotations at z 102.4 m (L50) are the shell K_G formulation (translations only,
  no rotation block) rather than physics; the exact u of the rebuild (proxies within 4 % at the tip node); mode pairing 6-12; 1e-8
  convergence (one pair at 1e-6); whether T18 r1 (4th rebuild) is the same mechanism; the key-false N20-N30 band (L74 is key true
  only) = T28. Agreement with OpenFAST + SONATA was NOT used to choose (L84): its cells are mixed (flex-rigid power delta: false
  PASS, true RED; thrust delta both RED, false further from the reference; means both PASS, true nearer; tip flap / edge both RED,
  false nearer; rows V4-V7 below). L84 (a) rests on four things: the one-way known-answer test, the
  stability record (L56, L46, L55, L28, L81), the formulation argument (solvers.md:178-198, L70) and the direction test (L83 vs L25).
  Caveat written in the T21 task line (L56): the key-false control 11778206 is bounded to 30 s with no rebuild after step 1, consistent
  with the L50 mechanism, "deformed assembly vs rebuild not separated" and the negative-eigenvalue chain "still a proxy". Not a case of
  "key false is validated by the pass of V4".

## (B) Verdict table per S5 quantity

Reference = OpenFAST + SONATA BeamDyn [deck] (L32, L65). L5 column = key false, run 11780239 (1e-6, 60 s, N20; L84, L81); values from
logs/l5_twoway/t24/tight60_false_report.md (file F), tight60_table.md and tight60.md. Sensitivity column = key true at the same limit,
run 11780238 (tight60_true_report.md, file T; same tools, same rigid twin). `N30 (key true)` = L74 (run 11779446 vs 11778983, key true at
the earlier limit; a different configuration from the 1e-6 columns). `N30 (key false)` = T28. Rigid twin (same N20 mesh, 11779448; N30
identical, L74): 2.4890 MN / 19.9963 MN m / 15.8307 MW (L65). Percentages are the tool's, S5 band 5 %, relative to the reference, as
printed in F / T; `[x]` = vs the deck BeamDyn. Key-true minus key-false (tight60_table.md:9-24) is quoted where useful; no
percentage is recomputed here.

| id | quantity | reference | ours N20, key false, 11780239 (L5) | ours N20, key true, 11780238 (sensitivity) | ours N30 (key true, L74) | ours N30 (key false) | verdict (L5 column) |
|---|---|---|---|---|---|---|---|
| V1 | mean power | 15.311 [15.351] MW (L32) | 15.3978 MW, +0.57 % [+0.30] PASS (F:35,58) | 15.3428 MW, +0.21 % [-0.06] PASS (T) | +0.16 % PASS (L74) | PENDING (T28) | PASS; mesh band for key false pending T28 (the only band evidence, L74, is key true at 1e-4) |
| V2 | mean torque | 19.340 [19.391] MN m | 19.4495 MN m, +0.57 % [+0.30] PASS (F:37,60) | 19.3800 MN m, +0.21 % [-0.06] PASS (T) | +0.16 % PASS (L74) | PENDING (T28) | PASS; mesh band for key false pending T28 (the only band evidence, L74, is key true at 1e-4) |
| V3 | mean thrust | 2.184 [2.186] MN | 2.2361 MN, +2.37 % [+2.31] PASS (F:36,59) | 2.2254 MN, +1.88 % [+1.81] PASS (T) | +1.81 % PASS (L74) | PENDING (T28) | PASS; mesh band for key false pending T28 (the only band evidence, L74, is key true at 1e-4) |
| V4 | flex-minus-rigid power / torque | -2.726 / -2.717 % [-2.469 / -2.461] | -2.735 / -2.735 %: vs SONATA PASS (+0.3 / +0.7 % rel), vs deck RED (+10.7 / +11.1 %) (F:48,50,71,73) | -3.082 / -3.082 %: RED (+13.1 / +13.4 % rel) (T; L81) | power -3.131 %, RED +14.8 % rel (L74) | PENDING (T28) | PASS vs SONATA, RED vs deck; key-dependent (A10); mesh band for key false pending T28 (the only band evidence, L74, is key true at 1e-4) |
| V5 | flex-minus-rigid thrust | -11.780 % [-11.723] | -10.157 %, RED -13.8 % rel [-13.4] (F:49,72) | -10.590 %, RED -10.1 % rel (T; L81) | -10.649 %, RED (L74) | PENDING (T28) | RED; mesh band for key false pending T28 (the only band evidence, L74, is key true at 1e-4) |
| V6 | tip flap, axis read z 117 | 15.035 m; deck 14.583 (tip node) | 14.191 m, RED -5.62 %; node 14.095 RED -6.25 %, deck PASS -3.34 % (F:13,38,61) | 14.088 m, RED -6.30 %; node 13.993 RED -6.93 % (T) | 14.029 m, RED -6.69 % (L74) | PENDING (T28) | RED |
| V7 | tip edge, axis read | 1.567 m; deck 1.324 (node) | 1.435 m, RED -8.43 %; node 1.439 RED -8.12 %, deck RED +8.71 % (F:14,39,62) | 1.422 m, RED -9.20 %; node 1.427 RED -8.90 % (T) | RED -9.27 % (L74) | PENDING (T28) | RED |
| V8 | twist 0.6 R, production | -0.909 deg (OpenFAST RDzr: channel defined in L29; values in L32) | -0.379, RED -58.30 % (F:18) | -0.387, RED -57.39 % (T) | RED -57.2 % (L74) | PENDING (T28) | RED; gap split in A2 |
| V9 | twist 0.8 R, production | -2.409 deg | -2.144, RED -10.96 % (F:19) | -2.181, RED -9.44 % (T) | -2.048, RED -15.0 % (L74) | PENDING (T28) | RED; not a validation datum (A1) |
| V10 | twist 0.95 R, production | -3.672 deg | -4.270, RED +16.30 % (F:20) | -4.307, RED +17.31 % (T) | RED +17.8 % (L74) | PENDING (T28) | RED |
| V11 | twist 0.6 R, rigid-slab | -0.909 deg | -0.423, RED -53.47 % (F:15) | -0.432, RED -52.46 % (T) | n/s (band +1.6 %, L74) | PENDING (T28) | RED; not converged (A1) |
| V12 | twist 0.8 R, rigid-slab | -2.409 deg | -2.362, PASS -1.94 %, cancellation (F:16; L65) | -2.407, PASS -0.07 %, cancellation (T) | RED +9.4 % (L74) | PENDING (T28) | not a validation datum (A1) |
| V13 | twist 0.95 R, rigid-slab | -3.672 deg | -5.017, RED +36.65 % (F:17) | -5.395, RED +46.94 % (T) | n/s (band +7.8 %, L74) | PENDING (T28) | RED; not converged (A1) |
| V14a | Zhou rigid thrust / power (cone / tilt 0, key-independent BEM-only twin 11780192, N20) | 2.53 MN / 16.11 MW (L78, Zhou Table 6; test_blade_rated_twist.py:71-85) | 2.5445 MN +0.57 %, 16.3957 MW +1.77 %, both inside 5 % (L78); torque 20.7099 MN m (no Zhou value) | n/a (rigid, no K_G) | NOT MEASURED (rigid twin N20 only, L78) | NOT MEASURED (not in T28, which is the coned case) | PASS (rigid) |
| V14b | Zhou flexible thrust / power | 2.20 MN / 14.76 MW (L78) | PENDING (T26) | NOT MEASURED (T26 runs key false only) | NOT MEASURED | NOT MEASURED | PENDING (T26) |
| V14c | Zhou flex-minus-rigid thrust / power | -13.04 % / -8.38 % (L78) | PENDING (T26) | NOT MEASURED | NOT MEASURED | NOT MEASURED | PENDING (T26) |
| V14d | Zhou tip flap / edge / torsion | 13.86 m / -1.22 m / -3.60 deg (L78) | PENDING (T26) | NOT MEASURED | NOT MEASURED | NOT MEASURED | PENDING (T26) |
| V15 | tip twist (S5 names it); our value = last strip of the production profile, as `last_strip_ours_deg` in the report json | OpenFAST tip rotation -3.995 deg SONATA [-3.711 deck] (L3; tight60_false_report.json:13,33,647,744) | -4.0118 deg (tight60_false_report.json:648); key true -3.8314 (tight60_true_report.json:648); NOT MEASURED as a verdict: no percentage in any file, none computed here (the report md has no tip row; whether the last strip is the tip is not stated in the report) | -3.8314 deg, same status | NOT MEASURED (L74 has no tip twist) | NOT MEASURED | open (C10); not declared PASS / RED here |

Side by side: T5f (pre-merge mesh, L32) gives the same verdict for every coned row above except V4 (key-dependent) and the same N20-N30
pattern; "no L32 verdict changes" (L65). Key-true N20 in V1-V13 is the 1e-6 run 11780238; the 1e-4 run 11778983 is the one of L65 / L74.
Two different things are quoted about the limit. (i) Shift of each run itself between 1e-4 and 1e-6 (tight60.md:64): key true tip flap
+0.011 %, power delta +0.0065 pp; key false tip flap +0.053 %, power delta +0.033 pp (+1.2 % of that delta). (ii) Change of the KEY
EFFECT (true minus false) between the limits: deltas -0.026 / -0.026 / -0.011 pp (tight60_table.md:12-14, column "change of the effect 1e-6 vs 1e-4");
tight60.md:63 summarises it as <= 0.05 % on means and tip displacements, <= 0.027 pp on the deltas, <= 0.18 % on twist.
Mesh band N20 -> N30 (S6, L74, KEY TRUE only): INSIDE for means (power +0.043 %, thrust +0.062 %, torque +0.043 %), flex-minus-rigid
(power 0.042 pp, thrust 0.056 pp), tip flap (axis +0.41 %, node +0.42 %), tip edge (axis +0.06 %, node +0.12 %), twist 0.6 R +0.43 %
and 0.95 R +0.32 %; OUTSIDE for production twist 0.8 R and every rigid-slab twist (A1). Key-false band: PENDING (T28).
Key true vs key false against the same band as a criterion only (tight60.md:65, 1e-6): means, tip flap/edge and production twist 0.95 R
inside; the three deltas and twist 0.6 / 0.8 R (production and rigid-slab) and 0.95 R rigid-slab outside.

Cause, sensitivity and evidence per row (same ids):

| id | cause (as written) | torque / power sensitivity | evidence |
|---|---|---|---|
| V1-V3 | none needed (PASS) | n/a | L65, L74, L81, F, T, L32 |
| V4 | L5 key-false cell: vs SONATA the delta is PASS (-2.735 / -2.735 vs -2.726 / -2.717 %, +0.3 / +0.7 % rel, tight60_false_report.md:48,50); vs the deck it is RED (+10.7 / +11.1 % rel, diff -0.265 / -0.274 pp, tight60_false_report.md:71,73). The files give the SONATA-vs-deck input difference: 0.26 pp of torque (L3; tight60_false_report.md:83). No file states that this input difference is the cause of the deck RED, and no cause of the deck RED is written anywhere (not attributed). The text that follows explains the older pre-merge key-true excess (L36), not the L5 cell: channel needed: OFF gives -5.091 pp (+87 % RED); the remaining excess "carries the L4 BEM-vs-AeroDyn channel shortfall (our BEM gives ~61-70 % of AeroDyn's torque effect, cause open)" (L36 parent). Aero model alone -0.06 pp, field the rest (L29, straight N20) | this IS the thesis quantity. Channel +2.03 % of rigid torque/power (L36). Key: true minus false -0.348 pp at 1e-6 (tight60_table.md:12; L81), -0.321 pp at 1e-4 (L69); mechanism A10 | L36, L4, L29, L65, L69, L81, L83 |
| V5 | not attributed in the coned run: channel gives 65 % of AeroDyn's thrust effect, three changes at once (L36); straight shares L29 (cone 52 %, structure 39 %, aero 21 %) are superseded by T5f | torque/power: NOT MEASURED. Thrust: channel +1.71 % of rigid (L36). Key: thrust delta -0.433 pp true minus false (L81) | L36, L29, L81 |
| V6 | shell ~7 % stiffer in flap than linear BeamDyn SONATA (L3 model-form residual, S-2 +8.1 %), not the coupling. Gap splits. L5 run (key false 11780239, coned N20, tight60_false_report.md:88-98; steps along OpenFAST -> ... -> ours coupled): gap +0.844 m = reference closure +0.460, load -0.416, BeamDyn nl -0.338, structure +1.138, ours closure -0.000 (:92). KEY TRUE chains: N20 +0.934 m: closure +0.460, load -0.315, BeamDyn nl -0.330, structure +1.127, coupled vs static -0.008 (L32); merged N20 +0.949 m (key true 1e-4): +0.460, -0.289, -0.328, +1.127, -0.021 (L65). N30 (L77, cross-application 11780174 on key-true N30 loads): BeamDyn SONATA nl 14.816 m (lin 15.142) under our loads, 14.570 under AeroDyn loads; our N30 shell 14.008 under our loads, 13.760 under AeroDyn loads; structure -5.45 %, load +1.80 % (N20: -5.38 %, +2.12 %); N20 -> N30 under the same AeroDyn loads -0.10 %. The flap red is structural at both meshes, the load part is under 2.2 % (L77). Not repeated with key-false loads (the cross-application was run on the key-true runs) | NOT MEASURED in the coned run. Closest: structure swap +0.14 pp of the torque delta (L29, straight, superseded); structure feedback <= 0.11 m flap, 0.06 deg twist, no verdict change (L36) | L32, L65, L77, L29, L36 |
| V7 | structural at both meshes: BeamDyn SONATA nl edge -1.524 m (lin -1.486) under our N30 loads, -1.503 under AeroDyn loads; our shell -1.422 / -1.402; structure -6.69 %, load +1.43 % (N20: -6.75 %, +1.57 %) (L77); the older straight N20 decomposition (structure +45 %, cone +29 %, nl +34 %, load -41 %, closure +31 %, L29) is superseded for the coned case | NOT MEASURED. Closest: edge channel 1.3 m AeroDyn +0.89 %, ours -2.05 % torque, sign disagrees, not fed (L4) | L77, L29, L65, L4 |
| V8 | L5 run (key false, rigid-slab read, tight60_false_report.md:94): gap -0.486 deg = reference closure -0.004, load -0.010, nonlinearity -0.247 (+51 %), structure -0.229 (+47 %), ours closure +0.004 (key-true gaps: -0.483, L32 / T14; -0.476, L65). Key-true reading: nonlinearity (BeamDyn) about half; linear structure about half = shear-centre / bend-twist pair 96 %, torsion 9 % (A2) | PENDING (T27). Closest until then: twist swap -0.52 pp, radius swap -0.26 pp of the torque delta (L29, straight, superseded) | L65, L32, L34, L29 |
| V9 | components cancel, read-dependent (L29, straight); not mesh-converged (L74) | PENDING (T27) | L29, L74 |
| V10 | read-dominated (L29, straight N20: production vs rigid-slab read differ at 0.95 R; ours -3.939 vs -4.518 there); N20 rigid-slab -5.396 (key true, 1e-4, L65) / N30 band +7.8 % (L74) | PENDING (T27) | L29, L65, L74 |
| V11-V13 | read artefacts of the rigid-slab fit: opposite errors cancel at 0.8 R (L65); not converged (L74) | NOT MEASURED (declared; the T27 twist-feedback 0 run reads the production rows V8-V10) | L65, L74, L32 |
| V14a | rigid BEM-only; inside 5 % of Zhou Table 6 (L78). The older figure 16.327 MW / 2.525 MN (composite-bend-twist-verdict.md:873) predates the L4 BEM changes, not mixed (L78) | n/a | L78 |
| V14b-V14d | PENDING (T26) | PENDING (T26) | L78, T26 |
| V15 | what the Log says about the tip read: the tip strip "reads a merged ~1900-node group over z 115.9-117.0 and the tip twist does not converge in N (3.36 / 3.27 / 2.25 deg at N15/N20/N30); quote twist at r/R <= 0.95 only" (odd/tasks/l5-one-way.md:27-28, T35-F3, L62 of that document); the 0.95 R rows V10 / V13 are quoted in the S5 tip-twist role by this draft only as an open item (C10) | NOT MEASURED | l5-one-way.md:27-28, L3, tight60_false_report.json |

## (C) What is still needed to close

- C1 | K_G(u) key (T21/T24) | RESOLVED by L84 (a): reference coordinates (A10); the L5 N20 number is run 11780239. Still declared open (L81, L83, L84):
  no independent K_G(u) reference; the local-mode / 2.4 rad rotation question is the K_G shell formulation vs physics (L83, L50); 1e-8
  convergence and a repeat pair; whether T18 r1 is the same mechanism (neither reproduced nor excluded, L81); the key-false N20-N30 band
  is C9 (T28). Code and case side: T29 (L85: the code default is already false, config.py:443; the L5 case files opt in to true and
  are set to false; the F_cf deformed-coordinates statement of teoria_formulacion_fsi_rotor.md l.292 and l.799-801 vs the code, L84).
- C2 | T22 cross-application at N30 | RESOLVED by L77 (V6, V7: structure -5.45 % / -6.69 %, load +1.80 % / +1.43 % at N30; the +1.127 m
  structure term is a N20 number, L32 / L65, and holds as a percentage across N20-N30).
- C3 | Zhou secondary row (V14b-V14d) | T26 (key false, merged N20, settings of 11780239, against rigid twin 11780192). Decides V14 as a
  verdict row; until it is read V14 stays PENDING (T26).
- C4 | torque / power sensitivities | twist rows V8-V10: T27 (twist-feedback 0 run, T19 scale key); the rest (V5-V7 torque/power,
  V11-V13) are declared NOT MEASURED, thesis-validation-plan S3 "where it can move the thesis quantity" not met for them and stated so.
- C5 | 0.6 R twist (L33) | as L84 (c): declared split (T14, A2, A9); its nonlinear half moves to odd/tasks/nl-rotating-blade.md (T8). Not a
  claim that "atacar el twist 0.6 R antes" is satisfied beyond that statement.
- C6 | twist definition for L5 | RESOLVED by L84 (b): skin wall-length weights are already production (l3-v2-closure D8 / T69, 546acf7;
  section_contour.py:680, fsi_participant.py:1279; the runs log `weights skin_arc`, e.g. tight60_false_report.md:29). The AGENTS.md row
  "section rotation (twist)" (equal nodal weights "until L5 decides") is stale and is corrected at closure. L5 adds only: production
  read inside the S6 band at 0.6 and 0.95 R, outside at 0.8 R; rigid-slab outside at every station (L74; key true).
- C7 | step 4 one-way gate (S2) | as L84 (c): declared with the L9 reds as written (T1 done L7; T2 "done, gate NOT closed" L9: flap PASS;
  edge RED +11.95 % / -5.94 % (deck / SONATA); twist 0.95 R RED +28.5 % / +26.5 %; profile RED 53.7 % / 48.9 %; twist cause not isolated).
- C8 | bookkeeping at closure (parent) | T29 is done (L87), nothing of it remains. Remaining: merge or discard this draft; the status lines of T6,
  T21, T22, T24 and thesis-validation-plan T4/T5; the AGENTS.md "section rotation (twist)" row, stale per L84 (b) and corrected at closure
  (L87 does not list AGENTS.md among the T29 changes); the `PENDING (T26 / T27 / T28)` cells once those runs are read.
- C9 | key-false N30 band (T28) | N30 run with the key false (T22 N30 case otherwise, 1e-6, 60 s): stability, T23 report quantities, S6 band
  N20 (11780239) vs N30 per quantity. Fills the column `ours N30 (key false)` (all PENDING (T28) cells) and the key-false half of A1.
- C10 | tip twist for S5 (open, parent) | S5 names "tip twist"; the report prints twist at r/R 0.6 / 0.8 / 0.95 only. Our run 11780239 has only a
  `last_strip_ours_deg` -4.0118 in tight60_false_report.json:648 (OpenFAST tip rotation -3.995, :13, L3), without a percentage; the Log says the
  tip strip is not evidence and to quote twist at r/R <= 0.95 only (l5-one-way.md:27-28). Decision for the parent: read the last strip as
  the tip twist (percentage from the json values by the report tool), or declare the 0.95 R rows as the S5 tip-twist quantity with that
  Log entry; this draft does neither.
