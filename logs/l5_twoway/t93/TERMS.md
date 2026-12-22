# L5 T93 RULE (pre-set; written 2026-12-22 BEFORE any row of TERMS.md is filled; sha256 in `rule.sha256`; TERMS.md begins with these exact bytes)

Task T93 (`odd/tasks/l5-two-way.md`; S5 S12 S13 S14). REASONING task on STORED products: no job, no coupled run, no solver, no rebuild, no edit of any existing tool, test, source, default, anchor, band, tolerance, registry or store row. The only code is the one-off driver `t93_terms.py` (arithmetic on stored json / md, seconds, login node); test-first does not apply to it, its checks are internal identities that stop the run (section 8).

## 0. What I had READ before writing this rule (declared, so that the rule can be judged against it)

The T92 closing table and RESULT (gaps D1 / D2 -0.494, D3 +1.269 pp against style 0R; W1 / W2 / W3 +0.576 / +0.366 / -0.473 deg), `terms.json` of T92, `odd/tasks/l5-causal-study.md` A C D E H K, the log entries named in the task, T68 sections 3.4 / 7.2 / 9.6, T73 table, T74 budget, T80 / T80b README, T81 / T82 / T83 / T84 results, T86 table, T27 sensitivity. I had NOT computed any decomposition of section 4 and had not assigned a class to any row. Every threshold below is either an existing pre-set (0.2 pp, L185 (1); T82's 0.15 deg line is NOT used) or a definition that contains no number chosen from a result.

## 1. Rows, gap, columns

* Rows: D1, D2, D3 (nodal definition at X + U, flexible and rigid in the same definition, pp of rigid), W1, W2, W3 (production ring read at r/R 0.6 / 0.8 / 0.95, deg, mesh sense nose-down negative). D1 and D2 are one analysis (power = Omega torque; their values differ by <= 0.001 pp, closing table). The CCBlade-integral D rows are diagnostics and are not classed.
* Gap g = ours - reference, signed, in the row's unit. Ours = the production coupled run 11790528 (N20), with the N30 run 11791945 beside wherever stored. Reference column A = OpenFAST q0 of style 0R (T92); column B = q0 of style 0 (T84 / T3), beside A "to show what depends on the table". Style 2 is quoted only where a term was measured on it. Source of g, ours and q0: `logs/l5_twoway/t92/closing_table.json`.
* Every term carries: value (row unit, sign = contribution to g), source `file:line`, tag M (measured by a job) / D (derived by arithmetic on stored numbers, assumption named) / G (guessed), the blade table it was measured on, the mesh, and for a D row the evaluation order. A term measured only on the style-2 blade or only on style-2 reference fields is carried as such in its own column; transferring it to 0R is a DERIVED entry whose assumption is written beside it; it never turns tier M.
* Nothing is mesh-converged: every shell number is N20 (field t64) unless the N30 run is named; BeamDyn standalone numbers exist for the N20 field only; the SONATA tables are one build per station at mesh 400.

## 2. Resolution epsilon

* D rows: 0.2 pp (user decision L185 (1)).
* W rows: eps = sqrt(f^2 + s^2 + u^2), where f = the discretisation floor of the BeamDyn reference = the largest |variant - V0| of the row over ALL variants of `logs/l5_twoway/t82/table.json` except the three deliberate coarsenings O6, O8, R1; s = |N20 - N30| of the production row (stored, closing table); u = the Richardson uncertainty of the reference column (closing table). f was measured on the style-2 blade; for 0R it is carried, assuming the discretisation sensitivity in deg is the same because the tables of style 0 and 0R agree to <= 0.03 % from eta 0.65 to the tip (T92 RESULT section 4) where the 0.95 R twist is built.
* |g| <= eps: "below resolution", no class.

## 3. Term kinds (assigned BY NAME, never by size)

* F, formulation of linear shell + BEM + nodal definition against nonlinear beam + AeroDyn: (F-nl) geometric nonlinearity = BDlin - BDnl of the same row on the same blade table (a linear shell has none by construction); (F-ax) the second-order axial shortening that a linear shell's node positions lack, as the nodal-lever term; (F-aero) the difference of the two aerodynamic formulations measured on identical geometry with our load direction following the deformed section (T80b), only the part not named elsewhere.
* I, implementation (changeable in our code without leaving the formulation family): (I-dir) the applied load direction does not follow the deformed section (dead against follower, T80b / T68); (I-read) the production twist estimator minus the comparator read of section 4.2; (I-mp) Tp direction / Mp axis (partial follower), whenever a value exists; (I-hand) the replay-against-run closure.
* U, not attributed: the linear section difference (shell comparator read - BDlin), the loads-and-closure term (BDnl - q0), any term whose pieces are not separated by a stored measurement (the "deformation seen by AeroDyn", the follower-minus-AeroDyn remainder after F-ax).
* Reference-side uncertainty (T82 floor, DT extrapolation) is not a term; it is inside eps.
* Cancellation: "terms that cancel do not count as attribution". Two terms of opposite sign each larger than eps in the same row are reported as a cancelling pair; the pair is never counted as carrying the gap.

## 4. Decomposition conventions

4.1 D rows (evaluation order O1, the only order measured for the 0R column): g = [replay closure: run minus replay of its own mean field] + [ours dead - AeroDyn on OUR mean field] + [AeroDyn on our field - q0]. The middle bracket is reference-independent (T80 / T80b, N20, our field) and is split into I-dir = ours dead - ours follower and the follower remainder = ours follower - AeroDyn, of which F-ax is the lever offset measured on this field (T65 / L176 (e), dead mode) and the rest is U. The last bracket is the "deformation seen by AeroDyn": tier M as a number (stored T80 twin minus stored q0), kind U as a split. Order O2 (ours at the reference field, T68 V5 / V5f) exists for the style-2 reference only and is shown beside; the difference of the two orders in a term is the interaction and is reported; a class that depends on a term whose two orders differ by more than eps is flagged "order-dependent". The channel split of the deformation term (flap, edge, W bands, axial) is DERIVED (tier D): S_c x rho_c x t, with S_c the per-degree (per-metre) sensitivity of our chain from the T83 / T73 band swaps (style-2 fields), rho_c = (band mean offset) / (station offset) of the same swap, t the term of the row; assumption: linear response in amplitude (T76 section 6 measured it for the flap channel to 1.7 % / 0.8 %; not tested for twist).

4.2 W rows: g = (production ring read - box_skin read) [I-read] + (box_skin read - BDlin) [U, "lin"] + (BDlin - BDnl) [F-nl] + (BDnl - q0) [U, "clo"], all N20, BeamDyn on the blade table of the column and the production loads t64. The comparator is the box_skin read because it is the only read that passes C3 (purity against the measured trailing-edge-panel bulge) on all three meshes (T83); this choice uses no OpenFAST, BeamDyn or Zhou value. The T68 / T92 convention (rigid-slab read as comparator) is shown beside it, term by term; the sum of both is the same g. A row-definition closure (the T83 single-ring read at the row station against the stored row value) is shown if it exceeds 1e-3 deg.

## 5. Class procedure (the class of a row is the FIRST clause that holds)

Let c = sum of the tier-M F terms (signed); c_same = c if sign(c) = sign(g), else 0; i* = the largest |t| among tier-M I terms with sign(t) = sign(g) and |t| > eps (0 if none); a "hidden" non-F term is any tier-M non-F term with |t| > eps.

1. FORMULATION LIMIT: sign(c) = sign(g), |g - c| <= eps, there is no hidden non-F term, no cancelling pair, and every F term used is tier M.
2. OPEN DEFECT (implementation): i* > 0 and i* >= |c_same|.
3. PARTLY: |c_same| > eps. The share c_same / g, the remainder g - c_same and its named candidates (tier D / G, labelled) are given.
4. Otherwise (the F terms of tier M carry <= eps of the gap with the gap's sign):
   4a. OPEN DEFECT (remainder): every piece of the gap is measured at tier M, none is F, and the remainder exceeds eps with no F candidate named at any tier;
   4b. NOT DECIDABLE FROM STORED DATA: a piece of the gap is measurable only by a measurement not stored; the ONE measurement is named with its prediction (numbers written in the same document, before the run is ever made) and cost.

A class computed on a column other than A is labelled with its column. The class of a row is never changed to close it; OPEN DEFECT and NOT DECIDABLE are valid results.

## 6. Effect on rated power, torque and thrust (item 3 of the task)

For every row classed FORMULATION LIMIT or PARTLY: (a) the measured effect of the row's WHOLE gap = the stored band / channel swap of T73 (nodal, N20, style-2 reference fields), D1 / D2 / D3 in pp of rigid (= % of rigid for power, torque, thrust, because the rigid values are common), with T86 (CCBlade integral, Zhou 0 / 0 field) and T27 (twist feedback 0, old projector) as scale checks; (b) the DERIVED effect of the F share = S_c x rho_c x t_F; (c) "NOT MEASURED" where no stored swap exists (in particular no coupled run with a nonlinear structure exists, so the effect of F-nl on any rated quantity is tier D at best).

## 7. The three decisions of item 4

Each is written as a physics statement with its evidence (source, tier) and is split into "what the stored evidence decides" and "NOT DECIDED, because ...". None is a choice among options and none changes the production default, the S5 row definitions, or any band.

## 8. Internal checks that stop the driver (it exits non-zero)

(i) every D / W decomposition sums to g within 1e-3 (pp / deg) or the residual is shown as a closure term; (ii) every cited `file:line` exists and the cited line contains the quoted needle; (iii) T83 / T92 / T68 / T80 cross-reads agree where two products carry the same number (tolerances in the driver); (iv) the T82 floor reproduces the T82 sentence values (W3 0.2010 for G4).
---

# L5 T93 TERMS (2026-12-22): the open rows split into method terms against the style-0R reference

Above this line: the pre-set RULE, byte for byte (`RULE.md`, sha256 in `rule.sha256`, written 2026-12-22T12:59:35Z before any row was filled; `t93_terms.py` checks the hash on every run). Below: the generated tables (`t93_terms.py` / `t93_tables.py`, one-off arithmetic on stored json and md, seconds on the login node, test-first not applicable, identities of RULE section 8 stop the run) and my reading. Nothing was run, submitted, rebuilt or edited outside `logs/l5_twoway/t93/`. Specs covered: **S5** (D rows by attribution at 0.2 pp, every red with cause and torque / power / thrust sensitivity), **S12** (is the difference the numerical method or our implementation), **S13** (no 5 % band on the flexible-minus-rigid deltas: classes by terms, not by percentage), **S14** only for the OpenFAST comparison (the same principle: a difference counts as a method limit only if a measured method term carries it); the Zhou rows Z5-Z9 are NOT covered (T94).

Mesh statement (AGENTS rule 9): every shell number is the N20 field t64 of run 11790528, the N30 run 11791945 only where its value is stored (row values, gaps, reads); every BeamDyn number is BeamDyn standalone on the N20 field's loads on the blade table named in the column (one SONATA build per station, mesh 400); T82 floors were measured on the style-2 blade; nothing is mesh-converged. Flags carried from T92 into every 0R number: the OpenFAST-level control CO was NOT met as pre-set (window diagnostics 1.07e-2 against 1e-4; the nine row values within 2.9e-6, post hoc), the K matrix of station 0.50 was symmetrised by the parent's ruling, and 0.50 is the station whose SONATA mesh is not converged (`logs/l5_twoway/t92/RESULT.md` sections 3 and 8). Not independently reviewed.

## 0. Result in brief

| row | class, column A (q0 style 0R) | column B (style 0) | what carries / what points | tier-M formulation share of the gap |
|---|---|---|---|---|
| D1 = D2 (g -0.494 pp) | **OPEN DEFECT (implementation)** | same | the applied load does not follow the deformed section: -1.895 pp, 3.8 x the gap, against +0.402 (nodal lever, formulation, dead mode only), +0.716 (follower-minus-AeroDyn remainder, not separated), +0.261 (deformation seen by AeroDyn); with the direction following, the row gap against 0R is +1.38 pp (replay of the mean field) / +1.44 pp (coupled follower run), on the other side | 0 (the only tier-M F term, +0.402, has the opposite sign) |
| D3 (g +1.269 pp) | **NOT DECIDABLE FROM STORED DATA** (ORDER-DEPENDENT: PARTLY under order O2, style 2) | same | the aero side is closed to 0.058 pp once the direction follows; the whole gap sits in the deformation seen by AeroDyn (+1.815 pp), whose split (read, nonlinearity, linear section) exists only as our-chain derivations (tier D) and our chain's gain differs from AeroDyn's by 1.68 x | 0 (F-aero -0.058) |
| W1 (g +0.576 deg) | **PARTLY** | PARTLY | geometric nonlinearity +0.209 deg (36 %); unattributed linear section term +0.267 (46 %), read +0.094 (16 %) | 0.36 |
| W2 (g +0.366 deg) | **PARTLY** (mesh-open row) | PARTLY | nonlinearity +0.358 (98 % gross) but a cancelling pair of unattributed terms: read -0.299 against linear +0.331, the read member moves 0.128 deg between N20 and N30 | 0.98 |
| W3 (g -0.473 deg) | **OPEN DEFECT (implementation)** | OPEN DEFECT | the production ring read of the trailing-edge panel: -0.994 deg = 2.1 x the gap, against nonlinearity +0.427 of the opposite sign | 0 |

No row is FORMULATION LIMIT. The classes do not change between style 0R and style 0 (and D1 / D2 / D3 do not change with style 2). Two things do depend on the table: the size of the "deformation seen by AeroDyn" (D1 +0.381 -> +0.333 -> +0.261 pp, style 2 -> 0 -> 0R; D3 +1.558 -> +1.746 -> +1.815) and, in the beside rows where the read term is removed, the class of the W3 box_skin-read row (PARTLY on 0R, FORMULATION LIMIT on style 0, by a margin of 0.04 deg between a 0.247 deg term and eps 0.208 deg).

## 1. Rows, gaps and resolution (RULE sections 1-2; sources: `closing_table.json`, `t82/table.json`)

| row | g = ours N20 - q0 0R | g N30 | g style 0 | g style 2 | eps | how eps is built | g / eps (0R) | source |
|---|---|---|---|---|---|---|---|---|
| D1 = D2 (nodal, pp) | -0.4942 | -0.5067 | -0.4221 | -0.3745 | 0.2000 | user decision L185 (1) | 2.47 | logs/l5_twoway/t92/closing_table.json:214 |
| D3 (nodal, pp) | +1.2693 | +1.2267 | +1.2002 | +1.0120 | 0.2000 | user decision L185 (1) | 6.35 | logs/l5_twoway/t92/closing_table.json:478 |
| W1 (deg) | +0.5764 | +0.5749 | +0.5449 | +0.5135 | 0.0225 | f 0.0225 (G1, T82 floor, style-2 blade) ; s 0.0015 (N20-N30) ; u 3.7e-05 | 25.57 | logs/l5_twoway/t92/closing_table.json:742 ; logs/l5_twoway/t82/table.json:266 |
| W2 (deg) | +0.3663 | +0.4833 | +0.3279 | +0.2209 | 0.1288 | f 0.0536 (G2, T82 floor, style-2 blade) ; s 0.1171 (N20-N30) ; u 6.9e-05 | 2.84 | logs/l5_twoway/t92/closing_table.json:808 ; logs/l5_twoway/t82/table.json:294 |
| W3 (deg) | -0.4726 | -0.4599 | -0.5291 | -0.6519 | 0.2014 | f 0.2010 (G4, T82 floor, style-2 blade) ; s 0.0127 (N20-N30) ; u 2.5e-04 | 2.35 | logs/l5_twoway/t92/closing_table.json:874 ; logs/l5_twoway/t82/table.json:349 |

T82 floor, per row, all non-coarsening variants (deg; V0 = q0's own discretisation; measured on the STYLE-2 BeamDyn blade, N20 loads t64; carried to 0R by the assumption of RULE section 2):

| variant | dW1 | dW2 | dW3 |
|---|---|---|---|
| O6 (coarsening, excluded) | -0.1279 | +0.1921 | -0.4376 |
| O8 (coarsening, excluded) | -0.0018 | -0.0129 | -0.1035 |
| O12 | -0.0008 | +0.0079 | +0.0693 |
| O14 | +0.0001 | +0.0118 | +0.1106 |
| R1 (coarsening, excluded) | -0.0091 | -0.0281 | -0.0355 |
| R4 | +0.0031 | +0.0065 | +0.0073 |
| R8 | +0.0036 | +0.0081 | +0.0092 |
| O14R4 | +0.0027 | +0.0158 | +0.1106 |
| G1 | -0.0225 | -0.0089 | -0.0153 |
| G2 | -0.0023 | +0.0536 | +0.1690 |
| G3 | -0.0023 | +0.0363 | +0.1875 |
| G4 | +0.0015 | +0.0483 | +0.2010 |

## 2. D rows: term tables (evaluation order O1, RULE 4.1; nodal definition at X + U, N20 field t64 of run 11790528, one mesh)

Reading of the columns: value = contribution to g = ours - reference (pp of rigid). A = q0 style 0R, B = q0 style 0, C = q0 style 2. The terms I-hand, I-dir, F-ax, U (follower remainder) and F-aero do NOT depend on the reference table (they are measured on OUR field, T80 / T80b); only U-def depends on it.

### 2.1 D1 = D2

| term | kind | tier | A (0R) | B (style 0) | C (style 2) | blade / mesh | source (file:line) | note |
|---|---|---|---|---|---|---|---|---|
| I-hand: coupled run - replay of its own mean field | I | M | +0.0211 | +0.0211 | +0.0211 | N20 ; N20 | logs/l5_twoway/t92/closing_table.json:206 ; logs/l5_twoway/t80/t80b.json:10 | run 11790528 against the T80b replay (24-azimuth mean field) |
| I-dir: ours dead - ours follower (same field) | I | M | -1.8948 | -1.8948 | -1.8948 | N20 mean field ; N20 | logs/l5_twoway/t80/t80b.json:10 | T80b A1; load direction does not follow the deformed section |
| F-ax: nodal lever (linear-shell node positions lack the 2nd-order shortening) | F | M | +0.4025 | +0.4025 | +0.4025 | N20 mean field ; N20 | logs/l5_twoway/t68/README.md:49 | measured in dead mode on THIS field (L176 e); follower-mode value on this field NOT measured (coupled follower field: +0.834) |
| U: ours follower - AeroDyn, minus F-ax | U | M | +0.7159 | +0.7159 | +0.7159 | N20 mean field ; N20 | logs/l5_twoway/t80/t80b.json:122 ; logs/l5_twoway/t68/README.md:49 | polars / Cm / UA_Mod 3 moment, tip-hub loss, BEMT vs CCBlade, Tp / Mp axis: NOT separated (T80b 9.3) |
| U-def: AeroDyn on OUR field - q0 (deformation seen by AeroDyn) | U | M | +0.2610 | +0.3331 | +0.3807 | N20 field; q0 style 0R ; N20 | logs/l5_twoway/t80/t80b.json:3 ; logs/l5_twoway/t92/closing_table.json:214 | number is M (stored T80 twin minus stored q0), its split is tier D only; instruments differ (T80 ModCoupling 1 fixed geometry vs q0 coupled ladder): offset NOT measured; G-T80b failed as pre-set |
| **sum = g (N20 coupled run)** | | | **-0.4942** | **-0.4221** | **-0.3745** | | closing_table.json | identity checked to 1e-9 |
| class by RULE 5, column A (0R) | | | OPEN DEFECT (implementation) | | | | | c(F, tier M) +0.4025, i* 1.8948, hidden non-F terms: 3, cancelling pairs: 3 |
| class by RULE 5, column B (style 0) | | | OPEN DEFECT (implementation) | | | | | same terms except U-def |
| class by RULE 5, column C (style 2) | | | OPEN DEFECT (implementation) | | | | | same terms except U-def |

N30 beside: g(0R) = -0.5067 (N20 -0.4942; step -0.0124, inside the S6 0.2 pp band); BeamDyn / replay terms exist for N20 only: the N30 decomposition is NOT MEASURED.

### 2.2 D3

| term | kind | tier | A (0R) | B (style 0) | C (style 2) | blade / mesh | source (file:line) | note |
|---|---|---|---|---|---|---|---|---|
| I-hand: coupled run - replay of its own mean field | I | M | -0.0081 | -0.0081 | -0.0081 | N20 ; N20 | logs/l5_twoway/t92/closing_table.json:470 ; logs/l5_twoway/t80/t80b.json:10 | run 11790528 against the T80b replay (24-azimuth mean field) |
| I-dir: ours dead - ours follower (same field) | I | M | -0.4799 | -0.4799 | -0.4799 | N20 mean field ; N20 | logs/l5_twoway/t80/t80b.json:10 | T80b A1; load direction does not follow the deformed section |
| F-aero: ours follower - AeroDyn (thrust has no lever, no moment) | F | M | -0.0579 | -0.0579 | -0.0579 | N20 mean field ; N20 | logs/l5_twoway/t80/t80b.json:124 | BEM vs BEMT / UA on identical geometry with the direction following; below eps |
| U-def: AeroDyn on OUR field - q0 (deformation seen by AeroDyn) | U | M | +1.8153 | +1.7461 | +1.5580 | N20 field; q0 style 0R ; N20 | logs/l5_twoway/t80/t80b.json:3 ; logs/l5_twoway/t92/closing_table.json:478 | number is M (stored T80 twin minus stored q0), its split is tier D only; instruments differ (T80 ModCoupling 1 fixed geometry vs q0 coupled ladder): offset NOT measured; G-T80b failed as pre-set |
| **sum = g (N20 coupled run)** | | | **+1.2693** | **+1.2002** | **+1.0120** | | closing_table.json | identity checked to 1e-9 |
| class by RULE 5, column A (0R) | | | NOT DECIDABLE FROM STORED DATA | | | | | c(F, tier M) -0.0579, i* 0.0000, hidden non-F terms: 2, cancelling pairs: 1 |
| class by RULE 5, column B (style 0) | | | NOT DECIDABLE FROM STORED DATA | | | | | same terms except U-def |
| class by RULE 5, column C (style 2) | | | NOT DECIDABLE FROM STORED DATA | | | | | same terms except U-def |

N30 beside: g(0R) = +1.2267 (N20 +1.2693; step -0.0426, inside the S6 0.2 pp band); BeamDyn / replay terms exist for N20 only: the N30 decomposition is NOT MEASURED.

### 2.3 Order O2 (ours evaluated AT the reference field, T68 instrument, style-2 carrier_fo only): the interaction

| row | O1 aero term at OUR field (dead) = ours dead - AeroDyn | O2 aero response at OpenFAST's field (V5 residual, dead) | interaction (O1 - O2) | O1 follower term | O2 follower response (V5f residual) | interaction (follower) | O1 'deformation seen by AeroDyn' (q0 style 2) | O2 structure term (V0 - V5) | source |
|---|---|---|---|---|---|---|---|---|---|
| D1 | -0.7763 | -1.0988 | +0.3225 | +1.1184 | +1.0095 | +0.1090 | +0.3807 | +0.7033 | logs/l5_twoway/t80/t80b.json:3 ; logs/l5_twoway/t68/README.md:215 ; logs/l5_twoway/t68/README.md:220 |
| D3 | -0.5378 | +0.0943 | -0.6321 | -0.0579 | +0.5033 | -0.5612 | +1.5580 | +0.9259 | logs/l5_twoway/t80/t80b.json:3 ; logs/l5_twoway/t68/README.md:216 ; logs/l5_twoway/t68/README.md:220 |

Class under order O2 (style-2 reference only; the terms are the T68 V0 / V5 / V5f cells):

| row | I-hand | U-struct (V0 - V5) | I-dir (O2) | aero remainder at OpenFAST's field (follower - q0) | kind of that remainder | class (RULE 5) | c (F, tier M) | i* |
|---|---|---|---|---|---|---|---|---|
| D1 (g style 2 -0.3745) | +0.0211 | +0.7033 | -2.1083 | +1.0095 | U | OPEN DEFECT (implementation) | +0.0000 | 2.1083 |
| D3 (g style 2 +1.0120) | -0.0081 | +0.9259 | -0.4090 | +0.5033 | F | PARTLY | +0.5033 | 0.0000 |

Reading: the same deformation change (our field -> OpenFAST's) moves OUR D1 by +0.703 and AeroDyn's by +0.381 pp (ratio 0.54), our D3 by +0.926 and AeroDyn's by +1.558 pp (ratio 1.68): the two aerodynamic formulations respond to the same deformation with different gain, so the split 'aero term + deformation term' is order-dependent by 0.32 pp (D1, dead) and 0.63 / 0.56 pp (D3, dead / follower), more than the 0.2 pp resolution. D3 therefore changes class with the order (O1 above: NOT DECIDABLE; O2 here, style 2 only: the aero remainder at OpenFAST's field, +0.5033 pp, is a tier-M F term of the sign of g and clause 3 applies); D1 does not (OPEN DEFECT in both orders; the I-dir term is -1.89 (O1) / -2.11 (O2) pp). The class of D3 is flagged ORDER-DEPENDENT (RULE 4.1). Instrument offset between T80's fixed-geometry twin (ModCoupling 1) and q0's coupled ladder on the SAME field is not measured; G-T80b (the pre-set lag gate) failed as pre-set (post-hoc statistic passes), `logs/l5_twoway/t80/log_entry_proposed.md` (c).

## 3. Derived (tier D) channel split of the deformation term, our chain's sensitivities (RULE 4.1)

S_c (pp of D per unit of the row's station term) = [T73 band swap effect, nodal, style-2 reference fields] / (reference - ours of that channel at the station, style 2). Contribution of a term t of a row = S_c x t. Check: the same S_c reproduce the style-2 T68 V5 structure term (V5 = +0.7033 / +0.9259 pp for D1 / D3; chain + inboard band = +0.6957 / +0.9275; the inboard band has no S5 row and is not in the 0R tables below). ASSUMPTIONS: (a) linear response in the amplitude of each channel (tested for the flap channel only, T76 section 6: 1.7 % / 0.8 %); (b) the band-mean / station ratio of the style-2 swap holds for every term of the row (it is 0.99 / 0.94 / 0.57 for W1 / W2 / W3 in T83's table: it is a property of the swapped profile, not of each term; for the ring-read term, concentrated at the trailing-edge-panel onset, it is G); (c) the axial channel scales with the tip axial term (T68 3.4: +0.4007 pp for a tip axial gap of 1.504 m, style 2).

| channel (row) | S_c D1 | S_c D3 | source of the swap |
|---|---|---|---|
| F1 | -0.5080 | -0.2707 | logs/l5_twoway/t73/table.md:5 |
| E1 | +0.8782 | +0.1640 | logs/l5_twoway/t73/table.md:6 |
| W1 | +0.4549 | +1.6358 | logs/l5_twoway/t73/table.md:7 |
| W2 | +0.6286 | +2.2337 | logs/l5_twoway/t73/table.md:8 |
| W3 | +1.0113 | +1.1752 | logs/l5_twoway/t73/table.md:9 |
| axial (tip) | +0.2664 | 0 (no lever in thrust) | logs/l5_twoway/t68/README.md:218 |

| channel / term (kind) | t (m or deg), A 0R | D1 contribution A | D3 contribution A | t, B style 0 | D1 B | D3 B |
|---|---|---|---|---|---|---|
| F1 lin (U) | +0.2088 | -0.1061 | -0.0565 | -0.3346 | +0.1700 | +0.0906 |
| F1 nl (F) | +0.2465 | -0.1252 | -0.0667 | +0.2803 | -0.1424 | -0.0759 |
| F1 clo (U) | +0.0566 | -0.0287 | -0.0153 | +0.0229 | -0.0116 | -0.0062 |
| E1 lin (U) | -0.0606 | -0.0532 | -0.0099 | -0.0162 | -0.0142 | -0.0027 |
| E1 nl (F) | +0.0468 | +0.0411 | +0.0077 | +0.0432 | +0.0380 | +0.0071 |
| E1 clo (U) | +0.0226 | +0.0199 | +0.0037 | +0.0236 | +0.0207 | +0.0039 |
| W1 read (I) | +0.0935 | +0.0425 | +0.1530 | +0.0935 | +0.0425 | +0.1530 |
| W1 lin (U) | +0.2671 | +0.1215 | +0.4368 | +0.2127 | +0.0968 | +0.3480 |
| W1 nl (F) | +0.2092 | +0.0951 | +0.3421 | +0.2301 | +0.1047 | +0.3765 |
| W1 clo (U) | +0.0067 | +0.0030 | +0.0109 | +0.0085 | +0.0039 | +0.0139 |
| W2 read (I) | -0.2990 | -0.1879 | -0.6678 | -0.2990 | -0.1879 | -0.6678 |
| W2 lin (U) | +0.3313 | +0.2082 | +0.7400 | +0.2658 | +0.1671 | +0.5938 |
| W2 nl (F) | +0.3582 | +0.2252 | +0.8001 | +0.3818 | +0.2400 | +0.8528 |
| W2 clo (U) | -0.0242 | -0.0152 | -0.0541 | -0.0208 | -0.0131 | -0.0464 |
| W3 read (I) | -0.9942 | -1.0055 | -1.1684 | -0.9942 | -1.0055 | -1.1684 |
| W3 lin (U) | +0.2474 | +0.2502 | +0.2907 | +0.1782 | +0.1803 | +0.2095 |
| W3 nl (F) | +0.4272 | +0.4321 | +0.5021 | +0.4365 | +0.4414 | +0.5129 |
| W3 clo (U) | -0.1530 | -0.1547 | -0.1798 | -0.1496 | -0.1513 | -0.1758 |
| axial nl (tip, BD lin - BD nl) (F) | +1.0964 | +0.2921 | +0.0000 | n/a (axial not measured on the style-0 blade) |  |  |
| **sum of kind F** | | **+0.9604** | **+1.5853** | | **+0.6817** (no axial) | **+1.6735** |
| **sum of kind I** | | **-1.1509** | **-1.6833** | | **-1.1509** (no axial) | **-1.6833** |
| **sum of kind U** | | **+0.2448** | **+1.1665** | | **+0.4485** (no axial) | **+1.0285** |
| **all kinds (derived structure term of OUR chain)** | | **+0.0544** | **+1.0685** | | | |

Closure of the derived chain against the replay gap (0R): D1 replay gap -0.5153 = derived structure +0.0544 + implied aero response at the 0R reference field -0.5697 (style 2, measured V5 residual: -1.0988); D3 +1.2774 = +1.0685 + +0.2089 (style 2, measured: +0.0943). The AeroDyn-seen deformation term of section 2 (D1 +0.2610, D3 +1.8153) minus the derived structure term of OUR chain = +0.2066 / +0.7468 pp is the interaction of the two aerodynamic gains on the 0R field (tier D). NONE of the numbers in this section enters the class (tier D, RULE 5).

## 4. W rows: term tables (RULE 4.2; N20 field t64; BeamDyn standalone on the blade table of the column, production loads; the production row is the ring read)

### 4.1 W1 (0.6 R): g(0R) = +0.5764 deg (N30 +0.5749), eps = 0.0225

| term | kind | tier | A (0R blade, q0 0R) | B (style-0 blade, q0 style 0) | A slab comparator (beside) | B slab comparator | blade / mesh | source (file:line) | note |
|---|---|---|---|---|---|---|---|---|---|
| I-read: production ring - box_skin read | I | M | +0.0935 | +0.0935 | +0.0431 (I-read(slab)) | +0.0431 | shell N20 field t64 (run 11790528) ; N20 | logs/l5_twoway/t92/closing_table.json:734 ; logs/l5_twoway/t83/result.json:17 | T83: R1 / R2 fail C3, box_skin passes C3 (by construction); one field, N20 |
| U-lin: box_skin read - BDlin | U | M | +0.2671 | +0.2127 | +0.3175 (U-lin) | +0.2631 | 0R blade (T92 BeamDyn standalone, job 11796002) ; N20 | logs/l5_twoway/t83/result.json:17 ; logs/l5_twoway/t92/terms.json:148 | two structural models of one yaml; mechanism not isolated |
| F-nl: BDlin - BDnl | F | M | +0.2092 | +0.2301 | +0.2092 (F-nl) | +0.2301 | 0R blade (T92 BeamDyn standalone, job 11796002) ; N20 | logs/l5_twoway/t92/terms.json:148 (BDnl on the next line) | geometric nonlinearity a linear shell lacks by construction |
| U-clo: BDnl - q0 | U | M | +0.0067 | +0.0085 | +0.0067 (U-clo) | +0.0085 | 0R blade (T92 BeamDyn standalone, job 11796002) ; N20 | logs/l5_twoway/t92/terms.json:148 ; logs/l5_twoway/t92/closing_table.json:742 | loads + closure (our loads vs AeroDyn loads; BeamDyn standalone vs OpenFAST-embedded) |
| **sum = g** | | | **+0.5764** | **+0.5449** | **+0.5764** | **+0.5449** | | closing_table.json | identity checked to 1e-9 |
| class: A, box_skin comparator (RULE 4.2, the class) | | | PARTLY | | | | | | c_same +0.2092 (share 0.36 of g), i* 0.0935, non-F terms above eps: 2, cancelling pairs: [] |
| class: B, box_skin comparator | | | PARTLY | | | | | | c_same +0.2301 (share 0.42 of g), i* 0.0935, non-F terms above eps: 2, cancelling pairs: [] |
| class: A, slab comparator (beside) | | | PARTLY | | | | | | c_same +0.2092 (share 0.36 of g), i* 0.0431, non-F terms above eps: 2, cancelling pairs: [] |
| class: B, slab comparator (beside) | | | PARTLY | | | | | | c_same +0.2301 (share 0.42 of g), i* 0.0431, non-F terms above eps: 2, cancelling pairs: [] |

N30 beside (only what is stored at N30): g +0.5749; I-read at N30 (ring - box_skin) = +0.0920 against N20 +0.0935 (logs/l5_twoway/t83/result.json:75); the BeamDyn terms (lin, nl, clo) are N20-field values only, NOT MEASURED at N30. Row step N20 - N30 = +0.0015 deg.

### 4.2 W2 (0.8 R): g(0R) = +0.3663 deg (N30 +0.4833), eps = 0.1288

| term | kind | tier | A (0R blade, q0 0R) | B (style-0 blade, q0 style 0) | A slab comparator (beside) | B slab comparator | blade / mesh | source (file:line) | note |
|---|---|---|---|---|---|---|---|---|---|
| I-read: production ring - box_skin read | I | M | -0.2990 | -0.2990 | +0.2195 (I-read(slab)) | +0.2195 | shell N20 field t64 (run 11790528) ; N20 | logs/l5_twoway/t92/closing_table.json:800 ; logs/l5_twoway/t83/result.json:18 | T83: R1 / R2 fail C3, box_skin passes C3 (by construction); one field, N20 |
| U-lin: box_skin read - BDlin | U | M | +0.3313 | +0.2658 | -0.1873 (U-lin) | -0.2527 | 0R blade (T92 BeamDyn standalone, job 11796002) ; N20 | logs/l5_twoway/t83/result.json:18 ; logs/l5_twoway/t92/terms.json:157 | two structural models of one yaml; mechanism not isolated |
| F-nl: BDlin - BDnl | F | M | +0.3582 | +0.3818 | +0.3582 (F-nl) | +0.3818 | 0R blade (T92 BeamDyn standalone, job 11796002) ; N20 | logs/l5_twoway/t92/terms.json:157 (BDnl on the next line) | geometric nonlinearity a linear shell lacks by construction |
| U-clo: BDnl - q0 | U | M | -0.0242 | -0.0208 | -0.0242 (U-clo) | -0.0208 | 0R blade (T92 BeamDyn standalone, job 11796002) ; N20 | logs/l5_twoway/t92/terms.json:157 ; logs/l5_twoway/t92/closing_table.json:808 | loads + closure (our loads vs AeroDyn loads; BeamDyn standalone vs OpenFAST-embedded) |
| **sum = g** | | | **+0.3663** | **+0.3279** | **+0.3663** | **+0.3279** | | closing_table.json | identity checked to 1e-9 |
| class: A, box_skin comparator (RULE 4.2, the class) | | | PARTLY | | | | | | c_same +0.3582 (share 0.98 of g), i* 0.0000, non-F terms above eps: 2, cancelling pairs: ['I-read: production ring - box_skin read / U-lin: box_skin read - BDlin', 'I-read: production ring - box_skin read / F-nl: BDlin - BDnl'] |
| class: B, box_skin comparator | | | PARTLY | | | | | | c_same +0.3818 (share 1.16 of g), i* 0.0000, non-F terms above eps: 2, cancelling pairs: ['I-read: production ring - box_skin read / U-lin: box_skin read - BDlin', 'I-read: production ring - box_skin read / F-nl: BDlin - BDnl'] |
| class: A, slab comparator (beside) | | | PARTLY | | | | | | c_same +0.3582 (share 0.98 of g), i* 0.2195, non-F terms above eps: 2, cancelling pairs: ['I-read(slab): production ring - rigid-slab read / U-lin: slab read - BDlin', 'U-lin: slab read - BDlin / F-nl: BDlin - BDnl'] |
| class: B, slab comparator (beside) | | | PARTLY | | | | | | c_same +0.3818 (share 1.16 of g), i* 0.2195, non-F terms above eps: 2, cancelling pairs: ['I-read(slab): production ring - rigid-slab read / U-lin: slab read - BDlin', 'U-lin: slab read - BDlin / F-nl: BDlin - BDnl'] |

N30 beside (only what is stored at N30): g +0.4833; I-read at N30 (ring - box_skin) = -0.1706 against N20 -0.2990 (logs/l5_twoway/t83/result.json:76); the BeamDyn terms (lin, nl, clo) are N20-field values only, NOT MEASURED at N30. Row step N20 - N30 = -0.1171 deg.

### 4.3 W3 (0.95 R): g(0R) = -0.4726 deg (N30 -0.4599), eps = 0.2014

| term | kind | tier | A (0R blade, q0 0R) | B (style-0 blade, q0 style 0) | A slab comparator (beside) | B slab comparator | blade / mesh | source (file:line) | note |
|---|---|---|---|---|---|---|---|---|---|
| I-read: production ring - box_skin read | I | M | -0.9942 | -0.9942 | +0.7805 (I-read(slab)) | +0.7805 | shell N20 field t64 (run 11790528) ; N20 | logs/l5_twoway/t92/closing_table.json:866 ; logs/l5_twoway/t83/result.json:19 | T83: R1 / R2 fail C3, box_skin passes C3 (by construction); one field, N20 |
| U-lin: box_skin read - BDlin | U | M | +0.2474 | +0.1782 | -1.5273 (U-lin) | -1.5964 | 0R blade (T92 BeamDyn standalone, job 11796002) ; N20 | logs/l5_twoway/t83/result.json:19 ; logs/l5_twoway/t92/terms.json:166 | two structural models of one yaml; mechanism not isolated |
| F-nl: BDlin - BDnl | F | M | +0.4272 | +0.4365 | +0.4272 (F-nl) | +0.4365 | 0R blade (T92 BeamDyn standalone, job 11796002) ; N20 | logs/l5_twoway/t92/terms.json:166 (BDnl on the next line) | geometric nonlinearity a linear shell lacks by construction |
| U-clo: BDnl - q0 | U | M | -0.1530 | -0.1496 | -0.1530 (U-clo) | -0.1496 | 0R blade (T92 BeamDyn standalone, job 11796002) ; N20 | logs/l5_twoway/t92/terms.json:166 ; logs/l5_twoway/t92/closing_table.json:874 | loads + closure (our loads vs AeroDyn loads; BeamDyn standalone vs OpenFAST-embedded) |
| **sum = g** | | | **-0.4726** | **-0.5291** | **-0.4726** | **-0.5291** | | closing_table.json | identity checked to 1e-9 |
| class: A, box_skin comparator (RULE 4.2, the class) | | | OPEN DEFECT (implementation) | | | | | | c_same +0.0000 (share -0.00 of g), i* 0.9942, non-F terms above eps: 2, cancelling pairs: ['I-read: production ring - box_skin read / U-lin: box_skin read - BDlin', 'I-read: production ring - box_skin read / F-nl: BDlin - BDnl'] |
| class: B, box_skin comparator | | | OPEN DEFECT (implementation) | | | | | | c_same +0.0000 (share -0.00 of g), i* 0.9942, non-F terms above eps: 1, cancelling pairs: ['I-read: production ring - box_skin read / F-nl: BDlin - BDnl'] |
| class: A, slab comparator (beside) | | | UNCLASSED (no clause of RULE section 5 fits as written) | | | | | | c_same +0.0000 (share -0.00 of g), i* 0.0000, non-F terms above eps: 2, cancelling pairs: ['I-read(slab): production ring - rigid-slab read / U-lin: slab read - BDlin', 'U-lin: slab read - BDlin / F-nl: BDlin - BDnl'] |
| class: B, slab comparator (beside) | | | UNCLASSED (no clause of RULE section 5 fits as written) | | | | | | c_same +0.0000 (share -0.00 of g), i* 0.0000, non-F terms above eps: 2, cancelling pairs: ['I-read(slab): production ring - rigid-slab read / U-lin: slab read - BDlin', 'U-lin: slab read - BDlin / F-nl: BDlin - BDnl'] |

N30 beside (only what is stored at N30): g -0.4599; I-read at N30 (ring - box_skin) = -0.9279 against N20 -0.9942 (logs/l5_twoway/t83/result.json:77); the BeamDyn terms (lin, nl, clo) are N20-field values only, NOT MEASURED at N30. Row step N20 - N30 = -0.0127 deg.

### 4.4 The same rows with the box_skin read AS the row (beside; NOT the S5 row definition, which stays the production ring read, L137)

RULE 5 unchanged; g = box_skin read - q0; eps = sqrt(f^2 + s_box^2 + u^2) with s_box = |box N20 - box N30| (T83 reads). The I-read term does not exist in this row. Sources: T83 box_skin values, section 4 terms.

| row | g_box A (0R) | eps_box | class A | share of F-nl | g_box B (style 0) | class B | terms A: lin / nl / clo |
|---|---|---|---|---|---|---|---|
| W1 | +0.4829 | 0.0225 | PARTLY | 0.43 | +0.4514 | PARTLY | +0.2671 / +0.2092 / +0.0067 |
| W2 | +0.6653 | 0.0548 | PARTLY | 0.54 | +0.6269 | PARTLY | +0.3313 / +0.3582 / -0.0242 |
| W3 | +0.5216 | 0.2080 | PARTLY | 0.82 | +0.4651 | FORMULATION LIMIT | +0.2474 / +0.4272 / -0.1530 |

## 5. Class of every row under RULE 5 (computed by `t93_terms.py`, not hand-assigned)

| row | column A (q0 style 0R) | column B (q0 style 0) | beside: column A with the slab comparator (W) / column C style 2 (D) | tier-M F share of g (A) | flags |
|---|---|---|---|---|---|
| D1 = D2 | OPEN DEFECT (implementation) | OPEN DEFECT (implementation) | OPEN DEFECT (implementation) | -0.00 | order interaction 0.32 pp (dead) > 0.2, but O2 (style 2) gives the same class: OPEN DEFECT (implementation) |
| D3 | NOT DECIDABLE FROM STORED DATA | NOT DECIDABLE FROM STORED DATA | NOT DECIDABLE FROM STORED DATA | 0.00 | ORDER-DEPENDENT: O2 (style 2 only) gives PARTLY |
| W1 | PARTLY | PARTLY | PARTLY | 0.36 |  |
| W2 | PARTLY | PARTLY | PARTLY | 0.98 | mesh-open (S6 outside): eps is dominated by the N20-N30 step |
| W3 | OPEN DEFECT (implementation) | OPEN DEFECT (implementation) | UNCLASSED (no clause of RULE section 5 fits as written) | -0.00 |  |

## 6. Effect on rated power, torque and thrust, for rows classed FORMULATION LIMIT or PARTLY (RULE 6)

Rows classed PARTLY or FORMULATION LIMIT in column A: W1, W2. D1 / D2 (OPEN DEFECT) and D3 (NOT DECIDABLE) and W3 (OPEN DEFECT) take no entry in this table by RULE 6; their derived whole-gap effects on D are in section 3 for information.

Units: pp of rigid = % of rigid for the flexible-minus-rigid power (D1), torque (D2 = D1) and thrust (D3), nodal definition, N20, one mesh. Positive = ours less negative (smaller loss).

| row | (a) MEASURED effect of closing the WHOLE row on the style-2 reference fields (T73): dD1 = dD2 / dD3 ; flexible P = Q / T in % of ours | (a') same, T86 (CCBlade integral, Zhou 0 / 0 field) | (b) DERIVED effect of the whole 0R gap (S x g): D1 = D2 / D3 | (c) DERIVED effect of the carried F share (S x F-nl): D1 = D2 / D3 | (d) measured effect of F-nl on any rated quantity |
|---|---|---|---|---|---|
| W1 (0.5 - 0.7 R) | dD1 -0.2336 / dD3 -0.8399 ; dP -0.2442 / dQ -0.2442 / dT -0.9453 (logs/l5_twoway/t73/table.md:7) | dD1 -0.1893 / dD3 -0.7875 (logs/l5_twoway/t86/table.md:7) | +0.2622 / +0.9428 | +0.0951 / +0.3421 | NOT MEASURED (no coupled run with a nonlinear structure exists; BeamDyn nonlinear has no aerodynamic loop) |
| W2 (0.7 - 0.875 R) | dD1 -0.1389 / dD3 -0.4934 ; dP -0.1452 / dQ -0.1452 / dT -0.5553 (logs/l5_twoway/t73/table.md:8) | dD1 -0.2181 / dD3 -0.6792 (logs/l5_twoway/t86/table.md:8) | +0.2303 / +0.8182 | +0.2252 / +0.8001 | NOT MEASURED (no coupled run with a nonlinear structure exists; BeamDyn nonlinear has no aerodynamic loop) |

Scale checks. (1) T27 (`logs/l5_twoway/t27/sensitivity.md`, OLD projector, N20, twist feedback scaled to 0): the whole twist feedback is worth -2.637 pp of D1 = D2 and -10.486 pp of D3 of that run's reference delta; the W1 + W2 derived whole-gap effects above are +0.4924 / +1.7610 pp (D1 / D3): i.e. 19 % / 17 % of T27's whole-feedback values, a part of the total, no contradiction (different projector, blade and mesh: a scale check only). (2) T86 on the Zhou field: W1 dD3 -0.7875, W2 -0.6792 against T73's -0.8399, -0.4934 at rated: same sign and size, different configuration (tilt 0, precone 0, gravity on), so the rated effect is NOT inferred from T86. (3) P and R rows are PASS in every column (closing table), so no rated absolute quantity is out of its band because of these rows; the effects above are on the flexible-minus-rigid deltas, which have no band (S13).

## 7. Support for the three decisions of item 4

### 7.1 Which twist read (C1-C3 of T83, plus what the stored data add)

| read | station | N20 | N30 | N15 (point) | N20 - N30 (C2 <= 0.05) | C3 error N20 (<= 0.02) | C3 error N30 | C1 error (<= 1e-6) | source |
|---|---|---|---|---|---|---|---|---|---|
| R1 single ring (production) | 0.6 R | -0.3942 | -0.3957 | -0.4023 | +0.0015 | +0.0688 | +0.0664 | 4.0e-15 | logs/l5_twoway/t83/result.json:7 |
| R1 single ring (production) | 0.8 R | -2.1854 | -2.0684 | -2.0860 | -0.1170 | -0.7128 | -0.1719 | 4.0e-15 | logs/l5_twoway/t83/result.json:8 |
| R1 single ring (production) | 0.95 R | -4.3214 | -4.3087 | -4.0276 | -0.0127 | -1.0993 | -1.0338 | 4.0e-15 | logs/l5_twoway/t83/result.json:9 |
| R2 +-1 chord average | 0.6 R | -0.4036 | -0.4021 | -0.4099 | -0.0014 | +0.0661 | +0.0603 | 7.4e-09 | logs/l5_twoway/t83/result.json:12 |
| R2 +-1 chord average | 0.8 R | -2.2725 | -2.2766 | -2.2220 | +0.0041 | -0.5460 | -0.2546 | 7.4e-09 | logs/l5_twoway/t83/result.json:13 |
| R2 +-1 chord average | 0.95 R | -4.0920 | -4.1016 | -3.8973 | +0.0096 | -0.7964 | -0.8328 | 7.4e-09 | logs/l5_twoway/t83/result.json:14 |
| R3 box_skin | 0.6 R | -0.4881 | -0.4882 | -0.4775 | +0.0000 | +0.0000 | +0.0000 | 5.8e-11 | logs/l5_twoway/t83/result.json:17 |
| R3 box_skin | 0.8 R | -1.8873 | -1.8986 | -1.8661 | +0.0113 | -0.0134 | -0.0081 | 5.8e-11 | logs/l5_twoway/t83/result.json:18 |
| R3 box_skin | 0.95 R | -3.3283 | -3.3818 | -3.2613 | +0.0535 | +0.0015 | +0.0018 | 5.8e-11 | logs/l5_twoway/t83/result.json:19 |

Admissibility (T83, pre-set, unchanged): NONE of the reads is admissible. (logs/l5_twoway/t83/result.md:74). Panel amplitude at the stations (rms of the bulge, mm; N20 / N30 / N15): 0.8 R 66.2 / 45.7 / 50.3, 0.95 R 142.6 / 140.1 / 88.1 (logs/l5_twoway/t83/result.md:22).

What the stored data add (all N20, one mesh; the first three use the 0R blade's BeamDyn, i.e. a reference the criteria did not use):

| quantity | 0.6 R | 0.8 R | 0.95 R | source |
|---|---|---|---|---|
| ring - box_skin (the I-read term) | +0.0935 | -0.2990 | -0.9942 | section 4 |
| C3 conversion of the stored bulge by the single-ring read (T83) | +0.0688 | -0.7128 | -1.0993 | logs/l5_twoway/t83/result.md:26 |
| box_skin - BDlin, 0R blade | +0.2671 | +0.3313 | +0.2474 | section 4 |
| slab - BDlin, 0R blade (T92 / T68 comparator) | +0.3175 | -0.1873 | -1.5273 | section 4 |
| ring - BDlin, 0R blade | +0.3606 | +0.0323 | -0.7468 | section 4 |

Spread over the three stations of (read - BDlin): box_skin 0.084 deg, slab 1.845 deg, ring 1.107 deg (tier D: BeamDyn LINEAR on the same loads is a reference, not a criterion). On the style-2 blade the T68 table gives box_skin - BDlin = +0.041 deg at 0.95 R (logs/l5_twoway/t68/README.md:363).

T81 (stored, N20 / N30 / N15 mean fields): the +-1 chord average at the strip, N20 - N30 = +0.0056 deg, box (T33 R4 read) +0.0015; the N15 point moves the averaged read by +0.0580 / -0.0636 and the box read by +0.0277 / -0.0292: a two-mesh statement (logs/l5_twoway/t81/result.md:24, logs/l5_twoway/t81/result.md:5). T83 diagnostic of the one box miss: the 0.95 R row mixes strips 46 and 47 (weights 0.53 / 0.47); strip 47 sits at the web end (z 112.2 m); N15 -> N20 -> N30 of the box read at 0.95 R is monotone with shrinking steps (0.067, 0.054) (logs/l5_twoway/t83/README.md:126).

### 7.2 Should the applied load follow the deformed blade: what the stored runs show on every row

Production (run 11790528) against the follower run (11791380: same case, only `bem.deformed_load_direction: true`, 6000 windows HEALTHY, N20) and the box_skin / both runs; gaps against q0 style 0R (this task's column A). Values from `logs/l5_twoway/t68/coupled.json`.

| row | ours production | ours follower | follower - production | g production (0R) | g follower (0R) | g box_skin (0R) | g both (0R) | closes toward 0R by the follower? |
|---|---|---|---|---|---|---|---|---|
| P1 | +15.23484 | +15.24990 | +0.01506 | -0.03895 | -0.02389 | +0.14366 | +0.16392 | yes |
| P2 | +19.24365 | +19.26267 | +0.01902 | -0.04920 | -0.03018 | +0.18146 | +0.20705 | yes |
| P3 | +2.22321 | +2.22264 | -0.00057 | +0.04818 | +0.04761 | +0.09917 | +0.09809 | yes |
| D1 | -4.33630 | -2.40345 | +1.93286 | -0.49424 | +1.43861 | +0.62727 | +2.83028 | no (away) |
| D2 | -4.33554 | -2.40234 | +1.93320 | -0.49348 | +1.43972 | +0.62822 | +2.83125 | no (away) |
| D3 | -11.15944 | -10.70303 | +0.45642 | +1.26929 | +1.72570 | +3.37027 | +3.75564 | no (away) |
| F1 | +14.11951 | +13.82621 | -0.29330 | +0.51195 | +0.21865 | +1.22772 | +0.86540 | yes |
| E1 | -1.42548 | -1.43630 | -0.01082 | +0.00882 | -0.00200 | -0.03693 | -0.04777 | yes |
| W1 | -0.39463 | -0.40969 | -0.01506 | +0.57638 | +0.56132 | +0.52736 | +0.51131 | yes |
| W2 | -2.18626 | -2.21042 | -0.02417 | +0.36629 | +0.34213 | +0.73967 | +0.71025 | yes |
| W3 | -4.32249 | -4.33267 | -0.01018 | -0.47256 | -0.48274 | +0.58563 | +0.54598 | no (away) |
| R1 | +15.83072 | +15.83072 | +0.00000 | -0.05345 | -0.05345 | -0.05345 | -0.05345 | equal |
| R2 | +19.99633 | +19.99633 | +0.00000 | -0.06751 | -0.06751 | -0.06751 | -0.06751 | equal |
| R3 | +2.48896 | +2.48896 | +0.00000 | +0.00523 | +0.00523 | +0.00523 | +0.00523 | equal |

Source of the four columns: logs/l5_twoway/t68/coupled.json:793 onward; gaps = this table minus the 0R q0 of `closing_table.json`. The follower is ONE configuration run at N20 (one mesh); the box_skin and both columns are the keys that change the estimator.

Identical-geometry evidence (T80b, replay of the production mean field, N20): dead -> follower moves D1 by +1.8948 pp and D3 by +0.4799 pp; AeroDyn on the same field: D1 -3.5811, D3 -10.6135; follower minus AeroDyn: D1 +1.1184 (forces + moment), D3 -0.0579 (logs/l5_twoway/t80/t80b.json:122). Applied axial force at the root: OpenFAST -83.65 kN, production run 11786724 +36.42 kN (L153 parent decision), the follower rule applied to the static shell twin -84.18 kN, within 0.63 % (T52 H4e, static, not the coupled run); the coupled follower axial check is recorded as MET in the T58 task line (L158), not re-read (odd/tasks/l5-two-way.md L151 (3) H4e / R0 check; L152 (1) code finding force_projection.py:1336).

### 7.3 What the linear shell cannot represent at rated: BeamDyn nonlinear minus linear, per row (same loads, BeamDyn standalone on the N20 field t64)

| row | nl = BDlin - BDnl, 0R blade | nl, style-0 blade (T84) | unit | BDnl / BDlin - 1 (0R) | derived effect on D1 = D2 / D3 (pp of rigid; our chain's S, tier D) | source |
|---|---|---|---|---|---|---|
| F1 tip flap | +0.2465 | +0.2803 | m | -1.77 % | -0.1252 / -0.0667 | logs/l5_twoway/t92/terms.json:123 ; logs/l5_twoway/t92/terms.json:180 |
| E1 tip edge | +0.0468 | +0.0432 | m | +3.43 % | +0.0411 / +0.0077 | logs/l5_twoway/t92/terms.json:137 ; logs/l5_twoway/t92/terms.json:194 |
| W1 twist 0.6 R (BD side, slab-independent) | +0.2092 | +0.2301 | deg | +27.70 % | +0.0951 / +0.3421 | logs/l5_twoway/t92/terms.json:151 ; logs/l5_twoway/t92/terms.json:208 |
| W2 twist 0.8 R | +0.3582 | +0.3818 | deg | +16.15 % | +0.2252 / +0.8001 | logs/l5_twoway/t92/terms.json:160 ; logs/l5_twoway/t92/terms.json:217 |
| W3 twist 0.95 R | +0.4272 | +0.4365 | deg | +11.95 % | +0.4321 / +0.5021 | logs/l5_twoway/t92/terms.json:169 ; logs/l5_twoway/t92/terms.json:226 |
| tip axial position (z 117 m): BDlin +0.6770 m, BDnl -0.4195 m | +1.0964 | n/a | m | n/a | +0.2921 / 0 | logs/l5_twoway/t92/bd_R.json (profile.axial, last node) |

Sums of the derived F effects on D (our chain, 0R): D1 = D2 +0.9604 pp, D3 +1.5853 pp (tier D; the shell's own nonlinear response on the real layup is NOT MEASURED: CalculiX NLGEOM fails on it (T10 / T13, L22), the TL path was 'not usable as is' (T8 / T11, L25); the only nonlinear numbers are BeamDyn's). The second-order shortening on OpenFAST's flap profile is -1.54 m and on the shell's -1.37 m (T68 7.3, logs/l5_twoway/t68/README.md:394); BDnl - BDlin tip axial on the 0R blade is -1.0964 m (this table).

## 8. NOT DECIDABLE rows: the ONE measurement, its prediction and its cost (written BEFORE it is run by anybody)

**D3 (column A).** The M-tier pieces are I-dir -0.4799 (opposite sign), F-aero -0.0579 (below eps) and the undivided deformation term +1.8153 pp. What is missing is the split of that term into the read (I-read), the nonlinearity (F-nl) and the rest, measured IN THE AeroDyn FRAME (the frame in which the term is defined, RULE 4.1); the chain-derived split of section 3 is our chain's gain, which differs from AeroDyn's by a factor of 1.68 (D3) / 0.54 (D1) on the style-2 field (section 2.3).

The measurement: the T80 reverse swap (OpenFAST v5.0.0 fixed-geometry twin, ModCoupling 1, DT 0.01, flexible twin only; the rigid twin of T80 is reused, G-T80c) run ON OUR FIELD with exactly one channel replaced per variant, no other change:

| variant | what is replaced on our field | predicted dD3 (AeroDyn frame) | predicted dD1 = dD2 | predicted D3 after | what it decides |
|---|---|---|---|---|---|
| V-a | ring-read twist -> box_skin read twist at every strip (N20 field t64) | +2.8324 (our-chain +1.6833 x 1.68) | +0.6231 (our-chain +1.1509 x 0.54) | -7.7811 | the I-read share in the frame of the term (RULE 5 clause 2) |
| V-b | flap, edge, twist (box_skin read) and axial profile shifted by (BDnl - BDlin) of the 0R blade at the same loads | -2.6675 (our-chain -1.5853 x 1.68) | -0.5200 (our-chain -0.9604 x 0.54) | -13.2810 | the F-nl share as a tier-M term in the frame of the term (RULE 5 clauses 1 and 3) |

Prediction rule written now: the gain ratios 1.68 (D3) and 0.54 (D1) are taken from the style-2 field (section 2.3, tier D for the 0R field) and carry +-50 % as the stated uncertainty. Outcomes: if V-b lands with dD3 between -4.0013 and -1.3338, F-nl is a tier-M term of the sign of g with |c| well above 0.2 pp, and RULE 5 clause 3 makes D3 PARTLY (clause 1 stays blocked by the I-read term); if |dD3(V-b)| < 0.2 the nonlinearity does not carry D3 and the class falls to clause 4; V-a decides whether the read term has the sign it has in our chain (opposite to g, hiding the gap). Cost: one extension of `tools/l5tw_t80_reverse_swap.py` to read the BeamDyn increments of `logs/l5_twoway/t92/bd_R.json` (outside this task's surfaces), the T80 geometry job (246 s) and two flexible twins (T80's two twins took 4 min 36 s together, job 11793475): about 15 minutes of `sequana_cpu_dev` and no coupled run. Stop rule: one table, no iteration.

**D1 / D2** are OPEN DEFECT by clause 2 (I-dir) and need no measurement to hold that class; what would shrink the remainder after the follower (+1.1184 pp, of which F-ax +0.4025 is measured in dead mode only) is a by-strip comparison of our follower forces (forces only) against AeroDyn's node forces on the T80 field (G-B4' now passes, so the node outputs of T80 are a valid comparator): predicted, if the remainder is the lever, force ratios within 0.5 % at every strip and the lever block of the follower replay +0.4 .. +0.8 pp; if it is the aerodynamic model, force departures >= 1 % at r/R > 0.9 (tip / hub loss) or in the lift-curve slope. Cost: one 4-task replay job of 6.4 min (T80b's job 11793488 took 06:23) plus the lever block. Not requested by the class; recorded so that the remainder is not lost.


## 9. Reading, row by row (every number is in the tables above; tier tags as in RULE section 1)

**Sign convention.** g = ours - reference. A positive D term means "our flexible delta is less negative (smaller loss) than the reference's because of this term".

### 9.1 D1 = D2 (g = -0.4942 pp, N30 -0.5067): OPEN DEFECT (implementation), both columns, both orders

* g = I-hand +0.0211 + **I-dir -1.8948** + F-ax +0.4025 + U (follower minus AeroDyn, after the lever) +0.7159 + U-def (deformation seen by AeroDyn) +0.2610 (section 2.1). The load-direction term alone is 3.8 x the gap; the production value is what is left when four terms of 0.02 .. 1.9 pp with mixed signs cancel. "Terms that cancel do not count as attribution": the pair I-dir against (F-ax + U) cancels to -0.777 pp, and the row's small size is not evidence that either is small.
* Why the class is not "formulation": the only tier-M formulation term, the nodal lever (the linear shell's node positions lack the second-order shortening that OpenFAST's positions carry), is +0.4025 pp and has the OPPOSITE sign of the gap. It is a genuine limit of a linear shell, measured, and it makes D1 less negative; it does not carry the row. The follower-minus-AeroDyn remainder (+1.118 pp: +0.600 in the forces-only definition, +0.518 the difference between what the moment does in AeroDyn, -0.546, and in ours, -0.028) is not separated into polars / Cm / UA moment, tip-hub loss, BEMT against CCBlade, Tp and Mp axis, and the lever on THIS field in follower mode (stored only in dead mode on this field, +0.4025, and in the coupled follower run on another field, +0.834): what is left after the lever lies between +0.28 and +0.72 pp [G bracket from those two values], above 0.2 either way.
* The class does not say "fix the load direction and the row closes": correcting the term moves the row to +1.38 pp (replay) / +1.44 pp (coupled follower run) against 0R; no configuration of the four coupled runs closes it (production -0.49, box_skin +0.63, follower +1.44, both +2.83, section 7.2). It says that the largest measured term of the row is an implementation omission (CCBlade computes `Np` normal to the deformed axis, the projector rides it on the reference normal, L152 (1)), and that the formulation terms measured so far are smaller than the gap and oppose it.
* Order: O2 (style 2 only) gives the same class: I-dir -2.108 pp, aero remainder at OpenFAST's field +1.0095 (section 2.3). The interaction of the two orders in the aero term is +0.32 pp (> 0.2) but the class rests on the sign and dominance of I-dir.
* The reference's own discretisation floor mapped into D1 through our chain's S (derived): the W3 floor 0.201 deg x 1.011 = 0.20 pp, the W2 floor 0.054 deg x 0.629 = 0.03 pp: of the size of the resolution, below the gap.
* Effect on rated power, torque, thrust: none requested by RULE 6 (the class is not PARTLY / FORMULATION LIMIT); the follower key moves D1 = D2 by +1.93 pp and D3 by +0.46 pp of rigid in the coupled run (section 7.2); P and R rows stay PASS.

### 9.2 D3 (g = +1.2693 pp, N30 +1.2267): NOT DECIDABLE FROM STORED DATA (ORDER-DEPENDENT)

* g = I-hand -0.0081 + I-dir -0.4799 + F-aero -0.0579 + **U-def +1.8153** (section 2.2). The aerodynamic side is closed once the direction follows (-0.058 pp, inside the resolution; thrust has neither a lever nor a moment), and the direction term has the OPPOSITE sign of the gap: following the blade widens the D3 gap to +1.76 (replay) / +1.73 pp (coupled follower, 0R). The whole gap is the deformation seen by AeroDyn.
* That term is tier M as a number (the stored T80 twin on our field minus the stored q0) and undivided; its channel split is tier D only (section 3): our chain's gains give F-nl +1.585, I-read -1.683, U +1.167 pp (sum +1.069), against +1.815 measured in AeroDyn's frame. The derived nonlinearity effect (+1.59) exceeds the gap and the derived ring-read effect (-1.68) opposes it: if the derived split holds, D3 is the NET of the missing nonlinearity and the panel-contaminated ring read, the same cancellation that T73 / T78 found with the style-2 numbers (inboard twist deficit +1.43 pp closed by the outboard overshoot -0.77 pp, `odd/tasks/l5-causal-study.md` C.4). That reading is not admissible for the class (tier D).
* Order dependence: the aero remainder with the direction following is -0.058 pp at OUR field and +0.503 pp at OpenFAST's style-2 field; our D3 responds to the same deformation change with +0.926 pp and AeroDyn's with +1.558 pp (gain ratio 1.68). Under order O2 (style 2) the +0.503 is a tier-M F term of the sign of g and the class is PARTLY (49 % of 1.012); under O1, the only order available for 0R, it is NOT DECIDABLE. The class is reported as the O1 class with this flag.
* The ONE measurement that decides it, its prediction and its cost: section 8 (V-b, with V-a): a T80-type AeroDyn twin on our field with exactly one channel replaced, about 15 minutes of `sequana_cpu_dev`, no coupled run, predictions written there (V-b: dD3 -2.67 pp, uncertainty +-50 %; V-a: +2.83 pp).
* Reference floor into D3 (derived): the W3 floor 0.201 deg x 1.175 = 0.24 pp, the W2 floor 0.054 deg x 2.234 = 0.12 pp: the reference's discretisation is of the size of the 0.2 pp resolution, one fifth of the gap.

### 9.3 W1 (0.6 R, g = +0.5764 deg, N30 +0.5749, eps 0.0225): PARTLY (columns A and B, both comparators)

* g = I-read +0.0935 (16 %) + U-lin +0.2671 (46 %) + **F-nl +0.2092 (36 %)** + U-clo +0.0067 (1 %). Share carried by a tier-M formulation term: 36 % (0R), 42 % (style 0: nl +0.2301 of g +0.5449). Remainder +0.367 deg (0R), of which the linear section term +0.267 and the read +0.094 are above eps.
* Candidates for the linear term (tier D / G, none measured at the rated loads on the 0R blade): the bend-twist / shear-centre pair (T14: 96 %, `odd/tasks/l5-causal-study.md:193`) and the taper (Resal) term a prismatic 6x6 cannot carry (L3 L117-L118). The torsional stiffness cannot carry it by sign: the shell is 0.968 of the thin-wall integral in GJ (T79, `odd/tasks/l5-two-way.md:139`) against 1.0172 for the 0R table (T92 RESULT:100), i.e. the shell is the softer in torsion and would twist MORE than BeamDyn (negative gap term), while the measured linear term is positive [D].
* The read term is the stored trailing-edge-panel conversion at 0.6 R: C3 error +0.0688 deg at 4.1 mm panel rms (T83), 74 % of ring - box_skin +0.0935.
* eps is the Gauss one-element variant G1 of the style-2 blade (-0.0225 deg, T82); N20 - N30 step 0.0015 deg.
* Effect (RULE 6, section 6): whole-row closing on the style-2 fields, measured: D1 = D2 -0.2336, D3 -0.8399 pp (flexible power = torque -0.244 %, thrust -0.945 % of ours); derived for the 0R gap +0.262 / +0.943 pp; derived for the carried nonlinearity share +0.095 / +0.342 pp. NOT MEASURED on any rated quantity as an effect of nonlinearity itself.

### 9.4 W2 (0.8 R, g = +0.3663 deg, N30 +0.4833, eps 0.1288): PARTLY (mesh-open row)

* g = I-read -0.2990 + U-lin +0.3313 + **F-nl +0.3582 (98 % gross)** + U-clo -0.0242. The tier-M formulation share is 98 % (116 % on style 0), but the closure is by cancellation: a read term of -0.299 and a linear section term of +0.331, each above eps, cancel to +0.032 (RULE section 3: a cancelling pair is never counted as carrying the gap). With the slab comparator the pair is different (read +0.2195, linear -0.1873) and the class is the same; the sum of the two non-F terms is +0.032 under both comparators, which is the only comparator-independent statement.
* The row is mesh-open (S6 outside, +5.66 %): at N30 the read term is -0.1706 against -0.2990 at N20 (a 0.128 deg step, as large as eps), g is +0.4833, and the BeamDyn terms are not measured at N30. The ring read at strip 39 sits on the trailing-edge-panel onset in a ring-irregular zone (T81: the +-1 chord average changes by +0.0056 deg N20 -> N30, the single ring by -0.137); a cancellation that depends on a single-ring read is not evidence that the linear term is small.
* eps 0.1288 = sqrt(0.0536^2 (G2 floor) + 0.1171^2 (mesh step) + ...): the mesh step dominates.
* Effect (RULE 6): whole-row closing on the style-2 fields, measured: D1 = D2 -0.1389, D3 -0.4934 pp (power = torque -0.145 %, thrust -0.555 % of ours); derived for the 0R gap +0.230 / +0.818; derived for the carried nonlinearity +0.225 / +0.800 pp.

### 9.5 W3 (0.95 R, g = -0.4726 deg, N30 -0.4599, eps 0.2014): OPEN DEFECT (implementation) in both columns

* g = **I-read -0.9942** + U-lin +0.2474 + F-nl +0.4272 + U-clo -0.1530. The production ring read of the trailing-edge panel is 2.1 x the gap and has its sign; the nonlinearity the shell lacks (+0.427) has the opposite sign, so the production row is where it is because a read that converts the panel distortion into section twist (T83 C3: -1.099 deg conversion at 0.95 R) overshoots the missing nonlinearity.
* With the box_skin read as the row (section 4.4, beside; not the S5 definition): g = +0.5216, class PARTLY on 0R (nonlinearity 82 %, linear +0.247 above eps 0.208 by 0.04 deg) and FORMULATION LIMIT on style 0 (g +0.4651, linear +0.178 below eps): the class of that beside row is table-sensitive at the margin of a single term.
* The slab comparator at 0.95 R gives a term set for which no clause of RULE 5 fits as written (F present with the opposite sign, every piece measured): reported as UNCLASSED, a gap of the pre-set rule, not worked around. The slab read includes the panel (U-lin -1.527 is mostly panel content).
* eps is set by the reference's own discretisation (T82 G4: +0.201 deg; the T82 sentence "W3 > 0.15 deg: the 0.95 R reference is discretisation-limited" is TRUE): a statement about W3 below 0.2 deg is not resolved by any stored product.

### 9.6 What depends on the table (style 2 / style 0 / 0R)

The classes do not. The numbers that do: F-nl (W1 +0.209 / +0.230, W2 +0.358 / +0.382, W3 +0.427 / +0.437 deg: 0R / style 0 blade), the linear terms (W1 +0.267 / +0.213, W2 +0.331 / +0.266, W3 +0.247 / +0.178), the deformation seen by AeroDyn (section 2). The terms measured on OUR field (I-hand, I-dir, F-ax, the follower remainder, F-aero) do not depend on the table at all; terms measured only on the style-2 blade (T82 floors, T73 / T83 sensitivities S, O2) are carried as such.

## 10. The three decisions the document leaves with the user, as physics statements (RULE 7)

### 10.1 (i) Which twist read represents the section rotation

**Statement.** The rotation a beam-type aerodynamic model (BEM, AeroDyn) is meant to receive is the rotation of the cross-section as a rigid body about the elastic axis; a local out-of-plane distortion of the trailing-edge panel is not a section rotation.

**What the stored evidence decides.** (a) The two ring reads convert the panel distortion into twist: measured conversion of the stored bulge by the single ring -0.713 / -1.099 deg at 0.8 / 0.95 R (N20; panel rms 66 / 143 mm) and by the +-1 chord average -0.546 / -0.796 deg, of the size of the whole W2 / W3 gaps (+0.366 / -0.473); ring - box_skin at 0.95 R is -0.994 deg, 90 % of the single-ring conversion [M, T83, section 7.1]. They fail C3 on all meshes and stations of the panel zone, so in that zone they are not the section rotation. (b) box_skin is pure to 0.013 deg (C3) and exact for rigid motion (C1 5.8e-11 deg). (c) Beside it, box_skin - BDlin on the 0R blade is +0.267 / +0.331 / +0.247 deg at 0.6 / 0.8 / 0.95 R (spread 0.084 deg): the box read follows the beam solution's radial shape with a nearly constant offset (a single linear section cause), while ring - BDlin spreads 1.107 deg and slab - BDlin 1.845 deg [D, uses BeamDyn, which the criteria did not]; on the style-2 blade the 0.95 R value is +0.041 deg (T68).

**NOT DECIDED, and why.** (1) T83's pre-set outcome stands: no read is admissible; box_skin misses C2 at 0.95 R by 0.0035 deg (0.0535 against 0.05; the row mixes strip 47 at the web end; N15 -> N20 -> N30 steps 0.067, 0.054, monotone and shrinking, N15 a point only). (2) C3 cannot fail for box_skin (the bulge lives on nodes it does not read): its purity is a construction property, not evidence that it measures the section rotation; no stored field distorts the skin between the webs itself. (3) Whether the +-1 chord average, which is mesh-stable (+0.0056 deg) but impure, could be corrected is not shown. (4) The coupled box_skin run (L181) moves D1-D3 and W3 farther from q0 (section 7.2: g_box D1 +0.63, D3 +3.37, W3 +0.59): a purer read exposes the other terms (nonlinearity, load direction) rather than closing a row; that is not evidence for or against the read.

### 10.2 (ii) Should the applied load follow the deformed blade

**Statement.** An aerodynamic section load is a traction on the deformed section: its normal and tangential directions are those of the deformed section, not of the reference one. CCBlade returns `Np` normal to the deformed axis it is given; the production projector discards that direction and rides `Np` on the reference normal (`force_projection.py:1336`, L152 (1)); the existing key `bem.deformed_load_direction` is a partial follower (the flap-plane normal of `Np`; `Tp`, the moment axis and the arm stay reference).

**What the stored runs show, row by row** (section 7.2, N20, one mesh; gaps against 0R): P1-P3, R1-R3 stay PASS (shifts <= 0.02 MW / MN m, 0.0006 MN); **D1 = D2 +1.93 pp, D3 +0.46 pp** (the follower moves them past or away: D1 -0.49 -> +1.44, D3 +1.27 -> +1.73); **F1 closes toward 0R** (+0.512 -> +0.219 m); **E1 closes** (+0.0088 -> -0.0020 m); W1 and W2 toward 0R by 0.015 / 0.024 deg; W3 away by 0.010 deg. On identical geometry (T80b) the follower brings D3 to 0.058 pp of AeroDyn (dead: 0.538) and moves D1 by +1.895 pp, past AeroDyn by +1.118 pp. The applied root axial force of the follower rule on the static twin is -84.18 kN against OpenFAST's -83.65 kN (0.63 %), production +36.42 kN (L151 (3) H4e for the static twin; the +36.42 kN is recorded in the T6 task line, L153); the coupled follower run is HEALTHY over 6000 windows (L181 (b)).

**What it decides.** The physical load direction is the deformed one; on the one row that isolates the aerodynamics from the deformation (D3 on identical geometry) it is the direction that agrees with AeroDyn. **NOT DECIDED:** (1) completeness: `Tp`, the moment axis and the aerodynamic-centre arm remain reference (partial follower; the moment-axis effect is estimated at -0.35 pp of D1 by scaling, not measured, T80b 9.3); (2) the consequence for D1: with the direction following, D1 is +1.12 pp past AeroDyn and the stored data cannot say whether that remainder is formulation (lever 0.40 .. 0.83, polars / UA, tip loss) or ours; (3) no follower run exists at N30 or N15; (4) the production default stays as is, this statement is physics, not a change of default.

### 10.3 (iii) What the linear shell cannot represent at rated

**Statement.** By construction a linear shell has no second-order kinematics: no axial shortening of the deformed axis, no change of the effective stiffness with the large rotation of the sections. BeamDyn nonlinear minus linear, same loads, 0R blade, N20 field [M]: tip flap **-0.2465 m** (BDnl is 1.77 % smaller than BDlin), tip edge **+0.0468 m** toward the leading edge (+3.4 %), twist nose-down **+0.209 / +0.358 / +0.427 deg** at 0.6 / 0.8 / 0.95 R (+28 / +16 / +12 %), tip axial position **-1.096 m** (BDlin +0.677, BDnl -0.420 m; the second-order shortening on OpenFAST's flap profile is -1.54 m, on the shell's -1.37 m, T68 7.3). BeamDyn nonlinear under our loads reproduces OpenFAST's own coupled solution to 0.4 % in tip flap, 1.6 % in tip edge and 0.007 / 0.024 / 0.153 deg in twist on the 0R blade (closure terms, `terms.json`), so these numbers are supported by the reference code on the same blade [M]. Derived effect on the flexible-minus-rigid deltas if the shell carried them (our chain, tier D): D1 = D2 +0.96 pp (flap -0.13, edge +0.04, twist +0.75, axial +0.29), D3 +1.59 pp (section 7.3). The nodal-lever part (+0.4025 pp of D1) is the only piece measured in our own chain.

**NOT DECIDED / NOT MEASURED.** (1) What a nonlinear shell on the real layup gives: not measurable now (CalculiX NLGEOM fails on it, T10 / T13, L22; the TL path was not usable, T8 / T11, L25); every nonlinear number here is BeamDyn's. (2) The effect of the nonlinearity on any rated quantity: no coupled run with a nonlinear structure exists; the D effects are derived with S taken from style-2 band swaps (assumptions in section 3). (3) That the nonlinearity is a LIMIT of the formulation rather than a defect: the evidence says it is absent by construction, measured only through the beam; whether to declare it, and with which sensitivity, is the user's (T11 / L25 decided to declare with the BeamDyn sensitivity; nothing here reverses that).

## 11. What is NOT shown (carried, not worked around)

* Everything is one mesh (N20). BeamDyn standalone exists for the N20 field only: no N30 term. The N30 values are the stored row values and the read terms (section 4).
* The T82 floors were measured on the style-2 blade and carried to 0R by the assumption of RULE 2; the D rows have no reference-discretisation measurement (derived mapping: 0.20 pp (D1) and 0.24 pp (D3) from the W3 floor alone).
* T80 / T80b: the instrument offset between the fixed-geometry twin (ModCoupling 1) and q0's coupled ladder on the same field is not measured; G-T80b failed as pre-set (post hoc statistic passes); the follower-mode lever on the T80b field is not computed.
* The chain-derived channel split (section 3) uses band-swap sensitivities of the style-2 fields and assumes linear amplitude response; the AeroDyn-frame sensitivities differ from ours by 0.54 (D1) and 1.68 (D3) on the style-2 field.
* T92 flags: the control CO is not met as pre-set (the 0R-against-style-0 comparison is void as written; the nine row-value reads reproduce within 2.9e-6), K at station 0.50 symmetrised, SONATA mesh 400 one build per station.
* The slab comparator for W3 leaves a case no clause of RULE 5 covers (UNCLASSED); the rule is not amended.
* The closing decisions (production estimator, follower default, accepted linear-shell limit, which table is the reference) remain the user's; this document adopts nothing and changes no default, band, tolerance, anchor, registry or store row.
