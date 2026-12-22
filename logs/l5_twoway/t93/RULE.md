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
