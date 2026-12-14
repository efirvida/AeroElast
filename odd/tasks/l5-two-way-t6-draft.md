# L5 two-way T6 closure — PROPOSAL (draft; the parent and the user sign it off; NOT closed)

Status 2026-12-14. Replaces the draft of 2026-12-10/11 (decided state of L84 / L85), which predated T38-T46. T6 is NOT closed and L5 is NOT
closed by this file; `odd/tasks/thesis-validation-plan.md` is not edited. Documentation only: no source change, no run, no number computed
here. Every number is copied from the Log entry (L#) or the product file named in its row; "n/s" = not stated in the cited place. Where two
Log entries disagree the later one wins and both are named (section 7). A RED with a declared limitation is still RED.

Case and mesh of every number in section 1 (AGENTS physics rule 9): run 11785736 (T46, L132 / L134), HEAD snapshot 04bd3a03 (frame-fixed),
merged gmsh mesh `chord_divisions` 20 (33091 coupling nodes / 33138 elements, tip_cap True, web_min_thickness 0.001; L95 and the old draft),
coned (tilt -6 / precone -4), `kg_use_deformed_coords` false, 1e-6 limit, bem.structural_velocity on, deformed_precurve on, skin_arc twist
weights, 60 s / 6000 windows. Case files identical to T34's run and, against 11780239, one `solid.yaml` comment line (L132). Rigid twin:
the stored T23 record, re-measured on the fixed tree equal to 1.863e-16 relative (L132): 2.4890 MN / 19.9963 MN m / 15.8307 MW (L65). The
mesher configuration was NOT re-read for this draft; the evidence of identity is `logs/l5_twoway/t46/case_diff_vs_11780239.txt` as L132
describes it. Mesh convergence evidence for the rows: section 1 column "S6 band". Reference: OpenFAST v5 + SONATA BeamDyn blade (T3, DT 0.01),
deck in brackets (L3, L32, L65); tolerance 5 % relative (S5, thesis plan S3), mesh band 1 % / 0.2 pp (S6). All tool errors below are the
tool's, as printed in `logs/l5_twoway/t46/table.md` (section 1 and 4).

## 1. Verdict table (S5 / S16: production twist estimator only; run 11785736, N20)

| id | quantity | ours (T46) | reference (OpenFAST SONATA; deck) | error (T46) | tolerance | verdict | S6 band N20-N30 (L97, runs 11780239 / 11781412, pre-frame-fix) | Log |
|---|---|---|---|---|---|---|---|---|
| P1 | mean power | +15.398538 MW | 15.311 MW; deck 15.351 | +0.572 % | 5 % | PASS | inside | L134, L97, L32 |
| P2 | mean torque | +19.450424 MN m | 19.340 MN m; deck 19.391 | +0.572 % | 5 % | PASS | inside | L134, L97 |
| P3 | mean thrust | +2.2361792 MN | 2.184 MN; deck 2.186 | +2.374 % | 5 % | PASS | inside | L134, L97 |
| D1 | flex-minus-rigid power, % of rigid | -2.7300301 | -2.726; deck -2.469 | -0.004 pp | 5 % of the reference delta (tool; S13: one code's own delta has no band) | PASS vs SONATA (vs deck RED, +10.7 % rel on 11780239, old draft) | inside (0.031 / 0.045 pp, deltas, L97) | L134, L97, L84 |
| D2 | flex-minus-rigid torque, % | -2.7300298 | -2.717; deck -2.461 | -0.013 pp | same | PASS vs SONATA (vs deck RED, +11.1 % rel on 11780239) | inside | L134, L97 |
| D3 | flex-minus-rigid thrust, % | -10.156151 | -11.780; deck -11.723 | +1.624 pp | same | RED (-13.8 % rel on 11780239, old draft) | inside | L134, L97 |
| F1 | tip flap, axis read z 117 | +14.190371 m | 15.035 m; deck 14.583 (tip node) | -5.619 % | 5 % | RED (tip-node read -6.255 %, also RED) | inside (+0.346 %) | L134, L97 |
| E1 | tip edge, axis read z 117 | -1.4348554 m (tool sign) | 1.567 m (magnitude as the report prints); deck 1.324 (node) | -8.405 % | 5 % | RED (tip-node read -8.111 %, also RED) | inside | L134, L97 |
| W1 | twist 0.6 R, production read | -0.37868137 deg | -0.909 deg (OpenFAST RDzr) | -58.321 % | 5 % | RED | inside | L134, L97 |
| W2 | twist 0.8 R, production read | -2.1440993 deg | -2.409 deg | -10.978 % | 5 % | RED | OUTSIDE (production 0.8 R -5.721 %, L97; -5.72 %, L101) | L134, L97, L120 |
| W3 | twist 0.95 R, production read | -4.2697949 deg | -3.672 deg | +16.293 % | 5 % | RED | inside | L134, L97 |
| W4 | tip twist (S5 names it) | NO MEASUREMENT in T46; only `last_strip_ours_deg` -4.0118 of run 11780239 (`tight60_false_report.json:648`) | OpenFAST tip rotation -3.995 deg SONATA [-3.711 deck] (L3, `...json:13`) | none in any file; none computed here | 5 % | NOT JUDGED | n/s (the tip strip "does not converge in N: 3.36 / 3.27 / 2.25 deg at N15 / N20 / N30; quote twist at r/R <= 0.95 only", `odd/tasks/l5-one-way.md:27-28`) | L3, l5-one-way |

Rows kept OUT of the table (S16, user): the rigid-slab reads (0.6 / 0.8 / 0.95 R) and the equal-weight read are diagnostics in the Log, they
do not converge in mesh (rigid-slab N20-N30 +1.587 / +6.694 / +5.044 %, L97); the rigid-slab 0.8 R "PASS" is a cancellation (L65), not agreement.

Notes on the table.
- Run provenance: every "ours" cell is run 11785736 (T46). Not from it: the references (L3 / L32 / L65), the rigid twin (stored T23, re-measured
  equal), the S6 band column (pre-frame-fix runs 11780239 / 11781412, key false, N20 and N30), the W4 cell (11780239), the "% rel" in the D
  rows (11780239; T46 moves each delta by <= 4.7e-3 pp, L134, so the verdicts are unchanged, but the relative figures were not re-printed).
- Mesh flags (rule 9). (i) The band column is NOT measured on the frame-fixed tree: N30 exists only for runs that predate the fix (L97); T46 is
  N20 only (L134: "a change between two runs on the same mesh, not a convergence claim"); T46 moved nothing outside the S6 scale (IDENTICAL 9 /
  CHANGED inside scale 7 / OUTSIDE 0 of 16). (ii) F1 / E1 / W1-W3 are the production strip read on N20; W2 is not converged over N20 / N30 / N40
  (L102, L120). (iii) Sensitivities quoted in section 2 come from N20 (T27, T30, T41, T43) except the L101 / L102 band numbers (N20 / N30 /
  N40); none of them is mixed inside one table cell.
- T46 verdicts: "Rows whose verdict moved: none" (L134, `table.md` section 4). Health: 6000 windows, 0 non-finite cells, growth 0.999891, drifts
  at the 1e-7 level (L134).

Against the T44 candidate references (NOT adopted; re-baseline is the user's decision, section 6 Q2): L130 (values for run 11780239): power and
torque delta rows go PASS -> RED (-0.009 -> +1.227 pp, delta rel +0.3 -> -31.0 %); thrust delta stays RED (+1.622 -> +2.015 pp, -13.8 ->
-16.6 %); rigid-vs-rigid power / thrust +0.58 / +0.52 -> -0.34 / +0.21 % PASS; flexible means PASS; tip flap -5.62 -> -5.39 % and tip edge
-8.43 -> -8.06 % stay RED; twist rows unchanged. Candidate references (Richardson of DT 0.005 / 0.0025 / 0.00125): power / torque delta
-3.9618 +- 0.0011 %, thrust delta -12.1715 +- 0.0005 %, flex power 15.2548 MW, rigid power 15.8842 MW, tip flap 14.9992 m, tip edge -1.5602 m
(L130). Not re-applied to run 11785736 here.

## 2. Every RED: cause, torque / power sensitivity, status

Status vocabulary: explained = cause and sensitivity both present in the Log; declared limitation = the user took a declaration decision;
open = a cause or a sensitivity is missing. Declarations by the user so far: T11 geometric nonlinearity (L25), T40 twist 0.8 R (L120), S17 tip
flap read (L136). Everything else below is NOT yet declared by the user.

| red | diagnosed cause | torque / power sensitivity (Log) | status |
|---|---|---|---|
| D3 flex-minus-rigid thrust (+1.624 pp) | run 11780239 vs OpenFAST + SONATA, closure <= 0.003 pp (L91): +1.622 pp = structure -0.884 + geometric nonlinearity +2.042 + load feedback -0.145 + aero model +0.606. Nonlinearity: declared (T11, L25; BeamDyn nl - lin; real-model rated nonlinear solve not done, `nl-rotating-blade.md` T1-T4 all pending). Aero term: carried by the OpenFAST reference's tight-coupling time step (T44, section below), at DT -> 0 the aero term is +0.998 / +1.184 pp (L129, arithmetic) and the thrust-delta gap +2.015 pp (L130); NOT isolated: why +1.0 / +1.2 pp at DT -> 0 against the identical-geometry -0.21 / +0.18 (twist mapping, edge channel, reference sweep not re-split, L129), the thrust remainder -0.21 pp (L129). T46: frame fix moves it +1.322e-3 pp. | the power agreement of D1 / D2 is a cancellation (-0.871 + 1.016, L91); aero term power -0.051 pp (DT 0.01) -> +1.184 (DT -> 0, L129); against the candidate reference the power / torque deltas are RED +1.227 pp (L130) | partly explained; remainder OPEN; the RED stands |
| F1 tip flap (-5.619 %) | structural: shell stiffer in flap than SONATA (L3 model residual, S-2 +8.1 %). Chain on 11780239, gap +0.844 m = reference closure +0.460, load -0.416, BeamDyn nl -0.338, structure +1.138, ours closure -0.000 (old draft, `tight60_false_report.md:88-98`); N30 cross-application: structure -5.45 %, load +1.80 % (L77). T44: against the candidate reference -5.39 % (L130). S17: fluid model not shown to explain it (L135) | channel swap F1 -> F2 -0.052 pp thrust / +0.007 pp power, F2 -> F3 -0.001 / -0.026: <= 0.053 pp thrust (0.0013 MN), <= 0.026 pp power (0.004 MW); stored L91 / L77 numbers, N20, `t43/tipflap.md` (L125). Structure feedback <= 0.11 m flap (L36, pre-merge) | explained (cause + sensitivity present); the RED itself is not declared by the user; the S17 reading IS declared (L136) |
| E1 tip edge (-8.405 %) | structural at both meshes (N30 key-true cross-application: BeamDyn nl edge under our loads -1.524 m vs ours -1.422: structure -6.69 %, load +1.43 %; N20 -6.75 % / +1.57 %, L77); remainder about -3.3 %, edge channel at most about 1 % (estimate, L124). Edge channel unfed (S7): T42 found the BEM frame mirrored (sign-inverting for sweep), fixed by T45 (L131, 04bd3a03), the sweep sign is now AeroDyn's; still unfed. Zhou configuration: blade data carry the edge (official-deck BeamDyn -1.285 m, +5.3 % vs Zhou, against SONATA -1.520 m, +24.6 %, the L10x entry of `logs/l5_twoway/t38/README.md`). T44: -8.06 % against the candidate reference | NOT measured for the gap itself. Closest, a different quantity (feeding the edge channel, physical frame, deformed-flap field, +TDyr): thrust -0.438 pp, torque -1.428 pp from loads, -0.588 pp with the sweep lever (AeroDyn r3 -0.382 / -0.487), L124; production torque carries no sweep lever (+0.66 to +0.84 pp, L124 / L126) | OPEN (cause split, remainder not isolated; sensitivity of the red NOT measured) |
| W1 twist 0.6 R (-58.321 %) | gap -0.483 deg (11780239 rigid-slab read; -0.476 on the merged mesh, L65): BeamDyn geometric nonlinearity 51 %, linear structure 47 % (L32); linear part = shear-centre / bend-twist pair 96 %, torsion 9 % (T14, L34); ~80 % builds between z 30 m and 0.6 R; the nonlinear half belongs to the unbuilt T8 solver | inboard (r/R < 0.65-0.75) twist gap alone, BeamDyn nl, N20: thrust -0.67 .. -1.36 pp, torque / power -0.16 .. -0.42 pp of rigid (cut 0.70: -0.985 / -0.268, -0.0245 MN, -0.0424 MW); linear -0.33 .. -0.63 / -0.07 .. -0.17; the cut sets the number, a range (L125) | explained (cause + sensitivity); declaration is the user's (L125) |
| W2 twist 0.8 R (-10.978 %) | TE-panel response (K_G-amplified, panel >= 75 % of its linear buckling load), see "TE-panel non-convergence" below; definition spread 0.315 deg vs gap 0.263 deg (L123) | production-twist band -0.056 / -0.047 pp (thrust / power), "the local 0.8 R band matters 0.01-0.03 pp" (+0.028 / +0.011 pp for r/R 0.75-0.85, L101) | DECLARED LIMITATION (user L120); RED stays, S6 band at 0.8 R OUTSIDE by decision |
| W3 twist 0.95 R (+16.293 %) | gap -0.600 deg (-16.33 %, L123 sign) = ring read of the TE panel -0.984 + structure +0.036 + nonlinearity +0.466 + loads -0.032 + closure -0.085 (H1b isolated: read = 164 % of the gap; box read inside BeamDyn F2 at +0.036 deg). 1/cos(flap slope) explains 93 % of the 0.176 deg RDzr -> Theta offset but fails the pre-set precision (H1a NOT isolated, no defect named). "Definition spread >= gap" declared by the worker at 0.95 / 0.8 R (T41), not by the user | the gap ALONE is NOT measured (T43 "NOT shown: 0.95 R"); closest: outboard twist swap to BeamDyn nl, power +0.297 pp (cancels the inboard -0.268, L125); estimator swaps skin_web -0.230 / -0.163, box +1.829 / +1.383 pp (thrust / power, L101 / L123); production twist 0.9-1 R N30 on N20 field -0.080 / -0.050 pp (L101) | cause isolated (read); sensitivity of this red alone OPEN; not declared by the user |
| aero-model time-step artefact (T44; moves D1 / D2 / D3 against the OpenFAST references) | carrier = spurious AeroDyn inflow epsilon = Omega Gamma' (generalized-alpha velocity coefficient, h/2 at RhoInf 1, proportional to DT; absent with ElastoDyn blades and ModCoupling 1) in the tight-coupled BeamDyn runs; identical-geometry gap of our BEM -0.636 / -1.148 pp at DT 0.01 -> -0.210 / +0.177 at DT -> 0 (L129, L130). The OpenFAST references converge to first order (L130) | the reference deltas move: power delta -2.709 -> -3.961 %, thrust delta -11.782 -> -12.171 % (L129 / L130); rows flagged "reference to be re-baselined (user decision)", nothing re-baselined | explained (reference artefact, found by number); the OpenFAST line that places the term is not pinned (L130); re-baseline OPEN (Q2) |
| frame T42 -> T45 -> T46 | production BEM was the x-mirror of the physical frame (precone / tilt / precurve signs, `engine.py:286,299-300`); per-azimuth Np(psi) = physical Np(-psi) to 2e-10 N/m; tilt 1P sin part reversed (Np -3.0 to -3.1 % of the local mean; one-blade 1P error 3.4 / 4.0 / 3.1 % thrust / torque / flap root moment). Azimuth means, flap / twist / radius / precurve channels, Zhou (tilt 0) runs not affected (L126). Hub radius refuted (stations 0.000 m, L126). Fixed at the single hand-off (04bd3a03, L131); verifier approved | integral means: 9 / 16 IDENTICAL, 7 CHANGED inside the S6 scale, 0 OUTSIDE, no verdict moved (L134); 1P tip flap A 0.113 -> 0.131 m, tip edge A 0.0111 -> 0.0309 m (OpenFAST 1P is information only, not pass / fail) | explained and fixed. NOT shown: yaw sign (R3-001, L131), cause of the 1P coefficient behaviour (L134), full suite on 04bd3a03 |
| TE-panel non-convergence (T35, T36, T37, T39, T40) | the TE-panel mode does NOT converge N20 -> N30 -> N40 (residual at r/R 0.822 141.8 -> 150.8 -> 181.0 mm; production twist 0.8 R -2.162 / -2.040 / -2.110 deg, N30 - N40 -3.3 %, L102). It exists because the production projection loads the panel (cap-only loads: residual 141.8 -> 9.3 mm) but its growth is not node weighting, load law (T37) or smooth-load compliance; K_G alone amplifies the residual x1.99 / 2.06 / 2.31 (T39); the panel sits at >= 75 % of its linear buckling load (ccx N20 lambda_cr 1.337 = 75 %, ours 1.545 / 1.490 / 1.415 N20 / N30 / N40); CalculiX S8R reproduces mode, place z 95.34 m and prestress (L120). No single cause isolated for the growth (L103); converged lambda_cr NOT obtained | loads band N20 - N30 -0.056 / -0.047 pp (inside 0.2, L101 / L120); N30 - N40 0.154 / 0.103 pp, inside but growing (L102) | DECLARED LIMITATION (user L120, option 1: skin-ring twist stays the BEM input); not a pass |

Also in the Log, not a row of section 1: Zhou-configuration reds (section 3).

Sensitivity of the twist feedback as a whole (S11, T27, L96, N20 only): twist-feedback scale 0 minus reference 11780239: power / torque +2.711 %,
thrust +11.671 %, flex-minus-rigid power / torque +2.637 pp (96.4 % of the reference delta), thrust +10.486 pp, tip flap +3.280 m
(+23.110 %). Not a sensitivity of any single red.

## 3. Zhou 2025 (secondary) and S17, as of L135 / L136

Zhou configuration (tilt / precone 0, N20, 11782182 with gravity ON, L106 / S15; run 11781410 gravity OFF, L95; rigid twin 11780192 BEM-only,
L78). Not the same configuration as section 1 and not a same-mesh pair with it. One mesh, no S6 band (L95). Frame fix does not touch tilt 0 (L126).

| quantity | ours | Zhou (Table 6 / Table 4 "Present") | result | Log |
|---|---|---|---|---|
| rigid thrust / power | 2.5445 MN / 16.3957 MW | 2.53 / 16.11 | +0.57 % / +1.77 % PASS | L78, L95 |
| flexible thrust | 2.2721 MN (gravity ON) | 2.20 | % not printed in L106; gravity OFF 2.2734, +3.34 % PASS (L95) | L106, L95 |
| flexible power | 15.5773 MW | 14.76 | +5.54 % RED (OFF +5.64 %) | L106 |
| flex-minus-rigid thrust / power | -10.7030 / -4.9916 % | -13.04 / -8.38 % | gaps +2.341 / +3.388 pp (L106); +2.338 / +3.3883 pp (L116 / L135, later); S13 / S14: no band, not attributed by gravity (<= 0.1 pp) | L106, L135 |
| tip flap | 13.9252 m | 13.86 | +0.47 % PASS | L106 |
| tip edge | -1.4138 m | -1.22 | +15.89 % RED | L106 |
| tip torsion, production tip strip | -3.7663 deg | -3.60 | +4.62 % PASS (the rigid-slab read -8.91 % RED is a diagnostic, S16) | L106 |

S17 per quantity as of L135, unchanged by L136 (gap = ours - Zhou; fluid term = BEM -> OLAF, OpenFAST v5 on the same BeamDyn structure; neither code
is the truth, S13 / S14):

| quantity | gap | S17 verdict | basis (L135) |
|---|---|---|---|
| flex-minus-rigid thrust | +2.3380 pp | DOES NOT | coupled fluid term -1.0364 / -1.6793 pp, wrong direction (-44 % / -72 %) |
| flex-minus-rigid power | +3.3883 pp | DOES NOT | +0.5537 / -2.0674 pp = 16 % best set |
| rigid thrust / rigid power | +0.5731 % / +1.7734 % | NOT DECIDED | scan spread 16.48 / 16.56 times the gap over 7 COMPLETE points, no plateau |
| flexible power | +5.5373 % | DOES NOT | -3.8461 / +0.7021 % of Zhou, 13 % best set |
| tip edge | magnitude 0.194 m (+0.1938 in L135; -0.194 in L116, sign convention) | DOES NOT | coupled -0.0361 / +0.0356 m, agrees with the proxy |
| tip flap | +0.0652 m | NOT DECIDED; DECLARED (L136) | scan NOT DECIDED (22.65 times the gap); coupled read DOES NOT; proxy read NOT DECIDED; the two reads disagree and the cause of the disagreement is NOT isolated (user: "Declarar ambas y seguir (recomendado)") |
| tip twist | magnitude 0.166 deg (+0.1663 in L135; -0.166 in L116) | DOES NOT | both sets move it away; Zhou's Mp unpublished |

Answer carried from L135: the fluid model (BEM vs vortex wake) does not explain the gap: at most 16 % of the flex-minus-rigid power gap and 13 % of
the flexible power gap, none of the thrust-delta, edge and twist gaps; the rigid gaps and the tip flap depend on the OLAF regularisation. No ALM
run exists. Twin-vs-coupled offset at 8 D -1.020 / -0.735 pp (guideline) and -1.198 / -0.893 pp (Zhou's set), inside the L116 allowance 1.39 / 1.22.

## 4. Decisions and declarations carried from the earlier draft (still the state; numbers from the Log)

- K_G key = reference coordinates (`kg_use_deformed_coords` false), user "Referencia (false) (Recomendado)" (L84; T29 done, L87). Effect true minus
  false at 1e-6 (L81): power / torque -0.357 %, thrust -0.482 %, deltas -0.348 / -0.433 pp, tip flap -0.728 %, tip edge -0.848 %. Not established
  (L81, L83, L84): an independent K_G(u) reference, 1e-8 convergence, whether T18 r1 is the same mechanism.
- Geometric nonlinearity DECLARED with the BeamDyn nl - lin sensitivity (T11, L25): tip flap -0.826 m, twist 0.95 R -0.794 deg (pre-merge N20).
- Flap / precurve channel stays on (T7, T4b L36): +2.03 % torque / power, +1.71 % thrust of rigid; edge channel NOT fed (S7).
- Structural velocity in the BEM inflow is the default (T20, L63) with the guard of T25 (L68), exercised in unit tests and a 50-window smoke only.
- Twist definition = skin wall-length weights, already production (L84 b); the AGENTS.md row "section rotation (twist)" is stale and is corrected at the closure.
- One-way gate (S2): T2 "done, gate NOT closed" (L9: edge RED, twist 0.95 R RED, profile RED); declared with the L9 reds as written, taken by the parent as covered by the user's "ya terminaron las mediciones vamos a cerrar L5" (L84 c, stated to the user without objection).

## 5. NOT shown (complete, blunt)

- N20 only: every number of section 1 and of T27, T30, T41, T43, T26, T32; the T44 candidate references are OpenFAST first-order extrapolations in DT (p = 1.00-1.05, L130), not a mesh statement. No N30 and no N40 coupled run on the frame-fixed tree; the S6 band column is from runs that predate the fix. N40 exists as a static proxy only (T35), no coupled N40.
- No full suite on the frame-fixed tree. HEAD at T46 was 04bd3a03. check[full] OK is for fdf6a682 only: 26 failed all KNOWN-RED, 0 NEW-FAIL, 0 NEW-SKIP, 2315 passed, 12 xfailed (L133). On 04bd3a03: BEM / rotor groups 336 tests, 5 failed all KNOWN-RED, check.sh quick OK, independent verifier approved (L131) — not a full suite.
- The 16 registered known-skips (`scripts/known-skip-full.txt`) have NO result and were not read (L133).
- N30 unstable (T15): the T15 line still reads "N30 UNSTABLE on the merged mesh (L39), open"; the line was not updated. Later entries show N30 stable to 60 s under the T22 / T28 settings (structural velocity on, web_min_thickness 0.001; L74, L97), so the later one wins for those settings; N30 on the T15 settings is not rerun; no N30 on the fixed tree.
- T13 (ccx-preCICE two-way): deferred (L22), never run. T8 / T11: the real-model rated nonlinear solve is future work; `odd/tasks/nl-rotating-blade.md` T1-T4 all read "pending". T10: CalculiX NLGEOM only on a uniform-thickness proxy (done partial, L22).
- Task lines whose own text carries no final disposition: T17 "N20 run done, NOT SETTLED (L45)": N30 never run; diagnosis T18 (L46), fix T20 (L59, L62), the later runs are T22 / T23, the T17 line itself is not updated. T19: "BeamDyn rotation comparison not done"; scale -1 (11778160) hit the K_G(u) defect at 12.6 s, not usable beyond; threshold gain bracketed 0.75-1. T21: "diagnosis likely (L50)", deformed assembly vs rebuild not separated, negative-eigenvalue chain still a proxy; key decided by L84. T24: "early divergence from window 11 unexplained"; the T21 decision is L84. T16: web_min_thickness production value and default not decided (1 mm recommended; the runs use 0.001). T6's own line still says "WAITING on T32, T33 and T35": all three are read (L106, L101, L102), the line is stale and was not edited.
- Twist: converged lambda_cr, nonlinear pre-buckling and the twist effect of the web floor not obtained (L120); which twist the BEM is fed (S8) is not decided beyond T40 option 1; H1a (RDzr -> Theta offset) not isolated (L123); the true section rotation has no independent reference (L101); tip twist has no verdict (W4).
- Torque / power sensitivity NOT measured: the tip-edge red for itself; the 0.95 R twist gap for itself (T43 "NOT shown: 0.95 R").
- The OpenFAST line that places the Omega Gamma' term; a direct DT -> 0 run; the stock-deck pair at DT -> 0 (predicted, not run); the RhoInf dependence (L130).
- The cause of the T46 1P coefficient behaviour (the pre-set reading aid failed in four places, L134); the OpenFAST 1P has no pass / fail; yaw sign of the fixed engine (L131 R3-001); the T31 stored products predate the fix and are not regenerated (L131).
- S17: a plateau below wake factor 0.25 / above 1.5, CoreSpreadEddyVisc, RegFunction, DTfvw other than 6 deg, a coupled rigid OLAF at 8 D, the mechanism of the twin-vs-coupled offset, the cause of the tip-flap disagreement between the coupled tip and the proxy (declared, L136), gravity under OLAF, Zhou's blade data / pitch / averaging window / Mp, an ALM result (L135).
- Reference convergence in DT beyond the extrapolation (L130); the re-baselined references are not adopted.
- Zhou configuration: no mesh band, no BeamDyn / SONATA reference for 0 / 0 (T30 machinery not applied), the 2.34 / 3.39 pp gaps not attributed (L95, L106, L135).

## 6. What T6 still needs

Evidence required by the specs that does not exist:
1. S5 "tip twist": no verdict row and no measurement in T46 (W4). Only the last strip of 11780239 exists, and the Log says the tip strip is not evidence.
2. S5 "every red with ... torque/power sensitivity": missing for the tip-edge red (E1) and for the 0.95 R twist gap alone (W3); the thrust-delta red (D3) has a split but its aero term is not isolated.
3. Mesh band (S6) on the frame-fixed tree: not measured (N20 only); decide whether the pre-fix band stands (T46 changed nothing outside the scale).
4. A full suite on 04bd3a03 (T34 closure condition was met for fdf6a682 only) and the 16 known-skips unread. Cost reference: 5:45:05 on 16 tasks (L133).

Decisions only the user can take:
- Q1. Tip twist for S5: (a) judge the 0.95 R production row W3 as the S5 tip-twist quantity, since the tip strip is not evidence; (b) have the report tool print a percentage for the last strip of 11780239 (post-processing, but the strip does not converge: 3.36 / 3.27 / 2.25 deg at N15 / N20 / N30); (c) declare tip twist NOT measured and leave the row NOT JUDGED.
- Q2. OpenFAST references (T44): (a) keep the stored t3 references (DT 0.01) and print the candidate ones beside them (D1 / D2 then PASS vs stored, RED +1.227 pp vs candidate); (b) re-baseline to the candidate references (D1 / D2 RED, D3 RED +2.015 pp, L130); (c) re-baseline and rerun nothing else.
- Q3. Declarations of the reds that are not yet declared: D3, F1, E1, W1, W3 (section 2). (a) declare all five as measured, with cause and sensitivity as listed, E1 and W3 with the sensitivity marked NOT measured; (b) declare D3, F1, W1 and ask for one measurement each on E1 (tip-edge torque / power sensitivity) and W3 (0.95 R twist gap alone, T43 recipe); (c) declare none and keep L5 open.
- Q4. Zhou secondary (S14): are the gaps +2.338 / +3.3883 pp (flex-minus-rigid), +5.54 % (flexible power) and +15.89 % (tip edge) accepted as method limitation with "cause not isolated, fluid model excluded as the explanation (L135)"? (a) yes, declare; (b) no, keep them open.
- Q5. Edge channel (S7): its sign is now arbitrated (T42, T45). (a) keep it unfed and declared; (b) open a task to feed it (sensitivity measured in L124: thrust -0.438, torque -1.428 pp from loads).
- Q6. Full suite on 04bd3a03 (item 4): (a) run it before closing; (b) declare it NOT shown and close without it.

Bookkeeping at the closure, parent, NOT done here: status lines of T6, T21, T22, T24, T46 (its line says "commit: pending", git log has 2a28952e with the T46 tool and read) and `thesis-validation-plan.md` T4 / T5; the AGENTS.md "section rotation (twist)" row; `docs/validation_closures.md` rows that carry L5 numbers.

## 7. Where two Log entries disagree (later wins, both named)

- Zhou flex-minus-rigid gaps: L106 +2.341 / +3.388 pp, L116 / L135 +2.338 / +3.3883 pp (later used in section 3).
- Tip edge and twist gaps of S17: L116 -0.194 m / -0.166 deg, L135 +0.1938 m / +0.1663 deg: same magnitude, opposite sign convention.
- D3 thrust-delta gap: L91 +1.622 pp, L129 +1.625 -> +2.014, L130 +1.622 -> +2.015 (L130 used), T46 +1.624 (table.md).
- Tip edge against the candidate reference: L129 -8.05 %, L130 -8.06 % (L130 used).
- T15 N30 "UNSTABLE" (L39) vs N30 stable under T22 / T28 settings (L74, L97): later wins for those settings.
- W3 gap sign: tool prints +16.293 % (ours more negative than the reference), L123 prints -16.33 % (BeamDyn minus ours): same quantity.

## 8. Specs covered

S5: all rows of section 1 except W4 (no measurement); sensitivities per section 2 with the two gaps named. S11: K_G key (L84, T29), flexible Zhou-configuration run (T26 L95, T32 L106), twist-feedback 0 run (T27 L96): evidence present. S15: twist attacked and diagnosed (T33, T35-T41), gravity twin run (T32). S16: N40 refinement done (T35, L102), the table judges the production estimator only. S17-S19 as inputs: section 3 (S17, L135, L136), section 2 frame row (S19, T42 / T45 / T46), S18 measurements T41-T46.
