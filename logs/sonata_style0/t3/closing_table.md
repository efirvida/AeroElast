# sonata-style0-adoption T3: the S5 closing table with the style-0 reference BESIDE the old one

Style-0 reference = the OpenFAST q0 (Richardson of DT 0.01 .. 0.00125) of the adopted style-0 blade; old reference = the stored q0 (`dt_refs5.json`); ours = the stored production N20 values (run 11790528, `coupled.json`), not re-read; verdicts by the unchanged bands of the Specs (S5: 5 % on the relative difference; D1-D3 also by the S5 text rule, 0.2 pp). Declared uncertainty of the reference blade (T2): EI_edge is not mesh-converged at eta 0.45-0.50 (about +2 % from SONATA mesh 400 to 500); the eta 0.1 section scatters run to run (K 1.26e-5); the net mesh excess in the mass is within 0.5 % at 22 of 26 stations (eta 0.10 +1.65 %, 0.20 +1.21 %). EVERYTHING IS ONE MESH: the N20 shell field and SONATA mesh 400; nothing here is mesh-converged.

## 1 Production configuration (N20), one line per row and definition

| id | row (unit) | old ref q0 | style-0 ref q0 (+- unc) | new ref from | ours | rel old | rel new | verdict old | verdict new | q0 shift |
|---|---|---|---|---|---|---|---|---|---|---|
| P1 | mean power (MW; T64 table definition) | +15.2548 | +15.2624 (+- 9.9e-05) | T84 (flex ladder on T84's blade) | +15.2348 | -0.13 % | -0.18 % | PASS | PASS | +0.050 % |
| P2 | mean torque (MN m; T64 table definition) | +19.2689 | +19.2784 (+- 0.00012) | T84 (flex ladder on T84's blade) | +19.2436 | -0.13 % | -0.18 % | PASS | PASS | +0.050 % |
| P3 | mean thrust (MN; T64 table definition) | +2.18146 | +2.17676 (+- 1.6e-05) | T84 (flex ladder on T84's blade) | +2.22321 | +1.91 % | +2.13 % | PASS | PASS | -0.215 % |
| D1 | flex-minus-rigid power, % of rigid (%; nodal at X+U (reported)) | -3.96183 | -3.91418 (+- 0.0013) | T84 flex + new rigid | -4.3363 | +9.45 % | +10.78 % | RED | RED | -1.203 % |
| D1 (diag) | flex-minus-rigid power, % of rigid (%; CCBlade integral (diagnostic)) | -3.96183 | -3.91418 (+- 0.0013) | T84 flex + new rigid | -3.76409 | -4.99 % | -3.83 % | PASS | PASS | -1.203 % |
| D2 | flex-minus-rigid torque, % (%; nodal at X+U (reported)) | -3.96182 | -3.91418 (+- 0.0013) | T84 flex + new rigid | -4.33554 | +9.43 % | +10.76 % | RED | RED | -1.203 % |
| D2 (diag) | flex-minus-rigid torque, % (%; CCBlade integral (diagnostic)) | -3.96182 | -3.91418 (+- 0.0013) | T84 flex + new rigid | -3.76409 | -4.99 % | -3.83 % | PASS | PASS | -1.203 % |
| D3 | flex-minus-rigid thrust, % (%; nodal at X+U (reported)) | -12.1715 | -12.3596 (+- 0.00064) | T84 flex + new rigid | -11.1594 | -8.31 % | -9.71 % | RED | RED | +1.546 % |
| D3 (diag) | flex-minus-rigid thrust, % (%; CCBlade integral (diagnostic)) | -12.1715 | -12.3596 (+- 0.00064) | T84 flex + new rigid | -10.6771 | -12.28 % | -13.61 % | RED | RED | +1.546 % |
| F1 | tip flap, axis read z 117 (m; T64 table definition) | +14.9992 | +14.1509 (+- 0.00078) | T84 (flex ladder on T84's blade) | +14.1195 | -5.86 % | -0.22 % | RED | PASS **MOVED** | -5.656 % |
| E1 | tip edge, axis read z 117 (m; T64 table definition) | -1.56022 | -1.47604 (+- 8.8e-05) | T84 (flex ladder on T84's blade) | -1.42548 | -8.64 % | -3.43 % | RED | PASS **MOVED** | -5.395 % |
| W1 | twist 0.6 R, production read (deg; T64 table definition) | -0.908093 | -0.939519 (+- 0.00036) | T84 (flex ladder on T84's blade) | -0.394635 | -56.54 % | -58.00 % | RED | RED | +3.461 % |
| W2 | twist 0.8 R, production read (deg; T64 table definition) | -2.40714 | -2.51415 (+- 0.00033) | T84 (flex ladder on T84's blade) | -2.18626 | -9.18 % | -13.04 % | RED | RED | +4.445 % |
| W3 | twist 0.95 R, production read (deg; T64 table definition) | -3.67061 | -3.79341 (+- 0.00075) | T84 (flex ladder on T84's blade) | -4.32249 | +17.76 % | +13.95 % | RED | RED | +3.346 % |
| R1 | our rigid power vs OpenFAST rigid (MW; T64 table definition) | +15.8842 | +15.8842 (+- 0.00023) | new (rigid ladder, adopted blade's mass) | +15.8307 | -0.34 % | -0.34 % | PASS | PASS | +0.000 % |
| R2 | our rigid torque vs OpenFAST rigid (MN m; T64 table definition) | +20.0639 | +20.0639 (+- 0.00029) | new (rigid ladder, adopted blade's mass) | +19.9963 | -0.34 % | -0.34 % | PASS | PASS | +0.000 % |
| R3 | our rigid thrust vs OpenFAST rigid (MN; T64 table definition) | +2.48377 | +2.48375 (+- 5.3e-06) | new (rigid ladder, adopted blade's mass) | +2.48896 | +0.21 % | +0.21 % | PASS | PASS | -0.001 % |

## 2 D1-D3: where the reference moved (pp of the delta) and the S5 text rule (gap to the reference, 0.2 pp)

| id | q0 old | q0 flex-only (T84) | q0 new | change from the flexible run | change from the rigid mass | gap old (pp) | gap new (pp) | rule old | rule new |
|---|---|---|---|---|---|---|---|---|---|
| D1 | -3.96183 | -3.91409 | -3.91418 | +0.04773 | -0.00009 | -0.3745 | -0.4221 | resolved | resolved |
| D2 | -3.96182 | -3.91408 | -3.91418 | +0.04774 | -0.00009 | -0.3737 | -0.4214 | resolved | resolved |
| D3 | -12.1715 | -12.3603 | -12.3596 | -0.18887 | +0.00074 | +1.0120 | +1.2002 | resolved | resolved |

## 3 The other three configurations (verdict old -> new, rel new)

| id | box_skin | follower | both |
|---|---|---|---|
| P1 | PASS -> PASS (+1.02 %) | PASS -> PASS (-0.08 %) | PASS -> PASS (+1.15 %) |
| P2 | PASS -> PASS (+1.02 %) | PASS -> PASS (-0.08 %) | PASS -> PASS (+1.15 %) |
| P3 | PASS -> PASS (+4.48 %) | PASS -> PASS (+2.11 %) | PASS -> PASS (+4.43 %) |
| D1 | RED -> RED (-17.87 %) | RED -> RED (-38.60 %) | RED -> RED (-74.15 %) |
| D1 (diag) | RED -> RED (-33.30 %) | RED -> RED (-6.26 %) | RED -> RED (-36.57 %) |
| D2 | RED -> RED (-17.89 %) | RED -> RED (-38.62 %) | RED -> RED (-74.18 %) |
| D2 (diag) | RED -> RED (-33.30 %) | RED -> RED (-6.26 %) | RED -> RED (-36.57 %) |
| D3 | RED -> RED (-26.71 %) | RED -> RED (-13.40 %) | RED -> RED (-29.83 %) |
| D3 (diag) | RED -> RED (-30.19 %) | RED -> RED (-13.43 %) | RED -> RED (-29.84 %) |
| F1 | PASS -> PASS (+4.84 %) | RED -> PASS (-2.29 %) | PASS -> PASS (+2.28 %) |
| E1 | RED -> PASS (-0.33 %) | RED -> PASS (-2.69 %) | RED -> PASS (+0.41 %) |
| W1 | RED -> RED (-52.78 %) | RED -> RED (-56.39 %) | RED -> RED (-51.07 %) |
| W2 | RED -> RED (-27.89 %) | RED -> RED (-12.08 %) | RED -> RED (-26.72 %) |
| W3 | RED -> RED (-13.95 %) | RED -> RED (+14.22 %) | RED -> RED (-12.90 %) |
| R1 | PASS -> PASS (-0.34 %) | PASS -> PASS (-0.34 %) | PASS -> PASS (-0.34 %) |
| R2 | PASS -> PASS (-0.34 %) | PASS -> PASS (-0.34 %) | PASS -> PASS (-0.34 %) |
| R3 | PASS -> PASS (+0.21 %) | PASS -> PASS (+0.21 %) | PASS -> PASS (+0.21 %) |

F1 (T84, T84's blade, BeamDyn standalone on the stored N20 loads; NOT re-run on the adopted blade): shell - q0_corrected = -0.0314 m = linear -0.335 m + nonlinear +0.280 m + closure +0.023 m. The total closes by cancellation of a linear and a nonlinear term, not through a vanished linear term.

E1 (T84, T84's blade, same chain): shell - q0_corrected = +0.0506 m = linear -0.016 m + nonlinear +0.043 m + closure +0.024 m (no large linear term to cancel: the nonlinear term is the largest).

## 4 The adopted blade against T84's blade: DT 0.01 flexible run (X1) minus T84's, applied to q0 as an ESTIMATE (assumes the effect at q0 equals the one at DT 0.01)

| id (config-independent) | effect on the reference | production: rel new -> rel adjusted | smallest margin to the 5 % band over the four configurations (pp; negative = the row is already beyond the band) | any verdict changed |
|---|---|---|---|---|
| P1 | +3.455e-06 % | -0.1805 -> -0.1805 | +3.851 | no |
| P2 | +4.559e-06 % | -0.1805 -> -0.1805 | +3.851 | no |
| P3 | +1.561e-06 % | +2.1339 -> +2.1339 | +0.524 | no |
| D1 | +3.361e-06 pp | +10.7844 -> +10.7845 | -69.151 | no |
| D1 (diag) | +3.361e-06 pp | -3.8345 -> -3.8344 | -31.574 | no |
| D2 | +4.435e-06 pp | +10.7650 -> +10.7651 | -69.176 | no |
| D2 (diag) | +4.435e-06 pp | -3.8343 -> -3.8342 | -31.574 | no |
| D3 | +1.373e-06 pp | -9.7103 -> -9.7103 | -24.827 | no |
| D3 (diag) | +1.373e-06 pp | -13.6129 -> -13.6129 | -25.188 | no |
| F1 | -5.231e-05 % | -0.2218 -> -0.2217 | +0.164 | no |
| E1 | -8.010e-05 % | -3.4256 -> -3.4255 | +1.575 | no |
| W1 | +3.271e-05 % | -57.9961 -> -57.9961 | -52.996 | no |
| W2 | +5.260e-06 % | -13.0418 -> -13.0419 | -22.893 | no |
| W3 | +1.491e-05 % | +13.9471 -> +13.9471 | -9.216 | no |

## 5 The stored reference (DT 0.01, t3 decks, 4-digit output: resolution about 0.03 %) on the adopted blade, beside the old stored one (production)

| id | old stored ref | style-0 stored ref | ours | rel old | rel new | verdict old | verdict new |
|---|---|---|---|---|---|---|---|
| P1 | +15.3109 | +15.3081 | +15.2348 | -0.50 % | -0.48 % | PASS | PASS |
| P2 | +19.3399 | +19.3362 | +19.2436 | -0.50 % | -0.48 % | PASS | PASS |
| P3 | +2.18433 | +2.17902 | +2.22321 | +1.78 % | +2.03 % | PASS | PASS |
| D1 | -2.72605 | -2.74374 | -4.3363 | +59.07 % | +58.04 % | RED | RED |
| D2 | -2.71699 | -2.73556 | -4.33554 | +59.57 % | +58.49 % | RED | RED |
| D3 | -11.7799 | -11.9944 | -11.1594 | -5.27 % | -6.96 % | RED | RED |
| F1 | +15.0352 | +14.1803 | +14.1195 | -6.09 % | -0.43 % | RED | PASS **MOVED** |
| E1 | -1.56652 | -1.48109 | -1.42548 | -9.00 % | -3.75 % | RED | PASS **MOVED** |
| W1 | -0.90857 | -0.940141 | -0.394635 | -56.57 % | -58.02 % | RED | RED |
| W2 | -2.40851 | -2.51561 | -2.18626 | -9.23 % | -13.09 % | RED | RED |
| W3 | -3.67158 | -3.79497 | -4.32249 | +17.73 % | +13.90 % | RED | RED |
| R1 | +15.74 | +15.74 | +15.8307 | +0.58 % | +0.58 % | PASS | PASS |
| R2 | +19.88 | +19.88 | +19.9963 | +0.59 % | +0.59 % | PASS | PASS |
| R3 | +2.476 | +2.476 | +2.48896 | +0.52 % | +0.52 % | PASS | PASS |

## 6 D11: the T74 non-mesh budget on the new reference (production; u_row is a property of our run and is kept; gap and reference uncertainty are the new ones)

| id | gap old | gap new | u_row | u_ref old | u_ref new | gap/sqrt(u_row^2+u_ref^2) old | new | resolved old -> new | D rule (0.2 pp) old -> new |
|---|---|---|---|---|---|---|---|---|---|
| P1 | -0.019954 | -0.027542 | 0.000178 | 0.000171 | 9.88e-05 | -80.6 | -135.1 | True -> True | n/a |
| P2 | -0.025205 | -0.03479 | 0.000225 | 0.000216 | 0.000124 | -80.7 | -135.2 | True -> True | n/a |
| P3 | +0.041758 | +0.046449 | 6.73e-06 | 1.72e-05 | 1.63e-05 | +2260.9 | +2630.3 | True -> True | n/a |
| D1 | -0.37448 | -0.42212 | 0.00111 | 0.00108 | 0.00133 | -241.7 | -243.5 | True -> True | resolved -> resolved |
| D1 (diag) | +0.19773 | +0.15009 | 0.00113 | 0.00108 | 0.00133 | +126.6 | +86.0 | True -> True | not resolved -> not resolved |
| D2 | -0.37372 | -0.42136 | 0.00184 | 0.00107 | 0.00133 | -175.7 | -185.8 | True -> True | resolved -> resolved |
| D2 (diag) | +0.19772 | +0.15008 | 0.00113 | 0.00107 | 0.00133 | +127.4 | +86.2 | True -> True | not resolved -> not resolved |
| D3 | +1.012 | +1.2002 | 0.000175 | 0.000524 | 0.000638 | +1832.9 | +1813.1 | True -> True | resolved -> resolved |
| D3 (diag) | +1.4944 | +1.6825 | 0.000271 | 0.000524 | 0.000638 | +2535.5 | +2426.8 | True -> True | resolved -> resolved |
| F1 | -0.8797 | -0.031382 | 0.00106 | 0.000521 | 0.000775 | -745.1 | -23.9 | True -> True | n/a |
| E1 | +0.13474 | +0.050563 | 0.000401 | 0.000112 | 8.76e-05 | +323.7 | +123.2 | True -> True | n/a |
| W1 | +0.51346 | +0.54488 | 9.25e-05 | 8.28e-06 | 0.000365 | +5529.8 | +1447.4 | True -> True | n/a |
| W2 | +0.22089 | +0.32789 | 0.000166 | 2.98e-05 | 0.000335 | +1308.7 | +877.0 | True -> True | n/a |
| W3 | -0.65188 | -0.52907 | 0.000211 | 5.66e-07 | 0.00075 | -3092.1 | -679.5 | True -> True | n/a |
| R1 | -0.05349 | -0.053505 | 3.52e-15 | 0.000363 | 0.000227 | -147.3 | -236.2 | True -> True | n/a |
| R2 | -0.067563 | -0.067584 | 4.44e-15 | 0.000461 | 0.000287 | -146.4 | -235.8 | True -> True | n/a |
| R3 | +0.0051935 | +0.0052144 | 0 | 1.17e-05 | 5.26e-06 | +442.0 | +990.6 | True -> True | n/a |
