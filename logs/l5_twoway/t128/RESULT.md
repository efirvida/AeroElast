> **STATUS UPDATE 2026-12-27 (T142; added at the top, nothing below this block was changed).**
> Line 3 below ("The acceptance of this table is the user's and is NOT given") is superseded: the user ACCEPTED this table as the closing table of L5 two-way on 2026-12-26
> (decision S21, entry L285 of `odd/tasks/l5-two-way.md`), and L5 two-way was closed on it on 2026-12-27 (S28, L317), WITH the declared compensation of L317
> (never quote D3 or F1 without it; record: `docs/validation_l5_two_way.md`). No number, class or mesh statement of this file or of `table.md` / `result.json` moved.

# L5 T128 result: the closing table on the corrected mesher, production estimator `flat_cut`

Task: `odd/tasks/l5-two-way.md` T128 (L281). Pre-set `README.md` (sha256 267a361e..., 2026-12-25T20:23:47-03:00) with `ADDENDUM_1.md`. Numbers: `result.json`, `table.md` (final, regenerated 2026-12-26 08:23; tool `tools/l5tw_t128_read.py`). Independently verified 2026-12-26 (every value, class and mesh statement recomputed from the raw outputs; reported through the parent, no VERIFICATION.md on disk). **The acceptance of this table is the user's and is NOT given.**

## 1. Runs and meshes

| column | run (`$SCRATCH/l5_twoway/t126/`) | mesh |
|---|---|---|
| cut N20 (production estimator) | cut_n20-11800099 | N20, 33091 nodes / 33138 elements (coupling mesh) |
| cut N30 (production estimator) | cut_n30-11800097 | N30, 70681 / 70756 |
| ring N20 / N30 (opt-in read, beside) | ring_n20-11800098 / ring_n30-11800096 | the same two |

gmsh chord-scaled mesher, `chord_divisions` N, corrected trailing-edge fill (f7f18809); code: the frozen snapshot of 137b3dff; rigid twins of the corrected mesher (job 11800472). Reference: OpenFAST with the BeamDyn blade style 0R. Rows, bands and classes unchanged from L216 (README section 3). All numbers of one column come from one mesh; N20 and N30 are two meshes side by side: **a difference, not a convergence proof; no row is called converged.**

## 2. The table (`table.md`, verbatim)

| row (unit) | 0R | cut N20 | cut N30 | rel % N20 / N30 | gap N20 / N30 | band | class N20 / N30 | d_mesh (share) | S6 | L216 N20 / N30 | L216 class | change N20 / N30 | ring N20 / N30 | ring class |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 (MW) | +15.274 | +15.267 | +15.27 | -0.05 / -0.03 | -0.007036 / -0.004222 | 5 % | PASS / PASS | 0.0028 (0.37 % of band) | inside | +15.235 / +15.233 | PASS / PASS | +0.0319 / +0.0369 | +15.274 / +15.272 | PASS / PASS |
| P2 (MN m) | +19.293 | +19.284 | +19.288 | -0.05 / -0.03 | -0.008889 / -0.005334 | 5 % | PASS / PASS | 0.0036 (0.37 % of band) | inside | +19.244 / +19.241 | PASS / PASS | +0.0403 / +0.0467 | +19.293 / +19.291 | PASS / PASS |
| P3 (MN) | +2.175 | +2.2323 | +2.2332 | +2.63 / +2.68 | +0.05724 / +0.05821 | 5 % | PASS / PASS | 0.00097 (0.89 % of band) | inside | +2.2232 / +2.2223 | PASS / PASS | +0.00906 / +0.0109 | +2.2349 / +2.2341 | PASS / PASS |
| D1 nodal (pp) | -3.8421 | -4.1406 | -4.1225 | +7.77 / +7.30 | -0.2985 / -0.2804 | 0.2 pp resolution | resolved- / resolved- | 0.018 (0.09 of 0.2 pp) | inside | -4.3363 / -4.3487 | resolved- / resolved- | +0.196 / +0.226 | -4.0984 / -4.1065 | resolved- / resolved- |
| D1 diag, CCBlade (pp) | -3.8421 | -3.5625 | -3.5447 | -7.28 / -7.74 | +0.2795 / +0.2973 | 0.2 pp resolution | resolved+ / resolved+ | 0.018 (0.09 of 0.2 pp) | inside | -3.7641 / -3.7781 | not resolved / not resolved | +0.202 / +0.233 | -3.5186 / -3.5283 | resolved+ / resolved+ |
| D2 nodal (pp) | -3.8421 | -4.1398 | -4.1216 | +7.75 / +7.28 | -0.2977 / -0.2796 | 0.2 pp resolution | resolved- / resolved- | 0.018 (0.09 of 0.2 pp) | inside | -4.3355 / -4.3479 | resolved- / resolved- | +0.196 / +0.226 | -4.0975 / -4.1058 | resolved- / resolved- |
| D2 diag, CCBlade (pp) | -3.8421 | -3.5625 | -3.5447 | -7.28 / -7.74 | +0.2795 / +0.2973 | 0.2 pp resolution | resolved+ / resolved+ | 0.018 (0.09 of 0.2 pp) | inside | -3.7641 / -3.7781 | not resolved / not resolved | +0.202 / +0.233 | -3.5186 / -3.5283 | resolved+ / resolved+ |
| D3 nodal (pp) | -12.429 | -10.793 | -10.756 | -13.16 / -13.46 | +1.636 / +1.673 | 0.2 pp resolution | resolved+ / resolved+ | 0.037 (0.19 of 0.2 pp) | inside | -11.159 / -11.202 | resolved+ / resolved+ | +0.367 / +0.447 | -10.682 / -10.72 | resolved+ / resolved+ |
| D3 diag, CCBlade (pp) | -12.429 | -10.313 | -10.274 | -17.02 / -17.34 | +2.116 / +2.155 | 0.2 pp resolution | resolved+ / resolved+ | 0.039 (0.20 of 0.2 pp) | inside | -10.677 / -10.713 | resolved+ / resolved+ | +0.364 / +0.439 | -10.208 / -10.24 | resolved+ / resolved+ |
| F1 (m) | +13.608 | +14.202 | +14.197 | +4.37 / +4.33 | +0.594 / +0.5891 | 5 % | PASS / PASS | 0.0049 (0.72 % of band) | inside | +14.12 / +14.069 | PASS / PASS | +0.0821 / +0.128 | +14.26 / +14.21 | PASS / PASS |
| E1 (m) | -1.4343 | -1.4322 | -1.4338 | -0.15 / -0.04 | +0.002144 / +0.0005485 | 5 % | PASS / PASS | 0.0016 (2.2 % of band) | inside | -1.4255 / -1.4251 | PASS / PASS | -0.00667 / -0.00868 | -1.4347 / -1.4345 | PASS / PASS |
| W1 (deg) | -0.97102 | -0.38704 | -0.38601 | -60.14 / -60.25 | +0.584 / +0.585 | 5 % (diag) | diag RED- / diag RED- | 0.001 (2.1 % of band) | inside | -0.39463 / -0.39614 | diag RED- / diag RED- | +0.00759 / +0.0101 | -0.38433 / -0.3857 | diag RED- / diag RED- |
| W2 (deg) | -2.5525 | -1.9603 | -1.9405 | -23.20 / -23.98 | +0.5923 / +0.612 | 5 % (diag) | diag RED- / diag RED- | 0.02 (15 % of band) | OUTSIDE | -2.1863 / -2.0692 | diag RED- / diag RED- | +0.226 / +0.129 | -2.0064 / -1.8903 | diag RED- / diag RED- |
| W3 (deg) | -3.8499 | -4.2285 | -4.2142 | +9.83 / +9.46 | -0.3786 / -0.3643 | none (not classed) | NOT CLASSED (L274) / NOT CLASSED (L274) | 0.014 (7.4 % of band) | inside | -4.3225 / -4.3098 | RED+ / RED+ | +0.094 / +0.0956 | -4.2124 / -4.2006 | NOT CLASSED (L274) / NOT CLASSED (L274) |
| R1 (MW) | +15.884 | +15.831 | +15.831 | -0.34 / -0.34 | -0.05345 / -0.05345 | 5 % | PASS / PASS | 0 (0 % of band) | inside | +15.831 / +15.831 | PASS / PASS | +1.98e-07 / +1.98e-07 | +15.831 / +15.831 | PASS / PASS |
| R2 (MN m) | +20.064 | +19.996 | +19.996 | -0.34 / -0.34 | -0.06751 / -0.06751 | 5 % | PASS / PASS | 0 (0 % of band) | inside | +19.996 / +19.996 | PASS / PASS | +2.5e-07 / +2.5e-07 | +19.996 / +19.996 | PASS / PASS |
| R3 (MN) | +2.4837 | +2.489 | +2.489 | +0.21 / +0.21 | +0.005231 / +0.005231 | 5 % | PASS / PASS | 0 (0 % of band) | inside | +2.489 / +2.489 | PASS / PASS | -7.92e-08 / -7.92e-08 | +2.489 / +2.489 | PASS / PASS |

Columns: gap = ours - 0R; rel = 100 (ours / 0R - 1); d_mesh = abs(N30 - N20); S6 = 1 % of N30 (0.2 pp for deltas); L216 = the pre-fix closing table; change = now - L216.

## 3. Required wordings (verifier)

* **No classed verdict row changes class** between N20 and N30, nor against L216. W3 apart: RED+ in L216, here NOT CLASSED by rule L274 (no converged section twist at 0.95 R); at +9.8 / +9.5 % it would still be RED+.
* The D1 / D2 DIAGNOSTIC (CCBlade) rows flip `not resolved` -> `resolved+` (gap +0.078 / +0.064 -> +0.280 / +0.297 pp), and the D3 nodal gap grows +1.269 -> +1.636 pp (N20) and +1.227 -> +1.673 pp (N30). This is **NOT caused by `flat_cut`**: the ring runs show the same flip (+0.323 / +0.314 pp) and a D3 gap of +1.747 / +1.709 pp; cut minus ring moves D3 TOWARD 0R by 0.111 / 0.035 pp. The cause is the mesher and the code revision together, not separable by these four runs.
* W2 with the cut is **OUTSIDE S6**: d 0.01975 deg = 1.018 % of N30 (band 1 %); ring W2 d 0.11605 deg (6.14 %). Every other row is inside S6, and "inside S6" is a two-mesh difference, not convergence. Mesh uncertainty to quote for the flat cut at 0.8 R: the static 0.04 deg of L274.
* The gap is a coupled difference (each code carries its own loads); W1 / W2 are diagnostic colours, RED- on both meshes with both reads; nothing is stated from ring W2.
* CCBlade root search: `bem_root_failures.csv` holds 415 / 421 / 442 / 448 rows (cut_n20, cut_n30, ring_n20, ring_n30), 41 / 39 / 40 / 39 of them on converged iterations, the last of those at t = 0.49 s; one row lies in the read window (ring_n20, t = 58.95 s, not converged). Wording: **none on a converged iteration in the read window**. The `gates.json` status "recorded, none" must not be quoted, and never "no failures".
* L216's sub-status (PARTLY / NOT EXPLAINED) is not re-issued for any row.

## 4. Predictions (README section 6), scored per cell

A hit: D within 0.1 pp, P within 0.3 (of the relative difference in %), F1 / E1 inside the range, class equal.

| row | mesh | predicted | measured (cut) | measured - predicted | class predicted / measured | score |
|---|---|---|---|---|---|---|
| D1 nodal (pp) | N20 | -4.10 | -4.141 | -0.041 (tolerance 0.1) | resolved- / resolved- | hit |
| D1 nodal (pp) | N30 | -4.17 | -4.123 | +0.047 (tolerance 0.1) | resolved- / resolved- | hit |
| D2 nodal (pp) | N20 | -4.10 | -4.140 | -0.040 (tolerance 0.1) | resolved- / resolved- | hit |
| D2 nodal (pp) | N30 | -4.17 | -4.122 | +0.048 (tolerance 0.1) | resolved- / resolved- | hit |
| D3 nodal (pp) | N20 | -10.53 | -10.793 | -0.263 (tolerance 0.1) | resolved+ / resolved+ | MISS |
| D3 nodal (pp) | N30 | -10.79 | -10.756 | +0.034 (tolerance 0.1) | resolved+ / resolved+ | hit |
| P1 (rel %) | N20 | -0.01 | -0.046 | -0.036 (tolerance 0.3) | PASS / PASS | hit |
| P1 (rel %) | N30 | -0.08 | -0.028 | +0.052 (tolerance 0.3) | PASS / PASS | hit |
| P2 (rel %) | N20 | -0.01 | -0.046 | -0.036 (tolerance 0.3) | PASS / PASS | hit |
| P2 (rel %) | N30 | -0.08 | -0.028 | +0.052 (tolerance 0.3) | PASS / PASS | hit |
| P3 (rel %) | N20 | +2.90 | +2.632 | -0.268 (tolerance 0.3) | PASS / PASS | hit |
| P3 (rel %) | N30 | +2.70 | +2.676 | -0.024 (tolerance 0.3) | PASS / PASS | hit |
| F1 (rel %) | N20 | +3.8 .. +5.5 | +4.37 | inside the range | not predicted / PASS | value inside the range, class NOT predicted: not a full hit |
| F1 (rel %) | N30 | +3.8 .. +5.5 | +4.33 | inside the range | not predicted / PASS | value inside the range, class NOT predicted: not a full hit |
| E1 (m) | N20 | within 1 % of L216 (-1.4255) | -1.4322 | +0.47 % of L216 | PASS / PASS | hit |
| E1 (m) | N30 | within 1 % of L216 (-1.4251) | -1.4338 | +0.61 % of L216 | PASS / PASS | hit |

Sum: D1, D2, P1, P2, P3, E1 hits on both meshes (P3 at N20 by 0.268 against 0.3); **D3 MISS at N20 (-0.263 pp)**, hit at N30; F1 value inside the range on both meshes but its class was not predicted, so not a full hit. Reservation (`ADDENDUM_1.md` 1): the levels of P, torque, thrust, tip flap and edge were on disk in T126's `health_t22.json` before the pre-set; it is not established whether they were consulted; the predictions are not claimed blind for P and the D diagnostic rows.

## 5. Verifier's defects

1. README section 6 "no level of P, D, F or E was known": corrected by `ADDENDUM_1.md` 1.
2. The rigid job ran an earlier, not kept version of the tool (hash b3e8d58a...); twins match the pre-fix twins to about 2e-16 (`ADDENDUM_1.md` 2).
3. The W3 `class_changed` flag and band print: fixed, files regenerated, no number changed (`ADDENDUM_1.md` 3).

## 6. NOT decided (the user's)

* The acceptance of this table.
* The follower load direction.
* What is accepted as the linear-shell formulation limit, W3 / 0.95 R included (W1 -60 %, W2 -23 / -24 % against 0R stay RED- as diagnostics; D1 - D3 nodal stay resolved gaps).
