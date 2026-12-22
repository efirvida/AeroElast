# L5 T106 PRE-SET, ADDENDUM 1 (written 2026-12-22 after stage 1 (stored-product arithmetic, login node, `arith.json`, `arith_run.out`) and BEFORE any BeamDyn run of this unit other than the unit-test smoke of the untapered twin (A1, declared below); hashed in `addendum1_sha256.txt`; README.md stays as hashed)

## 1. What stage 1 showed (declared)

**Tests so far**: core 9 passed (RED first, `tests_red_core.out`), BD module 9 passed, arith 4 passed (RED first, `tests_red_arith.out`). **Deviation**: `tools/l5tw_t106_bd.py` was written in the same command as its tests, so its first pytest run is not a RED (one test of mine failed for a wrong expectation, fixed); the BeamDyn smoke (twin, A1) passes: zero-twist position within 0.01 m and the slope within 5 % of Bredt, i.e. the load-row convention of README section 2 is the one BeamDyn uses. **Derivation check by the constitutive test**: with the statics resultants of README section 2 the plain table gives kappa3 = F_h (p - c_sc) / GJ (M3) exactly and the corrected table gives the M4 law to 2e-3 for the force and for the pure moment, and `kappa3 = (M1 x' + M2 y') / GJ` for both bending directions and both locus coordinates (`test_l5tw_t106_core.py`): the signs of section 2 are those of the tangent projection.

**M2 re-read (verifier's findings 2 and 3), thickness-equalised weights on the stored `.frd` (`arith.json`: `M2_equalised_read`)**: the ratio R = p0 / c_sc0(own twin) and the pure-moment ratio dphiM / M4 in windows a / b / c:

| level | R (a / b / c) | dphiM / M4 | twin slope / Bredt |
|---|---|---|---|
| Z | 0.488 / 0.525 / 0.525 | 1.006 / 1.007 / 1.020 | 0.989 |
| A | 0.504 / 0.533 / 0.530 | 0.947 / 0.960 / 0.972 | 0.989 |
| B | 0.508 / 0.535 / 0.531 | 0.934 / 0.952 / 0.964 | 0.990 |

Finding (2) CONFIRMED in kind (the equalised moment ratio at B is 0.934 / 0.952 / 0.964, not 0.88 - 0.91; the verifier's mid-wall read gave 0.964 / 0.984 / 0.996: my weights are one vote per wall line, a different read, the same direction). Finding (3): with the equalised read the sequence R(a) is 0.488, 0.504, 0.508: the drift toward M3 exists (+0.020) but is damped (+0.004 in the last step) and R stays within 0.035 of 0.50 and 0.35 below the M3 value 0.861: the T105 verdict stands, its addendum-2 prediction ("none moves toward M3") remains a MISS.

**B predictions (README section 4), derived BEFORE the BeamDyn job**: the beam statement `GJ kappa3 = M1 x_sc' + M2 y_sc'` (local axes, `GJ` = 1 / C66 of the 0R table) integrated over the stored t64 production loads (strip forces and couples, statics of section 2, aerodynamic loads only: the centrifugal base-state moments add a +-15 % uncertainty), each locus variant. Increment of the BeamDyn linear twist `D_r = BDlin' - BDlin` [deg, + = less nose-down; S' = S - D_r]:

| variant (locus slope) | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.95 |
|---|---|---|---|---|---|---|
| B2a raw central differences | +0.045 | +0.018 | -0.052 | -0.272 | -0.327 | -0.217 |
| **B2b local linear +-0.15 eta (main)** | -0.075 | -0.064 | -0.185 | -0.344 | -0.390 | -0.319 |
| B2c smoothing spline | +0.047 | +0.053 | -0.071 | -0.256 | -0.337 | -0.232 |
| B2h = B2b + helical term | -0.065 | -0.051 | -0.168 | -0.323 | -0.364 | -0.291 |
| B3 T99 solid locus (0.25-0.60) | +0.092 | +0.121 | +0.080 | -0.037 | -0.083 | -0.012 |
| B-tau T105 wall-network torques | +0.222 | +0.370 | +0.551 | +0.728 | +0.906 | +1.068 |

**T105's M4 on the blade** (wall networks, flows included; `blade.json`, delta eta 0.01, const inboard): 0.218 / 0.365 / 0.544 / 0.718 deg at 0.4 / 0.5 / 0.6 / 0.7 R (B-tau reproduces it from the BeamDyn side: 0.222 / 0.370 / 0.551 / 0.728); **T102's lever law** (the shell blade's own measured carry): +0.23 .. +0.24 deg at 0.6 R (0.42 of M4).

## 2. The prediction the hypothesis makes and the one the arithmetic makes (written now)

* **Hypothesis (the verifier's reading transferred to the blade)**: the correction built from the 0R table's own locus carries the term: `D_r` positive and not smaller than the shell blade's own carry **`P_lo(r) = 0.42 x M4(r)`: 0.4R 0.092, 0.5R 0.153, 0.6R 0.228, 0.7R 0.301, 0.8R 0.381, 0.95R 0.449 deg** (0.8 / 0.95 R from B-tau's own values, no T105 number exists there), up to M4 itself (the expected failure mode: OVERSHOOT, S' < 0).
* **What the stage-1 arithmetic says instead (G, stated before the run)**: with the table's own locus, B2b gives **`D_0.6R = -0.185` deg, NEGATIVE** (S would grow to +0.503); B2a / B2c are small and of mixed sign (-0.052 / -0.071 at 0.6 R); the locus of T99's solid gives +0.080. Reason (a prediction to be tested, not a result): the locus slope c_sc' of the 0R table is `+0.0024` m/m at 0.25 - 0.4 eta, `-0.0019` at 0.4 - 0.5, `-0.0008` at 0.5 - 0.6 and `-0.0049` at 0.6 - 0.7 (noisy, of changing sign), whereas the wall-network torque tau_h of T105 is `-0.0026 .. -0.0040` (negative throughout 0.35 - 0.65): for the homothetic canonical box tau_h = -c_sc' exactly, for the blade it is not, because the blade's sections are not scaled copies (the axial part tau_ax and the flows part do not reduce to the shear-centre slope). **I therefore predict that the blade-level hypothesis is CONTRADICTED for the table's own locus (B2a, B2b, B2c, B2h, B3 fail the rule below) while BeamDyn itself reproduces the beam statement it is given (measured D within 25 % + 0.03 deg of the arithmetic above for every variant) and reproduces T105's M4 when it is given the wall-network torques (B-tau within 25 % + 0.03 of 0.222 / 0.370 / 0.551 / 0.728 at 0.4 .. 0.7 R)**, i.e. a beam CAN carry the term if its 6x6 is built for it; the locus-slope shortcut does not reproduce the blade's wall-network value.
* **Decision rule (README section 4, numbers fixed)**: per radius and variant, CONTRADICTED if `D_r < 0.5 P_lo(r)` (wrong sign included); EXPLAINS if `|S - D_r|` is inside T96's eps (0.0225 / 0.1288 / 0.2014 at 0.6 / 0.8 / 0.95 R); PARTLY (share `D_r / S`) if `|S'| < |S|` but outside eps and `D_r >= 0.5 P_lo`; OVERSHOOT if S' has crossed zero by more than eps. Implementation check (separate from the class): |D_meas - D_arith| <= 0.25 |D_arith| + 0.03 deg.
* **Control B1**: the 0R table as is must reproduce `t92/bd_R.json` (all four cases) and `t96/bd_r0_t5f.json` bitwise (limit 1e-9 deg).
* **Job A prediction**: as README section 3 (no new number); A runs first and B only on PASS: the blade stage is a test of the blade-level hypothesis whatever the table prediction above says.
