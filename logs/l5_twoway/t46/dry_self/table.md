# L5 T46: coupled rerun with the BEM frame fixed (HEAD 04bd3a03) n20_sv_tight60_kgu_false-11780239 vs reference n20_sv_tight60_kgu_false-11780239 (N20, tilt -6, kg false, 1e-6, structural velocity on, 60 s)

Same rigid twin as the reference (the stored T23 record; it depends only on azimuth-mean loads, identical by T45: `README.md` section 3). d = (new - reference) / |reference| in % (pp for the flexible-minus-rigid deltas). IDENTICAL <= 0.01 % (0.01 pp) (T34's 1e-4); otherwise CHANGED, inside / OUTSIDE the S6 scale (1 %, 0.2 pp). Pre-set reading in `README.md` section 2.

## 1. The 16 quantities of T34's table

| quantity | reference | new | new - reference | d | class | S5 verdict ref / new | error vs OpenFAST ref / new |
|---|---|---|---|---|---|---|---|
| power MW (last-revolution mean) | +15.397796 | +15.397796 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS | +0.567 / +0.567 % |
| torque MN m | +19.449487 | +19.449487 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS | +0.567 / +0.567 % |
| thrust MN | +2.2361463 | +2.2361463 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS | +2.372 / +2.372 % |
| flex-rigid power % of rigid | -2.7347154 | -2.7347154 | +0.000e+00 | +0.000e+00 pp | IDENTICAL | PASS / PASS | -0.009 / -0.009 pp |
| flex-rigid torque % | -2.7347156 | -2.7347156 | +0.000e+00 | +0.000e+00 pp | IDENTICAL | PASS / PASS | -0.018 / -0.018 pp |
| flex-rigid thrust % | -10.157472 | -10.157472 | +0.000e+00 | +0.000e+00 pp | IDENTICAL | RED / RED | +1.622 / +1.622 pp |
| tip flap m, axis read z 117 | +14.190964 | +14.190964 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -5.615 / -5.615 % |
| tip edge m, axis read z 117 | -1.4345064 | -1.4345064 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -8.427 / -8.427 % |
| tip flap m, tip node (csv) | +14.095371 | +14.095371 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -6.251 / -6.251 % |
| tip edge m, tip node (csv) | +1.4393554 | +1.4393554 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -8.117 / -8.117 % |
| twist 0.6 R deg, production read | -0.37884117 | -0.37884117 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -58.304 / -58.304 % |
| twist 0.6 R deg, rigid-slab read | -0.42278742 | -0.42278742 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -53.467 / -53.467 % |
| twist 0.8 R deg, production read | -2.1444258 | -2.1444258 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -10.964 / -10.964 % |
| twist 0.8 R deg, rigid-slab read | -2.361726 | -2.361726 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS | -1.942 / -1.942 % |
| twist 0.95 R deg, production read | -4.2702315 | -4.2702315 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | +16.305 / +16.305 % |
| twist 0.95 R deg, rigid-slab read | -5.0172491 | -5.0172491 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | +36.651 / +36.651 % |

IDENTICAL 16 / CHANGED inside scale 0 / CHANGED OUTSIDE scale 0 of 16 quantities.
CHANGED inside scale: none
CHANGED OUTSIDE scale: none

## 2. Pre-set expectation (ii), as a result

- integral means and flexible-minus-rigid deltas (rows 1-6) IDENTICAL or inside scale: **confirmed**
- tip flap / edge and twist means (rows 7-16): **not changed above the T34 floor (change part refuted)**

## 3. 1P of the tip flap and tip edge, last three revolutions (psi = omega t, `bem_report.csv`, 794 samples per revolution)

back 0 = last whole revolution ending at the run's last window. Reading aid fixed before the run (not a criterion): the tilt term was the only 1P source and the error was a pure sin(psi) part of the load, so to first order the cos coefficient of the 1P response is unchanged and the sin coefficient moves toward its mirror image (its sign reverses); the geometry feedback and the Coriolis coupling make that approximate.

| quantity | rev (back) | A ref | phi ref | A new | phi new | dA % | dphi deg | a_cos ref -> new | b_sin ref -> new |
|---|---|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0 | 0.11324 | -135.5 | 0.11324 | -135.5 | +0.0 | +0.0 | -0.08081 -> -0.08081 | -0.07933 -> -0.07933 |
| tip flap (Tip Disp Y) | 1 | 0.11325 | -135.5 | 0.11325 | -135.5 | +0.0 | +0.0 | -0.08083 -> -0.08083 | -0.07933 -> -0.07933 |
| tip flap (Tip Disp Y) | 2 | 0.11323 | -135.5 | 0.11323 | -135.5 | +0.0 | +0.0 | -0.0808 -> -0.0808 | -0.07932 -> -0.07932 |
| tip edge toward TE (-Tip Disp X) | 0 | 0.011095 | -14.7 | 0.011095 | -14.7 | +0.0 | +0.0 | +0.01073 -> +0.01073 | -0.002819 -> -0.002819 |
| tip edge toward TE (-Tip Disp X) | 1 | 0.011097 | -14.7 | 0.011097 | -14.7 | +0.0 | +0.0 | +0.01073 -> +0.01073 | -0.002818 -> -0.002818 |
| tip edge toward TE (-Tip Disp X) | 2 | 0.011095 | -14.7 | 0.011095 | -14.7 | +0.0 | +0.0 | +0.01073 -> +0.01073 | -0.002819 -> -0.002819 |
| thrust N (azimuth mean + geometry 1P) | 0 | 9833.6 | +58.2 | 9833.6 | +58.2 | +0.0 | +0.0 | +5175 -> +5175 | +8362 -> +8362 |
| thrust N (azimuth mean + geometry 1P) | 1 | 9833.3 | +58.2 | 9833.3 | +58.2 | +0.0 | +0.0 | +5175 -> +5175 | +8361 -> +8361 |
| thrust N (azimuth mean + geometry 1P) | 2 | 9834.5 | +58.2 | 9834.5 | +58.2 | +0.0 | +0.0 | +5176 -> +5176 | +8362 -> +8362 |
| torque N m (azimuth mean + geometry 1P) | 0 | 1.4823e+05 | -16.6 | 1.4823e+05 | -16.6 | +0.0 | +0.0 | +1.42e+05 -> +1.42e+05 | -4.238e+04 -> -4.238e+04 |
| torque N m (azimuth mean + geometry 1P) | 1 | 1.4823e+05 | -16.6 | 1.4823e+05 | -16.6 | +0.0 | +0.0 | +1.42e+05 -> +1.42e+05 | -4.239e+04 -> -4.239e+04 |
| torque N m (azimuth mean + geometry 1P) | 2 | 1.4824e+05 | -16.6 | 1.4824e+05 | -16.6 | +0.0 | +0.0 | +1.421e+05 -> +1.421e+05 | -4.237e+04 -> -4.237e+04 |

OpenFAST 1P beside it (INFORMATION ONLY: AeroDyn's skewed-wake and unsteady models move its 1P by about 27 % in amplitude and 50 deg in phase, T42 A7 / A8); `x = a0 + A cos(psi - phi)`, last revolution, from `logs/l5_twoway/t42/coupled1p.json`:

| quantity | OpenFAST SONATA A | phi | deck A | phi | ours new / SONATA A | phi_new - phi_SONATA | phi_ref - phi_SONATA |
|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0.2827 | -158.2 | 0.2684 | -161.4 | 0.40 | +22.7 | +22.7 |
| tip edge toward TE (-Tip Disp X) | 0.05979 | +36.7 | 0.05299 | +34.8 | 0.19 | -51.4 | -51.4 |

## 4. S5 verdict rows (unchanged tolerances)

Rows whose verdict moved: none.

| quantity | verdict ref | verdict new | error vs OpenFAST ref | new |
|---|---|---|---|---|
| power MW (last-revolution mean) | PASS | PASS | +0.567 | +0.567 |
| torque MN m | PASS | PASS | +0.567 | +0.567 |
| thrust MN | PASS | PASS | +2.372 | +2.372 |
| flex-rigid power % of rigid | PASS | PASS | -0.009 | -0.009 |
| flex-rigid torque % | PASS | PASS | -0.018 | -0.018 |
| flex-rigid thrust % | RED | RED | +1.622 | +1.622 |
| tip flap m, axis read z 117 | RED | RED | -5.615 | -5.615 |
| tip edge m, axis read z 117 | RED | RED | -8.427 | -8.427 |
| tip flap m, tip node (csv) | RED | RED | -6.251 | -6.251 |
| tip edge m, tip node (csv) | RED | RED | -8.117 | -8.117 |
| twist 0.6 R deg, production read | RED | RED | -58.304 | -58.304 |
| twist 0.6 R deg, rigid-slab read | RED | RED | -53.467 | -53.467 |
| twist 0.8 R deg, production read | RED | RED | -10.964 | -10.964 |
| twist 0.8 R deg, rigid-slab read | PASS | PASS | -1.942 | -1.942 |
| twist 0.95 R deg, production read | RED | RED | +16.305 | +16.305 |
| twist 0.95 R deg, rigid-slab read | RED | RED | +36.651 | +36.651 |

## 5. Health (logs/l5_twoway/t22/health.py, labels ref / head = reference / new)

| | reference | new |
|---|---|---|
| windows | 6000 | 6000 |
| t_end | 60 | 60 |
| nan_or_inf_cells | 0 | 0 |
| maxU_growth_last5s_over_prev5s | 0.999348 | 0.999348 |
| tip_flap_pk_pk_last_rev_m | 0.22652 | 0.22652 |
| power_drift_last_vs_prev_rev | -4.41687e-08 | -4.41687e-08 |
| thrust_drift_last_vs_prev_rev | -3.60462e-08 | -3.60462e-08 |
| torque_drift_last_vs_prev_rev | -5.4394e-08 | -5.4394e-08 |
