# L5 T46: coupled rerun with the BEM frame fixed (HEAD 04bd3a03) n20_sv_tight60_t107_follow_axis_kgu_false-11796547 vs reference n20_sv_tight60_t64_kgu_false-11790528 (N20, tilt -6, kg false, 1e-6, structural velocity on, 60 s)

Same rigid twin as the reference (the stored T23 record; it depends only on azimuth-mean loads, identical by T45: `README.md` section 3). d = (new - reference) / |reference| in % (pp for the flexible-minus-rigid deltas). IDENTICAL <= 0.01 % (0.01 pp) (T34's 1e-4); otherwise CHANGED, inside / OUTSIDE the S6 scale (1 %, 0.2 pp). Pre-set reading in `README.md` section 2.

## 1. The 16 quantities of T34's table

| quantity | reference | new | new - reference | d | class | S5 verdict ref / new | error vs OpenFAST ref / new |
|---|---|---|---|---|---|---|---|
| power MW (last-revolution mean) | +15.234838 | +15.28514 | +5.030e-02 | +3.302e-01 % | CHANGED (inside scale) | PASS / PASS | -0.497 / -0.168 % |
| torque MN m | +19.243649 | +19.307187 | +6.354e-02 | +3.302e-01 % | CHANGED (inside scale) | PASS / PASS | -0.497 / -0.169 % |
| thrust MN | +2.223213 | +2.2333321 | +1.012e-02 | +4.552e-01 % | CHANGED (inside scale) | PASS / PASS | +1.780 / +2.243 % |
| flex-rigid power % of rigid | -3.7640942 | -3.4463461 | +3.177e-01 | +3.177e-01 pp | CHANGED (OUTSIDE scale) | RED / RED | -1.038 / -0.720 pp |
| flex-rigid torque % | -3.7640945 | -3.4463458 | +3.177e-01 | +3.177e-01 pp | CHANGED (OUTSIDE scale) | RED / RED | -1.047 / -0.729 pp |
| flex-rigid thrust % | -10.6771 | -10.270538 | +4.066e-01 | +4.066e-01 pp | CHANGED (OUTSIDE scale) | RED / RED | +1.103 / +1.509 pp |
| tip flap m, axis read z 117 | +14.11951 | +13.949459 | -1.701e-01 | -1.204e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -6.091 / -7.222 % |
| tip edge m, axis read z 117 | -1.4254818 | -1.4345866 | -9.105e-03 | -6.387e-01 % | CHANGED (inside scale) | RED / RED | -9.003 / -8.422 % |
| tip flap m, tip node (csv) | +14.024408 | +13.855762 | -1.686e-01 | -1.203e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -6.723 / -7.845 % |
| tip edge m, tip node (csv) | +1.4300941 | +1.4390401 | +8.946e-03 | +6.255e-01 % | CHANGED (inside scale) | RED / RED | -8.709 / -8.138 % |
| twist 0.6 R deg, production read | -0.39463494 | -0.38396415 | +1.067e-02 | +2.704e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -56.565 / -57.740 % |
| twist 0.6 R deg, rigid-slab read | -0.43772428 | -0.4272677 | +1.046e-02 | +2.389e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -51.823 / -52.974 % |
| twist 0.8 R deg, production read | -2.1862562 | -2.1303589 | +5.590e-02 | +2.557e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -9.228 / -11.549 % |
| twist 0.8 R deg, rigid-slab read | -2.4058066 | -2.3457204 | +6.009e-02 | +2.498e+00 % | CHANGED (OUTSIDE scale) | PASS / PASS | -0.112 / -2.607 % |
| twist 0.95 R deg, production read | -4.3224851 | -4.1876641 | +1.348e-01 | +3.119e+00 % | CHANGED (OUTSIDE scale) | RED / RED | +17.728 / +14.056 % |
| twist 0.95 R deg, rigid-slab read | -5.1029929 | -4.9377477 | +1.652e-01 | +3.238e+00 % | CHANGED (OUTSIDE scale) | RED / RED | +38.986 / +34.486 % |

IDENTICAL 0 / CHANGED inside scale 5 / CHANGED OUTSIDE scale 11 of 16 quantities.
CHANGED inside scale: power MW (last-revolution mean); torque MN m; thrust MN; tip edge m, axis read z 117; tip edge m, tip node (csv)
CHANGED OUTSIDE scale: flex-rigid power % of rigid; flex-rigid torque %; flex-rigid thrust %; tip flap m, axis read z 117; tip flap m, tip node (csv); twist 0.6 R deg, production read; twist 0.6 R deg, rigid-slab read; twist 0.8 R deg, production read; twist 0.8 R deg, rigid-slab read; twist 0.95 R deg, production read; twist 0.95 R deg, rigid-slab read

## 2. Pre-set expectation (ii), as a result

- integral means and flexible-minus-rigid deltas (rows 1-6) IDENTICAL or inside scale: **refuted**
- tip flap / edge and twist means (rows 7-16): **larger than second order (OUTSIDE scale)**

## 3. 1P of the tip flap and tip edge, last three revolutions (psi = omega t, `bem_report.csv`, 794 samples per revolution)

back 0 = last whole revolution ending at the run's last window. Reading aid fixed before the run (not a criterion): the tilt term was the only 1P source and the error was a pure sin(psi) part of the load, so to first order the cos coefficient of the 1P response is unchanged and the sin coefficient moves toward its mirror image (its sign reverses); the geometry feedback and the Coriolis coupling make that approximate.

| quantity | rev (back) | A ref | phi ref | A new | phi new | dA % | dphi deg | a_cos ref -> new | b_sin ref -> new |
|---|---|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0 | 0.12928 | -149.8 | 0.12092 | -154.4 | -6.5 | -4.6 | -0.1118 -> -0.109 | -0.06496 -> -0.05224 |
| tip flap (Tip Disp Y) | 1 | 0.12928 | -149.9 | 0.1209 | -154.4 | -6.5 | -4.5 | -0.1118 -> -0.109 | -0.06493 -> -0.05224 |
| tip flap (Tip Disp Y) | 2 | 0.12927 | -149.9 | 0.12098 | -154.3 | -6.4 | -4.5 | -0.1118 -> -0.109 | -0.06493 -> -0.05243 |
| tip edge toward TE (-Tip Disp X) | 0 | 0.030168 | +57.9 | 0.030317 | +56.5 | +0.5 | -1.4 | +0.01603 -> +0.01673 | +0.02556 -> +0.02528 |
| tip edge toward TE (-Tip Disp X) | 1 | 0.030167 | +57.9 | 0.030316 | +56.5 | +0.5 | -1.4 | +0.01603 -> +0.01673 | +0.02555 -> +0.02528 |
| tip edge toward TE (-Tip Disp X) | 2 | 0.030167 | +57.9 | 0.030336 | +56.5 | +0.6 | -1.4 | +0.01603 -> +0.01673 | +0.02555 -> +0.02531 |
| thrust N (azimuth mean + geometry 1P) | 0 | 21857 | -87.3 | 21578 | -89.8 | -1.3 | -2.5 | +1038 -> +65.25 | -2.183e+04 -> -2.158e+04 |
| thrust N (azimuth mean + geometry 1P) | 1 | 21856 | -87.3 | 21577 | -89.8 | -1.3 | -2.5 | +1037 -> +65.7 | -2.183e+04 -> -2.158e+04 |
| thrust N (azimuth mean + geometry 1P) | 2 | 21856 | -87.3 | 21588 | -89.8 | -1.2 | -2.5 | +1037 -> +69.2 | -2.183e+04 -> -2.159e+04 |
| torque N m (azimuth mean + geometry 1P) | 0 | 2.2143e+05 | -74.6 | 2.144e+05 | -78.7 | -3.2 | -4.0 | +5.864e+04 -> +4.211e+04 | -2.135e+05 -> -2.102e+05 |
| torque N m (azimuth mean + geometry 1P) | 1 | 2.2141e+05 | -74.6 | 2.1439e+05 | -78.7 | -3.2 | -4.0 | +5.862e+04 -> +4.212e+04 | -2.135e+05 -> -2.102e+05 |
| torque N m (azimuth mean + geometry 1P) | 2 | 2.2142e+05 | -74.7 | 2.146e+05 | -78.7 | -3.1 | -4.0 | +5.861e+04 -> +4.218e+04 | -2.135e+05 -> -2.104e+05 |

OpenFAST 1P beside it (INFORMATION ONLY: AeroDyn's skewed-wake and unsteady models move its 1P by about 27 % in amplitude and 50 deg in phase, T42 A7 / A8); `x = a0 + A cos(psi - phi)`, last revolution, from `logs/l5_twoway/t42/coupled1p.json`:

| quantity | OpenFAST SONATA A | phi | deck A | phi | ours new / SONATA A | phi_new - phi_SONATA | phi_ref - phi_SONATA |
|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0.2827 | -158.2 | 0.2684 | -161.4 | 0.43 | +3.8 | +8.4 |
| tip edge toward TE (-Tip Disp X) | 0.05979 | +36.7 | 0.05299 | +34.8 | 0.51 | +19.8 | +21.2 |

## 4. S5 verdict rows (unchanged tolerances)

Rows whose verdict moved: none.

| quantity | verdict ref | verdict new | error vs OpenFAST ref | new |
|---|---|---|---|---|
| power MW (last-revolution mean) | PASS | PASS | -0.497 | -0.168 |
| torque MN m | PASS | PASS | -0.497 | -0.169 |
| thrust MN | PASS | PASS | +1.780 | +2.243 |
| flex-rigid power % of rigid | RED | RED | -1.038 | -0.720 |
| flex-rigid torque % | RED | RED | -1.047 | -0.729 |
| flex-rigid thrust % | RED | RED | +1.103 | +1.509 |
| tip flap m, axis read z 117 | RED | RED | -6.091 | -7.222 |
| tip edge m, axis read z 117 | RED | RED | -9.003 | -8.422 |
| tip flap m, tip node (csv) | RED | RED | -6.723 | -7.845 |
| tip edge m, tip node (csv) | RED | RED | -8.709 | -8.138 |
| twist 0.6 R deg, production read | RED | RED | -56.565 | -57.740 |
| twist 0.6 R deg, rigid-slab read | RED | RED | -51.823 | -52.974 |
| twist 0.8 R deg, production read | RED | RED | -9.228 | -11.549 |
| twist 0.8 R deg, rigid-slab read | PASS | PASS | -0.112 | -2.607 |
| twist 0.95 R deg, production read | RED | RED | +17.728 | +14.056 |
| twist 0.95 R deg, rigid-slab read | RED | RED | +38.986 | +34.486 |

## 5. Health (logs/l5_twoway/t22/health.py, labels ref / head = reference / new)

| | reference | new |
|---|---|---|
| windows | 6000 | 6000 |
| t_end | 60 | 60 |
| nan_or_inf_cells | 0 | 0 |
| maxU_growth_last5s_over_prev5s | 0.99987 | 0.999966 |
| tip_flap_pk_pk_last_rev_m | 0.2586 | 0.24185 |
| power_drift_last_vs_prev_rev | 2.72807e-08 | -4.18575e-07 |
| thrust_drift_last_vs_prev_rev | 6.23148e-09 | -2.1091e-07 |
| torque_drift_last_vs_prev_rev | 2.81424e-08 | -4.16832e-07 |
