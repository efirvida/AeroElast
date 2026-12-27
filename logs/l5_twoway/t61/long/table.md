# L5 T46: coupled rerun with the BEM frame fixed (HEAD 04bd3a03) n20_sv_tight60_box_kgu_false-11789299 vs reference n20_sv_tight60_kgu_false-11786724 (N20, tilt -6, kg false, 1e-6, structural velocity on, 60 s)

Same rigid twin as the reference (the stored T23 record; it depends only on azimuth-mean loads, identical by T45: `README.md` section 3). d = (new - reference) / |reference| in % (pp for the flexible-minus-rigid deltas). IDENTICAL <= 0.01 % (0.01 pp) (T34's 1e-4); otherwise CHANGED, inside / OUTSIDE the S6 scale (1 %, 0.2 pp). Pre-set reading in `README.md` section 2.

## 1. The 16 quantities of T34's table

| quantity | reference | new | new - reference | d | class | S5 verdict ref / new | error vs OpenFAST ref / new |
|---|---|---|---|---|---|---|---|
| power MW (last-revolution mean) | +15.250223 | +15.434339 | +1.841e-01 | +1.207e+00 % | CHANGED (OUTSIDE scale) | PASS / PASS | -0.396 / +0.806 % |
| torque MN m | +19.263082 | +19.495646 | +2.326e-01 | +1.207e+00 % | CHANGED (OUTSIDE scale) | PASS / PASS | -0.397 / +0.806 % |
| thrust MN | +2.226179 | +2.2773111 | +5.113e-02 | +2.297e+00 % | CHANGED (OUTSIDE scale) | PASS / PASS | +1.916 / +4.257 % |
| flex-rigid power % of rigid | -3.6669122 | -2.5038792 | +1.163e+00 | +1.163e+00 pp | CHANGED (OUTSIDE scale) | RED / RED | -0.941 / +0.222 pp |
| flex-rigid torque % | -3.6669125 | -2.5038786 | +1.163e+00 | +1.163e+00 pp | CHANGED (OUTSIDE scale) | RED / RED | -0.950 / +0.213 pp |
| flex-rigid thrust % | -10.557931 | -8.5035801 | +2.054e+00 | +2.054e+00 pp | CHANGED (OUTSIDE scale) | RED / RED | +1.222 / +3.276 pp |
| tip flap m, axis read z 117 | +14.069986 | +14.746556 | +6.766e-01 | +4.809e+00 % | CHANGED (OUTSIDE scale) | RED / PASS | -6.420 / -1.920 % |
| tip edge m, axis read z 117 | -1.4180143 | -1.4605932 | -4.258e-02 | -3.003e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -9.480 / -6.762 % |
| tip flap m, tip node (csv) | +13.975246 | +14.647106 | +6.719e-01 | +4.807e+00 % | CHANGED (OUTSIDE scale) | RED / PASS | -7.050 / -2.581 % |
| tip edge m, tip node (csv) | +1.4226186 | +1.4650742 | +4.246e-02 | +2.984e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -9.186 / -6.476 % |
| twist 0.6 R deg, production read | -0.3922592 | -0.44203312 | -4.977e-02 | -1.269e+01 % | CHANGED (OUTSIDE scale) | RED / RED | -56.827 / -51.348 % |
| twist 0.6 R deg, rigid-slab read | -0.43525197 | -0.38739023 | +4.786e-02 | +1.100e+01 % | CHANGED (OUTSIDE scale) | RED / RED | -52.095 / -57.363 % |
| twist 0.8 R deg, production read | -2.1644546 | -1.7935675 | +3.709e-01 | +1.714e+01 % | CHANGED (OUTSIDE scale) | RED / RED | -10.133 / -25.532 % |
| twist 0.8 R deg, rigid-slab read | -2.3812099 | -2.3041249 | +7.708e-02 | +3.237e+00 % | CHANGED (OUTSIDE scale) | PASS / PASS | -1.133 / -4.334 % |
| twist 0.95 R deg, production read | -4.2889081 | -3.2194059 | +1.070e+00 | +2.494e+01 % | CHANGED (OUTSIDE scale) | RED / RED | +16.814 / -12.316 % |
| twist 0.95 R deg, rigid-slab read | -5.0367603 | -5.0142509 | +2.251e-02 | +4.469e-01 % | CHANGED (inside scale) | RED / RED | +37.182 / +36.569 % |

IDENTICAL 0 / CHANGED inside scale 1 / CHANGED OUTSIDE scale 15 of 16 quantities.
CHANGED inside scale: twist 0.95 R deg, rigid-slab read
CHANGED OUTSIDE scale: power MW (last-revolution mean); torque MN m; thrust MN; flex-rigid power % of rigid; flex-rigid torque %; flex-rigid thrust %; tip flap m, axis read z 117; tip edge m, axis read z 117; tip flap m, tip node (csv); tip edge m, tip node (csv); twist 0.6 R deg, production read; twist 0.6 R deg, rigid-slab read; twist 0.8 R deg, production read; twist 0.8 R deg, rigid-slab read; twist 0.95 R deg, production read

## 2. Pre-set expectation (ii), as a result

- integral means and flexible-minus-rigid deltas (rows 1-6) IDENTICAL or inside scale: **refuted**
- tip flap / edge and twist means (rows 7-16): **larger than second order (OUTSIDE scale)**

## 3. 1P of the tip flap and tip edge, last three revolutions (psi = omega t, `bem_report.csv`, 794 samples per revolution)

back 0 = last whole revolution ending at the run's last window. Reading aid fixed before the run (not a criterion): the tilt term was the only 1P source and the error was a pure sin(psi) part of the load, so to first order the cos coefficient of the 1P response is unchanged and the sin coefficient moves toward its mirror image (its sign reverses); the geometry feedback and the Coriolis coupling make that approximate.

| quantity | rev (back) | A ref | phi ref | A new | phi new | dA % | dphi deg | a_cos ref -> new | b_sin ref -> new |
|---|---|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0 | 0.12535 | -151.8 | 0.14859 | -160.8 | +18.5 | -8.9 | -0.1105 -> -0.1403 | -0.05915 -> -0.04888 |
| tip flap (Tip Disp Y) | 1 | 0.12536 | -151.8 | 0.14859 | -160.8 | +18.5 | -9.0 | -0.1105 -> -0.1403 | -0.05918 -> -0.04889 |
| tip flap (Tip Disp Y) | 2 | 0.12533 | -151.8 | 0.14859 | -160.8 | +18.6 | -9.0 | -0.1105 -> -0.1403 | -0.05916 -> -0.04884 |
| tip edge toward TE (-Tip Disp X) | 0 | 0.029592 | +57.2 | 0.033646 | +51.8 | +13.7 | -5.4 | +0.01603 -> +0.02079 | +0.02487 -> +0.02645 |
| tip edge toward TE (-Tip Disp X) | 1 | 0.029595 | +57.2 | 0.033646 | +51.8 | +13.7 | -5.4 | +0.01603 -> +0.02079 | +0.02488 -> +0.02645 |
| tip edge toward TE (-Tip Disp X) | 2 | 0.029592 | +57.2 | 0.033645 | +51.8 | +13.7 | -5.4 | +0.01603 -> +0.02079 | +0.02487 -> +0.02645 |
| thrust N (azimuth mean + geometry 1P) | 0 | 21673 | -88.6 | 22370 | -90.7 | +3.2 | -2.2 | +540.7 -> -284.6 | -2.167e+04 -> -2.237e+04 |
| thrust N (azimuth mean + geometry 1P) | 1 | 21674 | -88.6 | 22370 | -90.7 | +3.2 | -2.2 | +541.9 -> -284.3 | -2.167e+04 -> -2.237e+04 |
| thrust N (azimuth mean + geometry 1P) | 2 | 21673 | -88.6 | 22369 | -90.7 | +3.2 | -2.2 | +542.2 -> -285.9 | -2.167e+04 -> -2.237e+04 |
| torque N m (azimuth mean + geometry 1P) | 0 | 2.1731e+05 | -76.7 | 2.4504e+05 | -79.8 | +12.8 | -3.1 | +5.001e+04 -> +4.359e+04 | -2.115e+05 -> -2.411e+05 |
| torque N m (azimuth mean + geometry 1P) | 1 | 2.1733e+05 | -76.7 | 2.4504e+05 | -79.8 | +12.8 | -3.1 | +5.003e+04 -> +4.36e+04 | -2.115e+05 -> -2.411e+05 |
| torque N m (azimuth mean + geometry 1P) | 2 | 2.1731e+05 | -76.7 | 2.4501e+05 | -79.8 | +12.7 | -3.1 | +5.003e+04 -> +4.356e+04 | -2.115e+05 -> -2.411e+05 |

OpenFAST 1P beside it (INFORMATION ONLY: AeroDyn's skewed-wake and unsteady models move its 1P by about 27 % in amplitude and 50 deg in phase, T42 A7 / A8); `x = a0 + A cos(psi - phi)`, last revolution, from `logs/l5_twoway/t42/coupled1p.json`:

| quantity | OpenFAST SONATA A | phi | deck A | phi | ours new / SONATA A | phi_new - phi_SONATA | phi_ref - phi_SONATA |
|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0.2827 | -158.2 | 0.2684 | -161.4 | 0.53 | -2.6 | +6.4 |
| tip edge toward TE (-Tip Disp X) | 0.05979 | +36.7 | 0.05299 | +34.8 | 0.56 | +15.1 | +20.5 |

## 4. S5 verdict rows (unchanged tolerances)

Rows whose verdict moved: tip flap m, axis read z 117; tip flap m, tip node (csv).

| quantity | verdict ref | verdict new | error vs OpenFAST ref | new |
|---|---|---|---|---|
| power MW (last-revolution mean) | PASS | PASS | -0.396 | +0.806 |
| torque MN m | PASS | PASS | -0.397 | +0.806 |
| thrust MN | PASS | PASS | +1.916 | +4.257 |
| flex-rigid power % of rigid | RED | RED | -0.941 | +0.222 |
| flex-rigid torque % | RED | RED | -0.950 | +0.213 |
| flex-rigid thrust % | RED | RED | +1.222 | +3.276 |
| tip flap m, axis read z 117 | RED | PASS | -6.420 | -1.920 |
| tip edge m, axis read z 117 | RED | RED | -9.480 | -6.762 |
| tip flap m, tip node (csv) | RED | PASS | -7.050 | -2.581 |
| tip edge m, tip node (csv) | RED | RED | -9.186 | -6.476 |
| twist 0.6 R deg, production read | RED | RED | -56.827 | -51.348 |
| twist 0.6 R deg, rigid-slab read | RED | RED | -52.095 | -57.363 |
| twist 0.8 R deg, production read | RED | RED | -10.133 | -25.532 |
| twist 0.8 R deg, rigid-slab read | PASS | PASS | -1.133 | -4.334 |
| twist 0.95 R deg, production read | RED | RED | +16.814 | -12.316 |
| twist 0.95 R deg, rigid-slab read | RED | RED | +37.182 | +36.569 |

## 5. Health (logs/l5_twoway/t22/health.py, labels ref / head = reference / new)

| | reference | new |
|---|---|---|
| windows | 6000 | 6000 |
| t_end | 60 | 60 |
| nan_or_inf_cells | 0 | 0 |
| maxU_growth_last5s_over_prev5s | 0.99992 | 0.999998 |
| tip_flap_pk_pk_last_rev_m | 0.25074 | 0.29718 |
| power_drift_last_vs_prev_rev | -2.32891e-07 | -4.56145e-07 |
| thrust_drift_last_vs_prev_rev | -1.00702e-07 | -2.59929e-07 |
| torque_drift_last_vs_prev_rev | -2.22296e-07 | -4.40581e-07 |
