# L5 T59: coupled rerun with bem.deformed_load_direction on n20_sv_tight60_kgu_false-11786724 vs reference n20_sv_tight60_kgu_false-11786724 (T51; N20, tilt -6, kg false, 1e-6, structural velocity on, presweep on, 60 s)

The rigid twin is the stored T23 record (zero displacement: the follower direction is the reference direction there, bit-identical; the in-job proof re-measures it): `README.md` section 3. d = (new - reference) / |reference| in % (pp for the flexible-minus-rigid deltas). IDENTICAL <= 0.01 % (0.01 pp) (T34's 1e-4); otherwise CHANGED, inside / OUTSIDE the S6 scale (1 %, 0.2 pp). Pre-set reading in `README.md` section 2.

## 1. The 16 quantities of T34's table

| quantity | reference | new | new - reference | d | class | S5 verdict ref / new | error vs OpenFAST ref / new |
|---|---|---|---|---|---|---|---|
| power MW (last-revolution mean) | +15.250223 | +15.250223 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS | -0.396 / -0.396 % |
| torque MN m | +19.263082 | +19.263082 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS | -0.397 / -0.397 % |
| thrust MN | +2.226179 | +2.226179 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS | +1.916 / +1.916 % |
| flex-rigid power % of rigid | -3.6669122 | -3.6669122 | +0.000e+00 | +0.000e+00 pp | IDENTICAL | RED / RED | -0.941 / -0.941 pp |
| flex-rigid torque % | -3.6669125 | -3.6669125 | +0.000e+00 | +0.000e+00 pp | IDENTICAL | RED / RED | -0.950 / -0.950 pp |
| flex-rigid thrust % | -10.557931 | -10.557931 | +0.000e+00 | +0.000e+00 pp | IDENTICAL | RED / RED | +1.222 / +1.222 pp |
| tip flap m, axis read z 117 | +14.069986 | +14.069986 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -6.420 / -6.420 % |
| tip edge m, axis read z 117 | -1.4180143 | -1.4180143 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -9.480 / -9.480 % |
| tip flap m, tip node (csv) | +13.975246 | +13.975246 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -7.050 / -7.050 % |
| tip edge m, tip node (csv) | +1.4226186 | +1.4226186 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -9.186 / -9.186 % |
| twist 0.6 R deg, production read | -0.3922592 | -0.3922592 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -56.827 / -56.827 % |
| twist 0.6 R deg, rigid-slab read | -0.43525197 | -0.43525197 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -52.095 / -52.095 % |
| twist 0.8 R deg, production read | -2.1644546 | -2.1644546 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -10.133 / -10.133 % |
| twist 0.8 R deg, rigid-slab read | -2.3812099 | -2.3812099 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS | -1.133 / -1.133 % |
| twist 0.95 R deg, production read | -4.2889081 | -4.2889081 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | +16.814 / +16.814 % |
| twist 0.95 R deg, rigid-slab read | -5.0367603 | -5.0367603 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | +37.182 / +37.182 % |

IDENTICAL 16 / CHANGED inside scale 0 / CHANGED OUTSIDE scale 0 of 16 quantities.
CHANGED inside scale: none
CHANGED OUTSIDE scale: none

## 2. Pre-set expectation (ii), as a result

Pre-set (`README.md` section 2): the four tip rows change in the sense of the T52 4.8 static twin (flap -0.2711 m, edge magnitude -0.0057 m) within a factor 3; another size, a null or an opposite sign is a FINDING, reported, not explained away. The thrust / torque / power rows and the three deltas have NO prior: they are the measured classes of section 1.

| row | change (m) | expected (m) | factor-3 range (m) | reading |
|---|---|---|---|---|
| tip flap m, axis read z 117 | +0.00000 | -0.2711 | -0.8133 .. -0.0904 | FINDING: no change (IDENTICAL) |
| tip edge m, axis read z 117 | +0.00000 | +0.0057 | +0.0019 .. +0.0171 | FINDING: no change (IDENTICAL) |
| tip flap m, tip node (csv) | +0.00000 | -0.2711 | -0.8133 .. -0.0904 | FINDING: no change (IDENTICAL) |
| tip edge m, tip node (csv) | +0.00000 | -0.0057 | -0.0171 .. -0.0019 | FINDING: no change (IDENTICAL) |

## 3. 1P of the tip flap and tip edge, last three revolutions (psi = omega t, `bem_report.csv`, 794 samples per revolution)

back 0 = last whole revolution ending at the run's last window; information only, no criterion (`README.md` section 2).

| quantity | rev (back) | A ref | phi ref | A new | phi new | dA % | dphi deg | a_cos ref -> new | b_sin ref -> new |
|---|---|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0 | 0.12535 | -151.8 | 0.12535 | -151.8 | +0.0 | +0.0 | -0.1105 -> -0.1105 | -0.05915 -> -0.05915 |
| tip flap (Tip Disp Y) | 1 | 0.12536 | -151.8 | 0.12536 | -151.8 | +0.0 | +0.0 | -0.1105 -> -0.1105 | -0.05918 -> -0.05918 |
| tip flap (Tip Disp Y) | 2 | 0.12533 | -151.8 | 0.12533 | -151.8 | +0.0 | +0.0 | -0.1105 -> -0.1105 | -0.05916 -> -0.05916 |
| tip edge toward TE (-Tip Disp X) | 0 | 0.029592 | +57.2 | 0.029592 | +57.2 | +0.0 | +0.0 | +0.01603 -> +0.01603 | +0.02487 -> +0.02487 |
| tip edge toward TE (-Tip Disp X) | 1 | 0.029595 | +57.2 | 0.029595 | +57.2 | +0.0 | +0.0 | +0.01603 -> +0.01603 | +0.02488 -> +0.02488 |
| tip edge toward TE (-Tip Disp X) | 2 | 0.029592 | +57.2 | 0.029592 | +57.2 | +0.0 | +0.0 | +0.01603 -> +0.01603 | +0.02487 -> +0.02487 |
| thrust N (azimuth mean + geometry 1P) | 0 | 21673 | -88.6 | 21673 | -88.6 | +0.0 | +0.0 | +540.7 -> +540.7 | -2.167e+04 -> -2.167e+04 |
| thrust N (azimuth mean + geometry 1P) | 1 | 21674 | -88.6 | 21674 | -88.6 | +0.0 | +0.0 | +541.9 -> +541.9 | -2.167e+04 -> -2.167e+04 |
| thrust N (azimuth mean + geometry 1P) | 2 | 21673 | -88.6 | 21673 | -88.6 | +0.0 | +0.0 | +542.2 -> +542.2 | -2.167e+04 -> -2.167e+04 |
| torque N m (azimuth mean + geometry 1P) | 0 | 2.1731e+05 | -76.7 | 2.1731e+05 | -76.7 | +0.0 | +0.0 | +5.001e+04 -> +5.001e+04 | -2.115e+05 -> -2.115e+05 |
| torque N m (azimuth mean + geometry 1P) | 1 | 2.1733e+05 | -76.7 | 2.1733e+05 | -76.7 | +0.0 | +0.0 | +5.003e+04 -> +5.003e+04 | -2.115e+05 -> -2.115e+05 |
| torque N m (azimuth mean + geometry 1P) | 2 | 2.1731e+05 | -76.7 | 2.1731e+05 | -76.7 | +0.0 | +0.0 | +5.003e+04 -> +5.003e+04 | -2.115e+05 -> -2.115e+05 |

OpenFAST 1P beside it (INFORMATION ONLY: AeroDyn's skewed-wake and unsteady models move its 1P by about 27 % in amplitude and 50 deg in phase, T42 A7 / A8); `x = a0 + A cos(psi - phi)`, last revolution, from `logs/l5_twoway/t42/coupled1p.json`:

| quantity | OpenFAST SONATA A | phi | deck A | phi | ours new / SONATA A | phi_new - phi_SONATA | phi_ref - phi_SONATA |
|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0.2827 | -158.2 | 0.2684 | -161.4 | 0.44 | +6.4 | +6.4 |
| tip edge toward TE (-Tip Disp X) | 0.05979 | +36.7 | 0.05299 | +34.8 | 0.49 | +20.5 | +20.5 |

## 4. S5 verdict rows (unchanged tolerances)

Rows whose verdict moved: none.

| quantity | verdict ref | verdict new | error vs OpenFAST ref | new |
|---|---|---|---|---|
| power MW (last-revolution mean) | PASS | PASS | -0.396 | -0.396 |
| torque MN m | PASS | PASS | -0.397 | -0.397 |
| thrust MN | PASS | PASS | +1.916 | +1.916 |
| flex-rigid power % of rigid | RED | RED | -0.941 | -0.941 |
| flex-rigid torque % | RED | RED | -0.950 | -0.950 |
| flex-rigid thrust % | RED | RED | +1.222 | +1.222 |
| tip flap m, axis read z 117 | RED | RED | -6.420 | -6.420 |
| tip edge m, axis read z 117 | RED | RED | -9.480 | -9.480 |
| tip flap m, tip node (csv) | RED | RED | -7.050 | -7.050 |
| tip edge m, tip node (csv) | RED | RED | -9.186 | -9.186 |
| twist 0.6 R deg, production read | RED | RED | -56.827 | -56.827 |
| twist 0.6 R deg, rigid-slab read | RED | RED | -52.095 | -52.095 |
| twist 0.8 R deg, production read | RED | RED | -10.133 | -10.133 |
| twist 0.8 R deg, rigid-slab read | PASS | PASS | -1.133 | -1.133 |
| twist 0.95 R deg, production read | RED | RED | +16.814 | +16.814 |
| twist 0.95 R deg, rigid-slab read | RED | RED | +37.182 | +37.182 |

## 5. Health (logs/l5_twoway/t22/health.py, labels ref / head = reference / new)

| | reference | new |
|---|---|---|
| windows | 6000 | 6000 |
| t_end | 60 | 60 |
| nan_or_inf_cells | 0 | 0 |
| maxU_growth_last5s_over_prev5s | 0.999891 | 0.99992 |
| tip_flap_pk_pk_last_rev_m | 0.26282 | 0.25074 |
| power_drift_last_vs_prev_rev | 3.28796e-07 | -2.32891e-07 |
| thrust_drift_last_vs_prev_rev | 1.74596e-07 | -1.00702e-07 |
| torque_drift_last_vs_prev_rev | 3.47069e-07 | -2.22296e-07 |
