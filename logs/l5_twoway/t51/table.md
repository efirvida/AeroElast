# L5 T51: coupled rerun with bem.deformed_presweep on (HEAD 4e8b57f4) n20_sv_tight60_kgu_false-11786724 vs reference n20_sv_tight60_kgu_false-11785736 (T46; N20, tilt -6, kg false, 1e-6, structural velocity on, 60 s)

Same rigid twin as the reference (the stored T23 record): zero displacement and zero reference sweep, so the presweep path changes nothing there (bit-identical; the in-job proof re-measures it): `README.md` section 3. d = (new - reference) / |reference| in % (pp for the flexible-minus-rigid deltas). IDENTICAL <= 0.01 % (0.01 pp) (T34's 1e-4); otherwise CHANGED, inside / OUTSIDE the S6 scale (1 %, 0.2 pp). Pre-set reading in `README.md` section 2.

## 1. The 16 quantities of T34's table

| quantity | reference | new | new - reference | d | class | S5 verdict ref / new | error vs OpenFAST ref / new |
|---|---|---|---|---|---|---|---|
| power MW (last-revolution mean) | +15.398538 | +15.250223 | -1.483e-01 | -9.632e-01 % | CHANGED (inside scale) | PASS / PASS | +0.572 / -0.396 % |
| torque MN m | +19.450424 | +19.263082 | -1.873e-01 | -9.632e-01 % | CHANGED (inside scale) | PASS / PASS | +0.572 / -0.397 % |
| thrust MN | +2.2361792 | +2.226179 | -1.000e-02 | -4.472e-01 % | CHANGED (inside scale) | PASS / PASS | +2.374 / +1.916 % |
| flex-rigid power % of rigid | -2.7300301 | -3.6669122 | -9.369e-01 | -9.369e-01 pp | CHANGED (OUTSIDE scale) | PASS / RED | -0.004 / -0.941 pp |
| flex-rigid torque % | -2.7300298 | -3.6669125 | -9.369e-01 | -9.369e-01 pp | CHANGED (OUTSIDE scale) | PASS / RED | -0.013 / -0.950 pp |
| flex-rigid thrust % | -10.156151 | -10.557931 | -4.018e-01 | -4.018e-01 pp | CHANGED (OUTSIDE scale) | RED / RED | +1.624 / +1.222 pp |
| tip flap m, axis read z 117 | +14.190371 | +14.069986 | -1.204e-01 | -8.484e-01 % | CHANGED (inside scale) | RED / RED | -5.619 / -6.420 % |
| tip edge m, axis read z 117 | -1.4348554 | -1.4180143 | +1.684e-02 | +1.174e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -8.405 / -9.480 % |
| tip flap m, tip node (csv) | +14.094789 | +13.975246 | -1.195e-01 | -8.481e-01 % | CHANGED (inside scale) | RED / RED | -6.255 / -7.050 % |
| tip edge m, tip node (csv) | +1.4394514 | +1.4226186 | -1.683e-02 | -1.169e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -8.111 / -9.186 % |
| twist 0.6 R deg, production read | -0.37868137 | -0.3922592 | -1.358e-02 | -3.586e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -58.321 / -56.827 % |
| twist 0.6 R deg, rigid-slab read | -0.42195153 | -0.43525197 | -1.330e-02 | -3.152e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -53.559 / -52.095 % |
| twist 0.8 R deg, production read | -2.1440993 | -2.1644546 | -2.036e-02 | -9.494e-01 % | CHANGED (inside scale) | RED / RED | -10.978 / -10.133 % |
| twist 0.8 R deg, rigid-slab read | -2.3597996 | -2.3812099 | -2.141e-02 | -9.073e-01 % | CHANGED (inside scale) | PASS / PASS | -2.022 / -1.133 % |
| twist 0.95 R deg, production read | -4.2697949 | -4.2889081 | -1.911e-02 | -4.476e-01 % | CHANGED (inside scale) | RED / RED | +16.293 / +16.814 % |
| twist 0.95 R deg, rigid-slab read | -5.0144064 | -5.0367603 | -2.235e-02 | -4.458e-01 % | CHANGED (inside scale) | RED / RED | +36.573 / +37.182 % |

IDENTICAL 0 / CHANGED inside scale 9 / CHANGED OUTSIDE scale 7 of 16 quantities.
CHANGED inside scale: power MW (last-revolution mean); torque MN m; thrust MN; tip flap m, axis read z 117; tip flap m, tip node (csv); twist 0.8 R deg, production read; twist 0.8 R deg, rigid-slab read; twist 0.95 R deg, production read; twist 0.95 R deg, rigid-slab read
CHANGED OUTSIDE scale: flex-rigid power % of rigid; flex-rigid torque %; flex-rigid thrust %; tip edge m, axis read z 117; tip edge m, tip node (csv); twist 0.6 R deg, production read; twist 0.6 R deg, rigid-slab read

## 2. Pre-set expectation (ii), as a result

Pre-set (`README.md` section 2): the change of each flexible-minus-rigid delta is negative and of the order of the static whole-channel figure (L124, L139 / L141), within a factor 3; a positive, null or differently-ordered change is a FINDING, reported, not explained away. The static figures are a different field and a different calculation.

| delta | change (pp) | static range (pp) | reading |
|---|---|---|---|
| flex-rigid power % of rigid | -0.9369 | -1.43 .. -1.16 | negative, of the static order |
| flex-rigid torque % | -0.9369 | -1.43 .. -1.16 | negative, of the static order |
| flex-rigid thrust % | -0.4018 | -0.44 .. -0.40 | negative, of the static order |
The T46 expectation (frame fix) does not apply to this reading; the classes are in section 1.

## 3. 1P of the tip flap and tip edge, last three revolutions (psi = omega t, `bem_report.csv`, 794 samples per revolution)

back 0 = last whole revolution ending at the run's last window; information only, no criterion (`README.md` section 2).

| quantity | rev (back) | A ref | phi ref | A new | phi new | dA % | dphi deg | a_cos ref -> new | b_sin ref -> new |
|---|---|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0 | 0.13138 | -150.7 | 0.12535 | -151.8 | -4.6 | -1.2 | -0.1146 -> -0.1105 | -0.06433 -> -0.05915 |
| tip flap (Tip Disp Y) | 1 | 0.13139 | -150.7 | 0.12536 | -151.8 | -4.6 | -1.1 | -0.1146 -> -0.1105 | -0.06433 -> -0.05918 |
| tip flap (Tip Disp Y) | 2 | 0.13136 | -150.7 | 0.12533 | -151.8 | -4.6 | -1.1 | -0.1145 -> -0.1105 | -0.06431 -> -0.05916 |
| tip edge toward TE (-Tip Disp X) | 0 | 0.030905 | +57.3 | 0.029592 | +57.2 | -4.2 | -0.1 | +0.01672 -> +0.01603 | +0.02599 -> +0.02487 |
| tip edge toward TE (-Tip Disp X) | 1 | 0.030907 | +57.3 | 0.029595 | +57.2 | -4.2 | -0.1 | +0.01672 -> +0.01603 | +0.02599 -> +0.02488 |
| tip edge toward TE (-Tip Disp X) | 2 | 0.030903 | +57.3 | 0.029592 | +57.2 | -4.2 | -0.1 | +0.01672 -> +0.01603 | +0.02599 -> +0.02487 |
| thrust N (azimuth mean + geometry 1P) | 0 | 22291 | -88.8 | 21673 | -88.6 | -2.8 | +0.2 | +484.1 -> +540.7 | -2.229e+04 -> -2.167e+04 |
| thrust N (azimuth mean + geometry 1P) | 1 | 22291 | -88.8 | 21674 | -88.6 | -2.8 | +0.2 | +483.9 -> +541.9 | -2.229e+04 -> -2.167e+04 |
| thrust N (azimuth mean + geometry 1P) | 2 | 22289 | -88.8 | 21673 | -88.6 | -2.8 | +0.2 | +485.7 -> +542.2 | -2.228e+04 -> -2.167e+04 |
| torque N m (azimuth mean + geometry 1P) | 0 | 2.3088e+05 | -77.3 | 2.1731e+05 | -76.7 | -5.9 | +0.6 | +5.072e+04 -> +5.001e+04 | -2.252e+05 -> -2.115e+05 |
| torque N m (azimuth mean + geometry 1P) | 1 | 2.3089e+05 | -77.3 | 2.1733e+05 | -76.7 | -5.9 | +0.6 | +5.072e+04 -> +5.003e+04 | -2.252e+05 -> -2.115e+05 |
| torque N m (azimuth mean + geometry 1P) | 2 | 2.3085e+05 | -77.3 | 2.1731e+05 | -76.7 | -5.9 | +0.6 | +5.075e+04 -> +5.003e+04 | -2.252e+05 -> -2.115e+05 |

OpenFAST 1P beside it (INFORMATION ONLY: AeroDyn's skewed-wake and unsteady models move its 1P by about 27 % in amplitude and 50 deg in phase, T42 A7 / A8); `x = a0 + A cos(psi - phi)`, last revolution, from `logs/l5_twoway/t42/coupled1p.json`:

| quantity | OpenFAST SONATA A | phi | deck A | phi | ours new / SONATA A | phi_new - phi_SONATA | phi_ref - phi_SONATA |
|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0.2827 | -158.2 | 0.2684 | -161.4 | 0.44 | +6.4 | +7.5 |
| tip edge toward TE (-Tip Disp X) | 0.05979 | +36.7 | 0.05299 | +34.8 | 0.49 | +20.5 | +20.6 |

## 4. S5 verdict rows (unchanged tolerances)

Rows whose verdict moved: flex-rigid power % of rigid; flex-rigid torque %.

| quantity | verdict ref | verdict new | error vs OpenFAST ref | new |
|---|---|---|---|---|
| power MW (last-revolution mean) | PASS | PASS | +0.572 | -0.396 |
| torque MN m | PASS | PASS | +0.572 | -0.397 |
| thrust MN | PASS | PASS | +2.374 | +1.916 |
| flex-rigid power % of rigid | PASS | RED | -0.004 | -0.941 |
| flex-rigid torque % | PASS | RED | -0.013 | -0.950 |
| flex-rigid thrust % | RED | RED | +1.624 | +1.222 |
| tip flap m, axis read z 117 | RED | RED | -5.619 | -6.420 |
| tip edge m, axis read z 117 | RED | RED | -8.405 | -9.480 |
| tip flap m, tip node (csv) | RED | RED | -6.255 | -7.050 |
| tip edge m, tip node (csv) | RED | RED | -8.111 | -9.186 |
| twist 0.6 R deg, production read | RED | RED | -58.321 | -56.827 |
| twist 0.6 R deg, rigid-slab read | RED | RED | -53.559 | -52.095 |
| twist 0.8 R deg, production read | RED | RED | -10.978 | -10.133 |
| twist 0.8 R deg, rigid-slab read | PASS | PASS | -2.022 | -1.133 |
| twist 0.95 R deg, production read | RED | RED | +16.293 | +16.814 |
| twist 0.95 R deg, rigid-slab read | RED | RED | +36.573 | +37.182 |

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
