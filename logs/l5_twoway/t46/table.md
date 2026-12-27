# L5 T46: coupled rerun with the BEM frame fixed (HEAD 04bd3a03) n20_sv_tight60_kgu_false-11785736 vs reference n20_sv_tight60_kgu_false-11780239 (N20, tilt -6, kg false, 1e-6, structural velocity on, 60 s)

Same rigid twin as the reference (the stored T23 record; it depends only on azimuth-mean loads, identical by T45: `README.md` section 3). d = (new - reference) / |reference| in % (pp for the flexible-minus-rigid deltas). IDENTICAL <= 0.01 % (0.01 pp) (T34's 1e-4); otherwise CHANGED, inside / OUTSIDE the S6 scale (1 %, 0.2 pp). Pre-set reading in `README.md` section 2.

## 1. The 16 quantities of T34's table

| quantity | reference | new | new - reference | d | class | S5 verdict ref / new | error vs OpenFAST ref / new |
|---|---|---|---|---|---|---|---|
| power MW (last-revolution mean) | +15.397796 | +15.398538 | +7.417e-04 | +4.817e-03 % | IDENTICAL | PASS / PASS | +0.567 / +0.572 % |
| torque MN m | +19.449487 | +19.450424 | +9.370e-04 | +4.817e-03 % | IDENTICAL | PASS / PASS | +0.567 / +0.572 % |
| thrust MN | +2.2361463 | +2.2361792 | +3.289e-05 | +1.471e-03 % | IDENTICAL | PASS / PASS | +2.372 / +2.374 % |
| flex-rigid power % of rigid | -2.7347154 | -2.7300301 | +4.685e-03 | +4.685e-03 pp | IDENTICAL | PASS / PASS | -0.009 / -0.004 pp |
| flex-rigid torque % | -2.7347156 | -2.7300298 | +4.686e-03 | +4.686e-03 pp | IDENTICAL | PASS / PASS | -0.018 / -0.013 pp |
| flex-rigid thrust % | -10.157472 | -10.156151 | +1.322e-03 | +1.322e-03 pp | IDENTICAL | RED / RED | +1.622 / +1.624 pp |
| tip flap m, axis read z 117 | +14.190964 | +14.190371 | -5.931e-04 | -4.179e-03 % | IDENTICAL | RED / RED | -5.615 / -5.619 % |
| tip edge m, axis read z 117 | -1.4345064 | -1.4348554 | -3.489e-04 | -2.432e-02 % | CHANGED (inside scale) | RED / RED | -8.427 / -8.405 % |
| tip flap m, tip node (csv) | +14.095371 | +14.094789 | -5.818e-04 | -4.127e-03 % | IDENTICAL | RED / RED | -6.251 / -6.255 % |
| tip edge m, tip node (csv) | +1.4393554 | +1.4394514 | +9.599e-05 | +6.669e-03 % | IDENTICAL | RED / RED | -8.117 / -8.111 % |
| twist 0.6 R deg, production read | -0.37884117 | -0.37868137 | +1.598e-04 | +4.218e-02 % | CHANGED (inside scale) | RED / RED | -58.304 / -58.321 % |
| twist 0.6 R deg, rigid-slab read | -0.42278742 | -0.42195153 | +8.359e-04 | +1.977e-01 % | CHANGED (inside scale) | RED / RED | -53.467 / -53.559 % |
| twist 0.8 R deg, production read | -2.1444258 | -2.1440993 | +3.265e-04 | +1.522e-02 % | CHANGED (inside scale) | RED / RED | -10.964 / -10.978 % |
| twist 0.8 R deg, rigid-slab read | -2.361726 | -2.3597996 | +1.926e-03 | +8.156e-02 % | CHANGED (inside scale) | PASS / PASS | -1.942 / -2.022 % |
| twist 0.95 R deg, production read | -4.2702315 | -4.2697949 | +4.366e-04 | +1.022e-02 % | CHANGED (inside scale) | RED / RED | +16.305 / +16.293 % |
| twist 0.95 R deg, rigid-slab read | -5.0172491 | -5.0144064 | +2.843e-03 | +5.666e-02 % | CHANGED (inside scale) | RED / RED | +36.651 / +36.573 % |

IDENTICAL 9 / CHANGED inside scale 7 / CHANGED OUTSIDE scale 0 of 16 quantities.
CHANGED inside scale: tip edge m, axis read z 117; twist 0.6 R deg, production read; twist 0.6 R deg, rigid-slab read; twist 0.8 R deg, production read; twist 0.8 R deg, rigid-slab read; twist 0.95 R deg, production read; twist 0.95 R deg, rigid-slab read
CHANGED OUTSIDE scale: none

## 2. Pre-set expectation (ii), as a result

- integral means and flexible-minus-rigid deltas (rows 1-6) IDENTICAL or inside scale: **confirmed**
- tip flap / edge and twist means (rows 7-16): **changed, inside scale (second order)**

## 3. 1P of the tip flap and tip edge, last three revolutions (psi = omega t, `bem_report.csv`, 794 samples per revolution)

back 0 = last whole revolution ending at the run's last window. Reading aid fixed before the run (not a criterion): the tilt term was the only 1P source and the error was a pure sin(psi) part of the load, so to first order the cos coefficient of the 1P response is unchanged and the sin coefficient moves toward its mirror image (its sign reverses); the geometry feedback and the Coriolis coupling make that approximate.

| quantity | rev (back) | A ref | phi ref | A new | phi new | dA % | dphi deg | a_cos ref -> new | b_sin ref -> new |
|---|---|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0 | 0.11324 | -135.5 | 0.13138 | -150.7 | +16.0 | -15.2 | -0.08081 -> -0.1146 | -0.07933 -> -0.06433 |
| tip flap (Tip Disp Y) | 1 | 0.11325 | -135.5 | 0.13139 | -150.7 | +16.0 | -15.1 | -0.08083 -> -0.1146 | -0.07933 -> -0.06433 |
| tip flap (Tip Disp Y) | 2 | 0.11323 | -135.5 | 0.13136 | -150.7 | +16.0 | -15.2 | -0.0808 -> -0.1145 | -0.07932 -> -0.06431 |
| tip edge toward TE (-Tip Disp X) | 0 | 0.011095 | -14.7 | 0.030905 | +57.3 | +178.5 | +72.0 | +0.01073 -> +0.01672 | -0.002819 -> +0.02599 |
| tip edge toward TE (-Tip Disp X) | 1 | 0.011097 | -14.7 | 0.030907 | +57.3 | +178.5 | +72.0 | +0.01073 -> +0.01672 | -0.002818 -> +0.02599 |
| tip edge toward TE (-Tip Disp X) | 2 | 0.011095 | -14.7 | 0.030903 | +57.3 | +178.5 | +72.0 | +0.01073 -> +0.01672 | -0.002819 -> +0.02599 |
| thrust N (azimuth mean + geometry 1P) | 0 | 9833.6 | +58.2 | 22291 | -88.8 | +126.7 | -147.0 | +5175 -> +484.1 | +8362 -> -2.229e+04 |
| thrust N (azimuth mean + geometry 1P) | 1 | 9833.3 | +58.2 | 22291 | -88.8 | +126.7 | -147.0 | +5175 -> +483.9 | +8361 -> -2.229e+04 |
| thrust N (azimuth mean + geometry 1P) | 2 | 9834.5 | +58.2 | 22289 | -88.8 | +126.6 | -147.0 | +5176 -> +485.7 | +8362 -> -2.228e+04 |
| torque N m (azimuth mean + geometry 1P) | 0 | 1.4823e+05 | -16.6 | 2.3088e+05 | -77.3 | +55.8 | -60.7 | +1.42e+05 -> +5.072e+04 | -4.238e+04 -> -2.252e+05 |
| torque N m (azimuth mean + geometry 1P) | 1 | 1.4823e+05 | -16.6 | 2.3089e+05 | -77.3 | +55.8 | -60.7 | +1.42e+05 -> +5.072e+04 | -4.239e+04 -> -2.252e+05 |
| torque N m (azimuth mean + geometry 1P) | 2 | 1.4824e+05 | -16.6 | 2.3085e+05 | -77.3 | +55.7 | -60.7 | +1.421e+05 -> +5.075e+04 | -4.237e+04 -> -2.252e+05 |

OpenFAST 1P beside it (INFORMATION ONLY: AeroDyn's skewed-wake and unsteady models move its 1P by about 27 % in amplitude and 50 deg in phase, T42 A7 / A8); `x = a0 + A cos(psi - phi)`, last revolution, from `logs/l5_twoway/t42/coupled1p.json`:

| quantity | OpenFAST SONATA A | phi | deck A | phi | ours new / SONATA A | phi_new - phi_SONATA | phi_ref - phi_SONATA |
|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0.2827 | -158.2 | 0.2684 | -161.4 | 0.46 | +7.5 | +22.7 |
| tip edge toward TE (-Tip Disp X) | 0.05979 | +36.7 | 0.05299 | +34.8 | 0.52 | +20.6 | -51.4 |

## 4. S5 verdict rows (unchanged tolerances)

Rows whose verdict moved: none.

| quantity | verdict ref | verdict new | error vs OpenFAST ref | new |
|---|---|---|---|---|
| power MW (last-revolution mean) | PASS | PASS | +0.567 | +0.572 |
| torque MN m | PASS | PASS | +0.567 | +0.572 |
| thrust MN | PASS | PASS | +2.372 | +2.374 |
| flex-rigid power % of rigid | PASS | PASS | -0.009 | -0.004 |
| flex-rigid torque % | PASS | PASS | -0.018 | -0.013 |
| flex-rigid thrust % | RED | RED | +1.622 | +1.624 |
| tip flap m, axis read z 117 | RED | RED | -5.615 | -5.619 |
| tip edge m, axis read z 117 | RED | RED | -8.427 | -8.405 |
| tip flap m, tip node (csv) | RED | RED | -6.251 | -6.255 |
| tip edge m, tip node (csv) | RED | RED | -8.117 | -8.111 |
| twist 0.6 R deg, production read | RED | RED | -58.304 | -58.321 |
| twist 0.6 R deg, rigid-slab read | RED | RED | -53.467 | -53.559 |
| twist 0.8 R deg, production read | RED | RED | -10.964 | -10.978 |
| twist 0.8 R deg, rigid-slab read | PASS | PASS | -1.942 | -2.022 |
| twist 0.95 R deg, production read | RED | RED | +16.305 | +16.293 |
| twist 0.95 R deg, rigid-slab read | RED | RED | +36.651 | +36.573 |

## 5. Health (logs/l5_twoway/t22/health.py, labels ref / head = reference / new)

| | reference | new |
|---|---|---|
| windows | 6000 | 6000 |
| t_end | 60 | 60 |
| nan_or_inf_cells | 0 | 0 |
| maxU_growth_last5s_over_prev5s | 0.999348 | 0.999891 |
| tip_flap_pk_pk_last_rev_m | 0.22652 | 0.26282 |
| power_drift_last_vs_prev_rev | -4.41687e-08 | 3.28796e-07 |
| thrust_drift_last_vs_prev_rev | -3.60462e-08 | 1.74596e-07 |
| torque_drift_last_vs_prev_rev | -5.4394e-08 | 3.47069e-07 |
