# L5 T51: coupled rerun with bem.deformed_presweep on (HEAD 4e8b57f4) n20_sv_tight60_kgu_false-11785736 vs reference n20_sv_tight60_kgu_false-11785736 (T46; N20, tilt -6, kg false, 1e-6, structural velocity on, 60 s)

Same rigid twin as the reference (the stored T23 record): zero displacement and zero reference sweep, so the presweep path changes nothing there (bit-identical; the in-job proof re-measures it): `README.md` section 3. d = (new - reference) / |reference| in % (pp for the flexible-minus-rigid deltas). IDENTICAL <= 0.01 % (0.01 pp) (T34's 1e-4); otherwise CHANGED, inside / OUTSIDE the S6 scale (1 %, 0.2 pp). Pre-set reading in `README.md` section 2.

## 1. The 16 quantities of T34's table

| quantity | reference | new | new - reference | d | class | S5 verdict ref / new | error vs OpenFAST ref / new |
|---|---|---|---|---|---|---|---|
| power MW (last-revolution mean) | +15.398538 | +15.398538 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS | +0.572 / +0.572 % |
| torque MN m | +19.450424 | +19.450424 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS | +0.572 / +0.572 % |
| thrust MN | +2.2361792 | +2.2361792 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS | +2.374 / +2.374 % |
| flex-rigid power % of rigid | -2.7300301 | -2.7300301 | +0.000e+00 | +0.000e+00 pp | IDENTICAL | PASS / PASS | -0.004 / -0.004 pp |
| flex-rigid torque % | -2.7300298 | -2.7300298 | +0.000e+00 | +0.000e+00 pp | IDENTICAL | PASS / PASS | -0.013 / -0.013 pp |
| flex-rigid thrust % | -10.156151 | -10.156151 | +0.000e+00 | +0.000e+00 pp | IDENTICAL | RED / RED | +1.624 / +1.624 pp |
| tip flap m, axis read z 117 | +14.190371 | +14.190371 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -5.619 / -5.619 % |
| tip edge m, axis read z 117 | -1.4348554 | -1.4348554 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -8.405 / -8.405 % |
| tip flap m, tip node (csv) | +14.094789 | +14.094789 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -6.255 / -6.255 % |
| tip edge m, tip node (csv) | +1.4394514 | +1.4394514 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -8.111 / -8.111 % |
| twist 0.6 R deg, production read | -0.37868137 | -0.37868137 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -58.321 / -58.321 % |
| twist 0.6 R deg, rigid-slab read | -0.42195153 | -0.42195153 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -53.559 / -53.559 % |
| twist 0.8 R deg, production read | -2.1440993 | -2.1440993 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | -10.978 / -10.978 % |
| twist 0.8 R deg, rigid-slab read | -2.3597996 | -2.3597996 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS | -2.022 / -2.022 % |
| twist 0.95 R deg, production read | -4.2697949 | -4.2697949 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | +16.293 / +16.293 % |
| twist 0.95 R deg, rigid-slab read | -5.0144064 | -5.0144064 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED | +36.573 / +36.573 % |

IDENTICAL 16 / CHANGED inside scale 0 / CHANGED OUTSIDE scale 0 of 16 quantities.
CHANGED inside scale: none
CHANGED OUTSIDE scale: none

## 2. Pre-set expectation (ii), as a result

Pre-set (`README.md` section 2): the change of each flexible-minus-rigid delta is negative and of the order of the static whole-channel figure (L124, L139 / L141), within a factor 3; a positive, null or differently-ordered change is a FINDING, reported, not explained away. The static figures are a different field and a different calculation.

| delta | change (pp) | static range (pp) | reading |
|---|---|---|---|
| flex-rigid power % of rigid | +0.0000 | -1.43 .. -1.16 | FINDING: no change (IDENTICAL) |
| flex-rigid torque % | +0.0000 | -1.43 .. -1.16 | FINDING: no change (IDENTICAL) |
| flex-rigid thrust % | +0.0000 | -0.44 .. -0.40 | FINDING: no change (IDENTICAL) |
The T46 expectation (frame fix) does not apply to this reading; the classes are in section 1.

## 3. 1P of the tip flap and tip edge, last three revolutions (psi = omega t, `bem_report.csv`, 794 samples per revolution)

back 0 = last whole revolution ending at the run's last window; information only, no criterion (`README.md` section 2).

| quantity | rev (back) | A ref | phi ref | A new | phi new | dA % | dphi deg | a_cos ref -> new | b_sin ref -> new |
|---|---|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0 | 0.13138 | -150.7 | 0.13138 | -150.7 | +0.0 | +0.0 | -0.1146 -> -0.1146 | -0.06433 -> -0.06433 |
| tip flap (Tip Disp Y) | 1 | 0.13139 | -150.7 | 0.13139 | -150.7 | +0.0 | +0.0 | -0.1146 -> -0.1146 | -0.06433 -> -0.06433 |
| tip flap (Tip Disp Y) | 2 | 0.13136 | -150.7 | 0.13136 | -150.7 | +0.0 | +0.0 | -0.1145 -> -0.1145 | -0.06431 -> -0.06431 |
| tip edge toward TE (-Tip Disp X) | 0 | 0.030905 | +57.3 | 0.030905 | +57.3 | +0.0 | +0.0 | +0.01672 -> +0.01672 | +0.02599 -> +0.02599 |
| tip edge toward TE (-Tip Disp X) | 1 | 0.030907 | +57.3 | 0.030907 | +57.3 | +0.0 | +0.0 | +0.01672 -> +0.01672 | +0.02599 -> +0.02599 |
| tip edge toward TE (-Tip Disp X) | 2 | 0.030903 | +57.3 | 0.030903 | +57.3 | +0.0 | +0.0 | +0.01672 -> +0.01672 | +0.02599 -> +0.02599 |
| thrust N (azimuth mean + geometry 1P) | 0 | 22291 | -88.8 | 22291 | -88.8 | +0.0 | +0.0 | +484.1 -> +484.1 | -2.229e+04 -> -2.229e+04 |
| thrust N (azimuth mean + geometry 1P) | 1 | 22291 | -88.8 | 22291 | -88.8 | +0.0 | +0.0 | +483.9 -> +483.9 | -2.229e+04 -> -2.229e+04 |
| thrust N (azimuth mean + geometry 1P) | 2 | 22289 | -88.8 | 22289 | -88.8 | +0.0 | +0.0 | +485.7 -> +485.7 | -2.228e+04 -> -2.228e+04 |
| torque N m (azimuth mean + geometry 1P) | 0 | 2.3088e+05 | -77.3 | 2.3088e+05 | -77.3 | +0.0 | +0.0 | +5.072e+04 -> +5.072e+04 | -2.252e+05 -> -2.252e+05 |
| torque N m (azimuth mean + geometry 1P) | 1 | 2.3089e+05 | -77.3 | 2.3089e+05 | -77.3 | +0.0 | +0.0 | +5.072e+04 -> +5.072e+04 | -2.252e+05 -> -2.252e+05 |
| torque N m (azimuth mean + geometry 1P) | 2 | 2.3085e+05 | -77.3 | 2.3085e+05 | -77.3 | +0.0 | +0.0 | +5.075e+04 -> +5.075e+04 | -2.252e+05 -> -2.252e+05 |

OpenFAST 1P beside it (INFORMATION ONLY: AeroDyn's skewed-wake and unsteady models move its 1P by about 27 % in amplitude and 50 deg in phase, T42 A7 / A8); `x = a0 + A cos(psi - phi)`, last revolution, from `logs/l5_twoway/t42/coupled1p.json`:

| quantity | OpenFAST SONATA A | phi | deck A | phi | ours new / SONATA A | phi_new - phi_SONATA | phi_ref - phi_SONATA |
|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0.2827 | -158.2 | 0.2684 | -161.4 | 0.46 | +7.5 | +7.5 |
| tip edge toward TE (-Tip Disp X) | 0.05979 | +36.7 | 0.05299 | +34.8 | 0.52 | +20.6 | +20.6 |

## 4. S5 verdict rows (unchanged tolerances)

Rows whose verdict moved: none.

| quantity | verdict ref | verdict new | error vs OpenFAST ref | new |
|---|---|---|---|---|
| power MW (last-revolution mean) | PASS | PASS | +0.572 | +0.572 |
| torque MN m | PASS | PASS | +0.572 | +0.572 |
| thrust MN | PASS | PASS | +2.374 | +2.374 |
| flex-rigid power % of rigid | PASS | PASS | -0.004 | -0.004 |
| flex-rigid torque % | PASS | PASS | -0.013 | -0.013 |
| flex-rigid thrust % | RED | RED | +1.624 | +1.624 |
| tip flap m, axis read z 117 | RED | RED | -5.619 | -5.619 |
| tip edge m, axis read z 117 | RED | RED | -8.405 | -8.405 |
| tip flap m, tip node (csv) | RED | RED | -6.255 | -6.255 |
| tip edge m, tip node (csv) | RED | RED | -8.111 | -8.111 |
| twist 0.6 R deg, production read | RED | RED | -58.321 | -58.321 |
| twist 0.6 R deg, rigid-slab read | RED | RED | -53.559 | -53.559 |
| twist 0.8 R deg, production read | RED | RED | -10.978 | -10.978 |
| twist 0.8 R deg, rigid-slab read | PASS | PASS | -2.022 | -2.022 |
| twist 0.95 R deg, production read | RED | RED | +16.293 | +16.293 |
| twist 0.95 R deg, rigid-slab read | RED | RED | +36.573 | +36.573 |

## 5. Health (logs/l5_twoway/t22/health.py, labels ref / head = reference / new)

| | reference | new |
|---|---|---|
| windows | 6000 | 6000 |
| t_end | 60 | 60 |
| nan_or_inf_cells | 0 | 0 |
| maxU_growth_last5s_over_prev5s | 0.999891 | 0.999891 |
| tip_flap_pk_pk_last_rev_m | 0.26282 | 0.26282 |
| power_drift_last_vs_prev_rev | 3.28796e-07 | 3.28796e-07 |
| thrust_drift_last_vs_prev_rev | 1.74596e-07 | 1.74596e-07 |
| torque_drift_last_vs_prev_rev | 3.47069e-07 | 3.47069e-07 |
