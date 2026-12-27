# L5 T59: coupled rerun with bem.deformed_load_direction on n20_sv_tight60_follow_kgu_false-11789095 vs reference n20_sv_tight60_kgu_false-11786724 (T51; N20, tilt -6, kg false, 1e-6, structural velocity on, presweep on, 60 s)

The rigid twin is the stored T23 record (zero displacement: the follower direction is the reference direction there, bit-identical; the in-job proof re-measures it): `README.md` section 3. d = (new - reference) / |reference| in % (pp for the flexible-minus-rigid deltas). IDENTICAL <= 0.01 % (0.01 pp) (T34's 1e-4); otherwise CHANGED, inside / OUTSIDE the S6 scale (1 %, 0.2 pp). Pre-set reading in `README.md` section 2.

## 1. The 16 quantities of T34's table

| quantity | reference | new | new - reference | d | class | S5 verdict ref / new | error vs OpenFAST ref / new |
|---|---|---|---|---|---|---|---|
| power MW (last-revolution mean) | +15.250223 | +15.263356 | +1.313e-02 | +8.612e-02 % | CHANGED (inside scale) | PASS / PASS | -0.396 / -0.311 % |
| torque MN m | +19.263082 | +19.27967 | +1.659e-02 | +8.612e-02 % | CHANGED (inside scale) | PASS / PASS | -0.397 / -0.311 % |
| thrust MN | +2.226179 | +2.2253186 | -8.605e-04 | -3.865e-02 % | CHANGED (inside scale) | PASS / PASS | +1.916 / +1.876 % |
| flex-rigid power % of rigid | -3.6669122 | -3.5839531 | +8.296e-02 | +8.296e-02 pp | CHANGED (inside scale) | RED / RED | -0.941 / -0.858 pp |
| flex-rigid torque % | -3.6669125 | -3.5839545 | +8.296e-02 | +8.296e-02 pp | CHANGED (inside scale) | RED / RED | -0.950 / -0.867 pp |
| flex-rigid thrust % | -10.557931 | -10.592502 | -3.457e-02 | -3.457e-02 pp | CHANGED (inside scale) | RED / RED | +1.222 / +1.187 pp |
| tip flap m, axis read z 117 | +14.069986 | +13.787225 | -2.828e-01 | -2.010e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -6.420 / -8.301 % |
| tip edge m, axis read z 117 | -1.4180143 | -1.4294643 | -1.145e-02 | -8.075e-01 % | CHANGED (inside scale) | RED / RED | -9.480 / -8.749 % |
| tip flap m, tip node (csv) | +13.975246 | +13.694631 | -2.806e-01 | -2.008e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -7.050 / -8.916 % |
| tip edge m, tip node (csv) | +1.4226186 | +1.4340637 | +1.145e-02 | +8.045e-01 % | CHANGED (inside scale) | RED / RED | -9.186 / -8.455 % |
| twist 0.6 R deg, production read | -0.3922592 | -0.40714434 | -1.489e-02 | -3.795e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -56.827 / -55.188 % |
| twist 0.6 R deg, rigid-slab read | -0.43525197 | -0.44951145 | -1.426e-02 | -3.276e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -52.095 / -50.525 % |
| twist 0.8 R deg, production read | -2.1644546 | -2.1897851 | -2.533e-02 | -1.170e+00 % | CHANGED (OUTSIDE scale) | RED / RED | -10.133 / -9.081 % |
| twist 0.8 R deg, rigid-slab read | -2.3812099 | -2.4127801 | -3.157e-02 | -1.326e+00 % | CHANGED (OUTSIDE scale) | PASS / PASS | -1.133 / +0.177 % |
| twist 0.95 R deg, production read | -4.2889081 | -4.3027479 | -1.384e-02 | -3.227e-01 % | CHANGED (inside scale) | RED / RED | +16.814 / +17.191 % |
| twist 0.95 R deg, rigid-slab read | -5.0367603 | -5.0473543 | -1.059e-02 | -2.103e-01 % | CHANGED (inside scale) | RED / RED | +37.182 / +37.471 % |

IDENTICAL 0 / CHANGED inside scale 10 / CHANGED OUTSIDE scale 6 of 16 quantities.
CHANGED inside scale: power MW (last-revolution mean); torque MN m; thrust MN; flex-rigid power % of rigid; flex-rigid torque %; flex-rigid thrust %; tip edge m, axis read z 117; tip edge m, tip node (csv); twist 0.95 R deg, production read; twist 0.95 R deg, rigid-slab read
CHANGED OUTSIDE scale: tip flap m, axis read z 117; tip flap m, tip node (csv); twist 0.6 R deg, production read; twist 0.6 R deg, rigid-slab read; twist 0.8 R deg, production read; twist 0.8 R deg, rigid-slab read

## 2. Pre-set expectation (ii), as a result

Pre-set (`README.md` section 2): the four tip rows change in the sense of the T52 4.8 static twin (flap -0.2711 m, edge magnitude -0.0057 m) within a factor 3; another size, a null or an opposite sign is a FINDING, reported, not explained away. The thrust / torque / power rows and the three deltas have NO prior: they are the measured classes of section 1.

| row | change (m) | expected (m) | factor-3 range (m) | reading |
|---|---|---|---|---|
| tip flap m, axis read z 117 | -0.28276 | -0.2711 | -0.8133 .. -0.0904 | confirmed: right sign, within a factor 3 of the static twin |
| tip edge m, axis read z 117 | -0.01145 | +0.0057 | +0.0019 .. +0.0171 | FINDING: opposite sign to the static twin |
| tip flap m, tip node (csv) | -0.28062 | -0.2711 | -0.8133 .. -0.0904 | confirmed: right sign, within a factor 3 of the static twin |
| tip edge m, tip node (csv) | +0.01145 | -0.0057 | -0.0171 .. -0.0019 | FINDING: opposite sign to the static twin |

## 3. 1P of the tip flap and tip edge, last three revolutions (psi = omega t, `bem_report.csv`, 794 samples per revolution)

back 0 = last whole revolution ending at the run's last window; information only, no criterion (`README.md` section 2).

| quantity | rev (back) | A ref | phi ref | A new | phi new | dA % | dphi deg | a_cos ref -> new | b_sin ref -> new |
|---|---|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0 | 0.12535 | -151.8 | 0.11207 | -154.8 | -10.6 | -2.9 | -0.1105 -> -0.1014 | -0.05915 -> -0.04779 |
| tip flap (Tip Disp Y) | 1 | 0.12536 | -151.8 | 0.11206 | -154.8 | -10.6 | -2.9 | -0.1105 -> -0.1014 | -0.05918 -> -0.04779 |
| tip flap (Tip Disp Y) | 2 | 0.12533 | -151.8 | 0.11204 | -154.7 | -10.6 | -2.9 | -0.1105 -> -0.1013 | -0.05916 -> -0.0478 |
| tip edge toward TE (-Tip Disp X) | 0 | 0.029592 | +57.2 | 0.028844 | +56.4 | -2.5 | -0.8 | +0.01603 -> +0.01597 | +0.02487 -> +0.02402 |
| tip edge toward TE (-Tip Disp X) | 1 | 0.029595 | +57.2 | 0.028844 | +56.4 | -2.5 | -0.8 | +0.01603 -> +0.01597 | +0.02488 -> +0.02402 |
| tip edge toward TE (-Tip Disp X) | 2 | 0.029592 | +57.2 | 0.028844 | +56.4 | -2.5 | -0.8 | +0.01603 -> +0.01597 | +0.02487 -> +0.02402 |
| thrust N (azimuth mean + geometry 1P) | 0 | 21673 | -88.6 | 21112 | -90.2 | -2.6 | -1.7 | +540.7 -> -91.86 | -2.167e+04 -> -2.111e+04 |
| thrust N (azimuth mean + geometry 1P) | 1 | 21674 | -88.6 | 21112 | -90.2 | -2.6 | -1.7 | +541.9 -> -91.6 | -2.167e+04 -> -2.111e+04 |
| thrust N (azimuth mean + geometry 1P) | 2 | 21673 | -88.6 | 21112 | -90.2 | -2.6 | -1.7 | +542.2 -> -90.19 | -2.167e+04 -> -2.111e+04 |
| torque N m (azimuth mean + geometry 1P) | 0 | 2.1731e+05 | -76.7 | 2.0451e+05 | -80.2 | -5.9 | -3.5 | +5.001e+04 -> +3.485e+04 | -2.115e+05 -> -2.015e+05 |
| torque N m (azimuth mean + geometry 1P) | 1 | 2.1733e+05 | -76.7 | 2.0451e+05 | -80.2 | -5.9 | -3.5 | +5.003e+04 -> +3.485e+04 | -2.115e+05 -> -2.015e+05 |
| torque N m (azimuth mean + geometry 1P) | 2 | 2.1731e+05 | -76.7 | 2.0452e+05 | -80.2 | -5.9 | -3.5 | +5.003e+04 -> +3.487e+04 | -2.115e+05 -> -2.015e+05 |

OpenFAST 1P beside it (INFORMATION ONLY: AeroDyn's skewed-wake and unsteady models move its 1P by about 27 % in amplitude and 50 deg in phase, T42 A7 / A8); `x = a0 + A cos(psi - phi)`, last revolution, from `logs/l5_twoway/t42/coupled1p.json`:

| quantity | OpenFAST SONATA A | phi | deck A | phi | ours new / SONATA A | phi_new - phi_SONATA | phi_ref - phi_SONATA |
|---|---|---|---|---|---|---|---|
| tip flap (Tip Disp Y) | 0.2827 | -158.2 | 0.2684 | -161.4 | 0.40 | +3.4 | +6.4 |
| tip edge toward TE (-Tip Disp X) | 0.05979 | +36.7 | 0.05299 | +34.8 | 0.48 | +19.7 | +20.5 |

## 4. S5 verdict rows (unchanged tolerances)

Rows whose verdict moved: none.

| quantity | verdict ref | verdict new | error vs OpenFAST ref | new |
|---|---|---|---|---|
| power MW (last-revolution mean) | PASS | PASS | -0.396 | -0.311 |
| torque MN m | PASS | PASS | -0.397 | -0.311 |
| thrust MN | PASS | PASS | +1.916 | +1.876 |
| flex-rigid power % of rigid | RED | RED | -0.941 | -0.858 |
| flex-rigid torque % | RED | RED | -0.950 | -0.867 |
| flex-rigid thrust % | RED | RED | +1.222 | +1.187 |
| tip flap m, axis read z 117 | RED | RED | -6.420 | -8.301 |
| tip edge m, axis read z 117 | RED | RED | -9.480 | -8.749 |
| tip flap m, tip node (csv) | RED | RED | -7.050 | -8.916 |
| tip edge m, tip node (csv) | RED | RED | -9.186 | -8.455 |
| twist 0.6 R deg, production read | RED | RED | -56.827 | -55.188 |
| twist 0.6 R deg, rigid-slab read | RED | RED | -52.095 | -50.525 |
| twist 0.8 R deg, production read | RED | RED | -10.133 | -9.081 |
| twist 0.8 R deg, rigid-slab read | PASS | PASS | -1.133 | +0.177 |
| twist 0.95 R deg, production read | RED | RED | +16.814 | +17.191 |
| twist 0.95 R deg, rigid-slab read | RED | RED | +37.182 | +37.471 |

## 5. Health (logs/l5_twoway/t22/health.py, labels ref / head = reference / new)

| | reference | new |
|---|---|---|
| windows | 6000 | 6000 |
| t_end | 60 | 60 |
| nan_or_inf_cells | 0 | 0 |
| maxU_growth_last5s_over_prev5s | 0.99992 | 0.999972 |
| tip_flap_pk_pk_last_rev_m | 0.25074 | 0.22417 |
| power_drift_last_vs_prev_rev | -2.32891e-07 | -2.93751e-07 |
| thrust_drift_last_vs_prev_rev | -1.00702e-07 | -1.31303e-07 |
| torque_drift_last_vs_prev_rev | -2.22296e-07 | -3.04415e-07 |

## State override

The read ran on job 11789095 in state `FAILED|2:0`, not `COMPLETED|0:0`; accepted explicitly (`ACCEPT_STATE=FAILED|2:0`). Reason given: sbatch script l5_t24_tight.sbatch edited on disk (mtime 10:13:06; commit fb33c0ec) while the job ran; bash resumed parsing the shifted file after the simulation (syntax error after fluid exit 0 and solid exit 0); simulation complete: 6000 windows to t=60
See `README.md`, section 'Deviation: the job state'.
