# L5 T19 (odd/tasks/l5-two-way.md T19, S5 S9, L47): hypothesis (a), sign / magnitude of the elastic twist fed to the BEM. Written 2026-12-09.

T18 (L46): the 0.79 Hz growing tip-flap oscillation disappears with `bem.deformed_twist: false` (sigma +0.0301 /s -> -0.1042 /s). T19 asks whether the SIGN or the MAGNITUDE of the elastic twist handed to the BEM is wrong.

## 1. Sign-chain verdict: NO sign error found (read-only audit, file:line at the state of this change)
Positive mesh rotation about the span (+z) is **nose-up (alpha rises)**; the BEM twist then has to FALL. Every link agrees:

| link | evidence |
|---|---|
| mesh geometry | leading edge at +x, suction side and thrust at +y (downwind), span +z: a +z rotation carries the LE downwind = toward stall = nose-UP. `fsi_participant.py:617-626` (comment and assignment of `_twist_mesh_to_bem`), `tests/validation/bem/test_torque_sense_vs_openfast.py:1-9`; `docs/validation_closures.md` top note (the 2026-10-05 convention "+z nose-down" was reverted by `4ee98ab` on 2026-10-23; `odd/tasks/rated-twist-sign-convention.md` E2 predates it and is superseded) |
| section rotation estimator | `omega = 0.5 (a21 - a12)` of the ring's affine fit, same sense as the shell rotational DOF about +span: `section_contour.ring_section_rotation`, called at `fsi_participant.py:_section_rotation` (:1254); a rigid +2 deg field reads -2.0000000000000075 deg dtheta (below) |
| conversion factor | `_twist_mesh_to_bem = _resolve_twist_sense()` (`fsi_participant.py:626`, def :1089): `-1` when the measured leading edge has a positive component along `normal x span` (:1135, the same rule as the comment above); measured -1 on the production frame |
| elastic twist | `fsi_participant.py:960`: `twist_def[k] = _ref_twist[k] + s * (_twist_mesh_to_bem * omega)` (`s` = the new key, default 1.0; before T19: `_ref_twist[k] + _twist_mesh_to_bem * omega`) |
| into the BEM | `_rebuild_bem_solver` `twist=float(twist_def[k])` (:1345) -> `AeroStation.twist` -> `engine.py:273` `theta_deg = rad2deg(blade_aero.twist)` -> `CCBlade(theta=...)` (:285-288) |
| angle of attack | CCBlade Fortran `.sources/build/ccblade/ccblade/src/bem.f90:145` and `:658`: `alpha = phi - (theta + pitch)`; so theta falls -> alpha rises, consistent with the factor -1 |
| AeroDyn / OpenFAST | `BlTwist` is "positive to feather, leading edge upwind" (`logs/check/l3-bd-openfast/REPORT.md:64,78`): LE downwind = toward stall = nose-up, the same sense. The OpenFAST v5 AeroDyn+BeamDyn rated run twists the tip -3.40 deg toward feather (REPORT.md:41), ours -3.13 deg at es 0.25 after `4ee98ab` (`docs/validation_closures.md`); same sign, magnitude -8 % (BeamDyn nonlinearity / structure, T14) |
| tests that pin it | `test_torque_sense_vs_openfast.py::test_nose_up_rotation_lowers_theta` (nose-up rotation lowers theta, raises thrust), 3 passed in the run below |

Real-participant check (IEA 15 MW 0.25 m blade, production frame, rigid +2 deg about +z, `_compute_deformed_geometry`): dtheta = -2.0000000000000075 .. -1.9999999999999984 deg (scale unset or 1.0), 0 (scale 0), +2.0000000000000 (scale -1), -1.0000000000000 (scale 0.5). Same run on the HEAD code (key ignored): -2.0 for every case.
Magnitude: the section rotation is measured to 1e-14 on rigid rotations (above), and the BeamDyn comparison of the twist under the same load is the T14 / T2 task, not repeated here. Open as before: the weights of the estimator (S8 / L31, skin vs equal) are a decision of the user, not touched.
Consequence: with a correct sign, the destabilisation by the twist feedback is NOT a sign error. The scale runs below test the magnitude / sense dependence of the growth.

## 2. The key
`bem.twist_feedback_scale` (float, default 1.0), `fsi_participant.py` (module docstring "Twist feedback scale", helper `_twist_feedback_scale` :987, applied :960): `theta_def = theta_ref + s * Delta_theta_elastic` (Delta already in the BEM sense). 1.0 byte-identical; 0 == `deformed_twist: false`; -1 reverses the sense; non-finite, non-numeric or boolean raises `ValueError("bem.twist_feedback_scale must be a finite real number, got ...")` at construction (and at the first read); a value != 1 logs a WARNING at construction (seen in `fluid.log` of s_m1). It is read from the RAW `bem` block of the fluid yaml (`build_from_config` passes the dict through); it is NOT a `BEMConfig` field (`core/config.py`, outside this task's surfaces): a solid.yaml carrying it would be rejected by `BEMConfig(**bem_data)` (config.py:1338). `deformed_twist: false` still wins over the scale.

## 3. Tests (tests/bem/test_twist_feedback_scale.py, new directory tests/bem/ because the allowed surfaces named tests/bem/** and tests/solvers/bem/**; the deformed_twist tests live in tests/validation/bem/ and tests/validation/rotor/)
Stub with one 4-node ring per strip, exact rigid rotation about +z (-0.03 rad elastic twist per strip), production `_section_rotation` estimator. 16 cases: anchor of the stub; default (key absent, 1.0, int 1) array_equal to the pre-key expression; 0 array_equal `deformed_twist: false` and to the reference; -1 = ref - elastic (atol 1e-15); 0.5 = ref + 0.5 elastic; radius untouched and nothing to scale at u = 0; `deformed_twist: false` wins over the scale; invalid (nan, inf, -inf, "0.5", None, [1.0], True) raise ValueError with the key name.
RED against HEAD src (a copy of src with HEAD's fsi_participant.py): `10 failed, 6 passed` (the 6 passes are the anchor and the default/preserve cases). GREEN: `16 passed`.
PRESERVE on the real participant (differential, same script on HEAD copy and on the change): no key and key 1.0 -> radius and twist `array_equal` to HEAD; 0 -> `array_equal` reference twist; -1 and 0.5 within 6e-17 of the closed form.
Neighbouring suites on the change: `tests/validation/bem/test_torque_sense_vs_openfast.py tests/validation/bem/test_deformed_precurve.py tests/validation/rotor/test_bem_fsi_deformed_geometry.py tests/validation/rotor/test_bem_nan_inputs.py`: 22 passed, 1 failed in 434.72 s; the failure `test_elastic_twist_matches_the_nodal_section_rotation` (production vs S42 section rotation 2.779e-03 deg against 1e-06) is in `scripts/known-red-full.txt:42` (ring-fit estimator, not the scale); the same test on the HEAD code (copy of src with HEAD fsi_participant.py) fails identically (1 failed, `assert 0.0027785... < 1e-06`), so it is not caused by this change
`scripts/check.sh quick`: OK (75 passed, 1 xfailed, 80 s; log logs/check/quick-20261209T003141.log; its ruff note concerns files outside this change; ruff check clean on both files).

## 4. Snapshot
`$SCRATCH/tmp/l5_t19/snap` = the T17 snapshot (`$SCRATCH/tmp/l5_t17/snap`, 8be48220) with ONE file replaced, `src/aeroelast/solvers/bem/fsi_participant.py` (verified by `diff -r` of src/aeroelast and tools/l5tw_t5_cases against the working tree: nothing else differs). `.so` md5 3fa1b65300fa166532e0afedb482e689 (identical to T17; no Rust change). COMMIT file in the snapshot. The snapshot file differs from the repo file by one line wrap (a ruff-format of the ValueError in `_twist_feedback_scale`), no behaviour.

## 5. Runs (T18 r0 otherwise: N=15, WF=false, MAXT=30, CONE=true, web_min_thickness 0.001, zeta 0.03, dt 0.01, --ntasks=8, --time=4:00:00)
Script `scripts/slurm/l5_t19_run.sbatch` (copy of l5_t18_run.sbatch + `TWSCALE=<x>`: inserts `twist_feedback_scale: <x>` after `deformed_twist` in the generated fluid.yaml, checks it is there, prints it in the case diff; OUT default t19).
Gate: the dev partition refused the gate job (`AssocMaxSubmitJobLimit`), so the key was verified by a login-node dry generation (the script up to the case diff, both values; dirs `$SCRATCH/l5_twoway/t19/dry_-1-login1352390`, `dry_0.5-login1352422`): the diff against the template is exactly the T18 r0 diff plus `twist_feedback_scale: <x>`, and the job log of s_m1 prints the same lines and `fluid bem flags`.
Partitions: `squeue -u $USER -h -p <part> -t R | wc -l` gave 0 on sequana_cpu and 0 on sequana_cpu_bigmem; the two runs go on different partitions.

| run | tag | TWSCALE | job | partition | run dir |
|---|---|---|---|---|---|
| S1 | s_m1 | -1 | 11778160 | sequana_cpu | `$SCRATCH/l5_twoway/t19/s_m1-11778160` |
| S2 | s_05 | 0.5 | 11778162 | sequana_cpu_bigmem | `$SCRATCH/l5_twoway/t19/s_05-11778162` |

```
SNAP=$SCRATCH/tmp/l5_t19/snap
sbatch --partition=sequana_cpu --ntasks=8 --time=4:00:00 --job-name=l5t19_s_m1 --export=ALL,SNAP=$SNAP,TAG=s_m1,N=15,WF=false,MAXT=30,OUT=t19,CONE=true,TWSCALE=-1 scripts/slurm/l5_t19_run.sbatch
sbatch --partition=sequana_cpu_bigmem --ntasks=8 --time=4:00:00 --job-name=l5t19_s_05 --export=ALL,SNAP=$SNAP,TAG=s_05,N=15,WF=false,MAXT=30,OUT=t19,CONE=true,TWSCALE=0.5 scripts/slurm/l5_t19_run.sbatch
```
Job logs `logs/l5_twoway/t19/t19-l5t19_<tag>-<jobid>.out`. r0 wall at N15 was 1 h 54 for 30 s.

## 6. Analysis (not run yet; results to come from the parent)
`scripts/aeroenv.sh python -I logs/l5_twoway/t18/analyze.py --md logs/l5_twoway/t19/table.md --json logs/l5_twoway/t19/table.json r0=$SCRATCH/l5_twoway/t18/r0-11777893 s_m1=$SCRATCH/l5_twoway/t19/s_m1-11778160 s_05=$SCRATCH/l5_twoway/t19/s_05-11778162`
Reference rows to compare (T18, fit 6 s to end): r0 +0.0301 +- 0.0016 /s at 0.792 Hz; r2 (deformed_twist off) -0.1042 +- 0.0027 /s at 0.563 Hz; Rayleigh flap -0.1015 /s.
Reading guide: scale -1 flips the sense of the feedback; if the growth stays or the sign of sigma does not follow the sign of s, the twist channel is not a simple sign/gain problem of the destabilising term. Scale 0.5: sigma against s is expected linear for a linear coupling term (r0 s=1: +0.030, r2 s=0: -0.104); a sigma(0.5) far from the midpoint -0.037 says the dependence is not linear in the gain.
Not done here: comparing the section rotation with BeamDyn under the same load (named in S9; T14 holds the linear shell-vs-SONATA split), and the T20 (velocity channel) / T21 (K_G rebuild) tasks.

## 7. Results (2026-12-09, analysis only, no new jobs; N15 all runs, snapshot l5_t19 / T18 r0 settings, tip-node flap "Tip Disp Y [m]")
Tool: the T18 estimator unchanged, `logs/l5_twoway/t18/analyze.py` (envelope of period blocks, OLS slope of ln A, FFT frequency; see its docstring). No new estimator. Jobs: s_05 11778162 COMPLETED 1:29:24 (3000 windows, 30.00 s); s_m1 11778160 TIMEOUT 4:00:21 (the solid died at step 1425, t 14.25 s, "KSP did not converge in dynamic solve", then hung); r0 = T18 `r0-11777893`; scale 0 = T18 `r2-11777904` (deformed_twist false). Tables: `table.md/json` (6 s to end), `table_t2-12.6.md/json` (2.0-12.6 s, all four runs). Helper scripts for the extra numbers: `t19_means.py`, `t19_maxdisp.py`, `t19_ratio.py` (bem_report.csv columns only).

### 7.1 Growth rate sigma [1/s] and frequency [Hz]
Fit 6 s to end (T18 default), `analyze.py r0=... r2=... s_05=...`:
| scale s | run | fit interval | sigma (+- 1 se) | halves | f Hz (halves) | mean tip m | half-amplitude m first -> last |
|---|---|---|---|---|---|---|---|
| 1 | r0 | 6.0-29.6 (18.7 cyc) | +0.0301 +- 0.0016 | +0.0305 / +0.0314 | 0.792 (0.795 / 0.787) | 12.80 | 5.88 -> 10.31 |
| 0.5 | s_05 | 6.0-28.3 (13.2 cyc) | -0.1204 +- 0.0202 | -0.1289 / -0.0438 | 0.589 (0.575 / 0.689) | 15.96 | 4.50 -> 0.30 |
| 0 | r2 | 6.0-29.4 (13.2 cyc) | -0.1042 +- 0.0027 | -0.1082 / -0.1208 | 0.563 (0.560 / 0.565) | 17.44 | 7.37 -> 0.71 |
| -1 | s_m1 | 6 s window NOT fittable (only 3 period blocks before the run diverges) | | | | | |

r0 and r2 reproduce L46 to the printed digits. The s_05 se is a lower bound (blocks are not independent) and the halves disagree (-0.129 / -0.044; the second half is at half-amplitude < 1 m, near the amin 0.02 m cut), so -0.12 +- 0.02 means "decays, about as fast as scale 0", not a resolved rate.

s_m1 over its pre-divergence window. The window ends at t 12.6 s (step 1260): from step 1261 Max Disp separates from the tip (Max Disp / Tip Disp Mag 1.0238 at 1261, <= 1.0017 before, `t19_maxdisp.py`), i.e. the blade is no longer one tip-dominated mode. It starts at 2.0 s because from 6 s the window gives 3 blocks (the estimator refuses); 2-6 s contains the start-up transient (T17: first ~6 s). Same window for all four (`analyze.py --t0 2 --t1 12.6`, `table_t2-12.6.md`):
| scale s | run | fit interval | sigma (+- 1 se) | f Hz | mean tip m | half-amplitude m first -> last |
|---|---|---|---|---|---|---|
| 1 | r0 | 2.0-11.7 (7.7 cyc) | +0.0578 +- 0.0277 | 0.789 | 13.38 | 3.05 -> 6.17 |
| 0.5 | s_05 | 2.0-11.1 (5.5 cyc) | -0.0919 +- 0.0283 | 0.597 | 16.17 | 6.52 -> 2.80 |
| 0 | r2 | 2.0-11.7 (5.5 cyc) | -0.0860 +- 0.0073 | 0.564 | 17.57 | 9.54 -> 4.80 |
| -1 | s_m1 | 2.0-12.6 (5.5 cyc) | -0.0542 +- 0.0029 | 0.519 (0.516 / 0.517) | 19.31 | 15.27 -> 9.58 |

Sensitivity: r0 over 4.0-12.3 s is +0.0020 +- 0.0138 (neutral): inside 12.6 s r0's growth is not resolved, so this table orders the runs but does not give r0's growth rate; starts at t0 3 and 4 leave s_m1 / r2 with too few blocks. Rayleigh at the s_m1 frequency (eta_m 0.11109 1/s, eta_k 7.9457e-3 s, L46): (0.11109 + 7.9457e-3 w^2)/2 = 0.098 /s at 0.519 Hz; measured -0.054, less decay than the structure alone. The s_m1 amplitude (half-amplitude 15 m, tip up to 35 m) is 1.6-2.5x the others: the comparison is across amplitudes.

### 7.2 Does sigma scale with the twist feedback scale?
6 s to end: s 1 -> +0.030, s 0.5 -> -0.120 +- 0.020, s 0 -> -0.104. A line through s = 0 and s = 1 (slope +0.134 per unit) predicts s = 0.5 at -0.037; observed -0.120 +- 0.020 (4 se off). Same window (2-12.6 s): slope +0.144 predicts s = 0.5 at -0.014 (observed -0.092 +- 0.028, 2.8 se) and s = -1 at -0.230 (observed -0.054 +- 0.003; window and amplitude differ). Verdict: NOT linear in s. Growth is present only at s = 1; s = 0.5 is within about 1 se of s = 0 (decaying). A threshold between 0.5 and 1 is what the data allow; with no run in between its position and sharpness are not determined. Frequency, in contrast, is monotone in s: 0.519 (-1), 0.564 (0), 0.597 / 0.589 (0.5), 0.789 / 0.792 (1) Hz (same window / 6 s to end), with a step 0.59 -> 0.79 between 0.5 and 1 (structure alone: one-way r1 0.540 Hz, first flap 0.5414, first edge 0.6898 Hz, L46).
Sign: s = -1 does not produce a growing oscillation (-0.054 over 2-12.6 s), but it is not a clean structural decay either (slower than s = 0 over the same window, -0.054 vs -0.086, and below the Rayleigh -0.098), and the run then diverged numerically (7.4). A flipped sign neither cures nor reproduces the growth in the 12.6 s available; with L49 (sign chain checked, no sign error) the data give no support to a sign error.
Magnitude: the instability is absent at half the twist fed to the BEM and full scale is within a factor 2 of that (no s between 0.5 and 1 was run). This says the growth is sensitive to the twist gain; it does NOT say the production twist is too large: L49 compared the static tip twist with OpenFAST (3.40 vs -3.13 deg to feather, ours 8 % less, same sign), and the BeamDyn section-rotation comparison named in S9 (a) is not done. Hypothesis (a) as "wrong sign": not supported. As "magnitude too large by a margin that the 0.5 run covers": undecided; the threshold gain was not bracketed.

### 7.3 s_05 means (T18 reported the mean tip flap only, not torque / thrust; the other columns are plain means of the bem_report.csv columns over the same fit window, `t19_means.py`, not output of the T18 tool)
| run | window s | tip flap m (sd) | torque N.m (sd) | thrust N (sd) | power W |
|---|---|---|---|---|---|
| s_05 | 6.0-28.3 | 15.96 (1.39) | 1.993e7 (2.08e5) | 2.383e6 (6.1e4) | 1.578e7 |
| r2 (scale 0) | 6.0-29.4 | 17.44 (2.52) | 1.994e7 (2.59e5) | 2.494e6 (2.14e4) | 1.578e7 |
| r0 (scale 1) | 6.0-29.6 | 12.79 (5.51) | 1.380e7 (5.85e6) | 2.101e6 (1.03e6) | 1.093e7 |
| s_m1 | 2.0-12.6 | 19.32 (8.49) | 1.844e7 (1.86e6) | 2.626e6 (1.11e5) | 1.46e7 |

s_05 torque and power equal r2's (-0.05 %), thrust 4.5 % lower, mean tip 8.5 % lower. r0's means are those of a large growing oscillation (torque sd 42 % of the mean): not steady values.

### 7.4 What the solid log shows before the s_m1 blow-up (`s_m1-11778160/solid.log`, bem_report.csv; K_G(u) true, N15)
K_G rebuilds at steps 1, 452, 1249 (def_ratio 2.0027e-2, ||K_G||_F 1.662e8), 1309 (3.0547e-2, 1.662e8), 1311 (5.2623e-2, 1.662e8), 1312 (1.2309e-1, 4.930e8), 1313 (1.8100e-1, 5.327e9), 1314 (2.4798e-1, 2.311e8), then every step: 1318 def_ratio 1.38, ||K_G|| 2.6e11; 1320 64.4; 1326 551, 3.2e12 (119 rebuild lines in all). Sequence in the report:
* step 452: Max Disp / Tip Disp Mag stays 1.0014-1.0015 afterwards (no excess).
* step 1249: ratio 1.0014 until step 1260, then 1.0238 at 1261, 1.058 at 1263, 1.13 at 1266, 1.33 at 1271: Max Disp grows off the tip (log-linear fit of Max Disp: 4.3 /s over steps 1262-1285, 9.1 /s over 1285-1300, 10.0 /s over 1300-1308; Max Disp 348 m at step 1301 while the tip is 11 m). Tip Y stays an ordinary oscillation (10.9 m at step 1301).
* from step 1301 the BEM report has NaN torque / thrust (115 NaN rows by step 1425; the first six are steps 1301-1306).
* step 1309 (rebuild, def_ratio 3.05e-2) -> tip Y 3.5 m at 1310, -23 m at 1311, -217 m at 1312, 1.8e3 m at 1315; torque -6.7e7 N.m at 1310; preCICE "coupling residual almost zero" warnings, then NaN; solid error at step 1425 (t 14.25 s, "PREONLY+LU FAILED reason=-11 ... n_dof=138126").

Reading: the signature is that of the K_G(u) rebuild defect (T21 / L50: rebuild at def_ratio 2-3e-2, then local off-tip growth, ||K_G||_F jumping by orders of magnitude at consecutive rebuilds), not an effect of the twist sign visible at the tip; the tip watchpoint diverged only after Max Disp had grown for about 40 steps. Not shown: that the L50 negative-eigenvalue mechanism acts here (no eigen diagnostic was run on this state; no checkpoint). The scale -1 growth question beyond 12.6 s cannot be answered from this run.
s_05 (11778162, scale 0.5) rebuilt at steps 1, 456 (def_ratio 1.0020e-2), 1934 (2.0021e-2, 1.662e8) and stayed bounded to 30 s; after 1934 Max Disp / Tip Disp Mag is intermittently 1.04-1.10 (1.0968 at step 1966, still up to 1.044 after step 2200, 1.034 after step 2500; `t19_ratio.py`) against <= 1.002 before: a bounded local excess after a rebuild, as in T18 r1 after step 1391 (see T21). The late-run decay of s_05 (second half -0.044) therefore carries this confounder.

### 7.5 Not determinable here
Growth of the scale -1 run beyond 12.6 s; the position of the threshold gain between 0.5 and 1; whether s_05's rate is -0.10 or -0.12 (se 0.02, halves disagree); the section rotation against BeamDyn under the same load; one run per scale (no repeat).
