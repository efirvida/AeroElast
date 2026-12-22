# L5 T96 ADDENDUM 1 (pre-set; written BEFORE the BeamDyn job is submitted; hashed in `addendum1_sha256.txt`; README.md untouched)

Why a job at all (README section 4): the stored products give the style-2 state split (T14) and the full t64 run of 0R (T92), but NOT the 0R per-state values, so the 0R side of a, b, c cannot be measured from stored data. Stage 1 (`tools/l5tw_t96_arith.py`, `stage1.json`, run before this addendum) gave the prediction below by rescaling the stored style-2 BeamDyn rate profiles (T14, T5f loads) with the 0R / style-2 compliance ratios: torque state x GJ_eff(s2)/GJ_eff(0R) (GJ_eff = 1 / C66 of the inverted 6x6), bend state x EI_flap(s2)/EI_flap(0R), the K16 / K26 part of the shear state (shear - no_shear_twist/shear) x C61(0R)/C61(s2) (the variant with C62 is wrong by sign and is NOT the prediction: stored check below), the K16 = K26 = 0 remainder unchanged. Stored check of the SUM of this method (BeamDyn 0R - style 2, t64 loads, totals at 0.6 / 0.8 / 0.95 R): stored -0.094 / -0.187 / -0.207, method (T5f states) -0.087 / -0.172 / -0.199.

## Job (ONE, `sequana_cpu_dev`, `--ntasks=4` only, `scripts/slurm/l5_t96_bd.sbatch`)

`tools/l5tw_t14_run.py --bd-only --no-tip`, UNCHANGED, four invocations in parallel (work dirs under `$SCRATCH/l5_twoway/t96`): (1) style-2 blade, T5f means (CONTROL); (2) style 0R, T5f means; (3) style 0R, t64 means (the production loads); (4) style 2, t64 means (control). Each runs the tool's variants full / no_twist_coupling (= no_shear_twist, K36 = K46 = K56 = 0 already) / no_ext_bend / diag_only / no_mass_offsets, the three states, and the states with K16 = K26 = 0: i.e. ONE property of the table removed at a time. The tool's `--bd-only` strips are binned from the coupling nodes of the means file (prototype, "strip z differs from the mesh strips"): the control (1) measures that difference.

## Controls (pre-set limits; a failed control voids the dependent comparison as written, it is reported, the limit is not moved)

* C1: invocation (1) against the stored T14 style-2 BeamDyn values (`run_n20.json`: states, variants, preload; 0.4 .. 0.95 R): every |difference| <= 0.01 deg. If it misses, the 0R per-state values are compared with the stored shell states with the miss added as an uncertainty and said so.
* C2: invocation (3) `full` total at 0.6 / 0.8 / 0.95 R against the stored T92 BDlin (-0.7552 / -2.2186 / -3.5757): |difference| <= 0.02 deg.
* C3: invocation (4) `full` total against the stored style-2 t64 BeamDyn (-0.6611 / -2.0312 / -3.3689): <= 0.02 deg.

## Predictions for invocation (2) (style 0R, T5f loads, load-induced twist [deg] at r/R 0.4 / 0.5 / 0.6 / 0.7 / 0.8 / 0.95)

| quantity | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.95 |
|---|---|---|---|---|---|---|
| torque state | -0.049 | -0.142 | -0.300 | -0.528 | -0.798 | -1.244 |
| bend state | +0.071 | +0.143 | +0.244 | +0.385 | +0.525 | +0.709 |
| shear state | -0.139 | -0.278 | -0.485 | -0.898 | -1.554 | -2.564 |
| K16 / K26 part of the shear state (shear - no_shear_twist/shear) | -0.124 | -0.245 | -0.423 | -0.799 | -1.419 | -2.384 |
| `full` load-induced (states + stored style-2 closure) | -0.115 | -0.273 | -0.536 | -1.035 | -1.821 | -3.092 |

Windows: torque and bend states +-0.03 deg; shear state and the K16 / K26 part +-0.05 deg at 0.4 .. 0.7 R and +-0.08 deg at 0.8 / 0.95 R; `full` +-0.06 deg. Outside the window = a MISS, reported as such.

Predicted consequences (shell - BeamDyn 0R, slab read, T5f loads; shell values stored in T14 N20): torque state -0.000, bend state +0.005, shear state +0.321 at 0.6 R (|a|, |b| <= 0.03, the shear state >= 80 % of S: README H1); the pair (bend + shear) gap +0.096 / +0.192 / +0.326 / +0.417 at 0.4 / 0.5 / 0.6 / 0.7 R (H2: >= 0, growing, the 0.4 / 0.6 ratio 0.29 inside 0.25 .. 0.55); torque-state gap at 0.8 / 0.95 R -0.250 / -0.447 (H4). H3: the K16 / K26 part of 0R minus style 2 is -0.093 deg at 0.6 R against a shell - BeamDyn(0R) K16 / K26 difference of +0.343; ratio 0.27 (limit 0.25; > 0.5 contradicts).
Predicted load-set term: rho(0.6 R) = S_t64 - S_T5f = -0.001 deg (H6: within +-0.03).

Note written with the prediction: the H3 ratio predicted just above is 0.27, i.e. the stage-1 arithmetic already puts H3's pre-set line (<= 0.25) at a predicted miss by 0.02; the line is not moved (the 0.5 contradiction line stays); the sentence of README H3 "does not carry the term" is read with the measured ratio, whatever it is.
