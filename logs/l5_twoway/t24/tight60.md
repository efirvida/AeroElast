# L5 T24 tight60 (odd/tasks/l5-two-way.md T24, L80; covers S5 and S9 as the input to the T21 decision): the key pair at relative limit 1e-6, 60 s

Runs (both COMPLETED 0:0, 6000 windows to 60.00 s): key true `kg_use_deformed_coords: true` SLURM 11780238 (5:41:26 on sdumont[6264-6265]), key false SLURM 11780239 (4:30:39 on sdumont6279);
run dirs `$SCRATCH/l5_twoway/t24/n20_sv_tight60_kgu_{true-11780238,false-11780239}`; T22 snapshot (3d2c90af + the T20 `.so`, md5 204e5b01).
**Mesh of every number: merged gmsh N20** (GmshBladeMesh chord_divisions 20, span_aspect 1, tip_cap True, web_min_thickness 0.001, skin_reference mid; coupling 33091 nodes / 33138 elements, shell 38485 nodes).
Convergence of these quantities on this mesh is T22 (N20-N30 band of the settled case, L74), not re-shown here; the key pair was NOT run at N30.
Reference for S5: OpenFAST SONATA [deck]; one rigid twin for both runs (`logs/l5_twoway/t23/rigid_cone_N20_t23.json`, BEM-only, independent of K_G).

## Config read from the files (asserted in `tight60_measure.py`)
Both `case/precice-config.xml`: `relative-convergence-measure limit="1e-6"` on **Displacement and Force** (Solid-Mesh), `max-iterations 30`. `case/solid.yaml`: `kg_use_deformed_coords: true` (11780238) / `false` (11780239). The limit is 1e-6 in both.

## Health, iterations, K_G rebuilds (`tight60_measure.out`, `tight60_health.json`, `tight60_cost.json`)
| | key true | key false |
|---|---|---|
| non-finite cells in bem_report.csv (6000 rows) / nan-inf lines in solid.log / fluid.log | 0 / 0 / 0 | 0 / 0 / 0 |
| coupling iterations per window: mean / min / max | 5.687 / 3 / 30 (window 22) | 5.715 / 3 / 30 (window 22) |
| mean first 10 s / last revolution (794 windows); max after 10 s | 6.558 / 5.717; 10 | 6.356 / 5.709; 10 |
| windows that hit max-iterations 30 without converging (flag != 1) | 2: windows 22, 29 | 2: windows 22, 23 |
| windows with >= 9 iterations (all / after window 100) | 170 / 118 | 146 / 94 |
| total iterations | 34119 | 34287 |
| K_G rebuild lines (solid.log) | `step 1, K_G(u)=true, def_ratio=4.7606e-8, ||K_G||_F = 1.994e8`; `step 663, K_G(u)=true, def_ratio=1.0004e-2, ||K_G||_F = 1.991e8` (-0.15 %) | `step 1, K_G(u)=false, def_ratio=0.0000e0, ||K_G||_F = 1.994e8`; none after |
| iterations in windows 659-669 around the rebuild | 6 7 6 6 6 5 8 9 7 9 6 | n/a |
| drift last vs previous revolution: power / thrust / torque | +1.6e-7 / +4.1e-8 / +1.6e-7 | -4.4e-8 / -3.6e-8 / -5.4e-8 |
Non-converged windows are start-up only (windows 22-29 at 0.2-0.3 s); after 10 s the maximum is 10 iterations. The second rebuild is the same step (663) as in the 1e-4 run 11778983.

## Growth / blow-up after the rebuild (proxy of L56: Max Disp over Tip Disp Mag; Max Disp; tip-Y envelope)
- Key true after step 663: Max Disp max 14.325 m (windows 663-1000) and 14.327 m in the last revolution; Max Disp / Tip Disp Mag max 1.00188 (off-tip displacement never exceeds the tip by more than 0.19 %); Max Disp growth last 5 s / previous 5 s 0.9994; tip-flap peak-to-peak per 5 s block 0.16-0.22 m, no trend; growth sigma (analyze.py, 6-58.8 s) -0.0041 +- 0.0043 /s, neutral (key false +0.0003 +- 0.0037 /s, neutral; `tight60_growth.md`). **No growth or blow-up after the rebuild in either run.**
- The overall maximum Max Disp (14.418 m at 5.65 s, key true; 14.439 m at 12.8 s, key false) is the start-up transient, the same value in both before the rebuild.

## Key effect in time (true minus false, relative to false; block means; `tight60_measure.out`)
| windows | tip Y | thrust | torque |
|---|---|---|---|
| 1-10 | +1.4e-8 | 0 | 0 |
| 11-662 (before the rebuild) | +6.9e-6 .. -6e-7 (max single window 3.6e-5) | <= 7e-7 | <= 4.7e-6 |
| 663-700 | -1.3e-3 | -8.0e-4 | +4.0e-3 |
| 701-1000 | -5.8e-3 | -3.9e-3 | -1.6e-3 |
| 1001-2000 | -7.3e-3 | -4.8e-3 | -3.5e-3 |
| 5207-6000 (last revolution) | -7.27e-3 | -4.82e-3 | -3.57e-3 |
At 1e-6 the two keys are the same run to 3.6e-5 per window until step 663, against the +-1e-3 pre-rebuild scatter of the 1e-4 runs (L73/L79): the whole key effect appears at the K_G(u) rebuild and is stable from about window 1000 (10 s) to 60 s.

## Table: key true minus key false at 1e-6 against the single 1e-4 pair of L69 (`tight60_compare.py`, `tight60_table.md`; S5 band 5 %, the tool verdicts)

| quantity | true 1e-6 (11780238) | false 1e-6 (11780239) | **true - false, 1e-6** | true - false, 1e-4 (11778983 - 11779467, L69) | change of the effect 1e-6 vs 1e-4 | SONATA [deck] | verdict true 1e-6 | verdict false 1e-6 | in S6 band (1e-6) |
|---|---|---|---|---|---|---|---|---|---|
| power MW (last rev mean) | 15.3428 | 15.3978 | -0.0550; -0.357 % | -0.0509; -0.330 % | -0.027 % | 15.3109 | PASS [PASS] | PASS [PASS] | yes |
| torque MN m (last rev mean) | 19.3800 | 19.4495 | -0.0695; -0.357 % | -0.0643; -0.330 % | -0.027 % | 19.3399 | PASS [PASS] | PASS [PASS] | yes |
| thrust MN (last rev mean) | 2.2254 | 2.2361 | -0.0108; -0.482 % | -0.0105; -0.469 % | -0.013 % | 2.1843 | PASS [PASS] | PASS [PASS] | yes |
| flex-rigid power % (pp) | -3.082 | -2.735 | -0.3475; -0.348 | -0.3213; -0.321 | -0.026 pp | -2.726 | RED [RED] | PASS [RED] | no |
| flex-rigid torque % (pp) | -3.082 | -2.735 | -0.3475; -0.348 | -0.3213; -0.321 | -0.026 pp | -2.717 | RED [RED] | PASS [RED] | no |
| flex-rigid thrust % (pp) | -10.590 | -10.157 | -0.4328; -0.433 | -0.4213; -0.421 | -0.011 pp | -11.780 | RED [RED] | RED [RED] | no |
| tip flap m, axis read z 117 (|.|) | 14.0877 | 14.1910 | -0.1033; -0.728 % | -0.0973; -0.686 % | -0.042 % | 15.0352 | RED | RED | yes |
| tip edge m, axis read z 117 (|.|) | 1.4223 | 1.4345 | -0.0122; -0.848 % | -0.0115; -0.799 % | -0.049 % | 1.5665 | RED | RED | yes |
| tip flap m, tip node csv (|.|) | 13.9929 | 14.0954 | -0.1025; -0.727 % | -0.0968; -0.687 % | -0.040 % | 15.0352 | RED [PASS] | RED [PASS] | yes |
| tip edge m, tip node csv (|.|) | 1.4271 | 1.4394 | -0.0122; -0.850 % | -0.0116; -0.804 % | -0.046 % | 1.5665 | RED [RED] | RED [RED] | yes |
| twist 0.6 R production deg | -0.3872 | -0.3788 | -0.0083; -2.201 % | -0.0078; -2.042 % | -0.158 % | -0.9086 | RED | RED | no |
| twist 0.6 R rigid-slab deg | -0.4320 | -0.4228 | -0.0092; -2.172 % | -0.0086; -2.032 % | -0.140 % | -0.9086 | RED | RED | no |
| twist 0.8 R production deg | -2.1812 | -2.1444 | -0.0368; -1.716 % | -0.0358; -1.666 % | -0.050 % | -2.4085 | RED | RED | no |
| twist 0.8 R rigid-slab deg | -2.4067 | -2.3617 | -0.0450; -1.905 % | -0.0438; -1.855 % | -0.050 % | -2.4085 | PASS | PASS | no |
| twist 0.95 R production deg | -4.3071 | -4.2702 | -0.0369; -0.864 % | -0.0444; -1.041 % | +0.176 % | -3.6716 | RED | RED | yes |
| twist 0.95 R rigid-slab deg | -5.3949 | -5.0172 | -0.3776; -7.527 % | -0.3764; -7.499 % | -0.028 % | -3.6716 | RED | RED | no |

Reading: convention here is true minus false, % of |key false|; L69 printed reference minus deformed as % of deformed (+0.69 / +0.87 %); the same two 1e-4 runs recomputed here give -0.686 % (tip flap, axis read) / -0.799 % (edge), the same effect in the other sign and base.
- **The 1e-4 single-pair effect is reproduced at 1e-6.** Tip flap -0.728 % (1e-4: -0.686 %), tip edge -0.848 % (-0.799 %), power / torque -0.357 % (-0.330 %), thrust -0.482 % (-0.469 %), flex-minus-rigid power / torque -0.348 pp (-0.321 pp), thrust -0.433 pp (-0.421 pp), twist production 0.6 / 0.8 / 0.95 R -2.20 / -1.72 / -0.86 % (-2.04 / -1.67 / -1.04 %). The change of the effect between the limits is <= 0.05 % on means and tip displacements, <= 0.027 pp on the deltas, <= 0.18 % on twist. Sampling spread of the snapshot reads (`tight60_{true,false}_spread.json`): tip flap 0.0018 / 0.0019 m, twist 0.6/0.8/0.95 R 0.0006 / 0.0015 / 0.0023-0.0024 deg, far below the key effect (0.103 m, 0.008-0.04 deg).
- Individual runs moved by the limit (1e-6 minus 1e-4): key true flap +0.011 %, power delta +0.0065 pp; key false flap +0.053 %, power delta +0.033 pp (+1.2 % of that delta). The two single 1e-4 runs were therefore close to the converged values, in the sense of this limit only.
- Against the S6 mesh band as a criterion only: the key difference is outside 1 % / 0.2 pp for the three deltas (0.35-0.43 pp) and for twist 0.6, 0.8 R (production and rigid-slab) and 0.95 R rigid-slab; inside for means, tip flap/edge and production twist 0.95 R (0.86 %).

## S5 verdict (the tool's, `tools/l5tw_t5f_report.py` unchanged, band 5 %, nothing widened; ours vs OpenFAST SONATA [deck]; `tight60_{true,false}_report.{md,json}`)
| quantity | key true | key false |
|---|---|---|
| power / torque mean (+0.21 % true, +0.57 % false vs SONATA) | PASS [PASS] | PASS [PASS] |
| thrust mean (+1.88 % / +2.37 %) | PASS [PASS] | PASS [PASS] |
| flex-minus-rigid power / torque (-3.082 vs -2.726 pp, +13.1 % rel; false -2.735 pp, +0.32 % rel) | RED [RED] | **PASS** [RED] |
| flex-minus-rigid thrust (-10.590 pp true, -10.157 pp false vs -11.780; -10.1 % / -13.8 % rel) | RED [RED] | RED [RED] |
| tip flap axis read (-6.30 % true, -5.62 % false) | RED | RED |
| tip edge axis read | RED | RED |
| twist 0.6 R production (-57.4 % / -58.3 %), 0.8 R production, 0.95 R production (+17.3 % / +16.3 %) | RED | RED |
| twist 0.8 R rigid-slab | PASS (T23: coincidence of two opposite errors, not agreement) | PASS (same) |
So S5 stays RED overall for both keys (same cells as T23 / L69). The single verdict that depends on the key is the flex-minus-rigid power / torque delta: PASS with K_G on reference coordinates, RED with K_G on deformed coordinates, at 1e-6 as at 1e-4 (L69: +1.5 / +1.9 % rel vs +13.3 / +13.7 %). The thrust delta moves the other way (further from -11.78 with key false).

## Null / negative results and what is NOT established
- Key effect is real and stable at 1e-6, but **which key is right is not established**: key false matches SONATA better on the power / torque delta (0.3 % rel) and worse on the thrust delta (-13.8 % vs -10.1 % rel); neither is an independent reference for K_G(u) physics, and agreement with one OpenFAST/SONATA cell is not evidence (physics discipline 2, 8). No default change is justified by this measurement alone; the T21 decision stays the user's.
- Mechanism not tested: why one deflection-triggered rebuild with ||K_G||_F -0.15 % moves tip flap -0.73 % and the power delta 0.35 pp is not explained here (no K_G / eigenvalue diagnostic was run).
- 1e-6 is not shown converged (no 1e-8 run); only one pair (no repeats), so no noise floor at 1e-6 beyond the 1e-4 / 1e-6 agreement above and the two 5 s true runs of L79 (2.5e-7).
- One mesh (N20), one operating point (rated), 60 s, tower and wake off; the key pair at N30 was not run; the one-way N15 blow-up of T18 r1 (4th rebuild, step 2175) is not reproduced or excluded by two runs with a single rebuild at step 663.
- Cost: 5:41 on two nodes vs 4:30 on one node (one sample each, different node counts; iterations per window mean 5.687 vs 5.715); no cost is attributed to the rebuild.
- The 1e-4 true run 11778983 used the T20 snapshot, the other three the T22 snapshot (L69 twin check: default resolution of the velocity keys only, by reading the diff, not by a repeat run).
- The L69 open item (a), early divergence from window 11: at 1e-6 the keys agree to 3.6e-5 per window before step 663, consistent with the L79 conclusion that it was 1e-4 coupling-convergence scatter, not the key; L69 open item (b) is answered as a measurement, not an explanation.
- Zhou, N20-N30 band of the key effect, AeroDyn re-runs: not measured.

## Files and reproduction (repo root; no earlier T24 file touched)
| file | what |
|---|---|
| `tight60_read.sbatch` | copy of `scripts/slurm/l5_t24_cross.sbatch` with outputs renamed; STEP core / cross / spread / report, KEY true / false, RUN=<run dir>; SLURM core 11780633 / 11780639, cross 11780641 / 11780653, report 11780663 / 11780665, spread 11780667 / 11780670 (sequana_cpu_dev, one at a time: AssocMaxSubmitJobLimit) |
| `tight60_{true,false}_means.npz`, `_cross.json`, `_spread.json`, `_report.{md,json}`, `tight60_t60_*.out` | `tools/l5tw_t5f_core.py`, `l5tw_t5f_cross.py`, `logs/l5_twoway/t23/sampling_spread.py`, `l5tw_t5f_report.py` (all unchanged) on each run |
| `tight60_compare.py`, `tight60_table.md` | table of the pair against the 1e-4 pair (copy of compare.py logic) |
| `tight60_measure.py`, `tight60_measure.out` | config assertion, NaN counts, iterations, K_G lines, growth proxy, time history |
| `tight60_growth.{md,json}`, `tight60_health.json`, `tight60_cost.json` | `t18/analyze.py`, `health.py`, `cost.py` unchanged on both runs |
Commands: `scripts/aeroenv.sh python -I logs/l5_twoway/t24/tight60_measure.py <true run> <false run> > tight60_measure.out`; `... tight60_compare.py`; `sbatch --partition=sequana_cpu_dev --job-name=t60_<step>_<key> --export=ALL,STEP=<step>,KEY=<key>,RUN=<run dir> logs/l5_twoway/t24/tight60_read.sbatch`.
