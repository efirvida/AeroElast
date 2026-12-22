# L5 T101 ADDENDUM 1 (written 2026-12-22 after the stored arithmetic (`arith.out`, `arith.md`, `arith.json`) and BEFORE the BeamDyn job; sha256 in `addendum1_sha256.txt`)

The README (`preset_sha256.txt`) is not edited. This addendum (1) records the stored-arithmetic results against the README's predictions, misses included, (2) fixes the classification thresholds that follow from them, (3) states the job and its stop rules, and (4) declares what the numbers cannot carry.

## 1. Stored arithmetic against the README (`logs/l5_twoway/t101/arith.md`, N20 unless said; tool `tools/l5tw_t101_budget.py arith`, 15 tests green after RED `tests_red.out`)

| id | README | observed | verdict |
|---|---|---|---|
| S-a identity of the budget | closes to <= 1e-3 | row-definition closure -0.00041 / -0.00086 / **-0.00224** deg at 0.6 / 0.8 / 0.95 R (T98's strip interpolation of the ring read against T93's row definition, as T93 notes: 0.002) | MISS at 0.95 R by 0.0012 (the tool's own stop limit was 3e-3); the closure is shown beside, not folded into a term |
| S-b C4 | passes <= 0.05, 3 stations, 2 meshes | spread box_skin vs T33 box 0.0053 / 0.0033 / 0.0182 (N20), 0.0057 / 0.0041 / 0.0114 (N30) | HIT |
| S-b C5 | box_skin passes, ring fails by > 0.05 | box_skin excess -0.0159 (0.8 R), +0.0219 (0.95 R), pass; ring -0.3150, -0.9665, fail (read effect -0.5607 / -1.4372 against the mechanical -0.2456 / -0.4707) | HIT (the ring numbers were partly seen) |
| S-c shell preload effect (box read, K_eff - K, aero alone) | 0.6 R +0.10 .. +0.25; 0.8 R +0.15 .. +0.50; 0.95 R +0.15 .. +0.70; |N20 - N30| <= 0.05 | N20 +0.2161 / +0.4538 / +0.5852; N30 +0.2159 / +0.4546 / +0.5849 | HIT x4 (ring read: N20 +0.215 / +0.401 / +0.310, N30 +0.215 / +0.384 / +0.274, ring moves 0.018 / 0.036 N20 - N30) |
| S-d ratios | "reproduces the SEEN ratios (0.7 / 0.7 / 0.4 / 0.15 / 0.11) within 0.02" | 0.875 / 0.919 / 0.478 / 0.170 / 0.123 | **MISS**: the seen numbers were mental arithmetic on BeamDyn's whole shear state; the tool uses the K16 / K26 effect (full minus no-K) as the beam's local coupling, the quantity the ratio is meant to be taken against; the tool's value stands, the README's "seen" ratios are withdrawn |
| S-d implied offset difference | 0.4-0.6 R about +0.06 m; outboard of 0.7 R below +0.03 m | +0.0763 (0.4-0.5), +0.0925 (0.5-0.6), +0.0729 (0.6-0.7), +0.0315 (0.7-0.8), +0.0160 (0.8-0.95) m | MISS (0.4-0.6 R larger), MISS by 0.0015 (0.7-0.8 R), HIT (0.8-0.95 R); T100's total chain at 0.5-0.6 R was +0.079 m (tip-load test, not the production loads) |

What the S-d numbers mean (D, assumption: the shell and the beam see the same shear force and the same torsional stiffness per segment, so the increment ratio is the missing share of the beam's K16 / K26 coupling): the offset difference that builds the pair is +0.07 .. +0.09 m up to 0.7 R and falls to +0.03 / +0.016 m in 0.7-0.8 / 0.8-0.95 R. Of the pair +0.693 at 0.95 R, +0.487 is built inboard of 0.7 R and +0.203 outboard of it.

## 2. Thresholds that follow (derived from stored numbers, before the job; no BeamDyn preload number exists yet)

`T_pair` (box_skin, rigid rings, N20) = +0.3575 / +0.5928 / +0.6926 deg at 0.6 / 0.8 / 0.95 R; the shell's preload effect `Dpre_shell` (S-c, free shell, box read) = +0.2161 / +0.4538 / +0.5852. With `Dpre_BD` = BeamDyn's preload effect (J1'), README 2.2 gives `P_pre = Dpre_shell - Dpre_BD` and `P_rest = T_pair - P_pre`:

| r/R | eps (ring row) | `P_rest` = | `P_rest` attributed (|P_rest| <= eps) iff `Dpre_BD` in | G prior on `Dpre_BD` |
|---|---|---|---|---|
| 0.6 | 0.0225 | +0.1414 + Dpre_BD | [-0.164, -0.119] | [-0.05, +0.10] (README) |
| 0.8 | 0.1288 | +0.1390 + Dpre_BD | **[-0.268, -0.010]** | [-0.10, +0.20] |
| 0.95 | 0.2014 | +0.1074 + Dpre_BD | **[-0.309, +0.094]** | [-0.15, +0.30] |

Consequences, fixed now: **W3 is EXPLAINED iff `Dpre_BD`(0.95 R) <= +0.094** (all other material terms are attributed by README 2.2: `T_read`, `T_dist` by T98's rigid rings, `T_nl` by BeamDyn nl - lin); **W2 is EXPLAINED iff `Dpre_BD`(0.8 R) <= -0.010**; otherwise PARTLY with `T_pair` unattributed (and `P_rest` as the named remainder). Updated prior (G, replacing README 2.4 which was written before S-c): W3 EXPLAINED 50 %, PARTLY 50 %; W2 EXPLAINED 25 %, PARTLY 75 %. A class of EXPLAINED here means "every material term has a measured cause and the remainder is inside eps", and eps(W3) = 0.2014 is the T82 reference floor (style-2 blade, carried until J2): at 0.95 R that is a coarse resolution (the whole `P_rest` window is 0.4 deg wide) and the report says so next to the class.

N30 budget (README section 3, J1): `T_read`, `ring - box` at N30 are stored (T83: -0.171 at 0.8 R, -0.928 at 0.95 R); `T_nl`, `T_clo`, `BDlin` at N30 come from J1; `T_dist` and `T_pair` at N30 are NOT measured, only their sum `box_A - BDlin` (box read of the stored N30 field minus BDlin(N30 loads)).

## 3. The job (README 5; cost from T82: 15 variants x 3 BeamDyn runs = 99 s; T92 / T96 BeamDyn jobs 0:24-1:20 on 4 tasks)

`sbatch --wait --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t101_bd scripts/slurm/l5_t101_bd.sbatch` (sha256 of the script and of `tools/l5tw_t101_bd.py` in `submit_hashes.txt` at submission). Step 1 `fields`: N20 loads at 7.56 rpm = the CONTROL (the unchanged chain on the 0R blade must reproduce `t92/bd_R.json` to 1e-6 relative at three stations x four quantities x lin / nl; a failure stops the job before anything else), N30 loads at 7.56 rpm, N20 and N30 loads with the rotor stopped (`omega 0`, cone kept; `twist_p1.run_case` supports it, T-C2b of the old tools); 12 BeamDyn runs; estimated 1-3 min. Step 2 `floor`: V0, O14, O14R4, R4, R8, G2, G3, G4 of T82 on the 0R blade with its gates G-D1 / G-D2 against `bd_R.json` (the stored reference of G-D2 replaced, nothing else); 8 variants x 3 runs; estimated 1-2 min. Total estimated 3-6 min; one blocking `--wait`. Predictions: README section 4 (J1, J1', J2) and the thresholds above. Added here:
* J1: `nl_term` (BDlin - BDnl) at N30 minus N20 within +-0.03 at 0.8 and 0.95 R (README: BDlin and BDnl within 0.02 each). The 236 strip rows of the two fields differ by up to 1905 N/m in a row (27 % of the largest) although the resultant force differs by 0.05 % (741.40 / 741.04 kN): the strip binning differs between the meshes; this is the reason the prediction is written with an interval, not an equality.
* J2: the largest |variant - V0| of W2 on 0R within 0.03 of the style-2 value of `logs/l5_twoway/t82/table.json` (to be read after the job), W3 within 0.03 of 0.2014; and the V0 of the 0R floor run reproduces `bd_R.json` (gate).
* Stop rules of README 4 stand; no job is repeated to obtain another value.

## 4. What these numbers cannot carry (declared before they exist)

* `P_pre` mixes the free shell's preload effect (S-c, stored `a` / `k` fields under the production strip loads, 0.5-0.7 % more load than the coupled runs) with `T_pair`, which is defined on the rigid-ring shell: the product of the preload and the distortion is in `P_rest`, not measured. The BeamDyn loads are the t64 rows. Both are reasons for a 0.02-0.03 deg margin that the thresholds above do not carry; a result inside 0.03 deg of a threshold is reported as "within the margin", not as a class by itself.
* `Dpre_BD` is the preload sensitivity of BeamDyn's tangent about the rotating state of a 6x6 beam with a rigid section; a value near zero does not show that the physical preload effect is absent from the real blade, only from BeamDyn.
* One mesh pair (N20 / N30), one SONATA 0R build per station, one BeamDyn discretisation (J2 tests it), the rigid-ring operator at N20 only.
