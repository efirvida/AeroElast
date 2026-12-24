# T118 / T114 Step B: result of the read (2026-12-24)

**Under addendum 2 both coupled runs pass G-H and every other gate, and TG1-TG7 are read.** On the N30 values, the five absolute rows (TG1, TG2, TG3, TG6, TG7) PASS against both references. The two delta rows (TG4, TG5) are RESOLVED GAPs against both. All seven pass the N20-N30 mesh gate.

Three limits on that summary:
- **TG3's PASS is fragile**: it depends on the verdict strip (section 5).
- **TG2 and TG3 pass against the paper only through the floor-widened band.** With the plain 5 % band they are RED (-10.1 % and -10.0 %).
- **The literal G-H verdict is FAIL in both runs.** It is kept on record as superseded by the user's adoption of addendum 2 (2026-12-24, "si"), which was not blind to the growth values.

Hashes: `STEP_B_PRESET.md` (39b8a3bd...), `step_b/ADDENDUM1_PROPOSED.md` (cb860fb6...) and `step_b/ADDENDUM2.md` (36d8ebc1..., 2026-12-24T11:15:28-03:00, before `rows` ran) all check OK. `tools/l5tw_t118_read.py` equals `step_b/final_sha256.txt` (18a8ac88...).
Mesh: `GmshBladeMesh`, chord-scaled, `chord_divisions` 20 (N20, job 11797715) and 30 (N30, job 11797716), other arguments as in the pre-set header; no environment override. Convergence evidence is this pair only; N30 itself is not shown converged.

## 1. Gates per run

| gate | N20 (11797715) | N30 (11797716) |
|---|---|---|
| job COMPLETED 0:0 | PASS (3:40:45) | PASS (7:51:16) |
| G-P1 proof and case diff (checked by hand) | PASS | PASS |
| G-P2 run case sha256 = committed cases (by hand) | PASS | PASS |
| G-P3 pre-set hash and `.so` md5 in the job log (by hand) | PASS | PASS |
| G-P4 6.45 rpm, 9 m/s (max TSR relative error) | PASS (5.9e-8) | PASS (5.8e-8) |
| G-P5 gravity active (tool) | PASS | PASS |
| G-P5 once per revolution (by hand: 2P / 1P; fit residual / 1P) | 2.3e-3; 2.6e-6 | 2.3e-3; 2.6e-6 |
| G-P6 eight snapshots 41.94 ... 58.25 s | PASS | PASS |
| **G-H health, addendum 2 (in force)** | **PASS** | **PASS** |
| - growth of max abs(U), last / previous whole revolution (limit 1.001) | 1.0000000 | 1.0000008 |
| G-H health, literal (superseded, kept on record) | FAIL: NOT HEALTHY | FAIL: NOT HEALTHY |
| - windows / converged / non-finite | 6000 / 6000 / 0 | 6000 / 6000 / 0 |
| - mean iterations / reference (limit 1.5) | 0.961 | 1.018 |
| - literal growth, last 5 s / previous 5 s (limit 1.001; superseded) | 1.001417, FAIL | 1.001476, FAIL |
| - drift, last vs previous revolution (limit 1e-4): power / thrust / torque | 1.8e-5 / 2.4e-5 / 4.2e-5 | 5.7e-7 / 2.0e-5 / 3.3e-5 |
| - tip-flap drift (named by the pre-set, not evaluated by the tool) | 5.9e-05 | 5.1e-05 |
| G-R root failures in (22.79, 60] s | recorded, none converged | recorded, none converged |
| G-N flexible nodal vs csv: torque / thrust (limits 5e-4 / 1e-6) | PASS (1.1e-7 / 8.8e-8) | PASS (6.7e-8 / 8.7e-8) |
| G-S sampling: flap (limit 0.0556 m) / edge (limit 0.00555 m) | PASS (0.0013 / 0.0019) | PASS (0.0012 / 0.0019) |
| G-X mesh identity with the rigid twin | PASS | PASS |

Rigid twins (`rigid_n20.json`, `rigid_n30.json`): no failed gates.

## 2. Why the literal growth check fails (the basis of addendum 2)

`step_b/read/growth_diagnostic.{py,out}`, on the column the gate uses (`Max Disp [m]`):

| | N20 | N30 | reference 11790528 (rated, no gravity) |
|---|---:|---:|---:|
| 5 s window in revolutions | 0.537 | 0.537 | 0.630 |
| gate measure at end time 60 s | 1.00142 | 1.00148 | 0.99987 |
| same measure, end time swept 50-60 s | 0.953 ... 1.036 | 0.953 ... 1.036 | 0.995 ... 1.005 |
| **max over a whole revolution, last / previous** | **1.0000000** | **1.0000008** | 1.0000028 |
| the two earlier such ratios | 1.0000373, 0.9999603 | 0.9999992, 0.9999976 | 0.9999958, 1.0000021 |
| peak-to-peak / mean of max abs(U), last revolution | 0.119 | 0.119 | 0.019 |
| peak-to-peak, last / previous revolution | 0.999935 | 0.999993 | 1.000151 |

The two adjacent 5 s windows cover different halves of the revolution, and the 1P ripple is about 12 % of the mean, so the ratio depends on the end time. Even the healthy reference exceeds 1.001 at some end times (1.00455 at 56 s). The limit was carried over from the rated case without gravity (T51) and the pre-set did not adapt it to this point: an error of the pre-set, of the same kind as S4.

A 90 s run is the pre-set's response to a DRIFT failure; drift passes. With this measure, a longer run would pass or fail by its end time.

Addendum 2 (user decision, 2026-12-24) therefore replaces the 5 s windows by whole revolutions, limit unchanged.

## 3. Rows TG1-TG7 (`step_b/read/verdicts.{md,json}`; verdict on N30)

| row | N20 | N30 | mesh gate | OpenFAST 0R | gap; band; class | paper BEM (unverified) | gap; band; class | acceptance class |
|---|---:|---:|---|---:|---|---:|---|---|
| TG1 tip flap [m] | 11.5132 | 11.4880 | OK (+0.22 %) | 11.1211 | +0.3669 (+3.3 %); 0.5561; PASS | 11.76 | -0.2720 (-2.3 %); 1.8783; PASS | **PASS** |
| TG2 tip edge [m] | -1.1227 | -1.1234 | OK (+0.07 %) | -1.1101 | -0.0133 (-1.2 %); 0.0555; PASS | -1.02 | -0.1034 (-10.1 %); 0.3107; PASS (**RED at 5 %**) | **PASS** |
| TG3 tip torsion [deg] | -3.1353 | -3.1141 | OK (-0.68 %) | -3.1868 | +0.0728 (+2.3 %); 0.1593; PASS | -2.83 | -0.2841 (-10.0 %); 0.4093; PASS (**RED at 5 %**) | **PASS** (fragile, section 5) |
| TG4 delta CT, N1 [pp] | -10.1906 | -10.1857 | OK (-0.005 pp) | -9.6498 | **-0.536**; 0.2; RESOLVED GAP | -8.9552 | **-1.231**; 0.2; RESOLVED GAP | **RESOLVED GAP** (both) |
| TG5 delta CP, N1 [pp] | -3.9403 | -3.9217 | OK (-0.019 pp) | -2.1364 | **-1.785**; 0.2; RESOLVED GAP | -1.8443 | **-2.077**; 0.21; RESOLVED GAP | **RESOLVED GAP** (both) |
| TG6 rigid CT | 0.807117 | 0.807116 | OK (3.7e-5 %) | 0.805477 | +0.0016 (+0.2 %); 0.0403; PASS | 0.804 | +0.0031 (+0.4 %); 0.0973; PASS | **PASS** |
| TG7 rigid CP | 0.485675 | 0.485706 | OK (-0.006 %) | 0.487385 | -0.0017 (-0.3 %); 0.0244; PASS | 0.488 | -0.0023 (-0.5 %); 0.0244; PASS | **PASS** |

Beside the verdict: against the paper's floor-widened resolutions (1.970 / 5.239 pp), TG4 and TG5 are NOT RESOLVED. That is a weak test (the floors come from inputs the paper does not state) and not the class. Flexible CT / CP (N1): 0.72491 / 0.46666 (N30), 0.72487 / 0.46654 (N20); 0R 0.72775 / 0.47697.

## 4. Decomposition of TG4 / TG5: N1 = dimensional + area term [pp of rigid]

| | TG4 N20 | TG4 N30 | TG4 0R | TG4 gap (N30) | TG5 N20 | TG5 N30 | TG5 0R | TG5 gap (N30) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| dimensional (diagnostic) | -7.8734 | -7.8743 | -8.7033 | **+0.829** | -1.4618 | -1.4490 | -1.1113 | **-0.338** |
| area term | -2.3172 | -2.3115 | -0.9464 | **-1.365** | -2.4785 | -2.4727 | -1.0251 | **-1.448** |
| **N1 (verdict)** | -10.1906 | -10.1857 | -9.6498 | **-0.536** | -3.9403 | -3.9217 | -2.1364 | **-1.785** |
| CCBlade integral (diagnostic) | -7.2659 | -7.2644 | - | - | -0.9063 | -0.8937 | - | - |

- **The dimensional deltas are also RESOLVED GAPs against 0R** (+0.829 and -0.338 pp), so the area term alone does not explain either row.
- **TG4: the two parts have opposite signs and partly cancel.** The N1 gap (-0.536) understates both the load difference (+0.829: our blade loses less thrust) and the area difference (-1.365).
- **TG5: both parts have the same sign**; the area term is about 81 % of the gap.
- **Area:** flexible / rigid is 1.025736 (N30), 1.025802 (N20), against about 1.0102 in OpenFAST. By arithmetic, our `r_max` grows about 1.54 m, close to the sum of the axis point's outward axial displacement (+0.736 m, times cos 4 deg) and the flap projected through the cone (11.49 sin 4 deg = 0.80 m). OpenFAST has the cone part too; the outward axial part is the linear-shell property of L180.
- **Nodal vs CCBlade integral:** they differ by 0.61 pp (CT) and 0.56 pp (CP) on N30.

The read does not assign a cause status (pre-set section 5).

## 5. TG3: a PASS that depends on the station

Our ring twist near the tip, mean over the averaging window (`step_b/read/summary.out`):

| r [m] | 113.81 | 116.19 | 118.58 | 119.22 | 119.80 | 120.39 | **120.97 (verdict)** |
|---|---:|---:|---:|---:|---:|---:|---:|
| N20 [deg] | -3.090 | -3.300 | -2.525 | -2.904 | -2.709 | -2.829 | **-3.135** |
| N30 [deg] | -3.045 | -3.293 | -3.059 | -2.817 | -2.657 | -2.778 | **-3.114** |

- The profile is not smooth: it varies by 0.64 deg (N30) and 0.78 deg (N20) over these strips, 4 to 5 times the 0R band (0.1593 deg). The strips at 119.22-120.39 m would be outside that band on both meshes.
- The strip at 118.58 m moves by 0.53 deg between N20 and N30 (17 %), so the mesh gate at the last strip does not show that the tip region is converged.
- Beside it: 0.95 R -3.188 / -3.161 deg (N20 / N30, 0.9 % apart); 0.8 R -1.669 / -1.574 deg (6 % apart, outside 1 %). No 0R value at these stations was read here, so they have no gap.

The class stays PASS, because the pre-set fixed the last strip before any value existed. **It should not be cited as evidence that the tip twist agrees.**

## 6. Predictions against what came out (N30)

| prediction (pre-set section 10) | outcome |
|---|---|
| TG1 11.53 +- 0.30 m, PASS vs 0R | Held (11.488) |
| TG2 -1.10 +- 0.06 m, PASS vs 0R | Held (-1.123) |
| TG3 RED vs both, -3.6 .. -4.2 deg | **Contradicted**: -3.114, PASS vs both (RED vs the paper at 5 % only) |
| TG3 0.95 R about -3.59 deg | **Missed**: -3.161 |
| TG3 outside the mesh gate | **Contradicted**: 0.68 % (but see section 5) |
| TG4 dimensional gap to 0R +1.3 pp, size in [0.6, 2.0] | Held in range (+0.829) |
| TG5 dimensional gap to 0R -0.5 pp, size in [0.1, 1.2] | Held in range (-0.338) |
| TG4 / TG5 N1: RESOLVED GAP vs 0R | Held (-0.536 / -1.785) |
| TG6 / TG7 PASS, within 2 % of 0R | Held |
| Mesh gate passes on the other rows | Held |
| HEALTHY | **Contradicted literally** (growth); passes under addendum 2 |

## 7. Surprises and disclosures

1. TG3 passes against the prediction, and the pass is fragile (section 5).
2. The area term is larger than expected: -2.3 / -2.5 pp, against "roughly -1 to -2 pp" in STATUS section 7.
3. **N20 has one non-converged root failure inside the read window**: t = 56.53 s, sub-iteration 2, strip 49, `Converged = 0`. G-R counts converged rows only, so it does not fail. N30 has none after 1.19 s. Totals: 506 rows / 50 converged (N20), 546 / 50 (N30).
4. N20 took 3:40 h against the expected 5:15-5:29 h.
5. The gate tool does not evaluate two things the pre-set names: tip-flap drift and the once-per-revolution gravity content. Both were checked by hand (section 1).
6. **What had been seen before addendum 2:** the growth and drift ratios, and `tip_rev_flap` (11.4355 m N20, 11.4085 m N30). No TG1-TG5 value.
7. `omega x torque` differs from the csv's rotor-equivalent power by 6e-5 (recorded, no pre-set limit).

## 8. What stays ASSUMED (STATUS section 7)

- The paper's numbers and frame (unverified read), and that its normalisation is OpenFAST's (N1).
- Our axis-point and outermost-strip reads equal BeamDyn's tip node and tip rotation. Section 5 makes the second one weak.
- The tilted gravity vector in the Rust loop: sign shown only by the smoke, phase origin not shown, no parked check on the real blade; 9.81 vs 9.80665.
- Hub radius 3.97 m vs the paper's 3 m; pitch 0, density and tower as in Step A.
- `r_max` from surface nodes vs axis nodes (3e-4 in area, 0.03 pp).
- K_G without the gravity modulation; the nonlinear BeamDyn term at this point; OpenFAST v5.0.0 vs v3.5.0.

Settling at 60 s, assumed before, is now supported by the revolution-to-revolution drifts (all <= 6e-5).

## 9. Files

- `step_b/ADDENDUM2.md`, `addendum2_sha256.txt`, `addendum2_time.txt`.
- `step_b/read/`: `gates_n{20,30}.out`, `n{20,30}/gates/` (literal verdicts, not regenerated), `n{20,30}/rows.json`, `rows_n{20,30}.out`, `verdicts.{json,md}`, `compare.out`, `growth_diagnostic.{py,out}`, `tipflap_drift.{py,out}`, `summary.{py,out}`.

No tool, band, gate constant, pre-set, addendum 1, source or spec file was changed; nothing was committed or submitted.
