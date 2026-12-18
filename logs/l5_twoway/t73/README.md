# L5 T73 (S5, S11; T68 follow-up; user request "entonces porque no estamos corriendo todo"): the effect of each RED row's OWN gap on D1-D3 and on rotor power / torque / thrust

Closure rule (thesis plan S3, odd/tasks/thesis-validation-plan.md): every red is reported with its cause and, where it can move the thesis quantity, with its measured effect on rotor torque and power.
This task measures that effect for F1, E1, W1, W2, W3 SEPARATELY on the corrected projector (until now only the whole twist had a measurement on it: L178 (f)).

STATUS: sections 1-6 (PRE-SET) are written BEFORE the job is submitted and before any number of this task exists; sections 7 onward (results) are appended and never edit 1-6.
ONE mesh throughout: nothing here is shown converged. No Spec, band, tolerance, anchor, store row, registry or known-red file is touched; nothing under `src/` or `tests/` edited; NOT committed.
Hard rules observed: no existing `scripts/slurm/*.sbatch` edited (this task's job is the new `scripts/slurm/l5_t73_bands.sbatch`, a copy of the T68 instrument job); no N15 / N30 / Zhou result opened
(`$SCRATCH/l5_twoway/t69|t70|t71`, `logs/l5_twoway/t69|t70|t71`), nor any product of the jobs 11791945 / 11792236 / 11792251.

## 1. Configuration (stated before use; AGENTS physics discipline 9)

* ours: run `$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528` (S5 table production run, corrected projector of 30b9324c, N20 chord-scaled merged mesh, 60 s, HEALTHY, L175 b); the mesh is the run's, no new mesh,
  no sizing argument is set or overridden by this task. The mean field is `logs/l5_twoway/t64/long/means.npz` (four snapshots 54 / 56 / 58 / 60 s), the production participant of the run's own `case/fluid.yaml`, code = the snapshot
  `$SCRATCH/tmp/l5_t64/snap60/src` (the import proof is printed by the job and by the tool, exit 5 otherwise).
* the instrument is T68's B3 (`tools/l5tw_t68_instrument.py`, L178 f): the mean field fixed at 24 azimuths of 15 deg, rotor value = 3 x the single-blade mean, D = 100 (flexible - rigid) / rigid against the rigid twin of the SAME job.
  The tool of this task (`tools/l5tw_t73_bands.py`) is a copy of its job function with the band masks and the CCBlade column added (T68's tool is not editable here); the pure helpers `rigid_increment`, `bd_to_mesh`, `interp_table`,
  `gate_increment`, `variant_deltas` are imported from it, not copied.
* the reference field swapped in: the q0 carrier `carrier_fo` of `logs/l5_twoway/t68/of_sets.json` (`2 q(DT 0.00125) - q(DT 0.0025)`, T44's first-order rule; the one T68 used for every spanwise statement against q0). The stored set is not run.
* both definitions: NODAL resultants at X + U (the reported D1-D3, L169 b) and CCBlade's rotor integral (`res.power` / `res.torque` / `res.thrust` of the participant's BEM result, mean over the 24 azimuths; the diagnostic).
* the OpenFAST gap to be closed per row is the S5 gap of the coupled run (T65 table, `logs/l5_twoway/t65/table.json`, against the q0 value of `logs/l5_twoway/t64/long/rebase/table.json`): D1 nodal -0.3745 pp, D2 -0.3737, D3 +1.0121; CCBlade D1 / D2 +0.1977, D3 +1.494 (computed by the tool, quoted from `table.json` in the results). The replay's own gap (V0 against q0: -0.3956 / +1.0202, L178 f) differs by the replay closure (-0.021 / +0.008 pp); the share uses the S5 gap and the tool reports the replay gap next to it.

## 2. Variants (each = V0, our field, with ONE field replaced by the reference's; nothing else changes)

| variant | field swapped | where |
|---|---|---|
| `flap` (row F1) | flap profile of the carrier, as a translation of each section (T68 V2) | whole span |
| `edge` (row E1) | edge profile (T68 V3) | whole span |
| `twist_whole` | section rotation, so that what the BEM RECEIVES equals OpenFAST's `RDzr` at the strip (T68 V1, with the measured ring-estimator gain and the residual correction of T68 run 5) | every strip with a ring read |
| `twist_inboard`, `twist_W1`, `twist_W2`, `twist_W3` | the same, but only at the strips of the band; at every other strip the BEM keeps receiving OUR twist (target = ours) | band |

The axial variant of T68 (V4) is not run: no S5 row is an axial row. The all-fields variant V5 is not run.

## 3. The bands (fixed now)

Radius r/R with r the hub-datum strip radius of the participant (`_ref_r`), R = 120.97 m; 53 strips. Rule: the edges are the MIDPOINTS between the three stations of the S5 rows (0.6, 0.8, 0.95 R), the lower edge of W1 is symmetric about 0.6 R
and the span inboard of it is the fourth band; half-open `[a, b)`, the last band closed at the tip, a strip on an edge belongs to the outer band (`tools/l5tw_t73_bands.py` `BAND_EDGES`, tested):

| band | r/R | station | why |
|---|---|---|---|
| inboard | [0.0328, 0.5) | - | the remainder: no S5 row; closes the partition |
| W1 | [0.5, 0.7) | 0.6 R | edges: 0.7 = (0.6 + 0.8) / 2; 0.5 = 0.6 - (0.7 - 0.6), symmetric about its station |
| W2 | [0.7, 0.875) | 0.8 R | edges: 0.7 and 0.875 = (0.8 + 0.95) / 2 |
| W3 | [0.875, 1.0] | 0.95 R | lower edge 0.875 = (0.8 + 0.95) / 2; up to the tip. The request's "0.95 R to the tip" cannot be read as [0.95, 1] if the bands must partition the span; the band that contains 0.95 R and runs to the tip is W3 |

The masks partition the strips (each strip in exactly one band), so the four band increments of the twist add up to the whole-twist increment EXACTLY at the input; what the additivity gate (4) measures is the BEM (and the ring-estimator coupling), not the field.
What was already seen when these edges were written down: see section 5. The edges were derived from the stations by the rule above and were not moved afterwards.

## 4. Gates and their limits (fixed now; a failed gate is reported failed and withdraws what it guards, nothing is retuned)

* G-T73a REPLAY CLOSURE (T68 G-B3a limits, both definitions): V0 reproduces the run's own flexible rotor values (T65 table: nodal = `rotor_performance.csv`, CCBlade = `bem_report.csv`, last revolution) within 0.2 % in power / torque / thrust and D1-D3 within 0.2 pp.
* G-T73c RIGID TWIN (T68 G-B3c limit): the rigid twin of the job equals T65's rigid values of the same definition within 1e-4 relative. A CCBlade-definition gate that fails withdraws the CCBlade columns (the nodal ones stay).
* G-T73b TARGETS REACHED (T68 G-B3b limit 0.01 deg): for every twist variant, at every strip with a ring read (in the band AND outside it) the fed twist equals the variant's target (OpenFAST's `RDzr` inside the band, ours outside) within 0.01 deg. A variant that fails is withdrawn; the band sum is then not formed.
* G-T73R REPRODUCTION (the closure check against L178 (f), NODAL, carrier_fo): flap D1 / D2 -0.447, D3 -0.238; edge -0.118 / -0.022; whole twist +0.270 / -0.667 (pp, variant minus ours); every one of the nine numbers (D1 and D2 are equal in the nodal definition) within 0.001 pp (the printed rounding is 0.0005).
  The instrument and its inputs are the same as T68 run 5, so a miss is a defect of this tool or of the environment, not a physical result: IF IT MISSES, STOP: report it and do not read, tune or re-run the band numbers.
* G-T73A ADDITIVITY (closure check): sum of the four band effects against the whole-twist effect, D1, D2, D3, in EACH definition, within 0.05 pp (T68's channel additivity limit was 0.1 pp and measured 0.0075 / 0.0017 pp). A fail is reported as non-additive and the band shares are then bounds, not terms.

## 5. What had already been seen when this was written

* L178 (f) (whole-field swaps on carrier_fo, nodal): twist +0.270 / -0.667, flap -0.447 / -0.238, edge -0.118 / -0.022 (D1 / D2, D3); V0 -4.3574 / -11.1513 pp, q0 -3.9618 / -12.1715 pp.
* L178 (e): the twist gap production ring minus OpenFAST +0.10 / +0.28 / +0.51 / +0.64 / +0.22 / -0.66 / -0.65 deg at r/R 0.4 / 0.5 / 0.6 / 0.7 / 0.8 / 0.9 / 0.95.
* the per-strip twist increment of T68's run 5 (`logs/l5_twoway/t68/instrument_all.json`, carrier_fo, the field that `twist_whole` swaps), read in this session BEFORE section 3 was written to disk but AFTER the midpoint rule had been chosen: negative (-0.1 to -0.65 deg) from 0.37 R to 0.80 R,
  positive and noisy (+0.07 to +0.87, one -0.53 at 0.98 R) outboard of 0.82 R. So the W2 band [0.7, 0.875) contains the sign change of the fed increment, and the W3 band carries the noisy outermost strips. This is a property of the field, not of the band choice, and it is the reason W2 is expected to show a cancellation: not a claim, an expectation.
* L181 and L185: the S5 table, the production gaps, the 0.2 pp rule; T68 9.6 for the earlier per-row diagnoses.
* NOT seen: any band number, any CCBlade-definition replay number of any variant, any new D1-D3 effect of a single band.

## 6. Reading rule and what is NOT claimed (fixed now)

* effect = D(variant) - D(ours) in pp of rigid; rotor change = 100 (variant / ours - 1) for power, torque, thrust; share of the row's own S5 gap = `-effect / (D_ours_S5 - D_q0)` (positive = the swap moves ours toward q0, T68's `f_def` sign; negative = away; above 1 = overshoot).
  A gap of at most 0.2 pp of D is not resolved (S5, L185 (1)) and gets no share (`n/r`): this applies to the CCBlade D1 / D2 gap (+0.1977 pp).
* no verdict class, no PASS / RED colour: S5 judges D1-D3 by attribution in pp; the shares are reported as they are. The row's own deformation gap (tip flap -5.87 %, tip edge -8.64 %, twist -56.5 / -9.2 / +17.8 %) is closed at the strips by construction of the swap (gates G-T73b / the profile equality of T68 G-B0b); what is measured is the consequence on D and on P, Q, T.
* a whole-field swap is not "the gap-sized perturbation" some older figures are (T43 region swaps, T49 windows, T59 / T61 keys): section 9 compares them by reading only.
* NOT claimed: that a share explains a row's cause (the cause of each row is in T68 9.6, unchanged); that the bands are optimal; any statement about N15, N30 or Zhou; mesh convergence.

---------------------------------------------------------------------------------------------------------------------------------------------------------------

# 7. RESULTS (written 2026-12-18 after the job; sections 1-6 above are not edited)

## 7.1 The job and its gates

* Job 11792295, `sequana_cpu_dev --ntasks=4 --time=00:19:00`, `sacct.out`: `11792295|l5t73_bands|sequana_cpu_dev|4|COMPLETED|00:04:12|0:0`; log `job-l5t73_bands-11792295.out` (snapshot proof printed: `aeroelast`, `_aeroelast` and `force_projection` from `$SCRATCH/tmp/l5_t64/snap60/src`; run 11790528 COMPLETED 0:0). Command: `sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t73_bands --export=ALL,TAG=bands scripts/slurm/l5_t73_bands.sbatch` (`submit.log`). Product `bands.json`; read with `scripts/aeroenv.sh python tools/l5tw_t73_bands.py report --doc logs/l5_twoway/t73/bands.json` (`report.out`, `table.md`, `table.json`).
* Mesh: the run's N20 chord-scaled merged mesh (ONE mesh; strips per band: inboard 24, W1 10, W2 9, W3 10, of 53). Nothing is shown converged.
* Gates (all stored in `bands.json` / `table.json`; every one PASS, none changed):

| gate | limit | observed |
|---|---|---|
| G-T73a replay closure, nodal | 0.2 % and 0.2 pp | power -0.0221 %, torque -0.0229 %, thrust +0.0092 %; D1 / D2 / D3 -0.0211 / -0.0219 / +0.0081 pp: PASS |
| G-T73a replay closure, CCBlade | 0.2 % and 0.2 pp | power +0.0032 %, torque +0.0032 %, thrust +0.0063 %; D1 / D2 / D3 +0.0031 / +0.0031 / +0.0057 pp: PASS |
| G-T73c rigid twin, nodal / CCBlade | 1e-4 | 2.4e-15 / 2.2e-16: PASS |
| G-T73b twist reached, per variant (all strips with a ring read) | 0.01 deg | whole 0.0021, inboard 0.0011, W1 0.0022, W2 0.0003, W3 0.0021 deg: PASS (the whole, W2 and W3 variants needed a second pass: 0.0195 -> 0.0021, 0.0084 -> 0.0003 and 0.0195 -> 0.0021 deg) |
| G-T73R reproduction of L178 (f), nodal, 9 numbers | 0.001 pp | largest difference 0.00035 pp (edge D1 / D2 -0.1183 against -0.118; twist D3 -0.6673 against -0.667): PASS, no miss |
| G-T73A additivity, sum of the four band effects against the whole twist | 0.05 pp | nodal +0.0001 / +0.0001 / +0.0001 pp, CCBlade +0.0001 / +0.0001 / +0.0001 pp (D1 / D2 / D3): PASS |

* CCBlade's rotor integral does not depend on the azimuth in this replay (relative spread over the 24 azimuths 0.0 in every variant), so its mean over the azimuths is the value at any azimuth.
* The `gaps` function of the tool (the replay gap next to the S5 gap, promised in section 1) was added AFTER the job, to the report only (its RED / GREEN: `tests_red2_gaps.out`, `tests_green2_gaps.out`); the job code (`run_job`) is unchanged since the submission.

## 7.2 THE TABLE (`table.md`, generated; N20, ONE mesh; effect = variant minus ours, in pp of rigid; rotor change in % of ours; F1 / E1 = the whole field swapped, W1-W3 and inboard = the twist swapped only at the strips of the band)

S5 gaps of the coupled run against q0 (`table.json` `gaps`): nodal D1 -0.3745, D2 -0.3737, D3 +1.0120 pp (resolved); CCBlade D1 / D2 +0.1977 pp (NOT resolved, <= 0.2: no share), D3 +1.4944 pp. The replay starts from V0 gaps -0.3956 / -0.3956 / +1.0202 (nodal), +0.2008 / +0.2008 / +1.5000 (CCBlade): the replay closure is at most 0.022 pp.

Effect of the swap on D (pp of rigid; variant minus ours) and on the rotor quantities (% of ours):

| row | band | dD1 nodal | dD2 nodal | dD3 nodal | dD1 CCBlade | dD2 CCBlade | dD3 CCBlade | dP nodal % | dQ nodal % | dT nodal % |
|---|---|---|---|---|---|---|---|---|---|---|
| F1 | whole span | -0.4469 | -0.4469 | -0.2382 | -0.5029 | -0.5029 | -0.3055 | -0.467 | -0.467 | -0.268 |
| E1 | whole span | -0.1183 | -0.1183 | -0.0221 | -0.0620 | -0.0620 | -0.0223 | -0.124 | -0.124 | -0.025 |
| W1 | 0.5 - 0.7 R | -0.2336 | -0.2336 | -0.8399 | -0.2411 | -0.2411 | -0.8456 | -0.244 | -0.244 | -0.945 |
| W2 | 0.7 - 0.875 R | -0.1389 | -0.1389 | -0.4934 | -0.1452 | -0.1452 | -0.4973 | -0.145 | -0.145 | -0.555 |
| W3 | 0.875 R - tip | +0.6593 | +0.6593 | +0.7661 | +0.6742 | +0.6742 | +0.7724 | +0.689 | +0.689 | +0.862 |
| inboard | root - 0.5 R | -0.0166 | -0.0166 | -0.1001 | -0.0170 | -0.0170 | -0.1005 | -0.017 | -0.017 | -0.113 |
| whole twist | all strips | +0.2702 | +0.2702 | -0.6673 | +0.2707 | +0.2707 | -0.6711 | +0.282 | +0.282 | -0.751 |
| sum of the four bands | four bands, added | +0.2703 | +0.2703 | -0.6672 | +0.2708 | +0.2708 | -0.6710 | +0.283 | +0.283 | -0.751 |

Rotor changes in CCBlade's integral (% of ours):

| row | dP CCBlade % | dQ CCBlade % | dT CCBlade % |
|---|---|---|---|
| F1 | -0.523 | -0.523 | -0.342 |
| E1 | -0.064 | -0.064 | -0.025 |
| W1 | -0.251 | -0.251 | -0.947 |
| W2 | -0.151 | -0.151 | -0.557 |
| W3 | +0.700 | +0.700 | +0.865 |
| inboard | -0.018 | -0.018 | -0.112 |
| whole twist | +0.281 | +0.281 | -0.751 |
| sum of the four bands | +0.281 | +0.281 | -0.751 |

Share of the S5 gap of D (production minus q0) the swap closes (positive = toward q0; n/r = gap <= 0.2 pp, not resolved, S5 L185 (1)):

| row | share D1 nodal | share D2 nodal | share D3 nodal | share D1 CCBlade | share D2 CCBlade | share D3 CCBlade |
|---|---|---|---|---|---|---|
| F1 | -1.193 | -1.196 | +0.235 | n/r | n/r | +0.204 |
| E1 | -0.316 | -0.317 | +0.022 | n/r | n/r | +0.015 |
| W1 | -0.624 | -0.625 | +0.830 | n/r | n/r | +0.566 |
| W2 | -0.371 | -0.372 | +0.488 | n/r | n/r | +0.333 |
| W3 | +1.761 | +1.764 | -0.757 | n/r | n/r | -0.517 |
| inboard | -0.044 | -0.044 | +0.099 | n/r | n/r | +0.067 |
| whole twist | +0.721 | +0.723 | +0.659 | n/r | n/r | +0.449 |
| sum of the four bands | +0.722 | +0.723 | +0.659 | n/r | n/r | +0.449 |


Reading of the table, every figure from the table above:

* RELATION BETWEEN ROWS AND THESIS QUANTITIES. Removing a row's own gap changes our flexible-minus-rigid D1 = D2 (torque and power move together, omega fixed) and D3 by: F1 -0.447 / -0.238 pp (nodal; power and torque -0.467 %, thrust -0.268 % of ours), E1 -0.118 / -0.022 pp (-0.124 %, -0.025 %), W1 -0.234 / -0.840 pp (-0.244 %, -0.945 %), W2 -0.139 / -0.493 pp (-0.145 %, -0.555 %), W3 +0.659 / +0.766 pp (+0.689 %, +0.862 %), the inboard remainder -0.017 / -0.100 pp. The whole twist +0.270 / -0.667 pp (+0.282 %, -0.751 %): the sum of the four band effects +0.2703 / -0.6672 (additivity gate PASS).
* D1 / D2 (S5 gap -0.374 pp): only W3 moves ours toward q0, and it overshoots (share +1.761: it carries D1 past q0 by 0.285 pp); F1, E1, W1, W2 and the inboard remainder all move it AWAY (shares -1.193, -0.316, -0.624, -0.371, -0.044). The whole twist closes +0.721 of the gap as a net of W3 (+1.761) against W1 + W2 (-0.995).
* D3 (S5 gap +1.012 pp): W1 (+0.830) and W2 (+0.488) move ours toward q0, the inboard remainder +0.099, F1 +0.235, E1 +0.022; W3 moves it away (-0.757); the whole twist +0.659. W1 and W2 together would close 1.318 of the gap and W3 reopens 0.757 of it.
* CCBlade's integral gives the same signs and, for the twist bands, the same sizes to <= 0.015 pp (largest: W3 D1, +0.659 nodal against +0.674; the twist swap moves the node positions little); it differs for F1 (D1 -0.503 against nodal -0.447) and E1 (-0.062 against -0.118): the nodal definition carries the lever of the displaced positions, which the flap and edge swaps move and the twist swap does not (for E1 the nodal minus CCBlade D1 difference is -0.0563 pp, `reconcile.out`: consistent with the sweep lever L139 lists as NOT shown, not isolated here).
* The W2 band is a NET: the fed twist increment inside it (OpenFAST minus ours, tool sense, deg, strips at r/R 0.704 .. 0.862: -0.645 -0.652 -0.640 -0.599 -0.537 -0.174 +0.497 +0.069 +0.357, `reconcile.out`) changes sign at 0.80 - 0.82 R, as expected in section 5. The effect of the band is the net of the two halves; the split inside the band was NOT run (NOT SHOWN), so the W2 row is the effect of the band [0.7, 0.875), not of the gap at the 0.8 R station alone (at that strip the increment is -0.174 deg).
* Only W3 overshoots toward q0 (D1 / D2 share +1.761); F1's share of -1.193 means that removing F1's gap alone would open the D1 gap by 1.19 times its size. A share is "of the S5 gap of the coupled run" while the effect is measured in the static replay at fixed deformation: the coupled structure would adapt to the changed loads (NOT SHOWN, 9).
* Rotor torque and power sensitivity of the whole-field swaps in absolute terms (CCBlade integral, % of ours): F1 -0.523 % (power = torque), thrust -0.342 %; E1 -0.064 %, -0.025 %; W1 -0.251 %, -0.947 %; W2 -0.151 %, -0.557 %; W3 +0.700 %, +0.865 %; whole twist +0.281 %, -0.751 %.

(The raw gate record, with every residual, is in `table.md` / `table.json`.)

## 8. Expectation of section 5 against what was seen

Section 5 expected a cancellation inside W2 (sign change of the fed increment at 0.80 - 0.82 R); the increments of `reconcile.out` show it, and the band effect (dD1 -0.139, dD3 -0.493 pp) is the net. Nothing else was predicted in numbers; no pre-set expectation was falsified or confirmed beyond that one. The nine reproduction numbers and the additivity were the only quantitative pre-set checks and both passed.

## 9. Reconciliation with the old-projector figures, by reading only (`reconcile.py`, `reconcile.out`: new minus old; old figures typed from the entries named; nothing run)

Common to all four: the unit is the same (pp of the rigid twin = pp of the flex-minus-rigid delta; rotor quantities in % of the flexible one are new and have no old counterpart). CCBlade's rotor integral does not use the projector, so a difference between an old CCBlade-type figure and the CCBlade column of section 7 comes from the mean field (run 11780239 old projector against run 11790528), the reference field and the swap definition, not from the projector; the nodal column exists only on the corrected projector and has no old counterpart.

| old figure (source) | what it is | new figure compared (CCBlade column, section 7) | verdict |
|---|---|---|---|
| F1: "torque +0.007, power -0.026, thrust -0.052" (`t43/tipflap.md`, L125, from T30 `terms.json` `channel_swaps`) | THREE numbers from TWO different swaps: the table has torque = power in every row; +0.007 (torque = power) and -0.052 (thrust) are the flap / precurve channel F1 -> F2 (shell to BeamDyn linear, under our loads), -0.026 (torque = power) and -0.001 (thrust) are F2 -> F3 (BeamDyn linear to nonlinear); the F1 -> F3 arithmetic sum is -0.053 thrust / -0.019 torque = power. Channel = PREBEND only: the radius channel is a separate swap (F1 -> F2 +0.235 thrust / +0.265 power, T30 README step 2). Reference = BeamDyn under OUR loads (tip prebend + flap +1.17 m / +0.83 m over ours); base field run 11780239 | F1 (whole flap profile to OpenFAST's q0 carrier): D3 -0.3055, D1 = D2 -0.5029 pp (nodal -0.238 / -0.447). The swap moves the prebend by +0.935 m at the tip AND the radius by -0.181 m (the participant subtracts the second-order shortening of the fed flap: `logs/l5_twoway/t68/instrument_all.json` `handoff_change` of V2_flap, carrier_fo) | **different quantity**: (i) the old "flap" is the prebend channel alone, the new swap moves prebend AND radius; (ii) the reference differs (BeamDyn nl under our loads against OpenFAST's field and loads; +0.83 / +1.17 m against +0.935 m of prebend); (iii) the base field is another run; (iv) the old triple mixes two swaps. The size difference (power +0.007 / -0.019 against -0.503 pp) is NOT explained by amplitude (0.83-1.17 m against 0.935 m); the split of the new F1 effect into prebend and radius was NOT run (NOT SHOWN) |
| E1: gap alone -0.0198 thrust / -0.0597 torque = power (L139: reference minus ours, the change of our number if the edge gap, OpenFAST minus ours -0.1352 m at the tip, were removed; CCBlade-type static BEM, edge fed as presweep both sides; field run 11780239; OpenFAST edge profile tip 1.5665 m) | gap-sized swap by construction: both sides already feed an edge profile (production has `deformed_presweep` on) | E1: D3 -0.0223, D1 = D2 -0.0620 pp (whole edge profile to the q0 carrier, tip 1.5602 m, ours also fed) | **same quantity, differs by** -0.0025 pp (thrust) and -0.0023 pp (torque = power) (12 % and 4 %); caveats: the reference set (stored 1.5665 m against q0 carrier 1.5602 m) and the field (another run) differ; the nodal column (-0.1183 D1) adds -0.0563 pp that CCBlade does not carry (the sweep lever, L139 NOT shown) |
| W1: inboard of cut 0.70, F3 -0.985 thrust / -0.268 torque = power; F2 -0.476 / -0.114 (L125 / T43, `t43/result.md`; the effect is a RANGE over the cut: F3 0.65 / 0.75 -0.670 / -0.159 and -1.364 / -0.417); twist blended toward BeamDyn nl / linear under our loads, ramp +-0.025 R; CCBlade-type static BEM on run 11780239's field | all strips inboard of 0.70 R, so the NEW region is inboard + W1 = [0, 0.7): D1 = D2 -0.2581, D3 -0.9460 pp (W1 alone -0.2411 / -0.8456); the swapped twist at the strip r/R 0.6052 is 0.526 deg in magnitude in both (new: -0.526 deg in the tool's sense, `reconcile.out`; old: BeamDyn nl minus F1 +0.526 deg in the BEM sense, the sign convention differs by `twist_mesh_to_bem = -1`) | **same quantity, differs by** +0.010 pp (D1 = D2; against F3) and +0.039 pp (D3) for the F3 reference, inside the old cut range; against the F2 reference -0.144 / -0.470 pp (a smaller twist swap). Caveats: reference field (BeamDyn nl under our loads against OpenFAST's RDzr; the swapped amplitude at 0.6 R is equal to 3 digits), sharp band edge against the +-0.025 ramp, base field of another run. W1 alone (-0.241 / -0.846) is the new row; the old figure has no counterpart for the band [0.5, 0.7) alone |
| W3: F3 cut 0.875 +0.4408 thrust / +0.4391 torque = power, cut 0.90 (main) +0.2535 / +0.2908, band 0.90-0.97 +0.5378 / +0.4573 (tip strips out); AD (AeroDyn effective twist) cut 0.875 +0.3446 / +0.3540 (L140 / T49, `t49/result.md`); a RANGE over the window, "no point value" | twist swapped in windows outboard of a cut toward BeamDyn nl (F3) / AeroDyn (AD) twist under our loads, ramp +-0.025 R | W3 band [0.875, tip] with every strip incl. the tip ones: D3 +0.7724, D1 = D2 +0.6742 pp (nodal +0.766 / +0.659) | **different quantity**: reference (OpenFAST's RDzr ring read against BeamDyn / AeroDyn effective twist under our loads), window (sharp [0.875, 1.0] incl. the noisy tip strips against ramped cuts, one of them excluding the tip), and amplitude: at the strip r/R 0.9408 the swapped twist is 0.461 deg here against 0.310 (F3) and 0.228 (AD) there (1.49 and 2.02 times), with the same sign (BEM sense inferred from the W1 match, not verified separately). The effect ratio to F3's cut 0.875 is 1.75 (thrust) / 1.54 (torque): of the order of the amplitude ratio, which is arithmetic and NOT a measurement. Same sign in thrust, torque and power (positive) as L140. L140's remark that the effect "moves ours further from the reference (+1.232 pp D1 / D2 gap, L138)" belongs to the old projector's gap: on the corrected projector the S5 gap is -0.374 pp (of the opposite sign) and the same W3 effect now overshoots it (share +1.761) |
| W2 | no figure of the entries named (L125 W1, L140 W3, tipflap F1, L139 E1) | W2 band: D1 = D2 -0.1452, D3 -0.4973 pp | nothing to reconcile; the sub-band split is NOT SHOWN |
| the whole-twist swap, new projector (L178 f: +0.270 / -0.667 nodal) | the only earlier measurement on the corrected projector | reproduced to 0.00035 pp (G-T73R) | same quantity, same instrument |

## 10. NOT SHOWN

* mesh convergence of any number (N20 only, one mesh); the N15 / N30 / Zhou counterparts (not opened by rule); the stored OpenFAST set (only the q0 carrier `carrier_fo` was swapped in);
* the coupled response: every effect is a static replay at the deformation held fixed; the coupled structure would adapt to the changed loads (the follower run of T68 R1 showed that the replay and the coupled run agree for one key, +1.895 against +1.933 pp, L181 d, but that is one key, not these swaps);
* the split of F1 into its prebend and its radius (shortening) parts, and of W2 into its inboard and outboard halves (no sub-variant run);
* the effect of two rows together beyond the twist bands (flap + edge + twist, T68's V5 was not repeated: its D1 / D2 -1.10 pp aero-response term is T68's and unchanged);
* UA, load direction (`deformed_load_direction` off, as production), the axial lever (T68 V4, no S5 row);
* that a share is a cause: the cause of each row stays as in T68 9.6; whether the spanwise noise of the ring read at the outermost strips (increments +0.87 / -0.53 deg at 0.94-0.98 R) carries part of the W3 effect was not isolated.

## 11. Files, jobs, checks, deviations

* new: `tools/l5tw_t73_bands.py`, `tools/tests/test_l5tw_t73_bands.py` (16 tests), `scripts/slurm/l5_t73_bands.sbatch`; this directory: `bands.json`, `table.{json,md}`, `report.out`, `reconcile.{py,out}`, `sacct.out`, `submit.log`, `job-l5t73_bands-11792295.out`, `tests_{red,green}_bands.out`, `tests_{red2,green2}_gaps.out`, `tests_preserve.out`, `ruff.out`. Scratch left: `$SCRATCH/tmp/l5_t73/job-11792295` (the job's TMPDIR, an empty directory).
* job: 11792295 only (one submission, no rerun).
* tests: RED = collection error (`tests_red_bands.out`), GREEN 15 passed (`tests_green_bands.out`); second RED (`gaps` missing, 1 failed 15 passed) and GREEN 16 passed (`tests_green2_gaps.out`); `ruff check` on the two files: All checks passed; PRESERVE `scripts/aeroenv.sh python -m pytest tools/tests -q -p no:cacheprovider -k "l5tw_t68 or l5tw_t73"`: 161 passed, 1715 deselected (`tests_preserve.out`). The participant job is verified by its gates, not by unit tests.
* deviations: (1) the tool is a copy of T68's `run_job` setup (the T68 tool could not be edited here), so the twist convergence, the gain probe and the evaluation are a second copy of that code; (2) `gaps` was added after the job (report only); (3) the mean-over-azimuths CCBlade column was added to the instrument, and the replay closure of that column (G-T73a ccb) is a new gate, passed; (4) the reproduction check compares with L178's printed three decimals, not with T68's stored json at full precision (the differences of 0.0001-0.00035 pp are within the 0.0005 rounding of the printed figures; the comparison with the stored json was not made).
* NOT an independent verification; no native review of the new tool.
