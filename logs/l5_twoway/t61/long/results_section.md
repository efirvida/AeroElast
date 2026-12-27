## 6. Results

Written 2026-12-16 after the read; sections 0-5 are unchanged. Job 11789299 (snapshot of fb33c0ec, `$SCRATCH/tmp/l5_t61long/snap`), COMPLETED 0:0 in 4:21:45; reference run 11786724; products in `logs/l5_twoway/t61/long/`.
**Import proof.** Every python of the read imported `aeroelast` from the snapshot (the working tree carries another writer's uncommitted `src/` edits): `IMPORT PROOF aeroelast /scratch/leahk/eduardo.donestevez/tmp/l5_t61long/snap/src/aeroelast/__init__.py` (read job 11789788, longread job 11789793, nodal job 11789801; `_aeroelast` from the snapshot too in the read job). Read job log: 0 tracebacks (`l5_t61_read.sbatch` had never run on a real run; it now sets `PYTHONPATH=$SNAP/src`, proves the import and exits 5 otherwise: its only change). Case diff against run 11786724: one line, `twist_estimator: box_skin`.

### 6.1 Health (iv) FIRST, T51's criteria unchanged: HEALTHY
windows 6000 and `t_end` 60 (both runs); `nan_or_inf_cells` 0 (also solid.log / fluid.log 0); `maxU_growth_last5s_over_prev5s` 0.999998 (limit 1.001; reference 0.99992); drift last vs previous revolution: power -4.56e-7, thrust -2.60e-7, torque -4.41e-7 (limit 1e-4; reference -2.3e-7 / -1.0e-7 / -2.2e-7); tip-flap sigma -0.0004 +- 0.0036 1/s, neutral (reference -0.0000 +- 0.0035). Information: 2 windows at the 30-iteration cap (13 and 14, the start-up transient; the short run had the same two) against 1 (window 44) in the reference; mean 5.813 against 5.794 iterations per window (first 10 s 6.393 against 6.417); tip-flap peak-to-peak last revolution 0.297 against 0.251 m.

### 6.2 The 16 quantities (`table.md`; d = (new - reference) / |reference|, pp for the deltas)
IDENTICAL 0, CHANGED inside scale 1, CHANGED OUTSIDE scale 15. INSIDE: twist 0.95 R rigid-slab read +0.447 % (-5.0367 -> -5.0143 deg). OUTSIDE (new - reference): power +0.1841 MW (+1.207 %), torque +0.2326 MN m (+1.207 %), thrust +0.0511 MN (+2.297 %); flex-minus-rigid power / torque +1.163 pp (-3.6669 -> -2.5039), thrust +2.054 pp (-10.558 -> -8.504); tip flap axis +0.677 m (+4.81 %; 14.070 -> 14.747), tip flap node +0.672 m (+4.81 %); tip edge axis -0.0426 m (-3.00 %; -1.4180 -> -1.4606), tip edge node +0.0425 m (+2.98 %); twist 0.6 R production -0.0498 deg (-12.69 %), 0.6 R slab +0.0479 deg (+11.00 %), 0.8 R production +0.371 deg (+17.14 %), 0.8 R slab +0.0771 deg (+3.24 %), **0.95 R production -4.2889 -> -3.2194 deg, +1.070 deg (+24.94 %)**. 1P (information): tip-flap amplitude +18.5 %, phase -8.9 deg; tip edge +13.7 %, -5.4 deg; thrust 1P +3.2 %; torque 1P +12.8 %.

### 6.3 Expectation (ii): CONFIRMED on all three, nothing refuted
- Torque = power delta: change +1.163 pp, positive and inside 0.47 .. 4.24 pp (one-pass +1.41): confirmed. Thrust delta: +2.054 pp inside 0.62 .. 5.61 (one-pass +1.87): confirmed. The coupled change is 0.83 x and 1.10 x the one-pass figure.
- 0.95 R twist (the W3 row, now the `box_skin` read): -3.2194 deg, within 0.5 deg of -3.2890 (difference +0.070), verdict RED (-12.3 %), not inside the 5 % band: confirmed (the FINDING branch "moved into the band" did not occur).
- Rows with no prior (tip flap +4.8 %, tip edge, means, 0.6 / 0.8 R twist) are reported as measured above.

### 6.4 S5 verdicts, tolerances unchanged (`table.md` section 4 for the stored references; `rebase/table.md` against `logs/l5_twoway/t51/rebase/table.md` for stored / q0 / loose)
Moved: **F1 tip flap (axis z 117 and tip node) RED -> PASS in all three reference sets** (stored -6.420 -> -1.920 %, q0 -6.195 -> -1.684 %, gap q0 -0.929 -> -0.253 m). Unchanged: P1-P3 PASS (P3 thrust vs q0 +2.05 -> +4.39 %, still inside 5 %), D1-D3 RED, E1 RED (gap q0 +0.142 -> +0.0996 m, -6.39 %), W1-W3 RED, R1-R3 PASS. **W3**: -4.28891 -> -3.21941 deg; gap q0 -0.618 -> +0.451 deg (+16.85 % -> -12.29 %): RED in both, the sign flipped. D1-D3 gaps to q0 (CCBlade definition): D1 / D2 +0.295 -> +1.458 pp, D3 +1.614 -> +3.668 pp (WORSE: the flexible deltas moved away from OpenFAST's, which are more negative). No re-base verdict change; loose = q0.

### 6.5 INFORMATION, not the table's definition: D1-D3 in the NODAL definition (nodal resultant at deformed positions; `tools/l5tw_t63_torque.py`, `l5tw_t63_rigid.py`, unedited; `nodal/`)
Rigid twin: CCBlade T 2 488 961.9 N / Q 19 996 329.6 N m (= stored, gate R), nodal T 2 490 472.2 / Q 19 992 217.1 (gate N PASS). Flexible rotor means: nodal torque 19.0308 -> 19.2297 MN m, thrust 2.20143 -> 2.25028 MN (CCBlade 19.2631 -> 19.4956, 2.22618 -> 2.27731). Deltas, ours (pp), colour against stored / q0 (S5 5 %):

| | D1 = D2, run 11786724 | D1 = D2, T61 | D3, run 11786724 | D3, T61 |
|---|---|---|---|---|
| CCBlade | -3.667 (RED / RED) | -2.504 (RED / RED) | -10.558 (RED / RED) | -8.504 (RED / RED) |
| nodal | -4.809 (RED / RED) | **-3.814 (RED / PASS)** | -11.606 (PASS / PASS) | **-9.645 (RED / RED)** |

Changes with the estimator, pp: CCBlade D1 / D2 +1.163, D3 +2.054; nodal D1 / D2 +0.995, D3 +1.961. OpenFAST: D1 stored -2.7261, q0 -3.9618; D3 stored -11.7799, q0 -12.1715. In the nodal definition D1 / D2 move to -3.7 % of q0 (gap +0.148 pp; still +40 % off the stored reference) while D3 leaves its PASS (gap q0 +0.566 -> +2.527 pp). No definition is chosen here.

### 6.6 The 0.95 R twist under each read, against OpenFAST (mesh sense, deg, nose-down negative; `twist095.md`; field = this run's four-snapshot mean)
| read | value | gap q0 | err q0 % | err stored % | colour |
|---|---|---|---|---|---|
| production ring (`skin_arc`, re-read on this field; what the key-off participant would feed) | -4.2410 | -0.570 | +15.54 | +15.51 | RED |
| box_skin as fed (run csv, per-window mean; the table's W3 is -3.21941) | -3.2196 | +0.451 | -12.29 | -12.31 | RED |
| box_skin re-read on the mean field (T53 `skin_between_arc`) | -3.2183 | +0.452 | -12.32 | -12.35 | RED |
| T53 `box` (webs; NOT coupled, not fed) | -3.2390 | +0.432 | -11.76 | -11.78 | RED |

OpenFAST q0 -3.67061, stored -3.67158. All three reads are RED; the ring read here is +15.5 % (T51 field: +16.8 %), the box reads -11.8 .. -12.3 % (T51 field: `box` -9.9 %). The participant reproduces the T53 tool's `skin_arc` and `skin_between_arc` on this field to 3.7e-13 / 4.3e-13 deg (`onepass_t61field.json`; the title line of `onepass_t61field.md` says "run 11786724" from the T51 text, the field is this run's `means.npz`).

### 6.7 box_skin fallback counter
Construction time (log of the run, `fluid.log`): `43 of 53 strips read the box`; fallback strips 0, 1, 2, 3, 37, 48, 49, 50, 51, 52 (r/R 0.0328, 0.0526, 0.0723, 0.0920, 0.7631, 0.9803, 0.9855, 0.9903, 0.9952, 1.0000), as in the short run and the one-pass. Run time: `last_box_skin_runtime_fallbacks` is an attribute and is not logged, so the 6000 windows of the run have NO record of it; replayed on the run's mean field with the snapshot code it is **0** (no box read returned None). Not observed per window.

### 6.8 NOT shown
A converged value (N20 only, N30 not run; `skin_between_arc` O20-O30 is outside its band, T53); that `box_skin` or the production ring is the right twist (no independent reference); the effect of the literal T53 `box` read on loads; the per-window run-time fallback counter; follower loads (off); the 1P reading beyond the table; the nodal definition is information, nothing is chosen; T6 itself.
