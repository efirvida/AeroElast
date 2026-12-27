# L5 T24 option C (L75): tight coupling convergence, five 5 s N20 replicates

Read only. Script `tight_measure.py`, raw output `tight_measure.out` (command `scripts/aeroenv.sh python -I logs/l5_twoway/t24/tight_measure.py`).
Method = L73 (`div_repeat.py`): tip-Y offset = mean over the window block of (run - B)/|B|, B = 11779467 (key false, limit 1e-4), windows 301-400, first
500 windows of every run (A and B are 60 s runs). Config of all 13 runs checked by the script from `case/precice-config.xml` (both
`relative-convergence-measure` limits, `max-iterations 30`) and `case/solid.yaml` (`kg_use_deformed_coords`): the stated limits and keys hold
(Ttight1/2 true 1e-6, Ftight1 false 1e-6, Frep3/4 false 1e-4). Note: the task text lists 11779716 among the key-true runs; its yaml says false (it is C, the L71 repeat of B), so key true at 1e-4 is six runs: D 11779762, R3 11779832, R4 11779833, R1 11779809, R2 11779810, A 11778983.
All runs: N20 gmsh chord-scaled (T22 snapshot except A, R1, R2: T20 snapshot, same mesh/inputs per L73), dt 0.01 s, max-iterations 30, IQN-ILS QR2 1e-2.

## Table (1-500 windows; offsets relative to B)

| run | job | key | limit | tip Y w301-400 | thrust w301-400 | torque w301-400 | w22 / w23 / w24 its | max its (window) w15-40 | max its overall | non-converged windows (30 its) | mean its | K_G rebuilds (steps <= 500) | NaN | wall |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| B ref | 11779467 | F | 1e-4 | 0 | 0 | 0 | 6 / 6 / 6 | 8 (15) | 12 (5) | none | 4.366 | 1 (step 1) | 0 | 3:28:33 (60 s run) |
| C | 11779716 | F | 1e-4 | -9.7e-5 | -6.9e-5 | -1.5e-4 | 6 / 6 / 6 | 9 (40) | 12 (5) | none | 4.364 | 1 | 0 | 0:30:55 |
| Frep3 | 11780169 | F | 1e-4 | +4.1e-5 | +2.6e-5 | +7.1e-5 | 6 / 6 / 6 | 8 (15) | 12 (5) | none | 4.360 | 1 | 0 | 0:23:50 |
| **Frep4** | 11780170 | F | 1e-4 | **+2.54e-3** | +8.8e-4 | +1.75e-3 | 6 / 6 / 6 | 9 (40) | 12 (5) | none | 4.384 | 1 | 0 | 0:26:41 |
| Ftight1 | 11780168 | F | 1e-6 | +1.74e-3 | +6.1e-4 | +1.22e-3 | **30** / 24 / 13 | 30 (22) | 30 (22) | w22 | 7.014 | 1 | 0 | 0:37:09 |
| D | 11779762 | T | 1e-4 | -5.1e-5 | -3.1e-5 | -7.8e-5 | 10 / 19 / 12 | 19 (23) | 19 (23) | none | 4.452 | 1 (+1 at 664, beyond 500) | 0 | 0:30:40 |
| R3 | 11779832 | T | 1e-4 | +2.30e-3 | +7.8e-4 | +1.51e-3 | 10 / 19 / 8 | 19 (23) | 19 (23) | none | 4.460 | 1 | 0 | 0:29:46 |
| R4 | 11779833 | T | 1e-4 | +3.5e-4 | +1.9e-4 | +4.3e-4 | 10 / 16 / 10 | 16 (23) | 16 (23) | none | 4.430 | 1 | 0 | 0:26:02 |
| R1 | 11779809 | T | 1e-4 | +1.00e-3 | +4.1e-4 | +8.4e-4 | 10 / 20 / 10 | 20 (23) | 20 (23) | none | 4.452 | 1 | 0 | 0:26:44 |
| R2 | 11779810 | T | 1e-4 | +2.21e-3 | +7.5e-4 | +1.47e-3 | 10 / 16 / 10 | 16 (23) | 16 (23) | none | 4.404 | 1 | 0 | 0:22:11 |
| A | 11778983 | T | 1e-4 | +1.90e-3 | +5.1e-4 | +9.3e-4 | 10 / 20 / 9 | 20 (23) | 20 (23) | none | 4.454 | 1 (+1 at 663, beyond 500) | 0 | 3:36:02 (60 s run) |
| Ttight1 | 11780166 | T | 1e-6 | +1.74e-3 | +6.1e-4 | +1.22e-3 | 15 / 17 / 18 | 30 (29) | 30 (29) | w29 | 7.016 | 1 | 0 | 0:42:32 |
| Ttight2 | 11780167 | T | 1e-6 | +1.74e-3 | +6.1e-4 | +1.22e-3 | 14 / 14 / 16 | 30 (28) | 30 (28) | w28 | 7.014 | 1 | 0 | 0:37:48 |

NaN: zero non-finite cells in the 500 windows of `bem_report.csv` and zero nan/inf lines in `solid.log` for all 13 runs. All jobs COMPLETED, exit 0.
The three 1e-6 runs end at the same state (t = 5 s: max U 14.3623 / 14.3623 / 14.3623 m, tip Y 14.14281 / 14.14283 / 14.14287 m).

Iterations per window, windows 15-40 (`|` = no convergence), full lines in `tight_measure.out`:

```
B ref    8 8 6 6 6 5 5 6 6 6 5 5 5 5 6 6 4 4 5 5 5 4 6 6 5 6
Frep4    8 8 6 6 6 5 5 6 6 6 5 5 5 5 6 6 4 4 5 6 6 6 6 6 6 9
Ftight1  13 8 9 8 8 8 10 30| 24 13 10 10 11 20 22 14 13 11 8 9 9 11 12 8 8 9
R1 (T)   8 8 6 6 6 5 5 10 20 10 6 4 5 6 6 5 5 5 6 6 6 5 5 6 5 6
Ttight1  14 15 12 9 7 9 9 15 17 18 11 8 7 20 30| 11 13 11 10 10 9 8 8 10 8 10
Ttight2  11 8 8 8 9 8 8 14 14 16 13 10 9 30| 21 11 10 8 8 11 14 10 11 10 10 8
```
(first column = window 15; window 22 = 8th column.)

Residuals at the max-iteration windows (`precice-Solid-convergence.log`, iteration 30): Ttight1 w29 displacement 2.4e-7 / force 2.2e-6; Ttight2 w28 4.3e-7 / 1.2e-5; Ftight1 w22 3.6e-6 / 4.7e-6 (limit 1e-6 on both): the force criterion was missed by 2-12x, then the window was accepted (the sbatch ran on; the cause of the miss is not examined).

## Offsets to B at other blocks (tip Y)

| run | w101-200 | w201-300 | w301-400 | w401-500 |
|---|---|---|---|---|
| C | -3.5e-4 | -2.9e-4 | -9.7e-5 | -3.5e-5 |
| Frep3 | +4.6e-5 | +1.4e-4 | +4.1e-5 | +1.2e-5 |
| Frep4 | +2.1e-5 | +2.61e-3 | +2.54e-3 | +2.08e-3 |
| Ftight1 | +2.81e-4 | +1.90e-3 | +1.74e-3 | +1.39e-3 |
| Ttight1 | +2.80e-4 | +1.90e-3 | +1.74e-3 | +1.38e-3 |
| Ttight2 | +2.79e-4 | +1.90e-3 | +1.74e-3 | +1.39e-3 |

## Direct comparisons that do not use B (tip Y, w301-400, relative)

* Ttight1 - Ttight2 = -2.5e-7; Ttight1 - Ftight1 = -1.4e-7; Ttight2 - Ftight1 = +1.1e-7. Thrust and torque offsets to B agree to the printed digits (3 digits) in the three runs.
  So at 1e-6 the key-true and key-false runs agree to ~2e-7, against a sd of 1.0e-3 among the six key-true runs at 1e-4 (range -5e-5 .. +2.3e-3).
* Key-false at 1e-4, four runs (B = 0 as the zero): offsets 0, -9.7e-5, +4.1e-5, **+2.54e-3** (n = 4; the three non-reference runs: mean +8.3e-4, sd 1.5e-3; with B: mean +6.2e-4, sd 1.3e-3). Pairwise |offset| among the four (reference-independent): max 2.6e-3, mean 1.3e-3.
  Compare key true at 1e-4 (n = 6): mean +1.28e-3, sd 1.0e-3. The key-false floor claimed in L71/L73 (4e-5 .. 1e-4, "30 to 50 times smaller than the key-true spread") rested on B and C only; Frep4 reaches the key-true level with no window-22 burst (6 / 6 / 6 iterations, like B).
* Ftight1 (1e-6, false) minus each key-false 1e-4 run: B +1.74e-3, C +1.83e-3, Frep3 +1.70e-3, Frep4 -8.0e-4. Over all ten 1e-4 runs (both keys, B = 0) the offset to B has mean +1.0e-3, sd 1.1e-3; the tight value +1.74e-3 is 0.7 sd above that mean.

## Verdict by the L73 rule (divergence.md:113-120, verbatim)

Rule: "if the two key-true offsets collapse to the key-false level (|offset| < 1e-4 and no window-22 burst of more than the key-false 6 iterations) the offset is a convergence-tolerance artefact of the IQN loop, and the production runs need 1e-6 (or a statement of the 2e-3 scatter); if it persists with the same spread the mechanism is in the state/restore path (candidate c) and a restart-level diagnostic is the next step".

Applied to the data, neither branch fires as written:

1. Branch 1, test as written, **not met**: the two key-true 1e-6 offsets to B are +1.74e-3 and +1.74e-3 (not < 1e-4), and their w22-24 counts are 15/17/18 and 14/14/16 (> 6).
   But both tests were defined against the 1e-4 key-false level; they are inapplicable as stated at 1e-6: the key-false run at the same limit (Ftight1) has the same offset (+1.74e-3, difference 1.4e-7) and a worse window-22 (30 iterations, non-converged, then 24, 13). B is itself one draw of the 1e-4 distribution and does not sit at the 1e-6 value.
2. Branch 2, "persists with the same spread": **not met**: the spread between the two key-true 1e-6 runs is 2.5e-7 against sd 1.0e-3 at 1e-4. A restart-level diagnostic is not indicated by these data.

What the numbers do show (and only that):

* The key-true spread of 1e-4 (tip Y -5e-5 .. +2.3e-3) disappears when the limit is 1e-6: three runs, two keys, same value to ~2e-7 over windows 301-400. So the scatter is a property of the 1e-4 coupling convergence of the loop in these 5 s runs, not of the key.
* At 1e-4 the scatter is not key-specific either: one of four key-false runs (Frep4) lies at +2.54e-3 with no burst; the earlier "key false floor 4e-5" was two lucky draws (n = 2). Key false (n = 4) and key true (n = 6) at 1e-4 are not separable on these numbers (sd 1.3e-3 and 1.0e-3).
* The window-22-24 iteration burst of the key-true runs at 1e-4 (6 of 6) against none in key false (0 of 4) stands as an observation, but is neither necessary (Frep4: offset, no burst) nor visible at 1e-6 (the burst is a general rise of iterations 8-30 in windows 15-40 in all three tight runs, with a key-false run the worst at w22).
* 1e-4 moves the answer: the 1e-6 value (+1.74e-3 tip Y, +6.1e-4 thrust, +1.2e-3 torque against B) is 1.7-1.8e-3 above three of the four key-false 1e-4 runs (incl. B) and 8e-4 below the fourth. B itself, the reference of every L69-L73 offset, is in the lower cluster of the 1e-4 distribution.
* Cost of 1e-6: wall 37-43 min against 22-31 min for 5 s runs at 1e-4 (different nodes, so only indicative); mean iterations 7.01 against 4.36-4.46; one non-converged window (30 iterations) per 500 in each tight run, all at windows 22-29.

Not shown: that 1e-6 is converged in tip Y (three runs agree to 3e-7, but a 1e-8 run was not made); the mechanism by which a 1e-4 limit produces the scatter or the ~2e-3 growth in windows 100-300 (the three candidates of L73 are not separated, except that candidate (c), state not restored between sub-iterations, is not needed to explain the scatter's disappearance: only that it is gone at 1e-6, not why); anything at 60 s or after the deflection-triggered K_G rebuild (step ~663; none of these runs reaches it, all five here have only the step-1 rebuild), so the settled key effect of L69 (+0.69 / +0.87 %) is neither confirmed nor refuted; whether 5 s scatter at 1e-4 persists to 60 s; the cause of the single non-converged window in each 1e-6 run.

## What this informs for the K_G key (T21/T24)

* The ±1e-3 pre-rebuild scatter is not an argument for either key: it occurs at 1e-4 with both keys and vanishes with both at 1e-6, where key true = key false to 2e-7 before any rebuild. Option B ("keep deformed, declare ±1e-3 scatter") would declare the wrong cause; the scatter belongs to the coupling tolerance and the declaration, if the runs stay at 1e-4, is of the tolerance, not of the key.
* The key decision (A reference / B deformed) therefore rests only on what the key does after a deflection-triggered rebuild, and on the physics of K_G(u) (T18 blow-up, L69 settled +0.69 / +0.87 %). The L69 pair was measured at 1e-4 on single runs; its comparison now carries ~1e-3 in tip Y before the rebuild. Re-measuring it at 1e-6 (60 s, both keys) is the measurement the data call for; without it, the L69 key effect (+0.69 / +0.87 %) can only be compared with the pre-rebuild 1e-4 scatter (+-1e-3 on tip Y), and the post-rebuild scatter at 1e-4 is not measured.
* Pre-rebuild scatter of the ten 1e-4 runs (sd, block 301-400 of 5 s): tip Y 1.1e-3, thrust 3.7e-4, torque 7.2e-4 (relative), below the 1 % mesh band and the 5 % acceptance; at 1e-6 three runs agree to ~2e-7 at 1.4-1.9x the wall time (different nodes, indicative).
