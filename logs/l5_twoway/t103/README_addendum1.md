# T103 PRE-SET, part 2 of 2 (addendum 1): predictions from stored products, the replay design, the gates. Hashed (`addendum1_sha256.txt`) BEFORE any replay, job or OpenFAST run of this task.

`README.md` (sha256 in `preset_sha256.txt`, 2026-12-22T16:40:08-03:00) is not edited. Order disclosed: after it was hashed I wrote `tools/l5tw_t103_def.py` and its tests
(RED = collection error, `tests_red.out`; GREEN 15 passed, `tests_green.out`; one of them reproduces the stored T80 rebuild from AeroDyn's own node loads, a read of the stored
`run.out`) and ran `logs/l5_twoway/t103/pre_arith.py` (output `pre_arith.out`, `pre_arith.json`), arithmetic on STORED products only: ours' coupled-run strip loads of the last
revolution (`bem_fsi_results/*/bem_sectional.csv`, 794 windows), `Mp_mean_*` of `t80b_replay.json`, the AeroDyn twin geometry / cant / lengths of `t80/rebuild.json`, the stored
values of `t80b.json`. The first run of that script anchored D on a rigid strip load read from the run's first window and gave nonsense (D2 +5.4 pp; the first window is not the
rigid mean); it was replaced by anchoring D on the stored nodal replay N0 (flex and rigid blade torques of `t80b.json`) and using only increments of the strip-level formulas.
Both runs are in the shell history of this task; the first output was overwritten in `pre_arith.out`.

## 6. Predictions (tier G: the formulas of README section 1.1 on stored data; bands are mine, written before the replay)

Per blade, N m, D in pp of the rigid value, N20 mean field of run 11790528 (ONE mesh), nodal anchor N0 = dead, Mp on, `X + U` (D1 = D2 = -4.3574).

| id | term | predicted | band | stored check of the formula | class (pre-set) |
|---|---|---|---|---|---|
| P1 | Np direction, dead -> deformed (C family, arms and axis fixed) | **+1.843** | +-0.10 | nodal replay dead -> follower **+1.8948** (T80b): formula 2.7 % low | projector omission (the key exists, default off) |
| P2 | Tp direction | **0** | exact | AeroDyn BEM_Mod 1 keeps `y_a = y` (`AeroDyn.f90:3880-3889`) | NOT A DIFFERENCE |
| P3 | toe (edge slope) and twist rotating the load | **0** | exact | same lines (`theta(1) = theta(3) = 0`) | NOT A DIFFERENCE |
| P4 | moment axis, `sin(b)` -> `sin(b + kappa)` (flex AND rigid change, follower direction) | **-0.556** | +-0.10 | moment share of the rigid torque by formula 0.2867 % (axis b) / 0.4535 % (axis kappa) against stored ours 0.2884 % / AeroDyn 0.4552 %; flexible follower -0.1140 % against AeroDyn -0.1117 % | projector omission (axis constant, `force_projection.py:1453-1459`) |
| P5 | weights: flex path lengths -> reference lengths | **-0.007** | |.| <= 0.03 | `sum L` 117.1769 (flex) / 117.1634 (rigid) from `rebuild.json` | NOT A DIFFERENCE (inextensible curve) |
| P6 | arm: shell `X + U` -> the handed (AeroDyn-like) positions, dead | **-0.4025** (shortening part -0.361) | +-0.05 | stored lever block, L176 e / T65 | FORMULATION PROPERTY of a linear shell |
| P7 | the same arm term in follower mode on THIS field | **-0.36 .. -0.40** (first order: it is `Tp` x the shortening, independent of the direction) | contradicted if the replay gives more than -0.70 | stored coupled follower run: +0.834 on ANOTHER field (not explained by the first-order formula; if the replay gives that, the excess is the radial-force x section realisation, named then) | FORMULATION PROPERTY |
| P8 | root axial force, along the root (coned) span axis, `-sum Np w sin(kappa)` | dead **+36.07 kN**, follower **-80.30 kN** | +-3 kN | stored +36.42 (T57), -80.38 (T58), OpenFAST -83.65 | not a sign error (resolved by definition) |
| P9 | `C_ours` D1 = N0 + P6 + P1 + P4 + P5 | **-3.479** | +-0.15 | AeroDyn on our field (stored) -3.5811 | - |
| P10 | aerodynamic residual `C_ours - AD_f` (same field, same definition) | **+0.102** | +-0.15 | - | aerodynamic model (not split) |
| P11 | gap in definition C, `g_C = C_ours + I-hand - q0` | **+0.384** = I-hand +0.021 + aero +0.102 + deformation seen by AeroDyn +0.261 | +-0.15 | - | - |

Predicted reading under README section 4: **PARTLY** (`g_C` above 0.2 pp; the largest single term of the remainder, +0.261, is the deformation AeroDyn sees on q0's own field against ours, a stored term). The row changes sign between
the table's mixed definition (-0.494) and definition C (+0.38): the mixed definition's net of the four definition terms (P6 + P1 + P4 + P5 = +0.88) is what hides it. The first-order formula of P1 reproduces the stored nodal step to 3 %; P4 reproduces the
moment shares of both codes to 0.5 %; those two are the validity checks of the C family as a model of ours (they are gates below).

Correction to README item 9 (made here, README untouched): the root axial force is along the ROOT FRAME span axis, the coned axis; its angle is `kappa` (relative to the coned frame), not `theta = b + kappa`. The conclusion (sign by the direction the load is applied along) stands; the figures of P8 use `kappa`.

## 7. The replay (T80b recipe, login node, `tools/l5tw_t103_replay.py`; no job unless the login node refuses it)

Participant of the run's own case on `snap60` (import proof printed, exit 5 otherwise), `means.npz` mean field, 24 azimuths of 15 deg, rotor = 3 x the single-blade mean. For {rigid, flex} x {dead, follower}:
(a) nodal resultants at `X + U` and at `X` (Qt, Qr, thrust) -> the stored T80b cells and the lever block `N(X+U) - N(X)` per mode; (b) per azimuth the BEM `Np, Tp, Mp`, `L_applied`, the handed `r_def`, prebend, presweep, twist, the reference
arrays, the cone angles `a_ref`, `a_def`, the strip centroids and AC points (reference). Offline (`tools/l5tw_t103_def.py`): C on ours' loads on (B) ours' own strip grid and handed geometry with CCBlade's weights (`strip_resultants`) and on (A) the AeroDyn node grid with the loads
resampled (`definition_c`), the cells `C0 = (dead, axis b)`, `C1 = (follower, axis b)`, `C2 = (follower, axis kappa)`, the AeroDyn side from the stored twin loads (`aerodyn_node_loads`).

Budget order (one order, written now): `N0 -> C0` (arm / realisation) `-> C1` (direction) `-> C2` (moment axis) `-> C3` (grid / weights, A against B) `-> AD_f` (aerodynamic residual) `-> q0` (stored +0.2610); the exact telescoping of README section 3. The order dependence is reported by the cell products:
the direction x arm interaction `[N(follower) - N(dead)] - [C1 - C0]` (measured: the arm term in follower mode against dead), and the direction x axis interaction `[C(dead, kappa) - C0] - [C2 - C1]`.

Gates (a failed gate is reported as failed and the numbers it guards are not read):
- G-R: the nodal replay reproduces `t80b.json` D1 for dead and follower, flex and rigid values to 1e-3 pp (same snapshot, same field).
- G-N0: `N(X)` (nodal at the reference positions) equals the strip-level resultant of the same loads to 1e-3 relative (the projector realises the wrench exactly).
- G-M0: the formula of the moment term (axis `b`, ours' `Mp`) reproduces the stored rigid nodal moment term (+57 491 N m rotor) to 1 % (predicted +0.003 -> 0.28 %) and the flexible one (stored `mp - no_mp`, dead) to 3 %.
- G-dir: the C-family direction step `C1 - C0` on the replay loads equals the nodal step (follower - dead) to 0.15 pp (prediction 2.7 %).
- G-D1: AeroDyn's stored node loads satisfy `Fz / Fx = -tan(theta)` to 2e-3 and `Tp` carries no radial component (the reading of `AeroDyn.f90:3880-3889` and `4121-4123`), over the strips that carry 99 % of the load.
- G-AD: definition C applied to AeroDyn's own node loads reproduces `rebuild.json` (D within 0.01 pp; already a test).
- G-grid: C on ours (A) against (B) |.| <= 0.03 pp (P5 band).
- G-AC: the strips' AC points sit on the BEM presweep line to 0.05 m (the shell applies the load at the AC point `force_projection.py:1175`; AeroDyn applies it at its node, which the twin builds from the same line); if not, the AC arm is a seventh difference and is reported with its size.

N30 (secondary, only after the N20 gates are read): the same replay on the stored N30 mean field (`logs/l5_twoway/t69/long/means.npz`, run 11791945, its own case), reported as the mesh step (N20 -> N30) of every ours-side term and of `C_ours`; there is NO AeroDyn twin on the N30 field, so the aerodynamic / deformation split of the remainder is not made at N30 and `g_C(N30) = C_ours(N30) - q0` is reported as one number (stored nodal gap -0.5067 / -0.5059). If the N30 participant does not build within the login node's limits, N30 is NOT SHOWN.

Not computed, by design: any new OpenFAST / AeroDyn twin: the pre-set does not need one (every term of the budget is a stored twin value or a replay of ours); the aerodynamic residual P10 is therefore a net,
not split into polars / unsteady / tip loss / BEM formulation (an AeroDyn twin with one switch each would split it; it is named as the next measurement, not run). NO coupled run is designed to be launched here: if the follower plus axis become the production definition, the stored coupled follower run (11791380, N20) already gives the D cells to 0.06 pp (L199 (f)); the axis and the weights need no coupled run (post-processing of the same loads).

## 8. What would change a verdict (written before the numbers)

- G-dir or G-M0 failed: the C family is not a model of ours; the budget is not read; NOT EXPLAINED with the failed gate named.
- P7 contradicted (follower arm term above 0.70): the arm term in follower mode is not the shortening lever; its excess over 0.40 is reported as an unseparated realisation term and the class FORMULATION is withheld for that excess.
- `g_C` inside 0.2 pp with no cancelling pair: EXPLAINED. Predicted not to happen (P11).
