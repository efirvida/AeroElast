# sonata-style0-adoption T7 (S1, S3): the Zhou-configuration chain on the style-0 SONATA blade. COMPLETE result (short parts + the two long OLAF runs)

Short parts written 2026-12-21 ~17:10 (commit 711e8ae2, sections 0-6, kept as written except the rows marked UPDATED); long parts (sections 7-11) added 2026-12-22 by the resumed worker after jobs 11794930 / 11794932 / 11795418. Facts only: every number below is copied from a stored product of this directory or recomputed from raw inputs by `short_read/verify_short.py` / `short_read/verify_gate_rows.py` (stdlib, read-only, do not import the T7 tool; outputs `short_read/verify_*.out`, ALL PASS). No band, class limit or anchor was changed; classes are the ones pre-set in `README.md` 5.3 (0.2 pp for Z parts, 0.05 pp for band effects). Nothing is adopted; nothing is a verdict beyond what README 5.3 / 6 wrote. Labels: **R** re-measured by a job of this task; **D** derived by arithmetic (not a measurement); **N** not done.

**Declared uncertainty carried by every style-0 number (L11):** the blade is the T2 replicate-1 style-0 table (sha256 `18918648...853b`, SONATA mesh 400, 26 stations). Style-0 EI_edge is not mesh-converged at eta 0.45-0.50 (+1.41 % from mesh 300 to 400, +1.95 % from 400 to 500); eta 0.1 run-to-run scatter K 1.26e-5; net mesh mass excess within 0.5 % of M11 at 22 of 26 stations (0.10 +1.65 %, 0.20 +1.21 %), its stiffness effect unmeasured; `noadh` unscreened. Order-of-magnitude reading in README 5.3 (D, not measured): a 2 % edge-stiffness uncertainty is about 0.01-0.02 m of edge deflection, below the 0.05 pp limit. Everything is ONE mesh and one blade swap; nothing here is mesh-converged and no replicate of a style-0 OpenFAST run was made (one run per case, also the two OLAF runs).

## 0. State of the products (checked 2026-12-21 17:0x, `sacct`, file times, json parse, recomputation)

| item | job / product | state |
|---|---|---|
| deck gates G-C2 / G-K / G-S / G-S-rigid / G-T2-sha | `decks.json` (login, 11:17), 8 decks | R, all PASS; `decks.json` parses; every deck differs from its stored deck in exactly the blade file (README 2) |
| G-C1 old blade reproduces the stored run | 11794945 `s0t7_gate`, COMPLETED 0:0, 9:37 | R, PASS: 4 of 4 runs equal the stored `run.out` rows as text (401 / 401 / 6001 / 6001 rows, 1786 channels, max rel 0.0); re-checked outside the tool (`verify_gate_rows.out`) |
| R3 `flex_bem_lc`, R4 `rigid_bem_lc` (style 0) | 11794961 `s0t7_short`, COMPLETED 0:0, 4:20 (runs 2 min 51 s / 4 min 07 s from the job log; stored 2.7 / 3.7 min) | R; both `OpenFAST terminated normally`, t_end 60.00 / TMax 60; `means_style0.json` complete=true, run.out sha matches the record |
| C07 T86 band swaps | 11794970 `s0t7_c07`, COMPLETED 0:0, 6:20 (stored 6:35); `c07/{carrier,bands,table}.json`, `table_c07.*` | R; table recomputed from `t86/table.json` + `c07/table.json`: 16 of 16 rows equal |
| C06 T73 band swaps | 11794979 `s0t7_c06`, COMPLETED 0:0, 5:59 (stored 4:12); `c06/{of_sets_style0,gate_b0c,bands,table}.json`, `table_c06.*` | R; 32 of 32 rows recomputed equal. The `report` step and `read --stage c06` ran at 15:37 on the login node (3.5 h after the job, by the interrupted worker), as the sbatch header says |
| `table_z` | `table_z.{md,json}` | R + D (parts A / B are arithmetic on the measured means), recomputed independently: equal |
| `table_fc` (8 D rows) | `table_fc.{md,json}` written by job 11795418 (`s0t7_read`, `sequana_cpu_dev`, COMPLETED 0:0, 0:33) | **UPDATED: R**, six rows x two columns, recomputed independently (section 8). The INCOMPLETE version of 17:10 is kept in `short_read/pre_long/` |
| R1 `flex_w8`, R2 `flex_w8z` | 11794930 (9:39:54) / 11794932 (9:14:28), `sequana_cpu_long`, COMPLETED 0:0, 2026-12-21 11:21:26 -> 21:01:20 / 20:35:54 | **UPDATED: R**; the six validity checks of `PENDING_long.md` re-verified from the files (section 7) |
| D07 Z1-Z4, Z7-Z9; `flex_w1/w1z/w2/w4`; twins; reading (i) | - | **N** by design (README 3, 7): D07 compares to the paper; the others are outside S1's two runs and have no recorded duration (Q9, N10); `rigid_ed_*` are blade-independent (`CompElast 1`, 0 BeamDyn mentions) and stand |

No `STATUS.md` and no earlier `RESULT*.md` exist. Deviation from README 1, undocumented in `submit.log`: R1 / R2 run on `sequana_cpu_long` (`--time` 1-12:00:00 as pre-set), not `sequana_cpu_bigmem`; the reason is not on disk. Same binary, same decks (deck manifests checked OK at job start), so no numerical effect is expected; not shown. The pre-set `--time` of 36 h was not reached (both runs ended after about 9.5 h).

## 1. Controls first (all before any style-0 number is read)

* G-C2 / G-K / G-S: the style-0 decks differ from the stored decks in the blade file only; the rigid blade built by the tool's construction on the OLD blade reproduces the stored rigid blade byte for byte (G-K); the two blades differ in 6-number matrix lines only (G-S, G-S-rigid). PASS.
* G-C1: with the OLD blade the copied decks reproduce the stored runs as text, field by field: **difference 0.0 in 6001 + 6001 + 401 + 401 rows**. So any difference between a style-0 run and a stored run is the blade (and nothing else of the deck, the binary or the node).
* C07 G-R: the carrier profiles read back from the style-0 `run.out` (794 samples) equal the style-0 means to 0.0 (limits 1e-6). T86's own gates: stored flexible read, no-swap closure, rigid twin, twist (all five bands) and additivity PASS. One gate FAILS BY CONSTRUCTION and is not applied (README 6): the quoted-split gate (-13.477 / -7.058, +1.934 / +0.211) guards the old numbers. T86's own "Reading" in `c07/report.out` (P1 / P2 bands, "not decided", `gates_that_guard_the_reading_pass: false`) was written for the old carrier and is **not read**.
* C06 G-B0c': the style-0 `carrier_fo` D1-D3 (-3.91584 / -3.91584 / -12.36117) are within 0.0018 / 0.0018 / 0.0008 pp of T84's corrected q0 (limit 0.05): PASS. T73's replay closure, rigid twin and twist gates and the additivity residual (1.2e-4 pp, limit 0.05) PASS; the L178 (f) reproduction gate FAILS BY CONSTRUCTION (old carrier; README 6), not applied.
* Rigid twin: style-0 `rigid_bem_lc` against the stored one: thrust -0.00070 %, power -0.00011 %, torque -0.00011 %. With the stored rigid twin instead the thrust / power D would be -13.4864 / -6.7781 pp (style-0 twin -13.4858 / -6.7780): the new mass does not matter at the row level (same as Q6 in L12).
* Drift of the last revolution (style 0): thrust -0.0018 %, power -0.0015 % per revolution (the printed `%%` in `read_z.out` / `table_z.md` is a cosmetic double percent sign in an f-string of `cmd_read`, not a number).

## 2. Configuration and mesh each number was measured on (read from the job logs / decks, not assumed)

* **Z5 / Z6 (R3, R4):** OpenFAST 5.0.0 double precision, serial binary, ElastoDyn + BeamDyn (`CompElast 2`) + AeroDyn BEM, loose coupling, DT 0.01 s, TMax 60 s, InterpOrder 2, gravity 0, tilt 0 / precone 0 (Zhou 0 / 0), mean over the last whole revolution (794 samples). BeamDyn: 1 member, 50 key points, element order 10, trapezoidal quadrature refine 2 (same as stored); blade = T2 replicate 1 (26 stations from SONATA mesh 400), rigid twin = same blade, stiffness x1e3, mass as the blade. "Ours" = the stored T71 value, run 11792251, **N20**: `chord_divisions=20`, 33,091 nodes (the `Nodes` table of `solid.log`; the log also prints 38,485 in the adjacency-graph line before the merge, not resolved here), gravity on, `kg_use_deformed_coords False`. Zhou = Table 6 (-13.043478 / -8.379888 pp). Ours gravity on, OpenFAST gravity off: as README 4 states.
* **C07:** field = the same T71 run (N20, 33,091 nodes), snapshot `l5_t69/snap` (HEAD 1d906bfa), CCBlade integral, strips per band inboard / W1 / W2 / W3 = 24 / 10 / 9 / 10, bands 0.5 / 0.7 / 0.875 r/R, carrier profiles = the style-0 `flex_bem_lc` of R3. T86 recipe, tool unchanged.
* **C06:** field = run 11790528 (T64, coned q0 configuration), **N20**, `chord_divisions=20`, 33,091 nodes, snapshot `l5_t64/snap60` (HEAD fa9f6513 + uncommitted T64 tree), nodal at X+U and CCBlade (diagnostic), same strips / bands. Carrier `carrier_fo`: flexible = T84's own style-0 OpenFAST runs `t84/style0/ref_dt0025|dt00125/flex` (tilt -6, precone -4, DT 0.0025 / 0.00125, TMax 60), whose blade is **T84's style-0 table (sha `cb24f944...`), not the T2 replicate** (they differ at eta 0.1 only, K 9.3e-6; T3 X1 measured <= 8e-5 % on every flexible row); rigid = the stored `t44/ref_dt*/rigid` runs (blade `fc143a7d...`, the style-2 MASS; L12 measured the rigid q0 insensitive to it, +0.0001 %).
* C06 and C07 are different configurations (coned q0, DT 0.0025 / 0.00125 versus Zhou 0 / 0, DT 0.01, loose). **Their numbers are never compared with each other.** Within each, style 2 and style 0 use the identical N20 field; only the OpenFAST-side carrier changed.

## 3. Z5 / Z6: style 2 (stored) beside style 0 (pp of rigid; metric: D = 100 (flexible / rigid - 1) of OpenFAST loose BEM; reference Zhou Table 6; part A = ours - OpenFAST, part B = OpenFAST - Zhou; class limit 0.2 pp = S5 L185 (1)). R, A / B by arithmetic

| row | quantity | style 2 | style 0 | change | class |
|---|---|---|---|---|---|
| Z5 thrust | OpenFAST D (ours -11.5427, Zhou -13.0435) | -13.4772 | -13.4858 | -0.0086 | - |
| Z5 | A = ours - OpenFAST | +1.9345 | +1.9431 | +0.0086 | unchanged |
| Z5 | B = OpenFAST - Zhou | -0.4337 | -0.4423 | -0.0086 | unchanged |
| Z6 power | OpenFAST D (ours -6.8471, Zhou -8.3799) | -7.0580 | -6.7780 | +0.2801 | - |
| Z6 | A | +0.2109 | -0.0691 | -0.2801 | crosses the resolution (new inside +-0.2) |
| Z6 | B | +1.3218 | +1.6019 | +0.2801 | moved (same sign) |

OpenFAST rotor and tips (last revolution), style 2 -> style 0: thrust 2.196068 -> 2.195834 MN (-0.011 %), power 15.258054 -> 15.304018 MW (+0.301 %), tip flap +14.4952 -> +13.6756 m, edge -1.5100 -> -1.4308 m, tip rotation -3.7040 -> -3.8307 deg. Ours (T71 stored; axis read z 117 / production tip strip, from `prediction.out`): flap +13.778, edge -1.392, twist -3.764: the OpenFAST flap moves from 0.717 m above ours to 0.103 m below it.
**A + B is the same number in both columns by construction (+1.5008 pp thrust, +1.5328 pp power = ours - Zhou, independent of the OpenFAST blade)** (D, `verify_short.out`): the blade swap only redistributes the stored gap between A and B.

## 4. C07 (Zhou 0 / 0 field, CCBlade integral; effect = variant minus ours, pp of rigid; class limit 0.05 pp = additivity limit of T73 / T86). R

| band swapped for OpenFAST's | channel | style 2 (T86) | style 0 | change | class |
|---|---|---|---|---|---|
| flap (whole span) | D3 thrust / D1 power | -0.3731 / -0.5545 | +0.0292 / +0.0559 | +0.402 / +0.610 | crosses the resolution / sign changed |
| edge | D3 / D1 | -0.0340 / -0.0941 | -0.0001 / -0.0011 | +0.034 / +0.093 | unchanged / moved |
| W1 (0.5-0.7 R) | D3 / D1 | -0.7875 / -0.1893 | -0.8365 / -0.2059 | -0.049 / -0.017 | unchanged / unchanged |
| W2 (0.7-0.875 R) | D3 / D1 | -0.6792 / -0.2181 | -0.8811 / -0.3138 | -0.202 / -0.096 | moved / moved |
| W3 (0.875 R-tip) | D3 / D1 | +0.4380 / +0.3609 | +0.2456 / +0.2322 | -0.192 / -0.129 | moved / moved |
| inboard | D3 / D1 | -0.0860 / -0.0129 | -0.0802 / -0.0119 | +0.006 / +0.001 | unchanged / unchanged |
| whole twist | D3 / D1 | -1.1156 / -0.0599 | -1.5530 / -0.2999 | -0.437 / -0.240 | moved / moved |

W1 + W2 (D3): -1.4668 -> -1.7176 pp. Share of the thrust part A closed by flap + edge + whole twist: 0.787 -> 0.784 (style 0 part A = +1.9431; whole twist alone 0.799). For D1 part A is now -0.069 pp (inside the 0.2 pp resolution): the tool's shares for D1 are "n/r".

## 5. C06 (coned field of run 11790528, N20; same definitions; class limit 0.05 pp). R. D3 thrust, then D1 power, CCBlade integral (the nodal definition, the one S5 judges, is in `table_c06.md` and moves the same way)

| band | D3 style 2 -> style 0 | change / class | D1 style 2 -> style 0 | change / class |
|---|---|---|---|---|
| flap | -0.3055 -> -0.0217 | +0.284 moved | -0.5029 -> -0.0302 | +0.473 moved |
| edge | -0.0223 -> -0.0028 | +0.020 unchanged | -0.0620 -> -0.0086 | +0.053 moved |
| W1 | -0.8456 -> -0.9054 | -0.060 moved | -0.2411 -> -0.2641 | -0.023 unchanged |
| W2 | -0.4973 -> -0.7241 | -0.227 moved | -0.1452 -> -0.2680 | -0.123 moved |
| W3 | +0.7724 -> +0.5592 | -0.213 moved | +0.6742 -> +0.5173 | -0.157 moved |
| inboard | -0.1005 -> -0.0962 | +0.004 unchanged | -0.0170 -> -0.0162 | +0.001 unchanged |
| whole twist | -0.6711 -> -1.1666 | -0.496 moved | +0.2707 -> -0.0311 | -0.302 crosses the resolution |

Nodal D3 whole twist -0.6673 -> -1.1597. The T73 "share of the S5 gap" columns refer to the old carrier and are not read.

## 6. Prediction against measurement (README 5.2 was a D estimate scaled from T84's q0 response; "order of magnitude only"; no verdict is attached)

* Held: OpenFAST tips (flap 13.6754 predicted / 13.6756 measured; edge -1.4285 / -1.4308; twist -3.8279 / -3.8307); C07 flap swap sign flips to about zero (+0.0535 / +0.0292); W1 (-0.8342 / -0.8365); C06 W1 CCBlade D3 (-0.8974 / -0.9054), W2 (-0.7382 / -0.7241); no sign change of Z5 parts.
* Did not hold: **Z5 OpenFAST D change -0.186 predicted / -0.009 measured; Z6 +0.046 predicted / +0.280 measured; Z6 part A +0.165 predicted / -0.069 measured (a sign crossing the README said was not expected)**. The cause is the rotor response: flexible thrust moved -0.011 % (T84's q0 -0.22 %) and flexible power +0.301 % (q0 +0.05 %); the assumption "the Zhou configuration scales as q0" failed for the rotor quantities, not for the tips. Not diagnosed further (no stiffness-only / mass-only swap was run).
* Partly: C07 W2 (-0.8447 predicted / -0.8811), inboard (-0.0954 / -0.0802), W1 + W2 (-1.6789 / -1.7176); C06 flap (-0.0109 / -0.0217), edge (-0.0084 / -0.0028), W3 (+0.6269 / +0.5592). C07 W3 was not predicted (+0.2456 measured).


## 7. Long runs R1 / R2: validity and configuration (the six checks re-verified from the files by `long_read/verify_long.py`, stdlib, read-only; ALL PASS; `long_read/verify_long.out`)

1. `sacct -D -X`: one row per job, 11794930 and 11794932 COMPLETED 0:0, both Start 2026-12-21T11:21:26 (no later restart start), read job 11795418 COMPLETED 0:0.
2. "start from t = 0" once, "restart run" zero times in each job log. 3. `end ... rc 0 ... last time 318.0000`, TMax 318.00 in each `run.fst`, last printed row of each `run.out` at t = 318.0000. 4. `OpenFAST terminated normally` exactly once in each `run.log`. 5. README + six deck lines `OK` (the blade included) and `G-C1 gate_prefix.json pass true` in both job logs. 6. README sha256 `e1ad333b...ef22`. The read log shows README OK, both `sacct` lines COMPLETED 0:0, `read rc 0`; `means_style0.json` has 4 cases and the `flex_bem_lc` / `rigid_bem_lc` records are identical to `short_read/pre_long/`; `complete=True`, `t_end` 318.00 for both new cases. (My first run of the checker failed check 3 twice because I read the last 4 kB of a 30 kB row; the checker, not the data, was wrong; fixed and re-run, no data touched.)

| | R1 `flex_w8` | R2 `flex_w8z` |
|---|---|---|
| job, partition, node | 11794930, `sequana_cpu_long` (README pre-set `sequana_cpu_bigmem`: deviation, reason not on disk), `sdumont6147`, `--nodes=1 --ntasks=8`, cpuset 25-32 | 11794932, same node, cpuset 0,41-47 |
| binary | OpenFAST 5.0.0 double, OpenMP, "number of threads: 8/8", sha256 `45dc3880e295...` (printed in the job log, as stored) | same |
| times | start 11:21:28, G-C1 passed and "start from t = 0" 11:34:29, end 21:01:20; run wall 34,011 s (9 h 26 min 51 s); Elapsed 9:39:54 (includes the 13 min wait for the gate); "Total Real Time" 0.39364 days; stored original 8:59:07 (11785568) | end 20:35:54; run wall 32,485 s (9 h 01 min 25 s); Elapsed 9:14:28; 0.37597 days; stored original 10:03:05 (11785569) |
| deck (diff against the stored deck = the blade file only, G-C2) | `run.fst`: TMax 318 s, DT 0.01, `CompElast 2` (ElastoDyn + BeamDyn), `CompAero 2`, `Wake_Mod 3` (OLAF), gravity 0, PreCone 0, ShftTilt 0 (Zhou 0 / 0); OLAF: wake 8 D (36 rev), near wake only, 2196 near-wake panels (274 free), DTfvw 0.13 s, WakeRegFactor 0.6, WingRegFactor 0.6; BeamDyn 50 key points, element order 10, T2 style-0 blade (SONATA mesh 400, 26 stations) | the same deck; WakeRegFactor 0.4, WingRegFactor 0.7 (Zhou's set) |
| means (last whole revolution, 794 samples) | thrust 2.251121 MN, power 15.79832 MW, tip flap +14.0159 m, edge -1.4592 m, twist -3.8746 deg; last-revolution drift +0.0027 / +0.0067 % per rev (thrust / power; style 2 -0.0047 / -0.0112) | 2.218096 MN, 15.16640 MW, +13.6067 m, -1.3936 m, -3.8612 deg; drift -0.0013 / -0.0030 (style 2 +0.0041 / +0.0099) |
| style 2 -> style 0 | thrust -0.323 %, power -0.173 %, flap -0.887 m, edge +0.087 m, twist -0.132 deg | thrust -0.239 %, power +0.079 %, flap -0.851 m, edge +0.081 m, twist -0.129 deg |

The OLAF side has no shell mesh: its discretisation is the 26-station BeamDyn blade (SONATA mesh 400), DT 0.01 s, DTfvw 0.13 s, 8 D wake; wake length and regularisation are a bracket and not converged (T38 15.5). `rigid_ed_w8` / `rigid_ed_w8z` are the stored style-2 runs (blade-independent: `CompElast 1`, README 3; established from the decks, not by a run).

## 8. `table_fc`: the six 8 D rows, style 2 -> style 0 (R; recomputed independently, all 12 terms and 6 verdicts equal the tool's; style-2 terms equal the stored `t38/coupled.json` to 1e-9)

Definitions (README 4; T38 README 14.4, `coupled_term` / `coupled_verdict`, no allowance, slack 1e-12): term F_c(s) for s = w8 (guideline regularisation 0.6 / 0.6) and w8z (Zhou's 0.7 / 0.4), positive = moves ours toward Zhou. Delta rows: D(flex_bem_lc, rigid_bem_lc) - D(flex_<s>, rigid_ed_<s>) in pp of rigid; flexible power 100 (P_bem - P_olaf) / 14.76 MW in % of Zhou; tip flap = bem - olaf (m, OLAF lowers it), tip edge and tip twist = olaf - bem (m, deg). Verdict: DOES = the term reaches the gap in EVERY set; DOES NOT = no set reaches it; NOT DECIDED = one set reaches and the other does not. Class of a delta row (README 5.3): unchanged = |new - old| <= 0.2 pp and same sign, moved = larger. Rows without a resolution (flexible power, tips) have no class. BEM side = the style-0 `flex_bem_lc` / `rigid_bem_lc` of R3 / R4 for the style-0 column and the stored ones for the style-2 column; OLAF side as in section 7.

| row | gap | term w8 style 2 -> 0 | share of gap (style 0) | term w8z style 2 -> 0 | share (style 0) | verdict style 2 -> style 0 | class of the change |
|---|---|---|---|---|---|---|---|
| delta_thrust [pp] | +2.3380 | -1.0364 -> -0.7619 (+0.2745) | -32.6 % | -1.6793 -> -1.4768 (+0.2025) | -63.2 % | DOES NOT -> DOES NOT | moved / moved |
| delta_power [pp] | +3.3883 | +0.5537 -> +0.9939 (+0.4402) | +29.3 % | -2.0674 -> -1.8623 (+0.2050) | -55.0 % | DOES NOT -> DOES NOT | moved / moved |
| flex_power [% of Zhou] | +5.5373 | -3.8461 -> -3.3489 (+0.4972) | -60.5 % | +0.7021 -> +0.9324 (+0.2303) | +16.8 % | DOES NOT -> DOES NOT | - |
| tip_flap [m] | +0.0652 | -0.4079 -> -0.3403 (+0.0676) | -521.9 % | +0.0373 -> +0.0688 (+0.0315) | +105.6 % | DOES NOT -> **NOT DECIDED** | - |
| tip_edge [m] | +0.1938 | -0.0361 -> -0.0284 (+0.0077) | -14.7 % | +0.0356 -> +0.0372 (+0.0016) | +19.2 % | DOES NOT -> DOES NOT | - |
| tip_twist [deg] | +0.1663 | -0.0391 -> -0.0440 (-0.0049) | -26.5 % | -0.0284 -> -0.0305 (-0.0022) | -18.4 % | DOES NOT -> DOES NOT | - |

The gaps (ours gravity on minus Zhou) are the T38 constants and, as README 4 pre-set, unchanged. **They are not the T71 reference of Z5 / Z6**: `OURS["on"]` of `tools/l5tw_t38_fluid_term.py` (flexible thrust 2.2721 MN, flexible power 15.5773 MW, flap 13.9252 m; delta thrust -10.705 pp, delta power -4.992 pp) against T71's -11.543 / -6.847 pp and flap 13.778 m. So the fc gaps (+2.338 / +3.388 pp) and the Z gaps (+1.501 / +1.533 pp) are different numbers for the same rows, and README 4 first bullet ("everything of ours is the T71 / T65 / T64 stored value") and its 8 D bullet ("gaps ... unchanged") are not consistent with each other. Nothing was changed after seeing data; the 8 D verdicts are read against the pre-set gaps.

## 9. Findings against the pre-set expectation (README 5.2 item 6: "expected movement of the delta terms ... below about 0.2 pp and no verdict is expected to change (all DOES NOT stays). A moved verdict would be a finding.")

* **Both delta rows moved in both columns, beyond 0.2 pp** (class "moved", same sign as before): delta_thrust +0.2745 (w8) / +0.2025 (w8z), delta_power +0.4402 / +0.2050 pp. The w8z moves clear the line by 0.0025 and 0.0050 pp only (a class by the pre-set limit, not a robust one); the w8 moves clear it by 0.07 and 0.24 pp. No delta row's verdict changed, and no term reaches its gap (shares -32.6 / -63.2 % and +29.3 / -55.0 %).
* **One verdict changed: tip_flap, DOES NOT -> NOT DECIDED** (1 of 6 rows). The expectation "no verdict changes" did not hold.
* Why the "the blade effect largely cancels" expectation (labelled G in the README, an analogy, no arithmetic behind it) did not hold, measured (D, `long_read/verify_long.out`): term = D_bem - D_olaf and the rigid_ed denominators are stored, so a term moves by the change of D_bem minus the change of D_olaf. D_bem moved -0.0086 (thrust) and +0.2801 (power) pp (section 3); D_olaf moved -0.2832 / -0.2111 (thrust, w8 / w8z) and -0.1601 / +0.0750 (power). The loose BEM thrust fell -0.011 % and its power rose +0.301 %; the OLAF 8 D thrust fell -0.323 % / -0.239 % and its power moved -0.173 % / +0.079 %. The tips do move together (flap -0.820 BEM against -0.887 / -0.851 OLAF; edge +0.079 against +0.087 / +0.081; twist -0.127 against -0.132 / -0.129). So the BEM and the OLAF rotor loads respond differently to the same blade swap while the tips respond alike. The cause is NOT diagnosed (no stiffness-only or mass-only swap, no OLAF-on-BEM-loads probe was run).
* The other five rows keep DOES NOT; the shares of their terms in the style-0 column are listed in section 8 (the largest positive one is +29.3 % of the gap, delta_power w8; flexible power w8z +16.8 %, tip_edge w8z +19.2 %).

**What "NOT DECIDED" means for tip_flap, from the README's own definitions.** Row tip_flap: gap +0.0652 m (ours tip flap, gravity on, minus Zhou's, positive = ours is too high). The term of a set is `bem - olaf` of the tip flap = how far replacing the loose BEM by the coupled 8 D OLAF lowers the flexible tip, per regularisation set. Set w8 (guideline 0.6 / 0.6): bem 13.6756 - olaf 14.0159 = **-0.3403 m**: OLAF raises the tip, the wrong direction, far below the gap. Set w8z (Zhou 0.7 / 0.4): 13.6756 - 13.6067 = **+0.0688 m**, which is **0.0036 m (5.6 % of the gap) above** the gap +0.0652, so by the inclusive rule with slack 1e-12 it "reaches" it. The rule says DOES only if EVERY set reaches the gap and DOES NOT if none does; one set reaching and the other not is NOT DECIDED. In style 2 the w8z term was +0.0373 m (57 % of the gap; 0.0279 m short), so the verdict was DOES NOT. The change comes from the w8z term gaining +0.0315 m (the BEM tip fell 0.820 m, the OLAF w8z tip 0.851 m) and crossing the gap by 3.6 mm; the w8 set stays 0.405 m away. The README gives the tip rows no resolution, so the 3.6 mm margin cannot be judged against one, and none was invented or widened: the printed `CHANGED` only compares with the style-2 verdict of `t38/coupled.json` (DOES NOT), while T38's own L116 comparison column already said NOT DECIDED for this row (README 5.1). Which regularisation set is the physical one is not decided by this row: the two sets differ by 0.409 m in the OLAF tip flap (14.016 m with 0.6 / 0.6, 13.607 m with 0.7 / 0.4), 6.3 times the gap.

## 10. Z5 / Z6 attribution as it now stands (nothing is attributed to a cause)

Measured: with the style-0 blade (a) the Z5 thrust split of the +1.5008 pp gap is unchanged at the 0.2 pp resolution (A +1.934 -> +1.943, B -0.434 -> -0.442) and Z6's split moves 0.28 pp (A +0.211 -> -0.069, B +1.322 -> +1.602); (b) the band swaps of C06 / C07 keep the twist bands as the carriers of part A and the flap swap stops carrying it (sections 4-5); (c) replacing the loose BEM by the coupled 8 D OLAF changes OpenFAST's own D, and the six F_c rows do not reach their pre-set gaps in either set (DOES NOT x5, NOT DECIDED x1, section 8).
Arithmetic, label D, NOT a pre-set row (no class, no verdict; `long_read/derive_z_olaf.out`): the Z split with the OLAF pair in place of the BEM pair, A = ours (T71) - D_olaf, B = D_olaf - Zhou.

| | D style 2 -> 0 | A style 2 -> 0 | B style 2 -> 0 |
|---|---|---|---|
| Z5 thrust, BEM loose | -13.4772 -> -13.4858 | +1.9345 -> +1.9431 | -0.4337 -> -0.4423 |
| Z5, OLAF 8 D w8 | -12.4407 -> -12.7239 | +0.8981 -> +1.1812 | +0.6028 -> +0.3196 |
| Z5, OLAF 8 D w8z | -11.7979 -> -12.0090 | +0.2552 -> +0.4663 | +1.2456 -> +1.0345 |
| Z6 power, BEM loose | -7.0580 -> -6.7780 | +0.2109 -> -0.0691 | +1.3218 -> +1.6019 |
| Z6, OLAF 8 D w8 | -7.6117 -> -7.7718 | +0.7646 -> +0.9247 | +0.7682 -> +0.6081 |
| Z6, OLAF 8 D w8z | -4.9907 -> -4.9156 | -1.8564 -> -1.9315 | +3.3892 -> +3.4643 |

Reading of the arithmetic only: which side of "ours minus OpenFAST" or "OpenFAST minus Zhou" the +1.50 / +1.53 pp sits on depends on the flexible-OpenFAST set chosen (BEM, OLAF w8, OLAF w8z) and, for Z6, changes sign between the OLAF sets; the blade swap moves each of these splits by 0.0-0.3 pp. Between the two OLAF sets the split moves by 0.7 pp (Z5 part A +1.181 / +0.466) and 2.9 pp (Z6 part A +0.925 / -1.932) in style 0, against 0.0-0.3 pp for the blade swap within one set. The Z5 / Z6 attribution therefore stays OPEN: the arithmetic shows the split depends on which OpenFAST wake / regularisation set is read, and neither the fc rows nor this table say why.
NOT shown: any cause of part B or of the OLAF-set dependence; which wake length or regularisation is physical (8 D wake and the two regularisation sets are a bracket, not converged, T38 15.5; DTfvw 0.13 s and DT 0.01 s not varied); mesh convergence of any number (ours N20 only; OpenFAST on the SONATA mesh 400 table); the spread between runs (ONE run per case, no replicate; the last-revolution drift 0.001-0.007 % per rev is the only noise figure, and the OLAF thrust moves 0.24-0.32 %); which blade property (stiffness, mass, twist) moves Z6 or the OLAF / BEM difference; the twin-vs-coupled offset (reading (i)), `flex_w1/w1z/w2/w4` and the packed-job twins (not run); the nodal definition of the Zhou configuration; that any row of section 8 is a Z5 / Z6 cause. DECLARED UNCERTAINTY (L11) applies to every style-0 number: EI_edge not mesh-converged at eta 0.45-0.50 (+1.41 % 300 -> 400, +1.95 % 400 -> 500), eta 0.1 scatter K 1.26e-5, net mass mesh excess within 0.5 % of M11 at 22 of 26 stations (0.10 +1.65 %, 0.20 +1.21 %), `noadh` unscreened, SONATA mesh 400 throughout. The result is a reading on the adopted table, not a validation of it, and nothing is adopted.

## 11. Reading provenance (README evidence, README 6 gates; sections 7-10 add the long runs)

`README.md` (11:14:30) and `README.sha256` (11:14:37, value `e1ad333b...ef22`) precede the first sbatch file (11:18:32), the first submission (11:18:38) and the first job start (11:21:26); `prediction.py` / `.out` (11:13:08 / 09) precede the README and their sha256 match the values the README quotes (`4a6b731c...`, `f40de8af...`). The README's sha is embedded in all six sbatch files and every one of the six job logs prints `README.md: OK`; the README on disk still hashes to it. NOT shown: that mtimes are unaltered (no commit, no external timestamp; the README is untracked), the order of authoring and hashing inside the 7 s between README and sha file, and that the README text was complete before the first run (the sha only proves it has not changed since it was stamped). `tools/sonata_style0_t7.py` was last modified 11:47:39, after the jobs that ran its `gate-prefix` (11:34) and `means` (11:42) commands and 7 s after C07 started; it is untracked, no earlier copy exists, so what changed between is not observable. The gate and the Z / C06 / C07 tables were therefore recomputed outside the tool (ALL PASS), and `scripts/slurm/sonata_style0_t7_read.sbatch` (modified 15:37:50) was only read by me and was then used unmodified by job 11795418 (sha256 `1a4815c0...` equals the short-parts manifest; the tool's sha256 `00e865d9...` too, and the test file's mtime is unchanged). The tool, its test and the six sbatch files are untracked; HEAD at the README was `9ff75b4e`, at the long read `876c0756` (short parts committed as 711e8ae2).

Long-run read (added): the tool's `means` / `read --stage fc` ran in job 11795418 (0:33); its output was recomputed outside the tool by `long_read/verify_long.py` (checks, 12 terms, 6 verdicts) and `long_read/derive_z_olaf.py` (D arithmetic). No change was made to the tool or the test; RED / GREEN not applicable. Tests: `scripts/aeroenv.sh python -m pytest tools/tests/test_sonata_style0_t7.py -q -p no:cacheprovider`: 23 passed.
Manifest of the short products: `short_read/manifest_short.sha256`; pre-long copies: `short_read/pre_long/`.

## 12. Scratch occupied (not deleted)

`$SCRATCH/tmp/sonata_style0/t7/`: 27 GB (`du -sh`) of the 1.4 PB `/scratch` filesystem (88 % used). `flex_w8` 13 GB and `flex_w8z` 13 GB (each: 39 checkpoints `run.*.chkp` of 332 MB = about 12.1 GiB, `run.out` 921 MB, `run.log` 12 kB, 8 input files), the four 60 s BEM runs `flex_bem_lc`, `rigid_bem_lc`, `old_flex_bem_lc`, `old_rigid_bem_lc` 174 MB each, the 4 s prefixes `pre_flex_w8`, `pre_flex_w8z` 12 MB each, seven `job-<id>` TMPDIRs (4 kB each), `rigid_blade_style0.dat`, and the symlink `common -> $SCRATCH/l5_twoway/t3/common` (0). `logs/sonata_style0/t7/` 764 kB (before this result). The checkpoints are only needed for a RESUME; the parent / user decides on removal.
