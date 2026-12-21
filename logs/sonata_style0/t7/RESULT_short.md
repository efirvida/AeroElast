# sonata-style0-adoption T7, SHORT parts: result (S1, S3). The two long OLAF runs are NOT read.

Written 2026-12-21 ~17:10 by the resumed worker. Facts only: every number below is copied from a stored product of this directory or recomputed from raw inputs by `short_read/verify_short.py` / `short_read/verify_gate_rows.py` (stdlib, read-only, do not import the T7 tool; outputs `short_read/verify_*.out`, ALL PASS). No band, class limit or anchor was changed; classes are the ones pre-set in `README.md` 5.3 (0.2 pp for Z parts, 0.05 pp for band effects). Nothing is adopted; nothing is a verdict beyond what README 5.3 / 6 wrote. Labels: **R** re-measured by a job of this task; **D** derived by arithmetic (not a measurement); **N** not done.

**Declared uncertainty carried by every style-0 number (L11):** the blade is the T2 replicate-1 style-0 table (sha256 `18918648...853b`, SONATA mesh 400, 26 stations). Style-0 EI_edge is not mesh-converged at eta 0.45-0.50 (+1.41 % from mesh 300 to 400, +1.95 % from 400 to 500); eta 0.1 run-to-run scatter K 1.26e-5; net mesh mass excess within 0.5 % of M11 at 22 of 26 stations (0.10 +1.65 %, 0.20 +1.21 %), its stiffness effect unmeasured; `noadh` unscreened. Order-of-magnitude reading in README 5.3 (D, not measured): a 2 % edge-stiffness uncertainty is about 0.01-0.02 m of edge deflection, below the 0.05 pp limit. Everything is ONE mesh and one blade swap; nothing here is mesh-converged and no replicate of a style-0 OpenFAST run was made.

## 0. State of the products (checked 2026-12-21 17:0x, `sacct`, file times, json parse, recomputation)

| item | job / product | state |
|---|---|---|
| deck gates G-C2 / G-K / G-S / G-S-rigid / G-T2-sha | `decks.json` (login, 11:17), 8 decks | R, all PASS; `decks.json` parses; every deck differs from its stored deck in exactly the blade file (README 2) |
| G-C1 old blade reproduces the stored run | 11794945 `s0t7_gate`, COMPLETED 0:0, 9:37 | R, PASS: 4 of 4 runs equal the stored `run.out` rows as text (401 / 401 / 6001 / 6001 rows, 1786 channels, max rel 0.0); re-checked outside the tool (`verify_gate_rows.out`) |
| R3 `flex_bem_lc`, R4 `rigid_bem_lc` (style 0) | 11794961 `s0t7_short`, COMPLETED 0:0, 4:20 (runs 2 min 51 s / 4 min 07 s from the job log; stored 2.7 / 3.7 min) | R; both `OpenFAST terminated normally`, t_end 60.00 / TMax 60; `means_style0.json` complete=true, run.out sha matches the record |
| C07 T86 band swaps | 11794970 `s0t7_c07`, COMPLETED 0:0, 6:20 (stored 6:35); `c07/{carrier,bands,table}.json`, `table_c07.*` | R; table recomputed from `t86/table.json` + `c07/table.json`: 16 of 16 rows equal |
| C06 T73 band swaps | 11794979 `s0t7_c06`, COMPLETED 0:0, 5:59 (stored 4:12); `c06/{of_sets_style0,gate_b0c,bands,table}.json`, `table_c06.*` | R; 32 of 32 rows recomputed equal. The `report` step and `read --stage c06` ran at 15:37 on the login node (3.5 h after the job, by the interrupted worker), as the sbatch header says |
| `table_z` | `table_z.{md,json}` | R + D (parts A / B are arithmetic on the measured means), recomputed independently: equal |
| `table_fc` (8 D rows) | `table_fc.{md,json}`, 15:37 | **N**: all six rows INCOMPLETE (needs `flex_w8`, `flex_w8z`); not a measurement. Copy kept in `short_read/pre_long/` before the long read overwrites it |
| R1 `flex_w8`, R2 `flex_w8z` | 11794930 / 11794932, RUNNING on `sequana_cpu_long` since 11:21:26 (5:45 at 17:07; `run.*.chkp` at 232 s / 240 s of 318 s) | in progress; see `PENDING_long.md` |
| D07 Z1-Z4, Z7-Z9; `flex_w1/w1z/w2/w4`; twins; reading (i) | - | **N** by design (README 3, 7): D07 compares to the paper; the others are outside S1's two runs and have no recorded duration (Q9, N10); `rigid_ed_*` are blade-independent (`CompElast 1`, 0 BeamDyn mentions) and stand |

No `STATUS.md` and no earlier `RESULT*.md` exist. Deviation from README 1, undocumented in `submit.log`: R1 / R2 run on `sequana_cpu_long` (`--time` 1-12:00:00 as pre-set), not `sequana_cpu_bigmem`; the reason is not on disk. Same binary, same decks (deck manifests checked OK at job start), so no numerical effect is expected; not shown.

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

## 7. What the short parts can and cannot say about the Z5 / Z6 attribution (stays OPEN until 11794930 / 11794932 are read)

Can (measured, one blade swap, one mesh, one configuration):
* Z5: the style-0 blade does not move the split of the +1.5008 pp gap (A +1.9431, B -0.4423; change 0.009 pp, class unchanged). The tips of OpenFAST fall onto ours, so the flap swap closes nothing (+0.029 pp) while the OpenFAST-twist swap (W1 + W2 + W3) still carries the part A (whole twist 0.799 of +1.9431, 0.787 before).
* Z6: the split of the +1.5328 pp gap changes by 0.28 pp (A +0.211 -> -0.069, B +1.322 -> +1.602), just beyond the 0.2 pp resolution; on the style-0 blade OpenFAST's own power D (-6.778) is within 0.07 pp of ours (-6.847), so in arithmetic the whole Z6 gap sits in part B. That is arithmetic on stored numbers, not a cause.
* The share of the thrust part A closed by flap + edge + whole twist is the same (0.787 -> 0.784) while its composition moved: flap -0.373 -> +0.029 pp, whole twist -1.116 -> -1.553 pp, W1 + W2 -1.467 -> -1.718 pp (C07); C06 moves the same way (W2 and whole twist more negative, W3 smaller).
Cannot:
* Anything about the BEM -> OLAF (8 D wake) term of Z5 / Z6: the F_c rows `delta_thrust`, `delta_power` and the other four need R1 and R2 (`table_fc` is INCOMPLETE, not a result).
* The cause of part B (OpenFAST minus Zhou) beyond the arithmetic; convergence of any number; which property of the style-0 blade (stiffness, mass, twist) moves Z6; whether the 0.28 pp Z6 move is outside the run-to-run spread of OpenFAST (no replicate; last-revolution drift 0.0015 % is the only noise figure).
* Additivity of the swaps beyond the 0.05 pp check (C06 residual 1.2e-4 pp; C07 additivity gate PASS), and the nodal definition of the Zhou configuration (not done).
* Any adoption: the result is a reading on the adopted table with the declared uncertainty (L11), not a validation of it.

## 8. Reading provenance (README evidence, README 6 gates)

`README.md` (11:14:30) and `README.sha256` (11:14:37, value `e1ad333b...ef22`) precede the first sbatch file (11:18:32), the first submission (11:18:38) and the first job start (11:21:26); `prediction.py` / `.out` (11:13:08 / 09) precede the README and their sha256 match the values the README quotes (`4a6b731c...`, `f40de8af...`). The README's sha is embedded in all six sbatch files and every one of the six job logs prints `README.md: OK`; the README on disk still hashes to it. NOT shown: that mtimes are unaltered (no commit, no external timestamp; the README is untracked), the order of authoring and hashing inside the 7 s between README and sha file, and that the README text was complete before the first run (the sha only proves it has not changed since it was stamped). `tools/sonata_style0_t7.py` was last modified 11:47:39, after the jobs that ran its `gate-prefix` (11:34) and `means` (11:42) commands and 7 s after C07 started; it is untracked, no earlier copy exists, so what changed between is not observable. The gate and the Z / C06 / C07 tables were therefore recomputed outside the tool (ALL PASS), and `scripts/slurm/sonata_style0_t7_read.sbatch` (modified 15:37:50, not read by the running jobs) was only read. The tool, its test and the six sbatch files are untracked; HEAD at the README was `9ff75b4e`, now `f2de3150`.

Tests: `scripts/aeroenv.sh python -m pytest tools/tests/test_sonata_style0_t7.py -q -p no:cacheprovider`: 23 passed (no change was made to the tool or the test; RED / GREEN not applicable).
Manifest of the short products: `short_read/manifest_short.sha256`; pre-long copies: `short_read/pre_long/`.
