# L5 two-way T137: RESULT (2026-12-27)

Pre-set: `README.md`, md5 `cb3b85cdb4eaf20fccfe7f3457519282` (`PRESET.md5`), unchanged when job 11801606 printed it. Mesh: N20 chord-scaled
(`chord_divisions: 20`) of run `t126/ring_n20-11800098`, corrected mesher f7f18809; one mesh, no convergence statement.

## 1. Jobs

| job | step | partition | state | elapsed | tree |
|---|---|---|---|---|---|
| 11801606 | regen + the four tests | sequana_cpu_dev, `--ntasks=8` | COMPLETED 0:0 | 9:02 | 7b7a9842 + the test edit only; tools as at HEAD |
| 11801613 | the four tests again | sequana_cpu_dev, `--ntasks=8` | COMPLETED 0:0 | 3:44 | 7b7a9842 + the T136 worker's uncommitted edits (`tools/l5tw_t30_delta_split.py` md5 ad44dc1b, `tools/l5tw_t136_pin.py` md5 48f58052) |

The second job exists because the T136 worker changed `tools/l5tw_t30_delta_split.py` at 10:02:02, after both steps of the first job had
imported it. No submission was refused. `aeroelast` from `/scratch/leahk/eduardo.donestevez/fem-shell/src/aeroelast` (working tree), both jobs.

## 2. Old against new reference (deg, mesh sense)

Old: `logs/l5_twoway/t53/reads_t51.json` (run 11786724, pre-fix mesher, snapshot `l5_t51/snap`). New: `reads_t137.json` (run 11800098,
corrected mesher, working tree, estimator set to `ring`, effective `ring`). `ref_r` identical (max difference 0.0).

| strip (r/R) | `skin_arc` old | new | `skin_between_arc` old | new | `box` old | new |
|---|---|---|---|---|---|---|
| 28 (0.5855) | -0.352268 | -0.344546 | -0.445771 | -0.439665 | -0.440160 | -0.433958 |
| 29 (0.6052) | -0.406137 | -0.398128 | -0.499643 | -0.493193 | -0.494530 | -0.487997 |
| 46 (0.9408) | -4.023902 | -3.948187 | -3.117965 | -3.042260 | -3.168579 | -3.092343 |
| 47 (0.9605) | -4.589164 | -4.511651 | -3.484257 | -3.414696 | -3.468413 | -3.396825 |

0.95 R station value: `skin_arc` -4.287805 -> -4.211250; `skin_between_arc` -3.288975 -> -3.216138; `box` -3.308562 -> -3.234495.
NaN strips of `skin_between_arc`: 0, 1, 2, 3, 11, 37, 48, 49, 50, 51, 52, old and new alike.
Closure of the new re-read against the run's own per-window csv: 0.00129 deg at the station, max 0.00136 deg over r/R >= 0.5
(old 0.00128 / 0.00135; T53 G1 limit 0.003).
The quantity the 0.06 deg came from, `max |skin_between_arc - box|` over r/R >= 0.5: old field T51 0.0506 deg, new field 0.0501 deg
(0.0514 was field O20, not re-measured). Reported, not judged.

The old-to-new shift (up to 0.077 deg at strip 47) is NOT the mesher fix alone: the two runs also differ in the code that ran them
(T51 snapshot against the T126 snapshot). This task does not separate the two.

## 3. The four tests: 4 passed in both jobs (no `--record`)

| check | bound | measured, job 11801606 | measured, job 11801613 |
|---|---|---|---|
| node-distance guard of `f1_field` (all four, setup) | 1e-6 m, one-to-one | 1.42e-14 m, 33091 nodes one-to-one | 1.42e-14 m |
| `..._at_the_station[0.6]`: `abs(box_skin - stored)` strips 28, 29 | 0.06 deg | 1.4e-14, 2.0e-14 deg | PASSED (per-strip file: `measured.json`) |
| `..._at_the_station[0.95]`: strips 46, 47 | 0.06 deg | 1.5e-14, 2.6e-13 deg | PASSED |
| `test_ring_read_...`: max over 53 strips of `abs(ring - skin_arc)` | 1e-6 deg | 4.5e-13 deg | 3.3e-13 deg |
| `test_fallback_strips_...` | equality on fallback strips; some other strip differs | fallback 0, 1, 2, 3, 37, 48 - 52; 43 strips differ from the ring | same |

Not asserted, printed: max `abs(box_skin - skin_between_arc)` over every strip where both exist 3.8e-13 / 3.4e-13 deg. T53's NaN set has
strip 11 more than the participant's fallback set, as before (t61 README: the participant lets any ring donate a window within 1.0 m).
No bound is exceeded. Old measured values for comparison (t61 README): 1.3e-13 deg at the bracketing strips, 2.7e-13 deg ring.

What each test reads: the participant is built with `twist_estimator = "box_skin"` set explicitly by the fixture (key and effective
estimator both `box_skin`, no flat-cut operator built). The two station tests read `box_skin`; the ring test reads the ring by removing the
boxes; the fallback test reads both. None reads a key-less default, with or without the T136 pin (which reports `ring` for this run).

## 4. What changed in the test

`RUN`, `MEANS`, `T53` (three constants), the run number in the skip reason, and the docstring (first line, the mesh line, one paragraph on the
re-measurement). 13 insertions, 6 deletions; the fixture body, `R_ROTOR`, `TOL_BOX_DEG`, `TOL_RING_DEG` and every assertion are byte-identical.
`ruff check` clean. `ruff format --check` is NOT clean, and was not at HEAD either: it would re-wrap five long statements, two of them
assertions; left as is to keep the assertions byte-identical.

## 5. NOT SHOWN

- That the agreement means more than "same code path, same data": the reference and the participant read share the estimator code of
  today's tree. 1e-13 deg is a reproduction to round-off, not an independent check of `box_skin`.
- Which part of the old-to-new shift is the mesher fix (151 nodes, 1.09 mm) and which the code difference between the two runs.
- The control of L292 (the mesh rebuilt with only the old fill swapped in): still not run.
- The O20 / O30 fields (`reads_o20.json`, `reads_o30.json`, where 0.0514 came from): not regenerated; they stay on the pre-fix mesher.
- Mesh convergence: N20 only.
- `scripts/check.sh full --only` and the registry: not run, nothing recorded. The four tests are in no registry (they were setup errors).
- The tool CLI: `l5tw_t53_reads.py --field` still knows only t51 / o20 / o30 and `structure_path` only `logs/l5_twoway/t33/`. The reference
  was produced by `regen.py`, which registers the tag `t137` in the tools' tables at run time and calls their `build_structure` / `build`
  unchanged. Reproducing it from the tool alone needs a `t137` entry in `FIELD_TAGS` / `T33.FIELDS` and a structure path for it.
- The reads on the T136 worker's final tree: `reads_t137.json` was produced with the tools as at HEAD (before their edit); only the tests
  were repeated after it.

## 6. FINDINGS (user instruction of 2026-12-27; added after sections 1 - 5; nothing outside the task was fixed)

Third job: 11801635 (`sequana_cpu_dev`, COMPLETED 0:0, 3:45, 4 passed, same tree as 11801613; five submissions refused by
`AssocMaxSubmitJobLimit` first, `submit.log`): the plugin also dumps the per-strip `box_skin` and ring reads (`measured.json`, `strips`).
Offline probe: `probe.py` (login, T53-tool definitions on the new field). All values: new field, N20, deg, mesh sense.

### (a) What could explain an open item

A1. Inboard `box_skin` excess (L305 "+0.15 deg high at 0.2 R"): reproduced by the T53 tool's independent node selection, so it is a property of
the node SET, not of the participant code. Strips 5 - 13 (r/R 0.13 - 0.29): `box_skin` = `skin_between_arc` +0.095, +0.125, +0.159, +0.201,
+0.173, +0.137, (+0.094 strip 11), +0.056, +0.017; ring -0.01 .. -0.13; ring + webs (`skin_web`) -0.004 .. -0.14; T53 `box` (webs included)
0.009 - 0.055 lower than `skin_between_arc` (max at strip 8, 0.19 R: +0.201 against +0.146). There the box is 10 - 16 skin nodes of a ring
of 51 - 64 (strip 8: 13 of 56) and the window starts at chord fraction 0.38 - 0.60 from the trailing edge (`reads_t137.json` `book.f_min`),
so 23 - 27 skin nodes of the aft panel are left out. Whole ring ~0, two short cap arcs +0.2, less with the webs in: the signature of an
in-plane distortion of the section, read as a rotation by a small node set. Sign opposite to the outboard effect. NOT SHOWN: the mechanism
itself (no distortion mode was fitted); `flat_cut` was not read here.

A2. Trailing panel outboard (W3 / 0.95 R): ring minus `skin_between_arc` is +0.02 at 0.72 R, -0.19 at 0.80, -0.43 at 0.82, -0.63 at 0.86,
-0.95 at 0.88, -0.91 at 0.94, -1.10 at 0.96 R. The `equal`-weight ring sits between (0.94 R: -3.57 against ring -3.95, box -3.04). Same
size as on the old field (0.94 R: -0.906 old and new): the mesher fix did not change the TE-panel share.

A3. Fallback strips and the tip sawtooth (L316): `box_skin` feeds strips 46 / 47 the box (-3.04, -3.41) and strips 48 - 52 the ring
(-3.24, -3.61, -3.36, -3.52, -3.89), while the ring at 47 is -4.51. So the fed twist is not monotonic at the tip, and the ring read itself
zigzags there (the `equal` read: -2.44, -3.12, -3.11, -3.50, -3.91). Cause of the fallback: the webs end at z 112.22 m (strip 47 is the last
ring with web nodes), not a seam. Strip 37 (0.763 R) falls back for another reason: its ring has 12 junction nodes (a seam step) and the
nearest ring with a window is 1.16 m away, beyond the 1.0 m borrow; it reads the ring -1.466 between box neighbours -1.215 and -1.619.
Strips 37 and 39 (12 and 10 junctions) lie at z 88.4 and 93.1, inside the span range 88.41 - 95.11 m where f7f18809 moved nodes.

A4. Strip 11 (0.25 R): `box_skin` reads +0.094 there with a window borrowed inboard of z 36.5 m; the T53 tool has no read (its donor rings
start at z 36.7 m, `l5tw_t33_twist_diag.py:253`). So in the zone of A1 one strip of the participant read has NO reference at all.

### (b) Defects and inconsistencies, however small

B1. Spurious web window at the tip in the T53 tool. `l5tw_t33_twist_diag.py:346-353` (`junction_window`) accepts any ring with exactly four
nodes of in-ring degree >= 3; the ring at z 114.22 m has four such nodes, none touching a web, no web node. It donates the window
(0.656, 0.625, 0.670, 0.612) to strips 48 and 49 (`Mesh.window`, `:277-287`). Consequence in the stored references: `skin_noTE_arc`,
`skin_noTE_equal`, `full_noTE_arc` and `book.f_min = 0.612`, `n_skin_removed = 29 / 30` at strips 48 / 49 of `reads_t137.json`,
`reads_t51.json` and `reads_o20.json` are not TE-excluded reads (o30: absent). Not used by this test, not at the 0.95 R station.
B2. False negative in the structure metadata: `production_skin_edges_inside_full_mesh: false` in `structure_t137.json` AND in
`logs/l5_twoway/t33/structure_n20.json`. `l5tw_t33_twist_diag.py:105-108` sorts the skin edges but not the keys of `all_edges` (74 % of
its rows are not ascending after the index map); with both sorted the answer is True on both files. Nothing reads the flag.
B3. The reference of this test is not under version control: `logs/` is ignored (`.gitignore:143`); `reads_t51.json` and
`t51/means.npz` were never tracked, `reads_t137.json` is not either; only `t128/ring_n20/long/means.npz` is. On another clone the test
SKIPS (`test:42`), silently.
B4. The test docstring promises more than is asserted: "the strips that fall back are exactly the ones where the stored read is NaN or the
ones the README names" (`test:6-7`) is only printed (`test:84`); the sets differ by strip 11. `test:87` (`any(...)`) passes with one
differing strip; 43 differ.
B5. The test checks 4 of the 42 strips that have a stored `skin_between_arc`; the all-strip distance (2.9e-13 .. 3.8e-13 deg) is measured
by the plugin only. Strip 47, one of the two 0.95 R strips, is at r/R 0.9605, beyond `CORE_MAX_RR = 0.96` (`l5tw_t33_twist_diag.py:156`).
B6. The 0.06 deg bound is 4 - 5 orders of magnitude looser than what it bounds (1e-13 deg): it would not see a change of the box
node set smaller than 0.06 deg. Its source, 0.0514, is a different quantity (T53 `skin_between_arc` against `box`, field O20).
B7. `logs/l5_twoway/t61/README.md:17` gives "mean 0.0038" beside "max |skin_between_arc - box|": 0.0038 is the SIGNED mean (T51);
the mean of the absolute value is 0.0086 (new field 0.0036 signed, 0.0086 absolute).
B8. Task text against the run: `ring_n20-11800098/case/fluid.yaml` has no `twist_estimator` key and the run has no
`bem_twist_estimator.json`; that it read the ring rests on the code snapshot it ran with, not on a record in the run.
B9. Stale pre-fix products still wired in the tools: `l5tw_t53_reads.py:26-30` (`t51` -> structure `n20`, `logs/l5_twoway/t33/`) and
`l5tw_t33_twist_diag.py:123-126`. Any tool that rebuilds the N20 mesh on today's tree and reads those fields meets the same 1e-6 m guard.
B10. `l5tw_t53_reads.py:1-10` documents only the frozen-snapshot invocation; `--field` cannot take a new field (README section 3).
B11. `ruff format --check` fails on the test at HEAD and now (five statements); not reformatted, to keep the assertions byte-identical.
B12. `slurmstepd: Unable to create TMPDIR [/tmp/...]` at the top of each job log: `--export=ALL` carries the login TMPDIR; the script sets
its own before any work, so no effect here.
B13. Round-off is not repeatable between identical runs: ring distance 4.5e-13, 3.3e-13, 5.3e-13 deg in the three jobs (threads).
