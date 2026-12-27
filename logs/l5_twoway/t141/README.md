# L5 two-way T141: `tests/validation/bem/test_twist_estimator_box_skin_t53.py` asserts what its docstring states

PRE-SET. Written 2026-12-27 on tree fd45ce56 (dirty with the edits of the T138 - T142 workers; none of mine yet), BEFORE the test is edited and
before any number of T141 exists. Its md5 is taken before the job is submitted (`PRESET.md5`) and printed by the job. Results go to
`RESULT.md`, never into this file.

## 0. Disclosure: numbers seen before this text

All from T137, tracked: `logs/l5_twoway/t137/RESULT.md`, `measured.json` (job 11801635, per-strip `box_skin` and ring reads of the fixture),
`measured_11801606.json`, `measured_11801613.json`, `reads_t137.json`. So every threshold below was written KNOWING the T137 values on the
same tree family; they are regression thresholds, and section 3 gives the basis of each. Specifically seen:
- max over strips of `|box_skin - skin_between_arc|`: 3.8e-13, 3.4e-13, 2.9e-13 deg (three jobs); of `|ring - skin_arc|`: 4.5e-13, 3.3e-13,
  5.3e-13 deg. Not repeatable between identical runs (threads; T137 B13).
- fallback strips of the participant 0, 1, 2, 3, 37, 48 - 52; NaN strips of the stored `skin_between_arc` the same plus 11.
- `|box_skin - ring|` on the 43 strips that read the box: min 0.0034 deg (strip 34), max 1.097 deg (strip 47); at the four station strips
  28, 29, 46, 47: 0.0951, 0.0951, 0.9059, 1.0970 deg.
NOT seen: any outcome of the new assertions.

## 1. What the four tests assert today (byte-identical since T61 / T137)

Constants: `R_ROTOR = 120.97`, `TOL_BOX_DEG = 0.06`, `TOL_RING_DEG = 1e-6`. Setup guard of `tools/l5tw_t30_delta_split.f1_field`: 1e-6 m.

| # | test | asserted today |
|---|---|---|
| 1 | `test_box_skin_agrees_..._at_the_station[0.6]` | strips 28, 29: stored and participant read finite; `abs(box_skin - stored skin_between_arc) <= 0.06` deg |
| 2 | `..._at_the_station[0.95]` | the same on strips 46, 47 |
| 3 | `test_ring_read_of_the_same_participant_is_the_t53_skin_arc` | `max abs(ring - stored skin_arc) <= 1e-6` deg over the 53 strips (no strip named on failure) |
| 4 | `test_fallback_strips_read_the_ring_and_the_others_differ_from_it` | `box[k] == ring[k]` on the participant's fallback strips; `any(box != ring)` elsewhere. Both sets PRINTED, not asserted |

Gaps (T137 B4 - B6): the docstring's "exactly" for the fallback set is not asserted; 4 of 42 strips with a stored read are compared; 0.06 deg
bounds a distance that measures 1e-13 deg; `any(...)` passes with one differing strip.

## 2. What it will assert

The four tests above stay: same names, same assertions, same constants, byte-identical lines. NEW tests are added below them (new names, so
an old and a new failure are told apart). `EXPECTED_*` and the new tolerances are module constants.

| # | new test | metric | stored reference | tolerance |
|---|---|---|---|---|
| 5 | `test_box_skin_equals_the_stored_skin_between_arc_on_every_strip_that_reads_the_box` | per strip, `abs(participant box_skin - stored)` in deg, on every strip that is not a participant fallback and has a finite stored read; the list of such strips must be `EXPECTED_COMPARED` (42 strips); every offender is named with its value | `strips.skin_between_arc` of `logs/l5_twoway/t137/reads_t137.json` | `TOL_ROUNDOFF_DEG = 1e-11` |
| 6 | `test_ring_read_equals_the_stored_skin_arc_on_every_strip` | per strip, `abs(participant ring - stored)` in deg, 53 strips, offenders named | `strips.skin_arc` of the same file | `TOL_ROUNDOFF_DEG = 1e-11` |
| 7 | `test_fallback_set_is_the_expected_one_and_differs_from_the_t53_nan_set_by_strip_11_only` | three set equalities: participant `box_skin_fallback_strips` == `EXPECTED_FALLBACK`; NaN strips of the stored `skin_between_arc` == `EXPECTED_T53_NAN`; their difference == `{11}` both ways (T53 minus participant `{11}`, participant minus T53 empty); plus `len == 53` and, at strip 11, the participant read finite | the stored NaN set of the same file; the lists of section 3 | exact |
| 8 | `test_every_strip_that_reads_the_box_differs_from_the_ring_beyond_round_off` | number of non-fallback strips with `abs(box_skin - ring) > DIFFER_FLOOR_DEG` must equal the number of non-fallback strips (43 with the expected sets); the message gives the count, the smallest and the largest distance and the strips at or under the floor | none (two reads of the same participant on the same field) | `DIFFER_FLOOR_DEG = 1e-9` |
| 9 | `test_the_loose_station_bound_can_tell_the_box_from_the_ring[0.6 / 0.95]` | at the two strips bracketing the station, `abs(box_skin - ring) > TOL_BOX_DEG` | none | `TOL_BOX_DEG = 0.06` (the existing constant, reused, not changed) |

Test 4 keeps its three statements untouched; its coverage is completed by 7 and 8, not replaced.

## 3. Basis of every new bound and list

**`TOL_ROUNDOFF_DEG = 1e-11` deg (tests 5, 6).** Measured round-off level of the two comparisons on this field and mesh: the largest of the six
maxima listed in section 0 is 5.3e-13 deg (three jobs, same tree family, values moving by a factor 1.6 between identical runs because of
thread order). Margin: 1e-11 / 5.3e-13 = 19, stated as "about 20 times the largest measured maximum", chosen because three samples of a
non-repeatable sum do not bound its tail and the tolerance must not flake; it is still 9.8 orders of magnitude below 0.06 deg and 8.5
orders below the smallest `|box_skin - ring|` (0.0034 deg). The stored values are doubles written by `json.dumps` (shortest round-trip
repr), so the reference adds no truncation. What 1e-11 deg can and cannot see: any change of a node set or of a weight that moves a strip
read by more than 1e-11 deg; NOT a change below it, and NOT an error common to the tool and the participant (section 5).
If a run on today's tree exceeds 1e-11 deg the test stays red and is reported; the bound is not moved.

**`EXPECTED_FALLBACK = (0, 1, 2, 3, 37, 48, 49, 50, 51, 52)` (test 7).** Source: the participant's own rule
(`fsi_participant.py`, `_init_twist_estimator`: no junction window of its own nor one within `BOX_SKIN_WINDOW_BORROW_M = 1.0` m, or fewer than
three box nodes), as it came out in the three T137 jobs on this mesh. Named reasons (T137 RESULT A3): strips 0 - 3 are inboard of the webs;
37 has a seam ring (12 junctions) and its nearest window is 1.16 m away; 48 - 52 are outboard of the web ends (z 112.22 m).
**`EXPECTED_T53_NAN = EXPECTED_FALLBACK + (11,)`.** Source: the NaN entries of the stored `skin_between_arc` (old and new reference alike,
T137 RESULT section 2).
**Documented difference `{11}`.** `logs/l5_twoway/t61/README.md` section 2: the T53 tool only takes rings above z = 36.5 m as donors of a
borrowed window, the participant takes every ring; strip 11 (r/R 0.2499) borrows inboard in the participant and has no read in the tool.
The lists are a snapshot of today's rule on the N20 mesh of run 11800098: a change of the rule, of the borrow distance, of the mesher or
of the stored reference fails test 7, which is its purpose. They are not derived independently of the code.

**`DIFFER_FLOOR_DEG = 1e-9` deg (test 8).** 100 times `TOL_ROUNDOFF_DEG`, i.e. about 2000 times the measured round-off: "differs" means a
distance that cannot be round-off between two evaluations of the same node set. The smallest measured distance is 0.0034 deg (strip 34,
where `box - ring` changes sign between strips 33 and 35), 6.5 orders above the floor; no larger floor is asserted because the size of
`box - ring` at a given strip is a property of the field, not a requirement. The count is exact: ALL non-fallback strips.

**`TOL_BOX_DEG` reused in test 9.** Not a new number: the old tests 1, 2 accept anything within 0.06 deg of the stored `skin_between_arc`.
They can only tell the box read from the ring read at a strip where the two differ by more than 0.06 deg; test 9 asserts that this is so at
the four strips they check (seen: 0.0951, 0.0951, 0.9059, 1.0970 deg). If it were not, tests 1, 2 would pass with the ring fed instead.

## 4. Independence from the T140 work on `tools/l5tw_t33_twist_diag.py`

- The test imports `l5tw_t30_delta_split` only; `l5tw_t33_twist_diag` and `l5tw_t53_reads` are not imported when it runs. They produced the
  stored JSON once (T137, tools as at HEAD then); the test reads the tracked file, so a fix of the tool cannot move a compared number
  until somebody regenerates the reference.
- Of the stored file the test reads `ref_r`, `strips.skin_arc` (the ring read: no window involved) and `strips.skin_between_arc`. It reads
  neither `skin_noTE_*`, `full_noTE_arc`, `book` (the entries the spurious window at z 114.22 m corrupts at strips 48 / 49) nor the
  metadata flag `production_skin_edges_inside_full_mesh` (which lives in `structure_t137.json`, never opened here).
- Strips 48 - 52: the stored `skin_between_arc` is NaN at all five, WITH the spurious window (today's file) and it can only stay NaN
  without it (the fix removes a window, never creates one). Test 5 skips them as fallback strips; test 7 uses only "is NaN" there; test 6
  compares the ring read there, which no window enters. No assertion depends on a tip read through the lent window.

## 5. What is covered and what is not (goes into the docstring)

- One mesh (N20 chord-scaled, run 11800098, corrected mesher f7f18809), one time-mean field. No convergence statement, no N30.
- The stored reference was produced with the SAME estimator code (`section_contour.ring_section_rotation`, the same weights) by a tool that
  selects the nodes independently (`Mesh.window`, `te_keep_mask`). Agreement to round-off is therefore a REGRESSION guard of the node set,
  the weights and the fallback rule; it is not an independent check that `box_skin` is the right section rotation.
- Strip 11 reads the box and has no stored read: covered only by "finite" (7) and "differs from the ring" (8).
- Strip 47 (r/R 0.9605) is beyond `CORE_MAX_RR = 0.96` of the T33 tool, where that tool declares the RING read defective. Tests 2 and 5
  compare the box read there (its own web window: the last ring with web nodes), not the ring; test 6 compares ring with ring (same
  code), which says nothing about the ring being a good read there.
- The fallback lists are today's, not derived independently.

## 6. Execution and mutation check

- Job: `scripts/slurm/l5_t141_run.sbatch`, `sequana_cpu_dev`, `--ntasks=8` only, TMPDIR `$SCRATCH/tmp/l5_t141/job-<id>`. Step 1: the test
  file with the plugin `logs/l5_twoway/t141/t141_report.py` (copies the fixture's arrays and every asserted value to `measured.json`; no
  outcome changed). Step 2: the mutations.
- Mutations (`t141_mutate.py`, a pytest plugin; the tracked reference is never edited): the plugin answers the `reads` fixture from the
  arrays dumped by step 1 (so a mutation costs seconds, not a 4 min mesh build), re-reads the stored JSON from a SCRATCH COPY under
  `$TMPDIR` and applies ONE named change. Control M0 (no change) must give the same outcomes as step 1. Each mutation states beforehand
  which tests must fail and which must still pass; the table of expected against observed is the result:

| id | change | must fail | must pass |
|---|---|---|---|
| M0 | none (cached fixture) | none | 1 - 9 |
| M1 | scratch JSON: `skin_between_arc[20] += 1e-10` | 5 (names strip 20) | 1 - 4, 6 - 9 |
| M2 | scratch JSON: `skin_between_arc[28] += 1e-10` (a station strip) | 5 (names 28) | 1 (0.06 does not see it), 2 - 4, 6 - 9 |
| M3 | scratch JSON: `skin_arc[52] += 1e-10` | 6 (names 52) | 3 (1e-6 does not see it), 1, 2, 4, 5, 7 - 9 |
| M4 | scratch JSON: `skin_between_arc[11]` NaN -> a finite number (0.0) | 7, 5 (compared list; strip 11 named) | 1 - 4, 6, 8, 9 |
| M5 | scratch JSON: `skin_between_arc[20]` -> NaN | 7, 5 (compared list) | 1 - 4, 6, 8, 9 |
| M6 | participant: strip 37 leaves the fallback tuple (its read unchanged) | 7, 8 (37 equals the ring) | 1 - 6, 9 (37 has no stored read, so the compared list of 5 does not change) |
| M7 | participant: strip 20 joins the fallback tuple and reads the ring | 7, 5 (compared list) | 1 - 4, 6, 8, 9 |
| M8 | participant: `box[11] = ring[11]` (strip with no stored read) | 8 only | 1 - 7, 9 |
| M9 | participant: `box[28]` = `ring[28]` moved 0.05 deg toward the stored `skin_between_arc[28]` | 9[0.6], 5 (names 28) | 1 - 4, 6 - 8, 9[0.95] |

  M9 in words: ring and stored read differ by 0.0951 deg at strip 28, so that value lies 0.045 deg from the stored read and 0.05 deg from
  the ring: the OLD test 1 passes although the read is not the box read; tests 5 and 9[0.6] must fail.
- A mutation whose observed outcome differs from this table is reported as such; the table is not edited afterwards.
