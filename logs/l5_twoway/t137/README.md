# L5 two-way T137: regenerated reference of `tests/validation/bem/test_twist_estimator_box_skin_t53.py` (housekeeping of L292)

PRE-SET. Written 2026-12-27 on tree 7b7a9842 (clean), before any number of the new reference exists. Its md5 is taken before the job is
submitted and printed by the job (`PRESET.md5`). Results go to `RESULT.md`, never into this file.

## 1. What the four tests assert today, and against what

Constants of the test (quoted): `R_ROTOR = 120.97`, `TOL_BOX_DEG = 0.06`, `TOL_RING_DEG = 1e-6`. Guard outside the test:
`tools/l5tw_t30_delta_split.py:107`, `dist.max() > 1e-6 or len(np.unique(idx)) != len(idx)` -> `RuntimeError` (metres, coupling node to nearest
stored `X`).

Module fixture `reads`: `T30.Setup(RUN, REPO)` (working-tree `aeroelast`, no frozen snapshot), `cfg["bem"]["twist_estimator"] = "box_skin"`
set explicitly, participant built by `_build_mesh` from `RUN/case/fluid.yaml` with today's mesher, then `f1_field(su, MEANS)` (the 1e-6 m
guard) with `_strip_box_indices = None` (every strip reads the ring), then `_compute_deformed_geometry(Uc)` with the boxes restored.

| test | what it reads | asserted | stored number it is compared with |
|---|---|---|---|
| `..._at_the_station[0.6]` | participant `box_skin`, strips bracketing 0.6 R | both finite; `abs(box - stored) <= 0.06` deg | `strips.skin_between_arc[k]` of the reads JSON |
| `..._at_the_station[0.95]` | participant `box_skin`, strips bracketing 0.95 R | same | same |
| `test_ring_read_..._is_the_t53_skin_arc` | participant ring read (boxes removed), 53 strips | `max abs(ring - stored) <= 1e-6` deg | `strips.skin_arc` of the reads JSON |
| `test_fallback_strips_...` | `box_skin_fallback_strips`, both reads | `box[k] == ring[k]` on fallback strips; some other strip differs | none (the T53 NaN set is printed, not asserted) |

All four share the fixture, so all four also depend on the 1e-6 m guard: that is where they error today (max distance 1.09e-03 m, L292).

## 2. Where each stored number came from (OLD reference)

- `RUN` = `$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724` (T51, N20, pre-fix mesher).
- `MEANS` = `logs/l5_twoway/t51/means.npz` (2026-12-15; mean of the solid snapshots 54 / 56 / 58 / 60 s of that run; `X` of the pre-fix mesh).
- `T53` = `logs/l5_twoway/t53/reads_t51.json`: `tools/l5tw_t53_reads.py --field t51 --snap $SCRATCH/tmp/l5_t51/snap` (login, tree 9792f4e6,
  2026-12-15), read with `logs/l5_twoway/t33/structure_n20.npz` (built by T33 from run 11780239, same N20 mesh, pre-fix mesher).
- `0.06` deg: `logs/l5_twoway/t61/README.md` section 4 (5), fixed by the parent before any run: the distance 0.0514 deg measured between
  T53's `skin_between_arc` and `box` (max over strips r/R >= 0.5, field O20; 0.0506 on T51), rounded up. It bounds
  `|participant box_skin - stored skin_between_arc|`, which measured 1.3e-13 deg at the bracketing strips (t61 README, gates).
- `1e-6` deg: same section, "same code path and data"; measured 2.7e-13 deg.
- `1e-6` m: the guard of `f1_field`, older than the test (T30).

Old values at the bracketing strips (read from `reads_t51.json` on 2026-12-27, old products, not new numbers):
strip 28 (r/R 0.5855) `skin_arc` -0.352268, `skin_between_arc` -0.445771; strip 29 (0.6052) -0.406137, -0.499643;
strip 46 (0.9408) -4.023902, -3.117965; strip 47 (0.9605) -4.589164, -3.484257 deg. NaN strips of `skin_between_arc`:
0, 1, 2, 3, 11, 37, 48, 49, 50, 51, 52.

## 3. What is regenerated, and how

- New run: `$SCRATCH/l5_twoway/t126/ring_n20-11800098` (T126, N20, corrected mesher f7f18809).
  CHECKED before this text: its `case/fluid.yaml` is byte-identical to run 11786724's (`diff` rc 0) and carries NO `twist_estimator` key
  (the task text expected a pinned `ring`; it is not there: the run read the ring because its code snapshot predates the T127 default).
  Consequence: nothing below relies on the key-less default; the estimator is set explicitly everywhere.
- New mean field: `logs/l5_twoway/t128/ring_n20/long/means.npz` (same layout, snapshots 54 / 56 / 58 / 60 s, 38485 nodes; its `X` differs from
  T51's at 151 nodes, max 1.0936e-03 m: seen here, already recorded in L292).
- New products, all under `logs/l5_twoway/t137/`, field tag and mesh tag `t137` (old products untouched):
  `structure_t137.npz/.json` by `T33.build_structure` on a participant built from the new run with `twist_estimator = "ring"` set explicitly
  and `twist_estimator_effective == "ring"` asserted; `reads_t137.json` by `l5tw_t53_reads.build("t137")`.
- HOW, and its limit: the tools are read-only for this task and hard-code their fields (`l5tw_t53_reads.py` `--field` choices t51 / o20 / o30;
  `l5tw_t33_twist_diag.structure_path` -> `logs/l5_twoway/t33/`). The driver `regen.py` does not edit them: it registers the tag in
  `T33.FIELDS` and `l5tw_t53_reads.FIELD_TAGS` (as `l5tw_t53_reads.py` itself does for `t51`) and wraps `T33.structure_path` for the tag
  `t137` only, then calls the tools' own `build_structure` and `build` unchanged. The CLI of the tool cannot produce this reference.
- Code: `aeroelast` from the working tree (`Setup(RUN, REPO)` / `use_snapshot(REPO)`), as the test does; revision printed by the job.
  The OLD reads used the frozen snapshot that ran T51; the new ones use today's tree. That is a second difference besides the mesher.
- Job: `scripts/slurm/l5_t137_run.sbatch`, `sequana_cpu_dev`, `--ntasks=8`, TMPDIR `$SCRATCH/tmp/l5_t137/job-<id>`; step 1 `regen.py`,
  step 2 the four tests (no `--record`), with the plugin `t137_report.py` that copies the fixture's own arrays into `measured.json`
  (it changes no test outcome; it recomputes the guard distance with the same `cKDTree` query as `f1_field`).

## 4. Rule

- Tolerances and assertions do not change: `1e-6` m, `1e-6` deg, `0.06` deg, the finiteness and the fallback assertions stay byte-identical.
- The reference numbers are RE-MEASURED on the new field; only `RUN`, `MEANS`, `T53`, the skip reason and the docstring change in the test.
- The 0.06 deg bound came from a measured 0.0514 deg on the old field. If the new `|box_skin - skin_between_arc|` at a bracketing strip
  exceeds 0.06 deg, the test stays RED and that is reported as a finding. No widening, no dropped assertion, no registry edit.
- Same for the 1e-6 deg ring equality and the 1e-6 m guard: a failure is reported with its measured value.
- Also reported, not judged: the re-measured `max |skin_between_arc - box|` over r/R >= 0.5 on the new field (the quantity 0.0514 came from).
- One mesh (N20), one field: nothing here is a convergence statement.
