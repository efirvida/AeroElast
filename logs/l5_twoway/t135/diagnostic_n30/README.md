# L5 T135, box_n30: DIAGNOSTIC READ, OUTSIDE THE PRE-SET

Written on 2026-12-27 before any row of `box_n30` is read; never edited after its hash is taken (`preset_sha256.txt`, `preset_time.txt` in this folder).
It does not replace, amend or extend the pre-set `logs/l5_twoway/t135/README.md` (rev1, sha256 b8703d71...ceccac), which stays as it is.

## 1. The decision (the user's, 2026-12-27, verbatim)

To the options of L315 (`odd/tasks/l5-two-way.md`) for the run that failed a health gate, the user chose: **"Leerla como diagnóstico"**; the text of the
option chosen: "Se lee fuera del pre-set, etiquetada así; ~20 min de jobs cortos."

## 2. The gate that failed, with its numbers

Run `$SCRATCH/l5_twoway/t135/box_n30-11801339` (SLURM 11801339, COMPLETED 0:0, 06:56:30; BEM fed by `twist_estimator: box_skin`, N30, frozen T126 code
137b3dff, corrected mesher, dead load, 60 s). Health read `logs/l5_twoway/t135/box_n30/gates.json`, `health_t61.json`, `health_t22.json` (made under the
pre-set; not redone here, not edited):

* FAILED: gate "health (T61 verdict and drift)", on its check `converged_ok` alone: **5998 converged windows of 6000 against the minimum 5999** (the
  reference run's 6000 minus 1). The two windows at the iteration cap (30) are **43 and 45**, t = 0.43 s and 0.45 s. The `flat_cut` partner
  `cut_n30-11800097` has one such window (43) and passed.
* Every other gate and check passes: job COMPLETED 0:0; both participants exit 0; `T135 PROOF OK`; case difference True; 6000 windows, t_end 60 s; no
  non-finite cell; mean iterations 0.988 of the reference's (limit 1.5); growth 1.00006 (limit 1.001); drift power / thrust / torque 1.3e-5 / 6.9e-6 /
  1.3e-5 (limit 1e-4); no converged root-search failure in the read window (445 rows recorded, the last at t = 31.83 s); `bem_root_failures.csv`
  present; estimator lines: 44 of 53 strips read the box, fallback strips [0, 1, 2, 3, 48, 49, 50, 51, 52] read the ring, none brackets a W station.

The line the reading tool parses (`tools/l5tw_t135_read.py --diagnostic` accepts this case with exactly these numbers and refuses anything else:
another failed gate, another failed check, a different count, different windows, another run):

    WAIVER case=box_n30 run=box_n30-11801339 failed_gate=health failed_check=converged_ok converged=5998 converged_minimum=5999 windows=6000 non_converged_windows=43,45

## 3. The ground

Both non-converged windows are in the first half second of the 60 s run (the start-up transient). Every row is read on the end of the run: the mean
fields on the solid snapshots of the last whole revolution (t = 54, 56, 58, 60 s), the time means on the last revolutions (52 - 60 s), the root-search
criterion on 54 - 60 s. The drift over the last two revolutions is below its limit. That the two windows left no trace in the read window is the
ground of the decision; it is NOT shown by this read (no run without them exists to compare with).

## 4. What a diagnostic read is NOT

* It is not a row of the T135 table. `table_box_n20.md` / `result_box_n20.json` stay the only table of T135 under the pre-set; no `table.md` /
  `result.json` of T135 is written from it.
* It does not make T135 a two-mesh result under the pre-set: the pre-set's two-mesh statement stays unavailable. The N30 minus N20 arithmetic listed
  here is labelled "diagnostic, not a mesh statement of the pre-set".
* No verdict of the pre-set is issued for it: no HIT / MISS against section 3 of the pre-set. The predicted figures may be listed beside the measured
  ones, without a verdict.
* The gate is not relaxed: the normal mode of the tool refuses `box_n30` (exit 6) exactly as before. No band, class, gate or row definition changes;
  classes are listed as information.
* Two meshes are a difference, not a convergence proof; a row nearer to OpenFAST is not thereby more correct.

## 5. What is read, and where it goes

The chain of the pre-set (rigid twin from the run's own `case/fluid.yaml`, long read, nodal, `flat_cut` re-read of the mean field), with `DIAG=true`
of `scripts/slurm/l5_t135_read.sbatch`; every product under this folder. Table: every row of T128 for `box_n30` beside the `flat_cut` partner
`cut_n30-11800097` (value, gap to OpenFAST 0R, class as information, box minus cut); the `flat_cut` re-read beside the fed W rows; the fed elastic
twist per strip from 0.9 R to the tip (the sawtooth the verifier found on N20 where box and ring-fallback strips alternate, L316); N30 minus N20 per
row as information. Every table is titled "DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows)" (that is: 5998
converged windows against the minimum of 5999, out of 6000).
