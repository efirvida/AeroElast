# sonata-style0-adoption T1 (S1, S3): the SONATA callers pass `cutoff_style` explicitly; gates G-a and G-b

Written 2026-12-20 BEFORE the gate job was submitted. Sections 1-3 are the pre-statement and are not edited after the run; results go to `RESULT.md`.

## 1. What the driver change is (done and unit-tested before this file)

`tools/l7n_sonata.py` (G1), `tools/l3xm_t9_sonata.py` (G2), `tools/l3_w1_sonata_export.py` + `tools/l3_w1_sonata_variants.py` (G3), `tools/l3_w2_sonata_cap.py` (G4) pass `cutoff_style=<int>` to `Blade(...)` in every call. The value is `--cutoff-style N` (0..3); without the option it is `ADOPTED_CUTOFF_STYLE = 0`, printed in the run header and stored in the product (`status.json` + `cache_stamp.json` per station for G1/G2, the json for G3, the npz array `cutoff_style` for G4). Style 2 stays reachable with `--cutoff-style 2`.

## 2. Gates (real SONATA, one job)

Job: `scripts/slurm/sonata_style0_t1_gate.sbatch`, `sequana_cpu_dev`, `--ntasks=1`, `--time=00:19:00`, `TMPDIR=$SCRATCH/tmp/sonata_style0_t1/job-<id>`, cwd under that TMPDIR (SONATA's `beam_struct_eval` writes `anbax_BAR00.txt` into the cwd), absolute paths for everything else. Same yaml (`tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml`, sha256 `af51499e...`), SONATA c067e7a + ANBA4 9204862 under `$SCRATCH/tmp/sonata-src` (present, checked), mesh 400, variant `base`, the 26 deck stations plus 0.555 (the 27 stations of `scripts/slurm/l5_t84_tables.sbatch`), in this order:

* **G-a**: `tools/l7n_sonata.py <yaml> logs/sonata_style0/t1/gate_a <27 etas> 400 base` with NO style option (so the default path is the one measured; it must pass 0). Reference: T84's stored `logs/l5_twoway/t84/sonata_style0_table.json` (26 deck stations, 0.55 built directly) and the 27 stored station files `logs/l5_twoway/t84/sonata_style0/eta_*`.
* **G-b (control)**: `tools/l7n_sonata.py <yaml> logs/sonata_style0/t1/gate_b <27 etas> 400 base --cutoff-style 2`. Reference: A04 `logs/l3v2/p7n71/sections/sonata_yaml.json` (26 stations, 0.55 interpolated between 0.50 and 0.555, `notes[1]` = `[0.55]`) and the stored station files `logs/l3v2/p7n71/sonata/eta_*` + `sonata_extra/eta_0.555000`. Eta 0.55 is expected to FAIL in SONATA under style 2 (`Geom2d_BSplineCurve::InsertKnots`, stored `status.json`), and eta 0.70 of the stored product is a station file of an earlier run (`status` "cached", validated against SONATA's regression reference to 3e-13): it is compared like every other station, no exclusion. The stations of G-b are NOT reduced to a subset: style 2 stations took 6 s each in the stored status (205 s for 25 stations), so both gates fit one dev job (estimate 4:44 of T84's style-0 job + about 4 min).

Tables are rebuilt from the new station directories with the T84 builder (`tools/l5tw_t84_gate.py build_table`, the loader of T3 / T71 unchanged) by `logs/sonata_style0/t1/compare_gate.py` on the login node (aeroenv), into `logs/sonata_style0/t1/gate_{a,b}_table.json` (new paths; nothing stored is written).

## 3. Tolerance and reading rule (stated before the run)

Evidence on determinism that exists today: (i) station eta 0.7 of the stored style-2 product equals SONATA's own regression reference to 3e-13 (`tools/l7n_tables.py` provenance note, i.e. across runs, and across a different invocation of the same pipeline); (ii) T84 gate G-C0 reproduces a blade file byte for byte from a table (the builder, not SONATA). T84 has no run-to-run repeat of the same SONATA station, so bitwise equality is NOT assumed. The BeamDyn station files carry 17 significant digits, so the text round trip adds no error.

* Metric, per station i and per matrix X in {K, M} (6x6, deck frame): `rel_X(i) = max_jk |X_new(i)_jk - X_ref(i)_jk| / max_jk |X_ref(i)_jk|`. Reported: the maximum over stations, the station where it occurs, and whether it is exactly 0.0 (bitwise).
* **Tolerance: `rel_X(i) <= 1e-9` for every station of the 26-station table AND every station file present on both sides, for K and M.** 1e-9 is about 3000 times the only observed determinism figure (3e-13) and, at the station where the style matters least (EI_edge at eta 0.01: style 0 / style 2 = 1 + 3.2e-6, `step2_report.json`, `vs_old`, minimum over the 26 stations and four diagonals), still about 3000 times below the style effect itself (band means 1.4 % GJ to 8.5 % EA), so numerical noise at the tolerance cannot hide a change of style and the other style cannot pass.
* **Pass** = tolerance met for K and M at all compared stations AND the table's `eta` list equals the reference's AND `notes[1]` (the interpolated stations) equals the reference's AND the run's `status.json` records the requested `cutoff_style` (0 for G-a, 2 for G-b) AND no station reports `FAILED` other than eta 0.55 in G-b.
* **Fail** = anything else. A fail is reported with the numbers; the tolerance is not moved, and no station is dropped afterwards. If a station exceeds 1e-9 but stays below 1e-6 it is reported as "not reproduced to the pre-stated bound, determinism weaker than 1e-9" (a finding about SONATA's determinism), not as a pass.
* **Discrimination check** (information, not part of pass/fail): `compare_gate.py` also reports the same metric of each new table against the OTHER style's stored table; it must be larger than 1e-3 at some station, otherwise the gate could not tell the styles apart.
* Gate-code check before the job (no SONATA number involved): `compare_gate.py` is run on stored against stored (must report 0.0 and PASS) and stored style 0 against stored style 2 (must FAIL, ratios as in `step2_report.json`).

## 4. Disclosure of what was run before this file

* A login-node smoke run of the NEW driver (one station, eta 0.5, mesh 400, default style) into `$SCRATCH/tmp/sonata_style0_t1_smoke/out` with cwd `.../cwd` to check that SONATA imports from this driver and that `anbax_BAR00.txt` lands in the cwd (it did). Its station file was NOT compared with anything before this tolerance was written.
* Unit tests (SONATA replaced at the `load_sonata` boundary): see `RESULT.md` and `red.out`, `green_new.out`, `preserve.out`.

## 5. ADDENDUM (written 2026-12-20 after job 11794505 and its comparison, BEFORE the diagnosis job below; sections 1-4 are not edited)

Seen first (stated so that a hit is not read as a prediction): job 11794505 COMPLETED (11:40, `sequana_cpu_dev`), `compare_gate.py` outputs in `compare_gate.out`, `gate_{a,b}_report.json`.
* **G-b (style 2 control): PASS.** Table K max 4.3e-14 (eta 0.1), M bitwise 0.0; the 26 station files K_max 4.3e-14, M_max 0.0; interpolated list `[0.55]` equal; only eta 0.55 FAILED; style recorded 2.
* **G-a (style 0, default): FAIL under the pre-stated rule.** 25 of the 27 station files are bitwise identical to T84's (0.0), eta 0.2 differs by 5.6e-14, **eta 0.1 differs by K 4.15e-5, M 9.6e-7** (K22 / GA_y 1.8e-4, K66 1.2e-4, EA 1.8e-6; M11 1.5e-7). 4.15e-5 is above the 1e-6 line of section 3, so the reading is FAIL, not "not reproduced to 1e-9". The tolerance is not moved.
* M is a pure mesh integral (no solver); a 1.5e-7 difference of M11 at eta 0.1 means the section MESH of that one station differs between T84's run and this one, not only a solver round-off. The style-2 control at the same station is identical to 4e-14 (M 0.0).

Diagnosis job (one dev job, `scripts/slurm/sonata_style0_t1_diag.sbatch`, only station 0.1, style 0, mesh 400, base; outputs `logs/sonata_style0/t1/diag/`), runs, each its own process:
* A1, A2, A3: `tools/l7n_sonata.py` default style, cwd = scratch (as the gate).
* B: `tools/l5tw_t84_sonata.py tables ... 0 0.1` (T84's own tool), cwd = scratch.
* C: `tools/l7n_sonata.py` default style, cwd = the repository root (as T84's job; `anbax_BAR00.txt` is moved into `diag/` afterwards).
Reading rule, fixed now (each pair compared with `diag_compare.py`, same metric as section 3, plus T84's stored station 0.1 and the gate's station 0.1):
1. A1, A2, A3 not equal to each other (any rel > 1e-9): SONATA's style-0 section at eta 0.1 is NOT deterministic run to run (a property of SONATA / the step cutoff at that station, not of the driver). G-a then stands as FAIL by the pre-stated rule and is reported with this cause.
2. A1 = A2 = A3 (bitwise) and B = A: the driver and T84's tool agree today; T84's stored eta 0.1 is the one that cannot be reproduced by either path today (environment / node / time difference): reported as such; the driver is equivalent to T84's tool.
3. A1 = A2 = A3, B != A: the two code paths differ at that station: the difference is looked for in the source before any further run.
4. C != A: the working directory matters (SONATA reads or writes a relative path); the sbatch of the later tasks then runs from the repository root as T84 did, or from a scratch directory, whichever reproduces.
No other station is re-run; no tolerance is changed by the result of this job.
