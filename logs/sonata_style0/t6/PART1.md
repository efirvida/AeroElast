# sonata-style0-adoption T6, PART 1 (written 2026-12-21; the final RESULT.md follows when the jobs have run)

State: README pre-set and hashed (`README.sha256`, embedded in the four sbatch files); tool + tests green (`green.out`, RED in `red.out`: the module did not exist, then `test_sbatch_files_exist` red until the scripts were written); login reads done; NO job submitted by this unit. Stored products byte-identical (879-file manifest before / after: `checksums_compare.out`).

## What style-0 inputs exist per turbine (reads only)
* IEA-15: complete (T2 `base/r1` 27 stations, `noadh/r1` 26; T84 table; BeamDyn blade files). No BeamDyn run on the style-0 table exists in the cross-model harness (T2 / T5 ran other harnesses): J2 is the measurement.
* IEA-22, IEA-3.4: NOTHING exists at style 0 (T2 RESULT section 10: "T6: nothing from T2"); the stored sets (`logs/l3xm/{iea22,iea34}/sonata/{base,noadh}`, 34 + 34 and 21 + 21 stations) carry no style stamp (SONATA default, 2). Refined sets A20 (`t24`, `t9`, `iea34/t16`): style 2 only, not rebuilt (README section 1).

## Login measurements (`cmd_reads.out`, `style2_c3.{json,md}`, `cmd_yaml_caps.out`, `yaml_caps.json`)
Style 2 (stored shell N20 / stored BD+SONATA), reproduced from the files, equal to `docs/validation_cross_model.md`: C3 (5 %, one variant suffices) IEA-15 pass (LC3 inside 5 % of SON-a only: -4.82 / -6.25 %), IEA-22 fails on LC2 (+7.49 / +7.49), IEA-3.4 fails on LC2 (+29.79 / +29.74); stricter both-variant reading also fails IEA-15 LC3 and IEA-3.4 LC3.
Control of the harness path: the style-2 prep of the three blades reproduces the stored BeamDyn blade files byte for byte (cmp); IEA-15 style-0 prep builds with no interpolated station.
Derived D27 (arithmetic, labelled D): LC1 -5.93 -> -0.73 (r 0.9476) / +0.29 (r 1/1.0661); LC4 -9.11 -> -4.08 / -3.10; LC3 -4.82 -> +0.44 (r 0.9476) / +0.29 (r 1/1.0537). The inventory's LC3 upper bound +0.7 is NOT reproduced by the ratios it states (+0.44, +0.29); the measurement replaces all of them.
Yaml cap area A_off (m2) at eta 0.25 / 0.40 / 0.50 / 0.60 / 0.80 (arithmetic, sensitivities <= 1.1 % of A_off): IEA-15 0.15114 / 0.17400 / 0.16093 / 0.14498 / 0.05929 (= T84's); IEA-22 0.15481 / 0.14533 / 0.13050 / 0.10998 / 0.05698 (cap t 0.081 / 0.075 / 0.067 / 0.056 / 0.029 m); IEA-3.4 0.08183 / 0.08089 / 0.07669 / 0.06507 / 0.04771 (t 0.052 / 0.051 / 0.049 / 0.041 / 0.030 m). The SONATA side (and so the deficit, N04) needs job 3.

## Jobs (ordered; commands in README section 4) and what each answers
1 `s0t6_n03` (N03 control, gates 4-6) -> 2 `s0t6_bd15` (IEA-15 C3 style 0 and the LC1-LC4 derived values) -> 3 `s0t6_areas` (N04) -> 4 `s0t6_son` (IEA-22 / IEA-3.4 style-0 sets) -> 5 `s0t6_bd22` -> 6 `s0t6_bd34`. Logins after each: `n03`, `c3 --blade iea15`, `deficit`, `gates`, `c3 --blade iea22 / iea34` (commands below).

## Housekeeping disclosed
Scratch outside the repository: `$SCRATCH/tmp/sonata_style0/t6/login_prep/` (login prep outputs; remove when done). A `chmod +x scripts/slurm/*.sbatch` I ran by mistake changed the mode of 123 tracked sbatch files (100644 -> 100755); restored with `chmod 644` from `git diff --summary` (now empty; list in `$SCRATCH/tmp/sonata_style0/t6/modes_restored.txt`), the other workers' untracked `sonata_style0_t7_*.sbatch` and my four scripts set to 644 (the T5 precedent). No content changed.
