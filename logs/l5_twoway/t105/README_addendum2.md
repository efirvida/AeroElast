# L5 T105 PRE-SET, ADDENDUM 2 (written 2026-12-22 after job 1 (11796402) and BEFORE job 2; hashed in `addendum2_sha256.txt`; README.md and addendum 1 stay as hashed)

## 1. What job 1 showed (declared, read from `report.json`)

Job 11796402 (dev, `--ntasks=24`, COMPLETED 0:0, 00:10:37): shell A / B / C and solid A / B, twin and tapered, all rc 0. **Solid C was NOT run, by the rule of addendum 1 section 2** (the ccx wall time of B was 613 s, 10 min, against the 3 min limit; level C has about 3x the elements, beyond the 19 min of a dev job). The control on the untapered twin held in all five checks (README section 5); the verdict rule of README section 5 applied unchanged on M1 level C and M2 level B gave **SHELL RIGHT** (the numbers are in RESULT.md; nothing here changes the rule or the prediction table). The convergence evidence of M2 is only the two-point A - B change (0.0128 <= 0.03).

## 2. Job 2 (the only addition): a coarser third level for both models

A third, COARSER level **Z** (n_z = 30 rows; shell 5 / 2 elements per wall; solid through-thickness elements 2 / 2 / 2, interior in-plane size 0.15 root units; about 1.4e3 solid elements, seconds of ccx) so that M2 (and M1) have a three-point sequence Z - A - B (M1: Z - A - B - C). It does not enter the verdict (the finest two levels still decide, README section 5); it is reported as the shape of the convergence: **prediction (G)**: the ratios R_W of Z lie within 0.06 of those of A for both models (the A - B change is 0.013, the first refinement of a monotone-ish sequence is the largest), and no ratio crosses the 0.08 band around 0.50 or moves toward the M3 values (0.861 / 0.760 / 0.659) when the mesh is refined. Job script `scripts/slurm/l5_t105_job2.sbatch` (dev, `--ntasks=8`).
