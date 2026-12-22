# L5 T92 README ADDENDUM 1 (written 2026-12-22 after job J1 and BEFORE any OpenFAST, BeamDyn or blade-derived run; `README.md` is NOT edited: its sha256 `3e74a42d5d319fde4a1afffe3d43f3e5885e0107ad54573a638e3ba0d7d533c6` is unchanged and is what the job scripts check)

## A1.1 What happened (exact failure, not a prediction)

J1 (`scripts/slurm/l5_t92_tables.sbatch`, job 11795978, `sequana_cpu_dev`, `--ntasks=1`) COMPLETED 0:0 in 00:07:01 (R exit 0 08:58:25, C exit 0 09:01:59; SONATA c067e7a, ANBA4 9204862; every station of both builds `ok`; the log lines
`ERROR: IndexError: list index out of range Node: 1304 @ [-0.295,0.002]` (R, station 1.0) and `Node: 1298` (C) are the same message that T2's job 11794551 printed; they did not stop a station).
Step 4 of README section 1 then FAILED for R: `tools/l5tw_t92_chain.py products` -> `l5tw_t3_blade.write_blade` -> `check_matrices`: `ValueError: K at eta 0.500000 is not symmetric (max scaled asymmetry 4.81e-06)` against the builder's `SYM_TOL` 1e-6
(`tools/l5tw_t3_blade.py:19`, outside this task's edit surfaces). The same asymmetry is already in T90b's `tables_B` at 0.50 (`R_vs_T90b_stations`: bitwise equal, 0.0 at all four stations). Every other R station and every C station is below the guard (C maximum 4.46e-7, at 0.45 R 5.46e-7).
The failed attempt wrote the raw R table before the guard fired; it was moved (not deleted) to `attempt1_blade_guard_failure/` and is byte-identical to the raw table of the second attempt.

## A1.2 Ruling (parent, 2026-12-22, quoted from the answer to the worker's query; a decision of the parent, not of the worker)

"Option (A). A section stiffness matrix is symmetric by construction, so the asymmetry is solver noise and the guard must not be weakened (no SYM_TOL override). Symmetrise K = (K + K^T)/2 in your own tool, applied by rule and not by hand: any station whose scaled
asymmetry exceeds the existing SYM_TOL gets symmetrised, and the tool records per station the asymmetry before and the entries changed (expect station 0.50 only; if any other appears, report it). Declare it in a README addendum with its own sha256 BEFORE submitting J2-J4,
keep the raw SONATA table stored untouched beside the symmetrised one, add a test for the symmetrisation (RED first), and list it under deviations in RESULT.md together with the fact that 0.50 is the station whose SONATA mesh is not converged. Then proceed with the chain."

## A1.3 What was implemented (the rule, in the tool, with its tests)

* `tools/l5tw_t92_chain.py symmetrise_table(eta, K, tol=SYM_TOL)`: a station whose scaled asymmetry (the metric of `check_matrices`) exceeds `l5tw_t3_blade.SYM_TOL` = 1e-6 is replaced by `(K + K^T) / 2`; every other station is returned bit for bit; the report (`products/symmetrise_<tag>.json`) holds per station the asymmetry before and after and,
  for a symmetrised station, every off-diagonal pair that changed with its values before and after. The guard of `l5tw_t3_blade` is not touched and still runs on the symmetrised table inside `write_blade` (test: the guard raises on the raw 0.50 K and passes on the symmetrised one).
* Products: `products/sonata_style0_R.json` = the RAW table as SONATA wrote it; `products/sonata_style0_R_sym.json` = after the rule; `products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat` = built from the symmetrised table (`T3B.write_blade`); the same files for the control C (nothing symmetrised there, so its table and blade equal the raw ones).
* Tests (`tools/tests/test_l5tw_t92_chain.py`): RED first (`tests_red_sym.out`: 3 failed, the third with the guard's own `ValueError` on the real R table), GREEN (`tests_green_sym.out`: 18 passed; with the pred tests 38 passed).
* Observed (the rule applied to J1's tables): **only station 0.500000 was symmetrised in R, none in C** (as expected by the ruling; no other station appeared). Station 0.50: asymmetry 4.808e-06 before, 0 after; six off-diagonal pairs changed, K[0][1] by 1.99e-4 relative (3069437.41 / 3070047.09 -> 3069742.25),
  K[1][5] by 1.06e-4, K[2][3] 9.3e-6, K[2][4] 8.1e-6, K[3][4] 2.3e-6, K[0][5] 3.6e-6; no diagonal entry changes (the symmetrisation touches off-diagonals only), so EA, EI_edge, EI_flap, GJ, mass at 0.50 are as SONATA wrote them.
* Declared as a deviation of the chain (to be listed in `RESULT.md`): the 0R blade at 0.50 differs from the raw SONATA output by the symmetrisation; 0.50 is the station whose SONATA mesh is NOT converged (style-0 EI_edge: +1.41 % from mesh 300 to 400, +1.95 % from 400 to 500, T2) and the station where T90b measured the largest EI_flap ratio; the stored style-0 blades, the control and the rigid construction are unaffected.
  The effect of the symmetrisation on any row is not measured (no run with the raw 0.50 matrix exists, because BeamDyn's blade builder refuses it); it is bounded by the size of the changed entries (<= 2e-4 of the entry, off-diagonal).

## A1.4 Seen before this addendum (so that a hit is not read as a prediction)

Only J1's table-level numbers; nothing of OpenFAST or BeamDyn, and the table-vs-prediction comparison of section 3 has NOT been made yet.
* Control CT (README section 2; `control.json`, `tools/l5tw_t92_chain.py control`): C against T84's stored station files: 26 stations `reproducible` (<= 1e-9), 1 `scattered-accepted` (eta 0.100000, K 4.21e-5, M 9.2e-7), 0 findings, worst 4.21e-5 -> **MET**; against T2's replicate 1: same, eta 0.1 K 5.0e-5; C's blade against T84's blade: 25 reproducible, 1 scattered (0.1), 0 findings.
  The C blade (sha256 `0047727de0f4a04a...`) is not byte-identical to T2's adopted blade (`1891864880f08d07...`) or T84's (`cb24f9449ef23a0d...`) because of eta 0.1 (replicate scatter, T2).
* CR: R against T90b's station files at 0.25 / 0.40 / 0.50 / 0.60: bitwise (0.0).
* R against T84's stored style-0 stations (not a control; the effect sought): 0 reproducible, 11 scattered-accepted, 16 findings of the 27 by the two-class rule; the stations 0.0-0.02 and 0.65-1.0 are scattered-accepted (<= 1e-3), the others findings (largest 0.111): the resampling changes the table also where README section 3 predicts no change (it predicts only 0.25-0.65); this is reported, not read as a miss before the comparison is made.
* No README line, prediction, tolerance, reading rule or gate is changed by this addendum. Next: `decks`, then J2, J3, J4 (README section 1).
