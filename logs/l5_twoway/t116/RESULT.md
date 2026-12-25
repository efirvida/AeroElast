# T116 RESULT (worker numbers, not independently verified; not committed)

**The gmsh mesher of the L5 coupled runs is not affected, by the defect or by the fix.** Step 5 (static solves) is not applicable under the pre-set.

- Fix: `keypoints.py`, 8 lines added, 4 removed (`src.diff`); sha256 1c8b407f -> 89ef796d. Rule Z: an all-zero band stays zero.
- g1(a), 54 stations and the whole blade (`scan_before.json`, `scan_after.json`, `compare.out`): official blade identical; 36 stations that read before identical; 10 stations (eta 0.8163 - 0.95) now read, identical to T113's 1e-6 mm floor, no reinforcement material; 8 stations still fail (below).
- g1(b), official blade, coupled-run arguments (web floor and tip cap included): N20 38485 nodes / 39667 elements, N30 83953 / 85721; all 11 arrays byte-identical before / after, and also with every legacy product removed before meshing (`N*_poison.json`).
- g2: RED 9 failed (all the ValueError), 1 passed (characterisation); GREEN 10 passed.
- g3: `check[quick]`: 75 passed, 1 xfailed, OK (`quick.out`).
- g4: no new failure, over split runs. `full_only_a.out`: 185 passed, 1 failed, OK (the failure is the registry's `test_runner_gmsh_blade_dispatch_is_unchanged`). `full_only_b1.out` / `b2` / `b3` (reproducibility module, IEA-15 / IEA-22 / IEA-3.4): 2 passed each, OK. The first attempt as a single run was killed (rc 137, `full_only_killed.out`; login-node limit of 1800 s CPU per process) and is not counted. SLURM job 11800194 repeats the same module and is not needed for the gate.

## Left open
- **Second, separate defect, not fixed:** constant-section yamls at eta <= 0.0816 and >= 0.9592 still do not read: `IndexError`, `stackdb.py:126` (seen on the unfixed code with the floor at eta 0.9796; the other stations give the same message). The whole blade is not hit.
- **Rule N** (no reinforcement ply at zero width even if the yaml gives a thickness): not implemented; differs from Z only for such a yaml (0.0028 / 0.0057 / 0.0028 m3 on the hand-made probe of README), only in the legacy stacks.
- T113's floor in `tools/l5tw_t113.py` is now redundant and was left in place.
- No mutants were run. SLURM refused the scan and mesh jobs (`AssocMaxSubmitJobLimit`), so every reported number was run on the login node (commands in the module docstring of `tools/l5tw_t116.py`); no sbatch script is kept.

## Correction to DIAGNOSIS.md
The scan has 54 stations, not 55; the 18 failures are right.
