# L5 T127 result: `flat_cut` is the default of `bem.twist_estimator`

Decision: `odd/tasks/l5-two-way.md` L281. Pre-set: `README.md` (rev 1, hashes in `preset_sha256.txt`). Baseline 0c821d7f (`head`). Working tree uncommitted. Written 2026-12-26.
Mesh statement for M3 / M4: gmsh chord-scaled coupling mesh of the cases `t126_*_n20` / `t126_*_n30` (N20 33091 nodes, N30 70681), pickled once (`$SCRATCH/tmp/l5_t127/mesh`); reads only, nothing solved, no convergence claim.

## 1. Which evidence is on which tree

| tree | what it is | evidence on it |
|---|---|---|
| `head` | `git archive` of 0c821d7f | M1 before (job 11800479, `xml_head`); M3 / M4 old side (`reads_old`) |
| `after2` | head + the working tree as it was on 2026-12-25 20:42 (BEFORE the D1 - D5 fixes; src digest e8d679860d295b23) | M1 job 11800499 (`xml_after2`, `compare_A.json`, `compare_B.json`); M3 / M4 `equal_n20.json`, `equal_n30.json` (`reads_final`); **the independent verification** |
| `after3` | head + every file changed in the FINAL working tree under src/, tests/, cases/ and tools/ (9 files, `after3_overlay.txt`; byte-identical to the working tree after the job; src digest ba83c111115d708a) | M1 job 11800856 (`xml_after3`, `compare_*_final.json`, `compare_*_after2_to_after3.json`); M2 `check_quick_final.log`; M3 / M4 `equal_n20_final.json`, `equal_n30_final.json` (`reads_final3`, read with the working tree's package) |

The D1 - D5 fixes and the final re-measurement of this file are NOT independently verified: the verifier read `after2`.

## 2. Gates, final numbers (after3 / final working tree)

| gate | result | numbers |
|---|---|---|
| M1 set A (`tests/validation/bem tests/bem`), head -> after3 | no gate; **0 outcomes moved** | 435 passed / 4 failed / 4 error / 1 xfail -> 449 / 4 / 4 / 1; 440 common, 440 same outcome; 4 tests removed, 18 new (all passed); 16 same-outcome tests with different captured text (section 5) |
| M1 set B (consumers), head -> after3 | no gate; **0 outcomes moved** | 147 passed / 5 failed / 2 skipped both sides; 154 common; 12 tests with different text (section 5) |
| M1 after2 -> after3 | **0 outcomes moved** | A 445 / 4 / 4 / 1 -> 449 / 4 / 4 / 1, 454 common, 4 new tests (the D1 / D2 tests), 6 text differences (5 round-off or node-order prints, 1 known-red array print); B 154 common, 1 text difference = the D3 row back at -0.582 % |
| M2 `scripts/check.sh quick` on the final tree | PASS | 75 passed, 1 xfailed in 81.22 s (`logs/check/quick-20261226T085410.log`); the earlier log `quick-20261226T081636.log` (75 / 1) predates the last source edit (08:32) |
| M3 absent(new) == explicit flat_cut(new), `np.array_equal` | PASS N20, PASS N30 | 112 arrays each, none unequal; 52 of 53 strips cut, fallback [0]; effective absent = cut = `flat_cut` |
| M4 ring(new) == ring(old) and == absent(old), `np.array_equal` | PASS N20, PASS N30 | 8 arrays each pair, none unequal; also explicit flat_cut(new) == explicit flat_cut(old), 112 arrays |
| control (the gate can fail) | | max abs(absent(new) - absent(old)) read: 0.2977 deg (N20), 0.1891 deg (N30) |
| reads_final3 against reads_final (after2), array by array | all equal | ring_n20 122, cut_n20 113, ring_n30 122, cut_n30 113 common arrays; no key only on one side, none unequal, `effective` strings equal (`reads_final3_vs_final.json`) |

Red set, identical on head, after2 and after3. A: the 4 known-red (3 `test_force_projection_load_frame`, 1 `test_wall_flow_activation::test_without_the_property_map_every_strip_falls_back`) and the 4 setup errors of `test_twist_estimator_box_skin_t53`. B: 4 `tests.software.test_fsi_output_switch` and `test_bem_fsi_deformed_geometry::test_elastic_twist_matches_the_nodal_section_rotation` (known-red).
Tests removed (4, renamed or replaced on purpose): `test_twist_estimator_box_skin::test_absent_or_ring_is_the_pre_key_arithmetic[cfg0|cfg1]`, `::test_config_key_exists_and_defaults_to_ring`, `test_twist_estimator_flat_cut::test_other_estimators_build_no_cut[cfg2]`. New (18): listed in `compare_A_final.json` `only_after`.

Tool change for M3 / M4 on the final tree (`tools/l5tw_t127.py reads`, stated in its docstring): the ring cases now carry `twist_estimator: ring` (D5), so "absent" is the ring case with the key removed in memory, and the guard accepts the ring case with `ring` (or still keyless). `equal` is unchanged.

## 3. Independent verification (2026-12-26, on after2; reported through the parent, no VERIFICATION.md on disk)

CONFIRMED: the pre-set hash; the design as pre-set; no band, expected value or registry edited; M1 with its own junit parser; the moved numbers of section 5; M3 / M4 with its own loop. Found D1 - D5 (section 4) and the consumer list (section 6).

## 4. D1 - D5 and their fixes (second worker, test-first, after after2 was measured; 54 passed in the three touched test files)

| | defect | fix |
|---|---|---|
| D1 | `twist_estimator_effective` misreported for `box_skin` with every strip on the ring | effective / reason are read-only properties; reason `fallback_no_strip_box`; test `test_box_skin_with_every_strip_on_the_ring_is_named_ring` |
| D2 | effective `none` while the ring is read when `deformed_twist` is enabled after construction (`case3_helpers.py:389`, `tools/l7a_common.py:99`) | reported as `ring`, reason `enabled after construction: no cut built`; tests `test_twist_enabled_after_construction_reads_the_ring_and_says_so[None|ring]`, `test_twist_disabled_after_construction_is_named_none` |
| D3 | the "equal nodal weights" row of `test_case3_static_flow` degenerate on after2 (-0.582 % -> +1.876 %, bitwise the production row) | row back at -0.582 % (profile max 0.732 %), measured on after3: identical text to head |
| D4 | `docs/cli-reference.md` stale | updated |
| D5 | cases `t126_ring_n20` / `n30` keyless (would silently become flat cut) | both carry `twist_estimator: ring` |

## 5. Findings: every number that moved, head -> after3 (no outcome changed, nothing edited to absorb them)

| test | quantity | head | after3 |
|---|---|---|---|
| `rotor.test_bem_fsi_deformed_geometry::test_elastic_twist_matches_the_nodal_section_rotation` (known-red, bound 1e-6 deg) | production twist against the S42 skin-weighted ring reference, max | 3.433e-03 deg | 6.594e-02 deg |
| the same (reported lines) | against the plain ring fit / S42 equal weights / nodal drilling, max | 0.5822 / 0.5042 / 6.6142 deg | 0.5987 / 0.5662 / 6.6801 deg |
| `blade.test_blade_deloading_vs_reference` | tip section rotation (r_ref 120.9699 m) | -3.4194 deg | -3.3972 deg |
| the same | multi-cell tip section rotation | -3.2798 deg | -3.2601 deg |
| the same | thrust, twist + radii (production path) | -9.37 % | -9.36 % |
| the same and `test_one_way_de_loading_reduces_thrust_and_power` | thrust, exact production path (deformed radii) | -8.98 % | -8.97 % |
| `rotor.test_bem_fsi_deformed_geometry::test_frozen_projection_conserves_the_deformed_strip_load` (T64 attribution print) | pure length / end rule / net | +0.1996 / +0.9401 / +0.7385 % | +0.1997 / +0.9448 / +0.7433 % |
| `fsi_analytic.test_case3_static_flow::test_two_way_twist_profile...[0.6]`, `[0.8]` | fixed-point iterations (tip, profile, amplification unchanged to the printed digits) | 39, 98 | 38, 95 |
| 11-strip synthetic meshes (`test_deformed_presweep`, `test_prebend_guard`, `test_deformed_presweep_default`) | new WARNING: no strip is cut (strips 0 - 10), all read the ring | - | present |
| production-mesh tests (`test_torque_sense_vs_openfast`, `test_wall_flow_activation` x2, `test_blade_deloading_vs_reference`, `test_bem_fsi_deformed_geometry::test_rigid_path...`) | new WARNING: strip [0] reads the ring | - | present |
| WARNING wording | "read the ring (production) estimator" | | "read the ring estimator" |

Not findings (run-to-run prints, also present after2 -> after3 with no source cause): `test_production_load_conservation` max strip 8.98e-15 -> 4.66e-16; `test_ring_grouping_production` 2.73e-13 -> 2.86e-13; `test_wall_flow_leaves_the_applied_resultant_unchanged` 4.0e-15 -> 1.8e-15; `test_section_rotation_bending_leak` the strip index of a 0.0000 deg maximum; `test_a_rigid_bending_field_reads_zero_twist...` 4.59e-14 -> 2.54e-14 deg; the array print of the known-red wall-flow failure (node order).

## 6. NOT fixed, for the user (verifier's consumer findings)

1. Keyless cases now run `flat_cut` silently: `cases/l5_twoway_rated/{fluid,smoke,t107_n20,t118_n20,t118_n20_smoke_ctl,t118_n30}`, `tools/l5tw_t5_cases/fluid.yaml.in`, the fluid yamls under `tests/IEA15MW/**` and `tests/exp_*` with `deformed_twist` on; `scripts/slurm/l5_t24_tight.sbatch`, `l5_t71_tight.sbatch` with `TWEST` unset.
2. Tools that rebuild from keyless cases change their read on the working tree: `l5tw_t30`, `t46`, `t64`, `t65`, `t73`, `t75`, `t86`, `t103`, `t107_replay`; `l5tw_t61_preserve.py` treats an absent key as ring.
3. The L7 tools through `l7a_common.enable_feedback` still read the ring (now reported as `ring`, no longer `none`).
4. Proofs in the T68-follow, T69, T70, T77, T107, T118 and T126-ring scripts expect `ring` and abort loudly.
5. 8 pre-existing reds are absent from `scripts/known-red-full.txt` (4 `test_fsi_output_switch`, 4 setup errors of `test_twist_estimator_box_skin_t53`): red on head too, not caused by T127; the registry is re-derived with `--record`, never by hand.
6. Synthetic callers with `section_weights="equal"` and no key (e.g. `tools/ladder_case3_cases`) may be degenerate like D3: not searched.
7. `bem_twist_estimator.json` is written once at run start.
8. AGENTS.md row "section rotation (twist)" still says the default is `ring`: stale since this task (L281), to be updated at the handoff.

## 7. Status

Implemented, measured on the final tree, verified independently on after2; the D1 - D5 fixes and section 2 are the worker's numbers. No band, anchor, expected value or registry edited. Not committed.
