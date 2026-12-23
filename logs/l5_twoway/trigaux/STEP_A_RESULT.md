# T114 Step A result: our OpenFAST v5.0.0 against the BEM + BeamDyn column of Trigaux, Chatelain, Winckelmans (2024)

**Pre-set:** `logs/l5_twoway/trigaux/STEP_A_PRESET.md`, sha256 `0088a3433c1cd9bcb2d8f464e5ee6120aa2bc6e4661ba6ec72a4c898426c5f70`, frozen `2026-12-23T15:56:11-03:00` (`step_a/preset_sha256.txt`, `preset_time.txt`; `sha256sum -c` OK at the end of this unit). No OpenFAST output of a Step A case existed or was read before it (section 12). **Step A only:** Step B (our shell), the status of rows TG1-TG7 and gravity with tilt in the solid are NOT decided and were not touched.
Every paper number is the read-only explorer's UNVERIFIED read of the paper's Table 1 (`[P]`); nobody working on this unit has opened the paper. No band, default, anchor, registry, store row, `src/`, `crates/`, AGENTS.md, skill, shared tool, `odd/tasks/l5-two-way.md` or the draft README was changed.

## 1. Verdict in one table (pre-set rule: within 5 % of the paper value, delta rows within 0.2 pp, nominal case against the paper BEM column [P])

| row (draft id) | ours (nominal) | paper BEM [P] | gap | gap % | band | verdict | floor (draft formula) | floor / band |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| tip flap [m] (TG1) | 11.8742 | 11.7600 | +0.1142 | +0.97 % | 0.5880 | **REPRODUCED** | 1.8783 | 3.2 |
| tip edge [m] (TG2) | -1.0123 | -1.0200 | +0.0077 | +0.76 % | 0.0510 | **REPRODUCED** | 0.3107 | 6.1 |
| tip torsion [deg] (TG3) | -2.8316 | -2.8300 | -0.0016 | -0.06 % | 0.1415 | **REPRODUCED** | 0.4093 | 2.9 |
| delta CT [pp of rigid] (TG4) | -8.3123 | -8.9552 | +0.6429 |  | 0.2000 | **NOT REPRODUCED** | 1.8984 | 9.5 |
| delta CP [pp of rigid] (TG5) | -0.9513 | -1.8443 | +0.8930 |  | 0.2000 | **NOT REPRODUCED** | 5.1925 | 26.0 |
| rigid CT, N1 (TG6) | 0.8055 | 0.8040 | +0.0015 | +0.18 % | 0.0402 | **REPRODUCED** | 0.0973 | 2.4 |
| rigid CP, N1 (TG7) | 0.4874 | 0.4880 | -0.0006 | -0.13 % | 0.0244 | **REPRODUCED** | 0.0080 | 0.3 |

Flexible CT and CP (information, not rows; N1 = OpenFAST's own channels): CT 0.7311 against 0.732 (-0.12 %), CP 0.4779 against 0.479 (-0.23 %).

Reading, no tuning: the five absolute rows are reproduced (0.06-0.97 % from the paper, far inside the 5 % band) at pitch 0, density 1.225, deck hub radius and loose coupling DT 0.01 s, which is the nominal fixed before any value. **Both delta rows are NOT REPRODUCED under the pre-set definition** (dimensional shaft thrust and power ratio): our flexible rotor loses 8.31 % of thrust and 0.95 % of power, the paper's -8.96 % and -1.84 % [P, arith], gaps +0.64 pp and +0.89 pp (0.2 pp band; the paper's own rounding floor on delta CP is about 0.21 pp). Where the gap sits is in section 6.

**What 'reproduced' does not mean.** The floor (the larger of the nominal gap and the spread over the bracket) exceeds the band on every row but rigid CP; the unknown pitch alone moves tip flap by 0.90-0.97 m (1.5-1.7 bands), tip edge by 0.15-0.16 m (3 bands), rigid CT by 0.047-0.051 (1.2 bands). Pitch -1 or +1 deg, and the L5 q0 blade table, leave the band on flap and edge; pitch +-1 also on rigid CT. The agreement is a property of the nominal case, not of every input the paper leaves open.

## 2. What was run

| job | partition, tasks | state, elapsed | cases |
|---|---|---|---|
| 11797458 (`l5t114_a`) | `sequana_cpu_dev`, 6 | COMPLETED 0:0, 00:07:20 | `nom_flex nom_rigid chk_edge90 chk_edge270 chk_tilt chk_cone` |
| 11797469 (`l5t114_b`) | `sequana_cpu_dev`, 12 | COMPLETED 0:0, 00:08:49 | `pitchm1 pitchp1 rho1200 ua0 skew0 hub3`, each flexible and rigid |
| 11797492 (`l5t114_c`) | `sequana_cpu_dev`, 11 | COMPLETED 0:0, 00:11:40 | `dt020 towerflex toweraero` flexible and rigid; `tors10 mu10 bdord12 bdref4 table0r` flexible |

29 OpenFAST runs (25 run cases at TMax 120 s, 4 parked checks at 40 s), 0 failed; every log has `OpenFAST terminated normally`. 3 of the 6 allowed jobs used. J3's first submission was refused (`AssocMaxSubmitJobLimit`: the user's other queued jobs count) and was resubmitted once J2 had finished, as AGENTS.md prescribes. Each job recorded commit `6d34e907`, the sha256 and the exact bytes of the tool files (`step_a/provenance_job-<id>/`): the tool it ran is `daf37a47...` (the frozen one) and the wrapper `baef3ae4...`. Single precision was not used: `$SCRATCH/openfast-5.0.0-dp/bin/openfast` (v5.0.0, double). J1's log starts with a harmless `slurmstepd` message about the TMPDIR inherited from the submitting shell; the script sets its own `$SCRATCH/tmp/l5_t114/job-<id>` before any case starts.

## 3. Gates (pre-set section 6 and 5)

* **G1 complete:** all 25 run cases, `terminated normally`, rc 0, `t_end` 120 s.
* **G2 settled (last four against previous four rotations, 82.79-120 s against 45.58-82.79 s):** passed for the nominal pair on all nine quantities and for **every** bracket case on every row; the largest drift of the nominal is 3.7e-05 in absolute terms (flap 2.8e-6 m, edge 7.1e-6 m, torsion 8.3e-6 deg, delta CT 9.8e-6 pp, delta CP 3.7e-5 pp) against tolerances of 0.1176 m, 0.0102 m, 0.0283 deg, 0.04 pp. The eight single-rotation means of the nominal agree to the fourth decimal (flap 11.8742 m, edge -1.0123 m, torsion -2.8316 deg in every rotation). No bracket case was excluded as unsettled. The 200 s extension rule was not triggered.
* **G3 rigid residual:** the x1e3 twin's mean tip flap is 0.0149 m (limit 0.1 m); 0.0139-0.0158 m in every rigid case.
* **G4 frame proven: passed** (six items, section 4).

## 4. Proof of the frame (pre-set section 5)

| check | what it proves | closed-form expectation (input files only) | measured (OpenFAST, mean over 20-40 s) | pass |
|---|---|---|---|---|
| `chk_edge90` | y_r up at azimuth 90: u_y < 0 | (x -0.087 / +0.087, y -1.044) m | (+0.1353, -1.2149) m, dominant / expected = 1.164 | True |
| `chk_edge270` | y_r down at azimuth 270: u_y > 0 | (x +0.087 / -0.087, y +1.044) m | (-0.1438, +1.2148) m, dominant / expected = 1.164 | True |
| `chk_tilt` | tilt -6 is nose up and in the root frame: u_x > 0 | (x +0.156, y +-0.007) m | (+0.1628, +0.0018) m, dominant / expected = 1.046 | True |
| `chk_cone` | cone -4 (tips upwind) is in the root frame: u_x < 0 | (x -0.222, y -+0.008) m | (-0.2343, +0.0202) m, dominant / expected = 1.053 | True |
| nominal flap and thrust | x_r points downwind | - | flap +11.8742 m, thrust +1.6504 MN | True |
| nominal torsion against AeroDyn | BD tip rotation about z_r = minus AeroDyn elastic twist (node 50) | - | BD -2.8316 deg, minus (Theta - BlTwist) -2.9179 deg, difference 0.086 deg (3 %) | True |

So, for OpenFAST v5.0.0 and the deck blade: `B1TipTDxr` is the downwind flap displacement in a root frame that includes tilt and cone, `B1TipTDyr` is positive towards the trailing edge (the clockwise rotor's tangential sense reversed), and the z component of the rotation vector of `B1TipRD*r` is negative for nose-down twist. The measured magnitudes are 4-16 % above the closed-form beam (within the 30 / 40 % pre-set tolerances); the sign of the small x displacement at azimuth 90 matches the negative-twist-convention column, a detail the proof did not need. **This proves OpenFAST's frame and sign, not that the paper's frame is the same** (the paper's definition is read from its sentences only).

## 5. Bracket: effect of each switch (switch minus nominal), and which switch moves each row most

| switch | flap | edge | torsion | ct_rigid | cp_rigid | d_ct | d_cp |
|---|---:|---:|---:|---:|---:|---:|---:|
| `pitchm1` | +0.9047 | -0.1567 | +0.0130 | +0.0465 | -0.0056 | +0.8802 | +2.7800 |
| `pitchp1` | -0.9736 | +0.1539 | -0.0309 | -0.0508 | -0.0045 | -1.0183 | -2.4125 |
| `rho1200` | -0.1725 | +0.0181 | +0.0540 | +0.0000 | -0.0000 | +0.2270 | +0.1386 |
| `ua0` | +0.0005 | +0.0000 | +0.0002 | -0.0000 | -0.0002 | +0.0039 | +0.0062 |
| `skew0` | -0.0011 | +0.0002 | -0.0026 | -0.0001 | -0.0001 | +0.0023 | -0.0354 |
| `hub3` | -0.0883 | +0.0044 | +0.0529 | -0.0006 | +0.0010 | +0.2451 | +0.0593 |
| `dt020` | +0.0003 | +0.0000 | -0.0003 | +0.0000 | -0.0000 | -0.0010 | +0.0012 |
| `towerflex` | +0.0002 | +0.0003 | -0.0034 | +0.0004 | +0.0000 | +0.0040 | +0.0725 |
| `toweraero` | -0.0064 | +0.0011 | -0.0005 | +0.0031 | +0.0024 | -0.0181 | -0.0373 |
| `tors10` | +0.0000 | +0.0000 | +0.0001 | n/a | n/a | -0.0000 | -0.0008 |
| `mu10` | +0.0000 | +0.0001 | -0.0001 | n/a | n/a | +0.0006 | +0.0023 |
| `bdord12` | +0.0129 | -0.0020 | -0.0774 | n/a | n/a | +0.0325 | +0.0188 |
| `bdref4` | -0.0127 | +0.0032 | +0.0040 | n/a | n/a | +0.0140 | +0.0068 |
| `table0r` | -0.7531 | -0.0978 | -0.3553 | n/a | n/a | -0.3922 | -0.1603 |

Units: m, m, deg, CT, CP (N1 channels), pp, pp. `n/a` = structural-only switch, its rigid reference is the nominal rigid twin (nothing measured on the rigid rotor).

Largest move per row (|effect| / band, pre-set ranking over settled cases): **flap**: `pitchp1` (-1.66 bands); **edge**: `pitchm1` (-3.07 bands); **torsion**: `table0r` (-2.51 bands); **ct_rigid**: `pitchp1` (-1.26 bands); **cp_rigid**: `pitchm1` (-0.23 bands); **d_ct**: `pitchp1` (-5.09 bands); **d_cp**: `pitchm1` (+13.90 bands).

Values of every case, and the cases outside the band on each absolute row (informational: bracket cases are not verdict cases):

| case | flap | edge | torsion | ct_rigid | cp_rigid | d_ct | d_cp |
|---|---:|---:|---:|---:|---:|---:|---:|
| nominal | 11.8742 | -1.0123 | -2.8316 | 0.8055 | 0.4874 | -8.3123 | -0.9513 |
| pitchm1 | 12.7788 | -1.1690 | -2.8186 | 0.8520 | 0.4818 | -7.4322 | 1.8287 |
| pitchp1 | 10.9006 | -0.8584 | -2.8625 | 0.7547 | 0.4829 | -9.3306 | -3.3638 |
| rho1200 | 11.7017 | -0.9942 | -2.7776 | 0.8055 | 0.4874 | -8.0853 | -0.8127 |
| ua0 | 11.8746 | -1.0123 | -2.8313 | 0.8054 | 0.4872 | -8.3084 | -0.9451 |
| skew0 | 11.8731 | -1.0121 | -2.8341 | 0.8054 | 0.4873 | -8.3100 | -0.9867 |
| hub3 | 11.7859 | -1.0079 | -2.7786 | 0.8049 | 0.4884 | -8.0673 | -0.8920 |
| dt020 | 11.8744 | -1.0123 | -2.8319 | 0.8055 | 0.4874 | -8.3133 | -0.9500 |
| towerflex | 11.8744 | -1.0120 | -2.8350 | 0.8059 | 0.4874 | -8.3083 | -0.8788 |
| toweraero | 11.8678 | -1.0112 | -2.8320 | 0.8085 | 0.4898 | -8.3304 | -0.9886 |
| tors10 | 11.8742 | -1.0123 | -2.8315 | n/a | n/a | -8.3124 | -0.9521 |
| mu10 | 11.8742 | -1.0122 | -2.8316 | n/a | n/a | -8.3117 | -0.9489 |
| bdord12 | 11.8870 | -1.0143 | -2.9090 | n/a | n/a | -8.2798 | -0.9325 |
| bdref4 | 11.8614 | -1.0091 | -2.8275 | n/a | n/a | -8.2983 | -0.9445 |
| table0r | 11.1211 | -1.1101 | -3.1868 | n/a | n/a | -8.7045 | -1.1116 |

Outside the 5 % band: flap `pitchm1 pitchp1 table0r`; edge `pitchm1 pitchp1 table0r`; torsion `table0r`; rigid CT `pitchm1 pitchp1`; rigid CP none. Delta rows: every case is outside the 0.2 pp band for both deltas; **no single switch brings both deltas within 0.2 pp** (`pitchp1` gives delta CT -9.33, gap -0.37 pp, but delta CP -3.36, gap -1.52 pp; `table0r` -8.70 and -1.11, gaps +0.25 and +0.73 pp). No combination of switches was searched (not pre-set; it would be tuning).

Flat switches, as predicted: `ua0` (steady state converges to the static polars), `skew0` (tilt is only 6 deg), `towerflex`, `toweraero`, `dt020`, `tors10`, `mu10`, `bdord12`, `bdref4` move flap by <= 0.013 m, edge by <= 0.0032 m, torsion by <= 0.078 deg (`bdord12`), delta CT by <= 0.033 pp, delta CP by <= 0.073 pp. Loose-coupling lag: DT 0.02 s moves flap +0.0003 m, torsion -0.0003 deg, delta CT -0.0010 pp, delta CP +0.0012 pp; the linear extrapolation to DT -> 0 (`2 v(0.01) - v(0.02)`) gives flap 11.8739 m, delta CT -8.3113, delta CP -0.9525 (diagnostic only). Hub radius 3 m (TSR 9.006 instead of 9.079): flap -0.088 m, torsion +0.053 deg, delta CT +0.245 pp, delta CP +0.059 pp.

## 6. Where the delta gap sits, and a post-freeze diagnostic (NOT a pre-set rule; no verdict uses it)

The pre-set (and the draft, section 1) defines the delta rows on dimensional thrust and power, on the assumption that the rotor area drops out of a flexible-over-rigid ratio. For OpenFAST's own channels it does not: `RtAeroCt` and `RtAeroCp` use `RtArea = pi rmax^2` with rmax the instantaneous maximum node radius in the rotor plane, and the flexible rotor's area is 46003 m^2 against 45540 m^2 for the rigid one (+1.02 %, the coned tip swings towards the rotor plane). After the nominal data were read the diagnostic was added to the report (test-first, `postfreeze_diag_tests_red.out`): the delta of the **ratio of the OpenFAST channels** is

| candidate | delta CT | gap to paper | delta CP | gap to paper |
|---|---:|---:|---:|---:|
| N1_openfast | -9.2347 | -0.2794 | -1.9477 | -0.1034 |
| N2_R120_U | -8.3123 | +0.6429 | -0.9513 | +0.8930 |
| N3_Rtip_U | -8.3123 | +0.6429 | -0.9513 | +0.8930 |
| N4_rigidarea_U | -8.3123 | +0.6429 | -0.9513 | +0.8930 |
| N5_rigidarea_Ucos | -8.3123 | +0.6429 | -0.9513 | +0.8930 |
| N6_R120_U_rho1225 | -8.3123 | +0.6429 | -0.9513 | +0.8930 |

Every fixed-area candidate equals the dimensional delta; only N1 differs, by -0.92 pp (CT) and -1.00 pp (CP). Under N1 the gaps shrink to -0.28 pp (CT, still outside 0.2 pp) and -0.10 pp (CP, inside 0.2 pp but below the paper's own rounding floor of about 0.21 pp). This is consistent with the paper's flexible and rigid CT / CP being OpenFAST's channel values, but **it is not shown**: the paper's normalisation is NOT STATED, and a fit found after the fact is not evidence (pre-set section 7). The pre-set verdict stays **NOT REPRODUCED** for both delta rows. The pre-set sentence 'area and normalisation drop out' of the delta rows was wrong for the OpenFAST channels; it is corrected here, not in the frozen file.

## 7. Normalisation candidates (pre-set section 7), nominal

| candidate | rigid CT | rigid CP | flex CT | flex CP | all four within 5 % |
|---|---:|---:|---:|---:|---|
| N1_openfast | 0.8055 | 0.4874 | 0.7311 | 0.4779 | True |
| N2_R120_U | 0.8020 | 0.4826 | 0.7353 | 0.4780 | True |
| N3_Rtip_U | 0.7892 | 0.4749 | 0.7236 | 0.4704 | True |
| N4_rigidarea_U | 0.7967 | 0.4794 | 0.7305 | 0.4749 | True |
| N5_rigidarea_Ucos | 0.8055 | 0.4874 | 0.7385 | 0.4827 | True |
| N6_R120_U_rho1225 | 0.8020 | 0.4826 | 0.7353 | 0.4780 | True |

All six candidates reproduce all four absolute values within 5 % (their spread, about 2-3 % of the value, is below the band), so **the normalisation is not pinned** (pre-set rule: pinned only if exactly one candidate reproduces all four): None. The verdict of rigid CT and CP uses N1 and is REPRODUCED; it would be so under any candidate. TG6 / TG7 therefore stay NOT COMPARABLE in the draft's vocabulary as to the normalisation (their status is not decided here). The density candidate (`rho1200`, N6) changes rigid CT / CP by < 0.0001 under N1 (the run's own density is used) and by 2 % under a fixed 1.225.

## 8. Predictions of the pre-set (section 9) against what was measured

* Signs: flap +11.87 m, edge -1.012 m, torsion -2.832 deg, delta CT -8.31 pp, delta CP -0.95 pp: **as predicted**.
* Edge floor dominates its band (draft TG2): floor 0.311 m against 0.051 m (6.1 bands). **As predicted in direction**, but the cause is the unknown pitch (+-0.15 m), not the paper's fluid spread.
* DT 0.010 -> 0.020 flat at the T110 size (<= 0.0022 pp, 0.0005 m, 0.0004 deg): **held** (0.0010 pp, 0.0003 m, 0.0003 deg).
* BeamDyn mu x10 changes the flexible means by <= 0.05 %: **held** (<= 0.0001 on flap, edge, torsion; <= 0.0023 pp on the deltas).
* No numeric prediction of any absolute value was made (the draft gives none).

## 9. What stays NOT SHOWN

* The paper's numbers themselves (unverified table read), its definition of the frame, of the tip node and of the torsion, and the sign of its cone and tilt; our G4 proves OpenFAST's frame only. BeamDyn's tip rotation and AeroDyn's node-50 twist differ by 0.086 deg (3 %): the torsion definition moves the row by that much.
* OpenFAST v3.5.0 against v5.0.0; tight coupling and the paper's dt 0.0005 s (only a loose DT pair was run; the optional DT 0.0005 / 200 s case was excluded by the parent's choice).
* Pitch, density, tower, BeamDyn discretisation, hub radius and blade table are bracketed, not known; the paper's values for them are not recovered by this exercise (the nominal agrees with the paper at pitch 0, but pitch +-1 deg also agrees or disagrees with it in the ways of section 5).
* Whether the paper's deltas are channel ratios (section 6) and which normalisation it used.
* BEM_Mod 2, a BeamDyn blade split into several members, ElastoDyn rigid blades instead of the x1e3 BeamDyn twin, a 200 s run (the 120 s run is periodic to 1e-5, so the extension rule did not apply).
* Anything about Step B: our shell + CCBlade at this point, the TG row status, gravity with tilt in the solid.

## 10. TDD evidence

* RED: `scripts/aeroenv.sh python -m pytest tools/tests/test_l5tw_t114.py -q -x`: `ModuleNotFoundError: No module named 'l5tw_t114_trigaux_stepa'` (collection error), `step_a/tests_red.out`.
* The first GREEN run had 2 failures: a real defect (integer switches such as `UA_Mod` were written `0.0`; fixed, and the test now asserts the integer text) and a test tolerance tighter than the 9-digit synthetic file. A second real defect (predictions and `frame_check` used different component layouts) and a misleading `0.0` rigid effect for structural-only switches were found by the report tests and fixed.
* GREEN: `... pytest tools/tests/test_l5tw_t114.py tools/tests/test_l5tw_t114_sbatch.py -q`: **92 passed** (`step_a/tests_green_postfreeze.out`); `ruff check` clean on the tool and the tests.
* The wrapper and its tests were written together, not test-first: the tests were then shown sensitive by neutralising the final exit line (3 failed, `sbatch_tests_red_mutation.out`), restored byte-identical (sha256 equal). The unsettled-case exclusion was likewise added code-first and shown sensitive by mutation (`exclusion_red_mutation.out`). The post-freeze diagnostic was test-first (RED `postfreeze_diag_tests_red.out`).
* PRESERVE: the shared tools `tools/l5_twoway_openfast_deck.py` and `tools/l5tw_t38_fluid_term.py` are only imported; `git diff` on them is empty and their sha256 equal the frozen ones.

## 11. Files written

* `logs/l5_twoway/trigaux/STEP_A_PRESET.md` (frozen), `STEP_A_RESULT.md` (this file).
* `logs/l5_twoway/trigaux/step_a/`: `preset_sha256.txt`, `preset_time.txt`, `decks_manifest.json` (sha256 and changed lines of all 29 decks), `frame_predictions.json`, `predict.out`, `means.json` (and `means_frozen_tool_read.json`), `report.json` / `report.md` (final tool) and `report_frozen_tool.json` / `.md` (the frozen tool's first read; the verdict section is identical), `report_J1.out`, `report.out`, `smoke_prefreeze.out/.time`, `submit_J*.txt`, `job-l5t114_{a,b,c}-<id>.out`, `provenance_job-<id>/` (git state, sha256, exact tool bytes), `tool_final/` (the final tool, tests and wrapper, with sha256), the test logs.
* `tools/l5tw_t114_trigaux_stepa.py`, `tools/tests/test_l5tw_t114.py`, `tools/tests/test_l5tw_t114_sbatch.py`, `scripts/slurm/l5_t114_run.sbatch` (untracked, not committed).
* Outside the worktree: `$SCRATCH/l5_twoway/t114/` (29 decks and outputs, 7.5 GB), `$SCRATCH/tmp/l5_t114*` (job and smoke TMPDIRs), `$SCRATCH/tmp/t114_*` (helper copies and a hash list). The smoke / timing outputs inside `nom_flex` and the other case directories (`smoke.out`, `timing*.out`) were never read.

## 12. Honest notes on order

* Before the freeze (listed in the pre-set section 2): the tool and tests, the deck generation, input-only closed-form predictions, a 2 s smoke of 17 deck types (return codes only), one 2 s / 12 s timing of `nom_flex` (wall time only). The run length went from the draft's 60 / 80 s to 120 s on that timing, before any value existed.
* After the freeze: three jobs, the first read of J1 (nominal and checks), the second submission waiting on the submit limit, and the post-freeze diagnostic of section 6 (final tool sha256 `eca86cc2...`, the frozen one `daf37a47...` is what the jobs ran and what produced `report_frozen_tool.*`). No rule, band, gate or case changed.
* Another unit's changes (`tools/l5tw_t112*.py`, `t113*`, `scripts/slurm/l5_t115_*.sbatch`) appeared in the worktree during this unit; they are not mine and were left alone.

## 13. Ready-to-paste log entry draft (numbered L247; L246 is the last entry; renumber if another entry landed)

```
- L247 (2026-12-23, worker under the parent; S5 S14 S17; follows L246; Step A of T114 only: Step B, the status of rows TG1-TG7 and gravity with tilt in the solid NOT decided and not touched; logs/ is git-ignored, tool, tests and wrapper untracked, not independently reviewed). PRE-SET frozen BEFORE any case ran: `logs/l5_twoway/trigaux/STEP_A_PRESET.md` sha256 0088a3433c1cd9bcb2d8f464e5ee6120aa2bc6e4661ba6ec72a4c898426c5f70, 2026-12-23T15:56:11-03:00. STEP A MEASURED: our OpenFAST v5.0.0 (double precision, `$SCRATCH/openfast-5.0.0-dp`, surviving decks `$SCRATCH/l5_twoway/openfast` as the base, loose coupling DT 0.01 s, TMax 120 s, 9 m/s uniform, 6.45 rpm, tilt -6 / cone -4 (deck signs) / prebend 4 m, gravity 9.80665, pitch 0, rho 1.225, UA_Mod 3, deck BeamDyn blade, tower off) against the explorer's UNVERIFIED read of Table 1 (BEM + BeamDyn column) of Trigaux, Chatelain, Winckelmans (2024). Jobs 11797458 (nominal pair + 4 parked frame checks), 11797469 and 11797492 (13 bracket switches), all `sequana_cpu_dev`, COMPLETED 0:0, 29 runs, 0 failed. NOMINAL: tip flap 11.8742 m (+0.97 %), tip edge -1.0123 m (+0.76 %), tip torsion -2.8316 deg (-0.06 %), rigid CT / CP 0.8055 / 0.4874 (+0.18 % / -0.13 %), flexible CT / CP 0.7311 / 0.4779 (-0.12 % / -0.23 %), OpenFAST channels; delta CT -8.31 pp and delta CP -0.95 pp (dimensional thrust / power ratio) against the paper's -8.96 / -1.84 pp. PRE-SET VERDICT (5 %, delta rows 0.2 pp): tip flap, tip edge, tip torsion, rigid CT, rigid CP REPRODUCED; delta CT (+0.64 pp) and delta CP (+0.89 pp) NOT REPRODUCED. GATES: G1 complete, G2 settled (last four against previous four rotations, drifts <= 1e-3 of the tolerance on every quantity), G3 rigid residual 0.015 m, G4 frame proven (four parked gravity checks against a closed-form beam, flap and thrust of one sign, BeamDyn tip rotation against AeroDyn elastic twist within 0.086 deg): OpenFAST's B1TipTDxr is the downwind flap in a root frame with tilt and cone, B1TipTDyr positive towards the trailing edge, nose-down twist negative. BRACKET (effect on flap m / edge m / torsion deg / delta CT pp / delta CP pp): pitch -1 +0.90 / -0.16 / +0.01 / +0.88 / +2.78, pitch +1 -0.97 / +0.15 / -0.03 / -1.02 / -2.41 (the largest moves: pitch on flap, edge, rigid CT, delta CT, delta CP), blade table style 0R -0.75 / -0.10 / -0.36 / -0.39 / -0.16 (the largest on torsion), hub radius 3 m -0.09 / +0.00 / +0.05 / +0.25 / +0.06, density 1.2 -0.17 / +0.02 / +0.05 / +0.23 / +0.14; UA off, skew off, flexible tower, tower aerodynamics, DT 0.02, torsional damping x10, all damping x10, BeamDyn order 12, refinement 4 all <= 0.013 m, <= 0.078 deg, <= 0.073 pp. The floor (draft formula) exceeds the band on every row but rigid CP (flap 1.88 m, edge 0.31 m, torsion 0.41 deg, rigid CT 0.097, delta CT 1.90 pp, delta CP 5.19 pp): the reproduction of the absolute rows holds at pitch 0 and is not insensitive to pitch +-1 deg or to the blade table; no single switch brings both deltas within 0.2 pp. NORMALISATION not pinned: all six candidates (OpenFAST channels, pi 120^2 and pi 120.97^2 with U, coned rigid area with U and U cos 6 deg, density 1.225 fixed) reproduce all four absolute values within 5 %. POST-FREEZE DIAGNOSTIC (not a rule, no verdict uses it): the delta of the ratio of OpenFAST's own CT / CP channels is -9.23 / -1.95 pp (gaps -0.28 / -0.10 pp) because RtArea follows the deflected blade (+1.0 %): consistent with, not showing, that the paper's deltas are channel ratios; the pre-set sentence that area drops out of the deltas was wrong for the channels. NOT SHOWN: the paper's numbers (unverified), its frame, tip node, torsion definition and normalisation; v3.5.0 against v5.0.0; tight coupling and dt 0.0005 s; the paper's pitch, density, tower, blade file; anything of Step B. STATUS: no class, band, table, default, registry or store row changed; L5 two-way remains open and not accepted (L224); rows TG1-TG7 undecided (user, L246: 'Decidir despues del paso A'); the Step A numbers are the input of that decision.
```

**Task line (T114) update draft, same format as the document's:**

```
- T114 | S5 S14 S17 | parent + worker | STEP A MEASURED (L247), Step B and the status of rows TG1-TG7 and of gravity with tilt NOT decided (user L246: decide after Step A) | comparison of our shell + CCBlade against Trigaux, Chatelain, Winckelmans (2024) at 9 m/s / 6.45 rpm / tilt -6 / cone 4 / prebend 4 m / gravity on: Step A (done, L247) reproduces the paper's BEM + BeamDyn column with our OpenFAST v5.0.0: five absolute rows reproduced at pitch 0, both delta rows not (+0.64 / +0.89 pp), pitch the dominant open input; Step B our N20 + N30 coupled runs and rigid twins, rows TG1-TG7 | `logs/l5_twoway/trigaux/STEP_A_PRESET.md`, `logs/l5_twoway/trigaux/STEP_A_RESULT.md`, `logs/l5_twoway/trigaux/step_a/`
```
