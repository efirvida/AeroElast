# L5 T90b RESULT (2026-12-22): SONATA's own outline and the resampled-master counterpart

Appended AFTER the pre-set. `README_b.md` is untouched: sha256 `165153e11bf9a79de7112c811fb6cdd1eb9643c2e67aec119f02e1c4604adcb8` (= `preset_b_sha256.txt`; re-checked at the end, identical). The T90 pre-set `README.md` (`41755e70...ccc5b`) and `RESULT.md` are untouched. HEAD `d0ea6200`, branch `feat/windio2-support`.
Nothing committed or pushed; no table, default, anchor, band, tolerance, registry, store row, the feature document or the official yaml changed (its sha256 `af51499e...0978` is the same before and after the job, job log). Specs S5 S6.
Tags: **[M]** measured by the job of this task (SONATA c067e7a + ANBA4 9204862, `cutoff_style` 0 unless stated, mesh 400, **ONE build per station, no replicate, no mesh-convergence statement**, stations 0.25 / 0.40 / 0.50 / 0.60); **[S]** stored measurement of an earlier unit; **[D]** derived by arithmetic (the T79 / T90 functions on yaml, [M] and [S] inputs); **[G]** guessed (none is used as a result). The shell and the T79 integral are as in T90 (the shell is not touched by this task).

## 0. What ran

| item | observed |
|---|---|
| step 2: is the outline stored? | NO (README_b section 0): no coordinate of any station build under `logs/sonata_style0`, `logs/l5_twoway/t84`, `$SCRATCH/tmp/sonata_style0*` -> (A) is a run |
| RED, `TMPDIR=$SCRATCH/tmp/t90 scripts/aeroenv.sh python -m pytest -q -p no:cacheprovider tools/tests/test_l5tw_t90_blend.py` before `tools/l5tw_t90_blend.py` existed | exit 2, collection error `ModuleNotFoundError: No module named 'l5tw_t90_blend'` (`tests_red_blend.out`); second RED (`-k "mesh_tc or frame_params"`): 2 failed, `AttributeError: ... no attribute 'frame_params'` (`tests_red_blend2.out`); third RED (`-k driver`): 1 failed, `ModuleNotFoundError: No module named 'l5tw_t90_sonata'` (`tests_red_driver.out`) |
| GREEN, first implementation | 10 passed, 3 failed (`tests_green_blend.out` holds the later 13-pass run): ONE real defect (the TE midpoint taken from the perpendicular extremes of the last 1 % of the chord, not from the TE corners, so the chord of a cosine-spaced thick airfoil read 0.991 and the t/c 0.3028 for an exact 0.3001), fixed in `tools/l5tw_t90_blend.py`; TWO test expectations of mine were wrong (the nominal NACA thickness instead of the exact 2 max y_t of the polynomial; a chord tolerance) and were corrected in the test, not in the code. Then 13 passed, with the later additions 15 passed (`tests_green_blend2.out`) and 16 (driver test); `tests_green_driver.out`: `test_l5tw_t90_blend.py` + `test_l5tw_t84_sonata.py` + `test_l7n_sonata.py` 46 passed; final `tests_green_final.out`: those + `test_l5tw_t79_{section,yaml}.py` **68 passed, 4 xfailed** (the 4 strict xfails are T79's, pre-existing); `ruff check tools/l5tw_t90_blend.py tools/l5tw_t90_sonata.py tools/tests/test_l5tw_t90_blend.py`: All checks passed |
| tests assert (README_b / task item 4) | resampling: same count, the same LE index (100), common chordwise distribution (exact for equal end points, < 2e-3 for the NACA test shapes), shape preservation (new -> old and old -> new deviation <= the point spacing, and <= 3e-4 chord against the exact surface); the index blend thins unequal lists (< 0.99 of the mean thickness) and resampled masters blend to the mean (< 0.2 %); outline t/c invariant to rotation, scale, orientation, start point; the derived yaml equals the source except `airfoils[*].coordinates`, 201 points with the LE at index 100, deviation <= 2 x point spacing, the source untouched, refuses to overwrite its source |
| derived yaml (`logs/l5_twoway/t90/arith_b/derive.py`) [D] | `$SCRATCH/l5_twoway/t90/IEA-15-240-RWT_resampled.yaml`, sha256 `5f92514a...9324d`; maximum deviation of a resampled master from its original: new -> old 3.9e-5, old -> new 1.4e-4 chord, against point spacings 8.6e-3 .. 3.1e-2 (`derive.out`) |
| `sbatch --partition=sequana_cpu_dev --job-name=t90_blend scripts/slurm/l5_t90_blend.sbatch` (sha256 `c22cfbad...64ab`, never edited) | job **11795945**, `sequana_cpu_dev`, `--ntasks=1`, `sacct`: COMPLETED 0:0, 00:04:23 (08:23:27-08:27:50); the SONATA / ANBA4 commits echoed `c067e7a` / `9204862`; every sub-run exit 0; `logs/l5_twoway/t90/job-t90_blend-11795945.out`, `sonata/*.json|log` |
| post-processing (arithmetic only): `arith_b/post_b1.py`, `post_b2.py`, `post_b3_haus.py`, `post_b4_gates.py` | exit 0 each (post_b2 first run hit the 170 s limit because of a repeated integral inside a print loop: fixed, 1 m 01 s) |

## 1. Controls (README_b section 3: all must pass)

| control | observed [M] | status |
|---|---|---|
| C1 (A) per-material cell areas equal the stored T84 areas | max \|area_new / area_T84 - 1\| = **0.0** at all four stations | **met** |
| C2 (A) K and M of the station files equal the stored `S0` | max \|K - K_S0\| / max\|K_S0\| = **0.0**, M **0.0** at all four stations (bitwise: the build is the T1 / T2 build) | **met** |
| C3 (A) outline t/c at 0.25 within 1 % of rthick | 0.35642 / 0.3577 = **0.9966** | **met** |
| C4 outline and mesh t/c agree to 0.004 | \|difference\| 0.00004 / 0.00001 / 0.00002 / 0.00003 (A), 0.00006 / 0.00002 / 0.00001 / 0.00002 (B) | **met** |
| C5 official yaml unchanged, derived yaml as recorded | job log, before and after: `af51499e...` and `5f92514a...` | **met** |
| style 2 outline = style 0 outline at 0.50 | t/c 0.266841 vs 0.266841 (|diff| < 1e-6); CarbonUD area 0.14643 (style 2) vs 0.16060 (style 0) | **met** (prediction: <= 1e-4) |

## 2. (A) SONATA's own outline: predicted against measured

| eta | rthick | predicted t/c | measured t/c [M] outline / mesh | measured / rthick | measured - predicted | the contradicting line (0.975 rthick) |
|---|---|---|---|---|---|---|
| 0.25 | 0.3577 | 0.3564 | 0.35642 / 0.35638 | 0.9966 | +0.00002 | 0.3487 (control) |
| 0.40 | 0.3113 | 0.2980 | 0.29796 / 0.29795 | **0.9572** | +0.00000 | 0.3035 (not reached) |
| 0.50 | 0.2819 | 0.2669 | 0.26684 / 0.26686 | **0.9465** | -0.00008 | 0.2749 (not reached) |
| 0.60 | 0.2514 | 0.2384 | 0.23815 / 0.23817 | **0.9472** | -0.00026 | 0.2451 (not reached) |

All four are inside the +-0.0015 acceptance (largest 0.00026). **The blend mechanism is confirmed by SONATA's own boundary: its section is 4.3 / 5.4 / 5.3 % thinner than the yaml's `rthick` at 0.40 / 0.50 / 0.60 and 0.3 % at the control station.**
Replica outline against the real one, as pre-set (G-2' part, section 5): the symmetric Hausdorff distance in the unit-chord frame is 0.0072 / 0.0100 / 0.0073 / 0.0047 chord (limit 0.003: **NOT met**); where: at x = 1.000, y = 0.000, i.e. the real outline is a CLOSED curve with the flat trailing edge as one of its four pieces, the replica list is open, so the distance is half the TE thickness; excluding the last 2 % of the chord the maximum is 0.0042 / 0.0043 / 0.0030 / 0.0016 (at 0.50, side by side at x = 0.7-0.97 the two outlines differ by 0.002-0.003 chord; the cause, a chord-frame definition or SONATA's B-spline fit of the list, is NOT separated). I report the check as failed and do not redefine it.

## 3. (B) the resampled-master build: predicted against measured

Outline: measured t/c **0.35890 / 0.31154 / 0.28171 / 0.25173** against predicted 0.3589 / 0.3115 / 0.2818 / 0.2520; measured / rthick **1.0035 / 1.0008 / 0.9993 / 1.0012** (pre-set: within +-1 %; at the 0.25 control the A value was 0.9966). The thinning is gone.

Quantities (diagonal entries about the reference axis; GJ = the shear-centre value `decompose`; the integral is the T79 variant a):

| eta | quantity | S0 stored / a [S] | A / a [M] (= S0 / a) | **B / a [M]** | predicted B / a | B / A [M] | predicted B / A | B / A minus prediction (pp) |
|---|---|---|---|---|---|---|---|---|
| 0.25 | EI_flap | 0.9923 | 0.9923 | **1.0082** | 1.0084 | 1.0160 | 1.0162 | -0.02 |
| 0.25 | EI_edge | 0.9164 | 0.9164 | **0.9191** | 0.9171 | 1.0030 | 1.0008 | +0.22 |
| 0.25 | EA | 0.9915 | 0.9915 | 0.9945 | 0.9943 | 1.0030 | 1.0028 | +0.02 |
| 0.25 | mass | 0.9970 | 0.9970 | 1.0004 | 0.9998 | 1.0034 | 1.0028 | +0.06 |
| 0.25 | GJ_sc | 0.9853 | 0.9853 | 0.9987 | 0.9989 | 1.0136 | 1.0138 | -0.02 |
| 0.40 | EI_flap | 0.9131 | 0.9131 | **1.0101** | 1.0116 | 1.1062 | 1.1078 | -0.16 |
| 0.40 | EI_edge | 0.9176 | 0.9176 | **0.9237** | 0.9245 | 1.0066 | 1.0076 | -0.10 |
| 0.40 | EA | 0.9933 | 0.9933 | 1.0013 | 1.0013 | 1.0080 | 1.0081 | -0.01 |
| 0.40 | mass | 0.9917 | 0.9917 | 1.0019 | 1.0019 | 1.0103 | 1.0102 | +0.01 |
| 0.40 | GJ_sc | 0.9417 | 0.9417 | 1.0067 | 1.0082 | 1.0690 | 1.0707 | -0.17 |
| 0.50 | EI_flap | 0.8841 | 0.8841 | **1.0059** | 1.0071 | 1.1378 | 1.1390 | -0.12 |
| 0.50 | EI_edge | 0.9450 | 0.9450 | **0.9505** | 0.9520 | 1.0058 | 1.0074 | -0.16 |
| 0.50 | EA | 0.9921 | 0.9921 | 0.9998 | 0.9998 | 1.0077 | 1.0078 | -0.01 |
| 0.50 | mass | 0.9924 | 0.9924 | 1.0025 | 1.0027 | 1.0101 | 1.0103 | -0.02 |
| 0.50 | GJ_sc | 0.9315 | 0.9315 | 1.0157 | 1.0168 | 1.0903 | 1.0916 | -0.13 |
| 0.60 | EI_flap | 0.8844 | 0.8844 | **1.0073** | 1.0078 | 1.1389 | 1.1395 | -0.06 |
| 0.60 | EI_edge | 0.9220 | 0.9220 | **0.9267** | 0.9245 | 1.0050 | 1.0027 | +0.23 |
| 0.60 | EA | 0.9931 | 0.9931 | 0.9984 | 0.9984 | 1.0054 | 1.0053 | +0.01 |
| 0.60 | mass | 0.9931 | 0.9931 | 1.0000 | 1.0003 | 1.0069 | 1.0072 | -0.03 |
| 0.60 | GJ_sc | 0.9391 | 0.9391 | 1.0226 | 1.0266 | 1.0889 | 1.0932 | -0.43 |

The ratios B / A are the cleanest read (everything but the masters is shared). Every one lies within 0.43 pp of the prediction (tolerances 3 pp flap, 1 pp edge, 0.5 pp EA, 0.7 pp mass, 3 pp GJ). **EI_flap of the resampled-master build is 1.0082 / 1.0101 / 1.0059 / 1.0073 of the integral [M]** (the stored style 0: 0.992 / 0.913 / 0.884 / 0.884); the pre-set said "closes to about 1 %": it does, to 0.6-1.0 %.
EI_edge (B) / a = 0.919 / 0.924 / 0.951 / 0.927: unchanged within 0.3-0.7 % by the resampling, as predicted from the share of the blend in the edge deficit; the 5-8 % that remains is not the blend (section 6). EA and mass of the B build equal the integral's to 0.5 % and 0.3 %; GJ_sc level against the integral is reported (0.999 / 1.007 / 1.016 / 1.023), not judged.

## 4. Reading rule (C), applied as written

| quantity | verdict | evidence |
|---|---|---|
| outline t/c (geometry) | **SUPPORTED** | (A) within 0.0015 of the prediction at all four stations, each of 0.40 / 0.50 / 0.60 below 0.975 rthick (0.957 / 0.946 / 0.947); (B) within +-1 % of rthick (1.0035 / 1.0008 / 0.9993 / 1.0012); style 2 = style 0 at 0.50 to 1e-6 |
| EI_flap | **SUPPORTED** | controls met; (B) / a in [0.98, 1.02] at all four (1.006-1.010); (B) / A within 0.16 pp of the prediction; none of the lines of 2.3 reached; the outline closed to rthick AND the flap closed together (2.3 (4) not triggered) |
| EA | **SUPPORTED** | (B) / A 1.0080 / 1.0077 / 1.0054 against 1.0081 / 1.0078 / 1.0053 at 0.40-0.60 (within 0.01 pp); never below 1.000 |
| mass | **SUPPORTED** | (B) / A 1.0103 / 1.0101 / 1.0069 against 1.0102 / 1.0103 / 1.0072 |
| GJ | **SUPPORTED as a ratio only** (B / A within 0.43 pp of the prediction); "represents the yaml": NOT DECIDABLE (no TE closure in the yaml, T79) | |
| EI_edge | "the blend share of the deficit": **SUPPORTED** (B / A - 1 = +0.30 / +0.66 / +0.58 / +0.50 % against +0.08 / +0.76 / +0.74 / +0.27 %, within 1 pp); "the resampled table represents the yaml in EI_edge": **CONTRADICTED**, as predicted (B / a = 0.919-0.951, below 0.959, at all four stations) | the remaining 5-8 % is the adhesive trim of SONATA, section 6 |

**S as a whole: SUPPORTED** for the outline, EI_flap, EA and mass of the stored style-0 table against the resampled-master style-0 table at eta 0.40-0.60 (and the 0.25 control), with the stated limits: one build per station, mesh 400, a single mesh, no convergence statement; **not extended to EI_edge or GJ.** The style-2 half: the OUTLINE is measured identical at 0.50 (the blend precedes the layer construction); style 2's EI_flap is DERIVED (T90: integral x blend x cap loss, to 1.65 %), not measured here.

## 5. The gates of T90 re-evaluated against the real outline (README_b section 3, last block)

The T79 functions fed SONATA's real outline (unit-chord frame, orientation fixed by the best Hausdorff match, not by stiffness) at the four stations, for both builds (`post_b2.md`):

| check | observed [D from M] | status |
|---|---|---|
| EI_flap, T79 integral on the real outline / SONATA (A) | **1.0009 / 0.9996 / 1.0010 / 1.0017** (B build: 1.0009 / 0.9995 / 0.9991 / 1.0007) | within the pre-set 2 %, within 0.2 %: **met** |
| G-2' offsets (mass_c, mass_h, offset_c, offset_h within 0.02 m), the plain integral (variant a) | 4 of 16 beyond: offset_c 0.0207 (0.25), offset_h 0.0218 (0.25), mass_c 0.0206 (0.25) and 0.0212 (0.40) | NOT met |
| same, with SONATA's trailing-edge trim and its adhesive wedge (the construction of `converter_WT`, stored adhesive area) | **1 of 16 beyond**: offset_h at 0.25, 0.0219 m (by 1.9 mm; the stored S0 offset_h is +0.0153 there, the integral's -0.0065, the deck's -0.0181, T79's a -0.0282: the quantity changes sign between models at the control station); every other offset within 0.012 m | NOT met as written (one pair) |
| G-2' Hausdorff replica / real <= 0.003 | 0.0047-0.0100 (section 2) | NOT met |
| G-1' areas per material within 1.5 % (T79 stack on the real outline with the trim) against SONATA's cell areas | Gelcoat, CarbonUD, foam within 0.5 % at all four; glass_uni -0.45 / +1.02 / **+3.05** / -0.76 % (met except 0.50, as predicted); glass_triax +0.98 / +1.96 / +1.86 / +2.86 % (0.25 within, contrary to the prediction); glass_biax +11.1 / +14.9 / +17.0 / +19.9 % | NOT met for triax (3 of 4) and biax (4 of 4), as predicted |

**Consequence as written in the pre-set:** G-2' is not met, so "the T90 verdict stays NOT DECIDED" (EI_flap and EI_edge). G-1 stays "not met" for triax / biax whatever the outline (stated beforehand).
What changed regardless, stated plainly because the clause above is mechanical: the T90 verdict was NOT DECIDED because the evidence rested on a replica of SONATA's blend whose fidelity the gate could not certify; the evidence of this task is a measurement of SONATA's own boundary and of a builds-pair that differ only in the masters, and the T79 integral fed SONATA's real outline gives SONATA's EI_flap to 0.2 % at every station of both builds. Under that evidence the statement of T90 section 9 "the integral and the shell represent the yaml's EI_flap, style 0 / style 2 / the deck do not" is the reading I would sign; whether the T90 table verdict is changed from NOT DECIDED is the parent's / the user's call, not mine, because the clause of my own pre-set says otherwise.

## 6. A finding the pre-set did not predict (post hoc, labelled as such): EI_edge on the real outline

With SONATA's real outline, the T79 integral plus the `converter_WT` trailing-edge trim plus the adhesive wedge reproduces SONATA's EI_edge to **+1.41 / -1.11 / -3.84 / +0.03 %** at 0.25 / 0.40 / 0.50 / 0.60 (A; B: +1.33 / -0.82 / -3.63 / -0.28 %) [D]; without the trim (variant a) it is +7.6 / +7.1 / +3.2 / +7.4 % above. T90 had reported the full replica (blend + trim + wedge on the replica outline) overshooting by +1.5 / +3.3 / +6.8 / +1.5 %; the real outline moves that result by about +3 pp at every station (the cause of that difference between the replica outline and the real one is NOT attributed here); on the real outline the trim is what carries the edge deficit, and only at 0.50, the station where the style-0 mesh is not converged (EI_edge +1.95 % from 400 to 500, [S]) and SONATA has 3.05 % more glass_uni area than the trimmed integral, is the residual outside 2 %. So the EI_edge picture is: blend ~0.4-0.8 % + adhesive trim (a SONATA construction the yaml does not contain) ~ the rest, to within the unconverged mesh. This was not tested against a pre-set line and changes no verdict above (EI_edge stays NOT DECIDED for "represents the yaml": it is below the 4.1 % envelope because of the trim, which is not in the yaml).

## 7. Misses against the pre-set (all of them)

1. Hausdorff replica / real <= 0.003: failed at all four (0.0047-0.0100); the maximum is the TE closing segment (a closed real outline against an open list) and a 0.002-0.003 chord frame difference aft of x = 0.7.
2. G-2' offsets as written: 4 of 16 (variant a) / 1 of 16 (trim + wedge) beyond 0.02 m; the failing pairs are at the 0.25 control station except one (mass_c at 0.40).
3. G-1' glass_triax at 0.25: +0.98 % (predicted "not within 1.5 %").
4. The prediction of the replica's EI_edge residual in T90 (an overshoot) is superseded by section 6.
5. Not a miss but a gap: GJ B / A at 0.60 is 0.43 pp below the prediction (the largest of all B / A deviations).
6. What was right: the four outline values to 3e-4 chord, the style-2 identity, C1 / C2 bitwise, every B / A ratio within 0.43 pp, B / a for EI_flap, EA, mass, EI_edge staying at 0.92-0.95, the glass_uni pattern of G-1' including the miss at 0.50, glass_biax outside.

## 8. NOT SHOWN, limits

One SONATA build per station and mesh 400 only: no replicate, no convergence study for either build (style-0 EI_edge and mass are not converged at 0.45-0.50, [S]); stations 0.30 / 0.35 / 0.45 / 0.55 / 0.65-0.75 were not built (their T90 pattern is arithmetic, [D]). The outline is read from the section boundary SONATA was given (`CBM.BoundaryBSplineLst`, 800 samples per B-spline piece; `SegmentLst[0].BSplineLst` was read as well, the summary keys `summary_seg0`), t/c from the unit-chord frame defined by the nose and the TE corners; the mesh nodes agree to 0.00006. The resampling is a control experiment: no table, `tools/l7n_sonata.py`, the yaml or the stored `S0` was changed or replaced, and whether any table is regenerated from resampled masters is the user's decision. The 2021 pipeline's blend and the deck's `cutoff_style` stay NOT OBTAINABLE (T91). The thin-wall integral stays a thin-wall Euler-Bernoulli arbiter; that it reproduces SONATA's EI_flap to 0.2 % on the same outline is a statement about EI_flap at these four stations, not about GJ or the edge.

Files: `README_b.md`, `preset_b_sha256.txt`, `RESULT_b.md`, `log_entry_proposed.md` (replaced: T90 + T90b), `sonata/{outline_A,outline_A2_style2,outline_B}.json` + logs, `job-t90_blend-11795945.out`, `job_inputs_sha256.txt`, `jobid_blend.txt`, `arith_b/{pre_b,derive,post_b1,post_b2,post_b3_haus,post_b4_gates}.{py,out,json,md}`, `tests_{red,green}_*.out`; repository: `tools/l5tw_t90_blend.py`, `tools/l5tw_t90_sonata.py`, `tools/tests/test_l5tw_t90_blend.py`, `scripts/slurm/l5_t90_blend.sbatch` (all untracked, not committed); SONATA station files (K, M) of both builds under `$SCRATCH/l5_twoway/t90/tables_{A,B}`.
