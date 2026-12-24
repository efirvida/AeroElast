# L5 T119 PRE-SET (odd/tasks/l5-two-way.md T119, opened L253; S5 S6): static mesh convergence study of the blade's twist PROFILE under one common load field

Written 2026-12-24 AFTER (i) the mesh-only scans J1 / J1b of this unit (jobs 11797828, 11797858: which meshes the code builds and the quality gate accepts; no load, no solve, no twist) and (ii) the tool and its tests (`tools/l5tw_t119.py`, `tools/l5tw_t119_read.py`, `tools/tests/test_l5tw_t119*.py`), and BEFORE any load-mapping number, displacement field, backward error or twist read of this unit. Its sha256 is in `preset_sha256.txt` (time in `preset_time.txt`); the sbatch script of the solves checks it (exit 3 on a mismatch) and so does the driver (`check_preset`). Never edited afterwards: a later change is `README_addendumN.md` with its own hash. **NOT BLIND: section 2 says what has been seen.**

**Question (user statement L253):** whether the lack of a demonstrated mesh convergence of the twist can explain the tenths of a degree that separate the coupled twist rows from OpenFAST. **What this unit can answer:** how much the shell's twist profile moves with the structural discretisation at FIXED aerodynamic strip loads, chordwise and spanwise separately, and whether a refinement trend exists per radius. **What it cannot answer:** coupled-run mesh convergence (the loads would change with the twist; no coupled run here), anything beyond the finest mesh the quality gate accepts, the element's own torsion discretisation error against an independent reference.

**Specs covered:** S6 (mesh: every number names its mesh and its convergence evidence; band 1 %), S5 (twist rows W1 - W3: sizing only, no verdict, no class). **Boundary kept:** no change to `src/`, `crates/`, any default, anchor, registry, store row, band or tolerance of an existing pre-set, AGENTS.md, skill; no coupled run; no W / D row class, band or table changes. Written files only under `logs/l5_twoway/t119/`, `tools/l5tw_t119*.py`, `tools/tests/test_l5tw_t119*.py`, `scripts/slurm/l5_t119*.sbatch`, and the log entry of `odd/tasks/l5-two-way.md`.

## 1. Meshes: what the code builds (scans J1 11797828 and J1b 11797858, done)

Builder: `tests.support.v2_blade.load_raw(0.25, None, (0, 1), mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=N, span_aspect=N / S)` and `mesh_from_raw(raw, "mid")`; `min_band_elements` 2, `min_band_fraction` 1.0; `V2_BLADE_MESHER=gmsh`, `V2_BLADE_ELEMENT_SIZE` / `COLLAPSE_RATIO` / `CHORD_DIVISIONS` unset in the environment (the driver passes N explicitly). A mesh is named `N<N>_S<S>`: chordwise size c / N, spanwise size c / S. The quality gate (AR <= 10, quad angle <= 165 deg, min angle >= 5 deg, positive Jacobian) REJECTS and is never bypassed or repaired here. Per-mesh facts in `mesh/<name>.json`.

| mesh | nodes | elements | rings | chord / ring spacing at z 20 / 40 / 60 / 80 / 100 / 110 m | ring nodes at the same z | AR max / p95 | gate | participant mesh a subset of the shell mesh |
|---|---|---|---|---|---|---|---|---|
| N15_S30 | 44 112 | 45 897 | 965 | 32 29 33 33 30 31 | 55 49 46 42 41 41 | 6.0 / 2.43 | pass | yes |
| N20_S15 | 28 497 | 29 397 | 494 | 12 13 17 13 13 14 | 78 67 58 53 52 52 | 9.1 / 2.90 | pass | yes |
| N20_S20 (the N20 coupled-run mesh sizing) | 38 485 | 39 648 | 662 | 22 21 18 20 19 21 | 74 67 58 53 52 52 | 5.9 / 2.33 | pass | yes |
| N20_S25 | 46 413 | 47 826 | 804 | 24 21 24 26 24 24 | 79 69 58 53 52 52 | 5.0 / 1.90 | pass | yes |
| N20_S30 | 56 916 | 58 667 | 968 | 32 28 33 33 30 31 | 77 70 58 53 52 52 | 5.0 / 1.83 | pass | yes |
| N30_S30 (the N30 coupled-run mesh sizing; T115's N30s) | 83 953 | 85 687 | 986 | 34 31 33 33 30 31 | 109 90 88 80 78 76 | 6.5 / 1.74 | pass | yes |
| N40_S30 | 111 905 | 113 708 | 992 | 33 31 33 33 30 31 | 148 122 109 105 100 100 | 8.1 / 2.04 | pass | yes |
| N20_S35 | 69 686 | 71 719 | 1 176 | 32 30 33 33 36 36 | | 16.0 / 3.51 | **REJECTED** (41 skin elements above AR 10) | not built |
| N20_S40 | 94 463 | 97 300 | 1 610 | 36 39 40 40 79 68 | | 15.8 / 3.93 | **REJECTED** (41) | not built |
| N30_S35 | 103 085 | 105 067 | 1 202 | 33 31 33 33 36 36 | | 12.1 / 2.36 | **REJECTED** (5) | not built |
| N30_S40 | 138 426 | 141 198 | 1 620 | 36 40 40 40 79 67 | | 11.6 / 2.80 | **REJECTED** (5) | not built |
| N30_S20 | | | | | | | **REJECTED** by the mesher itself (15 elements above AR 10) | |
| N30_S25 | | | | | | | **REJECTED** by the mesher itself (2) | |

Findings of the scan, stated before any solve:

* **The spanwise refinement cannot be taken beyond c / 30 on this mesher within the quality gate**, at either chordwise size, and at N30 it cannot be coarsened either. So the spanwise family exists at N20 only (S15, S20, S25, S30: a total ratio of 2) and its finest level is the chordwise family's spanwise size. Nothing in this unit can show spanwise convergence beyond c / 30; a Richardson estimate from S20 / S25 / S30 is the only statement about what remains.
* S35 / S40 are not uniform refinements anyway: outboard of z = 100 m the S40 meshes have chord / spacing 67 - 79 instead of 40, and S35 does not refine the inboard half (32 - 33, as S30).
* The chordwise refinement is not exactly 1 / N outboard: ring node counts at z 100 - 110 m are 41 / 52 / 76 - 78 / 100 for N15 / N20 / N30 / N40 (ratios 1.27, 1.48, 1.30 against the nominal 1.33, 1.5, 1.33): the two-element minimum per band weighs more on the coarse meshes. The observed order uses the nominal h = 1 / N and is an indication, not a measurement of the element's order.
* The web floor changes 8 web elements (F1, 1 mm) or 48 (F5, 5 mm) on N20_S20, all at eta 0.954 - 0.959 (thinnest web element before: 0.48 mm), adding 0.005 / 0.121 kg.

## 2. What has been seen before this pre-set (NOT BLIND)

* All of T115 and its rev 1 (L251): the static ring read at 0.95 R -3.971 / -3.920 / -3.940 deg for the N20 run mesh / N30s / N40s (non-monotone), the box read's +0.1845 deg change between N30s and N40s at the web end (strip 47, z 112.2 m), the rotations up to 40 rad on web interior nodes at the web end, T115's stored N30s strip reads (they are this unit's control). T35's load-mapping numbers. The coupled N20 -> N30 changes quoted in L253 (0.0015 / 0.117 / 0.013 deg at 0.6 / 0.8 / 0.95 R) and the gaps to OpenFAST (+0.576 / +0.366 / -0.473 deg).
* Of this unit: section 1 only. No load mapped on a T119 mesh, no solve, no twist.
* **Expectations stated before the data, so that a surprise is visible:** N30_S30 reproduces T115's N30s to round-off (same mesh, load and operator); 0.6 R is within the band in both families; 0.8 R and 0.95 R may fail the band or be non-monotone in the chordwise family; the box read near the web end does not converge; the floors remove the web-end rotation group and leave the twist inboard of z = 105 m alone. None of these is a reason to change a criterion.

## 3. The runs (J2)

* **Matrix:** the seven gate-passing meshes. Chordwise family (S30): N15_S30, N20_S30, N30_S30, N40_S30. Spanwise family (N20): N20_S15, N20_S20, N20_S25, N20_S30. N20_S30 belongs to both. The six rejected meshes are not solved.
* **Load, the same on every mesh:** T35's: the mean strip loads Np / Tp / Mp of the N30 coupled run (`logs/l5_twoway/t28/means.npz`) through each mesh's OWN production projector (`ForceProjector.project`), rotor frame. The strips must be the participant's BEM strips (driver raises otherwise).
* **Operators:** K (the aero load alone, clamped root): the headline. K_eff (K + K_G + K_SP of `rotating_system`, aero + centrifugal load): reported separately with its own verdicts. MUMPS LU through T98's `FactoredSolver`.
* **Reads:** the production participant's ring estimator (skin wall-length weights) and the `box_skin` estimator, at all 53 strips; the quantity judged is the twist increment from eta 0.25 (`twist_summary`), per strip and at 0.6 / 0.8 / 0.95 R (linear between the two bracketing strips). Tip flap and tip edge are controls. The fallback strips of the box read are recorded per mesh; a strip without a read on any level is NOT EVALUABLE.
* **Web-floor variant:** on N20_S20 and N30_S30, the mesher's own `floor_web_thickness` at F1 = 1 mm (the value the production run meshes carry) and F5 = 5 mm, applied to the raw arrays; same nodes (checked), same load.
* **Stored per run:** `shell_<mesh>_<variant>_<op>.json` (reads, backward error, rotation statistics, load report, provenance), the displacement of the coupling nodes (`fields/`), `load_<mesh>.json` / `.npz`.
* **Job:** `scripts/slurm/l5_t119_shell.sbatch`, one process per mesh, `--ntasks=32`, tool bytes frozen in `snapshot_J2/` and checked by the job. A smoke job (`SMOKE=1`: no factorisation, the chain only, into `smoke/`) runs first; its products are not read. Cost expected from T115 (N30 about 12 min per process, N40s 36 min with 1.09 M dofs; N40_S30 has 0.67 M): under 1 h of wall; limit 3 h.

## 4. Gates (they can only withhold) and the convergence criterion

Gates on the path of a family's verdicts, per operator (`family_gate`); a family with a member that fails one has NO verdict of record (printed WITHHELD, and so is the combined verdict):

* **G-mesh-build:** the mesh passed the quality gate and the participant's coupling mesh is a vertex subset of the shell mesh (section 1: the seven pass).
* **G-conserve:** the mapped load of the mesh against T35's stored N30s field: force resultant relative difference <= 1e-9, moment resultant about the hub <= 1e-3 (3-vector norms). **G-load-ctl:** N30_S30's field equals the stored field node by node, relative L2 <= 1e-9.
* **G-store-BE:** normwise backward error of every solve (infinity norms, T115's definition) <= 1e-12.
* **G-strips:** the participant's strip radii equal T115's. **G-nodes:** a floored mesh has the unfloored mesh's nodes.
* **G-ctl-T115:** N30_S30 base, K and K_eff, reproduces T115's N30s ring and box strip reads to 1e-9 deg with the same NaN pattern. A failure means this unit's chain is not T115's and withholds everything.

**Criterion per quantity, radius (or strip), read, operator and family** (`verdict`; levels coarse to fine, h = 1 / N or 1 / S; from the LAST THREE levels, the first three of a four-level family reported beside):

* band = max(1 % of |finest value|, 0.01 deg) (S6's 1 %; the absolute floor is for strips where the increment is near zero; controls in % of the finest value, band 1 %);
* **CONVERGED** needs all of: the last difference within the band; the last two differences of one sign; the last not larger than the one before; an observed order that exists; the Richardson estimate of the finest level's remaining error within the band;
* otherwise, in this order: **NOT CONVERGED** (last difference outside the band, or remaining error outside it), **WITHIN BAND, NON-MONOTONE**, **WITHIN BAND, NOT CONTRACTING**, **NOT EVALUABLE** (a level without a read). "Within band" labels are never reported as converged.
* **Combined verdict** of a radius / strip = the worst of the chordwise and the spanwise family. A CONVERGED combined verdict says: at fixed strip loads, the twist increment there on N40_S30 / N20_S30 is within the band of its extrapolated value in each direction separately. It does not cover the cross term (no N40 mesh finer than S30 exists), nor spanwise sizes below c / 30.

**The meshes of the coupled runs** (`production_distance`, sizing, not a verdict): for N20_S20 and N30_S30, value minus the finest chordwise level N40_S30 at 0.6 / 0.8 / 0.95 R, and for N20_S20 its two steps (S20 -> S30 at N20; N20 -> N40 at S30). These are the numbers to set beside the gaps to OpenFAST.

**Web floor** (`floor_report`): neutral inboard iff the largest |floored - base| over the strips with z <= 105 m is <= 0.005 deg (ring and box separately); the web-end rotation group is "removed" iff no non-coupling node in z 112.0 - 112.35 m keeps a rotation dof above 0.5 rad; the change of the reads at 0.9 / 0.95 / 0.97 R is reported. No floor value is adopted here.

## 5. Outcome statements fixed now

* Whatever the labels, the result is the table of differences per radius and family with its label; a NOT CONVERGED or non-monotone row is a result, not a failure of the unit, and no band is widened and no level dropped after the data.
* If a radius is CONVERGED (combined) and the distance of the coupled-run meshes from the finest level is small against the gap to OpenFAST at that radius, then the structural discretisation at fixed loads does not explain that gap; it says nothing yet about the coupled amplification (a coupled N40 run would be a separate, user-decided step).
* If a radius is not CONVERGED, the twist row at that radius has no mesh-convergence evidence in the static problem either, the size of the last differences is the measured lower bound of its mesh uncertainty, and any attribution of a gap smaller than that at that radius is unsupported (AGENTS.md physics rule 9).
* The spanwise direction is limited to c / 15 - c / 30 at N20 by the quality gate: this limit is a finding of the unit and is reported with every spanwise verdict. Solving gate-rejected meshes as labelled out-of-gate points, or changing the mesher so that S > 30 passes, are not done here: either is the user's decision.
* No W / D row class, band, table, default or anchor changes by this unit.
