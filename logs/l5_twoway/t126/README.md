# L5 T126 (odd/tasks/l5-two-way.md L275): PRE-SET of the four coupled runs, ring against flat cut, N20 and N30

**Specs.** S5 (rows), S6 (mesh), S11 (estimator opt-in, default untouched). **Decision implemented.** User, 2026-12-25: "Corte plano opt-in + corridas (recomendado)" (L275): `bem.twist_estimator: flat_cut` as an opt-in read; then coupled runs N20 and N30 on the corrected mesher, production and flat cut, to measure W1 and W2 again against OpenFAST (step 2 of L264); W3 declared not reportable.
**Status.** Written before any coupled run of this task exists; never edited after its hash is taken (`preset_sha256.txt`, `preset_time.txt`). The rule is the parent's. Corrections go to a new hashed addendum, written before the number they concern is read.

## 1. What is measured

| row | quantity | OpenFAST 0R reference (deg) | role here |
|---|---|---|---|
| W1 | elastic section twist at 0.6 R, flexible | -0.9710152796550429 | judged by section 3 |
| W2 | the same at 0.8 R | -2.552549963324281 | judged by section 3 |
| W3 | the same at 0.95 R | -3.8499281473276903 | **NOT REPORTABLE** in this task (no converged section twist, L274): its numbers are listed with this label, never judged |

* **Definition (that of the closing table L216, T92 and T107, unchanged).** `tools/l5tw_t5_report.py` `run_means`, called by `tools/l5tw_t5f_report.py`: for every fourth window of the last whole revolution (60 / 7.56 s, ending at t = 60 s), `twist[deg]` of `bem_fsi_results/<t>/bem_sectional.csv` minus the rigid twin's reference twist, divided by the twin's `twist_mesh_to_bem` (mesh sense, nose-down negative); mean over the windows; linear interpolation over the strips' reference radii at r = x R (`l5tw_t5_core.at_rR`). `tools/l5tw_t47_rebase.py` writes it as `ours` of rows W1 - W3 in `rebase/table.json`.
* **Reference.** `logs/l5_twoway/t92/closing_table.json`, `q0.style0R` of each row (stored uncertainties 3.7e-05, 6.9e-05, 2.5e-04 deg). Gap = ours - q0, relative difference = 100 gap / q0. The older q0 (style 2) that `rebase/table.json` prints is not the reference of this task.
* **Bands.** S5: 5 % of the reference. In T92's classes (`tools/l5tw_t92_pred.py` `row_class`) only W3 is a 5 % band row; W1 and W2 carry the 5 % colour as a diagnostic (`diag PASS` / `diag RED+-`). That is kept: the colour of W1 / W2 is printed as `diag`.
* **For information only, not judged again here:** D1 - D3 (nodal), E1, F1, P1 - P3, R1 - R3, by the existing tools (`l5tw_t65_nodal.py`, `rebase/table.json`).
* **Values already known, so that no hit is read as a prediction** (closing table; pre-fix mesher, ring read): W1 -0.394635 (N20, run 11790528) / -0.396137 (N30, run 11791945), W2 -2.186256 / -2.069206, W3 -4.322485 / -4.309784. Their d_mesh by section 3 would be 0.0015 (W1) and 0.1171 deg (W2).

## 2. Four runs, two reads

| run | mesh | estimator that feeds the BEM | case |
|---|---|---|---|
| ring_n20 | N20 | ring (production) | `case/` of run 11790528, byte for byte |
| ring_n30 | N30 | ring | the same, `chord_divisions` 30 in both yamls |
| cut_n20 | N20 | flat_cut | ring_n20 + the line `twist_estimator: flat_cut` |
| cut_n30 | N30 | flat_cut | ring_n30 + the same line |

All on the corrected mesher (f7f18809, `gmsh_skin.py` 319844a8...). Mesher arguments the job prints: `GmshBladeMesh yaml=IEA-15-240-RWT.yaml sizing=chord-scaled chord_divisions=N span_aspect=1 min_band_elements=2 min_band_fraction=1 skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True web_min_thickness=0.001`, the same for fluid and solid; environment overrides that reach the mesher: none. Convergence evidence of the two meshes for the twist: T125, linear statics only.

1. **Fed read**: each run's own sectional csv, as in section 1. This is the row value.
2. **Post-process read**, on the two `ring` runs only: the flat-cut read (`section_contour.flat_cut_rotation_operator` at the strip centres, through a participant built from the `cut` case of the same mesh) of the mean nodal field of the solid snapshots at 54, 56, 58 and 60 s (`means.npz` of `tools/l5tw_t5f_core.py`; the cases write no BEM vtu), and the ring read of the same field beside it.

Separation, per mesh and row, with F the mean field of the ring run:
* change of the READ = flat cut(F) - ring(F), both on the same field;
* change of the LOAD through the feedback = fed value of the cut run - flat cut(F);
* sampling offset = fed value of the ring run - ring(F) (four snapshots against the revolution). Gate G-B0a as in T68 / T107: at most 0.005 deg at the stations and 0.02 deg over the strips from 0.5 R; if it fails the separation is not read (the fed rows are not affected).

**The cut height the runs use (Unit 1, measured before this file was hashed).** The participant cuts at the projector's strip centres, which lie 16.42 mm (N20) and 16.43 mm (N30) inboard of the heights T125 cut at, the same for every strip: the pre-set gate of 1e-6 m on that height FAILED. Origin: the projector places its first station at the lowest coupling node, and the root ring is not planar in the span coordinate (blade z from -16.4 to +16.4 mm). At the same height the participant's read is T125's to 6e-13 deg. On T125's stored fields (production load, K_eff) the shift moves the flat cut by +0.0003 (N20) and +0.0004 deg (N30) at 0.6 R and by +0.0046 and +0.0031 deg at 0.8 R; N30 - N20 at 0.8 R is +0.019 deg at the participant's height against +0.021 at T125's. It is not corrected in these runs, and the ranges of section 3 are not changed by it.

**The root strip on N20.** Strip 0 of N20 is cut by round-off only (3e-17 m above the lowest node: 2 elements, wall length zero to 1e-6 m, gains up to 573 1/m against 0.006 on strip 1); on N30 the same strip has no cut and reads the ring. Its read on T125's field is 1e-5 deg. It does not enter W1 or W2 directly; its fed twist is listed for every cut run.

## 3. Mesh rule

For each estimator (ring: the two ring runs; flat cut: the two cut runs; fed read) and each of W1, W2: **d_mesh = abs(value at N30 - value at N20)** in deg, unrounded.

* d_mesh <= 0.05 deg (the engineering band of T123 / T125, not a new one): the row is **"mesh-supported at two meshes"** and may be stated as nearer to or farther from OpenFAST.
* d_mesh > 0.05 deg: **"NOT mesh-supported, no statement"** (L264 (3)).

The post-process read of section 2 gets the same arithmetic as information and no label.

**Prediction, written before the runs, from T125's statics (N20 and N30 sizings, production load):**

| estimator | W1 (0.6 R) | W2 (0.8 R) | label predicted |
|---|---|---|---|
| flat cut | <= 0.02 deg | 0.02 - 0.04 deg | W1 and W2 mesh-supported |
| ring | <= 0.02 deg | 0.10 - 0.13 deg | W1 mesh-supported, W2 NOT |

**Finding clause.** A coupled d_mesh more than twice the static figure is reported as a finding (the feedback amplifies the read), not explained away. The figure doubled is the upper end of the range above: flat cut more than 0.04 (W1) or 0.08 deg (W2), ring more than 0.04 (W1) or 0.26 deg (W2). The clause is independent of the label: W1 can be mesh-supported and still be a finding.

## 4. Health gates, before any reading

A run that fails one is reported with its numbers and none of its rows is read.

1. SLURM state COMPLETED 0:0; the log prints `fluid exit 0, solid exit 0` and `T126 <case> COMPLETE`; `T126 PROOF OK`; the case diff line ends in `True`.
2. `tools/l5tw_t61_health.py --windows 6000` against run 11790528 (the tool of T69, T107 and T118): 6000 windows and t_end 60 s reached; converged windows >= the reference's minus 1; mean iterations per window <= 1.5 x the reference's; no non-finite value; growth <= 1.001; no converged CCBlade root-search failure inside 54 - 60 s.
3. Drift of power, thrust and torque, last revolution against the previous one, <= 1e-4 (`logs/l5_twoway/t22/health.py`, a step of the long read).
4. `bem_fsi_results/bem_root_failures.csv` present. Header only = "recorded, none"; absent or `not observable` = unknown, never zero.
5. cut runs: `fluid.log` carries "BEM twist estimator flat_cut: N of M strips" (the job echoes it, exit 7 without it) and the fallback strips of the WARNING are listed in the result. ring runs: no such line. Expected from the participants built in Unit 1 (`check_t125_equality.json`): N20 none ("53 of 53 strips"), N30 strip 0 ("52 of 53 strips"; the root strip at r = 3.97 m). A different list is reported, and the strips that bracket 0.6 R and 0.8 R must not be in it, or that row of that run is not read.

## 5. What the result may and may not say

* Two meshes are not a convergence proof: "mesh-supported at two meshes" is the strongest word available.
* No class, band, default or estimator changes by this task. Which estimator is production stays the user's decision.
* Nothing is said about 0.95 R.
* T116 is still open: the geometry of the leading- and trailing-edge reinforcement bands may change after these runs, and the numbers with it.
* The ring rows of this task and those of the closing table differ by the mesher (f7f18809) and by the code revision; a difference between them is not attributed to either here.
* "Nearer" or "farther" names its baseline in the same sentence: the ring run on the same mesh, or the closing-table value of section 1. The rule does not choose between them; both are given. If the baseline itself is not mesh-supported, the sentence says so.
* A row nearer to OpenFAST is not a model shown to be more correct.

## 6. Commands (repository root)

Expected wall time per run: N20 5:15 - 5:29 h (11796547, 11790528), N30 7 - 8 h (11791945: 7:04, 11797716: 7:51). **Not restart-safe**: a requeue starts at t = 0. Two N20 and two N30 runs; at most about 4 running jobs per partition.

1. After the commit, once: the snapshot recipe in the header of `scripts/slurm/l5_t126_run.sbatch`. Then `DRYONLY=true CASE=<case> bash scripts/slurm/l5_t126_run.sbatch` on it.
2. `sbatch --partition=<p> --nodes=1 --ntasks=8 --time=12:00:00 --job-name=l5t126_ring_n20 --export=ALL,CASE=ring_n20 scripts/slurm/l5_t126_run.sbatch`; the same with `cut_n20`; with `--time=14:00:00` for `ring_n30` and `cut_n30`. Output `$SCRATCH/l5_twoway/t126/<case>-<jobid>/`.
3. Health: `scripts/aeroenv.sh python -I tools/l5tw_t61_health.py --run $RUN --ref $SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528 --windows 6000 --out logs/l5_twoway/t126/<case>/health.json`.
4. Long read (means, spread, drift, report, rebase): `sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t126_long_<case> --output=logs/l5_twoway/t126/<case>/read_%x-%j.out --export=ALL,RUN=$RUN,SNAP=$SCRATCH/tmp/l5_t126/snap,OUTDIR=logs/l5_twoway/t126/<case>/long,RIGID=<twin> scripts/slurm/l5_t69_read.sbatch`, `<twin>` = `logs/l5_twoway/t23/rigid_cone_N20_t23.json` (N20) or `logs/l5_twoway/t69/rigid_cone_N30_t69.json` (N30). The twins give the strip radii and the reference twist; their strip radii must equal the run's.
5. The post-process read of section 2 and the table of section 3 have **no tool yet**. It is written, tested and committed before the first run is read, and it implements this file as it stands.

Unit 1 evidence: `check_t125_equality.{json,out}`, `check_same_height.out`, `check_datum.out` (`tools/l5tw_t126_check.py`, `scripts/slurm/l5_t126_check.sbatch`, job 11800062; `samecut.py`, `datum.py`). Dry runs: `dryrun_cut_n20.out`, `dryrun_ring_n30.out`. Expected case differences: `expected_case_diff_<case>.txt`.

## 7. NOT SHOWN before the runs

The coupled effect of the flat cut on any row; the mesh change of any coupled row on the corrected mesher; whether the static figures of T125 carry over to the coupled runs; any mesh beyond N20 and N30; an independent review of the estimator's implementation.

---

## Revision 1 (2026-12-25, before any coupled run)

No coupled run of this task has been submitted. Sections 1 - 7 above are unchanged (rev 0, kept as `README_rev0.md`); the rule, rows, bands and predictions stand. Where a statement of rev 0 is superseded, this section says so.

**Decisions of the parent on the two Unit 1 findings.**

1. *Cut height: kept at the projector's strip centres.* They are 16.42 mm (N20) and 16.43 mm (N30) below the heights T125 cut at, the same on every strip. Changing the projector's datum would change production. The gate of 1e-6 m stays recorded as FAILED AS WRITTEN and is not re-gated. Measured effect on T125's stored field (L0, K_eff): at most 0.010 deg on any compared strip; at 0.8 R 0.0047 (N20) and 0.0032 deg (N30); at 0.6 R 0.0003 and 0.0004 deg.
2. *Grazing cuts: refused.* `flat_cut_rotation_operator` returns `None` when the cut contour is shorter than the mean edge of the elements it cuts; that strip then reads the ring.

**Unit 1 repeated on the changed source** (job 11800072; `check_t125_equality.{json,out}`, `check_gain_scale.out`; the first outputs are `*_rev0.*`).

| check | result |
|---|---|
| library against T123 / T125, 7 meshes, L0 / L1, K / K_eff, 39 strips each | max 1.0e-13 deg, PASS (1e-9 deg); no height where only the library returns `None` |
| participant against T123's cut at the participant's own heights | max 1.6e-13 deg (N20), 5.7e-13 deg (N30) |
| fallback strips | **strip 0 on N20 and on N30** ("52 of 53 strips" on both) |
| largest gain over the median, N20 | 7.84: strip 52 (centre 116.993 m) 0.428 1/m, strip 48 (114.605 m) 0.164, strip 50 (115.823 m) 0.161; median 0.0546 |
| largest gain over the median, N30 | 9.78: strip 52 (116.993 m) 0.319 1/m, strip 48 (114.605 m) 0.121, strip 51 (116.408 m) 0.106; median 0.0326 |

A gain scales with one over the section size. Strip 52 is the smallest section (N20: contour 1.11 m, 45 elements), and gain times contour length there is inside the range of the other strips (N20: 0.47, largest 0.64 on strip 38). No other near-degenerate cut was found.

**Superseded in rev 0.** Section 2, "The root strip on N20": that strip no longer reads a cut. Section 4 (5): the expected fallback list is strip 0 on both meshes. Section 6 (5): the reading tool now exists.

**Reading tool** (`tools/l5tw_t126_read.py`, steps `gates`, `post`, `table`; commands in its header). It implements sections 1 - 4 and gives no value and no label to a run whose gates fail. Three points of section 4 it had to fix, decided before any run:

* `bem_root_failures.csv` absent: gate 4 fails. `not observable` rows inside 54 - 60 s: also a failure, because gate 2 cannot be shown.
* The stations of gate G-B0a are 0.6, 0.8 and 0.95 R, all three.
* "Nearer" and "farther" are printed per mesh and per baseline with the size of the change; the two meshes are not merged into one word.
