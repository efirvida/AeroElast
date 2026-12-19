# L5 T83 (odd/tasks/l5-two-way.md T78 / T81 follow-up): which read is admissible as "the section twist" -- decided by physical criteria, not by agreement with any reference

Written 2026-12-19 BEFORE any number of this task was computed. Sections 1-6 are the PRE-SET and are never edited afterwards; the RESULT is appended below as a new dated section (section 7 onwards).
Spec lines: S5 S8 S16 (`odd/tasks/l5-two-way.md`), T81 (`logs/l5_twoway/t81/README.md`), `odd/tasks/l5-causal-study.md` section 0 item 7, C.3 (W2 row), E.
No solve, no coupled run, no Rust rebuild, no change to any production default or source file, no edit of the feature document, the study or AGENTS.md, nothing committed or pushed.

User statement of 2026-12-19, verbatim (recorded; proposed for the log entry): "no puede ser una desicion mia, la desicion es cual de los tres representa mejor la fisica del problema. la Fisica es unica mi opinion es subjetiva frente a esos tres numero"

Context carried from T81 (strip 39, r/R 0.803, the 0.8 R station; deg, mesh sense, N20 / N30): single ring at the strip (production `skin_arc`) -2.2572 / -2.1202; +-1 chord average of that read -2.3496 / -2.3552;
"box read" -1.9272 / -1.9287. **Label discrepancy found while reading the code, stated before any number:** the T81 "box" is T33's `box` read (`l5tw_t33_twist_diag.box_nodes`: the nodes of the FULL ring, WEBS INCLUDED, between the outer junctions, weighted by the all-wall lengths),
which is not a production option. The production option `bem.twist_estimator: box_skin` (T61, `BEMFSIParticipant._init_twist_estimator`) reads only the SKIN nodes between the outer junctions (no web interiors) with the production skin weights. Both are computed here; **the graded third read is the production `box_skin`**
(the one the parent's task names); T33's `box` is a reported, ungraded fourth column so that the T81 numbers stay traceable.

## 1. What is read (every number names its mesh, run and read)

| mesh | run | stored mean field (shell-node mean over snapshots 54 / 56 / 58 / 60 s: `X`, `U`, `strips`) | ring structure |
|---|---|---|---|
| N15 | 11792236 | `logs/l5_twoway/t70/long/means.npz` | `logs/l5_twoway/t81/structure_n15.npz` |
| N20 | 11790528 | `logs/l5_twoway/t64/long/means.npz` | `logs/l5_twoway/t33/structure_n20.npz` |
| N30 | 11791945 | `logs/l5_twoway/t69/long/means.npz` | `logs/l5_twoway/t33/structure_n30.npz` |

* Code: the snapshot `$SCRATCH/tmp/l5_t69/snap` (HEAD 1d906bfa; `aeroelast` imported from it, checked by `T33.use_snapshot`), T33 `Mesh` / `Readers` / `ring_reads` unmodified, T81's `_t33` loader and `MEANS` imported (T81 tool not modified). Meshes: exactly the runs' own (chord-scaled merged gmsh N15 / N20 / N30, rule 9: no sizing argument is set or changed here).
* Used ONLY by gate G2 below (an implementation closure, not a result): the mean field of run 11791379 (`logs/l5_twoway/t68/long_box/means.npz`, the N20 box_skin coupled run, same mesh as 11790528). Its S5 rows are NOT read.
* Not read: any OpenFAST, BeamDyn or Zhou value, any N40 field, any estimator other than the four above, the loads side. No reference value enters a criterion or the reading.

## 2. The reads and the station (fixed here)

R1 single ring (production). The production `skin_arc` read (`rd.deg(rd.skin, ring)`: `BEMFSIParticipant._section_rotation`, skin wall-length weights, bending / tangent table of the strip rings, mesh sense, deg) on the strip's own read ring (`m.strip_rings[k]`).
R2 +-1 chord average of R1 (T81 3.2-3.3 verbatim, applied to EVERY strip k, not only 38 / 39): rings = every physical ring of the mesh (`Mesh.groups`, >= 3 skin nodes, z >= 36.5 m), `|z_i - z_c(k)| <= c(k)` boundary included, `z_c(k)` = mean blade z of strip k's read ring,
`c(k)` = `chord[m]` of row k of the means `strips`; equal weight per ring, NaN reads dropped and counted (`l5tw_t81_ring_sampling.ring_average`).
R3 `box_skin` (production, T61), rebuilt from the T33 structure with the production functions `section_contour.ring_chord_fractions`, `web_junction_window`, `box_window_mask`, `ring_edge_positions`: full ring = skin nodes plus the interior nodes of the web rows ending on its junctions (`Mesh.full_ring`); window = the chord-fraction
window of its 4 outer junctions; a ring without exactly 4 junctions takes the window of the nearest ring of the blade that has one (by mean span coordinate `X . span`) within `BOX_SKIN_WINDOW_BORROW_M` (1.0 m); box nodes = the SKIN nodes of the strip's read ring whose full-ring chord fraction lies in the window (junctions included);
read = `rd.skin._section_rotation(U, box, table)`; a strip with no window or fewer than 3 box nodes, or whose box read is `None`, reads R1 (the production fallback, counted and reported).
R4 (reported, ungraded) T33 `box`: `ring_reads(...)['box']` on the strip ring (webs included), the T81 "box".

STATION READ of any read X at r/R = x (x = 0.6, 0.8, 0.95): `C5.at_rR(r_m, profile_X, x)` where `profile_X[k]` = read X applied to strip k, `r_m` of the rigid twin of the mesh (the W1 / W2 / W3 row definition, T64 table definition, T81 `row_value`).
For connection with T81 the strip-39 values (R1, R2, R4 and R3) are also printed; they are not graded.

## 3. The criteria (the parent's C1-C3, written before any number; tolerances fixed)

A read is ADMISSIBLE iff it meets C1, C2 and C3 at all three stations. Boundaries included (`<=`); a NaN never passes. The statement says plainly whether none, exactly one, or more than one read is admissible.

* **C1 rigid-motion exactness.** Field = a rigid motion of the whole blade: `U_j = t + theta_rad * span x (X_j - x0)` for every shell node j, theta = +2.0 deg about +span (the span direction of the structure file), t = (0.30, -0.20, 0.50) m, x0 = the mean of `X`. The read is applied on that field with the production machinery
(bending / tangent table rebuilt from that field, as production does for every field). Pass: `|station read - 2.0 deg| <= 1e-6 deg`, at each station, on each of N15 / N20 / N30 (all three meshes graded; they are rings of the real meshes). The maximum over all 53 strips is reported, not graded.
Interpretation stated (the parent may correct it): the motion is imposed on the whole blade, not on one ring alone, because a ring-only motion leaves the neighbour rings of a window unmoved and would make any average read fail by construction; the exactness asked of an average of exact reads is the exactness of its rings.
* **C2 mesh convergence.** Station reads of the three reads on the stored mean fields of N15 / N20 / N30. Pass iff `|N20 - N30| <= 0.05 deg` at every station. N15 is a point only: `N15 - N20` and `N30 - N15` are printed with no criterion. (The T81 figure 0.05 is the pre-set of the study H.2 test 3.)
* **C3 purity.** Field = the rigid motion of C1 PLUS a local trailing-edge-panel bulge measured in the stored field itself (so that amplitude, chordwise shape and spanwise extent are "those seen"): for every physical ring with a junction window (own or borrowed, T33 `Mesh.window`), the panel nodes are the skin nodes behind the outer trailing junction (T33 `region_labels` = `te`);
`b_j` = their in-plane displacement minus the weighted affine fit (skin wall-length weights) of the in-plane displacement of the NON-panel skin nodes (`le` + `cap`) of the same ring, in the section plane of `section_plane_axes(span)`, zero span component; `B_j = b_j` on panel nodes, zero elsewhere. `U_syn = U_rigid + B`. The true rotation of the synthetic field is the imposed 2.0 deg.
Pass: `|station read - 2.0 deg| <= 0.02 deg` at each station on each mesh (the bulge being the mesh's own stored one). REPORTED for each read, station and mesh: the error `(read - 2.0)` in deg; the panel rms amplitude of `|b|` at the strip ring [mm] (to be set beside T33's TE-panel residual, 43.3 / 42.7 mm at r/R 0.803 N20 / N30, a different residual
definition, plausibility only, no gate); the conversion `kappa = error / amplitude` [deg per 100 mm] (all reads are linear in the field, so kappa scales to any amplitude); and the error at the largest amplitude seen on that mesh over strips r/R >= 0.7 (kappa x that amplitude), ungraded.
At a station where the stored bulge is negligible the pass is weak; the table shows the amplitude so that this is visible.
* The rigid part and the bulge are separate fields; the C3 error is read from the sum and is by linearity `(read(rigid + B) - 2.0)` = the read of B alone.

## 4. Gates (implementation closure; a failing gate is reported as failed and the numbers it guards are not read; refused with exit 4)

* G1 reproduction of T81: for each mesh the strip-39 values of R1, R2 (the `A` of T81) and R4 recomputed here equal `logs/l5_twoway/t81/result.json` `primary.per_mesh.<mesh>.{s, A, b}` to <= 1e-9 deg; and `logs/l5_twoway/t81/gates.json` has `all_pass` true.
* G2 box_skin closure against the production run: R3 re-read on the stored mean field of run 11791379 at the 53 strip rings vs that run's own csv-mean twist `(strips twist[deg] - ref_twist) / sense` (the T81 G2 definition): max over strips <= 2e-3 deg (T81 G2 tolerance; the ring read closed to 1.3-1.5e-3). The fallback strips are counted and listed.
  Only the mean field and the `strips` twist column of that run are read, none of its S5 rows.
* G3 identity: `X` of `t68/long_box/means.npz` equals `X` of `t64/long/means.npz` to <= 1e-9 m.
* G4 the C1 field is a rigid motion: the weighted rigid-fit residual of `U_rigid` over all nodes is <= 1e-12 m (the tool's own construction check).

## 5. Analytic section (no pass / fail; derived, not measured; fixed before any number)

Question: if the trailing-edge-panel deformation the production ring read converts into "rotation" were a real aerodynamic deflection, how large could its effect be? Thin-airfoil (2-D, incompressible, small angle, attached flow) trailing-edge flap theory, applied to the stored fields.
* Panel geometry from the ring of each strip (stored field, per mesh): chord fraction behind the outer trailing junction `E` (`ring_geometry` fraction of the window minimum), ring chord extent `c_ring` (principal axis), panel length `L_p = E c_ring`, hinge at `x_h = c (1 - E)` from the leading edge.
* Deflection from the stored field: the C3 bulge `b` of the strip ring; `delta` = the largest chord-normal component `|b . n|` over the panel nodes (n = the in-plane normal of the ring chord axis). Two assumed shapes of the deflected mean line over the panel, both with that tip deflection: (a) rigid flap, slope `delta / L_p` constant; (b) parabola `y = delta ((x - x_h) / L_p)^2`, slope `2 delta (x - x_h) / L_p^2`.
* Equivalent angle of attack: `d_alpha = (1/pi) integral over theta from theta_h to pi of |s(x(theta))| (1 - cos theta) d theta`, `x = c (1 - cos theta) / 2`, `cos theta_h = 2E - 1` (thin-airfoil zero-lift shift; for the rigid flap this is `tau(E) eta` with `tau = 1 - (theta_h - sin theta_h)/pi`). The BOUND at a strip is the larger of (a) and (b); it is an angle of attack for the lift only (the pitching-moment change is not carried).
* Station values at r/R 0.8 and 0.95 by `at_rR` on the two bracketing strips; the full profile for r/R >= 0.7 is printed.
* In pp of D1-D3: the stored T73 sensitivities (`logs/l5_twoway/t73/{bands.json, table.json}`, N20, run 11790528, nodal definition, static replay at fixed deformation, one mesh). For each twist band W1 (0.5-0.7 R), W2 (0.7-0.875 R), W3 (0.875 R-tip) the swap of the fed twist by the stored increment (`omega_fed_deg - ours_omega_deg`, tool sense) changed D1 = D2 and D3 by the table values;
the sensitivity of a band is `S = dD / (weighted mean of the fed increment)` with weight `w_k = r_k^2 dr_k` (strips of the band, `r`, `dr` from the N20 means `strips`): pp per deg of an `r^2 dr`-weighted mean twist offset. The signed S of each band is printed; the panel effect is then `|dD| <= max_band |S| x (w-weighted mean of the bound over the band's strips)`, i.e. magnitude only (the sign of the panel deflection is not known to the BEM-side sign).
W2's net increment changes sign inside the band (T73 section 7), so its S is an ill-conditioned net; the bound therefore uses the largest |S| of the three bands, stated, and the three S values are all printed.
* Assumptions to be stated in the RESULT (and listed in the log entry): quasi-steady inviscid flap effectiveness (a real flap gets less), linear superposition on the BEM twist, `S` of N20 applied to N15 / N30 amplitudes, band-level linearisation with the `r^2 dr` weight, amplitude of the measured bulge is a displacement of the discretised shell and not a physical measurement, the equivalence of a camber change to a twist offset holds for lift only.
* What is known about whether the panel mode is physical: quoted from the log entries L101 (T33), L102 (T35), L103 (T36), L109 (T39), L120 (T40), L159 (T56 follow-up), no new measurement.

## 6. Declared in advance

* NOT SHOWN whatever the numbers: which read is "right" against any reference (none is used); that the panel mode is or is not physical; mesh convergence of the TE-panel amplitude (T35: needs N40); anything about W1, W3 rows, D1-D3 verdicts, F1, E1; the production estimator (unchanged, not proposed to change here); that C1-C3 are sufficient (they are necessary
  conditions the parent set; a read that passes them is "admissible", not "proven right"); anything beyond the 0.6 / 0.8 / 0.95 R stations for the graded part.
* Disclosure of what I had seen before writing this file: the T81 README and numbers (given in the task), the study sections 0, C.3, E, the log entries L101, L102, L103, L109, L120, L159, L171, L181, L193 and the T73 README tables; the T73 per-band weighted-mean fed increments (unweighted means -0.485 / -0.258 / +0.169 deg for W1 / W2 / W3) printed once
  while locating the data layout. No C1 / C2 / C3 number, no R3 (`box_skin`) number, no bulge amplitude of this task and no analytic bound had been computed.
* Environment and cost: `scripts/aeroenv.sh`; `TMPDIR=$SCRATCH/tmp/l5_t83`; login node (numpy; the T81 reads took 25-30 s per mesh and field; here three fields per mesh); SLURM `sequana_cpu_dev --ntasks=N` only if a stage exceeds a few minutes on the login node (script `scripts/slurm/l5_t83_reads.sbatch` written only in that case).
  Tool `tools/l5tw_t83_section_read.py`, tests `tools/tests/test_l5tw_t83_section_read.py`, written test-first (RED then GREEN reported in the RESULT). Allowed edit surfaces only: `logs/l5_twoway/t83/`, `tools/l5tw_t83*.py`, `tools/tests/test_l5tw_t83*.py`, `scripts/slurm/l5_t83*.sbatch`.

---------------------------------------------------------------------------------------------------------------------------------------------------------------

## 7. RESULT (appended 2026-12-19; sections 1-6 above are byte-identical to what was written before any number: `head -c 14594 README.md | md5sum` = 8240da4c0cc34db6235988ff156e86be, recorded in `preset_md5.txt` before the first number)

### 7.0 What was run (observed) and two amendments, both disclosed

* Tests, test-first. RED (`scripts/aeroenv.sh python -m pytest tools/tests/test_l5tw_t83_section_read.py -q -p no:cacheprovider -x`, tool absent): `ModuleNotFoundError: No module named 'l5tw_t83_section_read'`, 1 collection error (`tests_red.out`). First GREEN run, tool written: 20 passed, 1 failed, and the failure was MY test expectation (displacement of (0,2) -> (-2,0) is (-2,-2), not (-2,0)); the test was corrected, the tool was not changed: 21 passed. Later in the task two more RED -> GREEN steps (below): `tests_red2.out` 2 failed / 21 passed -> `tests_green2.out` 23 passed; `tests_red3.out` 1 failed / 23 passed -> `tests_green3.out` 24 passed. Final: 24 passed, `ruff check` of the two files: All checks passed. No existing file was touched (nothing to PRESERVE).
* Reads (login node, `scripts/aeroenv.sh env PYTHONPATH=$SCRATCH/tmp/l5_t69/snap/src:$PWD python -u tools/l5tw_t83_section_read.py reads --tag <n20|n30|n15>`): 15 s per mesh (three fields each), exit 0; `closure` exit 0; `gates` exit 0 (ALL PASS) on the second run; `result` exit 0. No SLURM job was needed (no sbatch script written).
* **Amendment A1 (G2 failed on its first run; implementation defect found and fixed; the gate was not touched).** First run: G2 `max |d|` = 0.178 deg (tolerance 2e-3), all other strips <= 1.4e-3 deg, the failing one was strip 11 (r/R about 0.2), a strip my reconstruction left without a box. Cause, checked by the fix and not assumed:
  my R3 took the donors of the window borrow from T33 `Mesh.groups` (z >= 36.5 m only), while production takes them from every ring of the blade. Fix test-first (`physical_rings`, `nearest_window`, RED `tests_red2.out`), then the closure re-run: G2 = 1.407e-3 deg over all 53 strips (PASS, same tolerance, same 53 strips). First-run products are kept as `gates_run1_G2_FAILED.json`, `closure_box_run_run1_G2_FAILED.json`.
  Effect of the fix on the reads (comparison of the files before / after, `$SCRATCH/tmp/l5_t83/reads_*_before_donor_fix.json`): R1 and R2 unchanged bit for bit; R3 changed only at strips 11 (N20), 4 / 10 / 13 (N30), 6 / 10 / 12 (N15), i.e. r/R < 0.3, by <= 0.20 deg; none of the strips bracketing 0.6 R (29, 30), 0.8 R (38, 39) or 0.95 R (46, 47) changed.
  DISCLOSURE: the strip-39 R3 values (N20 -1.9233, N30 -1.9334, N15 -1.8991 deg) were printed by the first `reads` run before G2 was known; they are the post-fix values too.
* **Amendment A2 (POST HOC, labelled; used in no judgement).** After the first complete `result` print I added to the tool, test-first (`flap_angle_deg`, RED `tests_red3.out`): the station detail of the analytic section (panel length, flap angle, the value of each shape), a lower bracket of the analytic bound with the panel rms taken as the tip deflection, and a diagnostic of the strips bracketing 0.95 R. The graded numbers were not changed by it.
* The independent spot check I made of the C3 conversion: on N20 the plain weighted affine rotation of the bulge field alone (no bending table) and the tool's C3 error of the single read agree: strip 29 +0.0697 / +0.0696, strip 30 +0.0418 / +0.0418, strip 38 -0.0812 / -0.0839, strip 39 -0.7995 / -0.8089 deg (the difference is the bending-table term).

### 7.1 Gates (README 4), all PASS (second run)

| gate | value | tolerance |
|---|---|---|
| G1 T81 `gates.json` all_pass | true | - |
| G1 strip 39 R1 / R2 / R4 recomputed vs T81 `result.json` (N20, N30, N15) | 0 (exact) for the nine values | 1e-9 deg |
| G2 box_skin re-read vs the csv twist of run 11791379, 53 strips (fallback strips 0 1 2 3 37 48 49 50 51 52) | 1.407e-3 deg (first run 0.178, A1) | 2e-3 deg |
| G3 X of the box run vs t64 means | 2.84e-14 m | 1e-9 m |
| G4 rigid-fit residual of the C1 field (N20 / N30 / N15) | 1.5e-15 / 4.4e-16 / 2.4e-15 m | 1e-12 m |

### 7.2 The criteria (README 3), station values in deg, mesh sense; C1 / C3 errors are read - 2.0 deg on the three meshes N20 / N30 / N15; C2 is N20 - N30

| read | C1 error, all stations, all meshes (max; all 53 strips max) | C2 N20 - N30 at 0.6 / 0.8 / 0.95 R | C3 error N20 at 0.6 / 0.8 / 0.95 R | C3 error N30 | C3 error N15 | C1 | C2 | C3 |
|---|---|---|---|---|---|---|---|---|
| R1 single ring (production) | <= 4.2e-15 (1.8e-14) | +0.0015 / **-0.1170** / -0.0127 | +0.0688 / -0.7128 / -1.0993 | +0.0664 / -0.1719 / -1.0338 | +0.0432 / -0.2444 / -0.7129 | PASS | **FAIL** (0.8 R) | **FAIL** (all 9) |
| R2 +-1 chord average | <= 8.0e-9 (4.5e-7) | -0.0014 / +0.0041 / +0.0096 | +0.0661 / -0.5460 / -0.7964 | +0.0603 / -0.2546 / -0.8328 | +0.0496 / -0.3621 / -0.6206 | PASS | PASS | **FAIL** (all 9) |
| R3 box_skin (production) | <= 7.7e-11 (2.9e-8) | +0.0000 / +0.0113 / **+0.0535** | +0.0000 / -0.0134 / +0.0015 | +0.0000 / -0.0081 / +0.0018 | -0.0000 / -0.0014 / +0.0008 | PASS | **FAIL** (0.95 R, by 0.0035 deg) | PASS (max 0.0134) |

Station values (the C2 inputs), N20 / N30 / N15: R1 0.6 R -0.3942 / -0.3957 / -0.4023, 0.8 R -2.1854 / -2.0684 / -2.0860, 0.95 R -4.3214 / -4.3087 / -4.0276; R2 0.6 R -0.4036 / -0.4021 / -0.4099, 0.8 R -2.2725 / -2.2766 / -2.2220, 0.95 R -4.0920 / -4.1016 / -3.8973;
R3 0.6 R -0.4881 / -0.4882 / -0.4775, 0.8 R -1.8873 / -1.8986 / -1.8661, 0.95 R -3.3283 / -3.3818 / -3.2613. R4 (T33 box, webs included, ungraded): 0.6 R -0.4829 / -0.4825 / -0.4740, 0.8 R -1.8906 / -1.8945 / -1.8663, 0.95 R -3.3465 / -3.3933 / -3.2707 (N20 - N30 -0.0004 / +0.0039 / +0.0467).
Connection with T81 (strip 39, not graded; N20 / N30): R1 -2.2572 / -2.1202, R2 -2.3496 / -2.3552, R4 -1.9272 / -1.9287 (reproduced exactly, G1), R3 -1.9233 / -1.9334. **The "box" of T81 and of the task statement is R4, not the production box_skin.**
N15 is a point only (no criterion): N15 - N20 and N30 - N15 at 0.6 / 0.8 / 0.95 R: R1 -0.0080 / +0.0995 / +0.2938 and +0.0065 / +0.0176 / -0.2811; R2 -0.0064 / +0.0505 / +0.1947 and +0.0078 / -0.0546 / -0.2043; R3 +0.0106 / +0.0211 / +0.0670 and -0.0106 / -0.0325 / -0.1205.

Stored panel amplitude at the stations (rms of the bulge `|b|` over the panel nodes, mm; the amplitude the C3 errors above refer to), N20 / N30 / N15: 0.6 R 4.1 / 4.5 / 3.6, 0.8 R 66.2 / 45.7 / 50.3, 0.95 R 142.6 / 140.1 / 88.1. The conversion `kappa` (deg per 100 mm of that rms) of R1 at 0.6 / 0.8 / 0.95 R, N20: +1.69 / -1.08 / -0.77; of R2: +1.63 / -0.82 / -0.56; of R3: 0.00 / -0.020 / +0.001 (all in `result.md`).
Reported, ungraded: the largest panel rms on a mesh over strips r/R >= 0.7 is 211 / 224 / 206 mm (N20 / N30 / N15); scaling R3's own `kappa` linearly to it gives a C3 error of -0.043 / -0.040 / -0.006 deg at 0.8 R (N20 / N30 / N15), above 0.02 on N20 and N30; the graded C3 uses the local amplitude, as pre-set.
The C3 bulge exists only on panel nodes that R3 does not read, so R3's C3 result is partly by construction (the residual, up to 0.013 deg, comes from the field-dependent bending / tangent table that sees the shifted ring centroids); C3 itself encodes the premise that a panel deviation is not a section rotation.

### 7.3 Diagnostic of the one miss of R3 (C2 at 0.95 R; ungraded, A2)

The 0.95 R row interpolates strips 46 (r/R 0.941) and 47 (r/R 0.961) with weights 0.53 / 0.47. R3 values N20 / N30 (N20 - N30): strip 46 -3.1549 / -3.1944 (+0.0395), strip 47 -3.5263 / -3.5959 (+0.0696); the R3 profile steps by -0.37 / -0.40 deg between strips 46 and 47 on N20 / N30, and strip 47 sits at the web end (z 112.2 m, r/R 0.960; T33: the strips beyond r/R 0.96 are ring-defective).
Strip 46 alone meets 0.05; the miss comes from strip 47 entering the 0.95 R row. N15 -> N20 -> N30 of R3 at 0.95 R is monotone (-3.2613, -3.3283, -3.3818), the step is shrinking (0.067, 0.054) but not below 0.05. This is reported; the pre-set is not relaxed.

### 7.4 ADMISSIBILITY STATEMENT (the pre-set rule, applied once)

**NONE of the three reads is admissible.** R1 fails C2 (0.8 R) and C3; R2 fails C3; R3 fails C2 at 0.95 R by 0.0035 deg and passes C1 and C3. C1 is met by all three (rigid-motion error over all 53 strips: R1 <= 1.8e-14, R3 <= 2.9e-8, R2 <= 4.5e-7 deg). C3 separates the reads physically: the two ring reads convert the stored trailing-edge-panel deformation into section rotation (R1 +0.07 deg at 0.6 R with 4 mm of panel
rms and -0.71 / -1.10 deg at 0.8 / 0.95 R on N20; R2 +0.07 / -0.55 / -0.80 deg), the box_skin read does not (<= 0.013 deg). C2 separates them the other way at the stations: R2 meets it everywhere (|N20 - N30| <= 0.0096 deg), R1 does not at 0.8 R, R3 does not at 0.95 R.
No reference value (OpenFAST, BeamDyn, Zhou) enters any of this. "Admissible" is a necessary condition set by the criteria, not a proof that a read is right.
The task's conditional item (if box_skin is admissible, name the stored coupled run that uses it and the S5 rows it reports) is NOT triggered because R3 is not admissible under the pre-set. For the parent's information only, without having re-read anything: the stored coupled box_skin run on the corrected projector is 11791379 (T68, `logs/l5_twoway/t68/long_box/`), whose table reports the S5 rows P1-P3, R1-R3, D1-D3, F1, E1, W1-W3 (L181 (c)).

### 7.5 Analytic section (README 5): derived, no pass / fail

DERIVED (thin-airfoil trailing-edge flap theory, applied to the stored fields; not measured). Assumptions: 2-D incompressible attached flow, small angles, quasi-steady and inviscid (a real flap gets less lift than this); the panel deformation is a camber change of the mean line over the chord fraction E behind the trailing junction; two assumed shapes (rigid flap, parabola) with the measured tip deflection = the largest chord-normal component of the stored bulge over the panel nodes
(my definition of the bulge, a displacement of the discretised shell, not a physical measurement); the BEM sees the effect as an angle of attack only (lift; no pitching-moment change); T73's band swaps (N20, nodal, static replay at fixed deformation) linearised with an `r^2 dr` weight and the largest |S| of the three bands used; magnitude only (the sign of the deflection is not tracked).
Stations (tip deflection, E, panel length, rigid-flap angle, alpha rigid / parabola; N20 / N30 / N15): 0.8 R 158.1 / 108.5 / 118.7 mm, E 0.562, L_p 1.57 m, 5.76 / 3.96 / 4.32 deg, alpha 4.94-6.90 / 3.39-4.74 / 3.71-5.18 deg; 0.95 R 301.2 / 297.2 / 183.2 mm, E 0.475, L_p 0.95 m, 17.6 / 17.4 / 10.9 deg, alpha 14.6-20.2 / 14.4-20.0 / 8.9-12.3 deg.
BOUND (the larger shape): equivalent angle of attack 6.93 / 4.75 / 5.19 deg at 0.8 R and 20.39 / 20.14 / 12.38 deg at 0.95 R. Band means (r^2 dr weight; the no-panel tip strips count as 0): W2 (0.7-0.875 R) 7.73 / 7.97 / 7.46 deg, W3 (0.875 R-tip) 18.1 / 16.0 / 11.5 deg.
T73 sensitivities (pp per deg of the weighted mean twist offset; signed values in `result.json`): W1 D1 +0.461, D3 +1.657; W2 D1 +0.665, D3 +2.364; W3 D1 +1.780, D3 +2.069 (W2 is a net of a sign change, T73 section 7, so its S is ill-conditioned; largest |S|: D1 1.780, D3 2.364). Bound in pp: |dD1| <= 13.8 / 14.2 / 13.3 (W2) and 32.3 / 28.5 / 20.5 (W3); |dD3| <= 18.3 / 18.8 / 17.6 (W2) and 42.9 / 37.9 / 27.2 (W3) (N20 / N30 / N15).
POST HOC lower bracket (the panel rms as the tip deflection, A2): alpha 2.89 / 2.00 / 2.20 deg at 0.8 R, 9.58 / 9.40 / 5.92 deg at 0.95 R; W2 |dD1| <= 6.3 / 6.6 / 6.1, |dD3| <= 8.4 / 8.7 / 8.1 pp; W3 |dD1| <= 15.7 / 13.6 / 9.9, |dD3| <= 20.8 / 18.0 / 13.1 pp.
READING OF THE BOUND (stated as limits, not as a verdict): (i) it is far outside what the model can mean: the flap angles reach 17.6 deg (small-angle theory is not valid there), the equivalent angle of attack is 3-20 deg against section twists of 0.4-4.3 deg, and the pp figures exceed by one to two orders of magnitude every S5 gap on D1-D3 (0.37 and 1.01 pp) and the T73 band swaps, whose twist offsets were 0.2-0.5 deg; T73's S was
measured over such offsets and is applied here far outside them, so the pp values are an order-of-magnitude statement only. (ii) The break-even is small: with the same S an equivalent angle of attack of 0.11-0.43 deg (D1) or 0.085-0.12 deg (D3) would already move a D row by the 0.2 pp resolution of S5; so IF the panel deformation of the stored fields were real aerodynamically, it would not be negligible for D1-D3, by a wide margin.
(iii) That is a conditional: nothing here shows that it is real.
WHAT IS KNOWN about whether the panel mode is physical (quoted from the log, no new measurement): L102 (T35): the TE-panel residual at r/R 0.822 grows with refinement, 141.8 / 150.8 / 181.0 mm (N20 / N30 / N40), the chord-line rotation separates N30 / N40 by +0.22 .. +0.54 deg at z 93-96 m; the mode exists in two-point reads (the ring estimator does not create it); not converged. L103 (T36): the production min-norm load introduction puts 0.315-0.374 of the strip force behind the trailing web (flat plate 0.22-0.23, cambered 0.35-0.365)
and loading only the caps removes 89 % / 92 % of the N20-N30 / N30-N40 residual steps (141.8 -> 9.3 mm): load introduction explains the existence and about 93 % of the amplitude (a model choice), not shown to explain its growth. L104 (T37): no pressure-law load introduction tried gives a mesh-converged TE residual. L109 (T39): the panel sits at 65-71 % of its linear buckling load (lambda_cr 1.545 / 1.490 / 1.415 for N20 / N30 / N40, falling, converged value unknown),
K_G amplifies the aero-driven residual x1.99 / 2.06 / 2.31; the cause (thin laminate, foam core ending at z 95.5 m in the yaml, tension plus shear pre-stress) is the yaml's and the model's equilibrium, "physical for this blade definition"; nonlinear pre-buckling and a converged lambda_cr NOT shown. L120 (T40): CalculiX S8R on the same mesh reproduces the mode and its place (z 95.34 m; N_ss correlation >= 0.9995 N20), lambda_cr 1.337 (75 %), so it is not an artefact of our shell implementation alone;
the 0.8 R production twist is declared not mesh-converged by the user's decision (option 1). L159 (T56 follow-up): linear buckling under the rated centrifugal pre-stress has no lambda < 1 (lowest 1.310 near the tip, 1.532 at z 95.3 m). So: the panel mode exists in two independent shell codes for this blade definition, near buckling, with an amplitude that depends on how the aero load is introduced on the panel (not on the physics of the load) and that has not converged with refinement; whether the stored amplitude (100-300 mm of tip deflection) is the amplitude of a real blade is NOT SHOWN.

### 7.6 NOT SHOWN

(a) That any read is right: no reference is used; the criteria are necessary conditions. (b) That C3's bulge is the real deformation: it is the measured panel deviation of a linear shell at near-buckling, N20 / N30 / N15 each with its own amplitude; the amplitude at 0.6 R is 4 mm, so C3 at 0.6 R is a weak pass or a real fail only by the conversion factor `kappa` (shown). (c) Mesh convergence of any read beyond the two-mesh C2 statement: N15 - N20 and N30 - N15 move by up to 0.29 deg (R1 at 0.95 R); the C2 of R2 at 0.8 R is the same two-mesh agreement T81 found. (d) That the 0.95 R R3 miss (0.0535) would not close with N40 or another window: not tried. (e) That the analytic bound is anything but an order of magnitude: linear theory outside its range, T73's S applied outside its range, one mesh for S. (f) Anything about W1, W3 or D1-D3 verdicts, the production estimator (unchanged, none proposed), any band. (g) Which of the three the user should adopt: this task decides admissibility by the pre-set and finds none; the parent's next step is not decided here.

### 7.7 Files

`logs/l5_twoway/t83/`: this README, `preset_md5.txt`, `reads_{n20,n30,n15}.json` (the three fields per mesh), `closure_box_run.json`, `gates.json`, `result.json`, `result.md` (every table), `*_run1_G2_FAILED.json` (A1), `tests_{red,green,red2,green2,red3,green3}.out`, `log_entry_proposed.md`. Tool `tools/l5tw_t83_section_read.py`, tests `tools/tests/test_l5tw_t83_section_read.py` (24 tests). Scratch outside the tree, not cleaned: `$SCRATCH/tmp/l5_t83/` (TMPDIR, `reads_*_before_donor_fix.json`). Nothing committed or pushed (`logs/` is git-ignored: `git add -f` is needed).
