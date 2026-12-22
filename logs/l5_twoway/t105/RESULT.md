# L5 T105 RESULT (2026-12-22): a canonical 3D arbiter of the bending-moment-dependent shear-twist coupling of the shell blade

Pre-set, never edited: `README.md` (`preset_sha256.txt`, 17:09:42 -03), `README_addendum1.md` (`addendum1_sha256.txt`, 17:29:34, written on resume before any tool existed: mesh levels, solver and read settings), `README_addendum2.md` (`addendum2_sha256.txt`, after job 1, before job 2: a coarser level Z, not part of the verdict). The job scripts check the hashes. **Specs covered: S5** (W1's linear term, P_rest, D3 by derivation), **S6** (meshes named per number; the arbiter is a mesh-refined 3D solid), **S12** (is the difference a property of what each method can represent, or a defect). Not covered: any D or W row by a run, outboard radii (T101). Nothing under `src/`, `crates/`, an existing tool or test, a default, anchor, registry or store row was touched; not committed. Tags: **M** measured, **D** derived by arithmetic, **G** my prior.

## 1. The answer

**Class: SHELL RIGHT** (decision rule of README section 5, applied unchanged; M1 level C and M2 level B; control held; converged by the 0.03 rule). On a straight, untwisted, linearly tapered (2:1 over 20 root chords) single-cell box with an unsymmetric section (one thick wall), the independent 3D solid (CalculiX C3D20R) reproduces the taper-corrected value of the equilibrium derivation (M4) and NOT the stepwise-prismatic beam (M3): **the force that does not twist the section sits at the shear centre of the TIP section at every span station (-0.0900 m by M4; M2 -0.0901 / -0.0941 / -0.0928 m in windows a / b / c; M3 would give -0.155 / -0.137 / -0.119 m), and a pure tip moment twists the tapered beam by 0.88 - 0.91 (M2) and 0.99 - 1.03 (M1) of the M4 value (M3: zero)**. The shell (M1) and the solid (M2) agree with each other to 0.03 in the ratio of the zero position to the shear centre. A beam made of prismatic 6x6 sections (BeamDyn with a SONATA table: K36 = K46 = K56 = 0, K16 / K26 the shear-centre offset) omits a bending-moment-dependent shear-torsion term that the real tapered thin-walled structure has: **a formulation limit of the prismatic-section beam reference, not a shell defect.**

**What the verdict does and does not say about the IEA blade.** It settles the formulation question (the shell element is right about tapered thin-walled shear-torsion, the 6x6 beam is not). The blade is not homothetic, and applying the same M4 machinery to its own wall networks with the production loads gives **+0.50 .. +0.58 deg of twist at 0.6 R (M4 computed; 0.39 .. 0.57 deg after the canonical agreement fraction 0.77 - 0.98), 1.2 - 1.8x the whole S(0.6 R) = +0.3175 deg**, against +0.23 .. +0.24 deg (72 - 77 % of S) that the shell blade itself shows (T102): the mechanism is sufficient in sign and size to carry P_rest and W1's linear term, the AMOUNT on the blade is bracketed, not closed (section 5).

## 2. Models and meshes actually built (Physics discipline 9)

Geometry: mid-line rectangle 1.0 x 0.4 m (root), walls LE 0.060 (thick), TE 0.015, flanges 0.020 m, E = 70 GPa, nu = 0.3, L = 20 m, whole section scaled by s(z) = 1 - z/40, rows graded uniformly in ln s (dz proportional to s: constant element aspect ratio). Loads: F = 1e4 N along +y at x = p in {-0.10, 0, +0.10} m; pure tip moment 1e4 N m (vector -x_hat, = the moment of a +y force at lever M/F), tip torque 1e3 N m (GJ check). Windows a / b / c = [0.20, 0.35] / [0.40, 0.55] / [0.60, 0.75] L. Estimator (both models): planar rigid twist w_z of each section plane (least squares on all nodes of the plane), rotation increment per window, straight-line fit over p.

| level | rows | M1 shell (nodes) | M2 solid C3D20R (elements / nodes, ccx time) |
|---|---|---|---|
| Z (addendum 2) | 30 | 434 | 1 680 / 9 464, 15 s |
| A | 60 | 1 708 | 4 800 / 26 174, 51 s |
| B | 120 | 6 776 | **24 480 / 123 148, 615 s** (4 threads, 5 load steps) |
| C | 180 | **15 204** | **NOT RUN** (addendum 1 rule: B took 10 min against the 3 min limit; C has about 3x the elements) |

M1: `MeshAssembler` / `ShellProperty` through `l5tw_t105_shell` (the `thin_wall_prism` pattern, tapered ring, one property per row thickness), root ring clamped, tip ring one rigid body, exact elimination, sparse LU. M2: structured quadratic hexahedra on the tensor grid of the wall lines (walls centred on the mid-line rectangle), homothetic map, 2 - 6 elements through the walls, root clamped in translation, tip nodes in `*RIGID BODY` (convention verified on a bar against Euler-Bernoulli + Timoshenko shear and Saint-Venant torsion before use: tip deflection / rotation 3 %, moment 3 %, torsion 6 %). M3 / M4: closed forms (c_sc0 = -0.1800 m by the cut-and-close solution, equal to the T97 network solver to 1 %; GJ0 = 1.2923e8 N m^2 Bredt). **BeamDyn itself was not run** (the 6x6 of the tapered box is the same equation as M3: not quicker). **Sources: none opened; derived here from equilibrium (README section 2; attempts in `sources_tried.txt`: DuckDuckGo blocked, arXiv / NTRS / OpenAlex searches found no tapered-beam text, publisher PDFs returned HTML).** The textbook statement the parent recalled is therefore NOT cited; the arbiter M2 is the independent check.

## 3. Control and predicted against measured

**Control (untapered twin, README section 5): HELD, all five checks.** p0_twin: M1 C -0.1759, M2 B -0.1726 (closed form -0.1800: -2.3 % / -4.1 %; M1 vs M2 1.9 %); window-to-window scatter of the twin zero ±0.01 m (an estimator effect of the windows, not predicted: miss of the pre-set expectation of a flat twin, inside the 15 % band); slope of the twist per unit force: M1 2.342e-8, M2 2.296e-8 per N against Bredt 2.321e-8 (+0.9 % / -1.1 %); twin moment case |dphiM| <= 5.3e-12 rad per N m (pre-set limit 3.1e-11); network vs closed form agree.

| quantity | M3 | **M4 (prediction)** | M1 (shell) C | M2 (solid) B |
|---|---|---|---|---|
| p0, window a / b / c [m] | -0.1549 / -0.1368 / -0.1187 | **-0.0900 (all)** | -0.0894 / -0.0934 / -0.0935 | -0.0901 / -0.0941 / -0.0928 |
| R = p0 / c_sc0(own twin) | 0.861 / 0.760 / 0.659 | **0.500** | 0.509 / 0.531 / 0.532 | 0.522 / 0.545 / 0.537 |
| fraction of the M4 shift reproduced | 0 | 1 | 0.98 / 0.88 / 0.80 | 0.94 / 0.83 / 0.77 |
| dphiM per N m (x1e-10) | 0 | -1.900 / -3.115 / -5.481 | -1.879 / -3.174 / -5.646 | -1.670 / -2.793 / -4.975 |
| dphiM / M4 | 0 | 1 | 0.99 / 1.02 / 1.03 | 0.88 / 0.90 / 0.91 |
| d(dphi)/dp per N (x1e-8) | = M4 | 4.221 / 6.923 / 12.18 | 4.277 / 6.872 / 12.07 | 4.191 / 6.751 / 11.86 |

Pre-set bands: |R - 0.50| <= 0.08 (HIT, max 0.045), dphiM / M4 in [0.70, 1.30] (HIT), BEAM RIGHT would have needed |R_M2 - R_M3| <= 0.08 in two windows (distance 0.34 / 0.22 / 0.13: contradicted). **Convergence (0.03 rule between the two finest levels)**: M1 B -> C max change 0.014, M2 A -> B 0.013 (both converged); sequences R (windows a / b / c): M1 Z 0.570 / 0.546 / 0.543, A 0.566 / 0.551 / 0.549, B 0.523 / 0.537 / 0.537, C 0.509 / 0.531 / 0.532 (monotone toward 0.50 .. 0.53); M2 Z 0.488 / 0.525 / 0.525, A 0.509 / 0.537 / 0.532, B 0.522 / 0.545 / 0.537. Addendum-2 prediction (Z within 0.06 of A, no crossing of the 0.08 band, none toward M3): HIT (largest Z - A change 0.021). **The residual 0.02 - 0.045 above 0.50 in R (the shift reproduced at 0.77 - 0.98 of M4, the smallest in window c) is real in both models, and the solid is the lower: thick corners and walls (t / a 0.05 - 0.15) against thin-wall theory; M4's assumptions (rigid contour, Saint-Venant GJ, EB stress) are exact only as t/b -> 0.**

## 4. Class and decision

Control held; M1 and M2 each within 0.08 of 0.50 in all windows and dphiM / M4 inside [0.70, 1.30] in all windows; both converged; M1 and M2 agree: **SHELL RIGHT**. Not counted as support: M1 against M4 alone; the verdict rests on M2.

## 5. The blade application (README plan item 3; run because the class is SHELL RIGHT)

Machinery (`l5tw_t105_blade`, tested): the extra torque per unit bending moment is the sum of the transverse components of the axial loads of the inclined wall strips about the shear centre (the T102 arithmetic, kappa) and the torque about the shear centre of the zero-twist shear flows generated by the M-proportional sources dn/dz (new; zero for a homothetic section). **Validated on the canonical box before any blade number**: it returns -(s'/s) c_sc (to 0.5 %) with the flows part zero and the edgewise part zero (4 tests), and that closed form is what M1 / M2 reproduce at 0.77 - 0.98. On the blade (T97 wall networks of the yaml at eta -+ d around eta 0.25 .. 0.65, 0R GJ = K66, t64 production loads, T100's axes, F_c = -F_x, F_h = -F_y of the mesh frame; the lever of a strip is its z distance):

| station eta | 0.35 | 0.40 | 0.45 | 0.50 | 0.55 | 0.60 | 0.65 |
|---|---|---|---|---|---|---|---|
| tau_h [m] (axial / flows) | -0.0026 | -0.0034 | -0.0036 | -0.0037 (-0.0074 / +0.0036) | -0.0040 (-0.0046 / +0.0006) | -0.0028 (-0.0030 / +0.0002) | -0.0037 |

(the shell's measured shell-minus-BeamDyn lever slope at 0.5 - 0.6 R was 0.0025 - 0.0033 (T102): 0.7 - 0.9 of tau_h, the same fraction as the canonical; the axial part alone, the T102 arithmetic, is 1.7 - 2x too large because the flows part (opposite sign) had been left out.) **Twist at the radii [deg, +: less nose-down; delta eta 0.01 / 0.02; const / zero inboard of eta 0.25; station-wise tau or its median]:**

| r/R | M4 on the blade | after the canonical fraction 0.77 - 0.98 | S (slab - BDlin, T96) | M4 / S |
|---|---|---|---|---|
| 0.4 | 0.18 - 0.25 | 0.14 - 0.25 | +0.098 | 1.8 - 2.6 |
| 0.5 | 0.33 - 0.41 | 0.25 - 0.40 | +0.187 | 1.8 - 2.2 |
| **0.6** | **0.50 - 0.58** | **0.39 - 0.57** | **+0.3175** | **1.6 - 1.8** (1.2 - 1.8) |
| 0.7 | 0.68 - 0.75 | 0.52 - 0.74 | +0.333 | 2.0 - 2.3 |

Edgewise part < 0.003 deg everywhere. With the h axis flipped (if T100's finding on the axis label were wrong) every value changes sign: the sign is the one fact the blade numbers inherit from T100 (the p0 shift toward the trailing edge does not depend on it, and the shell blade's measured lever law has that sign).

**How much it carries [D, +-30 %, one mesh of sections, uncertainty = delta eta, inboard treatment, station noise, the canonical fraction]:**
* **S(0.6 R) +0.3175 and P_rest +0.309 (T101)**: M4 is sufficient (all of it and more: 1.2 - 1.8x); the shell blade's own measured lever law carries 72 - 77 % (T102, +0.23 .. +0.24 deg); the M4-computed amount exceeds what the shell blade shows by 1.6 - 2.4x, **the excess is not explained** (opposing terms of the blade that the canonical box lacks: prebend / twist / layup variation / the preload difference shell-minus-BeamDyn of -0.07 .. +0.05 deg; none tested here).
* **W1's linear term +0.267 deg (box read)**: 1.5 - 2.1x (M4 computed) or 0.86 - 0.90 (the measured lever law): the term is of the size of the whole linear term, as T102 said, now with an arbiter for the mechanism.
* **D3 [D, T96's gain 1.64 pp per deg at W1, +-0.06 pp]**: +0.38 .. +0.39 pp (measured shell lever law) to +0.64 .. +0.93 pp (M4 computed) of D3's +2.025 pp, i.e. 19 - 46 %, at W1 only; **D3 as a number is not reduced** (nothing is run in AeroDyn's frame, nothing outboard of 0.7 R).

**What this means for the OpenFAST / BeamDyn reference of the twist rows [D, conditional on the blade behaving as the canonical box]:** a beam whose sections are the prismatic 6x6 of SONATA (BeamDyn in OpenFAST) has no bending-moment-dependent shear-torsion term. If the blade's taper acts as the arbiter shows for the canonical box, the reference twist rows (W1 - W3, D3's twist channel) lack a term of roughly +0.2 .. +0.6 deg at 0.6 R (growing outboard) that the 3D structure has; part of the shell-minus-reference gap in those rows is then a limit of the reference, not a defect of ours and not a nonlinearity. **Not shown for the real blade** (no 3D arbiter of the blade itself; the canonical box is homothetic, isotropic, single-cell, untwisted, straight): the correction cannot be applied to the reference numbers as a number, only bracketed.

## 6. Misses, deviations, limits, NOT SHOWN

* Misses / unexpected: the twin zero varies by +-0.01 m between windows (estimator), the pre-set expectation was a flat twin; the shift is reproduced at 0.77 - 0.98 of M4, not 1 (the pre-set band allows it); the M2 moment ratio is 0.88 - 0.91 (inside [0.70, 1.30]); level Z of M1 is 31 % off the closed form in the twin (coarse shell distortion) and overshoots the moment ratio 1.4x: a non-verdict level; the blade's M4 overshoots S by 1.2 - 2.6x.
* Deviations: **solid level C NOT RUN** (by the addendum-1 rule; the verdict rests on the A - B change 0.013); shell sensitivity with the T100 in-plane-rigid groups (named in the README) NOT RUN; an extra level Z (addendum 2); BeamDyn not run (stated in the README); the first `sbatch` of job 1 was refused (AssocMaxSubmitJobLimit, other jobs of the account) and resubmitted unchanged as 11796402; test expectations of mine fixed test-first: the sign of the tip rotation under a +y force (it is -x_hat per unit lever), an index offset (ccx node id = index + 1), the slope-per-force expectation in the shell twin test.
* Limits: one geometry (homothetic taper 2:1, isotropic, E = 70 GPa, t / a 0.05 - 0.15), the solid at two (three) meshes with the wall resolved by 2 - 4 elements, the rigid-tip load introduction, windows 3 m long; the blade application uses wall networks of the thin-wall idealisation (the T100 / T99 thick-cap difference of 0.03 - 0.04 m applies), element layouts matched by index between stations (noise at eta 0.25 - 0.35: tau_h -0.002 / -0.0088 / -0.0026), a frame of production moments from the strip forces only (no strip couples, no prebend lever), GJ of the 0R table.
* **NOT SHOWN**: that the blade's lever law equals M4 on its non-homothetic sections (the shell blade shows 0.45x of the computed M4 twist); a 3D solid of the IEA blade (the real arbiter of the blade); the effect of twist, prebend, cone and layup thinning on the taper term; the preload (tension) analogue of the taper term; multi-cell sections; solid level C; BeamDyn run on the tapered box (the closed form equals its 6x6 equation).
* Scratch outside the worktree, not removed: `$SCRATCH/l5_twoway/t105/` (ccx decks and frd, 10 runs), `$SCRATCH/tmp/t105/`, `$SCRATCH/l5_twoway/t105_src/` (downloaded PDFs / HTML pages, untrusted, only `217159.pdf` opened with pypdf; the rest unopened).

## 7. Checks (`<command>: <observed result>`)

* `scripts/aeroenv.sh python -m pytest tools/tests/test_l5tw_t105_core.py tools/tests/test_l5tw_t105_shell.py tools/tests/test_l5tw_t105_solid.py tools/tests/test_l5tw_t105_blade.py -q -p no:cacheprovider`: 22 passed (`tests_final.out`); RED first: `tests_red_core.out`, `tests_red_shell.out`, `tests_red_solid.out`, `tests_red_blade.out` (module absent); GREEN `tests_green_shell.out`, `tests_green_all.out`.
* `scripts/aeroenv.sh ruff check tools/l5tw_t105_*.py tools/tests/test_l5tw_t105_*.py`: All checks passed (`ruff_final.out`).
* Job 11796402 (`sbatch --partition=sequana_cpu_dev --ntasks=24 --time=00:19:00 scripts/slurm/l5_t105_job1.sbatch`): COMPLETED 0:0, 00:10:37, 10 runs rc 0. Job 11796418 (`--ntasks=8`, job2): COMPLETED 0:0, 00:00:16, 4 runs rc 0.
* `scripts/aeroenv.sh python tools/l5tw_t105_report.py`: rc 0, verdict SHELL RIGHT (`report.json`, `report.out`). `IEA15_DECK_DIR=<deck> scripts/aeroenv.sh python tools/l5tw_t105_blade_run.py`: rc 0, 78 s (`blade.json`, `blade_run.out`). `sha256sum -c preset_sha256.txt addendum1_sha256.txt addendum2_sha256.txt`: OK.

## 8. Files

`README.md`, `README_addendum{1,2}.md`, `*_sha256.txt`, `*_time.txt`, `sources_tried.txt`, `shell_{Z,A,B,C}_{taper,twin}.json`, `solid_{Z,A,B}_{taper,twin}.json`, `report.json`, `report.out`, `blade.json`, `blade_run.out`, `job-*.out`, `sacct_job{1,2}.out`, `jobid_job{1,2}.txt`, `tests_*.out`, `ruff_final.out`, `RESULT.md`, `log_entry_proposed.md`; `tools/l5tw_t105_{core,shell,solid,run,report,blade,blade_run}.py`, `tools/tests/test_l5tw_t105_{core,shell,solid,blade}.py`, `scripts/slurm/l5_t105_job{1,2}.sbatch`.
