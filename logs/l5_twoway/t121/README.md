# L5 T121 PRE-SET (odd/tasks/l5-two-way.md T121, user decision L256; S6): spanwise points beyond c / 30, OUT OF THE QUALITY GATE, information only

Written 2026-12-24 AFTER step 1 of this unit (mesh only: `locate.json`, no load, no solve) and BEFORE any load-mapping number, displacement field, backward error or twist of this unit. Its sha256 is in `preset_sha256.txt`, the time in `preset_time.txt`; the job and the driver refuse to run on a mismatch. Never edited afterwards: a change is `README_addendumN.md` with its own hash.

**Question:** does the spanwise trend of the static twist increment continue or settle beyond c / 30 at fixed strip loads, and are the reads near the offending elements affected?

**Status of every number of N20_S35, N20_S40, N30_S35, N30_S40: OUT-OF-GATE.** The final quality gate rejects these meshes. They are never a verdict of record, never a production mesh, and T119's verdicts do not change whatever comes out. The gate, the mesher, `src/`, bands, defaults, anchors, registries, T119's files and `odd/tasks/l5-two-way.md` are not changed.

## 1. What has been seen (NOT BLIND)

* All of T119: its RESULT, tables, stored products (seven gate-passing meshes) and the scan of these four meshes. In particular the S30 values and hence the bands of section 5, and that the N20 spanwise family is non-monotone at 0.8 R (K ring -1.971 / -2.044 / -1.985 / -2.020 deg) and not within the band at 0.95 R.
* Step 1 (section 2). No load on, or solve of, any of the four meshes.
* **Expectations, so that a surprise is visible:** 0.6 R within the band; 0.8 R and 0.95 R ring likely to keep scattering by some hundredths of a degree without a trend; the box read quieter at 0.8 R; the offending elements without influence at the three radii.

## 2. Step 1: where the offending elements are

Source `locate.json` (from the cached raw arrays of T119's scan, mid-surface coordinates, blade axis z before the cone).

| mesh | elements above AR 10 | AR | z (m) | where | strips DIRECT / NEAR |
|---|---|---|---|---|---|
| N20_S35 | 41 (34 at chart q = 1, 7 at q = 0) | 10.2 - 16.0 | 7.156 - 9.601 | skin, the trailing-edge cells | 3, 4 / 1, 2, 5, 6 |
| N20_S40 | 41 (34, 7) | 10.2 - 15.8 | 7.156 - 9.601 | same cells | 3, 4 / 1, 2, 5, 6 |
| N30_S35 | 5 (5, 0) | 10.1 - 12.1 | 9.191 - 9.542 | same line | 4 / 2, 3, 5, 6 |
| N30_S40 | 5 (5, 0) | 10.0 - 11.6 | 9.191 - 9.543 | same line | 4 / 2, 3, 5, 6 |

* They are one continuous column of cells against the trailing-edge line in the root transition: 4.5 - 7 mm wide chordwise and 57 - 75 mm long spanwise; chart width 0.00103 of the section perimeter on all four meshes, against 0.016 (N20_S30) and 0.011 (N30_S30) for the trailing-edge cell at the same heights. So beyond S30 the mesher meshes a narrow trailing-edge strip separately there, and it also puts 36 rows instead of 15 between z 7.1 and 9.65 m. S35 and S40 have the SAME such cells: a difference between S35 and S40 cannot come from their presence.
* Distance from the last offending element to the reads: 59 m (0.6 R), 83 m (0.8 R), 101 m (0.95 R); to the reference section eta 0.25: 19.6 m (3.7 local chords). All three increments are made of CLEAR strips only.
* **Refinement actually realised** (rows counted on the trailing-edge line; chord over mean row spacing within one chord of the read | mean row spacing from eta 0.25 to the read, m):

| mesh | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|
| N20_S30 | 29.9, 0.150 | 30.4, 0.130 | 30.0, 0.114 |
| N20_S35 | 36.4, 0.131 | 34.9, 0.113 | 35.5, 0.099 |
| N20_S40 | 39.3, 0.114 | 42.6, 0.098 | 66.0, 0.069 |
| N30_S30 | 29.9, 0.151 | 30.4, 0.131 | 30.0, 0.114 |
| N30_S35 | 36.4, 0.131 | 35.4, 0.113 | 35.5, 0.099 |
| N30_S40 | 39.3, 0.113 | 40.6, 0.098 | 66.0, 0.070 |

  So at all three reads both levels do refine, on average, both locally and over the segment that the increment integrates (ratio 0.87 and 0.61 - 0.76 of S30's spacing), but not uniformly: at 0.95 R S40 is a c / 66 mesh, and the nominal h = 1 / S is wrong there. T119's remark that S35 does not refine the inboard half came from single-ring samples at z 20 - 80 m. Any observed order printed with nominal h is meaningless here and is not interpreted.

## 3. How the gate is bypassed

`tools/l5tw_t121.py`, `gate_bypassed(expected_ar)`: a context manager that, in the tool's own process and only while the participant is being built, replaces the module attribute `aeroelast.core.mesh.gmsh_blade.final_quality_gate` by a wrapper which calls the original with its own limits and `raise_on_fail=False`, stores the full report with the list of offending elements, and returns. It is narrow: unless the violations are EXACTLY the number of aspect-ratio violations T119's scan recorded for that mesh (41 / 41 / 5 / 5; 0 for the control) and nothing else, the original gate is called and raises. It is restored on exit, also on an error. The mesher's own earlier gate stays active. Nothing under `src/` is edited. Every product (json, npz, load) carries the stamp, the file name contains `OUT-OF-GATE`, and every json has the gate report; every table row is stamped.

## 4. Runs and gates

* **Runs:** the four meshes, unfloored, K and K_eff, T119's common load (the mean strips of `t28/means.npz` through each mesh's own current projector, strips by index: T119 addenda 1, 2), T119's functions imported (`build_context`, `common_load`, `_solve_one`, `twist_summary`, `rotation_stats`, `conserve_gate`). Plus **one control**: N20_S30 (gate-passing) through this driver with the bypass active, K and K_eff.
* **Gates** (T119's tolerances; they can only withhold a mesh's rows, or all rows for the control): **G-subset** the participant's mesh is a vertex subset of the shell mesh (the driver raises); **G-strips** the strip radii equal T119's; **G-store-BE** backward error <= 1e-12; **G-conserve** against T119's stored `load_N30_S30.npz`: force <= 1e-9, moment about the hub <= 1e-3 (relative); **G-report** the stored gate report has exactly the expected aspect violations and nothing else; **G-ctl-T119** the control reproduces T119's stored N20_S30 ring and box strip reads to 1e-9 deg with the same NaN pattern, both operators.
* One smoke (no factorisation) on N20_S35 first; its products go to `smoke/` and are not read. The solves: `scripts/slurm/l5_t121.sbatch`, tool bytes frozen in a snapshot.

## 5. What is reported and what it would mean (fixed now)

* **Sequences**, twist increment from eta 0.25, ring and box, K and K_eff, at 0.6 / 0.8 / 0.95 R and at all 53 strips: N20: S15, S20, S25, S30 (T119's stored runs) + S35, S40 (OUT-OF-GATE); N30: S30 (T119) + S35, S40 (OUT-OF-GATE). Each row with the realised refinement of section 2.
* **Outcome per radius, chordwise size, operator, read** (`outcome`): band = T119's `band` at the stored S30 value (max of 1 % of it and 0.01 deg), S30 of the same N.
  * S35 AND S40 within the band of S30: **no sign of a remaining spanwise trend there at this level**. Not a proof of convergence: the differences between gate-passing levels in T119 also bound it, and the meshes are out of the gate.
  * Either outside: **the spanwise direction is not settled there**. With the pattern ONE-SIGNED (S30 -> S35 and S35 -> S40 the same sign) compatible with a continuing trend; ALTERNATING: scatter that refinement does not remove at this level. Two differences cannot tell a trend from scatter that happens to repeat its sign; the pattern is a description.
  * A read whose strips are flagged (below) is **not attributable** and gets neither label.
* A radius is summarised as "no sign of a remaining trend" for a read only if all four cells (N20, N30; K, K_eff) say so.
* T119's criterion (`verdict`, nominal h) over the extended sequences is printed as INFORMATION beside, never as a verdict; a "CONVERGED" printed there is not one.
* **Locality check.** (a) Flags per strip: DIRECT = the read ring lies inside the height range of the offending elements, NEAR = within one local chord (5.33 - 5.36 m) of it, else CLEAR; an increment takes the worst flag of its two strips and of the two reference strips. (b) For a strip whose ring contains corner nodes of offending elements, the ring read is repeated with those nodes left out of the fit: affected iff it moves by more than 0.01 deg. (c) The root-zone change against S30: the largest |S35 - S30| and |S40 - S30| of the absolute strip rotation over DIRECT + NEAR strips and the change of the rotation at eta 0.25; an effect of the offending elements on the outboard sections is a rigid rotation of everything outboard, which the increment from eta 0.25 removes. (d) S40 - S35 is printed on its own, because both have the same offending cells.
* If S35 / S40 differ from S30 by about as much as T119's levels differ among themselves (0.07 deg at 0.8 R, 0.04 - 0.11 deg at 0.95 R, ring), T119's size of the mesh uncertainty stands; if by clearly more, it was underestimated in the spanwise direction. No other use.
