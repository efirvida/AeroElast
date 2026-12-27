# L5 T138 RESULT (2026-12-27): provenance of the OpenFAST reference of the closing table (style 0R)

Spec: `odd/tasks/l5-two-way.md` T138 (S30 S31; findings L320 (b1), L321). HEAD `70cc8fce`, branch
`feat/windio2-support`. Investigation and documentation. **No number of the closure is changed**: no
table, reference, band, tolerance, anchor, registry, store row, tool, test or source file was edited.
Edited: this directory, `docs/validation_l5_two_way.md` (section 4.9 and a new 4.10),
`cases/l5_twoway_rated/openfast_deck_manifest.json` (section 2). Nothing committed.

Tags: **[M]** measured by this task; **[S]** stored product of an earlier unit, re-read here;
**[D]** arithmetic on [M] / [S].

| script (this directory) | what | output |
|---|---|---|
| `yaml_diff.py` | key path by key path diff of the two yamls; polyline distances per airfoil | `yaml_diff.json` |
| `sixbysix_RC.py` | SONATA 6x6 of the resampled yaml (R) over the official yaml (C), stored T92 tables | `sixbysix_RC.json`, `.md` |
| `t138_dp.sbatch` | the DT 0.01 rung of the 0R ladder on the double-precision binary (job 11801732) | `job-t138_dp-11801732.out` |
| `sp_dp.py` | sp minus dp with the reader of the closing table; stored T44 twins | `sp_dp.json`, `.md` |
| `manifest_fix.py` | the manifest correction, guarded | the manifest |

Commands (repo root): `scripts/aeroenv.sh python logs/l5_twoway/t138/yaml_diff.py`;
`scripts/aeroenv.sh python logs/l5_twoway/t138/sixbysix_RC.py`;
`sbatch --partition=sequana_cpu_dev --job-name=t138_dp logs/l5_twoway/t138/t138_dp.sbatch`;
`scripts/aeroenv.sh env SCRATCH=$SCRATCH python logs/l5_twoway/t138/sp_dp.py`;
`SCRATCH=$SCRATCH python3 logs/l5_twoway/t138/manifest_fix.py`.

## 1. The 0R blade was built from a resampled-airfoil yaml

### 1.1 What differs between the two yamls [M, `yaml_diff.json`]

Official `tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml` (sha256 `af51499e...0978`) against
`logs/l5_twoway/t92/reference_inputs/IEA-15-240-RWT_resampled.yaml` (sha256 `5f92514a...9324d`, equal
to `$SCRATCH/l5_twoway/t90/IEA-15-240-RWT_resampled.yaml`), both loaded with `yaml.safe_load` and
walked key path by key path:

* 11 526 leaves compared equal; **16 differences, all of them the lengths of
  `airfoils[0..7].coordinates.x` / `.y`** (the 8 master airfoils). No difference outside
  `airfoils[*].coordinates`: `components` (chord, twist, reference axis, layup, webs), `materials`,
  `assembly`, `control`, and every other key of each airfoil (`rthick`, polars, aerodynamic centre)
  are equal.
* The outlines are the same shapes. Distance between the two polylines, in chord fractions:

| airfoil | points official -> resampled | LE index | official points to resampled polyline | resampled points to official polyline | max thickness official -> resampled |
|---|---|---|---|---|---|
| circular | 101 -> 201 | 50 -> 100 | 1.1e-6 | 2.7e-4 | 1.00000 -> 1.00000 |
| SNL-FFA-W3-500 | 200 -> 201 | 100 -> 100 | 1.2e-4 | 3.2e-4 | 0.49859 -> 0.49865 |
| FFA-W3-211 | 200 -> 201 | 100 -> 100 | 1.1e-4 | 4.7e-5 | 0.21100 -> 0.21102 |
| FFA-W3-241 | 200 -> 201 | 100 -> 100 | 1.4e-4 | 5.6e-5 | 0.24103 -> 0.24107 |
| FFA-W3-270blend | 257 -> 201 | 129 -> 100 | 8.3e-5 | 2.1e-4 | 0.26995 -> 0.26989 |
| FFA-W3-301 | 200 -> 201 | 100 -> 100 | 8.3e-5 | 5.9e-5 | 0.30095 -> 0.30099 |
| FFA-W3-330blend | 257 -> 201 | 129 -> 100 | 8.0e-5 | 8.5e-5 | 0.33088 -> 0.33087 |
| FFA-W3-360 | 200 -> 201 | 100 -> 100 | 1.0e-4 | 6.5e-5 | 0.36054 -> 0.36057 |

  Largest distance 3.2e-4 chord (the sag of a straight segment on the coarser list); thickness change
  at most 2.2e-4 relative. `logs/l5_twoway/t90/arith_b/derive.out` [S] gives 3.9e-5 / 1.4e-4 for the
  same lists measured against the cubic spline instead of the polyline. What changes is the
  parametrisation: 201 points, LE at index 100, cosine chordwise spacing on each side.

### 1.2 Why it was resampled [S, `logs/l5_twoway/t90/README_b.md`, `RESULT_b.md`; T92 `README.md`]

SONATA blends two master airfoils point by point, **by index**. Two of the official masters have 257
points with the LE at index 129 and the others 200 with the LE at 100 (`circular`: 101 / 50), so
between such a pair the blend pairs points at different chordwise positions and the blended outline
comes out thinner than the yaml's `rthick`. T90b measured it on SONATA's own outline (job 11795945,
SONATA c067e7a, `cutoff_style` 0, mesh 400): outline t/c over `rthick` 0.9966 / 0.957 / 0.947 / 0.948
at eta 0.25 / 0.40 / 0.50 / 0.60 with the official yaml, 1.0035 / 1.0008 / 0.9993 / 1.0012 with the
resampled one. Our shell follows `rthick` (shell over the thin-wall integral EI_flap 0.987 / 0.998 /
0.998 / 1.001, `t90/RESULT.md` section 0 item 4), so the official yaml fed to SONATA gave a beam
reference of a thinner blade than the one the shell models. With a common parametrisation SONATA's
`normalize_points` is the identity and the blend pairs points by chordwise position.
`tools/sonata_*` do not mention it; the derivation is `tools/l5tw_t90_blend.py::derive_yaml`, run by
`logs/l5_twoway/t90/arith_b/derive.py`.

### 1.3 What it does to the 6x6 [M on stored tables, `sixbysix_RC.md`]

Both tables exist and come from ONE job (T92 11795978): `logs/l5_twoway/t92/products/sonata_style0_R.json`
(resampled) and `sonata_style0_C.json` (official; C reproduces T84's stored style-0 stations, T92 gate
CT). Same SONATA c067e7a / ANBA4 9204862, `cutoff_style` 0, mesh 400, 26 deck stations, **one build per
station, no replicate, no SONATA mesh-convergence statement** (T2: style-0 EI_edge moves +1.4 % / +2.0 %
between meshes 300 / 400 / 500 at eta 0.45 - 0.50). R over C:

| span (stations) | EI_flap | EI_edge | GJ | EA | mass | shear centre, chordwise (c) | shear centre, thickness (c) |
|---|---|---|---|---|---|---|---|
| root 0 - 0.20 (10) | 0.977 .. 1.000, mean 0.995 | 0.976 .. 1.016, mean 1.003 | 1.000 .. 1.003 | 0.997 .. 1.000 | 0.996 .. 1.000 | -0.0001 .. +0.0108 | -0.0001 .. +0.0011 |
| 0.25 - 0.60 (8) | **1.016 .. 1.139, mean 1.084** | 1.002 .. 1.007, mean 1.004 | **1.014 .. 1.092, mean 1.056** | 1.001 .. 1.008 | 1.002 .. 1.011 | **-0.0067 .. -0.0015**, mean -0.0043 | -0.0013 .. -0.0002 |
| 0.65 - 1.0 (8) | 1.0000 | 0.9998 .. 1.0003 | 0.9998 .. 1.0008 | 1.0000 .. 1.0001 | 0.9999 .. 1.0008 | within 0.0003 | within 0.00002 |

Largest single values: EI_flap +13.9 % (eta 0.60), +13.8 % (0.50); GJ +9.2 % (0.50); in the root span
EI_flap -2.3 % and the chordwise shear centre +0.0108 c at eta 0.10, EI_edge -2.4 % at eta 0.20. The
mass centre moves by at most 0.0054 c, the tension centre by 0.0054 c. Per station: `sixbysix_RC.md`.
Index convention checked against T92 `RESULT.md` section 4 (its EI_flap ratio 1.1378 at 0.50 against
the T84 table is this script's K[4,4] ratio against C).

### 1.4 What it does to the rows [S, `logs/l5_twoway/t92/RESULT.md` section 0, `closing_table.json`]

Reference built on the official yaml (style 0) -> on the resampled one (style 0R), our N20 run of the
time (11790528): F1 -0.22 % -> +3.76 %; E1 -3.43 % -> -0.61 %; D1 / D2 / D3 nodal gaps -0.4221 ->
-0.4942, -0.4214 -> -0.4935, +1.2002 -> +1.2693 pp; W1 / W2 / W3 -58.00 -> -59.36, -13.04 -> -14.35,
+13.95 -> +12.27 %; R1 - R3 unchanged to 0.001 pp. No row changed class (0 of 14). The q0 values:
F1 14.1509 -> 13.6076 m (-3.84 %), E1 -1.47604 -> -1.4343 m, P1 15.2624 -> 15.2738 MW.

### 1.5 Conclusion

The resampling is **a change of the discretisation of the input, not of the blade**: the yaml differs
in the point lists of the eight airfoil outlines only, and those describe the same curves to 3.2e-4
chord. It is NOT a small change of the reference, because SONATA is sensitive to exactly that
discretisation: through the official point lists SONATA builds sections up to 5 % thinner than the
yaml's `rthick` between masters of unequal point count, and the resampled lists remove that. Size on
the table: EI_flap +1.6 .. +13.9 % and GJ +1.4 .. +9.2 % at 0.25 - 0.60 R, shear centre up to 0.0067 c
there (0.0108 c at eta 0.10), nothing outboard of 0.65 R. Size on the rows: F1 moves by 3.98 pp.
The 0R blade is therefore the reference of the blade the yaml describes; the official-yaml build is
kept beside it as style 0.

NOT SHOWN: the cause of the root-span differences (eta 0.03 - 0.20, up to 2.4 %; the `circular` 101
-> SNL-FFA-W3-500 200-point blend is the candidate, not measured); a replicate or a SONATA mesh
convergence of either table; that 201 points is itself converged (one resampling density was built).

## 2. `UA_Mod`

The switch is `UA_Mod` in the AeroDyn v5 primary input (`AeroDyn15.dat`, "Unsteady Aero Model
Switch"; the v4 name `AFAeroMod` does not occur in these decks).

### 2.1 What the decks really use [M, read on 2026-12-27 with `grep` and `sha256sum`]

| decks | n | `UA_Mod` | `AeroDyn15.dat` sha256 | binary (`run.log`) |
|---|---|---|---|---|
| `$SCRATCH/l5_twoway/t92/runs/{flex,rig}_dt{010,005,0025,00125}` (the 0R ladders) and `ctl_flex_dt010` | 9 | **3** | `0a4aeb81...6260`, one file in all nine | single |
| `$SCRATCH/l5_twoway/t44/ref_dt{010,005,0025,00125}/{flex,rigid}` (the q0 decks 0R copies) | 8 | **3** | the same | single |
| `t44/ref_loose005`, `ref_loose010` (`flex`, `rigid`) | 4 | 3 | not hashed | single |
| `t44/ua3_rep/{r0,r2}` (rigid twins, repeat) | 2 | 3 | - | single |
| `t44/ua0/{r0,r1,r2,s_flap}` (rigid twins, the T44 experiment) | 4 | 0 | - | single |
| `t44/ua0_dp/{r0,r2}` (the same, control) | 2 | 0 | - | double |

**The closing table used `UA_Mod 3`**: its reference column `q0.style0R` is the Richardson value of
the eight `t92/runs` ladder decks. Every one of the 17 reference decks also has the same
`BeamDyn.dat` (`72725a0f`) and `ElastoDyn.dat` (`8e568510`); `run.fst` differs by rung (`DT`) and the
blade file by flavour (0R flexible `a965e7a9`, 0R rigid `8657df25`).

### 2.2 Why the manifest said 0 [M, `git log`]

* `9e27d312` (2026-11-16, "step-5 OpenFAST flex/rigid deck generator ... (prepared, not run)") added
  `tools/l5_twoway_openfast_deck.py` with `"UA_Mod": "0"` (sha256 `82b531fa...`) AND the manifest of
  the decks it had generated. It is the only commit of the manifest.
* `68ed452e` (same day, "OpenFAST decks use UA_Mod 3, quasi-steady aero made the flex deck
  self-excite") changed the generator (sha256 `0bce1e0a...`, the present one). The decks were
  regenerated: `$SCRATCH/l5_twoway/openfast/manifest.json` (mtime 2026-11-16 12:58) carries
  generator `0bce1e0a...`, `UA_Mod 3` and `AeroDyn15.dat` `0a4aeb81...` = the file in every
  reference deck. The committed copy was not refreshed.
* The two manifests differ in exactly four leaves: `generator_sha256`, `options.aerodyn_overrides.UA_Mod`,
  `generated.flex/AeroDyn15.dat`, `generated.rigid/AeroDyn15.dat`.

So the committed manifest described a real but superseded deck (the first, UA 0 generation), which no
reference run of the closing table used; `cases/l5_twoway_rated/README.md:16` calls the file "copy of
the generated OpenFAST deck manifest", which it had stopped being.

### 2.3 The correction (`manifest_fix.py`)

The four leaves now carry the values of the regenerated manifest; the old values are kept under
`superseded_first_generation_2026-11-16` with the date, the commits and the reason; a
`reference_decks_note_2026-12-27` says how the reference decks differ from the generator's output
(`run.fst`: the rung's `DT` and `OutFmt "ES14.6E3"` instead of `"ES10.3E2"`; the blade file). No code
or test reads this file (`grep openfast_deck_manifest`: documents only). The script refuses to run
unless the two manifests differ in exactly those four leaves.

### 2.4 What UA 0 against 3 does at steady rated inflow [S, `logs/l5_twoway/t44/means.json`, `README.md`]

Only rigid-structure twins exist with UA 0 (BeamDyn x1e3; `r0` undeformed, `r2` with the mean deformed
geometry imposed), single-precision binary, 60 s, last revolution:

| quantity | UA 0 minus UA 3 |
|---|---|
| rigid thrust (r0) | -0.0073 % |
| rigid torque = power (r0) | -0.046 % |
| deformed-twin thrust / power (r2) | -0.0062 % / -0.043 % |
| the delta r2 against r0, thrust / power | +0.0010 / +0.0026 pp |
| T44's gap ours minus AeroDyn, thrust / power | -0.0010 / -0.0026 pp (classified INVARIANT, band 0.2 pp) |

A FLEXIBLE deck with UA 0 is not a usable reference: the generator comment
(`tools/l5_twoway_openfast_deck.py:66-68`) records a self-excited 3.6 Hz torsion-flap mode (power 7.4
+- 6.0 MW). NOT SHOWN: the effect of UA 0 on the flexible rows (P, D, F1, E1, W) of the 0R deck.

## 3. Single precision

### 3.1 The stored control [S, `logs/l5_twoway/t44/means.json`]

`t44/ua0_dp` against its twin `t44/ua0` (rigid twins, UA 0): sp minus dp is +1.65e-5 (thrust) and
+4.26e-5 (torque, power) relative on `r0`, +1.45e-5 / +3.2e-5 on `r2`; on the delta r2 against r0
-0.0002 pp (thrust) and -0.0010 pp (power). It has no flexible blade, so it says nothing on the tip
and twist rows.

### 3.2 The reference deck itself, DT 0.01 [M, job 11801732]

Job 11801732 (`sequana_cpu_dev`, `--ntasks=2`, COMPLETED 0:0, 00:03:32, `sdumont6279`): byte copies
(`sha256sum -c`: OK for the five files of each) of `t92/runs/flex_dt010/flex` and `rig_dt010/rigid`,
run with `$SCRATCH/openfast-5.0.0-dp/bin/openfast` (md5 `eab3cab5...`, "Precision: double", both
"terminated normally"), in `$SCRATCH/tmp/l5_t138/dp`. Read with the reader of the closing table
(`l5tw_t84_of.read_runs`); the stored sp runs re-read here equal `t92/reads.json` to 0.0. Last
revolution (794 samples):

| row | sp | dp | sp - dp | relative | stored unc of q0 | abs(sp - dp) / unc |
|---|---|---|---|---|---|---|
| P1 power, MW | 15.31292 | 15.31251 | +4.06e-4 | +2.7e-5 | 2.03e-5 | 20 |
| P2 torque, MN m | 19.34227 | 19.34176 | +5.13e-4 | +2.7e-5 | 2.52e-5 | 20 |
| P3 thrust, MN | 2.176976 | 2.176954 | +2.2e-5 | +1.0e-5 | 1.76e-6 | 12 |
| F1 tip flap, m | 13.63315 | 13.63287 | +2.8e-4 | +2.0e-5 | 6.07e-4 | 0.46 |
| E1 tip edge, m | -1.438579 | -1.438143 | -4.4e-4 | -3.0e-4 | 1.93e-4 | 2.3 |
| W1 twist 0.6 R, deg | -0.971215 | -0.971095 | -1.2e-4 | -1.2e-4 | 3.70e-5 | 3.2 |
| W2 twist 0.8 R, deg | -2.553629 | -2.553429 | -2.0e-4 | -7.8e-5 | 6.94e-5 | 2.9 |
| W3 twist 0.95 R, deg | -3.850957 | -3.850716 | -2.4e-4 | -6.3e-5 | 2.50e-4 | 0.96 |
| R1 rigid power, MW | 15.73701 | 15.73636 | +6.5e-4 | +4.2e-5 | 1.71e-4 | 3.8 |
| R2 rigid torque, MN m | 19.87796 | 19.87714 | +8.3e-4 | +4.2e-5 | 2.15e-4 | 3.8 |
| R3 rigid thrust, MN | 2.475906 | 2.475865 | +4.1e-5 | +1.7e-5 | 2.93e-6 | 14 |
| D1 = D2, % of rigid | -2.694903 | -2.693440 | -0.00146 pp | | 0.00108 pp | 1.35 |
| D3, % of rigid | -12.07355 | -12.07298 | -0.00057 pp | | 0.000036 pp | 16 |

Reading:
* Against the judging scales the precision of the binary is negligible: at most 4.2e-5 relative on an
  integral row and 3.0e-4 on a tip or twist row against 5 % bands; 0.0015 pp on a delta row against
  the 0.2 pp resolution and gaps of 0.49 and 1.27 pp. No class can depend on it.
* Against the STORED uncertainties it is not negligible: sp minus dp exceeds `unc.style0R` of
  `closing_table.json` in 11 of these 13 rows (up to 20 times). That uncertainty is the difference of
  two successive Richardson estimates; it does not contain the precision of the binary.
* The sp run is also the noisier one: last-revolution relative std of the flexible power 0.048 % (sp)
  against 0.018 % (dp), drift last against previous revolution 3.8e-4 % against 1.3e-4 %.

NOT SHOWN: sp minus dp on q0 itself (one rung of four was run in dp; the D rows at DT 0.01 are
-2.69 / -12.07 %, far from q0 -3.84 / -12.43 %, so the DT 0.01 values are not the closing-table
values, only the sp-dp difference at that rung is the result); a pure precision effect: the two
binaries also differ in compiler and build (sp: GCC 15.3.0, built Sep 19 2026, conda env; dp: GCC
14.2.0, built Oct 27 2026, `run.log` headers), so "sp minus dp" is the difference of the two builds.

## 4. The Zhou values

Citation: Zhou, Shen, Ma, Ouyang, Du, "Unsteady aeroelastic performance of the 15 MW floating offshore
wind turbine under surge condition", *Energy* 336 (2025) 138488, doi:10.1016/j.energy.2025.138488
(the DOI as recorded in `tests/IEA15MW/frontiersin_2025_yaw_cases.yaml:39`; 26 pages). The PDF is held
outside git (`.sources/papers/`, ignored by `.gitignore:62`) and is not added. Read from the PDF text
in L98 (2026-12-11), re-stated in `logs/l5_twoway/t71/README.md:48` and L190; constants in
`tests/validation/blade/test_blade_rated_twist.py:76-84`.

**Every value used is a printed table value; none was digitised from a figure.**

| value used | where in the paper | read | used in |
|---|---|---|---|
| rigid thrust 2.53 MN | Table 6 (p11), fixed condition, rigid blade | table | Z1 |
| rigid power 16.11 MW | Table 6, fixed, rigid | table | Z2 |
| flexible thrust 2.20 MN | Table 6, fixed, flexible | table | Z3 |
| flexible power 14.76 MW | Table 6, fixed, flexible | table | Z4 |
| thrust reduction -13.0435 % | computed from the two Table 6 values (the table prints 13.04 %) | arithmetic on table values | Z5 |
| power reduction -8.3799 % | computed from the two Table 6 values (the table prints 8.38 %) | arithmetic on table values | Z6 |
| tip flap 13.86 m | Table 4 (p10), mean tip deflections at rated, row "Present" | table | Z7 |
| tip edge -1.22 m | Table 4, "Present" | table | Z8 |
| tip torsion -3.60 deg | Table 4, "Present" | table | Z9 |
| 14.10 m, -1.27 m, -3.77 deg | Table 4, row "ALM-GEBT" (the paper's Ref. [67], Chuang et al., J Mar Sci Eng 13(1):116, 2025; not held) | table | the "spread of the two codes" reading of Z7 - Z9 (0.24 m, 0.05 m, 0.17 deg) |

Not used as numbers: the surge columns of Table 6 (16.67 / 14.61 MW, 2.53 / 2.16 MN). Sign
conventions (p12, Fig. 19, text and caption, not digitised): flap + downstream, edge + toward the
trailing edge, torsion + toward stall. Configuration read from the text (p8): 10.59 m/s, 7.55 rpm,
cone and tilt zero; gravity on in the flexible case (p12). NOT STATED in the paper (L98 (6),
`t71/README.md:77-78`): blade pitch, prebend / presweep, the blade data version, the torsion station,
the averaging window. NOT SHOWN here: the values were not re-read from the PDF by this task (the
record of L98 is taken).

## 5. Root-search failures of the reference runs

The five KEEP runs with no `bem_fsi_results/bem_root_failures.csv` (confirmed absent on 2026-12-27):
T64 `n20_sv_tight60_t64_kgu_false-11790528`, T32 `n20_zhou00_grav_kgu_false-11782182`, T68
`...-11791379`, `-11791380`, `-11791401`. T64 is the health reference of T126 / T129 / T135
(`l5tw_t126_read.REF_RUN`), T64 and T32 those of T131 (`l5tw_t131_read.REFS`).

| reader | what it takes from the REFERENCE run | root-failure check on the reference |
|---|---|---|
| `tools/l5tw_t61_health.py` | `H58.one(a.ref)`: iteration statistics (mean, converged count), the growth value (information), the per-window csv for the difference table | **none**: `root_failure_check(a.run, ...)` is called on the new run only (`:131`); `verdict_not_worse` receives the new run's count |
| `tools/l5tw_t129_read.py` (`:408-416`) | passes `R126.REF_RUN` to `H61.main` and to `t22/health.py` (no root logic there) | none: `T107.root_failure_status(run)` on the new run |
| `tools/l5tw_t131_read.py` (`:632`, gate `:671`) | one H61 / T22 verdict per reference in `REFS` | none: one `root_failure_status(run)`, the gate "bem_root_failures.csv present and observable" is on the new run |
| `tools/l5tw_t135_read.py` (`:774-782`) | as T129 | none |

Answers:
* **The reference's root-failure state enters no verdict.** A reference with failures, without
  failures or without a file gives the same verdict; the reference contributes only its iteration
  statistics and converged-window count (the "not worse than" ratio).
* **"Unknown" is reported as such only for the run under test** (`l5tw_t107_read.root_failure_status`:
  no file -> "unknown (no file)", and the T129 / T131 / T135 gate fails on it). For the reference
  nothing is reported at all: not "unknown", and not zero either. The stored products confirm it
  (`logs/l5_twoway/t126/*/health_t61.json`, `t131/zhou_n20/health_t61_*.json`: one `root_search`
  block, the new run's, status "recorded"; no root key under `ref`).
* Consequence, stated and not fixed: "health PASS against 11790528" means "iterates no worse than a
  run whose own root-search failures were never recorded". The mean-iteration ratio could in
  principle be flattered by a reference that itself iterated through failures. NOT SHOWN either way.
  T64 also supplied "ours" in the T92 closing table; the T128 closing table reads the T126 runs,
  which have the file.

## 6. FINDINGS (defects and inconsistencies met, however small; none fixed outside the edit surface)

1. **Wrong provenance string in the tracked 0R table.** `logs/l5_twoway/t92/products/sonata_style0_R.json`
   and `sonata_style0_R_sym.json` say `provenance`: "... on tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
   although they were built on the resampled yaml (`t92/sonata/R/status.json` and every
   `eta_*/cache_stamp.json`: sha256 `5f92514a...`). The string is hard-coded in
   `tools/l5tw_t84_gate.py:82`. The numbers are R's; only the label is wrong.
2. **The committed deck manifest was stale from the day it was committed** (section 2.2): corrected.
   Its `deck_root` `/scratch/leahk/eduardo.donestevez/ofruns/OpenFAST` no longer exists, so its 109
   `sources` hashes cannot be checked against the originals; the tracked copy
   `logs/l5_twoway/t92/reference_inputs/common` matches 108 of them, and its `InflowFile.dat` is the
   GENERATED one (`1e791d5d...`, the manifest's `generated.common/...`), as expected.
3. **The reference decks are not the generator's output**: `run.fst` was edited after generation
   (`OutFmt "ES14.6E3"`, and `DT` per rung) and the blade file replaced twice (SONATA style 2 in T3,
   0R in T92). No manifest recorded that until the note added today.
4. **The stored uncertainty of q0 is smaller than the precision effect of the binary** in 11 of 13
   rows (section 3.2). It moves no class; it does mean `unc.style0R` is not an error bar of the
   reference.
5. **The sp and dp binaries are different builds** (GCC 15.3.0 Sep 19 against GCC 14.2.0 Oct 27), so
   neither the stored V4 control of T44 nor section 3.2 isolates precision from compiler.
6. **The time step is the reference's largest numerical dependence, by two to three orders over
   precision and UA** [S, `t92/reads.json`]: rigid power 15.7370 / 15.8105 / 15.8473 / 15.8658 MW at DT
   0.01 / 0.005 / 0.0025 / 0.00125 s and q0 15.8842 (+0.94 % from DT 0.01, first order, the finest
   rung still 0.12 % below q0); D1 -2.69 / -3.27 / -3.56 / -3.70 % and q0 -3.84 %. The extrapolation
   beyond the finest rung, 0.14 pp, is not small beside the D1 gap of -0.49 pp. The ladder and its
   order are declared in the record (section 4.9: "first-order"); why a rigid rotor in steady inflow
   depends on DT at first order was not looked for by this task.
7. **Root-span changes of the 0R table** (eta 0.03 - 0.20: EI_flap -2.3 %, EI_edge +1.6 % / -2.4 %,
   shear centre +0.0108 c) lie outside the 0.25 - 0.65 band T92 predicted and discussed; they are in
   T92's table but have no stated cause.
8. **The health readers are silent about the reference run's root-search failures** (section 5): not
   wrong in any verdict, but a reader of "health PASS against <run>" is not told the reference's own
   state is unknown.
9. `cases/l5_twoway_rated/README.md:16` ("copy of the generated OpenFAST deck manifest") was untrue
   between 2026-11-16 and today; true again with section 2.3 (the file is outside this task's edit
   surface and needs no change).
10. `logs/` is git-ignored: `logs/l5_twoway/t138/` needs `git add -f` to be tracked.
11. In `docs/validation_l5_two_way.md` section 4.9 the sentence that the AeroDyn settings are "not
    recorded in the repository" is replaced: they are now recorded by the corrected manifest
    (`UA_Mod`, the override table and the sha256 of `AeroDyn15.dat`) and by section 2.1 here.

## 7. NOT SHOWN

* Item 1: cause of the root-span differences; replicate / mesh convergence of the SONATA tables; that
  the 201-point resampling is itself converged.
* Item 2: UA 0 against 3 on the flexible rows (a flexible UA 0 deck self-excites).
* Item 3: sp minus dp on the Richardson value q0 (three more rungs, flexible and rigid, about 30 min
  of `sequana_cpu` with `t138_dp.sbatch` extended); precision separated from compiler.
* Item 4: the Zhou values were not re-read from the PDF by this task.
* Root failures: whether the five runs without a file had failures.

## 8. State

Items 1 - 4 and the root-failure question are done. Changed files: `logs/l5_twoway/t138/**`,
`docs/validation_l5_two_way.md`, `cases/l5_twoway_rated/openfast_deck_manifest.json`. Scratch left by
this task: `$SCRATCH/tmp/l5_t138/dp` (two dp runs, 2 x 129 MB `run.out`), `$SCRATCH/tmp/l5_t138/job-11801732`.
Verification: none of the edited files is read by code or tests, so no test run was needed or made.
