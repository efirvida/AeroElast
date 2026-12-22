# L5 T90b: does SONATA's own section outline carry the blend thinning, and does a common master parametrisation remove it? (PRE-SET)

Written 2026-12-22 after the acceptance of T90 (commit `d0ea6200`), BEFORE any SONATA number of this task. **This file is the pre-set of T90b. It is never edited afterwards**: the result goes to `RESULT_b.md` (which records the sha256 of this file; the value is in `preset_b_sha256.txt`);
the T90 pre-set `README.md` (sha256 `41755e70...ccc5b`) and its `RESULT.md` stay untouched. Specs S5 S6. Rules of T90 hold: no change to any table, default, anchor, band, tolerance, registry, store row, the official yaml (sha256 `af51499e...0978`) or the feature document; no commit.
Convention: ratio = numerator / denominator; `a` = the T79 thin-wall integral, variant a (stored, `logs/l5_twoway/t79/clt_stations.json`); `S0` = the stored style-0 table (`sonata_style0_base_r1.json`, T2 replicate 1); tags M measured / D derived / G guessed.

## 0. Step 2 of the task: is SONATA's outline already stored? NO, so (A) is a run

Looked for, and not found: any node, outline, mesh, vtk or step file of a SONATA station build under `logs/sonata_style0/{t1..t8}`, `logs/l5_twoway/t84`, `$SCRATCH/tmp/sonata_style0*` (only `anbax_BAR00.txt`, matplotlib font caches, logs and the BeamDyn station files). The stored products of the style-0 build are the 6x6 K and M tables (`t2/products`), per-material cell areas and the layer table (T84 `sonata_areas_style0.json`, T2 `massprobe` / `screen`), none of them a coordinate. Therefore the outline is read by a build.

## 1. What runs (one job, `sequana_cpu_dev`, `--ntasks=1`, `--time=00:19:00`, `scripts/slurm/l5_t90_blend.sbatch`)

T84 records: one station of `tools/l5tw_t84_sonata.py tables` takes 7-14 s (27 stations, 4 min 44 s, job 11793515), one mesh-only station 8-13 s (`areas`, job 11793510, 4 min 03 s for 10 builds). This task needs 4 + 1 + 4 mesh-only builds (outline) and 2 x 4 table builds, about 3-4 min: ONE job (the "eight station builds do not fit" case does not apply).
Environment: `$SCRATCH/conda-envs/sonata` (SONATA c067e7a, ANBA4 9204862), unmodified, as in `scripts/slurm/l5_t84_tables.sbatch`; `TMPDIR=$SCRATCH/tmp/t90/job-<id>`; cwd a scratch directory (`beam_struct_eval` writes `anbax_BAR00.txt` there).

* **(A) the confirmation.** Original yaml, `cutoff_style` 0, mesh 400, at eta 0.25 (control near a master airfoil), 0.40, 0.50, 0.60:
  `tools/l5tw_t90_sonata.py outline` (mesh only; SONATA's own `CBM.BoundaryBSplineLst` outline, `SegmentLst[0].BSplineLst`, the mesh nodes, per-material cell areas, layer table; the style read back with `verify_cutoff_style`) and, for the tables, `tools/l7n_sonata.py <yaml> <new dir> <etas> 400 base --cutoff-style 0`, the adopted T1 driver unchanged.
  One extra mesh-only build, ADDED to the task to test the "style 2" half of the statement: `cutoff_style` 2 at eta 0.50 (outline only; style 2 builds 0.50, not 0.55).
* **(B) the counterpart.** The derived yaml `$SCRATCH/l5_twoway/t90/IEA-15-240-RWT_resampled.yaml` (sha256 `5f92514aea2abb45d115bdb648678576f64f29ff08ea6a43551654499fd9324d`, written by `logs/l5_twoway/t90/arith_b/derive.py` through `tools/l5tw_t90_blend.py::derive_yaml`): every `airfoils[*].coordinates` list (8 masters including `circular`) resampled to **201 points with the LE at index 100** and, on each side, a **cosine chordwise distribution** x = x_LE + (x_TE,side - x_LE)(1 -+ cos(pi k/100))/2, by cubic-spline interpolation of the original outline in arc length; end points of each side kept (an open TE stays open); everything else of the yaml is identical (loaded-object equality, a test). The official yaml is not modified (its sha256 is checked after the job). With equal counts and LE index SONATA's `normalize_points` is the identity and the blend pairs points by chordwise position.
  Maximum outline deviation of each resampled master from its original [D, `derive.out`, in chord units]: new points to the original outline 2.6e-5 .. 3.9e-5; original points to the new polyline 5.8e-5 (circular) .. 1.4e-4 (FFA-W3-241); the largest segment (point spacing) of the originals is 8.6e-3 (the two 257-point blends) .. 3.1e-2, of the resampled ones 1.6e-2 .. 1.9e-2. The deviation is 0.1-1.7 % of the point spacing, i.e. well inside "the level of the point spacing" (the pre-set criterion is: both deviations <= the original point spacing; a test asserts <= 2 x).
  Same build as (A) on the derived yaml at eta 0.25, 0.40, 0.50, 0.60 (outline, areas, tables). Nothing else differs between (A) and (B): same SONATA, `cutoff_style` 0, mesh 400, flags.
* One build per station (no replicate), SONATA mesh 400 only: no mesh-convergence statement is made by this task for either set.

## 2. Predictions, written before the job (arithmetic only: `logs/l5_twoway/t90/arith_b/pre_b.py`, the T90 replica = T79 integral on the SONATA-rule blend, run on the original and on the resampled masters; no SONATA number; output `pre_b.out` / `pre_b.json`)

### 2.1 (A) SONATA's outline (relative thickness of the outer boundary it meshes)

| eta | `rthick` (yaml) | predicted t/c (A) | predicted t/c / rthick | blend of two 200-point masters? |
|---|---|---|---|---|
| 0.25 | 0.3577 | **0.3564** | 0.9965 | master 0.2452 is 200 points: control, deficit < 0.5 % |
| 0.40 | 0.3113 | **0.2980** | 0.9572 | 330blend (257) -> 301 (200) |
| 0.50 | 0.2819 | **0.2669** | 0.9468 | 301 (200) -> 270blend (257) |
| 0.60 | 0.2514 | **0.2384** | 0.9482 | 270blend (257) -> 241 (200) |

Acceptance of the prediction: |t/c (measured) - predicted| <= 0.0015 (0.5 % of rthick at 0.30; the spline through the 200-point list against the list itself). Reading uses the outline (`BoundaryBSplineLst`) as primary and the mesh nodes (`tc_mesh`, bins of 0.004 chord) as the cross-check; the two must agree to 0.004.
**The line that contradicts the blend mechanism (A):** at eta 0.50, measured t/c >= **0.2749** (= 0.975 x rthick: a deficit of at most half the 5 % predicted), or at 0.40 >= 0.3035, or at 0.60 >= 0.2451, or t/c at 0.25 outside rthick +- 1 %. (Any one of the three mid-interval stations above its line contradicts it; the 0.25 line is a control of the read itself.)
Style 2 at 0.50: the blend precedes the layer construction (code reading), so the outline is predicted IDENTICAL to style 0's: |t/c(style 2) - t/c(style 0)| <= 1e-4 at 0.50. Contradicted if it differs by more than 0.001.

### 2.2 (B) the resampled-master build (replica of the SONATA rule on the resampled masters)

| eta | t/c / rthick (B) | EI_flap / a (B): replica, anchored on A's stored residual | EI_edge / a (B) | EA / a (B) | mass / a (B) | GJ_sc(B) / GJ_integral(a) |
|---|---|---|---|---|---|---|
| 0.25 | 1.0034 (t/c 0.3589) | 1.005, **1.008** | **0.917** | 0.994 | 1.000 | 0.999 |
| 0.40 | 1.0008 (0.3115) | 1.001, **1.012** | **0.925** | 1.001 | 1.002 | 1.008 |
| 0.50 | 0.9995 (0.2818) | 1.000, **1.007** | **0.952** | 1.000 | 1.003 | 1.017 |
| 0.60 | 1.0023 (0.2520) | 1.005, **1.008** | **0.925** | 0.998 | 1.000 | 1.026 |

"Anchored" = (stored style 0 / a) x (replica resampled / replica original blend): the stored residual of T90 (+0.3 .. +1.1 %) is carried over; the bold numbers are the predictions, the replica-only numbers bound them. Tolerance: +-2 % on every ratio to the integral (the integral's declared envelopes are 1.1 % flap, 4.1 % edge, T79).
Ratios to the A build of the same task (B / A), the cleanest read because everything but the masters is shared; replica: EI_flap **1.016 / 1.108 / 1.139 / 1.140**, EI_edge 1.0008 / 1.0076 / 1.0074 / 1.0027, EA 1.0028 / 1.0081 / 1.0078 / 1.0053, mass 1.0028 / 1.0102 / 1.0103 / 1.0072, GJ_sc 1.014 / 1.071 / 1.092 / 1.093 (eta 0.25 / 0.40 / 0.50 / 0.60). Tolerance of B / A: flap +-3 pp, edge +-1 pp, EA +-0.5 pp, mass +-0.7 pp, GJ +-3 pp.
**EI_edge basis:** the blend carried about 0.1-0.8 % of the style-0 EI_edge deficit (T90 section 7: D / a 0.999 / 0.992 / 0.993 / 0.999) against a deficit of 5.5-8.4 %; the remaining 5-8 % is the SONATA trailing-edge adhesive trim (`converter_WT`, `adhesive_extent`), which resampling does not touch. Prediction: EI_edge (B) / a stays at **0.92-0.95**, i.e. OUTSIDE the integral's 4.1 % edge envelope at all four stations. If it rose above 0.96 at two or more of the stations, the blend carried more of the edge than predicted.
GJ: the integral's GJ is conditional on a closed trailing edge (T79); the B / A ratio is the prediction, the level against the integral is reported but not judged. The mesh of SONATA at 0.45-0.50 is not converged (stored +1.4 / +1.95 % in EI_edge for 300 -> 400 -> 500), so 0.50 is flagged in every ratio.

### 2.3 The outcomes that would mean the blend is NOT the cause (written now)

1. (A) t/c at 0.40 / 0.50 / 0.60 within 2.5 % of rthick (the lines of 2.1): SONATA's outline is not the thinned one; the replica's blend is not SONATA's.
2. (B) t/c still below 0.99 rthick at 0.40 / 0.50 / 0.60: the thinning has another source (not the index pairing).
3. (B) EI_flap / a <= 0.95 at any of 0.40 / 0.50 / 0.60, or B / A EI_flap < 1.04 at 0.50 (less than a third of the predicted +13.9 %), WITH the outline closed to rthick: the flap deficit is stiffness-side (the T90 discriminator's other branch), the blend is not the cause of it.
4. (B) EI_flap / a closes while the outline does not (t/c still < 0.97 rthick): the closure is not geometric.

## 3. Reading rule (C): the statement S

S = "the stored style-0 and style-2 SONATA tables do not represent the yaml geometry at eta 0.30-0.60, the resampled-master style-0 table does."
Quantity by quantity (`represents` = within the integral's declared envelope, 1.1 % flap, 4.1 % edge, mesh and trim caveats stated; the 2 % of T90 is used as the closure threshold where no envelope is declared):

**Controls first (all must pass, or every verdict below is NOT DECIDED because the build is not the one that made the stored tables):**
C1 the (A) per-material cell areas equal the stored T84 areas (`sonata_areas_style0.json`) at 0.25 / 0.40 / 0.50 / 0.60 to 1e-6 relative; C2 the (A) K and M of the station files equal the stored `S0` at the same stations to 1e-6 relative (T2: bitwise at 26 of 27 stations); C3 the (A) outline t/c at 0.25 is within 1 % of rthick; C4 outline (`BoundaryBSplineLst`) and mesh t/c agree to 0.004; C5 the official yaml sha256 is unchanged after the job and the derived yaml's is the one above.

| quantity | SUPPORTED if | CONTRADICTED if | otherwise |
|---|---|---|---|
| outline t/c (geometry) | (A) t/c at 0.40 / 0.50 / 0.60 within 0.0015 of the prediction of 2.1 and each below 0.975 rthick, AND (B) within +-1 % of rthick at all four stations, AND style 2 = style 0 at 0.50 | any line of 2.3 (1), (2) | NOT DECIDED |
| EI_flap | outline SUPPORTED, AND (B) / a within [0.98, 1.02] at all four stations, AND (B) / A within the +-3 pp tolerance of 2.2 | 2.3 (3) or (4) | NOT DECIDED (e.g. (B) / a in 0.95-0.98 or 1.02-1.05) |
| EA | (B) / A EA within +-0.5 pp of the prediction at 0.40-0.60 | (B) / A EA below 1.000 at 0.40-0.60 (the thinner section has less perimeter, so the predicted gain is 0.5-0.8 %), or off the prediction by more than 1.5 pp | NOT DECIDED (the stored EA is already 0.991-0.993 of the integral: the discrimination is the 0.8 %) |
| mass | (B) / A mass within +-0.7 pp of the prediction at 0.40-0.60 | (B) / A mass below 1.000 at 0.40-0.60 | NOT DECIDED |
| GJ | only the ratio: (B) / A within +-3 pp of the prediction; "represents the yaml" is NOT DECIDABLE (the yaml defines no TE closure; T79) | (B) / A off by more than 6 pp | NOT DECIDED |
| EI_edge | the "stored tables do not represent" half: the blend share of the deficit (B / A edge - 1) is within +-1 pp of the prediction (0.1-0.8 %) | (B) / a >= 0.96 at two or more stations (the blend carried more of the edge than predicted) or (B) / A edge < 0.995 | the "resampled table does represent" half is predicted CONTRADICTED: (B) / a is 0.92-0.95, below the 4.1 % envelope; the cause is the adhesive trim, not the blend (stated, not tested here) |

**S as a whole.** SUPPORTED iff the controls pass, outline and EI_flap are SUPPORTED, and EA and mass are not CONTRADICTED; S is then SUPPORTED for the GEOMETRY and the flap / area quantities only and is explicitly NOT extended to EI_edge and GJ (predicted: the adhesive trim and the TE closure remain). CONTRADICTED iff outline or EI_flap is CONTRADICTED. NOT DECIDED otherwise. The "style 2" half of S is, for the outline, tested at 0.50 only; for EI_flap it rests on the T90 arithmetic (style 2 = integral x blend x cap loss, to 1.65 %, a derivation, not a measurement here) and is reported as DERIVED.

**What it implies for the gates of T90.** Re-evaluated against SONATA's REAL outline instead of the replica (arithmetic after the job, with the same T79 functions fed the measured outline in the unit-chord frame, orientation fixed by the best match to the replica):
* **G-2'** (the old G-2: mass-centre offsets within 0.02 m, and EI_flap within 2 % of the stored style 0): passes iff the T79 integral on the real outline reproduces the stored S0 offsets (mass_c, mass_h, offset_c, offset_h) within 0.02 m and the stored EI_flap within 2 % at the four stations. Plus the outline check: the symmetric Hausdorff distance between the replica outline and the real one (unit chord) <= 0.003. Predicted: pass (the replica's 3 misses of 0.0200-0.0235 m on mass_c were the trim, which the real outline does not change; at 0.50 the full-replica miss may persist).
* **G-1'** (per material areas within 1.5 %, with the real outline and the trim of `converter_WT`): predicted glass_uni within 1.5 % at 0.25 / 0.40 / 0.60, NOT at 0.50 (+3.6 % in T90, mesh not converged there); glass_triax (+1.7 .. +3.4 %) and glass_biax (+11 .. +20 %) NOT within 1.5 %, because their excess is not outline (inner-skin lining of the cap steps, web flanges: the real outline will not remove it).
* Consequence if G-2' passes: the T90 verdict "EI_flap NOT DECIDED (gate G-2)" is replaced by the reading of the table above (the replica was a faithful stand-in, and the post-hoc reading of T90 section 9 becomes the verdict), still subject to the controls. If G-2' fails at any station the T90 verdict stays NOT DECIDED and the failing quantity is reported. G-1 stays "not met" for triax / biax whatever the outline (stated now); EI_edge stays NOT DECIDED unless (B)/a >= 0.959 at all four stations (the 4.1 % envelope), which is not predicted.

## 4. What is NOT claimed (written beforehand)

No mesh-convergence statement (one build per station, mesh 400; EI_edge and mass not converged at 0.45-0.50 for style 0). No statement about the 2021 pipeline or the deck's `cutoff_style` (T91: NOT OBTAINABLE). The resampling is an experimental control, not a proposal to change a table: the stored tables, `tools/l7n_sonata.py` and the yaml stay as they are; whether any table is regenerated from resampled masters is the user's decision. The thin-wall integral remains a thin-wall Euler-Bernoulli arbiter that shares its idealisation with the shell.
