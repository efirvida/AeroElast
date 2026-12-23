# L5 T113 RESULT (2026-12-23): the c_sc gate on comparable prism meshes, the shell runs repeated with stored fields (K and K_eff), the prism builder for eta > 0.8

**Specs covered: S5, S6, S12** (sizing only: no W / D row class, band, table, anchor, registry, default, store row, `src/`, `crates/`, AGENTS.md, skill or `odd/tasks/l5-two-way.md` touched; nothing committed or pushed). Parts (a), (b), (c) of L242, in that order.
**Pre-set (hashed BEFORE any c_sc / GJ / A_K number of this unit):** `README.md` sha256 `8610ab9c659fee65b51ea074705b057ba7441c497a7776850c4e6caa7d6a672f` (`preset_sha256.txt`, written 2026-12-23T13:42:41-03:00; after the mesh-only scans J0 / J0b, before J1 / J2 (submitted 13:49:19)). No addendum. NOT BLIND with respect to T112's stored table (README section 1 lists exactly what had been seen).

## 1. Headline (formal, as pre-set): every A_K and A_K,tau is WITHHELD

| gate (README section 4 / 6) | observed | verdict |
|---|---|---|
| **G-sc**, N20 mesh (prism F20) and N30 mesh (prism F30), per station, equal-spacing pairs | passes at 15 of 16 stations for both meshes; **FAILS at eta 0.25 for both**: N20 E1 = c(F30w) - c(F20) = **-4.43 mm** (tol 3 mm) and the N40 check c(F40w) - c(F20) = **-5.00 mm** (tol 3 mm); N30 E2 = c(F30) - c(F20f) = **-4.33 mm**, its N40 check c(F40x) - c(F30) = -0.60 mm passes | **FAIL (eta 0.25), all radii, both meshes** |
| G-cfg (job ring counts equal the scan's to 5 %; equal-spacing pairs) | every prism used by an edge (64 + F30m) and every edge pair EQUAL (eta 0.38 through F30m); F40w / F40x have the scan's 229 / 308 rings | PASS |
| **G-store** (residual <= 1e-8 and work to 1e-9) | residual 4.05e-8 / 1.72e-8 (N20 `run` K / K_eff), 4.13e-8 / 1.75e-8 (N20 `t14`), 9.66e-8 / 4.02e-8 (N30 `t14`); work of the stored arrays = `work_J` of the json to <= 2.2e-16 | **FAIL (all six), as pre-set** |
| **G-mesh** raw |A(N20 `t14`) - A(N30 `t14`)|, tol 0.05 | K: 0.0059 / 0.0038 / 0.0124 / **0.0546** at 0.5 / 0.6 / 0.8 / 0.95 R; K_eff: 0.0053 / 0.0028 / 0.0128 / **0.0739** | PASS at 0.5 / 0.6 / 0.8 R, **FAIL at 0.95 R**; the path rule also needs G-sc of both meshes, so it is not met at any radius |
| G-ctl (N20 `run` K_eff reproduces the stored T98 `t64_total` box twist, 1e-9 deg) | 2.84e-13 deg over 53 strips, NaN pattern equal | PASS |
| G-T (sign / frame of T_ext against the prism's own rates) | 69 of 69 prisms | PASS |
| G-box-F (tool pipeline on the stored T105 tapered box, 0.80 - 0.98 of M4) | 0.970 / 0.911 / 0.860 | PASS (homothetic straight taper only) |
| **G-proof** (builder: legacy band floor forced vs plain, eta 0.76 and 0.80) | c_sc, h_sc, GJ identical to 1e-9, ring counts equal, mesher arrays sha256 equal at both | PASS |

Consequences by the pre-set (README section 8): the A_K / A_K,tau of section 3 are printed and labelled `WITHHELD`; they are not results. Two gates fail on their own (G-sc at eta 0.25, G-store); G-mesh fails at 0.95 R on top. **Nothing was widened, re-read with another pair or excluded after the data.** The values stand as "what the measurement gave".

### 1.1 Two facts about the failures that the pre-set did not anticipate (reported, not used to change a status)

* **G-store's threshold has no measured basis (a defect of my pre-set, found when it failed):** 1e-8 on `|K_ff u - f| / |f|` was chosen before any residual of this system class was known; MUMPS LU on a shell system of this conditioning gives 1.7e-8 - 9.7e-8. Independent information that the stored field is the factored solution: the same code path reproduces the stored T98 K_eff box twist to 2.8e-13 deg (G-ctl) and the stored arrays reproduce each json's `work_J` to 2e-16. A different criterion (a backward error normalised by |K||u|) was NOT computed here and is not a replacement for the gate. Amending the gate is the user's decision.
* **The eta 0.25 failure is one station, in the first interval of the integral, with a small effect on A_K:** the chain at the spanwise size c/20 (F20, F30w, F40w; 229 rings each) is -173.12 / -177.55 / -178.12 mm, at c/30 (F20f, F30, F40x; 308 rings) -173.23 / -177.57 / -178.17 mm: d1 = -4.43 / -4.33 mm, d2 = -0.57 / -0.60 mm, ratio 0.129 / 0.139, fitted order p = 4.7 / 4.5, Richardson limits -178.32 / -178.39 mm. So the N30 prism is 0.8 mm from its limit and the N20 prism 5.2 mm; POST HOC, labelled: replacing c_sc(eta 0.25) by its Richardson limit moves A_K by <= 0.0008 deg (last column of the sensitivity table; no status depends on it).


## 2. (a) The new gate: what was built, what it shows

Configuration read before the pre-set (J0 11797272, J0b 11797291; `mesh/*.json`, `mesh_b/*.json`, `mesh_scan_assessment.md`): gmsh chord-scaled `GmshBladeMesh(yaml of the station, chord_divisions=N, span_aspect=a, tip_cap=False, skin_reference=mid)` (`min_band_elements` 2, `min_band_fraction` 1.0, `max_strip_ar` 5, quality gate on, `V2_BLADE_MESHER=gmsh`, `V2_BLADE_ELEMENT_SIZE` / `COLLAPSE_RATIO` / `CHORD_DIVISIONS` unset). **The ring count follows the nominal spanwise size a c / N, not N**: F20 = F30w and F20f = F30 in rings at every station except eta 0.38 (F20 265, F30w 200; F30m = N30 at a 1.2 has 265, chosen from the J0b scan before the pre-set). All 72 scan meshes (and the 69 prisms) built; no quality-gate rejection, including N40 at a = 2 and a = 4/3 and every station 0.90 / 0.95.
**Findings** (all in the tables below):
* With equal spanwise spacing the chordwise 20 -> 30 difference is **-0.45 to -1.13 mm at every station from 0.30 to 0.80** and **E1 -0.05 / +0.13 mm, E2 -0.15 / +0.18 mm at 0.90 / 0.95**: 15 of 16 stations pass; the largest |E1| is 1.10 mm and the largest |E2| 1.13 mm (both at eta 0.80, against the 2 mm of the outboard tolerance). **T112's -11.93 mm at eta 0.40 is not reproduced: E1 = E2 = -0.63 mm there** (all four families have 379 rings: the strip-row floor binds). That agrees with the verifier's reading that the T112 outlier was N14's spanwise layout (105 rings, 0.452 m) and not a c_sc feature at 0.40 of the section.
* Spanwise edges (E3, E4): realized at 14 of 16 stations for N20 and 15 of 16 for N30 (not realized: E3 at 0.38 (ratio 1.11) and 0.40 (1.00), E4 at 0.40 (1.00); NOT SHOWN there); where realized |E3| <= 0.87 mm and |E4| <= 1.00 mm (the largest at 0.45, ring ratio 2.66).
* Local-feature check at eta 0.40 (information, no gate): |c(0.40) - (c(0.38) + c(0.42)) / 2| = 6.19 mm (F20), 6.13 mm (F30) against 3 mm: c_sc is -108.4 / -107.9 / -95.1 mm at 0.38 / 0.40 / 0.42 (F20), i.e. the profile is flat from 0.38 to 0.40 and rises 13 mm between 0.40 and 0.42 for both families: a feature of the section profile between those stations, not a point outlier at 0.40.
* The twist error the measured chordwise edges imply on the stored loads (`csc_profile_error_deg`, information): N20 E1 0.0023 / 0.0035 / 0.0078 / 0.0110 deg, N30 E2 0.0022 / 0.0035 / 0.0083 / 0.0119 deg at 0.5 / 0.6 / 0.8 / 0.95 R, against the pre-set's bracket 0.012 / 0.020 / 0.032 deg.


## 3. (b) The shell runs with the fields stored; A_K and A_K,tau, K and K_eff (all WITHHELD, section 1)

Six runs (J2 = 11797315, `sequana_cpu_bigmem`, 32 tasks, COMPLETED 0:0 in 11 min 49 s; all six tasks rc 0): N20 `run`, N20 `t14`, N30 `t14`, each K and K_eff; fields in `fields/N<N>_<op>_<kind>.npz` (X, coupling mask, u (n, 6), the translational load F of the solve; sha256 in each json `config.fields_sha256`), 38 485 / 83 953 nodes, K_eff = K + K_G + K_SP with the centrifugal load, load = aero + centrifugal, T_ext of the load of the solve. The prisms are F20 (N20) and F30 (N30), the stations the 16 of README section 3, the integral from eta 0.25. The tables below are generated from `result.json` (`tools/l5tw_t113_read.py tables`). **Every row is `WITHHELD` (first failed gate G-store; G-sc and, by the path rule, G-mesh fail as well).**

Reading notes (information, not results):
* **A_K reproduces T112's post hoc values to 0.0005 deg** with T112's own station list (column "T112 station list": N20 `t14` +0.0557 / +0.2028 / +0.6588 at 0.5 / 0.6 / 0.8 R against T112's +0.056 / +0.203 / +0.659; N30 `t14` +0.0615 / +0.2064 / +0.6463 against +0.062 / +0.206 / +0.646); the stations 0.38 and 0.42 move A_K by -0.0018 deg at 0.6 R and -0.0017 deg at 0.8 R (N20 `t14`, K).
* **The read-axis term from this unit's own fields** (K, N20 `t14`: -0.0222 / -0.0450 / -0.0843 / -0.1205 deg at 0.5 / 0.6 / 0.8 / 0.95 R) agrees with T112's estimate from the T36 fields (-0.0225 / -0.0455 / -0.0857 / -0.1219) to 0.0014 deg (K) and to 0.006 deg at 0.8 R for K_eff (-0.0795 against -0.0856; the K_eff field carries the centrifugal deformation the K-only T36 field does not). A_K,tau = A_K + that term.
* **K_eff A_K** (load = aero + centrifugal) is about +0.24 deg above the K A_K at 0.6 R (+0.442 against +0.201, N20 `t14`) and +0.52 at 0.8 R: the K_eff twist increment differs from the K one by only +0.016 / +0.070 deg (-0.5293 against -0.5450 at 0.6 R) while the prismatic K-only integral of the added centrifugal torque is -0.225 / -0.450 deg, so the K_eff operator (K_G + K_SP, the centrifugal preload) carries about that much less torsion than a K-only prismatic beam under the same total load. With the aero-only T_ext (last-but-one column) the K_eff A_K is +0.217 / +0.728 at 0.6 / 0.8 R, within +0.016 / +0.071 of the K value. This is what the pre-set (section 5) calls the net of everything a K-only prismatic beam does not carry; it is NOT the taper coupling alone and no band was applied to it.
* **0.95 R** (K: +1.045 / +0.991 N20 / N30; K_eff +1.733 / +1.659): the N20 - N30 difference exceeds the 0.05 deg of G-mesh (0.0546 K, 0.0739 K_eff); the TE-panel mode at >= 0.8 R does not converge over N20 - N40 (T35 / T85 / T89), which this pair does not control.
* `run` - `t14` (builder effect, K): -0.0027 / -0.0036 / -0.0061 / -0.0090 deg (N20, 0.5 / 0.6 / 0.8 / 0.95 R).
* Beside, classing nothing: S = +0.3175 (slab, K_eff) / +0.2671 (box), the stored K-only gap G_K = +0.2346 / +0.2743 / +0.1908 and the stored K_eff gap +0.2831 / +0.3710 / +0.3086 (R101:21) at 0.6 / 0.8 / 0.95 R. The size band / P-2 / reference W-row edges of T112 for the K A_K are in `result.json` (`size_band`, `W_row_edges`), withheld with the value; I do not quote them.


## 4. (c) The prism builder for eta > 0.8

**Where the limit lives:** `src/aeroelast/models/blade/numad/objects/keypoints.py`, `KeyPoints.generate`, **lines 165, 166, 168, 169** (the README says "165-168"; the lines are these four): `i_leband_start = np.min(np.nonzero(definition.leband))`, the same for `teband`, and the `np.max` forms. They raise `ValueError: zero-size array to reduction operation minimum which has no identity` when a band array is all zero, as it is for the constant-section yaml of eta >= 0.82 (LE_reinforcement width 0.0, TE band zero at 0.90; probed). `yaml_to_blade.py:175` runs that legacy stage on every `Blade.read_yaml`; the mesher does not use its output (`GmshBladeMesh._arrays` meshes `blade.windio2_topology`; `leband` / `teband` are read only in `yaml_to_blade.py`, `keypoints.py`, `blade.py` and `definition.py`).
**Delivered inside the tool surface (nothing under `src/` changed):** `tools/l5tw_t113.py legacy_band_floor` wraps `yaml_to_blade._add_le_bands` / `_add_te_bands` for the duration of a prism read so that an ALL-ZERO band array becomes `1e-6` mm in the legacy definition only; the topology keeps the yaml's true zero width (tested: `max(width) == 0.0` after the read). Test-first: RED `tests_red_builders.out` (collection error), GREEN `tests_green_aspect.out` (12 passed) / `tests_green_f30m.out` (13) and the final 71 (`tests_green_final.out`); tested: the unpatched read of the eta 0.90 yaml raises, the patched one reads, the patch is removed afterwards, a station with non-zero bands is unchanged, the span_aspect of the family reaches the mesher.
**Proof (G-proof, PASS):** F20 at eta 0.76 and 0.80, legacy floor FORCED on every entry against the plain build: c_sc, h_sc, GJ identical to 1e-9, 191 / 223 rings both, mesher arrays sha256 identical: the legacy arrays do not reach those prisms. It does NOT show that a true-zero-width section behaves like a section of the blade: no plain path exists there.
**What it delivers at 0.90 / 0.95** (table in section 5): all eight prisms (F20, F20f, F30w, F30 at each station) built without a quality-gate rejection, G-T PASS, G-cfg PASS, both stations PASS the chordwise (E1, E2: -0.05 / -0.15 mm at 0.90, +0.13 / +0.18 mm at 0.95) and spanwise (E3, E4 <= 0.32 mm) edges at the 2 mm tolerance. Shell c_sc / GJ against the 0R table (information): c_sc -137.7 / -200.5 mm against -110.7 / -180.2 mm (0.90 / 0.95), GJ 1.224e7 / 5.996e6 against 1.303e7 / 6.463e6 N m^2 (ratio 0.94 / 0.93). The 0.95 R A_K that uses them is withheld (G-sc at 0.25, G-store, G-mesh at 0.95 R), so the builder delivers the prisms and their gates but no 0.95 R number.
**Proposal (NOT applied; it requires changing `src/`):** in `keypoints.py` replace lines 165-169 by an extent helper that treats an all-zero band as "no band start or end inside the span", e.g. `nz = np.nonzero(band)[0]; start, end = (int(nz.min()), int(nz.max())) if nz.size else (0, num_istations)` for `leband` and `teband`, so that neither the `k < start` nor the `k > end` branch of lines 183-199 fires and the band width stays 0. Untested: the downstream legacy stages (`bill_of_materials`, `stackdb`) saw a width of 1e-9 m, not 0, in my wrapper; a true zero may fail later. The wrapper is the safe path until then.


## 5. Tables (generated from `result.json`)

### c_sc of the prisms, mm (rings in brackets)

| eta | F20 | F20f | F30w | F30 | F30m | F40w | F40x |
|---|---|---|---|---|---|---|---|
| 0.25 | -173.12 (229) | -173.23 (308) | -177.55 (229) | -177.57 (308) |  | -178.12 (229) | -178.17 (308) |
| 0.30 | -132.56 (217) | -132.64 (327) | -133.59 (217) | -133.66 (327) |  |  |  |
| 0.35 | -102.49 (207) | -102.56 (305) | -103.02 (207) | -103.14 (305) |  |  |  |
| 0.38 | -108.37 (265) | -108.33 (294) | -108.95 (200) | -108.93 (294) | -109.01 (265) |  |  |
| 0.40 | -107.94 (379) | -107.94 (379) | -108.57 (379) | -108.57 (379) |  |  |  |
| 0.42 | -95.14 (191) | -95.03 (305) | -96.11 (191) | -95.96 (305) |  |  |  |
| 0.45 | -92.41 (203) | -91.54 (540) | -93.31 (203) | -92.31 (540) |  |  |  |
| 0.50 | -106.63 (182) | -106.54 (326) | -107.24 (182) | -107.32 (326) |  |  |  |
| 0.55 | -104.00 (219) | -104.38 (315) | -104.61 (219) | -104.99 (315) |  |  |  |
| 0.60 | -126.24 (218) | -126.34 (297) | -126.88 (218) | -126.97 (297) |  |  |  |
| 0.65 | -169.00 (212) | -169.04 (284) | -169.48 (212) | -169.56 (284) |  |  |  |
| 0.70 | -204.34 (198) | -204.30 (307) | -204.79 (198) | -204.87 (307) |  |  |  |
| 0.76 | -231.65 (191) | -231.34 (296) | -232.39 (191) | -232.18 (296) |  |  |  |
| 0.80 | -276.32 (223) | -276.16 (280) | -277.42 (223) | -277.29 (280) |  |  |  |
| 0.90 | -137.70 (192) | -137.91 (305) | -137.74 (192) | -138.06 (305) |  |  |  |
| 0.95 | -200.50 (200) | -200.35 (316) | -200.38 (200) | -200.17 (316) |  |  |  |

### G-sc per mesh and station (README section 4): edges in mm, tolerance in mm

| eta | tol | N20: E1 | E3 | N20 | N30: E2 | E4 | N30 |
|---|---|---|---|---|---|---|---|
| 0.25 | 3 | -4.43 | -0.11 | FAIL E1,G-N40 + N40 -5.00 | -4.33 | -0.01 | FAIL E2 + N40 -0.60 |
| 0.30 | 3 | -1.02 | -0.08 | PASS | -1.02 | -0.07 | PASS |
| 0.35 | 3 | -0.53 | -0.07 | PASS | -0.58 | -0.12 | PASS |
| 0.38 | 3 | -0.64 | +0.03 (not realized) | PASS | -0.60 | +0.02 | PASS |
| 0.40 | 3 | -0.63 | +0.00 (not realized) | PASS | -0.63 | -0.00 (not realized) | PASS |
| 0.42 | 3 | -0.97 | +0.11 | PASS | -0.93 | +0.15 | PASS |
| 0.45 | 3 | -0.90 | +0.87 | PASS | -0.77 | +1.00 | PASS |
| 0.50 | 3 | -0.61 | +0.09 | PASS | -0.78 | -0.08 | PASS |
| 0.55 | 3 | -0.62 | -0.38 | PASS | -0.61 | -0.37 | PASS |
| 0.60 | 3 | -0.64 | -0.10 | PASS | -0.63 | -0.10 | PASS |
| 0.65 | 3 | -0.48 | -0.04 | PASS | -0.52 | -0.09 | PASS |
| 0.70 | 2 | -0.45 | +0.04 | PASS | -0.57 | -0.08 | PASS |
| 0.76 | 2 | -0.74 | +0.31 | PASS | -0.84 | +0.21 | PASS |
| 0.80 | 2 | -1.10 | +0.16 | PASS | -1.13 | +0.13 | PASS |
| 0.90 | 2 | -0.05 | -0.21 | PASS | -0.15 | -0.32 | PASS |
| 0.95 | 2 | +0.13 | +0.16 | PASS | +0.18 | +0.21 | PASS |

### Radius status of G-sc

| mesh | 0.5 R | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|---|
| N20 | FAIL at [0.25] | FAIL at [0.25] | FAIL at [0.25] | FAIL at [0.25] |
| N30 | FAIL at [0.25] | FAIL at [0.25] | FAIL at [0.25] | FAIL at [0.25] |

### G-mesh (raw |A(N20 t14) - A(N30 t14)|, deg, tolerance 0.05): the path rule also needs G-sc of both meshes

| operator | 0.5 R | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|---|
| K | 0.0059 PASS | 0.0038 PASS | 0.0124 PASS | 0.0546 FAIL |
| Keff | 0.0053 PASS | 0.0028 PASS | 0.0128 PASS | 0.0739 FAIL |

### G-store (README section 4: residual <= 1e-8 and work to 1e-9)

| run | residual | work arrays / json relative difference | verdict |
|---|---|---|---|
| N20_run_K | 4.052e-08 | 1.2e-16 | FAIL |
| N20_run_Keff | 1.721e-08 | 2.2e-16 | FAIL |
| N20_t14_K | 4.125e-08 | 0.0e+00 | FAIL |
| N20_t14_Keff | 1.749e-08 | 2.2e-16 | FAIL |
| N30_t14_K | 9.659e-08 | 0.0e+00 | FAIL |
| N30_t14_Keff | 4.016e-08 | 2.2e-16 | FAIL |

### What the builder delivers at eta 0.80 (plain), 0.90, 0.95 (mm for c_sc / h_sc; GJ in N m^2); the 0R table beside (information)

| eta | family | rings | nodes | c_sc | h_sc | GJ | G-T |
|---|---|---|---|---|---|---|---|
| 0.80 | F20 | 223 | 11150 | -276.32 | +38.20 | 2.9298e+07 | True |
| 0.80 | F20f | 280 | 14000 | -276.16 | +38.66 | 2.9299e+07 | True |
| 0.80 | F30w | 223 | 17394 | -277.42 | +39.27 | 2.9457e+07 | True |
| 0.80 | F30 | 280 | 21840 | -277.29 | +39.42 | 2.9458e+07 | True |
| 0.80 | 0R table | | | -192.28 | | 3.7130e+07 | |
| 0.90 | F20 | 192 | 9216 | -137.70 | +29.82 | 1.2242e+07 | True |
| 0.90 | F20f | 305 | 14640 | -137.91 | +29.41 | 1.2241e+07 | True |
| 0.90 | F30w | 192 | 14208 | -137.74 | +31.47 | 1.2265e+07 | True |
| 0.90 | F30 | 305 | 22570 | -138.06 | +31.17 | 1.2265e+07 | True |
| 0.90 | 0R table | | | -110.75 | | 1.3030e+07 | |
| 0.95 | F20 | 200 | 10000 | -200.50 | +26.66 | 5.9961e+06 | True |
| 0.95 | F20f | 316 | 15800 | -200.35 | +26.87 | 5.9951e+06 | True |
| 0.95 | F30w | 200 | 14600 | -200.38 | +27.76 | 6.0236e+06 | True |
| 0.95 | F30 | 316 | 23068 | -200.17 | +27.89 | 6.0228e+06 | True |
| 0.95 | 0R table | | | -180.15 | | 6.4627e+06 | |

### A_K and A_K,tau, deg (+ = less nose-down); status as pre-set

| operator | variant | R | A_K (production read) | A_K,tau | read-axis term own / T36 | status | all failed gates |
|---|---|---|---|---|---|---|---|
| K | N20_run | 0.5 | +0.0513 | +0.0291 | -0.0222 / -0.0225 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| K | N20_run | 0.6 | +0.1974 | +0.1525 | -0.0450 / -0.0455 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| K | N20_run | 0.8 | +0.6510 | +0.5667 | -0.0843 / -0.0857 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| K | N20_run | 0.95 | +1.0364 | +0.9159 | -0.1205 / -0.1219 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| K | N20_t14 | 0.5 | +0.0540 | +0.0318 | -0.0222 / -0.0225 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| K | N20_t14 | 0.6 | +0.2010 | +0.1561 | -0.0450 / -0.0455 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| K | N20_t14 | 0.8 | +0.6571 | +0.5728 | -0.0843 / -0.0857 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| K | N20_t14 | 0.95 | +1.0454 | +0.9249 | -0.1205 / -0.1219 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| K | N30_t14 | 0.5 | +0.0599 | +0.0376 | -0.0222 / -0.0225 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| K | N30_t14 | 0.6 | +0.2048 | +0.1599 | -0.0449 / -0.0455 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| K | N30_t14 | 0.8 | +0.6447 | +0.5609 | -0.0838 / -0.0854 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| K | N30_t14 | 0.95 | +0.9908 | +0.8706 | -0.1202 / -0.1218 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| Keff | N20_run | 0.5 | +0.1938 | +0.1720 | -0.0218 / -0.0225 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| Keff | N20_run | 0.6 | +0.4388 | +0.3948 | -0.0440 / -0.0455 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| Keff | N20_run | 0.8 | +1.1723 | +1.0928 | -0.0795 / -0.0856 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| Keff | N20_run | 0.95 | +1.7199 | +1.6013 | -0.1186 / -0.1216 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| Keff | N20_t14 | 0.5 | +0.1961 | +0.1743 | -0.0218 / -0.0225 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| Keff | N20_t14 | 0.6 | +0.4420 | +0.3980 | -0.0440 / -0.0455 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| Keff | N20_t14 | 0.8 | +1.1779 | +1.0985 | -0.0795 / -0.0856 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| Keff | N20_t14 | 0.95 | +1.7332 | +1.6146 | -0.1186 / -0.1215 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| Keff | N30_t14 | 0.5 | +0.2015 | +0.1797 | -0.0218 / -0.0225 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| Keff | N30_t14 | 0.6 | +0.4448 | +0.4008 | -0.0440 / -0.0455 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| Keff | N30_t14 | 0.8 | +1.1651 | +1.0872 | -0.0779 / -0.0852 | WITHHELD (G-store) | G-store, G-sc, G-mesh |
| Keff | N30_t14 | 0.95 | +1.6593 | +1.5405 | -0.1188 / -0.1215 | WITHHELD (G-store) | G-store, G-sc, G-mesh |

### Components and sensitivities (deg; information, not results)

| operator | variant | R | theta_box increment | prismatic integral | T_ext(0.25) kN m | h_sc = 0 | T112 station list | aero-only T_ext | POST HOC c_sc(0.25) at the Richardson limit |
|---|---|---|---|---|---|---|---|---|---|
| K | N20_run | 0.5 | -0.3301 | -0.3814 | -151.2 | +0.0558 | +0.0531 |  | +0.0520 |
| K | N20_run | 0.6 | -0.5486 | -0.7460 | -151.2 | +0.2076 | +0.1992 |  | +0.1981 |
| K | N20_run | 0.8 | -2.0027 | -2.6537 | -151.2 | +0.6858 | +0.6528 |  | +0.6517 |
| K | N20_run | 0.95 | -3.4748 | -4.5112 | -151.2 | +1.0979 | +1.0382 |  | +1.0371 |
| K | N20_t14 | 0.5 | -0.3274 | -0.3814 | -151.2 | +0.0585 | +0.0557 |  | +0.0547 |
| K | N20_t14 | 0.6 | -0.5450 | -0.7460 | -151.2 | +0.2112 | +0.2028 |  | +0.2017 |
| K | N20_t14 | 0.8 | -1.9967 | -2.6537 | -151.2 | +0.6919 | +0.6588 |  | +0.6578 |
| K | N20_t14 | 0.95 | -3.4658 | -4.5112 | -151.2 | +1.1069 | +1.0472 |  | +1.0461 |
| K | N30_t14 | 0.5 | -0.3226 | -0.3825 | -154.5 | +0.0643 | +0.0615 |  | +0.0600 |
| K | N30_t14 | 0.6 | -0.5424 | -0.7472 | -154.5 | +0.2148 | +0.2064 |  | +0.2049 |
| K | N30_t14 | 0.8 | -2.0064 | -2.6511 | -154.5 | +0.6794 | +0.6463 |  | +0.6448 |
| K | N30_t14 | 0.95 | -3.5150 | -4.5058 | -154.5 | +1.0530 | +0.9924 |  | +0.9910 |
| Keff | N20_run | 0.5 | -0.3231 | -0.5169 | -200.1 | +0.1965 | +0.1958 | +0.0583 | +0.1945 |
| Keff | N20_run | 0.6 | -0.5326 | -0.9714 | -200.1 | +0.4466 | +0.4409 | +0.2135 | +0.4396 |
| Keff | N20_run | 0.8 | -1.9317 | -3.1039 | -200.1 | +1.2046 | +1.1743 | +0.7220 | +1.1730 |
| Keff | N20_run | 0.95 | -3.3762 | -5.0961 | -200.1 | +1.7792 | +1.7219 | +1.1350 | +1.7206 |
| Keff | N20_t14 | 0.5 | -0.3207 | -0.5169 | -200.1 | +0.1988 | +0.1982 | +0.0607 | +0.1969 |
| Keff | N20_t14 | 0.6 | -0.5293 | -0.9714 | -200.1 | +0.4499 | +0.4441 | +0.2167 | +0.4428 |
| Keff | N20_t14 | 0.8 | -1.9260 | -3.1039 | -200.1 | +1.2103 | +1.1800 | +0.7278 | +1.1787 |
| Keff | N20_t14 | 0.95 | -3.3629 | -5.0961 | -200.1 | +1.7925 | +1.7352 | +1.1483 | +1.7339 |
| Keff | N30_t14 | 0.5 | -0.3163 | -0.5177 | -203.8 | +0.2041 | +0.2033 | +0.0662 | +0.2016 |
| Keff | N30_t14 | 0.6 | -0.5272 | -0.9720 | -203.8 | +0.4526 | +0.4467 | +0.2200 | +0.4449 |
| Keff | N30_t14 | 0.8 | -1.9348 | -3.0999 | -203.8 | +1.1974 | +1.1670 | +0.7163 | +1.1652 |
| Keff | N30_t14 | 0.95 | -3.4297 | -5.0890 | -203.8 | +1.7194 | +1.6612 | +1.0761 | +1.6594 |

## 6. Jobs, commands, tests, provenance

| job | what | id | partition / tasks | elapsed | exit |
|---|---|---|---|---|---|
| J0 | 67 mesh-only scans (configuration, before the pre-set) | 11797272 | `sequana_cpu_dev` / 28 | 15:30 | 0:0 |
| J0b | 5 mesh-only scans, N30 at a 1.15 - 1.35, eta 0.38 | 11797291 | `sequana_cpu_dev` / 5 | 3:55 | 0:0 |
| J1 | 69 prisms (4 families x 16 stations, F30m, F40w, F40x, 2 proof) | 11797314 | `sequana_cpu_bigmem` / 35 | 4:45 | 0:0 |
| J2 | 6 shell runs, fields stored | 11797315 | `sequana_cpu_bigmem` / 32 | 11:49 | 0:0 |

Four jobs of at most six; J1 and J2 started within 15 s of submission (the first J0b submission was refused by `AssocMaxSubmitJobLimit` because another unit's job held the single dev slot, and was submitted after it finished); the jobs of other units were not touched. Each batch script checks the pre-set hashes (J1, J2) and `sha256sum -c snapshot_<job>/tools_sha256.txt`, and propagates task exit codes (a failed task fails the job; `FAILED:` / `xargs rc` lines in the logs).
**Tool bytes (T112's were not recoverable):** the tool files are uncommitted (HEAD at the snapshots 65033684 `docs(odd): l5-two-way L242`; HEAD advanced to 0ef9df00 during the unit through the parent's commits, which do not touch these files; the files as run still match the snapshots: `sha256sum -c snapshot_J1 / J2/tools_sha256.txt`, 0 mismatches). `snapshot_J0 / J0b / J1 / J2/` hold the manifest (sha256, tracked, dirty, last commit of the 26 tool files each job imports) and the exact bytes of every uncommitted file and script; every prism / shell json records `t113.provenance` (the files the process imported with sha256 and dirtiness) and `T113_tool_sha256`. Run by J1 / J2: `tools/l5tw_t113.py` `ee8d81a45b813ec0…`, `tools/l5tw_t112.py` `0590b41c5a9a07dd…` (both uncommitted); the read stage `tools/l5tw_t113_read.py` `6bcdec050ea8df15…` is not run by jobs. Complete list: `final_tool_sha256.txt`. The compute nodes of J0 had no git (`tree nogit`); J1 / J2 did (`tree 65033684`).
**Commands (all from the repo root through `scripts/aeroenv.sh`):**
* `python -m pytest tools/tests/test_l5tw_t112.py tools/tests/test_l5tw_t112_c0.py tools/tests/test_l5tw_t113.py tools/tests/test_l5tw_t113_read.py -q -p no:cacheprovider`: **71 passed** (`tests_green_final.out`); baseline before any change: 39 passed (`tests_baseline_t112.out`). The prebent-axis, twist-sign and cone-sign tests of T112 pass (they are in the 44 of the two T112 files).
* `ruff check` on the six changed or new Python files: All checks passed (`ruff_final.out`).
* RED observed first: `tests_red_t112_changes.out` (4 failed, 36 passed; then the residual test 1 failed), `tests_red_builders.out` (collection error: no module `l5tw_t113`), `tests_red_aspect.out` (1 failed), `tests_red_f30m.out` (1 failed), `tests_red_read.out` (collection error). GREEN: `tests_green_t112_changes.out` (44 passed), `tests_green_aspect.out` (12), `tests_green_f30m.out` (13), `tests_green_read1.out` (14), final 71. Mutants of the read stage (span-realized threshold, N40 tolerance, ring comparability always true, E1 / E2 swapped, proof GJ tolerance) all killed (`mutants_read.out`). No test tolerance was loosened.
* `python tools/l5tw_t113_read.py read --out logs/l5_twoway/t113` -> `result.json`, `read.out`; `... tables` -> `tables.md`.
**Changes to existing tool code (defaults unchanged, T112 tests pass):** `tools/l5tw_t112.py`: optional `etas` in `stations_for` / `a_k_at_radius`, `edge_slopes_from_arrays` (the body of `edge_slopes`), `field_arrays`, `relative_residual`, and in `cmd_shell` an optional `preset_fn` and `fields` (the field and its residual are stored); tests added in `tools/tests/test_l5tw_t112.py` (5 new).
**Scratch not removed:** `$SCRATCH/l5_twoway/t113/` (517 MB: the arrays and work directories of the mesh and prism builds), `$SCRATCH/l5_twoway/t113_probe/` (260 kB), `$SCRATCH/tmp/t113/` (1.7 MB: smokes, probe and helper scripts, per-job `TMPDIR`s).

## 7. NOT SHOWN

Any independent (3-D or other-code) validation of the net coupling on the real blade (G-box-F is a homothetic straight taper; the tangent term is validated by statics and the T112 reconciliation only); any A_K as a RESULT (G-sc at eta 0.25, G-store, G-mesh at 0.95 R); the true-zero-width section at eta >= 0.82 against anything but the gates and the 0R table (no plain path); spanwise sensitivity at eta 0.38 (N20) and 0.40 (N20, N30) (the nominal spacing is not the binding one: NOT SHOWN); K_eff operator definiteness at N30 (residual and positive work only; the stored TE-patch lambda_cr 1.4721, T85); the TE-panel mode at >= 0.8 R; the root region eta < 0.25; the N40 blade shell; common strip-load comparison of N20 and N30 (each mesh keeps its own coupled-run field); W / D class changes (none made).

## 8. Decisions that stay with the user / parent (none taken here)

1. **G-store:** keep as pre-set (every number stays withheld) or amend the criterion by an addendum with the user's go-ahead (the residual 1.7e-8 - 9.7e-8 is the solver's level on this system class: G-ctl 2.8e-13 deg and the work check 2e-16 support the stored fields).
2. **G-sc at eta 0.25:** the pre-set's coarse-partner edge fails at 0.25 for both meshes (-4.43 / -4.33 mm); the N40 check passes for N30 (-0.60 mm) and fails for N20 (-5.00 mm). Whether a different rule at the integral's first station is wanted is the user's; the effect on A_K of the 0.25 c_sc is <= 0.0008 deg (POST HOC).
3. **0.95 R:** G-mesh fails at 0.95 R (K 0.0546, K_eff 0.0739 deg against 0.05) independent of 1. and 2.; whether N20 - N30 at 0.95 R needs a finer pair (the TE-panel mode) is a mesh question.
4. **The builder's `src/` fix** (section 4): open it or keep the wrapper.
5. Whether the K_eff A_K is to be read against anything (it is not the K-only quantity the bands were written for).

## 9. Log-entry draft (style of L241; numbered L245 because L243 (T107 read) and L244 (user decision on Zhou rows, working tree) exist; NOT written into `odd/tasks/l5-two-way.md`)

- L245 (2026-12-23, T113, worker; S5 S6 S12; follows L244; jobs 11797272 and 11797291 (mesh-only scans), 11797314 (69 prisms), 11797315 (6 shell runs), all COMPLETED 0:0; new `tools/l5tw_t113.py`, `tools/l5tw_t113_read.py`, 3 test files, 4 sbatch scripts, T112's tool and its tests extended (optional station list, field writer, residual; defaults unchanged): 71 tests passed, ruff clean, RED observed first; written `logs/l5_twoway/t113/` (git-ignored); no change to `src/`, `crates/`, any Spec, band, tolerance of an existing pre-set, gate, class, table, anchor, registry, store row, default, AGENTS.md or skill; tools uncommitted, byte copies and sha256 in `snapshot_J0 / J0b / J1 / J2`). PRE-SET `README.md` sha256 `8610ab9c…a672f` (13:42:41, after the mesh-only scans, before any c_sc / A_K number; **NOT BLIND**: T112's stored c_sc table, A_K values and prism ring counts had been seen, README section 1). RESULT: **(1) formal: every A_K and A_K,tau is WITHHELD.** G-sc FAILS at eta 0.25 for both meshes (N20 E1 -4.43 mm, N40 check -5.00 mm; N30 E2 -4.33 mm, N40 check -0.60 mm; tol 3 mm), G-store FAILS (residual 1.7e-8 - 9.7e-8 against a pre-set 1e-8 that had no measured basis; the work of the stored arrays equals `work_J` to 2e-16, G-ctl 2.8e-13 deg), G-mesh fails at 0.95 R (0.0546 K, 0.0739 K_eff against 0.05; passes 0.0059 / 0.0038 / 0.0124 K at 0.5 / 0.6 / 0.8 R). Passed: G-cfg, G-sc at the other 15 stations for both meshes, G-T 69 / 69, G-box-F 0.970 / 0.911 / 0.860, G-ctl, G-proof. Nothing widened. **(2) the new c_sc gate on equal-spacing prisms (72 scan meshes, 69 prisms, none rejected):** the ring count follows the nominal spanwise size, not N; with equal spacing the chordwise 20 -> 30 difference is -0.45 .. -1.13 mm at 0.30 - 0.80 and ~0 at 0.90 / 0.95; **T112's -11.93 mm at eta 0.40 is not reproduced (-0.63 mm)**: it was N14's spanwise layout (105 rings), as the verifier read; c_sc has a 13 mm rise between 0.40 and 0.42 (local-feature check 6.2 mm), a feature of the profile, not a point outlier; at eta 0.25 the chain F20 / F30w / F40w is -173.12 / -177.55 / -178.12 mm (p 4.7, limit -178.32): N30's prism is 0.8 mm from its limit, N20's 5.2 mm. **(3) withheld values, NOT results (K / K_eff, production read, N20 `run` / N20 `t14` / N30 `t14`, 0.5 / 0.6 / 0.8 / 0.95 R, deg):** K +0.051 / +0.197 / +0.651 / +1.036, +0.054 / +0.201 / +0.657 / +1.045, +0.060 / +0.205 / +0.645 / +0.991; K_eff +0.194 / +0.439 / +1.172 / +1.720, +0.196 / +0.442 / +1.178 / +1.733, +0.202 / +0.445 / +1.165 / +1.659; A_K,tau (K, N20 `t14`) +0.032 / +0.156 / +0.573 / +0.925. They reproduce T112's post hoc K values to 0.0005 deg with T112's station list; the stations 0.38 / 0.42 move A_K by -0.002 deg. The read-axis term from the own fields (-0.0222 / -0.0450 / -0.0843 / -0.1205) equals the T36 estimate to 0.0014 deg (K). The K_eff A_K (load = aero + centrifugal, T_ext of the total load) is +0.24 deg above K at 0.6 R: the K_eff twist differs from K by +0.016 deg while the prismatic integral of the centrifugal torque is -0.225 deg, so K_G + K_SP carry that much less torsion than a K-only prismatic beam; with the aero-only T_ext K_eff is +0.217. POST HOC (labelled): c_sc(0.25) at its Richardson limit moves A_K <= 0.0008 deg. **(4) the builder (c):** the limit is `src/aeroelast/models/blade/numad/objects/keypoints.py:165, 166, 168, 169` (`np.min` / `np.max` of `np.nonzero` of the all-zero LE and TE band arrays of the eta >= 0.82 constant-section yaml; the mesher does not use them); `tools/l5tw_t113.py legacy_band_floor` gives an all-zero legacy band 1e-6 mm for the duration of the read (topology keeps the true zero width); G-proof PASS (c_sc, h_sc, GJ identical, same arrays sha256, at 0.76 and 0.80); prisms at 0.90 / 0.95 built (c_sc -137.7 / -200.5 mm, GJ 1.224e7 / 5.996e6; 0R table -110.7 / -180.2 mm, 1.303e7 / 6.463e6), all gates at both stations PASS; proposal for `src/` (extent helper for an all-zero band) NOT applied, downstream legacy stages with a true zero not tested. NOT SHOWN: any independent validation of the net on the real blade; any A_K as a result; the true-zero-width section beyond the gates; spanwise sensitivity at eta 0.38 (N20) and 0.40; K_eff definiteness at N30 beyond residual and work; the TE-panel mode at >= 0.8 R. DECISIONS THAT STAY WITH THE USER: G-store (keep or amend the criterion), the rule at the integral's first station (eta 0.25), a finer pair at 0.95 R, the `src/` fix, whether K_eff is read against anything. STATUS: L5 two-way remains open and not accepted (L224); nothing closed, committed or pushed by this entry.
