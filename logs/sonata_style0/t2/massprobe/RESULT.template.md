# sonata-style0-adoption T2 mass probe: RESULT — is the style-0 mass excess real material or cell area that SONATA's mesh adds?

2026-12-21. Pre-set: `README.md` of this directory (sha256 `01943458ff75a47cc8d30998c6319eba721539ababcf5a94d4dfc97045c4f8ec`, `README.sha256` stamped 10:34:05, embedded in `scripts/slurm/sonata_style0_t2_massprobe.sbatch` and verified at the start of each of the three jobs: `README.md: OK` in every job log). The README is not edited. No band is invented and no station is accepted or rejected. Nothing committed.

## 0. Verdict in one paragraph

**At 10 of the 12 probed stations (0.40, 0.45, 0.50, 0.53, 0.55, 0.56, 0.57, 0.58, 0.60, 0.65) the style-0 mass is the material the layer table defines, not mesh area: the cell area of every layer equals the exact area of its region between its two boundaries to the regular end / corner scale (CarbonUD 0.9999-1.0000 in every station; the largest non-carbon excess is 0.2-1.6 kg/m, a few cell-equivalents of the layer's own size), the net mesh excess (cells minus regions) is -0.8 ... +1.8 kg/m (-0.2 ... +0.5 % of the mass), and M11 agrees with the independent T79 yaml integral to -0.83 ... +0.56 % (the integral's own conventions span 0.77-1.18 %). The +1.6 ... +5.9 % "excess against the deck" at those stations is therefore not mesh: the nominal topology mass is +1.6 ... +5.9 % above the yaml's mass column too, and the yaml's mass column IS the deck's mass column (identical to 0.0 at the 26 deck stations; "0.00 %" is a tautology), which lies 3-5 % BELOW the T79 integral of its own yaml's layers over 0.45-0.65. At two stations, eta 0.54 and 0.555, ONE layer carries a mesh excess: layer 1001 (segment 1, glass_biax web skin, 1.2 mm): its cells have 38 times the area of its region (+83.7 and +76.2 kg/m, 1663 and 1583 cell-equivalents), while the layer's region itself is normal (region / (t L_b) = 0.998): the topology is right and SONATA's mesh of that layer is wrong (a handful of enormous triangles: 99-103 triangles of normal count but 0.040-0.044 m^2 of area). It is intermittent in eta: stations 0.53, 0.55, 0.56, 0.57, 0.58 are clean on both sides of it, so there is no interval to bracket; with mesh05 (0.555 at every N, 0.55 and 0.60 clean at every N) the defect is a property of those stations' meshes, not of the mesh size. It is absent in style 2 (which cannot build 0.54 and 0.55).** Hypotheses by the literal rules (section 6): Ha supported at 10 stations, Hb supported at 2 (and Hb', a defect in the topology, contradicted for layer 1001), so **Hc**. Only the identified excess is named; no stiffness effect of it was measured except the 0.555 pair already known (K11 x4.49, GJ x2.11 against 0.55).

## 1. Jobs, gates, deviations that matter for reading the numbers

| job | what | partition | state | elapsed |
|---|---|---|---|---|
| 11794898 `s0t2_massprobe` | reader v1: 24 builds | `sequana_cpu_dev` `--ntasks=1` | COMPLETED 0:0 | 00:05:20 |
| 11794909 `s0t2_massprobe2` | reader v2: 24 builds | `sequana_cpu_dev` | COMPLETED 0:0 | 00:03:38 |
| 11794912 `s0t2_massprobe3` | reader v3: 24 builds; **the only run whose per-layer cell areas are used** | `sequana_cpu_dev` | COMPLETED 0:0 | 00:03:30 |

All three: style 0 12 of 12 built, style 2 10 of 12 built (0.54 and 0.55 FAIL with `InsertKnots`, as stored at 0.545-0.551; not retried); every `layer_read.py` process exited 0; the 3-job history is a **reader defect, disclosed**: (v1) `Layer.cells` holds only HALF of the area of every layer, because SONATA splits every quad into two triangles IN PLACE after meshing (`classCBM.py:388-393`, `Cell.split_quads`: the original object becomes triangle (n0, n1, n2), the new triangle (n0, n2, n3) is only in `sec.mesh`); the first table showed cells / region = 0.500 for Gelcoat and every skin, which is how it was found. (v2) I tried to attribute the siblings by node position; it failed (SONATA inverts node order of clockwise cells afterwards; the attribution added one triangle). (v3) `layer_read.py` wraps `Cell.split_quads` to RECORD the (original, new) pairs and otherwise calls the original: this is an instrument added after the README (which did not foresee it; it says "same Blade call"); gate G-1a shows the mesh is unchanged. The regions, the T79 reference, the per-material totals were valid in v1 / v2; only the per-layer cell areas were wrong. `layers_s*` (v1) and `layers2_s*` (v2) are kept as records and must not be read for cell areas. The sbatch file was edited after job 11794898 and after job 11794909 had ended (the output directory), never while a job of it was pending or running. v2 already showed layer 1001 at 0.54 / 0.555 as the largest excess, so the identification does not depend on the v3 fix; the v3 numbers (+83.7 / +76.2 kg/m) replace v2's (+82.7 / +75.2).

| gate | result | evidence |
|---|---|---|
| G-1a reader per-material totals = the stored mesh05 area reads | **PASS**: max relative difference **0.0** over the 11 (style, station) pairs shared with mesh05 (so the split recorder did not change the mesh) | `gates.json` |
| G-1b sum(rho A) = stored M11 (base/r1 for style 0, A01 / A02 for style 2) | **PASS**: 5.4e-15 over 13 stations | `gates.json` |
| G-1c layers + core = total cell area | **PASS**: 4.4e-16 over 22 stations (layers hold the attributed triangles; the core is only the cells nobody owns) | `gates.json` |
| G-2 style read-back | PASS: `verify_cutoff_style` inside the reader ran for every build (a mismatch would have stopped the job) | job logs |
| G-3 T79 recomputation reproduces the stored values | **PASS**: max relative difference 0.0 at the six stored stations (mass and per-material areas) | `t79_reference.out` |
| G-4 stored products unchanged | **PASS**: manifest of 1260 files identical before / after (`checksums_{before,after}.json`, sha256 `ebf88569...869b3a`); `git status --short`: only `tools/sonata_style0_t2.py`, its test file and the new sbatch | `checksums_compare.out`, `git_status_after.txt` |
| G-5 tool tests | **PASS**: `scripts/aeroenv.sh python -m pytest tools/tests/test_sonata_style0_t2.py ...` 141 passed (RED: 7 failed `red_tool.out`; GREEN `green_tool.out`); `ruff` clean | `final_tests.out` |

## 2. What "the yaml mass" is (README 1.1, confirmed by the arithmetic; `seen_first.out`)

The yaml's `inertia_matrix.mass` equals the deck's M11 at all 26 deck stations to 0.0: the "deck at 0.00 %" is the same number twice. The independent reference is the T79 integral (variants a / no truncation / full webs; 0.77-1.18 % wide): T79 / deck = 1.040, 1.052, 1.054, 1.046, 1.030 at 0.45 ... 0.65, i.e. the deck's mass column is 3-5 % below the integral of the yaml's own layers. SONATA style 0 / T79 per material (mesh 400, `materials.md`): CarbonUD 0.998-1.004, Gelcoat 0.996-1.003, foam 0.975-1.010, glass_triax 1.017-1.036, glass_uni **0.886-0.959**, glass_biax **1.09-1.20** (11.4-11.8 at 0.54 / 0.555), adhesive +1.8 ... +4.0 kg/m (absent from the yaml and from T79). The glass_uni and glass_biax differences against T79 are present in the REGIONS (the nominal topology: web-skin cells 0.005270 against region 0.005285 m^2 at 0.50) and are therefore definition differences between T79 and SONATA's layer geometry (TE overlap of the two 30 mm reinforcement layers; webs trimmed against the shell stack in T79), not mesh excess (D).

## 3. The per-station mass balance, style 0 (kg/m; `summary.json`, `decomposition.md`)

"Topology mass" = sum of rho x region area of every layer + the core cells (nothing of the mesh; exact polygons of SONATA's own boundaries); "net mesh excess" = cells minus topology. Adopted-grid = a station of the 26-station table (the others, 0.53 / 0.54 / 0.555 / 0.56 / 0.57 / 0.58, are not read by it; the yaml column there is linear in the grid).

@@TA@@

## 4. Mass decomposition (`decomposition.md`, kg/m; cells minus T79 per material, then style 0 minus style 2)

Style 0, cells - T79 (total, then by material; adhesive has no T79 counterpart):

@@TB0@@

Style 2 (builds that exist), same columns:

@@TB2@@

Style 0 minus style 2, carbon against everything else (kg/m; `analyze.out`, `style_diff.md`): eta 0.40 20.1 | 3.9, 0.45 18.9 | 5.1, 0.50 17.3 | 5.9, 0.53 16.3 | 5.3, **0.555 15.6 | 79.3**, 0.56 15.4 | 3.4, 0.57 15.1 | 3.3, 0.58 14.8 | 1.7, 0.60 14.1 | 1.6, 0.65 12.2 | 1.3. Outside 0.555 carbon is 74-91 % of the difference (0.40 84 %, 0.45 79 %, 0.50 74 %, 0.53 75 %, 0.56 82 %, 0.57 82 %, 0.58 90 %, 0.60 90 %, 0.65 91 %), and per layer style 0 minus style 2 is the end wedge: CarbonUD layers 3 and 4 +0.007086 m^2 each at 0.50 against the analytic 0.4335 t^2 x 2 ends = 0.007139 (0.8 %); the glass_uni TE-reinforcement layers 6 and 7 +0.0017 and +0.0011 m^2 against 0.00078 predicted (1.4-2.2 times; the part the end wedge does not explain, +0.6-1.8 kg/m, is the TE overlap again (G)), foam fillers close to prediction (+0.00077 against 0.00071). Per layer, the ratio cells / region of the carbon layers is 0.9999-1.0000 at all 12 stations in style 0.

## 5. The layers with an excess (`layers.md` complete, `flagged.md`, `profile.md`)

Regular-defect scale (README 1.3): about 4 cell-equivalents (t x minLen; 2 ends + 2 corners); layers with a web junction can carry 6-8. Listing of every non-carbon layer with |n_eq| above 4 (style 0; style 2 has none):

@@FLAG@@

Profile of the layers flagged anywhere and of the four web skins, style 0 (n_eq / excess kg/m; style 2: all |n_eq| <= 1, `profile.md`):

@@TD@@

* **Layer 1001** (segment 1, glass_biax, t = 1.22 / 1.20 mm at 0.54 / 0.555): cells 0.04433 / 0.04033 m^2 against a region of 0.001167 / 0.001062 m^2 (ratio 37.98 / 37.97, n_eq +1663 / +1583, +83.7 / +76.2 kg/m); region / (t L_b) = 0.998 (a normal layer); 103 / 99 triangles (the normal count is of the order of 100: a handful of triangles carry the area, mean 4.3e-4 m^2 against 1.2e-5 normal). At every other probed station its excess is -0.02 ... +0.00 kg/m. The other three web skins (3001, 3002, 5001) are within 1 cell-equivalent everywhere (the web-skin excess at 0.555 reported in mesh05 is therefore this layer alone).
* **Layer 12** (the 2 mm inner glass_triax shell skin, S 0.08-0.92, with the four web junctions): cells exceed region by +0.9 ... +3.2 % at all 12 stations in style 0 (n_eq +3 ... +11, +0.24 ... +0.90 kg/m, 0.06-0.24 % of the mass), against -0.3 ... +0.3 % in style 2 (n_eq -1 ... +1): of the order of the ends-plus-junctions count (about 6-8) and style-0 specific (D: the square ends meet the web feet). It is not an "identified excess" of the 1001 kind.
* Layer 6 (glass_uni TE reinforcement, SS) at 0.50: +3.8 % (+1.55 kg/m, n_eq +1.2: one cell-equivalent of a 30 mm layer is 3 % of its area); at 0.45 layers 6 and 7 +1.2 %; elsewhere within 0.1 % (layer 7 at 0.58 and 0.60: -3.5 %, n_eq -1.2). This is the end-cell scale acting on a thick layer, and is the same order as the glass_uni area dependence on N read in mesh05 (+7.0 % from N = 200 to 400 at 0.50, G: link to the EI_edge drift there, not computed).

## 6. The literal reading per hypothesis (README section 5)

* **R1** (listing): done for every layer, both styles (`layers.md`).
* **R2 Ha** (excess = material the yaml defines): **supported at 0.40, 0.45, 0.50, 0.53, 0.55, 0.56, 0.57, 0.58, 0.60, 0.65**: no non-carbon layer far above the regular count (largest |n_eq| 11, layer 12 at 0.55), style-0 mass -0.83 ... +0.56 % of T79 (within its 0.77-1.18 % conventions), carbon cells / region 1.0000, style-0-minus-style-2 per layer at the end-wedge size and carbon-dominated (74-91 %). **Contradicted at 0.54 and 0.555** (layer 1001; style 0 mass +23.2 % / +21.3 % of T79).
* **R2 Hb** (SONATA's mesh adds cell area in specific layers, growing towards 0.555): **supported at 0.54 and 0.555 only**, by layer 1001 (named, +83.7 / +76.2 kg/m, 1663 / 1583 cell-equivalents). The predicted spanwise profile "rising to 0.555 and falling back" is **not** what is seen: the excess is intermittent (0.54 yes, 0.55 no, 0.555 yes, 0.56 no); with mesh05 (0.555 anomalous at every N from 200 to 800, 0.55 and 0.60 clean at every N) it is fixed to the station, not to the mesh size. **Hb' (defect in the topology)** is **contradicted** for layer 1001: its region is normal (0.998 of t L_b) and cells are 38 times it.
* **Hc** (both): **supported**: Ha at 10 stations with a small residual mesh effect (layer 12 +0.2 ... +0.9 kg/m, glass_uni end cells up to +1.6 kg/m), Hb at 2.
* **R3** (decomposition): section 4. Style 0 minus T79 at the 10 clean stations: carbon -0.3 ... +0.8, glass_uni -10.5 ... -3.3 (definition at the TE, section 2), triax +1.1 ... +2.1, biax +0.7 ... +1.5 (definition of the web trim), foam -0.5 ... +0.1, adhesive +1.8 ... +4.0: a total of -3.7 ... +2.1 kg/m, i.e. a compensation of about -10 against about +8 kg/m of definition differences, not a mesh effect. Style 2 minus T79: carbon -19.7 ... -11.8, glass_uni -13.6 ... -3.9: style 2 is short of the layup (-12 ... -28 kg/m).
* **R4** (answer per station): see section 3, columns "net mesh excess" and "excess in layer 1001".

## 7. Consequence for the adopted table (facts only; no station accepted or rejected, no band)

The adopted table is the 26 deck-grid stations of replicate 1 (`products/sonata_style0_base_r1.json`); 0.54, 0.555 and the other non-grid probe stations are not in it.
* **Probed adopted stations, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65**: no layer carries an identified mesh excess (layer 1001: -0.02 ... -0.01 kg/m; no other non-carbon layer above +1.6 kg/m). Mass M11 of the table at these stations is affected by a net mesh excess of -0.05, +1.25, +1.84, +0.80, -0.39, +0.15 kg/m (-0.01 %, +0.30 %, +0.47 %, +0.22 %, -0.12 %, +0.06 % of M11), the largest being +1.55 kg/m in the glass_uni layer 6 at 0.50 (+3.8 % of that layer). Their mass is +1.63, +3.53, +4.36, +5.76, +3.86, +3.44 % above the yaml (deck) mass column and -0.83, -0.44, -0.76, +0.36, -0.69, +0.47 % against T79. Stiffness: no excess layer of the 1001 kind exists at these stations, so the 0.555 sensitivity (K11 x4.49, GJ x2.11) does not apply; the stiffness effect of the residual (layer 12 +0.9 ... +3.2 % of its own area, glass_uni end cells) was **not measured** (it needs a build without it, which SONATA does not offer).
* **Station 0.55 specifically**: no excess in layer 1001 (-0.01 kg/m), net mesh excess +0.80 kg/m (+0.22 %), M11 +0.36 % against T79; its +5.76 % against the yaml column is real material (the topology mass is +5.53 % above the column; T79 +5.38 %). Its neighbours 0.54 and 0.555 (not in the table) carry the layer-1001 excess; the three meshes are independent builds and the 0.55 one is clean at every N from 200 to 800 (mesh05) and bitwise reproducible (T2 replicates).
* **Adopted stations not probed per layer**: 0.20, 0.25, 0.30, 0.35, 0.70, 0.75, 0.80, 0.85 (screened by mass only: style 0 M11 / T79 = 1.0207, 0.9970, 0.9911, 0.9967, 1.0117, 1.0104, 1.0130, 1.0079 from the stored products; an excess of the 0.54 / 0.555 size (+21-23 %) is absent at all eight, a defect of a few kg/m would not show) and **0.00, 0.01, 0.02, 0.03, 0.04, 0.05, 0.075, 0.10, 0.15, 0.90, 0.95, 1.00 (12 stations: neither probed nor screened, T79 was not computed there)**: unknown.

## 8. What remains undecided

* Why layer 1001 only at 0.54 and 0.555 (and not at 0.55, 0.53, 0.56...), how many triangles carry the area, and what a misprojected quad looks like (no per-cell data were recorded); whether it recurs at stations between the probed ones (0.541-0.554, 0.556-0.559 were not built) or at other spans.
* The stiffness effect of the layer-1001 excess at 0.54 (no K was computed there) and of the small residual at the adopted stations.
* The nature of the glass_uni (-6 ... -11 % against T79) and glass_biax (+9 ... +20 %) definition differences, and of layer 12's +1-3 %.
* Whether the 12 unprobed adopted stations (root and tip) behave.
* The deck's own mass (3-5 % below the layup): not examined.

## 9. Deviations and scratch

* Reader v1 / v2 / v3 (section 1); the instrument (split recorder) was not in the README.
* The README's flat strip `t x L_a` as a second nominal reference was not used: `L_a` includes the two cut-off connectors (about 2 t of length), so t x L_a overcounts thick layers; the columns in `layers.md` are `region / (t L_b)` (L_b = the length of `b` used) with L_a and L_b in the json. The topology check it was meant for holds (0.96-1.01 for every layer; 0.957-0.961 for layer 12 in style 0, a style-independent property of that layer's geometry, not examined).
* Style 2 could not build 0.54 and 0.55 (known): 22 of 24 builds.
* The sbatch file was edited twice, after the jobs it served had ended.
* `seen_first.py` and `yaml_layup`-type scripts are records of stored arithmetic; `layer_read.py`, `t79_reference.py`, `analyze.py` are not unit-tested (the pure functions they call are: `region_area`, `layer_row`).
* `RESULT.template.md` (assembly template) is left here; it can be removed.
* Scratch outside the worktree, not deleted: `$SCRATCH/tmp/sonata_style0_t2_massprobe/{imp,job-11794898,job-11794909,job-11794912}`.
