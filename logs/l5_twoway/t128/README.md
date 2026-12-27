# L5 T128 PRE-SET: the closing table on the corrected mesher with the production estimator `flat_cut`

Specs S5 (rows), S6 (mesh), S11. User decision L281: `flat_cut` is the production twist estimator. Written after the rigid twins of section 2 were measured and before any D, E, F, P row of the four runs was computed by this task. Never edited after its hash (`preset_sha256.txt`, `preset_time.txt`); a correction goes to a new hashed addendum.

## 1. Runs

| column | run ($SCRATCH/l5_twoway/t126/) | mesh |
|---|---|---|
| cut N20 (production) | cut_n20-11800099 | N20, 33091 nodes / 33138 elements (coupling mesh) |
| cut N30 (production) | cut_n30-11800097 | N30, 70681 / 70756 |
| ring N20, ring N30 (opt-in read, beside) | ring_n20-11800098, ring_n30-11800096 | the same two |

Mesher: gmsh, chord-scaled, `chord_divisions` N, span aspect 1, `min_band_elements` 2, `web_min_thickness` 0.001, tip cap, corrected trailing-edge fill (f7f18809); no environment override reaches it. Code: the frozen snapshot of 137b3dff. Health: the gates of T126 (`logs/l5_twoway/t126/<case>/gates.json`, all pass; L280); a run with a failed gate has no value.

## 2. The rigid twin (measured first; job 11800472)

Everything the reading takes from a twin, corrected mesher (f7f18809, `rigid_n20.json`, `rigid_n30.json`) against the pre-fix twins the closing table used (`t23/rigid_cone_N20_t23.json`, `t69/rigid_cone_N30_t69.json`; nodal: `t65/measure.json`, `t69/nodal/measure.json`); `twins.json`:

| quantity | N20 | N30 |
|---|---|---|
| nodes / elements | equal | equal |
| strip radii, reference twist, twist sense | identical (0) | identical (0) |
| thrust, torque, power, CCBlade integral (relative) | <= 2.2e-16 | 0 |
| thrust, nodal (relative) | 0 | 0 |
| torque = power, nodal (relative) | -2.3e-7 | -3.7e-7 |
| effect on D1 = D2 (pp) | about 2e-5 | about 4e-5 |

So the pre-fix twins would have given the same rows (largest effect 4e-5 pp against a 0.2 pp resolution); T126's W rows, read with them, stand. The corrected twins are used all the same.

**Rule (parent's, pre-set):** a row computed with a twin from another mesher revision is labelled as such and not classed. All rows of this table use the corrected-mesher twins `rigid_n20.json` / `rigid_n30.json`, so the rule removes none.

## 3. Rows, definitions, references, bands, classes: UNCHANGED from L216 / T92 / T107

| rows | quantity and definition | function | band, class |
|---|---|---|---|
| P1, P2, P3 | rotor power, torque, thrust, flexible: CCBlade integral of `bem_report.csv` | `tools/l5tw_t5_report.py:run_means`, `compare` -> `l5tw_t47_rebase.py:build_rows` | 5 %: PASS / RED+ / RED- |
| R1, R2, R3 | the same, rigid twin (CCBlade integral at zero displacement) | `l5tw_t5_rigid.py:rigid_record` quantities, `l5tw_t128_read.py:cmd_rigid` | 5 % |
| F1, E1 | tip flap, tip edge on the reference axis at z = 117 m, blade frame, mean of the snapshots 54 / 56 / 58 / 60 s | `l5tw_t5f_core.py`, `l5tw_t5f_report.py:common_ours` | 5 % |
| D1, D2, D3 | flexible minus rigid power, torque, thrust in % of rigid, **nodal resultants at X + U** on both sides (L169, L176) | `l5tw_t65_nodal.py:definition_rows` | attribution, no percentage band: `not resolved` if abs(gap) <= 0.2 pp, else `resolved+` / `resolved-` (L185 (1)) |
| D1 - D3 diag | the same deltas from CCBlade's integral, diagnostic lines, not verdict rows | the same, `ccb` | the same words, no verdict |
| W1, W2 | elastic section twist at 0.6 R, 0.8 R, as fed to the BEM | `run_means`, `l5tw_t5_core.py:at_rR` | `diag` colour against 5 % (`l5tw_t92_pred.py:row_class`) |
| W3 | the same at 0.95 R | the same | **listed, NOT CLASSED**: no converged section twist there (L274). L216 classed it |

* One defect of the existing chain, stated and not repeated: `l5tw_t47_rebase.build_rows` takes "ours" of R1 - R3 from a constant in `logs/l5_twoway/t44/dt_refs5.json`, whatever rigid record is passed. Here R1 - R3 come from the corrected twins. The quantity is the same.
* Reference: OpenFAST with the BeamDyn blade **style 0R** (always named 0R), `q0.style0R` of `logs/l5_twoway/t92/closing_table.json`, with the T92 flags (control CO not met as pre-set; K symmetrised at eta 0.50; Richardson of four DT; one SONATA build per station).
* Gap = ours - 0R; relative difference = 100 (ours / 0R - 1). Classes by `l5tw_t107_read.py:reread` -> `row_class`, called, not copied. `PASS` = L216 PASS; `resolved+-` = L216 RESOLVED GAP; a W colour outside the band = L216 DECLARED. L216's sub-status (PARTLY / NOT EXPLAINED) rests on term studies of the pre-fix fields: **it is not re-issued here for any row**.
* Window: last whole revolution to t = 60 s (60 / 7.56 s): every window for P and D, every fourth for W; the four snapshots for F1 and E1.

## 4. Mesh

d_mesh = abs(N30 - N20) for every row, both estimators. For 5 % rows also as a share of the band, for D rows as a share of the 0.2 pp resolution. Beside it the S6 band (1 % of N30; 0.2 pp for deltas; `l5tw_t69_mesh.py:s6`). Two meshes are a difference, not a convergence proof: no row is called converged. A row whose class differs between N20 and N30 is reported with both classes and called mesh-open. A row is classed only if every input comes from the corrected mesher.

## 5. Wording limits (L280)

* The gap is a coupled difference: each code carries its own loads.
* W2 with `flat_cut`: +0.59 / +0.61 deg against RDzr, +0.5 .. +0.7 deg over reasonable twist definitions; mesh uncertainty to quote 0.04 deg (static, L274), not d_mesh.
* Ring W2 is not mesh-supported (d 0.116 deg): its colour is listed, nothing is stated from it.
* CCBlade root search: rows exist in `bem_root_failures.csv` (442 / 415 / 448 / 421 for ring_n20, cut_n20, ring_n30, cut_n30); **none on a converged iteration in the read window**. Never "no failures".
* L216 -> now moves the mesher, the code revision and (cut) the estimator. Cut minus ring on one mesh separates the estimator. Mesher and code revision are not separated by these four runs.

## 6. What was known, and predictions

Known before this file: W1, W2, W3 of all four runs (L279); from L280 the cut-minus-ring changes of thrust, torque and tip flap and the N20 -> N30 change of the tip node (-0.05 % cut, -0.37 % ring), but no level of P, D, F or E; the R rows (section 2). Predictions = L216 value + T93's gains (pp of D1 / D3 per deg: 0.455 / 1.636 at 0.6 R, 0.629 / 2.234 at 0.8 R, 1.011 / 1.175 at 0.95 R; `logs/l5_twoway/t95/t95_derived.out`) x the known twist changes. The gains are of the pre-fix N20 field.

| row | cut N20 | cut N30 | class predicted |
|---|---|---|---|
| D1 = D2 nodal (pp) | -4.10 (gap -0.25) | -4.17 (gap -0.32) | resolved-, near the 0.2 pp line at N20 |
| D3 nodal (pp) | -10.53 (gap +1.90) | -10.79 (gap +1.64) | resolved+, farther than L216 |
| P1, P2 (rel) | -0.01 % | -0.08 % | PASS |
| P3 (rel) | +2.9 % | +2.7 % | PASS |
| F1 (rel) | +3.8 .. +5.5 % | +3.8 .. +5.5 % | **not predicted**: more thrust pushes it to the 5 % line |
| E1 (rel) | within 1 % of L216 | the same | PASS |

A hit is: D within 0.1 pp, P within 0.3 %, F1 / E1 inside the range, class equal. A miss is reported as a miss.
