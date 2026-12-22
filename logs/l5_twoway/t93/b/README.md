# L5 T93b PRE-SET (written 2026-12-22 BEFORE any new number; sha256 in `preset_sha256.txt`; never edited afterwards)

T93b = the one measurement of `logs/l5_twoway/t93/TERMS.md` section 8 that decides D3: the T80-type AeroDyn run on OUR field with one channel of the deformation replaced. Specs S5 S12 S13 S14 (as T93). `RULE.md` of T93 (sha256 `93411299107422d187b2c6364cd79a4d0f62fd201d73315aedcdd4e99f0449ae`) is NOT edited and is the rule of section 7 below. Nothing here touches an existing tool, test, source, default, anchor, band, tolerance, registry, store row or the feature document; the new tool is `tools/l5tw_t93_swap.py`, which IMPORTS (does not edit) `tools/l5tw_t80_reverse_swap.py`, `l5tw_t31_openfast_twin.py`, `l5tw_t5d_defs.py`, `l5tw_t4_shape.py`.

What I had READ before writing (declared): the whole of T93 (TERMS sections 2.2, 3, 8; `terms_numbers.json`), T80 / T80b (tool, README, stored `rebuild.json`, `field.json`, `t80b.json`), T83 `reads_n20.json`, T92 `bd_R.json`, `closing_table.json`, the T31 `field()` / `ad_blade_text` / `bd_main_text` code. I had NOT computed any number of this task. The predictions below are arithmetic on `terms_numbers.json` (stored).

## 1. What is measured, and the question

D3 (flexible-minus-rigid thrust, pp of rigid, OpenFAST's own channels `RtAeroFxh`) of AeroDyn on a fixed geometry, N20, one mesh. Stored: none-replaced twin (T80) D3 -10.613475, D1 = D2 -3.581088; q0 style 0R D3 -12.428735, D1 -3.842061 (T92 `closing_table.json`, flags of T92 carried: control CO not met as pre-set, K at eta 0.50 symmetrised, SONATA mesh 400 one build per station); q0 style 0 D3 -12.359600, D1 -3.914183. The T93 undivided term "deformation seen by AeroDyn" = D3(none) - q0 = +1.8153 pp (0R), +1.7461 (style 0). Question: how that +1.815 pp divides over the channels flap, edge, twist (and axial), and, in the RULE 5 kinds, into F-nl (the nonlinearity the shell lacks) and I-read (the ring read of the trailing-edge panel), measured IN AeroDyn's frame.

## 2. Instrument and settings (all from T80, none changed)

OpenFAST v5.0.0 (`T31.OPENFAST`), fixed-geometry twin built by the T80 recipe (`T31.ad_blade_text`, `T31.bd_main_text`, `ElastoDyn` / `run.fst` of the T31 rigid deck, the `AeroDyn15.dat` of `T31.AD_FLEX_DECK` with node outputs `Fxp Fyp Fzp Mxp Myp Mzp Toe STVx STVy STVz`), `ModCoupling 1`, DT 0.01, `TStart 44`, window = the last whole revolution (`last_rev_mask`), 3 blades, UA_Mod 3, BEM_Mod 1, 10.59 m/s, 7.56 rpm, tilt -6, precone -4, reference sweep kept, root node pinned to 0 in every channel. D from OpenFAST's own channels (`case_data`, `d_pp`). The rigid twin is T80's stored one (`$SCRATCH/l5_twoway/t80/rigid/run.out`; G-T80c control PASS in T80), NOT re-run: every D here is flexible-twin over that rigid twin.

OUR field = `logs/l5_twoway/t80/field.json` (what the production participant of run 11790528 hands the BEM for the mean field, N20, `means.npz`, snapshot snap60; 53 strips; G-T80a PASS in T80), on the AeroDyn nodes by `strips_to_ad_field` (PCHIP, root 0). The ring-read twist is fed as it is.

REFERENCE field (the "replacement") = OpenFAST's OWN flexible run on the blade of the column, DT 0.00125, last whole revolution: column A (style 0R) `$SCRATCH/l5_twoway/t92/runs/flex_dt00125/flex/run.out`; column B (style 0) `$SCRATCH/l5_twoway/t84/style0/ref_dt00125/flex/run.out`; built exactly as T31's `field()`: flap and edge from the BeamDyn node means `B1N###_TDxr / TDyr` on `z_qp` -> AeroDyn nodes by `shape_at`, axial = `inextensible_axial(z, BlCrvAC, flap, edge)`, twist = `Theta - BlTwist` of the AeroDyn nodes, root node set to 0. Edge sign +1 (the BlSwpAC sense in which T80's field carries our edge, tip -1.42 m toward the leading edge; BeamDyn TDyr has the same sign).

Mesh statement (AGENTS rule 9): our field is the N20 field t64, one mesh; nothing is converged; the reference is OpenFAST's own (DT 0.00125, finest of the T92 / T84 ladders, not the Richardson q0; its D is reported beside q0).

## 3. The runs (flexible twins only; each deck differs from the none-replaced deck ONLY in the channels named)

| id | AeroDyn sees | tag |
|---|---|---|
| none | our field, nothing replaced (T80's flexible twin, rebuilt from the same inputs) | control C0 |
| flap | flap = reference (A), edge, axial, twist = ours | channel |
| edge | edge = reference, rest ours | channel |
| twist | twist (`tw_ad`) = reference, rest ours | channel |
| axial | axial = reference, rest ours | channel |
| all | flap, edge, axial, twist = reference A | control C1 |
| V-a | twist = ours + sense x (box_skin read - production ring read) per strip (T83 `reads_n20.json` profiles, sense = -1.0 mesh -> BEM), rest ours | TERMS section 8 |
| V-b | flap, edge, axial, twist of ours + (BDnl - BDlin) of the 0R blade at the same loads (`logs/l5_twoway/t92/bd_R.json`, cases `t64_all_nl` / `t64_all_lin`, BD nodes -> AeroDyn nodes by `shape_at`, root 0; the twist increment in the BEM sense = sense x RDzr increment), rest ours | TERMS section 8 |
| all_s0 | as `all`, with the reference field of column B (style 0) | control C1' (style 0 beside) |

Nine OpenFAST runs, one job (RULE of this task: fewest jobs). V-b is applied on the production (ring-read) twist: the increment is the nonlinearity of the beam and is read-independent (TERMS 3 derives it as a term of the BeamDyn pair); the "box_skin read" wording of TERMS 8 for V-b named the comparator that defines the term and is not used to rebuild the field.

## 4. Controls and gates (stated before any number; a failing gate withdraws the numbers it guards, nothing is retuned)

* C0 (none = T80): the blade file of `none` is byte-identical to T80's `flex` blade file (sha256 prefix `4e181e25885c16e6`), and D3 / D1 equal T80's stored `rebuild.json` `D_channel` (-10.613475 / -3.581088) within 1e-3 pp.
* C1 (all = reference): |D3(all) - q0 style 0R (-12.428735)| <= 0.2 pp (the D resolution, L185 (1)). The own-run D3 of the DT 0.00125 carrier is reported beside q0 (the q0 DT extrapolation is 0.0x pp). C1' the same for `all_s0` against q0 style 0 (-12.359600). If C1 FAILS the instrument offset delta_inst = D3(all) - q0 is reported as a term of kind U (RULE 3) and the class reading uses it; the per-channel effects stay differences within the twin.
* G-B4' per flexible run: OpenFAST's `RtAeroFxh` / `RtAeroMxh` rebuilt from its node outputs, D within 0.05 pp and each value within 0.05 % (T80's gate, `rebuild_gate`).
* G-field per run: the imposed `Theta` equals the deck's field at the AeroDyn nodes (`field_imposed_check`, T80 value 0.0003 deg; limit 0.005 deg), and every run terminates normally with the full window.
* LAG gate (T80's G-T80b FAILED as pre-set: the raw ratio measures the rigid-body kinematics of swept nodes, `y cos(c) / z`, and the net statistic of T80's own section 5.2 vanished: -0.0022 / -0.0026). THIS run uses the NET statistic (`artefact_check_kinematic`, `lambda_net`, |lambda_net| < 0.05, T44's own limit) as the gate, decided here BEFORE any number of this run; the raw statistic is printed and is NOT a gate. This is a change of T80's gate definition, declared as such.
* Additivity (not a gate): non-additivity s = (flap + edge + twist + axial effects) - (all - none), reported.

## 5. Predictions (from TERMS 3 / 8; arithmetic on stored `terms_numbers.json`; sign = change of D3 of the twin when the channel goes from ours to the reference; tier D, gain of AeroDyn on our chain 1.683 for D3 and 0.541 for D1, measured on the style-2 field, band +-50 %)

| run | predicted dD3 (pp), band | predicted dD1 = dD2 (pp), tier G |
|---|---|---|
| flap | +0.233 (+0.117 .. +0.350) | +0.141 |
| edge | -0.002 (|d| < 0.2) | -0.004 |
| twist | -2.029 (-3.043 .. -1.014) | -0.008 |
| axial | 0.000 (|d| < 0.2; our chain has no lever in thrust, G in the AeroDyn frame) | -0.158 |
| all | -1.798 (-2.70 .. -0.90); D3(all) = -12.41 against q0 -12.4287 | -0.029 (the reference needs -0.261: the chain does not predict D1 all-replaced) |
| V-a | +2.832 (+1.416 .. +4.249) | +0.623 |
| V-b | -2.668 (-4.001 .. -1.334) | -0.520 |

Non-additivity predicted |s| <= 0.2 pp (our chain's T73 additivity residual is 2e-4 pp; the AeroDyn frame is untested). The D1 columns are secondary and tagged G; the decision row is D3.

LINE THAT CONTRADICTS THE PREDICTION (any one suffices, each is reported): twist dD3 > -1.014 or of positive sign; flap dD3 outside +0.117 .. +0.350; |edge| or |axial| dD3 > 0.2; V-a dD3 outside +1.416 .. +4.249; V-b dD3 > -1.334 (including positive); |D3(all) - q0| > 0.2 (C1 fails); |s| > 0.2. The core claim is that the twist channel carries the deformation term and that the two terms inside it have opposite signs (V-a positive, V-b negative, each of order 2-3 pp): the prediction is contradicted in its core if V-a and V-b have the same sign or either is below 0.5 pp in magnitude.

## 6. What each measured number becomes (definitions, fixed now)

Contribution to g = ours - reference of a term = D3(none) - D3(variant) for a variant that REMOVES the term from our field: t_read = D3(none) - D3(V-a); t_Fnl = D3(none) - D3(V-b) = -dD3(V-b) is the contribution to g of the nonlinearity the shell lacks (V-b ADDS it to our field); t_U-rest = [D3(none) - q0] - t_read - t_Fnl (kind U; the axial, linear-section, closure, non-additivity and instrument offset live there). The other pieces of the D3 gap are those of TERMS 2.2 unchanged: I-hand -0.0081, I-dir -0.4799, F-aero -0.0579 (measured on our field, table-independent).

## 7. Reading rule: the class of D3 under RULE.md as it stands (computed by the tool's `classify`, a literal copy of RULE section 5 tested against the stored T93 classes)

Terms for D3 (column A, g = +1.2693, eps = 0.2): I-hand -0.0081 (I), I-dir -0.4799 (I), F-aero -0.0579 (F), F-nl = t_Fnl (F, tier M from V-b), I-read = t_read (I, tier M from V-a), U-rest (U, by difference; plus delta_inst if C1 fails). Then:

* FORMULATION LIMIT is NOT reachable for D3 whatever the outcome: I-dir (-0.4799, |t| > eps, tier M) is a hidden non-F term and clause 1 forbids it.
* OPEN DEFECT (implementation): iff I-read has the sign of g and |t_read| > 0.2, i.e. dD3(V-a) < -0.2 with t_read >= c_same (c = F-aero + t_Fnl taken only if positive).
* PARTLY: iff not the above and c_same = t_Fnl + F-aero > 0.2, i.e. dD3(V-b) < -0.258. The share c_same / g and the remainder are then reported; predicted outcome: t_Fnl +2.67, t_read -2.83 (opposite sign), U-rest about +1.5 .. +2.0: PARTLY, with the cancelling pair named.
* Otherwise (c_same <= 0.2, no dominating I term): NOT DECIDABLE if |U-rest| > 0.2 (its composition is not separated by this run), else UNCLASSED (RULE 5 has no clause for F present with the wrong sign and every piece measured): reported, not forced.
* The class is stated for column A; column B uses the same measured effects with q0 style 0 (g +1.2002; U-def +1.7461) and is labelled as derived (the V runs use the 0R-blade increments; the style-0 reference-field effect is measured by `all_s0` only).
* Order dependence stays flagged: only order O1 is measured; O2 exists for style 2 only.

## 8. Cost and execution

One job, `sequana_cpu_dev` (T80's two twins took 4 min 36 s together, job 11793475, so nine in parallel fit 19 min), `--ntasks=9` only, `TMPDIR=$SCRATCH/tmp/l5_t93b/job-<id>`, script `scripts/slurm/l5_t93_run.sbatch` never edited while pending or running; decks built on the login node by `tools/l5tw_t93_swap.py decks` in seconds (no OpenFAST on the login node). If the node is slower than recorded (T92 saw 4-6x on a dev node) and runs are killed, the unfinished ones are re-run in `sequana_cpu` and the second job is reported as a deviation. The tool is test-first (`tools/tests/test_l5tw_t93_swap.py`: RED before the implementation, GREEN after, T80's tests re-run as PRESERVE).
