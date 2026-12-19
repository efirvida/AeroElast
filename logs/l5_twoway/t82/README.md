# L5 T82 (S5, S6; T78 user approval 2026-12-19 "Pruebas 1 a 4 (recomendado)"): the discretisation sensitivity of the reference q0 itself

Binding spec: `odd/tasks/l5-causal-study.md` section H.2 test 4 (copied verbatim in 3 below), with B.1, C.3, I and J. Feature document: `odd/tasks/l5-two-way.md` (read to `## Log`; entries L3, L127-L130, L137-L138, L180 and
`logs/l5_twoway/t68/README.md` 6.1, 7.1, 7.2 read). Written 2026-12-19, tree `cfd907ae` (clean at the start), BEFORE any number of this task was computed; never edited afterwards (a RESULT section is appended below).
No coupled shell run, no Rust rebuild, no tool of `tools/l5tw_t68_*.py` modified (imported only). Study md5 at the time of writing 755569c0bcc090393785631727f348af.

What was seen before this file was written, stated so that a hit is not mistaken for a prediction: the stored products of T68 (`bd_t64.json` keys and the 7.2 table of README 7), the `richardson` blocks of `logs/l5_twoway/t44/dt_refs5.json`
(observed orders 0.95-1.05, q0 values: found while locating the data), the BeamDyn source of the build (`/scratch/leahk/eduardo.donestevez/build/openfast-v5.0.0/modules/beamdyn/src`, read for the input format and the quadrature rules), and
format smoke runs of `beamdyn_driver` on a zero-load case that read the return code and the summary node counts only (no displacement number was read; they established that member_total > 1 is refused, 2.3).

## 1. The baseline discretisation q0 actually used (read from the deck files, not from memory)

q0 = the Richardson value of the T3 SONATA-BeamDyn flexible runs at DT 0.005 / 0.0025 / 0.00125 (L129, L130, L138; `logs/l5_twoway/t44/dt_refs5.json`, `dts` 0.01 / 0.005 / 0.0025 / 0.00125). The decks are
`$SCRATCH/l5_twoway/t44/ref_dt{010,005,0025,00125}/flex/` (`$SCRATCH` = /scratch/leahk/eduardo.donestevez). `BeamDyn.dat` is byte-identical in the four (md5 9c253062a921e9930edbf6d89077b807), the blade file too
(md5 aa5da1fb472aa4465096d9a2de23439f = `logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat`, 26 stations). From `ref_dt00125/flex/BeamDyn.dat`:

| item | value in q0's deck |
|---|---|
| `member_total` (elements) | 1 |
| `kp_total` | 50 key points (one member, 50 key points; z 0 .. 117 m, the same 50 rows as the repository deck) |
| `order_elem` | 10 (11 GLL nodes) |
| `quadrature` | 2 (trapezoidal) |
| `refine` | 2 (51 quadrature points = 26 blade stations refined by 2) |
| `rhoinf` | 0; `QuasiStaticInit` True; `n_fact`, `DTBeam`, `NRMax` (10), `stop_tol` (1e-5) DEFAULT |
| coupling (run.fst) | ModCoupling 3, InterpOrder 2, RhoInf 1.0 (glue code), DT 0.01 / 0.005 / 0.0025 / 0.00125 |

The T68 BeamDyn chain (`tools/l5tw_t68_bd.py run` -> `tools/l5tw_t53_bd.py`, repository deck `IEA-15-240-RWT_BeamDyn.dat` converted by `diagnose_radii_beamdyn.write_deck`, SONATA properties spliced in, standalone
`beamdyn_driver`) writes a `bd_primary.dat` with exactly these discretisation lines (checked on the stored case `$SCRATCH/l5_twoway/t68/bd/up4_t64_all_nl/bd_primary.dat`: order_elem 10, quadrature 2, refine 2, member_total 1, kp_total 50,
key-point block identical to q0's, rhoinf 0, QuasiStaticInit True). So the baseline variant V0 of this task is q0's discretisation; the tool re-checks this at run time against the q0 deck (a gate, 4).
Differences between the chain and q0 that are NOT discretisation and are not varied here: the load enters as 236 point-load rows moved onto the GLL nodes (`l7c_cone_beamdyn.snap_rows_to_nodes`, moment-conserving) in the chain,
as AeroDyn distributed loads at the quadrature points in q0; the state read is the quasi-static initialisation row (dynamic start, gen-alpha irrelevant).

## 2. Instrument facts that fix the variant list (from the BeamDyn source, read before any number)

1. `order_elem` sets (a) the polynomial order of the displacement field and (b) the polynomial least-squares fit of the key-point curve (`BeamDyn.f90` `InitializeNodalLocations`, parameter = z), so a lower order also coarsens the pre-bend geometry.
2. In the T68 chain the point loads are moved onto the GLL nodes of the single element of the variant's order (`set_root_orientation` -> `snap_rows_to_nodes`, order read from `bd_primary.dat`): the load lumping changes with `order_elem`.
3. `refine` changes the number of quadrature points ((26 - 1) x refine + 1) and the section-property interpolation between the 26 stations (`BeamDyn.f90` 369-390); the output nodes of the trapezoidal rule are the quadrature points.
4. **Element count with the trapezoidal rule is not possible**: `BeamDyn_IO.f90:1546` "Trapzoidal quadrature only allows one member (element)" is a fatal error. A multi-element q0 variant exists only with `quadrature` 1 (Gauss-Legendre), which also changes the
   quadrature rule and the output nodes (GLL nodes, not quadrature points). The element-count variants below are therefore a Gauss family G1 .. G4 (order 10 per element, element boundaries at key-point indices, kp_member counts
   sum to kp_total + member_total - 1), with the one-element Gauss control G1 beside them so the rule change and the element count are separate lines. This is the worker's reading of "element count around the values q0 used"; it is
   an open question for the parent (the user may prefer to drop it).
5. Output node positions: trapezoidal = the stored convention of the chain (`twist_p1.Deck`: blade stations refined by `refine`, placed on the key-point polyline by arc fraction; it reproduces `bd_t64.json` `z`; it differs from the
   source's z = 117 eta by at most 0.076 m, a floor reported in the RESULT); Gauss = GLL nodes of each element at z = z_first + (g + 1)/2 (z_last - z_first) (z is the fit parameter, exact), read at the stations by the Lagrange polynomial of the element
   through its nodes (the field itself), the tip being the last node.

## 3. The PRE-SET reading: H.2 test 4 of the study, copied verbatim (the header row of the table is repeated for the columns)

| # | test | hypotheses separated | predicted outcome (numbers / signs written beforehand) | cost | stop rule |
|---|---|---|---|---|---|
| 4 | **q0's own discretisation**: BeamDyn standalone under the stored loads (T68 chain, 29 s per read) with order_elem / refine / element-count variants, plus the DT -> 0 order check on the stored runs | reference uncertainty of F1 / E1 / W3 | F1 / E1 change <= 0.5 %, W3 <= 0.05 deg; if W3 > 0.15 deg the 0.95 R reference is discretisation-limited (T3: static twist depends on order / refine because GJ falls to 7e4 N m^2 at the tip) | seconds .. minutes, login node | one table |

Spec of this unit (user / parent task, verbatim where quoted): "vary order_elem, refine and element count around the values q0 used, and report tip flap (F1), tip edge (E1) and twist at 0.6 / 0.8 / 0.95 R (W1-W3) for each variant;
plus the DT -> 0 order check on the stored OpenFAST runs that q0 was extrapolated from". "No band is changed; a discretisation-limited reference is a finding to report, not a reason to move a tolerance."

### 3.1 How the pre-set is applied (fixed now)

* Quantities, all in the T68 definitions of `bd_read.md` (BeamDyn frame): F1 = tip flap (TDx of the last node, z = 117 m, m); E1 = tip edge (TDy, last node, m); W1 / W2 / W3 = `RDzr` (deg, nose-down negative) at r/R 0.6 / 0.8 / 0.95,
  z = x R - hub with R = 120.97 m and hub = 3.97 m, by linear interpolation of the nodal profile (trapezoidal) or the element polynomial (Gauss). Total state at full load = base + (loaded - base)/s as T53 / T68.
* The pre-set is applied to the NONLINEAR state (s = 1): q0 is OpenFAST's nonlinear BeamDyn. The linear state (s = 0.01, the BDlin of T68's linear-stiffness term) is reported beside it with the same arithmetic and is not read against the pre-set.
* "Change" = variant - V0 under the same stored loads (field t64 = the mean nodal loads of run 11790528, `logs/l5_twoway/t64/long/means.npz`, N20, one mesh): F1 / E1 in % of V0's value, W in deg. Within = |F1|, |E1| <= 0.5 % and |W3| <= 0.05 deg.
  W3 between 0.05 and 0.15 deg: "outside the 0.05 deg line, not discretisation-limited by the pre-set"; W3 > 0.15 deg: "the 0.95 R reference is discretisation-limited" (pre-set sentence). W1 and W2 have no pre-set line: reported only.
* The sentence about the reference is read over the whole variant list as written. Beside it (an annotation, not a different reading) the same table is split into REFINEMENTS of q0 (O12, O14, R4, R8, O14R4) and COARSENINGS / rule changes
  (O6, O8, R1, G1 .. G4), because "limited" by a coarser variant and by a finer one are not the same finding.
* Any variant whose instrument checks fail (4) or whose run fails is reported as failed and excluded from the reading; no variant is retried with other settings.

### 3.2 The DT -> 0 order check (read from the stored OpenFAST runs through `dt_refs5.json`; no OpenFAST rerun)

Per quantity (F1 / E1 / W1-W3, flex, the rows `tip_flap_m/flex`, `tip_edge_m/flex`, `twist_0.6|0.8|0.95/flex`): the four stored values at DT 0.01 / 0.005 / 0.0025 / 0.00125; the observed order of the two consecutive triples,
p = log2((v_a - v_b)/(v_b - v_c)); q0 as stored = `richardson.q0_last` = `l5tw_t44_steady_twin.richardson` of the last triple (DT 0.005 / 0.0025 / 0.00125: the extrapolation with the OBSERVED order, first order if p <= 0.05); recomputed here from the
four values with that same function (it must reproduce the stored value to 1e-9), together with `q0_prev` (previous triple), the first-order value 2 v(0.00125) - v(0.0025), and the remaining shift q0_last - v(0.00125).
Reading, written now and AFTER the stored orders 0.95-1.05 had been seen (so it is not blind): the lines of 3.1 are applied to the extrapolation, i.e. to max(|q0_last - q0_prev|, |q0_last - first_order|): F1 / E1 <= 0.5 % of the value and W <= 0.05 deg
is "the extrapolation does not move the reference beyond the pre-set lines"; no band is put on p itself (it is reported). These lines are the worker's choice (the study gives the DT check no number); the parent may replace them.

Erratum of this file, made BEFORE any number of this task existed (the first draft of 3.2 called q0_last a first-order Richardson value and asked to reproduce it with p = 1; `richardson_pairs` of `tools/l5tw_t44_steady_twin.py` shows
q0_last uses the observed order and `first_order` is a separate field): the paragraph above is the corrected one.

## 4. Variants, gates and products

Variants (chain = the T68 chain; loads = field t64; V0 = q0's discretisation):

| id | quadrature | order_elem | refine | elements | purpose |
|---|---|---|---|---|---|
| V0 | trapezoidal | 10 | 2 | 1 | baseline (q0) |
| O6, O8, O12, O14 | trapezoidal | 6, 8, 12, 14 | 2 | 1 | order (field, geometry fit, load lumping) |
| R1, R4, R8 | trapezoidal | 10 | 1, 4, 8 | 1 | refine (quadrature points, property interpolation) |
| O14R4 | trapezoidal | 14 | 4 | 1 | finest of the list |
| G1, G2, G3, G4 | Gauss-Legendre | 10 per element | n/a | 1, 2, 3, 4 | element count (only possible with Gauss, 2.4); G1 = rule control |

Per variant three BeamDyn runs (no load = base, s = 1, s = 0.01), `QuasiStaticInit` row, 7.56 rpm, root coned up 4 deg, as T53 / T68. Nothing else of the deck is changed (stop_tol, NRMax, DTBeam stay DEFAULT).

Gates (a failed gate is reported as failed, and withdraws what it guards):
* G-D1 (baseline = q0's discretisation): the discretisation lines and the 50 key points of the chain's `bd_primary.dat` of V0 equal q0's `BeamDyn.dat`.
* G-D2 (baseline reproduces T68; "to its recorded tolerance" = G-A2 of README 6.1, relative 1e-6, `l5tw_t68_bd.GATE_A2_REL`): V0 through this task's tool reproduces `logs/l5_twoway/t68/bd_t64.json` cases `t64_all_nl` and `t64_all_lin`
  (flap, edge, rdzr at 0.6 / 0.8 / 0.95 R, and the whole profile of flap / edge / rdzr / axial), and `z`. T68 obtained 0.0 for its own gate on this node. If it fails nothing below is read.
* G-D3 (every variant): the node count of the output equals the expected one (summary and header), and the rows handed to the driver carry the baseline's resultant force (relative 1e-9) and root moment (relative 5e-3), the G-A3 limits.
* G-D4 (tool): its pure helpers have RED-then-GREEN tests (`tools/tests/test_l5tw_t82_disc.py`).

Products (all under `logs/l5_twoway/t82/` unless noted): `bd_variants.json` (per variant, per state, per quantity), `table.md` / `table.json` (one table), `dt_check.json` / `dt_check.md`, job logs, `tests_red.out`, `tests_green.out`,
RESULT section appended below, `log_entry_proposed.md`. Tool `tools/l5tw_t82_disc.py`, tests `tools/tests/test_l5tw_t82_disc.py`, job script `scripts/slurm/l5_t82_bd.sbatch`. BeamDyn cases under `$SCRATCH/l5_twoway/t82/` (outside the repository).

## 5. Stop rule

One table (3.1 arithmetic, 3.2 for the DT check), read against the pre-set exactly as written, then stop. No band, tolerance or pre-set reading is changed; a discretisation-limited reference is reported as a finding.

## 6. ADDENDUM 1 (written 2026-12-19 after the zero-load plumbing diagnostics and BEFORE any load-case number; sections 1-5 are not edited)

The plumbing tests of the tool (`tools/tests/test_l5tw_t82_disc.py`, zero load, rotating 7.56 rpm, node counts only; one extra read of the collocated joint node of a zero-load G2 case to see that the two copies are equal) found three things that change the list and the node bookkeeping:

1. **The driver's first dynamic step does not converge for the rotating multi-element Gauss meshes at the chain's driver dt 0.01** (zero load, root coned 4 deg, 7.56 rpm): "BD_DynamicSolutionGA2: Solution does not converge after the maximum number of iterations" for G2 and G3 at
   order 10, for G3 / G4 at order 6 and G2 / G3 at order 8; G1, G2 at order 6, V0, R1 and O12 converge at 0.01; G2, G3 and G4 at order 10 converge at dt 0.001 (and G2 at 0.0001); the static (non-rotating) G2 case converges. The state this task reads is
   the QuasiStaticInit row at t = 0 (output before any dynamic step), which does not depend on the driver dt. Decision: the Gauss family G1 .. G4 runs at driver dt 0.001, the trapezoidal family at the chain's 0.01 (so V0 stays exactly the stored chain),
   and two CONTROLS are added that measure the dt independence directly instead of assuming it: **V0dt** (V0 at dt 0.001) and **G1dt01** (G1 at dt 0.01). They are not read against the pre-set. A difference of V0dt from V0 beyond the G-D2 limit (relative 1e-6) is reported
   as an instrument finding and the Gauss rows are then flagged "read depends on the driver dt". The driver dt is a driver setting, not a deck setting: README 4's "nothing else of the deck is changed" stands.
2. The Gauss output has `order + 1` nodes per element and keeps the collocated joint node of consecutive elements twice (G2: 22 columns, summary `Number_of_nodes` 21 = order x elements + 1); `expected_node_count` and the node heights follow the driver's output
   (G-D3 also checks the summary's unique node count). README 2.5's "GLL nodes of each element" stands.
3. The variant list is 15 ids: V0, O6, O8, O12, O14, R1, R4, R8, O14R4, G1, G2, G3, G4 (as section 4) and the controls V0dt, G1dt01.

RED / GREEN of the tool: RED = `tests_red.out` (collection error `ModuleNotFoundError: l5tw_t82_disc`, the tests written first); three tests were corrected while turning GREEN because the instrument (not a pre-set) differed from what the test assumed: the sign of
dE1_pct (E1 is negative, the change is signed relative to |V0|), the Gauss node count (22 not 21, point 2) and the variant list (point 3); no pre-set line or threshold was touched.

# 7. RESULT (2026-12-19; sections 1-6 above are not edited)

Tree at the job `9f97b3bc` (the README was written at `cfd907ae`; the commit in between, T81, only adds its own files: none of the imported tools changed). Tools `tools/l5tw_t82_disc.py`, `tools/tests/test_l5tw_t82_disc.py`, `scripts/slurm/l5_t82_bd.sbatch` (not committed).
Job 11793465 (`sequana_cpu_dev`, `--ntasks=4`, COMPLETED, rc 0, 98.7 s of BeamDyn for 15 variants x 3 runs); the V0 gate was also run on the login node first (5.5 s, `bd_v0_login.json`). Products: `bd_variants.json`, `table.md`, `table.json`, `dt_check.md`, `dt_check.json`,
`job-t82_bd-11793465.out`, `tests_red.out`, `tests_green.out`. Mesh / loads: ONE field, `t64` (N20, run 11790528, 236 rows moved onto the GLL nodes of the variant), SONATA blade, 7.56 rpm, root coned 4 deg: no mesh convergence claim for the loads.

## 7.1 Gates

* G-D1 PASS: order_elem 10, quadrature 2, refine 2, member_total 1, kp_total 50, the 50 key points, rhoinf 0, QuasiStaticInit True of the chain's V0 `bd_primary.dat` equal q0's `BeamDyn.dat` (`ref_dt00125/flex`).
* G-D2 PASS: V0 through this tool reproduces `bd_t64.json` (`t64_all_nl`, `t64_all_lin`): whole profiles of flap / edge / rdzr / axial max relative difference 0.0, node heights 0.0 m, the stations 0.6 / 0.8 / 0.95 R max relative difference 0.0 (limit 1e-6; T68 itself obtained 0.0).
* G-D3 PASS for all 15 variants: output node count = expected (51, 51, 51, 51, 51, 26, 101, 201, 101, 11, 22, 33, 44, 51, 11) and the summary's element count (and, for Gauss, unique node count order x elements + 1); the rows handed to the driver carry the stored loads' resultant force to <= 6.1e-10
  (limit 1e-9; the 8-digit rows of the driver file set that level) and root moment to <= 5.8e-10 (limit 5e-3).
* Controls (not read against the pre-set): V0dt (V0 at dt 0.001) minus V0 and G1dt01 (G1 at dt 0.01) minus G1: max absolute difference of every profile, nonlinear and linear, 0.0. The state read does not depend on the driver dt (addendum 1 point 1 is empirically closed).
* Tests: RED `tests_red.out` (`ModuleNotFoundError: l5tw_t82_disc`), GREEN `tests_green.out` 40 passed (34 pure, 6 through the real driver at zero load), `ruff check` clean; the existing `tools/tests/test_l5tw_t68_bd.py` 27 passed (the tool imports, never edits, the T53 / T68 / L7C modules; it patches `l7c_cone_beamdyn.gll_eta` only inside `snapping_onto` and restores it).

## 7.2 The one table (BeamDyn nonlinear, s = 1, field t64; change = variant - V0; `table.md` has every column)

Definitions: F1 tip flap, E1 tip edge (m, BeamDyn frame, last node z = 117 m); W1 / W2 / W3 `RDzr` (deg, nose-down negative) at r/R 0.6 / 0.8 / 0.95; dF in % of |V0|, dW in deg.

| id | rule | order | refine | el | nodes | F1 [m] | dF1 [%] | E1 [m] | dE1 [%] | W1 [deg] | dW1 | W2 [deg] | dW2 | W3 [deg] | dW3 | F1 line (0.5 %) | E1 line (0.5 %) | W3 reading |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| V0 | trapezoidal | 10 | 2 | 1 | 51 | +14.92177 | +0.000 | -1.52888 | +0.000 | -0.90040 | +0.0000 | -2.42635 | +0.0000 | -3.81700 | +0.0000 | within | within | within |
| O6 | trapezoidal | 6 | 2 | 1 | 51 | +14.77612 | -0.976 | -1.51485 | +0.918 | -1.02834 | -0.1279 | -2.23427 | +0.1921 | -4.25462 | -0.4376 | outside | outside | discretisation-limited |
| O8 | trapezoidal | 8 | 2 | 1 | 51 | +14.83496 | -0.582 | -1.52106 | +0.512 | -0.90216 | -0.0018 | -2.43929 | -0.0129 | -3.92049 | -0.1035 | outside | outside | outside the 0.05 deg line, not discretisation-limited |
| O12 | trapezoidal | 12 | 2 | 1 | 51 | +14.98748 | +0.440 | -1.53384 | -0.325 | -0.90123 | -0.0008 | -2.41849 | +0.0079 | -3.74775 | +0.0693 | within | within | outside the 0.05 deg line, not discretisation-limited |
| O14 | trapezoidal | 14 | 2 | 1 | 51 | +15.01759 | +0.642 | -1.53516 | -0.411 | -0.90033 | +0.0001 | -2.41452 | +0.0118 | -3.70641 | +0.1106 | outside | within | outside the 0.05 deg line, not discretisation-limited |
| R1 | trapezoidal | 10 | 1 | 1 | 26 | +15.04417 | +0.820 | -1.54978 | -1.367 | -0.90951 | -0.0091 | -2.45443 | -0.0281 | -3.85249 | -0.0355 | outside | outside | within |
| R4 | trapezoidal | 10 | 4 | 1 | 101 | +14.89232 | -0.197 | -1.52405 | +0.316 | -0.89728 | +0.0031 | -2.41981 | +0.0065 | -3.80966 | +0.0073 | within | within | within |
| R8 | trapezoidal | 10 | 8 | 1 | 201 | +14.88500 | -0.246 | -1.52286 | +0.394 | -0.89676 | +0.0036 | -2.41821 | +0.0081 | -3.80783 | +0.0092 | within | within | within |
| O14R4 | trapezoidal | 14 | 4 | 1 | 101 | +14.98832 | +0.446 | -1.53036 | -0.097 | -0.89766 | +0.0027 | -2.41057 | +0.0158 | -3.70641 | +0.1106 | within | within | outside the 0.05 deg line, not discretisation-limited |
| G1 | gauss | 10 | - | 1 | 11 | +15.00043 | +0.527 | -1.52537 | +0.230 | -0.92289 | -0.0225 | -2.43528 | -0.0089 | -3.83232 | -0.0153 | outside | within | within |
| G2 | gauss | 10 | - | 2 | 22 | +14.98992 | +0.457 | -1.52203 | +0.448 | -0.90266 | -0.0023 | -2.37272 | +0.0536 | -3.64798 | +0.1690 | within | within | discretisation-limited |
| G3 | gauss | 10 | - | 3 | 33 | +15.04094 | +0.799 | -1.53036 | -0.097 | -0.90267 | -0.0023 | -2.39000 | +0.0363 | -3.62952 | +0.1875 | outside | within | discretisation-limited |
| G4 | gauss | 10 | - | 4 | 44 | +15.04376 | +0.817 | -1.53288 | -0.261 | -0.89893 | +0.0015 | -2.37810 | +0.0483 | -3.61599 | +0.2010 | outside | within | discretisation-limited |

The linear state (s = 1/100, the BDlin of T68) is in `table.md` (last three columns), not read against the pre-set: dF1 / dE1 / dW3 of the same variants: O6 -2.505 % / +1.136 % / -0.228 deg, O14 +0.593 / -0.344 / +0.043, R1 +0.842 / -1.353 / -0.009,
G2 +0.367 / +0.484 / +0.104, G4 +0.714 / -0.234 / +0.136.

## 7.3 Reading against the pre-set, exactly as written (README 3 / 3.1)

Pre-set: F1 / E1 change <= 0.5 %, W3 <= 0.05 deg; W3 > 0.15 deg => the 0.95 R reference is discretisation-limited. Observed, variant by variant (nonlinear state):

* F1 within 0.5 %: O12 (+0.44), R4 (-0.20), R8 (-0.25), O14R4 (+0.45), G2 (+0.46). OUTSIDE: O6 (-0.98), O8 (-0.58), O14 (+0.64), R1 (+0.82), G1 (+0.53), G3 (+0.80), G4 (+0.82).
* E1 within 0.5 %: O12 (-0.33), O14 (-0.41), R4 (+0.32), R8 (+0.39), O14R4 (-0.10), G1 (+0.23), G2 (+0.45), G3 (-0.10), G4 (-0.26). OUTSIDE: O6 (+0.92), O8 (+0.51), R1 (-1.37).
* W3 within 0.05 deg: R1 (-0.036), R4 (+0.007), R8 (+0.009), G1 (-0.015). Between 0.05 and 0.15 ("outside the 0.05 deg line, not discretisation-limited"): O8 (-0.104), O12 (+0.069), O14 (+0.111), O14R4 (+0.111).
  Beyond 0.15 deg ("discretisation-limited"): O6 (-0.438), G2 (+0.169), G3 (+0.188), G4 (+0.201).
* The pre-set prediction "F1 / E1 <= 0.5 % and W3 <= 0.05 deg" is therefore NOT met by the variant list as a whole, and the pre-set sentence is **TRUE as written: the 0.95 R reference (W3) is discretisation-limited**, carried by O6 (a coarsening of q0) and by G2 / G3 / G4
  (the element-count variants, which BeamDyn only allows with the Gauss rule). No variant that keeps q0's rule and refines it (O12, O14, R4, R8, O14R4: the annotation split of 3.1) reaches 0.15 deg: the largest is +0.111 deg (O14, O14R4).
* The annotation split of 3.1 put G1 .. G4 with the "coarsenings / rule changes". The control G1 (Gauss, one element, order 10) is within every line (F1 +0.53 % is the one exception, just outside), so the change of rule alone does not move W3; the element count does: G2 / G3 / G4 minus G1 = +0.184 / +0.203 / +0.216 deg in W3
  (and -0.07 / +0.27 / +0.29 % in F1, +0.22 / -0.33 / -0.49 % in E1). In substance they are refinements of q0 in element count; the pre-set arithmetic against V0 was applied as written.
* Not in the pre-set, stated as observed: W3 changes monotonically with the element order at fixed refine 2 and is not settled at order 14: -4.255 (O6), -3.920 (O8), -3.817 (V0), -3.748 (O12), -3.706 (O14) deg, increments 0.334, 0.104, 0.069, 0.041; F1 likewise rises 14.776, 14.835, 14.922, 14.988, 15.018 m.
  W3 of the Gauss element-count variants (-3.648, -3.630, -3.616 deg) lies beyond O14. The refine axis is settled at refine 4 (R4, R8 within 0.01 deg and 0.25 %). The size of V0's distance to these refined values (+0.11 .. +0.20 deg in W3) is of the order of the T68 term "loads + closure" of W3 (-0.146 deg,
  README T68 7.2); this is a juxtaposition of sizes, not an attribution.
* Node-height convention floor (README 2.5): W1 / W2 / W3 of V0 read at the source's heights z = L eta instead of the chain's: -0.90356 / -2.43109 / -3.81865 against -0.90040 / -2.42635 / -3.81700 deg (differences 0.003 / 0.005 / 0.002 deg, an order below the 0.05 line); the tip values do not depend on it.

## 7.4 The DT -> 0 order check (README 3.2; `dt_check.md`; the stored OpenFAST runs, no rerun)

q0 recomputed with `l5tw_t44_steady_twin.richardson` reproduces the stored `q0_last` to 1e-9 in all five rows. Observed orders (previous triple / last triple): F1 0.998 / 1.041, E1 0.996 / 1.048, W1 0.945 / 0.990, W2 0.951 / 1.010, W3 0.950 / 0.949 (first order, as assumed).
Remaining shift q0 - v(DT 0.00125): F1 -0.00419 m (0.028 % of the value), E1 +0.00073 m (0.047 % of |E1|), W1 +0.00006, W2 +0.00017, W3 +0.00014 deg. Spread of the three extrapolations (q0_last, q0_prev, first order): F1 0.00052 m (0.0035 %), E1 0.00011 m (0.0072 %), W1 / W2 / W3 0.000008 / 0.00003 / 0.000009 deg:
all within the lines of 3.2. The time-step extrapolation is not where the reference uncertainty of F1 / E1 / W1-W3 sits; the spatial discretisation of 7.2 / 7.3 is larger by two orders (W3: 0.0001 deg against 0.1 - 0.2 deg).

## 7.5 NOT SHOWN

* q0's own load transfer was not varied: q0 applies AeroDyn distributed loads at the quadrature points; this chain moves 236 point-load rows onto the GLL nodes of the variant (moment-conserving), so the `order_elem` rows contain the load lumping onto 7 .. 15 nodes (O6 .. O14) together with the field and geometry order.
  The sensitivity here is that of THIS chain, a proxy for q0, not q0's own; no OpenFAST coupled run with another `order_elem` / `refine` exists (none was run: out of scope of this task).
* The element-count rows need the Gauss rule (BeamDyn refuses > 1 member with the trapezoidal rule, `BeamDyn_IO.f90:1546`, README 2.4): they are measured with another quadrature rule, other output nodes (GLL nodes, 5 .. 20 m apart, read by the element polynomial) and driver dt 0.001. Not verified independently: the polynomial reading of the Gauss
  stations, and the location of the loads in multi-element meshes (the load nodes use the arc fractions of the key-point polyline for the element boundaries, BeamDyn's `member_eta` is computed from the fitted curve; the difference was not computed). G-D3 checks the rows handed to the driver, not where BeamDyn puts them.
* One load field, one mesh (N20): the sensitivity was not repeated on the T51 field or another mesh; no order above 14, no refine above 8, no Gauss order other than 10, element counts above 4; `stop_tol` / `NRMax` (solver tolerance) not varied; W3 is not settled in `order_elem` at 14, so the converged value of the chain is NOT shown.
* The linear state was not read against the pre-set. The tangent-twist definition was not computed (only `RDzr`, the definition of the T68 rows).
* No independent review. Nothing was committed or pushed; no band, tolerance or pre-set was changed.

## 7.6 Open questions for the parent / user

1. Element count: keep the Gauss family as the reading of "element count" (BeamDyn forbids it with q0's rule)? If not, G2 .. G4 should be dropped from the sentence of 7.3; then the sentence is carried by O6 alone (a coarsening) and the refinements of q0 stay below 0.15 deg.
2. W3 is not converged in `order_elem` (increments 0.10, 0.07, 0.04 deg): is an OpenFAST coupled rerun of q0 with `order_elem` 12 / 14 (or the Gauss multi-element deck) wanted to measure q0's own sensitivity, including AeroDyn's load transfer? Not run here.
3. How should "discretisation-limited" enter the L5 rows: the T68 W3 terms (box_skin gap +0.342 deg = nonlinearity +0.448 + loads and closure -0.146) are of the size of the spread found here (+0.11 .. +0.20 deg). Reported, not decided.
