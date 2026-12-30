# L5 two-way validation: rated, steady, shell coupled to the built-in BEM

Record of every result that closes step L5 two-way of the thesis validation plan
(`odd/tasks/thesis-validation-plan.md`) and of the configuration needed to reproduce it.
Written 2026-12-27 at the user's request ("registrar todos los resultados que validan nuestro
software y su configuracion para reproducirlos"). Feature document: `odd/tasks/l5-two-way.md`
(task T6; closure entry L317, user decision S28). Entries of that document are cited as `Lnnn`,
its specs as `Snn`, its tasks as `Tnnn`.

This document copies numbers; it defines none. Every number names the file it was copied from.
Where a file and a log entry disagree, the file is given and the disagreement is listed in
section 7.

## 1. Scope and statement

### 1.1 What was run

| item | value | source |
|---|---|---|
| turbine | IEA 15 MW, one blade model built from the official windIO v2 yaml `tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml` | `cases/l5_twoway_rated/t126_cut_n20/fluid.yaml` |
| operating point | rated: 10.59 m/s uniform inflow (shear exponent 0), 7.56 rpm fixed (0.7916813487046279 rad/s), pitch 0, yaw 0 | same file, `solid.yaml` |
| rotor geometry | tilt -6 deg, precone -4 deg (deck signs), hub radius 3.97 m, 3 blades, structure coned (`cone_structure: true`) | same files |
| excluded physics | tower off, wake model off, gravity off (deck configuration; gravity ON in the Zhou configuration, section 2.3) | S6; `solid.yaml` |
| structure | linear MITC shell, rotating frame, `K + K_G + K_SP`, Newmark, one blade clamped at the root | `solid.yaml` |
| aerodynamics | built-in BEM participant (CCBlade), fed back with the deformed twist, radius, precurve and presweep | `fluid.yaml` |
| coupling | two-way through preCICE, parallel-implicit, IQN-ILS, window 0.01 s, 60 s of simulated time | `precice-config.xml` |
| reference 1 | OpenFAST v5.0.0, BeamDyn + AeroDyn, BeamDyn blade "style 0R" (section 4.9) | `logs/l5_twoway/t92/` |
| reference 2 | Zhou et al. 2025, Energy 336:138488 (tilt 0, precone 0, gravity on) | `logs/l5_twoway/t71/README.md` section 2 |
| meshes | gmsh chord-scaled, N20 (33091 nodes / 33138 elements) and N30 (70681 / 70756), coupling mesh | `logs/l5_twoway/t128/RESULT.md` section 1 |

Every read is a mean over the end of the 60 s run: the last whole revolution (60 / 7.56 s) for
power, torque, thrust, deltas and section twist; the four solid snapshots at 54 / 56 / 58 / 60 s
for the tip displacements (`logs/l5_twoway/t128/README.md` section 3).

### 1.2 What L5 two-way validates

The mean (steady) response of the coupled model at one operating point, against OpenFAST
BeamDyn + AeroDyn row by row (section 2.1), and against Zhou et al. 2025 as a second, different
pair of methods (section 2.3): rotor power, torque and thrust; the flexible-minus-rigid deltas of
the three; tip flap and tip edge displacement; the elastic section twist at 0.6, 0.8 and 0.95 R.

### 1.3 What it does not validate

* Nothing dynamic: no transient, no frequency content, no gust, no unsteady inflow. The runs are
  time-marched to a steady state and only their end means are read.
* No resolved-flow coupling: the fluid side is a BEM, not a CFD or a free-wake solver.
* One operating point (rated). The second point (the Trigaux configuration, T118) is NOT part of
  the closing table. Its state, from L254 only: coupled runs N20 11797715 and N30 11797716
  completed; rows TG1 - TG7 read after the user adopted addendum 2 of that pre-set; TG1, TG2,
  TG3, TG6, TG7 PASS, TG4 and TG5 RESOLVED GAP with no cause assigned; TG3 is marked FRAGILE and
  "not to be cited as tip-twist agreement"; not independently verified; "nothing accepted".
  See L254 and `logs/l5_twoway/trigaux/STEP_B_RESULT.md` for its numbers.
* No tower, no wake, no controller (thesis plan: out of scope).
* Not a mesh-convergence proof: two meshes are a difference (section 2.2).
* Not the twist distribution outboard of 0.7 R (section 3, items C2 and D).

### 1.4 The closing statement

L317, "WHAT MAY BE SAID OF THE CODE (parent's wording for the thesis, to be the user's)",
verbatim:

> at rated, steady, uniform inflow, tower and wake off, the linear shell coupled two-way to the
> built-in BEM reproduces mean power, torque, thrust and tip deflections of the IEA 15 MW within
> 5 % of OpenFAST BeamDyn + AeroDyn and the effect of flexibility on torque and power within
> 0.3 pp, on two meshes; the section twist distribution differs by about 0.6 deg at 0.6 - 0.8 R
> for the reasons (B), (C1), (C2), quantified; nothing dynamic and no resolved-flow coupling is
> validated by L5.

(B), (C1) and (C2) are the declared limits of section 3. The closing table is accepted WITH the
compensation statement of section 3.4 attached (user decision S28, L317).

### 1.5 Decisions that fix the configuration

| decision | by | entry |
|---|---|---|
| acceptance bands: 5 % on mean power / torque / thrust and tip displacements; the deltas D1 - D3 are judged by attribution in pp of rigid with a 0.2 pp resolution, not by a percentage band | thesis plan step 5, user | S5, S13, L185 (1) |
| mesh band between N20 and N30: 1 % on values, 0.2 pp on deltas | carried from L5 one-way | S6 |
| D1 - D3 are the nodal resultants at the deformed positions `X + U`, flexible and rigid alike; CCBlade's integral is a diagnostic line | user | L169, L176 |
| production twist estimator `flat_cut` (key absent = `flat_cut`) | user | L281 |
| production load direction: dead load; the follower is a measured sensitivity | user | S23, L299 |
| the T128 table replaces the L216 table as the closing table | user | S21, L285 |
| closure with the declaration of section 3 | user | S28, L317 |
| `box_n30` read as a diagnostic outside the pre-set | user | S28, L318 |

## 2. Results

Common to every number of sections 2.1 - 2.2 unless a line says otherwise: corrected mesher
(commit f7f18809), frozen code of commit 137b3dff, deck configuration (tilt -6, precone -4,
gravity off), **twist estimator `flat_cut`**, **dead load** (no follower key), reference OpenFAST
BeamDyn style 0R. Columns "N20" and "N30" are the runs `cut_n20-11800099` and `cut_n30-11800097`;
each column comes from one mesh.

### 2.1 The closing table (T128)

Source: `logs/l5_twoway/t128/table.md` and `result.json` (tool `tools/l5tw_t128_read.py`,
pre-set `logs/l5_twoway/t128/README.md`); independently verified (L283); accepted by the user as
the closing table (S21, L285). **These files are on disk but not in git** (section 5.3).

Row definitions (`logs/l5_twoway/t128/README.md` section 3; unchanged from L216):

| rows | quantity, one line | torque / thrust definition |
|---|---|---|
| P1, P2, P3 | rotor power, torque, thrust of the flexible run, mean of the last revolution | CCBlade integral (`bem_report.csv`) |
| R1, R2, R3 | the same for the rigid twin (zero displacement), same case file | CCBlade integral |
| D1, D2, D3 nodal | flexible minus rigid power, torque, thrust, in % of rigid (written "pp") | **nodal resultants at `X + U`** on both sides: the verdict rows |
| D1, D2, D3 diag | the same deltas | CCBlade integral: diagnostic lines, no verdict |
| F1, E1 | tip flap and tip edge displacement on the reference axis at z = 117 m, blade frame, mean of the snapshots at 54 / 56 / 58 / 60 s | not applicable |
| W1, W2, W3 | elastic section twist at 0.6, 0.8, 0.95 R as fed to the BEM (the `flat_cut` read), mesh sense | not applicable |

Bands and classes: 5 % rows are PASS / RED+ / RED-. D rows have no percentage band: the gap is
`not resolved` if its magnitude is at most 0.2 pp, else `resolved+` / `resolved-`. W1 and W2
carry a diagnostic colour against 5 % (`diag`); W3 is listed and NOT CLASSED because no converged
section twist exists at 0.95 R (L274). Gap = ours - 0R. Relative difference = 100 (ours / 0R - 1).

| row (unit) | 0R | N20 | N30 | rel % N20 / N30 | gap N20 / N30 | band | class N20 / N30 |
|---|---|---|---|---|---|---|---|
| P1 power (MW) | +15.274 | +15.267 | +15.27 | -0.05 / -0.03 | -0.007036 / -0.004222 | 5 % | PASS / PASS |
| P2 torque (MN m) | +19.293 | +19.284 | +19.288 | -0.05 / -0.03 | -0.008889 / -0.005334 | 5 % | PASS / PASS |
| P3 thrust (MN) | +2.175 | +2.2323 | +2.2332 | +2.63 / +2.68 | +0.05724 / +0.05821 | 5 % | PASS / PASS |
| D1 nodal (pp) | -3.8421 | -4.1406 | -4.1225 | +7.77 / +7.30 | -0.2985 / -0.2804 | 0.2 pp resolution | resolved- / resolved- |
| D1 diag, CCBlade (pp) | -3.8421 | -3.5625 | -3.5447 | -7.28 / -7.74 | +0.2795 / +0.2973 | 0.2 pp resolution | resolved+ / resolved+ |
| D2 nodal (pp) | -3.8421 | -4.1398 | -4.1216 | +7.75 / +7.28 | -0.2977 / -0.2796 | 0.2 pp resolution | resolved- / resolved- |
| D2 diag, CCBlade (pp) | -3.8421 | -3.5625 | -3.5447 | -7.28 / -7.74 | +0.2795 / +0.2973 | 0.2 pp resolution | resolved+ / resolved+ |
| D3 nodal (pp) | -12.429 | -10.793 | -10.756 | -13.16 / -13.46 | +1.636 / +1.673 | 0.2 pp resolution | resolved+ / resolved+ |
| D3 diag, CCBlade (pp) | -12.429 | -10.313 | -10.274 | -17.02 / -17.34 | +2.116 / +2.155 | 0.2 pp resolution | resolved+ / resolved+ |
| F1 tip flap (m) | +13.608 | +14.202 | +14.197 | +4.37 / +4.33 | +0.594 / +0.5891 | 5 % | PASS / PASS |
| E1 tip edge (m) | -1.4343 | -1.4322 | -1.4338 | -0.15 / -0.04 | +0.002144 / +0.0005485 | 5 % | PASS / PASS |
| W1 twist 0.6 R (deg) | -0.97102 | -0.38704 | -0.38601 | -60.14 / -60.25 | +0.584 / +0.585 | 5 % (diag) | diag RED- / diag RED- |
| W2 twist 0.8 R (deg) | -2.5525 | -1.9603 | -1.9405 | -23.20 / -23.98 | +0.5923 / +0.612 | 5 % (diag) | diag RED- / diag RED- |
| W3 twist 0.95 R (deg) | -3.8499 | -4.2285 | -4.2142 | +9.83 / +9.46 | -0.3786 / -0.3643 | none | NOT CLASSED (L274) |
| R1 rigid power (MW) | +15.884 | +15.831 | +15.831 | -0.34 / -0.34 | -0.05345 / -0.05345 | 5 % | PASS / PASS |
| R2 rigid torque (MN m) | +20.064 | +19.996 | +19.996 | -0.34 / -0.34 | -0.06751 / -0.06751 | 5 % | PASS / PASS |
| R3 rigid thrust (MN) | +2.4837 | +2.489 | +2.489 | +0.21 / +0.21 | +0.005231 / +0.005231 | 5 % | PASS / PASS |

Reading notes, all from `logs/l5_twoway/t128/RESULT.md` section 3:

* The rel % of a D row is the relative difference of two deltas and is not a verdict; the D rows
  are read by their gap in pp.
* The gap is a coupled difference: each code carries its own loads.
* No classed verdict row changes class between N20 and N30, nor against the earlier table of
  L216. W3 was RED+ in L216 and is NOT CLASSED here; at +9.8 / +9.5 % it would still be RED+.
* CCBlade root-search failures: `bem_root_failures.csv` holds 415 / 421 rows (cut_n20, cut_n30),
  41 / 39 of them on converged iterations, the last of those at t = 0.49 s. The wording allowed
  is "none on a converged iteration in the read window"; never "no failures".
* Rigid twins (job 11800472) are those of the corrected mesher; they match the pre-fix twins to
  2.2e-16 or better in CCBlade's integral and to 3.7e-7 or better in the nodal torque
  (`logs/l5_twoway/t128/README.md` section 2).

The opt-in `ring` read on the same two meshes (runs `ring_n20-11800098`, `ring_n30-11800096`;
**twist estimator `ring`**, everything else equal), listed beside the table, same classes on
every row (`table.md`, columns "ring"):

| row | ring N20 / N30 | row | ring N20 / N30 |
|---|---|---|---|
| P1 (MW) | +15.274 / +15.272 | D3 nodal (pp) | -10.682 / -10.72 |
| P2 (MN m) | +19.293 / +19.291 | F1 (m) | +14.26 / +14.21 |
| P3 (MN) | +2.2349 / +2.2341 | E1 (m) | -1.4347 / -1.4345 |
| D1 nodal (pp) | -4.0984 / -4.1065 | W1 (deg) | -0.38433 / -0.3857 |
| D2 nodal (pp) | -4.0975 / -4.1058 | W2 (deg) | -2.0064 / -1.8903 |
| D1 = D2 diag (pp) | -3.5186 / -3.5283 | W3 (deg) | -4.2124 / -4.2006 |
| D3 diag (pp) | -10.208 / -10.24 | | |

### 2.2 Mesh statement

Source: `logs/l5_twoway/t128/table.md` (columns "d_mesh" and "S6") and `RESULT.md` section 3.
d_mesh = abs(N30 - N20); S6 band = 1 % of the N30 value, 0.2 pp for deltas.

| row | d_mesh (share) | S6 | row | d_mesh (share) | S6 |
|---|---|---|---|---|---|
| P1 | 0.0028 (0.37 % of band) | inside | D3 diag | 0.039 (0.20 of 0.2 pp) | inside |
| P2 | 0.0036 (0.37 % of band) | inside | F1 | 0.0049 (0.72 % of band) | inside |
| P3 | 0.00097 (0.89 % of band) | inside | E1 | 0.0016 (2.2 % of band) | inside |
| D1, D2 nodal | 0.018 (0.09 of 0.2 pp) | inside | W1 | 0.001 (2.1 % of band) | inside |
| D1, D2 diag | 0.018 (0.09 of 0.2 pp) | inside | W2 | 0.02 (15 % of band) | **OUTSIDE** |
| D3 nodal | 0.037 (0.19 of 0.2 pp) | inside | W3 | 0.014 (7.4 % of band) | inside |
| R1, R2, R3 | 0 (0 % of band) | inside | | | |

* **Two meshes are a difference, not a convergence proof; no row is called converged.**
* W2 with `flat_cut` is OUTSIDE S6: d 0.01975 deg = 1.018 % of N30 against the 1 % band. The
  mesh uncertainty to quote for the flat cut at 0.8 R is the static 0.04 deg of L274, not d_mesh.
* Ring W2 is not mesh-supported (d 0.11605 deg, 6.14 %); nothing is stated from it.
* Convergence evidence for the chord-scaled mesher in general: `odd/tasks/gmsh-chord-scaled-mesh.md`
  (N15 - N30; AGENTS.md, Physics discipline 9). For the coupled configuration on the corrected
  mesher the pre-set of T131 states "Convergence evidence for THIS configuration: none before
  these runs": the only evidence is the N20 - N30 difference above.

### 2.3 Against Zhou et al. 2025 (T131)

Source: `logs/l5_twoway/t131/table.md`, `result.json` (tool `tools/l5tw_t131_read.py`, which
wraps `logs/l5_twoway/t71/zhou_read.py`; pre-set `logs/l5_twoway/t131/README.md` rev1 and
`ADDENDUM1.md`); independently verified (L300).

Configuration of these two runs (`zhou_n20-11800873`, `zhou_n30-11800874`): **tilt 0, precone 0,
straight structure (no `bem` block in `solid.yaml`), gravity ON** (`[0, 0, -9.81]`), 7.56 rpm,
10.59 m/s; corrected mesher, frozen code 137b3dff, **`flat_cut`**, **dead load**. They are never
mixed with the deck-configuration runs. **Z1 - Z6 are CCBlade's integral** (the definition
Zhou's table allows), not the nodal definition of D1 - D3. The rigid twin does not depend on the
mesh by construction, so Z1 / Z2 are identical on both meshes (L300).

Reference values: Zhou's present method (LL-FVW + GEBT), with the paper's ALM-GEBT value in
brackets for the tip rows (`logs/l5_twoway/t71/README.md` section 2). Class: 5 % (S5) for
Z1 - Z4 and Z7 - Z9, with the spread of Zhou's two codes printed beside it; Z5 / Z6 by gap in pp
with the 0.2 pp resolution, no PASS / RED.

**Sign of the relative difference.** The rule is `(ours - Zhou) / |Zhou|` (T71 README section 2).
The first `table.md` printed the opposite sign for the rows whose reference is negative (Z8, Z8d,
Z9a, Z9b, Z9c), a defect of the wrapped T71 reader (L300, correction 1). It was regenerated on
2026-12-27 (T142, `logs/l5_twoway/t142/`): every value, magnitude and class is bit-equal, only the
signs, the column header and the Z9b / Z9c station cells changed. The first file is kept as
`table_2026-12-26_wrong_sign.md`; what it printed is in the last column.

| row | Zhou | N20 | N30 | (ours - Zhou) / abs(Zhou), % or gap pp, N20 / N30 | class N20 / N30 | N30 - N20 (S6) | as printed on 2026-12-26 |
|---|---|---|---|---|---|---|---|
| Z1 rigid thrust (MN) | +2.5300 | +2.5445 | +2.5445 | +0.57 / +0.57 | PASS / PASS | +0.0000 (inside) | +0.57 / +0.57 |
| Z2 rigid power (MW) | +16.1100 | +16.3957 | +16.3957 | +1.77 / +1.77 | PASS / PASS | +0.0000 (inside) | +1.77 / +1.77 |
| Z3 flexible thrust (MN) | +2.2000 | +2.2575 | +2.2599 | +2.62 / +2.72 | PASS / PASS | +0.0024, 0.104 % (inside) | +2.62 / +2.72 |
| Z4 flexible power (MW) | +14.7600 | +15.2920 | +15.2987 | +3.60 / +3.65 | PASS / PASS | +0.0067, 0.0436 % (inside) | +3.60 / +3.65 |
| Z5 flex-minus-rigid thrust (% of rigid) | -13.0435 | -11.2768 | -11.1843 | gap +1.767 / +1.859 pp | resolved gap, to explain | +0.0925 pp (inside) | +1.767 / +1.859 pp |
| Z6 flex-minus-rigid power (% of rigid) | -8.3799 | -6.7315 | -6.6908 | gap +1.648 / +1.689 pp | resolved gap, to explain | +0.0407 pp (inside) | +1.648 / +1.689 pp |
| Z7 tip flap, axis read z 117 (m) | +13.8600 (+14.10) | +13.8440 | +13.8581 | -0.12 / -0.01 | PASS, inside the reference's own spread | +0.0141, 0.102 % (inside) | -0.12 / -0.01 |
| Z8 tip edge, axis read z 117 (m) | -1.2200 (-1.27) | -1.3967 | -1.3995 | **-14.48 / -14.71** | RED, outside the reference's own spread | -0.0029, 0.204 % (inside) | +14.48 / +14.71 |
| Z9a tip torsion, production tip strip r 120.97 (deg) | -3.6000 (-3.77) | -3.6259 | -3.6050 | **-0.72 / -0.14** | PASS, inside the reference's own spread | +0.0210, 0.582 % (inside) | +0.72 / +0.14 |

Diagnostic rows of the same table, not verdicts (S16): Z7d tip flap at the tip node +13.8478 /
+13.8596 m (-0.09 / -0.00 %, PASS); Z8d tip edge at the tip node -1.4109 / -1.4130 m (-15.65 / -15.82 %
by the same sign rule, RED; first printed +15.65 / +15.82; L300 names Z8, Z9a, Z9b, Z9c only); Z9b rigid-slab torsion extrapolated to
z 117 -3.2175 / -3.5612 deg (corrected sign +10.62 / +1.08 %; RED / PASS) and Z9c last slab
-3.2049 / -3.5678 deg (+10.98 / +0.89 %; RED / PASS). The class change of Z9b / Z9c between the
meshes follows the slab selection (the N20 read uses the slab at z 116.79, the N30 read the one
at 117.003) and is NOT SHOWN as a mesh sensitivity (L300, correction 3); the regenerated table
prints the station of each value and gives no S6 statement for these two rows.

* Our tip edge displacement is LARGER in magnitude than Zhou's by 14.5 / 14.7 % (L300).
* Z9a is fed by `flat_cut` (52 of 53 strips read the flat cut, fallback strip [0]; the tip strip
  is a `flat_cut` strip). The ring read of the same snapshot-mean field is -3.6469 / -3.6265 deg
  (`table.md`, last section; not re-derived by the verifier).
* Non-converged windows: 0 (N20) / 1 (N30: window 14, t = 0.14 s; the gate allows one). Root
  failures: 303 rows (N20), 27 on converged iterations, the last at t = 0.61 s; 347 (N30), 32,
  the last at 0.63 s; none in the read window (L300, correction 2).
* The causes of the Z5 / Z6 gaps and of Z8 are NOT MEASURED. They are declared as a difference
  of methods under S14 (Zhou: LL-FVW with Beddoes-Leishman and GEBT, loose coupling; ours: BEM
  and a shell, iterated within the window). Neither code is taken as the truth (S14).
  Two earlier tests bear on Z8 without separating the causes (note of 2026-12-29): other section data in
  OpenFAST (T110), and Zhou's digitised loads on our shell (T38, `logs/l5_twoway/t38/README.md` 4.3).
* The same edge row against OpenFAST 0R in the deck configuration (E1) is PASS at -0.15 /
  -0.04 % (section 2.1).

### 2.4 Follower-load sensitivity (T129)

Source: `logs/l5_twoway/t129/table.md`, `result.json` (tool `tools/l5tw_t129_read.py`, pre-set
`logs/l5_twoway/t129/README.md` rev1 and `ADDENDUM1.md`); independently verified (L297). **Not
production**: the dead load stays the production direction (S23).

Runs `fol_n20-11800866`, `fol_n30-11800867`: the production case plus the two lines
`bem.deformed_load_direction: true` and `bem.deformed_moment_axis: true` (the complete follower:
direction of `Np` and axis of `Mp`); corrected mesher, 137b3dff, **`flat_cut`**, **follower
load**, against OpenFAST 0R. The rigid twin carries the same two keys, as the pre-set requires;
D rows are nodal unless marked.

| row (unit) | 0R | follower N20 / N30 | gap N20 / N30 | class | dead (T128) gap N20 / N30 | follower - dead N20 / N30 |
|---|---|---|---|---|---|---|
| P1 (MW) | +15.274 | +15.317 / +15.319 | +0.04287 / +0.04538 | PASS | -0.007036 / -0.004222 | +0.04991 / +0.0496 |
| P2 (MN m) | +19.293 | +19.347 / +19.35 | +0.05415 / +0.05732 | PASS | -0.008889 / -0.005334 | +0.06304 / +0.06266 |
| P3 (MN) | +2.175 | +2.2424 / +2.2433 | +0.06732 / +0.06826 | PASS | +0.05724 / +0.05821 | +0.01008 / +0.01005 |
| D1 nodal (pp) | -3.8421 | -2.4875 / -2.4701 | +1.355 / +1.372 | resolved+ (**class changed** from resolved-) | -0.2985 / -0.2804 | +1.653 / +1.652 |
| D2 nodal (pp) | -3.8421 | -2.4866 / -2.4693 | +1.355 / +1.373 | resolved+ (**class changed** from resolved-) | -0.2977 / -0.2796 | +1.653 / +1.652 |
| D1 = D2 diag, CCBlade (pp) | -3.8421 | -3.2473 / -3.2314 | +0.5948 / +0.6107 | resolved+ | +0.2795 / +0.2973 | +0.3153 / +0.3133 |
| D3 nodal (pp) | -12.429 | -9.9105 / -9.8727 | +2.518 / +2.556 | resolved+ | +1.636 / +1.673 | +0.8824 / +0.8828 |
| D3 diag, CCBlade (pp) | -12.429 | -9.9081 / -9.8702 | +2.521 / +2.558 | resolved+ | +2.116 / +2.155 | +0.405 / +0.4038 |
| F1 (m) | +13.608 | +14.027 / +14.023 | +0.4199 / +0.4156 | PASS | +0.594 / +0.5891 | -0.1741 / -0.1735 |
| E1 (m) | -1.4343 | -1.4411 / -1.4427 | -0.006847 / -0.008393 | PASS | +0.002144 / +0.0005485 | -0.008991 / -0.008942 |
| W1 (deg) | -0.97102 | -0.37644 / -0.3755 | +0.5946 / +0.5955 | diag RED- | +0.584 / +0.585 | +0.0106 / +0.01051 |
| W2 (deg) | -2.5525 | -1.9087 / -1.8892 | +0.6439 / +0.6634 | diag RED- | +0.5923 / +0.612 | +0.05158 / +0.05136 |
| W3 (deg) | -3.8499 | -4.0945 / -4.0795 | -0.2446 / -0.2296 | NOT CLASSED (L274) | -0.3786 / -0.3643 | +0.134 / +0.1347 |
| R1 - R3 | as section 2.1 | identical to T128 (CCBlade integral of the rigid twin) | as section 2.1 | PASS | | +0 |

* The sensitivity quoted in the closure (L317): D1 / D2 +1.65 pp, D3 +0.88 pp (follower minus
  dead, nodal, both meshes).
* Against OpenFAST 0R the follower is farther than the dead load on D1, D2, D3, P1, P2, P3, E1,
  W1 and W2, and nearer on F1 and W3 (L296 with correction 1 of L297). "Nearer" is not "more
  correct".
* The follower changes the rigid NODAL torque and power too: +1.707e-03 relative on both meshes
  (thrust and CCBlade integrals identical; `table.md`, "Rigid twins"). With the dead-load twin
  instead the D1 / D2 shift would be +1.82 pp: about 0.17 pp of the comparison rests on that
  choice (L297).
* Mesh: every row inside S6 except W2 (d_mesh 0.02 deg, 15 % of band, OUTSIDE), as in the
  dead-load table. One non-converged window per run (window 24 on N20, 43 on N30; the gate
  allows one) (L297).

### 2.5 Box-read sensitivity: the BEM fed by `box_skin` (T135)

The one-line change `twist_estimator: box_skin` on the production case: the BEM is fed the
rotation of the skin between the outer shear-web junctions instead of the flat cut of the whole
skin. Corrected mesher, 137b3dff, **dead load**, against OpenFAST 0R; D rows nodal unless marked;
the W rows are the read that fed the BEM. **Not production.** A row nearer to OpenFAST is not
thereby more correct.

**N20, read under the pre-set, independently verified (L316).** Source:
`logs/l5_twoway/t135/table_box_n20.md`, `result_box_n20.json` (tool `tools/l5tw_t135_read.py`,
pre-set `logs/l5_twoway/t135/README.md` rev1). Run `box_n20-11801338`; 43 of 53 strips read the
box, the fallback strips [0, 1, 2, 3, 37, 48, 49, 50, 51, 52] read the ring.

**N30, DIAGNOSTIC, OUTSIDE THE PRE-SET, not independently verified (L318).** Source:
`logs/l5_twoway/t135/diagnostic_n30/table_diagnostic_box_n30.md`,
`result_diagnostic_box_n30.json`, note `diagnostic_n30/README.md`. Run `box_n30-11801339` failed
one health gate of the pre-set (`converged_ok`: 5998 converged windows of 6000 against the
minimum 5999; windows 43 and 45, t = 0.43 s and 0.45 s, at the iteration cap), so under the
pre-set none of its rows is read. It is read by the user's decision of 2026-12-27 ("Leerla como
diagnóstico", S28). It is not a row of the T135 table, no verdict of the pre-set is issued for
it, and T135 stays a one-mesh result under the pre-set. That the two windows left no trace in
the read window is the ground of the decision; it is NOT shown by the read. 44 of 53 strips read
the box, fallback strips [0, 1, 2, 3, 48, 49, 50, 51, 52].

| row (unit) | 0R | box N20 (verified) | gap | class | `flat_cut` partner N20, gap | box - cut N20 | box N30 (DIAGNOSTIC) | gap | box - cut N30 (DIAGNOSTIC) |
|---|---|---|---|---|---|---|---|---|---|
| P1 (MW) | +15.274 | +15.434 | +0.1607 | PASS | -0.007036 | +0.1677 | +15.425 | +0.1508 | +0.1551 |
| P2 (MN m) | +19.293 | +19.496 | +0.203 | PASS | -0.008889 | +0.2118 | +19.483 | +0.1905 | +0.1959 |
| P3 (MN) | +2.175 | +2.2809 | +0.1058 | PASS | +0.05724 | +0.0486 | +2.2762 | +0.1011 | +0.04294 |
| D1 nodal (pp) | -3.8421 | -3.1116 | +0.7304 | resolved+ (**changed** from resolved-) | -0.2985 | +1.029 | -3.1714 | +0.6707 | +0.9511 |
| D1 = D2 diag, CCBlade (pp) | -3.8421 | -2.5031 | +1.339 | resolved+ | +0.2795 | +1.059 | -2.5653 | +1.277 | +0.9795 |
| D2 nodal (pp) | -3.8421 | -3.1107 | +0.7314 | resolved+ (**changed** from resolved-) | -0.2977 | +1.029 | -3.1692 | +0.6728 | +0.9524 |
| D3 nodal (pp) | -12.429 | -8.7817 | +3.647 | resolved+ | +1.636 | +2.011 | -8.9818 | +3.447 | +1.774 |
| D3 diag, CCBlade (pp) | -12.429 | -8.3606 | +4.068 | resolved+ | +2.116 | +1.953 | -8.5489 | +3.88 | +1.725 |
| F1 (m) | +13.608 | +14.931 | +1.324 | **RED+** (changed from PASS) | +0.594 | +0.7298 | +14.834 | +1.226 | +0.6373 |
| E1 (m) | -1.4343 | -1.4762 | -0.04191 | PASS | +0.002144 | -0.04405 | -1.4733 | -0.03903 | -0.03957 |
| W1 fed (deg) | -0.97102 | -0.43807 | +0.5329 | diag RED- | +0.584 | -0.05103 | -0.4408 | +0.5302 | -0.05478 |
| W2 fed (deg) | -2.5525 | -1.7644 | +0.7882 | diag RED- | +0.5923 | +0.1959 | -1.7818 | +0.7708 | +0.1587 |
| W3 fed (deg) | -3.8499 | -3.1518 | +0.6981 | NOT CLASSED (L274) | -0.3786 | +1.077 | -3.2113 | +0.6386 | +1.003 |
| R1 - R3 | as section 2.1 | unchanged (the estimator does not act on a rigid blade) | | PASS | | +0 | unchanged | | +0 |

Relative differences to 0R of the box column (`result_box_n20.json`,
`result_diagnostic_box_n30.json`, field `rel_pct`), N20 / N30 (diagnostic): P1 +1.052 / +0.988 %,
P3 +4.866 / +4.650 %, F1 +9.729 / +9.013 %, E1 +2.922 / +2.721 %.

* With the box feed the comparison with OpenFAST 0R is worse on D1, D2, D3, F1, W2, W3, P1, P3
  and better on W1 only (N20; L314). F1 leaves the 5 % band.
* `flat_cut` RE-READ of the box run's own mean field (a re-read, not a row): W1 -0.33712,
  W2 -1.8765, W3 -4.1865 deg on N20; -0.34136, -1.8667, -4.1763 deg on N30 (diagnostic). The same
  field read with `flat_cut` still shows about 1.03 deg more nose-down twist at 0.95 R than the
  box (N20; L314).
* Pre-set predictions, N20: D1, D2, D3 shifts and W1 HIT; W2 MISS by 0.0356 deg and W3 MISS by
  0.0482 deg beyond the 0.05 deg limit; F1 rose by +0.7298 m against the 0.05 - 0.15 m stated in
  the pre-set (no HIT rule was written for it; "a miss in substance", L316).
* Fed twist at the tip: on N20 the fed profile is a SAWTOOTH at strips 46 - 52 (box strips and
  ring-fallback strips alternating in size; L316). On N30 (diagnostic) the box and ring strips
  do not alternate, but steps of 0.3 - 0.4 deg between neighbouring strips remain at the tip
  (`table_diagnostic_box_n30.md`, per-strip table; L318).
* N30 minus N20 of the box column, as information and NOT a mesh statement of the pre-set
  (`table_diagnostic_box_n30.md`): D3 -0.2002 pp (1.00 of 0.2 pp, OUTSIDE), D1 -0.05975 pp,
  D2 -0.05851 pp, F1 -0.09744 m (14 % of band), W3 -0.0595 deg (31 % of band, OUTSIDE),
  W2 -0.0174 deg (14 % of band), P1 -0.00984 MW, P3 -0.004689 MN.
* Structural feedback, like-for-like (one instrument on both sides, N20): fixed-field shift
  +1.768 pp, coupled shift +2.009 pp, so the feedback is +0.24 pp (+0.21 in the other order);
  both figures are at or below the 0.2 pp resolution (L316, correction 1; the verifier's own
  numbers, not in a product file).

### 2.6 Where along the span the read acts: the fixed-field split (T135b)

Source: `logs/l5_twoway/t135/t135b/RESULT.md`, `tables.md`, `result.json` (tool
`tools/l5tw_t135b_hybrid.py`); independently verified (L316).

**A FIXED-FIELD ESTIMATE, not a coupled result.** Fixed-geometry OpenFAST / AeroDyn twins on the
stored mean field of the two `flat_cut` production runs; only the twist profile handed to
AeroDyn changes; no structural feedback. Mesher f7f18809, N20 = `cut_n20-11800099`, N30 =
`cut_n30-11800097`, snapshot 137b3dff, dead load, reference OpenFAST 0R. D3 is in **AeroDyn's
channel**, pp of the stored rigid twin, which is like-for-like with the nodal D3 gap; D1 in that
channel is NOT like-for-like with the nodal gap (L301) and is omitted here. Shift = twin minus
the all-`flat_cut` twin. Implied gap = accepted nodal D3 gap (+1.636 / +1.673 pp) + shift.

| twin (inboard read -> outboard read) | D3 (pp) N20 / N30 | D3 shift (pp) | implied D3 gap to 0R (pp) |
|---|---|---|---|
| `none`: cut -> cut (stored) | -10.3178 / -10.2845 | 0 | +1.636 / +1.673 |
| H06: cut -> box, switch at 0.6 R | -8.4382 / -8.6817 | +1.880 / +1.603 | +3.516 / +3.276 |
| **H07: cut -> box, switch at 0.7 R** | -8.3815 / -8.6178 | **+1.936 / +1.667** | **+3.572 / +3.340** |
| H08: cut -> box, switch at 0.8 R | -8.4485 / -8.6653 | +1.869 / +1.619 | +3.505 / +3.292 |
| **I07: box -> cut, switch at 0.7 R** | -10.4024 / -10.3786 | **-0.085 / -0.094** | **+1.551 / +1.579** |
| H07s: as H07, unblended step | -8.3761 / -8.6156 | +1.942 / +1.669 | +3.578 / +3.342 |
| I07s: as I07, unblended step | -10.4078 / -10.3807 | -0.090 / -0.096 | +1.546 / +1.577 |
| `Va`: box -> box (stored) | -8.4662 / -8.7118 | +1.852 / +1.573 | +3.488 / +3.246 |

* Of the read term's D3 effect (+1.852 / +1.573 pp, `box_skin` instead of `flat_cut` over the
  whole span), +1.936 / +1.667 pp comes from the span outboard of 0.7 R and -0.085 / -0.094 pp
  from inboard. The switch radius moves it by at most 0.07 pp between 0.6 and 0.8 R: the effect
  is made outboard of 0.8 R.
* Additivity H07 + I07 against the whole-span box: residual -0.00002 / +0.00001 pp. This is the
  strip independence of the BEM, not evidence that the thrust is linear in the twist.
* The two reads along the span, mean field, mesh sense, box minus cut (deg), N20 / N30:
  0.6 R -0.0951 / -0.0940; 0.7 R -0.0115 / -0.0328; 0.8 R +0.1166 / +0.0886; 0.9 R +0.9352 /
  +0.8897; 0.95 R +0.9996 / +0.9403; 1.0 R -0.0184 / -0.0193. Thrust-weighted mean inboard of
  0.7 R -0.015 / -0.018 deg, outboard +0.476 / +0.412 deg; the span outboard of 0.7 R carries
  0.498 of the thrust weight.
* Predictions: 12 of 12 D3 shifts HIT, largest miss 0.018 pp.
* NOT SHOWN by this estimate (`RESULT.md` section 6): what a coupled run with a hybrid estimator
  gives (no such estimator exists); that the box rotation is the right aerodynamic twist
  outboard of 0.7 R; any linearity of the thrust in the twist; the nodal D1 / D2 effect; mesh
  convergence (N20 and N30 differ by 0.27 pp in the outboard term).

## 3. Declared limits and the compensation

The declaration below is L317's (closure entry, user decision S28). It replaces declaration (3)
of L299. Items are lettered as in L317; every number is N20 / N30 unless stated, on the
corrected mesher, with the T126 `flat_cut` mean fields, dead load, against OpenFAST BeamDyn 0R.
The wording on what is NOT SHOWN is L317's and its source entries', neither softened nor
strengthened.

### 3.1 (A) No implementation or comparison defect found

No implementation or comparison defect was found behind the twist and thrust-delta gaps:

* loads, arms, signs, frames, the origin of the 6x6 and the reduction of our loads to BeamDyn's
  axis are verified (T133, `logs/l5_twoway/t133/RESULT.md`; independent verification L306);
* the mean of the coupled run is the linear static response to its mean loads, to 1e-4 deg
  (T133, L305; the verifier's gate: static minus coupled mean <= 5.4e-5 deg and 0.082 /
  0.154 mm, L306);
* the shell's torsional response to a flap force is reproduced by CalculiX S8R on the same mesh
  (`odd/tasks/l3-v2-closure.md` L117; cited by L309).

"Not found" is the statement; it is not a proof of absence.

### 3.2 (B) Limit of the reference

A prismatic rigid-section beam with a 6x6 whose K46 = K56 = 0 cannot carry the taper-induced
bend-twist term. In 0.4 - 0.7 R, where our box is rigid to 1 mm, that term is the linear twist
difference carried by the flap force: **+0.36 / +0.37 deg at 0.6 R with `flat_cut`** (shell
minus BeamDyn linear, total of the load components: +0.362 / +0.369 deg in
`logs/l5_twoway/t133/RESULT.md` section 11 and `tables_both_reads.md`; +0.365 / +0.371 deg by
the verifier, L304), right in sign and size by a taper-only estimate (L305, L308, L309). It is
not torsion stiffness: the L3 torsion difference alone has the opposite sign (L303 / L304;
`logs/l5_twoway/t132/RESULT.md`).

Supporting numbers and their limits:

* By load component at 0.6 R, `box_skin` | `flat_cut` read (deg): flap force +0.355 / +0.354 |
  +0.473 / +0.470; pitching moment -0.085 / -0.078 | -0.122 / -0.113 (`t133/RESULT.md`).
* The 6x6 used has K36 = K46 = K56 = 0 at its 26 stations and every yaml ply angle is 0: no
  material bend-twist is expected; the term is geometric (L309).
* Taper-only estimate of the twist per unit flap bending moment (no fitted term, BeamDyn's
  shear centre as input) against the fitted one, at 0.35 - 0.65 R: +0.0054, +0.0034, +0.0035,
  +0.0028 /m against +0.0055, +0.0020, +0.0028, +0.0031 /m (L309; the verifier's numbers, not in
  a product file).
* "Rigid to 1 mm" holds from 0.4 R (3.0 mm at 0.3 R) (L309, correction to L308).
* NOT SHOWN: the origin of the term by a pre-set test (a pure flap moment was not run); the term
  and the shear centre outboard of 0.7 R; the root to 0.3 R (L308, L309).

### 3.3 (C) Limits of our linear shell: two, of opposite effect on the comparison

**(C1) No geometric nonlinearity of the section twist.** BeamDyn linear minus BeamDyn nonlinear (the nonlinear section is the more nose-down)
under our loads: **+0.211 / +0.208 deg at 0.6 R and +0.361 / +0.353 deg at 0.8 R**
(`logs/l5_twoway/t130/RESULT.md` section 2, term F-nl: +0.2109 / +0.2078 and +0.3613 / +0.3533),
worth **+1.88 / +1.83 pp of D3** (`logs/l5_twoway/t132/RESULT.md` section 6, order mean +1.878 /
+1.832). **Not shown on our own model**: the nonlinear static of the shell stops at about 4 % of
the load (T123, cited by L303 and L309).

**(C2) The trailing panel outboard of 0.7 R.** The panel there is 2 - 3 mm thick with no core
beyond 0.82 R; this is the yaml's laminate, nothing is missing or thinned in the mesh (L309,
part B (5)). In linear theory it bends by **56 - 249 mm at the trailing edge relative to the
rigid box** (`logs/l5_twoway/t134/RESULT.md`: 56 / 68 mm at 0.8 R, 213 / 249 mm at 0.9 R), which
is outside the validity of linear plate theory (about 130 thicknesses; a geometrically nonlinear
frame estimate gives 12 - 18 mm), under a load whose magnitude is physical (L309). The
production read `flat_cut` contains it: about 1 deg of nose-down twist at 0.9 - 0.95 R (box
minus cut +0.9352 / +0.8897 deg at 0.9 R and +0.9996 / +0.9403 deg at 0.95 R,
`logs/l5_twoway/t135/t135b/RESULT.md` section 5) and, by fixed-geometry twins on both meshes,
**-1.94 / -1.67 pp of D3 made outboard of 0.7 R** (the H07 shift of section 2.6 with the sign of
`flat_cut` relative to the box; L312, verified L316).

NOT SHOWN, as declared in L309 and L316: the nonlinear deflection of the trailing panel and what
D3, W2 and W3 would be with it; that "physical" holds for the panel deflection (the linear solve
is invalid at this deflection; not decidable from stored products); that the coupled change IS
the trailing-panel deflection itself; that the panel twist is of "similar size" to BeamDyn's
nonlinear twist.

### 3.4 (D) The compensation, stated plainly

With the BEM fed the box read instead (coupled, N20, verified L316; N30 not read under the
pre-set, L315), from `logs/l5_twoway/t135/table_box_n20.md`:

| row | closing table (`flat_cut`), N20 | BEM fed `box_skin`, N20 |
|---|---|---|
| D3 nodal | -10.793 pp, gap +1.636 | **-8.7817 pp, gap +3.647** |
| D1 / D2 nodal | -4.1406 / -4.1398 pp, gap -0.2985 / -0.2977 | **-3.1116 / -3.1107 pp, gap +0.7304 / +0.7314** |
| F1 | +14.202 m, +4.37 %, PASS | **+14.931 m, +9.729 %, RED+** |
| P3 | +2.2323 MN, +2.63 % | +2.2809 MN, +4.866 % |

L317 quotes these as D3 -8.78 pp (gap +3.65 instead of +1.64), D1 / D2 -3.11 (gap +0.73 instead
of -0.30), F1 14.93 m (+9.7 %, RED, instead of +4.4 %, PASS), P3 +4.9 %.

So, in L317's words: **about half of the closeness of D3 and the PASS of F1 in the closing table
rest on (C2) partly cancelling (C1). The closing table is accepted WITH this statement attached;
it is not evidence that the twist distribution outboard is right.**

The diagnostic N30 read (section 2.5, outside the pre-set, not verified) says the same in sign
and size (D3 gap +3.447 pp, F1 +9.013 %); it adds no verdict.

### 3.5 (E) Not reportable

W3, the section twist at 0.95 R: no converged section twist exists there (L274). It is listed in
every table and classed in none.

### 3.6 (F) The class of record

Under T93's rule as written (`logs/l5_twoway/t93/RULE.md`) no row is classed FORMULATION LIMIT
(cancelling pairs). The declaration above is the user's, on the measured terms.

### 3.7 The D3 budget

Source: `logs/l5_twoway/t132/RESULT.md` section 6 (N, L, R are order means; the terms sum to the
gap to round-off; arithmetic re-checked by the verifier, L304: +1.6358 / +1.6732). D3 in
AeroDyn's channel for the twin terms, pp of rigid.

| term | anchor | N20 | N30 |
|---|---|---|---|
| gap (nodal, ours - 0R) | T128 | **+1.636** | **+1.673** |
| geometric nonlinearity N (C1) | BeamDyn nonlinear - linear under our loads; ours not shown | +1.878 | +1.832 |
| read R: `flat_cut` against `box_skin` (C2) | section distortion; no third read behind it | -1.870 | -1.587 |
| linear section difference L, measured with the `box_skin` read, of which | | +1.979 | +1.873 |
| - linear torsion stiffness tied to L3 (order-of-magnitude check, pre-fix N20 ratio) | S-7 / S-1 GJ profile | -0.803 | -0.822 |
| - linear, not torsion stiffness (B) | named in L309 as the taper bend-twist term | +2.783 | +2.694 |
| load direction I-dir | T130 replay | -0.478 | -0.479 |
| instrument U-inst | T130 | -0.173 | -0.173 |
| engine F-aero + hand-off I-hand | T130 | +0.002 | +0.008 |
| closure, less U-inst | none | +0.297 | +0.199 |

* Order dependence of N, L, R: spreads 0.049 / 0.044, 0.046 / 0.040, 0.036 / 0.027 pp, below the
  0.2 pp resolution (`t132/RESULT.md` section 2; reproduced by the verifier, L304).
* The closure as measured is +0.123 / +0.026 pp; its split into U-inst and a rest uses a stored
  term that carries a style-2 residual, so only the sum is free of it (`t132/RESULT.md`).
* "The gap is the NET of N (+1.9), L (+1.9 to +2.0), R (-1.6 to -1.9) and the load direction
  (-0.5)" (`t132/RESULT.md` section 6). The linear term as measured with `box_skin` contains an inboard read excess
  (L304); with `flat_cut` the shell still twists less than BeamDyn linear (+0.365 / +0.371 deg
  at 0.6 R, +0.254 / +0.308 deg at 0.8 R; L304).
* The torsion part is an other-mesh ratio and the "not torsion" part a subtraction (L304,
  correction 5).

## 4. Configuration to reproduce

Every command runs from the repository root `/scratch/leahk/eduardo.donestevez/fem-shell`
(branch `feat/windio2-support`; the case files and job scripts carry this absolute path).
Bootstrap of every python command: `scripts/aeroenv.sh python ...` (AGENTS.md, "Read this
first"). Cluster: SDumont, SLURM; coupled runs take `--nodes=1 --ntasks=8` (the documented
exception to "`--ntasks` only": an allocation split across nodes was OOM-killed, L145). The run
scripts are NOT restart-safe (a requeue starts at t = 0) and must never be edited while one of
their jobs is pending or running (L166).

### 4.1 The frozen code

The coupled runs import nothing from the working tree. They import a frozen snapshot directory
`SNAP`, and each job proves it in its log (`T1xx PROOF imports ...`, `T1xx PROOF OK`).

| part | what | how it is identified |
|---|---|---|
| Python package | `src/aeroelast` of commit **137b3dff** (`137b3dffb5d8646999192372d2905574e3c92592`, 2026-12-25, "feat(bem): opt-in flat_cut twist estimator") | `SNAP/COMMIT` line `HEAD <hash>`; the job re-extracts the commit with `git archive` and compares; src digest `9e19bfb1f2e0323ff281c5795256ca61129dcad852dc6d0b4bd4a74166076bb6` (sha256 of the sorted sha256 list of `src/aeroelast/**/*.py`) printed in every run log |
| Rust extension | `_aeroelast.cpython-312-x86_64-linux-gnu.so`, **md5 `8d1ae33ad5c32e2b6310420b5b270fb6`** ("the T34 .so") | checked by every run script (`SO_MD5_EXPECTED`); copied into the snapshot from `$SCRATCH/tmp/l5_t64/snap60/src/_aeroelast/` |
| crate source of that `.so` | built at commit **fdf6a682**; `crates/` has no commit and no difference between fdf6a682 and 137b3dff: the git tree of `crates/` is `593ad63de1e06591695cc16782e8bdc1dd152540` at fdf6a682, at 137b3dff and at the HEAD of 2026-12-27 (last commit touching `crates/`: a0035ba7, 2026-12-10) | header of `scripts/slurm/l5_t126_run.sbatch`; `git rev-parse <commit>:crates` |
| mesher | corrected trailing-edge fill, commit **f7f18809** (2026-12-24, "fix(mesh): the trailing-edge fill tops up the missing outer skin where the reinforcement is a trace"); f7f18809 is an ancestor of 137b3dff (`git merge-base --is-ancestor`), so the frozen `src/aeroelast` carries it (`models/blade/numad/mesh_gen/gmsh_skin.py`) | L283, L297 |
| snapshot directories | `$SCRATCH/tmp/l5_t126/snap` (T126, T128, T135b); `$SCRATCH/tmp/l5_t129/snap`, `$SCRATCH/tmp/l5_t131/snap`, `$SCRATCH/tmp/l5_t135/snap` (same `src/`, plus each task's tool and cases; `COMMIT` has a second line `CASES <hash>`: 9c05e620, 514db55e, ccc82221) | `SNAP/SHA256` list, checked by every job; `logs/l5_twoway/t1xx/snapshot_prepare.txt` |

To rebuild the code without the scratch snapshot:

```bash
# Python side: the package of the frozen commit
S=$SCRATCH/tmp/l5_rebuild/snap; mkdir -p $S && git archive 137b3dff src/aeroelast | tar -x -C $S
# Rust side: the crates tree is the same at 137b3dff and at fdf6a682
cd crates/aeroelast-py && maturin develop --release      # login node only: compute nodes have no cargo
# cluster details (module load, maturin flags, stale flat _aeroelast.so): .github/skills/build-aeroelast/SKILL.md
```

Then copy the built `.so` and `src/_aeroelast/__init__.py` into `$S/src/_aeroelast/`, write
`$S/COMMIT` and `$S/SHA256` as the preparation line in the header of
`scripts/slurm/l5_t126_run.sbatch` does, and pass `SNAP=$S`. Caveats:

* Whether a rebuild reproduces md5 `8d1ae33a...` is **not recorded in the repository**. The run
  scripts refuse any other md5, so a rebuilt extension needs `SO_MD5_EXPECTED` changed in a copy
  of the script, and the result is then a re-measurement on a new binary, not a replay.
* The extension installed in the venv on 2026-12-27 has md5 `9b08a2590141dba1250e65be5f67f883`,
  not the frozen one. The compiler, PETSc and preCICE versions of the T34 build are **not
  recorded in the repository** in a file this document can cite.
* The snapshots live under `$SCRATCH/tmp`, which is not backed up (section 5.4).

### 4.2 Blade input and mesh

* Blade input, structure and aerodynamics alike:
  `tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml` (official windIO v2), sha256
  `af51499e4d4b35293f9c6bca7701a9af6df0b3884c532891b1cc133efd420978`
  (`logs/l5_twoway/t92/decks.json`, gate "yaml sha256 official / derived").
* The mesh the code builds, as every job prints it for the fluid and the solid participant
  (`logs/l5_twoway/t126/run-l5t126_cut_n20-11800099.out`; N30: `chord_divisions=30`):

  ```text
  GmshBladeMesh yaml=IEA-15-240-RWT.yaml sizing=chord-scaled chord_divisions=20 span_aspect=1 min_band_elements=2 min_band_fraction=1 skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True web_min_thickness=0.001
  ```

  Case keys behind it (`mesh.generator.params`, both yamls): `skin_reference: mid`,
  `chord_divisions: 20 | 30`, `web_min_thickness: 0.001`, `span_aspect: 1.0`,
  `h_range: [0.05, 0.25]`, `coupling_node_set: allOuterShellNods`; solid only: `renumber: rcm`.
  No environment override reaches the mesher: every job prints
  `env overrides that reach the mesher: []`.
* Sizes. Coupling mesh (outer shell): N20 33091 nodes / 33138 elements, N30 70681 / 70756
  (`logs/l5_twoway/t128/RESULT.md` section 1). Full solid mesh with the webs: 38485 / 83953
  nodes, 230526 / 503142 free dofs (`logs/l5_twoway/t133/RESULT.md` section 2).
* Both participants build the mesh from the same generator and parameters, so the
  nearest-neighbour mapping of the preCICE configuration is exact.

### 4.3 The case: `cases/l5_twoway_rated/t126_cut_n20/`

Three files per case: `fluid.yaml` (BEM participant), `solid.yaml` (shell participant),
`precice-config.xml`. Values below are read from the committed `t126_cut_n20` files (sha256 in
the run log: fluid `77616dd5...`, solid `0db4c782...`, preCICE `0e6ffe9b...`).

BEM participant (`fluid.yaml`, block `bem`):

| key | value | key | value |
|---|---|---|---|
| `wind_speed` | 10.59 | `deformed_twist` | true |
| `shear_exp` | 0.0 | `twist_estimator` | `flat_cut` |
| `pitch`, `yaw` | 0.0, 0.0 | `deformed_radius` | true |
| `omega.initial` | 0.7916813487046279 rad/s, then the Solid's `AngularVelocity` each window | `deformed_precurve` | true |
| `air_density` | 1.225 | `deformed_presweep` | true |
| `dynamic_viscosity` | 1.81206e-05 | `deformed_load_direction` | absent (dead load) |
| `hub_height` | 150.0 | `deformed_moment_axis` | absent (dead load) |
| `n_blades` | 3 | `wall_flow_realisation` | false (min-norm distribution) |
| `hub_radius` | 3.97 | `include_pitching_moment` | true in the file; read by no code (T139): `Mp` is always applied |
| `tilt` | -6.0 | `default_re` | 1.0e7 |
| `precone` | -4.0 | `neuralfoil_model` | large |
| `cone_structure` | true | `viterna_ar`, `viterna_confidence_threshold` | 17.0, 0.5 |
| `span_direction` | [0, 0, 1] | `normal_direction` | [0, 1, 0] |

`bem.structural_velocity` is absent from the case; the code's default is `true`
(`src/aeroelast/solvers/bem/fsi_participant.py`, module docstring), and the preCICE
configuration exchanges `Velocity` from the Solid to the Fluid.

Shell participant (`solid.yaml`):

| key | value |
|---|---|
| `elements.family` | SHELL, `span_direction: [0, 0, 1]` |
| `solver.type` / `solver_type` | `LinearDynamicFSIRotor` / `direct` (jobs set `PETSC_OPTIONS="-pc_factor_mat_solver_type mumps"`) |
| `solver.newmark` | beta 0.25, gamma 0.5 |
| `solver.damping` | enabled, `zeta: 0.03`, `mode_i: 1`, `mode_j: 2`, `num_modes: 10` |
| `solver.stress_output_interval` | 50 |
| `rotor.omega` | 0.7916813487046279 rad/s, `omega_ramp_time: 0`, `force_ramp_time: 0` |
| `rotor.rotation_axis`, `rotation_center` | [0, 1, 0], [0, 0, -3.97] |
| `rotor.gravity` | [0, 0, 0] |
| `rotor.include_*` | geometric stiffness, spin softening, centrifugal, Coriolis, Euler: all true |
| `rotor.kg_update_interval` | 0 |
| `rotor.kg_use_deformed_coords` | **false** (reference coordinates, L84) |
| `rotor.use_corotational_kt` | false |
| `rotor.send_omega_to_precice` | true |
| boundary condition | Dirichlet 0.0 on `RootNodes` |
| `coupling` | participant Solid, mesh `Solid-Mesh`, writes `Displacement`, reads `Force`, boundary `allOuterShellNods` |
| `output` | `write_interval: 2.0` s (nodal fields, `write_vtk: true`), folder `results` |
| `bem` block | `precone: -4.0`, `cone_structure: true`, `hub_radius: 3.97` |

The time step of the structure is the preCICE window. The comment "100 s" in the headers of
`solid.yaml` and `precice-config.xml` is stale: `max-time` is 60, and the run script refuses a case
whose `precice-config.xml` does not hold `<max-time value="60" />`.

preCICE (`precice-config.xml`):

| item | value |
|---|---|
| scheme | `coupling-scheme:parallel-implicit`, participants first Fluid, second Solid |
| `time-window-size` | 1e-2 s |
| `max-time` | 60 s (6000 windows) |
| `max-iterations` | 30 |
| convergence | `relative-convergence-measure` 1e-6 on `Displacement` and 1e-6 on `Force` (mesh `Solid-Mesh`) |
| acceleration | IQN-ILS on `Displacement`; preconditioner `residual-sum`; filter QR2 limit 1e-2; `initial-relaxation` 0.5; `max-used-iterations` 20; `time-windows-reused` 0 |
| exchanged data | `Force` Fluid to Solid; `Displacement`, `Velocity` Solid to Fluid; `AngularVelocity`, `Theta` Solid to Fluid on a one-vertex mesh, `initialize="true"` |
| mapping | nearest-neighbor, conservative for `Force`, consistent for `Displacement` / `Velocity` |
| communication | `m2n:sockets`, acceptor Solid, connector Fluid, `exchange-directory="."` |
| watch-point | `tip` on `Solid-Mesh` at (0, 0, 117) |

### 4.4 The run families: case, script, submission, wall time

Each case directory differs from `t126_cut_n20/` only by the lines listed (checked with `diff`
on the committed files; each job checks its own copy against the reference case of run 11790528
and the task's `expected_case_diff_<case>.txt`). `precice-config.xml` is byte-identical in all
of them. Submission lines are the scheduler's record (`sacct -o SubmitLine`, read 2026-12-27);
"ran on" and the times are from the committed run logs and `sacct`. Jobs submitted to
`sequana_cpu_bigmem` were moved while pending (S22, L287).

| family | case directory under `cases/l5_twoway_rated/` | difference from `t126_cut_n20` | job script | output under `$SCRATCH/l5_twoway/` |
|---|---|---|---|---|
| T126 production | `t126_cut_n20/`, `t126_cut_n30/` | N30: `chord_divisions: 30` in both yamls | `scripts/slurm/l5_t126_run.sbatch` | `t126/cut_n20-11800099`, `t126/cut_n30-11800097` |
| T126 ring (opt-in read) | `t126_ring_n20/`, `t126_ring_n30/` | `twist_estimator: ring` | the same | `t126/ring_n20-11800098`, `t126/ring_n30-11800096` |
| T129 follower | `t129_fol_n20/`, `t129_fol_n30/` | + `deformed_load_direction: true`, `deformed_moment_axis: true` | `scripts/slurm/l5_t129_run.sbatch` | `t129/fol_n20-11800866`, `t129/fol_n30-11800867` |
| T131 Zhou | `t131_zhou_n20/`, `t131_zhou_n30/` | `tilt: 0.0`, `precone: 0.0`, no `cone_structure`; solid: `gravity: [0, 0, -9.81]`, no `bem` block | `scripts/slurm/l5_t131_run.sbatch` | `t131/zhou_n20-11800873`, `t131/zhou_n30-11800874` |
| T135 box feed | `t135_box_n20/`, `t135_box_n30/` | `twist_estimator: box_skin` | `scripts/slurm/l5_t135_run.sbatch` | `t135/box_n20-11801338`, `t135/box_n30-11801339` |

| job | submission line (repository root) | ran on | wall time | state |
|---|---|---|---|---|
| 11800099 | `sbatch --partition=sequana_cpu --nodes=1 --ntasks=8 --time=12:00:00 --job-name=l5t126_cut_n20 --export=ALL,CASE=cut_n20 scripts/slurm/l5_t126_run.sbatch` | `sequana_cpu` | 04:16:13 | COMPLETED 0:0 |
| 11800097 | `sbatch --partition=sequana_cpu_bigmem --nodes=1 --ntasks=8 --time=14:00:00 --job-name=l5t126_cut_n30 --export=ALL,CASE=cut_n30 scripts/slurm/l5_t126_run.sbatch` | `sequana_cpu` | 07:00:29 | COMPLETED 0:0 |
| 11800098 | `sbatch --partition=sequana_cpu --nodes=1 --ntasks=8 --time=12:00:00 --job-name=l5t126_ring_n20 --export=ALL,CASE=ring_n20 scripts/slurm/l5_t126_run.sbatch` | `sequana_cpu` | 04:26:06 | COMPLETED 0:0 |
| 11800096 | `sbatch --partition=sequana_cpu_bigmem --nodes=1 --ntasks=8 --time=14:00:00 --job-name=l5t126_ring_n30 --export=ALL,CASE=ring_n30 scripts/slurm/l5_t126_run.sbatch` | `sequana_cpu` | 07:02:10 | COMPLETED 0:0 |
| 11800866 | `sbatch --partition=sequana_cpu_bigmem --nodes=1 --ntasks=8 --time=12:00:00 --job-name=l5t129_fol_n20 --export=ALL,CASE=fol_n20 scripts/slurm/l5_t129_run.sbatch` | `sequana_cpu` | 04:07:11 | COMPLETED 0:0 |
| 11800867 | `sbatch --partition=sequana_cpu_bigmem --nodes=1 --ntasks=8 --time=14:00:00 --job-name=l5t129_fol_n30 --export=ALL,CASE=fol_n30 scripts/slurm/l5_t129_run.sbatch` | `sequana_cpu` | 06:52:27 | COMPLETED 0:0 |
| 11800873 | `sbatch --partition=sequana_cpu --nodes=1 --ntasks=8 --time=10:00:00 --job-name=l5t131_zhou_n20 --export=ALL,CASE=zhou_n20 scripts/slurm/l5_t131_run.sbatch` | `sequana_cpu` | 03:18:10 | COMPLETED 0:0 |
| 11800874 | `sbatch --partition=sequana_cpu --nodes=1 --ntasks=8 --time=14:00:00 --job-name=l5t131_zhou_n30 --export=ALL,CASE=zhou_n30 scripts/slurm/l5_t131_run.sbatch` | `sequana_cpu` | 06:47:46 | COMPLETED 0:0 |
| 11801338 | `sbatch --parsable --partition=sequana_cpu --nodes=1 --ntasks=8 --time=10:00:00 --job-name=l5t135_box_n20 --export=ALL,CASE=box_n20 scripts/slurm/l5_t135_run.sbatch` | `sequana_cpu` | 04:31:12 | COMPLETED 0:0 |
| 11801339 | `sbatch --parsable --partition=sequana_cpu --nodes=1 --ntasks=8 --time=14:00:00 --job-name=l5t135_box_n30 --export=ALL,CASE=box_n30 scripts/slurm/l5_t135_run.sbatch` | `sequana_cpu_long` | 06:56:30 | COMPLETED 0:0; health gate failed (section 2.5) |

What a run script does, in order (`scripts/slurm/l5_t126_run.sbatch`; the others are derived
from it): checks the hashed pre-set, the snapshot (`COMMIT`, `SHA256`, equality with the commit,
the `.so` md5); copies the case from the snapshot into `<run>/case/`; checks the case diff;
runs the in-job proof (imports from the snapshot, the BEM keys, the estimator mode, the mesher
line); writes `logs/l5_twoway/t1xx/provenance_<case>-<jobid>`; then launches, from the run
directory, with `OMP_NUM_THREADS=4`, `OPENBLAS_NUM_THREADS=4`, `TMPDIR=$SCRATCH/tmp/l5_t1xx/job-<id>`,
`OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp`, `PETSC_OPTIONS="-pc_factor_mat_solver_type mumps"`:

```bash
scripts/aeroenv.sh aeroelast case/solid.yaml --workdir "$RUN" > "$RUN/solid.log" 2>&1 &   # the preCICE acceptor, first
sleep 5
scripts/aeroenv.sh aeroelast-bem-fsi case/fluid.yaml --workdir "$RUN" > "$RUN/fluid.log" 2>&1 &
```

Options of every run script: `SMOKE=true MAXT=0.4` (a short run; `max-time` rewritten in the
run's copy only), `DRYONLY=true` (every check, no launch), `SNAP=<dir>`, `REF=<reference run>`
(default `$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528`, whose `case/` is the
reference of the case diff and which is also the reference of the health tool: it must exist).

### 4.5 Health gates, before any reading

`logs/l5_twoway/t126/README.md` section 4; the later tasks use the same gates with their names.
A run that fails one is reported with its numbers and none of its rows is read.

1. SLURM state COMPLETED 0:0; the log prints `fluid exit 0, solid exit 0`, `T1xx <case> COMPLETE`
   and `T1xx PROOF OK`; the case diff line ends in `True`.
2. `tools/l5tw_t61_health.py --windows 6000` against run 11790528: 6000 windows and t_end 60 s;
   converged windows >= the reference's minus 1; mean iterations per window <= 1.5 x the
   reference's; no non-finite value; growth <= 1.001; no converged CCBlade root-search failure
   inside 54 - 60 s. (T131 requires the verdict against run 11790528 AND the T32 run that T71
   used, `ADDENDUM1.md`.)
3. Drift of power, thrust and torque, last revolution against the previous one, <= 1e-4.
4. `bem_fsi_results/bem_root_failures.csv` present (header only = "recorded, none"; absent =
   unknown, never zero).
5. The estimator line of `fluid.log` is the case's, and its fallback strips are listed; a
   fallback strip must not bracket 0.6 R or 0.8 R.

### 4.6 The reading chain

Each chain reads only runs whose health passed. The compute-node steps import `aeroelast` from
the frozen snapshot (proved in the log, exit 5 otherwise) and fit `sequana_cpu_dev` (20 min).

**T128, the closing table** (`scripts/slurm/l5_t128_rigid.sbatch`, tool `tools/l5tw_t128_read.py`):

```bash
sbatch --ntasks=4 --job-name=t128_rigid --export=ALL,STEP=rigid scripts/slurm/l5_t128_rigid.sbatch   # job 11800472: rigid twins N20, N30
# STEP=read (tools/l5tw_t5f_core.py -> l5tw_t5f_report.py -> l5tw_t47_rebase.py) and
# STEP=nodal (tools/l5tw_t65_nodal.py measure / flex / table), four runs each: the same script
scripts/aeroenv.sh python tools/l5tw_t128_read.py twins      # login: corrected against pre-fix rigid twins -> twins.json
scripts/aeroenv.sh python tools/l5tw_t128_read.py table      # login: result.json, table.md
```

STEP=read and STEP=nodal of T128 were executed on the login node with that script
(`logs/l5_twoway/t128/login_read.log`, `login_nodal.log`: "job login-read T128 STEP=read ...");
the exact command line used is **not recorded in the repository** (the script takes `STEP` and
`SLURM_JOB_ID` from the environment). Classes come from `tools/l5tw_t107_read.py:reread` ->
`l5tw_t92_pred.py:row_class` against `logs/l5_twoway/t92/closing_table.json`; the mesh band from
`tools/l5tw_t69_mesh.py:s6`.

**T129** (header of `scripts/slurm/l5_t129_read.sbatch`; as submitted, one mesh at a time with
`CASES=fol_n20` then `CASES=fol_n30`, jobs 11801026 / 11801028 / 11801029 and 11801060 /
11801078 / 11801079):

```bash
scripts/aeroenv.sh python tools/l5tw_t129_read.py health --case fol_n20 ; scripts/aeroenv.sh python tools/l5tw_t129_read.py health --case fol_n30      # login node
J1=$(sbatch --parsable --ntasks=4 --job-name=t129_rigid --export=ALL,STEP=rigid scripts/slurm/l5_t129_read.sbatch)
J2=$(sbatch --parsable --ntasks=4 --job-name=t129_read  --export=ALL,STEP=read  --dependency=afterok:$J1 scripts/slurm/l5_t129_read.sbatch)
J3=$(sbatch --parsable --ntasks=4 --job-name=t129_nodal --export=ALL,STEP=nodal --dependency=afterok:$J2 scripts/slurm/l5_t129_read.sbatch)
scripts/aeroenv.sh python tools/l5tw_t129_read.py table                                                                                                   # login node
```

**T131** (header of `scripts/slurm/l5_t131_read.sbatch`; jobs 11800941 for `zhou_n20`, 11801087
for `zhou_n30`):

```bash
sbatch --ntasks=4 --job-name=t131_read --export=ALL,STEP=all,CASES=zhou_n20 scripts/slurm/l5_t131_read.sbatch   # health, rigid twin, read
scripts/aeroenv.sh python tools/l5tw_t131_read.py table                                                         # login node; one mesh or both
```

**T135** (header of `scripts/slurm/l5_t135_read.sbatch`, for one mesh `C`; N20 jobs 11801448 /
11801450 / 11801451 / 11801453):

```bash
scripts/aeroenv.sh python tools/l5tw_t135_read.py health --case C                                                                            # login node
E=ALL,CASES=C
J1=$(sbatch --parsable --ntasks=4 --job-name=t135_rigid_C  --export=$E,STEP=rigid  scripts/slurm/l5_t135_read.sbatch)
J2=$(sbatch --parsable --ntasks=4 --job-name=t135_read_C   --export=$E,STEP=read   --dependency=afterok:$J1 scripts/slurm/l5_t135_read.sbatch)
J3=$(sbatch --parsable --ntasks=4 --job-name=t135_nodal_C  --export=$E,STEP=nodal  --dependency=afterok:$J2 scripts/slurm/l5_t135_read.sbatch)
J4=$(sbatch --parsable --ntasks=4 --job-name=t135_reread_C --export=$E,STEP=reread --dependency=afterok:$J1 scripts/slurm/l5_t135_read.sbatch)
scripts/aeroenv.sh python tools/l5tw_t135_read.py table --case C          # login node; `table` without --case when both meshes are read
```

The diagnostic read of `box_n30` uses the same script with `E=ALL,CASES=box_n30,DIAG=true` and
`--output=logs/l5_twoway/t135/diagnostic_n30/job-%x-%j.out` (jobs 11801548, 11801554, 11801558,
11801577), then `tools/l5tw_t135_read.py table --diagnostic --case box_n30`. Without
`DIAG=true` the script and the tool refuse `box_n30` (exit 6), as designed.

**T135b** (fixed-field twins; decks first by `tools/l5tw_t135b_hybrid.py decks` on the login node):

```bash
sbatch --ntasks=8 --job-name=t135b_of  --export=ALL,CASES="H06 H07 H08 I07" scripts/slurm/l5_t135b_run.sbatch   # job 11801342, 7 min 00 s
sbatch --ntasks=4 --job-name=t135b_of2 --export=ALL,CASES="H07s I07s" scripts/slurm/l5_t135b_run.sbatch         # job 11801353, 4 min 39 s
```

Measured wall times of the reading jobs: rigid twin N20 4:27 - 4:42, N30 7:44 - 9:22; long read
0:45 - 0:53; nodal N20 3:30 - 3:39, N30 7:46 - 8:08; `flat_cut` re-read N20 3:27, N30 9:49;
T131 `STEP=all` 4:15 (N20), 9:05 (N30) (`sacct`; L296, L298, L314, L318).

### 4.7 The supporting studies behind section 3

Post-processing and short jobs on the stored mean fields of the two production runs
(`logs/l5_twoway/t128/cut_n*/long/means.npz`); no coupled run. All on `sequana_cpu_dev`,
`--ntasks` only, snapshot 137b3dff. The usage lines are in the header of each script.

| task | what it measured | tool | job script (usage in its header) | jobs (elapsed, `sacct`) | products |
|---|---|---|---|---|---|
| T130 | the terms of the W and D gaps on the T126 fields (read, linear, nonlinear, closure) | `tools/l5tw_t130_terms.py` | `scripts/slurm/l5_t130_read.sbatch` (`STEP=shell`, `bd`, `of`), `l5_t130_add2.sbatch` | 11800870 (19:42), 11800875 (0:15), 11800877 (5:07); addenda 11800926 (17:45), 11800930 (8:47) | `logs/l5_twoway/t130/` |
| T132 | order dependence of the D3 terms; the linear term against L3's torsion stiffness; the chord line; the D3 budget | `tools/l5tw_t132_d3.py` | `scripts/slurm/l5_t132_run.sbatch` | 11801172 (8:42), 11801187 (9:25), 11801207 (4:44) | `logs/l5_twoway/t132/` |
| T133 | the linear twist difference split by load component; the reference axes of the comparison | `tools/l5tw_t133_split.py` | `scripts/slurm/l5_t133_run.sbatch` | 11801269 (TIMEOUT, 19:26), 11801300 (FAILED 1:0, 11:45), 11801302 (COMPLETED, 11:44) | `logs/l5_twoway/t133/` |
| T134 | section distortion without a twist read; the shell's shear centre measured directly | `tools/l5tw_t134_section.py` | `scripts/slurm/l5_t134_run.sbatch` | 11801309 (11:23) | `logs/l5_twoway/t134/` |
| T135b | the fixed-field split of the read term along the span | `tools/l5tw_t135b_hybrid.py` | `scripts/slurm/l5_t135b_run.sbatch` | 11801342 (7:00), 11801353 (4:39) | `logs/l5_twoway/t135/t135b/` |

T133's job 11801269 timed out with N20 complete and 11801300 failed on the task's own reuse
check after the N30 solve was stored; 11801302 completed the N30 reads
(`logs/l5_twoway/t133/RESULT.md` section 3). The class rule these studies apply is
`logs/l5_twoway/t93/RULE.md` (sha256 `93411299...0449ae`, unchanged).

### 4.8 Pre-set files and their hashes

Each task wrote its rows, bands, gates and predictions before the numbers existed, hashed the
file, and never edited it afterwards; corrections go to a hashed addendum. The jobs refuse to
run if the hash moved. Hashes from `preset_sha256.txt` of each folder; times from
`preset_time.txt`.

| task | file (under `logs/l5_twoway/`) | sha256 | hashed |
|---|---|---|---|
| T126 | `t126/README.md` rev1 (rev0 `81cc72f7...`) | `0a7e109da9ff1736c55c15ffa5643f8eb825ff66da006e90f33b547864444598` | 2026-12-25T10:04:00-03:00 |
| T128 | `t128/README.md` | `267a361eb7b637f22501202ceba6b4d3fd0f8daa5b50fb533fe447bc4f9fd5b6` | 2026-12-25T20:23:47-03:00 |
| T128 | `t128/ADDENDUM_1.md` | `ad8a3a61f1d91b5dc2afde388da574e6e1b24f80655b274dba74fb8203cea340` | 2026-12-26T08:57:21-03:00 (after the table was read and verified) |
| T129 | `t129/README.md` rev1 | `873c844160d933372df2342aa1722386e0a73b5b7ad8ab3b3e958ad46040147c` | 2026-12-26T10:20:11-03:00 |
| T129 | `t129/ADDENDUM1.md` | `743cd235199580e850948c27bf927c5faf09f0cdb94588b1e5ad66371450d825` | 2026-12-26T10:59:37-03:00 |
| T131 | `t131/README.md` rev1 | `d34c05136c39b97dc145b7483b431b93b6c285e8c140e59326a6725d60cc43ce` | 2026-12-26T10:44:30-03:00 |
| T131 | `t131/ADDENDUM1.md` | `b084d91f1a74bb8efc4319ebd94627870100a475c86232bd1c49a3f3e6765635` | 2026-12-26T13:29:03-03:00 |
| T132 | `t132/README.md` | `941f5b776e93e41a207dba0f5d2723455fb0bc2013cbdd3dc54ecdd558cfb2e0` | 2026-12-26T19:13:01-03:00 |
| T133 | `t133/README.md` (three hashed addenda beside it) | `fc361ee7f4f5c49745a4726134aba3d4a5d201d709c8ecb12485b7000f857920` | 2026-12-26T19:52:22-03:00 |
| T134 | `t134/README.md` (eight addenda; 3 - 8 are post hoc and labelled) | `fdbff8d4d5f7dd342dd7272640cd160607af64ec9f0c285f3f2769a6ba240606` | 2026-12-26T21:23:36-03:00 |
| T135 | `t135/README.md` rev1 | `b8703d71699321428bb9f718f6c37734b184217cf87df12d7c427368d6ceccac` | 2026-12-26T23:06:39-03:00 |
| T135b | `t135/t135b/README.md` | `0067393392f3c86bd26e529916bf8736878f4ef8fd818729e5532c1e0f6a309c` | 2026-12-26T23:13:09-03:00 |
| T135 diagnostic | `t135/diagnostic_n30/README.md` rev1 | `f94a5a3813f237f02ecc629ab857872d7a4dd1bf3e836cf34efcf6638feede36` | 2026-12-27T08:25:51-03:00 |
| T92 (reference) | `t92/README.md` | `3e74a42d5d319fde4a1afffe3d43f3e5885e0107ad54573a638e3ba0d7d533c6` | 2026-12-22T08:54:04-03:00 |

T130's pre-set (`t130/README.md`, "written before the numbers") has no `preset_sha256.txt` in
its folder; its addenda have (`t130/addendum1/preset_sha256.txt`, `addendum2/preset_sha256.txt`).

Reservations recorded against the pre-sets (not removed here): T128's predictions are not
claimed blind for P and the D diagnostic rows (levels were on disk in T126's `health_t22.json`
before the pre-set; `ADDENDUM_1.md` 1); T128's rigid job ran an earlier, not kept version of the
tool (same file, 2); T132 and T133 each record a tool hash that is not the one their first job
ran (L304, L306).

### 4.9 The reference: OpenFAST BeamDyn "style 0R"

Source: `logs/l5_twoway/t92/README.md` (pre-set, chain step by step), `RESULT.md`,
`closing_table.json` (the reference column `q0.style0R` read by every table of section 2),
`decks.json`; scripts `scripts/slurm/l5_t92_tables.sbatch`, `l5_t92_of.sbatch`, `l5_t92_bd.sbatch`.

| item | value |
|---|---|
| code | OpenFAST v5.0.0; binary `$SCRATCH/conda-envs/openfast/bin/openfast run.fst`, one serial process per run, `OMP_NUM_THREADS=1` (T92 README, step 6). `logs/l5_twoway/t44/README.md` identifies that binary as single precision, GCC 15.3.0, built Sep 19 2026, and the double-precision one (`$SCRATCH/openfast-5.0.0-dp`) as a control only |
| modules | ElastoDyn (rotor fixed at 7.56 rpm) + BeamDyn + AeroDyn + InflowWind (`cases/l5_twoway_rated/README.md`) |
| BeamDyn blade "0R" | SONATA c067e7a + ANBA4 9204862, `tools/l7n_sonata.py <yaml> <dir> <27 etas> 400 base --cutoff-style 0`: `cutoff_style` 0, mesh 400, 26 deck stations + 0.555, one build per station; table and blade file by `tools/l5tw_t92_chain.py products` |
| input yaml of the 0R blade | NOT the official yaml as written: the derived `$SCRATCH/l5_twoway/t90/IEA-15-240-RWT_resampled.yaml` (every airfoil resampled to 201 points, LE at index 100, cosine distribution; every other key identical), sha256 `5f92514aea2abb45d115bdb648678576f64f29ff08ea6a43551654499fd9324d`; "R" in "0R" = resampled masters |
| decks | the stored q0 decks `$SCRATCH/l5_twoway/t44/ref_dt{010,005,0025,00125}/{flex,rigid}` with ONLY `IEA-15-240-RWT_BeamDyn_blade.dat` replaced (`decks.json`: differing files = that one). Original generator: `tools/l5_twoway_openfast_deck.py`, manifest `cases/l5_twoway_rated/openfast_deck_manifest.json` |
| rigid twin | the same deck with every 6x6 stiffness of the 0R blade x 1e3, mass unchanged |
| reference value q0 | Richardson extrapolation of four time steps, DT 0.01 / 0.005 / 0.0025 / 0.00125 s, 60 s runs, means over the last whole revolution (794 samples at DT 0.01) |
| channels | tip flap / edge `B1TipTDxr` / `B1TipTDyr`; thrust / torque / power `RtAeroFxh` / `RtAeroMxh` / `RtAeroPwr`; twist `B1N###_RDzr` at 0.6 / 0.8 / 0.95 R |
| jobs | 11795978 (SONATA tables), 11795987 (TIMEOUT, three of seven runs finished), 11795988, 11796001 (the four re-run), 11796002 (BeamDyn standalone) |
| values | F1 13.6076 m, E1 -1.4343 m, W1 / W2 / W3 -0.971015 / -2.55255 / -3.84993 deg, P1 / P2 / P3 15.2738 MW / 19.2928 MN m / 2.17503 MN, R1 / R2 / R3 15.8842 / 20.0638 / 2.48373, D1 = D2 -3.84206 %, D3 -12.4287 % (`t92/RESULT.md` section 2) |

Flags carried by every number against 0R (`logs/l5_twoway/t128/README.md` section 3;
`t92/RESULT.md`): the OpenFAST-level control CO was NOT MET as the pre-set wrote it (the nine
row-value reads agree within 2.9e-6; the failing reads are drift and spread diagnostics); K was
symmetrised at eta 0.50; one SONATA build per station, no replicate, no mesh-convergence
statement; the Richardson ladder is first-order with observed orders 0.58 - 1.1, "not asymptotic
for the twist rows".

AeroDyn and driver settings of the 0R decks. Recorded since 2026-12-27 (T138, section 4.10): the
manifest of the generator (`cases/l5_twoway_rated/openfast_deck_manifest.json`) now carries the
override table of the generation the reference decks use (`UA_Mod 3`) and the sha256 of their
`AeroDyn15.dat` (`0a4aeb81...6260`, one file in all 17 reference decks); until that date it was the
manifest of a superseded first generation and listed `UA_Mod: 0`. The q0 decks are later re-runs
of the generated ones (`logs/l5_twoway/t44/README.md`, part C). Read on 2026-12-27 from the deck
on scratch, `$SCRATCH/l5_twoway/t92/runs/flex_dt010/flex/` (`AeroDyn15.dat`, `run.fst`):

| file | settings read |
|---|---|
| `run.fst` | `CompElast 2` (ElastoDyn + BeamDyn), `CompInflow 1`, `CompAero 2`, `CompServo 0`, `Gravity 0.0`, `TMax 60.0`, `DT 0.01` (this rung of the ladder) |
| `AeroDyn15.dat` | `Wake_Mod 1` (BEMT), `BEM_Mod 1`, `Skew_Mod 1`, `TipLoss True`, `HubLoss True`, `TanInd True`, `AIDrag True`, `TIDrag True`, `DBEMT_Mod 0`, `UA_Mod 3`, `TwrPotent 0`, `TwrShadow 0` |

The generated decks and run directories exist on scratch only (`$SCRATCH/l5_twoway/t92/runs`,
`.../t92/blades`); tracked are the deck inputs under `logs/l5_twoway/t92/reference_inputs/`
(`common/`, the resampled yaml, the rigid 0R blade), the 0R blade and table under
`logs/l5_twoway/t92/products/`, and the manifest above. `AeroDyn15.dat`, `run.fst`, `BeamDyn.dat`
and `ElastoDyn.dat` themselves are tracked by hash only: if the scratch decks are deleted they
are regenerated with `tools/l5_twoway_openfast_deck.py` (not possible today as written: its deck
root `/scratch/leahk/eduardo.donestevez/ofruns/OpenFAST` no longer exists) plus the two edits of
`run.fst` listed in section 4.10.
The conversion of the IEA deck to OpenFAST v5 is recorded in Engram (AGENTS.md, "Build,
environment, dependencies").

The Zhou reference values are those of `logs/l5_twoway/t71/README.md` section 2 (Table 6 of the
paper for thrust and power, rigid / flexible: 2.53 / 2.20 MN, 16.11 / 14.76 MW; tip flap, edge
and torsion 13.86 m, -1.22 m, -3.60 deg, with the paper's second code at 14.10, -1.27, -3.77).
Citation and the source of each value: section 4.10.

### 4.10 Provenance of the OpenFAST reference

Source: `logs/l5_twoway/t138/RESULT.md` (T138, 2026-12-27; scripts and outputs beside it). Four
questions left open by the writing of this record (L320 (b1)) and their answers. No number of
sections 2 and 3 is changed by any of them.

**(1) The 0R blade is built from a resampled-airfoil yaml.** The resampled yaml differs from the
official one in the point lists of the eight airfoil outlines and in nothing else (11 526 leaves
equal; chord, twist, reference axis, layup, webs, materials identical). The outlines are the same
curves: at most 3.2e-4 chord between the two polylines, thickness within 2.2e-4 relative. It was
resampled because SONATA blends two master airfoils point by point by index, and the official
masters have unequal point counts (257 with the LE at index 129, 200 with the LE at 100): between
such masters SONATA's outline is 4 - 5 % thinner than the yaml's `rthick`
(`logs/l5_twoway/t90/RESULT_b.md`), while the shell follows `rthick`. So it is a change of the
discretisation of the input and not of the blade, but not a small change of the reference. SONATA
table of the resampled yaml over that of the official yaml (same job 11795978, `cutoff_style` 0,
mesh 400, one build per station):

| span | EI_flap | EI_edge | GJ | shear centre, chordwise |
|---|---|---|---|---|
| 0 - 0.20 R | 0.977 .. 1.000 | 0.976 .. 1.016 | 1.000 .. 1.003 | up to +0.0108 c (eta 0.10) |
| 0.25 - 0.60 R | 1.016 .. 1.139, mean 1.084 | 1.002 .. 1.007 | 1.014 .. 1.092, mean 1.056 | -0.0015 .. -0.0067 c |
| 0.65 - 1.0 R | within 3e-5 | within 4e-4 | within 8e-4 | within 0.0003 c |

On the rows (`logs/l5_twoway/t92/RESULT.md`): the reference tip flap goes from 14.1509 m (official
yaml, "style 0") to 13.6076 m (0R), so F1 of the run then read (11790528, pre-fix mesher) moved from -0.22 % to +3.76 % (on the closing runs: +0.36 / +0.33 % to +4.37 / +4.33 %, N20 / N30, L328); the D
nodal gaps moved by 0.07 pp; no row changed class. NOT SHOWN: the cause of the root-span
differences; a replicate or a mesh convergence of either SONATA table; that 201 points is itself a
converged resampling.

**(2) `UA_Mod`.** Every reference deck uses `UA_Mod 3`: the eight ladder decks and the control of
`$SCRATCH/l5_twoway/t92/runs` and the eight `t44/ref_dt*` decks they copy share one `AeroDyn15.dat`
(sha256 `0a4aeb81...6260`). The committed manifest said 0 because it was written by the first
version of the generator (commit 9e27d312, 2026-11-16); the generator was changed to 3 the same day
(68ed452e: with quasi-steady aerodynamics the flexible deck self-excites) and the decks regenerated,
but the committed copy was not refreshed. It is corrected: the four values that differed now equal
the regenerated manifest, the old ones are kept in it under
`superseded_first_generation_2026-11-16`. The reference decks differ from the generator's output in
`run.fst` (`DT` of the rung; `OutFmt "ES14.6E3"` instead of `"ES10.3E2"`) and in the blade file.
Effect of UA 0 against 3, stored rigid-structure twins of T44 (`logs/l5_twoway/t44/means.json`):
rigid thrust -0.007 %, rigid power -0.046 %, the flexible-minus-rigid delta of a deformed twin
+0.001 pp (thrust) and +0.003 pp (power). NOT SHOWN: UA 0 on the flexible rows.

**(3) Single precision.** The reference binary is single precision (GCC 15.3.0, built Sep 19
2026). The DT 0.01 rung of the 0R ladder, flexible and rigid, was re-run with the double-precision
binary (GCC 14.2.0, built Oct 27 2026; job 11801732) and read with the reader of the closing
table. Single minus double: power and torque +2.7e-5 relative (flexible), +4.2e-5 (rigid); thrust
+1.0e-5 / +1.7e-5; tip flap +2.8e-4 m (+2.0e-5); tip edge -4.4e-4 m (3.0e-4); twist at 0.6 / 0.8 /
0.95 R -1.2e-4 / -2.0e-4 / -2.4e-4 deg; D1 = D2 -0.0015 pp, D3 -0.0006 pp. That is three orders
below the 5 % bands and two below the 0.2 pp resolution of the delta rows: no class depends on it.
It is, however, larger than the uncertainty stored with q0 (`unc.style0R` of
`logs/l5_twoway/t92/closing_table.json`) in 11 of 13 rows, by up to a factor 20: that uncertainty
is the difference of two successive Richardson estimates and is not an error bar of the reference.
NOT SHOWN: the difference on q0 itself (one rung of four was run); precision separated from the
compiler (the two binaries are different builds). For scale, the time step moves the reference far
more: the rigid power rises 0.94 % from DT 0.01 s to q0 and D1 goes from -2.69 % to -3.84 %.

**(4) The Zhou values.** Zhou, Shen, Ma, Ouyang, Du, "Unsteady aeroelastic performance of the 15 MW
floating offshore wind turbine under surge condition", *Energy* 336 (2025) 138488,
doi:10.1016/j.energy.2025.138488. The PDF is held outside the repository and is not added. Every
value used is a printed table value, none is digitised from a figure:

| value | table | rows |
|---|---|---|
| thrust rigid / flexible 2.53 / 2.20 MN | Table 6 (p11), fixed condition | Z1, Z3 |
| power rigid / flexible 16.11 / 14.76 MW | Table 6, fixed condition | Z2, Z4 |
| reductions -13.0435 % (thrust), -8.3799 % (power) | computed from the Table 6 values above (the table prints 13.04 and 8.38) | Z5, Z6 |
| tip flap 13.86 m, edge -1.22 m, torsion -3.60 deg | Table 4 (p10), row "Present" | Z7, Z8, Z9 |
| 14.10 m, -1.27 m, -3.77 deg | Table 4, row "ALM-GEBT" (the paper's Ref. [67]) | the spread of the two codes used beside Z7 - Z9 |

Read from the PDF in entry L98 and recorded in `logs/l5_twoway/t71/README.md` section 2; not
re-read at this date. Not stated in the paper: blade pitch, prebend and presweep, the version of
the blade data, the station of the torsion value, the averaging window.

**Health references without a root-failure record.** The runs the health gates compare against
(11790528 for T126 / T129 / T135, 11790528 and 11782182 for T131) have no
`bem_root_failures.csv`. The readers take only the iteration statistics from a reference run; the
root-failure check is made on the run under test alone, so the reference's state enters no verdict,
and it is not reported at all (neither as unknown nor as zero). It is unknown.

## 5. Where the evidence lives

### 5.1 Coupled runs the closure rests on

`$SCRATCH` = `/scratch/leahk/eduardo.donestevez`. Each run directory holds `case/` (the three
files as run), `solid.log`, `fluid.log`, `bem_fsi_results/` (`bem_report.csv`, `bem_sectional.csv`,
`bem_root_failures.csv`, one folder per window), `results/<t>/` every 2 s (`fields.vtu`,
`state.npz`), the preCICE iteration, convergence and watch-point logs, `proof.out`,
`case_diff_check.txt`; about 1.3 GB for an N20 run. The run log `run-<jobname>-<jobid>.out` and the `provenance_*` folder are
in the task's folder under `logs/l5_twoway/`. Existence of every scratch path below was checked
on 2026-12-27 before the clean-up of section 5.5.

| run | job | mesh, read, load | scratch path | products in the repository | verified by |
|---|---|---|---|---|---|
| cut_n20 (**production**) | 11800099 | N20, `flat_cut`, dead | `$SCRATCH/l5_twoway/t126/cut_n20-11800099` | `logs/l5_twoway/t126/` (run log, gates, provenance); `logs/l5_twoway/t128/` (table) | L283 (table); health gates L280 |
| cut_n30 (**production**) | 11800097 | N30, `flat_cut`, dead | `$SCRATCH/l5_twoway/t126/cut_n30-11800097` | the same | L283 |
| ring_n20 | 11800098 | N20, `ring`, dead | `$SCRATCH/l5_twoway/t126/ring_n20-11800098` | the same (columns "ring") | L283 |
| ring_n30 | 11800096 | N30, `ring`, dead | `$SCRATCH/l5_twoway/t126/ring_n30-11800096` | the same | L283 |
| fol_n20 | 11800866 | N20, `flat_cut`, follower | `$SCRATCH/l5_twoway/t129/fol_n20-11800866` | `logs/l5_twoway/t129/` | L297 |
| fol_n30 | 11800867 | N30, `flat_cut`, follower | `$SCRATCH/l5_twoway/t129/fol_n30-11800867` | `logs/l5_twoway/t129/` | L297 |
| zhou_n20 | 11800873 | N20, `flat_cut`, dead, Zhou configuration | `$SCRATCH/l5_twoway/t131/zhou_n20-11800873` | `logs/l5_twoway/t131/` | L300 |
| zhou_n30 | 11800874 | N30, `flat_cut`, dead, Zhou configuration | `$SCRATCH/l5_twoway/t131/zhou_n30-11800874` | `logs/l5_twoway/t131/` | L300 |
| box_n20 | 11801338 | N20, `box_skin`, dead | `$SCRATCH/l5_twoway/t135/box_n20-11801338` | `logs/l5_twoway/t135/` (`table_box_n20.md`, `result_box_n20.json`, `box_n20/`) | L316 |
| box_n30 (DIAGNOSTIC, health gate failed) | 11801339 | N30, `box_skin`, dead | `$SCRATCH/l5_twoway/t135/box_n30-11801339` | `logs/l5_twoway/t135/diagnostic_n30/` | NOT independently verified (L318); the gate failure itself confirmed (L316) |
| reference of the case diff and of the health tool (T64 production N20, old mesher) | 11790528 | N20, `ring`, dead | `$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528` | `logs/l5_twoway/t64/` | not a result of this closure; needed to re-run or re-read |

### 5.2 Supporting jobs and the reference

| item | jobs | scratch path | products in the repository | verified by |
|---|---|---|---|---|
| rigid twins of the closing table | 11800472 | none kept beyond TMPDIR | `logs/l5_twoway/t128/rigid_n20.json`, `rigid_n30.json`, `twins.json` | L283 |
| T129 reading | 11801026, 11801028, 11801029, 11801060, 11801078, 11801079 | none | `logs/l5_twoway/t129/` | L297 |
| T131 reading | 11800941, 11801087 | none | `logs/l5_twoway/t131/` | L300 |
| T135 reading, N20 | 11801448, 11801450, 11801451, 11801453 | none | `logs/l5_twoway/t135/` | L316 |
| T135 diagnostic reading, N30 | 11801548, 11801554, 11801558, 11801577 | none | `logs/l5_twoway/t135/diagnostic_n30/` | not verified (L318) |
| T135b fixed-field twins | 11801342, 11801353 | `$SCRATCH/l5_twoway/t135b/` (462 MB; `run.out` gzipped) | `logs/l5_twoway/t135/t135b/` | L316 |
| T130 term study | 11800870, 11800875, 11800877, 11800926, 11800930 | `$SCRATCH/l5_twoway/t130/` (2.1 GB, 18 OpenFAST outputs) | `logs/l5_twoway/t130/` | listed as verified in L317 (entries L289, L291, L301) |
| T132 D3 budget | 11801172, 11801187, 11801207 | `$SCRATCH/l5_twoway/t132/` (1.7 GB) | `logs/l5_twoway/t132/` | L304 |
| T133 load-component split | 11801269, 11801300, 11801302 | `$SCRATCH/l5_twoway/t133/` (92 MB) | `logs/l5_twoway/t133/` | L306 |
| T134 section distortion, shear centre | 11801309 | `$SCRATCH/l5_twoway/t134/` (105 MB) | `logs/l5_twoway/t134/` | L309 |
| OpenFAST 0R reference | 11795978, 11795987, 11795988, 11796001, 11796002 | `$SCRATCH/l5_twoway/t92/runs` (3.0 GB), `$SCRATCH/l5_twoway/t92/blades`; q0 decks `$SCRATCH/l5_twoway/t44/ref_dt*`; derived yaml `$SCRATCH/l5_twoway/t90/IEA-15-240-RWT_resampled.yaml` | `logs/l5_twoway/t92/` | "only T93's arithmetic was independently verified" (L216); the 0R column is re-read by every verifier of section 2 (L297: "references equal `t92/closing_table.json`") |
| frozen code | - | `$SCRATCH/tmp/l5_t126/snap`, `$SCRATCH/tmp/l5_t129/snap`, `$SCRATCH/tmp/l5_t131/snap`, `$SCRATCH/tmp/l5_t135/snap`; the `.so` also in `$SCRATCH/tmp/l5_t64/snap60/` | commit 137b3dff (Python); the `.so` is in no commit | L297, L300 (src equal to 137b3dff, `.so` md5 equal in the run logs) |

Sizes are those the RESULT files recorded when the jobs ended. The verifiers' own working
folders (`$SCRATCH/tmp/verify_t129/`, `verify_t131/`, `verify_t132/`, `verify_t133/`,
`verify_t134/`, `verify_t135/`) hold their independent code; most verifications were reported
through the parent and have no `VERIFICATION.md` on disk (L283, L316).

### 5.3 What is in git and what is not

* In git (force-added; `logs/` is ignored by `.gitignore`): the folders
  `logs/l5_twoway/t126`, `t129`, `t130`, `t131`, `t132`, `t133`, `t134`, `t135` (with `t135b`
  and `diagnostic_n30`) and `t92`; the cases `cases/l5_twoway_rated/t126_*`, `t129_*`,
  `t131_*`, `t135_*`; the job scripts and tools named in section 4.
* **NOT in git on 2026-12-27: `logs/l5_twoway/t128/`**, the folder of the closing table
  (`table.md`, `result.json`, `RESULT.md`, the pre-set `README.md`, `ADDENDUM_1.md`,
  `rigid_n*.json`, `twins.json`, and the per-run products `cut_n*/`, `ring_n*/` with the
  `long/means.npz` that T130 - T135b read; 18 MB). `git ls-files logs/l5_twoway/t128` returns
  nothing. The files exist on disk only. The T128 values are also carried, to the printed
  digits, by L283 of the feature document and by the "dead (T128)" / "cut (T128)" columns of
  `logs/l5_twoway/t129/table.md` and `logs/l5_twoway/t135/table_box_n20.md`, which are in git;
  the ring columns, the relative differences and the mesh shares are not.
* Also not in git, and read by the chain: `logs/l5_twoway/t22/health.py`,
  `logs/l5_twoway/t44/dt_refs5.json`, `logs/l5_twoway/t23/rigid_cone_N20_t23.json`,
  `logs/l5_twoway/t69/rigid_cone_N30_t69.json`, `logs/l5_twoway/t65/measure.json`,
  `logs/l5_twoway/t69/nodal/measure.json` (section 7, item 10).
* Not in git by nature: the scratch run directories, the snapshots, the `.so`, the OpenFAST
  decks and outputs, the SLURM accounting record used for the submission lines of section 4.4.

### 5.4 Deleted on 2026-12-26 (L282)

The group scratch quota (2 TB) was exceeded by 313 MB and stopped writes; by the user's decision
the following were deleted:

* `$SCRATCH/tmp/check-full-11782196`; `$SCRATCH/tmp/l5_t127/{after, job-11800479, job-11800485, job-11800499}`;
* every OpenFAST `*.chkp` under `$SCRATCH/l5_twoway` (584 files, 93.8 GB); the `.out` files are kept;
* the CalculiX `*.frd` of `$SCRATCH/tmp/l5_t40`, `l5_t60`, `l5_t64` (12 files, 36.1 GB);
* `fields.vtu` of the superseded coupled runs under `$SCRATCH/l5_twoway`, except those of t126,
  t118, t64, t69, t107, t68 (list: `/prj/leahk/eduardo.donestevez/deleted_vtu_20261226.txt`).
  Those runs can no longer be re-read by the field tools; their `state.npz`, csv, logs and cases
  remain.

None of the runs of section 5.1 lost a file in that deletion (t126 and t64 are in the kept
list; T129, T131 and T135 ran after it).

### 5.5 Scratch clean-up of 2026-12-27

First tier, deleted on 2026-12-27 by the user's decision (the exact list, 1044 absolute paths, is tracked in
`logs/l5_twoway/cleanup_2026-12-27/delete_final.txt`, the per-path record in `delete.log`, the groups in `groups.md`):

| group | size | what was lost |
|---|---|---|
| dry, smoke and login-node runs | 0.03 GiB | aborted, dry and smoke attempts; no result of a closure |
| per-job TMPDIRs without data products | about 1 GiB | MPI segments, caches, intermediate files |
| pytest basetemps and `check-*` | 0.14 GiB | nothing |
| OpenMPI session directories | 0.61 GiB | nothing |
| CalculiX `*.frd` and OpenFAST `*.chkp` | 1.13 GiB | fields and restart points; `.inp`, `.dat`, `.out` remain |
| verifier scratch copies | 0.66 GiB | mutated tree copies and temporaries; the verifiers' scripts remain |
| cargo `target` (`tmp/l5_t34/target`) | 2.41 GiB | build cache; rebuilt from the commit |
| OpenFAST `run.out` time series of T38 (OLAF), T110 and T114 (Trigaux) | 9.87 GiB | the time series; their means and standard deviations are in tracked json; re-reading needs an OpenFAST re-run |

Kept on purpose: the 48 per-job TMPDIRs that hold data products (`a2_with_data.txt`); every `fields.vtu`; the frozen code
snapshots; the OpenFAST style 0R reference series of the closing table (they were not in the list); every run directory of
section 5. After the deletion the six runs checked (`t126/cut_n20`, `cut_n30`, `t129/fol_n20`, `t131/zhou_n30`, `t135/box_n20`,
`t64` 11790528) and the frozen extension were in place; group scratch 1.876 T -> 1.858 T of 2 T.

The frozen Rust extension (md5 8d1ae33ad5c32e2b6310420b5b270fb6), which is in no commit, was copied out of scratch to
`/prj/leahk/eduardo.donestevez/aeroelast_frozen/l5_t34_so/` on 2026-12-27.

Second tier, deleted on 2026-12-27 by the user's decision (tier S1 of the second inventory: superseded runs and folders that no
committed tool, test or document reads and whose numbers are in a committed product; 573 absolute paths, 28.4 GiB, tracked in
`logs/l5_twoway/cleanup_2026-12-27/second_list_s1.txt`, record `delete_second.log`: deleted 573, skipped 0, failed 0). Largest:
the one-way run `l5_oneway/full-11743499` (6.6 GiB), `tmp/l5_t116_verify` (3.8 GiB), 122 unreachable meshes of
`tmp/v2_blade_cache` (1.75 GiB), test-tree copies, and coupled N30 runs of early December that predate the fixes. Also deleted:
177 untracked CalculiX `*.frd` / `*.12d` files and the Python venv `logs/check/l3-d3` inside `logs/` (record `delete_logs.log`;
no tracked file was touched), and the merged, clean worktrees `fem-shell-ladder` and `fem-shell-rm-dead` (their branches remain).

Kept: tier S2 (25.2 GiB: superseded as results, but a committed tool or test opens them by path; five test files SKIP silently
when their scratch path is absent, so deleting S2 would hide tests instead of failing them), S3 and S4. Checked in place after
the deletion: the runs of the closure, `l5_twoway/t3/common` (every 0R deck resolves its inputs through a symlink to it),
`t5d/of_flex` (deck source of the T80 rigid twin), `t92/runs`. Group scratch 1.858 T -> 1.831 T of 2 T.

Before the second tier was deleted the following were put under version control or copied out of scratch: the OpenFAST style 0R
reference inputs (`logs/l5_twoway/t92/reference_inputs/`: rigid blade file, resampled-airfoil yaml, common deck inputs), the
READMEs and tables of 25 early L5 log folders, and copies of the production code snapshot and of the SONATA / ANBA4 sources
under `/prj/leahk/eduardo.donestevez/aeroelast_frozen/`.

## 6. Open after the closure

The list of L317, "OPEN, OUTSIDE THIS CLOSURE":

1. The geometrically nonlinear static of the shell on the real blade: the one run that decides
   (C1) on our model and the true size of (C2).
2. The estimator: `box_skin` as implemented feeds a sawtooth at the tip (box strips and ring
   fallback strips alternating, L316) and reads +0.15 deg high at 0.2 R (L305); a read that is
   the box where the skin is outside linear validity does not exist.
3. For L3: the taper bend-twist term against a tapered beam reference, the root to 0.3 R, the
   shear centre outboard of 0.7 R.
4. Zhou: the causes of Z5 / Z6 and Z8.
5. Housekeeping of L284 / L292: the key-less cases and tools written before T127, and the
   reference of `test_twist_estimator_box_skin_t53` (opened as T136 and T137 on 2026-12-27,
   S29, L319).
6. The diagnostic read of `box_n30` outside the pre-set (S28): done, L318 (section 2.5); it
   changes nothing of the closure.
7. `AGENTS.md`, section "L5 two-way state", describes L284 and is to be rewritten at the next
   session start.

Also stated by L317 and not closed by it: two meshes are a difference, not a convergence proof,
and W2 is outside the S6 band between them; under T93's rule as written no row is classed
FORMULATION LIMIT.

## 7. Differences between the log entries and the files, found while writing

Found on 2026-12-27 by re-opening every source table after writing sections 2 and 3. None
changes a class or a statement of the closure. Items resolved later the same day say so.

1. **The closing table's folder is not in git.** L317 and the feature document cite
   `logs/l5_twoway/t128/` as the product of the closing table; `git ls-files` returns nothing
   for it (section 5.3). RESOLVED: tracked since commit bede6e8c. The numbers of section 2.1 were copied from the files on disk and
   agree with L283 and with the T128 columns of the T129 and T135 tables.
2. **Sign of Z8 and Z9 in `logs/l5_twoway/t131/table.md`.** L317 gives Z8 as -14.5 / -14.7 %;
   the file prints +14.48 / +14.71. The file carries the known sign defect of the wrapped reader
   for negative references; L300 is the correction (section 2.3). RESOLVED: regenerated (T142).
3. **(B), "+0.36 / +0.37 deg at 0.6 R with `flat_cut`".** L317 writes this as "the linear twist
   difference carried by the flap force". In `logs/l5_twoway/t133/RESULT.md` section 11 the
   figure +0.362 / +0.369 deg is the TOTAL of all load components with the `flat_cut` read; the
   flap-force component alone is +0.473 / +0.470 deg, offset by the pitching moment
   (-0.122 / -0.113 deg). The statement that the flap force is the carrier is the file's; the
   number is the total, not the component (section 3.2 gives both).
4. **(C1), "+1.88 / +1.83 pp of D3".** These are T132's order means (+1.878 / +1.832,
   `logs/l5_twoway/t132/RESULT.md`). The single-order values of T130 are +1.858 / +1.811
   (`logs/l5_twoway/t130/RESULT.md` section 2). Both are within the 0.2 pp resolution.
5. **`logs/l5_twoway/t135/t135b/RESULT.md` section 6** still says "Independent verification:
   none of these numbers was verified by a second reader". It was written before the
   verification; L316 records T135b as PASS. A dated status block at its top says so (T142).
6. **`logs/l5_twoway/t135/table_box_n20.md`** is titled "box_n20 only (the other run not
   finished)" and its N30 block says "run not finished". The run finished and failed a health
   gate (L315); the N30 values exist only in the diagnostic table (section 2.5). A dated status
   block at its top says so (T142).
7. **`logs/l5_twoway/t128/RESULT.md`** says "The acceptance of this table is the user's and is
   NOT given". It was written before the decision; the acceptance was given on 2026-12-26 (S21,
   L285) and confirmed with the compensation statement attached on 2026-12-27 (S28, L317). A
   dated status block at its top says so (T142).
8. **Stale comments in the case files**: "100 s" in the headers of `solid.yaml`
   and `precice-config.xml` (the runs are 60 s); "5e-3 s ... 7.55 RPM" and "element_size=0.25,
   n_samples=300" in comments of `precice-config.xml` (the window is 1e-2 s, the mesh is the
   chord-scaled gmsh mesh); `cases/l5_twoway_rated/README.md` opens with "PREPARED, NOT RUN".
   The keys, not the comments, are what section 4.3 records. The full list is
   `cases/l5_twoway_rated/COMMENTS_ERRATA.md`; the case files stay byte-equal to the runs'.
9. **Rounding in L317**: W1 "+0.58 / +0.59 deg" is +0.584 / +0.585 in the table (N30
   +0.5850013 in `result.json`).
10. **Files the reading chain needs that were not in git** (besides `logs/l5_twoway/t128/`;
    RESOLVED: tracked since commit e5ea5b6f):
    `logs/l5_twoway/t22/health.py` (the drift step of the health gate),
    `logs/l5_twoway/t44/dt_refs5.json` (read by `tools/l5tw_t128_read.py:113`),
    `logs/l5_twoway/t23/rigid_cone_N20_t23.json`, `t69/rigid_cone_N30_t69.json`,
    `t65/measure.json`, `t69/nodal/measure.json` (the pre-fix twins of `twins.json`).
11. **Reading tools changed after the tables were made.** `tools/l5tw_t65_nodal.py` (the D1 - D3
    nodal tool) and `tools/l5tw_t64_ladder.py` were modified on
    2026-12-27 (T136 pin of key-less cases, commit 4ff09402). The tables were made with
    sha256 `29a86456...` of `l5tw_t65_nodal.py` (`logs/l5_twoway/t128/login_nodal.log`); the
    file on disk was `c5bbbad3...` when this was written. A re-read today runs a different file;
    an independent verifier re-read `cut_n20` with it and got D1 - D3 equal to round-off (L322).
12. **Column header of `logs/l5_twoway/t131/table.md`** said "Zhou (ALM-GEBT)" (corrected, T142). The
    value compared is the paper's "Present" method (LL-FVW + GEBT); ALM-GEBT is the value in
    brackets (`logs/l5_twoway/t71/README.md` lines 48, 58).
13. **D1 and D2 nodal are not the same number** (-4.1406 against -4.1398 pp, N20), although
    power = omega x torque on the rigid side and in CCBlade's integral: the flexible nodal power
    is read from the solid's column "Aero Power Rotor Equivalent [W]", not formed as omega x
    torque (`tools/l5tw_t65_nodal.py:115`; the tool records the ratio as a consistency value
    with no limit). Cause (T142): that column is the phase sum P(t) + P(t - T/3) + P(t - 2T/3) of
    one blade's power, so two thirds of its last-revolution mean comes from windows 2.65 s and
    5.29 s earlier. With omega x torque D1 would be -4.1398 / -4.1216 pp (N20 / N30), equal to
    D2: a shift of +0.0008 / +0.0009 pp, no class change. Not applied.
14. **The `flat_cut` profile is not monotonic at the tip.** Mean field of the production runs,
    N20 / N30: -3.8325 / -3.8269 deg at 0.9 R, -4.2275 / -4.2131 at 0.95 R, -3.8570 / -3.8340
    at 1.0 R (`logs/l5_twoway/t135/t135b/RESULT.md` lines 95 - 97); per strip on the box_n30
    field, `flat_cut` re-read: -3.8333, -4.5680, -3.7828, -3.3926, -3.2121, -3.3539, -3.7339
    deg at strips 46 - 52 (`table_diagnostic_box_n30.md` lines 50 - 56). W3 (0.95 R) and Z9a
    (the tip strip) are read on this profile.
