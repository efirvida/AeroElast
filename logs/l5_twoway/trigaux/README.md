# L5 comparison against Trigaux, Chatelain, Winckelmans (2024): DRAFT pre-set

**STATUS: DRAFT, NOT ACCEPTED.** Written 2026-12-23 for the user to accept or change. Nothing here is frozen and this file is
NOT hashed: a hash and a freeze line are added only after the user accepts it (section 9). Documentation only: no run, no job,
no code, no deck edit, no number of ours computed. Every row, tolerance and class below is a proposal.

Source: Trigaux F., Chatelain P., Winckelmans G., Wind Energy Science 9, 1765-1789 (2024), doi 10.5194/wes-9-1765-2024
(LES with a flexible actuator-line method (ALM) + BeamDyn, against OpenFAST BEM + BeamDyn and OLAF + BeamDyn, IEA 15 MW).

Origin: user message 2026-12-23 (verbatim, `odd/tasks/l5-two-way.md` L244): "Por otro lado pudieras buscar otras fuentes de
articulos fsi de esta turbina que nos permita ampliar la validacion". Parent question "¿Abrimos la comparación contra Trigaux 2024
como nueva referencia de L5?"; user answer "Las dos cosas en paralelo" ("Lectura de Trigaux con pre-set y confirmación de Rinker /
Task 47, ambas sin corridas"). Specs carried: S5, S14, S17 (`odd/tasks/l5-two-way.md:12`, `:83`, `:86`).

## 0. Tags

| tag | meaning |
|---|---|
| **[P]** | FROM THE PAPER, as extracted by a read-only explorer. **Not verified by the parent or by this writer; nobody here has opened the paper.** |
| **[P, arith]** | arithmetic done here on [P] numbers only (no number of ours). Reproducible with a pocket calculator; shown where used. |
| **[R path:line]** | FROM THE REPOSITORY, read by this writer (or a command run by it: `openfast -v` only). |
| **[A]** | ASSUMED. Needs a check, a decision or the authors' data before it carries weight. |

## 1. Purpose, and what this source can and cannot arbitrate

**Purpose.** Widen the L5 validation with an independent, published FSI result of the same turbine (user request above). It is a
NEW reference at a NEW operating point; it replaces nothing in the L5 closing table (`logs/l5_twoway/t95/CLOSING_TABLE.md`), which
stays as it is, and L5 two-way remains open and not accepted (L224, L244).

**Operating point [P]:** steady uniform wind U = 9 m/s, rotor speed prescribed 6.45 rpm (TSR 9), no drivetrain; tilt -6 deg, cone
4 deg, prebend 4 m, hub radius 3 m, gravity ON; BeamDyn for the blades in all three methods with "the structural data provided in
Gaertner et al. (2020)", torsional damping increased (value NOT STATED); OpenFAST v3.5.0, dt 0.0005 s; BEM with 50 radial locations,
Prandtl tip and hub loss, tangential induction, drag in axial and tangential induction, Glauert correction, blade curvature NOT
modelled in the BEM; averages over the last four rotations of 200 s; displacements in the blade root frame (tilt, rotation and cone
included) relative to the undeflected configuration; torsion positive nose-up, at the tip.

**This is NOT the L5 rated point.** L5 is 10.59 m/s, 7.56 rpm [R cases/l5_twoway_rated/t107_n20/fluid.yaml:22, solid.yaml:34].
No existing L5 row (P, R, F, E, D, W, Z) is compared against this paper: every row below would be NEW, and putting any of them
into the L5 acceptance is the user's decision (Q1, section 8). TSR check [P, arith]: Omega = 6.45 rpm = 0.67544 rad/s, times 120 m
over 9 m/s = 9.006 (9.079 with R = 120.97 m), so the stated TSR 9 corresponds to R = 120 m; nominal rotor radius, not the blade
tip station of our meshes.

**Table 1 of the paper, as the explorer read it from an image [P]:**

| | rigid CT | rigid CP | flexible CT | flexible CP | tip flap [m] | tip edge [m] | tip torsion [deg] |
|---|---:|---:|---:|---:|---:|---:|---:|
| ALM | 0.822 | 0.532 | 0.743 | 0.503 | 11.92 | -1.02 | -2.82 |
| OLAF | 0.836 | 0.544 | 0.765 | 0.517 | 12.27 | -1.08 | -2.80 |
| BEM | 0.804 | 0.488 | 0.732 | 0.479 | 11.76 | -1.02 | -2.83 |

Consistency check of the explorer's read against the paper's words [P, arith]: flexible-minus-rigid CT is -9.61 % (ALM), -8.49 %
(OLAF), -8.96 % (BEM) ("all methods predict a 9 % decrease"); CP is -5.45 % (ALM), -4.96 % (OLAF), -1.84 % (BEM) ("closer to 5 %
for the ALM and OLAF, whereas the BEM predicts a smaller reduction of 2 %"). The table read and the sentences agree, which is some
evidence the numbers were read correctly; it is not verification (a digit could still be wrong in a way that preserves the ratios).

**NOT STATED in the paper [P]:** pitch, air density, CT / CP reference area and density, BeamDyn element count and order, which tip
node, unsteady aerodynamics and skew model, tower present or not, blade file version. Data: "The presented simulation results are
available upon request."

**What it can arbitrate (proposed):**
* Our tip flap, tip edge and tip torsion of a flexible blade, and the flexible-minus-rigid thrust and power, against a published
  BeamDyn + BEM result at a tilted, coned, gravity-loaded operating point (rows TG1-TG7, section 3).
* The fluid-model spread on the SAME structure: the three columns share BeamDyn, so the ALM / OLAF / BEM differences are a pure
  fluid-model term [P]. From the table [P, arith]: tip flap spread 0.51 m (4.3 % of the BEM value), tip edge 0.06 m (5.9 %), tip
  torsion 0.03 deg (1.1 %), flexible-minus-rigid CT 1.12 pp, CP 3.61 pp. That is the only measure found so far of how much of a
  gap to a BEM column a better fluid model could explain on this turbine, which is what S17 asks (`odd/tasks/l5-two-way.md:86`:
  "solo quiero saber si el modelo de fluido explica la diferencia").

**What it cannot arbitrate:**
* **The structural model.** All three columns use BeamDyn with the Gaertner et al. data [P]. There is no independent structural
  reference in it; the L5 rule that SONATA arbitrates the structural model (S6, `odd/tasks/l5-two-way.md:13`) is untouched, and our
  q0 is the style-0R SONATA BeamDyn blade, not the stock deck blade [R logs/l5_twoway/t95/CLOSING_TABLE.md:1-3 (style 0R q0), logs/l5_twoway/t110/README.md:80-84 (tables)].
* **A fixed blade table.** Which BeamDyn blade file the paper used is NOT STATED beyond "Gaertner et al. (2020)" [P]. That is the
  deck family [A]. Blade-table swaps move OpenFAST's numbers, not ours [R logs/l5_twoway/t110/RESULT.md:17 ("the blade-table swap moves OpenFAST's number, not ours")]; Step A brackets it.
* **Mesh-independent torsion.** The tip torsion row inherits the declared W3 limitation (trailing-edge panel, not mesh-converged
  over N20 / N30 / N40) [R odd/tasks/l5-two-way.md:100 (T40); CLOSING_TABLE.md:73].
* **Normalised absolute CT / CP** until Step A shows which normalisation the paper used (NOT STATED). Ratios (flexible over rigid)
  do not depend on area, density or the normalisation, which is why the delta rows are the primary power / thrust rows.

## 2. Two-step design

Both steps are pre-set here; neither is run. Step A comes first: the comparison of our model with the paper is not read before the
reproduction band of Step A is known.

### 2A. Step A: reproduce the paper's BEM + BeamDyn column with OUR OpenFAST

**Which OpenFAST we have.** v5.0.0, not the paper's v3.5.0 [P]. Verified by this writer with `openfast -v` on three binaries (no run):
`$SCRATCH/conda-envs/openfast/bin/openfast` (v5.0.0, GCC 15.3.0, the binary default of `tools/l5_twoway_openfast_deck.py:43`),
`$SCRATCH/tools/openfast-env/bin/openfast` (v5.0.0, GCC 14.3.0, the modal one), `$SCRATCH/openfast-5.0.0-dp-omp/bin/openfast`
(v5.0.0, GCC 14.2.0). The stored decks and the T80 / T110 / T47 runs used v5.0.0: `$SCRATCH/conda-envs/openfast/bin/openfast`
(single precision) and `$SCRATCH/openfast-5.0.0-dp/bin/openfast` (double precision, one core per case) [R logs/l5_twoway/t80/README.md:29;
logs/l5_twoway/t110/README.md:85]. No v3.5.0 binary was found; none was searched for outside `$SCRATCH` (not exhaustive). Version
difference v3.5.0 vs v5.0.0 is therefore one more unbracketed item; it is carried as a limitation, not hidden.

**Deck sources.** `tools/l5_twoway_openfast_deck.py:42` reads the stock IEA-15 monopile deck from
`/scratch/leahk/eduardo.donestevez/ofruns/OpenFAST`; **that directory does not exist now** (checked 2026-12-23). The generated decks
survive in `$SCRATCH/l5_twoway/openfast/{common,flex,rigid}` with the manifest `cases/l5_twoway_rated/openfast_deck_manifest.json`
(sha256 of every source and generated file) [R]. AGENTS.md says the same about older `/tmp` paths ("rebuild rather than reuse");
Step A therefore starts from those generated decks or from a rebuilt stock deck (Q7).

**Generator limits [R tools/l5_twoway_openfast_deck.py:47-48]:** rpm (`RPM_RATED = 7.56`) and wind (`WIND = 10.59`) are module
constants, not options; tilt and precone come from the deck's ElastoDyn (-6 / -4 deck values, `cases/l5_twoway_rated/README.md`
header); gravity is an option (`--gravity`, :217); `--dt`, `--tmax` are options (:214-215). Step A needs rpm and wind as parameters
(a code change: NOT done here, not authorised by this task).

**Nominal Step A case (proposal).** The L5 decks with: 9 m/s uniform, 6.45 rpm fixed (ElastoDyn RotSpeed, GenDOF / DrTrDOF off as in
the L5 decks [R tools/l5_twoway_openfast_deck.py:18-20]), pitch 0, tilt -6 / cone -4 (deck convention; see 3.0), gravity on (9.81),
tower DOFs off and tower aero off (the L5 decks [R :18-20, :70-75]), AeroDyn BEM_Mod 1 / Wake_Mod 1 / DBEMT_Mod 0 [R :66-75],
the paper's BEM switches where AeroDyn has them (tip loss, hub loss, tangential induction, drag in axial and tangential induction
on: check each against the deck's AeroDyn file in the pre-set, not read here), deck blade table, loose coupling (ModCoupling 1),
DT 0.01. Window: last 4 whole revolutions (T_rev = 60/6.45 = 9.302 s, 4 revolutions = 37.21 s [P, arith]), after a settled start
(health gate: revolution-to-revolution drift, as in the T47 / T44 tooling).

**Why loose coupling.** At a coarse DT, tight-coupled BeamDyn runs carry a spurious AeroDyn inflow proportional to DT (T44, L127-L130:
epsilon = Omega * GammaPrime; absent with ModCoupling 1); T47 re-based the references with a DT ladder 0.005 / 0.0025 / 0.00125 plus
Richardson, and the loose runs corroborate [R odd/tasks/l5-two-way.md:104, :107]. T110 found the loose-coupling result flat in DT
0.010-0.020 (<= 0.0022 pp, 0.0005 m, 0.0004 deg) [R logs/l5_twoway/t110/RESULT.md:20]. The paper's dt of 0.0005 s [P] is 20 times
smaller than our DT 0.01, so by the T44 proportionality [A] its tight-coupling artefact would be about 5 % of ours; the paper's
coupling mode is NOT STATED.

**Sensitivity bracket over each NOT STATED item (one at a time around the nominal; the widths are proposals):**

| item | NOT STATED / unknown in the paper | nominal | bracket (proposal) | evidence for the width |
|---|---|---|---|---|
| pitch | NOT STATED [P] | 0 deg | -1 / +1 deg | [A]: TSR 9 at 9 m/s is the design-TSR point (L5 decks use pitch 0 [R fluid.yaml:24]); the width is a guess |
| air density | NOT STATED [P] | 1.225 | 1.2 | [A] LES default unknown |
| torsional damping | "increased", value NOT STATED [P] | deck BeamDyn mu | torsional / all mu x10 | [R tools/l5_twoway_openfast_deck.py:66-68]: mu x10 with UA 0 gave the same flexible means within 0.05 % at the rated point |
| unsteady aero | NOT STATED [P] | UA_Mod 3 (L5 decks) | UA_Mod 0 (quasi-steady) | [R :66-69]: UA 3 was chosen because quasi-steady aero gave a self-excited ~3.6 Hz torsion-flap mode with the converted flexible deck; the paper's increased torsional damping may be exactly that remedy [A] |
| skew model | NOT STATED [P] | Skew_Mod 1 (deck) [R :20] | Skew_Mod 0 | T42: the Skew_Mod 0 / UA_Mod 0 twin agrees with the physical frame [R odd/tasks/l5-two-way.md:102] |
| BeamDyn element count / order | NOT STATED [P] | deck value | next order up | [A] none stored |
| tower | NOT STATED [P] | DOFs off, aero off (L5 decks) | TwrPotent / TwrShadow on | [A] none stored; the nominal is a rigid tower, not an absent one |
| hub radius | 3 m [P] vs deck 3.97 m | deck 3.97 [R fluid.yaml:35] | 3.0 | [P] vs [R]: the explorer's "hub radius 3 m" differs from the deck value; either the explorer misread or the paper changed the hub; tip radius moves with it |
| blade table | "Gaertner et al. (2020)" [P] | stock deck blade | style 0R (the L5 q0 table) | [R logs/l5_twoway/t110/README.md:80-84] |
| DT | 0.0005 s [P] | 0.01 loose | 0.005 / 0.0025 / 0.00125 tight + Richardson (T47 recipe); one DT 0.0005 tight case optional | T44 / T47 |
| CT / CP normalisation | NOT STATED [P] | OpenFAST's own `RtAeroCt` / `RtAeroCp` [R tools/l5_twoway_openfast_deck.py:78] | pi R^2 with R 120 m, 1.225 | [A] the paper used OpenFAST outputs; Step A shows whether they reproduce Table 1 |

**Reproduction band per row (proposal).** For each quantity q in {tip flap, tip edge, tip torsion, rigid CT, rigid CP, delta CT,
delta CP}:
`floor_q = max( |OF_nominal_q - paper_BEM_q| , max_k OF_k_q - min_k OF_k_q )` over the bracket cases k.
Reading: if `|OF_nominal_q - paper_BEM_q| <= 5 %` of the paper value (delta rows: <= 0.2 pp) the row is **REPRODUCED**; otherwise
it is **NOT REPRODUCED** and the paper's number is not a reference for that row (it stays reported beside ours, never as the
verdict). The floor enters the tolerance of the row in Step B (section 3).

**Cost (estimates, [A]; scaling from stored timings).** T110: about 11 min per OpenFAST BEM case at DT 0.01, 60 s, loose coupling,
one core [R odd/tasks/l5-two-way.md:171 (T110: "about 11 min per BEM case")]. 60 s at 6.45 rpm is 6.45 revolutions, so a 4-revolution window
needs the first 22.8 s to be settled: 60 s is the proposed length, 80 s if the health gate fails. About 14 nominal-plus-bracket
cases x ~11-15 min = 2.5-3.5 h serial; the DT ladder (3 tight cases at DT 0.005-0.00125, 4-40x more steps than DT 0.01): hours; one
DT 0.0005 case over 200 s (400000 steps against 6000, linear scaling [A]) is of the order of 12 h and is optional (Q5).

### 2B. Step B: our shell + CCBlade at the same operating point

Run the production coupled case (cases of `cases/l5_twoway_rated/t107_n20/`, `scripts/slurm/l5_t107_n20.sbatch`) at the paper's
point. Mesh rule (AGENTS.md physics discipline 9): gmsh chord-scaled N20 with N30 as the convergence point; a row is read only if
`|q(N20) - q(N30)| <= 1 %` (S6, `odd/tasks/l5-two-way.md:13`; deltas <= 0.2 pp); otherwise the row is "not converged for this
quantity" and gets no verdict. N20-N30 closeness at the L5 rated point (tip flap, tip edge, means, deltas inside; twist at 0.8 R
outside) [R odd/tasks/l5-two-way.md:80 (T28), :1541 (L97)] is not evidence for this operating point.

**Case changes needed (list; none made here):** `bem.wind_speed` 9 and `performance.flow_velocity` 9, `bem.omega.initial` and
`solver.rotor.omega` 0.67544 rad/s (6.45 rpm [P, arith]) [R fluid.yaml:22, :27; solid.yaml:34]; `bem.tilt` -6, `bem.precone` -4
(+ `cone_structure true`, solid side `bem.precone`) [R fluid.yaml:40-42, solid.yaml:74-75]; gravity on (see below); prebend from the
official yaml (the paper's 4 m [P] is not checked against the yaml here); `hub_radius` 3.97 [R fluid.yaml:35] (the paper's 3 m is
the open item of Step A). The sign of the paper's cone 4 is NOT STATED beyond the explorer's "cone 4 deg" [P]; the deck convention
is negative = upwind [R docs/formulations/teoria_formulacion_fsi_rotor.md:148-152] and the IEA-15 deck values are -6 / -4 [R
cases/l5_twoway_rated/README.md header]; that the paper means the deck's physical coning is [A].

**Gravity with tilt: the one place our solver has no tested path.** The solid case has no `tilt` key: tilt exists only in the BEM
(`fluid.yaml:40`), and the solid's rotor axis is [0, 1, 0] with a global gravity vector rotated by R^T(theta) each step
[R logs/l5_twoway/t32/README.md:37-39, rotor.py:517, :2407]. T32 ran gravity ON only at tilt 0 / cone 0 (Zhou configuration) and
found gravity moves the revolution means by <= 0.1 pp / 0.015 MW / 0.014 m [R odd/tasks/l5-two-way.md:92 (T32)]. With tilt -6 the
shaft-axis component of gravity (order sin 6 deg of g) is NOT azimuth-averaged away: it is a steady load along the rotor axis, in the
flap direction, and T32's bound does not cover it [A]. Options (listed, not chosen):
(a) gravity on with the vector rotated by the tilt so the shaft-axis component is present (needs a derived, tested sign; no
existing run or test does this: unverified); (b) gravity on as in T32, tilt component neglected (a known omission; bounded only
by a measurement); (c) gravity off, declared. OpenFAST (Step A) applies tilted gravity natively, so (b) and (c) are not
same-model comparisons with Step A.

**Production keys: options, not a choice.** (Pending with the user, AGENTS.md "L5 two-way state".)
1. Twist estimator: `bem.twist_estimator: ring` (production default, skin wall-length weights) or `box_skin` (opt-in, T61). Default
   must not change (AGENTS.md "Conventions that bite", section rotation).
2. Load direction and moment axis: `bem.deformed_load_direction` and `bem.deformed_moment_axis`, both off (the T64 / run 11790528
   production N20 configuration) or both on (T107 configuration, `cases/l5_twoway_rated/t107_n20/fluid.yaml:49-50`). A rigid twin
   must use the same two keys [R t107_n20/fluid.yaml:50, cases/l5_twoway_rated/README.md (t107_n20 row)].
3. Flap and edge feedback channels: `bem.deformed_precurve` (default on since L147) and `bem.deformed_presweep` (opt-in, T50).
   The paper's BEM does not model blade curvature [P]; whether that means "no feedback of the deformed axis" or "no curved-blade
   induction correction" is not clear from the explorer's wording [A]. T4b measured the precurve channel at the rated point:
   +2.03 % torque / power, +1.71 % thrust of rigid [R odd/tasks/l5-two-way.md:53], i.e. not small against a 0.2 pp or 5 % band,
   so a precurve-off variant is the one that matches the paper's BEM if the first reading is right.
4. Fixed by earlier decisions (state, do not re-open): `kg_use_deformed_coords false` (L84), `structural_velocity` on, `wall_flow_realisation false`,
   `web_min_thickness 0.001`, `cone_structure true`.
5. Polars: the L5 case file carries NeuralFoil keys (`fluid.yaml:36-38`) and the case README says "deck-polars or YAML polars" for
   the rigid reference [R cases/l5_twoway_rated/README.md ("Our rigid twin")]; which is used must be read and written into the
   pre-set before any run (not read here).
6. Rigid twin: the L4 rigid BEM (`BEMSolver`, `scripts/slurm/l5_t5_rigid.sbatch` and siblings exist [R]) with the same tilt, cone,
   prebend, rpm, wind, and the same keys of item 2; cheap compared with the coupled run. Its configuration is not read here.

**Run length and averaging.** The paper averages the last four rotations of 200 s [P]. Our whole-revolution mean over a coupled
60 s run at 6.45 rpm leaves 6.45 revolutions; 4 revolutions need 37.21 s [P, arith], so the first 22.8 s must be settled (the T20
N20 60 s run was periodic to 1e-6 between revolutions at 7.56 rpm [R odd/tasks/l5-two-way.md:68]; not shown at 6.45 rpm). A health
gate (revolution-to-revolution drift, as `tools/l5tw_t61_health.py`) decides whether 60 s is enough; if not, 80 s (cost scales ~
linearly [A]).

## 3. Proposed rows

### 3.0 Frames and signs (what each mapping rests on)

* **Flap and edge.** Paper: displacements in the blade root frame (tilt, rotation, cone included), relative to the undeflected
  configuration [P]; flap positive in the table [P], edge negative [P] (the explorer gave signs of values, not the paper's
  definition of the positive edge direction: [A]). OpenFAST: `B1TipTDxr` (flap) and `B1TipTDyr` (edge), root frame [R cases/l5_twoway_rated/README.md ("Quantities to extract"); logs/l5_twoway/t110/README.md:76]; the paper's definition is [A] the same as TDxr / TDyr.
  Our rows F1 and E1 are already compared against those channels with the same signs (F1 ours +14.12 against q0 +13.61; E1 ours
  -1.425 against q0 -1.434 [R logs/l5_twoway/t95/CLOSING_TABLE.md:63-64]), so the paper's signs map to ours without a flip [A].
  The frame orientation (cone included) is the L5 T5d channel definition work (L29) and `tools/l5tw_t5f_report.py --cone-deg`
  [R tools/l5tw_t5f_report.py exists; not re-read].
* **Torsion.** Paper: positive nose-up, at the tip [P], so -2.83 deg is nose-DOWN 2.83 deg. Our convention note: `omega > 0` is
  nose-down [R odd/tasks/rated-twist-sign-convention.md E2], while the stored rows W1-W3, Z9a and OpenFAST's `B1TipRDzr` carry
  NEGATIVE values for the physical nose-down twist [R CLOSING_TABLE.md:71-73, :110; q0 W3 -3.85]. The paper's -2.83 then maps to a
  row value of -2.83 with no flip [A]; the conversion between `omega` and the row sign lives in the report tool and is not
  re-derived here. Physical cross-check available without a number of ours: the flexible thrust is lower than the rigid one in all
  three methods [P, arith, table], consistent with nose-down de-loading (the sign argument of the same note, E2).
* **Which tip.** NOT STATED [P] (tip node of BeamDyn [A]). Ours: BeamDyn tip node is not our output; the stored torsion reads are the
  production tip strip (Z9a), the rigid slab (Z9b / Z9c) and the 0.95 R ring (W3), and "definitions DIFFER" is already flagged for
  Z9 [R logs/l5_twoway/t94/ZHOU_ROWS.md:140-142]. TG3 inherits that: the read is an option (below), not a choice.

### 3.1 Rows

Gaps are `ours - reference`, as in the closing table. "Paper BEM" is column BEM of Table 1 [P].

| id | quantity | definition (ours) | reference (primary; context) | proposed tolerance and why | PASS / FAIL means |
|---|---|---|---|---|---|
| TG1 | tip flap [m] | mean over the last 4 whole revolutions of the tip flap displacement of the production case, root frame, relative to the undeflected configuration (F1's read, `CLOSING_TABLE.md:63`) | paper BEM 11.76 m; fluid spread ALM 11.92, OLAF 12.27 [P] | `max(5 % of 11.76 = 0.588 m, floor_TG1)`: 5 % is S5; the fluid-model spread (0.51 m) is of the same size, so a gap inside the band cannot be called a structural result; Step A's floor is the lowest the band can be. The stored nonlinear term at the rated point is +0.2465 m (BeamDyn nonlinear minus linear), 0.42 of the band, so the linear shell is expected to sit on one side [R CLOSING_TABLE.md:87] | PASS: our flexible tip flap reproduces a published BeamDyn + BEM tip flap to within the larger of 5 % and what our own OpenFAST reproduces of it. FAIL: red with cause and torque / power sensitivity (S5) |
| TG2 | tip edge [m] | as E1 (mean over whole revolutions, root frame), the gravity 1P part averaged out | paper BEM -1.02 m (ALM -1.02, OLAF -1.08) [P] | `max(5 % of 1.02 = 0.051 m, floor_TG2)`; **warning**: 0.051 m is the size of the fluid-model spread (0.06 m) and below the rounding of a 2-decimal table; the E1 pass at rated was a cancellation of linear against nonlinear [R CLOSING_TABLE.md:88], and the Zhou edge row Z8 is RED at -14 % [R CLOSING_TABLE.md:109]; expect Step A's floor to dominate | as TG1; a PASS here is weak evidence and is reported with the cancellation test (linear vs nonlinear split is not available for this point without BeamDyn standalone runs: not part of this draft) |
| TG3 | tip torsion [deg] | tip torsion, row sign negative = nose-down (3.0), read per option below | paper BEM -2.83 deg (ALM -2.82, OLAF -2.80) [P] | `max(5 % of 2.83 = 0.1415 deg, floor_TG3)`; fluid spread 0.03 deg is far inside the band, so the band is set by structure and read, not fluid model; **inherits the W3 limitation** (TE-panel mode not mesh-converged, N40 included; T40 declared) [R CLOSING_TABLE.md:73]; a verdict needs the N20-N30 gate and is withheld if it fails | PASS: inside the band under the chosen read and mesh-gated. FAIL: red; by S14 only a measured term (e.g. BeamDyn nonlinearity at this point, read definition) counts as a method limit |
| TG4 | delta CT = (flexible / rigid thrust - 1), % of rigid, as pp | nodal resultant at the deformed positions (X + U), flexible and rigid alike (OpenFAST's definition, S5 / L168-L169); CCBlade's integral kept as a diagnostic line, not a verdict row [R odd/tasks/l5-two-way.md:12; CLOSING_TABLE.md:65-70] | paper BEM -8.96 % (ALM -9.61, OLAF -8.49) [P, arith] | **no percentage band** (S13, `odd/tasks/l5-two-way.md:82`: flexible and rigid are different physics, the delta need not respect 5 %); judged as in D1-D3: the gap in pp of rigid with its attribution, a gap <= 0.2 pp is "not resolved" (L185 (1)); rounding floor of a 3-decimal CT table: +-0.13 pp [P, arith]; Step A floor | PASS-equivalent (NOT RESOLVED): gap <= max(0.2 pp, 0.13 pp, floor_TG4). Otherwise RESOLVED GAP, reported with cause; never a 5 % verdict |
| TG5 | delta CP, % of rigid, as pp | as TG4 (nodal at X + U; CCBlade integral diagnostic) | paper BEM -1.84 % (ALM -5.45, OLAF -4.96) [P, arith] | as TG4; rounding floor +-0.21 pp [P, arith]; **the BEM column is 3.1-3.6 pp away from the two higher-fidelity fluid columns**, so the reference choice matters here more than in any other row (Q6): ours is a BEM, so the BEM column is primary and ALM / OLAF are the fluid-model spread, as proposed, but a gap to ALM / OLAF is the S17 quantity | as TG4 |
| TG6 | rigid CT (absolute) | our rigid twin at the same tilt, cone, prebend, rpm, wind; normalised as Step A shows the paper did | paper BEM 0.804 (ALM 0.822, OLAF 0.836) [P] | `max(5 %, floor_TG6)`; **row exists only if Step A pins the normalisation** (NOT STATED [P]); otherwise it is reported as a diagnostic ratio ours / OpenFAST-ours, not against the paper | PASS only when the normalisation is demonstrated; else NOT COMPARABLE (declared open, like Z5 / Z6 / Z8 in L244) |
| TG7 | rigid CP (absolute) | as TG6 | paper BEM 0.488 (ALM 0.532, OLAF 0.544) [P]; BEM is 8-10 % below the other two [P, arith] | as TG6 | as TG6 |

Flexible CT / CP absolute values follow from TG4 + TG6 and TG5 + TG7 and are not separate rows.

**Read options for TG3 (listed, not chosen):** (i) production tip strip as Z9a, ring read, skin weights [R CLOSING_TABLE.md:110]; (ii) 0.95 R
production ring read as W3 (the S5 tip-twist row, L137); (iii) `bem.twist_estimator: box_skin` read (T61, the load-bearing-structure
read of T101; the production ring read fails its C5 criterion by 0.315 / 0.967 deg at 0.8 / 0.95 R [R odd/tasks/l5-two-way.md:162]);
(iv) rigid slab read (excluded as a verdict by user decision S16, "Sacarlas como veredicto": only if the user reopens it).

**Verdict vocabulary** is the closing table's (`CLOSING_TABLE.md` "Reading the table"): PASS for absolute rows inside the band; for delta rows
RESOLVED / NOT RESOLVED gap with attribution status; DECLARED (EXPLAINED / PARTLY / NOT EXPLAINED) for reds; plus the new class
**NOT REPRODUCED** (Step A) and **NOT COMPARABLE** (an input the paper does not state).

**Acceptance proposal (for the user to change):** TG1-TG5 are judged; TG6-TG7 are judged only if the normalisation is pinned; no row is
a pass by default; a row whose Step A is NOT REPRODUCED is reported against our OpenFAST value at the paper's point and the paper's
number is shown beside it, never used as the reference (physics discipline 1: reference + tolerance, not a tolerance chosen to pass).

## 4. Known non-comparabilities (stated before any number)

1. **Linear shell vs BeamDyn nonlinear.** Our structure is a linear shell; the paper's blade is BeamDyn (nonlinear). Axial tip
   displacement is outward in ours, inward in BeamDyn (first-order coupling of the pre-bent axis against second-order shortening)
   [R AGENTS.md "Conventions that bite", L180]; flap and edge carry a stored nonlinear term at the rated point (F1 +0.2465 m,
   E1 +0.0468 m [R CLOSING_TABLE.md:87-88]); at 9 m/s the loads are lower but the flap [P] is 11.8 m, so a nonlinear share of the
   same order is expected [A]. Not separable here without BeamDyn standalone runs at this point (not proposed).
2. **Gravity and tilt make edge (and part of flap) an azimuth quantity.** The paper averages four rotations [P]; ours is a time
   domain run in the rotating frame, gravity rotated by R^T(theta) each step [R rotor.py:517, logs/l5_twoway/t32/README.md:37-39], so
   the whole-revolution mean over a coupled run IS the same average. T32 measured the 1P content with gravity on (edge 1.29 m,
   flap 0.64 m, tip torsion 0.50 deg amplitude at the Zhou configuration, tilt 0) [R odd/tasks/l5-two-way.md:92]; the mean is
   unaffected to first order if the response is linear in the rotating frame, but the BEM feedback is not linear [A]. A quasi-steady
   azimuth sweep (statics at fixed azimuth) is NOT an existing mode of our solver (no such case or tool found under
   `cases/l5_twoway_rated/` or `tools/l5tw_*`: not exhaustive); the coupled time-domain run is the azimuth sweep, at the cost of
   section 2B. The tilt component of gravity is the open item of 2B.
3. **Blade curvature.** The paper's BEM does not model it [P]; ours feeds the deformed axis (precurve default on since L147, presweep
   opt-in) [R odd/tasks/l5-two-way.md:15 (S7), :110 (T50)]. Either the same switch bracket as 2B item 3, or the paper's BEM
   curvature statement is read as "AeroDyn's BEM ignores curvature" [A]: the writer cannot tell which from the explorer's text.
4. **Unknown torsional damping and the steady mean.** For a periodic, time-invariant-in-the-rotating-frame linear response the damping
   terms average to zero in the mean; they set the amplitude and the stability of the torsion mode, not the mean [A]. Supporting
   measurement, same code and blade, a different point: mu x10 changed the flexible means by <= 0.05 % [R tools/l5_twoway_openfast_deck.py:66-68].
   Why it can still matter: with a nonlinear (UA / BEM) feedback the mean is not strictly independent of the oscillation amplitude,
   and the paper raised damping presumably to stabilise a mode [A]. Step A brackets it (table 2A); our own solver uses Rayleigh zeta 0.03 on
   modes 1-2 [R solid.yaml:29-30], which is a different damping model from BeamDyn's.
5. **Different fluid models.** BEM vs ALM / OLAF is the S14 situation (neither is truth; a gap counts as a method limit only where a
   measured term carries it, `odd/tasks/l5-two-way.md:83`). The paper's own spread is the context.
6. **Hub radius, cone sign, tilt sign, prebend** differ or are unverified between the paper [P] and our case files (2A, 2B).
7. **OpenFAST v3.5.0 [P] vs v5.0.0 [R]**, DT 0.0005 s vs ours, unknown coupling mode, unknown blade file and table version.
8. **Mesh (AGENTS.md rule 9).** Everything of ours is N20 + N30 at this point; convergence is a gate per row (2B), not a caveat.

## 5. Infrastructure that already covers it

| need | where |
|---|---|
| coupled case, production N20, follower keys | `cases/l5_twoway_rated/t107_n20/{fluid,solid}.yaml`, `precice-config.xml`; launcher `scripts/slurm/l5_t107_n20.sbatch` (60 s, `--nodes=1 --ntasks=8`) [R] |
| Zhou 0/0 configuration + gravity precedent | `scripts/slurm/l5_t26_run.sbatch` (`ZHOU00=true`, `GRAVITY=true`), run 11782182 [R logs/l5_twoway/t32/README.md] |
| OpenFAST decks and generator | `tools/l5_twoway_openfast_deck.py` (rpm / wind constants :47-48, deck root :42 missing now), generated decks `$SCRATCH/l5_twoway/openfast`, manifest `cases/l5_twoway_rated/openfast_deck_manifest.json` [R] |
| matched / loose / gravity decks, node outputs | `tools/l5tw_t38_fluid_term.py` `write_deck` (ModCoupling 1, Gravity, DT, PreCone / ShftTilt options), `tools/l5tw_t110_matched.py`, `scripts/slurm/l5_t110_run.sbatch` [R]; T80 / T80b tools `tools/l5tw_t80_reverse_swap.py` (own-field AeroDyn twin) [R odd/tasks/l5-two-way.md:140-141] |
| T44 / T47 DT ladder and Richardson | `tools/l5tw_t47_rebase.py`, `logs/l5_twoway/t47/` [R odd/tasks/l5-two-way.md:107] |
| reading / health tools | `tools/l5tw_t5f_report.py` (`--cone-deg`), `tools/l5tw_t61_health.py`, `tools/l5tw_t107_read.py` [R] |
| rigid twin | `tools/l5tw_t5_rigid.py`, `scripts/slurm/l5_t5_rigid.sbatch`, `l5_t23_rigid.sbatch`, `l5_t63_rigid.sbatch`, `l5_t69_rigid.sbatch` [R] |
| closing-table vocabulary, row definitions | `logs/l5_twoway/t95/CLOSING_TABLE.md` [R] |

**What does not exist yet (to be created only after the user accepts):** an rpm / wind-parametrised OpenFAST deck generator, a
tilted-gravity path in the solid (or a decision to omit it), the 9 m/s / 6.45 rpm cases, a reading tool for the TG rows.

**Estimated cost per step (all [A], from stored timings).**
* Step A: ~14 loose cases x 11-15 min (T110 timing, 60-80 s) = 2.5-3.5 h of one core serial; DT ladder (3 tight cases) hours; optional
  DT 0.0005 / 200 s case ~12 h.
* Step B: N20 coupled 60 s 4.3-5.5 h on `--nodes=1 --ntasks=8` (AGENTS.md; T32 with gravity 4:42:10 [R logs/l5_twoway/t32/README.md]);
  N30 7:56 h on the old projector, 8-10 h expected (AGENTS.md); the rigid twins minutes to under an hour. Minimum: 2 coupled runs
  (N20, N30) + rigid twins; each extra key variant (follower on, precurve off) is one more N20 run (~5 h). Login-node reading afterwards.
* SLURM rules to obey: AGENTS.md "SLURM requests" (`--nodes=1 --ntasks=8` for coupled runs, `$SCRATCH/tmp`, never edit a pending job script).

## 6. The two other sources checked (read-only explorer, not verified by the parent)

* **Rinker et al. 2020**, J. Phys.: Conf. Ser. 1618, 052052 (doi 10.1088/1742-6596/1618/5/052052). Steady states only as plots,
  flexible tower, DTU controller: not a candidate for an L5 row [P]. Its Table 1 lists PARKED blade frequencies: BeamDyn 0.517 /
  0.630 / 1.603 / 4.694 Hz (1st flap / 1st edge / 2nd flap / 1st torsion) and HAWC2-FPM 0.521 / 0.619 / 1.559 / 4.475 Hz [P]. That is
  a possible independent arbiter for the L3 parked modal rows (V-02 natural frequencies and the BeamDyn modal rows, AGENTS.md
  "Validation anchors", known-red registry entries for V-02 and BeamDyn p20 modal [R AGENTS.md]). **It belongs to L3 and is not opened
  here**; AGENTS.md order (L1/L2 -> L3 -> L4 -> L5) is untouched.
* **Boorsma et al. 2026**, J. Phys.: Conf. Ser. 3224, 042046 (doi 10.1088/1742-6596/3224/4/042046) / IEA Wind Task 47: flexible case
  V2.2 at 7.5 m/s, 5.33 rpm, pitch 0, tilt = cone = yaw = 0 with prebend, rigid tower; no tabulated numbers ("tip torsion angle could
  be in the order of 2 degrees", "large differences" between partners); data only as plots in a report the explorer could not open
  [P]. L244 lists the Task 47 data on Zenodo 10.5281/zenodo.17897185 as a candidate source, unconfirmed [R odd/tasks/l5-two-way.md:1868].
  A comparison would be tilt 0 / cone 0 with prebend (the `ZHOU00` configuration family [R scripts/slurm/l5_t26_run.sbatch]) but with
  no number to judge against until the data are obtained; not opened here.

## 7. Limits of this draft

* Nothing of the paper was read by this writer; the whole of section 1's paper facts, Table 1 and the NOT STATED list are the
  explorer's read and could be wrong in any digit or sign.
* No run, job, code, deck, case file or number of ours exists for this comparison; the cost figures are scalings of stored timings.
* The stock OpenFAST deck root named in the generator no longer exists; Step A depends on Q7.
* The bracket widths, the reproduction rule and the tolerances are proposals made without seeing any of our numbers (so they cannot
  have been tuned to pass); the user may change them before acceptance.

## 8. Open questions for the user

* **Q1.** Accept TG1-TG7 as new rows, and do they enter the L5 acceptance or stay supplementary evidence outside the L5 closure?
  (The L5 closure table stays as it is either way.)
* **Q2.** Which Step B keys: twist estimator (ring / box_skin), follower keys (off / on), precurve channel (on / off to match "BEM
  does not model curvature")? Several variants multiply the coupled runs (~5 h each at N20).
* **Q3.** Gravity with tilt: option (a) with a derived and tested tilted vector, (b) T32-style tilt-neglected, or (c) gravity off
  declared? (a) needs an implementation task; (b) and (c) are not the same model as Step A.
* **Q4.** Ask the authors for their data ("available upon request" [P])? Useful items: blade file and version, pitch, density, CT / CP
  normalisation, damping values, BeamDyn element count / order, tower, tip node, time series. Sending the request is outward-facing:
  not done, not drafted without your go-ahead.
* **Q5.** Step A bracket widths and whether to include the optional DT 0.0005 / 200 s tight case (~12 h, [A]).
* **Q6.** Reference when Step A is NOT REPRODUCED: report against our OpenFAST value only (proposed), or still against the paper?
  And for TG5: is the BEM column the primary reference with ALM / OLAF as context (proposed)?
* **Q7.** The stock deck root is missing: reuse the generated decks under `$SCRATCH/l5_twoway/openfast`, or rebuild the stock deck
  (AGENTS.md pointer: Engram `config/openfast-5-0-0-corriendo-iea-15-mw-deck-v4-2-v5-0-convertido`)?
* **Q8.** The paper's hub radius (3 m [P]) against the deck's 3.97 m: bracket only (proposed), or run Step B with 3 m too?

## 9. Freeze procedure (after acceptance)

When the user accepts or edits this draft: (1) apply the edits, (2) compute and store the sha256 and the time in this directory
(`preset_sha256.txt`), (3) change the STATUS line, (4) only then create the first run, deck or case file. Until then this file may be
edited freely; no number of ours may be read against it before the hash exists.

## 10. Ready-to-paste text for `odd/tasks/l5-two-way.md` (NOT pasted; the document is not edited by this unit)

L245 is the last entry at the time of writing (line 1869); renumber if another entry landed meanwhile.

**Log entry draft (L246):**

```
- L246 (2026-12-23, parent + read-only explorer + writer; S5 S14 S17; follows L245; documentation only: no run, no job, no code, no deck edit, no number of ours computed; one file `logs/l5_twoway/trigaux/README.md`, DRAFT, NOT ACCEPTED, NOT hashed, logs/ is git-ignored so no commit). USER DECISION (2026-12-23, verbatim): to the parent's question "¿Abrimos la comparación contra Trigaux 2024 como nueva referencia de L5?" the user chose "Las dos cosas en paralelo" ("Lectura de Trigaux con pre-set y confirmación de Rinker / Task 47, ambas sin corridas"). DRAFT PRE-SET of a comparison against Trigaux, Chatelain, Winckelmans (2024), Wind Energy Science 9, 1765-1789, doi 10.5194/wes-9-1765-2024: 9 m/s, 6.45 rpm, tilt -6, cone 4, prebend 4 m, gravity on, BeamDyn from Gaertner et al. (2020); Table 1 as read by the explorer (UNVERIFIED): BEM + BeamDyn flexible CT / CP 0.732 / 0.479, tip flap 11.76 m, edge -1.02 m, torsion -2.83 deg (ALM 0.743 / 0.503 / 11.92 / -1.02 / -2.82, OLAF 0.765 / 0.517 / 12.27 / -1.08 / -2.80; rigid CT / CP ALM 0.822 / 0.532, OLAF 0.836 / 0.544, BEM 0.804 / 0.488); the explorer's table agrees with the paper's sentences (CT -9 %, CP -5 % / -2 %). NOT STATED in the paper: pitch, density, CT / CP area, BeamDyn element count / order, tip node, UA and skew model, tower, blade file version; data "available upon request". The draft proposes NEW rows TG1-TG7 (tip flap, tip edge, tip torsion, delta CT, delta CP, rigid CT, rigid CP; delta rows by attribution at 0.2 pp, S13, not by a percentage band), none compared with any existing L5 row (the point is not rated); Step A = reproduce the paper's BEM column with our OpenFAST (v5.0.0, three binaries checked; the paper used v3.5.0; the stock deck root `$SCRATCH/ofruns/OpenFAST` no longer exists, the generated decks do) with a one-at-a-time bracket over each NOT STATED item fixing the reproduction band BEFORE Step B = our shell + CCBlade at the same point (N20, N30 as the convergence gate; keys, gravity with tilt (no tested path; T32 ran tilt 0) and run length listed as options, nothing chosen). Known non-comparabilities stated first (linear shell vs BeamDyn nonlinear, gravity / tilt azimuth average, the paper's BEM without blade curvature, unknown damping, hub radius 3 m [paper] vs 3.97 m [deck]). Cost: Step A ~14 loose cases x ~11-15 min plus a DT ladder; Step B N20 ~4.5-5.5 h, N30 8-10 h (all scalings of stored timings). Other sources checked, nothing opened: Rinker et al. 2020 (parked blade frequencies, BeamDyn 0.517 / 0.630 / 1.603 / 4.694 Hz, HAWC2-FPM 0.521 / 0.619 / 1.559 / 4.475 Hz: a possible L3 modal arbiter, belongs to L3) and Boorsma et al. 2026 / IEA Task 47 (case V2.2, 7.5 m/s, 5.33 rpm, plots only, no numbers). OPEN WITH THE USER: Q1-Q8 of the README (accept the rows and whether they enter the L5 acceptance, keys, gravity with tilt, ask the authors, bracket widths, reference when not reproduced, the missing deck root, hub radius). STATUS: no class, band, table or default changed; L5 two-way remains open and not accepted (L224).
```

**Task line draft (T114), in the document's format:**

```
- T114 | S5 S14 S17 | parent + worker | DRAFT pre-set written (L246), NOT ACCEPTED, no run; awaiting the user's answers Q1-Q8 | comparison of our shell + CCBlade against Trigaux, Chatelain, Winckelmans (2024) at 9 m/s / 6.45 rpm / tilt -6 / cone 4 / prebend 4 m / gravity on: Step A reproduces the paper's BEM + BeamDyn column with our OpenFAST (v5.0.0) and brackets every NOT STATED input (reproduction band fixed before any comparison); Step B our N20 + N30 coupled runs and rigid twins; proposed new rows TG1-TG7 (tip flap, tip edge, tip torsion, delta CT, delta CP, rigid CT, rigid CP), tolerances from S5 / S13 / L185 with the paper's three-method spread as context; the other sources (Rinker 2020: L3 parked modal arbiter; Boorsma 2026 / Task 47: plots only) recorded, not opened | `logs/l5_twoway/trigaux/README.md`
```
