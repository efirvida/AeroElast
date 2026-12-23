# L5 T108 (odd/tasks/l5-two-way.md T108; S5 S12 S13; item (c) of L230 / "NOT SHOWN" of T103): the AeroDyn twin with one switch per case, to separate the aerodynamic residual of D1 = D2 / D3 at N20

PRE-SET. Written 2026-12-23 BEFORE any number of this task was produced: no OpenFAST run, no replay, no arithmetic on stored arrays. Read before writing it (inputs, not outcomes): the spec (S5, S12, S13; L227, L230, L235; T103 README, README_addendum1, RESULT; T44 results and part-2 outcomes; T80 README sections 1-3), the tool signatures of `tools/l5tw_t80_reverse_swap.py`, `tools/l5tw_t103_{replay,table}.py`, `tools/l5tw_t44_steady_twin.py::set_switch`, the AeroDyn input of the stored T80 twin (`$SCRATCH/l5_twoway/t80/flex/AeroDyn15.dat`), `AeroDyn.f90:4990-5008` (`rTipFix`), `fsi_participant.py:1852-1875` (our `Rtip`) and the signature of `ccblade.ccblade.CCBlade.__init__`. This file is never edited after its sha256 is taken (`preset_sha256.txt`, `preset_time.txt`); anything later goes into a hashed addendum and is labelled as not blind. Not independently reviewed. Tags: **[S]** read from a stored product, **[G]** prediction (written now), **[M]** measured (RESULT only).

## 0. Question and what it is not

T103 measured that, in ONE definition (AeroDyn's, applied to both codes), the gap of D1 = D2 at N20 is the sum of three same-sign terms: deformation AeroDyn sees +0.261, hand-off +0.021, and **the aerodynamic residual of the two BEMs at identical geometry: ours(C) minus AeroDyn(C) = +0.1038 pp on AeroDyn's grid (C3 -3.4783 against AD(C) -3.5821), +0.0614 pp on our radial grid (C2 -3.4379 against AD_B -3.4994)** [S, `logs/l5_twoway/t103/table_n20.json` budget]; D3: +0.021 pp (AeroDyn grid) / -0.150 pp (own grid): no stable sign, not classified [S]. The residual was "a net of the whole aero difference, not split". **Question: which AeroDyn model switch, applied alone to the T80 twin (our mean N20 field, flexible and rigid), moves AeroDyn's D1 toward ours, and by how much of the +0.104 pp?**

It is NOT: a validation number, a change of any band, default, anchor, registry or store row, a coupled run, a replacement of T107's coupled N20 run (11796547, not read, not touched), or a statement about the structural field (+0.261 stays as stored). Resolution of S5 is 0.2 pp; the residual under study (0.06-0.10 pp) is below it, so even a complete split is "attribution of a non-resolved term" in S5's words, never an EXPLAINED verdict of the D rows (S13: no pass band on a code's own delta).

## 1. Configuration actually built (physics discipline 9: stated before use)

* **Field and mesh**: the mean displacement of run 11790528 (T64), merged gmsh chord-scaled **N20**, ONE mesh, nothing mesh-converged; the geometry the production participant hands the BEM for it is `logs/l5_twoway/t80/field.json` (tip flap +14.0904 m, edge -1.4242 m, axial -0.4808 m, twist +3.9983 deg BEM sense; production ring read, imposed as it is). Flexible twin = that field, rigid twin = zero field.
* **OpenFAST twins** = the stored T80 decks `$SCRATCH/l5_twoway/t80/{flex,rigid}` copied file by file into `$SCRATCH/l5_twoway/t108/<case>/{flex,rigid}`; the ONLY edit of a case is the AeroDyn15.dat line(s) of its switch (section 2). Everything else as T80: OpenFAST v5.0.0 single precision (`$SCRATCH/conda-envs/openfast/bin/openfast`), BEM_Mod 1, Wake_Mod 1, UA_Mod 3, Skew_Mod 1, AoA34 True, TipLoss / HubLoss / TanInd / AIDrag / TIDrag True, DBEMT 0, 50 deck polars, InflowWind 10.59 m/s uniform, 7.56 rpm, tilt -6, precone -4, HubRad 3.97, tower and gravity off, `ModCoupling 1`, `DT 0.01` (T44's time-step artefact absent), 60 s, node outputs of three blades, window = last whole revolution (794 samples).
* **Definition**: the primary quantity is **AeroDyn's own channels** `RtAeroPwr`, `RtAeroMxh`, `RtAeroFxh`, rotor, window mean; D1 = D2 and D3 = 100 (flex / rigid - 1) of power / torque and of thrust, flexible and rigid in the same definition (S5, L169 b). This is AeroDyn's integral (lumped with reference lengths, deformed arms, moment about the cant-rotated axis); T103 measured that definition C applied to AeroDyn's own node loads equals this channel to 0.001 pp [S], so the two are one definition for this purpose. The nodal (forces-only) definition of our table is NOT used for the AeroDyn side.
* **Ours** (companion, section 3): the stored T103 replay machinery (`tools/l5tw_t103_replay.py` `run_replay`, T80b recipe: participant of the run's own case on snapshot `snap60`, import proof printed, 24 azimuths, rotor = 3 x single blade, `means.npz` field), definition C2 = full follower (direction + moment axis) with CCBlade weights on our own strips, through `tools/l5tw_t103_table.py` WITHOUT `--stored`. Base (no switch) value C2 D1 = -3.437925 [S]. Own grid only: the AeroDyn-grid cell C3 needs the stored-twin geometry and the T103 gates; the grid term (-0.040 pp) is common to base and switched cells and cancels in the differences used below (declared, checked by the control).
* No SLURM request other than `--ntasks=N`, `sequana_cpu_dev`, `--time<=20`, `TMPDIR` under `$SCRATCH/tmp`; at most 6 jobs (planned: 2).

## 2. The switches (one per case; each case = a flexible and a rigid run)

Notation. `Da_i` = D1 of AeroDyn with switch i minus D1 of AeroDyn base, pp of rigid, own channels. `Do_i` = D1 of ours (C2, CCBlade with the matching option) with the switch minus ours base, pp. **Credit `c_i = Da_i - Do_i`** (pp of D1): by the identity R(switch) = (ours + Do) - (AeroDyn + Da) = R - c_i, it is how much of the residual R = ours - AeroDyn = +0.1038 pp (AeroDyn grid, primary because the AeroDyn side is on its own grid; +0.0614 on our grid, sensitivity) the equalisation of that one feature removes. Where our BEM has no such feature (unsteady aerodynamics, skewed-wake correction) `Do_i = 0` by construction, and the switch makes AeroDyn like ours. Positive `c_i` = moves the pair together.

| id | AeroDyn15.dat line(s) edited | CCBlade counterpart (companion replay) | the mechanism the switch isolates |
|---|---|---|---|
| S0 | none (control: the T80 decks re-run) | none (control: no-op patch) | reproducibility of the instrument |
| S1 | `UA_Mod 3 -> 0` | none (CCBlade is quasi-steady) | unsteady airfoil model (Minnema / Pierce B-L) active in AeroDyn, absent in ours |
| S2 | `Skew_Mod 1 -> 0` | none (CCBlade has no skewed-wake correction) | Pitt-Peters skew redistribution at the -6 deg tilt |
| S3 | `TipLoss True -> False` | `tiploss=False` | Prandtl tip loss: the radius and cant it is evaluated at (AeroDyn `rTipFix` from the tip node's span, `AeroDyn.f90:4990-5008`; ours `Rtip` moved with the tip station, `fsi_participant.py:1852-1875`) |
| S4 | `HubLoss True -> False` | `hubloss=False` | Prandtl hub loss, inboard |
| S5 | `TanInd True -> False` | `wakerotation=False` | tangential induction (wake rotation) in the BEM solve |
| S6 | `AIDrag True -> False` and `TIDrag True -> False` (one case, two keys) | `usecd=False` | drag term in the axial and tangential induction (CCBlade has one flag for both) |

Not switchable on the AeroDyn side, so NOT in this task: the polar tables and their interpolation (CCBlade reads the windIO / NeuralFoil polars, AeroDyn the 50 deck tables: a difference of input, not of model; it is part of the unattributed remainder), the BEM iteration tolerance, the inflow kinematics before induction (T44 part 2: about half of the AoA-change difference, a frame / DT property of the reference run; the T80 twins use loose coupling at DT 0.01), the radial grid and weights (T103 grid term), `AoA34` (T44: no effect in these decks, 0.0000 pp).

## 3. Predictions [G], written before any number (D1 = D2, pp; sign and size; `Da` and `c` in AeroDyn's integral definition, `Do` in definition C2 own grid)

Basis, all [S]: T44 part 1 table (flex-minus-rigid gap ours - AeroDyn, pp, switch from the T31 UA-3 deck; sign: a gap D of +x means AeroDyn's delta moved by -x): UA_Mod 0 D power -0.0026 / -0.0028 / +0.0057 (r2 / r1 / s_flap), thrust -0.0010 / -0.0008 / -0.0032; Skew_Mod 0 D power +0.0145, thrust -0.0157 (r2); AoA34 False 0.0000; T44 part 2: after imposing AeroDyn's induction the thrust remainder -0.229 and power remainder +0.146 pp of that r2 gap sit 61 % in r/R 0.9-1.0, the inboard 0-0.25 R region holds -0.003 / -0.002 pp; induction carries about half (median 0.49) of the 0.02-0.05 deg AoA-change difference and the inflow the other half. T103: R = +0.1038 / +0.0614 (D1), +0.021 / -0.150 (D3). Hypothesis H-same [G]: T103's residual is the same remainder T44 found on another field (same sign, same order, power-like quantity), so it sits in the tip region and the induction solve, not in unsteady or skew modelling.

| id | `Da` (AeroDyn) | `Do` (ours) | `c` = Da - Do | reasoning |
|---|---|---|---|---|
| S1 UA 0 | +0.003, band -0.010 .. +0.010 | 0 | **+0.003**, |c| < 0.01 | T44: attached steady flow, UA inactive (rigid baseline moves -0.007 % thrust / -0.046 % power); the T80 field is larger (flap 14 m, twist 4 deg) but the flow stays attached at rated |
| S2 Skew 0 | **-0.0145**, band -0.030 .. 0 | 0 | **-0.0145** (opposes) | T44: Skew_Mod 0 moves AeroDyn's power delta by -0.0145 pp and thrust by +0.0157 pp; sign taken from T44, size not scaled |
| S3 TipLoss off | **-0.25**, band -0.45 .. -0.05 (the flexible tip carries +4 deg twist and 14 m of flap, so removing F < 1 outboard changes its load differently from the rigid tip's; r/R > 0.9 carries about a fifth of the load) | **-0.19**, band -0.40 .. 0 | **+0.06**, band +0.02 .. +0.10 (40-100 % of R) | the only switch whose action sits where T44 located the remainder (0.9-1.0 R, 61 %); the two implementations are the same Prandtl form, so the credit is the difference of their radius / cant handling at the deformed tip, a small difference of two large sensitivities. Sign of `Da`, `Do` individually: weak [G]; the credit is the prediction that is tested |
| S4 HubLoss off | 0 .. +0.01 | the same | **0**, |c| < 0.01 | inboard 0-0.25 R region of T44: -0.003 / -0.002 pp; the flexible and rigid root are the same node positions |
| S5 TanInd off | +0.03 (sign weak), band -0.15 .. +0.15 | similar | **0**, |c| < 0.03 | both codes include wake rotation; any credit would be the induction solve differing; T44's induction half of the AoA gap is tiny in pp |
| S6 drag in induction off | 0 .. +0.03 | similar | **0**, |c| < 0.02 | same argument; drag is 1-2 % of the lift in the loaded region |

Predicted sum of credits: +0.06 (range +0.02 .. +0.12) of R = +0.1038, i.e. **PARTLY** (section 5) with S3 carrying most of what is carried; unattributed remainder +0.04 (polars and everything section 2 lists as not switchable). Predicted absolute-channel signs (gates, section 4): S3 and S4 raise the rigid thrust and power (a loss factor F <= 1 is removed); S1 and S2 change the rigid power by less than 0.1 %. D3 (thrust): predicted `c` for S1 +0.001 (|.| < 0.005), S2 +0.016, S3 -0.10 (band -0.25 .. +0.05, weak: T44's thrust remainder is negative and T103's own-grid D3 residual is -0.150), S4-S6 0 (|.| < 0.03); D3 is reported but not classified, because the sign of its residual is not stable between the grids (T103).

## 4. Gates (a failed gate is reported as failed and the numbers it guards are not read as results)

* **G-V1 decks**: each case's AeroDyn15.dat differs from the T80 deck in exactly the lines of its row of section 2 (value only) and in nothing else; every other file is byte-identical to T80's; flexible and rigid decks of a case carry the same edit.
* **G-ctrl (S0)**: the re-run of the T80 decks reproduces the stored T80 channels: D1 within 0.005 pp of -3.5811 and D3 within 0.005 pp of -10.6135 [S], and each of the four absolute channel values (flex / rigid, torque / thrust) within 0.01 %. Fails -> nothing else is read.
* **G-reb**: T80's G-B4' for every case: D2 and D3 rebuilt from the node outputs within 0.05 pp of the channels' own, each rebuilt value within 0.05 % of its channel.
* **G-steady**: `T44.steady_ok` (relative std and last-vs-previous-revolution drift <= 0.02 %) in every run; a violation is said and the value read with that caveat.
* **G-eff** (a switch must change the code path, the T44 AoA34 lesson): the rigid-twin power or thrust of the case differs from S0's by more than 1e-5 relative, else the case is "no effect on the instrument" and its `c` is reported as 0 without a class beyond NOT A CONTRIBUTOR. Applies to the ours side too (CCBlade rigid torque moves).
* **G-sign**: S3 and S4 raise the rigid thrust and power relative to S0 (physics of a loss factor <= 1); if not, the case is read as a defect of the deck edit.
* **G-ours-ctrl**: the no-op replay (patch installed, overrides empty) reproduces the stored `table_n20.json` C2 D1 (-3.437925224573457) and D3 (-10.671365970012303) to 1e-9 pp, and the import proof of `snap60` is printed with exit 0 (else exit 5, as T103).
* **G-lag (reported, not a gate)**: the post-hoc kinematic lag statistic of T80 per case. DT and coupling are the same in every case, so any artefact is common mode in `Da`; the T80 pre-set statistic failed there and its post-hoc replacement was never decided; this task does not decide it.

## 5. Decision rule and classes (fixed now; no band, tolerance or threshold is widened afterwards)

`c_i` is read on D1 with R = +0.1038 pp (AeroDyn grid); R' = +0.0614 pp (own grid) is reported beside it and decides nothing. The unit of credit is **0.02 pp** (a fifth of the 0.2 pp resolution of S5, an order above the T44 noise level 0.001-0.003 and the 0.001 pp rebuild miss of T103; mine, written now). Per switch, after its gates:
* **CARRIES**: `c_i >= +0.02` AND `c_i >= R / 2` (= 0.052).
* **CONTRIBUTES**: `+0.02 <= c_i < R / 2`.
* **NOT A CONTRIBUTOR**: `|c_i| < 0.02`.
* **OPPOSES**: `c_i <= -0.02` (the feature, if equalised, widens the residual).
Row (the aerodynamic residual of D1 = D2), with `S = sum of c_i over the switches that are CARRIES or CONTRIBUTES` (additivity is NOT assumed and NOT tested: no combined case is run; interplay is NOT SHOWN):
* **LOCATED**: `S >= 0.7 R` (>= 0.073) and no OPPOSES term larger than 0.02 left out of the sum.
* **PARTLY LOCATED**: `0.3 R <= S < 0.7 R` (0.031 .. 0.073).
* **NOT LOCATED**: `S < 0.3 R` or the gates fail; the remainder `R - S` is then named as unattributed (polars, tolerance, kinematics, discretisation: section 2, last paragraph).
A row class never reads as an EXPLAINED verdict of D1 / D2 (R is below the 0.2 pp resolution of S5), and never changes the class of D1 / D2 / D3 of the closing table. Reading order: gates, per-switch `Da`, `Do`, `c` and class, row class, then predicted-versus-measured with every miss named. A prediction band that is missed is a MISS, reported; the band is not re-set.
Class of each switch per difference (S12), stated with the class: a CARRIES / CONTRIBUTES switch whose `Do` is non-zero is a difference in how the two codes implement a shared feature (an implementation property on one side or the other, named from the sign only if the switch's own physics allows it; otherwise "implementation difference, side not shown"); a CARRIES / CONTRIBUTES switch with `Do = 0` (S1, S2) is a model difference (physics present in AeroDyn and absent in ours).

## 6. Plan (in this order; nothing else without a new pre-set)

1. Tool, test first (RED observed, then GREEN): `tools/l5tw_t108_core.py` (switch registry, deck edit with V1 check, credit and classification functions, CCBlade override patch) with `tools/tests/test_l5tw_t108_core.py`; it reuses `T44.set_switch`, T80's `case_data` / `rebuild` helpers, T103's `run_replay` and table tool, and re-implements none of them.
2. Hash this file; build the decks (G-V1); sbatch of the OpenFAST job (12 runs, one task each) and, in parallel, the ours-side replay job (S0 no-op and S3-S6, one task each); both on `sequana_cpu_dev`.
3. `RESULT.md` with the table of switches (predicted versus measured), classes, gates, misses, NOT SHOWN, and a ready-to-paste log entry draft; no edit of `odd/tasks/l5-two-way.md`.

## 7. What this cannot show (declared before the numbers)

* Anything about N30 (no AeroDyn twin and no switch replay exists there; the N30 residual is not measured), mesh convergence of any term, or the shell's own nonlinear response.
* The part of R that is polars, BEM tolerance, inflow kinematics or discretisation: no AeroDyn switch exists for it; it stays as the remainder `R - S`.
* Additivity and interaction of the switches (no combined case); the AeroDyn node positions of the real q0 (BeamDyn nonlinear) against the twin's imposed ones; the structural field (+0.261) and the hand-off (+0.021), taken as stored.
* The own-grid versus AeroDyn-grid difference of R (0.104 against 0.061): the credits are read against the AeroDyn-grid R because the AeroDyn side is on its grid; the ours side is on our grid, so each `Do` carries the grid effect only as a difference of two cells on the same grid (cancelled to first order, not measured separately).
* D3 as a class (the sign of its residual changes with the grid, T103).
* Independent review of anything here.
