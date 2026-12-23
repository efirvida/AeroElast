# T114 Step A pre-set: reproduce the BEM + BeamDyn column of Table 1 of Trigaux, Chatelain, Winckelmans (2024) with OUR OpenFAST v5.0.0

**STATUS: FROZEN.** The sha256 and the time are in `logs/l5_twoway/trigaux/step_a/preset_sha256.txt` and `preset_time.txt` (convention of `logs/l5_twoway/t107/`). Written 2026-12-23 before any
OpenFAST output of the Step A cases was read, and before any Step A case was run (what was run before the freeze is listed in section 2, honestly). After the hash this file is never edited; a
post-freeze code fix is listed in `STEP_A_RESULT.md` and never changes a rule, a band, a gate or a case.

Scope: **Step A only** (T114, S5 S14 S17, `odd/tasks/l5-two-way.md` L246). Step B (our shell), the status of rows TG1-TG7 and gravity with tilt in the solid are NOT decided here and NOT touched.
Parent draft: `logs/l5_twoway/trigaux/README.md` (DRAFT, not edited; its sha256 is in section 12). Section 2A of the draft is the specification; this file fixes its open choices.

## 0. Tags

| tag | meaning |
|---|---|
| **[P]** | A fact from the paper (Trigaux et al. 2024, doi 10.5194/wes-9-1765-2024) as extracted by the read-only explorer. **UNVERIFIED: nobody working on this unit has opened the paper.** Every digit and sign could be wrong. |
| **[P, arith]** | Arithmetic on [P] numbers only. |
| **[R path]** | Read from the repository or from a surviving deck file, or a command run by the writer. |
| **[A]** | Assumed. Carries no weight until checked. |

## 1. The paper's column and its operating point [P]

Table 1, BEM + BeamDyn column (OpenFAST v3.5.0 in the paper): rigid CT 0.804, rigid CP 0.488, flexible CT 0.732, flexible CP 0.479, tip flap 11.76 m, tip edge -1.02 m, tip torsion -2.83 deg
(positive nose-up). Paper deltas [P, arith]: flexible over rigid CT = 100 (0.732 / 0.804 - 1) = **-8.9552 %**, CP = 100 (0.479 / 0.488 - 1) = **-1.8443 %**. Context only (never the reference):
ALM 0.822 / 0.532 / 0.743 / 0.503 / 11.92 / -1.02 / -2.82, OLAF 0.836 / 0.544 / 0.765 / 0.517 / 12.27 / -1.08 / -2.80 (same column order). The paper's own rounding: 3 decimals on CT / CP gives a
delta floor of about 0.13 pp (CT) and 0.21 pp (CP) [P, arith]; **the CP delta band below (0.2 pp) is smaller than that rounding floor**, so a REPRODUCED delta CP is not distinguishable from rounding.

Operating point [P]: uniform steady wind 9 m/s, rotor speed prescribed 6.45 rpm (TSR 9: R = 120 m [P, arith: 0.67544 rad/s x 120 / 9 = 9.006]), shaft tilt -6 deg, cone 4 deg, prebend 4 m, hub radius 3 m,
gravity on, BeamDyn blades with the structural data of Gaertner et al. (2020), torsional damping increased (value not stated), BEM with 50 radial stations, Prandtl tip and hub loss, tangential
induction, drag in axial and tangential induction, Glauert correction, blade curvature NOT modelled in the BEM, averages over the last four rotations of a 200 s run, displacements in the blade
root frame (tilt, rotation and cone included) relative to the undeflected configuration.
NOT STATED [P]: pitch, air density, CT / CP area and density, BeamDyn element count and order, tip node, unsteady-aero and skew model, tower, blade file version, coupling mode.

## 2. What was done before this freeze (no physics number of ours for this comparison was read)

1. `tools/l5tw_t114_trigaux_stepa.py` and its tests `tools/tests/test_l5tw_t114.py`, `tools/tests/test_l5tw_t114_sbatch.py`, `scripts/slurm/l5_t114_run.sbatch` were written test-first
   (RED then GREEN, logs in `step_a/tests_red.out`, `tests_green.out`, `sbatch_tests_red_mutation.out`, `exclusion_red_mutation.out`). The shared tools `tools/l5_twoway_openfast_deck.py` and
   `tools/l5tw_t38_fluid_term.py` are imported and unchanged (sha256 in section 12; `git diff` on them is empty).
2. The 29 decks were generated (`decks`, manifest `step_a/decks_manifest.json`).
3. The parked frame checks' expectations were computed from the input files only (`predict`, `step_a/frame_predictions.json`, section 5): no run.
4. Smoke: 2 s of each of 17 distinct deck types on the login node, **return code and the "terminated normally" line only** (`step_a/smoke_prefreeze.out`): all 17 terminated normally. Their outputs
   (`smoke.out` in each case directory) were not read.
5. Timing: `nom_flex` run for TMax 2 s and 12 s on the login node, **wall time only**: 6.24 s and 30.20 s, i.e. about 2.4 s of wall time per simulated second (login node, one core, double
   precision); the outputs (`timing2.0.out`, `timing12.0.out` in the `nom_flex` case directory) were not read.
6. Consequence for the run length: the draft proposed 60 s (80 s if the health gate fails) from the T110 timing (11 min per 60 s case). The measured cost makes 120 s about 5 min of one core, so
   **TMax is 120 s** (12.9 rotations: the previous-four window starts at 45.6 s, after the start-up transient). This is a cost-based change made before any value was seen.

## 3. The base (nominal) case: every setting

Binary: `$SCRATCH/openfast-5.0.0-dp/bin/openfast`, OpenFAST-v5.0.0, **double precision**, GCC 14.2.0, sha256 in section 12 (the paper used v3.5.0: **not bracketed, not shown**). One single-threaded
process per case (`OMP_NUM_THREADS=1`). Base: the surviving generated decks `$SCRATCH/l5_twoway/openfast/{common,flex,rigid}` (the stock deck root `$SCRATCH/ofruns/OpenFAST` no longer exists;
their sha256 match the manifest recorded when they were generated, section 12). Case directories `$SCRATCH/l5_twoway/t114/<case>/`, `../common` is a symlink to the surviving `common/`.

Settings of the nominal flexible case (`nom_flex`) and of its rigid twin (`nom_rigid`, identical except the BeamDyn blade table x1e3 stiffness of the surviving `rigid/` deck):

| setting | value | source |
|---|---|---|
| wind | InflowWind WindType 1 (steady), HWindSpeed **9.0**, PLexp **0.0**, RefHt 150, no upflow, PropagationDir 0 | edited (file `InflowFile.dat` of the case; the common file is not edited) |
| rotor speed | ElastoDyn RotSpeed **6.45** rpm fixed (GenDOF, DrTrDOF, YawDOF, FlapDOF1-2, EdgeDOF all False in the base), Azimuth 0, no ServoDyn (CompServo 0) | edited |
| tilt, cone | ShftTilt **-6.0**, PreCone(1..3) **-4.0** (deck values, OpenFAST sign convention: tilt negative = nose up, cone negative = tips upwind; the paper's "tilt -6, cone 4" is mapped to these, **[A]**: sign of the cone not stated) | unchanged |
| prebend | BeamDyn key points: tip x = -4.0 m (4 m upwind), the paper's 4 m [P] | unchanged |
| pitch | BlPitch(1..3) 0.0, PitchDOF False | unchanged |
| gravity | **9.80665** m/s^2 on | edited |
| density, viscosity | AirDens 1.225, KinVisc 1.464e-5, AeroDyn "default" (taken from the glue code) | unchanged |
| geometry | NumBl 3, TipRad 120.97, HubRad 3.97, OverHang -12.0976, TowerHt 144.386, TowerBsHt 15 | unchanged |
| tower | all tower and platform DOFs False (rigid tower), TwrPotent 0, TwrShadow 0, TwrAero False, NacelleDrag False; CompSub 0 | unchanged |
| AeroDyn | Wake_Mod 1 (BEM), BEM_Mod 1 (legacy), DBEMT_Mod 0, Skew_Mod 1, SkewMomCorr False, SkewRedistr_Mod 1 (Glauert / Pitt-Peters), **TipLoss True, HubLoss True, TanInd True, AIDrag True, TIDrag True** (all five agree with the paper's description [P]), UA_Mod 3 (B-L Minnema / Pierce), AoA34 True, 50 blade nodes (the paper's 50 [P]); no input switch for a high-induction (Glauert) correction exists in the file | unchanged |
| BeamDyn | order_elem 10, refine 2, quadrature 2 (trapezoidal), 1 member, 50 key points, QuasiStaticInit True, rhoinf 0, deck blade table, damp_type 1 with the deck mu | unchanged |
| coupling | **ModCoupling 1 (loose)**, DT **0.01** s, NumCrctn 0, InterpOrder 2 (the paper: dt 0.0005 s, coupling NOT STATED [P]) | edited (the surviving decks have ModCoupling 3 and TMax 60) |
| run | TMax **120.0** s, ChkptTime 20.0 s (restart points for the extension rule, section 6), OutFmt ES16.8E3 | edited |
| outputs | ElastoDyn: Azimuth RotSpeed RotThrust RotTorq RotPwr LSShftFxa LSShftMxa. BeamDyn: Root F/M r, Tip TD x/y/z r, Tip RD x/y/z r. AeroDyn rotor: RtFld* RtVAvgxh RtCp/Ct RtArea RtSpeed RtTSR RtAero{Fxh..Mzh,Pwr,Cp,Ct}. AeroDyn blade-node block (blade 1, all nodes): **Theta, Alpha** (the surviving deck listed Vrel Alpha Vindx Vindy Cn Ct Fn Ft Fx Fy TnInd AxInd; reduced to the two channels the frame proof and the context need) | edited (channel list only) |

Deck file sha256 (base and nominal) are in section 12; the sha256 of every file of every case and the changed lines against the base deck are in `step_a/decks_manifest.json` (its sha256 is in section 12).

## 4. The bracket: one switch per case, around the nominal (Q5 widths of the draft, plus the items the task names)

Each switch edits only the keys listed (tested: `test_a_switch_changes_nothing_but_its_own_keys`). **Paired** = the rigid twin carries the same switch (the switch acts on the aerodynamics, the inflow
or the rotor geometry, so the rigid reference moves with it); **not paired** = structural only: the nominal rigid twin is its rigid reference (a x1e3 blade does not feel a damping, a BeamDyn
discretisation or a blade-table change).

| switch (case prefix) | what changes | paired | the paper item it brackets |
|---|---|---|---|
| `pitchm1`, `pitchp1` | ElastoDyn BlPitch(1..3) = -1.0 / +1.0 deg (positive = towards feather) | yes | pitch NOT STATED |
| `rho1200` | fst AirDens 1.2 (the nominal 1.225) | yes | density NOT STATED |
| `tors10` | BeamDyn mu6 (torsion) x10 | no | "torsional damping increased", value NOT STATED |
| `mu10` | BeamDyn mu1..mu6 all x10 | no | same |
| `ua0` | AeroDyn UA_Mod 0 (quasi-steady) | yes | unsteady aero NOT STATED (a self-excited ~3.6 Hz torsion-flap mode was seen with quasi-steady aero on the converted deck at the rated point [R tools/l5_twoway_openfast_deck.py:66-68]: a failure is a result, not a defect to repair) |
| `skew0` | AeroDyn Skew_Mod 0 | yes | skew model NOT STATED (also one reading of the paper's "Glauert correction") |
| `bdord12` | BeamDyn order_elem 12 (nominal 10) | no | BeamDyn order NOT STATED |
| `bdref4` | BeamDyn refine 4 (nominal 2) | no | BeamDyn refinement NOT STATED |
| `towerflex` | ElastoDyn TwFADOF1 and TwSSDOF1 True (first fore-aft and side-to-side tower modes) | yes | tower: flexible. The nominal is the rigid tower |
| `toweraero` | AeroDyn TwrPotent 1, TwrShadow 1, TwrAero True (tower influence on the flow and tower drag) | yes | tower: present in the flow. The nominal has no tower in the flow, i.e. the "absent" tower of the aerodynamics |
| `hub3` | ElastoDyn HubRad 3.0 and TipRad 120.0 (blade length 117 m unchanged: 120.97 - 3.97 = 117 = 120 - 3) | yes | hub radius 3 m [P] against the deck's 3.97 m; it is also the case at the paper's TSR (R = 120 m) |
| `table0r` | BeamDyn blade table swapped for the L5 q0 table (SONATA style 0R, `logs/l5_twoway/t92/products/..._style0_R.dat`) | no | blade file version NOT STATED beyond "Gaertner et al. (2020)" |
| `dt020` | glue-code step DT 0.02 s (loose) | yes | coupling mode and step NOT STATED; the loose-coupling lag is linear in DT, so DT -> 0 is estimated as `2 v(0.01) - v(0.02)` (diagnostic, section 7, never substituted for the nominal) |

**Not bracketed, therefore NOT SHOWN:** OpenFAST version (v3.5.0 [P] against v5.0.0); tight coupling and DT 0.0005 s (the optional DT 0.0005 / 200 s case is not run by the parent's choice;
the draft's tight DT ladder is replaced by the one loose DT pair above); the sign of the cone and of the tilt (the deck's physical IEA-15 geometry is used, **[A]**); BEM_Mod 2; a BeamDyn
element count above one; ElastoDyn rigid blades instead of the x1e3 BeamDyn twin; tip / hub loss and drag-in-induction switches (they already agree with the paper's description, so there is
nothing to bracket); the thrust direction convention (shaft axis `RtAeroFxh` against the wind direction: the two differ by at most 1 - cos 6 deg = 0.55 % in the axial part [arith]).

## 5. Output definitions and the proof of the frame

**Quantities** (OpenFAST channels, blade 1, mean over the windows of section 6):
* tip flap = `B1TipTDxr`, tip edge = `B1TipTDyr`: BeamDyn **tip node** (blade end, z = 117 m), translational displacement in BeamDyn's blade ROOT frame `r` (x_r flap, downwind at pitch 0, y_r towards the trailing edge,
  z_r along the blade; by BeamDyn's definition the root frame carries tilt, azimuth, cone and pitch: **claimed here, proven by G4 below**), relative to the undeflected configuration. The paper's tip node is NOT STATED [P] (the BeamDyn tip is **[A]**).
* tip torsion = z component of the rotation vector built from the Wiener-Milenkovic parameters `B1TipRDxr/yr/zr` (`rotation_z_deg`: `4 atan(|c|/4) c_z/|c|`, in deg; the unit string of the file is
  checked, not assumed). A nose-down twist is **negative** (a rotation about +z_r takes the leading edge downwind = nose up, so nose-down is negative; positive nose-up as in the paper [P]).
* thrust = `RtAeroFxh` (N, shaft axis, hub frame), power = `RtAeroPwr` (W); CT, CP per section 7; units are read from the unit strings and converted (`si_scale`).
* delta CT = 100 (thrust_flex / thrust_rigid - 1), delta CP = 100 (power_flex / power_rigid - 1) in pp of rigid, on the **dimensional** shaft thrust and power of the two runs of a pair (same density),
  so area and normalisation drop out (draft section 1).

**Proof of the frame (gate G4).** Prove, do not assume:
* *Parked small-load checks* (4 cases, `chk_*`, flexible deck, rotor at rest, no aerodynamics (CompAero 0, CompInflow 0), gravity 9.80665 only, TMax 40 s, mean over [20, 40] s). The expected tip
  displacement is computed **from the input files only** by a clamped Euler-Bernoulli beam (mass per length M[0,0], EI for x deflection K[4,4], for y deflection K[3,3], key-point twist, pre-bend; the
  axial gravity component acts at the pre-bent offset; both signs of the twist convention computed, their mean used) in the blade root frame:

  | check | azimuth / tilt / cone | what it proves | expected (x, y) at the tip, m (+twist / -twist convention) | pass rule |
  |---|---|---|---|---|
  | `chk_edge90` | 90 / 0 / 0 | y_r points up at azimuth 90 (clockwise rotor): gravity gives u_y < 0 | (-0.0873 / +0.0873, -1.0439 / -1.0439) | u_y within 30 % of -1.0439 and negative, |u_x| <= 0.5 |u_y| |
  | `chk_edge270` | 270 / 0 / 0 | y_r points down at azimuth 270: u_y > 0 | (+0.0873 / -0.0873, +1.0439 / +1.0439) | u_y within 30 % of +1.0439 and positive, |u_x| <= 0.5 |u_y| |
  | `chk_tilt` | 0 / -6 / 0 | tilt is in the root frame: the shaft component of gravity loads the flap direction, u_x > 0 (also shows that tilt -6 is nose up) | (+0.1556 / +0.1556, +0.0074 / -0.0074) | u_x within 40 % of +0.1556 and positive, |u_y| <= 0.5 |u_x| |
  | `chk_cone` | 0 / 0 / -4 | cone is in the root frame (tips upwind): u_x < 0 | (-0.2225 / -0.2225, -0.0079 / +0.0079) | u_x within 40 % of -0.2225 and negative, |u_y| <= 0.5 |u_x| |

  (30 % where the load is in the plane and clean, 40 % where the pre-bend and the twist coupling carry a share; fixed here, before any value.)
* *In the nominal run, flap against thrust:* mean tip flap and mean shaft thrust of `nom_flex` both positive (x_r points downwind).
* *In the nominal run, torsion against AeroDyn:* BeamDyn's tip rotation about z_r against minus AeroDyn's elastic twist at node 50 (`AB1N050Theta` minus `BlTwist` of node 50 from the AeroDyn blade file;
  AeroDyn's twist is positive towards feather, so a nose-down elastic twist is positive there and negative in BeamDyn): same sign and `|rdz + (Theta - BlTwist)| <= 0.15 |rdz| + 0.05 deg`.
* **G4 passes only if all six hold.** If G4 fails, the rows tip flap, tip edge and tip torsion carry the verdict **WITHHELD (G4)**: their numbers are reported, never classed.

## 6. Averaging and the settled-signal gate

* T_rev = 60 / 6.45 = 9.3023 s; four rotations = 37.2093 s. Windows at the end of a run of length `t_end`: **last** = (t_end - 4 T_rev, t_end], **previous** = (t_end - 8 T_rev, t_end - 4 T_rev]
  (for 120 s: 82.79-120 s and 45.58-82.79 s). Means are exact time integrals of the piecewise-linear signal with interpolated window ends (`window_mean`), not sample means. The eight single-rotation
  means of flap, edge, torsion, thrust and power are reported as well.
* **G1 complete:** `OpenFAST terminated normally` in the log, rc 0 (a file from an earlier job does not count), `t_end >= TMax`.
* **G2 settled:** for every quantity `|mean_last4 - mean_prev4| <= 0.2 x the reproduction band of that quantity` (one fifth of the band of section 8): flap 0.1176 m, edge 0.0102 m, torsion 0.0283 deg,
  rigid CT 0.00804, rigid CP 0.00488, flexible CT 0.00732, flexible CP 0.00479, delta CT and delta CP 0.04 pp. Evaluated for the nominal pair (it decides the verdict) and for every bracket case. A row of the
  nominal with a failed G2 is **WITHHELD (G2)**. A bracket case whose own G2 fails on a row is reported and **excluded from that row's floor and ranking** (listed).
* **G3 rigid residual:** the rigid twin's mean tip flap `|u_x| <= 0.1 m` (the x1e3 blade must not be the deflection; 0.1 m is under 1 % of the paper's flap).
* **Extension rule (decided now, used only if G2 fails for any row of the nominal pair at 120 s):** all 25 run cases are continued from their latest checkpoint to TMax 200 s (the paper's length) with the
  same decks (only TMax edited, recorded), and every row is read again at `t_end = 200 s` (windows 162.79-200 s and 125.58-162.79 s). Both readings are reported; the verdict is the 200 s one. If G2
  still fails at 200 s the row is WITHHELD and nothing further is run without the parent's go-ahead.

## 7. CT / CP normalisation candidates (the paper's is NOT STATED)

Computed from the window means of dimensional shaft thrust F and power P, the run's density rho, U = 9:

| id | definition |
|---|---|
| N1_openfast | OpenFAST's own channels `RtAeroCt`, `RtAeroCp` (area pi rmax^2 with rmax the instantaneous maximum node radius in the rotor plane, so the coned and deflected projection; V = the disk-averaged wind along the shaft, `RtVAvgxh` = U cos 6 deg) [R `AeroDyn_IO.f90` lines 313, 390-395] |
| N2_R120_U | F / (0.5 rho pi 120^2 U^2), P / (0.5 rho pi 120^2 U^3) |
| N3_Rtip_U | as N2 with R = the case's TipRad (120.97, 120.0 for `hub3`) |
| N4_rigidarea_U | area = the rigid twin's mean `RtArea` (the coned projection, fixed), V = U |
| N5_rigidarea_Ucos | as N4 with V = U cos(tilt) |
| N6_R120_U_rho1225 | as N2 with rho = 1.225 regardless of the run's density (matters only for `rho1200`) |

Rule: **the verdict of the absolute CT / CP rows uses N1** (the paper's BEM column is an OpenFAST column [P]). The table of all candidates against the paper's four absolute values is reported;
a candidate "reproduces" when all four (rigid CT, rigid CP, flexible CT, flexible CP) are within 5 %. **The normalisation counts as pinned only if exactly one candidate reproduces all four**; if
several do, or none, it is not pinned (and TG6 / TG7 stay NOT COMPARABLE in the draft's vocabulary). A candidate chosen because it fits is not evidence: no row is re-classed by candidate.

## 8. The reproduction rule (the draft's, section 2A: not changed after data)

Per row q in {tip flap, tip edge, tip torsion, rigid CT (N1), rigid CP (N1), delta CT, delta CP} (TG1-TG7 of the draft, **names only; their status is not decided**):
* `band_q` = 5 % of |paper value|: flap **0.588 m**, edge **0.051 m**, torsion **0.1415 deg**, rigid CT **0.0402**, rigid CP **0.0244**; delta rows **0.2 pp** (S13, L185).
* **REPRODUCED** if `|OF_nominal_q - paper_BEM_q| <= band_q`, otherwise **NOT REPRODUCED**.
* `floor_q = max(|OF_nominal_q - paper_BEM_q|, max_k OF_k_q - min_k OF_k_q)` over the bracket cases k (settled ones). The range including the nominal is reported beside it.
* A row with a failed gate (G1, G2, or G4 for flap / edge / torsion) is **WITHHELD**, never silently REPRODUCED or NOT REPRODUCED.
* Flexible CT and CP absolute are reported against the paper (5 %) as information only, not as rows.
* Bracket effect = value of the case minus the nominal; which switch moves a row most = the largest |effect| / band_q among the settled cases. Nothing in the bracket is tuned, selected or averaged to match.
* A reference that disagrees is the result: if the base case does not reproduce a row, the report gives by how much, which switch moves it most, and what stays unexplained.

## 9. Predictions for the base case (only what the draft or stored evidence gives; no number of ours was used)

* Signs [P, arith; draft 3.0]: tip flap positive (downwind), tip edge negative, tip torsion negative (nose down), delta CT and delta CP negative (the flexible rotor loses thrust and power).
* Draft section 3.1 (TG2): "expect Step A's floor to dominate" the edge row (its band 0.051 m is of the size of the paper's own fluid-model spread, 0.06 m, and below the rounding of a 2-decimal table).
* Draft section 2A, stored at the rated point and another blade / table: the loose-coupling result is flat in DT 0.010-0.020 (T110: <= 0.0022 pp, 0.0005 m, 0.0004 deg) [R `logs/l5_twoway/t110/RESULT.md:20`]:
  expected effect of `dt020` is of that size, well inside the G2 tolerances. BeamDyn mu x10 changed the flexible means by <= 0.05 % [R `tools/l5_twoway_openfast_deck.py:66-68`, UA 0, rated]:
  expected effect of `tors10` and `mu10` <= 0.05 % of the value.
* Context [P, arith]: the nominal deck runs at TSR 0.67544 x 120.97 / 9 = 9.079; `hub3` runs at 9.006, the paper's.
* **No numeric prediction of any absolute value is made**: the draft gives none and none was computed.

## 10. Jobs and rules

* Jobs (`scripts/slurm/l5_t114_run.sbatch`, `--ntasks=N` only, one single-threaded OpenFAST per task, `sequana_cpu_dev`, `--time=00:19:00`, TMPDIR `$SCRATCH/tmp/l5_t114/job-<id>`; at most 6 jobs):
  **J1** `nom_flex nom_rigid chk_edge90 chk_edge270 chk_tilt chk_cone` (6 tasks). Its gates (G1-G4) are read before the next job is submitted.
  **J2** `pitchm1_flex pitchm1_rigid pitchp1_flex pitchp1_rigid rho1200_flex rho1200_rigid ua0_flex ua0_rigid skew0_flex skew0_rigid hub3_flex hub3_rigid` (12).
  **J3** `dt020_flex dt020_rigid towerflex_flex towerflex_rigid toweraero_flex toweraero_rigid tors10_flex mu10_flex bdord12_flex bdref4_flex table0r_flex` (11).
  **J4-J6 reserve:** the extension of section 6 (a separate wrapper `scripts/slurm/l5_t114_extend.sbatch` written only then), and at most one repeat of a case that failed for an infrastructure reason
  (node failure, time limit). A case whose OpenFAST itself fails (divergence, fatal error) is a result, not rerun with a changed setting.
* Each job records the git commit, the sha256 and the exact bytes of the tool files it runs (`step_a/provenance_job-<id>/`), and fails if any case fails. A job pending more than 3 h: stop and report.
* No band, default, anchor, registry, store row, `src/`, `crates/`, `AGENTS.md`, skill, shared tool, `odd/tasks/l5-two-way.md` or the draft README is changed. Output is bounded; logs go to `step_a/`.
* After the jobs: `means` then `report` (login node) write `step_a/means.json`, `report.json`, `report.md`; `STEP_A_RESULT.md` ends with a ready-to-paste log entry draft (L247).

## 11. Known limits stated before any number

The structural model is BeamDyn in every column of the paper and in ours (the shell-versus-beam question belongs to Step B), but: v5.0.0 against the paper's v3.5.0; the paper's dt, coupling mode, tip node, tower, blade file, damping value,
pitch and density are unknown; the paper's numbers are an unverified read of a table image; the paper's BEM column rounds CT and CP to three decimals; the nominal deck is at R = 120.97 m
(TSR 9.079) and only `hub3` is at the paper's TSR; one blade, one azimuth-averaged window per case, no mesh or time-step convergence study beyond the DT pair; the OpenFAST rigid twin is the
x1e3 BeamDyn blade (G3 bounds its residual), not an ElastoDyn rigid blade.

## 12. Files at the freeze (sha256)

```
78b38bfaf530bff9bf520d7dfa7f5de5018787be9378f5098c9cfc2fe6e20e67  base flex/run.fst
8e568510a2d060c481732a1229fa661983a7d296a983b72443d5a1a1b3b8f0bd  base flex/ElastoDyn.dat
0a4aeb8161513c2416435e808470cb1fd920f0d8fd6bfab33bbd280223846260  base flex/AeroDyn15.dat
72725a0fe77eec8d502b3bc8780a0d8c1b43edb46cf966015888bda6d6d9f7a9  base flex/BeamDyn.dat
fd21470e1db4c43f4a267610804c8e183bd5bb6b3243c06a4e0880b05e67e982  base flex/IEA-15-240-RWT_BeamDyn_blade.dat
90ca4de6cc07beabbd28084818913d33cb9b69656d45e4778a48e1806e791c8b  base rigid/IEA-15-240-RWT_BeamDyn_blade.dat
22d0ab0668413a3102c0e309e32080f31a6e68b444c48549bdb48a9e201cd255  base common/IEA-15-240-RWT-Monopile.fst
45635b5e062f56b6f92d4f66ce13ba4725bc5b21b2ab05cbf3b88f450be25bd6  base common/IEA-15-240-RWT-Monopile_AeroDyn15.dat
8a7d231da8eeb6295a6060782da095528575250351cb1e485e5dd4c769c31fee  base common/IEA-15-240-RWT-Monopile_ElastoDyn.dat
65c9ce4d5639e63cbea6e0104ee2663e34f32f4493144e7dc6162ca746a78d2c  base common/IEA-15-240-RWT-Monopile_ElastoDyn_tower.dat
ed8eaaa11813946594bc791e9c808eba18d8078bf9409956814a00ba3c3ccef0  base common/IEA-15-240-RWT_AeroDyn15_blade.dat
26ffeb76c34a8dc176e83f19b4bd47cbf4d15b946c13e69e43d253f2dcc83428  base common/IEA-15-240-RWT_BeamDyn.dat
bbc76b78ba2a09fbe863663dbb807e9cdbe000af423441580874e694bce28608  base common/IEA-15-240-RWT_BeamDyn_blade.dat
d36381fc1b69c68c3c66a741c42a1c5bbe657856cfe2146e69bcd7791357033d  base common/IEA-15-240-RWT_ElastoDyn_blade.dat
1e791d5d49a1e31ae6ee5aca6414fd4d0bef277d1552729c16607aab932b9bd1  base common/IEA-15-240-RWT_InflowFile.dat
2d905b25d738ecd74ede0a66623a7af542d7db6552cf77d1c64d2556836686f7  base common/Airfoils (100 files; sha256 of the sorted "name sha256" listing)
9dc5e7f188ee9f805356ac40d35179c96a1a08dfa693cfd99fcf6dec336d7271  case nom_flex/run.fst
4c9435aed9f4cd7de06fc9cf770d79f61b3283ef459012ec24653a6909341bdc  case nom_flex/ElastoDyn.dat
af4a6610b3351bf926d759117f4661912566fa9d20e42b21d45071ea5c7b9cda  case nom_flex/AeroDyn15.dat
72725a0fe77eec8d502b3bc8780a0d8c1b43edb46cf966015888bda6d6d9f7a9  case nom_flex/BeamDyn.dat
ca9d8d72faa4dc61acf0c40c6d71649289262cb385bad5023e4a3fad4260b899  case nom_flex/InflowFile.dat
fd21470e1db4c43f4a267610804c8e183bd5bb6b3243c06a4e0880b05e67e982  case nom_flex/IEA-15-240-RWT_BeamDyn_blade.dat
9dc5e7f188ee9f805356ac40d35179c96a1a08dfa693cfd99fcf6dec336d7271  case nom_rigid/run.fst
4c9435aed9f4cd7de06fc9cf770d79f61b3283ef459012ec24653a6909341bdc  case nom_rigid/ElastoDyn.dat
af4a6610b3351bf926d759117f4661912566fa9d20e42b21d45071ea5c7b9cda  case nom_rigid/AeroDyn15.dat
72725a0fe77eec8d502b3bc8780a0d8c1b43edb46cf966015888bda6d6d9f7a9  case nom_rigid/BeamDyn.dat
ca9d8d72faa4dc61acf0c40c6d71649289262cb385bad5023e4a3fad4260b899  case nom_rigid/InflowFile.dat
90ca4de6cc07beabbd28084818913d33cb9b69656d45e4778a48e1806e791c8b  case nom_rigid/IEA-15-240-RWT_BeamDyn_blade.dat
6aaf22c40096d308b2c2410ab477a8f2fcb4a09680e858669f2d6abb85bc6fcc  logs/l5_twoway/trigaux/step_a/decks_manifest.json
915b9abb176245eee805c7122db0f927e4ab3ab97273aa37665eb266c479adaa  logs/l5_twoway/trigaux/step_a/frame_predictions.json
daf37a4713d97a5b151b4d23a511f7510538dc1e5cb98bc542bb6e7cf7da5b8f  tools/l5tw_t114_trigaux_stepa.py
56e6e748f249b72d56303049abe93f14faa62508a0467b9e78f0e8bc3cb0347a  tools/tests/test_l5tw_t114.py
55a1449c46b25744e99086c913a49df534f276345f453a80d1ad83cfbfd78096  tools/tests/test_l5tw_t114_sbatch.py
baef3ae4091d117ccdf10627749a3d921d595a0e08f85601ff880df3bf74273e  scripts/slurm/l5_t114_run.sbatch
0bce1e0a603658679bed91d1e34552269c81abec1accd693c654e56589ec7aa7  tools/l5_twoway_openfast_deck.py
54f2bd33e42bc89a97548194ad2c0fa0cb96528fb9726b1da94c7f0c4657ec0a  tools/l5tw_t38_fluid_term.py
001d059dadf3854c5b428eaa9ac28d23f48afa0ca00795509ffffcd7dd85b664  logs/l5_twoway/trigaux/README.md
cb5989c74d4a38dfcb65cb0da2c1e18acc9f0ce96f76d0ea4c639fae0fb20087  /scratch/leahk/eduardo.donestevez/openfast-5.0.0-dp/bin/openfast (OpenFAST-v5.0.0, double precision, GCC 14.2.0)
git HEAD at the freeze: 6d34e907c5c09f49fd842390c0054eb30a24374e (the tool, tests and wrapper are untracked: the bytes above are the record)
```
