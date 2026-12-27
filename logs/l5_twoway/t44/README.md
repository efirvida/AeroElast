# L5 two-way T44 (S18, S5): mechanism of the aero-model gap of T31 — OpenFAST rigid twins with UA_Mod 0

Written BEFORE any UA_Mod 0 run (section 1-4 are the pre-set criterion; results are appended below the line `RESULTS` and never edit sections 1-4).

## 1. What is repeated, exactly (verified from the T31 tool and decks, not assumed)

- T31 twins (`tools/l5tw_t31_openfast_twin.py`, run dirs `$SCRATCH/l5_twoway/t31/<case>`): AeroDyn15.dat of every twin has **`UA_Mod 3`** (checked in `t31/r0/AeroDyn15.dat:48`), `Skew_Mod 1`, `AoA34 True`, `BEM_Mod 1`,
  `DBEMT_Mod 0`, `TipLoss/HubLoss/TanInd/AIDrag/TIDrag True` (checked in `t5d/of_flex/AeroDyn15.dat`, the file the twins copy). The UA_Mod 0 quasi-steady flexible-deck finding (Engram, self-excitation) concerns the
  coupled flexible deck; the T31 twins are rigid-structure (BeamDyn x1e3) and ran UA 3 without that issue (std / mean <= 0.009 %).
- **Binary.** The task text names `$SCRATCH/openfast-5.0.0-dp/bin/openfast` as the one T31 used. It is NOT: `t31/r0/run.log` says OpenFAST-v5.0.0, **single precision**, GCC 15.3.0, built Sep 19 2026,
  i.e. `T4.OPENFAST = $SCRATCH/conda-envs/openfast/bin/openfast` (`tools/l5tw_t4_run.py:38`, imported by the T31 tool). The "everything else identical" condition then fixes the primary runs on THAT binary
  (the only change between a T31 twin and its T44 twin is the UA_Mod line). The dp binary is run as a control (C3 below), serial, never as the primary.
- The pair that defines the gap. Each code is read relative to its own rigid: `r0` = null control (flat blade, no geometry; AeroDyn rigid 2.475950 MN / 15.737214 MW at UA 3), and the deformed twin:
  - **`r2`** (flap + radius + BeamDyn RDzr twist = the T30 F4 mapping): gap thrust / power **-0.414 / -0.851 pp** (the numbers of L91 / L93); PRIMARY.
  - **`r1`** (same with AeroDyn's `Theta - BlTwist`): -0.413 / -0.841 pp; reported alongside (the task text said r0 / r1).
  - `s_flap` (flap channel alone): -0.344 / -1.042 pp; reported, the channel where T31 located the AoA difference; it has no role in the classification.
  Gap = ours minus AeroDyn of (case delta in % of own rigid), in pp of our rigid, exactly `tools/l5tw_t31_openfast_twin.py::cmd_compare`.
- Our side is NOT rerun: the BEM numbers are the stored ones of `logs/l5_twoway/t31/twin_compare.json` (ours rigid 2.488962 MN / 15.830721 MW, ours delta per case), read only. UA_Mod does not enter our BEM.
- Runs: UA_Mod 0 for r0, r1, r2, s_flap (T31 binary). Decks are COPIED from `t31/<case>` and only the `UA_Mod` line of AeroDyn15.dat is edited. 60 s, last revolution (794 samples) as T31.
  Controls: UA_Mod 3 repeat of r0, r2 on the same binary; dp binary UA_Mod 0 of r0, r2.

## 2. Pre-set definitions (band B = 0.2 pp, the delta scale of S6 / L91; no number is chosen after the fact)

Notation: G3 = the T31 gap (UA 3, stored numbers), G0 = the gap with UA_Mod 0 (AeroDyn rigid r0 of UA 0 as the reference), both for thrust and power, in pp; D = G0 - G3; B = 0.2.

- **REMOVED** ("the steady twin removes the gap"): |G0| <= B for thrust AND power (both quantities were outside B at G3).
- **INVARIANT** ("invariant to UA"): |D| < B for thrust AND power (UA_Mod 0 moves the gap by less than the band).
- **PARTIAL**: neither (UA moves at least one quantity by >= B but leaves at least one outside B, or removes one quantity only). Reported with D and the fraction D / (-G3) per quantity.
- The classification is made on r2 and must be the same for r1; if it differs the outcome is "not decided" and both are reported.
- **UNREADABLE** (no classification, the run is reported): any of the validity conditions V1-V4 fails.
  - V1 decks: every UA 0 deck equals its T31 deck byte for byte except ONE line of AeroDyn15.dat (`UA_Mod 3` -> `UA_Mod 0`).
  - V2 repeat: the UA 3 repeat of r0 reproduces the stored T31 r0 channel means (thrust, power) within 0.01 %, and r2's delta within 0.03 pp (the 4-digit resolution of T31).
  - V3 steady: for every UA 0 run, over the last revolution std / mean <= 0.02 % and |last revolution mean - previous revolution mean| / mean <= 0.02 % for RtAeroFxh and RtAeroPwr (T31 UA 3 twins: <= 0.009 %).
  - V4 binary: the dp binary UA 0 gap of r2 equals the primary UA 0 gap within 0.03 pp (thrust and power); otherwise the result is reported as binary dependent and the outcome is "not decided".
- **Where**: the thrust-gap change D is "outboard (flap channel)" if >= 90 % of D (sum over regions) sits in r/R >= 0.5 (T31 r1 gap: 100 % outboard), regions of T31 (0-0.25, 0.25-0.5, 0.5-0.75, 0.75-0.9, 0.9-1), same strip tool
  (`cmd_strips` with the UA 0 run dir); also the AoA-change difference ours - AeroDyn at r/R 0.5 / 0.74 / 0.98 before / after.

## 3. Outcome mapping (also pre-set)

- REMOVED -> mechanism isolated: UA (AeroDyn UA_Mod 3 vs our steady BEM) is a named model difference; its measured effect on the flex-minus-rigid thrust / power gap is D (pp, and MN / MW). No acceptability statement, no tolerance change.
- INVARIANT -> UA excluded as the mechanism to within B; the Skew_Mod and AoA34 variants are run, one switch per run, from the T31 UA 3 deck: `Skew_Mod 1 -> 0`, then `AoA34 True -> False` (the choices closest to our CCBlade:
  no skew model, AoA at the section point), each r0 + r2, and read with the same definitions (REMOVED / INVARIANT / PARTIAL on that single switch).
- PARTIAL -> UA is a contributor of size D; the same two variants are run one at a time from the UA_Mod 0 deck (base stated per row). Mechanism "still open" for the remainder |G0|, candidates bounded by the variants run.
- Not chased with new runs here: cone handling (node orientation vs polyline) and the 5 % induction difference: their sizes stay as measured in L92 / L93 (cone change within 0.2 deg of +17 deg, projection term -0.028 pp of thrust;
  induction within 5 %, dNp/dAoA within 0.1-0.6 %).

## 4. Mesh / configuration statement

Geometry = the T30 F4 mean deformation field of the N20 mesh (run 11780239), one mesh; the mesh convergence of this term is NOT shown. Rigid-structure OpenFAST twins, rated 10.59 m/s, 7.56 rpm, tilt -6, precone -4, tower and wake off, BeamDyn x1e3, 60 s.
Our BEM = production rebuild with the run 11780239 settings (as T31). Nothing under `src/` or `crates/`.

RESULTS

(Appended after the runs. Tool `tools/l5tw_t44_steady_twin.py`, tests `tools/tests/test_l5tw_t44_steady_twin.py`; products `decks_*.json`, `means.json`, `gap.json`, `table.md`, `where_*.json`, `strips_*/twin_strips.json`.)

## Runs

| job | what | state |
|---|---|---|
| 11785414 (`sequana_cpu_dev`, `--ntasks=8`, 3 min 01 s) | ua0: r0, r1, r2, s_flap; ua3_rep: r0, r2; ua0_dp: r0, r2 (one serial OpenFAST per task) | COMPLETED 0:0, all eight "OpenFAST terminated normally" |
| 11785419 (`--ntasks=4`, 3 min 02 s) | skew0: r0, r2; aoa34f: r0, r2 (run because UA came out INVARIANT, README section 3) | COMPLETED 0:0, all four terminated normally |

Run dirs `$SCRATCH/l5_twoway/t44/{ua0,ua3_rep,ua0_dp,skew0,aoa34f}/<case>`; sbatch `t44.sbatch` (TMPDIR `$SCRATCH/tmp/l5_t44/job-<id>`, the job-level TMPDIR warning of slurmstepd precedes my export).
The first `sbatch` attempt hit `AssocMaxSubmitJobLimit` (10 jobs of the user queued / running), a blocking retry loop submitted it six tries later; no job of another task was touched.

## Validity (README section 2, all read before the table)

| condition | result |
|---|---|
| V1 decks | True for all five variants: files other than AeroDyn15.dat byte-identical to `t31/<case>`; AeroDyn15.dat differs in exactly the one line (`UA_Mod 3 -> 0`, `Skew_Mod 1 -> 0`, `AoA34 True -> False`), none for the repeat (`decks_*.json`) |
| V2 repeat (UA 3, same binary) | r0 absolute means thrust / power equal the stored T31 ones to 0.0 % (printed precision), r2 delta to 0.0 pp: the driver reproduces T31 exactly |
| V3 steady (every run) | last-revolution std / mean <= 0.0086 %, last-vs-previous revolution drift <= 0.00018 % (limit 0.02 %), 794 samples each |
| V4 binary | dp binary UA 0 r2 gap differs from the T31-binary UA 0 gap by -0.0002 / -0.0010 pp (limit 0.03) |
| stored-number bookkeeping | the gaps recomputed from the stored `twin_means.json` / `twin_compare.json` equal the stored gaps to 0.0 pp |

## Result: gap (ours minus AeroDyn, flexible-minus-rigid, pp of our rigid), thrust | power

`D = G(switch) - G3`. Ours = the stored T31 BEM numbers (UA does not enter it); AeroDyn relative to its own rigid r0 of the same deck variant.

| switch (from the T31 deck) | case | gap thrust | gap power | D thrust | D power | classification |
|---|---|---|---|---|---|---|
| none (T31, UA_Mod 3) | r2 | -0.4141 | -0.8515 | | | |
| none | r1 | -0.4130 | -0.8415 | | | |
| none | s_flap | -0.3440 | -1.0420 | | | |
| UA_Mod 0 | r2 | -0.4150 | -0.8541 | -0.0010 | -0.0026 | **INVARIANT** |
| UA_Mod 0 | r1 | -0.4139 | -0.8442 | -0.0008 | -0.0028 | INVARIANT (agrees with r2) |
| UA_Mod 0 | s_flap | -0.3472 | -1.0363 | -0.0032 | +0.0057 | not classified (reported) |
| UA_Mod 0, dp binary (control) | r2 | -0.4152 | -0.8551 | -0.0011 | -0.0036 | |
| Skew_Mod 0 | r2 | -0.4297 | -0.8370 | -0.0157 | +0.0145 | **INVARIANT** |
| AoA34 False | r2 | -0.4141 | -0.8515 | 0.0000 | +0.0000 | **INVARIANT** (no effect, see below) |

- Gap in MN / MW at UA 0 (r2): -0.0103 MN, -0.135 MW (pp x 0.02489 MN, 0.15831 MW). Outcome of the pre-set rule (r2 and r1 agree): **INVARIANT** to UA_Mod; the steady twin does not remove the gap and moves it by 0.001-0.003 pp (0.5 % of the thrust gap).
- UA changes the AeroDyn rigid baseline itself by -0.0073 % thrust / -0.046 % power (r0 2.475769 MN / 15.729967 MW vs 2.475950 / 15.737214) and the deformed twin by the same amount: the UA of the deck is essentially inactive on this attached-flow steady case, which is why the delta does not move.
- Skew_Mod 0 moves the rigid baseline by -0.011 % / -0.010 % and the gap by 0.016 / 0.015 pp, below the band (the straight-wake skew correction at a -6 deg tilt is small); sign thrust more negative, power less: not a candidate for either gap.
- AoA34 False: the last-revolution means are identical to the printed digits (D = 0.0000 / 8e-8 pp); the raw outputs differ in 7 of 6001 samples of RtAeroFxh by the last printed digit of a single-precision run (max relative 4.5e-7). The switch is read (the deck line differs and the keyword is in the binary) but changes nothing in the periodic state of these decks; why (a code path that does not use it in this configuration, or no effect at zero pitch rate) was NOT investigated.
- Where: the gap itself sits entirely outboard of r/R 0.5 before and after (r1 thrust by region 0-0.25 / 0.25-0.5 / 0.5-0.75 / 0.75-0.9 / 0.9-1: +0.001 / +0.002 / -0.106 / -0.117 / -0.194 before; +0.001 / +0.001 / -0.106 / -0.117 / -0.194 after; r2 sum -0.415 -> -0.416; s_flap -0.345 -> -0.348).
  The pre-set outboard share of the CHANGE is not meaningful for UA_Mod 0: the total change of the regional sums is -0.0008 (r1), -0.0008 (r2), -0.0034 pp (s_flap), under 2 % of the band, so the printed shares (0.47 / 0.53 / 0.83) are ratios of numerical noise: reported as "no change to locate". For Skew_Mod 0 (change -0.016 pp) the share is 0.94 (>= 0.9), i.e. the small change sits outboard too.
  The AoA-change difference ours - AeroDyn (r1, deg, r/R 0.51 / 0.74 / 0.98) is -0.0215 / -0.0422 / -0.0535 at UA 3 and -0.0214 / -0.0422 / -0.0535 at UA 0 (r2: -0.0212 / -0.0424 / -0.0543 and -0.0211 / -0.0424 / -0.0543; s_flap -0.0169 / -0.0469 / -0.0652 and -0.0169 / -0.0470 / -0.0652): the 0.02-0.05 deg AoA gap of T31 is untouched by the steady aerodynamics (AeroDyn's own AoA change moves by <= 0.0001 deg between UA 3 and UA 0).
- Strip bookkeeping for the UA 0 runs (T31 tool on the new run dirs): AeroDyn thrust node-sum vs RtAeroFxh -4e-5 (T31: <= 2e-4), our quadrature vs CCBlade 0 to 1e-6.

## Outcome (per hypothesis, pre-set terms)

Mechanism **still open**; the candidates are bounded, not isolated.

| hypothesis | status | evidence |
|---|---|---|
| H3a unsteady aero (UA_Mod 3 vs steady) | **excluded as the mechanism** to 0.001 / 0.003 pp (r2), 0.003 / 0.006 (s_flap) | UA_Mod 0 twin gap -0.415 / -0.854 vs -0.414 / -0.851; V1-V4 pass; steady runs |
| H3b skew (Skew_Mod) | **excluded** to 0.016 / 0.015 pp | Skew_Mod 0: -0.430 / -0.837 |
| H3b AoA34 | **no effect** in these decks (0.000 pp) | AoA34 False identical to printed digits |
| H3c cone handling (node orientation vs polyline) | **open, not run** | L92 / L93: local cone change agrees to 0.2 deg of about +17 deg; projection term -0.028 pp of thrust in the F4 comparison; the AoA-change gap 0.02-0.05 deg is untouched by UA / skew / AoA34 |
| H3d induction (5 %) | **open, not run** | L92: induction change within 5 %, relative velocity within 1 %, dNp/dAoA ratio 0.994-1.009 (0.999 mean) |

So the red remains "a flap-channel AoA-change difference of 0.02-0.05 deg outboard of r/R 0.5 at identical geometry with equal dNp/dAoA", not attributable to UA, skew or AoA34. No acceptability statement; band and tolerances unchanged (both T31 gaps, thrust -0.414 and power -0.851, remain outside 0.2 pp).

## NOT shown

- Which of cone handling, the induction solution (tip-loss / hub-loss interaction with the coned geometry, the AeroDyn BEM_Mod 1 "legacy" projection) or another AeroDyn option (TipLoss / HubLoss / TanInd / AIDrag / TIDrag / FLookup / polar interpolation) carries the 0.02-0.05 deg: not switched (the task limits the new runs to UA, Skew_Mod, AoA34).
- Why AoA34 has no effect; whether Skew_Mod and UA interact (each was switched alone from the UA 3 deck; Skew_Mod 0 on top of UA_Mod 0 was not run, both being below the band).
- Mesh convergence of this term: the geometry is the N20 mean deformation field of T30, one mesh, rigid-structure twins; no mesh band.
- Our BEM numbers were not recomputed (stored T31 values, bit-identical by V2 on the AeroDyn side and the closure of the bookkeeping above).
- The conda single-precision binary is the primary; the dp binary agrees to 0.001 pp (V4) on r2 only (r0 / r2 at UA 0).
- Edge channel sign, twist definition and the 0.089 / 0.144 pp twin-vs-coupled remainder of T31 are untouched.

## Scratch

`$SCRATCH/l5_twoway/t44/` (run dirs, mine, not removed); `$SCRATCH/tmp/l5_t44/job-11785414`, `job-11785419` (job scratch, mine, not removed); `$SCRATCH/tmp/t44_jobid` (a one-line file, mine).

---

# Part 2 (S18 continuation): H3c cone handling and H3d induction, frames and stations first

## 5. Criteria, written BEFORE any evaluation of this part

State of knowledge when written: part 1 above; T42 (`logs/l5_twoway/t42/README.md`: production hands CCBlade the OpenFAST signs, `engine.py:286,299-300`, mirror invariance 3e-16 for the no-sweep loads); one exploration printed
`su.z` (53 strips) vs the 50 AeroDyn nodes (nearest-strip mapping, max |dz| 6.8e-5 m, three unmapped tip strips), `HubRad` 3.97 in the twin ElastoDyn and `hub_radius 3.97` in `fluid.yaml:33`, the CCBlade constructor's end-point rule
(`rot.r[0]` printed 5.14 m for a root strip at r = 3.97 m) and the rigid cone of both codes (ours -3.57 .. -9.64, AeroDyn precone + Curve -3.07 .. -9.74 deg at nodes 0 / 10 / 25 / 40 / 49). NO gap of this part had been computed.

Common to all steps: r2 - r0 pair of the T31 UA 3 twins (stored runs `$SCRATCH/l5_twoway/t31/{r0,r1,r2}`, read only); the AeroDyn side is not rerun (UA 0 is equal to UA 3 to 0.003 pp, part 1); `G3` = -0.4141 / -0.8515 pp (r2), -0.4130 / -0.8415 (r1); ours = the production rebuild of
`tools/l5tw_t31_aero_term.py` on the same arrays; `D = G - G3`, B = 0.2 pp, classes REMOVED (|G| <= B both) / INVARIANT (|D| < B both) / PARTIAL as in section 2; r1 is the agreement check (different class on r1 = NOT DECIDED).

**S0 stations (the user's hub-radius suspicion, first).** For each of the 50 matched pairs, in metres: ours `r` (CCBlade's blade-axis coordinate, `rot.r` as the production rebuild hands it = hub radius 3.97 + blade span (+ the axial shortening of the deformed case)) and the rotor-plane radius `z_az`
(CCBlade `definecurvature`), against AeroDyn's `HubRad + BlSpn` (+ the twin's axial shortening, as in its blade file) and its plane radius `(HubRad + BlSpn) cos(pc) + BlCrvAC sin(pc)` (physical frame, pc = 4 deg), plus the downwind coordinate. Same station if |dr|, |dz_az| and |dx| <= 0.05 m (about 0.04 % of the span; the mapping
itself is 7e-5 m). If any strip with r/R >= 0.5 fails, the offset is reported first and the gap is recomputed with the offending ours positions set to the AeroDyn ones (CCBlade's end points restored when they are the offender), and classified.

**S1 mirror of the flap channel.** Ours r0 and r2 in the production frame (reproduce the stored gap to <= 1e-6 pp, else stop) and in CCBlade's own frame (`physical_frame` of T42: precone +4, tilt +6, precurve +(prebend + flap), imported read only; rebuilt through the same participant recipe,
the sign flip applied to `precone`, `tilt`, `precurve`, `precurveTip` as T42's `_solver` does). Each frame's flexible-minus-rigid delta is relative to ITS OWN rigid. Invariant if |delta_phys - delta_prod| <= 1e-6 pp in thrust and power (T42: 3e-16 absolute). Class by the gap D; any non-invariance
>= 1e-6 pp is reported with its size and, if D >= B, declared a defect (mechanism) with `file:line` of the sign hand-over.

**S2 cone.** Ours r0 / r2 with the local cone of every mapped strip replaced by AeroDyn's own, `precone + Curve` of the same twin's node output (deg, same sign as ours: checked by the rigid values above and by the thrust closure of T31), in (a) the relative velocity (`windComponents`: `cos`, `sin` of the cone) and (b) the thrust weights
(`thrustTorque`); polyline slopes kept for the three unmapped strips and for `x_az`, `z_az`; everything else identical (closure first: the Python re-implementation of `windComponents` / the quadrature with the polyline cone must reproduce `rotor.evaluate` to 1e-9 relative). Gap before / after by the same classes, plus the regional split.
The reverse statement from stored numbers: the AeroDyn thrust node-sum with OUR cone instead of its own (projection only; its velocity effect needs a run): reported in pp. If S2 is not INVARIANT, one AeroDyn twin run with `BlCrvAng` from our polyline slope confirms it (one switch).

**S3 induction (frozen).** From the twin outputs `AxInd`, `TnInd` (a, a'), `Alpha`, `Phi`, `Vrel`, `Theta`, `Fx`, `Fy`, `Cl`, `Cd` (all present, no rerun needed). (i) Ours loads recomputed per azimuth with AeroDyn's a, a' imposed (our own inflow, our polars, `relativewind` + `af.evaluate` as `__loads`), for r0 and r2:
gap before / after, classes as above, regional split. Closure: with OUR OWN a, a' imposed the loads equal ours to 1e-9 relative (else stop). (ii) Mean-value reconstruction of the un-induced inflow of each code (`Vx0 = W sin(phi) / (1 - a)`, `Vy0 = W cos(phi) / (1 + a')`, `phi = alpha + theta`) and the four swaps
(inflow ours / AeroDyn x induction ours / AeroDyn) of the angle of attack; the AoA-change difference `eps = Delta alpha_ours - Delta alpha_AD` (r2 - r0) at r/R >= 0.5 is split into the induction part (mean of the two induction swaps) and the inflow part; share = induction part / eps, median over strips with |eps| >= 0.01 deg.
Induction CARRIES the AoA-change difference if the median share is in [0.8, 1.2], does NOT if |share| <= 0.2, else PARTIAL. Readable only if the reconstruction reproduces each code's measured AoA change to <= 0.01 deg (median) and the sign conventions pass the r0 check (AeroDyn's a, a' imposed on our r0 reproduce its alpha within 0.1 deg).

**S4 other AeroDyn options.** Only if after S1-S3 no step leaves BOTH |G| <= B: list the not-yet-switched options (TipLoss / HubLoss, BEM_Mod, AFTabMod / polar interpolation, TanInd / AIDrag / TIDrag, DBEMT) with what each costs; run the ONE chosen by the rule fixed now: the option whose quantity S3 shows carrying the induction difference
(no S3 carrying -> the option cheapest to switch among those that act on the flap channel's inflow: BEM_Mod 2); then stop, no search.

**Outcome terms.** Mechanism isolated = one step REMOVED the gap on r2 and r1 (named, with thrust / power pp and MN / MW); otherwise still open, every candidate bounded by its D (pp) and, for S3, its AoA share. No acceptability statement, no tolerance change.

**S5 (added after S0-S3 were evaluated; its evidence and criterion are written before it is evaluated).** Evidence that prompted it, all from S3 / exploration outputs, no S5 number computed: (i) in the S3 split the INFLOW part of the AoA-change difference is not small (the un-induced axial velocity `Vx0`
reconstructed from the AeroDyn outputs differs from ours by 0.02-0.035 m/s at r0 and by a different amount in the r2 change; `Vindx = -a Vx0` closes to 1e-3, so the convention is right); (ii) the AeroDyn blade file of every twin carries a reference sweep `BlSwpAC` of -0.16 .. -0.20 m outboard
(printed from `t31/r0/IEA-15-240-RWT_AeroDyn15_blade.dat`, max |.| 0.435 m); (iii) our production BEM never receives it: `engine.py` passes no `presweep` (only the docstring mentions sweep) although `BladeAero` carries `sweep` per station (`aerodynamics.py:184`).
Sweep acts through `-Omega y sin(cone)`: with the flap channel changing the cone by +12 to +17 deg, a fixed `y` of -0.19 m changes `Vx` by about `Omega |y| d(sin cone)` = 0.7917 x 0.19 x 0.2 = 0.03 m/s, i.e. `Vy dVx / W^2` of about 0.03 deg of AoA, the size of the unexplained 0.02-0.05 deg (an estimate, not a measurement).
Test: ours r0 / r1 / r2 with `presweep` = AeroDyn's own `BlSwpAC` of the same twin (interpolated in the reference span to our 53 strips, `presweepTip` = last), nothing else changed. T42 fixed the sense: `BlSwpAC > 0` = TE = `+y_az` of CCBlade's OWN frame and the production frame inverts it; so the primary evaluation is in CCBlade's physical frame with `+BlSwpAC`
(mirror-invariant without sweep, S1), the same numbers must come out in the production frame with `-BlSwpAC` (check, <= 1e-9 relative), and production with `+BlSwpAC` is reported as the sign T31 / T4 fed (expected wrong). Gap before / after on r2 and r1 by the same classes, regional split, AoA-change difference at r/R 0.51 / 0.74 / 0.98 before / after.
REMOVED on r2 and r1 = mechanism isolated: a missing REFERENCE sweep input of our BEM (not a model difference), with its thrust / power size; PARTIAL = a contributor of size D, the remainder bounded by the same S3 numbers.

**S6 (added after S5 was evaluated; criterion written before its runs).** What S5 showed (numbers only, no interpretation beyond this): feeding ours AeroDyn's reference sweep with the sign T42 proved physical (physical frame `+BlSwpAC`, = production `-BlSwpAC`) moved the gap AWAY from AeroDyn (r2 -0.634 / -1.513 pp), while the sign T31 fed (production `+BlSwpAC`)
brought it inside the band (r2 -0.195 / -0.183 pp, AoA-change difference down by 4-10x). The two statements cannot both be a clean mechanism: either the sense of AeroDyn's baseline sweep in the twin is not the one assumed, or the improvement is a coincidence of sign. Sign-free test: remove the reference sweep from the AeroDyn side instead.
Test: the T31 UA 3 twins r0, r1, r2 with the `BlSwpAC` column of `IEA-15-240-RWT_AeroDyn15_blade.dat` set to 0.0 (the one edit; every other file byte-identical to `t31/<case>`; T31 binary), 60 s, last revolution, V3 steady as section 2; ours = the production BEM as it is (no sweep): ours then has the SAME geometry as AeroDyn, sign conventions play no role.
Gap G6 (r2, r1) and classes as section 2 (`D = G6 - G3`). REMOVED on r2 and r1 = mechanism isolated: the reference sweep of the AeroDyn blade (present in AeroDyn, absent from our BEM input), with its size; INVARIANT = reference sweep excluded as the mechanism to |D|; PARTIAL = contributor of size D.
If REMOVED / PARTIAL, the S5 sign puzzle is reported as such (which sign of presweep reproduces AeroDyn's baseline-sweep response is a T42 question, not decided here), and the size of the missing input is quoted from this S6 (sign-free), not from S5.

**S7 (added after S6 was read; written before its evaluation).** What S6 showed, numbers only: with the reference sweep removed from the AeroDyn twins (job 11785574, 3 twins, V1 / V3 pass: only the 50 `BlSwpAC` entries differ, steady <= 0.0087 %) the gap on ours (no sweep) is r2 -0.636 / -1.148 pp, r1 -0.633 / -1.136:
D = -0.222 / -0.296 against G3 (class PARTIAL by the section 2 terms). So the T31 twins were NOT identical geometry (AeroDyn carried a reference sweep of -0.16 .. -0.20 m that our BEM does not receive), and that mismatch hid 0.22 / 0.30 pp of the gap.
Consequence for the steps already evaluated: S2 (cone) and S3 (induction) were measured against the AeroDyn twins WITH sweep, so their `inflow` parts contain the sweep mismatch. Repeat both against the sweep-free AeroDyn twins (`$SCRATCH/l5_twoway/t44/nosweep/{r0,r1,r2}`, UA 3, T31 binary); ours unchanged (no sweep); the base is G6 (the S6 gap),
D = G - G6; same classes, same definitions of S2 and S3 (cone override = AeroDyn's `precone + Curve` of the nosweep twin; frozen induction = its `AxInd`, `TnInd`; share verdict and swaps as in section 5), same closures first. S0 / S1 are properties of our side and of the node positions (the sweep column does not move `BlSpn`, `BlCrvAC`): not repeated.
The S5 `as_fed` result (REMOVED with the sign T42 proved wrong) is reported as a sign coincidence unless S6 / S7 reproduce it: it is not a mechanism by itself. After S7, S4 applies to the remaining |G6 - D| > B.

**S8 (added after S7 was evaluated; written before its runs).** What S7 showed, numbers only: against the sweep-free AeroDyn twins (identical geometry: neither code has sweep) the cone override stays INVARIANT (D -0.010 / -0.015 pp) and the frozen AeroDyn induction is PARTIAL (r2 gap -0.415 / -0.382, D +0.220 / +0.766 against G6 -0.636 / -1.148); the AoA-change difference
`eps` = -0.069 deg (median, r/R >= 0.5) splits into induction -0.033 and INFLOW -0.034 deg. An exact (time-series) read of the AeroDyn un-induced axial velocity, `mean(Vrel sin(Phi) / (1 - a))`, against ours (azimuth mean of CCBlade's own `Vx`) at nodes 24 / 36 / 48 (r/R 0.50 / 0.75 / 0.98) gives
r0: ours 10.4825 / 10.4343 / 10.3852, AeroDyn 10.4646 / 10.3971 / 10.3216 m/s; r2: ours 10.5314 / 10.5034 / 10.4404, AeroDyn 10.5335 / 10.5239 / 10.4907; `Vy` agrees to 0.003 m/s; the r2 - r0 change of `Vx0` differs by -0.020 / -0.058 / -0.114 m/s (AeroDyn larger).
Read as an effective cone `acos(Vx0 / (U cos 6 deg))`, AeroDyn's un-induced axial inflow corresponds to a cone about 1.4-2 deg more upwind than its own reported `precone + Curve`, in r0 and r2 alike (a reading of the reconstruction, not a measurement of AeroDyn's internal angle). The INFLOW half of the AoA difference is therefore a kinematic difference BEFORE any induction.
Test with ONE AeroDyn option (S4's single option): `Wake_Mod 1 -> 0` (no induced velocity at all: AeroDyn then reports the un-induced `Vrel`, `Phi`, `Alpha`, loads), on the sweep-free twins r0, r1, r2 (one edit in AeroDyn15.dat on top of S6's blade-file edit, UA 3, T31 binary, V1 / V3 as section 2).
(Choice of the option, against S4's text: the rule named BEM_Mod 2 only for "S3 shows no carrying"; S3 shows PARTIAL with half of the difference in the inflow, and `Wake_Mod 0` is the option that separates exactly those two halves; BEM_Mod 2 is not run.)
Ours = the same comparison without induction: `a = a' = 0` imposed on all strips (frozen path, per azimuth), own inflow, own polars, own quadrature. Read: (1) per node, un-induced `Vx0`, `Vy0`, `Alpha`, `Np` of both codes (exact time means for AeroDyn; ours azimuth means), r0 / r2 and the r2 - r0 change;
(2) the no-induction gap `G8` (thrust, power, r2 and r1, pp of own rigid), classes by section 2 against G6: `D = G8 - G6`; (3) reading rule fixed now: |G8| <= B on both = the gap is the INDUCTION model (kinematics and polars agree); G8 INVARIANT to G6 (|G8 - G6| < B) = the gap exists with NO induction, i.e. inflow kinematics / polars / load integration (cone handling in AeroDyn's relative velocity);
otherwise PARTIAL with the split `G8` (kinematics + polars) and `G6 - G8` (induction model). Ours with AeroDyn's cone overridden is reported again at no induction (H3c on the isolated kinematics).

**S9 (added after S8 was evaluated; written before its evaluation).** What S8 showed, numbers only: with NO induction in either code the gap (sweep-free twins, r2) is thrust -0.575 / power -0.729 pp (G6 -0.636 / -1.148): the thrust gap does not need induction at all; the AoA-change difference without induction is
-0.022 / -0.044 / -0.068 deg at r/R 0.51 / 0.74 / 0.98 (direct AeroDyn `Alpha` against ours, no reconstruction); the un-induced axial velocity of AeroDyn (exact time means of `Vrel sin(Phi)`) departs from the geometric projection `U cos(tilt) cos(cone_reported)` by
R = -0.018 / -0.038 / -0.062 m/s in r0 and +0.002 / +0.021 / +0.048 in r2 (nodes 24 / 36 / 48), which fits `R = k(r) sin(cone)` with k = 0.19 / 0.28 / 0.37 m/s equal in r0 and r2 to two digits (k / r_plane = 0.0031 1/s, i.e. `Omega y_eff` with y_eff = -0.0039 r); ours equals the projection by construction. The origin of that term in AeroDyn is NOT identified.
Test of how much of the (induced, production) gap that single inflow difference carries, without any fitted function: ours r0 / r1 / r2 with the per-strip offsets `dVx = Vx0_AD - Vx0_ours`, `dVy = Vy0_AD - Vy0_ours` (AeroDyn exact time means of the S8 no-induction twins; ours azimuth means of the same no-induction evaluation, same case) added to CCBlade's `Vx`, `Vy` at every azimuth on the 50 mapped strips (0 on the three unmapped tip strips),
then the production BEM with induction solved as usual; gap G9 (r2, r1) against G6, classes by section 2 (`D = G9 - G6`; REMOVED = |G9| <= B on both: the AeroDyn inflow difference carries the whole gap, mechanism located as an un-induced inflow term of AeroDyn that CCBlade's geometry does not have, origin open; PARTIAL = share `D / (-G6)` per quantity).
Closure first: the offsets applied with `a = a' = 0` give ours the AeroDyn `Vx0`, `Vy0` per strip to 1e-9 m/s (azimuth mean). The offsets are a diagnostic of size, not a model of the cause; nothing is changed in `src/`.

RESULTS PART 2 (criteria above were written before the corresponding evaluation)
## 6. Results of part 2 (criteria of section 5 and S5-S9 above, in the order evaluated; `part2_*.json`, `means.json`, `gap.json`)

Tool: `tools/l5tw_t44_steady_twin.py` (`part2 <stage> [--base nosweep|wake0]`, `decks`, `means`, `compare`); pure functions tested in `tools/tests/test_l5tw_t44_steady_twin.py` (46 tests). Every stage reproduces the stored T31 gaps first (production frame, 1e-13 pp) and the python re-implementation of CCBlade's `windComponents` / `defineCurvature` reproduces `rotor.evaluate` bit for bit (cone closure 0.0).
Jobs: 11785574 (S6, 3 twins, 2:55), 11785582 (S8, 3 twins, 2:32), both `sequana_cpu_dev`, `--ntasks=3`, COMPLETED 0:0; the BEM-only stages (19-50 s each) ran on the login node. Configuration: N20 mean field of T30, one mesh, 8 azimuth sectors, rated 10.59 m/s, 7.56 rpm, pitch 0, tilt -6, precone -4, shear 0, UA 3 (UA is inert, part 1).

### 6.1 Stations (the hub-radius suspicion), metres
Ours: CCBlade `r` = `hub_radius` 3.97 (`fluid.yaml:33`) + blade span (+ the axial shortening in the deformed case), plane radius `z_az = r cos(precone) + precurve sin(precone)`. AeroDyn: `HubRad` 3.97 (ElastoDyn:47) + `BlSpn` (+ the twin's axial shortening), plane radius with the same formula.
Same physical station for every matched strip with r/R >= 0.5 except the tip strip: |dr| <= 7e-5 m (r0) / 4.8e-3 m (r2), |dz_plane| <= 4.4e-4 / 4.3e-3 m, |dx_down| <= 7.1e-3 / 7.4e-3 m (nodes 25-48). Offsets outside the 5 cm tolerance: the ROOT strip (node 0, r/R 0.03) +1.17 m and the TIP strip (node 49, r/R 1.0) -0.29 m (r0) / -0.28 m (r2) (ours at r = 120.68 / 120.06 m, AeroDyn 120.97 / 120.35 m): the CCBlade constructor moves the end strips
to 1 % / 99 % of the span (`.sources/build/ccblade/ccblade/ccblade.py:587-596`, "Enfore unique points at tip and hub"); inboard `x_down` offsets reach 0.064 m at r/R 0.15-0.3 (not outboard). Effect on the T31 gap of restoring both end points: r2 -0.4251 / -0.8418 pp (D -0.011 / +0.010), INVARIANT. So no hub-radius or +Z offset in the BEM comparison; the end-strip rule exists and is worth 0.01 pp.

### 6.2 Per-step table, gap thrust | power in pp (ours minus AeroDyn, flexible minus rigid; r2, r1 in the last column is the agreement check)
Base G3 (T31 twins WITH AeroDyn's reference sweep): r2 -0.4141 | -0.8515, r1 -0.4130 | -0.8415. Base G6 (sweep-free twins, S6): r2 -0.6356 | -1.1480, r1 -0.6330 | -1.1363.

| step | base | gap r2 | D r2 (vs base) | class (r2 / r1) |
|---|---|---|---|---|
| S0 end strips restored | G3 | -0.4251 \| -0.8418 | -0.011 \| +0.010 | INVARIANT / INVARIANT |
| S1 mirror (CCBlade's own frame: precone +4, tilt +6, precurve +prebend+flap) | G3 | -0.4141 \| -0.8515 | 0.000 \| 0.000 | INVARIANT (flexible-minus-rigid delta identical to every printed digit, thrust -11.173399 %, power -2.777427 % in both frames; tip x_az -2.5755 vs +2.5755 m, cone +4.918 vs -4.918 deg: the flip is real) |
| S2 cone = AeroDyn `precone + Curve` in wind and thrust weights | G3 | -0.4240 \| -0.8667 | -0.010 \| -0.015 | INVARIANT / INVARIANT (cone differences outboard <= 0.059 / 0.090 deg, their r2 - r0 change <= 0.031 deg; AeroDyn thrust with OUR cone: -10.758 -> -10.754 %) |
| S3 AeroDyn `a`, `a'` imposed | G3 | -0.2760 \| -0.3383 | +0.138 \| +0.513 | PARTIAL / PARTIAL |
| S5 reference sweep fed to ours, sign T42 proved physical | G3 | -0.6338 \| -1.5133 | -0.220 \| -0.662 | PARTIAL (worse) |
| S5 same, sign T31 fed (production `+BlSwpAC`) | G3 | -0.1949 \| -0.1834 | +0.219 \| +0.668 | REMOVED / REMOVED: a sign coincidence (wrong sense per T42, not reproduced by S6), not a mechanism |
| **S6 AeroDyn without its reference sweep (ours unchanged): the identical geometry** | G3 | **-0.6356 \| -1.1480** | -0.222 \| -0.296 | PARTIAL / PARTIAL |
| S7 cone override | G6 | -0.6455 \| -1.1632 | -0.010 \| -0.015 | INVARIANT / INVARIANT |
| S7 AeroDyn induction imposed | G6 | -0.4154 \| -0.3824 | +0.220 \| +0.766 | PARTIAL / PARTIAL |
| S8 NO induction in either code (AeroDyn `Wake_Mod 0`, ours `a = a' = 0`) | G6 | -0.5754 \| -0.7290 | +0.060 \| +0.419 | PARTIAL / PARTIAL (r1 -0.5885 \| -0.7406) |
| S8 same with AeroDyn's cone in ours | G6 | -0.5841 \| -0.7377 | | PARTIAL |
| **S9 AeroDyn's un-induced inflow transplanted into ours (production BEM, induction solved)** | G6 | **-0.2287 \| +0.1462** | **+0.407 \| +1.294** | PARTIAL / PARTIAL (thrust still 0.029 pp outside the band, power inside; r1 -0.2288 \| +0.1497) |

In MN / MW: G6 = -0.0158 MN, -0.182 MW; S9 moves it by +0.0101 MN, +0.205 MW (64 % of the thrust gap, 113 % of the power gap). Thrust by region (r2, ours - AeroDyn, pp): before S9 `-0.003 / -0.036 / -0.177 / -0.182 / -0.238` (r/R 0-0.25 ... 0.9-1), after `-0.002 / -0.011 / -0.038 / -0.039 / -0.140`: the remainder sits in 0.9-1.0 R (61 %).

### 6.3 What each step says
- **Frame (S1):** the x-mirror of the production frame does not change the flap-channel delta (0.0 pp, absolute loads also identical): not a mechanism, not a defect for the flap channel (it matters only for sweep, T42; S5 shows the sign puzzle).
- **Stations (S0):** same stations outboard; hub radius is built identically (3.97 + span); the end-strip rule is worth 0.01 pp.
- **Cone (H3c):** INVARIANT in both bases (-0.010 / -0.015 pp). AeroDyn's own `precone + Curve` equals the polyline cone to 0.06-0.09 deg and its r2 - r0 change to 0.03 deg. H3c is excluded as the mechanism by a number.
- **The T31 twins were not identical geometry (S5 / S6):** AeroDyn's blade file carries a reference sweep `BlSwpAC` -0.16 .. -0.20 m outboard (max |.| 0.435 m) that our BEM never receives (`engine.py` passes no `presweep`, `BladeAero.sweep` is read at `aerodynamics.py:184` and unused). With it removed from AeroDyn the identical-geometry gap is LARGER: -0.636 | -1.148 pp (the sweep hid 0.22 | 0.30 pp). The sign puzzle of S5 (the T42-physical sign worsens the match, the T31 sign "removes" it) is NOT decided here (T42's question).
- **Induction (H3d):** imposing AeroDyn's induction moves the identical-geometry gap by +0.220 | +0.766 pp (thrust -0.636 -> -0.415, power -1.148 -> -0.382) and carries about half of the AoA-change difference (median share 0.49, PARTIAL; eps -0.069 deg = induction -0.033 + inflow -0.034 + twist +0.001). The other half is the INFLOW, present before any induction.
- **No induction (S8):** the gap persists with no induction in either code: thrust -0.575, i.e. 90 % of G6 (D +0.060 INVARIANT-sized in thrust), power -0.729 (63 %). So the thrust gap is kinematics / polars / load integration, not the induction model; the induction MODEL difference is -0.061 | -0.419 pp (G6 - G8).
- **The kinematic difference (S8 / S9):** AeroDyn's un-induced axial velocity (exact time mean of `Vrel sin Phi`) departs from `U cos(tilt) cos(cone_reported)` by R = -0.018 / -0.038 / -0.062 m/s (r0) and +0.002 / +0.021 / +0.048 (r2) at r/R 0.50 / 0.75 / 0.98 (`dVy` <= 0.004 m/s). `R = k sin(cone)` with k = 0.19 / 0.28 / 0.37 m/s fits r0 and r2 to two digits (k / plane radius 0.0031 1/s); read as an effective cone it is 1.0-2.4 deg more upwind than the reported one. Ours equals the projection by construction.
  Feeding exactly this offset into ours (S9, no fit) removes 0.41 pp of thrust and 1.29 pp of power: the AeroDyn un-induced inflow difference is the dominant carrier of the identical-geometry gap. Its ORIGIN is not identified (not cone, not stations, not sweep, not UA / skew / AoA34, not the structural motion: BeamDyn TDyr of the twins <= 3 mm).
- **Left after S9:** thrust -0.229 pp (0.9-1.0 R carries -0.140), power +0.146 (overshoot). With identical inflow and no induction the thrust gap is still -0.324 pp (same polars / integration path questions: AeroDyn's polar interpolation, tip handling) — bounded, not isolated.

### 6.4 S4: the single AeroDyn option run
`Wake_Mod 1 -> 0` (S8): it separates inflow from induction (above). Not run (listed with cost, ~3 min each as every twin): `BEM_Mod 2` (polar projection; the rule's fallback), `TipLoss` / `HubLoss` False (0.9-1 R remainder), `AFTabMod` / polar interpolation (a deck-level change of the 50 tables), `TanInd` / `AIDrag` / `TIDrag` False, `DBEMT_Mod` (already 0). No search was opened.

## 7. Outcome in the pre-written terms
**Mechanism NOT isolated in the strict sense (no step REMOVED the gap on r2 and r1 with a physically consistent change); it is localised and every named candidate is bounded by a number:**
- excluded by number (|D| < B): UA, Skew_Mod, AoA34 (part 1), frame mirror (0.000 pp), stations / hub radius / end strips (0.011 pp), cone handling (0.010 | 0.015 pp);
- the T31 baseline itself was contaminated by a sweep input mismatch (0.22 | 0.30 pp, AeroDyn-only reference sweep, sign question open in T42): the identical-geometry gap is -0.636 | -1.148 pp (-0.0158 MN, -0.182 MW);
- the carrier is AeroDyn's un-induced axial inflow, a term `k(r) sin(cone)` of 0.04-0.11 m/s that CCBlade's geometry does not have: transplanting it moves the gap by +0.407 | +1.294 pp (thrust -0.229, power +0.146 left), whose origin in AeroDyn is open;
- the induction model difference proper is -0.06 | -0.42 pp (S8), the remaining no-induction thrust difference at identical inflow is -0.32 pp.
No tolerance changed; no acceptability statement.

## 8. NOT shown
- The origin of AeroDyn's un-induced axial inflow term (a lever-like `Omega y_eff sin(cone)` with y_eff = -0.0039 r is the form of the fit, not a mechanism): AeroDyn source (`AeroDyn.f90`, `SetInputsForBEMT`) was not read here; the twins have zero structural motion to 3 mm.
- Which sign of presweep reproduces AeroDyn's baseline-sweep response (T42 / S5 puzzle).
- Mesh convergence of any number here (N20 mean field, one mesh); mesh band absent.
- The part of the remainder (-0.229 | +0.146 after S9) at 0.9-1.0 R, the no-induction -0.32 pp thrust difference at identical inflow, and every AeroDyn option listed in 6.4 not run.
- The S3 / S7 reconstruction uses azimuth / time MEAN outputs (the swap identity is exact; the means are nonlinear in the inflow): the S8 / S9 numbers use exact AeroDyn time means and ours per-azimuth loads and do not depend on it.
- AeroDyn's flexible coupled run (UA 3, edge, structural velocity): not touched; the twins are rigid-structure.

## Scratch (mine, not removed)
`$SCRATCH/l5_twoway/t44/{ua0,ua3_rep,ua0_dp,skew0,aoa34f,nosweep,nosweep_wake0}`; `$SCRATCH/tmp/l5_t44/job-{11785414,11785419,11785574,11785582}`; `$SCRATCH/tmp/t44an/explore1-4.py` (exploration scripts, no data); `$SCRATCH/tmp/t44_jobid`.

---

# Part 3 (S18): origin of the AeroDyn un-induced axial inflow term R = k sin(cone)

## 9. Candidates and rule, written BEFORE any evaluation of this part

Known when written (nothing of this part evaluated): the measured term of section 6 (R = Vx0_AD - U cos(tilt) cos(cone_reported) = -0.018 / -0.038 / -0.062 m/s in r0 and +0.002 / +0.021 / +0.048 in r2 at nodes 24 / 36 / 48; `R = k sin(cone)`, k = 0.19 / 0.28 / 0.37 m/s); the parent's observation k / (r/R) = 0.38 / 0.373 / 0.378 (k ~ 0.0031 r, 0.39 % of Omega r); and the AeroDyn source read of section 10 (read before this section was
fixed: it names the channels but no number of this part was computed from them). Definitions: `c` = cone of the node = `precone + Curve` (deg, AeroDyn sign, negative upwind), tau = 6 deg, U = 10.59 m/s, Omega = 0.79168 rad/s, `r` = hub radius 3.97 + BlSpn, `y_sw` = BlSwpAC of the twin's blade file, chord offsets: the blade file has NO BlCenBn / BlCenBt columns (7 columns: BlSpn BlCrvAC BlSwpAC BlCrvAng BlTwist BlChord BlAFID, checked in `t31/r0/IEA-15-240-RWT_AeroDyn15_blade.dat`), so the AC is the node.

Measured quantity per node: `R_meas(j) = Vx0_j - U cos(tau) cos(c_j)` in m/s, with `Vx0_j` the exact time mean over the last revolution of `Vrel sin(Phi)` (twin with `Wake_Mod 0`, no induction; for the twins WITH induction `Vrel sin(Phi) - Vindx`). Candidates (explicit, no free coefficient; `R_pred` must be a number computed from deck quantities only):
- **F0** (CCBlade's geometric projection): `R = 0`.
- **F1** (sweep lever, `-Omega y sin c_u`, physical frame: y positive toward the TE, `c_u = -c` positive for a tip leaning upwind): `R = -Omega y_sw(r) sin(c_u(r))`; y_sw = BlSwpAC = 0 in the sweep-free twins (R = 0), -0.16 .. -0.20 m in the T31 twins.
- **F2 / F3** (second-order tilt terms of the cone-with-tilt azimuth average): `R = -U (1 - cos tau) sin(c)` (k = -0.0577 m/s) and `R = -U sin^2(tau) sin(c)` (k = -0.1158 m/s): r-independent by construction.
- **F4** (rotation of the node about the shaft, projected on AeroDyn's annulus x-axis, exact geometry): `R = -mean_psi [ x_hat(psi) . (Omega e_shaft x p(psi)) ]` with `p` = apex-to-node vector (hub radius along the cone axis + the node's (BlCrvAC, BlSwpAC, BlSpn) in the root frame, cone `precone`, tilt tau) and `x_hat` = the annulus normal built with the node's cant `Curve` (`AeroDyn.f90:3839-3893`); this covers every lever-arm form (hub offset, curvature, sweep, tilt coupling) at once.
- **F5** (pitch-axis / AC chord offset lever): `R = -Omega y_ac sin(c)` with y_ac the chordwise AC offset: no column in the blade file, so `y_ac = 0`, `R = 0` (stated so it is not left implicit).
- **F6** (definition of the channel, tested by identity, not by a prediction): `Vx0 = VDisx - STVx` of the annulus frame (`AeroDyn.f90:3604-3607`, `3590-3609`); AeroDyn outputs `VDisx`, `STVx` (new channels, below) give `R = [mean(VDisx) - U cos(tau) cos(c)] - mean(STVx)`: which of the two carries `R` is the discriminating measurement, and the carrier is then compared with F1-F5.
**Rule (fixed now).** A candidate is the ORIGIN if `|R_pred - R_meas| <= TOL_R = 3e-4 m/s` at EVERY node with r/R >= 0.3 of r0 and r2 (sweep-free twins; the sweep twins of T31 as the sweep check for F1), with no free coefficient; the candidate with the smallest maximum residual is reported with the per-node residual either way.
**Precision.** `OutFmt ES14.6E3` = 7 significant digits (1e-6 relative, ~1e-5 m/s at 10 m/s); the binary is single precision (per-sample ~6e-7 m/s, averaged over 794 samples); the read window is 794 samples = 7.94 s against a revolution of 7.9365 s, so the time mean of a 1P signal of amplitude 0.18 m/s (ptp of Vx over the azimuth, section 6) is biased by up to 0.18 x 4.4e-4 = 8e-5 m/s: the stored outputs fix R to about 1e-4 m/s; TOL_R = 3e-4 m/s is that with a factor 3.
**Twins (c).** At most three, S6 settings (sweep-free blade file, UA 3, T31 binary, 60 s), one switch each beyond S6: (T-a) r0 and (T-b) r2 with the nodal channels `VUndx VUndy VDisx VDisy VDisz STVx STVy STVz` added to the nodal OutList (outputs only: the physics is unchanged, V2-type check: the means of every existing channel equal the S6 twin's to 1e-6 relative);
(T-c) r2 with the extra channels and `ShftTilt 0` (a tilt-0 twin: F2 / F3 / any tilt-related carrier vanish or not). Outcomes (e.g. `R` at tilt 0 against `R` at tilt -6) are read with the same rule.
**Outcome terms.** (i) a term our BEM physically lacks (model difference: named, with its S9-sized thrust / power effect +0.407 | +1.294 pp); (ii) a definition / frame artefact of the comparison (then the identical-geometry gap is recomputed without it); (iii) a defect on our side (`file:line`, not fixed); or NOT identified with each candidate's residual.

## 10. Source side by side (read before section 9 was fixed; line numbers verified again at the end)

AeroDyn v5.0.0, `/scratch/leahk/eduardo.donestevez/build/openfast-v5.0.0/modules/aerodyn/src/` (the tree the dp build was configured from; the twins ran the single-precision conda build of the same release), CCBlade `.sources/build/ccblade/ccblade/src/bem.f90`.

| step | AeroDyn | CCBlade |
|---|---|---|
| inflow in the global frame | `SetDisturbedInflow`: `DisturbedInflow = RotInflow%Blade(k)%InflowVel` (`AeroDyn.f90:3191`; the `Skew_Mod_Orthogonal` projection `3200` is not active, `Skew_Mod 1`) | `Vwind_x = V ((cy st ca + sy sa) sc + cy ct cc)`, `Vwind_y = V (cy st sa - sy ca)` (`bem.f90:263-264`) |
| velocity of the node | `tmp = DisturbedInflow - BladeMotion%TranslationVel` (`AeroDyn.f90:3604`): ALL THREE components of the structural-mesh node velocity (`TranslationVel`, rigid rotation `Omega x p` in the steady twins; initial value `AeroDyn.f90:1363`) | `Vrot_x = -Omega y_az sin(cone)`, `Vrot_y = Omega z_az` (`bem.f90:272-273`): the rotation velocity is built IN the blade-aligned frame, exactly along `y` (plus the sweep lever), by construction orthogonal to the normal `x_hat` and with no component along the blade axis |
| local frame | `orientationAnnulus = Ry(cant) . orientation_nopitch` (`AeroDyn.f90:3889`), `orientation_nopitch` = root orientation without pitch times the hub orientation (`3865-3870`), `cant` = `theta(2)` of the node orientation (`3881-3883`; output `Curve`, `AeroDyn_IO.f90:273`); built from the MESH ORIENTATIONS | `defineCurvature`: `cone` from the polyline `atan2(-dx_az, dz_az)` (`bem.f90:187-195`); built from the same geometry as `Vrot` |
| normal / tangential components | `Vx = tmp . orientationAnnulus(1,:)`, `Vy = tmp . orientationAnnulus(2,:)` (`3607-3608`); `Phi = atan2(Vx cos(cant)(1-a), Vy(1+a'))` with `cant = 0` here (`BEMT.f90:81`); `Vrel = |(Vx(1-a), Vy(1+a'))|` (`BEMTUncoupled.f90:126-129`, output `BEMT.f90:1339`) | `Vx`, `Vy` as above (`bem.f90:277-278`) |
| output channels read | `Vrel`, `Phi`, `Vindx` (nodal OutList, `AeroDyn_AllBldNdOuts_IO.f90`); new in part 3: `VDisx = orientationAnnulus . DisturbedInflow` (`AeroDyn_IO.f90:264`), `STVx/y/z = orientationAnnulus . TranslationVel` (`:269`) | n/a |

Term AeroDyn has and CCBlade lacks: the projection of the FULL node velocity on a frame that is built from the mesh ORIENTATIONS (`AeroDyn.f90:3604-3607`, `3889`) instead of from the node geometry that carries the velocity: any rotation between the orientation frame and the position / velocity of the node appears as a velocity component along the blade axis and, through the cone, along `x_hat`.

## 11. Results of part 3

Twins (S6 settings, sweep-free blade file, UA 3, T31 binary, 60 s, last revolution; only added outputs, and in (T-c) `ShftTilt 0.0`): job **11785591** (`sequana_cpu_dev`, `--ntasks=3`, 2:43, COMPLETED 0:0): (T-a) `nosweep_ch/r0`, (T-b) `nosweep_ch/r2` (extra channels `VUndx VUndy VDisx VDisy VDisz STVx STVy STVz`), (T-c) `nosweep_ch_tilt0/r2` (those channels and the shaft tilt 0). Validity: V1 true for the three (outputs only: the original file equals the new one minus the channel names; ElastoDyn differs in the one `ShftTilt` line); thrust and power means of T-a / T-b equal the S6 twins' to 0.0 (printed precision); steady (std <= 0.0087 %).
`tools/l5tw_t44_steady_twin.py part3` -> `part3.json`.

**Where the term sits (channel identities, T-a / T-b / T-c, max over 50 nodes).** `VDisx = U cos(tau) cos(c)` to 7.5e-5 / 6.5e-5 / 4.7e-6 m/s (the disturbed inflow IS CCBlade's projection, the inflow is not the carrier); `Vx0 = VDisx - STVx` to 6.4e-7 / 6.8e-7 / 5.1e-6; `R = -STVx` to 7.5e-5 / 6.5e-5 / 1.9e-6.
So **R is the structural-velocity part of AeroDyn's relative velocity along the annulus normal: `STVx`** (r0: +0.0184 / +0.0379 / +0.0617 m/s at r/R 0.51 / 0.74 / 0.98; r2: -0.0022 / -0.0208 / -0.0481), identical at tilt 0 and tilt -6 (r2: 0.0022 / 0.0208 / 0.0481 both): NOT a tilt term. The node velocity has the components `STVy` = -48.39 / -70.95 / -93.45 m/s (= -Omega z_plane, the tangential speed) and a RADIAL one `STVz` = +0.190 / +0.277 / +0.363 m/s (r0; r2 0.191 / 0.280 / 0.367, tilt 0 the same): `STVz / -STVy` = 0.00393 / 0.00390 / 0.00389 = a constant angle of 0.2235 deg between the node velocity and the annulus frame, and `R = STVz tan(c)` (identity of the projection, 0.0616 against 0.0617 at the tip).

**Candidates against the rule of section 9** (max |R_pred - R_meas| over the nodes with r/R >= 0.3, n = 36; `TOL_R` = 3e-4 m/s), T-a r0 / T-b r2 / T-c r2 tilt 0:
| candidate | r0 | r2 | r2, tilt 0 | pass |
|---|---|---|---|---|
| F0 geometric projection (CCBlade) | 6.4e-2 | 4.9e-2 | 4.9e-2 | no (R_meas itself) |
| F1 sweep lever (y_sw = 0) / F4 exact `Omega x p` projection / F5 AC chord offset (no column) | 6.4e-2 | 4.9e-2 | 4.9e-2 | no: they predict 0 for an in-plane, sweep-free node (F4 numerically 0 to 1e-12) |
| F2 `-U (1 - cos tau) sin c` | 7.4e-2 | 5.6e-2 | 4.9e-2 | no (wrong sign, r-independent, absent at tilt 0) |
| F3 `-U sin^2 tau sin c` | 8.3e-2 | 6.4e-2 | 4.9e-2 | no |
| F6 channel identities | see above | | | holds, locates the carrier in `STVx` |
| F7 (post-hoc) `eps Omega z tan c`, eps = Omega DT/2 | 1.09e-3 | 5.6e-4 | 6.3e-4 | no |
| **F8 (post-hoc) `eps Omega z_plane sin c`, eps = Omega DT / 2 = 0.003958 rad, DT 0.01 s from `run.fst`** | **1.5e-4** | **1.3e-4** | **1.9e-4** | **yes (<= TOL_R)** |
F7 and F8 were formed AFTER the channel decomposition (the radial `STVz` and its constant angle 0.2235 deg against Omega DT / 2 = 0.2268 deg: the ratio is 0.982 / 0.990 / 1.001 (min / median / max, r/R >= 0.3, r0), 0.987 / 0.997 / 1.003 (r2 and tilt 0)); they are not in the list of section 9 and are labelled post-hoc; F8 has no free coefficient (Omega, DT, plane radius and cone from the deck) and is the lever `-Omega y sin(c_u)` of a tangential offset `y = +eps z_plane` (a rotation of the annulus frame about the shaft by half a time step against the node velocity; F7 differs from F8 by `1 / cos c`, 1.5 % at the tip).
**What is NOT shown: that eps is the half-step lag.** The constant 0.2235 deg equals Omega DT / 2 to 1.8 % at the worst node and to 0.3 % in the median; every OpenFAST twin of this study has DT = 0.01 s (120 decks checked), so no run varies DT. The decisive twin (not run: three twins is the cap of this step) is the same r2 sweep-free twin with `DT 0.005` (one switch): F8 predicts `eps` halved (0.001979 rad), `STVz` = 0.095 / 0.139 / 0.182 m/s and `R` halved (0.0011 / 0.0105 / 0.0242 m/s); R would not move if the origin were geometric. Cost 3 min (SLURM dev).

**Outcome (pre-written terms).** The carrier is identified to the precision of the stored outputs (F8 passes the numeric rule at every node r/R >= 0.3 of the three twins, F0-F5 do not) as **(ii) a frame / discretisation artefact of the OpenFAST reference run, not a physical term and not a defect of our BEM**: in AeroDyn the relative velocity is the full node translational velocity projected on a frame built from the mesh orientations (`AeroDyn.f90:3604-3607`, `3889`), and in these `DT = 0.01` OpenFAST runs that frame is rotated about the shaft by about Omega DT / 2 against the velocity, which turns `Omega z_plane` into a spurious axial component `eps Omega z_plane sin(c)`. CCBlade builds `Vrot` in the blade-aligned frame (`bem.f90:272-273`) and cannot have it. It is absent from a converged (DT -> 0) AeroDyn by this reading; the reading rests on the post-hoc F8 and on one `DT` value, and the DT twin above is what would turn it from "identified to the stored precision" into "shown".
**The identical-geometry gap without it.** The S9 transplant added exactly this term to ours (offsets `dVx`, `dVy` of AeroDyn minus ours), so ours-with-term minus AeroDyn-with-term is the gap with the artefact on BOTH sides, which equals ours minus an artefact-free AeroDyn if the two codes respond equally to an inflow offset (their `dNp / dAoA` agree to 0.1-0.6 %, T31; an assumption, the artefact-free AeroDyn run is the DT twin): r2 **-0.229 | +0.146 pp** (-0.0057 MN, +0.0231 MW), r1 -0.229 | +0.150. Against B = 0.2 pp: thrust -0.229 is 0.029 pp outside, power +0.146 inside (it overshoots from -1.148). The T31 headline (-0.414 | -0.851) contained three artefacts / inputs: the AeroDyn reference sweep (+0.222 | +0.296 pp hidden, section 6), the half-step frame term (-0.407 | -1.294 pp, this section) and a remainder.
**T44 bottom line restated.** r2 (r1 as check), thrust | power, pp of our rigid: T31 -0.414 | -0.851 (outside B both) -> identical geometry -0.636 | -1.148 -> without the AeroDyn inflow artefact -0.229 | +0.146: thrust still just outside B (0.029 pp; the remaining -0.32 pp no-induction thrust difference at identical inflow and the 0.9-1.0 R region carrying -0.140 of it are unexplained, polar / tip handling candidates unrun), power inside B.

## 12. NOT shown (part 3)
- That eps = Omega DT / 2 (the DT 0.005 twin); that an artefact-free AeroDyn gives the S9 gap (it is the same twin).
- Why AeroDyn's orientation and velocity are half a step apart in these runs (the coupling / interpolation order of the OpenFAST time loop, `InterpOrder 2`, `ModCoupling 3`, was not read: only AeroDyn's module was).
- The T3 / T5d flexible reference runs carry the same term by the same mechanism (DT 0.01): nothing here quantifies it for the coupled run.
- The thrust remainder -0.229 pp and its 0.9-1.0 R location; mesh convergence (N20, one mesh); the F7 / F8 forms are post-hoc.
- Scratch (mine): `$SCRATCH/l5_twoway/t44/{nosweep_ch,nosweep_ch_tilt0}`, `$SCRATCH/tmp/l5_t44/job-11785591`, `$SCRATCH/tmp/t44an/explore5-6.py`.

---

# Part 4 (S18): is the term, and the OpenFAST reference, a property of the time step?

## 13. Rules, written BEFORE any run of this part

Known when written: part 3 (section 11: F8 passes the numeric rule at DT 0.01; eps = Omega DT / 2 is not shown because every deck has DT 0.01); the identity of the references (below); the run times of the T3 references (`t3/{rigid,flex}/run.log`: 1.5 / 2.1 simulation CPU minutes for 60 s at DT 0.01, binary OpenFAST-v5.0.0 single precision GCC 15.3.0 built Sep 19 2026 = `conda-envs/openfast/bin/openfast`, the one of the T31 / T44 twins). Nothing of part 4 computed.

**The references (identified).** The OpenFAST references of the L5 verdict rows (T5 report / T5f / T22 / T23, `logs/l5_twoway/t24/tight60_false_report.md`, "vs OpenFAST SONATA (flexible, last revolution to 60 s)") are the T3 runs `$SCRATCH/l5_twoway/t3/flex` (SONATA BeamDyn, flexible) and `$SCRATCH/l5_twoway/t3/rigid` (the same blade with the BeamDyn stiffness x 1000), generated by `tools/l5tw_t3_run.py` from the L9 decks (UA_Mod 3, DBEMT 0, tower / wake off, 10.59 m/s, 7.56 rpm, tilt -6, precone -4, DT 0.01, 60 s, `ModCoupling 3`, `InterpOrder 2`, `NumCrctn 0`, no ServoDyn, no gravity); reads: `RtAeroPwr`, `RtAeroFxh`, `RtAeroMxh`, `B1TipTDxr` (tip flap), `B1TipTDyr` (tip edge), last whole revolution (7.9365 s) ending at 60 s (`tools/l5tw_t3_run.py`, `l5tw_t5_core.rev_mask`); twist at r/R 0.6 / 0.8 / 0.95 = `B1N###_RDzr` (Wiener-Milenkovic -> angle `4 atan(c/4)`) interpolated at `z = x R - 3.97` on the BeamDyn quadrature stations (`tools/l5tw_t5d_defs.py:of_means`, `:144`). (The stock-deck pair "DECK" is a second reference of the T3 table; not re-run.)

**Time-step switch (one change in meaning).** In every re-run only `DT` of `run.fst` changes. Modules with a time step tied to DT: BeamDyn `DTBeam "DEFAULT"` (= the glue DT, `BeamDyn.dat:10` of every deck: so it follows, by its own default); `DT_Out "default"` (= DT: the sample interval follows); ElastoDyn, AeroDyn, InflowWind have none. Not changed: `ModCoupling 3`, `InterpOrder 2`, `NumCrctn 0`, `RhoInf`, `ConvTol`, `MaxConvIter`, `DT_UJac`. The T3 decks print `OutFmt ES10.3E2` (4 significant digits); every new run of the references uses `ES14.6E3` (as the T31 twins), which is an output-precision change and adds one control run per reference at DT 0.01 with the new format (it also tests that the 4-digit stored means are reproduced).
Run directories `$SCRATCH/l5_twoway/t44/<variant>/<case>/` (the T3 decks copied byte-identical, `../common` resolved by a symlink `common -> t3/common`); runs through SLURM dev, `--ntasks=N` only, TMPDIR under `$SCRATCH/tmp/l5_t44`.

**A. Twins at DT 0.005 and 0.0025** (variants `nosweep_ch_dt005`, `nosweep_ch_dt0025`; r0, r1, r2; the part-3 channel twins of section 11 with only `DT` changed). Rule: **F8 is the origin if, at every node with r/R >= 0.3 of r0 and r2, (i) `|R(DT) - (DT / 0.01) R(0.01)| <= 3e-4 m/s` and (ii) `|STVz(DT) (0.01 / DT) / STVz(0.01) - 1| <= 2 %`** (ratios 0.5 and 0.25). Precision derived from the output format: 7 significant digits (`ES14.6E3`), single-precision solver, window bias of the 1P time mean `amplitude (0.18 m/s) x (n DT - 7.9365)/7.9365` <= 8e-5 m/s at every DT (n = sample count in the window), so each R is known to ~1e-4 m/s and a difference of two to ~1.4e-4: the 3e-4 m/s of (i) is that with a factor 2; `STVz` is a steady quantity known to 1e-5 relative: the 2 % of (ii) allows for terms of higher order in DT, and still separates `proportional to DT` (ratio 1) from `independent of DT` (ratio 2 or 4) and from `proportional to DT^2` (ratio 0.5 / 0.25). Also (iii) F8 itself, `R_pred = (Omega DT / 2) Omega z_plane sin c`, passes the part-3 rule (<= 3e-4 m/s) at each DT.
Means vs DT: AeroDyn thrust / power / torque of r0, r1, r2, flexible-minus-rigid-style deltas (r1 - r0, r2 - r0, in % of the same-DT r0), Richardson trend: observed order `p = log2((q(0.01) - q(0.005)) / (q(0.005) - q(0.0025)))` and the extrapolation to DT -> 0, `q0 = q(0.0025) - (q(0.005) - q(0.0025)) / (2^p - 1)` (first order, p = 1, when the increments do not support another order). The measured gap = ours (the stored T31 BEM deltas of the same geometry, sweep-free, ours unchanged: r2 -11.1734 | -2.7774 %, r1 -11.898 | -3.208 %) minus the AeroDyn delta at DT -> 0; it replaces the S9 transplant estimate (r2 -0.229 | +0.146 pp); classes as section 2 against B = 0.2 pp.

**B. Origin of the half-step lag (source reading, no run).** Read `build/openfast-v5.0.0/modules/openfast-library/src/FAST_Solver.f90`, `FAST_Subs.f90`, `AeroDyn.f90` (`AD_InputSolve`-side), `ElastoDyn.f90` / `BeamDyn.f90` output mesh construction for: which time (t, t + DT/2, t + DT) the blade orientation and the TranslationVel in `u%BladeMotion` are taken at; whether the extrapolation / interpolation (`InterpOrder 2`, `ModCoupling 3` tight coupling with `NumCrctn 0`) can put them half a step apart; and whether the property belongs to the rigid ElastoDyn output, to the T31 twins' set-up, or to every OpenFAST run. File:line quoted; if not settled: "not identified" with what was read. The DT dependence of A is the test of any reading.

**C. The references against DT.** Re-run `t3/flex` and `t3/rigid` (variants `ref_dt010` control, `ref_dt005`, `ref_dt0025`; same decks, same binary). Reads (the report's): mean thrust, torque / power (`RtAeroFxh`, `RtAeroMxh`, `RtAeroPwr`), flexible-minus-rigid deltas (% of the rigid, same DT), tip flap, tip edge (`B1TipTDxr`, `B1TipTDyr`), twist `RDzr` at 0.6 / 0.8 / 0.95 R, the tip WM rotation; drift last vs previous revolution and the relative std as the health reads (as T3). Rule (fixed now): a reference quantity is **time-step converged at DT 0.01** if `|q(0.0025) - q(0.01)|` is below the scale already used for it: **0.2 pp for the flexible-minus-rigid deltas, 1 % (of the DT 0.01 value) for every other quantity** (means, tip flap / edge, twist rows, the S6 type); otherwise **NOT converged at 0.01**, and the L5 row that uses it is flagged "reference to be re-baselined" with the size of the move (`q(0.0025) - q(0.01)` and in % / pp), the DT -> 0 value (Richardson as above), and the row's verdict recomputed against it (ours: the stored run 11780239 numbers of `tight60_false_report`: thrust -10.157 %, power -2.735 %, tip flap +14.191 m, tip edge -1.435 m, production twist -0.379 / -2.144 / -4.270 deg, means 15.3978 MW / 2.2361 MN / 19.4495 MN m; nothing re-baselined by me). If `|q(0.0025) - q(0.005)|` is still above the scale: **NOT converged at 0.0025 either**. If a smaller DT makes BeamDyn / the coupling fail or changes more than the time step, that is reported as the result with the log excerpt. Nothing of the T6 draft or of any other task's product is edited: the table is in this README and in `dt_*.json`.

## 14. A: the twins against DT (results; `dt_twins.json`, `dtscan`)

Runs: job 11785623 (`sequana_cpu_dev`, `--ntasks=6`, 10:57, COMPLETED): `nosweep_ch_dt005` and `nosweep_ch_dt0025`, r0 / r1 / r2, `run.fst` differs from the part-3 twin in the `DT` line only (V1 true; BeamDyn `DTBeam "DEFAULT"` and `DT_Out "default"` follow DT, nothing else touched). Steady at every DT (std <= 0.0087 %, last-vs-previous revolution drift <= 0.0002 %).

| rule (section 13 A), nodes r/R >= 0.3 | r0 DT 0.005 | r0 DT 0.0025 | r2 DT 0.005 | r2 DT 0.0025 | limit |
|---|---|---|---|---|---|
| (i) max abs(R(DT) - DT/0.01 R(0.01)) [m/s] | 7.9e-5 | 1.7e-4 | 6.3e-5 | 1.4e-4 | 3e-4 |
| (ii) max abs(STVz(DT) (0.01/DT) / STVz(0.01) - 1) | 0.36 % | 1.09 % | 0.39 % | 1.18 % | 2 % |
| (iii) F8 residual `(Omega DT/2) Omega z sin c` vs R [m/s] | 1.6e-4 | 2.1e-4 | 1.3e-4 | 1.7e-4 | 3e-4 |
All twelve checks pass. At r/R 0.51 / 0.74 / 0.98: r0 R = -0.0184 / -0.0379 / -0.0618 (DT 0.01), -0.0092 / -0.0189 / -0.0308 (0.005), -0.0046 / -0.0094 / -0.0153 (0.0025); STVz = 0.190 / 0.277 / 0.363 -> 0.095 / 0.138 / 0.181 -> 0.047 / 0.069 / 0.090 m/s; r2 R = 0.0022 / 0.0209 / 0.0482 -> 0.0011 / 0.0104 / 0.0240 -> 0.0005 / 0.0052 / 0.0119.
**F8 is the origin by the pre-written rule: the term is proportional to DT (ratios 0.5 and 0.25 within the stored precision), in r0 and r2. It is a time-step artefact of the OpenFAST run, removed in the limit DT -> 0.** (F8 and the rule's candidate were post-hoc in form; the DT scaling, the discriminating test, was fixed before the runs.)

AeroDyn rigid twin and deltas against DT (sweep-free twins, `RtAero*`, window mean of the last whole revolution), observed order and DT -> 0 (`richardson`):
| quantity | DT 0.01 | 0.005 | 0.0025 | order p | DT -> 0 |
|---|---|---|---|---|---|
| r0 thrust MN | 2.470746 | 2.474666 | 2.476627 | 1.00 | 2.478589 (+0.32 %) |
| r0 power MW | 15.698985 | 15.772488 | 15.809328 | 1.00 | 15.846349 (+0.94 %) |
| r2 thrust delta % | -10.5378 | -10.7514 | -10.8578 | 1.005 | -10.9636 |
| r2 power delta % | -1.6295 | -2.2963 | -2.6274 | 1.01 | -2.9542 |
| r1 thrust / power delta % | -11.2652 / -2.0714 | -11.4773 / -2.7340 | -11.5830 / -3.0630 | 1.005 / 1.01 | -11.6879 / -3.3874 |
**Measured gap of our BEM (ours - AeroDyn, flexible-minus-rigid deltas, identical geometry, thrust | power pp)**, ours = the stored T31 deltas r2 -11.1734 | -2.7774 %, r1 -11.8982 | -3.2078 %:
| | DT 0.01 | 0.005 | 0.0025 | DT -> 0 (observed order) | DT -> 0 (first order) |
|---|---|---|---|---|---|
| r2 | -0.6356 \| -1.1480 | -0.4220 \| -0.4811 | -0.3156 \| -0.1500 | **-0.2098 \| +0.1767** | -0.2091 \| +0.1812 |
| r1 | -0.6330 \| -1.1363 | -0.4208 \| -0.4737 | -0.3152 \| -0.1447 | -0.2102 \| +0.1797 | -0.2095 \| +0.1843 |
Against the S9 transplant estimate (r2 -0.229 | +0.146) the measured number differs by 0.019 | 0.031 pp. Class by section 2 against G6 (DT 0.01): PARTIAL / PARTIAL (D +0.426 | +1.325 pp = 67 % of the thrust gap and 115 % of the power gap are the time step); in MN / MW the DT -> 0 gap is -0.0052 MN, +0.0280 MW. Against B = 0.2 pp: thrust 0.010 pp outside, power inside.

## 15. B: why the orientation and the velocity are half a step apart: NOT IDENTIFIED (what was read)

Read (`/scratch/leahk/eduardo.donestevez/build/openfast-v5.0.0/modules/`): `openfast-library/src/FAST_Solver.f90:86-87` (`AlphaM = (2 RhoInf - 1)/(RhoInf + 1)`, `AlphaF = RhoInf/(RhoInf + 1)`: both 1/2 for the decks' `RhoInf 1.0`), `:1262-1295` (the tight-coupling step: ElastoDyn's azimuth is advanced explicitly to the end of the step, `ED_UpdateAzimuth(...,ModData%DT)` at `:1276`, `elastodyn/src/ElastoDyn.f90:547-553` `QT(DOF_GeAz) += DT QDT`; BeamDyn's states are re-referenced to the root-motion frame with `BD_UpdateGlobalRef(Turbine%BD%Input(INPUT_CURR,...), ..., STATE_PRED, ...)` at `:1285-1288`), `:1340-1379` (inputs are solved and outputs computed at `t_global_next` with `STATE_PRED`),
`beamdyn/src/BeamDyn.f90:57-63` (`ChangeRefFrame`: "all the states in BeamDyn follow the moving BladeRootMotion mesh ... changing the states after an UpdateStates call"), `:6855-6888` (`BD_UpdateGlobalRef`: "move the state information ... from the previous reference frame at time T to the new reference frame at T+dt"), `:2164-2171` and `:2202` (`BD_CalcOutput`: the root node of the output state comes from the CURRENT root-motion input, the blade mesh is then built by `Set_BldMotion_Mesh` with `OtherState%GlbPos / GlbRot`, the frame stored by the last `BD_UpdateGlobalRef`), and the AeroDyn side (`AeroDyn.f90:3604-3607`, `3865-3889`: velocity from `BladeMotion%TranslationVel`, annulus frame from `BladeRootMotion` and `HubMotion` orientations).
What this shows: the frame of AeroDyn's projection (root and hub orientation, ElastoDyn's azimuth at the new time) and the node velocity (BeamDyn, expressed through a reference frame that `BD_UpdateGlobalRef` updates from the root-motion input present at the time of the call) come from different modules and different time levels of the tight-coupling step, with `AlphaF = AlphaM = 1/2`; that is the locus where a half-step relative rotation of Omega DT / 2 can arise, and A shows that it is proportional to DT. What was NOT settled: which input time (`t_n` or `t_{n+1}`) `INPUT_CURR` holds at `:1285`, and which stage produces exactly the factor 1/2; so I cannot say whether it is a property of every OpenFAST run, of every run with BeamDyn blades in tight coupling (T3, T5d and the twins all are: `CompElast 2`, `ModCoupling 3`), or of ElastoDyn's rigid output (no ElastoDyn-only blade run was made: it would answer it, 1.5 min).
Two cheap discriminating runs, not made (outside the runs authorised): (a) the same twin with `RhoInf 0.5` (AlphaF = 1/3): the lag would change from Omega DT / 2 if the factor is `AlphaF`-driven; (b) `CompElast 1` (ElastoDyn blades, rigid): the term would vanish if it comes from the BeamDyn reference-frame hand-off.

## 16. C: the L5 references against DT (`dt_refs.json`, `refscan`; job 11785713 reads)

References identified (section 13): `t3/flex` and `t3/rigid` (SONATA BeamDyn), DT 0.01, ModCoupling 3, binary OpenFAST-v5.0.0 single precision GCC 15.3.0 (the conda build, as every twin); they carry the term by the same glue (same `run.fst` settings as the twins) and by trend: the coupled flex-minus-rigid deltas move -0.39 pp (thrust) and -1.25 pp (power) from DT 0.01 to DT -> 0, the twin -0.43 and -1.33. (The T3 runs have no `STV` channels: the term is not read there, it is inferred from the trend and from the identical glue; stated, not measured.)
Runs: 11785673 / 11785681 (DT 0.0025 flex / rigid, 11:46 / 10:08), 11785687 / 11785702 (DT 0.005, 5:43 / 5:12), 11785709 / 11785711 (DT 0.01 control with `OutFmt ES14.6E3`, 2:57 / 2:41), each `--ntasks=1` on `sequana_cpu_dev`, COMPLETED 0:0 (a first attempt with six runs in one job, 11785643, was cancelled at 4 min: contention made the 0.0025 flex run exceed the 19 min limit; a bigmem attempt, 11785652-4, never started and was cancelled). No instability, no change other than the time step: BeamDyn and the coupling ran at DT 0.0025. The control reproduces the 4-digit T3 means to 1.8e-4 relative.
| quantity | DT 0.01 | 0.005 | 0.0025 | DT -> 0 (p) | move 0.01 -> 0.0025 | verdict (scale) |
|---|---|---|---|---|---|---|
| flex power MW | 15.3110 | 15.2826 | 15.2686 | 15.2550 (1.02) | -0.28 % | converged at 0.01 (1 %) |
| rigid power MW | 15.7372 | 15.8107 | 15.8475 | 15.8846 (1.00) | +0.70 % | converged at 0.01 (1 %) |
| flex thrust MN | 2.18425 | 2.18284 | 2.18214 | 2.18147 | -0.10 % | converged |
| rigid thrust MN | 2.47595 | 2.47986 | 2.48182 | 2.48378 | +0.24 % | converged |
| flex torque MN m | 19.3398 | 19.3040 | 19.2863 | 19.2691 | -0.28 % | converged |
| rigid torque MN m | 19.8782 | 19.9710 | 20.0175 | 20.0644 | +0.70 % | converged |
| tip flap (flex) m | 15.0352 | 15.0169 | 15.0078 | 14.9987 | -0.18 % | converged |
| tip edge (flex) m | -1.5665 | -1.5633 | -1.5617 | -1.5601 | +0.30 % | converged |
| twist 0.6 / 0.8 / 0.95 R (flex) deg | -0.9086 / -2.4085 / -3.6716 | -0.9083 / -2.4078 / -3.6711 | -0.9082 / -2.4075 / -3.6709 | -0.9081 / -2.4071 / -3.6706 | +0.05 / +0.04 / +0.02 % | converged |
| tip rotation (flex) deg | -3.9947 | -3.9941 | -3.9938 | -3.9936 | +0.02 % | converged |
| **flex - rigid power delta %** | **-2.7086** | -3.3400 | -3.6530 | **-3.9607 (1.01)** | **-0.944 pp** | **NOT converged at 0.01; NOT converged at 0.0025 either** (last halving -0.313 pp; scale 0.2 pp) |
| **flex - rigid thrust delta %** | **-11.7815** | -11.9774 | -12.0748 | **-12.1710 (1.01)** | **-0.293 pp** | **NOT converged at 0.01** (settled to 0.097 pp by 0.0025) |
| flex - rigid torque delta % | -2.7086 | -3.3400 | -3.6530 | -3.9608 | -0.944 pp | as power |
(The single quantities pass the 1 % scale, but the rigid ones rise and the flexible ones fall with DT, so their DIFFERENCE moves by more than 0.2 pp: the converged-at-0.01 reading of a mean does not carry over to a delta. Health: last-vs-previous drift <= 0.16 % (tip edge), relative std as T3 (tip flap 1.3 %, edge 2.9 % are the 1P / 2P oscillation of the flexible blade).)
**Rows re-read with the DT -> 0 reference (nothing re-baselined by me; ours = run 11780239):**
| L5 row | against OpenFAST at DT 0.01 | against DT -> 0 | flag |
|---|---|---|---|
| flex-minus-rigid thrust delta (ours -10.157 %) | gap +1.625 pp RED | **+2.014 pp** RED | reference to be re-baselined: +0.39 pp |
| flex-minus-rigid power delta (ours -2.735 %) | gap -0.026 pp (agreement, PASS) | **+1.226 pp** (outside the 0.2 pp scale) | **reference to be re-baselined: the power agreement is a time-step cancellation; -1.25 pp** |
| flex power / thrust / torque, vs OpenFAST flex | +0.57 / +2.37 / +0.57 % PASS | +0.94 / +2.50 / +0.94 % PASS | converged by the 1 % scale; row unchanged |
| our rigid vs OpenFAST rigid power / thrust (ours 15.8307 MW, 2.48896 MN) | +0.58 / +0.52 % | -0.34 / +0.21 % | OpenFAST rigid moves +0.94 % / +0.32 %, flagged |
| tip flap (ours 14.191 m) | -5.62 % RED | -5.39 % RED | converged (0.18 %), verdict unchanged |
| tip edge (ours -1.4345 m) | -8.43 % RED | -8.05 % RED | converged (0.3 %), verdict unchanged |
| twist production read 0.6 / 0.8 / 0.95 R (ours -0.379 / -2.144 / -4.270) | -58.3 / -11.0 / +16.3 % RED | -58.3 / -10.9 / +16.3 % RED | converged, verdicts unchanged |

## 17. D: bottom line
- **Is the aero-model gap of T31 / T44 a property of the OpenFAST time step? Yes, to the extent measured.** At identical geometry (sweep-free) the thrust | power gap of our BEM to the AeroDyn twin is -0.636 | -1.148 pp at DT 0.01 and -0.210 | +0.177 pp at DT -> 0 (first-order trend, observed order 1.00): 67 % of the thrust gap and all of the power gap are the time step. The spurious axial inflow R is proportional to DT (all rule checks pass), so it is not a model difference of the fluid, and our BEM is not at fault for it. What stays: thrust -0.21 pp (0.01 pp outside B = 0.2), power +0.18 pp (inside).
- **The OpenFAST coupled references are NOT time-step converged at DT 0.01 for the flex-minus-rigid deltas** (power -0.94 pp to DT 0.0025, -1.25 pp to DT -> 0; thrust -0.29 pp, -0.39 pp), while every single mean, the tip flap / edge and the twist rows are converged by the 1 % scale. Consequences: the thrust-delta red grows from 1.62 to 2.01 pp; **the power-delta "agreement" (-0.03 pp, V4 PASS) is a cancellation and becomes +1.23 pp** (our -2.735 % against OpenFAST -3.96 %); the means, tip flap -5.62 -> -5.39 %, tip edge -8.43 -> -8.05 % and the twist rows keep their verdicts (RED / RED / RED, PASS for the means). OpenFAST's rigid thrust / power rise by 0.32 % / 0.94 %, so our rigid-vs-rigid +0.52 / +0.58 % becomes +0.21 / -0.34 %.
- **T30 split restated at DT -> 0 (arithmetic on stored numbers, no new BEM run):** the structure (-0.884 | -0.871 pp), geometric nonlinearity (+2.042 | +1.016) and load feedback (-0.145 | -0.101) terms do not involve the OpenFAST reference, only the aero term does: ours F4 (-11.173 | -2.777 %) against the coupled flexible OpenFAST at DT -> 0 (the reference's delta -12.171 | -3.961 %, with the rigid also at DT -> 0) gives +0.998 | +1.184 pp instead of +0.606 | -0.051, and the sum +2.014 | +1.226 closes the totals above (structure + nonlinearity + feedback = +1.013 | +0.044, so the aero term carries 49 % of the thrust gap and 97 % of the power gap). The identical-geometry aero gap is -0.21 | +0.18 pp; the difference to the F4 +1.0 | +1.2 is the field mapping of the diagnostic (twist), the edge channel and the reference sweep of T31, not re-measured at DT -> 0.
- **Unexplained:** (1) the cause inside OpenFAST (section 15, two cheap runs named); (2) that +1.0 | +1.2 pp aero term of the F4 comparison against the identical-geometry -0.21 | +0.18 (twist mapping +0.73 | +0.44, edge channel +0.29 | +0.34 and sweep of T31, to be re-split at DT -> 0 if the T6 rows are re-baselined); (3) the thrust remainder -0.21 pp at identical geometry (the r/R 0.9-1.0 region and the polar / tip handling candidates of section 11, not run).
- Rigid-structure twins and the T3 references have one mesh (N20 for ours) and one BeamDyn discretisation; DT -> 0 is the Richardson limit from DT 0.005 / 0.0025 with an observed order of 1.00-1.02 (quantity by quantity), not a converged run at DT 0.00125.

Scratch (mine, not removed): `$SCRATCH/l5_twoway/t44/{nosweep_ch_dt005,nosweep_ch_dt0025,ref_dt010,ref_dt005,ref_dt0025}` (run.out up to 0.5 GB each at DT 0.0025), `$SCRATCH/tmp/l5_t44/job-*`.

---

# Part 5 (S18): converge the reference, settle B, scope of the artefact, restated table D

## 18. Rules, written BEFORE any run of this part

Known when written: sections 13-17 (the term is proportional to DT: F8 passes; the T3 references' flex-minus-rigid deltas move with DT: thrust -11.7815 / -11.9774 / -12.0748 %, power -2.7086 / -3.3400 / -3.6530 % at DT 0.01 / 0.005 / 0.0025, Richardson -12.171 / -3.961 with observed order 1.01); T45 has put the frame fix in the working tree (`engine.py` hands CCBlade its own frame: `precone_cc = -precone`, `tilt_cc = -tilt`, `precurve_cc = +prebend`, `git diff src/aeroelast/solvers/bem/engine.py`): every number of this study that used the production engine (parts 2 and the S5 / S7 / S9 stages, ours = the stored T31 deltas) was produced BEFORE the fix, in the old hand-off (the mirror); azimuth means are identical in both frames (verified independently to 7e-16 by T45, and by my S1 stage: 0.0 pp), so they stay valid. Nothing of part 5 computed.

**1. Convergence of the references.** Re-run `t3/flex` and `t3/rigid` (variant `ref_dt00125`: the decks of the `ref_dt0025` run with `DT 0.00125`, and `DT_Out 0.005` so that the tabular output keeps the DT 0.005 grid and the file stays 0.26 GB; BeamDyn `DTBeam "DEFAULT"` follows DT; the physics, the coupling settings and the read window are those of section 13, one change in meaning). The window mean of a 1P signal on the 0.005 grid carries a bias of at most amplitude x 0.0015 s / 7.94 s = 2e-4 x amplitude, below every scale of this table (checked against the DT 0.005 run, which has the same grid). 
`DT 0.000625` (variant `ref_dt000625`, `DT_Out 0.005`) is run ONLY IF the halving 0.0025 -> 0.00125 of a flexible-minus-rigid delta is still >= 0.2 pp. Rule: **a quantity is converged at the first DT whose halving moves it by less than its scale** (0.2 pp for the flex-minus-rigid deltas, 1 % of the value for every other quantity of table C: means, tip flap, tip edge, twist, tip rotation); reported for each quantity: the three DTs of the last triple, the observed order `p`, the Richardson value `q0` of the last triple (0.005 / 0.0025 / 0.00125), the previous triple's `q0'` (0.01 / 0.005 / 0.0025) and the **uncertainty = |q0 - q0'|** (the difference between the two last extrapolations), and the first-order value `2 q(h/4) - q(h/2)`. If first-order convergence makes a converged direct run impractical, the extrapolated value with that uncertainty is given as the CANDIDATE reference; the decision to re-baseline is the user's (nothing is re-baselined here). Jobs: one task each, `sequana_cpu_long` (the `sequana_cpu` partition holds four of the user's running jobs, the cap; the 0.0025 run took 10-12 min in dev: 0.00125 does not fit the 20 min of dev); `--ntasks=1` only.

**2. Settling B** (twins: the section 11 sweep-free r0 channel twin at DT 0.01, UA 3, T31 binary, one switch each, run.fst only): (a) `RhoInf 0.5` (`AlphaM = 0`, `AlphaF = 1/3`; `FAST_Solver.f90:86-87`); (b) `CompElast 1` (ElastoDyn blades, rigid; BeamDyn not used; everything else identical; if the output list is invalid in this mode only the output list is adapted and said); (c) `ModCoupling 1` (loose coupling), if this version / deck accepts it. Measured for each: the lag ratio `lambda = median over r/R >= 0.3 of (STVz / -STVy) / (Omega DT / 2)` (baseline section 14: 0.99, range 0.982-1.003) and `STVz` at r/R 0.51 / 0.74 / 0.98. Rules (fixed now): (a) lambda within +-0.05 of the baseline = NOT driven by the generalized-alpha coefficients; lambda = 1.33 (lag `Omega DT (1 - AlphaF)`), 0.67 (`Omega DT AlphaF`), 2.0 (`Omega DT (1 - AlphaM)`) or 0 (`Omega DT AlphaM`) within 0.1 identifies the formula; (b) lambda < 0.05 = the term comes from the BeamDyn hand-off, lambda within 0.1 of the baseline = it does not; (c) lambda reported as measured, `vanishes` if < 0.05, `same` if within 0.1 of the baseline. Outcome: the module pair and the coupling setting that produce the half step, with file:line only if the readings now close it; otherwise "not identified" with the three numbers. Whether it is a known OpenFAST property: local tree only (`build/openfast-v5.0.0/docs`, release notes), no web.

**3. Scope in the other references (reading only, no runs).** For each deck / comparison: whether an OpenFAST delta or an OpenFAST structure-velocity-to-AeroDyn path enters, its DT and `CompElast` / `ModCoupling`, and the predicted term from F8 with that deck's DT (`epsilon = Omega DT / 2`; R at the tip `= epsilon Omega z sin c`, section 11 numbers: 0.0618 m/s at DT 0.01). The effect on a flexible-minus-rigid delta is quoted only as the measured BEM-twin slope (per unit DT: thrust -0.39 pp, power -1.25 pp from DT 0.01 to 0, section 16) scaled by DT, an upper-reference for a BEM; for a vortex-wake (OLAF) deck the response to the inflow offset was not measured, and is said. "Comparable to the gap it is meant to explain" = the predicted size >= 0.2 pp or >= 25 % of that gap.

**4. Table D.** Every L5 row against OpenFAST that uses a delta or a rigid mean (and the flexible means for completeness), old value -> new value with the converged / extrapolated reference of item 1 (`q0`, with its uncertainty), old verdict -> new verdict under the UNCHANGED tolerances of the T5 report (S5: |relative difference| <= 5 %; the delta rows are read as the T5 report reads them: `delta rel % = (ours - OpenFAST)/OpenFAST` against 5 %, and the gap in pp is given next to it), each marked "reference to be re-baselined (user decision)". The T6 draft is not edited.

**5. The frame fix of this tool (after the runs).** `build_rotor` (and with it the stages that call it) flips `precone`, `tilt` and `precurve` of the rotor the engine returns, assuming the engine of the old hand-off. The fix defines the frames by what CCBlade receives, not by what the engine does: `physical` = CCBlade's own frame (`precone_cc > 0`), `mirror` = the old hand-off (`precone_cc < 0`), and `production` stays an alias of `mirror` so that every stored stage keeps its meaning (the physical comparison is unchanged); the rotor the engine returns is normalised to the requested orientation by its own `precone` sign, so the stage is correct under either engine. Test-first: pure `frame_flip_needed` and `flip_ccblade_frame`; check after the fix: `part2 mirror` reproduces the stored T31 deltas to 1e-9 pp in `production` and gives the identical `physical` deltas (0.0 pp), with the new engine.

**1b. (added after the item-2 twins were read; written before its runs).** The twin with `ModCoupling 1` (loose) has no lag (lambda -0.003) and its rigid thrust / power (2.47863 MN, 15.8459 MW) sit on the DT -> 0 extrapolation of the tight-coupled twin (2.478589, 15.846349), as does the ElastoDyn-blade twin (2.47893, 15.8444). If the loose option is stable for the real references, it is a direct, extrapolation-free reference: the `t3/flex` and `t3/rigid` decks with `ModCoupling 1` at DT 0.01 (variant `ref_loose010`, one switch, `OutFmt ES14.6E3` as the controls), and at DT 0.005 (`ref_loose005`) for its own DT dependence. Rule fixed now: the loose-coupled references **corroborate** the extrapolated tight-coupled reference of item 1 if each quantity of table C lies within the item-1 uncertainty (`|q0 - q0'|`, floored at the scale of section 18 item 1 divided by 4) of `q0`; otherwise the difference is reported as is (a loose-coupling effect, or a failed extrapolation). A run that does not complete or goes non-finite is reported as such.

## 19. Item 1: the references converged (results; `dt_refs5.json`, `refscan5`)

Runs (one task each): DT 0.00125 flex `11785719` (sequana_cpu_long, 22:12) and rigid `11785720` (21:41), COMPLETED 0:0, `run.fst` differs from `t3` in `DT`, `DT_Out 0.005`, `OutFmt` only (the DT 0.005 grid is the same: 1588 samples per revolution). `DT 0.000625` was NOT run: the halving 0.0025 -> 0.00125 of the deltas moved by -0.156 pp (power / torque) and -0.049 pp (thrust), both below 0.2 pp (rule of section 18). Loose-coupled controls: `11785733 / 11785738` (flex / rigid, DT 0.01, ModCoupling 1) and `11785745 / 11785751` (DT 0.005), dev, COMPLETED. Health unchanged (drift <= 0.16 %, tip edge; relative std as T3).

| quantity | DT 0.01 | 0.005 | 0.0025 | 0.00125 | Richardson q0 (order p) | uncertainty \|q0 - q0'\| | converged at (halving < scale) |
|---|---|---|---|---|---|---|---|
| **flex-minus-rigid power delta %** | -2.7086 | -3.3400 | -3.6530 | -3.8084 | **-3.9618** (1.01) | 0.0011 pp | 0.00125 (last halving -0.156 pp; error of the DT 0.00125 value vs q0 = 0.153 pp) |
| **flex-minus-rigid thrust delta %** | -11.7815 | -11.9774 | -12.0748 | -12.1233 | **-12.1715** (1.01) | 0.0005 pp | 0.005 (halving -0.196 pp), error of the 0.00125 value vs q0 = 0.048 pp |
| torque delta % | -2.7086 | -3.3400 | -3.6530 | -3.8084 | -3.9618 (1.01) | 0.0011 pp | 0.00125 |
| flex power MW | 15.3110 | 15.2826 | 15.2686 | 15.2617 | 15.2548 (1.01) | 0.0002 | 0.005 |
| rigid power MW | 15.7372 | 15.8107 | 15.8475 | 15.8659 | 15.8842 (1.00) | 0.0004 | 0.005 (last halving +0.018) |
| flex / rigid thrust MN | 2.18425 / 2.47595 | 2.18284 / 2.47986 | 2.18214 / 2.48182 | 2.18180 / 2.48280 | 2.18146 / 2.48377 (1.00) | 2e-5 / 1e-5 | 0.005 |
| flex / rigid torque MN m | 19.3398 / 19.8782 | 19.3040 / 19.9710 | 19.2863 / 20.0175 | 19.2775 / 20.0408 | 19.2689 / 20.0639 (1.01 / 1.00) | 0.0002 / 0.0005 | 0.005 |
| tip flap m (flex) | 15.0352 | 15.0169 | 15.0078 | 15.0034 | 14.9992 (1.04) | 0.0005 | 0.005 |
| tip edge m (flex) | -1.5665 | -1.5633 | -1.5617 | -1.5609 | -1.5602 (1.05) | 0.0001 | 0.005 |
| twist 0.6 / 0.8 / 0.95 R deg | -0.90857 / -2.40851 / -3.67158 | -0.90834 / -2.40783 / -3.67111 | -0.90822 / -2.40749 / -3.67087 | -0.90815 / -2.40731 / -3.67074 | -0.90809 / -2.40714 / -3.67061 | <= 3e-5 | 0.005 |
| tip rotation deg | -3.99469 | -3.99412 | -3.99384 | -3.99369 | -3.99353 | 2e-5 | 0.005 |
First-order convergence is confirmed (p = 1.00-1.05 for every quantity), so the extrapolation is trustworthy: the two last extrapolations differ by 0.001 pp (power delta) and 0.0005 pp (thrust delta); the first-order value `2 q(h/4) - q(h/2)` is -3.9639 / -12.1718. A direct run at DT -> 0 is impractical (the error falls by half per halving: 0.00125 -> 0.000625 would still leave 0.08 pp on the power delta and cost 45 min, 4 GB): **the candidate reference is q0** (above), uncertainty <= 0.0011 pp on the deltas, <= 0.04 % on the means; the decision to re-baseline is the user's.

**1b. Loose coupling (ModCoupling 1) gives the same reference without extrapolation.** The `t3` decks at DT 0.01 (and 0.005) with `ModCoupling 1`: power delta -3.9612 (-3.9629), thrust delta -12.1726 (-12.1720), flex power 15.2548 (15.2548), rigid power 15.8840 (15.8843), flex / rigid thrust 2.18147 / 2.48382, tip flap 14.9989, tip edge -1.5604, twists -0.90820 / -2.40731 / -3.67080: every quantity lies within the item-1 uncertainty (or 0.05 pp / 0.25 % of the scale) of q0: **corroborated** (the largest difference is +0.0006 pp on the power delta, -0.0011 on the thrust delta), and the loose reference itself moves by 0.0017 pp from DT 0.01 to 0.005 (power) and 0.0005 (thrust): it is time-step converged at DT 0.01. Two independent routes (tight-coupled Richardson in DT; loose coupling at DT 0.01) give the same numbers to 0.001 pp.

## 20. Item 2: B settled (twins; `lag_b.json`, `lagscan`; jobs 11785721, 11785724, 11785727, 11785729)

Sweep-free r0 / r2 channel twins, DT 0.01, UA 3, T31 binary, one `run.fst` switch each. lambda = median over r/R >= 0.3 of `(STVz / -STVy) / (Omega DT / 2)`, cos-corrected (`STVz = eps V cos c`, section 11) in the last column; STVz at r/R 0.51 / 0.74 / 0.98:
| switch | case | lambda | lambda / cos c | STVz m/s | rigid thrust MN | power MW |
|---|---|---|---|---|---|---|
| none (baseline) | r0 / r2 | 0.9897 / 0.9965 | 0.9970 / 0.9972 | 0.190 / 0.277 / 0.363 (r0) | 2.47075 / 2.21038 | 15.6990 / 15.4432 |
| (a) `RhoInf 0.5` (AlphaM 0, AlphaF 1/3) | r0 / r2 | 1.0999 / 1.1074 | 1.1082 / 1.1083 | 0.211 / 0.308 / 0.404 (r0) | 2.46988 / 2.21078 | 15.6827 / 15.4505 |
| (b) `CompElast 1` (ElastoDyn rigid blades) | r0 | 0.0000 | 0.0000 | 8e-9 / 1e-8 / 4e-8 | **2.47893** | **15.8444** |
| (c) `ModCoupling 1` (loose) | r0 | -0.0026 | -0.0026 | -0.0004 / -0.0008 / -0.0013 | **2.47863** | **15.8459** |
Rules of section 18: (a) lambda is NOT within +-0.05 of the baseline, nor within 0.1 of 1.33 / 0.67 / 2.0 / 0: not the simple AlphaF / AlphaM formulas; but it rises by the factor 1.1114 / 1.1113, and **`2 GammaPrime / h` = 2 Gamma (1 - AlphaF)/(1 - AlphaM) = 1.0000 (RhoInf 1) and 1.1111 (RhoInf 0.5)** (post-hoc: formed after the numbers; no free coefficient; ratio 1.1111 vs measured 1.1113 / 1.1113, lambda / cos c = 0.997 / 1.108 against 1.000 / 1.111, 0.3 %). (b) lambda < 0.05: the term vanishes with ElastoDyn blades. (c) lambda -0.003: it vanishes with loose coupling.
**Outcome (B).** The half step is the generalized-alpha velocity coefficient of the tight-coupling glue acting on the BeamDyn blade: **epsilon = Omega GammaPrime**, `GammaPrime = h Gamma (1 - AlphaF)/(1 - AlphaM)` (`FAST_Solver.f90:86-93`; documented without any consequence at `docs/source/user/glue-code/solver.rst:114-140`), which is `h/2` for `RhoInf 1` (all the decks), `0.556 h` for `RhoInf 0.5`. Module pair: **BeamDyn (its reference-frame / velocity hand-off through the glue state `v`) x the tight-coupling glue, `ModCoupling >= 2`**: absent with ElastoDyn blades (`CompElast 1`) and with loose coupling (`ModCoupling 1`). The state velocity is advanced by `GammaPrime` per Newton update (`UpdateStatePrediction`, `FAST_Solver.f90:2160-2172`: `State%v = State%v + p%GammaPrime*delta_vd`) and predicted in `PredictNextState` (`:2098-2125`); BeamDyn's blade frame follows the root motion by `BD_UpdateGlobalRef` (`BeamDyn.f90:6859-6908`, `dqdt` rotated by the root-motion difference): the line that places `Omega GammaPrime` in the BeamDyn output mesh is NOT pinned (a reading of the two routines does not close it; the measurement does: dependence on RhoInf, DT, CompElast and ModCoupling).
**Known OpenFAST property?** Not in the local tree: `docs/source/user/glue-code/solver.rst` documents the integrator, `RhoInf` ("typical 0.9") and the loose option, `docs/changelogs/v5.0.0.md` the tight-coupling release (#2439, #3244); neither mentions a velocity-frame lag, a time-step dependence of the AeroDyn inflow or a tight-vs-loose difference (grep for lag / half step / known issue: nothing). The decks of this study use `RhoInf 1.0`, the docs recommend 0.9 (no change of the finding: lambda ~ 2 GammaPrime / h).
**Direct measurement of the artefact-free rigid AeroDyn twin:** ElastoDyn blades 2.47893 MN / 15.8444 MW and loose 2.47863 / 15.8459 against the tight-coupled DT -> 0 extrapolation 2.478589 / 15.846349 (section 14): 0.014 % / 0.012 % and 0.002 % / 0.003 %: the extrapolation of section 14 is confirmed independently.

## 21. Item 3: scope of the artefact in the other references (reading of decks and formulas only)
Rule of section 18; F8 `epsilon = Omega GammaPrime` (RhoInf 1: `Omega DT / 2`), R at the tip 0.062 m/s (r0, T3 configuration, DT 0.01); measured slope per unit DT for the T3 configuration: thrust -0.39 pp, power -1.25 pp (to DT -> 0).
| reference | deck facts (read) | term | effect on the quantity it feeds |
|---|---|---|---|
| (i) stock-deck pair `$SCRATCH/l5_twoway/openfast/{flex,rigid}` (the "deck" columns of the T5 / T5f rows) | DT 0.01, ModCoupling 3, CompElast 2, RhoInf 1.0, OpenFAST 5.0.0 single | **carries it, same as `t3`** (epsilon 0.00396 rad) | deck flex-minus-rigid deltas -11.723 % thrust / -2.469 % power / -2.461 % torque (T3 `means.json`): predicted DT -> 0 values by the SONATA shifts, about -12.11 / -3.72 %: a prediction, not a run; the deck columns of the flexible-minus-rigid rows are flagged the same way |
| (ii) T26 / T32 (Zhou configuration) | verdicts are against Zhou's published Table 4 / 6 (`logs/l5_twoway/t26/zhou.md`); the OpenFAST tables inside `t26/report.md` (flex-minus-rigid, "our rigid vs OpenFAST rigid +4.17 %") are the generic T5 report by-products against the tilt -6 / precone -4 references, a different configuration | no OpenFAST delta enters a T26 / T32 verdict | none (the by-product OpenFAST tables carry the term but are not used) |
| (iii) one-way gate (T2 / T1: shell vs BeamDyn under our loads) | `tools/l5tw_t2_run.py`: `l5_oneway_bd_parity.bin_rows` loads, `bp.run_beamdyn` (the BeamDyn driver, prescribed loads, `QuasiStaticInit`, no AeroDyn, no glue code) | the term is the AeroDyn projection of the BeamDyn node velocity through the glue: **absent** | none |
| (iv) T38 fixed-geometry twins and rigid ElastoDyn cases (`twin_*`, `rigid_ed_*`, `twinc_*`), DT = DTfvw 0.13228 | `CompElast 1`, `ModCoupling 1`, Wake_Mod 1 / 3 | **absent** (ElastoDyn blades: lambda 0.0000 measured at DT 0.01; the term has no BeamDyn hand-off to come from); the 6 deg per glue step of this DT is a different discretisation, not measured here | none from this artefact |
| T38 coupled flexible OLAF decks `flex_w1`, `flex_w2`, `flex_w1z`, `flex_w4`, and the queued 8 D decks `flex_w8`, `flex_w8z` (jobs 11785568 / 11785569, pending, untouched) | CompElast 2 (BeamDyn), `ModCoupling 1` (loose), DT 0.01, Wake_Mod 3 | **absent** (loose coupling: lambda -0.003 measured, same blade, same glue path; the OLAF response to the offset was not measured and is not needed) | the T38 flex-minus-rigid OLAF deltas (L116) and the 8 D runs carry **no** bias from this term; they would need no smaller DT |
| T38 tight BEM controls `flex_bem`, `rigid_bem`, `t3_flex`, `t3_rigid`, `deck_*` (tilt 0 / precone 0 and the T3 configuration) | `ModCoupling 3`, DT 0.01, CompElast 2 | **carries it** | T38's "scheme (tight - loose)" column, 0.35 pp thrust / 1.10 pp power on the delta and +0.14 % / +0.42 % on the rigid blade (README lines 30-32; "mechanism not isolated" at line 318), IS this artefact: same sign and size as the T3-configuration shift (-0.39 / -1.25 pp; the Zhou configuration has less cone); the "structure" column of that table (ours minus OpenFAST BEM + BeamDyn TIGHT) contains the same 0.35 | 1.10 pp |
Plainly: **the T38 OLAF results and the queued 8 D runs are not biased by the time-step artefact** (loose coupling / ElastoDyn blades); the part of the T38 gap table that IS affected is the tight BEM reference (column "structure" and the whole column "scheme"): they would be computed against the loose BEM runs (`flex_bem_lc` / `rigid_bem_lc`) instead, which is what the T38 chain already does for the fluid term (twin vs twin, both loose). Not touched: T38 files and jobs.

## 22. Item 4: table D restated with the converged reference (nothing re-baselined; every row marked "reference to be re-baselined (user decision)")
Ours = run 11780239 (`tight60_false_report`). Old = the T5 report as printed (OpenFAST at DT 0.01; 4-digit rigid for the deltas), new = against q0 of section 19; band S5 5 % on `(ours - OpenFAST) / OpenFAST`, gap in pp / % / units next to it.
| row | ours | OpenFAST old -> new (q0) | old rel % / verdict | new rel % / verdict | gap old -> new |
|---|---|---|---|---|---|
| flex-minus-rigid **thrust** delta % | -10.157 | -11.780 -> -12.171 | -13.8 RED | **-16.6 RED** | +1.622 -> +2.015 pp |
| flex-minus-rigid **power** delta % | -2.735 | -2.726 -> -3.962 | +0.3 PASS | **-31.0 RED** | -0.009 -> +1.227 pp: **PASS -> RED** |
| flex-minus-rigid **torque** delta % | -2.735 | -2.717 -> -3.962 | +0.7 PASS | **-31.0 RED** | -0.018 -> +1.227 pp: **PASS -> RED** |
| our rigid vs OpenFAST rigid, power | 15.8307 MW | 15.7400 -> 15.8842 | +0.576 PASS | -0.337 PASS | +0.091 -> -0.053 MW |
| our rigid vs OpenFAST rigid, thrust | 2.48896 MN | 2.4760 -> 2.4838 | +0.524 PASS | +0.209 PASS | +0.013 -> +0.005 MN |
| our rigid vs OpenFAST rigid, torque | 19.9963 MN m | 19.880 -> 20.064 | +0.585 PASS | -0.337 PASS | |
| flex power (SONATA) | 15.3978 MW | 15.3109 -> 15.2548 | +0.57 PASS | +0.94 PASS | +0.087 -> +0.143 MW |
| flex thrust | 2.2361 MN | 2.1843 -> 2.1815 | +2.37 PASS | +2.50 PASS | |
| flex torque | 19.4495 MN m | 19.3399 -> 19.2689 | +0.57 PASS | +0.94 PASS | |
| tip flap | 14.191 m | 15.035 -> 14.999 | -5.62 RED | -5.39 RED | |
| tip edge | -1.4345 m | -1.5665 -> -1.5602 | -8.43 RED | -8.06 RED | |
| twist 0.6 / 0.8 / 0.95 R (production read) | -0.379 / -2.144 / -4.270 deg | -0.9086 / -2.4085 / -3.6716 -> -0.9081 / -2.4071 / -3.6706 | -58.3 / -11.0 / +16.3 RED | -58.3 / -10.9 / +16.3 RED | unchanged |
Verdict changes: the **power and torque delta rows go PASS -> RED**; the thrust delta stays RED with a larger gap; every other row keeps its verdict. In the S13 reading (labels on the gap to OpenFAST's delta) the same holds: power gap +1.227 pp. The deck columns are flagged the same way (section 21). The T30 / T31 terms: only the aero term depends on the reference; at q0 it is +0.998 | +1.184 pp (thrust | power, F4 against the DT -> 0 coupled flexible), the others unchanged; the T6 draft is not edited.

## 23. The frame fix of this tool (item 5 of section 18)
`build_rotor` flipped `precone`, `tilt`, `precurve` assuming the OLD engine hand-off; with the T45 engine (`engine.py` hands CCBlade its own frame) the `physical` stage built the mirror. Fixed test-first: `frame_flip_needed` / `flip_ccblade_frame` (pure, tested) and a `build_rotor` that normalises the rotor the engine returns to the requested frame by its own `precone` sign (`physical` = CCBlade's own, `mirror` = the old hand-off, `production` = alias of `mirror`, so every stored stage keeps its meaning); `sweep_for` accepts `mirror`. Check with the T45 engine (production engine imported for this verification only): `part2 mirror` reproduces the stored T31 deltas to 3e-14 pp (closure), the mirror-vs-physical deltas are identical (0.0 pp, tip `x_az` -2.5755 vs +2.5755 m, cone +4.918 vs -4.918 deg), and `part2 sweep` gives the same gaps as before the fix in all three rows (physical_te -0.6338 | -1.5133, production_te identical, production_as_fed -0.1949 | -0.1834 pp: bit identical to `part2_sweep_prefix.json`). **Stored numbers produced before the fix (old engine hand-off = the mirror; they stay valid, azimuth means are the same in both frames, 7e-16 by T45, 0.0 pp here):** `part2_mirror_prefix.json`, `part2_sweep_prefix.json`, and the unlabelled `part2_{stations,cone,cone_nosweep,induction,induction_nosweep,noinduction_wake0,transplant_nosweep}.json`, `gap.json` ours-side numbers (the stored T31 `twin_compare.json`), sections 5-9 and 14-17 of this README; the AeroDyn-side numbers (all twins, references, the channel and lag scans of sections 11, 14, 16, 19, 20) do not use the engine at all.

## 24. NOT shown (part 5)
- A direct run at DT -> 0 (the extrapolation is first-order with a measured order 1.00-1.05; DT 0.000625 not run); the loose-coupled references corroborate it.
- The line of BeamDyn / the glue that places `Omega GammaPrime` in the output mesh; the post-hoc form `epsilon = Omega GammaPrime` rests on four couplings (RhoInf 1 and 0.5, ElastoDyn, loose) at one DT per switch; the DT proportionality (section 14) was measured at RhoInf 1 only.
- The predicted deck-flex deltas (-12.11 / -3.72 %) are a prediction, not a run; the OLAF response to the term is not needed (absent in loose coupling) and was not measured.
- The T38 structure column was not recomputed; no T38 file or job was touched; the T6 draft and every other task's products are unchanged.
- Mesh convergence of ours (N20) and the thrust remainder of the identical-geometry twin (-0.21 pp) are not addressed by this part.
Scratch (mine, not removed): `$SCRATCH/l5_twoway/t44/{ref_dt00125,ref_loose010,ref_loose005,nosweep_ch_rho05,nosweep_ch_edonly,nosweep_ch_loose}` (ref_dt00125 0.26 GB each), `$SCRATCH/tmp/l5_t44`.
