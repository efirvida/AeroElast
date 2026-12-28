# Feature: the coupled arbiter for the wall-flow activation decision (P2b, feeds #16)

**Trigger.** Issue **#16** stays open on one question: whether
`bem.wall_flow_realisation` should default to `true`. The realisation is implemented, guarded
(group 37) and parked off; the mesh defect it denounced is fixed (0/671 -> 671/671) and the
coupled movement is attributed (#30: structural response to the pattern, not a load or a
transfer effect). On 2026-10-10 the user chose the third branch of the decision:
**do not activate and do not close #16 until the coupled response has an independent arbiter.**

**That arbiter is already named in the record**: `odd/tasks/production-path-and-independent-arbiters.md`
§P2c assigns *"is our coupled response right?"* to **P2b — OpenFAST's flexible rated response**,
still marked `[ ]` / *"not yet run"* (§P2b). This document is the P2b work unit.

**Scope of this unit.** Produce the arbiter and define what it decides. It does **not** flip
`bem.wall_flow_realisation` and does **not** close #16; those are consequences of the number.

**Boundary.** No `src/` or `crates/` change. No validation-store row until the comparison is
actually measured against our side. No change to `docs/records/validation_closures.md` until then.

---

## T1 — inventory and feasibility (DONE 2026-10-10, all evidence below is measured)

### What exists

| piece | path | state |
|---|---|---|
| OpenFAST binary | `/scratch/leahk/eduardo.donestevez/conda-envs/openfast/bin/openfast` | present, 43.4 MB; the run that produced the reference `.out` reports `v5.0.0`, built Apr 11 2026, single precision; `aerodyn_driver`, `beamdyn_driver` sit beside it |
| converted v5.0 glue deck | `/scratch/leahk/eduardo.donestevez/ofruns/OpenFAST/IEA-15-240-RWT-Monopile/` | complete case: `.fst`, `_ElastoDyn.dat`, `_ElastoDyn_tower.dat`, `_AeroDyn15.dat`, `_ServoDyn.dat` + `_DISCON.IN` + `_ROSCO.yaml`, `_SeaState.dat`, `_HydroDyn.dat`, `_SubDyn.dat`, and a finished `IEA-15-240-RWT-Monopile.out` |
| shared model dir | `/scratch/leahk/eduardo.donestevez/IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT/` | airfoils, `_AeroDyn15_blade.dat`, `_ElastoDyn_blade.dat`, **`_BeamDyn.dat`**, `_BeamDyn_blade.dat`, `_InflowFile.dat`, `ServoData/`, `Wind/`; the case dirs reach it as `../IEA-15-240-RWT/` |
| BeamDyn run (diagnostic) | `/scratch/leahk/eduardo.donestevez/tmp/opencode/ofrun-s6-bd/IEA-15-240-RWT-Monopile/` | ran 100 s on 2026-09-15: 33.8 MB `.out`, 6.2 MB `.outb`, three `*.BD.R1.B{1,2,3}.ech`, and (corrected in T3) it **does** carry the 51 `B1N###_RDxr` torsion channels; **`tmp/`**, i.e. the location the standing preference forbids for anything needed |
| in-repo deck | `tests/reference/iea15mw_openfast/` | **AeroDyn-only**: `case/IEA-15-240-RWT_AeroDyn15.dat`, `IEA-15-240-RWT/IEA-15-240-RWT_AeroDyn15_blade.dat`, 50 polars, `NOTICE`. No `.fst`, no ElastoDyn/ServoDyn/InflowWind. `tests/support/openfast_bem.py:47` resolves it from `tests/support/paths.py:24` (`DATA_DIR = tests/`) |

### The finding: the deck in use has no blade torsion

`ofruns/OpenFAST/IEA-15-240-RWT-Monopile/IEA-15-240-RWT-Monopile.fst:18` is
`CompElast = 1` — **ElastoDyn**, `CompAero = 2`, `CompServo = 0`, `TMax = 100.0`,
`DT = 0.005`. Its `_ElastoDyn.dat` sets `FlapDOF1/2 = True`, `EdgeDOF = True`
(`:8-10`), `DrTrDOF`, `GenDOF`, `TwFADOF1/2` false (`:13,14,16,17`), `RotSpeed = 7.56`,
`TipRad = 120.97`, `HubRad = 3.97`, `BldFile{1,2,3} = ../IEA-15-240-RWT/IEA-15-240-RWT_ElastoDyn_blade.dat`.

ElastoDyn's blade is a **linear modal beam with two flapwise and one edgewise mode and no
torsion degree of freedom**; blade torsion in OpenFAST needs **BeamDyn** (`CompElast = 2`).
So the S-5 reference run (`TipDxc1 = 16.03 m`, recorded in Engram
`openfast-5-0-0-corriendo-iea-15-mw-deck-v4-2-v5-0-convertido`) is a **flap/edge** number:
**no OpenFAST number produced by this deck can arbitrate a twist**, in either direction.
That is why P2b has never run: it is not a scheduling gap, the deck lacks the DOF.

### The BeamDyn run that does exist was not usable as it stood

`tmp/opencode/ofrun-s6-bd/.../IEA-15-240-RWT-Monopile.fst:18` is `CompElast = 2` with
`BDBldFile(1..3) = ../IEA-15-240-RWT/IEA-15-240-RWT_BeamDyn.dat` (`:42-44`) — the flexible
torsion model — and it ran (`bd_smoke_11594900`). Its three defects are *not* the ones this
section first claimed; T3 measured them:

1. **It lives in `tmp/`.** The only flexible-torsion reference on the machine sat in the
   diagnostic location the standing preference forbids for anything needed.
2. **Its model tree is not the named one.** The case reaches `../IEA-15-240-RWT/`; that
   sibling carries `HWindSpeed = 10.59` and matches `$SCRATCH/bfs16/case5s`, while the
   upstream clone `/scratch/leahk/.../IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT/` carries
   `10.0`. Taking the named clone would have moved the operating point off rated — silently.
3. **Its AeroDyn deck is stale at source.** The case's
   `IEA-15-240-RWT-Monopile_AeroDyn15.dat` (mtime 2026-09-15 23:04, *after* the 16:28 run)
   lists `"B1Mp"`, which this build rejects: `SetOutParam:B1Mp is not an available output
   channel`. A re-run from the source as found fails in setup.

**Correction to this document's first reading.** The `NNodeOuts = 0` claim was measured on the
*upstream clone's* `IEA-15-240-RWT_BeamDyn.dat:87`, not on the case's own sibling, which
already had `NNodeOuts = 1` and the nodal `OutList`. The torsion channels were therefore
present in the 2026-09-15 `.outb` all along, and the defect was **durability and provenance**,
not missing output. Recorded because the wrong diagnosis would have sent the next reader to
edit a deck that did not need editing.

### What T1 left for T2/T3

A durable, channel-carrying flexible-torsion reference:
1. rebuild the BeamDyn case in `$SCRATCH` (not `tmp/`, not the repo) with the shared model dir
   reachable, and `NNodeOuts >= 1` (`1..9` allowed) plus the torsion `OutList` channels on the
   BeamDyn blade outputs;
2. re-run rated to `TMax = 100 s` and keep the `.outb` and the exact command;
3. record the operating point and confirm it matches the case #16's A/B used
   (`$SCRATCH/bfs16/case5s`), because a comparison across different operating points is not a
   comparison.

## T2 — the arbitrable quantity, fixed BEFORE either profile is read

Rules, from `odd/tasks/production-path-and-independent-arbiters.md` §P2c: a number without its
arbiter is not a number, and the definition is fixed while blind to the result.

* **Our side.** `tools/run_s7_torsion.py::section_twists_deg(mesh_model, n_slices=40)` — the
  section twist of the shell, band-limited to `0.3*117 .. 0.9*117` m, as the S-7 test and the
  tool use it. The *coupled* variant, when the campaigns side is measured, is the same
  extraction applied to the coupled run's fields.
* **OpenFAST side.** The BeamDyn blade-1 nodal rotation about the local blade axis at the same
  span stations — `B1N###RDxr` (BeamDyn "rotation" channel) with `NNodeOuts >= 1`, time-averaged
  over a converged window at the end of the run, in the same blade-root frame.
* **Sign and reference.** Frozen by `odd/tasks/rated-twist-sign-convention.md` (E1: `omega` and
  `theta_z` are the same signed quantity; E2: the Rodrigues frame derivation fixes the sense at
  `omega > 0`). The conversion from the BeamDyn channel to the same signed section twist, and
  the span stations, are written into the probe **before** the run's numbers are read.
* **Explicitly NOT decided by this arbiter.** (a) the sectional stiffness — that is S-7 /
  group 34; (b) the load application pattern — group 35; (c) comparability with Zhou 2025 —
  nothing, per #14; (d) the shell's section distortion: OpenFAST's blade is a beam, so the
  arbiter bounds the **beam-comparable part** of the coupled twist, not the distortion that a
  beam cannot represent (`distortion/|omega| = 1.6728` on the rated path).

## T3 — build and run the durable reference (DONE 2026-10-10)

Regenerator: `tools/openfast_flexible_rated_reference.py` (new, 557 lines, `ruff check` and
`ruff format --check` clean). It materialises the durable case, patches the case-local decks
only, runs the binary, gates on the channels being present in the written file before reading a
number, and extracts the profile.

| item | value |
|---|---|
| durable root | `$SCRATCH/bfs16/openfast-flexible/` (`IEA-15-240-RWT-Monopile/`, the `IEA-15-240-RWT/` sibling it needs, `runs/{short,full}/`, logs) |
| command | `cd <repo> && scripts/aeroenv.sh python tools/openfast_flexible_rated_reference.py both` |
| the run itself | `cd $SCRATCH/bfs16/openfast-flexible/IEA-15-240-RWT-Monopile && /scratch/leahk/eduardo.donestevez/conda-envs/openfast/bin/openfast IEA-15-240-RWT-Monopile.fst` |
| profile | `$SCRATCH/bfs16/openfast-flexible/blade1_torsion_profile.csv` (51 rows) |
| channel | `B1N###_RDxr`, nodes `B1N001..B1N051`, BeamDyn "rotational displacement in X, rad"; the `.out` unit row prints `-` and the `rad` comes from the BeamDyn registry |
| stations | the `BD_Blade_R1B1_Reference.vtp` output-node polyline, 51 points, `span_m` = cumulative arc length from `B1N001`, total **117.1487 m** against the summary's `Length: 117.149 m` |
| window | `90 .. 100 s`, `DT_Out = 0.05 s`, 201 samples, `TMax = 100 s` |
| rotor speed (mean) | **7.5599997 rpm** (`case5s` omega 0.7906341464750989 rad/s = 7.5486 rpm) |
| pitch | **0.0 deg** (`BldPitch1`) |
| power | **15.065 MW** rotor aero power; there is **no `GenPwr`** in this deck (`CompServo = 0`, `ServoFile = "unused"`) |
| wall time | 18.1 s at `TMax = 3 s`; **307.2 s = 5.12 min** at `TMax = 100 s`, both on the login node, no queue |
| reproducibility | `--skip-run` re-extraction rewrote the CSV to an identical md5; against the archived 2026-09-15 run (same window) `max |dRDxr| = 6.2e-8 rad`, max relative `4.1e-6` (single precision) |

The profile is monotone to ~0.01578 rad at `span = 102.46 m` and flat to the tip
(`117.15 m`: 0.0157281 rad = **0.901 deg**), raw — no sign, frame or unit conversion applied.

**Sanity checks that the deck can and cannot give.** `TipDxc1` is `INVALID` under
`CompElast = 2`, so the S-5 cross-check came from the ElastoDyn deck instead: full-run mean
15.948 m, 90-100 s mean 15.995 m, max 16.80 m — consistent with the recorded 16.03 m as a
late-run mean, not a peak. Flagged, not forced.

**No ROSCO was needed**: `CompServo = 0`; no `libdiscon.*` exists under
`/scratch/leahk/eduardo.donestevez` within depth 6, so turning ServoDyn on later is a missing
input to hunt, not a step to assume.

## T4 — register the arbiter (DONE 2026-10-10)

Registered in `odd/tasks/production-path-and-independent-arbiters.md`: §P2b is now `[x]` with the
reference's location, its regenerator and the ElastoDyn-has-no-torsion finding (which sharpens the S-5
claim: that deck's flexibility is flap/edge only); §P2c's coupled row and rule 4 now carry the T5
outcome — the reference exists, the *comparand* is what is missing. No store row and no
`validation_closures.md` section: there is no comparison to register until a comparand exists and our
side is settled.

## T5 — the cheap rung, measured: it cannot decide (DONE 2026-10-10)

T5 asked whether already-saved coupled fields (or the frozen-field static rung) could substitute for a
campaign-scale run. Every number below comes from the runs' own saved `fields.vtu` /
`rotor_performance.csv` (production path, no test-local construction) and from T3's reference. Probes
live outside the repo, as usual: `$SCRATCH/bfs16/wf_p2b_diag/probe_*.py`
(`twist_vs_openfast`, `run_timeseries`, `cycle_mean_vs_openfast`, `two_estimators_vs_openfast`).

### What exists to compare

| piece | where | state |
|---|---|---|
| our side, default (min-norm, pre-activation) | `$SCRATCH/smoke_fix_results/base_fix` | 60 steps at 0.5 s = **30 s**; identical to the #16 `A` run over its first 5 s (same values to 6 digits) |
| our side, activated (wall flow) | `$SCRATCH/bfs16/B` | **5 s only** |
| reference | `$SCRATCH/bfs16/openfast-flexible/blade1_torsion_profile.csv` | 90-100 s window mean of `B1N###_RDxr` |

### 1. Our coupled answer is a sustained cycle, and the A/B runs end on its maximum

`base_fix`, 3000 windows, every window "converged" in 2 solid iterations: `sum F_y` **0.653 .. 1.160 MN**,
`Q_y` **-6.65 .. -3.35 MN.m**, `max|U|` **11.4 .. 24.3 m**, period **~5 s**, with no decay between t = 15 s
and t = 30 s. Both `A` and `B` stop at **t = 5 s, the cycle's load maximum**: a snapshot is a phase of the
cycle, not the response. (`frontiersin_results_corotational_100s/yaw_0`, 100 s, older line and lower load
0.546 MN/blade, settles by ~5 s with a 0.4 m / 1 % residual ripple, so a settled coupled answer *is*
reachable in this code family; the case5s family's cycle is a property of that case or code state and
wants its own diagnosis.)

### 2. The reference oscillates too

`B1N046_RDxr` window means [rad]: `[0,1] 0.01094`, `[2,3] 0.02995`, `[4,5] 0.00411`, `[5,10] 0.01292`,
`[20,30] 0.01227`, `[50,60] 0.01646`, `[90,100] 0.01578` - a **+-0.6 deg torsional limit cycle** about the
+0.75 deg the profile carries. So the reference is usable only as a window mean, and any
snapshot-to-mean comparison carries an error bar the size of the signal.

### 3. The comparand: the S-7 construction survives, and it took a control to see it (corrected 2026-10-10)

**Correction, and it is mine.** The first pass of this section reported that "the frozen estimator and the
chord-line rotation of the same ring disagree in sign", which would have made the comparand unquotable.
That was a **bug in the chord-line probe**, not a property of the field: the implementation computed
`atan2(c' x c, c' . c)`, the rotation *from the deformed chord to the reference one*, which returns
`-theta`. The arbiter's control exposes it -- see §T6: on the S-7 case, where the answer is known, the
four estimators give `frozen 0.9396`, `affine 0.9932`, `rigid 0.9395` and (with `c x c'` the right way
round) `chord 0.9274` of the beam. With the sign fixed the coupled field gives `frozen -0.676` and
`chord -0.611` at z = 70.9 m: **same sign, 10 % apart.** No residual was ever quoted from the inverted
numbers, and the two figures that did escape into §4 below are corrected here.

What survives as a real measurement is smaller and different:

* the estimators agree in the mid band (within ~4 % at 70.9 m) and **diverge in the outer span**, where the
  section distorts most: at t = 15 s, z = 98.0 m, `frozen -1.92` against `chord -0.14`, and at 103.8 m
  `frozen -1.50` against `chord -1.90`;
* the ring's motion is strongly non-affine (affine-fit residual RMS 5.7x the rotation term at 70.9 m), so
  the single scalar is a model, not a direct reading -- but on the control, where that same machinery is
  exercised against a known beam answer, all four constructions land within 7 % of it. The non-affinity
  therefore does not by itself invalidate the S-7 construction.

### 4. Window means, for the record (not verdicts)

`base_fix` 10-30 s window mean band value: frozen estimator **-0.747 deg**, chord-line **-0.413 deg**
(the +0.413 of the first pass was the sign bug), reference **+0.750 deg**. Per-station chord-line means
(sign corrected): -0.10 deg at 45 m, -0.37 at 60, -0.60 at 70.9, -0.87 at 80, -1.16 at 90, then
oscillating (-0.45 at 100, -0.02 at 103.8 with a +-1.9 spread, -2.51 at 110) against the reference's
monotone 0.59 -> 0.90. The activated side has no window at all: its chord-line twist runs -0.81 -> -3.69
deg at 70.9 m and -2.75 -> -12.82 at 100 m over 0.5 -> 5 s (sign corrected), i.e. pre-steady.

### 5. The two sides are not at the same loading

| | reference (OpenFAST) | our coupled case (case5s) |
|---|---|---|
| rotor speed / pitch | 7.560 rpm / 0.0 deg | 7.55 rpm / 0.0 deg |
| thrust per blade | 2.436 MN rotor / 3 = **0.812 MN** | `sum F_y` = **0.900 MN** mean (0.653-1.160) |
| torque per blade | 19.03 MN.m rotor / 3 = **6.34 MN.m** | `Q_y` = **5.55 MN.m** mean (3.35-6.65) |
| rotor aero power | **15.065 MW** | **13.17 MW** (single blade x3) |

The reference is at the official rated point; our side sits at ~1.11x thrust and ~0.88x torque per blade
with a +-28 % swing, so a torsion residual measured there would confound the realization question with a
different aeroelastic state.

### Verdict: the hand-back to #16

The cheap rung still cannot decide the activation question, but the list is shorter and better aimed
after the arbiter's first run:

1. **Our coupled answer is not a state.** `A` and `B` stop on the load maximum of a sustained ~5 s cycle,
   and the activated side has no window at all (5 s only).
2. **The reference is itself a window mean** with a +-0.6 deg torsional limit cycle about its band value.
3. **The two sides are not at the same loading** (~1.11x thrust and ~0.88x torque per blade, 13.17 against
   15.065 MW, +-28 % swing).
4. **The one beam reference available for the coupled field disagrees with our shell in sign and by ~8x**:
   with the field's own internal torque `M_z(z)` (nose-down positive, +0.56 MN.m at the root at t = 15 s)
   and the deck's `GJ`, a beam twists `+5.09 deg` (band mean, `+12.7` at 103.8 m) while our shell reads
   `-0.65` (frozen) / `-0.28` (chord). This is **not** an estimator problem (the control validates the
   estimators against the beam at 0.94) and it is **not** a stiffness problem (the same control says
   0.94): the aero internal torque is nose-down and our shell twists nose-up, so the missing term is the
   one the beam reference does not carry either -- the **centrifugal/inertial torsion**, which by this
   reading dominates the coupled blade's torsion path. That is the next thing to measure, not the
   comparand.

   > **Corrected 2026-10-10 by T7.** Measured, it does not dominate: the centrifugal/inertial path carries
   > **0.1-0.4 %** of the aero axial moment and **6-16 %** of the aero's twist contribution. The frame mix
   > diagnosed in §T7 is exactly what would have made it look otherwise. See §T7.

So the arbiter's order changed: **(a)** quantify the centrifugal torsional moment on this mesh and check
its sign and size against the aero torque above -- if it dominates, the comparison is a different
question than the one T2 posed; **(b)** only then re-open the comparand, whose only remaining live issue
is the outer-span estimator divergence (98-104 m); **(c)** the settled activated run at campaign scale is
still needed for any of it to become a coupled number; **(d)** the reference's +-0.6 deg cycle stays the
tolerance floor. The activation decision still sits where the 2026-10-10 branch put it: activation off,
#16 open. Item (a) is now done: its answer is §T7 (and it is not the centrifugal term).

## T6 — the arbitrer's first run: a control, and a beam reference that refuses (2026-10-10)

Probe: `$SCRATCH/bfs16/wf_p2b_diag/probe_estimator_arbiter.py`; log `logs/tmp_p2b_arbiter_fixed.txt`.

**The control, where the answer is known.** `tools/run_s7_torsion.py::run_torsion_case` on the campaign
mesh (0.25 m) applies a prescribed tip couple of `1000 N.m`; the beam answer is `M * integral(1/GJ)` from
the BeamDyn blade deck. Four estimators of the section rotation, ratio to that beam over the 0.3-0.9 band:

| estimator | mean estimator/beam | min .. max |
|---|---|---|
| `section_twists_deg` (the S-7 / T2 construction) | **+0.9396** | +0.79 .. +1.24 |
| affine-fit omega (`_ring_kinematics`) | +0.9932 | +0.80 .. +1.40 |
| rigid-only fit (`rigid_rotation`) | +0.9395 | +0.79 .. +1.24 |
| chord-line rotation (unit-tested against the same control) | +0.9274 | +0.73 .. +1.22 |

That reproduces the recorded S-7 anchor (0.939603) exactly, and it is what caught the sign bug of the
chord implementation described in §T5-3. The instrument is now controlled.

**The coupled field, with the same beam machinery.** The internal torque profile comes from the run's own
aero field (`M_z(z)`, cumulative outboard moment about the span axis, nose-down positive per the sign
convention); the beam twist is `integral_0^z M(z')/GJ(z') dz'`, the S-7 construction with a varying
moment. At t = 15 s: `M_z` +0.5565 MN.m at the root, +0.0076 near the tip; beam band value +5.0946 deg
(+12.69 at 103.8 m). Our shell: frozen -0.6545 deg, chord -0.2761 deg band mean. At t = 25 s: beam
+2.0025 deg, frozen -0.8369, chord -0.6804.

Read with care, because three things are wrong with this comparison and only one of them is a defect:
the beam reference carries **no centrifugal or inertial torsion** (so it is only the aero path), the
`GJ` of the deck's outermost stations is degenerate (the S-7 helper already excludes the last station,
and the remaining taper still weights the outer span heavily), and the shell's own model is a shell.
What it establishes is narrower than it looks and still useful: **the aero internal torque is nose-down
and our shell answers nose-up**, so on this load case the shell's section rotation is not produced by the
aero torque at all -- something bigger and opposite acts on the torsion path. The candidate is the
centrifugal term (`include_centrifugal: true` in the case), which a beam comparison of this form cannot
arbitrate because it is missing on the beam side too.

> **Note added by T7 (2026-10-10).** The numbers above were computed with the saved force field used
> as-is against rotating-frame coordinates. That is a frame mix (§T7), but for the aero field it is
> almost harmless: 99.7 % of the aero force is axial (the rotation axis `y`), so a rotation about `y`
> leaves it invariant. Under the frame-correct field the same instrument gives `M_z = +0.5414` instead of
> `+0.5565 MN.m` at 1.4 m and a beam band mean of `+5.0007` instead of `+5.0946 deg` at t = 15 s -- a
> 2-3 % shift, not a sign flip. The observation below therefore stands. What the mix **would** have
> destroyed is the measurement §T7 was asked for: on the same tolerance it reports `-0.4787 MN.m` of
> centrifugal axial moment where the true value is `+0.0044`.


## T7 — the centrifugal torsion, measured: it is not the missing term (2026-10-10)

Probe: `$SCRATCH/bfs16/wf_p2b_diag/probe_centrifugal_torsion.py`; logs
`logs/tmp_p2b_cf_torsion_n40_beam.txt` (and `..._basefix_n40.txt` for the `n_slices` sweep). Every number
is read from the runs' own saved fields and the production classes; nothing is re-derived from a
reimplementation. The four load-bearing numbers were independently re-derived from the raw `.vtu`/`.npz`
by a second reader and all four reproduced exactly.

### The frame of the saved fields, and why it decides the answer

`fields.vtu` `points` are the **rotating** frame (reference mesh + `U`), but the step callback writes
`F_INERTIAL`, `F_GRAVITY` and `F_TOTAL` **after** `to_inertial(..., theta)` (`rotor.py:2261-2279`), and
`F_AERO` is `f_aero_full_global`. All four are the **inertial** frame -- `F_TOTAL = F_AERO + F_INERTIAL +
F_GRAVITY` holds to 1.5e-12 in that frame -- while the coordinates are the rotating one. The rotation axis
is `(0,1,0)` (the case YAML's `rotation_axis`).

That mix is asymmetric between the fields, and it is the whole story of the wrong hypothesis:

* the aero resultant is 99.7 % axial -- `sum F = (-0.086, +1.132, 0) MN`, axial meaning the rotation axis
  `y` -- and a rotation about `y` leaves it invariant, so the mix moves its blade-axis moment by ~3 %
  (`+0.5565` -> `+0.5414 MN.m` at z = 1.4 m at t = 15 s) and the beam twist derived from it by 2 %
  (`+5.0946` -> `+5.0007 deg`);
* the centrifugal force lies **entirely** in the rotation plane (`r_perp = (x, 0, z)`, so `F_y` is zero
  exactly), and the rotation moves all of it: taken as saved against rotating coordinates it reports
  **`-0.4787 MN.m`** of blade-axis moment at t = 5 s, where the correctly transformed field carries
  **`+0.0044 MN.m`**. The frame mix *invents* the missing opposite-sign term the hypothesis was looking
  for.

Controls that pin the frame down, all on the saved data (`base_fix`, t = 5 s, `theta = 3.953171 rad`):

| control | result |
|---|---|
| `F_GRAVITY = m g`, `g = (0, 0, -9.81)` | total **70.7892 t**, the blade mass; it also yields the nodal masses (`F_x`, `F_y` zero to 1e-14) |
| `to_rotating(F_INERTIAL)` vs `m omega^2 r_perp` | residual **127 N of 9992 N = 1.27 %** (velocity-dependent Coriolis), rotating-frame sum **`(-1.9e4, 0, +1.19644e6) N`** -- span-positive, `F_y = 0` exactly |
| frame handling of the moment: `R M_rotating` vs `M_inertial` | **7.9e-07 N.m** against a 5.7e7 scale |

### The axial moment each path carries

Cumulative outboard moment about the blade span axis, taken about each section's own ring centroid
[MN.m], `base_fix` t = 5 s, frame-correct:

| z [m] | AERO | INERTIAL | GRAVITY | TOTAL |
|---|---|---|---|---|
| 11.7 | +0.2570 | +0.0044 | -0.0733 | +0.1881 |
| 35.1 | +0.7018 | -0.0029 | -0.1121 | +0.5867 |
| 70.2 | +0.5354 | -0.0012 | -0.0464 | +0.4878 |
| 105.3 | +0.0867 | -0.0000 | -0.0012 | +0.0855 |

**The centrifugal/inertial path carries 0.1-0.4 % of the aero axial moment** (`|−0.0029| / 0.7018` at
35.1 m). Gravity, not the centrifugal term, is the second contributor: `-0.1121 MN.m`, 16 % of the aero at
that station, and it changes sign with azimuth (below).

### The relative weight in the torsion path

Linear static solve, material `K`, clamped root, on the campaign mesh (0.25 m, index-wise identical to
the run's own `solid_mesh.vtu`), each frozen field **alone** rotated back to the rotating frame; band mean
over `0.3-0.9 * 117 m` of `section_twists_deg` at **`n_slices = 40`**, the recorded S-7 configuration
(the control reproduces **`+0.9396`** on this same mesh):

| t [s] | theta [rad] | AERO | INERTIAL | GRAVITY | TOTAL, static | coupled run's own `U` | static/coupled |
|---|---|---|---|---|---|---|---|
| 1 | 0.791 | -1.0568 | -0.0606 | +0.2337 | -0.8836 | -0.8673 | 1.019 |
| 5 | 3.953 | -0.4530 | -0.0659 | -0.2381 | -0.7570 | -0.7429 | 1.019 |
| 15 | 11.860 | -0.4031 | -0.0637 | -0.1938 | -0.6605 | -0.6545 | 1.009 |
| 25 | 19.766 | -1.0519 | -0.0614 | +0.2584 | -0.8549 | -0.8369 | 1.022 |

Superposition is exact (the band means sum to `TOTAL` to 4 decimals), so this is a decomposition and not
an approximation of it.

Three results, in order of how much they change #16:

1. **The centrifugal/inertial torsion is 6-16 % of the aero's twist contribution and ~8-10 % of the total**
   (`-0.061 .. -0.066 deg` against the aero's `-0.40 .. -1.05`). It is neither negligible nor the missing
   term; the phrase to retire is "dominates the coupled blade's torsion path".
2. **Gravity is the second path and it flips sign with azimuth**: `+0.234 / -0.238 / -0.194 / +0.258 deg`
   at t = 1 / 5 / 15 / 25 s, i.e. 26-32 % of the total. Most of the azimuthal swing of our coupled twist
   is gravity, not the realization. (`t = 1` and `t = 25` sit at nearly the same azimuth three rotor
   periods apart, and their gravity terms agree to 10 %.)
3. **The static answer to the frozen total load reproduces the coupled twist to 1-2 % at every sampled
   instant** (last column). At these instants the coupled section twist *is* the quasi-static response to
   the instantaneous applied load field; the dynamic and inertia bookkeeping add ~1-2 %.

### What still refuses, and what is now excluded

With the frame handled correctly, the beam reference `integral M_z/GJ` over the **aero** moment gives
`+6.69 / +6.42 / +2.44 deg` at t = 5 / 15 / 25 s against the shell's own static answer to that same aero
field, `-0.45 / -0.40 / -1.05 deg`: **opposite sign, 2.3x to 16x in magnitude**. T6's core observation
survives the frame fix -- the applied axial aero moment is not what sets the shell's section rotation --
and the centrifugal term is now excluded rather than hypothesized. Candidates that remain, none measured
here:

* the **geometric bend-twist coupling** of the pre-twisted blade under the large flapwise load, which acts
  through the section's rotated principal axes and not through `M_z`;
* the **load application point**: the aero resultants are applied to the shell nodes, so the moment about
  the section's *shear centre* (offset from the centroid by the composite layup) differs from the `M_z`
  above -- the suspect the 2026-09-24 parity audit already named first;
* the beam reference's own `GJ` weighting, whose outermost stations are degenerate.

### Two traps this cost

* **`n_slices` is not cosmetic.** On the same coupled field at t = 15 s the band mean of
  `section_twists_deg` is **`+1.2425 deg` at `n_slices = 9`** and **`-0.6545 deg` at `n_slices = 40`**
  (13 m against 2.9 m bands; a wide band mixes the bending slope into the rotation). The S-7 control
  barely notices (`0.9541` against `0.9396`), so a torsion-only control does **not** certify the estimator
  on a deflected blade. Any quoted section twist must state `n_slices`; 40 is the recorded configuration.
* **A frame mix can look like physics.** See above: it fabricated exactly the term the hypothesis named,
  at the right order of magnitude and the right sign.

### Verdict

The centrifugal torsion is measured: small (6-16 % of the aero path, 0.1-0.4 % of the aero axial moment),
consistently nose-up with the aero, and not what makes the shell answer opposite to its own aero torque.
#16's position is therefore where T5 left it minus one candidate: the cheap rung still cannot decide, the
settled activated run is still missing, and the comparand's live issue is the refusal of the beam
reference against the shell's response to the **same** aero field -- a load-application / bend-twist
question, not a centrifugal one.


## T8 — the residual is the flapwise path, and the S-7 tool under-applies its torque (2026-10-10)

Probe: `$SCRATCH/bfs16/wf_p2b_diag/probe_aero_torsion_split.py`; log `logs/tmp_p2b_aero_split.txt`. Same
apparatus as T7 (material `K`, clamped root, campaign mesh, `n_slices = 40`), same production classes.

T7 left one question: on the same frozen aero field the beam `integral(M_z/GJ)` gives `+6.42 deg` at
t = 15 s while the shell's own static response to that field gives `-0.40 deg`. Two things had to be
settled before that could be read as anything at all.

### 1. The sign chain, closed

A positive axial moment must give a positive `section_twists_deg`, or nothing else here is legible. The
S-7 tip couple is the known case, and rebuilt **inside this apparatus** (my `_assemble` + `spsolve`, my
moment instrument) it reads `+897.7774 N.m` and the shell answers `+0.011095 deg` against a beam
`+0.010604 deg`: **positive in, positive out**, ratio `+1.0466`. Also settled on the way: the two
assembly paths are the same object -- `StaticLinearSolver` (`run_torsion_case`) and
`_assemble` + `spsolve` give the identical band mean on the same load, to six decimals.

### 2. A defect in the S-7 tool, and it moves a recorded anchor

`tools/run_s7_torsion.py::run_torsion_case(mesh, props, torque)` builds its couple with
`denom = 2 * sum(x_off**2 for x_off > 0)`, which delivers `sum(x_off * f_y) = torque` only when the
ring's chordwise node distribution is symmetric. The tip ring has 16 nodes and is not: the applied
couple is `0.897777 * torque`. Measured two independent ways (the tip-centroid sum and the moment
instrument at 35.1 m): `run_torsion_case(..., 1000.0)` applies **897.7774 N.m**.

That silently biases every `estimator / beam_twist_profile_deg(torque, zs)` ratio in the record:

| ratio | value |
|---|---|
| `mean(frozen / beam[1000])` -- the recorded anchor | **+0.939603** (reproduced bit-exact) |
| `mean(frozen / beam[897.7774])` -- load-correct | **+1.046588** |
| ratio of band means | +0.912504 |

So the anchor means the shell twists **4.66 % more** than the BeamDyn beam under the same moment: the
shell's effective torsional stiffness is ~4.5 % **lower**, not 6.4 % higher. The estimator is still
controlled (within 5 % of the beam), so T6/T7's use of it as a *control* stands, but the direction of
the recorded S-7 statement does not. **Fixed 2026-10-10, commit `72f64de`** (detail: `odd/tasks/s7-torsion-ratio.md` §E7): `tip_couple()` is now the single construction and normalises by the full second moment, the applied-moment test asserts exactness instead of a ±30 % window, and the corrected convergence record converges to `1.0390` -- the shell is `~3.8 %` softer globally while S-1's sectional stays `+23.9 %` above, so sectional and global now disagree in sign. Two things stay with the maintainer: store row 34 still carries the old direction, and the #20 closure rests on the claim this reverses.

### 3. Where the residual lives: the flapwise path, and the shell is not beam-shaped there

The aero field split by direction, each part solved alone, each with its own beam reference
(`M_z` at 35.1 m in MN.m; band means in deg):

| t [s] | variant | `M_z`(35.1) | beam | shell band | shell profile at 35.1 / 70.2 / 105.3 m |
|---|---|---|---|---|---|
| 5 | AERO | +0.5568 | +6.6933 | -0.4530 | +0.048 / -0.343 / -1.395 |
| 5 | **AXIAL** (`F_y` only) | +0.5384 | +6.5264 | **-0.4089** | +0.058 / -0.330 / -1.195 |
| 5 | INPLANE (`F_x, F_z`) | +0.0184 | +0.1669 | -0.0441 | -0.010 / -0.013 / -0.200 |
| 15 | AERO | +0.5187 | +6.4167 | -0.4031 | +0.065 / -0.347 / -1.137 |
| 15 | **AXIAL** | +0.5454 | +6.6178 | **-0.4095** | +0.060 / -0.326 / -1.224 |
| 15 | INPLANE | -0.0267 | -0.2011 | +0.0064 | +0.005 / -0.021 / +0.087 |

`F_y` is the thrust -- along the rotor axis, perpendicular to the blade span -- so the split says the
whole residual sits in the **flapwise distributed load**: it carries 96-97 % of the aero axial moment
and produces 90-100 % of the shell's twist, and the in-plane part is negligible. The two columns at the
right then choose between the readings:

* it is **not the load application point on its own**: the axial moment is `sum(x * F_y)`, so it already
  contains the chordwise eccentricity of the thrust line, and the shell does receive it -- it just does
  not answer it as a beam does;
* the shell's twist is **not beam-shaped**: positive inboard (`+0.06 deg` at 35 m), strongly negative
  outboard (`-1.2 deg` at 105 m), against a monotone positive beam reaching `~+12 deg` at 104 m. That is
  the signature of the cross-sectional distortion the arbiter was explicitly *not* built to bound (T2,
  item d; `distortion/|omega| = 1.6728` on the rated path), not of a wrong moment arm.

### Verdict

The residual is the flapwise path on a closed section whose section rotation a beam reference does not
describe -- not the centrifugal term (T7) and not the load application point as such. The one
measurement that discriminates what remains: apply the aero's own `M_z(z)` as a **pure distributed axial
moment** (zero net force) and compare against `integral(M_z/GJ)`. If the shell reproduces it, the
shell's torsion is sound and the residual is the bend-twist / distortion coupling; if it does not, the
shell's response to a *distributed* moment differs from the tip couple the control validates on.


## Traps

- `scripts/aeroenv.sh` for anything importing `aeroelast`; OpenFAST itself needs its own env
  (`conda-envs/openfast`) and ROSCO's `libdiscon.so` for the rated controller.
- The case dirs reach the model tree through `../IEA-15-240-RWT/` — a copy that forgets that
  relative path fails in setup, not in the solver.
- `NNodeOuts = 0` is the default in the shared `_BeamDyn.dat`: a re-run without editing it
  produces a big file with no torsion in it, which reads exactly like a successful run.
- `openfast_toolbox.io.FASTOutputFile` reads `.outb`; use its `channels`/`data` attributes, not
  `channel_names` (not present in the installed version).
- `rtk` hides and repeats lines: verify listings with counts and read from a file, as used here.
- The tree is shared with another session: `git add -- <paths>` **and** `git commit -- <paths>`.
- `smoke_fix_results/base_fix` and `bfs16/A` are **the same run**: the first 5 s agree to 6 digits. Do not
  count them as two measurements of the min-norm realization.
- On a distorting shell, "the section twist" is not unique: `section_twists_deg`, the affine fit's
  rotation and the chord-line rotation are three different numbers on the same ring, and here they
  disagree in sign. Name the estimator, never quote one as *the* twist (the same discipline as "never
  widen a pass band"). `n_slices` belongs to the name: at 9 bands the band mean of the coupled field at
  t = 15 s is `+1.2425 deg`, at the recorded 40 bands it is `-0.6545 deg` (T7).
- **`tools/run_s7_torsion.py::run_torsion_case` under-applied its torque by 10.2 %** on this mesh: the
  couple normalization (`2*sum(x_off**2 for x_off > 0)`) assumes a symmetric ring, and the 16-node tip
  ring is not (T8). Requesting `1000` applies `897.7774 N.m`. Every `estimator / beam_twist_profile_deg(torque)`
  ratio is therefore 10.2 % low, and the recorded `0.939603` anchor means `1.046588` load-correct.
- The saved force fields and the saved coordinates are in different frames. `fields.vtu` `points` are
  the rotating frame; `F_INERTIAL`, `F_GRAVITY`, `F_TOTAL` and `F_AERO` are the inertial one
  (`rotor.py:2261-2279`). The mix is harmless for the aero field (99.7 % of it is along the rotation axis)
  and destructive for the inertial one (all of it lies in the rotation plane): it invents `-0.4787 MN.m`
  of centrifugal axial moment where the frame-correct value is `+0.0044` (T7). Rotate to the rotating
  frame before pairing a field with the coordinates.
- The A and B runs stop at t = 5 s, which is the load maximum of the ~5 s cycle: a phase, not a mean.
- `RotThrust` is kN and `RotTorq` kN-m in this deck, and `TipDxc1`/`OoPDefl1` are `INVALID` under
  `CompElast = 2`; the blade-1 nodal **force** channels are not written, so the reference's per-blade
  load split is the rotor channel divided by 3, and it is stated as such.

## Commit plan (work units)

`docs(odd):` T1+T2 (this file), then one commit per task as it lands. Branch
`integrate/origin-main-2026-09-30`.
