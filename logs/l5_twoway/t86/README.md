# L5 T86 (S5 S11; `odd/tasks/l5-causal-study.md` H.2 test 5; user approval 2026-12-20, "Sí, correrla ahora"): the T73 recipe on the T71 (Zhou 0 / 0) field with OpenFAST's Zhou-configuration profiles

STATUS: sections 0-7 (PRE-SET) are written BEFORE any tool code of this task, any job or any number of this task exists. Sections 0-7 are never edited afterwards; the results go to `RESULT.md`
and the proposed Log entry to `log_entry_proposed.md` (this directory). One pre-set test, nothing more (user, standing preference, verbatim: "antes cualquier diagnostico estudia bien lo que sucede,
porque seguir rodando casos a o loco solo nos hace perder tiempo"). No Spec, tolerance, band, anchor, store row, registry or known-red file is touched; nothing under `odd/tasks/`, `src/`, `crates/`,
`tests/` is edited; `logs/l5_twoway/t38|t71|t73|t84|t85` are read only; NOT committed.

## 0. The question

Row Z5 (flex-minus-rigid THRUST, % of rigid, Zhou 0 / 0 configuration, N20; ours T71 -11.5427 pp, Zhou -13.0435, gap +1.501 pp) splits into ours-minus-OpenFAST (+1.934 pp) and OpenFAST-minus-Zhou
(-0.433 pp) (`l5-causal-study.md` F.2). The causal study reads the first part as "the same mechanism as D3" (deformation fields of the shell against OpenFAST + SONATA BeamDyn). Test 5 of H.2, quoted verbatim:

> | 5 | **T73 recipe on the T71 (Zhou) field** with OpenFAST's Zhou-configuration profiles (needs a tool extension for the 0 / 0 mesh): band swaps of flap / edge / twist | Z5 = D3 mechanism | W1 + W2 bands move thrust delta by -1.0 .. -1.5 pp against the +1.93 pp ours-minus-OpenFAST part; flap swap -0.2 .. -0.3 pp (**G**, by analogy with D3's -1.33 and -0.24) | a 4-minute static replay job after a tool change (outside this task's surfaces) | only if the user wants Z5 closed beyond "same as D3" |

Question: when OpenFAST's own flap, edge and twist profiles of the Zhou configuration are swapped, one field at a time (twist also by band), into our mean field of the T71 run, does the thrust
delta move by the predicted amounts? This test speaks only to the ours-minus-OpenFAST part (+1.934 pp). It does not speak to OpenFAST-minus-Zhou (-0.433 pp), to the power row Z6, to the cause of the
deformation difference itself, or to mesh convergence.

## 1. Exact inputs (stated before use; AGENTS physics discipline 9)

* **Field (ours)**: `logs/l5_twoway/t71/means.npz` = mean over the four snapshots 54 / 56 / 58 / 60 s of run `$SCRATCH/l5_twoway/t71/n20_zhou00_grav_t71_kgu_false-11792251` (job 11792251 COMPLETED 0:0,
  HEALTHY, T71 README 5 / `health_t61.json`); Zhou configuration tilt 0 / precone 0, straight structure, gravity ON (the 1P gravity fluctuation is cancelled to about 1 % of its amplitude by the four
  snapshots 1.583 rad apart in azimuth, T71 `zhou.md`); production participant of the run's own `case/fluid.yaml`, code = the T69 snapshot `$SCRATCH/tmp/l5_t69/snap` (HEAD 1d906bfa, `.so` md5 8d1ae33a),
  the SAME snapshot the run imported (import proof printed by the job; exit 5 otherwise).
* **Mesh**: N20 chord-scaled merged gmsh mesh of that run: `GmshBladeMesh yaml=IEA-15-240-RWT.yaml sizing=chord-scaled chord_divisions=20 span_aspect=1 min_band_elements=2 min_band_fraction=1
  skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True web_min_thickness=0.001`, 33091 coupling nodes / 33138 elements (T71 README 1.1; no sizing argument or environment override is set or changed by this
  task; the participant is built from the run's own case). **ONE mesh; convergence of any number of this task is NOT shown**: the convergence evidence that exists is for the coned production case and does not
  transfer to this configuration (T71 README 1.1). The rigid twin, the flexible run and the replays all use this one mesh.
* **Instrument**: the T73 recipe (`tools/l5tw_t73_bands.py`, README of T73 sections 1-4): the mean field held fixed, evaluated at 24 azimuths of 15 deg, one field at a time replaced by the reference's,
  rotor value = the participant's CCBlade integral (`res.power` / `res.torque` / `res.thrust`) averaged over the azimuths, D = 100 (flexible - rigid) / rigid against the rigid twin of the SAME job. The band edges
  are T73's, unchanged (`BAND_EDGES` 0.5 / 0.7 / 0.875 r/R; strips of the participant, 53 strips): inboard [0.0328, 0.5), W1 [0.5, 0.7), W2 [0.7, 0.875), W3 [0.875, 1.0]. The new tool
  `tools/l5tw_t86_zhou_bands.py` imports the pure helpers of the T73 tool (bands, masked twist target, effect, rotor change, share, additivity gate, azimuth mean) and carries a copy of its job function
  adapted to this configuration (precone 0: identity cone rotation; CCBlade definition only; carrier and stored values from the T71 / T38 files below). The T73 tool is not edited.
* **Reference field swapped in (OpenFAST's Zhou-configuration profiles)**: run `flex_bem_lc` of T38, `$SCRATCH/l5_twoway/t38/flex_bem_lc/run.out` (OpenFAST v5.0.0 double precision, SONATA BeamDyn blade
  `logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat` sha256 7fd81ce3..., ElastoDyn PreCone 0 / ShftTilt 0, 10.59 m/s uniform, 7.56 rpm, blade pitch 0, **gravity off**, loose coupling ModCoupling 1,
  DT 0.01 s, BEM, 60 s, mean over the last whole revolution (794 samples, ending at 60 s); `logs/l5_twoway/t38/manifest.json` has the sha256 of every deck file). It is the run the stored loose delta
  (-13.477 / -7.058 pp) and the twin of T38 come from. Profiles = BeamDyn node channels `B1N001..051` `TDxr` (flap), `TDyr` (edge), `RDzr` (twist, Wiener-Milenkovic -> deg) at the quadrature arcs (`z_qp`),
  read by the SAME function the T68 / T73 carrier uses (`l5tw_t5d_defs.of_means`). **They are stored as the raw OpenFAST output
  (182 MB) in `$SCRATCH`, and as derived profiles only inside the AeroDyn twin blade file `$SCRATCH/l5_twoway/t38/twin_bem/IEA-15-240-RWT_AeroDyn15_blade.dat`; no profile table of the Zhou configuration is
  in `logs/`.** Producing the table costs one read of that file inside the job (seconds to about two minutes, `tools/l5tw_t86_zhou_bands.py carrier`, written to `logs/l5_twoway/t86/carrier.json`); no OpenFAST run
  is needed. No rated-configuration (coned) profile is substituted anywhere: the T68 `of_sets.json` is used only as a cross-check of `kp` and `z_qp` (same BeamDyn deck), never as a profile.
  * Differences from T73's carrier (`carrier_fo`, the Richardson of DT 0.00125 / 0.0025): no DT series exists for the Zhou configuration (T38 / causal study I: NOT FOUND), so the carrier is the loose DT 0.01
    run, the scheme the causal study F.2 uses for the +1.934 pp part (it carries no time-step artefact in the coned case, L127-L130; not shown for this configuration). Gravity off in OpenFAST, ON in ours: the
    OpenFAST delta moves by -0.036 pp thrust with gravity (`flex_bem_g_lc`, -13.441), well inside every band below; the gravity-on profile is NOT used (one carrier only).
* **Thrust definition: CCBlade's rotor integral (`res.thrust` of the participant, D3 CCBlade), not the nodal resultant at X + U.** Why it is the one comparable with the stored +1.934 pp: (i) the stored ours
  value (-11.5427 pp, Z5) is the per-window csv of the T71 run, i.e. CCBlade's integral, and T71 states that the nodal definition of D1-D3 was NOT measured in this configuration (the nodal tools are written for
  precone -4 / tilt -6 and the coned OpenFAST sets); (ii) the OpenFAST side of the +1.934 is `RtAeroFxh` of the loose run, the rotor aerodynamic thrust, which is the same kind of quantity; (iii) the nodal
  and CCBlade definitions differ by up to 0.06 pp for the flap / edge swaps in the coned T73 table (the displaced-position lever), so a nodal value could not be put against the stored +1.934. The nodal
  definition is NOT measured here (NOT SHOWN). Torque and power are read in the same CCBlade integral (D1 = D2 for fixed omega).
* **Stored numbers this test is read against (all CCBlade / RtAero, none new)**: ours D3 -11.542663 pp, D1 -6.847112 pp (`logs/l5_twoway/t71/zhou.json`); OpenFAST loose `flex_bem_lc` / `rigid_bem_lc`
  -13.477152 / -7.058043 pp (`logs/l5_twoway/t38/means.json`, arithmetic of this task); ours minus OpenFAST **+1.934489 pp (thrust) / +0.210931 pp (power)**; rigid twin of the T71 job
  `logs/l5_twoway/t71/rigid_zhou00_N20_t71.json` (thrust 2.544467 MN, power 16.395659 MW, torque 20.709921 MN m).

## 2. Variants (each = V0, our field, with ONE field replaced by OpenFAST's; nothing else changes)

`flap` (whole span), `edge` (whole span), `twist_whole`, `twist_inboard`, `twist_W1`, `twist_W2`, `twist_W3` (the twist swapped only at the strips of the band; target = OpenFAST's `RDzr` at the strip
inside the band, ours elsewhere), all exactly as in T73 section 2 (the measured ring-estimator gain and the residual correction of T68 run 5). The axial variant and the all-fields variant are not run. 9 evaluations
of 24 azimuths (rigid, V0 and the 7 variants). One job.

## 3. Predictions (quoted; basis tag **G**, no arithmetic behind the ranges beyond the analogy named)

Both are effects on D3 (thrust delta, pp of rigid; variant minus ours), CCBlade integral, N20:

* **P1**: W1 + W2 band swaps together (sum of the `twist_W1` and `twist_W2` effects) move the thrust delta by **-1.0 .. -1.5 pp** (against the +1.934 pp ours-minus-OpenFAST part).
* **P2**: the flap swap moves the thrust delta by **-0.2 .. -0.3 pp**.

Basis (**G**): by analogy with D3 of the coned production field, T73 `table.md`: W1 + W2 = -0.8399 + -0.4934 = **-1.333** and flap **-0.238** (NODAL), CCBlade -0.8456 + -0.4973 = **-1.343** and flap **-0.3055**.
Disclosed now so that a miss or a hit is read for what it is: the band of P2 was written from the nodal analogue; the CCBlade analogue of the same recipe on the coned field is -0.3055 pp, i.e. 0.0055 pp
OUTSIDE the quoted band of P2 on its own recipe. Nothing is changed in the bands.
Not predicted (reported, no class): the edge swap, `twist_inboard`, `twist_W3`, `twist_whole`, torque / power effects, shares.

## 4. Disclosed as already seen (so that a hit is not read as a prediction)

* T73 on the coned field (nodal / CCBlade, D1 = D2 / D3): flap -0.447 / -0.238 and -0.503 / -0.3055; edge -0.118 / -0.022 and -0.062 / -0.0223; W1 -0.234 / -0.840 and -0.241 / -0.846; W2 -0.139 / -0.493 and
  -0.145 / -0.497; W3 +0.659 / +0.766 and +0.674 / +0.772; inboard -0.017 / -0.100 and -0.017 / -0.1005; whole twist +0.270 / -0.667 and +0.271 / -0.671. The causal study's F.2 / H.1 (the +1.934 / -0.433 split).
* T71 and T38 values of section 1. The mean tip values of both fields (T71: flap 13.778 m, edge -1.392 m, production twist at 0.6 / 0.8 / 0.95 R -0.250 / -1.871 / -3.764 deg; `flex_bem_lc`: tip flap 14.495 m,
  edge -1.510 m, tip rotation -3.704 deg).
* NOT seen: any profile of `flex_bem_lc` along the span, any replay number of the Zhou field, any band effect in this configuration.

## 5. Gates (fixed now; a failed gate is reported failed and withdraws what it guards, nothing is retuned)

* **G-R OpenFAST profiles read back** (guards the carrier; computed by the `carrier` step before the replay): the quantities `of_means` returns for `flex_bem_lc` reproduce the stored T38 values of
  `logs/l5_twoway/t38/means.json` `flex_bem_lc.last`: rotor thrust / power / torque, tip flap (`B1TipTDxr`), tip edge (`B1TipTDyr`) within 1e-6 relative, tip rotation within 1e-6 deg, 794 samples; `kp` and `z_qp`
  equal to those of `logs/l5_twoway/t68/of_sets.json` (same BeamDyn deck) within 1e-9; the arithmetic of the quoted split: OpenFAST loose D -13.477 / -7.058 pp (within 0.0005 pp of the printed values) and
  ours minus OpenFAST +1.934 / +0.211 pp (within 0.001 pp). **IF IT FAILS, STOP: the replay is not read.**
* **G-C NO-SWAP CLOSURE** (the T73 G-T73a limits, CCBlade definition): V0, the replay of our mean field with nothing swapped, reproduces the flexible rotor values of the T71 run (last whole revolution of the
  per-window csv, 794 windows 52.07-60.00 s, recomputed by the tool from `bem_report.csv` and checked against `zhou.json` to 1e-9 relative) within **0.2 %** in power / torque / thrust, and D1 / D2 / D3 against the stored
  -6.8471 / -6.8471 / -11.5427 pp within **0.2 pp**. (T73 measured 0.003-0.006 % and 0.003-0.006 pp on a gravity-off field; this field carries a gravity 1P fluctuation of +-5 % in power, so a larger
  closure is possible, and the limit is not widened for it.) **A miss withdraws the reading** (section 6, class "not decided"); the swap numbers are then printed as information only.
* **G-T RIGID TWIN** (T73 G-T73c): the replay with zero displacement equals the stored twin of the T71 job within 1e-4 relative in thrust / torque / power. A miss withdraws everything.
* **G-W TARGETS REACHED** (T73 G-T73b): for every twist variant, at every strip with a ring read (in the band and outside it), the fed twist equals the variant's target within 0.01 deg. A variant that
  fails is withdrawn; a prediction that needs it is then not measured.
* **G-A ADDITIVITY** (T73 G-T73A, CCBlade): the sum of the four band effects against the whole-twist effect within 0.05 pp in D1, D2, D3. A miss is reported as non-additive; P1 (a sum of two separately
  measured band effects) is still evaluated and flagged.
* Information, no gate: the relative spread of CCBlade's integral over the 24 azimuths (expected 0: tilt 0, uniform inflow).

## 6. Reading rules (decided now; applied literally to the CCBlade D3 effects; bands are closed intervals, no tolerance added)

Let x1 = effect(W1) + effect(W2) on D3 and x2 = effect(flap) on D3, both in pp to 4 decimals as in the table.

* **Z5 = D3 mechanism CONFIRMED**: gates G-R, G-C, G-T pass, the variants needed (`twist_W1`, `twist_W2`) pass G-W, AND **both** x1 in [-1.5, -1.0] **and** x2 in [-0.3, -0.2].
* **PARTLY**: not confirmed, gates as above, AND (exactly one of x1, x2 inside its band, OR neither inside but both of the predicted sign (negative) and both inside a factor 2 of the band, i.e. x1 in
  [-3.0, -0.5] and x2 in [-0.6, -0.1]).
* **NOT CONFIRMED**: gates as above and neither condition of PARTLY (an effect of the opposite sign, or outside the factor-2 range of its band without the other being inside its band).
* **NOT DECIDED**: G-C or G-T fails, or a needed variant fails G-W, or G-R fails (then nothing is read). The measured numbers are printed anyway.
* A miss is the deliverable: no band, gate or class is changed after a number is seen. Reported beside the class, not entering it: the share of the +1.934 pp part (`-effect / 1.934489`) for every
  row; the sum of the effects of flap + edge + whole twist against +1.934 pp (information; the single-field effects were additive to 0.002 pp in D3 in T68); the same for power against +0.211 pp (resolved only
  above 0.2 pp, S5 L185 (1)).
* What "confirmed" would support, and what it would not: it would support "the deformation profiles of the shell against OpenFAST's BeamDyn move the thrust delta of the Zhou configuration by amounts
  of the size D3 shows in the coned configuration, the first part of Z5". It would not support: the cause of the profile differences (T68 9.6 / the L3 residuals), the OpenFAST-minus-Zhou part, a coupled
  response (static replay at fixed deformation; the coupled structure would adapt, T73 section 10), mesh convergence (N20 only), or the nodal definition.

## 7. NOT SHOWN before any number exists

Convergence of any number (N20 only, one run, one carrier); the nodal definition in this configuration; the gravity-on profile of OpenFAST; a Richardson carrier for the Zhou configuration (no DT series);
any statement about OpenFAST-minus-Zhou; the coupled response to the swaps; the split of F1 into prebend and radius and of W2 into halves (T73 section 10 limits carry over: the ring-estimator read
at the outermost strips and the sign change of the fed W2 increment); that a share is a cause.

Plan: (a) tool + tests (RED then GREEN), (b) one sbatch (`scripts/slurm/l5_t86_zhou.sbatch`: `carrier` then `run`, in one job, `sequana_cpu_dev`, `--ntasks=4`, `--time=00:19:00`,
TMPDIR under `$SCRATCH/tmp/l5_t86`), (c) `report` on the login node, (d) `RESULT.md`, `log_entry_proposed.md`.
