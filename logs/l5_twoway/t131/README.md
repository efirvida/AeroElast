# L5 T131 (odd/tasks/l5-two-way.md L287): PRE-SET of the Zhou-configuration coupled runs on the corrected mesher, flat cut, N20 and N30

**Specs.** S5, S6, S11, S14, S15, S22. **Decision implemented.** User, 2026-12-26: "Sí, N20 y N30" to "¿Lanzo ahora la corrida en configuración Zhou sobre el mesher corregido con flat_cut y carga muerta, sin esperar a la decisión de follower?" (S22, L287).
**Status.** Written before any coupled run of this task exists; never edited after its hash is taken (`preset_sha256.txt`, `preset_time.txt`). Corrections go to a new hashed addendum, written before the number they concern is read.

## 1. What is measured

The rows Z1 - Z9 of T71 against Zhou et al. 2025 (Energy 336:138488), exactly as `logs/l5_twoway/t71/README.md` section 2 defines them (quantity, read, reference value, tolerance): Z1 - Z4 and Z7 - Z9 at 5 % (S5) with the spread reading of that section; Z5 / Z6 (flexible minus rigid, % of rigid, CCBlade's integral, the definition Zhou's table allows) by attribution with the 0.2 pp resolution and no PASS / RED by percentage (L185 (1), S13). No row, reference, band or class is added or changed here. S14 stands: Zhou's fluid and structure methods both differ from ours; a red row is reported with its cause or as NOT SHOWN.

What changes against T71 (run 11792251, N20 only): the mesher (corrected, f7f18809), the code revision (the frozen T126 code, commit 137b3dff, instead of the T69 snapshot 1d906bfa), the twist read that feeds the BEM (`flat_cut` instead of `ring`), and a second mesh. Z9a is "the production tip strip": here it is read with `flat_cut` where the strip has a cut; the ring read of the same field is listed beside it, labelled.

## 2. Two runs

| run | mesh | case |
|---|---|---|
| zhou_n20 | N20 | the `case/` of run 11792251 (T71: tilt 0, precone 0, straight structure, gravity ON, deformed_presweep true, dead load) + the one line `twist_estimator: flat_cut` |
| zhou_n30 | N30 | the same + `chord_divisions` 30 in both yamls |

Dead load (no follower key): the production direction at the time of submission. If the user later chooses the follower (T129), these runs are repeated with it; they are then the dead-load column, not discarded.
Mesh the code builds (the job prints it): `GmshBladeMesh yaml=IEA-15-240-RWT.yaml sizing=chord-scaled chord_divisions=N span_aspect=1 ... skin_reference=mid tip_cap=True web_min_thickness=0.001`, fluid and solid alike, no environment override. Convergence evidence for THIS configuration: none before these runs; N20 against N30 is a difference at two meshes (S6: 1 % on values, 0.2 pp on deltas), not a convergence proof.
Rigid twins: one per mesh from the run's own `case/fluid.yaml`, on the frozen code.

## 3. Known before the runs (T71, pre-fix mesher, ring read, N20), so that no hit is read as a prediction

Z1 2.5445 MN (+0.57 %), Z2 16.3957 MW (+1.77 %), Z3 2.2508 MN (+2.31 %), Z4 15.2730 MW (+3.48 %): PASS. Z5 -11.5427 % (gap +1.501 pp), Z6 -6.8471 % (gap +1.533 pp): resolved gaps, cause not measured. Z7 +13.7782 m (-0.59 %): PASS. Z8 -1.3919 m (-14.09 %): RED. Z9a -3.7636 deg (-4.54 %): PASS; Z9b -3.3320, Z9c -3.3156 deg: RED.

**Prediction.** From T128 against L216 (deck configuration, same change of mesher and read): flexible power and thrust moved by about +0.2 % and +0.4 %, the flexible-minus-rigid deltas by about +0.2 pp (torque) and +0.4 pp (thrust) toward zero. Carried here: Z3 and Z4 stay PASS (Z4 near +3.7 %), Z5 and Z6 gaps grow to about +1.9 and +1.7 pp, Z8 stays RED. HIT = same class for Z1 - Z4, Z7, Z8 and Z5 / Z6 gaps within 0.2 pp of the predicted; MISS otherwise, reported with its size.

## 4. Health gates, before any reading

Those of `logs/l5_twoway/t126/README.md` section 4 with this task's names (`T131 PROOF OK`, `T131 <case> COMPLETE`, case diff True, SLURM COMPLETED 0:0; `tools/l5tw_t61_health.py --windows 6000`; drift <= 1e-4 with the 1P of gravity treated as T71 section 5 treats it; `bem_root_failures.csv` present; the `flat_cut` line of `fluid.log` and its fallback strips listed). A run that fails one is reported with its numbers and none of its rows is read.

## 5. What the result may and may not say

The Zhou rows on the accepted configuration at two meshes, each with its class under T71's own rule. Not: a new band; a row "explained" without a measurement; anything about which code is right (S14).
