# L5 two-way T5 (odd/tasks/l5-two-way.md S5 S6 S7, L12) - artefacts

Frozen source: `git archive d413157e620247a53e562669b79a99ef2903437a src` (HEAD of feat/windio2-support at launch; no `src/_aeroelast` shim, compiled `_aeroelast` from the venv), at `$SCRATCH/tmp/l5_t5/d413157e`.
Production path: `aeroelast` (solid, `LinearDynamicFSIRotor`, K + K_G + K_SP) + `aeroelast-bem-fsi` over preCICE (parallel-implicit IQN-ILS, dt 0.01 s, max-time 60 s, 7.56 rpm, 10.59 m/s uniform, tilt -6 / precone -4, tower and wake off, gravity off).
`deformed_twist/radius/precurve` true; twist weights `skin_arc` (participant log); min-norm = `wall_flow_realisation: false` (log line "strips use the minimum-norm distribution"), wall-flow = true (log "enabled"; strip 39 z=92.436 falls back, 1 of 53).
Mesher (both participants, no env override reaches it): `GmshBladeMesh yaml=IEA-15-240-RWT.yaml sizing=chord-scaled chord_divisions={20|30} span_aspect=1 min_band_elements=2 min_band_fraction=1 skin_reference=mid eta_bounds=(0.0, 1.0)`; coupling mesh allOuterShellNods: N20 33091 nodes / 33119 elements, N30 70681 / 70722.

| run | SLURM | run dir | note |
|---|---|---|---|
| n20 (principal, min-norm) | 11773760 | `$SCRATCH/l5_twoway/t5/n20-11773760` | complete, 6000 windows, exit 0/0 |
| n20wf (wall-flow, load-introduction band) | 11773761 | `$SCRATCH/l5_twoway/t5/n20wf-11773761` | complete, exit 0/0 |
| n30 (mesh band, min-norm) | 11773762 | `$SCRATCH/l5_twoway/t5/n30-11773762` | DIVERGED at t = 56.46 s, cancelled; report cut at 56.40 s |
| rigid twin (zero displacement, production participant) | login node | `logs/l5_twoway/t5/rigid_N20.json` | mesh-independent by construction (same 53 strips; checked against the N30 sectional csv) |
| pilot | 11773732 (cancelled: precice-config path), 11773743 (1 s, exit 0/0) | | timing: ~1.6 s/window N20, 2 coupling iterations at steady state |

Final report: `report.md` / `report.json` (`report_n20_only.*`, `report_interim.*` are earlier partial-data passes, superseded).
Regenerate: `scripts/aeroenv.sh python tools/l5tw_t5_report.py --out logs/l5_twoway/t5/report --run n20=<dir> --run n20wf=<dir> --run n30=<dir> --t-end n30=56.40 --rigid n20=logs/l5_twoway/t5/rigid_N20.json --principal n20 --band-wf n20wf --mesh-band n30`.

## N30 divergence (finding, not fixed here)
Steady 1P-periodic solution from ~12 s; at step 5646 (t = 56.46) the Rust hot loop triggered a K_G(u) rebuild (`rotor_fsi.rs:575-584`: |def_ratio - def_ratio_at_last_rebuild| = |0.0219 - 0.0119| = 0.0100 > `kg_deflection_rebuild_rel_high` 0.01, default `rotor.py:475`), 62 s refactorisation, then the IQN iterates leave the steady state (max_disp 14.3 -> 18.6 m within a window; def_ratio 2.9-15.9 at steps 5647-5654), thrust 2.25 -> 0.3 MN at 56.49 s. N20 and N20wf rebuilt only at steps 1 and 4 and never again. Whether the rebuild itself or the IQN overshoot is the cause is not isolated.
