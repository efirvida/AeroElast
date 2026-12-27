# L5 T18 (odd/tasks/l5-two-way.md T18, L45): isolation of the coupled flap oscillation of T17 on N15. Submission record 2026-12-08; results 2026-12-09 (section Results, odd/tasks/l5-two-way.md L46).

Snapshot = T17's (`$SCRATCH/tmp/l5_t17/snap`, 8be48220, .so md5 3fa1b653...), web_min_thickness 0.001, coned two-way, 30 s (MAXT=30, 3000 windows), dt 0.01, --ntasks=8.
Script `scripts/slurm/l5_t18_run.sbatch` (copy of l5_t17_run.sbatch; extra switches TWIST, RADIUS, ONEWAY, ZETA; prints the diff of the generated yamls against the template).

## Aerodynamic dependence on structural velocity: none
The fluid participant reads only `Displacement` (fsi_participant.py:801), `AngularVelocity` (:687) and `Theta` (:700); `BEMSolver.compute(v_inf, omega, pitch, azimuth)` (engine.py:314) has no
structural-velocity argument; the case precice-config declares no Velocity data (the comment at precice-config.xml.in:76 mentions it, no `<data>` exists). The solid has `send_velocity_to_precice`
(core/config.py:373) but nothing on the fluid side consumes it. No existing key gives a relative-velocity / aerodynamic-damping term -> R5 dropped.

## Keys (generated yaml; default = T17 value)
| key | file:line (template) | default | read at |
|---|---|---|---|
| bem.deformed_twist | fluid.yaml.in:43 | true | fsi_participant.py:913 |
| bem.deformed_radius | fluid.yaml.in:44 | true | fsi_participant.py:912 |
| bem.deformed_precurve | fluid.yaml.in:45 | true (participant default false) | fsi_participant.py:1045 |
| solver.damping.zeta (modes 1-2) | solid.yaml.in:28 | 0.03 | core/config.py:733 |

## Runs (tag: key = value; every other key = T17)
| run | tag | change | job | partition | limit |
|---|---|---|---|---|---|
| R0 | r0 | none (T17 at N15, control) | 11777893 | sequana_cpu | 3:00:00 |
| R1 | r1 | ONEWAY: deformed_twist, deformed_radius, deformed_precurve all false (loads on the undeformed geometry) | 11777903 | sequana_cpu, afterany:11777893 | 4:00:00 |
| R2 | r2 | deformed_twist false | 11777904 | sequana_cpu, afterany:11777907 | 4:00:00 |
| R3 | r3 | deformed_radius false | 11777905 | sequana_cpu, afterany:11777893 | 4:00:00 |
| R4 | r4 | deformed_precurve false | 11777906 | sequana_cpu, afterany:11777907 | 4:00:00 |
| R5 | - | dropped: no velocity channel exists | - | - | - |
| R6a | r6a | zeta 0.03 -> 0.10 (Rayleigh auto: eta_k 2.6486e-2, eta_m 0.37031) | 11777907 | sequana_cpu | 4:00:00 |
| R6b | r6b | zeta 0.20 | 11777908 | sequana_cpu_bigmem (pending; move to sequana_cpu when a slot frees) | 4:00:00 |
Run dirs `$SCRATCH/l5_twoway/t18/<tag>-<jobid>/`; job logs `t18-l5t18_<tag>-<jobid>.out` here.

## N15 gate (job 11777887 sequana_cpu_dev, gate_t17.py; 11777890 diag_variant.py --variant P --v3 --no-newmark, diag_N15.json)
describe(): `GmshBladeMesh chord_divisions=15 span_aspect=1 min_band_elements=2 min_band_fraction=1 skin_reference=mid tip_cap=True web_min_thickness=0.001`.
Full mesh 23070 nodes / 23987 elements (fluid coupling subset 19803 / 19843); fluid and solid agree; GATE OK; floor raises 6 web elements (+0.004849 kg).
K, K+K_G, K+K_SP, K+K_G+K_SP: 0 negative eigenvalues, lowest 10.58 / 11.61 / 10.55 / 11.57 rad^2/s^2; first flap 0.5414 Hz, edge 0.6898 Hz (N20: 0.542 / 0.690), torsion 3.72 Hz. Mass 66334.17 kg.

## Expected Rayleigh rate (N15 etas eta_k 7.9457e-3 s, eta_m 0.11109 1/s from the R0 log; sigma = (eta_m + eta_k w^2) / 2)
flap 0.5414 Hz: -0.1015 /s (zeta 0.0298); edge 0.6898 Hz: -0.1302 /s; at 0.79 Hz (T17 coupled oscillation): -0.153 /s (zeta 0.0308). R1 should decay at about -0.10 /s (e-fold 10 s, 0.05x in 30 s).
R6: zeta 0.10 -> -0.51 /s, zeta 0.20 -> -1.02 /s at 0.79 Hz (x3.33 / x6.67). T17 net +0.031 /s => missing damping ~0.18 /s (zeta_eff ~ -0.037 at 0.79 Hz).

## Analysis
`scripts/aeroenv.sh python -I logs/l5_twoway/t18/analyze.py --md logs/l5_twoway/t18/table.md --json logs/l5_twoway/t18/table.json r0=$SCRATCH/l5_twoway/t18/r0-11777893 r1=... r2=... r3=... r4=... r6a=... r6b=...`
Check on T17 N20 (`n20=$SCRATCH/l5_twoway/t17/n20-11777597`): 6-60 s +0.0301 +- 0.0008 /s (halves +0.031 / +0.021), 0.767 Hz (0.791 / 0.746), mean 11.2 m; windows 12-30 s +0.0308, 20-40 s +0.0373,
30-50 s +0.0321, 44-60 s +0.0100 (T17 README: +0.030, +0.038, +0.031, +0.0087); frequency 0.795 -> 0.741 Hz (T17: 0.793 -> 0.739).

## Results (2026-12-09; table.md / table.json, all seven runs; tip-node flap "Tip Disp Y [m]", fit 6 s to end)
| run | change | sigma 1/s | f Hz | verdict |
|---|---|---|---|---|
| r0 | none (control) | +0.0301 +- 0.0016 | 0.792 | grows, same as T17 N20 (+0.030, 0.79 Hz): not a mesh effect |
| r1 | one-way (all deformed_* false) | -0.108 (6-20 s, per-second p2p) | 0.540 | decays at the Rayleigh flap rate (-0.1015 at 0.5414 Hz, +6 %); then NUMERICAL BLOW-UP at 21.80 s (below) |
| r2 | deformed_twist false | -0.1042 +- 0.0027 | 0.563 | decays at the Rayleigh flap rate: instability gone |
| r3 | deformed_radius false | +0.0403 +- 0.0018 | 0.792 | grows faster |
| r4 | deformed_precurve false | +0.0250 +- 0.0018 | 0.790 | grows slightly slower |
| r6a | zeta 0.10 | -0.1564 +- 0.0083 | 0.791 | decays, but far less than the Rayleigh -0.51 at 0.79 Hz |
| r6b | zeta 0.20 | -0.03 (unresolved, 5.5 cyc, half-amplitude 0.28 -> 0.13 m) | - | overdamped after 4 s |

r1 blow-up: K_G rebuilds at steps 1, 450, 1391, 2175 (def_ratio 3.0e-2, ||K_G||_F 1.660e8); step 2179 ||K_G||_F 5.714e10, def_ratio 5.65e-2;
2181 6.43; 2295 3.96e75, ||K_G||_F NaN -> "KSP did not converge in dynamic solve". Tip 18.84 m at 21.60 s, >1e6 m at 21.84 s. r0 rebuilt only at steps 1 and 623.
Wall: r1 2295 windows in 4 h (TIMEOUT) vs r0 3000 in 1 h 54.
