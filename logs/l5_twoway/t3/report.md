# L5 two-way T3 / S3: OpenFAST reference with a SONATA BeamDyn blade

Date 2026-12-04. Source repo HEAD a7892369 (+ untracked T3 tools). OpenFAST v5.0.0 (`conda-envs/openfast/bin/openfast`), decks `$SCRATCH/l5_twoway/t3/{common,flex,rigid}` (manifest.json there).

## Input (S3)
- SONATA table `logs/l3v2/p7n71/sections/sonata_yaml.json` (l3-v2-closure L117/T71): SONATA 2026 + ANBA4 on `tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml`, mesh 400, 26 deck stations, station 0.55 interpolated (0.50/0.555), **K and M from the same run**, deck frame.
- Variant: **SONATA's own TE adhesive** ("full 6x6", the `sonata_yaml.json` table). Reason: L118 (T72) shows the yaml lists the adhesive material but no bonded-TE layer, so the "yaml as written" TE is ill-posed (solid D_F z55 0.324 as written vs 0.068 closed) and the adhesive-closed models represent the blade; the shell is insensitive to it; the L117 comparisons (BD(SONATA) vs deck, shell vs SONATA +2.7 % tip twist) and S6 ("SONATA arbitrates") are all on this variant. "As written" (BeamDyn linear tip twist -6.30 deg, +155 %) was NOT run: judged not ambiguous.
- Blade file `IEA-15-240-RWT_BeamDyn_blade_sonata.dat` (this dir): deck v5 header (mu 0.00299/0.00219/0.00084 deck damping, modal-damping block), SONATA K, M at the 26 deck stations; BeamDyn primary file (50 key points = reference axis, initial twist, order 10, trapezoid refine 2) unchanged from the L9 flex deck. Writer `tools/l5tw_t3_blade.py`, test `tools/tests/test_l5tw_t3_blade.py` (6 tests: round trip K/M rtol 1e-14, deck station grid, symmetric + positive definite, v5 header, rejection of non-PD and asymmetric input without writing).

## Sanity before coupling (BeamDyn alone, same primary file; `sanity.json`)
| | deck | SONATA | SONATA/deck |
|---|---|---|---|
| 1st flap Hz (0 rpm, OpenFAST linearisation) | 0.5453 | 0.5127 | -6.0 % |
| 1st edge | 0.7107 | 0.7197 | +1.3 % |
| 2nd flap / 2nd edge | 1.4658 / 2.1408 | 1.4918 / 2.0747 | +1.8 / -3.1 % |
| 3rd flap / 1st torsion | 2.9507 / 4.1013 | 2.9645 / 4.0835 | +0.5 / -0.4 % |
| tip twist, 1e4 N m tip torque, deg (order 10 r2, as the decks) | 2.573 | 2.725 | +5.9 % |
| same, order 32 r32 | 3.250 | 3.434 | +5.7 % |
| tip flap, 1e4 N flap tip force, m | 0.829 | 0.856 | +3.2 % |
| tip edge, 1e4 N edge tip force, m | 0.345 | 0.406 | +17.7 % |
No unstable eigenvalues. Plausible: the SONATA edge compliance +18 % and torsion +6 % match the L117 differences (BD edge force, twist +20 % under production loads). Finding: the tip twist under a tip torque is dominated by the last stations (GJ falls from 8.7e10 at the root to 7e4 N m^2 at the tip) and depends on the BeamDyn discretisation (deck order 10 r2 2.573 deg; order 10 r32 2.315; order 32 r32 3.250; order 32 r2 did not converge), the same for both blades (ratio 1.059/1.056). The OpenFAST decks run order 10 r2 (L9 settings kept; not tuned).

## Runs (L9 settings: UA_Mod 3, DBEMT 0, tower/wake off, 10.59 m/s, 7.56 rpm, DT 0.01, 60 s; blade file the only change)
Cost on the login node: SONATA flex 132 CPU-s, SONATA rigid 99 CPU-s (stable, below the 1800 CPU-s limit; no SLURM). Deck flex/rigid = the existing L9 outputs re-averaged with the same script (they reproduce L9: P 15.351 MW, thrust 2.18573 MN, torque 19.3908 MN m, tip flap 14.58 m, tip rotation -3.711 deg).

Means over the last whole revolution (7.937 s, t 52.06-60 s) (`means.json`):
| run | P MW | thrust MN | LSS torque MN m | tip flap m | tip edge m | tip rot deg (WM) |
|---|---|---|---|---|---|---|
| SONATA flex | 15.311 | 2.1843 | 19.340 | 15.035 | -1.567 | -3.995 (-0.06973) |
| deck flex (L9) | 15.351 | 2.1857 | 19.391 | 14.583 | -1.324 | -3.711 (-0.06478) |
| SONATA rigid x1e3 | 15.740 | 2.476 | 19.880 | 0.021 | -0.0018 | -0.004 |
| deck rigid x1e3 | 15.740 | 2.476 | 19.880 | 0.020 | -0.0014 | -0.004 |

Drift last/prev revolution (%): SONATA flex P -0.013, thrust +0.008, torque -0.012, tip flap +0.0004, edge -0.155, rotation -0.023 (deck flex: +0.006, +0.002, +0.007, -0.005, -0.059, -0.035). Within-revolution std of the tip channels 1-3 % (1P, the same in both blades); power std per 10 s window 2.9 (start-up) -> 0.157, 0.085, 0.047, 0.026, 0.015 MW: settled.

Flexible minus rigid: **SONATA: power -2.73 %, torque -2.72 %, thrust -11.78 %**; deck: -2.47 %, -2.46 %, -11.72 %. SONATA flex vs deck flex: power -0.26 %, torque -0.26 %, thrust -0.06 %, tip flap +3.1 %, tip edge +18.3 %, tip rotation -3.995 vs -3.711 deg (7.6 % more nose-down).

Rigid twin: the SONATA x1e3 rigid means equal the deck rigid means (P 15.74, thrust 2.476, torque 19.88: identical in the 4 printed digits, resolution about 0.03 %), so the rigid reference does not depend on the blade input; one rigid value serves both. The rigid channel outputs have only 4 digits (OutFmt ES10.3E2), so a delta carries about +/-0.03 pp from the rigid side.

## Findings
- No torsion-flap instability (L7-L8) with the SONATA blade (torsion -6 %, edge +18 % softer than deck): UA_Mod 3 / DBEMT 0 and the deck's mu converge in 60 s, as the deck.
- The blade input moves the thesis delta by 0.26 pp in power/torque and 0.06 pp in thrust; mean torque/power/thrust differ 0.26 % / 0.06 % between the two flexible blades (inside 5 %), tip flap +3.1 %, tip rotation 7.6 % (outside 5 %: the input sensitivity for T5; this is what S3 asked to quantify).
- Not run / not addressed: "yaml as written" SONATA variant; BeamDyn order/refine sensitivity of the OpenFAST means (only the static twist shows it).

Files: `means.json`, `means_raw.json`, `table.md`, `sanity.json`, `IEA-15-240-RWT_BeamDyn_blade_sonata.dat`; tools `tools/l5tw_t3_{blade,sanity,run,report}.py`.
