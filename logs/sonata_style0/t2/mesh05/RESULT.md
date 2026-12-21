# sonata-style0-adoption T2 part B: mesh / style test at mid-span (eta 0.45-0.65) — RESULT

2026-12-20. Pre-set: `README.md` of this directory (sha256 `b1043979851bed390c2092adc5db1ffeb0790f8d9bcc3ceb5ee1585f83720cb0`, `README.sha256` stamped 23:18:36, embedded in `scripts/slurm/sonata_style0_t2_mesh05.sbatch`, which verified it at the start of both jobs: `README.md: OK` in the job logs). The README is not edited. Evidence only: no band, no station accepted or rejected. Nothing committed.

## 0. Verdict in one paragraph

63 of 72 builds succeeded (style 0: 33 of 36; style 2: 30 of 36); the 9 failures are recorded and were not retried: style 0 eta 0.50 at N = 600 and 800 and eta 0.45 at N = 800 (all `UnboundLocalError: tmp_idx`, the error of T2's 0.5 / 800), style 2 eta 0.55 at every N (`InsertKnots`, as stored). **(Q-a) A mesh-converged value exists at 0.45 and 0.50 for GJ (K66), the shear K11, EA and EI_flap, in both styles: the only large step is 200 -> 300 (GJ +9.9 % / +7.0 % at 0.45 / 0.50 in style 0, +7.9 % / +6.9 % in style 2) and from 300 on the steps are <= 0.19 % (EA, 0.21 % at most): mesh 200 is the outlier there (H1 for GJ, and H4: style-independent). It does NOT exist for EI_edge (K44) and the mass M11 in style 0 at 0.45 and 0.50: K44 keeps rising with N (0.50: +1.41 %, +1.95 % from 300 to 400 to 500, builds at 600 / 800 fail; 0.45: +1.33, +0.73, +0.53 % to N = 600), in style 2 the same steps are <= 0.3 % (H2, style-0 specific). At 0.55 and 0.65 style 0 is on a plateau (every step <= 0.2 %); at 0.60 K44 wanders by +-0.3 % without a trend; at 0.555 nothing is on a plateau because of the anomaly.** **(Q-b) The +28 % mass at 0.555 IS visible in the material areas, in ONE material: glass_biax (the web-skin layers) has 0.0436 m^2 at 0.555 against 0.0044 at 0.55 and 0.0035 at 0.60 (mesh 400); the excess 0.039 m^2 x 1940 kg/m^3 = 76 kg/m is the whole mass excess (442.7 against about 366 on the trend); the mass from the cell areas equals M11 to < 1e-4 at every station; it is present at EVERY mesh (M11 449.1 ... 439.4 kg/m for N = 200 ... 800: +29.7 % ... +26.9 % against the yaml) and absent in style 2 at all meshes (+0.1 % ... +0.5 %).** The layer definitions SONATA hands to the mesher are the same at 0.55 / 0.555 / 0.60 (layer table, `areas_s0_m400.json`): the anomaly is in the mesh of the web-skin layers, not in the layup. Not decided: which layer, why at 0.555 (the station is 0.004 after the grid point 0.5510 where the TE-reinforcement taper starts, but the material in excess is not the TE reinforcement), how wide in eta it is (the nearest clean stations are 0.55 and 0.60).

## 1. Jobs and gates

| job | what | partition | state | elapsed |
|---|---|---|---|---|
| 11794580 `s0t2_m05_s0` | style 0: 36 builds (6 stations x N = 200, 300, 400, 500, 600, 800) + 12 area reads (mesh 200, 400) | `sequana_cpu_dev` `--ntasks=1` | COMPLETED 0:0 | 00:09:00 |
| 11794582 `s0t2_m05_s2` | style 2: same | `sequana_cpu_dev` `--ntasks=1` | COMPLETED 0:0 | 00:08:48 |

(Estimates were 11 min and 5 min; the style-2 builds took about 12-16 s per station against the 6 s of the stored style-2 `status.json`; the cause was not investigated.) The second job was submitted when the first ended (4 jobs of the user occupied the submit limit; one at a time). Exit codes are 0 for every process, as always for this driver even when a station failed (`RESULT.md` section 12.3 of the parent directory).

| gate | result | evidence |
|---|---|---|
| G-B1 read-back (style, mesh, yaml per directory, failed stations listed) | **PASS**: all 12 directories record the requested style and mesh; the only problems are the 9 FAILED stations listed above (`other problems []` everywhere) | `readback.json`, `analyze.out` |
| G-B2 stored products unchanged | **PASS**: manifest of 1029 files (the 462 stored products of T2 + its committed outputs `base noadh conv products decks README*`) identical before / after; `git status --short`: only the tracked `RESULT.md` / tool / test edits of Part A and the new sbatch | `checksums_{before,after}.json` (sha256 `48e9d751...f809`), `checksums_compare.out`, `git_status_after.txt` |
| G-B3 the style took on the areas | **PASS**: CarbonUD against the yaml `a_off`: style 2 -9.3 .. -7.3 % (0.14643 m^2 at 0.50, as T84's G-E2 / L19), style 0 -0.28 .. +0.23 % | `areas.md` |
| mesh 400 of this part = stored builds | style 0 against T2 replicate 1 and style 2 against A01 / A02, all 11 built stations: K and M differ by **0.0** (bitwise) | `mesh400_vs_stored.json` |

## 2. Series (`series.md`, `series_rel400.md`): percent relative to the value at N = 400; "fail" = SONATA could not build; only the four quantities that carry the story; EA (K33) and EI_flap (K55) are in `series.md`: no step of either exceeds 0.51 % at any N (EA 0.50 style 0 200>300), and after the 200>300 step none exceeds 0.21 % (EA) / 0.07 % (EI_flap) in style 0 and 2

| style | eta | quantity | value at N=400 | N=200 | 300 | 500 | 600 | 800 | (percent relative to N=400; "fail" = SONATA could not build) |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 0.45 | K11 (shear x) | 1.3562e+08 | -2.19 | +0.08 | +0.03 | -0.02 | fail | |
| 0 | 0.45 | EI_edge (K44) | 1.7876e+10 | -1.45 | -1.31 | +0.73 | +1.26 | fail | |
| 0 | 0.45 | GJ (K66) | 2.7911e+08 | -8.92 | +0.12 | +0.06 | -0.01 | fail | |
| 0 | 0.45 | M11 | 4.1923e+02 | -0.30 | -0.25 | +0.14 | +0.24 | fail | |
| 0 | 0.5 | K11 (shear x) | 1.0874e+08 | -1.55 | +0.05 | -0.01 | fail | fail | |
| 0 | 0.5 | EI_edge (K44) | 1.5911e+10 | -6.00 | -1.39 | +1.95 | fail | fail | |
| 0 | 0.5 | GJ (K66) | 2.0235e+08 | -6.49 | +0.03 | +0.06 | fail | fail | |
| 0 | 0.5 | M11 | 3.9420e+02 | -1.50 | -0.32 | +0.50 | fail | fail | |
| 0 | 0.55 | K11 (shear x) | 9.4094e+07 | +0.13 | +0.12 | -0.04 | -0.06 | -0.15 | |
| 0 | 0.55 | EI_edge (K44) | 1.3190e+10 | -0.03 | -0.02 | -0.00 | -0.00 | -0.00 | |
| 0 | 0.55 | GJ (K66) | 1.6292e+08 | +0.26 | +0.18 | -0.09 | -0.13 | -0.29 | |
| 0 | 0.55 | M11 | 3.7066e+02 | -0.19 | -0.17 | -0.08 | -0.11 | -0.11 | |
| 0 | 0.555 | K11 (shear x) | 4.2279e+08 | +5.26 | +2.05 | -1.10 | -1.99 | -3.34 | |
| 0 | 0.555 | EI_edge (K44) | 1.2933e+10 | +0.03 | +0.01 | -0.01 | -0.01 | -0.02 | |
| 0 | 0.555 | GJ (K66) | 3.4297e+08 | +2.81 | +1.18 | -0.62 | -1.15 | -1.97 | |
| 0 | 0.555 | M11 | 4.4275e+02 | +1.44 | +0.44 | -0.30 | -0.50 | -0.75 | |
| 0 | 0.6 | K11 (shear x) | 7.5475e+07 | -0.04 | +0.11 | -0.02 | -0.01 | -0.08 | |
| 0 | 0.6 | EI_edge (K44) | 8.2023e+09 | -0.48 | +0.36 | +0.34 | +0.61 | +0.56 | |
| 0 | 0.6 | GJ (K66) | 1.1771e+08 | -0.42 | +0.21 | -0.01 | +0.02 | -0.05 | |
| 0 | 0.6 | M11 | 3.1920e+02 | -0.08 | +0.13 | +0.05 | +0.12 | +0.08 | |
| 0 | 0.65 | K11 (shear x) | 6.6665e+07 | -0.06 | +0.02 | -0.03 | -0.09 | -0.07 | |
| 0 | 0.65 | EI_edge (K44) | 4.1784e+09 | -0.03 | -0.01 | +0.00 | +0.00 | +0.03 | |
| 0 | 0.65 | GJ (K66) | 9.4778e+07 | -0.20 | +0.00 | +0.00 | -0.05 | +0.06 | |
| 0 | 0.65 | M11 | 2.6922e+02 | -0.03 | -0.01 | +0.01 | +0.01 | -0.00 | |
| 2 | 0.45 | K11 (shear x) | 1.3433e+08 | -1.77 | +0.08 | -0.04 | -0.06 | -0.12 | |
| 2 | 0.45 | EI_edge (K44) | 1.6800e+10 | -0.34 | -0.31 | +0.01 | +0.15 | +0.18 | |
| 2 | 0.45 | GJ (K66) | 2.7540e+08 | -7.15 | +0.18 | -0.07 | -0.08 | -0.23 | |
| 2 | 0.45 | M11 | 3.9483e+02 | -0.24 | -0.14 | +0.02 | +0.06 | +0.08 | |
| 2 | 0.5 | K11 (shear x) | 1.0785e+08 | -1.50 | +0.08 | -0.05 | -0.11 | -0.16 | |
| 2 | 0.5 | EI_edge (K44) | 1.4601e+10 | -0.38 | -0.18 | +0.05 | +0.13 | +0.18 | |
| 2 | 0.5 | GJ (K66) | 1.9989e+08 | -6.28 | +0.19 | -0.10 | -0.23 | -0.35 | |
| 2 | 0.5 | M11 | 3.7076e+02 | -0.25 | -0.10 | +0.04 | +0.07 | +0.09 | |
| 2 | 0.55 | K11 (shear x) | fail (all N) | | | | | | |
| 2 | 0.55 | EI_edge (K44) | fail (all N) | | | | | | |
| 2 | 0.55 | GJ (K66) | fail (all N) | | | | | | |
| 2 | 0.55 | M11 | fail (all N) | | | | | | |
| 2 | 0.555 | K11 (shear x) | 9.0830e+07 | -0.10 | -0.00 | -0.05 | -0.09 | -0.15 | |
| 2 | 0.555 | EI_edge (K44) | 1.2310e+10 | -0.81 | -0.09 | +0.15 | +0.17 | +0.24 | |
| 2 | 0.555 | GJ (K66) | 1.5480e+08 | -0.55 | -0.14 | -0.10 | -0.18 | -0.29 | |
| 2 | 0.555 | M11 | 3.4782e+02 | -0.33 | -0.07 | +0.06 | +0.07 | +0.10 | |
| 2 | 0.6 | K11 (shear x) | 7.5234e+07 | +0.05 | +0.04 | -0.05 | -0.09 | -0.13 | |
| 2 | 0.6 | EI_edge (K44) | 7.8757e+09 | -0.70 | -0.06 | +0.14 | +0.15 | +0.21 | |
| 2 | 0.6 | GJ (K66) | 1.1607e+08 | +0.02 | +0.04 | -0.08 | -0.13 | -0.17 | |
| 2 | 0.6 | M11 | 3.0350e+02 | -0.30 | -0.04 | +0.06 | +0.07 | +0.10 | |
| 2 | 0.65 | K11 (shear x) | 6.6593e+07 | +0.19 | +0.04 | -0.02 | -0.01 | -0.03 | |
| 2 | 0.65 | EI_edge (K44) | 3.9351e+09 | -0.56 | -0.15 | +0.11 | +0.27 | +0.36 | |
| 2 | 0.65 | GJ (K66) | 9.3196e+07 | +0.34 | +0.05 | +0.01 | +0.07 | +0.07 | |
| 2 | 0.65 | M11 | 2.5581e+02 | -0.29 | -0.08 | +0.06 | +0.10 | +0.14 | |

Steps and the letter of reading rules 1-2 (`rules.md`; steps in percent):

| style | eta | quantity | 200>300 | 300>400 | tail steps (400>500, 500>600, 600>800 where built) | any tail step >= the 300>400 step (rule 1: contradicts H1) | sign changes along the sequence | max tail step vs max head step |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.45 | K44 | +0.14 | +1.33 | +0.73 +0.53 | no | 0 | 0.73 vs 1.33 |
| 0 | 0.45 | K66 | +9.93 | -0.12 | +0.06 -0.07 | no | 3 | 0.07 vs 9.93 |
| 0 | 0.45 | M11 | +0.06 | +0.25 | +0.14 +0.10 | no | 0 | 0.14 vs 0.25 |
| 0 | 0.5 | K44 | +4.90 | +1.41 | +1.95 | yes | 0 | 1.95 vs 4.90 |
| 0 | 0.5 | K66 | +6.97 | -0.03 | +0.06 | yes | 2 | 0.06 vs 6.97 |
| 0 | 0.5 | M11 | +1.20 | +0.32 | +0.50 | yes | 0 | 0.50 vs 1.20 |
| 0 | 0.55 | K44 | +0.01 | +0.02 | -0.00 -0.00 +0.00 | no | 2 | 0.00 vs 0.02 |
| 0 | 0.55 | K66 | -0.08 | -0.18 | -0.09 -0.04 -0.16 | no | 0 | 0.16 vs 0.18 |
| 0 | 0.55 | M11 | +0.02 | +0.18 | -0.08 -0.03 -0.00 | no | 1 | 0.08 vs 0.18 |
| 0 | 0.555 | K44 | -0.02 | -0.01 | -0.01 -0.01 -0.01 | no | 0 | 0.01 vs 0.02 |
| 0 | 0.555 | K66 | -1.59 | -1.16 | -0.62 -0.53 -0.83 | no | 0 | 0.83 vs 1.59 |
| 0 | 0.555 | M11 | -0.99 | -0.44 | -0.30 -0.19 -0.25 | no | 0 | 0.30 vs 0.99 |
| 0 | 0.6 | K44 | +0.84 | -0.36 | +0.34 +0.27 -0.05 | no | 3 | 0.34 vs 0.84 |
| 0 | 0.6 | K66 | +0.63 | -0.21 | -0.01 +0.03 -0.07 | no | 3 | 0.07 vs 0.63 |
| 0 | 0.6 | M11 | +0.21 | -0.13 | +0.05 +0.07 -0.04 | no | 3 | 0.07 vs 0.21 |
| 0 | 0.65 | K44 | +0.02 | +0.01 | +0.00 -0.00 +0.03 | yes | 2 | 0.03 vs 0.02 |
| 0 | 0.65 | K66 | +0.21 | -0.00 | +0.00 -0.05 +0.12 | yes | 4 | 0.12 vs 0.21 |
| 0 | 0.65 | M11 | +0.02 | +0.01 | +0.01 +0.00 -0.01 | yes | 1 | 0.01 vs 0.02 |
| 2 | 0.45 | K44 | +0.03 | +0.31 | +0.01 +0.14 +0.03 | no | 0 | 0.14 vs 0.31 |
| 2 | 0.45 | K66 | +7.90 | -0.18 | -0.07 -0.02 -0.15 | no | 1 | 0.15 vs 7.90 |
| 2 | 0.45 | M11 | +0.10 | +0.14 | +0.02 +0.04 +0.02 | no | 0 | 0.04 vs 0.14 |
| 2 | 0.5 | K44 | +0.20 | +0.18 | +0.05 +0.08 +0.05 | no | 0 | 0.08 vs 0.20 |
| 2 | 0.5 | K66 | +6.91 | -0.19 | -0.10 -0.13 -0.12 | no | 1 | 0.13 vs 6.91 |
| 2 | 0.5 | M11 | +0.15 | +0.10 | +0.04 +0.03 +0.02 | no | 0 | 0.04 vs 0.15 |
| 2 | 0.55 | K44 | not built | | | | | |
| 2 | 0.55 | K66 | not built | | | | | |
| 2 | 0.55 | M11 | not built | | | | | |
| 2 | 0.555 | K44 | +0.72 | +0.09 | +0.15 +0.02 +0.06 | yes | 0 | 0.15 vs 0.72 |
| 2 | 0.555 | K66 | +0.41 | +0.14 | -0.10 -0.08 -0.10 | no | 1 | 0.10 vs 0.41 |
| 2 | 0.555 | M11 | +0.27 | +0.07 | +0.06 +0.02 +0.03 | no | 0 | 0.06 vs 0.27 |
| 2 | 0.6 | K44 | +0.65 | +0.06 | +0.14 +0.01 +0.05 | yes | 0 | 0.14 vs 0.65 |
| 2 | 0.6 | K66 | +0.03 | -0.04 | -0.08 -0.05 -0.04 | yes | 1 | 0.08 vs 0.04 |
| 2 | 0.6 | M11 | +0.26 | +0.04 | +0.06 +0.01 +0.02 | yes | 0 | 0.06 vs 0.26 |
| 2 | 0.65 | K44 | +0.42 | +0.15 | +0.11 +0.16 +0.08 | yes | 0 | 0.16 vs 0.42 |
| 2 | 0.65 | K66 | -0.29 | -0.05 | +0.01 +0.06 +0.00 | yes | 1 | 0.06 vs 0.29 |
| 2 | 0.65 | M11 | +0.21 | +0.08 | +0.06 +0.05 +0.03 | no | 0 | 0.06 vs 0.21 |

## 3. Material areas (`areas.md`; mesh only, m^2 per material; sum rho A with the yaml densities; M11 from the build of the same mesh)

materials with cells: ['CarbonUD', 'Gelcoat', 'adhesive', 'glass_biax', 'glass_triax', 'glass_uni', 'medium_density_foam']

| style | mesh | eta | CarbonUD | Gelcoat | adhesive | glass_biax | glass_triax | glass_uni | medium_density_foam | sum rho A [kg/m] | M11 (same mesh build) | sum/M11 - 1 | yaml mass | M11/yaml - 1 | CarbonUD vs yaml a_off |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 200 | 0.45 | 0.16807 | 0.00956 | 0.00367 | 0.00669 | 0.03542 | 0.04386 | 0.23291 | 417.95 | 417.95 | -0.0000 | 404.92 | +0.0322 | +0.0010 |
| 0 | 200 | 0.5 | 0.16059 | 0.00887 | 0.00334 | 0.00527 | 0.03271 | 0.04170 | 0.17815 | 388.29 | 388.29 | -0.0000 | 377.73 | +0.0280 | -0.0021 |
| 0 | 200 | 0.55 | 0.15326 | 0.00832 | 0.00279 | 0.00445 | 0.03082 | 0.04286 | 0.13894 | 369.95 | 369.95 | -0.0000 | 350.48 | +0.0555 | +0.0023 |
| 0 | 200 | 0.555 | 0.15240 | 0.00828 | 0.00274 | 0.04693 | 0.03059 | 0.04229 | 0.13467 | 449.12 | 449.12 | -0.0000 | 346.17 | +0.2974 | +0.0016 |
| 0 | 200 | 0.6 | 0.14458 | 0.00776 | 0.00225 | 0.00349 | 0.02903 | 0.02795 | 0.10125 | 318.94 | 318.94 | +0.0000 | 307.35 | +0.0377 | -0.0028 |
| 0 | 200 | 0.65 | 0.13502 | 0.00729 | 0.00167 | 0.00299 | 0.02690 | 0.01314 | 0.07771 | 269.14 | 269.14 | +0.0000 | 260.27 | +0.0341 | +0.0011 |
| 0 | 400 | 0.45 | 0.16810 | 0.00957 | 0.00367 | 0.00670 | 0.03542 | 0.04448 | 0.23292 | 419.23 | 419.23 | -0.0000 | 404.92 | +0.0353 | +0.0011 |
| 0 | 400 | 0.5 | 0.16060 | 0.00888 | 0.00334 | 0.00527 | 0.03279 | 0.04463 | 0.17844 | 394.20 | 394.20 | -0.0000 | 377.73 | +0.0436 | -0.0020 |
| 0 | 400 | 0.55 | 0.15327 | 0.00833 | 0.00280 | 0.00445 | 0.03116 | 0.04286 | 0.13895 | 370.66 | 370.66 | -0.0000 | 350.48 | +0.0576 | +0.0023 |
| 0 | 400 | 0.555 | 0.15242 | 0.00828 | 0.00274 | 0.04359 | 0.03063 | 0.04230 | 0.13467 | 442.75 | 442.75 | -0.0000 | 346.17 | +0.2790 | +0.0017 |
| 0 | 400 | 0.6 | 0.14458 | 0.00776 | 0.00225 | 0.00350 | 0.02890 | 0.02818 | 0.10180 | 319.20 | 319.20 | -0.0000 | 307.35 | +0.0386 | -0.0028 |
| 0 | 400 | 0.65 | 0.13504 | 0.00729 | 0.00167 | 0.00300 | 0.02692 | 0.01314 | 0.07772 | 269.22 | 269.22 | -0.0000 | 260.27 | +0.0344 | +0.0013 |
| 2 | 200 | 0.45 | 0.15227 | 0.00956 | 0.00367 | 0.00683 | 0.03502 | 0.04217 | 0.22514 | 393.88 | 393.88 | -0.0000 | 404.92 | -0.0272 | -0.0932 |
| 2 | 200 | 0.5 | 0.14619 | 0.00887 | 0.00334 | 0.00537 | 0.03248 | 0.04169 | 0.17337 | 369.84 | 369.84 | -0.0000 | 377.73 | -0.0209 | -0.0916 |
| 2 | 200 | 0.55 | FAILED RuntimeError: Standard_ConstructionError: Geom2d_BSpl | | | | | | | | | | | | |
| 2 | 200 | 0.555 | 0.13948 | 0.00828 | 0.00279 | 0.00439 | 0.03026 | 0.04071 | 0.13073 | 346.66 | 346.66 | -0.0000 | 346.17 | +0.0014 | -0.0833 |
| 2 | 200 | 0.6 | 0.13287 | 0.00776 | 0.00229 | 0.00355 | 0.02834 | 0.02764 | 0.09927 | 302.59 | 302.59 | +0.0000 | 307.35 | -0.0155 | -0.0836 |
| 2 | 200 | 0.65 | 0.12491 | 0.00729 | 0.00170 | 0.00302 | 0.02663 | 0.01260 | 0.07576 | 255.08 | 255.08 | +0.0000 | 260.27 | -0.0199 | -0.0738 |
| 2 | 400 | 0.45 | 0.15257 | 0.00957 | 0.00367 | 0.00683 | 0.03513 | 0.04230 | 0.22580 | 394.83 | 394.83 | -0.0000 | 404.92 | -0.0249 | -0.0913 |
| 2 | 400 | 0.5 | 0.14643 | 0.00888 | 0.00334 | 0.00538 | 0.03260 | 0.04184 | 0.17396 | 370.76 | 370.76 | +0.0000 | 377.73 | -0.0185 | -0.0901 |
| 2 | 400 | 0.55 | FAILED RuntimeError: Standard_ConstructionError: Geom2d_BSpl | | | | | | | | | | | | |
| 2 | 400 | 0.555 | 0.13967 | 0.00828 | 0.00279 | 0.00439 | 0.03037 | 0.04104 | 0.13131 | 347.82 | 347.82 | +0.0000 | 346.17 | +0.0048 | -0.0821 |
| 2 | 400 | 0.6 | 0.13301 | 0.00776 | 0.00229 | 0.00355 | 0.02844 | 0.02788 | 0.09993 | 303.50 | 303.50 | +0.0000 | 307.35 | -0.0125 | -0.0826 |
| 2 | 400 | 0.65 | 0.12505 | 0.00729 | 0.00170 | 0.00302 | 0.02664 | 0.01283 | 0.07645 | 255.81 | 255.81 | -0.0000 | 260.27 | -0.0171 | -0.0728 |

Reading aids (arithmetic on the table): (1) sum(rho A) equals M11 at every station and mesh (to 4 decimals): the mass is exactly the mesh's cell areas, no solver effect. (2) Eta 0.50, style 0, N = 200 -> 400: glass_uni 0.04170 -> 0.04463 m^2 (+7.0 %, +5.7 kg/m of the +5.9 kg/m mass step; the TE and LE reinforcement are the only glass_uni layers) while style 2 has 0.04169 -> 0.04184 (+0.4 %); eta 0.45: style 0 +1.4 % against style 2 +0.3 %; eta 0.55 +0.0 %, 0.555 +0.0 %, 0.65 +0.0 %, 0.60 +0.8 % (style 2 +0.9 %). (3) glass_biax at 0.555: 0.04693 (N = 200), 0.04359 (400) against 0.0044-0.0045 at 0.55 and 0.0035 at 0.60; style 2 0.0044 / 0.0044 at 0.555. (4) The flat hand estimate of the yaml glass_uni area (`glass_uni_flat.json`, `analyze.out`: t x arc width x S for TE and LE reinforcement; D) is 8-15 % ABOVE SONATA at every station and in both styles (style 0 at N = 400: -9.2 / -8.0 / -10.2 / -8.9 / -12.0 / -11.4 % at 0.45 ... 0.65; style 2 -13.6 ... -11.7 %), including stations where nothing moves; the two TE layers overlap geometrically within about their thickness of the trailing edge, so the flat number is an upper reference and NOT an arbiter; it is reported because it shows style 0 at 0.50 / N = 400 sitting 1.2-2.2 pp closer to it than its neighbours 0.45 and 0.55 (an irregularity at that station, D).

## 4. The literal reading per hypothesis (README section 5)

* **H1 (mesh 200 is the outlier, 400 converged)**: *supported* for GJ (K66), the shear K11, EA and EI_flap at 0.45 and 0.50 in BOTH styles by the magnitudes (200 -> 300 jump, then |step| <= 0.19 % to the last mesh built); by the LETTER of rule 1 it is contradicted for style 0 eta 0.50 K66 (tail +0.06 % >= the 300>400 step -0.03 %: both are tiny; rule 1 has no floor) and sign changes are counted for K66 (the +7 to +10 % first step followed by steps of -0.2 .. +0.06 %: a descriptor defect, not an oscillation); *contradicted* for EI_edge (K44) and M11 in style 0 at 0.50 (tail +1.95 % and +0.50 % >= the 300>400 steps +1.41 % and +0.32 %) and not supported at 0.45 (K44 +1.33 > +0.73 > +0.53 % contracting but still 0.5 % per 100 meshes at N = 600).
* **H2 (400 not converged)**: *supported* for K44 and M11 in style 0 at 0.45 and 0.50 (no plateau by N = 500 / 600, the builds that would show the end fail); *not supported* for GJ, K11, EA, EI_flap there, and for 0.55 / 0.65 (plateau; 0.55 GJ drifts -0.55 % over N = 200 ... 800 in steps of -0.04 .. -0.18 %); at 0.60 K44 has sign-changing steps of 0.05-0.84 % (no trend: neither H1 nor H2 in the sense of the rules).
* **H3 (style-0 layer-end artefact localised at the taper, 0.53-0.60)**: *supported* by (a) irregularity present in style 0 and absent in style 2: build failures at 0.50 (N = 600, 800) and 0.45 (N = 800), the K44 / M11 drift at 0.45-0.50, the K44 wander at 0.60, the 0.555 anomaly; the glass_uni area depending on N in style 0 at 0.50 (+7.0 % against +0.4 %) and 0.45; (b) ONE material out of line at 0.555 (glass_biax). *Contradicted* in its localisation: the K44 drift and a failure also occur at 0.45 (30 mm TE-reinforcement plateau, before the taper), the glass_biax excess is NOT the taper material (glass_uni) and appears at one of six stations only (0.55 and 0.60 clean), and the same glass_uni area dependence is absent at 0.55 / 0.555 / 0.65. So a single "ply-drop" mechanism is not supported; what is supported is "style 0 gives mesh-dependent / irregular sections at several stations of 0.45-0.60 that style 2 does not".
* **H4 (the same irregularity under style 2)**: *supported* only for the mesh-200 outlier of GJ and K11 at 0.45 and 0.50 (same size in both styles: +7.9 / +6.9 % style 2 against +9.9 / +7.0 % style 0), i.e. the 200 -> 300 jump is a property of SONATA's mesher at N = 200 (cells of 36-48 mm against 1-2 mm skins), not of style 0; *contradicted* for the K44 / M11 drift, the failures at 0.45 / 0.50 and the 0.555 anomaly, which style 2 does not show (style 2 at 0.55 fails at every N, as stored: a different, stable defect).
* **H5 (0.555 is mesh-conditioned)**: *contradicted*: the anomaly is present at all six meshes (M11 +29.7 / +28.5 / +27.9 / +27.5 / +27.3 / +26.9 % against the yaml for N = 200 ... 800, decreasing slowly with N, never ordinary).
* **The 2 x 2 question**: converged value at 0.50 (and 0.45, 0.60, 0.65): GJ, K11, EA, EI_flap yes (plateau from N = 300; style 0 and 2); EI_edge and mass in style 0 no at 0.45 and 0.50 (drift), plateau at 0.65, wander at 0.60; not measurable beyond N = 500 at 0.50 because style 0 fails to build there. 0.555 mass an artefact visible in the areas: **yes, glass_biax**.

## 5. What remains undecided (no band set here)

* Whether the style-0 table is fit as a reference at 0.45-0.60: this test shows that at 0.50 (and 0.45) the style-0 EI_edge and mass at N = 400 are not converged (the 500 value is +1.95 % / +0.50 % above), that GJ and shear are, and that style 2 does not have the EI_edge drift. Whether +1.95 % EI_edge matters against the 5.4 % style effect and the L3 residuals is the user's reading. T2's replicate spread (0 at these stations) says the 400 value is reproducible, not that it is converged.
* The cause inside SONATA of the K44 / glass_uni dependence on N in style 0 and of the build failures (same exception at 0.45 and 0.50: a node of an open layer that finds no projection; which layer is unknown, the traceback frames are not logged).
* Which web-skin layer carries the 0.555 excess and how far in eta it extends (0.55 and 0.60 are clean; 0.555 is the only station in between that was built); whether the excess cells overlap other layers or span the web filler.
* The yaml area of glass_uni and glass_biax (no usable arithmetic reference was made).
* Not run, possible next probes (each cheap, none done): style 0 at 0.552 / 0.554 / 0.556 / 0.558 / 0.565 / 0.575 / 0.585 at N = 400 (the eta extent of the 0.555 anomaly); a cell-area-by-layer-ID read at 0.555 and 0.55 (names the layer); style 0 at 0.50 at N = 450 / 550 (the K44 trend between the points that build). The user decides whether they are wanted.

## 6. Deviations, skipped, scratch

* The style-2 job took 8:48 against the 5 min estimated (cause not investigated); no consequence.
* Areas were read at mesh 200 and 400 only (as pre-set); no area at N = 300 / 500 / 600 / 800, so the glass_uni / glass_biax dependence on N is known at two points.
* The analysis script `analyze.py` and the record `yaml_layup.py` are not unit-tested (tables from stored files only; the tool functions they call are).
* A first version of `yaml_layup.py` printed misleading "breakpoints"; it was rewritten before the README used its output (the output cited in the README is the final `yaml_layup.out`).
* Scratch outside the worktree, not deleted: `$SCRATCH/tmp/sonata_style0_t2_mesh05/job-{11794580,11794582}`.
* `RESULT.template.md` (assembly template) is left in this directory; it can be removed.
