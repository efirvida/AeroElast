# sonata-style0-adoption T5 (S1, S2, S3): RESULT — the L3 arbitration layer re-measured on the adopted style-0 tables, beside the stored style-2 numbers

2026-12-21, branch `feat/windio2-support`, HEAD `abdd29fd` + untracked: `tools/sonata_style0_t5.py`, `tools/sonata_style0_t5_bd.py`, `tools/tests/test_sonata_style0_t5{,_bd}.py`, `scripts/slurm/sonata_style0_t5_{bd,s7}.sbatch` (nothing committed, staged or pushed). Pre-set: `README.md` (sha256 `b5135fc4fa6ee475c146a5963a59699f73cb5ae7d1819ec87072f1181d595952`, `README.sha256`; checked by every job: `README.md: OK`; not edited). **No verdict, band, anchor, registry entry, store row or contract line is changed; nothing is chosen between the three numbers (S2): every difference below is a number with its numerator, denominator and reference.** All tables come from `logs/sonata_style0/t5/*.md|json` (the commands are in section 9).

**Caption of every style-0 number (declared uncertainty of the adopted reference, from T2 `RESULT.md` sections 4, 6, 7, `mesh05`, `massprobe`, `screen`):** SONATA c067e7a + ANBA4 9204862, mesh 400, `cutoff_style` 0, replicate 1 of 3. EI_edge is NOT mesh-converged at eta 0.45-0.50 (0.50: +1.41 % 300 -> 400, +1.95 % 400 -> 500; about +2 % from 400 to 500); GJ, EA, EI_flap are converged from mesh 300 there (steps <= 0.21 %); the convergence of the couplings (k16, k26, K34, K35) and of `noadh` was not measured; eta 0.1 is one outcome of a K scatter of 1.26e-5 (outside every band here); net mesh excess in mass within 0.5 % of M11 at 22 of 26 stations and no adopted station carries the layer-1001 excess; mass at 0.55 is +5.76 % against the yaml. Style 2 (A04 / A05): converged in EI_edge (<= 0.3 % per step), 7-9 % short in CarbonUD area at mid-span, station 0.55 interpolated (0.50 and 0.555). Shell numbers: the stored v2 gmsh chord-scaled N20 mesh (38485 nodes, 39648 elements) throughout; its convergence for these quantities is not shown (AGENTS.md, L5: "nothing is mesh-converged").

## 0. Summary

* **S covered.** S1: the L3 arbitration layer D18, D20-D24 re-measured at new paths beside the stored numbers; D19, D25, D26 listed as texts for T8 (section 8). S2: every comparison puts shell, style 2, style 0 (and the deck and the T79 thin-wall integral where they exist) side by side, states which arbiter supports which model by the README rule (section 6) and says where none decides. S3: README, controls and gates were fixed before the jobs; four jobs, no sweep, the style-0 jobs submitted only after the control of their harness passed.
* **Controls (README section 4): all PASS.** The BeamDyn control (style-2 directories through the T5 helper) reproduces the stored T71 `bd_main*.json` / `axis_rows.json` BIT FOR BIT (max relative difference 0.0 over 78 tip values and the D_F rows of deck / son_full / noadh_full); the S-7 control reproduces the five numbers L133 prints (0.9568 / 1.0066 / 1.2203, 1.054 / 1.244, all within their rounding); the T73 table with the style-2 recon equals the stored `report_table.txt` byte for byte; the D18 band means reproduce the T78 numbers and the T79 headline.
* **What moved when the SONATA table became style 0 (measured):** shell / SONATA band residuals (0.20-0.85) EI_flap 1.096 -> 1.027, EI_edge 1.095 -> 1.039, GJ 0.951 -> 0.938, EA 1.076 -> 1.005 (the inventory's derived 1.028 / 1.039 / 0.938 / 1.005 are reproduced to 0.001: the arithmetic held); BeamDyn tip twist with the full 6x6: -2.972 -> -3.146 deg (C = BD(SONATA) - BD(deck): -20.1 % -> -27.2 %, the shear-centre terms carry -11.4 -> -17.9 pp); store-row-34 note numbers 1.0066 -> 0.9949 (own adhesive) and 1.2203 -> 1.2028 (as written), 0.9568 (deck) unchanged; the recon shear-centre shift D_F at z = 70 moves +0.016 m and the T73 recon intercept at lever 0 +0.019 m (0.1317 -> 0.1505).
* **What did not move:** the TE-closure share of GJ at eta 0.80 (14.8 % -> 14.6 %), the effect of the TE adhesive on EI_edge (<= 1 % in both styles), the outboard GJ deficit of the shell against SONATA (0.70-0.80: 0.82-0.86 in both), the T73 slopes and the shell-minus-solid difference (they do not depend on a SONATA table).

## 1. Controls and jobs

| item | control | result |
|---|---|---|
| tables behind the BeamDyn jobs | the harness' own loader on the declared directories builds the stored tables (<= 1e-9, K and M); style 0 also the T2 read-back | style 2: base and `noadh` 0.0 / 0.0 (the stored directories carry no stamp: table identity is the gate); style 0: 0.0 / 0.0, `readback_ok` True (in the `t5` stamp of every output) |
| D21, D23 (job `s0t5_ctl_bd`) | every tip flap / edge / twist of 26 (variant, kind) cases, and the D_F rows of deck / son_full / noadh_full, against `bd_main.json` + `bd_main_noadh.json` + `axis_rows.json` | **PASS**, max rel 0.0 (`ctl_bd.json`) |
| D22 (job `s0t5_ctl_s7`) | band means 0.2-0.85 of theta_BD / theta_ref66, theta_ref66 = the deck-K66 1-D integral of the same run | **PASS**: deck 0.95684 (0.9568), son_full 1.00656 (1.0066), noadh_full 1.22031 (1.2203), 1-D SONATA 1.0538 (1.054), as written 1.2437 (1.244) (`ctl_s7.json`); informational: son_full - son_noSC = 0.86 pp (L133: "couplings move the BD ratio 0.9 pp"); the N20 mesh of the job is the same configuration: 38485 nodes / 39648 elements / 33017 sections, tip-ring normal [0.000964, -0.09805, 0.995181] = T80's [0.00096, -0.09805, 0.99518] (a third cache key `077490331d0e3e7f`; the stored S-7 ratios are reproduced, so the geometry is equal in effect) |
| D24 | `l7q_table.py` (cache filled with A04) = stored `report_table.txt` | **identical** (`d24.md`; also a unit test) |
| D18 | shell / style 2 = 1.096 / 1.095 / 0.951 / 1.076; shell / deck 1.044 / 0.953 / 0.901 / 1.064; style 2 / deck 0.956 / 0.872 / 0.951 / 0.989; T79 model / CLT band means | **PASS** to the printed rounding (unit tests; `d18.md`) |
| D20 | style-2 raw ratios over the deck = INVENTORY D20 (0.50: GJ 0.906, EI_edge 0.937; 0.80: 0.962, 0.811); the L23 shear-free metric on style-2 stations vs L23's SONATA-2026 runs (other mesh) | raw: reproduced; L23 metric: 0.50 base GJ/flap/edge/EA 0.908 / 0.880 / 0.925 / 0.989 (L23 S26:base 0.908 / 0.880 / 0.925 / 0.989), `noadh` GJ 0.678 (0.678); 0.80 base 0.957 / 1.000 / 0.816 / 0.991 (0.957 / 1.000 / 0.816 / 0.991), `noadh` 0.815 (0.815): agreement to 3 digits (a cross-run consistency: L23's SONATA runs used meshes r1200 / r800) |

| job | what | partition, size | state, elapsed |
|---|---|---|---|
| 11794958 `s0t5_ctl_bd` | style 2: `main` (26 cases) + `comp` (42 cases) | `sequana_cpu_dev`, `--ntasks=12` | COMPLETED 0:0, 00:02:43 (0 BeamDyn cases with an error) |
| 11794965 `s0t5_s0_bd` | style 0: the same | same | COMPLETED 0:0, 00:01:41 (0 errors) |
| 11794968 `s0t5_ctl_s7` | style 2: `l7w_bd.py` (mesh geometry, 16 cases, 1-D integrals) | same | COMPLETED 0:0, 00:02:26 |
| 11794973 `s0t5_s0_s7` | style 0: the same | same | COMPLETED 0:0, 00:03:34 |

Prices (the README's estimate for the first job was "under 5 min", for the S-7 jobs "not recorded"): 1.7-3.6 min each, so `sequana_cpu_dev` was right. Submission: the first job was refused 29 times over 15 min (`AssocMaxSubmitJobLimit`: other tasks hold the slots with two 19 h jobs and three pending ones; the login-node reports ran meanwhile) and then went; the others were refused 4-12 times each; one job at a time. Every `slurmstepd` log starts with "Unable to create TMPDIR [/tmp/...]" (the allocation's node-local tmp is absent), after which the script exports `TMPDIR=$SCRATCH/tmp/sonata_style0/t5/job-<id>` as AGENTS.md requires.

## 2. D18 — shell vs SONATA style 2 vs style 0 (diagonals of the 6x6; band mean of the per-station ratios, mesh: shell N20, SONATA 400)

Band 0.20-0.85 (14 stations, the band of the stored comparison), all stations (`d18.md` has the same without 0.55, band 0.25-0.65 and all 26 stations):

| ratio | EI_flap | EI_edge | GJ | EA | stored (style 2) |
|---|---|---|---|---|---|
| shell / style 2 | 1.096 | 1.095 | 0.951 | 1.076 | 1.096 / 1.095 / 0.951 / 1.076 |
| **shell / style 0** | **1.027** | **1.039** | **0.938** | **1.005** | (inventory D, derived: 1.028 / 1.039 / 0.938 / 1.005) |
| style 0 / style 2 | 1.066 | 1.054 | 1.014 | 1.071 | (1.0661 / 1.0537 / 1.0136 / 1.0706) |
| shell / deck | 1.044 | 0.953 | 0.901 | 1.064 | |
| style 2 / deck | 0.956 | 0.872 | 0.951 | 0.989 | |
| style 0 / deck | 1.019 | 0.919 | 0.964 | 1.059 | |

Without station 0.55 (style 2 interpolates it): shell / style 0 1.025 / 1.037 / 0.933 / 1.004, shell / style 2 1.091 / 1.093 / 0.945 / 1.075. Band 0.25-0.65: shell / style 2 1.151 / 1.126 / 1.023 / 1.096; shell / style 0 1.065 / 1.068 / 1.009 / 1.010; style 0 / deck 1.007 / 0.932 / 0.951 / 1.070. Per station (full table in `d18.md`): the mid-span (0.30-0.60) EI_flap residual shell / SONATA goes from 1.12-1.22 to 1.03-1.13, EI_edge from 1.12-1.15 to 1.04-1.10; the outboard GJ shell / SONATA is the same in both styles (0.70 / 0.75 / 0.80: style 2 0.863 / 0.819 / 0.837, style 0 0.850 / 0.805 / 0.827); EI_edge at 0.80-0.85 1.030 / 1.058 -> 0.981 / 1.024. The band mean hides these (B2 of the causal study).

Against the T79 thin-wall laminate integral (model / CLT, T79 primary definition: edge K[3,3], flap K[4,4], GJ about the shear centre; the integral is independent of both SONATA runs and of the shell):

| band 0.20-0.85 | edge | flap | GJ | EA | mass M11 |
|---|---|---|---|---|---|
| shell / CLT | 0.987 | 0.996 | 0.950 | 1.003 | 1.015 |
| style 2 / CLT | 0.903 | 0.914 | 1.010 | 0.933 | 0.958 |
| **style 0 / CLT** | **0.951** | **0.973** | **1.023** | **0.998** | **1.002** |
| deck / CLT | 1.043 | 0.954 | 1.062 | 0.943 | 0.987 |

(band 0.25-0.65: shell 0.992 / 0.999 / 0.968 / 1.005, style 2 0.880 / 0.869 / 0.950 / 0.917, style 0 0.928 / 0.940 / 0.962 / 0.995, deck 0.999 / 0.934 / 1.011 / 0.930.)

## 3. D20 — outboard GJ and EI_edge (TE adhesive); tables at mesh 400, deck-normalised; `d20.md` has every table

GJ over the deck's, raw K66 (shear-free metric of L23 in brackets), by station; `noadh` = the yaml as written (SONATA without its own adhesive cells):

| eta | shell | style 2 | style 2 `noadh` | style 0 | style 0 `noadh` | T79 GJ_sc / CLT: s2 / s0 / s0 `noadh` / shell / deck |
|---|---|---|---|---|---|---|
| 0.50 | 0.992 | 0.906 (0.908) | 0.700 (0.678) | 0.918 (0.917) | 0.710 (0.683) | 0.922 / 0.932 / 0.694 / 1.007 / 1.016 |
| 0.65 | 0.919 | 0.977 (0.977) | 0.793 (0.757) | 0.994 (0.990) | 0.819 (0.779) | 1.043 / 1.057 / 0.831 / 0.979 / 1.067 |
| 0.80 | 0.805 | 0.962 (0.957) | 0.857 (0.815) | 0.974 (0.967) | 0.870 (0.826) | 1.172 / 1.184 / 1.011 / 0.974 / 1.224 |
| 0.85 | 0.904 | 0.963 (0.960) | 0.881 (0.855) | 0.970 (0.967) | 0.889 (0.862) | 1.135 / 1.143 / 1.019 / 1.064 / 1.183 |

* TE-closure share of GJ = 1 - `noadh` / base (shear-free; raw in brackets): 0.50: style 2 25.3 % (22.8), style 0 25.5 % (22.6); 0.65: 22.6 (18.9) / 21.4 (17.6); **0.80: 14.8 (10.9) / 14.6 (10.7)**; 0.85: 11.0 (8.5) / 10.9 (8.4). L23's "~15 % of GJ at 0.80" is 14.8 % in style 2 and 14.6 % in style 0 (same metric, mesh-400 tables). The T79 integral with the TE cell carrying no flow is 0.473 / 0.552 / 0.751 / 0.803 of its closed-TE value at 0.50 / 0.65 / 0.80 / 0.85.
* The L23 solid (CalculiX, own mesh; stored, not re-measured): GJ_pure / deck bonded 0.943 at 0.50 and 0.810 at 0.80 (as-written `through` 0.872 / 0.702). The `noadh` table at 0.80: style 2 0.815, style 0 0.826 (distance to the solid 0.005 and 0.016); at 0.50 the base tables (0.908 / 0.917) are the closest (the solid is 0.943), the `noadh` ones are 0.678 / 0.683.
* EI_edge over the deck's, shear-free (raw): 0.50 style 2 0.925 (0.937), style 0 1.011 (1.021); 0.65 0.854 (0.849) / 0.910 (0.901); **0.80 0.816 (0.811) / 0.857 (0.851); 0.85 0.746 (0.736) / 0.771 (0.761)**; `noadh` / base EI_edge is 0.989-0.995 at all four stations in both styles (the adhesive moves EI_edge by <= 1.1 %). Model / CLT in EI_edge at 0.80 and 0.85: shell 0.987 / 1.027, style 2 0.958 / 0.971, style 0 1.006 / 1.003, deck 1.182 / 1.319.
* Not re-measured (outside this unit): the filler bracket of L21 (SONATA 2021, 0.73 none / 0.82 adhesive / 1.18 glass_uni at 0.85) and the torque / power sensitivities of L22 (shell-route numbers; +0.54 % / +0.90 % / -0.006 % stand as stored).

## 4. D21 — BeamDyn tip twist, deck vs SONATA, T71 harness (order 32, refine 32, up 0, production loads, linear = noload + 100 (rot - noload))

| variant | stored style 2 [deg] (% of deck) | control (re-run) | **style 0** | style 0 flap / edge [m] |
|---|---|---|---|---|
| deck | -2.4738 | -2.4738 | -2.4738 | 17.948 / 1.3486 |
| son_full (SONATA full 6x6, M son) | -2.9722 (+20.1) | -2.9722 | **-3.1461 (+27.2)** | 17.708 / 1.5613 |
| son_K (K son, M deck) | -2.8496 (+15.2) | same | -3.0380 (+22.8) | 17.697 / 1.5706 |
| son_diag (deck K scaled to son diagonals) | -2.4685 (-0.2) | same | -2.5058 (+1.3) | 17.677 / 1.3545 |
| deck_sonSC (deck + son k16, k26) | -2.7552 (+11.4) | same | **-2.9159 (+17.9)** | 17.950 / 1.3482 |
| son_deckSC (son K with deck k16, k26) | -2.5513 (+3.1) | same | -2.5699 (+3.9) | 17.695 / 1.5711 |
| noadh_full (as written) | -6.3044 (+154.8) | same | **-6.3925 (+158.4)** | 17.749 / 1.5059 |

C = BD(SONATA) - BD(deck) in % of |deck|: style 2 -20.1 (shear-centre terms 11.4, mass 5.0, other couplings 3.1, diagonals -0.2), **style 0 -27.2 (shear-centre terms 17.9, mass 4.4, other couplings 3.9, diagonals +1.3)**; the parts do not add exactly (cross terms, as in L117). With the stored shell (N20, production, wall-flow equal read, last ring "NOT a resolved number", T66): shell tip twist -3.0827; shell - BD(SONATA) = -4.5 % (style 2) -> **+2.6 % (style 0)** of |deck| (shell / BD(SONATA) 1.037 -> 0.980); the shell - deck gap (-24.6 %) is the stored one. The twist-profile alpha (z >= 90) of L117 was not re-measured (section 9).

## 5. D22 (store row 34 note), D23, D24

**D22 — S-7 theta_BD / theta_ref66** (band means over the rings of 0.2-0.85 of the tip z, BeamDyn +-1000 N m about the N20 tip-ring normal; theta_ref66 = deck raw K66; `d22.md`):

| BeamDyn variant | stored / control (style 2) | style 0 |
|---|---|---|
| deck | 0.9568 | 0.9568 (table-independent) |
| SONATA own adhesive (son_full) | 1.0066 | **0.9949** |
| SONATA as written (noadh_full) | 1.2203 | **1.2028** |
| son_noSC (k16 = k26 = 0) | 0.9980 | 0.9856 |
| 1-D integral vs deck K66, SONATA / as written | 1.0538 / 1.2437 | 1.0407 / 1.2245 |

son_full - deck 4.97 pp -> 3.81 pp; as written - deck 26.35 -> 24.60 pp; the couplings k16 / k26 move the BD ratio 0.86 -> 0.93 pp (deck: 0.91). The inventory's GJ-only derivation (1.0066 / 1.0136 = 0.9931) against the measured 0.9949: 0.18 pp. **The store row and the contract are not edited**; what the note's numbers become is the right-hand column. "shell / BD": the stored mean-of-ring-ratios 1.2468 / 1.1924 / 1.0166 cannot be re-computed (the shell S-7 ring series is gone); the ratio of band means (1.176426 / BD ratio, label D) is 1.2295 (deck), 1.1688 (son_full, control) -> 1.1825 (style 0), 0.9640 -> 0.9781 (as written): on the control it differs from the stored definition by 1.4 %, 2.0 % and 5.2 %, so style-0 values of the stored definition are **NOT ESTIMABLE**. The S-7 anchor (17.64 %, shell vs deck) is the deck's and untouched.

**D23 — shear-centre shift D_F [m]** (flap tip force shift that cancels the twist rate; unit tip loads at z = 117; BeamDyn rows and the straight-beam recon of each table):

| source (mesh) | z 40 | 55 | 70 | 85 | 100 |
|---|---|---|---|---|---|
| shell N20 eq (stored) | -0.101 | -0.029 | -0.009 | +0.081 | +0.204 |
| shell N30 eq (stored) / CalculiX S8R N20 (stored) | -0.216 / -0.107 | -0.031 / -0.028 | -0.016 / -0.009 | +0.085 / +0.080 | +0.185 / +0.199 |
| solid closed TE, C3D20R (L118, own mesh) | | +0.068 | +0.083 | +0.161 | +0.147 |
| BD deck | +0.092 | +0.077 | +0.096 | +0.149 | +0.121 |
| BD son_full: style 2 (control = stored) | +0.093 | +0.053 | +0.086 | +0.163 | +0.141 |
| **BD son_full: style 0** | +0.085 | +0.068 | +0.104 | +0.175 | +0.143 |
| BD noadh_full: style 2 / **style 0** | +0.228 / +0.219 | +0.233 / +0.248 | +0.239 / +0.253 | +0.263 / +0.267 | +0.192 / +0.195 |
| recon: deck / style 2 / **style 0** | +0.084 / +0.092 / +0.082 | +0.078 / +0.058 / +0.071 | +0.094 / +0.080 / +0.096 | +0.150 / +0.165 / +0.178 | +0.119 / +0.140 / +0.142 |

Style 0 - style 2 (BD son_full): -0.008, +0.015, +0.018, +0.012, +0.002 m (recon: -0.010, +0.013, +0.016, +0.012, +0.002); recon - BD son_full stays within 0.008 m in both styles (style 2 0.007, style 0 0.008). BD son_full minus the L118 solid (closed TE): style 2 -0.015, +0.003, +0.002, -0.006; style 0 0.000, +0.021, +0.014, -0.004. The solid "as written" (L118: +0.083 / +0.176 / +0.198 at z 70 / 85 / 100) differs from BD noadh_full by +0.156 / +0.087 / -0.006 (style 2) and +0.170 / +0.091 / -0.003 (style 0). Couplings (`couplings.md`, band 0.20-0.85, rms of the difference over rms(deck)): k16 style 2 - deck 0.117, style 0 - deck 0.167, style 0 - style 2 0.138; k26 0.302 / 0.278 / 0.039; K34 0.096 / 0.081 / 0.039; K35 0.750 / 0.776 / 0.057 (N09 / Q8 answered by measurement: k16 differs between styles by 14 % of the deck's rms, k26, K34, K35 by 4-6 %).

**D24 — T73 lever fits D_F = a + b lever (window 71-81 m, shell N15 / N20 / N30 and the solid), with the recon of each table** (`d24_*.txt`; slopes and the shell and solid intercepts do not depend on a SONATA table and are the stored ones):

| | b_F [/m] | a_F [m] | recon at lever 0 | shell / solid minus recon at lever 0 | gap at the tip lever (41 m) |
|---|---|---|---|---|---|
| shell N20 (mean read) | -0.00378 | +0.1692 | style 2 +0.1317 / **style 0 +0.1503** / s2 `noadh` +0.2590 / s0 `noadh` +0.2708 | +0.0375 / **+0.0189** / -0.0898 / -0.1016 | -0.1172 / **-0.1359** / -0.2445 / -0.2564 |
| shell N15 / N30 | -0.00385 / -0.00370 | +0.169 / +0.165 | same | (style 0: +0.0187 / +0.0148) | (style 0: -0.1388 / -0.1373) |
| solid t1_base (area / oml) | -0.00281 / -0.00289 | +0.1247 / +0.1265 | same | style 2 -0.0070 / -0.0052; **style 0 -0.0256 / -0.0238** | style 2 -0.1224 / -0.1238; **style 0 -0.1411 / -0.1424** |

The slope ratio solid / shell (0.74) and the shell - solid intercept offset (0.044 m, the "+0.04 m" of L120) are independent of the SONATA table and stay open as L120 states. The S-7 decomposition BD ratios are D22.

## 6. What each arbiter supports (README section 3, applied literally; one clause added, in the cautious direction)

Rule: an arbiter supports a model on a quantity only if that model is the closest to it AND the other models are separated from it by more than the larger of the declared uncertainties. **Added here, stricter than the README:** no "supports" is said when the closest model is itself farther from the arbiter than the sum of the arbiter's and the model's declared uncertainties. Uncertainties used: T79 idealisation envelope (`t79/RESULT.md` section 7: EI_edge 4.1 %, EI_flap 1.1 %, GJ ~0.2 % and conditional on a closed TE; EA: none stated), style 0 (caption), style 2 (<= 0.3 %), the L118 solid for D_F (<= 0.0042 m), shell: none declared.

| argument | arbiter and its value | supports | note |
|---|---|---|---|
| EI_flap, 0.20-0.85 (D18) | T79 integral: shell 0.996, style 0 0.973, style 2 0.914, deck 0.954 (model / CLT) | **the shell** (0.4 % from it; style 0 is 2.7 % below, outside 1.1 % + 0.3 %; style 2 8.6 %) | at 0.50 style 0 is 0.884 of the integral, shell 0.998 |
| EI_edge, 0.20-0.85 (D18) | T79: shell 0.987, style 0 0.951, style 2 0.903, deck 1.043 | **none decides between the shell and style 0** (3.6 % apart, inside the 4.1 % envelope); style 2 (9.7 % below) and the deck (4.3 % above, 5.6 % from the shell) lie outside it | style 0's own +-2 % at 0.45-0.50 does not change this |
| GJ, 0.20-0.85 (D18) | T79 (closed TE): shell 0.950, style 0 1.023, style 2 1.010, deck 1.062 | **none**: the nearest (style 2, +1.0 %) is outside 0.2 % + 0.3 %; style 0 +2.3 %, shell -5.0 % | every GJ is conditional on a closed TE (open TE: 0.47-0.80 of the value) |
| EA, 0.20-0.85 (D18) | T79: shell 1.003, style 0 0.998, style 2 0.933, deck 0.943 | rule not applicable (no EA envelope stated); shell and style 0 are within 0.5 % of the integral, style 2 and the deck 6-7 % below | CarbonUD area: integral 0.1609 m2 at 0.50 vs L3 solid 0.1611, style 2 0.1464, style 0 -0.28..+0.23 % of the yaml (T2 `mesh05`) |
| TE closure carries ~15 % of GJ at 0.80 (D20) | `noadh` GJ (shear-free) / deck: style 2 0.815, style 0 0.826; solid bonded 0.810 (L23, own mesh, 3D-vs-2D 1.2-5.7 %) | **none decides between the two styles** (0.826 vs 0.815 is 1.1 %, inside the solid's 1.2 %); both `noadh` tables sit near the solid, both base tables 0.957 / 0.967 do not | at 0.50 the base tables (0.908 / 0.917) are the closest to the solid's 0.943, not `noadh` (0.678 / 0.683) |
| `noadh` GJ outboard vs the integral (D20) | T79 closed TE: `noadh` / CLT at 0.80 0.998 (style 2) / 1.011 (style 0), at 0.85 1.011 / 1.019; base 1.172 / 1.184 and 1.135 / 1.143 | `noadh` outboard of 0.80, base inboard (0.50-0.65 base 0.92-1.06 of the integral, `noadh` 0.69-0.83) | the same for both styles |
| EI_edge outboard (D20) | T79: 0.80 / 0.85 shell 0.987 / 1.027, style 2 0.958 / 0.971, style 0 1.006 / 1.003; deck 1.182 / 1.319 | **none decides among shell, style 2, style 0** (all within the 4.1 % envelope); only the deck is outside | the adhesive moves SONATA 2026's EI_edge by <= 1.1 % (both styles) |
| twist C and the shell - BD(SONATA) tip gap (D21) | no independent arbiter exists for the BeamDyn tip twist under production loads | **none** | the shell's last ring is not a resolved number (T66) |
| S-7 BD ratio (D22) | CalculiX S8R = shell (1.000620, L133): not independent of the shell | **none** | |
| D_F, z 55-100 (D23) | L118 solid closed TE (C3D20R, own mesh): BD son_full minus solid: style 2 -0.015 / +0.003 / +0.002 / -0.006, style 0 0.000 / +0.021 / +0.014 / -0.004 | **no consistent winner**: closest at z 55 is style 0 (0.000 vs 0.015), at z 70 and 85 style 2 (0.003 vs 0.021, 0.002 vs 0.014), at z 100 neither (0.006 vs 0.004 against 0.0042) | the style-0 uncertainty of D_F (couplings) was not measured: the rule's other half is missing |
| T73 intercept at lever 0 (D24) | solid 0.125-0.127, shell 0.169, recon: style 2 0.1317 (0.005-0.007 above the solid), style 0 0.1503 (0.019 below the shell, 0.024-0.026 above the solid) | **none** between the shell and the solid (L120's 0.044 m offset is open); a prismatic recon cannot arbitrate it | the style-0 recon lies between the two models, the style-2 recon beside the solid |

## 7. NOT ESTIMABLE (and why)

* Mesh convergence of the style-0 tables beyond T2's (mid-span EI_edge about +2 %; the eta 0.5 mesh 800 does not build): every style-0 number in this unit is conditional on it; the couplings' and `noadh`'s convergence were never measured, so no uncertainty of style-0 D_F, k16, k26 or of the `noadh` rows exists.
* The shell / BD ratio of S-7 in the stored mean-of-ring-ratios definition for style 0 (the shell ring series `decompose_N20.npz` is gone; only the ratio of band means, 1.1825 (D), exists and differs from the stored definition by 1.4-5.2 % on the control).
* Whether the upstream deck is style-0-like or style-2-like (N01): the deck is in every table as a reference; neither style reproduces it in all four stiffnesses (EA +5.9 % / -1.1 %, EI_edge -8.1 % / -12.8 %, EI_flap +1.9 % / -4.4 %, GJ -3.6 % / -4.9 %, style 0 / style 2 over the deck, 0.20-0.85).
* D_E from the recon (not validated against BeamDyn: it differs by up to 0.5 m); the L117 twist-profile alpha (z >= 90) and the shell/BD profile ratios on the style-0 BeamDyn; the L21 filler bracket (SONATA 2021).
* Any L5 / OpenFAST consequence (T3, T4, T7).

## 8. Texts for T8 (D19, D25, D26): listed, none edited

* **D19** (`odd/tasks/l3-v2-closure.md:16-19`, R3 / R4; `scripts/known-red-full.txt:29-32`; `l3-outboard-section-stiffness.md:154`, `:186`): R3 "S-1 EI_edge 8.57 %: D2 deck TE filler stiffness; shell and three section solvers agree outboard" — style 0 / deck EI_edge 0.919 (0.20-0.85), 1.021 at 0.50, 0.851 / 0.761 at 0.80 / 0.85; shell / style 0 EI_edge 1.039 (was 1.095). R4 "S-1 EA 7.00 %: deck under-represents the yaml spar cap ~9 % at 0.50 (SONATA layer-end rounding)" — that 9 % is a parameter of style 2 (CarbonUD -9.3 .. -7.3 % of the yaml; style 0 -0.28 .. +0.23 %); style 0 / deck EA 1.059 (0.20-0.85), 1.077 at 0.50 against shell / deck 1.064 / 1.089; shell / style 0 EA 1.005. Registry entries and test results unchanged (X03).
* **D25** (the `noadh` family; `docs/validation_cross_model.md:46` "BD SON-w", `logs/l3v2/p7n71/sonata_noadh`, `centres_deck_noadh`): style-0 `noadh` now exists (T2 C01); BD tip twist as written -6.3925 deg (style 2 -6.3044), S-7 1.2028 (1.2203), D_F as written +0.219 / +0.248 / +0.253 / +0.267 / +0.195 (style 2 +0.228 / +0.233 / +0.239 / +0.263 / +0.192), GJ `noadh` / base at 0.80 0.893 raw (0.891).
* **D26** (`l3-outboard-section-stiffness.md` L12-L23; `l3-v2-closure.md` S14 / S16 `:586-596`, `:697-705`, `:2336-2361`; `l3-closure.md:46-47`): L23 "SONATA 2026 GJ / flap / edge / EA over deck: 0.904 / 0.880 / 0.927 / 0.990 at 0.50, 0.957 / 1.000 / 0.819 / 0.992 at 0.80" — style 0 on the same metric (mesh 400): 0.917 / 0.949 / 1.011 / 1.077 and 0.967 / 1.024 / 0.857 / 1.022; "adhesive deleted 0.815 vs solid 0.810" -> 0.826; "TE closure ~15 % of GJ at 0.80" -> 14.6 %; L117 "-20.1 %, k16 / k26 11-12 pp" -> -27.2 %, 17.9 pp (section 4); L133 "0.9568 / 1.0066 / 1.2203" -> 0.9568 / 0.9949 / 1.2028; L118 / L120 D_F and intercept numbers -> sections 5.
* Store row 34 note (`docs/validation/rows/34-blade_s7_torsion.yaml:31`) and `contract.yaml:67` quote the L133 triple: only the note changes, the anchor value (17.64 %) is the deck's.

## 9. Commands, deviations, skipped, additions

Commands (login, `scripts/aeroenv.sh env IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT" PYTHONPATH=$PWD python tools/sonata_style0_t5.py <cmd>`; each exit 0): `d18`, `couplings`, `d20`, `d24` (cmd_*.out); `ctl-bd --main bd/ctl_main.json --comp bd/ctl_comp.json` (PASS) and `ctl-s7 --s7 bd/ctl_s7.json` (PASS) before the style-0 jobs; then `d21 --control bd/ctl_main.json --new bd/s0_main.json`, `d23 --control bd/ctl_comp.json --new bd/s0_comp.json`, `d22 --control bd/ctl_s7.json --new bd/s0_s7.json`; `logs/sonata_style0/t5/derived.py` (-> `derived.out`, label D). Jobs: `sbatch --partition=sequana_cpu_dev --job-name=<name> scripts/slurm/sonata_style0_t5_{bd,s7}.sbatch {2|0}`.

Checks: `scripts/aeroenv.sh python -m pytest tools/tests/test_sonata_style0_t5.py tools/tests/test_sonata_style0_t5_bd.py -q -p no:cacheprovider`: 48 passed (`green_tools.out`; RED before the tools existed: `red.out`: collection error x2); `ruff check` on the four files: All checks passed. Manifest before / after (`checksums_{before,after}.json`, 708 files: the T2 products and r1 station directories, the stored BeamDyn / section / shell / T73 / T79 inputs, the harness tools, the spec, `AGENTS.md`, the registries, contract and store row 34): `compare-manifest` added 0 / removed 0 / changed 0, exit 0, the two files byte-identical (sha256 `270f1f46...b16c`). `git status --short` after vs before (the before snapshot already held the two tools and the tests; the two sbatch files were added after it): the differences are the two sbatch files of this unit and files of other tasks (T3, T4, T7); no tracked file is modified by this unit.

Deviations: (1) RED was observed for the first two modules, the TE-open reader and the coupling summary; it was NOT observed separately for `compare_cases` (empty-set guard), `comp_control`, `bd_controls`, `ctl-bd`, `s7_control`, `ctl-s7` (their tests were written in the same step as the code). (2) The first `d20` read the thin-wall integral's `gj_open` (the open-section part of GJ) as "open TE"; found by reading `l5tw_t79_report.py` before using it, fixed with a test (`clt_te`, RED observed), the wrong outputs kept in `superseded/d20_v1_wrong_te_field.*`; no number of it appears in this RESULT. (3) `couplings` first had no summary; the rms summary was added (test-first) and the first output kept in `superseded/couplings_v1_no_summary.*`. (4) The "supports" rule has one added clause (section 6). (5) Submission delays (section 1): no job failed, none was resubmitted (only refused submissions were retried).

Skipped, with reasons: the L117 twist-profile alpha and the shell profile on style-0 BeamDyn (not in the task line); the filler bracket of L21 and the L22 sensitivities (shell-route / SONATA 2021, not SONATA-derived or not in scope); a style-0 BeamDyn `up -4` run (the stored D21 numbers quoted by the inventory are up 0); any shell, OpenFAST, BEM or L5 run; the `x1` kinds were run (as stored) but not tabulated.

Scratch outside the worktree, not deleted: `$SCRATCH/tmp/sonata_style0/t5/{ctl_bd,s0_bd,ctl_s7,s0_s7,job-11794958,job-11794965,job-11794968,job-11794973}` (BeamDyn case directories and job logs). `logs/sonata_style0/t5/` is git-ignored (`git add -f` as for the other logs).

Additions beyond the smallest change: `tools/sonata_style0_t5_bd.py` (needed: `l7n_bd.py` must not be edited and reads the style-2 directories through module attributes; the driver gates and stamps), the `ctl-bd` / `ctl-s7` gates (README section 6 requires the style-2 control before a style-0 job; they make that gate a command), `clt_te` / `coupling_summary` (corrections / reading aids found necessary in deviations 2 and 3), `derived.py` (the D-labelled arithmetic of this RESULT in a re-runnable record).
