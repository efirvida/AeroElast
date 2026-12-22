# sonata-style0-adoption T8 part (a): REPORT — the deck, the style-2 table and the style-0 table side by side, and what the evidence says about which one represents the blade the yaml describes

2026-12-21, branch `feat/windio2-support`. Written for S1 ("reporto ambas tablas contra el deck de NREL") and S2 (verbatim: "no puede ser una desicion mia, la desicion es cual de los tres representa mejor la fisica del problema. la Fisica es unica mi opinion es subjetiva frente a esos tres numero").
**Nothing is adopted by this report.** It changes no store row, anchor, registry entry, band, contract line or document. T8 part (b) (the documents that quote SONATA ratios) is NOT started and no file of it was touched. Files written: `logs/sonata_style0/t8/{REPORT.md, recompute.py, recompute.out, recompute.json, tables_per_station.md}` only.

**Update note, 2026-12-21 (T8 part (b) session; this is the only text added to the report since 876c0756, everything else is as committed).** (1) Section 5.5: the PENDING paragraph is replaced by the measured T7 long rows (the six `table_fc` rows, the two findings against the pre-set expectation, the D arithmetic of the Z5 / Z6 split with the OLAF pair, attribution still open), source `t7/RESULT.md` sections 7-10 and L19 (commit `047aa55d`). (2) Section 5.4: the full T13 chain rows of T6 PART4 (L18) and the A20 not-run decision with its scope were added after the existing paragraph (the six chain products and the A20 decision were already summarised there and in section 6). (3) Three sentences that said the long rows were pending were rewritten in place with the old wording quoted or dated: section 6 T7 bullet, section 7 row Q9, section 8 second-to-last bullet. (4) Line 4 ("T8 part (b) ... is NOT started") and the T8 bullet of section 6 describe the state at 876c0756 and are kept as written; part (b) and its edit list are in `DOC_EDITS.md`. Nothing else was rewritten; no number of sections 1-4 was changed.

Labels used on every number: **M** measured by a job of this feature (or by the earlier unit that measured it); **R** recomputed here from stored tables (`recompute.py`); **Q** quoted from a document, not recomputed here; **D** derived by labelled arithmetic (not a measurement); **I** inference (a reading, not shown). Strength words in section 4: *strong* = two or more references that do not share an idealisation agree and a cause is shown; *moderate* = one independent reference, or one reproduction; *weak* = arithmetic or a single unreplicated observation.

## 0. How the numbers of section 2 were made

`logs/sonata_style0/t8/recompute.py` (stdlib + numpy, login node, no SONATA, no solver, no job; `TMPDIR=$SCRATCH/tmp/t8 scripts/aeroenv.sh python -I logs/sonata_style0/t8/recompute.py logs/sonata_style0/t8`, exit 0; its text is `recompute.out`, every number `recompute.json`). Inputs, read only: the deck `tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat` (26 stations); style 2 = A04 `logs/l3v2/p7n71/sections/sonata_yaml.json`; style 0 = T2 replicate 1 `logs/sonata_style0/t2/products/sonata_style0_base_r1.json` (the adopted table); the T79 thin-wall integral `logs/l5_twoway/t79/clt_stations.json`; areas from `logs/sonata_style0/t2/mesh05/areas.json` and `logs/sonata_style0/t6/deficit.json`. Definitions are those of INVENTORY 1.4 and T79 / T5: deck-frame diagonals EA = K[2,2], EI_edge = K[3,3], EI_flap = K[4,4], GJ = K[5,5], mass = M[0,0]; band mean = arithmetic mean of the per-station ratios. Against the integral: GJ = shear-centre GJ (`l5tw_t79_tables.decompose`), as T79 and T5. Style 0 (T2 r1) differs from T84's table only at eta 0.10 (max |ratio - 1| 2.3e-5), which is in no band, so the band means below are those of INVENTORY 1.4 as well.

## 1. The three columns: what each table is (mesh, version, where its convergence evidence lives)

| | deck (O01) | style 2 (A04) | style 0 (T2 replicate 1) |
|---|---|---|---|
| file | `tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat` | `logs/l3v2/p7n71/sections/sonata_yaml.json` (sha256 prefix `cad5495fe1cf`) | `logs/sonata_style0/t2/products/sonata_style0_base_r1.json` (`e539ba0333ef`) |
| made by | NREL, "SONATA/ANBA4" (`ReleaseNotes.md:25`); regenerated at upstream commit deef925 (2021-11-29); candidate SONATA 0790d49 (2021-11-23) or c43a67a (2022-01-13), ANBA4 ~8cea675 (2021-06-11) (Q, `l3-outboard-section-stiffness.md` L13); windIO v1 yaml | our driver, SONATA c067e7a + ANBA4 9204862, `cutoff_style` not passed = SONATA default 2 (T84 cause; INVENTORY 1.1) | same SONATA c067e7a + ANBA4 9204862, `cutoff_style` 0 passed and read back (T1 `bed4e9b1`, `a4703af2`) |
| SONATA mesh | **not recorded** | 400 | 400 |
| `cutoff_style` | **not recorded anywhere in the repository (N01)** | 2 (default) | 0 |
| station 0.55 | upstream value | **interpolated** between 0.50 and 0.555 (SONATA fails at 0.55 in style 2 at every mesh, `InsertKnots`) | built directly |
| convergence evidence | none for the deck itself. The 2021 code on the same yaml shows 3 % in EI_edge between its R200 and R400 at 0.50 (Q, L13-L16 of `l3-outboard-...`) | `t2/mesh05` (style 2, 0.45-0.65, N 200-800): EA, EI_flap, GJ, shear converged from N = 300 at 0.45 / 0.50 (steps <= 0.21 %), EI_edge <= 0.3 % per step; 0.55 fails at every N. Reproducibility: T1 gate G-b (control vs A04) M bitwise at 26 stations, K 4.3e-14 at eta 0.1 only | `t2/RESULT.md` 7 (6 stations x N 200 / 400 / 800; eta 0.50 at N = 800 does not mesh), `t2/mesh05` (0.45-0.65, N 200-800), `t2/RESULT.md` 4 (3 replicates, 26 of 27 stations reproducible, eta 0.1 scattered K 1.26e-5), `t2/massprobe` and `t2/screen` (per-layer mass at all 26 stations). **Not converged: EI_edge and mass at 0.45 and 0.50 (+1.41 % N 300 -> 400, +1.95 % 400 -> 500; N 600 / 800 do not build).** No convergence evidence at the other 19 stations beyond the 6 of T2 section 7, none for the couplings or for `noadh` |

## 2. The numbers

### 2.1 Band means (R; mean of the per-station ratios; columns EA, EI_edge, EI_flap, GJ, mass per length)

| band | style 2 / deck | style 0 / deck | style 0 / style 2 |
|---|---|---|---|
| 0.25-0.65 (9 stations) | 0.986 / 0.884 / 0.931 / 0.938 / 0.968 | 1.070 / 0.932 / 1.007 / 0.951 / 1.021 | 1.085 / 1.054 / 1.081 / 1.014 / 1.055 |
| 0.20-0.85 (14 stations) | 0.989 / 0.872 / 0.956 / 0.951 / 0.971 | 1.059 / 0.919 / 1.019 / 0.964 / 1.016 | 1.071 / 1.054 / 1.066 / 1.014 / 1.046 |
| 0.20-0.85 without 0.55 (style 2 interpolates it) | 0.988 / 0.863 / 0.959 / 0.951 / 0.969 | 1.057 / 0.910 / 1.019 / 0.963 / 1.013 | 1.070 / 1.054 / 1.064 / 1.013 / 1.045 |

Band means of the absolute values (R; EA [N], EI_edge, EI_flap, GJ [N m2], mass [kg/m]); band 0.20-0.85: deck 1.683e10 / 1.575e10 / 6.609e9 / 4.522e8 / 349.6; style 2 1.664e10 / 1.407e10 / 6.310e9 / 4.388e8 / 337.9; style 0 1.792e10 / 1.476e10 / 6.797e9 / 4.435e8 / 354.5. Band 0.25-0.65: deck 1.981e10 / 1.941e10 / 7.533e9 / 3.752e8 / 400.9; style 2 1.953e10 / 1.683e10 / 7.043e9 / 3.538e8 / 386.3; style 0 2.119e10 / 1.770e10 / 7.631e9 / 3.581e8 / 407.6.

Read as arithmetic only: neither table reproduces the deck in all four stiffnesses and the mass. Over 0.20-0.85 style 0 is above the deck in EA (+5.9 %), EI_flap (+1.9 %) and mass (+1.6 %) and below it in EI_edge (-8.1 %) and GJ (-3.6 %); style 2 is below it in all five (-1.1, -12.8, -4.4, -4.9, -2.9 %).

### 2.2 Per station, ratio to the deck, style 2 / style 0 (R; the adopted 26-station set; `*` = style 2 interpolated)

| eta | EA | EI_edge | EI_flap | GJ | mass |
|---|---|---|---|---|---|
| 0.000 | 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 0.999 | 1.000 / 1.000 |
| 0.010 | 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 0.998 | 1.000 / 1.000 |
| 0.020 | 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 0.999 | 1.000 / 0.998 | 1.000 / 1.000 |
| 0.030 | 1.002 / 1.001 | 1.007 / 1.006 | 1.005 / 1.003 | 1.006 / 1.003 | 1.002 / 1.002 |
| 0.040 | 1.004 / 1.002 | 1.013 / 1.013 | 1.011 / 1.008 | 1.012 / 1.009 | 1.004 / 1.004 |
| 0.050 | 1.007 / 1.004 | 1.019 / 1.019 | 1.018 / 1.013 | 1.018 / 1.015 | 1.006 / 1.005 |
| 0.075 | 1.010 / 1.006 | 1.029 / 1.028 | 1.029 / 1.023 | 1.029 / 1.026 | 1.009 / 1.008 |
| 0.100 | 1.010 / 1.028 | 1.029 / 1.032 | 1.037 / 1.064 | 1.035 / 1.033 | 0.986 / 1.001 |
| 0.150 | 1.001 / 1.017 | 1.006 / 1.009 | 1.000 / 1.020 | 1.000 / 1.000 | 0.973 / 0.975 |
| 0.200 | 1.007 / 1.067 | 1.022 / 1.060 | 1.011 / 1.075 | 1.004 / 1.013 | 0.969 / 0.999 |
| 0.250 | 0.977 / 1.051 | 0.825 / 0.860 | 0.984 / 1.060 | 0.982 / 0.991 | 0.936 / 0.975 |
| 0.300 | 0.974 / 1.058 | 0.818 / 0.852 | 0.911 / 0.990 | 0.905 / 0.914 | 0.935 / 0.983 |
| 0.350 | 0.983 / 1.073 | 0.845 / 0.883 | 0.928 / 1.012 | 0.925 / 0.938 | 0.953 / 1.007 |
| 0.400 | 0.982 / 1.073 | 0.862 / 0.904 | 0.906 / 0.986 | 0.931 / 0.942 | 0.959 / 1.016 |
| 0.450 | 0.988 / 1.079 | 0.898 / 0.955 | 0.966 / 1.048 | 0.964 / 0.977 | 0.975 / 1.035 |
| 0.500 | 0.989 / 1.077 | 0.937 / 1.021 | 0.881 / 0.950 | 0.906 / 0.918 | 0.982 / 1.044 |
| 0.550* | 0.998 / 1.082 | 0.983 / 1.035 | 0.923 / 1.012 | 0.946 / 0.970 | 0.998 / 1.058 |
| 0.600 | 0.991 / 1.069 | 0.940 / 0.979 | 0.879 / 0.939 | 0.905 / 0.918 | 0.987 / 1.039 |
| 0.650 | 0.993 / 1.067 | 0.849 / 0.901 | 1.001 / 1.062 | 0.977 / 0.994 | 0.983 / 1.034 |
| 0.700 | 0.994 / 1.059 | 0.825 / 0.885 | 1.001 / 1.053 | 0.973 / 0.988 | 0.983 / 1.029 |
| 0.750 | 0.995 / 1.045 | 0.857 / 0.918 | 1.000 / 1.039 | 0.967 / 0.983 | 0.985 / 1.022 |
| 0.800 | 0.991 / 1.022 | 0.811 / 0.851 | 0.999 / 1.023 | 0.962 / 0.974 | 0.979 / 1.001 |
| 0.850 | 0.984 / 1.003 | 0.736 / 0.761 | 0.999 / 1.013 | 0.963 / 0.970 | 0.968 / 0.980 |
| 0.900 | 0.971 / 0.982 | 0.652 / 0.667 | 0.999 / 1.007 | 0.966 / 0.971 | 0.949 / 0.955 |
| 0.950 | 0.934 / 0.941 | 0.549 / 0.555 | 0.998 / 1.003 | 0.948 / 0.950 | 0.893 / 0.896 |
| 1.000 | 0.999 / 0.995 | 0.996 / 0.989 | 0.989 / 0.985 | 0.990 / 0.990 | 0.998 / 0.998 |

The absolute values (deck, style 2, style 0, and the three ratios) of every quantity at every station are in `tables_per_station.md` (R). Station 0.10 of style 0 sits 4 % above its neighbours in EI_flap / deck (1.023, 1.064, 1.020 at 0.075, 0.10, 0.15), and style 2 shows a smaller bump there; style 0 0.10 is the one `scattered` station (K 1.26e-5 across replicates, T2) and carries layer 12 (+30.6 kg/m, +1.8 % of M11, T2 screen); whether that bump is mesh, scatter or the section is not separated (I).

### 2.3 Recomputed against quoted (R vs Q): every disagreement

`recompute.out` checks 44 quoted vectors (INVENTORY 1.4 band means and five stations, T84 new / old and new / T79, T5 D18 and its T79 columns, T4 D14, T79 section 5, T2 mass gate, T6 N04 cap areas of IEA-15). Tolerance: 0.0015 for three-decimal quotes. **42 agree (largest difference 0.0005 on ratios). Two disagree, and they are one finding:**

1. **T84 `RESULT.md` section 1, "new / T79 thin-wall integral" GJ: quoted 0.970 (band 0.25-0.65) and 1.043 (0.20-0.85); recomputed with T79's shear-centre GJ 0.962 and 1.0225** (T5 quotes 0.962 / 1.023, T4 D14 1.0225, both agree with the recompute). The T84 values are reproduced exactly (0.9698 and 1.0425) by the raw diagonal K[5,5] over the integral's GJ. So it is a difference of definition, not of arithmetic: T84 used the raw diagonal and did not say so (T4 already noted it), T5 / T4 / T79 use the shear-centre GJ. Both numbers are correct under their definition; the report uses the shear-centre one (T79's primary) and names the definition wherever GJ against the integral appears. The other three T84 columns (EA, EI_edge, EI_flap: 0.995 / 0.928 / 0.940 and 0.998 / 0.951 / 0.973) agree to 0.0004.

Scope notes that are not disagreements (R): (a) the INVENTORY 1.4 "reading" sentences hold at the five tabulated stations (0.30, 0.40, 0.50, 0.60, 0.80) and are wider over the whole 0.30-0.80 grid: deck EI_flap above style 0 is +1.0 .. +6.5 % at the five stations but -4.6 .. +6.5 % over the grid (style 0 is above the deck at 0.45, 1.048); deck mass below style 0 is 1.6-4.2 % at the five stations, up to 5.4 % over 0.40-0.60; deck EA above style 2 is 0.9-2.6 % at the five, 0.2-2.6 % over the grid. (b) The "CarbonUD style 2 -9.3 .. -7.3 %" of L8 includes mesh 200 (-9.32 %); at mesh 400 it is -9.13 .. -7.28 % (R, `mesh05/areas.json`, 0.45-0.65); style 0 -0.28 .. +0.23 % is the same at mesh 400. (c) T5 `RESULT.md` section 0 prints the style-0 T73 recon intercept as 0.1505 m, `d24` / `derived.out` 0.1503 m (T5 itself flags it). (d) The T79 stored 'sonata' table equals A04 at the 14 stations to 0.0 (R), so the T79 numbers are on the table the old verdicts used.

### 2.4 Against the independent thin-wall laminate integral of the yaml (T79; R; model / integral; EA, EI_edge, EI_flap, GJ(shear centre), mass)

| band | deck | style 2 | style 0 |
|---|---|---|---|
| 0.20-0.85 (14 stations) | 0.943 / 1.043 / 0.954 / 1.062 / 0.987 | 0.933 / 0.903 / 0.914 / 1.010 / 0.958 | **0.998 / 0.951 / 0.973 / 1.023 / 1.002** |
| 0.25-0.65 (9 stations) | 0.930 / 0.999 / 0.934 / 1.011 / 0.976 | 0.917 / 0.880 / 0.869 / 0.950 / 0.944 | **0.995 / 0.928 / 0.940 / 0.962 / 0.996** |

Per station (R, 14 stations of T79): style-0 EA / integral is 0.991-1.004 at 0.25-0.85 (1.013 at 0.20); style-0 mass / integral 0.991-1.013 (0.99-1.02 incl. 0.20); style-0 EI_flap / integral 0.884 at 0.50 and 0.60, 0.913-0.969 at 0.30-0.55, 1.003-1.039 at 0.65-0.75, 0.99 at 0.80-0.85; EI_edge 0.916-0.926 at 0.25-0.45, 0.945 at 0.50, 0.922-0.955 at 0.55-0.65. The deck: EI_flap 0.924-0.945 at 0.25-0.65 and 0.97-0.99 at 0.70-0.85; EI_edge 0.922-1.078 at 0.25-0.65, 1.18 / 1.32 at 0.80 / 0.85; GJ(sc) 1.14-1.22 at 0.70-0.85. Full table in `tables_per_station.md`.

Tally (R; at how many of the stations each model is the closest to 1, and within 5 %; order deck / style 2 / style 0; bands 0.20-0.85, n = 14, and 0.25-0.65, n = 9):

| quantity | closest, 0.20-0.85 | within 5 %, 0.20-0.85 | closest, 0.25-0.65 | within 5 %, 0.25-0.65 |
|---|---|---|---|---|
| EA | 0 / 0 / **14** | 3 / 4 / **14** | 0 / 0 / **9** | 0 / 0 / **9** |
| EI_edge | 7 / 1 / 6 | 5 / 3 / 6 | 7 / 0 / 2 | 4 / 0 / 1 |
| EI_flap | 5 / 2 / 7 | 5 / 5 / 7 | 4 / 0 / 5 | 0 / 0 / 3 |
| GJ (shear centre) | 9 / 5 / 0 | 8 / 4 / 3 | 8 / 1 / 0 | 8 / 4 / 3 |
| mass | 1 / 3 / 10 | 13 / 7 / 14 | 1 / 0 / 8 | 8 / 2 / 9 |

Declared envelopes of the integral (Q, T79 section 7 / T5 section 6): EI_edge 4.1 %, EI_flap 1.1 %, GJ about 0.2 % and **conditional on a closed trailing edge** (open TE: x 0.49-0.54), mass conventions 0.77-1.18 %, EA none stated; the integral shares its thin-wall Euler-Bernoulli idealisation with our shell and not with SONATA; its web-plane gate is not met at 0.20-0.50 (effect on EI <= 1e-5, on GJ <= 0.075 %). T79 itself does not choose a table ("I do not choose which model is right").

## 3. What the evidence is (separated: measured, recomputed, quoted, inferred)

E1 **Spar-cap area against what the yaml defines** (the yaml's t x arc width). M / R: CarbonUD area / yaml A_off, mesh 400, IEA-15 at eta 0.25 / 0.40 / 0.50 / 0.60 / 0.80: style 2 -8.22 / -9.38 / -9.01 / -8.26 / -3.70 %, style 0 -0.01 / +0.09 / -0.20 / -0.28 / -0.43 % (R reproduces T6 to 0.005 pp). Q (T6, one build per station, no convergence / replicate evidence at style 0 on these blades, Q7): IEA-22 style 2 -6.22 .. -2.86 %, style 0 -0.41 .. +0.53 %; IEA-3.4 style 2 -5.50 .. -3.52 %, style 0 -0.23 .. +0.62 %. Independent references that agree among themselves at 0.50 (Q, L19 and T79): yaml hand integral 0.1648 (0.1619 curvature-corrected) m2, T79 0.1609, CalculiX solid 0.1611; style 2 0.1464, style 0 0.1606. Cause **shown** (Q, L19, `cbm/topo/cutoff.py:36-37, 61-72`, same in 2021 and 2026): style 2 rounds each layer end (`cutoff_depth = 1.2 t`), 0.867 t^2 per cap, predicted 0.148 m2 against 0.146 / 0.147 measured; the loss scales with t^2 (lost area / t^2 1.48-1.99 on all three blades under style 2, |x| <= 0.23 under style 0, T6).
E2 **Mesh fidelity of the layer polygons** (M, T2 massprobe / screen). Style 0: CarbonUD cell area / region area 0.9999-1.0000 at the 10 clean probed stations; net mesh excess -0.8 .. +1.8 kg/m (-0.2 .. +0.5 % of M11). Two defects: web-skin layer 1001 (1.2 mm glass_biax) carries +83.7 kg/m at eta 0.54 and +76.2 kg/m at 0.555 (cells 38 times the region area; K11 x4.49 and GJ x2.11 against 0.55), **at stations that are not in the table**, intermittent in eta (0.53, 0.55, 0.56, 0.57, 0.58 clean), present at every mesh 200-800, absent in style 2, cause not diagnosed; and the 26-station screen finds layer 12 (inner glass_triax skin) beyond its scale at 0.10 (+30.6 kg/m, +1.8 %), 0.20 (+8.1, +1.2 %), 0.55 (+0.90), 0.60 (+0.66) and the gelcoat at 1.00; the stiffness effect of these is not measured.
E3 **Mass against the layer-table integral** (M / R). Style 0 over 0.20-0.95 (16 stations where T79 is usable): -0.89 .. +2.07 %, -0.83 .. +0.56 % at the 10 clean probed stations (the integral's own conventions span 0.77-1.18 %); style 2 minus the integral: -12 .. -28 kg/m (carbon -19.7 .. -11.8). The "deck at 0.00 %" of L8 is a tautology: the yaml mass column is the deck's mass column (identical at 26 stations to 0.0); the integral is 3-5 % above that column at 0.45-0.65 (deck mass / integral 0.949-0.971 there, R). Style 0 / integral by material: CarbonUD 0.998-1.004, glass_uni 0.886-0.959, glass_biax 1.09-1.20: the agreement in total mass is partly a compensation of definition differences at the trailing edge and the web trim (T2 massprobe R3), and SONATA adds a TE adhesive (+1.8 .. +4.0 kg/m) that neither the yaml nor the integral carries.
E4 **EA** (R, Q). Style 0 / integral 0.998, within 1.3 % at 14 of 14 stations; style 2 0.933, deck 0.943. The L3 solid at 0.50 (Q, own mesh, 3D-vs-2D 1.2-5.7 %): EA / deck 1.083 bonded; style 0 1.077, style 2 0.989, deck 1.000. E_CarbonUD carries about 70 % of EA, so EA is the quantity most directly set by the cap area.
E5 **EI_flap** (R, Q). Against the integral: style 0 0.973 (0.20-0.85), 0.940 (0.25-0.65), **0.884 at 0.50 and 0.60**; style 2 0.914, 0.869, 0.819 at 0.50; deck 0.954, 0.934, 0.930 at 0.50. T5 applied its rule and found the integral supports the shell, not style 0, on EI_flap (style 0 2.7 % below, outside 1.1 % + 0.3 %). The L3 solid at 0.50 (Q; EI_min after axial condensation, not the same metric as the diagonal K[4,4]): flap / deck 1.073 bonded, 1.042 through, against the integral 1 / 0.930 = 1.075 (R): the two independent computations of the yaml agree with each other; style 0 is 0.950 of the deck. At 0.80-0.85 the solid is 1.004 / 0.997 (bonded, L16) or 1.025 (L23 metric) and style 0 1.023 / 1.013: agreement there. **The deficit is present in both 2026 styles at 0.25-0.60 and absent at >= 0.65 (style 0 / integral 1.003 at 0.65, 1.039 at 0.70); it is not the cap area (style 0's is right).**
E6 **EI_edge** (R, Q). Against the integral: style 0 0.951, style 2 0.903, deck 1.043 (0.20-0.85). T5: none decides between the shell and style 0 (inside the 4.1 % envelope); style 2 (9.7 % below) and the deck (4.3 % above) lie outside it. Style 0 / deck 0.919. The deck's outboard edge stiffness depends on a TE filler the yaml does not carry (Q, L21: deck inside the 2021 code's filler bracket 0.82-1.18 at 0.85). Style-0 EI_edge is not mesh-converged at 0.45-0.50 (+1.95 % from N 400 to 500, direction upward, i.e. toward the integral there: style 0 / integral 0.926 and 0.945 at 0.45 and 0.50 would be about 0.93 and 0.96 at N = 500, D).
E7 **GJ** (R, Q). Against the integral (closed TE): deck 1.062, style 2 1.010, style 0 1.023; style 0 is the closest at 0 of 14 stations (deck 9, style 2 5). T5: no arbiter decides (the nearest is outside 0.2 % + 0.3 %; every GJ is conditional on a closed TE). The yaml defines no layer across the flat back (T79 departure 1), so what "the yaml as written" implies for the TE closure is itself undefined; SONATA closes it with its own adhesive in all three tables (the closure carries 14.8 % of GJ at 0.80 in style 2, 14.6 % in style 0, T5 D20; the style-0 `noadh` / deck 0.826 against the solid 0.810). GJ cannot separate the three tables on the present evidence.
E8 **Deck provenance** (Q, `l3-outboard-section-stiffness.md` L12-L19; the 2021 outputs `$SCRATCH/tmp/t3b/out` are gone, so this is not re-verifiable here). SONATA 0790d49 + ANBA4 8cea675 in its own environment, on the windIO v1 yaml with two input repairs and a `ud` filler chosen by us, reproduces the deck's raw diagonals as: EI_flap 1.000 (+-5e-4) at every station 0.30-0.85, EA 0.984-1.004; **not** EI_edge (0.73-1.03) or GJ (0.86-0.98), which depend on the TE filler. Its CarbonUD at 0.50 is 0.1473 m2 (-9.0 % of the yaml hand value). Same cap-area loss as style 2, same `cutoff.py`. **Inference (I):** the deck was made with the style-2 construction and carries its cap deficit; it rests on one reproduction of two of four stiffnesses by a code run in an environment we rebuilt, and on the assumption that the 2021 default style was 2. Nothing in the repository records the deck's `cutoff_style` (N01); whether the 2021 `Blade` accepts the keyword was never tested (L4).
E9 **The 2026 pipeline differs from the 2021 one in flap at mid-span, with the same cap loss** (Q, L12-L16, L23). 2026 style 2 / deck at 0.30 / 0.40 / 0.50 / 0.60: flap 0.911 / 0.906 / 0.881 / 0.879 (R); 2021: 1.000 at every one of those stations. Cap areas 0.1464 (2026) and 0.1473 (2021) at 0.50, so the 12 % is not cap area. The step sits at the airfoil station 0.6382 (flap 1.000 from 0.64 outward). Hypothesis h1 (windIO v2 reader, TE / web topology, material / ply mapping) was never closed. D (arithmetic, not a measurement): a 2021-pipeline table with the full cap would be about +8 % (style 0 / style 2 at 0.50: +7.8 %) to +10.5 % (L19) in flap over its own 1.001, i.e. 1.08-1.11 of the deck, 1-3 % above the solid's 1.073; the 2026 style 0 (0.950) is 11 % below it: the independent solid lies between the two pipelines at 0.50.
E10 **Build robustness** (M). Style 2 cannot build 0.55 at any mesh (interpolated in A04) and shows the same N = 200 -> 300 jump as style 0 at 0.45 / 0.50 (+6.9 % GJ at 0.50; mesh 200 is the outlier in both styles); style 0 builds 0.55 but fails at 0.50 for N = 600 / 800 and at 0.45 for N = 800, shows E2's two defects, and is not bitwise reproducible at eta 0.10. No style-2 defect of E2's size exists at any probed station.
E11 **Agreement with our own shell is not evidence for either table** (the shell is ours; T5 D18: shell / style 0 EI_flap 1.027, EI_edge 1.039, GJ 0.938, EA 1.005 against shell / style 2 1.096 / 1.095 / 0.951 / 1.076). It is listed in section 5 as a consequence, not used here.

## 4. S2: which of the three represents the physics of the blade the yaml describes

Scope of the question as the evidence can answer it: "the blade the yaml describes" is the layer table as written (thickness x arc width, the listed materials). A real manufactured blade (ply drops as tapers, bond lines, resin) is not in the yaml and is not what any reference here measures. No preference is introduced; each statement carries its strength and its overturn condition.

### 4.1 Deck (O01)
For (Q / I): it is the published reference and the arbiter the contract uses (provenance, not physics); the 2021 code reproduces its EI_flap to four digits and its EA within 1.6 % (E8, moderate, I). Mass: -1.3 % of the integral over 0.20-0.85 (13 of 14 stations within 5 %).
Against: EA 0.943 and EI_flap 0.954 of the independent integral (0.930 and 0.934 at 0.25-0.65, 0 of 9 stations within 5 % in either), consistent with a cap that is about 9 % short at 0.50 (E1, E8; inferred through the reproduction); mass column 3-5 % below the layup integral at 0.45-0.65 (E3); outboard EI_edge 1.18 / 1.32 and GJ 1.14-1.22 of the integral at 0.70-0.85 (E6, E7, depends on a TE filler the yaml does not define); mesh, `cutoff_style` and exact SONATA commit unrecorded (N01); no convergence evidence of its own.
Not against: EI_edge band mean 1.043 and GJ 1.062 are within or near the integral's envelopes; the deck is the closest of the three to the integral in EI_edge at 7 of 14 stations and in GJ at 9 of 14.

### 4.2 Style 2 (`cutoff_style` 2, A04)
For (M): converged in EI_edge (<= 0.3 % per step) and in the other quantities from N = 300; bitwise reproducible; it is the SONATA default; its 2021 counterpart reproduces the deck's EA and flap (E8), which is a statement about the deck, not about the yaml.
Against: it removes 7-9 % of the spar-cap area at mid-span (and 3-6 % on two other blades) by construction, **shown against three independent references with a closed-form cause** (E1); EA 0.933, EI_flap 0.914 (0.869), EI_edge 0.903 (0.880) and mass 0.958 of the integral, it is the farthest in EI_flap (closest at 2 of 14 stations) and in EA (0 of 14); it cannot build station 0.55 (interpolated); an unexplained 12 % flap difference from the 2021 pipeline at the same cap area (E9) is common to both 2026 styles.

### 4.3 Style 0 (`cutoff_style` 0, T2 replicate 1)
For: cap area within 0.43 % of the yaml on IEA-15 and within 0.62 % on two other blades (E1, strong for IEA-15, weak for the other two: one build per station); cell / region 0.9999-1.0000 at probed stations (E2); EA within 1.3 % of the integral at 14 of 14 stations and agreeing with the solid at 0.50 (1.077 against 1.083, E4); mass within 1 % of the integral at the 10 clean stations (E3, partly a compensation); the closest of the three to the integral in EA (14 of 14), mass (10 of 14) and, by count, EI_flap (7 of 14).
Against: EI_flap 0.940 of the integral at 0.25-0.65 and 0.884 at 0.50 / 0.60, 11.6 % below both independent computations at 0.50 (E5, outside the integral's 1.1 % envelope; cause not identified, not cap area); EI_edge not mesh-converged at 0.45-0.50 (about 2 %, E6); the layer-1001 mesh defect of +76 / +84 kg/m at stations 0.54 / 0.555 shows the style-0 mesher can produce a gross error at a station that is not in the table, intermittent in eta and undiagnosed (E2); layer 12 beyond scale at 0.10, 0.20 (+1.8 %, +1.2 % mass; stiffness effect not measured); eta 0.10 scatter K 1.26e-5; build failures at 0.45 and 0.50 for N >= 600 / 800 (E10); no convergence evidence for couplings, `noadh` or the other blades; GJ closest at 0 of 14 stations (E7, not decisive); 12 stations have no usable integral (0.00-0.15, 1.00: they rest on the layer / region comparison alone).

### 4.4 What the evidence supports (three sentences)
**(1)** Style 2 is rejected as a representation of the yaml's layer content: it loses 7-9 % of the spar-cap area by a tool parameter, against three independent references and with a closed-form cause (*strong*), it is the farthest from the independent integral in EA, EI_edge, EI_flap and mass, and the deck inherits that deficit in EA and EI_flap if it was made with the same construction (*moderate*: inferred through one reproduction of two of four stiffnesses, N01). **(2)** Style 0 is the closest of the three to the yaml's layer content in the area-controlled quantities (cap area, EA, mass); *strong* for the cap area and EA on IEA-15 (independent references agree, cause shown), *moderate* for mass (compensation of definition differences), but its EI_flap at 0.25-0.60 (up to 11.6 % low at 0.50) is not shown to be right and is not separated from the deck's by any arbiter, its EI_edge carries about 2 % of unconverged mesh at 0.45-0.50, and GJ separates none of the three. **(3)** So the evidence supports "style 0 over style 2 and over the deck for cap area, EA and mass" and does not support a single best table for all four stiffnesses; no measured number here makes the deck, style 0 or style 2 the physical one in EI_flap, EI_edge or GJ.

What would overturn or complete it (each is a measurement that does not exist; none was run by this report):
* An independent 2D / 3D section solve of EI_flap and EI_edge at 0.25, 0.40, 0.50, 0.60 (T79's "NOT SHOWN"; the solid exists at 0.50, 0.80, 0.85 only). If it agrees with the integral, style 0 (and style 2) are 6-12 % low in flap at mid-span and the deck is the closer in that quantity; if it agrees with style 0 the integral's thin-wall idealisation is the cause. This is the measurement that decides conclusion (3).
* Closing h1 (why 2026 SONATA at the same cap area is 12 % below 2021 in flap at 0.30-0.60): a 2021-pipeline run at `cutoff_style` 0 (the directory `$SCRATCH/conda-envs/sonata2021` is present; whether it runs, and whether `Blade` accepts the keyword, was not tested here). A deck reproduced equally by the 2021 code at style 0 would overturn the inference that the deck carries the style-2 deficit; NREL's SONATA input (outside the repository) would settle N01 directly.
* A mesh-converged style-0 EI_edge at 0.45-0.50 (needs SONATA to build N >= 600 there) and the stiffness effect of the layer-12 and layer-1001 excesses: either could move the style-0 EI_edge ratio by a few per cent.
* A defined TE closure for "the yaml as written" before any GJ comparison can separate the tables.

## 5. Consequences: every dependent the feature re-measured (old beside new; colours exactly as each source RESULT states them)

Captions that apply (L11 and Q7): **U** = every IEA-15 style-0 number carries the declared uncertainty of L11: EI_edge not mesh-converged at eta 0.45-0.50 (+1.41 % N 300 -> 400, +1.95 % 400 -> 500), eta 0.1 scatter K 1.26e-5, net mesh mass excess within 0.5 % of M11 at 22 of 26 stations (0.10 +1.65 %, 0.20 +1.21 %) with its stiffness effect unmeasured, `noadh` unscreened, SONATA mesh 400; the shell is ONE mesh (N20) and nothing is mesh-converged. **Q7** = every IEA-22 / IEA-3.4 style-0 number carries: SONATA mesh 400, no mesh-convergence, no replicate / reproducibility and no mass-screen evidence at style 0 for these blades (one build per station); the L11 uncertainty of the IEA-15 reference is the only measured one and does not transfer. Style 2 (old) numbers are the stored ones; the controls the units report (Q) reproduced a stored number at 0.0 (T7's C06 G-B0c' within 0.0018 pp) except the failures listed in section 6.

### 5.1 T3: L5 rows against OpenFAST q0 (production, N20, band 5 %, ruler 100 (ours / ref - 1); `t3/RESULT.md` / `closing_table.md`; U)

| row | old rel | new rel | verdict old | verdict new | direction |
|---|---|---|---|---|---|
| P1 power | -0.13 % | -0.18 % | PASS | PASS | |
| P2 torque | -0.13 % | -0.18 % | PASS | PASS | |
| P3 thrust | +1.91 % | +2.13 % | PASS | PASS | farther |
| **D1 power flex - rigid (nodal)** | +9.45 % | **+10.78 %** | RED | **RED** | farther (gap -0.3745 -> -0.4221 pp, "resolved" by the S5 0.2 pp text rule both) |
| D1 (diag, CCBlade integral) | -4.99 % | -3.83 % | PASS | PASS | closer |
| **D2 torque (nodal)** | +9.43 % | **+10.76 %** | RED | **RED** | farther |
| D2 (diag) | -4.99 % | -3.83 % | PASS | PASS | closer |
| **D3 thrust (nodal)** | -8.31 % | **-9.71 %** | RED | **RED** | farther (gap +1.0120 -> +1.2002 pp) |
| **D3 (diag)** | -12.28 % | **-13.61 %** | RED | **RED** | farther |
| **F1 tip flap** | -5.86 % | -0.22 % | RED | **PASS (MOVED)** | closes by cancellation: shell - q0 = -0.0314 m = linear -0.335 + nonlinear +0.280 + closure +0.023 m (old blade -1.134 / +0.331 / -0.077); the linear term (-2.23 %) is 0.23 pp beyond the +-2 % line (Q10) |
| **E1 tip edge** | -8.64 % | -3.43 % | RED | **PASS (MOVED)** | -0.016 + 0.043 + 0.024 m |
| **W1 twist 0.6 R** | -56.54 % | **-58.00 %** | RED | **RED** | farther |
| **W2 twist 0.8 R** | -9.18 % | **-13.04 %** | RED | **RED** | farther |
| **W3 twist 0.95 R** | +17.76 % | +13.95 % | RED | **RED** | closer, still RED |
| R1 / R2 rigid power / torque | -0.34 % | -0.34 % | PASS | PASS | |
| R3 rigid thrust | +0.21 % | +0.21 % | PASS | PASS | |

Other configurations (verdict old -> new): box_skin F1 PASS -> PASS (+4.84 %, 0.164 pp from the line), E1 RED -> PASS (-0.33 %); follower F1 RED -> PASS (-2.29 %), E1 RED -> PASS (-2.69 %); both F1 PASS -> PASS (+2.28 %), E1 RED -> PASS (+0.41 %); **D1-D3 (nodal) and W1-W3 stay RED in every configuration** (e.g. W1 -52.78 / -56.39 / -51.07 %; D1 -17.87 / -38.60 / -74.15 % for box_skin / follower / both); the D1 / D2 CCBlade diagnostics are PASS in production and RED in the other three, the D3 diagnostic is RED in all four. D11 (T74 non-mesh budget, arithmetic): no row of the four configurations changes class (68 rows resolved before and after; smallest ratio 12.1). The style-0 mass moves the rigid q0 by +0.0001 % (power, torque) and -0.0008 % (thrust): nil at the row level (Q6 answered by measurement). The F1 / E1 PASS is a reading against a reference with the declared uncertainty, not a closure; adoption stays with the user. No flexible ladder, no BeamDyn standalone and no N30 was run on the adopted blade.

### 5.2 T4: L5 structure-side reads (`t4/RESULT.md`; no PASS / RED colour is stated for these; readings as the source states them; U)

| item | old | new | state / reading |
|---|---|---|---|
| D10 F1 BeamDyn linear term (% of old q0) | -7.56 % (-1.1338 m) | -2.23 % (-0.3346 m) | M; BeamDyn tip scale 0.9476 (flap), 0.9450 (edge); `t51` transfer equal to 3.8e-5 |
| D10 F1 nonlinear term | +2.21 % | +1.87 % | M; moved 0.34 pp (outside the 0.3 pp band of Q10, unattributed) |
| D10 E1 linear / nonlinear | -4.22 % / -2.41 % | +1.04 % / -2.77 % | M; nonlinear moved 0.36 pp (outside 0.3 pp) |
| D13 shell / SONATA tip flap (rotating; parked) | -7.61 % (-8.14 %) | -2.29 % (-2.49 %) | M |
| D13 deck / SONATA tip flap | -4.14 % (rotating) | +1.38 % (sign changes) | M |
| D14 SONATA / integral flap, 0.25-0.65 | 0.869 | 0.940 | R; stations inside 0.88-0.92: 1 of 9 -> 3 of 9 (the pre-set expected none) |
| D14 Euler-Bernoulli tip shell / SONATA flap; edge | -8.145 %; -4.101 % | -2.345 %; -0.173 % | R |
| D15 T82 sensitivity (14 variants) | stored | differences <= 0.151 pp / 0.019 deg; one class change (O8 E1 outside -> within, +0.493 % on the 0.5 % line) | M; T82's sentence stays true |
| D12 T75 swap | no calibrated f was ever stored (job FAILED "negative scale") | factor still needed 1.0803 -> 1.0237 (the table delivered 0.69 of the swap) | D, arithmetic only; not re-run |
| C11 (T2 one-way gate) shell / SONATA tip flap; edge; SONATA / deck tip flap | -3.99 %; -5.94 %; +3.91 % | +1.09 %; -1.04 %; -1.32 % | M, reading A (bounds pre-set, all inside); controls G11-1 / G11-2 PASS at 0.0 |
| C10 pair (T5f cross, AeroDyn-load set; eight tip factors adopted / old) | - | all inside the pre-set bounds (flap [0.9276, 0.9676], edge [0.9250, 0.9650]) | M, reading A, as a same-code pair (the pre-set control **failed**, section 6) |
| **0.95 R twist gap shell / SONATA** | about +20 % (wall_flow +26.5 %; `min_norm` +3.5 %; coned pair `ours` nonlinear +32.0 %, linear +50.3 %) | **still about +20 %** (wall_flow +20.4 %; `min_norm` -1.2 %; coned pair +27.8 %, +44.4 %) | **not closed by the style-0 table** (T4 L15) |
| D16 couplings, band-mean ratios style 0 / style 2 | - | K[0,5], K[1,5], K[2,3], K[2,4], K[3,4]: 1.025-1.094 (single stations up to 1.32 for K[0,5]); dimensionless shift <= 0.0081 | D, diagonal-driven |
| Expectations | 41 pre-set | 7 outside their written line (section 3 of T4), 30 inside, 4 with no range | e.g. edge factor 0.94499 not closer to 1 than flap 0.94761; centrifugal term +0.197 pp against +0.526 +- 0.3 |

### 5.3 T5: L3 arbitration (`t5/RESULT.md`; band 0.20-0.85, shell N20, SONATA 400; U)

| item | style 2 (old) | style 0 (new) | note |
|---|---|---|---|
| D18 shell / SONATA EI_flap | 1.096 | 1.027 | closer to 1 |
| D18 shell / SONATA EI_edge | 1.095 | 1.039 | closer |
| **D18 shell / SONATA GJ** | 0.951 | **0.938** | **farther from 1** (outboard 0.70-0.80 the same in both: 0.82-0.86) |
| D18 shell / SONATA EA | 1.076 | 1.005 | closer |
| D21 BeamDyn tip twist, full 6x6 (deg) | -2.972 | -3.146 | |
| **D21 C = BD(SONATA) - BD(deck), % of deck** | -20.1 % | **-27.2 %** | **farther**; shear-centre terms 11.4 -> 17.9 pp; shell - BD(SONATA) -4.5 % -> +2.6 % of \|deck\| |
| D22 store-row-34 note (S-7), own adhesive / as written / deck | 1.0066 / 1.2203 / 0.9568 | 0.9949 / 1.2028 / 0.9568 | row and contract **not edited**; the anchor value (17.64 %) is the deck's |
| D20 TE closure share of GJ at 0.80; adhesive effect on EI_edge | 14.8 %; <= 1.1 % | 14.6 %; <= 1.1 % | unchanged |
| D23 D_F style 0 - style 2 at z 55 / 70 / 85 / 100 | - | +0.015 / +0.018 / +0.012 / +0.002 m | no consistent winner against the L118 solid |
| D24 T73 intercept at lever 0 (m) | 0.1317 | 0.1503 | slopes and shell - solid offset do not depend on the table |
| Arbiters (T5 section 6) | | T79 supports the shell on EI_flap (style 0 2.7 % below, outside 1.1 % + 0.3 %); none decides EI_edge, GJ, the `noadh` GJ at 0.80, D_F, the T73 intercept; no independent arbiter exists for the BeamDyn tip twist or the S-7 ratio | |

D19 (S-1 residual texts R3 / R4) and the registry entries: unchanged (X03); D25, D26 are texts for T8 part (b), not edited.

### 5.4 T6: cross-model C3 (shell stored N20 vs BeamDyn + SONATA, % SON-a / SON-w; rule 5 %, one variant suffices; `t6/RESULT.md`)

| quantity | IEA-15 s2 -> s0 | IEA-22 s2 -> s0 | IEA-3.4 s2 -> s0 |
|---|---|---|---|
| C3 verdict | pass -> pass | **fail LC2 -> fail LC2** | **fail LC2 -> fail LC2 and LC3** |
| **LC2** | +0.16 / -0.13 -> **+4.87 / +4.55** (0.13 pp inside the band for SON-a; before it was a three-term compensation, now +10.15 x -0.83 x -4.00) | **+7.49 / +7.49 -> +10.68 / +10.67 (worse)** | **+29.79 / +29.74 -> +31.82 / +31.78 (worse)** |
| **LC3** | -4.82 / -6.25 -> -0.40 / -1.87 (the both-variant failure disappears) | -3.50 / -4.05 -> -1.76 / -2.25 | **+5.94 / +2.23 (SON-w-only pass) -> +9.46 / +5.78 (fail under both variants)** |
| LC1 (sign) | -5.93 / -5.62 -> -4.00 / -3.72 (shell stiffer) | -0.96 / -0.50 -> **+1.22 / +1.64 (sign flips, shell softer)** | +7.33 / +8.65 -> +7.22 / +8.50 |
| LC4 (sign) | -9.11 / -9.31 -> -3.68 / -3.90 | -4.56 / -4.57 -> -0.84 / -0.85 | **+4.35 / +4.32 -> +7.26 / +7.23 (softer in both, wider)** |
| mass | +1.94 / +2.26 -> -0.30 / +0.00 | +1.11 / +1.36 -> -0.47 / -0.25 | +1.22 / +1.96 -> -1.09 / -0.38 |
| modes 1F, 1E, 2F, 2E | inside 5 % in both | inside 5 % (|x| <= 1.73) | inside 5 % in both (1F SON-w -4.88 -> -4.99 %, 0.01 pp from the band) |

The style-2 LC2 failures do not change class (the stored attribution to the shell tip region, tip sampling and the IEA-3.4 root distortion does not depend on the style and is not contradicted). The L9 clause "shell stiffer than SONATA in all three blades is a systematic feature" reads, under style 0, IEA-15 stiffer, IEA-22 LC1 softer / LC4 stiffer, IEA-3.4 softer: not systematic (stated, not decided). The derived (D) values of the inventory against measured style 0: IEA-15 LC4 inside, LC1 missed by 3.30 / 3.02 pp, LC3 by 0.70 / 2.17 pp (no tolerance written, no pass / fail); the inventory's LC3 upper bound is not reproduced by its own ratios. T13 chain (FE_shell / EB_shell x EB_shell / EB_SONATA x EB_SONATA / BD_SONATA, SON-a): only the EB-stiffness factor moves (IEA-15 LC2 -5.47 -> -0.83, IEA-22 LC2 +0.73 -> +3.73, IEA-3.4 LC2 +33.49 -> +35.84, IEA-15 LC3 -4.78 -> -0.17, IEA-22 LC3 -0.74 -> +1.28, IEA-3.4 LC3 +3.45 -> +6.93 %); no C3 verdict changes. Captions: IEA-15 numbers U, IEA-22 / IEA-3.4 numbers Q7. N04 cap-area deficit: style 2 2.9-9.4 % on three blades, style 0 within 0.62 % (E1).

**T6 PART4: the T13 chain at style 0, full rows (added 2026-12-21; source `t6/PART4.md` section 2, L18, commit `5fef2684`; login node, zero jobs; U for IEA-15, Q7 for IEA-22 / IEA-3.4).** FE_shell / EB_shell x EB_shell / EB_SONATA x EB_SONATA / BD_SONATA = shell vs BD + SONATA, in %, SON-a (SON-w rows in `t6/t13_s0_<blade>.json` and `PART4.md` section 2). Controls first, all PASS: the style-2 control (wrapper on the stored inputs vs the stored `ei_sonata/result.json`) exact on three blades (max rel 0.0, pre-set <= 1e-12); G-S (`shell_only_excess` identical in both styles) 0.0; G-C3 (chain product = `c3_<blade>.json`) 0.0. Shell = the stored N20 (IEA-15 38485, IEA-22 50075, IEA-3.4 29426 nodes), SONATA mesh 400.

| blade, case | style 2 (stored = control) | style 0 (measured) |
|---|---|---|
| IEA-15 LC2 | +10.15 / -5.47 / -3.81 = **+0.16** | +10.15 / **-0.83** / -4.00 = **+4.87** |
| IEA-15 LC3 | +7.59 / -4.78 / -7.10 = -4.82 | +7.59 / -0.17 / -7.27 = -0.40 |
| IEA-22 LC2 | +8.61 / +0.73 / -1.75 = +7.49 | +8.61 / +3.73 / -1.75 = **+10.68** |
| IEA-22 LC3 | +14.63 / -0.74 / -15.19 = -3.50 | +14.63 / +1.28 / -15.39 = -1.76 |
| IEA-3.4 LC2 | +8.11 / +33.49 / -10.07 = +29.79 | +8.11 / +35.84 / -10.24 = **+31.82** |
| IEA-3.4 LC3 | +8.32 / +3.45 / -5.46 = +5.94 | +8.32 / +6.93 / -5.50 = **+9.46** |

Only the EB-stiffness factor moves (the shell-side factor is identical in both styles, G-S; the beam-model residual moves 0.0-0.2 pp). Band means of shell / SON-a principal flap EI over 0.5-0.85 L, style 2 -> style 0: IEA-15 1.068 -> 1.012, IEA-22 1.046 -> 1.015, IEA-3.4 1.019 -> 0.990 (closer to the shell on IEA-15 and IEA-22, farther on IEA-3.4). The IEA-15 LC2 "NE" is replaced by numbers: in the sense of L21 (opposite-sign terms each larger in magnitude than the net) the style-2 +0.16 % was a compensation and the style-0 +4.87 % is not (-0.83 and -4.00 are each smaller than the net); a reading of numbers, no threshold. The README's derived expectation for the EI factor (IEA-15 LC2 about +0.9 %, LC3 about +0.4 %) against measured -0.83 / -0.17: 1.7 / 0.6 pp below, tolerance not written down, no pass or fail. **No C3 verdict changes** (each chain product is the C3 shell / BD of `c3_<blade>.json` to 0.0). **A20 (refined sets `logs/l3xm/t24/sonata`, the T24 LC2 chain on 141 / 115 stations, T19 `son40`) NOT run** — parent decision L18 (c), recorded for the user to overrule; scope `t6/A20_SCOPE.md`: minimal form 3 jobs, about 23 min wall (IEA-22 first), full 4-5 jobs, 35-40 min; the scope's outcome map (fixed before any run) expects IEA-22 to stay inside 5 % and IEA-3.4 outside, which is the worker's arithmetic (D), not a measurement; trigger: the user's decision whether the converged, consistent reference becomes C3's (L51 of `odd/tasks/l3-cross-model-multiblade.md`).

### 5.5 T7 short parts (`t7/RESULT_short.md`; OpenFAST 5.0.0 loose BEM, Zhou 0 / 0, DT 0.01, last whole revolution; D = 100 (flexible / rigid - 1), pp of rigid; classes 0.2 pp for Z parts, 0.05 pp for band swaps; U; no PASS / RED colour is stated)

| row | style 2 (stored) | style 0 | class as stated |
|---|---|---|---|
| Z5 thrust: OpenFAST D | -13.4772 | -13.4858 | - |
| Z5 part A (ours - OpenFAST) / part B (OpenFAST - Zhou) | +1.9345 / -0.4337 | +1.9431 / -0.4423 | unchanged |
| **Z6 power: OpenFAST D** | -7.0580 | **-6.7780** | - |
| **Z6 part A** | +0.2109 | **-0.0691** | **crosses the resolution (sign changes)** |
| **Z6 part B** | +1.3218 | **+1.6019** | **moved** (+0.2801 pp) |
| C07 F1 flap swap D3 / D1 | -0.3731 / -0.5545 | +0.0292 / +0.0559 | crosses the resolution / sign changed |
| C07 W2 D3; W3 D3 | -0.6792; +0.4380 | -0.8811; +0.2456 | moved; moved |
| **C07 whole twist D3 / D1** | -1.1156 / -0.0599 | **-1.5530 / -0.2999** | **moved (larger)** |
| C07 W1 D3; E1 D3; inboard D3 | -0.7875; -0.0340; -0.0860 | -0.8365; -0.0001; -0.0802 | unchanged |
| C06 (coned field) F1 D3 (CCBlade) | -0.3055 | -0.0217 | moved |
| C06 W1 / W2 / W3 D3 | -0.8456 / -0.4973 / +0.7724 | -0.9054 / -0.7241 / +0.5592 | all moved |
| C06 whole twist D3 / D1 | -0.6711 / +0.2707 | -1.1666 / -0.0311 | moved / crosses the resolution |

C06 and C07 are different configurations and are never compared with each other. The pre-set prediction (README 5.2, D) missed the Z5 OpenFAST D change (-0.186 predicted, -0.009 measured), the Z6 change (+0.046, +0.280) and the Z6 part-A level (+0.165, -0.069); it held for the OpenFAST tips, the C07 flap swap going to about zero and C07 / C06 W1. The Z6 gap sits in part B in arithmetic only (A + B = ours - Zhou is the same number in both columns by construction). Not diagnosed: the cause of the rotor-response mismatch with the prediction (thrust -0.011 % against T84's -0.22 %).

**T7 long rows: READ (update 2026-12-21; replaces the PENDING paragraph written at 876c0756; source `t7/RESULT.md` sections 7-10, `t7/table_fc.md`, feature document L19, commit `047aa55d`).** Jobs 11794930 (`s0t7_flex_w8`, Elapsed 9:39:54) and 11794932 (`s0t7_flex_w8z`, 9:14:28), `sequana_cpu_long` (the README pre-set `sequana_cpu_bigmem`; the change is not recorded in `submit.log`, same binary and decks, no numerical effect shown), both COMPLETED 0:0, 318 s each, started 2026-12-21 11:21:26; read job 11795418 (0:33) COMPLETED 0:0. The six validity checks of `PENDING_long.md` re-verified from the files (`long_read/verify_long.py`, ALL PASS). Configuration (U): OpenFAST 5.0.0, Zhou 0 / 0, gravity 0, DT 0.01, TMax 318 s, BeamDyn 50 key points order 10 on the T2 style-0 blade (SONATA mesh 400, 26 stations), OLAF 8 D wake, near wake only, DTfvw 0.13 s, regularisation 0.6 / 0.6 (`w8`) and wing 0.7 / wake 0.4 (`w8z`, Zhou's set); means of the last whole revolution (794 samples); ONE run per case, no replicate; no shell mesh on this side; wake length and regularisation are a bracket, not converged. Means style 2 -> style 0: `w8` thrust -0.323 %, power -0.173 %, tip flap -0.887 m, edge +0.087 m, twist -0.132 deg; `w8z` thrust -0.239 %, power +0.079 %, tip flap -0.851 m, edge +0.081 m, twist -0.129 deg.

**The six coupled-term rows (R; `table_fc`; F_c positive = moves ours toward Zhou; pre-set rule, no allowance; style-2 terms equal the stored `t38/coupled.json` to 1e-9; all 12 terms and 6 verdicts recomputed outside the tool):**

| row (gap, T38 constant) | term w8 style 2 -> style 0 | term w8z style 2 -> style 0 | verdict style 2 -> style 0 | class of the change (0.2 pp, delta rows only) |
|---|---|---|---|---|
| delta_thrust (+2.3380 pp) | -1.0364 -> -0.7619 | -1.6793 -> -1.4768 | DOES NOT -> DOES NOT | **moved / moved** |
| delta_power (+3.3883 pp) | +0.5537 -> +0.9939 | -2.0674 -> -1.8623 | DOES NOT -> DOES NOT | **moved / moved** |
| flexible power (+5.5373 % of Zhou) | -3.8461 -> -3.3489 | +0.7021 -> +0.9324 | DOES NOT -> DOES NOT | no resolution written |
| **tip flap (+0.0652 m)** | -0.4079 -> -0.3403 | +0.0373 -> +0.0688 | DOES NOT -> **NOT DECIDED** | no resolution written |
| tip edge (+0.1938 m) | -0.0361 -> -0.0284 | +0.0356 -> +0.0372 | DOES NOT -> DOES NOT | no resolution written |
| tip twist (+0.1663 deg) | -0.0391 -> -0.0440 | -0.0284 -> -0.0305 | DOES NOT -> DOES NOT | no resolution written |

Shares of the gap in the style-0 column (w8 / w8z): delta_thrust -32.6 / -63.2 %, delta_power +29.3 / -55.0 %, flexible power -60.5 / +16.8 %, tip flap -521.9 / +105.6 %, tip edge -14.7 / +19.2 %, tip twist -26.5 / -18.4 %: no term reaches its gap except tip flap w8z (below).

**Two findings against the pre-set expectation** (README 5.2 item 6: "delta terms move less than about 0.2 pp and no verdict is expected to change"; the expectation was an analogy, label G, no arithmetic behind it): (1) **both delta rows moved beyond 0.2 pp in both sets, same sign**: delta_thrust +0.2745 (w8) / +0.2025 (w8z) pp, delta_power +0.4402 / +0.2050 pp; the w8z moves clear the line by 0.0025 and 0.0050 pp only (a class by the pre-set limit, not a robust one), the w8 moves by 0.07 and 0.24 pp. (2) **one of six verdicts changed: tip flap, DOES NOT -> NOT DECIDED.** The w8z term (+0.0688 m) exceeds the gap by 0.0036 m (5.6 % of it), so by the inclusive rule it reaches it, while w8 (-0.3403 m, OLAF raises the tip) is 0.405 m short; a verdict is DOES only if every set reaches the gap. The README gives the tip rows no resolution: the 3.6 mm margin cannot be judged against one and none was invented. The tool's printed `CHANGED` only compares with the stored style-2 verdict; T38's own L116 column already said NOT DECIDED for this row. Which regularisation set is the physical one is not decided by this row (the two sets differ by 0.409 m in the OLAF tip flap, 6.3 times the gap). The other five rows keep DOES NOT. **The gaps of `table_fc` (ours with gravity on, T38 constants: +2.338 / +3.388 pp) are not the T71 reference of Z5 / Z6 (+1.501 / +1.533 pp):** README 4's "everything of ours is the T71 / T65 / T64 stored value" and "gaps unchanged" are not consistent with each other (`t7/RESULT.md` section 8); nothing was changed after seeing data.

**Why the "blade effect largely cancels" expectation did not hold (D, `long_read/verify_long.out`; cause NOT diagnosed).** A term moves by the change of D_bem minus the change of D_olaf: D_bem moved -0.0086 (thrust) and +0.2801 (power) pp; D_olaf moved -0.2832 / -0.2111 (thrust, w8 / w8z) and -0.1601 / +0.0750 (power). The loose BEM thrust fell -0.011 % and its power rose +0.301 %; the OLAF thrust fell -0.323 / -0.239 % and its power moved -0.173 / +0.079 %; the tips move together (flap -0.820 BEM against -0.887 / -0.851 OLAF m). No stiffness-only, mass-only or OLAF-on-BEM-loads probe was run.

**Z5 / Z6 attribution: STILL OPEN after the read** (`t7/RESULT.md` section 10). Arithmetic only (D, not a pre-set row, no class, no verdict), the Z split with the OLAF pair in place of the BEM pair, A = ours (T71) - D_olaf, B = D_olaf - Zhou, style 2 -> style 0 (pp of rigid):

| | D | A | B |
|---|---|---|---|
| Z5 thrust, BEM loose | -13.4772 -> -13.4858 | +1.9345 -> +1.9431 | -0.4337 -> -0.4423 |
| Z5, OLAF 8 D w8 | -12.4407 -> -12.7239 | +0.8981 -> +1.1812 | +0.6028 -> +0.3196 |
| Z5, OLAF 8 D w8z | -11.7979 -> -12.0090 | +0.2552 -> +0.4663 | +1.2456 -> +1.0345 |
| Z6 power, BEM loose | -7.0580 -> -6.7780 | +0.2109 -> -0.0691 | +1.3218 -> +1.6019 |
| Z6, OLAF 8 D w8 | -7.6117 -> -7.7718 | +0.7646 -> +0.9247 | +0.7682 -> +0.6081 |
| Z6, OLAF 8 D w8z | -4.9907 -> -4.9156 | -1.8564 -> -1.9315 | +3.3892 -> +3.4643 |

On which side of "ours minus OpenFAST" or "OpenFAST minus Zhou" the +1.50 / +1.53 pp sits depends on the flexible-OpenFAST set chosen (BEM, OLAF w8, OLAF w8z) and, for Z6, changes sign between the OLAF sets; the blade swap moves each split by 0.0-0.3 pp within one set, the choice of set by 0.7 pp (Z5 part A) and 2.9 pp (Z6 part A). Not shown: any cause of part B or of the OLAF-set dependence; which wake length or regularisation is physical; mesh convergence of any number (ours N20 only; OpenFAST on SONATA mesh 400); the spread between runs (one run per case; last-revolution drift 0.001-0.007 % per rev is the only noise figure, the OLAF thrust moves 0.24-0.32 %); which blade property moves Z6; that any row above is a Z5 / Z6 cause. D07 Z1-Z4 / Z7-Z9, `flex_w1/w1z/w2/w4`, the packed-job twins and reading (i) stay not done (Q9, N10). The result is a reading on the adopted table, not a validation of it; nothing is adopted.

## 6. Not done and controls that failed (complete, from L12-L18 and the RESULT files)

Controls and gates that did not pass (reported, not re-labelled): T1 G-a (style 0 vs T84's stored table) FAILS the pre-stated 1e-9 rule at eta 0.10 only (K 4.15e-5, M 9.6e-7; run-to-run, 16 runs, cause unknown); T2 G-1 FAILS for `conv/m800` (eta 0.50 does not mesh at N = 800); T4 C04 pre-set byte control FAILED (2.2 % of tokens, 4th-digit floor; cause not established); T4 C10 control G10-1 FAILED for the AeroDyn-load set (cause established: `30b9324c` strip weighting; the stored T5f `ad`-set numbers carry the superseded weighting, 0.12-0.16 % low in resultant; the same-code pair was run instead, under a second addendum sealed 16:50:39, committed one second after the submission); T7: two inherited gates (T86's quoted-split gate, T73's L178 (f)) fail by construction and are not applied; the T7 tool was last modified after the jobs that ran its `gate-prefix` and `means` commands (the gate and tables were therefore recomputed outside the tool, ALL PASS).

Not done, by task:
* **T1:** SONATA 2021 `Blade` accepting `cutoff_style` (env gone then); real-SONATA runs of the t9, W1, W2 tools (the `noadh` path was exercised by T2); pending advisories not applied: non-atomic stamp write (`tools/l7n_sonata.py:163-165`), a section with zero layers passes the read-back on the raw value; the driver exits 0 on a FAILED station (predates T1).
* **T2:** stations 0.545 / 0.549 / 0.551 (no consumer); stiffness effect of the E2 excesses; `noadh` not screened; T79 usable at 0.20-0.95 only; eta extent of the layer-1001 defect (0.541-0.554 and 0.556-0.559 not built); the cause of the 0.555 / 0.54 defect and of the style-0 EI_edge drift; the "deck's own mass" 3-5 % below the layup not examined; the style-2 control and `l7n_tables.py main` not run (they write to stored paths).
* **T3:** no flexible ladder, no BeamDyn standalone, no N30 and no re-measurement of our shell field on the adopted blade; the `loose` / `nosweep` / `ua*` references and the 107 `fc143a7d` decks (N07) not re-run; stray `logs/sonata_style0/t3/README.sha256.tmp`; scratch `$SCRATCH/tmp/sonata_style0/t3` (1.7 GB).
* **T4:** T5d (same chain as C10 on the unconed run), T14, T15, T17, T22-T24, T27, T28 cross-applications (durations not recorded, N10, or sources not all verified; the D10 factor predicts only their BeamDyn structure part, D, unmeasured, the nonlinear and closure parts not estimable); D17 T47 re-base and T30 / T31 splits (not costed); C05 (decks and sbatch ready, not submitted, not recommended alone); D12 only as arithmetic; the shell side of every study, N30 fields and `noadh` not re-run. NOT VERIFIED: why C04 differs from the stored run; that HEAD's path-length weighting is right against OpenFAST's own integral; that the whole `ad` difference is the propagation of the resultant change; the structure / load split of the `ad` factor; the T2 case beyond N20 and whether its BeamDyn is the nonlinear case; the L11 uncertainty was not propagated; D-labelled rows are arithmetic. Scratch `$SCRATCH/tmp/sonata_style0/t4/*`.
* **T5:** NOT ESTIMABLE: the style-0 uncertainty of the couplings, `noadh` and D_F; the stored mean-of-ring-ratios shell / BD of S-7 for style 0 (ring series gone; the ratio of band means, D, differs from the stored definition by 1.4-5.2 % on the control); D_E from the recon; the L117 twist-profile alpha (z >= 90); the L21 filler bracket. No independent arbiter for the BD tip twist or the S-7 ratio (CalculiX S8R = shell). RED observed for the TE-open reader and the coupling summary, not separately for six other helpers. D19, D25, D26 left as texts for T8 part (b). Scratch `$SCRATCH/tmp/sonata_style0/t5/*`.
* **T6:** the refined A20 chain (`logs/l3xm/t24/sonata`, `t9`, `iea34/t16`; the T24 LC2 chain on 141 / 115 stations; T19 `son40`) NOT run (parent decision L18 (c), recorded for the user to overrule; minimal form 3 jobs, about 23 min, IEA-22 first; trigger: the user's decision on whether the converged, consistent reference becomes C3's, L51 of `odd/tasks/l3-cross-model-multiblade.md`); style-0 mesh convergence and reproducibility of IEA-22 / IEA-3.4; the IEA-22 eta 0.50 style-2 area (SONATA `InsertKnots` failure, not retried); the IEA-22 per-cap thickness rule left unapplied (a post-hoc proposal); IEA-3.4 torsion not compared; scratch `$SCRATCH/tmp/sonata_style0/t6/`. L16's sentence on the T13 chain is corrected by L18 (the chain was run at style 0 on all three blades).
* **T7:** (update 2026-12-21: the long runs 11794930 / 11794932 were read after this report was first written, section 5.5 and L19; their own not-shown list is in section 5.5); `flex_w1`, `w1z`, `w2`, `w4` and the packed-job twins (job 11782896 hit its 12 h limit), reading (i), D07 Z1-Z4 / Z7-Z9 (they compare to the paper): not redone by design; no stiffness-only or mass-only swap to say which blade property moves Z6; no replicate of a style-0 OpenFAST run (the 0.28 pp is not compared with run-to-run spread); `rigid_ed_*` blade-independent and stand; scratch `$SCRATCH/tmp/sonata_style0/t7/` (about 14 GB per OLAF run when finished).
* **T8 part (b):** not started (store row 34 note `docs/validation/rows/34-blade_s7_torsion.yaml:31`, `docs/validation/contract.yaml:67`, `docs/validation_cross_model.md`, `l3-outboard-section-stiffness.md`, `l3-v2-closure.md`, `l3-closure.md`, the L5 causal study and `odd/tasks/l5-two-way.md`; `tools/validation_matrix.py check` after any store edit). **T9** (independent verification) pending. AGENTS.md:192 pointer deferred to a separate session.
* **This report:** no 2021-pipeline run, no new SONATA build, no independent section solve; the T79 integral and the L3 solid are used as stored.

## 7. Open questions and notes: current state

| id | state now |
|---|---|
| Q1 scope of "reference blade" (q0 only, or q0 and the L3 arbiter text) | open, for the user (L200 (a), L203 (a)) |
| Q2 / N01 deck style-2-like or style-0-like; deck `cutoff_style` | **not resolved**; one inference (E8, 2021 code reproduces flap and EA, not edge / GJ); NREL's input is outside the repository; a 2021 run at style 0 would test it |
| Q3 per-station mass clause | reported, not decided: style 0 0.55 +5.76 % against the yaml mass column (worst; 0.76 pp over the 5 % clause), L3 mean rule 2.48 % met, style 2 mean 2.91 % and worst 0.30 -6.52 % (R, section 2.3) also fails the clause; the +5.76 % is real material (+0.36 % against the integral, T2 massprobe) |
| Q4 station 0.55 | style 0 builds it directly (adopted); the style-2 interpolation cannot be rebuilt from style-0 stations (the 0.555 defect: 2.03x GJ, 1.18x M11 against the direct 0.55); not decided |
| Q5 `noadh`, SON-w, IEA-22, IEA-3.4 in scope | carried by T2 and T6, not decided; style-0 `noadh` exists (26 of 26 reproducible, unscreened) |
| Q6 rigid twin mass | answered by measurement (L12): C02 re-run; nil at the row level |
| Q7 mesh evidence of the SONATA tables | partly answered: T2 section 7 and `mesh05`; style-0 EI_edge and mass not converged at 0.45-0.50; eta 0.50 at N = 800 does not mesh; nothing for the couplings, `noadh`, IEA-22 / IEA-3.4; no 400 -> 1200 check |
| Q8 couplings k16 / k26 | answered by measurement (T4 / T5): k16 differs between the styles by 14 % of the deck's rms, k26 4 %, K34 4 %, K35 6 %; convergence of the couplings never measured |
| Q9 Zhou chain | short parts done (T7), long runs READ (11794930 / 11794932, update 2026-12-21, section 5.5): tip flap verdict DOES NOT -> NOT DECIDED, five rows unchanged, delta rows moved 0.20-0.44 pp, Z5 / Z6 attribution still open; `flex_w1`, `w1z`, `w2`, `w4`, twins and reading (i) not done |
| Q10 residual F1 linear term | open: -2.23 % (0.23 pp beyond +-2 %); nonlinear terms moved 0.34 / 0.36 pp (band 0.3 pp), unattributed |
| N02 raw outputs of the 2026-11 SONATA runs | still gone (the 2021 outputs of T3b too, which is why E8 is not re-verifiable) |
| N03 "SONATA 0.3.6" of IEA-22 / IEA-3.4 | answered by T6: the stored sets are what c067e7a builds at 3 + 3 stations (K, M max rel 0.0); the commit itself stays unproven |
| N04 area deficit of IEA-22 / IEA-3.4 | measured by T6 (E1), one build per station, Q7 caption |
| N05 `noadh` style-0 table; stations 0.545 / 0.549 / 0.551 | `noadh` built (T2 C01); the three stations not built (no consumer) |
| N06 ElastoDyn blade derived from SONATA | still none found |
| N07 which of the 107 rigid decks run BeamDyn | still not tabulated |
| N08 `$SCRATCH` locations deeper than maxdepth 6, `tmp/`, worktrees | still not searched |
| N09 style-0 couplings never compared | answered (Q8) |
| N10 durations of many original jobs | partly: the style-0 `flex_bem_lc` / `rigid_bem_lc` took 2 min 51 s / 4 min 07 s (in the stored `run.log`); T14, T15, T17, T22-T24, T27, T28, T52 groups, T53, T68 reads, T75, IEA-22 / IEA-3.4 BeamDyn jobs, T38 `flex_bem*` other than that, T44 flex ladder still not recorded |
| N11 `l3-cross-model-multiblade.md` not opened by the inventory | no log entry records a full read by T1-T7; L18 cites its L51 as the trigger for the refined chain |

## 8. What this report could not verify

* The 2021-SONATA numbers of E8 / E9 and the L3 solid numbers of E4 / E5 are quoted from `odd/tasks/l3-outboard-section-stiffness.md`; the 2021 raw outputs no longer exist, so they cannot be recomputed here. The deck-provenance inference rests on them.
* The thin-wall integral is not a solid arbiter of EI (T79 "NOT SHOWN") and shares its idealisation with the shell; the L3 solid exists at three stations and its flap metric (EI_min after axial condensation) is not the diagonal K[4,4]; the flap comparison at 0.50 across the three is therefore indicative, not a same-metric proof.
* The agreement of style 0's mass with the integral is partly a compensation of definition differences (E3); the stiffness effect of the E2 excesses is unmeasured; EI_edge convergence beyond N = 500 at 0.45-0.50 is unobservable (the builds fail).
* The IEA-22 / IEA-3.4 style-0 numbers have no convergence, replicate or mass-screen evidence (Q7).
* (Update 2026-12-21: the T7 long rows are read, section 5.5; the original sentence read "The pending T7 long rows are not read; whether they change the Z5 / Z6 attribution is unknown.") They do not change it: the attribution stays open; what the read cannot show is listed in section 5.5.
* This report did not check that `sonata2021` runs, that `cutoff_style` exists in the 2021 `Blade`, or any SLURM state other than one `squeue` line.
