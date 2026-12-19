# L5 T79 RESULT (2026-12-19): section arbiter on the yaml as written (H.2 test 1 of `odd/tasks/l5-causal-study.md`)

Appended AFTER the pre-set; `README.md` is untouched (sha256 `c8ccc6f821413b79353b5854f8a9ae48cef7f12bc17db50faa86bc66a156247a`, written before any number). Parent T78. HEAD `cfd907ae`, tools / tests uncommitted.
No coupled run, no SLURM job, no Rust rebuild, no source under `src/` touched. Every number below is in `clt_stations.json` (sha `7553251583e6c752...`), rendered by `tools/l5tw_t79_read.py` into `tables.md` (sha `43b704bebbf141b0...`); the full per-station tables
for every definition, the gates, the variants and the pre-set counts are there. **I do not choose which model is right.** Ratio = numerator / denominator; "CLT" = variant (a), plies at true positions; the README section 1 lists the reciprocal orientation (CLT / model); `clt_stations.json` has the raw values.

## 1. Commands and observed results (login node, `TMPDIR=$SCRATCH/tmp/t79`)

* `scripts/aeroenv.sh python -m pytest -q -p no:cacheprovider tools/tests/test_l5tw_t79_{eb,section,yaml}.py` BEFORE the modules existed: exit 2 x3, `ModuleNotFoundError: No module named 'l5tw_t79_{eb,section,yaml}'` (RED, `tests_red_{eb,section,yaml}.out`).
* GREEN, final: `..._eb.py` 11 passed (0.9-1.8 s); `..._section.py` 13 passed (3.2 s); `..._yaml.py` 9 passed + 4 xfailed (strict, the G-G ii finding below) (2.3 s); `tests_green_*.out`. One further RED/GREEN pair: the two splice tests (2 failed `AttributeError: ... splice_effect`, `tests_red_eb_splice.out`, then 11 passed).
* Honest history of the gates (not smoothed): the first section run failed B1 because of a bug in the TEST's reference helper (hole-ring orientation), fixed in the test; then B3 failed three times at -0.84 % / -0.88 % (pre-set 0.5 %): the mid-line path at the sharp box corners was weighted by the nearest-wall-truncated
  thickness. The cause was fixed in the integral (`torsion`: samples whose stack was truncated by the nearest-wall rule are not part of the flow path, the gap is closed by a chord at the wall's own shear stiffness); the pre-set tolerances were NOT changed; all 13 pass.
* `scripts/aeroenv.sh python tools/l5tw_t79_eb.py logs/l5_twoway/t79/clt_stations.json > eb_reproduction.json`: exit 0. `scripts/aeroenv.sh python tools/l5tw_t79_report.py --out logs/l5_twoway/t79`: exit 0, 1 m 49 s, 14 stations x 12 variants. `tools/l5tw_t79_read.py`: exit 0.

## 2. G-E: the study's Euler-Bernoulli tip predictions are reproduced (no mismatch)

| quantity | study (section 0 / J) | T79 kept script | diag. K[4][4] / K[3][3] | principal EI (T76 `ei_flap_min` style) |
|---|---|---|---|---|
| tip flap shell / SONATA | -8.15 % | **-8.145 %** | | -8.44 % |
| tip flap shell / deck | -4.01 % | **-4.008 %** | | -4.20 % |
| tip flap deck / SONATA | -4.31 % | **-4.310 %** | | -4.43 % |
| tip edge (Tp only) shell / SONATA | -4.10 % | **-4.101 %** | | -2.82 % |

Tip values [m] (diag): flap deck 14.528 / shell 13.946 / SONATA 15.183; edge (Tp only) 0.5926 / 0.6302 / 0.6571. Within 0.05 pp of every printed number (pre-set). Also (informational, README 6): replacing the 0.2-0.85 band of a table by the CLT (a) changes its EB tip flap by
**-4.2 % (deck), -0.24 % (shell), -8.5 % (SONATA)** and its Tp-only edge tip by **+2.0 % / -1.7 % / -7.8 %**.

## 3. Gates on the reading of the yaml (and where I departed from the README)

| gate | observed | status |
|---|---|---|
| T1-T3 tube (EA, EI, mass, GJ, two-layer true-position EI), 2e-3 | pass | met |
| B1-B3 box (EI, web trimming, Bredt 1 and 2 cells hand-solved), 5e-3 | pass after the fix above | met |
| G-G i LE arc vs tabulated `LE` anchor, 2e-3 | |err| <= 6.3e-4 at all 14 stations | met |
| G-G iii rthick, 1 % | |err| <= 0.28 % | met |
| G-G ii web end points on the yaml's own web planes, 5 mm, exactly one twist sign (-1 at every station) | **met at 0.35, 0.45, 0.55-0.85 (<= 3 mm)**; **NOT met at 0.20 (8 mm), 0.25 (7), 0.30 (20), 0.40 (13), 0.50 (8)**, i.e. at the stations between master airfoils; the other sign misses by 20-360 mm at 0.20-0.55 and 0.75-0.85 but only by 1-11 mm at 0.60-0.70 where the twist is ~0 (no discrimination there) | partly NOT met |
| G-M mass CLT / yaml | mean 0.25-0.85 = 1.017 (< 3 %); stations beyond 5 %: **0.50 (1.052), 0.55 (1.054)** | flagged at 2 stations (pre-set: any station > 5 %) |
| G-F elastic-centre offset (chordwise) CLT vs deck | |diff| <= 0.065 m (< 0.1 m): no flag; CLT sits below the deck at every station, and matches SONATA better than the deck at 0.25-0.35 (0.376 vs SONATA 0.380 vs deck 0.440 at 0.25) | not flagged |
| numerical: M vs 2M samples | <= 1.5e-3 (0.25 flap), 1.1e-3 (0.45); all others < 1e-3 | flagged (> 1e-3) at 0.25, 0.45; effect on any ratio <= 0.15 % |

Departures from the README, stated plainly: (1) the README assumed `nd_arc` of the closed outline including the open-TE segment (schema text); gate G-G ii refuted it: with the segment the web points missed their planes by 13-25 mm at the thick-TE master stations, without it by <= 1 mm; the reading used is `nd_arc = s / S`
of the open outline, which also means the yaml defines NO layer across the flat back. (2) The yaml lists each airfoil from the PRESSURE-side TE (tabulated LE arc 0.4968 = 1 - 0.5032): the list is reversed and mirrored (gate G-G i). (3) The README's consequence of an unmet G-G ii ("no blade number is read") was NOT applied at the stations that miss 5 mm:
the sign is unambiguous, the misfit is a ~1 cm blended-airfoil difference, and its effect was measured instead: re-fitting the web end points exactly onto the planes changes EI by <= 1e-5 and GJ by <= 0.075 % (variant `a_webplane`). The numbers at 0.20-0.50 carry that flag. (4) The torsion TE cell is closed by a straight chord across the TE gap (README said "three cells" without saying so); with the TE
cell carrying no flow GJ falls to **0.49 (band 0.25-0.65) / 0.54 (0.2-0.85) of the closed value**, so every GJ number is conditional on a closed TE (the three tables all behave as closed-TE sections).

## 4. The three ratios (primary definition: diagonal entries about the reference axis, GJ about the shear centre), per station

## 0. Headline: model / CLT (a) per station, primary definition (diagonal entries about the reference axis; GJ about the shear centre)

| eta | edge shell | edge SONATA | edge deck | flap shell | flap SONATA | flap deck | GJ shell | GJ SONATA | GJ deck |
|---|---|---|---|---|---|---|---|---|---|
| 0.20 | 0.870 | 0.986 | 0.965 | 1.013 | 1.046 | 1.034 | 0.707 | 1.091 | 1.085 |
| 0.25 | 0.948 | 0.879 | 1.066 | 0.987 | 0.921 | 0.936 | 0.890 | 0.975 | 0.991 |
| 0.30 | 0.991 | 0.882 | 1.078 | 1.011 | 0.856 | 0.939 | 0.940 | 0.908 | 1.002 |
| 0.35 | 1.007 | 0.885 | 1.048 | 1.000 | 0.861 | 0.928 | 0.970 | 0.920 | 0.994 |
| 0.40 | 1.006 | 0.875 | 1.015 | 0.998 | 0.839 | 0.926 | 0.996 | 0.930 | 0.997 |
| 0.45 | 0.985 | 0.870 | 0.970 | 0.998 | 0.893 | 0.924 | 0.993 | 0.967 | 1.001 |
| 0.50 | 0.986 | 0.867 | 0.926 | 0.998 | 0.819 | 0.930 | 1.007 | 0.922 | 1.016 |
| 0.55 | 1.011 | 0.906* | 0.922 | 0.996 | 0.863* | 0.935 | 0.984 | 0.953* | 1.007 |
| 0.60 | 0.998 | 0.885 | 0.942 | 1.001 | 0.828 | 0.942 | 0.954 | 0.928 | 1.024 |
| 0.65 | 0.991 | 0.873 | 1.029 | 0.999 | 0.946 | 0.945 | 0.979 | 1.043 | 1.067 |
| 0.70 | 1.013 | 0.894 | 1.084 | 0.995 | 0.987 | 0.987 | 0.948 | 1.103 | 1.136 |
| 0.75 | 0.993 | 0.911 | 1.064 | 0.992 | 0.993 | 0.992 | 0.892 | 1.097 | 1.138 |
| 0.80 | 0.987 | 0.958 | 1.182 | 0.966 | 0.968 | 0.969 | 0.974 | 1.172 | 1.224 |
| 0.85 | 1.027 | 0.971 | 1.319 | 0.982 | 0.974 | 0.975 | 1.064 | 1.135 | 1.183 |



Station 0.55 SONATA is interpolated by SONATA's own table (`*`). Principal definition (EI_hi / EI_lo at the elastic centre) per station: `tables.md` sections 2.3 and 2.4. GJ per station against K66 raw: section 2.6.

## 5. Band means (arithmetic mean of the station ratios; min .. max)

### eta 0.2-0.85 (14 stations, arithmetic mean of the station ratios; min .. max in brackets)

| quantity | shell/CLT | SONATA/CLT | deck/CLT | shell/SONATA | shell/deck | SONATA/deck |
|---|---|---|---|---|---|---|
| edge | 0.987 (0.870 .. 1.027) | 0.903 (0.867 .. 0.986) | 1.043 (0.922 .. 1.319) | 1.095 (0.883 .. 1.150) | 0.953 (0.779 .. 1.096) | 0.872 (0.736 .. 1.022) |
| flap | 0.996 (0.966 .. 1.013) | 0.914 (0.819 .. 1.046) | 0.954 (0.924 .. 1.034) | 1.096 (0.968 .. 1.218) | 1.044 (0.979 .. 1.080) | 0.956 (0.879 .. 1.011) |
| hi | 0.966 (0.859 .. 1.005) | 0.895 (0.850 .. 0.991) | 1.031 (0.916 .. 1.298) | 1.083 (0.867 .. 1.149) | 0.945 (0.773 .. 1.097) | 0.874 (0.746 .. 1.018) |
| lo | 0.997 (0.969 .. 1.015) | 0.913 (0.819 .. 1.028) | 0.955 (0.924 .. 1.017) | 1.099 (0.977 .. 1.220) | 1.045 (0.988 .. 1.080) | 0.955 (0.878 .. 1.011) |
| gj | 0.950 (0.707 .. 1.064) | 1.010 (0.908 .. 1.172) | 1.062 (0.991 .. 1.224) | 0.949 (0.648 .. 1.092) | 0.899 (0.652 .. 0.999) | 0.951 (0.906 .. 1.005) |


### eta 0.25-0.65 (9 stations, arithmetic mean of the station ratios; min .. max in brackets)

| quantity | shell/CLT | SONATA/CLT | deck/CLT | shell/SONATA | shell/deck | SONATA/deck |
|---|---|---|---|---|---|---|
| edge | 0.992 (0.948 .. 1.011) | 0.880 (0.867 .. 0.906) | 0.999 (0.922 .. 1.078) | 1.126 (1.078 .. 1.150) | 0.996 (0.890 .. 1.096) | 0.884 (0.818 .. 0.983) |
| flap | 0.999 (0.987 .. 1.011) | 0.869 (0.819 .. 0.946) | 0.934 (0.924 .. 0.945) | 1.151 (1.057 .. 1.218) | 1.070 (1.055 .. 1.080) | 0.931 (0.879 .. 1.001) |
| hi | 0.967 (0.903 .. 1.005) | 0.868 (0.850 .. 0.895) | 0.984 (0.916 .. 1.051) | 1.114 (1.029 .. 1.149) | 0.987 (0.867 .. 1.097) | 0.885 (0.823 .. 0.977) |
| lo | 1.000 (0.993 .. 1.015) | 0.868 (0.819 .. 0.947) | 0.935 (0.924 .. 0.945) | 1.155 (1.056 .. 1.220) | 1.070 (1.057 .. 1.080) | 0.928 (0.878 .. 1.002) |
| gj | 0.968 (0.890 .. 1.007) | 0.950 (0.908 .. 1.043) | 1.011 (0.991 .. 1.067) | 1.021 (0.913 .. 1.092) | 0.958 (0.898 .. 0.999) | 0.939 (0.906 .. 0.984) |


Check of my tooling against the study: the shell / deck, SONATA / deck and shell / SONATA rows over 0.2-0.85 reproduce the study's section 0 item 1 numbers (flap 1.044 / 0.956 / 1.096, edge 0.953 / 0.872 / 1.095).

## 6. Reading against the PRE-SET (README section 7; numbers behind it in `tables.md` section 5)

* **Shell within +-3 % of CLT at 0.25-0.65 in both EI (branch 1, first clause):** flap 9 of 9 stations (0.987-1.011, band mean 0.999). Edge, diagonal entries: 8 of 9 (0.991-1.011; the exception is 0.25, 0.948, -5.2 %); edge, principal at the elastic centre: shell / CLT 0.903-1.005 (band mean 0.967), so both EI within 3 % at **5 of 9** stations
  (diagonal entries carry the DECK's Steiner term in the shell table, README section 2, which flatters this definition). Held at 0.2-0.85 outside the band: 0.20 edge 0.870; 0.80 flap 0.966.
* **SONATA 8-12 % below in flap:** SONATA / CLT flap = 0.869 band mean (0.819-0.946): 13 % below on average, 5-18 % per station, inside the pre-set 0.88-0.92 at one station (0.45); SONATA / deck flap 0.931 (0.879-1.001) against the pre-set text "0.88-0.91 of the deck" (not reproduced; see README note 3). SONATA edge / CLT 0.880.
* **Deck 4-5 % below the shell:** deck / shell flap = 0.926-0.948, i.e. 5.2-7.4 % below, band mean 0.935, outside the pre-set 4-5 % by 0.2-3.4 pp; deck / shell edge is not a constant offset (1.12 at 0.25, 0.91 at 0.55, 1.04 at 0.65).
* **Branch 2 (shell +9 .. +12 % above CLT):** at no station (shell / CLT 0.95-1.01).
* **Branch 3 (all three spread > 5 %):** the spread of the three tables is 5.7-22 % at all 18 (station, EI) pairs, so the condition holds, but it holds in branch 1 too and does not discriminate; "the arbiter question stays" is therefore a user reading, not something this arithmetic closes.
* **What the numbers say without a verdict:** in EI_flap the independent integral and the shell table agree to 0.1-1.3 % over 0.25-0.65 and both sit 6-7 % (deck) and 13 % (SONATA) above the BeamDyn tables; in EI_edge the shell is within ~1 % of the CLT in the diagonal definition and ~3 % below it in the principal one, SONATA 12 % below, the deck scatters
  +-8 %. Three independent anchors say the integral reads the yaml's material content the way the L3 solid does: per-material area at 0.50 CarbonUD 0.1609 m2 (L3 bonded solid 0.1611; the SONATA tables 0.1464), glass_triax 0.0322 (0.0323), foam 0.1823 (0.1825); EA / deck 1.086 at 0.50 and 1.021 at 0.80 (the L3 solid: 1.083 / 1.021, L17);
  the GJ outboard (deck / CLT 1.14 at 0.70, 1.22 at 0.80) repeats the L3 deck-above-Bredt finding (inward mid-wall -12.0 % / -19.4 % in L3 L5 against mine -12.0 % / -18.3 %). L3 T9 (L19) already traced SONATA's missing 9-10 % of the cap area to its layer construction; that is consistent with, not a proof of, the flap deficit seen here.
* **GJ (no pre-set):** band 0.25-0.65 shell / CLT 0.968, SONATA 0.950, deck 1.011; outboard (0.70-0.85) deck 1.14-1.22, SONATA 1.10-1.17, shell 0.89-1.06 above or below the closed-TE Bredt; at 0.20 the shell GJ is 0.707 of the CLT (0.652 of the deck).

## 7. Idealisations of the integral and who shares them (README section 3 + what I learned)

| idealisation | effect measured here | shared with |
|---|---|---|
| thin wall, Euler-Bernoulli bending, no warping / shear lag / in-plane distortion | not separable here (NOT SHOWN: a solid arbiter on EI) | the shell (thin-wall, mid-surface); NOT SONATA / ANBA4 (2D FE with warping, Timoshenko 6x6) |
| hoop- and shear-free wall modulus (Schur of A), per ply | hoop-constrained Q11 would give edge +4.1 % / flap +1.1 % (band 0.25-0.65) | SONATA (free in-plane deformation), shell FE (free hoop); NOT `laminate_a11` |
| plies at true depth below the OML (a) vs lumped on the mid-line (b) | (b) / (a): edge 1.0000, flap 0.9991 (0.25-0.65); (b) + wall own bending 1.0013: the shell's reference-surface idealisation moves EI by <= 0.2 % in band | the shell uses (b); SONATA (a) |
| TE wedge / corners: each point belongs to its nearest wall (truncation) | not truncating would raise EI_edge by 0.8 % (band 0.25-0.65): 0.0 % at most stations, +5.3 % at 0.55, +2.2 % at 0.60, +0.4 % at 0.75 (where the walls of the two sides actually overlap) | none stated; SONATA adds its own TE adhesive, shell mesh TE treatment not read |
| TE flat back carries no wall (yaml's arcs cover the open outline only) | a hypothetical closing wall of the end stack would add +1.3 % to EI_edge (band) | SONATA closes it with its adhesive (table provenance) |
| TE cell closed by a chord (torsion) | open TE: GJ x 0.49-0.54 | all three tables behave closed |
| webs: straight A-B planar strips centred on the core, trimmed at the shell stack, no flange / bondline (none defined in the yaml) | full length (untrimmed): +0.07 % flap; web ends re-fitted on the planes: EI <= 1e-5, GJ <= 0.075 % | S12 policy (shell, SONATA) for the centring; the shell does not trim |
| anchors / thicknesses linear in span | PCHIP: -0.1 % edge, <= 0.1 % GJ | all |
| geometry: blended airfoil by PCHIP in span position on the arc-fraction grid; prebend slope neglected | web planes miss by up to 20 mm between master airfoils (G-G ii); EI effect <= 1e-5 | SONATA / shell use the generator's own loft (not read) |
| GJ includes wall own torsion 4 D66 (1-2 % of GJ) | | shell (D66) |
| EB definitions: 6x6 diagonal entries of the tables are Timoshenko-type entries about the reference axis | not separated | |

## 8. NOT SHOWN

A solid / 2D-FE arbiter of EI and GJ on this yaml in this task (the L3 solid is quoted only for areas and EA). The shell's own mesh (shell.json is the L3 pre-merge N20 AR 1 `skin=mid` extraction, substituted into the deck's 6x6 with the deck's offset and principal angle; its EI convergence is not shown here).
The nodal averaging of the mid-surface offset (variant b uses the local T/2). The SONATA 0.55 station (interpolated) and the SONATA yaml table's own TE adhesive. The effect of the Timoshenko / shear terms of the 6x6 on K[3][3], K[4][4]. Anything about GJ with the TE open being physical or not. Any reading of F1 / E1 beyond the EB tip numbers of section 2.
The sign / direction convention of the table frame beyond the offset magnitudes (principal angles: CLT +8.6 / +6.3 / +4.2 deg at 0.20 / 0.25 / 0.30 against deck -13.1 / -4.9 / -1.9 and SONATA -12.9 / -9.1 / -5.9: same order, opposite sign convention, unequal magnitudes; at 0.40-0.55 they agree within 1.1 deg, at 0.60-0.85 the CLT is 1.3-3.7 deg more negative than the tables, a 0.2 % effect on the diagonal entries at most). The two stations 0.5 / 0.55 flagged by G-M are consistent with the L3 cap-area finding, which I did not re-derive.

## 9. Open questions (for the user, not decided here)

1. Which table stands as the reference for the yaml: this arithmetic reads shell ~ CLT and SONATA / deck 6-13 % lower in flap, but the CLT is a thin-wall EB integral that shares its idealisation with the shell; the pre-set stop rule is "report, do not choose".
2. Whether to run the stronger arbiter (a 2D / solid section analysis) on a few stations (0.25, 0.40, 0.50, 0.60) to separate "thin-wall" from "SONATA lost cap area": this task cannot.
3. Whether the shell's EI_edge at 0.20-0.25 (0.870 / 0.948 of the CLT) is an S-1 extraction issue or geometry (G-G ii is also not met there).
4. The pre-set's "0.88-0.91 of the deck" (README note 3) was ambiguous; the SONATA / deck numbers are in section 5.
