# Shared strings and per-document texts for T8 part (b). Every number is copied from a RESULT file named beside it.
FEAT = "odd/tasks/sonata-style0-adoption.md"

CAP_U = ("DECLARED UNCERTAINTY of the style-0 IEA-15 numbers, carried by reference (L11 of `odd/tasks/sonata-style0-adoption.md`; see also its L6, L8, L10): "
         "style-0 EI_edge is not mesh-converged at eta 0.45-0.50 (+1.41 % from SONATA mesh 300 to 400, +1.95 % from 400 to 500), eta 0.1 run-to-run scatter K 1.26e-5, "
         "net mesh mass excess within 0.5 % of M11 at 22 of 26 stations (0.10 +1.65 %, 0.20 +1.21 %) with its stiffness effect unmeasured, `noadh` unscreened, SONATA mesh 400 throughout; "
         "the shell is ONE mesh (N20) and nothing is mesh-converged.")
CAP_Q7 = ("Q7 caption of every IEA-22 / IEA-3.4 style-0 number: SONATA mesh 400, one build per station, no mesh-convergence, no replicate / reproducibility and no mass-screen evidence "
          "at style 0 for these blades (not estimable); the L11 uncertainty of the IEA-15 reference is the only measured one and does not transfer to them.")
READING = ("THE REPORT'S READING, quoted with its stated strength (`logs/sonata_style0/t8/REPORT.md` section 4.4, feature document L20; the worker's reading of the evidence, not an adoption, "
           "and the user's S2 rule, which of the three represents the physics, stays with the evidence): (1) style 2 is rejected as a representation of the yaml layer content on the spar-cap area evidence "
           "(strong: 7-9 % of the cap lost by a tool parameter, three independent references, closed-form cause; the deck inheriting that deficit in EA and EI_flap is moderate, inferred through one reproduction, N01); "
           "(2) style 0 is closest in cap area, EA and mass (strong for cap area and EA on IEA-15, moderate for mass); "
           "(3) the evidence does NOT support a single best table for all four stiffnesses: style 0 EI_flap is 0.940 of the independent thin-wall integral at 0.25-0.65 and 0.884 at 0.50 / 0.60 (cause not identified, not the cap area), "
           "its EI_edge carries about 2 % of unconverged mesh at 0.45-0.50, and GJ separates none of the three. "
           "The two measurements that would decide it do not exist: an independent 2D / 3D section solve of EI_flap and EI_edge at 0.25 / 0.40 / 0.50 / 0.60, and a 2021-pipeline SONATA run at `cutoff_style` 0 or NREL's own SONATA input (N01, Q2).")
OPEN = ("Open questions Q1-Q10 of the feature document stay open and are not resolved here (Q1 whether style 0 replaces the SONATA reference text and q0, Q2 / N01 the deck's own `cutoff_style`, Q7 mesh evidence, Q10 the residual F1 linear term); "
        "adoption of the style-0 table is the user's decision, and no verdict, anchor, band, tolerance, registry entry or closure of this document is changed to style 0 by this entry.")

# ---------------------------------------------------------------- pointers (appended at the end of an existing line, no line shift)
PTR_XM = " **[2026-12-21: every SONATA number of this subsection is a `cutoff_style` 2 number, kept as written (history, style 2); style 0 beside it in the section \"Style-0 SONATA addendum\" at the end of this document.]**"

# ---------------------------------------------------------------- docs/validation_cross_model.md addendum
XM_ADDENDUM = r"""

## Style-0 SONATA addendum (2026-12-21; `odd/tasks/sonata-style0-adoption.md` T6 and T8 part (b))

Every SONATA number in the sections above (the SON-a / SON-w columns of the three blade sections, the C3 tables, the cross-blade verdict, the T13 / T19 / T24 texts) was built with the SONATA default `cutoff_style` 2, which the driver never overrode (T84, L200 of `odd/tasks/l5-two-way.md`). They are kept as written and are history (style 2). The SONATA tables of the three blades were rebuilt with `cutoff_style` 0 (passed explicitly and read back) at new paths and the C3 comparison and the T13 chain were re-measured; both sets of numbers are below, side by side. Nothing above is replaced, no verdict of the sections above is changed by this addendum, and no band, tolerance, anchor or registry entry is moved. Sources: `logs/sonata_style0/t6/RESULT.md` and `PART4.md` (feature document L16 and L18), `logs/sonata_style0/t8/REPORT.md` section 5.4 (L20); the style-2 column was reproduced by controls that all PASSED (style-2 rebuild of 3 + 3 stations K and M max rel 0.0; the style-2 BeamDyn control equals the stored `report_bd`; the style-2 T13 control exact, max rel 0.0).

Configuration (read from the jobs, not assumed): SONATA c067e7a + ANBA4 9204862, SONATA mesh 400, `--cutoff-style` explicit and read back; shell = the stored N20 field of each blade, not re-run (IEA-15 38485, IEA-22 50075, IEA-3.4 29426 nodes); BeamDyn p20 modal / p60 static through `tools/l3xm_t2_run.py` unmodified; IEA-15 station set = T2 replicate 1 (26 stations), IEA-22 34 stations, IEA-3.4 21 stations; criterion as above (5 %, a pass may rest on one variant; LC1 / LC4 sign-reported). """ + CAP_U + " " + CAP_Q7 + r"""

**C3, shell (stored N20) vs BeamDyn + SONATA, % (SON-a / SON-w), style 2 (as in the tables above) -> style 0:**

| quantity | IEA-15 | IEA-22 | IEA-3.4 |
|---|---|---|---|
| C3 verdict (this addendum's reading of the rule above) | pass -> pass | **fail LC2 -> fail LC2** | **fail LC2 -> fail LC2 and LC3** |
| **LC2** | +0.16 / -0.13 -> **+4.87 / +4.55** (0.13 pp inside the 5 % band for SON-a; the style-2 value was a three-term compensation) | **+7.49 / +7.49 -> +10.68 / +10.67 (gap grows)** | **+29.79 / +29.74 -> +31.82 / +31.78 (gap grows)** |
| **LC3** | -4.82 / -6.25 -> -0.40 / -1.87 (the style-2 both-variant failure disappears) | -3.50 / -4.05 -> -1.76 / -2.25 | **+5.94 / +2.23 (a SON-w-only pass) -> +9.46 / +5.78 (fails under both variants)** |
| LC1 (sign) | -5.93 / -5.62 -> -4.00 / -3.72 (shell stiffer) | -0.96 / -0.50 -> **+1.22 / +1.64 (sign flips: shell softer)** | +7.33 / +8.65 -> +7.22 / +8.50 |
| LC4 (sign) | -9.11 / -9.31 -> -3.68 / -3.90 | -4.56 / -4.57 -> -0.84 / -0.85 | **+4.35 / +4.32 -> +7.26 / +7.23 (softer in both, wider)** |
| mass | +1.94 / +2.26 -> -0.30 / +0.00 | +1.11 / +1.36 -> -0.47 / -0.25 | +1.22 / +1.96 -> -1.09 / -0.38 |
| modes 1F / 1E / 2F / 2E | inside 5 % in both | inside 5 % (\|x\| <= 1.73) | inside 5 % in both (1F SON-w -4.88 -> -4.99 %, 0.01 pp from the band) |

Readings of numbers, no preference between the tables (S2): the style-2 LC2 failures of IEA-22 and IEA-3.4 do NOT change class under style 0 and widen; the stored attribution of those LC2 gaps (shell tip-region term, tip sampling, the IEA-3.4 root distortion, T12 / T16 / T22 above) does not depend on the style and is not contradicted. The sentence of the Cross-blade verdict section "against the beam references it passes on mass, the four parked modes and LC3 on all three blades" holds for style 2 only: under style 0 the IEA-3.4 LC3 fails under both variants (BD edge tip -3.21 %); IEA-15 LC3 passes under both. The L9 clause "shell stiffer than SONATA on all three blades is a systematic feature" reads, under style 0, IEA-15 stiffer, IEA-22 LC1 softer / LC4 stiffer, IEA-3.4 softer: not systematic (stated, not decided). BeamDyn style-0 tips against the deck (`report_bd`, IEA-15): LC1 -0.79 / -1.08, LC2 -1.38 / -1.08, LC3 +12.38 / +14.06, LC4 -1.60 / -1.38 %.

**T13 chain (the three-term LC2 / LC3 decomposition quoted above), SON-a: FE_shell / EB_shell x EB_shell / EB_SONATA x EB_SONATA / BD_SONATA in %, style 2 (= the stored result, reproduced exactly by the control) -> style 0 (`t6/PART4.md`):**

| blade, case | style 2 | style 0 |
|---|---|---|
| IEA-15 LC2 | +10.15 / -5.47 / -3.81 = +0.16 | +10.15 / **-0.83** / -4.00 = **+4.87** |
| IEA-15 LC3 | +7.59 / -4.78 / -7.10 = -4.82 | +7.59 / -0.17 / -7.27 = -0.40 |
| IEA-22 LC2 | +8.61 / +0.73 / -1.75 = +7.49 | +8.61 / +3.73 / -1.75 = **+10.68** |
| IEA-22 LC3 | +14.63 / -0.74 / -15.19 = -3.50 | +14.63 / +1.28 / -15.39 = -1.76 |
| IEA-3.4 LC2 | +8.11 / +33.49 / -10.07 = +29.79 | +8.11 / +35.84 / -10.24 = **+31.82** |
| IEA-3.4 LC3 | +8.32 / +3.45 / -5.46 = +5.94 | +8.32 / +6.93 / -5.50 = **+9.46** |

Only the EB-stiffness factor moves (the shell-side factor is identical in both styles; the beam-model residual moves 0.0-0.2 pp). The IEA-15 LC2 "compensation" statement above ("the IEA-15 pass is a compensation (L21), not evidence of agreement") is a style-2 statement: in the L21 sense the style-0 +4.87 % is not a compensation (-0.83 and -4.00 are each smaller than the net), a reading of numbers with no threshold. Band means of shell / SON-a principal flap EI over 0.5-0.85 L, style 2 -> style 0: IEA-15 1.068 -> 1.012, IEA-22 1.046 -> 1.015, IEA-3.4 1.019 -> 0.990 (closer to the shell on IEA-15 and IEA-22, farther on IEA-3.4). The derived values of the inventory against the measured IEA-15 style 0 (no tolerance was written, no pass / fail): LC4 -4.1 .. -3.1 vs -3.68 / -3.90 inside; LC1 -0.7 .. +0.3 vs -4.00 / -3.72, missed by 3.30 / 3.02 pp; LC3 +0.3 .. +0.7 vs -0.40 / -1.87, missed by 0.70 / 2.17 pp (the arithmetic ignored mass and couplings).

**Spar-cap (CarbonUD / `carbon_uniax` / `ud` cap layers) area against the yaml cap area (N04), SONATA mesh 400, deficit = cells / yaml A_off - 1, style 2 -> style 0, at eta 0.25 / 0.40 / 0.50 / 0.60 / 0.80:** IEA-15 -8.22 / -9.38 / -9.01 / -8.26 / -3.70 % -> -0.01 / +0.09 / -0.20 / -0.28 / -0.43 % (equals T84's); IEA-22 -6.22 / -6.04 / no value / -4.86 / -2.86 % -> -0.41 / +0.53 / +0.15 / +0.02 / -0.30 % (the style-2 eta 0.50 build failed, `InsertKnots`; the 0.25 / 0.40 layer reading is not identified, the material reading stands); IEA-3.4 (cap layers) -5.50 / -5.52 / -4.71 / -4.37 / -3.52 % -> +0.03 / +0.10 / +0.62 / +0.14 / -0.23 %. No tolerance was written for IEA-22 / IEA-3.4: no pass / fail. Lost area / t^2 is 1.48-1.99 under style 2 on all three blades and |x| <= 0.23 under style 0 (the L19 t^2 statement, nothing more claimed).

""" + READING + r"""

**Not done / not re-measured here (kept at their style-2 numbers above):** the refined SONATA sets and everything that reads them (`logs/l3xm/t24/sonata`, the T24 LC2 chain on 141 / 115 stations with its converged-reference numbers IEA-22 -1.40 % and IEA-3.4 +8.79 %, T19 `son40` with IEA-3.4 LC2 +14.14 %): a parent decision recorded for the user to overrule (L18 (c); scope `logs/sonata_style0/t6/A20_SCOPE.md`; the trigger is the user's open decision whether the converged, consistent reference becomes C3's, L51 of `odd/tasks/l3-cross-model-multiblade.md`); the style-0 mesh convergence and reproducibility of IEA-22 / IEA-3.4 (Q7); the shell side of every study (the stored N20 / N30 fields are reused). """ + OPEN + "\n"

# ---------------------------------------------------------------- l3-outboard-section-stiffness.md  L36
L3_OUTBOARD_L36 = (
"- L36 (2026-12-21, T8 part (b) of `odd/tasks/sonata-style0-adoption.md`; documentation entry written by a worker; no run, nothing re-measured by this entry, no entry above is rewritten). "
"Every SONATA 2026 number in L12-L35 (and in the Specs / Tasks lines that quote them) is a `cutoff_style` 2 number: SONATA's default, never overridden by the driver (T84, L200 of `odd/tasks/l5-two-way.md`). They stay as written and are history (style 2). "
"The SONATA tables were rebuilt with `cutoff_style` 0 (T1-T2) and the dependents re-measured (T3-T7); both sets of numbers follow, beside each other, nothing replaced. Mesh: SONATA 400 for both, shell N20 38485 nodes, style 0 = T2 replicate 1; "
"sources `logs/sonata_style0/t5/RESULT.md` (sections 2-5, 8; feature document L13), `t6/RESULT.md` section 6 (L16), `t4/RESULT.md` (L15), `logs/sonata_style0/t8/REPORT.md` (L20). "
+ CAP_U +
" STYLE 2 -> STYLE 0, metric of each quoted sentence kept: "
"(1) L19 / T9 \"SONATA loses ~9 % of the cap by rounding the layer ends\": CarbonUD area against the yaml cap area at eta 0.25 / 0.40 / 0.50 / 0.60 / 0.80, style 2 -8.22 / -9.38 / -9.01 / -8.26 / -3.70 % (the control reproduces L19 within 0.5 %), style 0 -0.01 / +0.09 / -0.20 / -0.28 / -0.43 % (T6 N04, equal to T84's). It is a parameter statement: `cutoff_style` 2 rounds each layer end (1.2 t trim), the cause shown in L19 stands. "
"The L19 consequence (the deck reproduces SONATA's reduced cap, so it under-represents the yaml cap by ~9 %: EA +8.9 %, EI_flap +10.5 % at 0.50, lines 154 and 186) stays an inference through the 2021 code: the deck's own `cutoff_style` is not recorded (N01) and the style-0 table does NOT reproduce the deck: style 0 / deck at 0.50 EA 1.077, EI_flap 0.950; over 0.20-0.85 EA +5.9 %, EI_flap +1.9 %, mass +1.6 %, EI_edge -8.1 %, GJ -3.6 % (report section 2.1; style 2 is below the deck in all five, -1.1 / -4.4 / -2.9 / -12.8 / -4.9 %). "
"(2) L23 \"SONATA 2026 GJ / flap / edge / EA over deck 0.904 / 0.880 / 0.927 / 0.990 at 0.50 and 0.957 / 1.000 / 0.819 / 0.992 at 0.80\": style 0 on the same metric 0.917 / 0.949 / 1.011 / 1.077 at 0.50 and 0.967 / 1.024 / 0.857 / 1.022 at 0.80 (T5 D26); \"adhesive deleted 0.815 vs solid 0.810\" at 0.80: style 0 `noadh` 0.826 (0.826 against 0.815 is 1.1 %, inside the solid's 1.2 %, so the solid does not decide between the styles there; `noadh` is unscreened and has no convergence evidence, L11); \"TE closure ~15 % of GJ at 0.80\": 14.8 % (style 2) and 14.6 % (style 0), the adhesive moves EI_edge by <= 1.1 % in both. "
"(3) The R3 / R4 texts quoted at lines 154 and 186 (D19): style 0 / deck EI_edge 0.919 over 0.20-0.85, 1.021 at 0.50 (diagonal, deck frame), 0.851 / 0.761 at 0.80 / 0.85; shell / SONATA band residuals over 0.20-0.85, style 2 -> style 0: EI_flap 1.096 -> 1.027, EI_edge 1.095 -> 1.039, **GJ 0.951 -> 0.938 (farther from 1)**, EA 1.076 -> 1.005; the outboard GJ shell / SONATA at 0.70-0.80 is the same in both styles (0.805-0.863, unchanged). Against the independent T79 thin-wall integral (model / integral, 0.20-0.85, EA / EI_edge / EI_flap / GJ at the shear centre): deck 0.943 / 1.043 / 0.954 / 1.062, style 2 0.933 / 0.903 / 0.914 / 1.010, style 0 0.998 / 0.951 / 0.973 / 1.023; T5's arbiter rule: the integral supports the shell on EI_flap (style 0 2.7 % below, outside 1.1 % + 0.3 %), none decides EI_edge or GJ (every GJ is conditional on a closed trailing edge). "
"(4) L117 / L118 / L120 (twist and shear centre), **rows that moved away or stayed open**: BeamDyn tip twist with the full 6x6 -2.972 -> -3.146 deg; C = BD(SONATA) - BD(deck) -20.1 % -> **-27.2 %** of the deck (farther), shear-centre terms 11.4 -> 17.9 pp; shell - BD(SONATA) -4.5 % -> +2.6 % of |deck|; the L117 twist-profile alpha (z >= 90) was not re-measured. D_F (BD son_full) style 0 - style 2 +0.015 / +0.018 / +0.012 / +0.002 m at z 55 / 70 / 85 / 100, no consistent winner against the L118 solid; couplings: k16 differs between the styles by 14 % of the deck's rms, k26 4 %, K34 4 %, K35 6 % (convergence of the couplings never measured); T73 recon intercept at lever 0 0.1317 -> 0.1503 m, the slopes and the shell - solid offset (0.044 m, L120) do not depend on the table and stay open as stated. "
"(5) L133 S-7 BeamDyn ratio deck / own adhesive / as written 0.9568 / 1.0066 / 1.2203 -> 0.9568 / 0.9949 / 1.2028; no independent arbiter exists for it (CalculiX S8R equals the shell). "
"The L3 anchors S-1, S-2, S-4, S-7, V-02 are measured against the deck, not against these tables, and are not moved; no registry entry changed (the known-red explanations of S-1 R3 / R4 keep their texts, D19; the numbers behind them are above). "
+ READING + " NOT ESTIMABLE (T5 section 7): the style-0 uncertainty of the couplings, `noadh` and D_F; the stored mean-of-ring ratio shell / BD of S-7 for style 0; the L21 filler bracket. " + OPEN
)

# ---------------------------------------------------------------- l3-v2-closure.md  L135
L3V2_L135 = (
"- L135 (2026-12-21, T8 part (b) of `odd/tasks/sonata-style0-adoption.md`; documentation entry written by a worker; no run, nothing re-measured by this entry, no entry above is rewritten). "
"The SONATA-2026 numbers this document quotes (R1-R4 of the Specs table, S14 / S16 at `:586-596` and `:697-705`, L133 and L134) are `cutoff_style` 2 numbers (SONATA's default, never overridden by the driver, T84 / L200 of `odd/tasks/l5-two-way.md`) and stay as written, history (style 2). "
"The style-0 table was built and the dependents re-measured; both sets follow, nothing replaced. Mesh: SONATA 400, shell N20, style 0 = T2 replicate 1; sources `logs/sonata_style0/t5/RESULT.md` (feature document L13), `t6/RESULT.md` (L16), `t8/REPORT.md` (L20). "
+ CAP_U +
" STYLE 2 -> STYLE 0 (same metric as each quoted sentence): "
"(a) `:586-596` (S14 C): \"SONATA 2026 on the yaml: GJ / deck 0.904 (eta 0.5), 0.957 (eta 0.8); EI_edge / deck 0.927 / 0.819; EA / deck 0.99\" -> style 0 GJ 0.917 / 0.967, EI_edge 1.011 / 0.857, EA 1.077 / 1.022 (and EI_flap 0.880 / 1.000 -> 0.949 / 1.024); the same passage's \"SONATA 2021 gave EI_edge ~1.02\" is a different SONATA / ANBA4 commit and filler (report E8) and no inference is drawn from the two numbers side by side. "
"(b) `:697-705` (S16, eta 0.8): \"SONATA-2026 with its own TE adhesive 0.957, without adhesive 0.815, solid 3D bonded 0.810\" -> style 0 0.967 with, 0.826 without (0.826 vs 0.815 is 1.1 %, inside the solid's own 1.2 %: the solid does not decide between the styles; `noadh` unscreened, no convergence evidence), the solid 0.810 is unchanged (stored, own mesh); \"eta 0.5 GJ 0.68 (SONATA no adhesive) / 0.90 (SONATA-2026) / 0.94 (solid)\": style 0 `noadh` 0.683, base 0.917 (raw K, T5 section 3), solid 0.943. "
"(c) R3 / R4 (D19): R3 \"S-1 EI_edge 8.57 %: deck TE filler stiffness\": style 0 / deck EI_edge 0.919 (0.20-0.85), 1.021 at 0.50, shell / SONATA EI_edge 1.095 -> 1.039; R4 \"S-1 EA 7.00 %: deck under-represents the yaml spar cap ~9 % at 0.50 (SONATA layer-end rounding)\": the ~9 % is a style-2 parameter (CarbonUD -9.3 .. -7.3 % of the yaml, style 0 -0.28 .. +0.23 %, T2 mesh05 / T6 N04), style 0 / deck EA 1.059 (0.20-0.85) and 1.077 at 0.50 against shell / deck 1.064 / 1.089, shell / SONATA EA 1.076 -> 1.005; the inference that the deck carries the reduced cap stays an inference (N01); the registry explanations and test results are unchanged (X03). "
"(d) L133 / L134 (S-7 BD ratio deck / own adhesive / as written 0.9568 / 1.0066 / 1.2203; 1-D SONATA 1.054, as written 1.244): style 0 0.9568 / 0.9949 / 1.2028, 1-D 1.0407 / 1.2245 (T5 D22; the style-2 control of the same job reproduced L133's numbers: PASS); couplings move the BD ratio 0.86 pp in the control. The S-7 anchor value 17.64 %, its band, the attribution terms of L133 / L134 and the S-1 GJ deficit of R1 (shell vs the deck) are deck-referenced and are NOT changed; the shell / SONATA GJ residual over 0.20-0.85 is 0.951 -> 0.938 (farther from 1) and the outboard (0.70-0.80) is the same in both (0.805-0.863). No independent arbiter exists for the BeamDyn S-7 ratio (CalculiX S8R equals the shell). "
"Row-34 note and `docs/validation/contract.yaml` carry the same style-0 sentence as free text (values, band, verdict, digest unchanged; `tools/validation_matrix.py check` before and after identical). "
+ READING + " " + OPEN
)

# ---------------------------------------------------------------- l3-closure.md  L35
L3C_L35 = (
"- L35 (2026-12-21, T8 part (b) of `odd/tasks/sonata-style0-adoption.md`; documentation entry written by a worker; no run, nothing re-measured by this entry, no entry above is rewritten). "
"The statements of this document that quote SONATA (T6 \"cap chamfer (SONATA convention)\", the T9 IEA-3.4 SONATA 6x6 \"same chain as the 15\") describe `cutoff_style` 2, SONATA's default never overridden by the driver (T84 / L200 of `odd/tasks/l5-two-way.md`); they stay as written, history (style 2). "
"The closure of L3 (D1-D4 declared 2026-11-14, store pass 1 of L12) was measured against the BeamDyn deck and is NOT re-declared or changed by this entry. "
"With `cutoff_style` 0 the SONATA tables were rebuilt and the dependents re-measured; sources `logs/sonata_style0/t6/RESULT.md` and `PART4.md` (feature document L16, L18), `t5/RESULT.md` (L13), `t8/REPORT.md` (L20); SONATA mesh 400, shell stored N20. "
"STYLE 2 -> STYLE 0: spar-cap (CarbonUD / `ud` cap layers) area against the yaml at eta 0.25 / 0.40 / 0.50 / 0.60 / 0.80, IEA-15 -8.22 / -9.38 / -9.01 / -8.26 / -3.70 % -> -0.01 / +0.09 / -0.20 / -0.28 / -0.43 %; IEA-3.4 -5.50 / -5.52 / -4.71 / -4.37 / -3.52 % -> +0.03 / +0.10 / +0.62 / +0.14 / -0.23 % (cap layers; the material reading of `ud` includes the LE / TE reinforcements and is not the cap deficit). "
"IEA-3.4 C3 shell vs BD + SONATA (SON-a / SON-w): LC2 +29.79 / +29.74 -> **+31.82 / +31.78 (wider)**, **LC3 +5.94 / +2.23 (a SON-w-only pass) -> +9.46 / +5.78 (fails under both variants)**, LC1 +7.33 / +8.65 -> +7.22 / +8.50, LC4 +4.35 / +4.32 -> **+7.26 / +7.23 (wider)**, mass +1.22 / +1.96 -> -1.09 / -0.38, modes inside 5 % in both. "
"IEA-15 numbers and the L3 section-stiffness ratios: see L36 of `odd/tasks/l3-outboard-section-stiffness.md` and L135 of `odd/tasks/l3-v2-closure.md`; cross-blade tables: the \"Style-0 SONATA addendum\" of `docs/validation_cross_model.md`. "
+ CAP_U + " " + CAP_Q7 + " " + READING + " " + OPEN
)

# ---------------------------------------------------------------- l5-causal-study.md section K
CAUSAL_K = r"""

---------------------------------------------------------------------------------------------------------------------------------------------------------------

## K. The SONATA numbers of sections 0-J beside the `cutoff_style` 0 table (added 2026-12-21, T8 part (b) of `odd/tasks/sonata-style0-adoption.md`; this document has no Log, so this dated section is the append-only record)

Sections 0-J are history and are NOT rewritten. Every SONATA number in them (B1 / B2 / B3, the section residuals 1.096 / 1.095 / 0.951 / 1.076, the Euler-Bernoulli tip -8.15 %, the same-load BeamDyn terms, the F.2 Zhou-blade statements) is a `cutoff_style` 2 number: SONATA's default, never overridden by the driver (T84, L200 of `odd/tasks/l5-two-way.md`). The style-0 table was built and the dependents re-measured (feature document L12-L19); both sets follow, with the source of each. Mesh / configuration: N20 shell field of run 11790528 as stored (`t64`), SONATA mesh 400, style 0 = T2 replicate 1, one load mesh, nothing mesh-converged. """ + CAP_U + r"""

| quantity quoted in sections 0-J | style 2 (as quoted above) | style 0 | basis, source |
|---|---|---|---|
| B1 shell / SONATA over 0.20-0.85: EI_flap / EI_edge / GJ / EA | 1.096 / 1.095 / 0.951 / 1.076 | 1.027 / 1.039 / **0.938** / 1.005 (GJ moves away from 1) | M, T5 D18 (L13) |
| F1 linear section-stiffness term (of the old q0, N20 `t64`) | -7.56 % (-1.134 m) | -2.23 % (-0.335 m); 0.23 pp beyond the +-2 % line (Q10) | M, T4 D10 (L15) |
| F1 nonlinear term; E1 linear / nonlinear | +2.21 %; -4.22 % / -2.41 % | +1.87 %; +1.04 % / -2.77 % (nonlinear terms moved 0.34 / 0.36 pp, outside the 0.3 pp band, unattributed) | M, T4 D10 |
| shell / SONATA tip flap, same loads (rotating; parked) | -7.61 % (-8.14 %) | -2.29 % (-2.49 %) | M, T4 D13 |
| deck / SONATA tip flap | -4.14 % | **+1.38 % (sign changes)** | M, T4 D13 |
| Euler-Bernoulli tip, shell / SONATA flap; edge | -8.145 %; -4.101 % | -2.345 %; -0.173 % (principal axes -8.440 / -2.823 -> -2.719 / +1.612) | R, T4 D14 |
| one-way gate (C11) shell / SONATA tip flap; edge; SONATA / deck tip flap | -3.99 %; -5.94 %; +3.91 % | +1.09 %; -1.04 %; -1.32 % | M, T4 C11 |
| 0.95 R twist gap shell / SONATA | about +20 % (wall_flow +26.5 %) | **still about +20 %** (wall_flow +20.4 %; `min_norm` +3.5 -> -1.2 %; coned pair `ours` nonlinear +32.0 -> +27.8 %, linear +50.3 -> +44.4 %): not closed by the table | M, T4 (L15) |
| B3 shear-centre / bend-twist: BeamDyn tip twist, full 6x6 (deg); C = BD(SONATA) - BD(deck) | -2.972; -20.1 % | -3.146; **-27.2 %** (shear-centre terms 11.4 -> 17.9 pp) | M, T5 D21 (L13) |
| band means shell / SONATA principal EI over 0.5-0.85 L (T13 chain, IEA-15) | flap 1.068 | flap 1.012 | M, T6 PART4 (L18) |
| the L5 rows against OpenFAST q0 (production, N20; ruler 100 (ours / ref - 1), band 5 %) | F1 -5.86 % RED, E1 -8.64 % RED; D1 / D2 / D3 nodal +9.45 / +9.43 / -8.31 % RED; W1 / W2 / W3 -56.54 / -9.18 / +17.76 % RED | **F1 -0.22 % PASS, E1 -3.43 % PASS**; **D1 / D2 / D3 nodal +10.78 / +10.76 / -9.71 % RED (farther)**; **W1 / W2 / W3 -58.00 / -13.04 / +13.95 % RED (W1, W2 farther; W3 closer, still RED)**; P1-P3 and R1-R3 PASS in both | M, T3 (L12); F1 closes by cancellation (linear -0.335 + nonlinear +0.280 + closure +0.023 m), the F1 / E1 PASS is a reading against a reference with the declared uncertainty, not a closure |
| Zhou configuration, OpenFAST + loose BEM tips (T7 R3, last revolution) flap / edge / twist | 14.4952 m / -1.5100 m / -3.7040 deg | 13.6756 m / -1.4308 m / -3.8307 deg (the study's own F.2 values come from T38 and are not re-read here) | M, T7 (L17) |
| Z5 thrust: part A (ours - OpenFAST) / part B (OpenFAST - Zhou), pp | +1.9345 / -0.4337 | +1.9431 / -0.4423 (unchanged at the 0.2 pp resolution) | R, T7 |
| Z6 power: D; part A / part B, pp | -7.0580; +0.2109 / +1.3218 | -6.7780; **-0.0691 (sign crosses) / +1.6019 (moved 0.28 pp)** | R, T7; prediction of the T7 README missed for Z5 D change, Z6 change and the Z6 part-A level |
| T86 band swaps (carrier `flex_bem_lc`): flap swap D3 / D1; whole twist D3 / D1; W2 D3 | -0.3731 / -0.5545; -1.1156 / -0.0599; -0.6792 | **+0.0292 / +0.0559 (flap swap crosses the resolution)**; **-1.5530 / -0.2999 (moved, larger)**; -0.8811 (moved) | R, T7 C07 |
| the six 8 D coupled-term rows (terms w8 / w8z; verdict) | all DOES NOT | tip flap **NOT DECIDED** (w8z term +0.0688 m vs gap +0.0652 m, 3.6 mm over, no resolution written for tip rows); delta_thrust / delta_power / flexible power / tip edge / tip twist DOES NOT; both delta rows moved 0.20-0.44 pp against the pre-set < 0.2 pp expectation | R, T7 (L19) |

What these side-by-side numbers are: arithmetic on re-measured tables, with the sources named; the study's causal readings ("explained by X with evidence Y") are NOT re-derived here and none is updated to style 0. In particular: the study's statement that the L3 residuals predict "~100 %, sign matches" (L3 vs deck -4 %, deck vs SONATA -4.3 %, measured -7.4 .. -7.6 %) is a style-2 statement; under style 0 deck / SONATA is +1.38 % (sign changes) and shell / SONATA -2.29 %, and no reading is drawn here. The Z5 / Z6 attribution stays OPEN (L19; the split moves 0.0-0.3 pp with the blade swap in one set and 0.7-2.9 pp with the choice of OpenFAST wake set; no cause shown). Not done: the T5d / T14 / T15 / T17 / T22-T24 / T27 / T28 cross-applications, the T47 re-base, the T30 / T31 splits, C05 (D10's factor predicts only their BeamDyn structure part, D, unmeasured); no flexible ladder, BeamDyn standalone or N30 on the adopted blade; the shell side was not re-run; no stiffness-only or mass-only swap (so which blade property moves Z6 is not shown). """ + READING + " " + OPEN + "\n"

CAUSAL_PTR_OLD = "`logs/l3v2/p7n71/sections/sonata_yaml.json`, `logs/l3v2/bd_variants/deck_table.json`]. An Euler-Bernoulli"
CAUSAL_PTR_NEW = "`logs/l3v2/p7n71/sections/sonata_yaml.json`, `logs/l3v2/bd_variants/deck_table.json`]. [2026-12-21: these SONATA numbers are `cutoff_style` 2; style 0 beside them in section K at the end of this document.] An Euler-Bernoulli"

# ---------------------------------------------------------------- l5-two-way.md L207
L5_L207 = (
"- L207 (2026-12-21, T8 part (b) of `odd/tasks/sonata-style0-adoption.md`; documentation entry written by a worker; no run, no job, nothing re-measured by this entry, no entry above is rewritten, no Spec, band, tolerance, anchor, store value or registry entry changed). "
"STATE: the SONATA `cutoff_style` 0 table of the open decision (a) of L203 (and L200) was built (feature document L3-L8, T1-T2) and the dependents of this document were re-measured on it by T3-T7 (feature document L12, L13, L15, L16 / L18, L17 / L19; report L20, `logs/sonata_style0/t8/REPORT.md`); the old (style 2) numbers are the ones quoted throughout this document and are kept as history; q0 is NOT replaced (the style-0 reference stands beside it, as L203 states). "
"D29 (prose pointers): the open decisions (a)-(c) of L200 and (a)-(e) of L203 are open and are not decided by this entry; the evidence for (a) is below and in the feature document, the adoption is the user's (open question Q1). "
"BOTH SETS FOR THE ROWS THIS DOCUMENT JUDGES (production configuration, N20 field of run 11790528 as stored, SONATA mesh 400, band 5 %, ruler 100 (ours / ref - 1); old = q0 of T84 on the style-2 blade, new = the adopted style-0 blade; `logs/sonata_style0/t3/RESULT.md`, `closing_table.md`, L12): "
"P1 / P2 / P3 -0.13 / -0.13 / +1.91 % -> -0.18 / -0.18 / +2.13 % PASS both (P3 farther); R1-R3 -0.34 / -0.34 / +0.21 % PASS both; "
"**F1 tip flap -5.86 % RED -> -0.22 % PASS**, **E1 tip edge -8.64 % RED -> -3.43 % PASS** (F1 closes by cancellation: shell - q0 = -0.0314 m = linear -0.335 + nonlinear +0.280 + closure +0.023 m, old blade -1.134 / +0.331 / -0.077 m; the linear term -2.23 % is 0.23 pp beyond the +-2 % line, Q10; the PASS is a reading against a reference with the declared uncertainty, not a closure); "
"**D1 / D2 / D3 (nodal) +9.45 / +9.43 / -8.31 % RED -> +10.78 / +10.76 / -9.71 % RED, farther** (gaps -0.3745 -> -0.4221 pp and +1.0120 -> +1.2002 pp for D1 and D3; the CCBlade diagnostics D1 / D2 PASS, D3 RED); "
"**W1 / W2 / W3 -56.54 / -9.18 / +17.76 % RED -> -58.00 / -13.04 / +13.95 % RED (W1, W2 farther, W3 closer, all still RED)**; E1 and F1 in the other three configurations: box_skin F1 PASS -> PASS (+4.84 %, 0.164 pp from the line), E1 RED -> PASS; follower and both: F1 and E1 PASS; D1-D3 (nodal) and W1-W3 stay RED in every configuration. "
"The 0.95 R twist gap shell / SONATA stays about +20 % (T4: wall_flow +26.5 -> +20.4 %): the table does not close it. D11: no row of the four configurations changes class (68 rows resolved before and after). "
"The style-0 mass moves the rigid q0 by +0.0001 % (power, torque) and -0.0008 % (thrust): nil at the row level (Q6 answered by measurement). "
"T4 (structure-side reads, M / R / D labelled in L15): F1 linear term -7.56 -> -2.23 %, E1 linear -4.22 -> +1.04 %, shell / SONATA tip flap -7.61 -> -2.29 %, deck / SONATA +1.38 % (sign changes), BeamDyn tip factors 0.9476 (flap) / 0.9450 (edge); 7 of 41 pre-set expectations fell outside their written line. "
"T7 (Zhou rows, one run per case): Z5 unchanged at the 0.2 pp resolution (OpenFAST D -13.4772 -> -13.4858 pp), **Z6 part A +0.2109 -> -0.0691 pp (sign crosses) and part B +1.3218 -> +1.6019 (moved 0.28 pp)**, the pre-set prediction missed for the Z5 D change, the Z6 change and the Z6 part-A level; the six 8 D rows: tip flap DOES NOT -> **NOT DECIDED** (w8z term +0.0688 m vs gap +0.0652 m), five rows DOES NOT in both, both delta rows moved 0.20-0.44 pp against the pre-set < 0.2 pp; **Z5 / Z6 attribution stays OPEN**. "
"Cross-model C3 (T6): IEA-15 passes, IEA-22 fails LC2 (+7.49 -> +10.68 %), IEA-3.4 fails LC2 (+29.79 -> +31.82 %) and LC3 (a SON-w-only pass -> fails under both variants). "
+ CAP_U + " " + CAP_Q7 + " "
+ READING +
" NOT DONE (feature document L12, L15, L16, L18, L19): no flexible ladder, no BeamDyn standalone and no N30 on the adopted blade, the shell field not re-measured, the `loose` / `nosweep` / `ua*` references and the 107 `fc143a7d` decks (N07) not re-run, the T4 cross-applications and the refined A20 chain not run, `flex_w1` / `w1z` / `w2` / `w4` and the twins not run. " + OPEN
)
