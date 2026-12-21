# sonata-style0-adoption T6, PART 3 (2026-12-21): IEA-22 and IEA-3.4 under style 0 (jobs 11795205 son 8:58, 11795210 bd22 4:29, 11795216 bd34 4:27; all COMPLETED 0:0)

README (sha256 dfd31411...) and tool unchanged since PART2; no rule edited after the data. **Caption carried by EVERY IEA-22 / IEA-3.4 style-0 number below: SONATA mesh 400; no mesh-convergence, no replicate / reproducibility and no mass-screen evidence exists for these blades at style 0 (Q7); the L11 uncertainty of the IEA-15 style-0 reference is the only measured uncertainty and does not transfer.** The shell is the stored N20 shell (IEA-22 50075 nodes, IEA-3.4 29426), not re-run; IEA-3.4 torsion is not compared (C2 fails there).

## 1. Gates (before any number)
* **Style-0 read-back** (`gates_iea22_login.json`, `gates_iea34_login.json`, and the in-job `gates_<blade>_job*.json`): style 0, mesh 400, variant, yaml sha256, stamps: ok for base and noadh of both blades. Builds: IEA-22 34 stations per variant, **2 failed in both variants (0.034483 and 0.032, `UnboundLocalError OriPnt`: the SAME two stations style 2 fails on)**, so the harness interpolates the deck station 0.034483 between 0.030 and 0.036 in style 0 exactly as in style 2 (README's "style 0 builds a station style 2 interpolates" caveat does not apply to IEA-22); IEA-3.4 21 of 21 ok, nothing interpolated, both variants. Not retried. Scattered / reproducible classes: NOT ESTIMABLE (one build per station; no replicates exist, Q7); the only style-0 reproducibility evidence on these blades is none.
* **N03** (PART2): PASS, bitwise at 3 + 3 stations, so the style-2 side is the stored set.
* **BeamDyn job controls** (`c3_<blade>.json` `control`; `bd/s0/<blade>/N20/report_bd/results.json`): style-2 control (stored sets through this job) vs the stored `report_bd`: IEA-22 adh / noadh **PASS, max rel 0.0**; IEA-3.4 adh / noadh **PASS, max rel 0.0** (mass, 4 modes, 4 tips). Deck control vs the stored report's deck column: **max rel 0.0 on all 9 quantities, both blades** (IEA-22 mass 82816.283 kg, IEA-3.4 14423.997 kg identical to the stored). The recorded deck constants of IEA-3.4 modes / mass do not exist (the table prints n/a): the stored report's deck column is the control there, said so. All BeamDyn tasks rc 0.

## 2. C3, shell vs BD+SONATA, % (SON-a / SON-w); rule as written: 5 %, one variant suffices; LC1 / LC4 sign-reported
**IEA-22** (shell N20 stored; BD p20 / p60)

| quantity | style 2 (stored = control) | style 0 (measured) | BD tip s0 / s2 (SON-a) |
|---|---|---|---|
| mass | +1.11 / +1.36 | -0.47 / -0.25 | |
| 1F / 1E / 2F / 2E | +0.01 -1.95 +0.29 -1.42 (a) | -1.33 -1.69 -0.17 -1.30 (a); -1.52 -1.73 -0.42 -1.33 (w) | |
| LC2 | **+7.49 / +7.49 (fail)** | **+10.68 / +10.67 (fail)** | -2.88 % |
| LC3 | -3.50 / -4.05 | -1.76 / -2.25 | -1.77 % |
| LC1 (sign) | -0.96 / -0.50 stiffer | **+1.22 / +1.64 softer** | |
| LC4 (sign) | -4.56 / -4.57 stiffer | -0.84 / -0.85 stiffer | |

C3: **fails on LC2 under both styles**; both-variant reading fails on LC2 only, both styles.
**IEA-3.4**

| quantity | style 2 (stored = control) | style 0 (measured) | BD tip s0 / s2 (SON-a) |
|---|---|---|---|
| mass | +1.22 / +1.96 | -1.09 / -0.38 | |
| 1F / 1E / 2F / 2E | -4.29 -3.60 -2.13 -4.22 (a); -4.88 -3.03 -2.84 -3.55 (w) | -4.42 -3.35 -1.82 -4.32 (a); -4.99 -2.83 -2.52 -3.69 (w) | |
| LC2 | **+29.79 / +29.74 (fail)** | **+31.82 / +31.78 (fail)** | -1.54 % |
| LC3 | +5.94 / +2.23 (pass, SON-w only) | **+9.46 / +5.78 (fail)** | -3.21 % |
| LC1 (sign) | +7.33 / +8.65 softer | +7.22 / +8.50 softer | |
| LC4 (sign) | +4.35 / +4.32 softer | +7.26 / +7.23 softer | |

C3: style 2 fails on LC2; **style 0 fails on LC2 and LC3**. Both-variant reading: LC2, LC3 under both styles.

## 3. Pre-set reading of each outcome (README section 3)
* **IEA-22 LC2: outcome (a), same quantity fails; the gap grows (+7.49 -> +10.68 %).** README arithmetic: the BeamDyn tip would have to rise by >= 2.4 % to bring it inside 5 %; it FELL by 2.88 % (SON-a; SON-w the same). Style 0 does not repair this failure; the stored attribution (T12 / T16 / T19 / T22 / T24: shell tip-region term, tip sampling, IEA-3.4 root distortion) does not depend on the style, the expectation the README stated, and it is not contradicted; the +3.2 pp it adds is the beam getting stiffer under style 0.
* **IEA-3.4 LC2: outcome (a).** Needed >= +23.4 %; measured -1.54 %. +29.79 -> +31.82 %.
* **IEA-3.4 LC3: outcome (c), style 0 introduces a failure** (+5.94 / +2.23 -> +9.46 / +5.78: both variants outside 5 %). The style-2 pass rested on SON-w only (the document's own note L40 flagged it); the BD edge tip fell 3.2 % under style 0.
* **IEA-22 LC1: outcome (d), the sign flips** (shell stiffer -> softer, -0.96 / -0.50 -> +1.22 / +1.64 %). LC1 / LC4 are sign-reported: no verdict; the L9 clause "shell stiffer than SONATA in all three blades is a systematic feature" reads, under style 0, IEA-15 stiffer, IEA-22 LC1 softer / LC4 stiffer, IEA-3.4 softer: still not systematic (stated, not decided).
* **Modes and mass** stay inside 5 % on both blades under both styles (IEA-3.4 1F SON-w -4.99 %, 0.01 pp from the band, style 2 -4.88 %).
No band was moved; no preference between the tables is expressed (S2).
