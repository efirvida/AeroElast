# sonata-style0-adoption T6, PART 2 (2026-12-21): login steps for jobs 1-3 (11795182 n03, 11795184 bd15, 11795188 areas; all COMPLETED 0:0)

README (sha256 dfd31411..., unchanged, `sha256sum -c` OK) and the tool were not changed after the jobs; no rule was edited after the data. Every style-0 number below carries the L11 declared uncertainty by reference (README section 2, last bullet; `t2/RESULT.md` sections 4, 6, 7): EI_edge not mesh-converged at eta 0.45-0.50, eta 0.1 scatter, mass-excess stiffness effect unmeasured, SONATA mesh 400 only, and for IEA-22 / IEA-3.4 no convergence or reproducibility evidence at style 0. Stored products: 879-file manifest identical (`checksums_after2.json`).

## 1. N03 control (`n03_iea22.json`, `n03_iea34.json`, `cmd_n03_*.out`)
Rebuilt with `--cutoff-style 2`, base, mesh 400, SONATA c067e7a / ANBA4 9204862 (read back, stamped), stations IEA-22 0.2069 / 0.5172 / 0.8966, IEA-3.4 0.25 / 0.50 / 0.80: `max|dX|/max|X_ref|` = **0.0 (K and M) at all six stations: class reproducible, bitwise**. **PASS** by the pre-set reading: the stored IEA-22 / IEA-3.4 style-2 sets are what this SONATA builds at those stations; N03 answered by measurement at 6 stations (the commit stays unproven; the SONATA `IndexError ... Node` lines in the logs also appear in the stored IEA-22 log, 7 times). Gate for jobs 4-6: **open**.

## 2. IEA-15 C3 (`c3_iea15.{json,md}`)
Controls first (README section 3): the style-2 control (stored sets through this job's BeamDyn) vs the stored `report_bd`: adh and noadh **PASS, max rel 0.0 (bitwise)** on mass, 4 modes, 4 tips; deck control vs recorded constants **+0.0000 %** on all 9 quantities; style-0 read-back gate ok, no failed and no interpolated station (style 2 interpolates 0.55). Style 0: SONATA mesh 400, T2 replicate 1, shell stored N20 (38485 nodes); BeamDyn p20 / p60.

Shell vs BD+SONATA, % (SON-a / SON-w), tips at the nominal load (IEA-15 factors 1):

| quantity | style 2 (stored = control) | style 0 (measured) | derived D (inventory) | style 0 vs D |
|---|---|---|---|---|
| mass | +1.94 / +2.26 | -0.30 / +0.00 | - | - |
| 1F / 1E / 2F / 2E | +3.09 / +0.68 / -0.66 / -1.08 (a); +3.06 / +0.85 / -0.14 / -0.51 (w) | +1.77 / +0.61 / -1.13 / -1.73 (a); +1.76 / +0.79 / -0.58 / -1.10 (w) | - | - |
| LC2 | +0.16 / -0.13 | **+4.87 / +4.55** | NE (three-term compensation) | not estimable; both inside 5 % by 0.13 / 0.45 pp |
| LC3 | -4.82 / -6.25 | -0.40 / -1.87 | +0.3 .. +0.7 | 0.70 / 2.17 pp below the interval |
| LC1 (sign) | -5.93 / -5.62 | -4.00 / -3.72 | -0.7 .. +0.3 | 3.30 / 3.02 pp below the interval |
| LC4 (sign) | -9.11 / -9.31 | -3.68 / -3.90 | -4.1 .. -3.1 | inside |

Pre-set reading: **C3 passes under both styles (outcome a: same verdict, nothing fails)**; the stricter both-variant reading, which fails on LC3 under style 2, fails on nothing under style 0 (outcome b for that reading only: information, not the criterion); LC1 and LC4 stay "shell stiffer", no sign flip (outcome d not triggered), the gap shrinks 5.9 -> 4.0 % and 9.1 -> 3.7 %. LC2 moves by +4.7 pp (the shell tip is now +4.87 / +4.55 % above the beams) and sits 0.13 pp (SON-a) inside the 5 % band: a finding about margin, no verdict changes, no band moved. Derived vs measured: LC4 inside the derived interval; LC1 and LC3 outside (the derived transfer ignored mass and couplings; the README says "tolerance not written down", no pass / fail issued). The measured style-0 BD tips against the deck (report_bd): LC1 -0.79 / -1.08 %, LC2 -1.38 / -1.08, LC3 +12.38 / +14.06, LC4 -1.60 / -1.38 %.

## 3. Spar-cap area deficit, N04 (`deficit.{json,md}`, `areas/*.json`)
Control: IEA-15 CarbonUD cell areas vs T84's stored `sonata_areas_style{2,0}.json`, all 10 values **PASS (rel 0.0)**. Deficit = SONATA cells / yaml A_off - 1, mesh 400; reading = the two identified cap layers (layer ids 3 and 4, outer segment) where identified, else the cap-material cells. `lost/t^2` = (A_yaml - A_SONATA) / t^2 (t of the yaml cap).

| blade, eta | style 2 | style 0 | lost/t^2 style 2 / style 0 |
|---|---|---|---|
| IEA-15 0.25 / 0.40 / 0.50 / 0.60 / 0.80 | -8.22 / -9.38 / -9.01 / -8.26 / -3.70 % | -0.01 / +0.09 / -0.20 / -0.28 / -0.43 % | 1.73 1.71 1.76 1.79 1.99 / 0.00 -0.02 0.04 0.06 0.23 |
| IEA-22 0.25 / 0.40 | **-6.22 / -6.04 % (material reading; layer reading NOT IDENTIFIED)** | **-0.41 / +0.53 % (material; layers NOT IDENTIFIED)** | 1.48 1.56 / 0.10 -0.14 |
| IEA-22 0.50 | style-2 build FAILED (`InsertKnots`), not retried: no value | +0.15 % | - / -0.04 |
| IEA-22 0.60 / 0.80 | -4.86 / -2.86 % | +0.02 / -0.30 % | 1.71 1.95 / -0.01 0.20 |
| IEA-3.4 0.25 / 0.40 / 0.50 / 0.60 / 0.80 (layers) | -5.50 / -5.52 / -4.71 / -4.37 / -3.52 % | +0.03 / +0.10 / +0.62 / +0.14 / -0.23 % | 1.67 1.70 1.53 1.68 1.86 / -0.01 -0.03 -0.20 -0.05 0.12 |

Notes. (i) IEA-22 0.25 / 0.40 "not identified": the SS and PS caps differ in thickness there (0.0806 vs 0.0774 and 0.0751 vs 0.0733 m, 4 %) and the pre-set rule compares both to the SS yaml thickness within 2 %, so only one layer matches; I did NOT widen the rule after seeing this. `carbon_uniax` is used only by the caps (yaml layer list), so the material reading is the cap and, at 0.60 / 0.80 where both exist, equals the layer reading; a rule comparing each cap with its own thickness is a proposal for the parent (a post-hoc change, not applied). (ii) IEA-3.4: the material reading of `ud` mixes in the LE / TE reinforcements (+0.3 .. +3.4 % style 2, +4.8 .. +9.0 % style 0) and is NOT the cap deficit; only the layer reading is. (iii) No tolerance is written for IEA-22 / IEA-3.4: no pass / fail issued (T84's 1 % was IEA-15's pre-set gate; for orientation only, IEA-15 style 0 is within 0.43 %). (iv) Style 2 loses 3.5 - 9.4 % of the cap area on all three blades, style 0 stays within 0.62 % (yaml sensitivities <= 1.1 % of A_off, `cmd_yaml_caps.out`). (v) `lost/t^2` is 1.5 - 2.0 for style 2 on all three blades and ~0 (|x| <= 0.23) for style 0: consistent with the L19 statement that the loss scales with t^2, with a visible rise at eta 0.80 (1.99 / 1.95 / 1.86); that is the whole claim.

## 4. What follows
N03 is PASS, so jobs 4, 5, 6 may be submitted in order (README section 4); IEA-22 and IEA-3.4 style-0 C3 are still unmeasured and the IEA-22 eta 0.5 style-2 area is missing (not retried).
