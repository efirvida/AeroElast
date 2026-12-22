import sys
p = sys.argv[1]
s = open(p, encoding="utf-8").read()
lines = s.split("\n")

def find_line(prefix):
    idx = [i for i, l in enumerate(lines) if l.startswith(prefix)]
    assert len(idx) == 1, (prefix, idx)
    return idx[0]

# 1. PENDING paragraph -> measured T7 long rows
i = find_line("**PENDING (not read, not results): T7 long rows.**")
new_pending = r"""**T7 long rows: READ (update 2026-12-21; replaces the PENDING paragraph written at 876c0756; source `t7/RESULT.md` sections 7-10, `t7/table_fc.md`, feature document L19, commit `047aa55d`).** Jobs 11794930 (`s0t7_flex_w8`, Elapsed 9:39:54) and 11794932 (`s0t7_flex_w8z`, 9:14:28), `sequana_cpu_long` (the README pre-set `sequana_cpu_bigmem`; the change is not recorded in `submit.log`, same binary and decks, no numerical effect shown), both COMPLETED 0:0, 318 s each, started 2026-12-21 11:21:26; read job 11795418 (0:33) COMPLETED 0:0. The six validity checks of `PENDING_long.md` re-verified from the files (`long_read/verify_long.py`, ALL PASS). Configuration (U): OpenFAST 5.0.0, Zhou 0 / 0, gravity 0, DT 0.01, TMax 318 s, BeamDyn 50 key points order 10 on the T2 style-0 blade (SONATA mesh 400, 26 stations), OLAF 8 D wake, near wake only, DTfvw 0.13 s, regularisation 0.6 / 0.6 (`w8`) and wing 0.7 / wake 0.4 (`w8z`, Zhou's set); means of the last whole revolution (794 samples); ONE run per case, no replicate; no shell mesh on this side; wake length and regularisation are a bracket, not converged. Means style 2 -> style 0: `w8` thrust -0.323 %, power -0.173 %, tip flap -0.887 m, edge +0.087 m, twist -0.132 deg; `w8z` thrust -0.239 %, power +0.079 %, tip flap -0.851 m, edge +0.081 m, twist -0.129 deg.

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

On which side of "ours minus OpenFAST" or "OpenFAST minus Zhou" the +1.50 / +1.53 pp sits depends on the flexible-OpenFAST set chosen (BEM, OLAF w8, OLAF w8z) and, for Z6, changes sign between the OLAF sets; the blade swap moves each split by 0.0-0.3 pp within one set, the choice of set by 0.7 pp (Z5 part A) and 2.9 pp (Z6 part A). Not shown: any cause of part B or of the OLAF-set dependence; which wake length or regularisation is physical; mesh convergence of any number (ours N20 only; OpenFAST on SONATA mesh 400); the spread between runs (one run per case; last-revolution drift 0.001-0.007 % per rev is the only noise figure, the OLAF thrust moves 0.24-0.32 %); which blade property moves Z6; that any row above is a Z5 / Z6 cause. D07 Z1-Z4 / Z7-Z9, `flex_w1/w1z/w2/w4`, the packed-job twins and reading (i) stay not done (Q9, N10). The result is a reading on the adopted table, not a validation of it; nothing is adopted."""
lines[i] = new_pending

# 2. section 6 T7 bullet
i = find_line("* **T7:** the long runs 11794930 / 11794932 (PENDING above);")
old = "the long runs 11794930 / 11794932 (PENDING above); "
assert old in lines[i]
lines[i] = lines[i].replace(old, "(update 2026-12-21: the long runs 11794930 / 11794932 were read after this report was first written, section 5.5 and L19; their own not-shown list is in section 5.5); ", 1)

# 3. Q9 row
i = find_line("| Q9 Zhou chain |")
assert "long runs PENDING (11794930 / 11794932)" in lines[i]
lines[i] = lines[i].replace("long runs PENDING (11794930 / 11794932)", "long runs READ (11794930 / 11794932, update 2026-12-21, section 5.5): tip flap verdict DOES NOT -> NOT DECIDED, five rows unchanged, delta rows moved 0.20-0.44 pp, Z5 / Z6 attribution still open", 1)

# 4. section 8 bullet
i = find_line("* The pending T7 long rows are not read;")
lines[i] = "* (Update 2026-12-21: the T7 long rows are read, section 5.5; the original sentence read \"The pending T7 long rows are not read; whether they change the Z5 / Z6 attribution is unknown.\") They do not change it: the attribution stays open; what the read cannot show is listed in section 5.5."

# 5. section 5.4: chain table after the paragraph "The style-2 LC2 failures do not change class"
i = find_line("The style-2 LC2 failures do not change class")
chain = r"""
**T6 PART4: the T13 chain at style 0, full rows (added 2026-12-21; source `t6/PART4.md` section 2, L18, commit `5fef2684`; login node, zero jobs; U for IEA-15, Q7 for IEA-22 / IEA-3.4).** FE_shell / EB_shell x EB_shell / EB_SONATA x EB_SONATA / BD_SONATA = shell vs BD + SONATA, in %, SON-a (SON-w rows in `t6/t13_s0_<blade>.json` and `PART4.md` section 2). Controls first, all PASS: the style-2 control (wrapper on the stored inputs vs the stored `ei_sonata/result.json`) exact on three blades (max rel 0.0, pre-set <= 1e-12); G-S (`shell_only_excess` identical in both styles) 0.0; G-C3 (chain product = `c3_<blade>.json`) 0.0. Shell = the stored N20 (IEA-15 38485, IEA-22 50075, IEA-3.4 29426 nodes), SONATA mesh 400.

| blade, case | style 2 (stored = control) | style 0 (measured) |
|---|---|---|
| IEA-15 LC2 | +10.15 / -5.47 / -3.81 = **+0.16** | +10.15 / **-0.83** / -4.00 = **+4.87** |
| IEA-15 LC3 | +7.59 / -4.78 / -7.10 = -4.82 | +7.59 / -0.17 / -7.27 = -0.40 |
| IEA-22 LC2 | +8.61 / +0.73 / -1.75 = +7.49 | +8.61 / +3.73 / -1.75 = **+10.68** |
| IEA-22 LC3 | +14.63 / -0.74 / -15.19 = -3.50 | +14.63 / +1.28 / -15.39 = -1.76 |
| IEA-3.4 LC2 | +8.11 / +33.49 / -10.07 = +29.79 | +8.11 / +35.84 / -10.24 = **+31.82** |
| IEA-3.4 LC3 | +8.32 / +3.45 / -5.46 = +5.94 | +8.32 / +6.93 / -5.50 = **+9.46** |

Only the EB-stiffness factor moves (the shell-side factor is identical in both styles, G-S; the beam-model residual moves 0.0-0.2 pp). Band means of shell / SON-a principal flap EI over 0.5-0.85 L, style 2 -> style 0: IEA-15 1.068 -> 1.012, IEA-22 1.046 -> 1.015, IEA-3.4 1.019 -> 0.990 (closer to the shell on IEA-15 and IEA-22, farther on IEA-3.4). The IEA-15 LC2 "NE" is replaced by numbers: in the sense of L21 (opposite-sign terms each larger in magnitude than the net) the style-2 +0.16 % was a compensation and the style-0 +4.87 % is not (-0.83 and -4.00 are each smaller than the net); a reading of numbers, no threshold. The README's derived expectation for the EI factor (IEA-15 LC2 about +0.9 %, LC3 about +0.4 %) against measured -0.83 / -0.17: 1.7 / 0.6 pp below, tolerance not written down, no pass or fail. **No C3 verdict changes** (each chain product is the C3 shell / BD of `c3_<blade>.json` to 0.0). **A20 (refined sets `logs/l3xm/t24/sonata`, the T24 LC2 chain on 141 / 115 stations, T19 `son40`) NOT run** — parent decision L18 (c), recorded for the user to overrule; scope `t6/A20_SCOPE.md`: minimal form 3 jobs, about 23 min wall (IEA-22 first), full 4-5 jobs, 35-40 min; the scope's outcome map (fixed before any run) expects IEA-22 to stay inside 5 % and IEA-3.4 outside, which is the worker's arithmetic (D), not a measurement; trigger: the user's decision whether the converged, consistent reference becomes C3's (L51 of `odd/tasks/l3-cross-model-multiblade.md`)."""
lines[i] = lines[i] + "\n" + chain

# 6. dated note after the first 'Nothing is adopted' paragraph
i = find_line("**Nothing is adopted by this report.**")
note = r"""
**Update note, 2026-12-21 (T8 part (b) session; this is the only text added to the report since 876c0756, everything else is as committed).** (1) Section 5.5: the PENDING paragraph is replaced by the measured T7 long rows (the six `table_fc` rows, the two findings against the pre-set expectation, the D arithmetic of the Z5 / Z6 split with the OLAF pair, attribution still open), source `t7/RESULT.md` sections 7-10 and L19 (commit `047aa55d`). (2) Section 5.4: the full T13 chain rows of T6 PART4 (L18) and the A20 not-run decision with its scope were added after the existing paragraph (the six chain products and the A20 decision were already summarised there and in section 6). (3) Three sentences that said the long rows were pending were rewritten in place with the old wording quoted or dated: section 6 T7 bullet, section 7 row Q9, section 8 second-to-last bullet. (4) Line 4 ("T8 part (b) ... is NOT started") and the T8 bullet of section 6 describe the state at 876c0756 and are kept as written; part (b) and its edit list are in `DOC_EDITS.md`. Nothing else was rewritten; no number of sections 1-4 was changed."""
lines[i] = lines[i] + "\n" + note

open(p, "w", encoding="utf-8").write("\n".join(lines))
