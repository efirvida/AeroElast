# sonata-style0-adoption T6, PART 4 (2026-12-21): the T13 chain of LC2 / LC3 at style 0 (login, zero jobs)

Pre-set: `README_t13.md` (sha256 `76289db5...a5bf8` in `README_t13.sha256`, written before the wrapper ran; `sha256sum -c` OK). Wrapper `tools/sonata_style0_t6.py t13` (RED in `red_t13.out`: 11 failures, the functions did not exist; GREEN: 57 passed). Driver `tools/l3xm_t13_ei_sonata.py` unmodified, called with `SONATA_BLADES` / `BD_RESULTS` set at run time and restored. Outputs at new paths: `t13/s2/`, `t13/s0/`, `t13_control_<blade>.json`, `t13_s0_<blade>.json`, `cmd_t13_*.out`. Shell mesh gmsh chord-scaled N20 (IEA-15 38485 nodes, IEA-22 50075, IEA-3.4 29426), stored shell files copied (sha256 in the json). **Every IEA-15 style-0 number carries the L11 uncertainty (README.md section 2); every IEA-22 / IEA-3.4 style-0 number carries: SONATA mesh 400, no convergence, replicate or mass-screen evidence at style 0 (Q7).**

## 1. Control and gates (before any style-0 number)
* **Style-2 control, wrapper on the stored inputs vs the stored `ei_sonata/result.json`: PASS on all three blades, max rel 0.0** (same structure, strings, every numeric leaf, outside the five provenance keys), tolerance as pre-set (exact, <= 1e-12).
* Style-0 input gates (readback of the station dirs; every `station_source` under the style-0 directories; blade-file sha256 = provenance = modal result): **ok** on all three.
* **G-S** (`shell_only_excess` identical in both styles): max rel 0.0, all three. **G-C3** (the chain's FE / BD = `c3_<blade>.json` shell vs BD, style 0): max rel 0.0, all three.

## 2. The chain: FE_shell/EB_shell x EB_shell/EB_SONATA x EB_SONATA/BD_SONATA, in % (product = shell vs BD+SONATA)
| blade, case | style 2 (stored = control) | style 0 (measured) |
|---|---|---|
| IEA-15 LC2 SON-a | +10.15 / -5.47 / -3.81 = **+0.16** | +10.15 / **-0.83** / -4.00 = **+4.87** |
| IEA-15 LC2 SON-w | +10.15 / -5.47 / -4.09 = -0.13 | +10.15 / -0.83 / -4.29 = +4.55 |
| IEA-15 LC3 SON-a | +7.59 / -4.78 / -7.10 = -4.82 | +7.59 / -0.17 / -7.27 = -0.40 |
| IEA-15 LC3 SON-w | +7.59 / -5.46 / -7.83 = -6.25 | +7.59 / -0.84 / -8.03 = -1.87 |
| IEA-22 LC2 SON-a | +8.61 / +0.73 / -1.75 = +7.49 | +8.61 / +3.73 / -1.75 = +10.68 |
| IEA-22 LC2 SON-w | +8.61 / +0.73 / -1.75 = +7.49 | +8.61 / +3.72 / -1.76 = +10.67 |
| IEA-22 LC3 SON-a | +14.63 / -0.74 / -15.19 = -3.50 | +14.63 / +1.28 / -15.39 = -1.76 |
| IEA-22 LC3 SON-w | +14.63 / -1.29 / -15.21 = -4.05 | +14.63 / +0.80 / -15.40 = -2.25 |
| IEA-3.4 LC2 SON-a | +8.11 / +33.49 / -10.07 = +29.79 | +8.11 / +35.84 / -10.24 = +31.82 |
| IEA-3.4 LC2 SON-w | +8.11 / +33.41 / -10.04 = +29.74 | +8.11 / +35.76 / -10.21 = +31.78 |
| IEA-3.4 LC3 SON-a | +8.32 / +3.45 / -5.46 = +5.94 | +8.32 / +6.93 / -5.50 = +9.46 |
| IEA-3.4 LC3 SON-w | +8.32 / -0.28 / -5.35 = +2.23 | +8.32 / +3.23 / -5.41 = +5.78 |
Band means of shell / SON-a principal EI (0.2-0.5, 0.5-0.85, 0.85-1 L; style 2 -> style 0): IEA-15 flap 1.144 / 1.068 / 1.054 -> 1.056 / 1.012 / 1.046, edge 1.087 / 1.094 / 1.147 -> 1.027 / 1.030 / 1.127; IEA-22 flap 1.070 / 1.046 / 0.843 -> 1.009 / 1.015 / 0.837, edge 1.026 / 1.079 / 0.896 -> 1.001 / 1.050 / 0.895; IEA-3.4 flap 1.010 / 1.019 / 0.630 -> 0.962 / 0.990 / 0.627, edge 1.092 / 1.022 / 0.772 -> 1.057 / 0.974 / 0.764 (SON-w in `t13_s0_<blade>.json`). EB LC2 tips (m), SON-a: IEA-15 81.712 -> 77.891 (shell EB 77.245), IEA-22 103.838 -> 100.842 (104.599), IEA-3.4 40.314 -> 39.616 (53.816).

## 3. Readings (README_t13 section 5)
* **The shell side is untouched (G-S):** FE / EB_shell is +10.15 / +7.59 (IEA-15), +8.61 / +14.63 (IEA-22), +8.11 / +8.32 (IEA-3.4) in both styles.
* **The style enters through the EB-stiffness factor** (EB_shell / EB_SONATA): IEA-15 LC2 -5.47 -> -0.83, LC3 -4.78 -> -0.17 (SON-a); IEA-22 LC2 +0.73 -> +3.73; IEA-3.4 LC2 +33.49 -> +35.84. The SONATA flap / edge EI under style 0 is closer to the shell's on IEA-15 and IEA-22 (shell / SON-a 1.05-1.07 -> 1.01 over 0.5-0.85 L) and farther on IEA-3.4 (0.99-1.02 -> 0.96-0.99, below 1). Derived (D) expectation of the README from T5's band means: IEA-15 LC2 about +0.9 %, LC3 about +0.4 %; measured -0.83 / -0.17: 1.7 / 0.6 pp below D, "tolerance not written down", no pass or fail.
* **The beam-model residual** (EB_SONATA / BD_SONATA) moves by 0.0-0.2 pp on every chain: the part of the shell-vs-beam difference that depends on the table is almost entirely the EI factor.
* **IEA-15 "LC2 NE" is replaced by numbers: +4.87 % = +10.15 x -0.83 x -4.00 (SON-a), +4.55 % (SON-w).** In the document's own sense (L21: opposite-sign terms each larger in magnitude than the net) the style-2 +0.16 % was a compensation (-5.47 and -3.81 against +0.16) and the style-0 +4.87 % is NOT: the two negative terms (-0.83, -4.00) are each smaller than the net, so the shell-only +10.15 % is only partly cancelled. That is a reading of numbers, no threshold; it changes no number already reported.
* **No outcome changes a C3 verdict:** the product of each chain is the C3 shell / BD of `c3_<blade>.json` to 0.0 (G-C3); IEA-15 passes, IEA-22 fails LC2, IEA-3.4 fails LC2 and LC3 under style 0 as in PART2 / PART3. The chain locates where the style change enters; it expresses no preference between the tables (S2).
