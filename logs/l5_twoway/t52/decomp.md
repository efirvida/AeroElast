# T52 H-E1a: closed decomposition of the tip-edge gap (m; % of |q0|; positive = our magnitude smaller)

## T51 run 11786724 (N20, edge channel on): AeroDyn loads and OpenFAST profile / tip node from /scratch/leahk/eduardo.donestevez/l5_twoway/t52/of_dt00125/flex/run.out, reference q0

inputs (m): O -1.41801, S -1.41799, B -1.52075, A -1.49777, P -1.56095, T -1.56094, Q -1.56022

| term | m | % of ref |
|---|---|---|
| t0_coupled_vs_static | -0.00002 | -0.001 |
| t1_structure | +0.10276 | +6.586 |
| t2_loads | -0.02298 | -1.473 |
| t3_static_vs_openfast_profile | +0.06318 | +4.050 |
| t4_read_definition | -0.00001 | -0.000 |
| t5_dt_vs_q0 | -0.00073 | -0.047 |
| gap G = O - Q | +0.14220 | +9.114 |
| closure residual R = t0 + t3 + t4 + t5 | +0.06243 | +4.001 |

reading (pre-set): unexplained share of +0.0624 m (+4.00 % of the reference, limit 1 %)
arithmetic check (G - sum of terms): 0.00e+00 m

user three-term form (m): structure +0.10274, loads +0.03947, residual +0.00000
structure split (m): linear +0.06521, nonlinear +0.03755, total +0.10276
L77 ratio definitions (%): structure_pct -6.757, load_pct +1.564

## stored run 11780239 (N20): AeroDyn loads and OpenFAST from /scratch/leahk/eduardo.donestevez/l5_twoway/t5d/of_flex/run.out, reference q0 (t5 carries that run's DT artefact)

inputs (m): O -1.43451, S -1.43448, B -1.53759, A -1.50287, P -1.56652, T -1.56652, Q -1.56022

| term | m | % of ref |
|---|---|---|
| t0_coupled_vs_static | -0.00003 | -0.002 |
| t1_structure | +0.10310 | +6.608 |
| t2_loads | -0.03472 | -2.225 |
| t3_static_vs_openfast_profile | +0.06365 | +4.080 |
| t4_read_definition | -0.00001 | -0.000 |
| t5_dt_vs_q0 | -0.00630 | -0.404 |
| gap G = O - Q | +0.12571 | +8.057 |
| closure residual R = t0 + t3 + t4 + t5 | +0.05732 | +3.674 |

reading (pre-set): unexplained share of +0.0573 m (+3.67 % of the reference, limit 1 %)
arithmetic check (G - sum of terms): 0.00e+00 m

user three-term form (m): structure +0.10308, loads +0.02263, residual +0.00000
structure split (m): linear +0.06605, nonlinear +0.03706, total +0.10310
L77 ratio definitions (%): structure_pct -6.706, load_pct +2.379

