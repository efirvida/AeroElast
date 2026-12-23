### Gates other than the per-radius ones

| gate | observed | verdict |
|---|---|---|
| G-T | 84 prisms, failed [] | PASS |
| G-box-F | fractions [0.97, 0.911, 0.86] (band 0.80 - 0.98) | PASS |
| G-ctl | max diff 5.213607323639735e-13 deg over 53 strips | PASS |
| G-proof | per station {'0.76': True, '0.8': True} | PASS |
| G-cfg (F40x rings vs the J1 scan, 5 %) | failed stations [] | PASS |
| G-conserve (N40s vs N30s load; force <= 1e-9, moment <= 1e-4) | force 5.90709625816146e-15, moment 3.0891726134577515e-05 | PASS |

### G-store-BE (normwise backward error, infinity norm; threshold 1e-12)

| run | eta | ||K|| | work rel. diff | sha256 | verdict |
|---|---|---|---|---|---|
| N20_run_K | 1.987e-17 | 6.2294e+10 | 1.2e-16 | True | PASS |
| N20_run_Keff | 2.591e-17 | 6.2288e+10 | 2.2e-16 | True | PASS |
| N20_t14_K | 2.693e-17 | 6.2294e+10 | 0.0e+00 | True | PASS |
| N20_t14_Keff | 3.335e-17 | 6.2288e+10 | 2.2e-16 | True | PASS |
| N30_t14_K | 3.874e-17 | 6.9079e+10 | 0.0e+00 | True | PASS |
| N30_t14_Keff | 1.509e-17 | 6.9072e+10 | 2.2e-16 | True | PASS |
| N30s_K | 3.395e-17 | 6.9079e+10 | 1.2e-16 | True | PASS |
| N30s_Keff | 1.466e-17 | 6.9072e+10 | 2.1e-16 | True | PASS |
| N40s_K | 6.256e-17 | 6.0822e+10 | 1.2e-16 | True | PASS |
| N40s_Keff | 2.292e-17 | 6.0815e+10 | 2.1e-16 | True | PASS |

### G-sc-A: the A_K error implied by the finer-level prism (total = sum of the station terms, deg; tolerance 0.012), K load of each run; signed change in brackets

| variant / operator | 0.5 R | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|---|
| N20_run_K | 0.00334 (+0.00139) PASS | 0.00641 (+0.00086) PASS | 0.02135 (-0.00549) FAIL | 0.03260 (-0.01064) FAIL |
| N20_run_Keff | 0.00389 (+0.00125) PASS | 0.00751 (+0.00041) PASS | 0.02407 (-0.00683) FAIL | 0.03604 (-0.01233) FAIL |
| N20_t14_K | 0.00334 (+0.00139) PASS | 0.00641 (+0.00086) PASS | 0.02135 (-0.00549) FAIL | 0.03260 (-0.01064) FAIL |
| N20_t14_Keff | 0.00389 (+0.00125) PASS | 0.00751 (+0.00041) PASS | 0.02407 (-0.00683) FAIL | 0.03604 (-0.01233) FAIL |
| N30_t14_K | 0.00137 (+0.00010) PASS | 0.00270 (+0.00037) PASS | 0.00928 (-0.00035) PASS | 0.01494 (+0.00040) FAIL |
| N30_t14_Keff | 0.00158 (+0.00000) PASS | 0.00308 (+0.00025) PASS | 0.01032 (-0.00059) PASS | 0.01631 (+0.00019) FAIL |

### G-sc-A, the parameter split of the total (c_sc / h_sc / GJ, deg), N20 `t14` and N30 `t14`, K

| mesh | R | c_sc | h_sc | GJ |
|---|---|---|---|---|
| N20 | 0.5 | 0.00232 | 0.00005 | 0.00097 |
| N20 | 0.6 | 0.00353 | 0.00011 | 0.00277 |
| N20 | 0.8 | 0.00780 | 0.00033 | 0.01322 |
| N20 | 0.95 | 0.01098 | 0.00144 | 0.02018 |
| N30 | 0.5 | 0.00099 | 0.00002 | 0.00036 |
| N30 | 0.6 | 0.00202 | 0.00005 | 0.00063 |
| N30 | 0.8 | 0.00494 | 0.00019 | 0.00415 |
| N30 | 0.95 | 0.00819 | 0.00053 | 0.00621 |

### G-mesh (N20 t14 / N30 t14) and G-mesh-fine (N30s / N40s, common load, F40x prisms): |dA| deg, tolerance 0.05

| gate / operator | 0.5 R | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|---|
| G-mesh K | 0.0059 PASS | 0.0038 PASS | 0.0124 PASS | 0.0546 FAIL |
| G-mesh Keff | 0.0053 PASS | 0.0028 PASS | 0.0128 PASS | 0.0739 FAIL |
| G-mesh-fine K | 0.0066 PASS | 0.0065 PASS | 0.0152 PASS | 0.0989 FAIL |
| G-mesh-fine Keff | 0.0062 PASS | 0.0060 PASS | 0.0145 PASS | 0.0772 FAIL |

### A_K and A_K,tau, deg (+ = less nose-down); A_K,tau with the arclength factor, the committed form beside; status as pre-set

| run | R | A_K | A_K,tau | A_K,tau (committed form) | status | failed gates |
|---|---|---|---|---|---|---|
| N20_run_K | 0.5 | +0.0513 | +0.0291 | +0.0291 | RESULT |  |
| N20_run_K | 0.6 | +0.1974 | +0.1525 | +0.1525 | RESULT |  |
| N20_run_K | 0.8 | +0.6510 | +0.5669 | +0.5667 | WITHHELD (G-sc-A) | G-sc-A, G-mesh |
| N20_run_K | 0.95 | +1.0364 | +0.9163 | +0.9159 | WITHHELD (G-sc-A) | G-sc-A, G-mesh |
| N20_run_Keff | 0.5 | +0.1938 | +0.1720 | +0.1720 | RESULT |  |
| N20_run_Keff | 0.6 | +0.4388 | +0.3948 | +0.3948 | RESULT |  |
| N20_run_Keff | 0.8 | +1.1723 | +1.0930 | +1.0928 | WITHHELD (G-sc-A) | G-sc-A, G-mesh |
| N20_run_Keff | 0.95 | +1.7199 | +1.6017 | +1.6013 | WITHHELD (G-sc-A) | G-sc-A, G-mesh |
| N20_t14_K | 0.5 | +0.0540 | +0.0318 | +0.0318 | RESULT |  |
| N20_t14_K | 0.6 | +0.2010 | +0.1561 | +0.1561 | RESULT |  |
| N20_t14_K | 0.8 | +0.6571 | +0.5730 | +0.5728 | WITHHELD (G-sc-A) | G-sc-A, G-mesh |
| N20_t14_K | 0.95 | +1.0454 | +0.9254 | +0.9249 | WITHHELD (G-sc-A) | G-sc-A, G-mesh |
| N20_t14_Keff | 0.5 | +0.1961 | +0.1743 | +0.1743 | RESULT |  |
| N20_t14_Keff | 0.6 | +0.4420 | +0.3980 | +0.3980 | RESULT |  |
| N20_t14_Keff | 0.8 | +1.1779 | +1.0987 | +1.0985 | WITHHELD (G-sc-A) | G-sc-A, G-mesh |
| N20_t14_Keff | 0.95 | +1.7332 | +1.6151 | +1.6146 | WITHHELD (G-sc-A) | G-sc-A, G-mesh |
| N30_t14_K | 0.5 | +0.0599 | +0.0376 | +0.0376 | RESULT |  |
| N30_t14_K | 0.6 | +0.2048 | +0.1599 | +0.1599 | RESULT |  |
| N30_t14_K | 0.8 | +0.6447 | +0.5611 | +0.5609 | WITHHELD (G-mesh) | G-mesh |
| N30_t14_K | 0.95 | +0.9908 | +0.8711 | +0.8706 | WITHHELD (G-sc-A) | G-sc-A, G-mesh-fine |
| N30_t14_Keff | 0.5 | +0.2015 | +0.1797 | +0.1797 | RESULT |  |
| N30_t14_Keff | 0.6 | +0.4448 | +0.4008 | +0.4008 | RESULT |  |
| N30_t14_Keff | 0.8 | +1.1651 | +1.0874 | +1.0872 | WITHHELD (G-mesh) | G-mesh |
| N30_t14_Keff | 0.95 | +1.6593 | +1.5410 | +1.5405 | WITHHELD (G-sc-A) | G-sc-A, G-mesh-fine |
| N30s_K | 0.5 | +0.0604 | +0.0379 | +0.0379 | INFORMATION (pair member under the common load and the F40x prisms) |  |
| N30s_K | 0.6 | +0.2076 | +0.1621 | +0.1621 | INFORMATION (pair member under the common load and the F40x prisms) |  |
| N30s_K | 0.8 | +0.6558 | +0.5709 | +0.5707 | INFORMATION (pair member under the common load and the F40x prisms) |  |
| N30s_K | 0.95 | +1.0203 | +0.8985 | +0.8980 | INFORMATION (pair member under the common load and the F40x prisms) |  |
| N30s_Keff | 0.5 | +0.2033 | +0.1813 | +0.1813 | INFORMATION (pair member under the common load and the F40x prisms) |  |
| N30s_Keff | 0.6 | +0.4499 | +0.4054 | +0.4053 | INFORMATION (pair member under the common load and the F40x prisms) |  |
| N30s_Keff | 0.8 | +1.1816 | +1.1028 | +1.1026 | INFORMATION (pair member under the common load and the F40x prisms) |  |
| N30s_Keff | 0.95 | +1.6963 | +1.5760 | +1.5755 | INFORMATION (pair member under the common load and the F40x prisms) |  |
| N40s_K | 0.5 | +0.0538 | +0.0313 | +0.0313 | INFORMATION (pair member under the common load and the F40x prisms) |  |
| N40s_K | 0.6 | +0.2011 | +0.1556 | +0.1556 | INFORMATION (pair member under the common load and the F40x prisms) |  |
| N40s_K | 0.8 | +0.6406 | +0.5558 | +0.5556 | INFORMATION (pair member under the common load and the F40x prisms) |  |
| N40s_K | 0.95 | +0.9214 | +0.7995 | +0.7990 | INFORMATION (pair member under the common load and the F40x prisms) |  |
| N40s_Keff | 0.5 | +0.1971 | +0.1751 | +0.1751 | INFORMATION (pair member under the common load and the F40x prisms) |  |
| N40s_Keff | 0.6 | +0.4439 | +0.3994 | +0.3993 | INFORMATION (pair member under the common load and the F40x prisms) |  |
| N40s_Keff | 0.8 | +1.1671 | +1.0898 | +1.0896 | INFORMATION (pair member under the common load and the F40x prisms) |  |
| N40s_Keff | 0.95 | +1.6190 | +1.4986 | +1.4982 | INFORMATION (pair member under the common load and the F40x prisms) |  |
