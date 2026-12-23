# T110 report (machine-written by `tools/l5tw_t110_matched.py report`; numbers are the run means, no judgement)

## Rows: M = OpenFAST value, A = ours - M, B = M - Zhou, placement by the README section 6 rule

| case | row | M | predicted M | A | B | placement | T104 class |
|---|---|---|---|---|---|---|---|
| s2_g_lc | Z5 | -13.4408 | -13.1932 | +1.8981 | -0.3973 | OPPOSED | NOT EXPLAINED |
| s2_g_lc | Z6 | -7.0941 | -6.6596 | +0.2470 | +1.2858 | SPLIT | NOT EXPLAINED |
| s2_g_lc | Z7 | +14.5091 | +14.0923 | -0.7309 | +0.6491 | info only |  |
| s2_g_lc | Z8 | -1.5091 | -1.2734 | +0.1172 | -0.2891 | OPPOSED | PARTLY |
| s2_g_lc | Z9b | -3.6961 | -3.3868 | +0.3641 | -0.0961 | PLACED-OURS | NOT EXPLAINED |
| s2_g_lc | Z9c | -3.6961 | -3.3868 | +0.3805 | -0.0961 | PLACED-OURS | NOT EXPLAINED |
| deck_g_lc | Z5 | -13.1806 | -13.1932 | +1.6379 | -0.1371 | PLACED-OURS | NOT EXPLAINED |
| deck_g_lc | Z6 | -6.6346 | -6.6596 | -0.2125 | +1.7453 | OPPOSED | NOT EXPLAINED |
| deck_g_lc | Z7 | +14.0970 | +14.0923 | -0.3188 | +0.2370 | info only |  |
| deck_g_lc | Z8 | -1.2754 | -1.2734 | -0.1165 | -0.0554 | SPLIT | PARTLY |
| deck_g_lc | Z9b | -3.3873 | -3.3868 | +0.0553 | +0.2127 | PLACED-BETWEEN | NOT EXPLAINED |
| deck_g_lc | Z9c | -3.3873 | -3.3868 | +0.0717 | +0.2127 | PLACED-BETWEEN | NOT EXPLAINED |
| s0_g_lc | Z5 | -13.4545 | -13.1932 | +1.9118 | -0.4110 | OPPOSED | NOT EXPLAINED |
| s0_g_lc | Z6 | -6.7973 | -6.6596 | -0.0498 | +1.5826 | PLACED-BETWEEN | NOT EXPLAINED |
| s0_g_lc | Z7 | +13.6869 | +14.0923 | +0.0913 | -0.1731 | info only |  |
| s0_g_lc | Z8 | -1.4310 | -1.2734 | +0.0391 | -0.2110 | PLACED-BETWEEN | PARTLY |
| s0_g_lc | Z9b | -3.8243 | -3.3868 | +0.4923 | -0.2243 | OPPOSED | NOT EXPLAINED |
| s0_g_lc | Z9c | -3.8243 | -3.3868 | +0.5087 | -0.2243 | OPPOSED | NOT EXPLAINED |
| s0r_g_lc | Z5 | -13.4609 | -13.1932 | +1.9182 | -0.4174 | OPPOSED | NOT EXPLAINED |
| s0r_g_lc | Z6 | -6.5990 | -6.6596 | -0.2481 | +1.7809 | OPPOSED | NOT EXPLAINED |
| s0r_g_lc | Z7 | +13.1625 | +14.0923 | +0.6157 | -0.6975 | info only |  |
| s0r_g_lc | Z8 | -1.3917 | -1.2734 | -0.0002 | -0.1717 | PLACED-BETWEEN | PARTLY |
| s0r_g_lc | Z9b | -3.8693 | -3.3868 | +0.5373 | -0.2693 | OPPOSED | NOT EXPLAINED |
| s0r_g_lc | Z9c | -3.8693 | -3.3868 | +0.5537 | -0.2693 | OPPOSED | NOT EXPLAINED |
| deck_g_lc_d015 | Z5 | -13.1812 | -13.1932 | +1.6385 | -0.1377 | PLACED-OURS | NOT EXPLAINED |
| deck_g_lc_d015 | Z6 | -6.6338 | -6.6596 | -0.2133 | +1.7461 | OPPOSED | NOT EXPLAINED |
| deck_g_lc_d015 | Z7 | +14.0969 | +14.0923 | -0.3187 | +0.2369 | info only |  |
| deck_g_lc_d015 | Z8 | -1.2749 | -1.2734 | -0.1170 | -0.0549 | SPLIT | PARTLY |
| deck_g_lc_d015 | Z9b | -3.3872 | -3.3868 | +0.0552 | +0.2128 | PLACED-BETWEEN | NOT EXPLAINED |
| deck_g_lc_d015 | Z9c | -3.3872 | -3.3868 | +0.0716 | +0.2128 | PLACED-BETWEEN | NOT EXPLAINED |
| deck_g_lc_d020 | Z5 | -13.1822 | -13.1932 | +1.6395 | -0.1387 | PLACED-OURS | NOT EXPLAINED |
| deck_g_lc_d020 | Z6 | -6.6324 | -6.6596 | -0.2147 | +1.7475 | OPPOSED | NOT EXPLAINED |
| deck_g_lc_d020 | Z7 | +14.0971 | +14.0923 | -0.3189 | +0.2371 | info only |  |
| deck_g_lc_d020 | Z8 | -1.2757 | -1.2734 | -0.1162 | -0.0557 | SPLIT | PARTLY |
| deck_g_lc_d020 | Z9b | -3.3877 | -3.3868 | +0.0557 | +0.2123 | PLACED-BETWEEN | NOT EXPLAINED |
| deck_g_lc_d020 | Z9c | -3.3877 | -3.3868 | +0.0721 | +0.2123 | PLACED-BETWEEN | NOT EXPLAINED |

## Glue-step bracket (item L)

* Z5: D at DT 0.010 = -13.1806; points [(0.015, -13.1812), (0.02, -13.1822)]; not available []; reading: **SCHEME-INSENSITIVE**
* Z6: D at DT 0.010 = -6.6346; points [(0.015, -6.6338), (0.02, -6.6324)]; not available []; reading: **SCHEME-INSENSITIVE**

## Gates

* G1: {"ok": true, "max_rel": 0.0, "rel_limit": 1e-05, "edge_abs_diff_m": 0.0}
* G2: {"ok": true, "max_rel": 4.038395090555369e-06, "rel_limit": 0.0001}
* G4: {"s2_g_lc": {"terminated_normally": true, "t_end": 60.0, "drift_pct": {"thrust": 0.0006110477653864521, "power": 0.006599899029502421}, "ok": true}, "deck_g_lc": {"terminated_normally": true, "t_end": 60.0, "drift_pct": {"thrust": 0.0010693040603859671, "power": 0.004168816973160183}, "ok": true}, "deck_r_lc": {"terminated_normally": true, "t_end": 60.0, "drift_pct": {"thrust": 0.0, "power": 0.0}, "ok": true}, "s0_g_lc": {"terminated_normally": true, "t_end": 60.0, "drift_pct": {"thrust": 0.0018531345363781426, "power": 0.0015206194006189833}, "ok": true}, "s0r_g_lc": {"terminated_normally": true, "t_end": 60.0, "drift_pct": {"thrust": 0.0005635416672866711, "power": 0.004571547281573274}, "ok": true}, "deck_g_lc_d015": {"terminated_normally": true, "t_end": 60.0, "drift_pct": {"thrust": 0.001405261639519928, "power": 0.0024832746675640394}, "ok": true}, "deck_r_lc_d015": {"terminated_normally": true, "t_end": 60.0, "drift_pct": {"thrust": 0.0, "power": 0.0}, "ok": true}, "deck_g_lc_d020": {"terminated_normally": true, "t_end": 60.0, "drift_pct": {"thrust": 0.001448649938051716, "power": 5.050291060904044e-05}, "ok": true}, "deck_r_lc_d020": {"terminated_normally": true, "t_end": 60.0, "drift_pct": {"thrust": 0.0, "power": 0.0}, "ok": true}}
* G5: {"Z5": {"deck_loose_minus_tight": -0.34215931207168815, "s2_loose_minus_tight": -0.35478616762294557, "difference": 0.012626855551257421}, "Z6": {"deck_loose_minus_tight": -1.0731359180052529, "s2_loose_minus_tight": -1.098053713783897, "difference": 0.02491779577864417}, "Z7": {"deck_loose_minus_tight": -0.054915408816123445, "s2_loose_minus_tight": -0.05965327732997494, "difference": 0.004737868513851495}, "Z8": {"deck_loose_minus_tight": 0.009064898686649503, "s2_loose_minus_tight": 0.011068073042821425, "difference": -0.0020031743561719217}, "Z9b": {"deck_loose_minus_tight": 0.00044227886076297906, "s2_loose_minus_tight": 0.0009399386709181279, "difference": -0.0004976598101551488}, "Z9c": {"deck_loose_minus_tight": 0.00044227886076297906, "s2_loose_minus_tight": 0.0009399386709181279, "difference": -0.0004976598101551488}}
