# L5 two-way T5d: definitions, common-definition table, spanwise loads

## (1) Tip flap / edge, BD frame, relative to the undeformed blade [m]

| quantity | OpenFAST reported (B1TipTD) | OpenFAST node 51 | ours reported (watch node) | ours tip nodes (z>=116.99, mean) | ours axis, last slab | ours axis at z=117 (common) |
|---|---|---|---|---|---|---|
| flap | 15.035 | 15.035 | 13.854 | 13.853 | 13.785 | 13.845 |
| edge | -1.567 | -1.567 | -1.417 | -1.414 | -1.410 | -1.413 |

last 0.5 m slab z = 116.792 m (234 slabs); the axis value at z = 117 continues the last two slabs linearly.

## (1) Twist (mesh sense, deg)

| r/R | OpenFAST RDzr | OpenFAST AeroDyn effective | ours production strip | ours rigid slab (mean field) |
|---|---|---|---|---|
| 0.6 | -0.909 | -0.976 | -0.258 | -0.295 |
| 0.8 | -2.409 | -2.541 | -1.971 | -2.099 |
| 0.95 | -3.672 | -3.847 | -3.939 | -4.518 |

## (2) Spanwise loads (our strip quadrature for both; AeroDyn Fx, Fy, Mm interpolated to our strip radii)

| r/R | thrust ours MN | thrust AD MN | diff % | torque ours MN m | torque AD MN m | diff % | Mp ours kN m | Mm AD kN m | alpha ours / AD deg | W ours / Vrel AD m/s |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.00-0.25 | 0.1253 | 0.1341 | -6.56 | 0.982 | 1.063 | -7.64 | -57.2 | -60.2 | 26.72 / 24.77 | 16.9 / 17.0 |
| 0.25-0.50 | 0.4806 | 0.4766 | +0.84 | 4.065 | 4.067 | -0.03 | -248.3 | -247.5 | 7.04 / 6.96 | 37.5 / 37.5 |
| 0.50-0.75 | 0.8440 | 0.7956 | +6.09 | 7.180 | 7.029 | +2.14 | -302.6 | -300.9 | 6.14 / 5.64 | 60.6 / 60.6 |
| 0.75-0.90 | 0.5798 | 0.5594 | +3.64 | 5.245 | 5.111 | +2.62 | -153.2 | -152.9 | 5.05 / 4.78 | 80.3 / 80.1 |
| 0.90-1.00 | 0.2375 | 0.2261 | +5.06 | 2.106 | 2.042 | +3.15 | -58.7 | -58.4 | 2.69 / 1.48 | 93.5 / 93.0 |
| all | 2.2673 | 2.1918 | +3.44 | 19.578 | 19.311 | +1.38 | -820.1 | -819.9 | | |

Reported rotor values: thrust ours 2.2680 / OpenFAST 2.1843 MN; torque 19.594 / 19.340 MN m.

