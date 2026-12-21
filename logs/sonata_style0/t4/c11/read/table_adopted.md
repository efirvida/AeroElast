### wall_flow (primary)

| quantity | shell | BD deck | BD SONATA | shell/deck-1 | shell/SONATA-1 | SONATA/deck-1 | verdict |
|---|---|---|---|---|---|---|---|
| tip_flap_m | 16.8096 | 16.8502 | 16.6282 | -0.24 % | +1.09 % | -1.32 % | pass |
| tip_edge_m | 1.5649 | 1.3979 | 1.5813 | +11.95 % | -1.04 % | +13.12 % | pass vs one blade only |
| twist_095_deg | -3.8503 | -2.9973 | -3.1991 | +28.46 % | +20.35 % | +6.73 % | red |
| tip_twist_deg_informational | -2.8256 | -3.2092 | -3.7719 | -11.95 % | -25.09 % | +17.53 % | red |
| twist profile r/R<=0.95, rel L2 (47 strips) | | | | 53.65 % | 45.52 % | | red |
| twist profile, integral ratio - 1 | | | | -24.00 % | -19.46 % | | |
| twist profile, max abs point diff (deg) / at z (m) | | | | 1.451 / 105.1 | 1.286 / 105.1 | | |

twist 0.95 R: shell - BD = -0.853 deg (deck), -0.651 deg (SONATA); bands: mesh 0.18 deg, o3 0.90 deg; within: {'mesh': {'deck': False, 'sonata': False}, 'o3': {'deck': True, 'sonata': True}}

### min_norm (secondary)

| quantity | shell | BD deck | BD SONATA | shell/deck-1 | shell/SONATA-1 | SONATA/deck-1 | verdict |
|---|---|---|---|---|---|---|---|
| tip_flap_m | 16.8126 | 16.8505 | 16.6285 | -0.23 % | +1.11 % | -1.32 % | pass |
| tip_edge_m | 1.5772 | 1.3994 | 1.5827 | +12.70 % | -0.35 % | +13.09 % | pass vs one blade only |
| twist_095_deg | -3.2742 | -3.1081 | -3.3134 | +5.34 % | -1.18 % | +6.61 % | pass vs one blade only |
| tip_twist_deg_informational | -3.4003 | -3.3531 | -3.9214 | +1.41 % | -13.29 % | +16.95 % | pass vs one blade only |
| twist profile r/R<=0.95, rel L2 (47 strips) | | | | 43.76 % | 37.75 % | | red |
| twist profile, integral ratio - 1 | | | | -42.29 % | -38.97 % | | |
| twist profile, max abs point diff (deg) / at z (m) | | | | 1.133 / 86.0 | 1.039 / 86.0 | | |

twist 0.95 R: shell - BD = -0.166 deg (deck), +0.039 deg (SONATA); bands: mesh 0.06 deg, o3 0.90 deg; within: {'mesh': {'deck': False, 'sonata': True}, 'o3': {'deck': True, 'sonata': True}}

