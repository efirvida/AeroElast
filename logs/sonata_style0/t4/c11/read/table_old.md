### wall_flow (primary)

| quantity | shell | BD deck | BD SONATA | shell/deck-1 | shell/SONATA-1 | SONATA/deck-1 | verdict |
|---|---|---|---|---|---|---|---|
| tip_flap_m | 16.8096 | 16.8502 | 17.5087 | -0.24 % | -3.99 % | +3.91 % | pass |
| tip_edge_m | 1.5649 | 1.3979 | 1.6638 | +11.95 % | -5.94 % | +19.02 % | red |
| twist_095_deg | -3.8503 | -2.9973 | -3.0447 | +28.46 % | +26.46 % | +1.58 % | red |
| tip_twist_deg_informational | -2.8256 | -3.2092 | -3.5981 | -11.95 % | -21.47 % | +12.12 % | red |
| twist profile r/R<=0.95, rel L2 (47 strips) | | | | 53.65 % | 48.86 % | | red |
| twist profile, integral ratio - 1 | | | | -24.00 % | -15.03 % | | |
| twist profile, max abs point diff (deg) / at z (m) | | | | 1.451 / 105.1 | 1.438 / 105.1 | | |

twist 0.95 R: shell - BD = -0.853 deg (deck), -0.806 deg (SONATA); bands: mesh 0.18 deg, o3 0.90 deg; within: {'mesh': {'deck': False, 'sonata': False}, 'o3': {'deck': True, 'sonata': True}}

### min_norm (secondary)

| quantity | shell | BD deck | BD SONATA | shell/deck-1 | shell/SONATA-1 | SONATA/deck-1 | verdict |
|---|---|---|---|---|---|---|---|
| tip_flap_m | 16.8126 | 16.8505 | 17.5090 | -0.23 % | -3.98 % | +3.91 % | pass |
| tip_edge_m | 1.5772 | 1.3994 | 1.6653 | +12.70 % | -5.29 % | +19.00 % | red |
| twist_095_deg | -3.2742 | -3.1081 | -3.1649 | +5.34 % | +3.45 % | +1.83 % | pass vs one blade only |
| tip_twist_deg_informational | -3.4003 | -3.3531 | -3.7547 | +1.41 % | -9.44 % | +11.97 % | pass vs one blade only |
| twist profile r/R<=0.95, rel L2 (47 strips) | | | | 43.76 % | 36.44 % | | red |
| twist profile, integral ratio - 1 | | | | -42.29 % | -35.79 % | | |
| twist profile, max abs point diff (deg) / at z (m) | | | | 1.133 / 86.0 | 0.941 / 86.0 | | |

twist 0.95 R: shell - BD = -0.166 deg (deck), -0.109 deg (SONATA); bands: mesh 0.06 deg, o3 0.90 deg; within: {'mesh': {'deck': False, 'sonata': False}, 'o3': {'deck': True, 'sonata': True}}

