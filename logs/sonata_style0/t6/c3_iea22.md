# C3, iea22

control (style-2 sets through this unit's BeamDyn jobs vs the stored report): adh PASS (max rel 0.00e+00); noadh PASS (max rel 0.00e+00)

### style 2 (stored)

| quantity | kind | shell | BD SON-a | BD SON-w | shell vs SON-a % | shell vs SON-w % | inside 5 % (a / w) |
|---|---|---|---|---|---|---|---|
| mass | criterion | 82085.6 | 81185.5 | 80982.4 | +1.11 | +1.36 | yes/yes |
| 1F | criterion | 0.379036 | 0.379012 | 0.379817 | +0.01 | -0.21 | yes/yes |
| 1E | criterion | 0.506016 | 0.516102 | 0.51624 | -1.95 | -1.98 | yes/yes |
| 2F | criterion | 1.04913 | 1.04611 | 1.04908 | +0.29 | +0.00 | yes/yes |
| 2E | criterion | 1.45487 | 1.47588 | 1.47642 | -1.42 | -1.46 | yes/yes |
| LC2 | criterion | 113.604 | 105.684 | 105.692 | +7.49 | +7.49 | no/no |
| LC3 | criterion | 42.433 | 43.9714 | 44.2237 | -3.50 | -4.05 | yes/yes |
| LC1 | sign | -2.71884 | -2.74514 | -2.73241 | -0.96 | -0.50 | shell stiffer / shell stiffer |
| LC4 | sign | 10.9325 | 11.4546 | 11.4555 | -4.56 | -4.57 | shell stiffer / shell stiffer |

C3 (5 %, one variant suffices): **fail on LC2**; stricter both-variant reading fails on: LC2; sign-reported: LC1, LC4

### style 2 (control, this unit)

| quantity | kind | shell | BD SON-a | BD SON-w | shell vs SON-a % | shell vs SON-w % | inside 5 % (a / w) |
|---|---|---|---|---|---|---|---|
| mass | criterion | 82085.6 | 81185.5 | 80982.4 | +1.11 | +1.36 | yes/yes |
| 1F | criterion | 0.379036 | 0.379012 | 0.379817 | +0.01 | -0.21 | yes/yes |
| 1E | criterion | 0.506016 | 0.516102 | 0.51624 | -1.95 | -1.98 | yes/yes |
| 2F | criterion | 1.04913 | 1.04611 | 1.04908 | +0.29 | +0.00 | yes/yes |
| 2E | criterion | 1.45487 | 1.47588 | 1.47642 | -1.42 | -1.46 | yes/yes |
| LC2 | criterion | 113.604 | 105.684 | 105.692 | +7.49 | +7.49 | no/no |
| LC3 | criterion | 42.433 | 43.9714 | 44.2237 | -3.50 | -4.05 | yes/yes |
| LC1 | sign | -2.71884 | -2.74514 | -2.73241 | -0.96 | -0.50 | shell stiffer / shell stiffer |
| LC4 | sign | 10.9325 | 11.4546 | 11.4555 | -4.56 | -4.57 | shell stiffer / shell stiffer |

C3 (5 %, one variant suffices): **fail on LC2**; stricter both-variant reading fails on: LC2; sign-reported: LC1, LC4

### style 0 (this unit)

| quantity | kind | shell | BD SON-a | BD SON-w | shell vs SON-a % | shell vs SON-w % | inside 5 % (a / w) |
|---|---|---|---|---|---|---|---|
| mass | criterion | 82085.6 | 82469.6 | 82288.6 | -0.47 | -0.25 | yes/yes |
| 1F | criterion | 0.379036 | 0.384147 | 0.384895 | -1.33 | -1.52 | yes/yes |
| 1E | criterion | 0.506016 | 0.514733 | 0.514927 | -1.69 | -1.73 | yes/yes |
| 2F | criterion | 1.04913 | 1.05091 | 1.05359 | -0.17 | -0.42 | yes/yes |
| 2E | criterion | 1.45487 | 1.47397 | 1.47444 | -1.30 | -1.33 | yes/yes |
| LC2 | criterion | 113.604 | 102.643 | 102.651 | +10.68 | +10.67 | no/no |
| LC3 | criterion | 42.433 | 43.1945 | 43.4113 | -1.76 | -2.25 | yes/yes |
| LC1 | sign | -2.71884 | -2.68603 | -2.67486 | +1.22 | +1.64 | shell softer / shell softer |
| LC4 | sign | 10.9325 | 11.0249 | 11.0257 | -0.84 | -0.85 | shell stiffer / shell stiffer |

C3 (5 %, one variant suffices): **fail on LC2**; stricter both-variant reading fails on: LC2; sign-reported: LC1, LC4
