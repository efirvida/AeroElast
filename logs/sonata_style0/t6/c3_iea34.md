# C3, iea34

control (style-2 sets through this unit's BeamDyn jobs vs the stored report): adh PASS (max rel 0.00e+00); noadh PASS (max rel 0.00e+00)

### style 2 (stored)

| quantity | kind | shell | BD SON-a | BD SON-w | shell vs SON-a % | shell vs SON-w % | inside 5 % (a / w) |
|---|---|---|---|---|---|---|---|
| mass | criterion | 14250.6 | 14079.4 | 13977 | +1.22 | +1.96 | yes/yes |
| 1F | criterion | 0.714799 | 0.746859 | 0.751499 | -4.29 | -4.88 | yes/yes |
| 1E | criterion | 0.942775 | 0.977966 | 0.972274 | -3.60 | -3.03 | yes/yes |
| 2F | criterion | 2.18973 | 2.23735 | 2.25382 | -2.13 | -2.84 | yes/yes |
| 2E | criterion | 2.90984 | 3.03801 | 3.01689 | -4.22 | -3.55 | yes/yes |
| LC2 | criterion | 58.1812 | 44.828 | 44.843 | +29.79 | +29.74 | no/no |
| LC3 | criterion | 20.2946 | 19.1563 | 19.8515 | +5.94 | +2.23 | no/yes |
| LC1 | sign | -1.32077 | -1.2306 | -1.21557 | +7.33 | +8.65 | shell softer / shell softer |
| LC4 | sign | 5.20768 | 4.9904 | 4.99208 | +4.35 | +4.32 | shell softer / shell softer |

C3 (5 %, one variant suffices): **fail on LC2**; stricter both-variant reading fails on: LC2, LC3; sign-reported: LC1, LC4

### style 2 (control, this unit)

| quantity | kind | shell | BD SON-a | BD SON-w | shell vs SON-a % | shell vs SON-w % | inside 5 % (a / w) |
|---|---|---|---|---|---|---|---|
| mass | criterion | 14250.6 | 14079.4 | 13977 | +1.22 | +1.96 | yes/yes |
| 1F | criterion | 0.714799 | 0.746859 | 0.751499 | -4.29 | -4.88 | yes/yes |
| 1E | criterion | 0.942775 | 0.977966 | 0.972274 | -3.60 | -3.03 | yes/yes |
| 2F | criterion | 2.18973 | 2.23735 | 2.25382 | -2.13 | -2.84 | yes/yes |
| 2E | criterion | 2.90984 | 3.03801 | 3.01689 | -4.22 | -3.55 | yes/yes |
| LC2 | criterion | 58.1812 | 44.828 | 44.843 | +29.79 | +29.74 | no/no |
| LC3 | criterion | 20.2946 | 19.1563 | 19.8515 | +5.94 | +2.23 | no/yes |
| LC1 | sign | -1.32077 | -1.2306 | -1.21557 | +7.33 | +8.65 | shell softer / shell softer |
| LC4 | sign | 5.20768 | 4.9904 | 4.99208 | +4.35 | +4.32 | shell softer / shell softer |

C3 (5 %, one variant suffices): **fail on LC2**; stricter both-variant reading fails on: LC2, LC3; sign-reported: LC1, LC4

### style 0 (this unit)

| quantity | kind | shell | BD SON-a | BD SON-w | shell vs SON-a % | shell vs SON-w % | inside 5 % (a / w) |
|---|---|---|---|---|---|---|---|
| mass | criterion | 14250.6 | 14408 | 14305.5 | -1.09 | -0.38 | yes/yes |
| 1F | criterion | 0.714799 | 0.747817 | 0.752338 | -4.42 | -4.99 | yes/yes |
| 1E | criterion | 0.942775 | 0.975412 | 0.970216 | -3.35 | -2.83 | yes/yes |
| 2F | criterion | 2.18973 | 2.23038 | 2.24627 | -1.82 | -2.52 | yes/yes |
| 2E | criterion | 2.90984 | 3.04135 | 3.02117 | -4.32 | -3.69 | yes/yes |
| LC2 | criterion | 58.1812 | 44.1355 | 44.1503 | +31.82 | +31.78 | no/no |
| LC3 | criterion | 20.2946 | 18.5414 | 19.1863 | +9.46 | +5.78 | no/no |
| LC1 | sign | -1.32077 | -1.23187 | -1.21728 | +7.22 | +8.50 | shell softer / shell softer |
| LC4 | sign | 5.20768 | 4.85499 | 4.85662 | +7.26 | +7.23 | shell softer / shell softer |

C3 (5 %, one variant suffices): **fail on LC2, LC3**; stricter both-variant reading fails on: LC2, LC3; sign-reported: LC1, LC4
