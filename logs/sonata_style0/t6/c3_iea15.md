# C3, iea15

control (style-2 sets through this unit's BeamDyn jobs vs the stored report): adh PASS (max rel 0.00e+00); noadh PASS (max rel 0.00e+00)

### style 2 (stored)

| quantity | kind | shell | BD SON-a | BD SON-w | shell vs SON-a % | shell vs SON-w % | inside 5 % (a / w) |
|---|---|---|---|---|---|---|---|
| mass | criterion | 67103.9 | 65823.8 | 65621.2 | +1.94 | +2.26 | yes/yes |
| 1F | criterion | 0.518182 | 0.502644 | 0.502811 | +3.09 | +3.06 | yes/yes |
| 1E | criterion | 0.684404 | 0.679812 | 0.678659 | +0.68 | +0.85 | yes/yes |
| 2F | criterion | 1.48066 | 1.49057 | 1.48274 | -0.66 | -0.14 | yes/yes |
| 2E | criterion | 2.06527 | 2.08786 | 2.07583 | -1.08 | -0.51 | yes/yes |
| LC2 | criterion | 85.0864 | 84.9478 | 85.1976 | +0.16 | -0.13 | yes/yes |
| LC3 | criterion | 38.5814 | 40.5345 | 41.1521 | -4.82 | -6.25 | yes/no |
| LC1 | sign | -2.1254 | -2.25948 | -2.25191 | -5.93 | -5.62 | shell stiffer / shell stiffer |
| LC4 | sign | 8.58878 | 9.44925 | 9.46997 | -9.11 | -9.31 | shell stiffer / shell stiffer |

C3 (5 %, one variant suffices): **pass**; stricter both-variant reading fails on: LC3; sign-reported: LC1, LC4

### style 2 (control, this unit)

| quantity | kind | shell | BD SON-a | BD SON-w | shell vs SON-a % | shell vs SON-w % | inside 5 % (a / w) |
|---|---|---|---|---|---|---|---|
| mass | criterion | 67103.9 | 65823.8 | 65621.2 | +1.94 | +2.26 | yes/yes |
| 1F | criterion | 0.518182 | 0.502644 | 0.502811 | +3.09 | +3.06 | yes/yes |
| 1E | criterion | 0.684404 | 0.679812 | 0.678659 | +0.68 | +0.85 | yes/yes |
| 2F | criterion | 1.48066 | 1.49057 | 1.48274 | -0.66 | -0.14 | yes/yes |
| 2E | criterion | 2.06527 | 2.08786 | 2.07583 | -1.08 | -0.51 | yes/yes |
| LC2 | criterion | 85.0864 | 84.9478 | 85.1976 | +0.16 | -0.13 | yes/yes |
| LC3 | criterion | 38.5814 | 40.5345 | 41.1521 | -4.82 | -6.25 | yes/no |
| LC1 | sign | -2.1254 | -2.25948 | -2.25191 | -5.93 | -5.62 | shell stiffer / shell stiffer |
| LC4 | sign | 8.58878 | 9.44925 | 9.46997 | -9.11 | -9.31 | shell stiffer / shell stiffer |

C3 (5 %, one variant suffices): **pass**; stricter both-variant reading fails on: LC3; sign-reported: LC1, LC4

### style 0 (this unit)

| quantity | kind | shell | BD SON-a | BD SON-w | shell vs SON-a % | shell vs SON-w % | inside 5 % (a / w) |
|---|---|---|---|---|---|---|---|
| mass | criterion | 67103.9 | 67303.3 | 67101.9 | -0.30 | +0.00 | yes/yes |
| 1F | criterion | 0.518182 | 0.509153 | 0.509201 | +1.77 | +1.76 | yes/yes |
| 1E | criterion | 0.684404 | 0.680224 | 0.679037 | +0.61 | +0.79 | yes/yes |
| 2F | criterion | 1.48066 | 1.49755 | 1.48924 | -1.13 | -0.58 | yes/yes |
| 2E | criterion | 2.06527 | 2.10158 | 2.08817 | -1.73 | -1.10 | yes/yes |
| LC2 | criterion | 85.0864 | 81.1351 | 81.3818 | +4.87 | +4.55 | yes/yes |
| LC3 | criterion | 38.5814 | 38.7353 | 39.3175 | -0.40 | -1.87 | yes/yes |
| LC1 | sign | -2.1254 | -2.21385 | -2.20742 | -4.00 | -3.72 | shell stiffer / shell stiffer |
| LC4 | sign | 8.58878 | 8.91726 | 8.93762 | -3.68 | -3.90 | shell stiffer / shell stiffer |

C3 (5 %, one variant suffices): **pass**; stricter both-variant reading fails on: none; sign-reported: LC1, LC4
