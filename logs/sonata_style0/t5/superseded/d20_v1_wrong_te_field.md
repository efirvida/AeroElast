# D20: outboard GJ / EI_edge (TE adhesive), tables at mesh 400; raw = diagonals of the 6x6 over the deck's; shear-free = the L23 metric (L23 used SONATA runs of its own, mesh r1200 / r800, and the CalculiX solid: stored, not re-measured)


## eta 0.50

raw diagonals over the deck

| table | EA | EI_edge | EI_flap | GJ(K66) | GJ_sc / CLT |
|---|---|---|---|---|---|
| deck | 1.000 | 1.000 | 1.000 | 1.000 | 1.016 |
| shell | 1.089 | 1.065 | 1.073 | 0.992 | 1.007 |
| s2 | 0.989 | 0.937 | 0.881 | 0.906 | 0.922 |
| s2_noadh | 0.988 | 0.928 | 0.881 | 0.700 | 0.689 |
| s0 | 1.077 | 1.021 | 0.950 | 0.918 | 0.932 |
| s0_noadh | 1.076 | 1.012 | 0.950 | 0.710 | 0.694 |

shear-free metrics over the deck's (EI_max = edge, EI_min = flap)

| table | EA | GJ | GJ pure | EI_max | EI_min |
|---|---|---|---|---|---|
| deck | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| s2 | 0.989 | 0.908 | 0.908 | 0.925 | 0.880 |
| s2_noadh | 0.988 | 0.678 | 0.678 | 0.917 | 0.880 |
| s0 | 1.077 | 0.917 | 0.917 | 1.011 | 0.949 |
| s0_noadh | 1.076 | 0.683 | 0.683 | 1.004 | 0.949 |

`noadh` / base, raw diagonals

| style | EA | EI_edge | EI_flap | GJ |
|---|---|---|---|---|
| s2 | 0.999 | 0.991 | 1.000 | 0.772 |
| s0 | 0.999 | 0.992 | 1.000 | 0.774 |

thin-wall integral (T79): GJ closed TE 2.1240e+08, open TE 3.4589e+06, used 2.1586e+08; open / closed 0.0163

## eta 0.65

raw diagonals over the deck

| table | EA | EI_edge | EI_flap | GJ(K66) | GJ_sc / CLT |
|---|---|---|---|---|---|
| deck | 1.000 | 1.000 | 1.000 | 1.000 | 1.067 |
| shell | 1.073 | 0.963 | 1.057 | 0.919 | 0.979 |
| s2 | 0.993 | 0.849 | 1.001 | 0.977 | 1.043 |
| s2_noadh | 0.993 | 0.839 | 1.001 | 0.793 | 0.808 |
| s0 | 1.067 | 0.901 | 1.062 | 0.994 | 1.057 |
| s0_noadh | 1.066 | 0.892 | 1.062 | 0.819 | 0.831 |

shear-free metrics over the deck's (EI_max = edge, EI_min = flap)

| table | EA | GJ | GJ pure | EI_max | EI_min |
|---|---|---|---|---|---|
| deck | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| s2 | 0.993 | 0.977 | 0.977 | 0.854 | 1.002 |
| s2_noadh | 0.993 | 0.757 | 0.757 | 0.845 | 1.002 |
| s0 | 1.067 | 0.990 | 0.990 | 0.910 | 1.063 |
| s0_noadh | 1.066 | 0.779 | 0.779 | 0.901 | 1.063 |

`noadh` / base, raw diagonals

| style | EA | EI_edge | EI_flap | GJ |
|---|---|---|---|---|
| s2 | 1.000 | 0.989 | 1.000 | 0.811 |
| s0 | 1.000 | 0.989 | 1.000 | 0.824 |

thin-wall integral (T79): GJ closed TE 8.5767e+07, open TE 2.0000e+06, used 8.7767e+07; open / closed 0.0233

## eta 0.80

raw diagonals over the deck

| table | EA | EI_edge | EI_flap | GJ(K66) | GJ_sc / CLT |
|---|---|---|---|---|---|
| deck | 1.000 | 1.000 | 1.000 | 1.000 | 1.224 |
| shell | 1.015 | 0.835 | 0.997 | 0.805 | 0.974 |
| s2 | 0.991 | 0.811 | 0.999 | 0.962 | 1.172 |
| s2_noadh | 0.990 | 0.807 | 0.999 | 0.857 | 0.998 |
| s0 | 1.022 | 0.851 | 1.023 | 0.974 | 1.184 |
| s0_noadh | 1.022 | 0.847 | 1.023 | 0.870 | 1.011 |

shear-free metrics over the deck's (EI_max = edge, EI_min = flap)

| table | EA | GJ | GJ pure | EI_max | EI_min |
|---|---|---|---|---|---|
| deck | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| s2 | 0.991 | 0.957 | 0.957 | 0.816 | 1.000 |
| s2_noadh | 0.990 | 0.815 | 0.815 | 0.812 | 1.000 |
| s0 | 1.022 | 0.967 | 0.967 | 0.857 | 1.024 |
| s0_noadh | 1.022 | 0.826 | 0.826 | 0.853 | 1.024 |

`noadh` / base, raw diagonals

| style | EA | EI_edge | EI_flap | GJ |
|---|---|---|---|---|
| s2 | 1.000 | 0.995 | 1.000 | 0.891 |
| s0 | 1.000 | 0.995 | 1.000 | 0.893 |

thin-wall integral (T79): GJ closed TE 2.9400e+07, open TE 2.1984e+05, used 2.9620e+07; open / closed 0.0075

## eta 0.85

raw diagonals over the deck

| table | EA | EI_edge | EI_flap | GJ(K66) | GJ_sc / CLT |
|---|---|---|---|---|---|
| deck | 1.000 | 1.000 | 1.000 | 1.000 | 1.183 |
| shell | 0.997 | 0.779 | 1.007 | 0.904 | 1.064 |
| s2 | 0.984 | 0.736 | 0.999 | 0.963 | 1.135 |
| s2_noadh | 0.984 | 0.731 | 0.999 | 0.881 | 1.011 |
| s0 | 1.003 | 0.761 | 1.013 | 0.970 | 1.143 |
| s0_noadh | 1.003 | 0.756 | 1.013 | 0.889 | 1.019 |

shear-free metrics over the deck's (EI_max = edge, EI_min = flap)

| table | EA | GJ | GJ pure | EI_max | EI_min |
|---|---|---|---|---|---|
| deck | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| s2 | 0.984 | 0.960 | 0.960 | 0.746 | 1.000 |
| s2_noadh | 0.984 | 0.855 | 0.855 | 0.741 | 1.000 |
| s0 | 1.003 | 0.967 | 0.967 | 0.771 | 1.014 |
| s0_noadh | 1.003 | 0.862 | 0.862 | 0.766 | 1.014 |

`noadh` / base, raw diagonals

| style | EA | EI_edge | EI_flap | GJ |
|---|---|---|---|---|
| s2 | 1.000 | 0.993 | 1.000 | 0.915 |
| s0 | 1.000 | 0.993 | 1.000 | 0.916 |

thin-wall integral (T79): GJ closed TE 1.8928e+07, open TE 5.8267e+04, used 1.8986e+07; open / closed 0.0031
