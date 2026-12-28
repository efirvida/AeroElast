# The tilt-only oscillation: explained by AeroDyn's skewed-wake correction (2026-12-28, found by looking at fig/rigid.png)

Rigid blade, uniform wind, tilt -6 deg, once per revolution of ONE blade:
| | torque 1P | thrust 1P |
|---|---|---|
| AeroElast (CCBlade, no skew correction) | 0.2923 MN m at 27.55 deg | 18.19 kN at -51.03 deg |
| AeroDyn quasi-steady, Skew_Mod 1 (reference) | 0.1630 at 123.39 | 14.28 at -105.20 |
| AeroDyn quasi-steady, Skew_Mod 0 | 0.2912 at 27.82 (ours +0.4 %, -0.3 deg) | 17.89 at -50.42 (ours +1.7 %, -0.6 deg) |
Ours minus Skew_Mod 1 = 0.349 MN m at -0.1 deg: a pure cosine of the azimuth, the form of the Glauert / Pitt-Peters redistribution. Means move by 0.02 % at most.
Consequence: a missing correction, not an error. It cancels in the rotor sum (1P of three blades), it does not cancel in one blade's loads (5 % of the mean torque at this tilt).
Runs: `$SCRATCH/dyn_shear/of_skew/{on,off}` (24 s, DT 0.005, copies of rig_u_ua0; `off` changes Skew_Mod only).
