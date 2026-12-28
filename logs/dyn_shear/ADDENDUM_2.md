# Addendum 2 (2026-12-28; written after gate G1 was read and BEFORE any coupled shear result was read)

G1 against the pre-set reference (UA_Mod 3): amplitude passes (torque +1.5 %, thrust +2.3 %), PHASE FAILS (5.60 and 4.35 deg, limit 2.9).
G1 against UA_Mod 0 (quasi-steady, as our BEM): passes (torque +0.66 % / -0.12 deg; thrust +1.61 % / -0.11 deg). The failure is the unsteady aerodynamics our BEM does not have.
Consequence stated in advance: the coupled rows S1 - S3 are expected to fail in phase against the pre-set reference for the same reason.
Added runs `flex_u_ua0_mu6`, `flex_s_ua0_mu6`: OpenFAST flexible, UA_Mod 0, BeamDyn mu x 6. The damping is needed because the UA_Mod 0 flexible deck
self-excites at 3.6 Hz with its own mu (thesis plan L8); mu x 6 alone moves dX_1 by at most 0.42 % / 0.43 deg (measured with UA_Mod 3).
Their role: attribution (structure + coupling, same aerodynamics). THE VERDICT STAYS AGAINST THE PRE-SET REFERENCE; both are reported side by side, neither replaces the other.
