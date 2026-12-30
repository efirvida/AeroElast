# Prismatic shell section against the prismatic solid section (written 2026-12-30, before any run)

`tools/te_states_prism.py` cuts the real N20 or N30 mid-surface mesh at one span position, keeps every laminate, and extrudes the cut to 8 chords, as the CalculiX solid. One end clamped, unit torque at the other,
twist rate over the middle third, rotation weighted by wall area over skin and webs (the solid's read), and by the skin alone. States base (against solid B, soft filler) and glue (against solid C).
Already seen: tapered blade against solid -1 to -3 % at 58.5 to 93.6 m and -23 % at 105.3 m; N20 and N30 alike.
Prediction: the prismatic shell is within 5 % of the solid at all four stations, 105.3 m included. Then the element and the laminates are right there, and the 21 to 23 % belong to the real tapered end (geometry change along the span, end of the webs, read of a deforming ring).
If the prismatic shell is also about 20 % low at 105.3 m, the cause is in the section itself (thin trailing panels, laminate data, mid-surface position) and must be found there. A value counts if N20 and N30 agree within 1 %.

## Added after the first N20 runs (free end, torque spread over all end nodes)
At 105.3 m the three reads disagree (skin 1.17e7, wall area 1.38e7, webs 1.81e7), so the segment is not in uniform torsion there; elsewhere they agree within 1 to 10 %. The solid has a RIGID end, the shell run did not. Changed: rigid end as in the solid, and a value that needs no read,
GJ_end = (L2 - L1) / (rotation of the rigid end at L2 minus at L1) for unit torque, L1 = 8 and L2 = 16 chords. The prediction above is kept and is judged on the rigid-end runs.
