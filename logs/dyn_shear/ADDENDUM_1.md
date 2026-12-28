# Addendum 1 to PRESET.md (2026-12-28, before any shear result of either code was read)

S3 / S4 tip rows: the coupled run records the tip every window at one skin node only, the one nearest (0, 0, 117) in the coned mesh:
(0.0859, -11.941, 114.814), i.e. span coordinate 115.36 m in blade axes, not 117. OpenFAST is therefore read at 115.36 m (interpolated between the
BeamDyn output nodes), not at 117. A skin node also carries section rotation x its offset from the reference axis; its chordwise offset is about
0.1 m, so 1 deg of twist oscillation would move the flap reading by about 2 mm.
S4 twist: read from the 2 s snapshots only if they resolve the 1P (4 per revolution do); otherwise not reported.
Already seen when this was written (uniform runs of L5, not a compared quantity): X_1 of N20 and N30 agree within 0.3 %.
