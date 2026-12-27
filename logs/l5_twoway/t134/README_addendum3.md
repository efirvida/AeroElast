# T134 addendum 3 (POST HOC to U2's tables; written before the number it concerns; no job)

U2 found the trailing-edge panel moving 10 - 250 mm relative to the rigid box outboard of 0.7 R. One post-processing step is added to
say WHICH LOAD COMPONENT moves it: the same cut and the same box-only rigid fit applied to T133's stored static fields per component
(`$SCRATCH/l5_twoway/t133/n*/u_fields.npz`: F flap force, E edge force, M pitching moment, A, R, C centrifugal, total), at every U2
station: the in-plane displacement relative to the rigid box at TE, at the cut point of largest relative displacement (with its
chordwise position and side), and the rotations rigid-box / affine-all-skin per component. Superposition is checked (components sum to
the total to round-off). Expectation written now: M (the couple, which the projector puts on the skin as nodal force pairs) and F
carry it; C and E are small (< 10 % of the total at 0.9 R). No statement of the pre-set changes; this is labelled post hoc.
