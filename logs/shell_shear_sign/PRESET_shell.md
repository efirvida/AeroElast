# Does our shell flip the twist under edge load when the geometry is nonlinear? (written 2026-12-30 before any shell run)

Model: production blade shell, corrected mesher, N20 and N30, root clamped, PARKED, dead load. Mean load: the coupled mean of cut_n20 / cut_n30 (`l5_twoway/t133/*/loads.npz`),
the one of the beam study. Each ring's force and moment is applied to its nodes on the spar caps between the webs (statically equivalent), so that no
load falls on the trailing panels; rings without webs hand their load to the last webbed ring.
Method: `K_T(u0) du = df` at the equilibrium u0 of every load fraction reached, df = 0.115 F, 0.245 E, 0.023 M; the same with K_T(0) is the linear value.
Read: rigid rotation of the web nodes of the ring (best fit), same angle definition as the beam (RDzr). Not the skin.
Increments are obtained at each load fraction, so a run that stops early still gives a trend, compared with the beam at the SAME fraction.

Gates (a failed gate stops the verdict):
G1 K_T(0) is the linear stiffness: increments equal within 1e-6 relative.
G2 cap loading against production loading, linear, box twist under E at 0.6 and 0.8 R: within 10 %.
G3 equilibrium: residual <= 1e-6 of the applied load at every state used.
G4 N20 against N30: same sign and within 10 % of the linear value, at the same load fraction.

Verdict on the change (nonlinear - linear) under E at 0.6 and 0.8 R, against the beam at the same fraction (at full load -0.127 / -0.192 deg):
* same sign and 0.75 - 1.25 of the beam's at both: our shell carries the mechanism; the shear sign error is our LINEAR use of it.
* wrong sign, or below 0.25 of the beam's at either: nonlinearity does not explain the sign in our model; the search reopens.
* otherwise: partial, reported as such.
Expectation: first case. The linear values of shell and beam need not agree (taper term, L61); they are reported.
Trailing panels may buckle by bending of the blade; if the march stops, the place and load fraction are reported, nothing is stiffened under this rule.
