# Addendum 3 (2026-12-30), written before any state beyond buckling exists

Why: the undamped march stops at 7-8 % of the load because the outer trailing panels buckle (`buckling_n20.json`, `buckling_plate_check.txt`). Published shell analyses of
blades pass this point with artificial volume damping (Toledo de Almeida 2023) or implicit dynamics (Haselbach, cited by Lachance-Barrett 2016).

Method: every element resists its change of local deformation since the last step with `eta` times its own stiffness (`CorotationalShell.hold`, `settle`).
The viscosity only chooses the path. It is ZERO in every state that is read. Checked on a square plate at 1.5 times its critical shortening: amplitude 0.990 of the
one-term von Karman solution, the same from a nearly flat and from a far start (`tools/tests/test_corotational_shell.py`).
The tangent was also completed (moment correction and change of the frame fit; now 1e-6 against differences). Forces, so equilibria, are unchanged by this.

Rule (G1-G4 and the verdict of PRESET_shell.md unchanged), with two additions:
G5 stability: a state is used only if its undamped tangent has no negative eigenvalue (matrix inertia). The count must be 0 at rest and above 0 at the saved N20 state 0.0797.
G6 path: beyond buckling the branch may depend on the path. The N20 march is repeated with half the load step; the changes under E at 0.6 and 0.8 R must agree within
10 % of the linear value. If they do not, the scatter is reported as the uncertainty and the verdict must hold for all branches.
States read: load 0.0625, 0.15, 0.30, 0.50, 0.75, 1.00. Beam at the same fractions (0.0625, 0.15, 0.30 to be run).
What this does not cover: material damage, contact between panels, inertia; the load keeps its direction and stays on the spar caps.
