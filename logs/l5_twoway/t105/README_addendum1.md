# L5 T105 PRE-SET, ADDENDUM 1 (written 2026-12-22 after the session resumed, BEFORE any tool of this unit existed and before any number; hashed in `addendum1_sha256.txt`; README.md stays as hashed)

## 1. Completeness audit of README.md (hash verified on resume: `sha256sum -c preset_sha256.txt` OK, 17:09:42)

Specified and present: canonical tapered cantilever (section 1) and its untapered twin (section 1, control); M1 shell, M2 CalculiX solid, M3 stepwise-prismatic beam, M4 with the taper correction (section 3, derivation in section 2); numeric predictions (section 4 table, the twin values); the contradicting outcome (BEAM RIGHT) and the decision rule SHELL RIGHT / BEAM RIGHT / NOT DECIDED with tolerances and the control (section 5); convergence rule (section 5). **Missing (implementation parameters that fix the meshes, hence the numbers a verdict is read from): the exact mesh levels A / B / C, the solid solver settings and the loaded-station resolution.** Fixed here, before any model exists. One wording slip of README section 2 (1) (`sigma_i = -E_i a . rel_i M...`) is corrected: the strip force is `N_i = ea_i (rel_i . a)` with `a = B^-1 (0, M)^T` up to the sign of the load case, which does not enter any prediction (only products with the derived shear flows do).

## 2. Mesh levels (root-scale reference; every length scales by s(z) = 1 - z / 40; rows graded uniformly in ln s so that dz is proportional to s and the element aspect ratio is constant along the span: s_j = 0.5^(j / n_z), z_j = 40 (1 - s_j))

| level | n_z rows | shell: elements per wall (top / bottom, LE / TE) | solid: through-thickness elements LE / TE / flanges | solid: interior in-plane size [root units] | solid elements (estimate) |
|---|---|---|---|---|---|
| A | 60 | 10 (c) / 4 (h) | 3 / 2 / 2 | 0.100 | 4.6e3 |
| B | 120 | 20 / 8 | 4 / 2 / 3 | 0.050 | 2.2e4 |
| C | 180 | 30 / 12 | 6 / 3 / 4 | 0.033 | 7.1e4 |

Shell element thickness per row = wall thickness x s(z_mid of the row) (one `ShellProperty` per distinct thickness). The solid: tensor grid of the x-lines `x_L -+ t_L/2, x_R -+ t_R/2` and the y-lines `-+a/2 -+ t_f/2` (walls centred on the mid-line rectangle) with the cells inside the inner rectangle removed, quadratic C3D20R elements, midside nodes by the doubled lattice. Level C of the solid is attempted only if the ccx wall time of B is <= 3 min on the job's cores; otherwise it is reported as NOT RUN and the convergence rule is applied to the A - B sequence (README section 5: the verdict then needs |R_B - R_A| <= 0.03 as well as the 0.08 band, else NOT DECIDED).

## 3. Solver and read settings

* Solid: `*STATIC` default solver, `OMP_NUM_THREADS` = `CCX_NPROC_EQUATION_SOLVER` = the job's tasks; root nodes (z = 0) fixed in u_x, u_y, u_z; tip nodes (z = L) in `*RIGID BODY` with reference node R at (0, 0, L) and rotation node ROT; the force F at (p, 0, L) is applied as the equivalent wrench: F on R (dofs 1 - 3) and the moment `(p, 0, 0) x (0, F, 0)` plus the load case's moment on ROT (its dofs 1 - 3 are the rotation components); the convention is tested on a prismatic bar before use. FRD output `*NODE FILE, U`.
* Rotation read, both models: `w_z` of the rigid-slab fit of all nodes of each cross-section plane (rows; for the solid the corner and the in-plane midside nodes of the plane), linear interpolation to the window ends (`dphi_W`), F = 1e4 N, M = 1e4 N m (frd carries 5 significant digits; the stated worst noise of `dphi_W` is 3e-7 rad against signals of 4e-6 rad (slope over p = +-0.1 m, window a) and 1.9e-5 rad (moment, window a), i.e. <= 8 % of the smallest quantity read; if the observed twin residual exceeds it the control (ii) / (iii) of the README fails by its own rule).
* `p0_W` from the three force positions by the straight-line fit (T100 `fit_sweep` on `dphi_W` versus p); the twin windows use the same z ranges.
* M3 / M4 values are those of README section 4 (recomputed by the tool and required to agree to 1e-3 relative: a test).
