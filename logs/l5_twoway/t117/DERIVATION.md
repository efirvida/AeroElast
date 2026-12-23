# T117 derivation: the inertial gravity vector of a rotor with shaft tilt -6 deg, for `solver.rotor.gravity` (S20)

Written 2026-12-23. Tags: **DERIVED** = follows from code or text read in this unit (cited `path:line`) or from arithmetic shown here; **ASSUMED** = not shown, with what would show it.
Result: **no change under `src/` or `crates/` is needed** (verified, section 1). The tilted vector goes into the case YAML; `tools/l5tw_t117_gravity.py` computes it.

## 0. Result

For the L5 solid (`rotation_axis [0, 1, 0]`, blade along +Z at theta = 0) and the deck tilt **-6 deg** (negative = nose up = rotor axis pointing upward into the wind):

```
gravity: [0.0, 1.0254242246556806, -9.756259793562762]        # = -9.81 * (cos(-6 deg) * Z + sin(-6 deg) * Y);  |g| = 9.81
```

* lateral axis = **+X** (= rotation_axis x blade-up = Y x Z), the tilt rotates the world about it; the component along X is **0**;
* the world's gravity seen by the solid is the vector `-9.81 * Z` rotated by **R_x(+6 deg)** (right-handed about +X) = `R_x(-tilt_deck)`: the shaft (+Y, downwind) end of the rotor points DOWN by 6 deg;
* component along the shaft axis (+Y): **+g sin 6 deg = +1.02542 m/s^2** (downwind), steady in the rotating frame;
* in-plane component (the blade-up direction, Z at theta = 0): **-g cos 6 deg = -9.75626 m/s^2**; in the rotating frame it is `g cos 6 * (sin theta, 0, -cos theta)` in (X, Z): constant magnitude, one cycle per revolution (the T32 untilted vector rotates the same way with the factor 1).
* at tilt 0 the formula returns `[0.0, 0.0, -9.81]` bit for bit (T32's vector; test `test_tilt_zero_is_the_t32_vector_bit_for_bit`).

## 1. The code needs no change (DERIVED, read in this unit)

| fact | where |
|---|---|
| `solver.rotor.gravity` is a 3-vector in the inertial (global) frame, default `[0, 0, -9.81]`, any direction | `src/aeroelast/core/config.py:449`, `src/aeroelast/solvers/fsi/rotor.py:213, 517-518` |
| Rust rotates it with the azimuth about `rotation_axis`: `g_rot = R^T(theta_target) g` and applies `m_i g_rot` per node | `crates/aeroelast-solvers/src/petsc/fsi/rotor_physics.rs:143-150` (`gravity_to_rotating`), `rotor_fsi.rs:1023-1027`; `R = I + sin(theta) K + (1 - cos(theta)) K^2` (Rodrigues, right-handed about the axis) `rotor_physics.rs:84-98`; Python twin `src/aeroelast/solvers/fsi/corotational.py:125-148` (`to_rotating`) |
| the Python callback uses the same vector for the output torques (`gravity_local = to_rotating(self._gravity, theta)`) | `rotor.py:2203-2206` |
| a shaft tilt is a FIXED rotation of g about the lateral axis, so it is representable in the constant vector; no tilt concept exists on the solid side | the L5 solid yaml has `rotation_axis`, `rotation_center`, `gravity` only (`cases/l5_twoway_rated/t107_n20/solid.yaml:36-38`) |
| the gravity force is a right-hand-side load; the cached KSP / constant `K_eff` is untouched | T32 README item 2 |

## 2. Frames (every step tagged)

1. **DERIVED**: the mesh frame has the blade span along **+z**, the rotor axis **downwind = +y**, the windIO prebend on -y (upwind); an upwind precone `c < 0` carries the tip to -y (`R = R_x(-c)`, `R z = (0, sin c, cos c)`). `src/aeroelast/core/mesh/cone.py:8-12, 22-37`; sign fixed by tests (`tests/software/test_cone_mesh.py`, cited there).
2. **DERIVED**: the solid rotates about `rotation_axis = +Y` right-handed, theta increasing for positive omega: `R_y(theta) z = (sin theta, 0, cos theta)`: the blade moves toward **+X** (the leading edge; `tests/validation/blade/test_blade_rated_twist.py:14-15`, T32 README item 3). With `g = [0, 0, -9.81]` the blade is vertical-up at theta = 0 (gravity toward the root), horizontal at 90 deg, down at 180 deg (T32 README item 3, numerically checked there with `to_rotating`; re-checked by `test_rotating_frame_has_steady_shaft_component_and_1p_inplane_component`).
3. **DERIVED**: +X is therefore the lateral horizontal axis: X x Y = Z with Y downwind and Z up, so X is to the right when looking downwind, and a clockwise rotor (seen from upwind) has its top blade moving toward +X. Tilt does not rotate about any other axis (no yaw).
4. **DERIVED**: deck tilt sign: negative = rotor axis / nose UP (the rotor tilted back): OpenFAST `ShftTilt`, `bem.tilt` deck convention (`docs/formulations/teoria_formulacion_fsi_rotor.md:148-152`; `solvers/bem/engine.py:237-238, 278`; the engine hands CCBlade `-tilt`, `engine.py:356`, whose own `tilt > 0` is rotor up, `bem.f90:252`). Proved for OpenFAST by Step A's parked check `chk_tilt`: tilt -6 gives a DOWNWIND tip displacement `u_x = +0.1628 m` in the root frame (closed form +0.156 m), `logs/l5_twoway/trigaux/STEP_A_RESULT.md` section 4. A nose-up rotor has its downwind shaft end lower: the world's up has a NEGATIVE component along +Y.
5. **DERIVED** (steps 1-4): in the solid frame, world-up `= cos(t) Z + sin(t) Y` with `t` the deck tilt (t = -6 deg: `(0, -sin 6, cos 6)`), so `g_inertial = -g (cos t Z + sin t Y)`. Written for general axis `a` and blade-up `u`: `-g (cos t u + sin t a)`; this equals `R_x(-t) (0, 0, -g)` for the L5 axes (check: `R_x(a) z = (0, -sin a, cos a)`, with a = -t = +6 deg gives `(0, -sin 6, cos 6)` times `-g`).
6. **DERIVED**: shaft component `g . a = -g sin t = +g sin 6 deg = +1.0254`; it is the only component along the axis, so `R^T(theta)` (a rotation about the axis) leaves it unchanged: steady in the rotating frame. In-plane magnitude `g cos 6 deg = 9.7563`, rotating by `-theta` in the blade frame: one cycle per revolution (1P). Tests: `tools/tests/test_l5tw_t117_gravity.py` (26), through `CoordinateTransforms.to_rotating`.
7. **DERIVED, shown by a closed form**: a clamped steel strip (span Z, normal Y, nu = 0), loaded by the package's own node masses times `R^T(theta) g` and solved by the package's own `StaticLinearSolver`: tip deflection along +Y = `rho g sin 6 L^4 / (8 E I/(b h))` to **1e-6 relative** (`logs/l5_twoway/t117/strip_measured.out`: 5.713082e-02 m against the beam's 5.713078e-02 m), the same at every azimuth (steady), and the in-plane component bends it along +X at 90 deg and -X at 270 deg (1P). This exercises the Python twin of the Rust path and the vector, not the Rust loop itself (no preCICE on the login node): see section 4.
8. **ASSUMED (phase only)**: CCBlade's azimuth 0 is the blade pointing up and `azimuth = bem.azimuth + degrees(theta)` (`fsi_participant.py:894-902`; `tests/validation/rotor/test_bem_theta_from_structure.py:9-18` states the same from `bem.f90 windComponents`; not re-read in the Fortran source here), so the solid's theta = 0 blade-up (step 2) and the BEM's azimuth 0 coincide and the gravity 1P and the tilt-driven aerodynamic 1P have the right relative phase. A wrong origin would change the PHASE of the 1P gravity content against the aerodynamic 1P, not the revolution mean to first order. Would show it: a one-azimuth parked check, or the 1P phase of tip flap / torque in the run against OpenFAST's (not part of Step B's rows).
9. **ASSUMED**: magnitude 9.81 m/s^2 (the T32 value) against OpenFAST's 9.80665 (Step A): 0.03 %, below any band here; not bracketed.
10. **ASSUMED**: the precone of the coned mesh (`cone_structure: true`, rotation about the hub) does not enter the vector: the cone is a rigid rotation of the mesh coordinates about X, applied after generation (`cone.py:99-112`); the vector is an inertial-frame quantity and `rotation_axis` stays +Y. Coned blade, tilted shaft: gravity's shaft component then loads the flap direction at the cone angle's cosine (flap normal `(0, cos 4, sin 4)`); the model does this by construction (force on the nodes, in the mesh frame).
11. **ASSUMED**: the rotor's `moment_of_inertia`, omega mode (`constant`, prescribed 6.45 rpm) make the gravity torque a reported quantity only (T32 README item 2: `update_from_torque` does not move omega at constant omega).

## 3. What would REFUTE the sign (stated before any number of ours at the Trigaux point)

The shaft component of the vector is the only new load. Its sign is wrong if any of these holds:
* **Parked, steady (the decisive one).** A gravity-only, parked, theta = 0 solve of the coned shell blade (`tests/validation/blade/v2/test_v2_iea15mw_v03_static_gravity.py` machinery) with this vector gives a tip flap along **-Y**, i.e. UPWIND, while OpenFAST's parked check `chk_tilt` (tilt -6, no cone, azimuth 0, gravity 9.80665, deck blade) gives `u_x = +0.1628 m` downwind (`STEP_A_RESULT.md` section 4; closed-form beam +0.156 m) and its cone check `chk_cone` (-0.234 m, against `x_r`). Expected magnitude on our shell blade: the same sign and order, +0.1 to +0.4 m (blade mass and EI differ from the deck table; the 0R table moves the flap by -0.75 m at 11.9 m, Step A bracket). **Not done in this unit** (a parked N20 shell solve is a compute-node job; it is listed as a read-time item in the pre-set, `STEP_B_PRESET.md`); what IS done here is the beam-level check of step 7.
* **In the coupled run (weak).** The size of the effect on the Step B rows is `2 * 0.16 m = 0.33 m` of tip flap at most if the sign were reversed (2.8 % of 11.76 m, 0.55 of the 5 % band 0.588 m): the TG rows cannot refute the sign, which is why the parked check is the refuter. The gravity torque `tau_grav` of `rotor_performance.csv` (`Gravity Torque [Nm]`, rotor_fsi.rs:1233 log line) carries the in-plane component only (a force along the axis has no moment about it): it tests the cos 6 factor and the phase (step 8), not the shaft sign.
* **Sign of the in-plane phase.** `tau_grav(theta)` at the first windows must have the sign and size of `m r_cg g cos 6 sin(theta)` of T32's untilted case times 0.9945 (T32 log: `tau_grav` grows from the first windows).

## 4. Not shown

The Rust loop itself with this vector (no test covers rotating gravity: T32 README item 4; the smoke of T118 shows only that it runs and that `tau_grav` is finite); the sign on the real shell blade (the parked check above); the phase origin (step 8); the magnitude difference to OpenFAST (step 9); gravity's effect on `K_G` (omitted by the key `kg_use_deformed_coords false`, T32 README item 5, size not measured).
