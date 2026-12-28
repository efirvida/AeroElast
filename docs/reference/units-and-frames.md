# Units, axes and signs

The code does not convert units. Give everything in **SI**: m, kg, s, N, Pa. Angles are in degrees where a table of the
[configuration reference](configuration.md) says deg, and in radians elsewhere.

| Quantity | Unit | Axis or reference | Positive |
|---|---|---|---|
| Span | m | mesh $z$; the blade root is at $z=0$ | root to tip |
| Hub centre | m | $(0, 0, -R_{hub})$ in the mesh | |
| Rotor axis, flapwise motion | m | mesh $y$ | downwind |
| Tangential, edgewise motion | m | mesh $x$ | towards the leading edge |
| Rotor speed `solver.rotor.omega`, `bem.omega` | **rad/s** | about $+y$ | carries the leading edge forward |
| Rotor speed for `BEMStandalone` and for `BEMSolver` in Python | **rpm** | | |
| Rotor angle `Theta` | rad | about $+y$ | with the rotation |
| Azimuth of the blade | deg | 0 = blade up | with the rotation |
| Precone | deg | | **negative = tip upwind** |
| Tilt | deg | | **negative = rotor facing up** (upwind machine) |
| Pitch, twist of the BEM | deg | | reduces the angle of attack |
| Elastic section rotation | rad | about $+z$ | nose-up, increases the angle of attack |
| Gravity `solver.rotor.gravity` | m/s² | **fixed** axes, $z$ up | |
| Body force of a static case | m/s² | mesh axes | multiplied by the density |
| `Force`, `Displacement`, `Velocity` in preCICE | N per node, m, m/s | **fixed** axes; without the rigid rotation | |
| Displacement in `bem_report.csv`, in `bem_fsi_results/*/fields.vtu` | m | **rotating** axes | |
| Displacement, velocity and acceleration in `results/*/fields.vtu` and `structural_report.csv` | m, m/s, m/s² | **rotating** axes | |
| Forces `F_AERO`, `F_INERTIAL`, `F_GRAVITY`, `F_TOTAL` in `results/*/fields.vtu` | N per node | **fixed** axes | |
| Displacement in the preCICE watch-point file | m | **fixed** axes | |
| Normal load `Np`, tangential load `Tp` | N/m | local blade axis | downwind; sense of rotation |
| Pitching moment `Mp` | N m/m | aerodynamic centre | nose-up |
| Stress | Pa | local axes of the element | |
| Torque, power of the rotor | N m, W | rotor axis | positive when the wind drives the rotor |

At angle zero the fixed and the rotating axes coincide. In a coupled run compare displacements from the two reports, which are in
rotating axes, and not from the watch-point file.

The two files of a coupled case must agree on `precone`, `hub_radius`, `cone_structure`, the rotor axis and the mesh. The reasons and the
equations are in the [theory chapters](../theory/README.md#frames).

**Common surprises**

- `solver.rotor.rotation_axis` defaults to $x$. A blade mesh needs $y$: always write it.
- Gravity is on by default, and so is wind shear (`bem.shear_exp: 0.2`).
- An aerodynamics file takes rad/s, `BEMStandalone` rpm.
- The axial tip displacement of the linear shell can be positive (outward) while the blade bends. A nonlinear beam gives a
  negative one; see [Known limits](../theory/limits.md#1-no-geometric-nonlinearity).
