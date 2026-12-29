# 4. Rigid-rotor aerodynamics

**Question.** With rigid blades, does the BEM model give the same rotor loads as OpenFAST?

The structure is absent here, so any difference is aerodynamic. The BEM solver is CCBlade with the geometry, airfoil and load
handling of this project around it. The reference is AeroDyn, the aerodynamic module of OpenFAST, which is a separate
implementation.

## Configuration

| | |
|---|---|
| Rotor | IEA 15 MW, three blades, tip radius 120.97 m |
| Geometry and airfoils | the released AeroDyn files, the *same* tables on both sides, 50 stations |
| Rotor attitude | shaft tilt -6 deg, precone -4 deg, blade prebend included |
| Airfoil tables | interpolated through every point (`polar_interp="spline"`) |
| Air | density 1.225 kg/m3 |
| AeroDyn settings | OpenFAST 5.0.0, quasi-steady BEM; unsteady airfoil model, dynamic inflow and tower influence off |

The AeroDyn effects switched off are ones the BEM model here does not have. This chapter therefore says nothing about unsteady
aerodynamics or the tower.

## Thrust and torque

The tolerance is 1.5 %, tighter than the general 5 %, since both codes receive identical inputs.

<!-- table: aero_rotor_summary -->

| Set | Points | Worst thrust error, % | Worst torque error, % | Tolerance, % | Result |
|---|---:|---:|---:|---:|---|
| uniform wind, zero pitch | 3.00 | -0.68 | -0.73 | 1.5 | pass |
| operating schedule | 6.00 | 1.23 | -0.91 | 1.5 | pass |
| yaw 10 deg / shear 0.2 | 2.00 | -0.79 | -0.65 | 1.5 | pass |
| airfoil tables of the windIO file | 3.00 | 0.31 | -0.99 | 3.0 | pass |

<!-- end table -->

![Thrust and torque over the operating range](figures/aero_rotor.png)

Every point passes, from 5 to 15.5 m/s, with and without blade pitch, in yawed flow and in wind shear. The largest error is 1.23 %, on
the thrust at 15.47 m/s. Plotted against pitch, the errors show a trend:

![Errors against blade pitch, and the offset from WISDEM](figures/aero_pitch.png)

The thrust error rises from about -0.5 % at zero pitch to +1.2 % at 12 degrees. The cause is known in part. AeroDyn includes a
small extra twist that appears when a prebent blade is pitched, and this code does not. Adding it by hand lowered the error at 12 degrees
from 1.2 % to 0.8 %. At high pitch the thrust is also very sensitive: a tenth of a degree changes it by nearly 2 %. **The error can be
expected to grow beyond 1.5 % at pitch angles above those tested.**

<!-- table: aero_rotor -->

| Wind, m/s | Rotor speed, rpm | Pitch, deg | Shear exponent | Yaw, deg | Thrust, MN | AeroDyn | Error, % | Torque, MN m | AeroDyn | Error, % | Tolerance, % | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 8.0 | 7.56 | 0.0 | 0.0 | 0.0 | 1.7487 | 1.7607 | -0.68 | 7.184 | 7.236 | -0.73 | 1.5 | pass |
| 9.0 | 7.56 | 0.0 | 0.0 | 0.0 | 2.0254 | 2.0378 | -0.61 | 11.44 | 11.495 | -0.48 | 1.5 | pass |
| 12.0 | 7.56 | 0.0 | 0.0 | 0.0 | 2.8229 | 2.8365 | -0.48 | 28.307 | 28.386 | -0.28 | 1.5 | pass |
| 5.006 | 5.0 | 2.893 | 0.0 | 0.0 | 0.5564 | 0.5585 | -0.38 | 2.896 | 2.923 | -0.91 | 1.5 | pass |
| 7.159 | 5.1 | 0.0 | 0.0 | 0.0 | 1.127 | 1.1329 | -0.52 | 9.153 | 9.183 | -0.32 | 1.5 | pass |
| 9.027 | 6.43 | 0.0 | 0.0 | 0.0 | 1.7917 | 1.8011 | -0.52 | 14.555 | 14.602 | -0.32 | 1.5 | pass |
| 10.659 | 7.518 | 0.0 | 0.0 | 0.0 | 2.4767 | 2.4895 | -0.52 | 20.491 | 20.555 | -0.31 | 1.5 | pass |
| 12.259 | 7.518 | 6.76 | 0.0 | 0.0 | 1.6496 | 1.647 | 0.16 | 20.312 | 20.373 | -0.30 | 1.5 | pass |
| 15.471 | 7.518 | 12.19 | 0.0 | 0.0 | 1.2276 | 1.2126 | 1.23 | 20.269 | 20.222 | 0.23 | 1.5 | pass |
| 9.0 | 7.56 | 0.0 | 0.0 | 10.0 | 1.9864 | 1.9996 | -0.66 | 10.809 | 10.879 | -0.65 | 1.5 | pass |
| 9.0 | 7.56 | 0.0 | 0.2 | 0.0 | 2.0017 | 2.0177 | -0.79 | 11.275 | 11.303 | -0.25 | 1.5 | pass |

<!-- end table -->

The last row of the first table uses the airfoil tables of the windIO blade file instead of the AeroDyn ones. It measures how much
the choice of tables matters, about 1 %, and has a wider tolerance of 3 %.

## Loads along the blade

Rotor totals can hide errors that cancel along the span, so the angle of attack and normal force are also compared by station,
from 15 % to 98.5 % of the radius. The ends are left out because the two codes treat them differently.

<!-- table: aero_span_summary -->

| Wind, m/s | Largest angle difference, deg | Mean force difference, % | Largest force difference, % | at radius, m |
|---|---:|---:|---:|---:|
| 8.0 | 0.027 | 0.09 | 0.33 | 30.235 |
| 9.0 | 0.028 | 0.08 | 0.27 | 30.235 |
| 12.0 | 0.039 | 0.05 | 0.11 | 30.235 |

<!-- end table -->

![Angle of attack and normal force along the blade](figures/aero_span.png)

The two codes agree within 0.04 degrees and 0.4 % at every station, including the inner blade at 12 m/s, where the angle reaches
20 degrees and the airfoil is close to stall.

This needs care with definitions. Both sides are averaged over a revolution, since the tilted shaft makes the angle vary, and the force is
taken normal to the *chord* on both sides. The automated test does neither: it reads one blade position, and compares a force normal to the
rotor plane with one normal to the chord. It therefore reports larger differences, up to 0.95 degrees and 1.7 % on average, which come from
the comparison and not from the solver.

**Why the totals differ more than the sections.** The section forces agree within 0.4 %, yet the total thrust is 0.5 % to 0.7 % lower at zero pitch. The cause is how the
forces are added up at the tip. CCBlade sets the load to zero at the tip radius. The released files have a station exactly there, 2.4 m from the
previous one, so CCBlade moves it inward to the middle of that interval, and the part of the load beyond it is partly lost. When the same section forces are added
over the full interval, the difference changes sign and drops below 0.2 % in thrust and 0.3 % in torque:

<!-- table: aero_tip_rule -->

| Wind, m/s | Thrust error, % | with the full last interval, % | Torque error, % | with the full last interval, % |
|---|---:|---:|---:|---:|
| 8.0 | -0.68 | +0.11 | -0.72 | -0.09 |
| 9.0 | -0.61 | +0.13 | -0.48 | +0.10 |
| 12.0 | -0.48 | +0.18 | -0.28 | +0.26 |

<!-- end table -->

This is a property of the *station layout*, not of the aerodynamics. The coupled runs use other stations, 0.6 m apart at the tip with the last one inside the tip radius. There, with rigid blades
in uniform wind at rated speed, the thrust of one blade adds up to within 0.3 % of AeroDyn. If you supply your own stations, keep them close together near the tip.

## Beyond stall

Airfoil tables are extended to large angles with the Viterna method.

<!-- table: aero_post_stall -->

| Quantity | Against | Largest difference | Unit | Tolerance | Result |
|---|---:|---:|---:|---:|---|
| Cl | official airfoil table | 0.23 | % | 1.0 | pass |
| Cd | official airfoil table | 0.13 | % | 1.0 | pass |
| CL | AeroDyn Theory Manual | 0 | - | 1e-10 | pass |
| CD | AeroDyn Theory Manual | 0 | - | 1e-10 | pass |
| CL at 90 deg | AeroDyn Theory Manual | 8.7e-17 | - | 1e-10 | pass |
| CD minus Cd_max at 90 deg | AeroDyn Theory Manual | 0 | - | 1e-10 | pass |

<!-- end table -->

The extension itself is right. The optional generator that *predicts* airfoil data with a neural network, for when no table is
available, is not validated: against the released table of one airfoil its lift is off by about 6 % in attached flow and 41 % in deep
stall. Use measured or released tables.

## The table of the definition report

The report that defines the turbine comes with a performance table computed with WISDEM. Ten tests, with fourteen comparisons, check
against it:

<!-- table: aero_vs_wisdem -->

| Wind, m/s | Quantity | This code | WISDEM | Difference, % | Difference with tilt and precone, % |
|---|---:|---:|---:|---:|---:|
| 10.659 | thrust, MN | 2.5038 | 2.457 | 1.90 | -0.13 |
| 10.659 | torque, MN m | 20.433 | 19.91 | 2.63 | -0.08 |
| 5.006 | power coefficient | 0.4301 | 0.4164 | 3.29 | 1.38 |
| 5.006 | thrust coefficient | 0.7975 | 0.7842 | 1.70 | 0.46 |
| 7.159 | power coefficient | 0.4718 | 0.4616 | 2.21 | 0.45 |
| 7.159 | thrust coefficient | 0.7896 | 0.7783 | 1.45 | 0.37 |
| 9.027 | power coefficient | 0.4718 | 0.4616 | 2.21 | 0.45 |
| 9.027 | thrust coefficient | 0.7895 | 0.7783 | 1.44 | 0.36 |
| 10.659 | power coefficient | 0.4717 | 0.4618 | 2.15 | 0.41 |
| 10.659 | thrust coefficient | 0.7826 | 0.7718 | 1.40 | 0.33 |
| 12.259 | power coefficient | 0.3111 | 0.3036 | 2.46 | 0.92 |
| 12.259 | thrust coefficient | 0.3929 | 0.3875 | 1.39 | 0.09 |
| 15.471 | power coefficient | 0.1537 | 0.1511 | 1.70 | -0.34 |
| 15.471 | thrust coefficient | 0.181 | 0.1796 | 0.78 | -1.13 |

<!-- end table -->

The offset is nearly constant, about 1.4 % in thrust and 2.2 % in power, which points to a common cause. The test leaves tilt and precone at
zero. With the values of the real rotor the difference shrinks to 0.5 % or less at most points, and to about 0.1 % for rated thrust and
torque (last column, and right-hand plot above). So the apparent disagreement is a setting of the test. The rest, up to 1.4 %, is at the
lowest wind speed and at high pitch.

This report still does **not count the table as validation**. WISDEM uses CCBlade, the same solver as this code, so the two are not
independent; and the settings behind the published table are not printed with it.

## Conclusion and limits

Given the same inputs, the rigid-rotor loads agree with OpenFAST within 1.3 %. The main limits:

- steady aerodynamics only: no dynamic stall, no dynamic inflow, no tower;
- one rotor was tested;
- precone and tilt must be set. Leaving both at zero on this rotor raises torque by 2.4 % and thrust by 1.4 %.

## Reproduce

```bash
export OPENFAST_BIN=/path/to/openfast                                        # version 5.0.0, with aerodyn_driver beside it
python -m pytest tests/validation/bem/test_bem_openfast_parity.py -s         # AeroDyn, span loads, post-stall
python -m pytest tests/validation/bem/test_bem_polars.py -s                  # Viterna equations
python -m pytest tests/test_iea15mw_v01_rotor_performance.py -s              # WISDEM table
```

Without OpenFAST the comparisons with AeroDyn are skipped, not failed. The rotor loads in this chapter come from a new run made for
this report; it repeats the stored errors within 0.01 percentage points. The set with the windIO airfoil tables moved by up to 0.27
points since it was last recorded, still far inside its tolerance.

## References

- S. A. Ning, *A simple solution method for the blade element momentum equations with guaranteed convergence*, Wind Energy 17,
  1327-1345, 2014. [doi:10.1002/we.1636](https://doi.org/10.1002/we.1636)
- P. J. Moriarty, A. C. Hansen, *AeroDyn Theory Manual*, NREL/TP-500-36881, 2005.
- E. Gaertner et al., NREL/TP-5000-75698, 2020. [doi:10.2172/1603478](https://doi.org/10.2172/1603478)
- OpenFAST, <https://github.com/OpenFAST/openfast>
