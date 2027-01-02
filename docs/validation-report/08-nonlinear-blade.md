# 8. The blade at large deflection

**Question.** The coupled solver treats the blade as linear. At the rated point the tip moves about 14 m. What does the same shell model give when the
equilibrium is written on the deformed blade?

**Answer in short.** The shell then twists as a nonlinear beam does, in the two respects in which our linear results are wrong:

- **Under a change of the edgewise load** the linear shell turns nose-up and the nonlinear shell, at 75 % of the rated load and above, nose-down, at 0.6 R and 0.8 R. This is the error behind [chapter 7](07-wind-shear.md).
- **Under the mean load** the nonlinear shell turns further nose-down than the linear one. This is part of the missing twist of [chapter 6](06-coupled-rotor.md#why-our-blade-twists-less).

Both hold on two meshes up to 75 % of the load, and on the coarser one at full load. Where shell and beam still differ in size, [we found the causes](#why-shell-and-beam-differ-in-size): the skin buckles near the tip and the sections
deform near the root, which a beam cannot do, and the beam reference itself is not fully resolved near the tip. With sections that keep their shape, and a fully resolved beam, the two models agree on N20: from 0.4 R to 0.95 R within 4 % under a change of the
edgewise load, and within 0.03 deg under the mean load.
The calculation is a separate study. **The coupled solver remains linear.**

> This chapter replaces an earlier one, whose calculation stopped at a local snap of the skin at 4.9 % of the load. That formulation had an error in its triangular
> element, which produced a false force when it rotated. Its numbers are withdrawn. The error did not affect the linear or the coupled results.

## Configuration

| | |
|---|---|
| Blade | IEA 15 MW, clamped at the root, not rotating |
| Meshes | N20 and N30, those of chapter 6 |
| Element | the linear element of the coupled solver in a frame that turns with each element (corotational): large rotations, small strains |
| Mean load | the mean load of the coupled run of chapter 6 with the whole-skin reading, in steps up to its full value, with fixed direction |
| Where it acts | on the spar caps, with the same force and moment in every section, so that no load falls on the thin trailing panels; the load beyond the end of the webs acts on the last section that has them |
| Change of load | a quarter of the edgewise part of the mean load, the size of its oscillation in wind shear |
| Twist | best-fit rotation of the shear webs |
| Reference | BeamDyn, linear and nonlinear, with the same loads, the blade sections and the numerical settings of chapter 6 |
| Second reference | the same beam integrated directly, without finite elements; [added later](#how-exact-is-the-beam), when the first turned out to be inexact near the tip |
| Accepted state | force imbalance below one millionth of the load, no artificial damping, and **stable** |

The conditions for the edgewise load were written down before the first run: the nonlinear change of the twist at 0.6 R and 0.8 R must have the sign of the beam's and 0.75 to 1.25 of its size, and the two meshes must agree
within 10 % of the linear twist. There was no such rule for the mean load. We looked at it afterwards, so that part is exploratory.

**Checks of the method.** A rigid rotation of up to 2.5 rad gives no force. A cantilever bent far agrees with theory within 0.5 %. A beam twisted by 90 deg agrees with the nonlinear solution of CalculiX within 1.5 %. A plate compressed
to 1.5 times its buckling shortening reaches 99 % of the amplitude of an approximate classical solution.

## The skin buckles early

The unsupported panels near the trailing edge, 2 to 4 mm thick and about 100 m from the root, buckle at 7 % to 8 % of the load. An estimate for flat plates gives 4 % to 10 % between 100 m and 106 m.
Scott et al. (2022) also found very early buckling in a shell model of this blade: at 3 % to 4 % of their own extreme loads, between 103 m and 112 m. They suspect the thin spar caps; in our model the trailing skin moves most. This is a local wave in the
skin; the blade goes on carrying load.

To pass this point the calculation adds an artificial viscosity, which slows the sudden movement of the panel, and then removes it. Published analyses of blade shells use similar devices. The viscosity chooses the way, not the destination: every
state used here is in equilibrium without it. A state also counts as stable only if no small movement would lower its energy. Many equilibria of a buckled skin are not stable, and finding a stable one took most of the computing time.

**Does the result depend on the way?** A buckled skin can have several stable shapes. On N20 we went to each load twice, with steps of different size. At 75 % and 100 % of the load the twist from the edgewise load
agrees within 0.00005 deg up to 0.8 R and 0.00015 deg at 0.9 R.
On N30 we did the same up to 75 % of the load: there the two ways agree within 0.0012 deg for the edgewise load and 0.003 deg for the mean load.

## Twist under a change of the edgewise load

<!-- table: nonlinear_edge_high -->

| Mesh | Load, % of rated | Radius over tip radius | Shell, linear, deg | Shell, nonlinear, deg | Beam, linear, deg | Beam, nonlinear, deg | Change, shell over beam | Same, beam integrated directly |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| N20 | 50 | 0.6 | +0.0742 | +0.0105 | +0.0935 | +0.0284 | 0.98 | 1.02 |
| N20 | 50 | 0.8 | +0.1120 | +0.0264 | +0.1277 | +0.0282 | 0.86 | 0.96 |
| N20 | 50 | 0.9 | +0.1217 | +0.0504 | +0.1350 | +0.0235 | 0.64 | 0.76 |
| N20 | 75 | 0.6 | +0.0742 | -0.0189 | +0.0935 | -0.0037 | 0.96 | 1.00 |
| N20 | 75 | 0.8 | +0.1120 | -0.0116 | +0.1277 | -0.0206 | 0.83 | 0.93 |
| N20 | 75 | 0.9 | +0.1217 | +0.0144 | +0.1350 | -0.0310 | 0.65 | 0.76 |
| N20 | 100 | 0.6 | +0.0742 | -0.0454 | +0.0935 | -0.0335 | 0.94 | 0.98 |
| N20 | 100 | 0.8 | +0.1120 | -0.0363 | +0.1277 | -0.0653 | 0.77 | 0.86 |
| N20 | 100 | 0.9 | +0.1217 | -0.0131 | +0.1350 | -0.0807 | 0.63 | 0.74 |
| N30 | 50 | 0.6 | +0.0740 | +0.0102 | +0.0935 | +0.0284 | 0.98 | 1.02 |
| N30 | 50 | 0.8 | +0.1117 | +0.0267 | +0.1277 | +0.0282 | 0.85 | 0.96 |
| N30 | 50 | 0.9 | +0.1215 | +0.0506 | +0.1350 | +0.0235 | 0.64 | 0.75 |
| N30 | 75 | 0.6 | +0.0740 | -0.0195 | +0.0935 | -0.0037 | 0.96 | 1.00 |
| N30 | 75 | 0.8 | +0.1117 | -0.0068 | +0.1277 | -0.0206 | 0.80 | 0.89 |
| N30 | 75 | 0.9 | +0.1215 | +0.0170 | +0.1350 | -0.0310 | 0.63 | 0.74 |

<!-- end table -->

![Twist from the edgewise load along the span, and the nonlinear change against the load](figures/nonlinear_twist.png)

**The sign changes in the shell as in the beam.** At 0.6 R and 0.8 R the linear shell turns nose-up. At 75 % of the load both meshes turn nose-down. The nonlinear change is 0.96 of the beam's at 0.6 R and 0.80 to 0.83 at 0.8 R; at full load,
on N20, 0.94 and 0.77. The condition fixed beforehand, which uses BeamDyn, is met. Against the beam integrated directly (last column) it is met too, with ratios nearer to one. At these loads the two meshes differ by at most 4.3 % of the linear twist at these stations. At 30 % of the load, soon after the skin has buckled, they differ more: 6 % at 0.8 R and 11 % at 0.9 R.

So the nose-up twist in wind shear comes mostly from using the shell in linear form. The same element and the same blade model give the right sign when the rotations are large.

The twist is less sharply defined at high load: between 0.6 R and 0.9 R up to 22 % of the motion of the webs under the change of load is then a change of shape, not a rotation, against less than 3 % at 6 % of the load.

**At 0.9 R the shell seems to make only two thirds of the change of the beam.** Two things make this look worse than it is. The first is BeamDyn: near the tip it
[overstates the change](#how-exact-is-the-beam), by 18 % at 0.9 R. The second is the way we load the shell. All the load beyond the end of the webs acts on one section, close to 0.95 R, and disturbs the twist around it.
We therefore repeated the last step, from the same equilibrium states, with the change of load spread over the skin as in the coupled solver. The ratios in this table use the beam integrated directly:

<!-- table: nonlinear_spread -->

| Mesh | Load, % of rated | Radius over tip radius | Shell, change on the caps, deg | Shell, change on the skin, deg | Beam, deg | Change of the beam integrated directly, deg | Change, shell over this beam, caps | Same, skin |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| N20 | 75 | 0.6 | -0.0189 | -0.0218 | -0.0037 | -0.0934 | 1.00 | 1.03 |
| N20 | 75 | 0.8 | -0.0116 | -0.0249 | -0.0206 | -0.1328 | 0.93 | 1.02 |
| N20 | 75 | 0.9 | +0.0144 | -0.0143 | -0.0310 | -0.1406 | 0.76 | 0.94 |
| N20 | 100 | 0.6 | -0.0454 | -0.0494 | -0.0335 | -0.1224 | 0.98 | 1.01 |
| N20 | 100 | 0.8 | -0.0363 | -0.0548 | -0.0653 | -0.1733 | 0.86 | 0.95 |
| N20 | 100 | 0.9 | -0.0131 | -0.0509 | -0.0807 | -0.1833 | 0.74 | 0.92 |
| N30 | 75 | 0.6 | -0.0195 | -0.0227 | -0.0037 | -0.0934 | 1.00 | 1.03 |
| N30 | 75 | 0.8 | -0.0068 | -0.0211 | -0.0206 | -0.1328 | 0.89 | 0.99 |
| N30 | 75 | 0.9 | +0.0170 | -0.0130 | -0.0310 | -0.1406 | 0.74 | 0.93 |

<!-- end table -->

With the load spread, the sign also changes at 0.9 R, on both meshes, and the shell makes 0.92 to 1.03 of the change of the beam at all three stations. This second way was added after the first results, so it does not enter the condition above; at 0.6 R and 0.8 R it
would meet it too.

## Twist under the mean load

<!-- table: nonlinear_mean_high -->

| Mesh | Load, % of rated | Radius over tip radius | Shell, linear, deg | Shell, nonlinear, deg | Beam, linear, deg | Beam, nonlinear, deg | Change, shell over beam | Same, beam integrated directly |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| N20 | 75 | 0.6 | -0.35 | -0.47 | -0.53 | -0.69 | 0.72 | 0.71 |
| N20 | 75 | 0.8 | -1.36 | -1.84 | -1.65 | -1.94 | 1.64 | 1.65 |
| N20 | 75 | 0.9 | -2.16 | -3.12 | -2.37 | -2.68 | 3.01 | 3.13 |
| N20 | 100 | 0.6 | -0.47 | -0.66 | -0.71 | -0.96 | 0.76 | 0.75 |
| N20 | 100 | 0.8 | -1.82 | -2.67 | -2.20 | -2.64 | 1.93 | 1.94 |
| N20 | 100 | 0.9 | -2.88 | -4.43 | -3.15 | -3.63 | 3.28 | 3.38 |
| N30 | 75 | 0.6 | -0.36 | -0.47 | -0.53 | -0.69 | 0.74 | 0.73 |
| N30 | 75 | 0.8 | -1.37 | -1.87 | -1.65 | -1.94 | 1.73 | 1.75 |
| N30 | 75 | 0.9 | -2.15 | -3.18 | -2.37 | -2.68 | 3.24 | 3.37 |

<!-- end table -->

![Elastic twist under the mean load against the load](figures/nonlinear_mean.png)

- **At 0.6 R** nonlinearity adds 0.19 deg of nose-down twist in the shell and 0.25 deg in the beam at full load. The shell still ends 0.3 deg short of the beam. That part is there already in the linear models, and chapter 6 attributes it to the
  taper of the blade, which the beam sections leave out.
- **At 0.8 R** the nonlinear shell and the nonlinear beam end at the same value, -2.67 and -2.64 deg. This agreement is a compensation, not evidence that the models are equal there: the linear shell starts 0.4 deg short, and the buckled skin adds about 0.5 deg that the beam does not have. Without buckling the nonlinear change at 0.8 R is -0.38 deg, against
  -0.85 deg as built and -0.44 deg in the beam.
- **At 0.9 R** the shell turns 0.8 deg more than the beam, because its skin has buckled; see below.

## Why shell and beam differ in size

Three things separate them. A shell section can change its shape, by buckling near the tip and without it near the root; a beam section cannot. And the beam reference has a numerical error near the tip. We removed them one at a time. In this section "beam" is the beam integrated directly,
which is free of that error.

**Near the tip the skin buckles.** To test this we repeated the calculation twice. In the first, the skin behind the webs received extra layers that make it too stiff to buckle. They leave the linear twist almost unchanged.
In the second, every section was forced to keep its shape while it moves and turns, and the load acted on the skin. This removes the buckling and every other change of shape. At 0.9 R:

<!-- table: nonlinear_cause -->

| Mesh | Load, % of rated | Mean load: shell as built, deg | Shell that cannot buckle, deg | Sections keep their shape, deg | Beam, deg | Edgewise load, shell over beam: as built | Same, cannot buckle | Same, sections keep their shape |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| N20 | 6.25 | -0.003 | -0.002 | -0.003 | -0.003 | 1.15 | 1.08 | 1.00 |
| N20 | 15 | -0.037 | -0.013 | -0.014 | -0.016 | - | 1.08 | 1.00 |
| N20 | 30 | -0.188 | -0.047 | -0.055 | -0.062 | 0.88 | 1.07 | 0.99 |
| N20 | 50 | -0.506 | -0.119 | -0.141 | -0.157 | 0.92 | 1.06 | 0.98 |
| N20 | 75 | -0.959 | -0.234 | -0.283 | -0.306 | 0.94 | 1.05 | 0.98 |
| N20 | 100 | -1.549 | -0.347 | -0.438 | -0.458 | 0.92 | 1.03 | 0.97 |
| N30 | 6.25 | -0.003 | -0.002 | - | -0.003 | - | 1.08 | - |
| N30 | 15 | -0.046 | -0.013 | - | -0.016 | - | 1.07 | - |
| N30 | 30 | -0.213 | -0.047 | - | -0.062 | - | 1.06 | - |
| N30 | 50 | - | -0.119 | - | -0.157 | 0.92 | 1.05 | - |
| N30 | 75 | -1.033 | -0.234 | - | -0.306 | 0.93 | 1.04 | - |

<!-- end table -->

![Nonlinear change of the twist at 0.9 R with and without buckling](figures/nonlinear_cause.png)

*Mean load (left).* As built, the shell adds more than three times the nonlinear twist of the beam. Without buckling it adds three quarters of it, and with sections that keep their shape 0.96 of it at full load. The excess is the effect of the buckled skin.

*Edgewise load (right).* As built, the shell makes 1.15 times the change of the beam before the skin buckles, and about 0.9 times afterwards. With sections that keep their shape the ratio is 1.00 at the lowest load and 0.97 at the highest. So the sections' change of shape
adds to the twist at first, and the buckling then takes it away again.

**The change of sign does not depend on buckling.** Without buckling, at 75 % of the load, the change of the edgewise load turns the sections by -0.022 deg at 0.6 R, -0.031 deg at 0.8 R and -0.028 deg at 0.9 R. The finer mesh gives the same within 0.0005 deg.

Other authors report the same effect. Calculations of composite wing structures give a torsional stiffness after buckling of 0.35 to 0.72 of the value before (Stammel and Bisagni). Hahn and Haupt find that buckling of the skin of a wing box
couples bending with torsion. For this very blade, Gebauer et al. find the strongest deformation of the sections near 20 % and 80 % of the span, and relate the outer one to the transition to buckling.

**Near the root the sections deform without buckling.** Under the mean load, the shell that cannot buckle differs from the beam already at 0.25 R. With sections that keep their shape this difference is gone:

<!-- table: nonlinear_origin -->

| Mesh | Load, % of rated | Radius over tip radius | Beam, deg | Shell that cannot buckle, deg | Sections keep their shape, load on the caps, deg | Same, load on the skin, deg | Edgewise load, same shell over beam |
|---|---:|---:|---:|---:|---:|---:|---:|
| N20 | 50 | 0.25 | +0.002 | +0.025 | +0.002 | +0.002 | 1.20 |
| N20 | 50 | 0.4 | -0.014 | +0.007 | -0.010 | -0.011 | 1.02 |
| N20 | 50 | 0.6 | -0.079 | -0.053 | -0.068 | -0.070 | 1.00 |
| N20 | 50 | 0.8 | -0.144 | -0.122 | -0.125 | -0.131 | 0.99 |
| N20 | 50 | 0.9 | -0.157 | -0.119 | -0.131 | -0.141 | 0.98 |
| N20 | 100 | 0.25 | +0.008 | +0.097 | +0.010 | +0.009 | 1.19 |
| N20 | 100 | 0.4 | -0.042 | +0.033 | -0.031 | -0.032 | 1.00 |
| N20 | 100 | 0.6 | -0.253 | -0.173 | -0.229 | -0.235 | 0.98 |
| N20 | 100 | 0.8 | -0.439 | -0.376 | -0.398 | -0.423 | 0.98 |
| N20 | 100 | 0.9 | -0.458 | -0.347 | -0.383 | -0.438 | 0.97 |
| N30 | 50 | 0.25 | +0.002 | +0.025 | +0.002 | - | - |
| N30 | 50 | 0.4 | -0.014 | +0.007 | -0.011 | - | - |
| N30 | 50 | 0.6 | -0.079 | -0.053 | -0.068 | - | - |
| N30 | 50 | 0.8 | -0.144 | -0.122 | -0.124 | - | - |
| N30 | 50 | 0.9 | -0.157 | -0.119 | -0.130 | - | - |

<!-- end table -->

- **At 0.25 R** the shell that cannot buckle is 0.09 deg above the beam at full load. With sections that keep their shape the difference is 0.002 deg. So it comes from the sections near the root, where the round root becomes an airfoil and the sections change shape;
  [chapter 6](06-coupled-rotor.md#section-twist) shows the same under linear theory. The sections outboard are carried along, so the offset persists there.
- **At 0.8 R and 0.9 R** it matters where the load acts. With the load on the caps, and all the load beyond the webs on one section, the shell still lacks 0.04 and 0.08 deg at full load. With the load on the skin 0.02 deg are left.
- **The last 0.02 deg under the mean load** are consistent with the slightly different deflected shape of the two models, but this is an estimate and not a proof. The nonlinear twist is the moment of the loads about the bent axis. Computed from the linear deflection of each model, with one torsional stiffness for both and no fitted value, the shell should add 0.86 to
  0.90 of the twist of the beam between 0.6 R and 0.9 R when the load is small. It adds 0.85 to 0.88. The estimate is not exact: under the edgewise load it gives 1.07 to 1.09, where the calculation gives 1.00 to 1.02.
- **Under the edgewise load** (last column) nothing is left to explain from 0.4 R outwards. The ratio of 1.2 at 0.25 R is a difference of 0.001 deg.

On N30 this calculation was run with the load on the caps only. It reaches the full load and stays stable. From 0.2 R to 0.95 R the nonlinear part of the mean twist differs from that of N20 by at most 0.005 deg (the largest value of that part is 0.40 deg), and the change under the edgewise load by less than 3 % from 0.4 R outwards. The calculation with the load on the skin exists for N20 only.

### How exact is the beam?

BeamDyn describes the whole blade with one polynomial. The reference model of this turbine uses order 10. Near the tip the blade becomes very flexible in torsion within a few metres, and a polynomial of that order cannot follow it. We raised the order, with more integration points, and also
solved the same beam in another way. A cantilever under given loads can be integrated from the root, without finite elements. That calculation uses the same sections, loads and large rotations, but no polynomial. Full mean load, and its edgewise part changed by a quarter:

<!-- table: beam_resolution -->

| Beam | Linear twist, mean load, 0.6 R, deg | 0.8 R | 0.9 R | Nonlinear change, mean load, 0.6 R, deg | 0.8 R | 0.9 R | Nonlinear change, edgewise load, 0.6 R, deg | 0.8 R | 0.9 R |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BeamDyn, order 10, as in the reference | -0.71 | -2.19 | -3.15 | -0.255 | -0.448 | -0.481 | -0.1270 | -0.1930 | -0.2156 |
| BeamDyn, order 14 | -0.71 | -2.20 | -3.12 | -0.251 | -0.435 | -0.454 | -0.1260 | -0.1857 | -0.2033 |
| BeamDyn, order 18 | -0.71 | -2.18 | -3.09 | -0.254 | -0.437 | -0.453 | -0.1249 | -0.1814 | -0.1959 |
| BeamDyn, order 24 | -0.71 | -2.17 | -3.07 | -0.252 | -0.433 | -0.452 | -0.1235 | -0.1758 | -0.1870 |
| integrated directly | -0.71 | -2.17 | -3.07 | -0.253 | -0.439 | -0.458 | -0.1224 | -0.1733 | -0.1833 |

<!-- end table -->

As the order rises, BeamDyn moves towards the beam integrated directly. At order 24 the two agree within 0.01 deg in every column. At order 10, the change under the edgewise load is too large by 4 % at 0.6 R, 11 % at 0.8 R and 18 % at 0.9 R. At 0.9 R the twist under the full mean load is too
large by 0.1 deg of 3.5 deg. Up to 0.8 R the error of the mean twist is at most 0.03 deg. The tip moves 13.92 m downwind at order 10 and 14.05 m in the direct calculation, 0.9 % more.

OpenFAST uses the same settings in [chapter 6](06-coupled-rotor.md) and [chapter 7](07-wind-shear.md). We kept them, because they are those of the released model, and we did not repeat the coupled runs. [Chapter 3](03-blade-structure.md) is not affected: its beams use orders from 20 to 60. Up to 0.9 R the differences in twist found there are at least five times larger than this error.

## The trailing panel

A separate calculation of the outer blade alone, loaded on the whole skin, looked at the panel itself. At 20 % of the load the skin 105 m from the root moves 171 / 165 mm (N20 / N30), against 55 / 57 mm in linear theory, and the trailing edge goes to the other side.
The box between the webs keeps its shape within about 1 mm. At 30 % and 50 % no stable state was found. This is why the twist given to the BEM is now [read from the box](06-coupled-rotor.md#two-ways-to-read-the-twist).

## Conclusion

**Supported.** Our shell model contains the mechanism that decides the sign of the twist under edgewise load, and the additional nose-down twist under the mean load. Our coupled results miss both because the coupled solver is linear.

**Not supported.**

- *That a nonlinear coupled solver would agree with OpenFAST.* It has not been built. Here the loads are given and do not react to the deformation.
- *The size of the twist at 0.9 R.* It depends on the buckled skin: 1.2 deg of it under the mean load. A model with solid elements or with adhesive could buckle later and give less.
- *N30 at full load, for the blade as built.* We found no stable state there. The values of the buckled blade at full load rest on N20 alone.
- *Buckling of a built blade.* The model has no adhesive at the trailing edge, the load is not a surface pressure, and models made only of shells [exaggerate such waves](09-other-studies.md). The load at which the skin buckles must not be used for design.
- *The effect of rotation.* The blade does not turn here, and the centrifugal load would stiffen it a little.

**What this means for you.** The nonlinear calculation is a research script. For coupled runs, expect too little nose-down twist, and do not use periodic loads. [Known limits](../theory/limits.md) gives the sizes.

## Reproduce

The scripts are not part of the user interface. They need the loads of the coupled runs and, for N30, several days on 16 cores.

```bash
python tools/shear_sign_shell.py 20 20500 0.04 main       # mesh, seconds, load step, name; restartable
python tools/shear_sign_beam.py 0 E 0.75                  # the beam at 75 % of the load
python tools/shear_outboard_check.py 20 1000              # change of load on the caps and on the skin
python tools/shear_mean_twist.py                          # twist under the mean load
python tools/shear_mechanism_check.py 20 nobuckle aft     # the same blade with a skin that cannot buckle
python tools/shear_mechanism_check.py 20 nobuckle heldskin  # the same blade with sections that keep their shape ("held": load on the caps)
python tools/beam_arbiter.py                              # the beam integrated directly, and BeamDyn with higher orders
python tools/second_order_twist.py 20                     # the twist expected from the deflected shape alone
python docs/validation-report/extract_data.py
```

The conditions fixed before the runs, their later additions and all accepted states are in [`logs/shell_shear_sign`](../../logs/shell_shear_sign/); those of the outer blade are in [`logs/tip_nonlinear`](../../logs/tip_nonlinear/).

## References

- J. Gebauer, F. Prigge, D. Ahrens, L. Wein, C. Balzani, *Wind Energy Science* 10, 679, 2025, on the deformation of the sections of this blade and its effect on the loads. [wes.copernicus.org/articles/10/679/2025](https://wes.copernicus.org/articles/10/679/2025/)
- D. Hahn, M. Haupt, *CEAS Aeronautical Journal*, 2022, on the bending-torsion coupling of a wing box with buckled skin. [doi:10.1007/s13272-022-00586-2](https://doi.org/10.1007/s13272-022-00586-2)
- S. Stammel, C. Bisagni, 34th Congress of the International Council of the Aeronautical Sciences (ICAS), paper 0727, 2024, on the stiffness of composite wing structures before and after buckling. [paper (PDF)](https://www.icas.org/icas_archive/icas2024/data/papers/icas2024_0727_paper.pdf)
- S. Scott, P. Greaves, T. Macquart, A. Pirrera, *Comparison of blade optimisation strategies for the IEA 15MW reference turbine*, Journal of Physics: Conference Series 2265, 032029, 2022.
  [doi:10.1088/1742-6596/2265/3/032029](https://doi.org/10.1088/1742-6596/2265/3/032029)
