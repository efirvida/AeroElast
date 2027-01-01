# 8. The blade at large deflection

**Question.** The coupled solver treats the blade as linear. At the rated point the tip moves about 14 m. What does the same shell model give when the
equilibrium is written on the deformed blade?

**Answer in short.** The shell then twists as a nonlinear beam does, in the two respects in which our linear results are wrong:

- **Under a change of the edgewise load** the linear shell turns nose-up and the nonlinear shell, at 75 % of the rated load and above, nose-down, at 0.6 R and 0.8 R. This is the error behind [chapter 7](07-wind-shear.md).
- **Under the mean load** the nonlinear shell turns further nose-down than the linear one. This is part of the missing twist of [chapter 6](06-coupled-rotor.md#why-our-blade-twists-less).

Both hold on two meshes up to 75 % of the load, and on the coarser one at full load. Where shell and beam still differ in size, [the cause is the shape of the sections](#why-shell-and-beam-differ-in-size): the skin buckles near the tip, and the sections
deform near the root. A beam can do neither.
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
| Reference | BeamDyn, linear and nonlinear, with the same loads and the blade sections of chapter 6 |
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

| Mesh | Load, % of rated | Radius over tip radius | Shell, linear, deg | Shell, nonlinear, deg | Beam, linear, deg | Beam, nonlinear, deg | Change, shell over beam |
|---|---:|---:|---:|---:|---:|---:|---:|
| N20 | 50 | 0.6 | +0.0742 | +0.0105 | +0.0937 | +0.0287 | 0.98 |
| N20 | 50 | 0.8 | +0.1120 | +0.0264 | +0.1281 | +0.0294 | 0.87 |
| N20 | 50 | 0.9 | +0.1217 | +0.0504 | +0.1353 | +0.0251 | 0.65 |
| N20 | 75 | 0.6 | +0.0742 | -0.0189 | +0.0937 | -0.0033 | 0.96 |
| N20 | 75 | 0.8 | +0.1120 | -0.0116 | +0.1281 | -0.0190 | 0.84 |
| N20 | 75 | 0.9 | +0.1217 | +0.0144 | +0.1353 | -0.0288 | 0.65 |
| N20 | 100 | 0.6 | +0.0742 | -0.0454 | +0.0937 | -0.0332 | 0.94 |
| N20 | 100 | 0.8 | +0.1120 | -0.0363 | +0.1281 | -0.0634 | 0.77 |
| N20 | 100 | 0.9 | +0.1217 | -0.0131 | +0.1353 | -0.0780 | 0.63 |
| N30 | 50 | 0.6 | +0.0740 | +0.0102 | +0.0937 | +0.0287 | 0.98 |
| N30 | 50 | 0.8 | +0.1117 | +0.0267 | +0.1281 | +0.0294 | 0.86 |
| N30 | 50 | 0.9 | +0.1215 | +0.0506 | +0.1353 | +0.0251 | 0.64 |
| N30 | 75 | 0.6 | +0.0740 | -0.0195 | +0.0937 | -0.0033 | 0.96 |
| N30 | 75 | 0.8 | +0.1117 | -0.0068 | +0.1281 | -0.0190 | 0.81 |
| N30 | 75 | 0.9 | +0.1215 | +0.0170 | +0.1353 | -0.0288 | 0.64 |

<!-- end table -->

![Twist from the edgewise load along the span, and the nonlinear change against the load](figures/nonlinear_twist.png)

**The sign changes in the shell as in the beam.** At 0.6 R and 0.8 R the linear shell turns nose-up. At 75 % of the load both meshes turn nose-down. The nonlinear change is 0.96 of the beam's at 0.6 R and 0.81 to 0.84 at 0.8 R; at full load,
on N20, 0.94 and 0.77. The condition fixed beforehand is met. At these loads the two meshes differ by at most 4.3 % of the linear twist at these stations. At 30 % of the load, soon after the skin has buckled, they differ more: 6 % at 0.8 R and 11 % at 0.9 R.

So the nose-up twist in wind shear comes mostly from using the shell in linear form. The same element and the same blade model give the right sign when the rotations are large.

The twist is less sharply defined at high load: between 0.6 R and 0.9 R up to 22 % of the motion of the webs under the change of load is then a change of shape, not a rotation, against less than 3 % at 6 % of the load.

**At 0.9 R the shell makes only two thirds of the change of the beam.** Part of this comes from the way we load it. All the load beyond the end of the webs acts on one section, close to 0.95 R, and disturbs the twist around it.
We therefore repeated the last step, from the same equilibrium states, with the change of load spread over the skin as in the coupled solver:

<!-- table: nonlinear_spread -->

| Mesh | Load, % of rated | Radius over tip radius | Shell, change on the caps, deg | Shell, change on the skin, deg | Beam, deg | Change, shell over beam, caps | Same, skin |
|---|---:|---:|---:|---:|---:|---:|---:|
| N20 | 75 | 0.6 | -0.0189 | -0.0218 | -0.0033 | 0.96 | 0.99 |
| N20 | 75 | 0.8 | -0.0116 | -0.0249 | -0.0190 | 0.84 | 0.92 |
| N20 | 75 | 0.9 | +0.0144 | -0.0143 | -0.0288 | 0.65 | 0.80 |
| N20 | 100 | 0.6 | -0.0454 | -0.0494 | -0.0332 | 0.94 | 0.97 |
| N20 | 100 | 0.8 | -0.0363 | -0.0548 | -0.0634 | 0.77 | 0.86 |
| N20 | 100 | 0.9 | -0.0131 | -0.0509 | -0.0780 | 0.63 | 0.79 |
| N30 | 75 | 0.6 | -0.0195 | -0.0227 | -0.0033 | 0.96 | 1.00 |
| N30 | 75 | 0.8 | -0.0068 | -0.0211 | -0.0190 | 0.81 | 0.89 |
| N30 | 75 | 0.9 | +0.0170 | -0.0130 | -0.0288 | 0.64 | 0.80 |

<!-- end table -->

With the load spread, the sign also changes at 0.9 R, on both meshes, and the shell makes 0.8 of the change of the beam. This second way was added after the first results, so it does not enter the condition above; at 0.6 R and 0.8 R it
would meet it too. The remaining fifth is treated [below](#why-shell-and-beam-differ-in-size).

## Twist under the mean load

<!-- table: nonlinear_mean_high -->

| Mesh | Load, % of rated | Radius over tip radius | Shell, linear, deg | Shell, nonlinear, deg | Beam, linear, deg | Beam, nonlinear, deg | Change, shell over beam |
|---|---:|---:|---:|---:|---:|---:|---:|
| N20 | 75 | 0.6 | -0.35 | -0.47 | -0.53 | -0.69 | 0.72 |
| N20 | 75 | 0.8 | -1.36 | -1.84 | -1.65 | -1.94 | 1.64 |
| N20 | 75 | 0.9 | -2.16 | -3.12 | -2.37 | -2.68 | 3.01 |
| N20 | 100 | 0.6 | -0.47 | -0.66 | -0.71 | -0.96 | 0.76 |
| N20 | 100 | 0.8 | -1.82 | -2.67 | -2.20 | -2.64 | 1.93 |
| N20 | 100 | 0.9 | -2.88 | -4.43 | -3.15 | -3.63 | 3.28 |
| N30 | 75 | 0.6 | -0.36 | -0.47 | -0.53 | -0.69 | 0.74 |
| N30 | 75 | 0.8 | -1.37 | -1.87 | -1.65 | -1.94 | 1.73 |
| N30 | 75 | 0.9 | -2.15 | -3.18 | -2.37 | -2.68 | 3.24 |

<!-- end table -->

![Elastic twist under the mean load against the load](figures/nonlinear_mean.png)

- **At 0.6 R** nonlinearity adds 0.19 deg of nose-down twist in the shell and 0.25 deg in the beam at full load. The shell still ends 0.3 deg short of the beam. That part is there already in the linear models, and chapter 6 attributes it to the
  taper of the blade, which the beam sections leave out.
- **At 0.8 R** the nonlinear shell and the nonlinear beam end at the same value, -2.67 and -2.64 deg. This agreement is a compensation, not evidence that the models are equal there: the linear shell starts 0.4 deg short, and the buckled skin adds about 0.5 deg that the beam does not have. Without buckling the nonlinear change at 0.8 R is -0.38 deg, against
  -0.85 deg as built and -0.44 deg in the beam.
- **At 0.9 R** the shell turns 0.8 deg more than the beam, because its skin has buckled; see below.

## Why shell and beam differ in size

A beam section cannot change its shape. A shell section can, and it does so in two ways.

**Near the tip the skin buckles.** To test this we repeated the calculation with one change: the skin behind the webs received extra layers that make it too stiff to buckle. They leave the linear twist almost unchanged.
At 0.9 R:

<!-- table: nonlinear_cause -->

| Mesh | Load, % of rated | Mean load: shell as built, deg | Shell that cannot buckle, deg | Beam, deg | Edgewise load, shell over beam: as built | Same, cannot buckle |
|---|---:|---:|---:|---:|---:|---:|
| N20 | 6.25 | -0.00 | -0.00 | -0.00 | 0.98 | 0.92 |
| N20 | 15 | -0.04 | -0.01 | -0.02 | - | 0.92 |
| N20 | 30 | -0.19 | -0.05 | -0.06 | 0.75 | 0.91 |
| N20 | 50 | -0.51 | -0.12 | -0.16 | 0.79 | 0.90 |
| N20 | 75 | -0.96 | -0.23 | -0.32 | 0.80 | 0.90 |
| N20 | 100 | -1.55 | -0.35 | -0.47 | 0.79 | 0.89 |
| N30 | 6.25 | -0.00 | -0.00 | -0.00 | - | 0.92 |
| N30 | 15 | -0.05 | -0.01 | -0.02 | - | 0.91 |
| N30 | 30 | -0.21 | -0.05 | -0.06 | - | 0.91 |
| N30 | 50 | - | -0.12 | - | 0.79 | 0.90 |
| N30 | 75 | -1.03 | -0.23 | -0.32 | 0.80 | 0.89 |

<!-- end table -->

![Nonlinear change of the twist at 0.9 R with and without buckling](figures/nonlinear_cause.png)

*Mean load (left).* As built, the shell adds three times the nonlinear twist of the beam. Without buckling it adds about three quarters of it. The excess is therefore the effect of the buckled skin.

*Edgewise load (right).* As built, the ratio falls from 0.98 to about 0.8 when the skin buckles. Without buckling it stays near 0.9 at every load. Of that tenth, 0.06 comes from the extra layers themselves: it is there at the lowest load, where the blade as built has not buckled
and gives 0.98. Only 0.03 grows with the load.

**The change of sign does not depend on buckling.** Without buckling, at 75 % of the load, the change of the edgewise load turns the sections by -0.022 deg at 0.6 R, -0.031 deg at 0.8 R and -0.028 deg at 0.9 R. The finer mesh gives the same within 0.0005 deg.

Other authors report the same effect. Calculations of composite wing structures give a torsional stiffness after buckling of 0.35 to 0.72 of the value before (Stammel and Bisagni). Hahn and Haupt find that buckling of the skin of a wing box
couples bending with torsion. For this very blade, Gebauer et al. find the strongest deformation of the sections near 20 % and 80 % of the span, and relate the outer one to the transition to buckling.

**Near the root the sections deform without buckling.** The same model without buckling, under the mean load, along the span:

<!-- table: nonlinear_origin -->

| Mesh | Load, % of rated | Radius over tip radius | Shell that cannot buckle, deg | Beam, deg | Shell minus beam, deg | Twist added since 0.25 R, shell over beam |
|---|---:|---:|---:|---:|---:|---:|
| N20 | 75 | 0.25 | +0.055 | +0.005 | +0.051 | - |
| N20 | 75 | 0.4 | +0.017 | -0.035 | +0.051 | 0.99 |
| N20 | 75 | 0.6 | -0.109 | -0.159 | +0.050 | 1.00 |
| N20 | 75 | 0.8 | -0.244 | -0.289 | +0.045 | 1.02 |
| N20 | 100 | 0.25 | +0.097 | +0.009 | +0.088 | - |
| N20 | 100 | 0.4 | +0.033 | -0.052 | +0.085 | 1.05 |
| N20 | 100 | 0.6 | -0.173 | -0.251 | +0.078 | 1.04 |
| N20 | 100 | 0.8 | -0.376 | -0.440 | +0.064 | 1.05 |
| N30 | 75 | 0.25 | +0.055 | +0.005 | +0.051 | - |
| N30 | 75 | 0.4 | +0.016 | -0.035 | +0.051 | 1.00 |
| N30 | 75 | 0.6 | -0.109 | -0.159 | +0.050 | 1.00 |
| N30 | 75 | 0.8 | -0.245 | -0.289 | +0.044 | 1.02 |

<!-- end table -->

The difference between shell and beam is already there at 0.25 R, and it stays nearly constant from there to 0.8 R. Outboard of 0.25 R the shell adds the same nonlinear twist as the beam, within a tenth (last column). So the smaller change at 0.6 R does not
come from a weaker nonlinear effect. It is an offset from the root region, where the round root becomes an airfoil and the sections change shape; [chapter 6](06-coupled-rotor.md#section-twist) shows that directly.

## The trailing panel

A separate calculation of the outer blade alone, loaded on the whole skin, looked at the panel itself. At 20 % of the load the skin 105 m from the root moves 171 / 165 mm (N20 / N30), against 55 / 57 mm in linear theory, and the trailing edge goes to the other side.
The box between the webs keeps its shape within about 1 mm. At 30 % and 50 % no stable state was found. This is why the twist given to the BEM is now [read from the box](06-coupled-rotor.md#two-ways-to-read-the-twist).

## Conclusion

**Supported.** Our shell model contains the mechanism that decides the sign of the twist under edgewise load, and the additional nose-down twist under the mean load. Our coupled results miss both because the coupled solver is linear.

**Not supported.**

- *That a nonlinear coupled solver would agree with OpenFAST.* It has not been built. Here the loads are given and do not react to the deformation.
- *The size of the twist at 0.9 R.* It depends on the buckled skin: 0.8 deg of it under the mean load. A model with solid elements or with adhesive could buckle later and give less.
- *N30 at full load.* We found no stable state there. The values at full load rest on N20 alone.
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
python docs/validation-report/extract_data.py
```

The conditions fixed before the runs, their later additions and all accepted states are in [`logs/shell_shear_sign`](../../logs/shell_shear_sign/); those of the outer blade are in [`logs/tip_nonlinear`](../../logs/tip_nonlinear/).

## References

- J. Gebauer, F. Prigge, D. Ahrens, L. Wein, C. Balzani, *Wind Energy Science* 10, 679, 2025, on the deformation of the sections of this blade and its effect on the loads. [wes.copernicus.org/articles/10/679/2025](https://wes.copernicus.org/articles/10/679/2025/)
- D. Hahn, M. Haupt, *CEAS Aeronautical Journal*, 2022, on the bending-torsion coupling of a wing box with buckled skin. [doi:10.1007/s13272-022-00586-2](https://doi.org/10.1007/s13272-022-00586-2)
- S. Stammel, C. Bisagni, 34th Congress of the International Council of the Aeronautical Sciences (ICAS), paper 0727, 2024, on the stiffness of composite wing structures before and after buckling. [paper (PDF)](https://www.icas.org/icas_archive/icas2024/data/papers/icas2024_0727_paper.pdf)
- S. Scott, P. Greaves, T. Macquart, A. Pirrera, *Comparison of blade optimisation strategies for the IEA 15MW reference turbine*, Journal of Physics: Conference Series 2265, 032029, 2022.
  [doi:10.1088/1742-6596/2265/3/032029](https://doi.org/10.1088/1742-6596/2265/3/032029)
