# 9. What other studies say about our differences

**Question.** The chapters before this one leave differences between our code and its references. Do other authors, with other codes, see the same ones?

**Answer in short.** For some of them, yes; for others the studies disagree with us or do not decide. In two cases our blade moves in the *opposite direction* to a nonlinear beam. The first, the movement of the tip along the blade axis, has been published
for this same blade with another linear model. For the second, the twist in wind shear, only a related effect has been published. The first is a limit of linear theory; the second is mostly one.
This code must not be used for those two quantities. Published codes also disagree widely about the torsion of this blade.

## How we judge a difference

Two models with different equations must give different numbers. What we ask depends on the problem.

| Problem | What is required |
|---|---|
| Simple problem with a known answer, on a converged mesh | error within the tolerance, five percent or less. More than that means a mistake to be found |
| Blade and rotor, against another code | the difference has a known cause: physics that one model leaves out, input data, or the comparison itself. The tolerance is only a mark of closeness |
| Any problem | the same physical behaviour. If one code bends a blade one way and the other code the opposite way, one of them misrepresents the physics |

The last rule matters most, so it comes first.

## Opposite signs

| Quantity | Our linear shell | Nonlinear beam (OpenFAST) | Published for the same blade |
|---|---|---|---|
| Movement of the tip along the blade axis, rated wind | +0.79 m, outwards: the blade gets longer | -0.42 m, inwards | **the same**: linear model +0.84 m, HAWC2 -0.41 m |
| Twist of the outer sections when the load grows, in wind shear | nose-up | slightly nose-down | **related, not the same**: when the weight pulls the blade back and forth edgewise, the torsion of the linear model swings out of phase with HAWC2; its mean has the same sign |

Our value is the mean of the last revolution at a point about 1.5 m from the tip, 0.79 m on both meshes; that of OpenFAST is at the tip.

The published values are from Gözcü, Barlas and Dou (2023). They loaded the blade of the IEA 15 MW turbine with a steady thrust and its own rotating weight, and solved it with a linear modal model and with the nonlinear beam of
HAWC2. The load was fixed in advance, did not react to the motion and had no aerodynamic pitching moment. Their explanation: the prebent blade couples edgewise bending with torsion, and this coupling shrinks and then **changes sign** as the blade bends in flap. A linear model keeps the
coupling of the unloaded blade for ever. They call the lengthening "nonphysical".

For the twist in wind shear the direct evidence is our own. One beam model, computed with and without geometric nonlinearity, changes the sign of its twist: at 0.8 R, +0.134 deg when linear and -0.027 deg when nonlinear, for the same increase of load
([chapter 7](07-wind-shear.md)). The published case has the same geometric cause under a different load. We found nobody who reports it for wind shear.

Nonlinearity is not the whole story of the twist, though. In the *beam* it removes the nose-up twist at 0.6 R and reverses it from 0.8 R outwards, but it is only a half to two thirds of the difference between our blade and OpenFAST. By our estimate the shell would still turn slightly nose-up with it, by
0.05 to 0.10 deg. That estimate takes the effect from the beam; nobody has computed it on the shell. We attribute the rest to the taper of the blade, which the reference beam leaves out; this is only partly shown ([chapter 7](07-wind-shear.md)). So we cannot say yet which sign a model with both effects, large deflection and taper, would give.

**What follows.** For the axial movement the error is in the choice of linear theory. For the twist, linear theory is the larger part and the rest is open. We found no programming error behind either. That does not make the results acceptable: *neither quantity may be used.*

## Each difference and its counterpart

<!-- table: other_studies -->

| Our difference | Study | What it reports | Verdict |
|---|---|---|---|
| In wind shear, oscillating thrust and flap are too large; means are good | Gözcü and Verelst (2020): two 10 MW turbines, HAWC2 | at the worst station of the more flexible turbine the linear model overestimates the fatigue moment by 24 % in flap and 26 % edgewise, by 9 % and 5 % on the other; it underestimates torsion; power and thrust hardly change | **supports** for flap. It gives no fatigue value for thrust |
| same | Ma, Peng et al. (2024): DTU 10 MW | the linear beam *underestimates* flap and edge fatigue moments at the root by 7 % to 8 % | **contradicts**. Their linear beam does not couple bending and torsion at all, a different simplification from ours |
| Flexibility costs 1.7 points less power than in Zhou et al., who use a vortex wake | Trigaux et al. (2024): this turbine at 9 m/s, one beam model, three kinds of aerodynamics | the power coefficient falls by 1.8 % with BEM, 5.0 % with a vortex wake and 5.5 % with an actuator line. Their reason: BEM predicts less change of the axial induction when the blade bends out of the rotor plane | **suggests a cause**, no more. Their rigid rotor gives less power with BEM than with a vortex wake, ours gives more than Zhou et al.; IEA Wind Task 47 finds a loss of 3 % at most; and our own test with a vortex wake was not conclusive |
| Edgewise tip deflection 14.7 % larger than in Zhou et al. | IEA Wind Task 47 (2025): this turbine at 7.5 m/s | the codes give 0.35 m to 0.86 m at the tip; most of those with a linear modal blade are among the lowest | **context only**. The quantity depends strongly on the model and the blade data |
| Section twist 0.5 to 0.8 deg from OpenFAST | IEA Wind Task 47 (2025) | codes with torsion give -1.9 to -3.1 deg at the tip and about -1.2 to -2.0 deg at 0.8 R | **context only**. The codes disagree by more than our difference; that does not make ours right |
| Under a tip moment the shell twists 18 % more than the beam, on average along the span | Tavares et al. (2022): 43 m blade | under a tip moment, shells on the middle surface, like ours, twist 11 % (quadratic elements) to 19 % (linear) more than solids. Shells on the outer surface twist 30 % to 35 % more, mostly because the software makes the drilling rotation too soft. With the thickness of the solid model corrected, 5 % to 12 % remain for the middle surface (our arithmetic; the paper states 5 %) | **supports** the direction. Their reference is a solid model, ours is a beam |
| same | Camarena and Anderson (2025): 100 m blade | under a distributed load and large deflection, shells on the outer surface twist 24 % *less* than solid elements, already on the refined mesh; the beam is within 5.6 % | **contradicts** the direction, and warns against shells where torsion matters |
| same | Antunes et al. (2024): 12.6 m blade | under pure torsion beam, shell and solid agree within 0.1 to 0.2 deg at the tip; the first torsion frequency of the beam is about 15 % higher than that of the solid model | **against us** for the static twist, for us in the frequency |
| same | two 3D models of this blade: Lu et al., quoted by Ma, Li et al. (2025), and Zhang et al. (2023) | first torsion mode at 3.91 Hz (Lu et al.) and at 4.30 Hz (Zhang et al.); beams give 4.07 to 4.69 Hz | **mixed**: ours is at 3.87 Hz, near the first and 10 % below the second |
| Shell and beam twist differently along the span under a real load | Antunes et al. (2024): 12.6 m blade | over part of the span the twist of shells and solids varies in the opposite direction to the beam; deflections agree. The cause is not settled; they suspect abrupt changes of the structure and 3D effects | the same symptom |
| The reference beam treats each section as part of a prismatic beam | Bertolini et al. (2019) | taper couples bending and shear; prismatic sections miss it and give wrong shear stresses | **supports** that such sections miss effects of taper; it does not show the effect on twist. Camarena and Anderson see no harm from it in the twist of their blade |
| A thin trailing panel moves far more than the box, and buckles | Eder et al. (2015): three 34 m blades **tested to failure** | strong waves (buckling) of the trailing edge at about half the load; measurements and simulations show them growing from low load, faster than the load, because of geometric nonlinearity | **supports** that trailing panels deform locally and nonlinearly. The report describes growing waves, not a sudden jump |
| same | Haselbach (2017): the same kind of blade, with test data | a model of shells alone gives much larger waves than measured; with the glue joint as solid elements they are about right | **against us**. Our blade has no glue, because its file places none, so our panel is probably too free |

<!-- end table -->

### Two studies to read with care

- **Chuang et al. (2025)** report 12.7 % less thrust with a nonlinear than with a linear blade, for this turbine. Their linear model has no torsion at all, so most of that is torsion being present or absent, not nonlinearity.
- **Zhang et al. (2023)** give a first edgewise frequency of 0.547 Hz for a shell model in MSC Nastran, against 0.62 to 0.69 Hz in the other rows of the table below. All its bending modes are the lowest. Their mesh is converged. Their material table and thickness figures show no unidirectional glass at the edges, which the official blade has (up to 31 mm per side at the trailing edge), and the text does not mention it. We tested whether that explains the frequency, by replacing this glass with foam in our own model. **It does not.** Our first edgewise mode falls to 0.405 Hz, far below theirs, and our first flapwise mode rises from 0.518 to 0.540 Hz, away from their 0.465 Hz. Meshes with 20 and 30 elements along the chord agree within 0.2 % on both modes. Their blade must differ from the official one, or from the description, in some other way that the paper does not let us identify. We therefore draw no conclusion from its frequencies, torsion included.

## Could a better fluid model explain a difference?

The part of this code that matters most is the structure. Its aerodynamics is a BEM, simpler than a vortex wake or CFD. So a difference may come from the fluid and say nothing about the structure. To find
out, only one of the two must change. IEA Wind Task 47 offers such pairs, for this turbine at 7.5 m/s:

<!-- table: fluid_or_structure -->

| What changes | Codes | Twist, deg | Edgewise deflection, m |
|---|---|---:|---:|
| only the fluid | BeamDyn (IWES): BEM, then free-vortex wake | -1.64 and -1.64 | 0.69 and 0.76 |
| only the fluid | HAWC2 (DTU): BEM, then BEM with a near-wake model | -2.32 and -2.32 | 0.67 and 0.67 |
| the fluid; both structures are multibody, of the same group | DTU: HAWC2 with BEM, then EllipSys3D (CFD) | -2.32 and -2.16 | 0.67 and 0.65 |
| code, structure, blade input and user, all with BEM | all BEM codes that model torsion | -1.64 to -2.61 | 0.55 to 0.83 |

<!-- end table -->

*Twist 110 m and edgewise deflection 118 m from the rotor axis, read from the figures of the report.*

In that case a better fluid model changes the twist by 0.16 deg at most, while different BEM codes differ by about 1 deg. The last row mixes structure, blade input, BEM version and user: two groups with the same code, OpenFAST with BeamDyn, already differ by
0.2 deg. The edgewise deflection is more sensitive to the fluid: over four pairs of codes, a vortex wake raises it by 0 to 10 %.

**In wind shear the fluid may matter more.** The same report compares codes in shear, on a smaller turbine of 2.3 MW with rigid blades: the load amplitudes of BEM codes are up to 20 % *higher* than those of vortex wakes and CFD, and the BEM codes also differ among themselves. Our code and OpenFAST both use a BEM and
may share this error. Agreement between them cannot reveal it.

Applied to our own differences:

| Our difference | Fluid or structure? | How we know |
|---|---|---|
| Section twist and change of thrust, against OpenFAST | structure | both codes use a BEM, and on the rigid rotor they agree |
| Oscillating thrust in wind shear, against OpenFAST | structure | with the motion of OpenFAST our BEM returns the loads of OpenFAST with quasi-steady airfoils, inside the tolerance ([chapter 7](07-wind-shear.md)). Against a vortex wake or CFD a second difference, from the fluid, is possible |
| Change of power, against Zhou et al. | not our structure; the fluid is **possible, not shown** | OpenFAST, with a nonlinear beam and a BEM, gives the same as we do. Trigaux et al. see a larger loss with a vortex wake, but on their rigid rotor BEM gives less power than the vortex wake, while ours gives more than Zhou et al. OpenFAST with its own vortex wake moved towards the paper or away from it, depending on the smoothing of the vortices ([chapter 6](06-coupled-rotor.md)) |
| Edgewise tip deflection, against Zhou et al. | **both possible, not separated**: blade data and loads | the section data alone move OpenFAST from -1.28 m to -1.51 m ([chapter 6](06-coupled-rotor.md)). In the pairs above a vortex wake raises this deflection or leaves it, while Zhou et al., with one, find less than we do. In a static estimate of our own (not shown in this report), the loads of a vortex wake moved it towards Zhou et al. by a third of the gap at most; with other smoothing of the vortices they moved it away, in one case by as much as the whole gap. But the normal and tangential loads that Zhou et al. publish, applied to our blade with our own pitching moment, close about 60 percent of the gap in an older test, probably less. These loads also contain the deformation of their blade, so this does not isolate the fluid ([chapter 6](06-coupled-rotor.md#against-zhou-et-al)) |

So the fluid is a candidate for two of our present differences, both against Zhou et al.: the change of power and a part of the edgewise deflection. It may also add an error in wind shear that our reference cannot show. It does not excuse the two opposite signs: our code and OpenFAST differ there in the structure, not in the fluid.

## How far apart are published models of this blade?

Frequencies of the blade at rest, in Hz:

<!-- table: published_frequencies -->

| Source | 1st flap | 1st edge | 2nd flap | 2nd edge | 1st torsion |
|---|---:|---:|---:|---:|---:|
| this code, shell | 0.518 | 0.685 | 1.482 | 2.070 | 3.869 |
| BeamDyn, reference of chapter 3 | 0.507 | 0.693 | 1.481 | 2.137 | 4.094 |
| BeamDyn, Rinker et al. (2020) | 0.517 | 0.630 | 1.603 | 1.964 | 4.694 |
| HAWC2, Rinker et al. (2020) | 0.521 | 0.619 | 1.559 | 1.933 | 4.475 |
| HAWC2, Li et al. (2023) | 0.512 | 0.692 | 1.509 | 2.120 | 4.314 |
| nonlinear beam, Ma, Li et al. (2025) | 0.523 | 0.665 | 1.475 | 2.124 | 4.072 |
| 3D model, Lu et al. (2022) | 0.555 | 0.642 | 1.598 | 1.925 | 3.911 |
| 3D model, Zhang et al. (2023) | 0.465 | 0.547 | 1.452 | 1.671 | 4.295 |

<!-- end table -->

The layup of the blade was revised after its first release, and not every author says which version was used. That may be why most edgewise values fall into two groups, with Zhang et al. below both, but we have not checked it. Our values lie inside the published
range for the bending modes and 1.1 % below the lowest torsional one. The two 3D models disagree about torsion, 3.91 Hz and 4.30 Hz; the second is the model discussed above, whose blade differs from ours in ways we could not identify. Our first three are from the mesh with 20 elements along the chord, the other two from a uniform mesh of 0.25 m.

## What this changes

- **Implementation.** None of these studies points to a programming error in this code. They cannot exclude one either; that is the task of the exact solutions in chapters 1, 2 and 5.
- **Model.** The missing geometric nonlinearity explains the wrong direction of the axial movement, as published for this same blade, and a half to two thirds of the difference in twist. It is the first thing to add before the code is used for periodic loads.
- **Fluid.** A vortex wake or CFD is the step after that, to judge the loads in wind shear, but it cannot repair the structure.
- **Blade data.** The trailing-edge adhesive matters twice: for the torsional stiffness and for the trailing panel. The blade file lists the material and does not place it.
- **Still without explanation, or only partly explained:** the rest of the twist in wind shear; the change of power and the edgewise deflection against Zhou et al.; the second edgewise mode of the 22 MW blade at rated speed (1.22 % from CalculiX, limit 1 %); the peak of the twist at 0.98 to 0.99 R; the sign of the drilling term on coarse curved meshes ([chapter 1](01-elements.md)).

## References

- Antunes, Verelst, Riva, Kim, Haselbach, Zahle, Berring, *Static response of wind turbine blades: comparison of low- and high-fidelity numerical models*, J. Phys.: Conf. Ser. 2767 (2024) 052037, [doi:10.1088/1742-6596/2767/5/052037](https://doi.org/10.1088/1742-6596/2767/5/052037)
- Bertolini, Sarhadi, Stolpe, Eder, *Comparison of stress distributions between numerical cross-section analysis and 3D analysis of tapered beams* (2019), [DTU Orbit](https://orbit.dtu.dk/en/publications/96d8e2c2-47a3-4714-93b6-c3da66593bc9)
- Camarena, Anderson, *A critical verification of beam and shell models of wind turbine blades*, Composite Structures (2025), [doi:10.1016/j.compstruct.2025.118999](https://doi.org/10.1016/j.compstruct.2025.118999)
- Chuang, Xia, Qu, Li, Li, *Investigation of structural nonlinearity effects on the aeroelastic and wake characteristics of a 15 MW wind turbine*, J. Mar. Sci. Eng. 13 (2025) 116, [doi:10.3390/jmse13010116](https://doi.org/10.3390/jmse13010116)
- Eder, Branner, Berring et al., *Experimental Blade Research - phase 2*, DTU Wind Energy (2015), [doi:10.13140/rg.2.2.34523.57124](https://doi.org/10.13140/rg.2.2.34523.57124)
- Gözcü, Barlas, Dou, *A correction method for large deflections of cantilever beams with a modal approach*, Wind Energ. Sci. 8 (2023) 109, [article](https://wes.copernicus.org/articles/8/109/2023/)
- Gözcü, Verelst, *The effects of blade structural model fidelity on wind turbine load analysis and computation time*, Wind Energ. Sci. 5 (2020) 503, [article](https://wes.copernicus.org/articles/5/503/2020/)
- Greco, Aryan, Testa, *Application of a modular engineering aeroelastic framework to a utility-scale wind turbine in shear*, J. Phys.: Conf. Ser. 3224 (2026) 042017, [doi:10.1088/1742-6596/3224/4/042017](https://doi.org/10.1088/1742-6596/3224/4/042017)
- Haselbach, *An advanced structural trailing edge modelling method for wind turbine blades*, Composite Structures 180 (2017) 521, [doi:10.1016/j.compstruct.2017.08.029](https://doi.org/10.1016/j.compstruct.2017.08.029)
- Li, Tian, Wu, Meng, Su, *The impact of bend-twist coupling on structural characteristics and flutter limit of ultra-long flexible wind turbine composite blades*, Energies 16 (2023) 5829 (also the source of the values of Lu et al.), [article](https://www.mdpi.com/1996-1073/16/15/5829)
- Ma, Li, Zhou, Yang, Shen, Du, *Study on the aeroelastic performance of 15 MW wind turbine under yaw condition*, Front. Energy Res. 13 (2025) 1571567, [doi:10.3389/fenrg.2025.1571567](https://doi.org/10.3389/fenrg.2025.1571567)
- Ma, Peng, Sun, Chen, Huang, *A comprehensive investigation of linear and nonlinear beam models on flexible wind turbine blade load calculations*, J. Mar. Sci. Eng. 12 (2024) 548, [doi:10.3390/jmse12040548](https://doi.org/10.3390/jmse12040548)
- Rinker, Gaertner, Zahle et al., *Comparison of loads from HAWC2 and OpenFAST for the IEA Wind 15 MW reference wind turbine*, J. Phys.: Conf. Ser. 1618 (2020) 052052, [doi:10.1088/1742-6596/1618/5/052052](https://doi.org/10.1088/1742-6596/1618/5/052052)
- Schepers et al., *IEA Wind TCP Task 47, TURBINIA: final technical report, phase I* (2025), [doi:10.5281/zenodo.17897185](https://doi.org/10.5281/zenodo.17897185); the values quoted here come from sections 3.4 and 4.2.4 and were read from figures 4.8 and 4.9
- Tavares, Bouwman, Van Paepegem, *Finite element analysis of wind turbine blades subjected to torsional loads: shell vs solid elements*, Composite Structures (2022), [doi:10.1016/j.compstruct.2021.114905](https://doi.org/10.1016/j.compstruct.2021.114905) (author manuscript)
- Trigaux, Chatelain, Winckelmans, *Investigation of blade flexibility effects on the loads and wake of a 15 MW wind turbine using a flexible actuator line method*, Wind Energ. Sci. 9 (2024) 1765, [doi:10.5194/wes-9-1765-2024](https://doi.org/10.5194/wes-9-1765-2024)
- Zhang, Song, Shen, Chen, *Aerodynamic and structural analysis for blades of a 15 MW floating offshore wind turbine*, Ocean Engineering 287 (2023) 115785, [doi:10.1016/j.oceaneng.2023.115785](https://doi.org/10.1016/j.oceaneng.2023.115785) (frequencies from its table 6)
