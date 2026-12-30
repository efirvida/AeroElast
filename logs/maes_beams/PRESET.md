# Four tested glass beams of the Maes thesis, our shell (written 2026-12-30, before any run)

Source: V. Maes, PhD thesis, University of Bristol: figure 4.5 (sections), table 4.2 (ply properties AS TESTED: E1 36.5, E2 11.3, G12 4.58, G23 4.28 GPa, nu 0.32), tables 4.4, 4.5, 4.6, 4.8 (predictions), tables 5.8 to 5.11 (tests).
Beams D1 box, D2 ellipse, D3 two cells with a central web, D5 aerofoil-like; 1.5 m long, wall 2.35 mm, 16 plies. Plies: +20 deg on the top flange, -20 deg on the bottom one, (20/-20/-20/20) x 4 in the side walls and the web (the caption prints a subscript 8 where the wall thickness allows 4).
Radii are taken as INNER radii: this reproduces the outer height and width of D3 (39.0, 84.5 mm) and of D5 (table 4.1: 36.0, 99.3 mm). D4 (foam) is left out: the test failed.

Quantities (1e-6 / (N m^2)): S44 bending, S66 torsion, S46 coupling, from uniform tip moment and tip torque, rotation of the section by a rigid fit, slope over the middle half. Two element sizes, 5 and 2.5 mm; a value counts only if they agree within 0.5 %.
References, each reported: (a) thin-walled beam theory written independently in the tool (hoop force zero, constant shear flow per cell); (b) the quadratic solid and the Abaqus shells of the thesis; (c) the test, S66 average 499.3 (D1), 632.8 (D2), 468.5 (D3).
Acceptance for our implementation: 5 % against (a) and against the quadratic solid, for S44, S66 and S46.

Seen before writing: S66 solid 499, 650, 455, 759; Abaqus shell 499, 638, 517, 760. The web of D3 is central, so in thin-walled theory it carries almost no shear flow in torsion. Scaling D1 by (cell area)^2 / perimeter gives about 446 for D3.
Prediction: our shell agrees with the solid within 2 % on D1, D2 and D5 and gives 440 to 465 on D3, that is, it does NOT repeat the +13.5 % of the Abaqus shell of the thesis. If so, D3 cannot be used as evidence that shells are soft in torsion, and what the user was told about it must be withdrawn.
If our shell gives about 517, the softness is a property of shells with webs and the test supports a real limitation of the model.
