# IEA Wind Task 47, case V2.2: how our coupled run will be read (written before any run of ours exists)

**Question.** Are the twist and the load change of our flexible rotor inside the range of the published codes, and with the same sign? OpenFAST with BeamDyn, our only reference for the flexible rotor so far, is the
code with nearly the smallest twist of the benchmark (figure 4.9 of the report: about -1.9 deg at the tip against -2.0 to -3.07 deg of the others).

**Case.** 7.5 m/s uniform, 5.33 rpm, pitch 0, no tilt, cone or yaw, prebend kept, tower ignored. Weight: not stated in the report; off in our runs, its effect measured in OpenFAST.

**Runs.** OpenFAST 5.0.0, style 0R sections (flexible, flexible with weight, rigid). Shell + BEM on N20 and N30, `cases/task47/v22_n20|n30` = the closing configuration of the Zhou case with wind, rotor speed and weight
changed; frozen closing code (`src` of 137b3dff, extension md5 8d1ae33a). Rigid twin with the same BEM.

**Order.** OpenFAST first. If its twist is not within 0.3 deg of one of the published BeamDyn curves (IWES, NREL) between 60 and 118 m, the inputs differ and nothing of ours is judged until the reason is known.

**What is read** (last whole revolution, both meshes): flap and edge displacement of the tip; section twist (`flat_cut`, the production read, and `box_skin` where there are webs) at 60, 70, 80, 90, 100, 110 m;
thrust and power, flexible minus rigid, dimensional (not coefficients: our swept area grows by an artefact of linear theory).

**Classes.** No 5 % test: for the turbine 5 % is a mark of closeness, not a limit.
- INSIDE: between the smallest and the largest published flexible value at that station, reading error 0.01 deg.
- OUTSIDE: not so; reported with its distance to the nearest code.
- WRONG SIGN: opposite to all codes. Not acceptable; the cause is sought before anything else.
Rigid participants (zero twist) and the codes without torsion are not part of the range. INSIDE does not prove our twist right: the range is wide. The band of figure 4.13 is a standard error of the mean and is not used.

**Prediction.** Flap inside. Same signs everywhere. Twist less nose-down than OpenFAST at 0.6 and 0.8 R (at rated wind the gap is 0.6 deg, about half of it missing nonlinearity), so probably OUTSIDE, on the small side.
