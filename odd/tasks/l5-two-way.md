# L5 two-way coupling (thesis plan steps 4+5 merged, one-way as an internal gate)

Opened 2026-12-04 (user L1-L2). The rated, steady, tower-off two-way rotor: deformation feeds back into the built-in BEM;
compared with OpenFAST BeamDyn + AeroDyn and Zhou et al. 2025; the thesis quantity is the flexible-minus-rigid torque/power delta.

## Specs

- S1 (user L1, verbatim): "mientras espermaos vamos a planificar L5, porque one-way? tenemos alguna referencia one-way para comparar? me gustaria ir directo a two-way"
- S2 (user L2, verbatim choice): "Two-way con one-way como gate (Recomendado)": steps 4 and 5 of odd/tasks/thesis-validation-plan.md are merged; the one-way gate (T20 mesh convergence + shell vs BeamDyn under the same loads) closes with the existing material, no separate campaign, before any two-way number is read.
- S3 (user L2, verbatim choice): "OpenFAST con BeamDyn de SONATA + deck (Recomendado)": a BeamDyn blade built from SONATA on the windIO v2 yaml (same input as the shell) is run flexible and rigid in OpenFAST; the existing deck reference (thesis plan L9: power -2.47 %, torque -2.46 %, thrust -11.72 %) is the input sensitivity.
- S4 (user L2, verbatim choice): "Medirlo primero, decidir después (Recomendado)": the deformed flap slope / precurve channel that AeroDyn uses and our BEM does not (l5-one-way S6) is quantified in torque and thrust before deciding implement or declare.
- S5 (thesis plan step 5 acceptance, carried): 5 % on mean torque / power / thrust and tip twist; the flexible-minus-rigid torque and power deltas compared between the two codes; every red with cause and torque/power sensitivity (thesis plan S3).
- S6 (carried decisions, l5-one-way L48/L50): mesh band |q(N) - q(N30)| <= 1 %, deltas <= 0.2 pp; skin wall-length weights for twist; SONATA arbitrates the structural model, deck = OpenFAST input difference; rated 10.59 m/s, 7.56 rpm, tilt -6 / precone -4, tower and wake off, UA_Mod 3 in the OpenFAST decks (thesis plan L9).

- S7 (user L6, verbatim): "implementalo" — the flap channel of T4: the BEM receives the deformed out-of-plane axis
  (precurve = reference prebend + out-of-plane displacement per strip, flap + downwind) in two-way, without counting the
  axial span shortening twice; edge/sweep NOT fed until its sign is arbitrated (L4). Opt-in key so existing results keep
  their provenance; the L5 cases switch it on. Physical test: a rigid coning of the blade by beta through the new path
  equals the rigid BEM with precone + beta; acceptance: the T4 diagnostic through the production path reproduces the L4
  "+ channel" numbers (thrust -11.33 %, torque -2.69 % with the OpenFAST field).
- S8 (user L14, verbatim): "Pense que ya teniamos un solver no lineat. entonces lo que croe que tenemos que hacer es:
  1- Otro ciclo corto de medicion antes de deicidir, segun tu misma recomendacion. 2- resolver con calculi no lineal y
  lineal y comparar, porque calculiz si puede resolver problema no lineal con nuestro modelo, daria una espectativa de
  que esperar y de la comparacion con beamdym. 3- implementacion de solver no lineal"

- S9 (user L47, verbatim choices): "Las dos en paralelo" — on the T18 twist-driven growth, test (a) the sign / magnitude of the
  twist passed to the BEM ("invertir el signo o escalar el twist que recibe el BEM (2-3 runs N15 de ~1.5 h) y comparar la
  rotación de sección con BeamDyn bajo la misma carga") while designing (b) the aerodynamic damping channel ("Agregar el canal
  de velocidad de la pala al inflow del BEM"); and "Sí, ahora" — the K_G(u) rebuild blow-up of T18 r1 is opened as its own task
  ("reproducirlo desde el checkpoint del paso 2175 y comparar K_G antes y después").

## Tasks

- T1 | S2 S6 | parent | done (L7): flap, edge, W converged at N20; twist at 0.95 R and the wall-flow deltas not converged (mesh band) | gate a: one-way mesh convergence on the frozen b43aa73a src
- T2 | S2 S6 | worker | done, gate NOT closed (L9, 3935cb96): flap pass; edge and twist red | gate b: shell vs BeamDyn (SONATA 6x6 and deck) under the same production loads on the converged mesh: tip flap, edge, twist at r/R 0.95 and the r/R <= 0.95 profile; reuse l3-v2 phase 7 tools (l7a_run --bd, l7n_sonata); verdict per quantity
- T3 | S3 | worker | done (L3) | OpenFAST two-way reference with a SONATA-derived BeamDyn blade (flex + rigid, the L9 deck settings), means over the settled revolutions; deck vs SONATA reference deltas side by side
- T4 | S4 | worker | measured (L4); implemented opt-in by T7; user L33: measure it in the coned two-way -> T4b | flap slope / precurve feedback channel: its effect on rated torque / power / thrust (OpenFAST with and without it, or our BEM fed the deformed geometry as a diagnostic); then user decision implement vs declare
- T5 | S5 S6 | parent + worker | measured (L27): integral loads pass, twist/flap/edge and the two-way delta red, N30 diverged | our two-way rated steady run (production, deformed twist and radius on, skin weights) on the converged mesh: means and tip twist vs OpenFAST (SONATA, deck), flexible-minus-rigid deltas vs both; Zhou secondary
- T6 | S5 S11 S15 S16 | parent | open (L84), WAITING on T32, T33 and T35; S16: the rigid-slab and equal-weight twist reads leave the verdict table and stay as diagnostics (Log), the table judges the production estimator only (L99, user S15: twist attacked and diagnosed before closing, T26 twin with gravity run): decisions taken, closes when T26-T29, T32 and T33 are read; was blocked on T14, T4b (user L33: no close before the 0.6 R twist is attacked) | verdict rows, sensitivities of every red, thesis plan steps 4+5 closed or declared

- T7 | S7 | worker (worktree ../fem-shell-t7) | done (L8; cherry-picked fe4c1789 on feat/windio2-support, L12); L5 cases must set deformed_precurve: true (T5) | implement the flap precurve feedback channel, RED-first, opt-in, default off bit-identical
- T8 | S2 S5 | worker | measured at N8 (L13), TL path not usable as is; user L33: develop the solver now -> own feature document and session (AGENTS one thing per session) | geometric nonlinearity: can the existing nonlinear (corotational) static solver run the rotating blade (K_G, K_SP / centrifugal, follower or fixed aero loads) under the L5 rated load; its twist and flap vs BeamDyn nl; then use it or declare with sensitivity
- T9 | S8.1 S2 | worker | done (L15, L16) | short diagnostic cycle on the T8 TL path, same mesh as T8: K_T(0) vs the production linear K (parked) and the TL centrifugal state K_T(u0) vs production K + K_G + K_SP (rot), compared by response (tip flap/edge, twist r/R 0.6/0.8/0.95, channel a); NL(0.01) with a tight Newton tolerance; the lambda 0.05 failure (root node z -0.01: BC/load placement); verdict: is the TL path the same model as production in the linear limit, and why it stops
- T10 | S8.2 S2 | worker | done partial (L22): linear N8+N20; NLGEOM only on a uniform-thickness proxy | CalculiX linear and NLGEOM on our shell model (same mesh, layup, clamp, min-norm channel a and full loads; parked and rotating with CENTRIF 7.56 rpm): tip flap/edge and twist r/R 0.6/0.8/0.95 by the production strip read; ccx nl - lin vs BeamDyn nl - lin, ccx lin vs our linear shell; element choice justified against the IEA-3.4 S8R through-thickness caveat
- T11 | S8.3 | parent | decided (L25): no TL defect to fix; L5 declares geometric nonlinearity with the BeamDyn nl - lin sensitivity; real-model rated nonlinear solve is future work (TE panel modelling) | implement the nonlinear static solver for the rotating blade at rated, designed from T9/T10; acceptance against the T10 CalculiX nl and BeamDyn nl
- T12 | S8.1 | worker | done (L26): tip cap leaves the TE mode, moves the barrier +8 % | tip-cap effect on the L16 localised TE mode: one src snapshot of origin/feat/gmsh-mesh-quality (95e9904b, L18), gmsh N8 parked channel a, tip_cap False vs True: linear field theta_max / location, K_T modes 5-8 at lambda 0 and the TL march limit, twist r/R 0.6/0.8/0.95 and tip flap; tip_cap False vs the L15/L16 numbers on our src as the equivalence check
- T13 | S8.2 S5 | worker | deferred (L22): ccx NLGEOM fails on the real layup, ccx rotating twist disagrees with shell and BeamDyn | two-way FSI with CalculiX through preCICE (the compiled adapter on the system) as the structural participant on the T10 shell export, our BEM as the aerodynamic participant: rated steady, linear and NLGEOM structure, same loads and settings as T5; the nonlinear two-way expectation for T5/T11 and an independent check of our coupled loop
- T11a | S8.1 S8.3 | worker | done N8 + N15/N20 refinement (L23, L24) | verify our TL static path against ccx NLGEOM on the T10 uniform-thickness isotropic proxy (same mesh N8, same loads, parked, lambda to 1): linear and nl - lin tip flap/edge and twist; then the same proxy rotating if ccx converges; decides whether the real-model failure (L13-L16) is our implementation or the thin-panel model
- T11c | S8.1 S8.3 | worker | done (L25) | arbitrate ours vs ccx nonlinear on benchmarks with a published reference: the Sze et al. 2004 cantilever strip under end shear (and one more Sze case with twist if available), our TL static path and ccx S8R NLGEOM vs the tabulated load-deflection; plus the state of the documented-red UL-elastica case; verdict: which code reproduces the reference, and the TL accuracy as a function of rotation
- T5d | S5 S2 | worker | done (L29): T5 ran a straight structure under a coned BEM (bem.cone_structure unset) | two-way flap/edge/twist diagnosis: channel definitions and frames (ours vs OpenFAST OoP/IP/tip twist), our converged mean strip loads applied one-way to BeamDyn (SONATA lin and nl) and AeroDyn flex mean loads applied to our rotating shell, spanwise load distributions vs AeroDyn; load-vs-structure split of each red
- T5e | S6 | worker | done (L28, L32): fix 589508f9; fixed straight N30 11774345 stable to 60 s (diverged before the fix) | N30 two-way divergence after the late K_G(u) rebuild (rotor_fsi.rs:575-584): root cause, RED-first fix, rebuild, rerun N30 (and N20 if the fix can change it), mesh band
- T5f | S5 S6 | worker | done (L32, f63cf1e1): integral means PASS; flex-rigid deltas, tip flap/edge, twist RED; N20-N30 converged except twist 0.8 R and the rigid-slab read | the L5 two-way measurement as it should have been: bem.cone_structure true (l3-v2-closure S39/T60-T61) + the K_G revolution-mean fix (589508f9), N20 and N30, rigid twin; T5 table, verdicts, mesh band; supersedes L27
- T4b | S4 S5 | parent + worker | done (L36): channel +2.03 % torque/power, +1.71 % thrust of rigid; closes 2.0 of 5.1 pp torque delta; structure feedback <= 0.11 m flap, 0.06 deg twist | the T5f coned N20 two-way twin with deformed_precurve false (T5f has it true): the flap/precurve channel effect on means, flex-minus-rigid deltas, tip flap/edge and twist in the coned two-way, vs OpenFAST with/without the channel (L4)
- T14 | S5 S2 | worker | done (L34, f42157ec): torsion 9 %, shear-centre/bend-twist pair 96 %; l3-v2 solid estimated ~70 % toward the shell (not measured at z 30-69) | twist r/R 0.6 gap (coned N20, rigid-slab read -0.483 deg: BeamDyn nonlinearity 51 %, linear structure 47 %, L32): split the linear-structure part into torsional stiffness (shell equivalent GJ vs SONATA K44, S-7), bend-twist coupling (SONATA 6x6 off-diagonals zeroed vs full) and the axis about which the moment is introduced/read, under the same T5f mean loads; nonlinear part left to the T8 solver
- T15 | S5 S6 | worker | N20 done (L38, L39): no verdict change, cross-application rerun on the run mesh; N30 UNSTABLE on the merged mesh (L39), open; suite triaged (bd4a74f0), cap ring fix (L39) | re-measure on the merged gmsh-mesh-quality mesh (5bf56275: tip_cap default True, web-aware inset, final quality gate): quality gate at N20/N30, the T5f coned two-way N20 + N30 and its cross-application, the full suite --record; old-vs-new mesh delta per T5f quantity; confirm whether the v2 test path (generate_mesh_gmsh, L3 anchors) is untouched
- T16 | S5 S6 | worker | done (L43, b09d8f99): option web_min_thickness, default off; 1 mm recommended; production value and default not decided | web-end thickness floor: sweep the floor between 0.48 and 1 mm (diag scripts, N20 + N30,
  true mass), then implement it in the mesher as an explicit option, default off and bit-identical, RED-first; confirm on the
  production path (no script override) that K + K_G + K_SP has no negative eigenvalue at N20 and N30
- T17 | S5 S6 | worker + parent | N20 run done, NOT SETTLED (L45): growing flap oscillation with the real mass; no steady value; diagnosis T18 | re-measure the T5f/T15 coned two-way on the merged mesh with the stepper mass fix
  (ca7ff689) and web_min_thickness 0.001: N20 and N30, same settings as T15 otherwise; T17 - T15 delta per quantity at N20, the
  N20-N30 band, stability at N30; cross-application after the runs
- T18 | S5 | worker + parent | done (L46): driver is deformed_twist; r1 one-way blow-up after a K_G rebuild (new defect, T19 candidate) | isolate the coupled flap oscillation of T17 on a cheaper converged-range mesh (N15):
  one-way dynamic under frozen mean loads (expected decay at the Rayleigh rate), two-way baseline, two-way with one feedback
  channel off at a time (deformed twist, deformed radius, deformed precurve); growth rate and frequency per run
- T19 | S5 S9 | worker + parent | key done (L49, 1e7d0273); runs done and analysed (L55): scale 0.5 decays (-0.120 +- 0.020 /s, 0.589 Hz), scale 1 grows (+0.030), scale 0 decays (-0.104): not linear in the scale, sign error not supported, threshold gain bracketed between 0.75 (-0.040 +- 0.008 /s) and 1 by the 0.75 run (L62); scale -1 (11778160) hit the K_G(u) defect at 12.6 s (-0.054 over 2-12.6 s, not usable beyond); BeamDyn rotation comparison not done | hypothesis (a): opt-in twist-feedback scale key in the BEM participant (default 1 = current
  behaviour, provenance kept), the sign chain shell section rotation -> BEM twist checked against
  odd/tasks/rated-twist-sign-convention.md, N15 runs with scale -1 and 0.5 (T18 r0 otherwise); growth rate and frequency per run
- T20 | S5 S9 | explore + parent | N15 result (L59): the coupled flap growth is gone with bem.structural_velocity (tip pk-pk 21 m -> 0.2 m); N20 60 s run settled (L62): periodic to 1e-6 between revolutions, means within 0.05 % of T5f, verdicts unchanged; default switched on (L63) | hypothesis (b), design only: how AeroDyn / BeamDyn put the blade structural velocity into the
  BEM inflow, what our preCICE case and BEM engine need for it, cost and test plan; no code until the user approves the design
- T21 | S5 S9 | worker + parent | key decided (L84): reference coordinates, default change T29; diagnosis likely (L50); KGU=false control 11778206 done (L56): bounded to 30 s, sigma -0.1010 /s at 0.540 Hz, no rebuild after step 1; consistent with the L50 mechanism, deformed assembly vs rebuild not separated, negative-eigenvalue chain still a proxy | diagnose the T18 r1 blow-up after the 4th K_G(u) rebuild (step 2175): reproduce, compare K_G and
  K + K_G + K_SP before / after (negative eigenvalues, the stress field the rebuild used), root cause; no production fix without the user
- T22 | S5 S6 | worker | done (L74): N30 stable; N20-N30 inside the S6 band for means, deltas, tip flap/edge, production twist 0.6 and 0.95 R; outside for production twist 0.8 R and every rigid-slab twist | settled-case mesh band: the T20 N20 run settings (WF=false, CONE=true, web_min 0.001, structural velocity on, 60 s) at N30 on a snapshot taken after 3c1ac252; stability, last-vs-previous revolution drift, means; N20-N30 band per S6 once it finishes
- T23 | S5 | worker | done (L65): no L32 verdict changes; integral means PASS, flex-rigid deltas, tip flap/edge and twist RED | read the settled N20 run 11778983 with the T5f report tools: twist at r/R 0.6/0.8/0.95 (production and rigid-slab reads), tip flap/edge by the axis read, and a rigid twin re-measured on the same merged N20 mesh for the flexible-minus-rigid deltas; verdict per quantity against the L32 references, side by side with T5f
- T24 | S5 S9 | worker + parent | measured (L69): means +0.33 / +0.47 %, flex-rigid deltas +0.32 / +0.42 pp, twist +1 to +2 %; early divergence from window 11 unexplained; T21 decision still the user's; user L75 chose (C) measure more: tight-limit replicates running | two-way cost of kg_use_deformed_coords: the T23 case (merged N20, structural velocity on, 60 s) with KGU=false, same quantities as T23, against run 11778983 (KGU=true); input to the T21 decision, no default change before the user decides
- S10 (user L67, verbatim): "me da igul lo unico que me importa es que sea fisicmente consistente" — with bem.structural_velocity on, a run whose structure moves while the Velocity it reads is identically zero (nobody writes it) must not finish as if the structural velocity were in the inflow.
- T25 | S10 | worker | done (L68) | guard in the BEM participant: bem.structural_velocity on, displacement read changing between converged windows, Velocity read identically zero -> stop with an error naming the three places (solid send_velocity_to_precice, fluid key, preCICE Velocity); RED-first, no effect on a run where Velocity is written or the key is false
- S11 (user L84, verbatim): "ya terminaron las mediciones vamos a cerrar L5"; choices "Referencia (false) (Recomendado)" for the K_G key (`kg_use_deformed_coords`), "Correrlo antes de cerrar (Recomendado)" for the flexible Zhou-configuration run, "Un run con twist-feedback 0 (Recomendado)" for the torque / power sensitivity of the twist reds.
- T26 | S5 S11 | worker | done (L95, Zhou facts L98; submitted L86): 11781410 COMPLETED, steady; tool (S5 5 %): thrust rigid / flexible PASS, flexible power +5.64 % RED, flex-minus-rigid thrust -10.651 % / power -4.900 % vs Zhou -13.04 / -8.38 (gaps +2.392 / +3.480 pp, not attributed), tip flap +0.57 % PASS, edge +16.83 % RED, tip torsion +4.60 % PASS on the strip read and -9.04 % RED on the slab read; one mesh, no S6 band | flexible Zhou-configuration two-way run (ZHOU00=true, CONE=false, tilt / precone 0; L76, L78), merged N20, the settings of run 11780239 otherwise (kg_use_deformed_coords false, 1e-6 limit, structural velocity on, 60 s), against the rigid twin 11780192: means, flexible-minus-rigid deltas, tip flap / edge, tip torsion vs Zhou Table 6 (tests/.../test_blade_rated_twist.py:71-85); fills T6 draft V14
- T27 | S5 S11 | worker | done (L96; submitted L86): 11781411 COMPLETED, growth neutral; scale 0 minus reference 11780239: power / torque +2.711 %, thrust +11.671 %, flex-minus-rigid power / torque +2.637 pp (96.4 % of the reference delta), thrust +10.486 pp, tip flap +3.280 m (+23.110 %); N20 only | twist-feedback 0 run (T19 scale key, 1e7d0273), merged N20, the settings of run 11780239 otherwise: means and flexible-minus-rigid deltas minus run 11780239 = the torque / power / thrust sensitivity of the twist fed to the BEM (thesis plan S3); health as in L81
- T28 | S5 S6 S11 | worker | done (L97; submitted L86): 11781412 COMPLETED, stable (growth 0.99937, sigma +0.0003 +- 0.0037 /s); S6 band N20 - N30 inside for 12 of 16 quantities (means, deltas 0.031 / 0.045 pp, tip flap +0.346 %, tip edge), OUTSIDE for production twist 0.8 R -5.721 % and rigid-slab twist 0.6 / 0.8 / 0.95 R +1.587 / +6.694 / +5.044 %, the same four as L74 | N30 run with kg_use_deformed_coords false (the T22 N30 case otherwise, 1e-6 limit, 60 s): stability, T23 report quantities, the S6 band N20 (11780239) vs N30 per quantity
- S12 (user L88, verbatim): "ese enalisis de la forma que lo haces parece una diferencia muy grande pero en realidad no lo es tanto. en numeros brutos la diferencia no es tanta y creo que pudiera ser aceptable considerando la diferencia de metodos numericos. solo tenemos que corroborar que la diferencia es de los metodos numericos diferentes y no de su implementacion. O sea que la diferencia es fisica considerando la fisica que es capaz de representar cada metodo numerico"
- S13 (user L89, verbatim): "la diferencia de potencia/empuje entre los modelos rigido y flexible en el mismo codigo no tiene porque repetar el 5% ese es uno de los puntos de esta investigacion, son dos fisicas diferentes sobre la misma turbina, si fueran iguales algo estariamos haciendo mal."
- S14 (user L94, verbatim): "entonces contra Zhou estamos usando metodos diferentes tanto para el fluido como para la estructura es de epserar una diferencia numerica ya que todos son metodos numericos. Aho volvemos ala comparacion, la validez estaria dada por la consideracion de que tenga un comportamiento tan fisico como el metodo numerico desarrollado pueda entregar. que esten tan cerca en unos aspectos y distantes en otros es aceptale siempre que sea limitaciones del metodo numerico usado. ninguno de los dos e puede considerar verdad absoluta con metodos numericos tan diferentes"
- S15 (user, 2026-12-11, verbatim; answering the parent's two offers: twist = declare vs attack before closing, T26 twin with gravity = run vs declare; L99): "1- sobre T6 quiero atacarlo y diagnosticarlo antes de cerrarlo. 2- si correlo activando la gravedad sino no estamos comparando el mismo modelo"
- S16 (user, 2026-12-11, verbatim, two structured questions; recorded as answered, no added requirement): Question 1 "¿Cómo cerramos el twist en L5?" — chosen: "Refinar el panel del borde de fuga (N40)" (option text: "Única forma de saber si el modo del panel converge; corrida nueva, y N > 30 está fuera del rango válido para las magnitudes del BEM por anillos."). Question 2 "¿Qué hacemos con las lecturas rigid-slab y de pesos iguales en la tabla de veredictos?" — chosen: "Sacarlas como veredicto (Recomendado)" (option text: "No convergen en malla, así que no pueden ser evidencia. Quedan en el Log como diagnóstico, y la tabla de T6 juzga solo el estimador de producción.").
- S17 (user, 2026-12-11, verbatim): "solo quiero saber si el modelo de fluido explica la diferencia, haz todas las mediciones pertinentes. porque luego voy a usar un modelo ALM de fluido que deberi disminuir esa diferencia. pero para eso necesito definir si la diferencia la explica el modelo de fluido"
- T31 | S12 | worker | done (L92 + L93): T30 aero term +0.606 / -0.051 pp split by OpenFAST rigid twins on identical geometry: aero model gap -0.414 / -0.851 pp (flap channel, outside the 0.2 pp band), twist mapping of the diagnostic +0.726 / +0.440, edge channel and flexible-run effects absent from our feed +0.293 / +0.343; the remainders of L92 are cancellations; edge response has the OPPOSITE sign in ours and AeroDyn at equal size, sign arbiter open, edge stays unfed (S7); mechanism of the flap-channel AoA gap NOT shown | the aero-model term of T30 (our BEM vs AeroDyn on the same deformed field F4: thrust +0.606 pp, power -0.051 pp): which channel (flap / precurve, twist, radius) and which model option carries it, reusing the L4 / T4 static machinery; implementation or model difference, with the evidence for each
- T30 | S12 S13 S5 | worker | done (L91): closure passes; thrust gap +1.622 pp = structure -0.884 + nonlinearity +2.042 + load feedback -0.145 + aero +0.606; the power agreement is a cancellation (-0.871 + 1.016); aero term not attributed -> T31 | split the flexible-minus-rigid thrust and power / torque delta gap (ours run 11780239 vs OpenFAST + SONATA) into method terms by feeding four mean deformation fields to our BEM statically (same BEM settings as the run): our coupled shell field, BeamDyn linear under our loads, BeamDyn nonlinear under our loads, the OpenFAST coupled field; terms = structure model (shell vs beam), geometric nonlinearity, load feedback, aero model (our BEM vs AeroDyn on the same field); tool closure (static BEM on our mean field vs the coupled means) reported first; every term in pp of rigid and in MN / MW; the implementation evidence that exists for each side cited, nothing new claimed
- T29 | S11 | worker | done (L87; 41680b8e cases + docs, run template and scripts in the L87 commit) | the code default is already reference coordinates (config.py:443, `kg_use_deformed_coords: bool = False`); the L5 case files opt in to true: set the L5 cases (cases/l5_twoway_rated, cases/l5_oneway_rated, solid and smoke) to false, report every consumer of those files (tests, registry rows, run scripts), leave the non-L5 case YAMLs that set the key (tests/IEA15MW/...) untouched, and fix the docs (solvers.md key description with the L84 evidence; the F_cf deformed-coordinates statement of teoria_formulacion_fsi_rotor.md vs the code)
- T32 | S15 S5 S14 | worker | done (L106): run 11782182 COMPLETED 4:42:10, read 11782722; gravity moves the last-revolution means by <= 0.1 pp / 0.015 MW / 0.014 m and adds a 1P fluctuation (edge 1.29 m, flap 0.64 m, tip torsion 0.50 deg amplitude) | the T26 Zhou-configuration flexible run 11781410 repeated with gravity ON in the solid, everything else identical (new default-off knob GRAVITY=true of scripts/slurm/l5_t26_run.sbatch; case read back in logs/l5_twoway/t32/README.md); reads as T26 plus the per-revolution fluctuation of tip flap / edge / torsion (min / max / peak-to-peak / 1P amplitude), because Zhou attributes the fixed-condition fluctuations to gravity (L98); ours-with-gravity vs ours-without (11781410) and vs both rows of Zhou Table 4 (ALM-GEBT, Present) and Table 6 (fixed condition)
- T33 | S15 S5 S6 | worker (another agent, in parallel; not T32's) | measured (L101): structural field converged N20-N30; production (skin_arc) twist band at 0.8 R is a point read on the TE-panel onset / ring-irregular zone; loads band of the production twist inside 0.2 pp (-0.056 / -0.047 pp); estimator choice moves the delta by more than 1 pp; user decision on the options pending | twist diagnosis before T6 closes: why the production twist at 0.8 R and the rigid-slab twist at 0.8 / 0.95 R fall outside the N20-N30 band (L74, L97) while means, deltas and flap are inside, and why the two estimators disagree
- T35 | S16 S5 S6 S15 | worker | measured (L102): the static proxy closes on N20 / N30 (rel. L2 of U 1.1e-05 / 2.0e-06); N40 built (gate passed) and read: the TE-panel mode does NOT converge N20 -> N30 -> N40 (chord-line rotation N40 - N30 +0.22 to +0.54 deg at z 93-96 m, panel residual at r/R 0.822 141.8 -> 150.8 -> 181.0 mm) and the production twist at 0.8 R (-2.162 / -2.040 / -2.110 deg, N30 - N40 -3.3 %) and in the tip strips is outside the S6 band; seam flaps and webs converge; loads band 0.154 / 0.103 pp inside but growing; N40 outboard of z 95 m is span-2.6x / chord-1.3x refined | does the trailing-edge-panel mode whose onset sits at r/R 0.80-0.82 (panel residual 43 -> ~145 mm; chord-line rotation N20 - N30 -0.28 deg at 0.8 R) converge with refinement, and does the production (`skin_arc`) twist at 0.8 R and in the tip strips converge with it; separate "the field has a mesh-dependent TE mode" from "the rings are irregular" | (a) static proxy first: one-way static solve of the production operator (K + K_G + K_SP, clamped root, centrifugal state as production builds it) under the frozen mean aerodynamic nodal loads of the coupled runs 11780239 (N20) and 11781412 (N30) must reproduce their stored coupled mean fields (flap, web / cap rotations, TE panel residual, production twist profile); if not, stop and report (only a coupled N40 run answers it); (b) if it closes: N40 mesh (same mesher configuration as the runs; quality gate, counts, ring regularity), the same proxy on N40 under the same loads (conservative mapping, force and moment before / after), read with tools/l5tw_t33_twist_diag.py on N20 / N30 / N40; (c) verdict per quantity under the S6 band on the N30-N40 pair, trend over three meshes, whether the 0.8 R excursion follows the ring-irregular zone or the TE-mode onset; N40 is outside the range declared valid for ring-based BEM quantities (odd/tasks/gmsh-chord-scaled-mesh.md L61, L68); no src/ or crates/ change
- T36 | S5 S6 S15 | worker | measured (L103): the TE-panel mode exists because the production projection loads the panel (cap-only loads: residual 141.8 -> 9.3 mm, 89 % / 92 % of the N20-N30 / N30-N40 steps vanish) but the growth is not the node-weighting of the rule (area-weighted: same +5.6 %), the smooth-load panel compliance is converged (<= 1.1 %), K_G + K_SP amplify the aero-driven residual x1.99 / x2.05 / x2.31 and K_eff has one negative eigenvalue at N40 at the web end z 112.0-112.5 m (not the panel); layup field mesh-consistent; no single cause isolated for the growth | find the CAUSE of the trailing-edge-panel mode that grows with refinement (residual at r/R 0.822 141.8 -> 150.8 -> 181.0 mm, chord line, loads band step 0.035 -> 0.148 pp): H1 load introduction (share of the strip load on the TE panel nodes; same force and moment on the cap nodes only), H2 operator (inertia of K_eff / K, K only, aero alone, centrifugal alone, local compliance), H3 panel model (thickness, core, as-built per element), H4 mesh anisotropy (aspect, warping); static proxy on N20 / N30 (and N40 where affordable); options for the user, nothing decided, no production change
- T37 | S5 S6 S10 S15 | worker | measured (L104): a cambered thin-airfoil pressure law with the strip's own polar cm puts 0.350-0.365 of the strip force behind the trailing web, production 0.315-0.374 (T36's 0.22 was the flat plate); no pressure-law load introduction (flat plate p, cambered q, spanwise-interpolated u / v, area-weighted w) gives a mesh-converged TE residual, chord line or production twist at 0.8 R / tip under S6; the strip-edge steps do not drive the response; K only converges (<= 2.6 % per step), K_eff does not: the K_eff / K amplification 1.97 / 2.04 / 2.24 grows, jumping at N40 where K_eff has a negative eigenvalue (not separated) | load introduction as a chordwise pressure-difference law (production path documented path:line; thin-airfoil flat plate and cm-matched variants conservative in force and moment; spanwise linear interpolation; area-weighted on N40) in the static proxy on N20 / N30 / N40, steps against S6, K_eff amplification, the BEM delta, references of the Log next to the twist rows without a verdict; options for the user, nothing decided, no production change
- T34 | S5 S11 | worker | done for the run part (L107): HEAD fdf6a682 run 11782193 COMPLETED 5:27:23 vs 11780239: 16 / 16 quantities IDENTICAL under the pre-set 1e-4 criterion, no S5 verdict changes; NOT bit-identical per window; suite part read (L117): attempt 3 (11783533) ran all 2369 tests: 26 failed all KNOWN-RED, 0 NEW-FAIL, 0 ERROR, 2304 passed, 12 xfailed, test_blade_modal_gap_converges_with_mesh PASSED; its 11 NEW-SKIP were environmental (9: no git on sdumont6275) or missing artifacts (2) and pass in --only re-measures; 2353 of 2369 tests have a result, the 16 registered known-skips have none, no single run has check[full]: OK; user decision (L119) "3- vamos con b. cuarta corrida completa": attempt 4 = job 11785229 (sequana_cpu, --ntasks=16 --nodes=1, 8 h, --exclude of the two nodes without git, which is node-local /usr/bin/git only, no shared install; fail-fast guard if git is missing; artifacts in the clone) SUBMITTED, PENDING, NOT read: closes the suite only if it ends check[full]: OK with 0 NEW-FAIL and 0 NEW-SKIP, and the 16 registered known-skips keep no result either way | HEAD reproduction of the frozen-snapshot two-way run (does the committed tree give the L5 numbers) and the full suite on the same commit (logs/l5_twoway/t34/{README.md, table.md})
- T38 | S17 S5 S12 S13 S14 | worker | measured (L116), scan SUBMITTED (L118): user option (a), OLAF WingRegFactor / WakeRegFactor scan on the rigid blade at 6 D, 7 points (2 cited + 5 new), 10 new cases, jobs 11785240 (rigid) and 11785241 (twin) sequana_cpu_bigmem PENDING at submission; no scan number yet, the three NOT DECIDED rows of L116 (rigid thrust, rigid power, tip flap) stay open until the harvest is read with the rule fixed in README 13.4; the L116 verdicts of the other rows stand. L116: wake series complete to 8 D in both regularisation sets (last step 0.13 / 0.12 pp of the delta power, 0.36 / 0.28 pp of the rigid power); S17: flex-minus-rigid thrust DOES NOT (fluid -0.15 / -0.61 of +2.34 pp, wrong direction), flex-minus-rigid power DOES NOT (+1.11 guideline / -1.36 Zhou's set of +3.39 pp: at most a third, sign set by the regularisation), flexible power DOES NOT (+1.46 best set of +5.54 %), tip edge DOES NOT (<= 30 % of 0.194 m), tip twist DOES NOT (wrong direction), rigid thrust / power NOT DECIDED (+1.62 / +4.34 % guideline vs -0.69 / -2.84 % Zhou's set at 8 D against gaps +0.57 / +1.77 %: the regularisation sets the sign), tip flap NOT DECIDED (+0.114 / -0.344 m against +0.065 m); twinc (twin from the coupled shape) does NOT bound the twin-vs-coupled offset: 1.39 / 1.22 pp against 0.95 / 0.76 pp, mechanism open; coupled flexible OLAF at a converged wake not run (needs go-ahead) | does the fluid model (BEM vs vortex wake) explain the gap to Zhou 2025: OpenFAST v5 BEM vs OLAF on the same BeamDyn structure (fixed-geometry twin), digitised Fig. 10 / 11, Zhou's loads on our shell, Chuang et al. 2025, T30 / T31 restated; logs/l5_twoway/t38/README.md
- T39 | S5 S6 S10 S15 | worker | measured (L109): K_G alone is the x2 amplification of the aero-load TE residual (K_SP x1.00); the production prestress is tension + shear in the TE panel and reproduces the production K_G (3e-10 to 9e-9); the TE band has a linear buckling mode at z 95.4 m (the end of the yaml's foam core) with lambda_cr 1.545 / 1.490 / 1.415 (N20 / N30 / N40), 1 / (1 - 1/lambda_cr) 2.83 / 3.04 / 3.41 against the measured 1.99 / 2.05 / 2.30; the web end buckles at lambda 1.31 / 1.23 / 0.60 (the N40 negative pivot, K + K_G only); core end and thinning are in the windIO yaml | is the growing TE-panel response the near-buckling of a thin prestressed panel (suspect units and signs of the prestress first): K, K + K_G, K + K_SP, K + K_G + K_SP under the aero load; the prestress the production K_G uses in z 88-100 m (sign, magnitude, hand estimate, convergence); linear buckling, global and restricted; the as-built TE layup against the yaml read directly; verdict, options for the user, nothing decided, no production change
- T40 | S5 S6 S10 S15 | worker | decided (L120, user 2026-12-13 "2- vamos con tu recomendacion" = the parent's recommendation, option 1): the skin-ring twist (production estimator) stays the BEM input, no production change; LIMITATION DECLARED, not a pass: the production twist at 0.8 R is not mesh-converged over N20 / N30 / N40 (it contains the TE-panel response, K_G-amplified, panel at >= 75 % of its linear buckling load, ccx N20 lambda_cr 1.337 vs ours 1.545, converged lambda_cr not obtained), so the S6 N20-N30 band at 0.8 R stays OUTSIDE by decision; loads consequence of the production twist band -0.056 / -0.047 pp (T33, L101), inside 0.2; measured before the decision (L110): TE prestress (tension + shear) confirmed in CalculiX S8R, z 89-95 m section force closes to 0.975-1.010 (the L109 mismatch was the estimator), K_G for shear and tension + shear second order to the closed form, N40 web-end lambda 0.598 removed by floor 0.005; NOT shown: converged lambda_cr, nonlinear pre-buckling, the twist effect of the web floor; options 2, 3, 4 not taken | independent arbiter for the central claims of T39: CalculiX S8R on the same shell model (*STATIC CENTRIF 7.56 rpm, then *BUCKLE) on N20 and N30 against our prestress element by element and our buckling factors and mode places; section-force closure at every cut with an estimator that does not depend on the mesh rows; a closed-form K_G check with shear and tension + shear (a script, none exists in tests/); the web free end as a mesh question (mode wavelength in elements, web_min_thickness 0.001 / 0.002 / 0.005 on N40, static / eigen only); verdict, options for the user, nothing decided, no production change

## Log

- L1 (2026-12-04, user) "mientras espermaos vamos a planificar L5, porque one-way? tenemos alguna referencia one-way para comparar? me gustaria ir directo a two-way"
- L2 (2026-12-04, parent + user) Parent: one-way separates the error sources (structure, load transfer, feedback). There is no
  published one-way reference; the reference is built (BeamDyn alone under the same loads), and most of it already exists
  (l3-v2 T55/T57/T64/T66: vs linear deck BeamDyn flap -3.5 %, edge +17-18 %, twist -20/-23 %; shell tip twist vs SONATA
  +2.7 %). Two-way risks: the OpenFAST flex reference uses the deck, whose elastic twist is ~20 % below SONATA on the same
  yaml; our BEM gets deformed twist and radius but not the deformed flap slope / precurve that AeroDyn uses. User choices:
  S2, S3, S4.
- L3 (2026-12-04, T3, worker) OpenFAST two-way with a SONATA BeamDyn blade (variant: SONATA own TE adhesive,
  logs/l3v2/p7n71/sections/sonata_yaml.json, K and M from the same run; "yaml as written" not run: its as-written TE is
  ill-posed, l3-v2 L118). Writer tools/l5tw_t3_blade.py, test RED (import) -> GREEN 6 passed. BeamDyn-alone sanity
  SONATA vs deck: 1F 0.513 vs 0.545 Hz (-6.0 %), 1E +1.3 %, 1T -0.4 %, tip twist under tip torque +5.9 %, tip edge
  under tip force +17.7 % (static twist depends on BeamDyn order/refine because GJ falls to 7e4 N m2 at the tip; the
  ratio is stable 1.056-1.059; L9 settings kept). Means, last revolution (t 52.06-60 s), drift <= 0.16 %, no
  instability: SONATA flex P 15.311 MW, thrust 2.1843 MN, torque 19.340 MN m, tip flap 15.035 m, edge -1.567 m, tip
  rotation -3.995 deg; deck flex reproduces L9 exactly; rigid identical for both blades (P 15.740, thrust 2.476,
  torque 19.880; 4 printed digits, +/-0.03 pp). Flexible minus rigid: SONATA power -2.73 %, torque -2.72 %, thrust
  -11.78 %; deck -2.47 / -2.46 / -11.72 %. The input changes the thesis delta by 0.26 pp of torque; tip flap +3.1 %,
  edge +18.3 %, tip rotation +7.6 % (outside 5 %). Cost: 132 + 99 CPU-s, login node. logs/l5_twoway/t3/.
- L4 (2026-12-04, T4, worker) Our two-way feedback gives the BEM only (r_def, twist_def) (fsi_participant.py:857-950;
  out-of-plane u enters only through the axial span shortening, :952); `_rebuild_bem_solver` keeps the reference
  prebend (:1188, :1239); engine.py:278-283 passes precurve = -prebend, sweep not passed. Channel = deformed
  out-of-plane axis (prebend + flap, flap + downwind) fed as precurve, twist and radius untouched. Rated, % of rigid
  (thrust / torque=power): OpenFAST flex-rigid -11.72 / -2.49; channel, our BEM, OpenFAST field +2.27 / +2.32; shell
  field +2.23 / +1.91; channel in AeroDyn (BlCrvAC + BeamDyn key points, zero-shape control 0.002 %) +2.61 / +3.33.
  Our twist+radius only (today's two-way) -13.21 / -4.85; plus the channel -11.33 / -2.69. The channel is -134 % of
  the torque/power delta: without it our two-way would report about -4.8 % torque where OpenFAST has -2.5 %. Our BEM
  gets 87 % of AeroDyn's thrust effect and 70 % of its torque effect (cause not isolated; cant twist term absent is a
  candidate). Edge channel (1.3 m): AeroDyn +0.69 / +0.89, ours -0.67 / -2.05 (sign disagrees, 2.3x): unresolved, no
  sweep feed before arbitration. Worker recommendation: implement the flap channel (precurve = prebend + u_perp per
  strip, no double counting of the axial shortening). logs/l5_twoway/t4/.
- L5 (2026-12-04, T1) T20 second submission 11771335-38 failed: (i) tools/l5_oneway_bd_parity.py DECK_DIR points at
  $SCRATCH/ofruns, which no longer exists (deck key points read even without --bd); now overridable by IEA15_DECK_DIR,
  set by the sbatch to the tracked official copy (key points identical to the run deck); (ii) N25 rejected by the mesh
  quality gate (min_angle_below_limit 2): N25 is not admissible; gate not touched, N26 tried instead. Third submission
  11771399-402.
- L6 (2026-12-04, user) "implementalo". Parent: T7 opened (S7). Implemented in a separate worktree
  (../fem-shell-t7, branch feat/l5-flap-channel) because the full suite SLURM 11771298 measures the live tree.
- L7 (2026-12-04, T1 = l5-one-way T20 RESULT) SLURM 11771399-402, frozen b43aa73a src, gmsh AR 1, nodes 23070 / 38485 /
  61967 / 83953 (N15/N20/N26/N30), rated static one-way with the production loads (deformed = twist + radius feedback
  evaluated once, no flap channel). Band (L48, declared before reading): |q(N)-q(N30)| <= 1 %, deltas <= 0.2 pp.
  Values N15 / N20 / N26 / N30, wall-flow (min-norm):
  * tip flap 16.849 / 16.810 / 16.793 / 16.791 m: N20 +0.11 % (0.10 %) -> CONVERGED at N20.
  * tip edge 1.5662 / 1.5649 / 1.5639 / 1.5637 m: N20 +0.08 % (-0.02 %) -> CONVERGED at N20.
  * W = 1/2 f.u 2.8027 / 2.8000 / 2.7989 / 2.7978 MJ: N20 +0.08 % (+0.11 %) -> CONVERGED at N20, monotone.
  * twist at r/R 0.95 (strip read, linear interpolation, R 120.97 m) -3.438 / -3.850 / -3.822 / -3.667 deg: N20 -5.0 %,
    N26 -4.3 % (min-norm -3.060 / -3.274 / -3.298 / -3.212: -1.9 %, -2.7 %) -> NOT converged, non-monotone; reported on
    N30 with mesh band 0.18 deg wall-flow, 0.06 deg min-norm (N20-N30). r/R 0.95 = z ~111 m sits in the o3 z > 110 band.
  * deformed-minus-rigid torque (= power) -4.629 / -4.988 / -5.136 / -4.875 % (min-norm -3.542 / -3.657 / -3.734 /
    -3.640): N20 -0.11 pp passes, N26 -0.26 pp fails; thrust -10.118 / -10.448 / -10.733 / -10.309 % (N26 -0.42 pp).
    Wall-flow deltas NOT demonstrated converged (non-monotone, the finer N26 outside the band); mesh band 0.26 pp
    torque, 0.42 pp thrust. Min-norm deltas converged at N20 (<= 0.10 pp; N26 0.09 / 0.19 pp).
  Reading: displacement and energy converge; the twist READ does not (l3-v2 L121: BeamDyn moves <= 0.08 deg across N,
  the scatter is the shell section-rotation read), and through the twist feedback it carries ~0.26 pp of torque delta
  scatter, ~10 % of the thesis quantity (OpenFAST -2.5 %). N25 rejected by the mesh quality gate (L5). Mesh for L5: N20
  for displacements and W; twist and deltas quoted with the band above until the twist read is made mesh-robust.
  logs/l5_oneway/t20/summary.json.
- L8 (2026-12-04, T7, worker, worktree ../fem-shell-t7, commit b290d617) `BEMConfig.deformed_precurve` (default false).
  With it on, `_compute_deformed_prebend` feeds prebend_k + mean(u.n) per strip (n = `_normal_dir`, downwind = flap +;
  engine passes precurve = -prebend, so downwind flap -> more negative precurve); r_def keeps the axial displacement
  and the second-order shortening, the fed prebend is the transverse coordinate (no double count; derivation in the
  docstring); edge/sweep and axial not fed. RED on HEAD 6/6 (rigid coning beta 0.02 misses precone + beta by 6.0e-3),
  GREEN 6/6: thrust 1e-5, torque 1e-4, per-strip <= 6e-4 of peak vs tolerance 3 beta^2 = 1.2e-3 (strip 0 excluded,
  hub-loss singularity, 0.7 % of peak). Key off bit-identical to HEAD (18 cases, SHA-256 of Np, Tp, T, Q, P).
  Acceptance through the production `_compute_forces`, OpenFAST flex field, 36-azimuth mean: with channel thrust
  -11.326 %, torque/power -2.686 % vs L4 -11.33 / -2.69 (0.004 pp); without -13.212 / -4.846 vs L4 -13.21 / -4.85;
  production radius path -11.323 / -2.682 (<= 0.008 pp). Checks: new 8 passed, test_bem_fsi_deformed_geometry 12
  passed, quick OK, tests/validation/bem + rotor all passed except the 4 documented reds (force_projection_load_frame
  x3, wall_flow_activation falls_back; identical on HEAD, untouched code). Open: the channel's torque effect is 0.7x
  AeroDyn's (L4); the shell field run (two-way) is T5.
- L9 (2026-12-04, T2, worker, SLURM 11771630 sequana_cpu 8.5 min, commit 3935cb96 tools/l5tw_t2_{run,verdict}.py)
  One-way gate b on gmsh N20 AR 1 (frozen b43aa73a src; shell numbers equal the T20 N20 json to 8e-15). BeamDyn linear
  static under the same binned production loads, deck and SONATA blade (T3, only the properties block replaced).
  rel = shell/BD - 1, deck / SONATA; wall-flow (min-norm):
  * tip flap 16.810 m vs 16.850 / 17.509: -0.24 % / -3.99 % (-0.23 / -3.98) -> PASS.
  * tip edge 1.565 m vs 1.398 / 1.664: +11.95 % / -5.94 % (+12.70 / -5.29) -> RED: vs the SONATA arbiter the shell is
    5.3-5.9 % stiffer in edge, just outside 5 %; mesh converged (0.08 %); model form (L3 declared EI_edge residual).
  * twist at r/R 0.95 -3.850 deg vs -2.997 / -3.045: +28.5 % / +26.5 %, delta -0.81 deg vs SONATA, 4.5x the L7 mesh
    band (min-norm -3.274: +5.34 % / +3.45 %, delta -0.11 deg, above its 0.06 deg band) -> RED wall-flow; min-norm
    passes vs SONATA only within 5 % but outside its mesh band.
  * twist profile r/R <= 0.95 (47 strips, relative L2) 53.7 % / 48.9 % (43.8 / 36.4) -> RED: shell twist ~0 inboard of
    r/R 0.6 where BeamDyn has -0.2 to -0.8 deg, overshoot outboard (peak 1.45 deg at z 105, o3 band 0.5 deg there),
    back near the tip; not mesh (<= 0.18 deg), not input (deck vs SONATA 1.6 % at r/R 0.95); the alternative shell
    reads (tangent_def best) leave 35-43 %. Cause NOT isolated (shell twist read, shell section kinematics, or the
    BeamDyn phi_z definition under bending). Deck vs SONATA BeamDyn: flap +3.9 %, edge +19 %, twist 0.95R +1.6 %.
  Tests 13 passed (written after the code, no RED). Consequence: the twist that feeds the two-way BEM disagrees in
  shape with both BeamDyn references; it is the channel of the thesis quantity, so its torque/power sensitivity and its
  cause come before T5.
- L10 (2026-12-04, user) "Sensibilidad primero, después la causa (Recomendado)". T2 sensitivity (worker, c4b8f43a,
  tools/l5tw_t2s_*.py, 9 tests RED->GREEN; logs/l5_twoway/t2s/): production BEM, twist-only, shell twist replaced by
  BeamDyn phi_z (production sign theta = ref - omega_mesh). Change of the two-way delta (pp, torque = power / thrust),
  vs SONATA: wall-flow +0.945 / -0.462, min-norm -0.618 / -2.684; vs deck +0.78 / -1.05 and -0.77 / -3.25. By span
  (vs SONATA, torque): r/R 0.6-0.95 carries >= 76 % (wall-flow +0.975, min-norm -0.469), inboard < 0.6 is thrust only
  (-0.5 pp), tip > 0.95 <= 0.09 pp torque. Reading: the twist red is worth 0.6-0.95 pp of torque (2.4-3.6x the L7
  mesh band, 23-35 % of the OpenFAST -2.72 % delta) and its sign flips with the load realisation: wall-flow and
  min-norm shells differ by 1.40 pp of torque, more than either gap to BeamDyn (cf. l5-one-way S6 load-introduction
  band +1.39 % torque). The dominant twist uncertainty is how the sectional aero load (forces + pitching moment) is
  introduced into the shell, region r/R 0.6-0.95. Twist-only, first order; not additive-proof with radius and the T7
  flap channel. Next: the cause (user L10).
- L11 (2026-12-04, T2 cause, worker, SLURM 11771667/80/79 sequana_cpu, tools/l5tw_t2c_*.py, 16 tests written after
  the code; logs/l5_twoway/t2c/). Correction to L9: its BeamDyn reference was scale 1 = geometrically NONLINEAR, not
  linear. Per 0.5 m strip the production load is split into (a) force at the reference axis, (b) pure couple of the
  strip moment, (c) zero-resultant residual (shell a+b+c = full to 1e-11 m). Twist deg at r/R 0.6 / 0.8 / 0.95, N20,
  SONATA BD: full shell wall-flow +0.07/-1.74/-3.85, min-norm +0.03/-1.36/-3.27, BD lin -0.29/-1.38/-2.47, BD nl
  -0.62/-1.98/-3.17; (a) shell +0.60/-0.38/-2.48 (both), BD lin +0.28/-0.47/-1.60, BD nl -0.10/-1.16/-2.37; (b) shell
  -0.57/-0.97/-0.78 vs BD -0.57/-0.90/-0.88 (L2 5.6-6.1 %; shell GJ 0.94 of SONATA, consistent with S-1); (c) wall-flow
  +0.05/-0.39/-0.59, min-norm ~0. Cause: (1) torque channel is NOT the cause (<= 0.095 deg); (2) linear shape gap is
  the force channel (a), shear-centre type, inboard consistent with the l3-v2 L118 taper gap, outboard (z > 85) not
  explained; (3) BeamDyn geometric nonlinearity in channel a is -0.38/-0.69/-0.78 deg, absent from the linear shell
  static solve (16.8 m tip flap); (4) the wall-flow vs min-norm spread is 101 % channel (c), a zero-resultant load whose
  twist is section distortion (reads disagree 0.76/2.33 deg at 0.8/0.95), not torsion; min-norm = strip resultant at
  the axis is the realisation closest to how BeamDyn/AeroDyn introduce the load. Read check: at 0.6 all rigid-exact
  reads agree (0.09 deg), the inboard gap is deformation; at 0.8 the gap sign depends on the read; at 0.95 the
  overshoot sign is robust, size read-dependent. Shares stable across N15/N20/N30 (gap 42 % a / 1 % b / 57 % c).
  Open: which twist definition is aerodynamically right; whether the wall-flow residual is physical (needs a
  CalculiX/solid reference under the same pressure); channel a beyond z 85.
- L12 (2026-12-04, user) "Min-norm principal, wall-flow como banda (Recomendado)": every L5 number uses the min-norm
  realisation; the wall-flow difference is reported as the load-introduction band; the solid arbiter of the wall-flow
  residual is future work. "Medir si el solver no lineal sirve (Recomendado)": T8 opened. Parent: T7 cherry-picked
  onto feat/windio2-support (fe4c1789). Full suite 11771298 ended OUT_OF_MEMORY after 4 h 32 (2 oom_kill events, 2
  tests errored as infrastructure); its known-red/known-skip record is NOT accepted (kept as
  logs/check/known-*-full.oom-11771298.txt); resubmitted with --ntasks=12, 8 h, on fe4c1789: SLURM 11771736.
- L13 (2026-12-05, T8, worker of 2026-12-04 + parent read; tools/l5tw_t8_{core,run,strip,report}.py, 21 tests pass,
  scripts/slurm/l5_t8_nl.sbatch; logs/l5_twoway/t8/run/; SLURM 11771823 diag, 11771843 N8 all; 11771749/50/92
  cancelled, N20 has no result). Method: clamped rotating blade, total-Lagrangian Rust path, residual
  f_int(u) - f_cf0 + K_SP u - lambda f_aero (assemble_fint / assemble_kt, full Newton, MUMPS), dead min-norm load,
  channel a (strip force at the axis) and full; plus an initial-stress (K_G) fixed-point update; BeamDyn nl at the
  same scales. Gmsh N8 only (11095 nodes): a coarse mesh, so every number below is a point, not a converged result.
  * TL Newton converges to lambda 0.04 (5-6 its) and fails at 0.05 (12 its, residual oscillates 3.2 / 9e-2 / 1.3,
    peak at the root node z -0.01); FD check of K_T 2.8e-8, smallest scaled eigenvalue K_T(0) 431.2 vs K_T(u*) 430.9:
    not a tangent error, not a loss of definiteness. Rated load not reachable.
  * In its converged range (lambda 0.01-0.02, tip flap <= 0.37 m) the per-unit-load twist at r/R 0.95 already moves
    -0.17 (parked) / -0.21 (rot) deg per 0.01 of load (channel a: parked -2.974 -> -3.145, rot -2.839 -> -3.050),
    while BeamDyn nl moves -0.77 deg over the whole 0 -> 1. Extrapolated it would be 10-20x BeamDyn's geometric
    effect at rated: not credible as beam-like geometric nonlinearity; cause not isolated (TL element vs the linear
    production element, Newton tolerance on a differential quantity, or real section distortion).
  * Linear limit: parked NL(0.01) vs the one-solve linear shell agrees in flap (6e-5) and extrapolates to the linear
    twist within 0.07 deg; rot extrapolates to -2.63 vs the production rotating linear solve -2.19 deg at 0.95
    (0.44 deg): the TL centrifugal pre-stress state is not the production K_G/K_SP state.
  * K_G fixed-point update to lambda 1 is not converged (last change 0.84 / 0.75) and gives tip flap 12.0 / 11.4 m vs
    BeamDyn 19.3 / 17.5 m, twist up to +16.6 deg: unusable.
  * BeamDyn reference effect (N8 loads, channel a, nl - lin at lambda 1), parked / rot: twist -0.39/-0.70/-0.77 and
    -0.38/-0.68/-0.75 deg at r/R 0.6/0.8/0.95, tip flap -0.82 / -0.65 m (consistent with L11 on N20).
  Reading: the existing TL static path does not deliver a rated nonlinear shell solution; making it do so is solver
  development (load control past 0.05, pre-stress consistency with production, a linear-limit element check), not a
  measurement. The alternative within T8 is to declare geometric nonlinearity with the BeamDyn nl - lin sensitivity.
  Separately: full suite 11771736 (on 953d0d7c) finished 22 failed / 2188 passed / 1 error in 5 h 25; the error
  (tests/test_rotor_inertial_fixes.py::TestFallbackAssemblerPropagation::test_rebuild_returns_assembler_instance,
  TypeError Node.__init__() 'id') makes check.sh exit 1, so its known-red/known-skip record is NOT committed.
- L14 (2026-12-05, user, on the T8 decision) "Pense que ya teniamos un solver no lineat. entonces lo que croe que
  tenemos que hacer es: 1- Otro ciclo corto de medicion antes de deicidir, segun tu misma recomendacion. 2- resolver
  con calculi no lineal y lineal y comparar, porque calculiz si puede resolver problema no lineal con nuestro modelo,
  daria una espectativa de que esperar y de la comparacion con beamdym. 3- implementacion de solver no lineal".
  Parent: the nonlinear solver exists (TL static path, StaticNonlinearSolver / assemble_fint + assemble_kt); L13 is
  that it does not reach rated on this blade. Opened T9 (diagnostic), T10 (CalculiX lin + nl), T11 (implementation,
  after T9/T10).
- L15 (2026-12-05, T9, worker, gmsh N8 11095 nodes, 11712 MITC4 + 115 MITC3, channel a, T8 loads; SLURM 11773559
  completed, 11773540/41/42 cancelled; tools/l5tw_t9_{core,run,report}.py, 10 tests written after the code; results
  logs/l5_twoway/t9/tables.md). (1) Parked linear limit: assemble_k (mitc4::compute_ke_global, mitc4.rs:1498) and
  assemble_kt (n_gamma_kt_global, mitc4.rs:1772) are different operators on this warped mesh (||K_T(0)-K||/||K|| 1.8e-2
  Frobenius, 99.7 % translation-translation) but the same smooth-load response (flap 6e-6, twist <= 2e-4 deg): SAME
  MODEL in the parked linear limit. (2) Rotating: production K + K_G(u_lin) + K_SP is reproduced to 5e-15; the TL
  centrifugal state has flap 0.392 vs 0.432 m; K_T(u0) + K_SP matches production in flap (16.972 vs 16.965 m) but
  recovers only +0.19 deg of the rotating twist stiffening at r/R 0.95 where production gives +0.675 and BeamDyn +0.72:
  the TL tangent's pre-stress under-delivers torsional stiffening (cause in K_sigma / K_L not isolated). (3) Parked
  twist at 0.95 per unit load -2.8763 / -2.9139 / -2.9742 / -3.1454 at lambda 0.001 / 0.005 / 0.01 / 0.02, intercept =
  K_T(0) response, tolerance 1e-10 changes it 4e-7 deg: a real nonlinearity OF THE TL MODEL, slope about -11 deg per
  unit lambda (10-20x BeamDyn over the whole range); rotating slope -16 to -19. (4) The L13 "root node" peak was a
  clamped-DOF reaction (wrong attribution). The failure is on free loaded nodes at z 92-114: max nodal rotation 0.092
  rad at lambda 0.04 and 0.128 rad at 0.04875, localised at z 104-107, while tip flap is only ~0.75 m; backtracking
  line search stalls (residual 0.18-0.20 down to step 1/128); sub-steps reach 0.04875 and fail at 0.05 from two
  starts: a barrier at lambda ~0.049, not a step-size or globalisation problem. Reading: localised rotations of
  0.13 rad under a near-linear global state are not beam-like physics; most likely a TL element/rotation defect, to be
  confirmed by the smallest eigenpair of K_T near 0.049 (open gap) and by T10 (CalculiX NLGEOM).
- L16 (2026-12-05, T9 eigen gap, worker, SLURM 11773614 15 min, gmsh N8 parked channel a; tools/l5tw_t9_{eig,
  eigreport,linfield,shape}.py, 18 T9 tests written after the code; logs/l5_twoway/t9/eig_summary.md). 8 smallest
  eigenpairs of the symmetrised K_T (SLEPc shift-invert): no eigenvalue goes to zero up to 0.04875 nor at the failed
  0.05 iterates; global flap/edge w^2 10.5 / 18.5 unchanged. Correction to L13/L15: the "431.2" smallest scaled
  eigenvalue was an unconverged 6-step inverse-power quotient; the true one is 5.3e-8 and moves +0.7 %. What softens
  is a local group: modes 5-8 w^2 802 -> 551 -> 429 (-45/-50 %) from lambda 0 to 0.04875, 92-97 % bending rotation,
  0 % drilling, z 96-117. Rotation core at 0.04875: 0.128 rad at z 107.2 vs ~0.02 rad global slope, 158 nodes z
  97.9-115.0, ~265 elements, 98 % bending rotation, aft 10 % of the chord (trailing edge), median skin 2.0 mm; no
  enrichment on warped quads, web junctions, MITC3 or ply drops; load not concentrated (core carries 0.9 %).
  Core |theta_NL| / (lambda |theta_lin|) 1.30 / 1.47 / 1.55 at 0.04 / 0.04875 / 0.05, whole mesh 1.0000. The LINEAR
  shell field per unit lambda already has theta_max 1.84 rad at z 100-115: at rated the linear solution rotates the
  thin outboard TE panels by ~105 deg, so it is locally invalid there while the global quantities are linear.
  Reading: not a limit point and not a drilling/mesh artefact; local bending of thin outboard TE skin panels under the
  distributed nodal load, the same region and family as the TE hinge of gmsh-chord-scaled-mesh L33-L36 (z 95.6-117)
  and the section distortion read as twist (L11 channel c). Newton fails with a regular tangent: strongly curved
  local residual. Open: physical panel response vs TL accuracy limit at ~0.13 rad (only T10 CalculiX NLGEOM arbitrates);
  how much of the L5 twist read at r/R 0.8-0.95 is TE panel distortion rather than section rotation.
- L17 (2026-12-05, user) "hay unas ramas nuevas de entre ayer y hoy con cambios que pudieran resolver o tener que ver
  con lo que estamos descubriendo ahora". Parent survey: origin/feat/gmsh-mesh-quality 562b35a0 (gmsh tip cap, default
  tip_cap True, web-aware inset, measurement-only quality report; no Rust change), origin/fix/ply-stress-span-frame
  (ply stress recovery in laminate axes = post-processing only; refuse trailing_edge_adhesive / web flanges, which the
  official yaml does not declare; tools/l3_te_closure_sensitivity.py: gelcoat-band fill acts at eta >= 0.85, GJ +6..10 %,
  EI_edge +2.2..3.1 %), feat/l5-flap-channel = T7 already in. Only the tip cap can touch the z 98-115 region. User
  choice: "Medirlo ya en un worktree (Recomendado)" -> T12.
- L18 (2026-12-05, user) "se hicieron cambios de arreglos en la tapa de la malla que tenia errores". Parent: origin/
  feat/gmsh-mesh-quality advanced to 95e9904b "fix(mesh): gate the final blade mesh and build the tip cap on the final
  coordinates" (the 562b35a0 cap, built on the outer mould line, had on IEA-15 N20 2 inverted elements, AR up to 38.5,
  a 3.6 deg angle next to the TE at the mid-surface; new final_quality_gate on skin, webs and cap; anchors and the
  nonlinear solver not run by its author). T12 steered to a 95e9904b snapshot; 562b35a0 tip-cap numbers are void.
- L19 (2026-12-05, user, verbatim) "tengo que salir, te dejo a cargo, toma todas las desiciones basado en tu mejor
  criterio, si es necesario remide todo antes de cerrar nada, implementa todas las correcciones necesarias, tu mision
  es entregarle el framework validado". Parent decisions: (1) T5 launched now on HEAD src (no tip cap), independent of
  the nonlinear thread; rerun if T11 or the tip-cap integration changes src or mesh. (2) Suite setup error fixed
  (5633bb68, fixture Node(coords)); the full-suite record is re-derived at the end, once src is final, because
  check.sh tests the live tree. (3) The 11771736 registry edits were reverted (recorded with the setup error).
- L20 (2026-12-05, user, verbatim) "el rotor inercial con el solver inercial fue deprecadp, solo tenemos fisica
  corrotacional aceptablemente validada". Parent: LinearDynamicFSIRotorInertialSolver now emits a DeprecationWarning
  naming the corotational solver; its two inertial-specific fallback tests removed (one hollow, revived by 5633bb68);
  shared corotational helper tests kept (ccaea5b6, RED->GREEN, quick OK, native assess medium, review not due).
- L21 (2026-12-05, user, verbatim) "otra recomendacion es que tambien puedes hacer FSI utilizando calculix precice que
  ya esta compilado en alguna parte del sistema, para validar" and "te dejo a cargo ahora voy a salir". Parent: T13
  opened, launched once T10 delivers the CalculiX shell export and its element choice.
- L22 (2026-12-05, T10, worker; ccx 2.20 venv/bin/ccx_i8 (linear) and ccx_i8_pardiso (NLGEOM); gmsh N8 (cache
  0ab9c58d) and N20 (38485 nodes); T8 loads, clamp and strip read; CENTRIF 7.56 rpm about +y through (0,0,-3.97);
  tools/l5tw_t10_{core,run,probe,report}.py, 35 tests written after the code; logs/l5_twoway/t10/{N8,N20}/tables.md;
  SLURM 11773626 (parser crash), 27, 28 (OOM, 2 CPUs on the batch node), 77 (N8), 11773728 (N20 linear, sequana_cpu
  35 min; shell-linear and BeamDyn numbers merged from the OOM'd 11773628 JSON)). Element: S8R/S6 composite,
  plane-stress law (L3 S14); S8R 3D law differs 0.03 % flap / 0.07 deg twist (IEA-3.4 caveat immaterial on IEA-15);
  S4/S3 unusable (+629 % flap).
  * ccx linear - our linear shell, same mesh (tip flap / tip edge / twist 0.6, 0.8, 0.95 deg): N8 parked a +0.17 % /
    +0.26 % / +0.02, -0.02, -0.20; N20 parked a +0.02 % / +0.10 % / +0.004, -0.009, -0.033; N20 parked full +0.02 % /
    +0.09 % / +0.002, -0.016, -0.035. Our linear shell is VERIFIED against an independent code at N20 (<= 0.1 %,
    <= 0.035 deg). N20 rot a vs production K+K_G+K_SP -0.43 % / -3.71 % / -0.02, -0.13, -0.90; vs K+K_G (no spin
    softening; ccx *STEP,PERTURBATION has no K_SP) -0.39 % / -0.07 % / 0.00, -0.10, -0.86. Rotating twist OPEN:
    parked -> rotating shift at 0.95 is +0.7 deg for the shell (+0.675) and BeamDyn (+0.72), -0.2 deg for ccx.
  * ccx NLGEOM on the real composite model does not converge (first correction 11.7 m at an expanded node; lambda
    2.5e-7 converges to the linear flap): ccx fails when adjacent expanded shells differ in thickness (7339 sections);
    isotropic per-element thickness, 3D law, S4/S3, translation-only clamp, SPOOLES/PARDISO all fail; uniform 0.05 m
    converges quadratically; *NODAL THICKNESS ignored for COMPOSITE. Proxy: same geometry, uniform-thickness isotropic
    shell, E scaled to the shell linear tip flap (18.665 m per unit), parked N8 channel a, NLGEOM to lambda 1: nl - lin
    tip flap -0.672 m, edge -0.082 m, twist +0.006 / +0.025 / +0.055 deg; BeamDyn N8 -0.824 m, -0.007 m, -0.392 /
    -0.704 / -0.771 deg (N20 BeamDyn -0.826 m, -0.794 deg at 0.95). The proxy shell carries 82 % of the beam flap
    softening and none of the TL path's twist nonlinearity (L13), but has neither the layup bend-twist coupling nor
    the real GJ / shear centre, so its twist is not a reference.
  Parent decisions: (1) the nonlinear acceptance reference for T11 cannot be the real-layup ccx; the decisive check is
  our TL path on the SAME proxy vs ccx NLGEOM (T11a): if it matches, our TL implementation is verified and the real-model
  failure belongs to the thin outboard TE panels under nodal loads (L16); if not, the defect is ours. (2) T13 deferred:
  ccx-preCICE two-way could only run a linear ccx, whose rotating twist disagrees with both shell and BeamDyn.
- L23 (2026-12-05, T11a, worker; proxy N8 (cache 0ab9c58d) E 6.0370e10 Pa, t 0.05 m, nu 0.3, rho 1900, one-ply
  isotropic laminate through the production composite route; ccx decks regenerated with the T10 code (parked T10
  numbers reproduced exactly); tools/l5tw_t11a_{core,setup,ours,ccx,report}.py, 20 tests written after the code;
  logs/l5_twoway/t11a/tables.md; SLURM 11773837 ours 29 min, 11773846 ccx rotating 12 min).
  * Linear parked, ours - ccx S8R: tip flap -3.93 %, edge -1.81 %, twist -0.016 / -0.019 / -0.018 deg (vs +0.17 % on
    the real composite N8: a proxy-specific gap, cause not isolated).
  * Our TL march reaches lambda 1 (and 1.04) in 10 steps, 0 halvings, 3-7 Newton its: NO barrier at 0.049 on a
    uniform shell. The real-model barrier (L13-L16) is therefore not a defect of the TL code path; it belongs to the
    real model's thin outboard TE panels under the distributed nodal load.
  * nl - lin per unit load, ours/ccx at lambda 1 (A same E; B E scaled so the linear flaps match): tip flap D_ccx
    -0.672 m, ratio 1.22 (A) / 1.38 (B) (1.26 / 1.44 at 0.5); edge 1.01 / 1.12; twist 0.6/0.8/0.95 (D_ccx +0.006 /
    +0.025 / +0.055 deg) 1.22 / 0.78 / 0.80 (A). Field L2 distance 3.5 -> 4.3 % (A), 0.80 -> 1.05 % (B); work gap (B)
    +0.94 -> -0.03 %, nonlinear work reduction 4.7 % ours vs 3.8 % ccx. Rule declared before reading (floor = linear
    gap, band max(floor, 5 % |D_ccx|)): A 20/20 only because the flap floor 0.73 m exceeds the effect; B fails flap at
    every lambda (7.6-31x). Our geometric flap softening is 22-38 % larger than ccx's; which is closer is NOT
    established (MITC4 TL with its director update vs S8R expanded C3D20R; N8 is coarse for both).
  * Rotating proxy (one attempt): ours converges to lambda 1 (centrifugal 8 its, 5 steps, 0 halvings); centrifugal tip
    flap 1.766 vs ccx NLGEOM 1.816 m (-2.7 %); at lambda 0.01 flap -2.2 %, edge -0.9 %, twist -4..-7 %; increment
    q(1) - q(0.01) flap -0.205 vs -0.182 (+12 %), edge +1.4 %. Production K+K_G+K_SP and the TL tangent agree on the
    proxy (0.1 % flap, 1 % twist): the T9 real-model rotating twist under-delivery does not appear on a uniform shell.
    ccx linear perturbation (7.45 m) is its own outlier vs its NLGEOM (10.90 m): ccx limitation.
  Parent decision: refine before closing (AGENTS rule 3): T11b = the same proxy at N20, ours and ccx, parked to lambda
  1 (and the linear gap), so the 22-38 % flap-softening difference is either a coarse-mesh effect or a finding.
- L24 (2026-12-06, T11b, worker; proxy as L23 (E calibrated at N8), gmsh N8 / N15 (ours only) / N20; outputs
  logs/l5_twoway/t11a/{N15,N20}, trend.md; tools generalised in tools/l5tw_t11a_*.py + l5tw_t11a_trend.py, 25 tests
  written after the code; SLURM 11773878 ccx N20 21 min, 11773880 ours N15 19 min, 11773886 ours N20 28 min
  (11773879 cancelled, 2-CPU batch node)). All TL marches reached lambda 1 with 0 halvings; ccx 0 cutbacks.
  * Linear gap ours - ccx: N8 flap -3.93 %, edge -1.81 %, twist -0.016/-0.019/-0.018 deg; N20 -1.24 %, -1.04 %,
    -0.003/-0.004/-0.004 (closes from both sides: ccx 18.665 -> 18.401 m, ours 17.931 -> 18.056 -> 18.172 m).
  * Relative nonlinear tip-flap effect (q_nl - q_lin)/q_lin at lambda 1: ours -4.59 / -4.27 / -4.37 % (N8/N15/N20,
    non-monotone, ~0.3 pp band), ccx -3.60 / -3.50 % (N8/N20). D ratio ours/ccx at N20 lambda 1: flap 1.23 (A) / 1.28
    (B), edge 1.06, twist 0.6/0.8/0.95 0.89 / 0.64 / 0.65 (A; N8 was 1.22 / 0.78 / 0.80). Field L2 (A) 4.33 -> 1.96 %,
    work gap (A) -3.65 -> -1.74 %; (B) 1.05 -> 0.83 % and -0.03 -> -0.60 %.
  * FINDING: our TL path's geometric flap softening is 22-28 % larger than ccx NLGEOM and its twist increment 35 %
    smaller at 0.8-0.95 R on the converged mesh; the difference does not shrink with refinement (not a mesh effect).
    Which code is right is not established: needs a published reference.
  Parent: T11c opened (Sze 2004 benchmarks with tabulated references, ours and ccx; link to the documented-red
  UL-elastica accuracy case of AGENTS Suite state, which already flags TL/UL accuracy as open).
- L25 (2026-12-06, T11c, worker; tools/l5tw_t11c_{core,run,annulus,tube,report}.py, 13 tests written after the code;
  logs/l5_twoway/t11c/tables.md; SLURM 11773947 annulus TIMEOUT (40x4, 80x8 saved), 11773966 cancelled, 11773971 tube).
  * Sze 2004 strip under end shear (L 10, b 1, h 0.1, E 1.2e6, nu 0 = elastica; exact reference by shooting, equal to
    Bisshopp-Drucker at alpha 1, 2 to 6e-6, tests/support/strip_cantilever.py:ELASTICA). Errors w/L, u/L %: ours
    (StaticNonlinearSolver, scheme newton = the assemble_fint/assemble_kt TL pair) nx 8 / 32 / 128 at alpha 4 (tip
    1.12 rad) +0.28/-0.42, +0.03/-0.04, +0.01/-0.02; ccx S8R NLGEOM -0.21/+0.31, +0.01/-0.01, +0.01/-0.02; at nx >= 16
    both within 0.1 % up to 1.12 rad, coarse error shrinks ~4x per doubling; rotation DOF tracks the exact tip slope to
    0.04 %. OUR TL PATH IS VERIFIED against an exact large-rotation reference; no error growth past 0.1-0.2 rad.
  * Slit annular plate (code vs code, no table): ours - ccx wA at P 0.8 -2.81 % (40x4) -> -0.93 % (80x8), ccx
    converged (17.498 / 17.497 at 80x8 / 160x16), ours rising towards it. Thin tube (ovalisation): nonlinear part of
    ours/ccx +0.11 / -0.15 pp. Side observation (not saved): linear MITC4 on a faceted L=100 tube with element aspect
    >= 5 was 11-32 % soft vs ccx 0.1 % (watch item for meshes with high aspect; the blade N20 linear matches ccx to
    0.02 %, L22).
  * tests/validation/element/test_static_nonlinear_ul_elastica.py passes (4 passed with the Newton elastica file,
    48 s): the "UL-elastica documented red" of AGENTS.md is stale (the default scheme is TL Newton since 2026-10-14);
    the full-suite --record re-derives the registry.
  * Robustness (not accuracy): full Newton without line search, step halving only (static_nonlinear.py:250-293); on
    the annulus the first steps blew up to |R| 1e25-1e31 before halving recovered.
  * L24 gap reading: our proxy flap increment is 1.23x ccx, and BeamDyn's real-blade increment (-0.826 m) is also
    1.23x the ccx proxy (-0.672 m): ours sits with beam theory, ccx's expanded-shell proxy is the outlier (hint only,
    BeamDyn is the real section). Cause of the ccx proxy difference not isolated.
  Parent decision T11 (user mandate L19): no TL defect found -> no solver correction. For L5 the geometric
  nonlinearity is DECLARED as a sensitivity: BeamDyn nl - lin on N20 loads, channel a, rotating: tip flap -0.826 m,
  twist at 0.95 R -0.794 deg (L24/L11), supported by our verified TL on the proxy. The real-blade rated nonlinear solve
  stays blocked by the thin outboard TE panel response under distributed nodal loads (L16): a load-introduction /
  panel-modelling question, recorded as future work with the nonlinear dynamic solver (thesis plan L14).
- L26 (2026-12-06, T12, worker; snapshot 95e9904b, gmsh N8 parked channel a with the L15 load mapped by node
  coordinates (the snapshot's own BEM load differs 7.7 % in norm, mostly z: that branch carries the older BEM
  participant); tools/l5tw_t12_{core,run,report,modes,refload}.py, 14 tests; logs/l5_twoway/t12/tables_95e9904b.md;
  SLURM 11773754/55 completed on sequana_cpu_long, 11773697/98 (562b35a0) cancelled). final_quality_gate passes on N8
  with 0 violations and does not alter the mesh; the 95e9904b cap has 7 elements (ring open over 2 elements at the TE).
  tip_cap False vs True: tip flap 18.6648 / 18.6609 m, edge 1.7214 / 1.7235 m per unit load, twist 0.6/0.8/0.95
  identical (0.386 / -0.680 / -2.881 deg), theta_max 1.8392 at z 114.8 / 1.8273 at z 103.1 (-0.8 % at the same node),
  core 155 / 157 nodes, K_T(0) modes 5-8 within 0.03 %; TL barrier (brackets, 10500 s budget) 0.0472-0.0475 /
  0.0513-0.0525: +8 %, comparable to the src scatter (False on 95e9904b is 3 % below L16 on our src, probably the
  web-aware inset). The softest mode at the barrier is a 21-22 node bending patch at z 113.0-114.2 in both.
  Parent decision: the tip cap neither removes the L16 TE mode nor moves any L5 linear quantity by more than 0.12 %
  (edge) -> L5 numbers stay on the current src and mesh (no cap); integrating origin/feat/gmsh-mesh-quality is a
  separate merge (it changes the default mesh and carries an older BEM participant), which needs the mesh convergence
  and anchors re-run and is left to the user.
- L27 (2026-12-06, T5, worker; frozen src d413157e; GmshBladeMesh chord_divisions 20|30 span_aspect 1
  min_band_elements 2 min_band_fraction 1 skin_reference mid, no env override; coupling mesh 33091 (N20) / 70681 (N30)
  nodes; aeroelast + aeroelast-bem-fsi over preCICE; deformed twist, radius and precurve on, skin_arc weights;
  dt 0.01 s, 60 s, 7.56 rpm, 10.59 m/s, tilt -6 / precone -4, tower off; means over the last whole revolution
  (settled < 1e-3 %); tools/l5tw_t5_{core,report,rigid}.py, cases tools/l5tw_t5_cases/, 14 tests written after the
  code; logs/l5_twoway/t5/report.md; SLURM 11773760 N20, 11773761 N20 wall-flow, 11773762 N30 (diverged at 56.46 s,
  cut at 56.40 s), rigid twin on the login node: +0.52 % thrust, +0.58 % torque/power vs OpenFAST rigid).
  Means, N20 min-norm / N30 / N20 wall-flow vs OpenFAST SONATA [deck]: power 15.512 / 15.435 / 15.402 vs 15.311
  [15.351] MW (+1.32 / +0.81 %); thrust 2.268 / 2.242 / 2.245 vs 2.184 [2.186] MN (+3.83 / +2.65 %); torque 19.594 /
  19.497 / 19.455 vs 19.340 [19.391] MN m; twist 0.6/0.8/0.95 R -0.257/-1.933/-3.917 (N20), -0.361/-2.038/-4.153 (N30)
  vs -0.909/-2.409/-3.672 deg; tip flap 13.854 / 13.551 / 13.584 vs 15.035 [14.583] m (-7.9 / -9.9 %); tip edge
  1.417 / 1.394 / 1.389 vs 1.567 [1.324] m. Flexible - rigid: power/torque -2.01 (N20) / -2.50 (N30) / -2.71 (wf) vs
  -2.72 [-2.46] %; thrust -8.88 / -9.92 / -9.82 vs -11.78 [-11.72] %.
  Verdicts (S5 5 %): power, torque, thrust PASS (N20 and N30, both references); twist RED at 0.6/0.8/0.95 R; tip flap
  RED vs SONATA; tip edge RED; flexible-minus-rigid delta RED (torque -26 % of OpenFAST's at N20, -8 % at N30); mesh
  band N20-N30 0.49 pp torque, 1.04 pp thrust (> 0.2 pp), thrust 1.15 % and tip flap 2.2 % (> 1 %); load-introduction
  band (wall-flow - min-norm, N20) -0.69 pp torque, -0.95 pp thrust. Zhou not compared (repo numbers at cone/tilt 0).
  N30 divergence: a K_G(u) rebuild trigger fired at step 5646 (rotor_fsi.rs:575-584; drift 0.0219 - 0.0119 = 0.0100
  above the 0.01 threshold), 62 s refactorisation, coupling diverged within three windows; N20 rebuilt only at steps
  1 and 4. Cause (rebuild vs quasi-Newton overshoot) not isolated.
  Parent reading (to be tested, not a result): ours carries MORE thrust (+3.8 %) yet LESS tip flap (-7.9 %) than
  OpenFAST, while under the same loads the shell flap matched BeamDyn to -0.2 / -4.0 % (L9): units, signs, frames
  and definitions first (AGENTS rule 4), then a load-vs-structure split. Parent decisions: T5d (two-way flap/edge/
  twist diagnosis: definitions, cross-application of the converged mean loads to both structures, spanwise loads vs
  AeroDyn) and T5e (N30 divergence: root cause in the K_G rebuild path, fix, rerun N30; Rust build only after the
  full-suite job 11773983 releases the shared venv).
- L28 (2026-12-06, T5e, worker; diagnostic SLURM 11774036 with fields every window; fix 589508f9). Root cause of
  the N30 divergence: NOT rebuild vs quasi-Newton (the rebuild runs after commit in the converged-window branch,
  rotor_fsi.rs ~1100, checkpoint consistent; IQN-ILS time-windows-reused 0). K_G(u) was assembled from the
  instantaneous u of the start-up transient (force_ramp_time 0): N30 rebuilt at steps 1, 2, 3 (def_ratio 0.0254,
  0.0355, 0.0119), N20 at steps 1 and 4. At step 1 nodes 5639/5642 (z0 ~112.2, the outboard TE region of L16) sat
  3.0 m off with |rot| 112 / 105 rad while the blade moved 0.33 m; elements stretched up to 40x (|du|/h 41 vs 2.4 in
  steady state). That K_G stayed ~5640 windows; a local mode grew (ROTY deviation +0.15 rad at 30 s, +0.88 at 40,
  +10 at 50, +46 at 56; e-fold 3.5-5.6 s) with the BEM strip twist at r 113.5 flat (not a twist feedback). The
  trigger metric max|u_perp|/max r_perp (rotor_physics.rs:1343) is a single-node maximum: from ~48 s it measured the
  local mode; the step-5646 rebuild assembled K_G on two folded quads (min corner cos -0.93) and the max displacement
  went 13.57 -> 1927 m in one window. Not proven: the sign of the K_G eigenvalues (no eigen-solve); the control run
  11774072 (kg_use_deformed_coords false) tests it.
  Fix (589508f9): kg_window_update low-passes the converged u with the rotor period, u_mean += (1 - exp(-dt/(2 pi/
  omega))) (u - u_mean), from the initial/restart state, and runs the unchanged trigger + assembly on it; no new
  threshold; rotor_inertial.rs untouched (deprecated). RED (pass-through average: rel diff to mean 6.719e-2, to spike
  0) -> GREEN; cargo petsc::fsi 101 passed (login node, btl self,vader); tools/tests/test_l5tw_t5e_localmode.py 3
  passed. Reruns from a frozen snapshot $SCRATCH/tmp/l5_t5e/snap_fix (git archive 80ec7c13 src + the diff, release
  .so from maturin build, shared venv untouched while 11773983 runs): N30 11774070, N20 11774071, control N30
  11774072, all sequana_cpu_long. Consequence: every T5 number of L27 was measured with a K_G(u) from the transient;
  they are superseded by the reruns, and T5d is told to separate this from definitions/loads/structure.
  Also: the same instantaneous-u K_G path exists in the deprecated rotor_inertial.rs (not fixed); the start-up impulse
  hit the same thin outboard TE panels as L16, which is now a model weakness seen in three places (L16, L28, the
  gmsh-chord-scaled TE hinge).
- L29 (2026-12-06, T5d, worker; tools/l5tw_t5d_{core,means,defs,cross,delta,report}.py, 23 tests;
  logs/l5_twoway/t5d/report.md; SLURM 11774053 cross-application 9.5 min, 11774077 coned two-way pilot cancelled after
  windows ran; OpenFAST T3 deck rerun with Mm in the AeroDyn OutList reproduces T3). N20 only.
  * MAIN FINDING (case configuration defect): the T5 yamls left bem.cone_structure unset (default False), so the
    two-way case ran a STRAIGHT shell under the coned BEM (precone -4); OpenFAST cones the structure, whose centrifugal
    load adds flap. Every L27 and T5e-rerun number carries this; the L5 measurement must be rerun coned (T5f).
  * Definitions are not the cause: OpenFAST B1TipTDxr/TDyr (BeamDyn tip node, coned root frame) vs ours in a common
    axis definition (slab fit at z 117): flap 13.854 -> 13.845 m, edge 1.417 -> 1.413 m (0.8 % of the flap gap).
    Twist 0.6/0.8/0.95 R: OpenFAST RDzr -0.909/-2.409/-3.672, AeroDyn effective -0.976/-2.541/-3.847; ours production
    read -0.258/-1.971/-3.939, rigid-slab read -0.295/-2.099/-4.518: 0.6 R gap read-independent, 0.95 R read-dominated.
  * Loads: AeroDyn Fx/Fy/Mm = our Np/Tp/Mp (Fx integrates to thrust to 3e-5; Mm vs Mp +-0.3 %); thrust +3.4 % same
    quadrature, by span -6.6 / +0.8 / +6.1 / +3.6 / +5.1 % (0-0.25 / -0.5 / -0.75 / -0.9 / -1 R), torque +1.4 %, AoA
    0.3-1.2 deg higher; our BEM on the OpenFAST field 2.211 MN vs 2.268 on ours: ~2.6 % of the thrust excess is the
    field (less nose-down twist), ~1.2 % the aero model.
  * Tip flap gap 1.19 m split (static cross-application chain): reference closure (OpenFAST vs static BeamDyn on
    AeroDyn loads) +0.31 m; load -0.78; BeamDyn nl vs lin -0.20; structure (BeamDyn lin vs shell, same loads and cone)
    +1.18; cone (coned vs straight shell) +0.71; static shell on our mean loads vs coupled -0.02. LINEAR shell vs LINEAR
    BeamDyn SONATA is -7.5 % in flap: L9's -4 % PASS compared against a NONLINEAR BeamDyn (its ~-4 % softening hid part
    of the gap); consistent with the L3 shell-vs-beam model-form residual (S-2 official blade +8.1 %).
  * Edge -0.153 m: no dominant cause (structure +45 %, cone +29 %, nl +34 %, load -41 %, closure +31 %). Twist 0.6 R
    -0.614 deg: nl 43 %, linear structure 39 %, cone 19 %, load 3 %. Twist 0.8 R: components cancel, read-dependent.
    Twist 0.95 R +0.85 deg: read dominated.
  * Torque delta (ours -2.01 vs OpenFAST -2.72 %): aero model -0.06 pp (our BEM on the OpenFAST field -2.78);
    the rest is the field: cone +0.98 pp, structure +0.14, load -0.24, closure -0.07; twist swap -0.52 pp, radius
    swap -0.26 pp. Thrust delta +2.9 pp: cone 52 %, structure 39 %, aero model 21 %.
  * K_G question: the static shell on our own two-way mean loads reproduces the two-way means (flap -0.14 %, edge
    0.003 m, twist 0.02 / 0.10 / 0.43 deg at 0.6/0.8/0.95): the start-up K_G (L28) cannot explain flap/edge; up to
    0.1 / 0.4 deg of twist at 0.8 / 0.95 R not isolated.
  Parent decision: T5f = coned two-way (cone_structure true) with the K_G fix, N20 + N30 + rigid twin, from the T5e
  fixed snapshot; the running T5e reruns (straight) stay as the K_G-fix stability/isolation evidence.
- L30 (2026-12-06, parent, incident) The group scratch quota (lfs quota -g leahk /scratch: 2 TB limit shared by the
  group, 1.999 TB used) filled at 03:30: OSError [Errno 122] Disk quota exceeded killed T5f 11774087 (N20) / 11774088
  (N30) and T5e 11774070 (fixed N30) / 11774071 (fixed N20) about 18 min in, and the full-suite runs 11773983 (64 %)
  and 11774107 (29 %) ended with pytest rc=120 (CPython cannot flush stdout at exit), not a test defect: the stop
  module test_force_projection_load_frame.py runs in isolation (3 documented-red failures, 3 passed) and the two
  early failures (test_blade_mesh_gmsh_adapter t6c, test_rotor_aero_participant sectional csv) pass in isolation
  (order/environment dependent). Our share: every two-way run writes a per-window bem_fsi_results/<t>/ directory
  (6000 windows, ~21 GB at N20). Parent freed ~80 GB (per-window dirs of the superseded T5 runs, the T5e diagnostic
  and the T5d cone pilot; CSV/means kept) -> 1.92 TB; cancelled the hung 11774070/87/88; control 11774072 still runs.
  Rebuilt the shared venv .so with 589508f9 (maturin develop --release). Full suite resubmitted: 11774325 at
  31952876. Worker (worktree ../fem-shell-t5f, so the suite's live tree stays untouched): make the documented output
  switch control the per-window fields (RED-first), then relaunch T5f N20/N30 and the T5e fixed N30 with it off.
- L31 (2026-12-06, worker in worktree ../fem-shell-t5f + parent). Fix 16fd284e (worktree, detached on a4263fb9; to be
  cherry-picked after suite 11774325): BEMFSIParticipant honours output.write_vtu (bool-checked in build_from_config;
  off skips fields.vtu, bem_sections.vtu, results.pvd; bem_sectional.csv and bem_report.csv always written; default
  write); tests/software/test_fsi_output_switch.py RED 11 failed -> GREEN 14; ring rotation/skin-weight tests pass.
  Snapshot $SCRATCH/tmp/l5_t5f/snap = git archive a4263fb9 src + the fix + the snap_fix .so (K_G fix; step-1
  def_ratio 1.3465e-5 confirms it). Submitted with write_vtu false: T5f coned N20 11774343, coned N30 11774344, T5e
  straight fixed N30 11774345 (sequana_cpu, --ntasks 8); N20 per-window dirs 141 KB. Parent cancelled the control
  11774072 (K_G at X0, still writing per-window VTU, 3.9 GB): the fixed N30 rerun tests the stability directly and
  the shared quota (1.919 of 2 TB) protects the L5 runs first.
- L32 (2026-12-06, T5f, worker + parent; tools f63cf1e1, write_vtu fix cherry-picked 0a762bca, registry b1468da0 from
  suite 11774325 at a4263fb9 check[full] OK). Runs (snapshot $SCRATCH/tmp/l5_t5f/snap, sequana_cpu, write_vtu false):
  coned N20 11774343 (2h17), coned N30 11774344 (3h09), straight K_G-fixed N30 11774345 (3h46); cross-application
  11774869 (9.5 min). All three reach 60 s / 6000 windows, last-vs-previous revolution drift < 1e-6. Meshes gmsh
  chord_divisions 20 (33091 nodes) / 30 (70681), span_aspect 1. Means: integral from per-window csv (last whole
  revolution); nodal from solid snapshots 54/56/58/60 s (sampling error <= 0.005 % on tip displacement). Rigid twin
  N20 only (BEM-only record, identical to the straight T5 rigid). Report logs/l5_twoway/t5f/report.{md,json}.
  * T5e: the K_G fix keeps N30 stable (K_G rebuilt at steps 1 and 136 only): P 15.574 MW, T 2.2845 MN, Q 19.672 MN m,
    vs SONATA +1.72 / +4.59 / +1.71 % PASS; coned minus straight at N30: thrust -2.6 %, power -1.5 %.
  * T5f vs OpenFAST SONATA [deck], N20 / N30: power 15.346 / 15.338 MW vs 15.311 [15.351] PASS (+0.23 / +0.18 %);
    torque PASS (+0.23 / +0.17 %); thrust 2.2265 / 2.2249 MN vs 2.184 [2.186] PASS (+1.93 / +1.86 %).
    Flex-minus-rigid: torque/power -3.065 / -3.114 % vs -2.72 [-2.46] RED (+12.8 / +14.6 % rel); thrust -10.55 /
    -10.61 % vs -11.78 [-11.72] RED (-10.5 / -9.9 % rel). Our rigid vs OpenFAST rigid +0.58 % (P, Q), +0.52 % (T).
    Tip flap (axis read z 117) 14.102 / 14.054 m vs 15.035 RED (-6.2 / -6.5 %); tip node 14.016 / 13.954 vs SONATA
    RED (-6.8 / -7.2 %), vs deck 14.583 PASS. Tip edge (axis) 1.422 / 1.415 m vs 1.567 RED (-9.2 / -9.7 %).
    Twist 0.6/0.8/0.95 R production read N20 -0.382/-2.169/-4.303, N30 -0.384/-2.035/-4.319 vs OpenFAST
    -0.909/-2.409/-3.672: RED -58/-10/+17 % and -58/-16/+18 %; rigid-slab read N20 -0.426/-2.391/-5.403, N30
    -0.433/-2.618/-5.867 (0.8 R N20 the only PASS, -0.71 %; RED at N30 +8.7 %).
  * S6 band N20-N30 (1 %, deltas 0.2 pp): integral means 0.05-0.07 %, flex-rigid 0.049 / 0.064 pp, tip flap 0.34 %
    (axis) / 0.44 % (node), tip edge 0.48 / 0.15 %, production twist 0.6 R -0.38 % and 0.95 R -0.39 % converged;
    production twist 0.8 R (+6.6 %, 0.134 deg) and every rigid-slab twist (-1.5 / -8.6 / -7.9 %) NOT converged.
  * L29 tip-flap chain on the coned end point (N20), gap OpenFAST - ours +0.934 m: reference closure +0.460, load
    -0.315, BeamDyn nl -0.330, structure (BeamDyn lin 15.221 vs shell 14.094 m, same loads, both coned) +1.127,
    coupled vs static shell -0.008; no cone step. Dominant cause: the shell is ~7 % stiffer in flap than linear
    BeamDyn SONATA, the L3 shell-vs-beam model-form residual (S-2 +8.1 %), not the coupling.
  * Worker tool fixes: nodal means from solid snapshots (no per-window fields with write_vtu false; F_AERO rotated
    back with the rotor_performance.csv angle); per-run coupling mesh read from fluid.log (N30 was labelled N20);
    cross sbatch defaults to the T5f snapshot. 48 tool tests pass; new tests written after the code (no RED).
  Parent: T5f closes the L5 two-way measurement (supersedes L27). Next T6: verdict rows and sensitivities of every
  red; integral loads pass, the reds trace to the structural model-form residual (flap, edge) and the twist read.
- L33 (2026-12-06, user, verbatim answers to the parent's T6/T4/T8 questions) T6: "Atacar el twist 0.6 R antes";
  T4: "Medirlo en el two-way coned"; T8: "Desarrollar el solver ahora". Parent: T5f already ran with
  deformed_precurve true, so T4b is the precurve-off twin (sbatch PRECURVE switch, SLURM 11774926, same snapshot, N20).
  The 0.6 R twist gap is half BeamDyn geometric nonlinearity (L32 chain), which only the T8 solver can close, and half
  linear structure (T14). T8 opens its own feature document in a new session (multi-session, design open: TL march
  barrier at lambda 0.04-0.05 on the localised TE-panel mode, L13-L16, L26; TL verified vs ccx and Sze, L23-L25).
- L34 (2026-12-06, T14, worker; f42157ec tools/l5tw_t14_{core,run,report,closure}.py, 32 tests written after the code;
  SLURM 11774941 N20 694 s, 11774962 N30 1422 s; logs/l5_twoway/t14/report.md). Linear-structure part of the 0.6 R
  twist gap (BeamDyn SONATA lin - shell lin, same T5f mean loads, coned), loads split into section-resultant states
  (torque about the tangent, bending, shear) that add exactly; N20 reproduces the T5f cross-application to 4 decimals.
  Rigid-slab read N20 / N30: gap -0.228 / -0.230 deg; (a) torsional stiffness -0.021 / -0.024 (9 / 10 %); shear
  state + bend-twist pair -0.218 / -0.217 (96 / 94 %), the pair converged but its split is not (each part moves
  +-0.075 deg N20-N30, a cancelling root-region step at z 15-30); load introduction (min-norm vs production) 0.000;
  preload +0.006, BeamDyn superposition closure +0.005. Production read: gap -0.262, torsion -0.009, pair -0.263.
  ~80 % of the gap builds between z 30 m and 0.6 R.
  * Torsion is a tie: shell GJ / SONATA K66 0.98-1.06, shell / Bredt (independent thin wall from the yaml) 0.98-1.02
    at z 41-70; uniform tip torque BD/shell 0.99.
  * The gap is the shear-centre (elastic-axis) offset: SONATA K36/K46/K56 are exactly zero (null), K16/K26 (shear-
    twist coupling, i.e. shear-centre offset) moves BeamDyn by -0.330 deg, the shell shows ~27 % of it; BeamDyn with
    K16/K26 scaled to the shell's fraction closes 93-95 % of the gap. Frames/signs checked (Mz test 1.0, edge test 1.09).
  * Arbitration (corrected by the worker on the parent's challenge): l3-v2 D_F = -phi_F'/phi_M' (m). The solid's
    +0.083 at z 70 (= SONATA +0.086) is the lever-0 near-prismatic value; the shell's -0.009 includes taper, so they
    are not like-for-like. L120 true loft, z 71-81, D_F = a + b*lever: solid a +0.125..+0.130, b -0.0028..-0.0030;
    shell a +0.165..+0.174, b -0.0037..-0.0041. The taper term (negative) is absent from a prismatic 6x6. Estimate:
    the solid sits ~70 % of the way from SONATA to the shell (slope ratio 0.74, mean outboard flap lever ~23 m at
    0.6 R), i.e. ~0.17 of the -0.23 deg on the shell's side. Not measured: the solid under T5f loads, z 30-69.
  Parent: the 0.6 R twist gap = BeamDyn geometric nonlinearity (51 %, T8) + shell-vs-SONATA shear-centre position
  (47 %, model form; the beam reference is not an arbiter here). T6 can declare it with these two numbers.
- L35 (2026-12-06, user, verbatim) "mientras esperamos podemos incluir el origin/feat/gmsh-mesh-quality y mandar a remedir
  todo. para no estar parado mientras esperamos resultados." Parent: merged 5bf56275 (no conflicts; branch tip
  95e9904b); its generator-contract test failed on the branch itself (synthetic patch has no tip ring under the new
  default tip cap) -> fixture opts out, d36c8713; check quick OK on the merge. Incident: a stray
  `git checkout <branch> --` detached HEAD onto 95e9904b; the fixture commit was made there and re-applied on
  feat/windio2-support (no work lost; the running T4b uses its own snapshot). The merge touches only
  core/mesh/gmsh_blade.py (GmshBladeMesh: config/FSI path), not gmsh_skin.generate_mesh_gmsh (tests/support/v2_blade.py,
  the L3 anchors): the L3 anchor meshes should be unchanged (to confirm), the L5 runs (GmshBladeMesh) change -> T15.
  User also (verbatim) "me preocupa porque el solver no lineal no pasa, tienes alguna teoria? hay que remedirlo,
  debuguearlo y corregirlo" -> T8 opens its own feature document.
- L36 (2026-12-06, T4b, worker; SLURM 11774926 2h06, coned N20 pre-merge mesh (33091 nodes, snapshot
  $SCRATCH/tmp/l5_t5f/snap), case identical to T5f N20 except deformed_precurve false; tools/l5tw_t4b_report.py,
  logs/l5_twoway/t4b/report.md). Settled: drift <= 2.2e-6 %. Rigid twin P 15.831 MW, T 2.489 MN, Q 19.996 MN m.
  ON / OFF: P 15.346 / 15.025 MW, Q 19.384 / 18.978 MN m, T 2.2265 / 2.1839 MN; vs SONATA ON +0.23 / +0.23 / +1.93 %,
  OFF -1.87 / -1.87 / -0.02 % (all PASS). Channel (ON - OFF, % of rigid): +2.03 torque/power, +1.71 thrust.
  Flex-minus-rigid: Q/P ON -3.065 pp (+12.6 % rel RED), OFF -5.091 pp (+87 % RED) vs OpenFAST -2.72; T ON -10.546
  (-10.5 % RED), OFF -12.257 (+4.0 % PASS by cancellation) vs -11.78. Structure feedback ON - OFF: tip flap +0.114 m,
  edge -0.014 m, twist 0.6 R -0.001, 0.8 R -0.02, 0.95 R -0.05/-0.06 deg; no verdict changes.
  vs L4 (static/one-way, straight): AeroDyn channel +2.61 / +3.33 (thrust / torque), our BEM OpenFAST field
  +2.27 / +2.32, shell field +2.23 / +1.91; two-way coned +1.71 / +2.03 (65 % / 61 % of AeroDyn). Not attributed
  (three changes at once). N20 only.
  Parent: the channel is needed (without it the torque delta is +87 % off) and stays on in the production L5 case;
  the remaining torque-delta excess (+12.6 % rel) carries the L4 BEM-vs-AeroDyn channel shortfall (our BEM gives
  ~61-70 % of AeroDyn's torque effect, cause open).
- L37 (2026-12-07, parent) T15 state. Mesh tests 98 passed; quality gate N20/N30 0 violations (19/34 cap elements, raw arrays
  identical to pre-merge; v2 anchor meshes unchanged, cache keys changed only) (logs/l5_twoway/t15/README.md). N20 coned two-way
  11775044 completed 60 s in 1h39 (bigmem). N30 11775045 TIMEOUT at t 24.4/60 s after 6 h: it ran across nodes
  (sdumont[6262-..]); single-node N30 runs took 3h09-3h46 (11774344, 11774345) -> resubmitted 11775738 (sequana_cpu, 12 h).
  Full suite 11775047 TIMEOUT at 4 h around 37 % (4 F so far, no summary; log logs/check/full-20261206T204153.log); the last
  completed full run took 5h33 on one node -> resubmitted 11775739 (--record, 600 min, revision 7200164d = 0c8ffe34 + the T4b
  precurve tool, the nl-rotating-blade doc and the T15 run script; no src/tests change). Main-tree src/ and tests/ frozen until it
  ends. T8 (nl-rotating-blade) T1/T2 results: that document's L3.
- L38 (2026-12-07, T15 worker; logs/l5_twoway/t15/README.md section 6, report.{md,json}; untracked: logs/ is gitignored). N20 run
  11775044: 6000 windows, snapshot import, 39667 elements (T5f 39648: +19 cap), settled (growth 1.0000, drift -0.000 %/rev),
  K_G rebuilt at steps 1 and 560. T15 - T5f at N20: P/Q +0.04 %, T +0.07 %, flex-rigid P/Q -3.065 -> -3.027 %, T -10.546 ->
  -10.480 %, tip flap (axis) 14.102 -> 14.069 m, edge +0.002 m, twist 0.6 R <= 0.002 deg, 0.8 R +0.052 (production; inside the
  T5f N20-N30 band 0.134), 0.95 R -0.028 deg. No verdict changes. Cross-application 11775743 FAILED by design guard
  (tools/l5tw_t5f_cross.py:75 "run mesh is not the coned shell mesh: max distance 7.01e-02"): the cross shell is the v2 raw mesh,
  the run mesh carries the web-aware inset (5396/38485 nodes moved, up to 7 cm). Parent decision: build the cross shell from the
  run mesh (GmshBladeMesh, same configuration as the run), not a projection; tools/ edit waits for suite 11775739. Commit
  953a2bd9 (scripts/slurm/l5_t15_cross.sbatch).
- L39 (2026-12-07/08, parent + workers; logs/l5_twoway/t15/README.md sections 7-8, logs/l5_twoway/t15/diag/). User: "ok vamos con ese plan,
  analiza antes los resultados que tenemos hasta ahora para ver si el plan cambiaria en algo. luego continua, haz tareas que pueden
  ser independientes en paralelo".
  (a) Suite 11775739 is a valid measurement (31 failed, 2206 passed, 11 errors; the OOM was the one ccx es 0.25 test: 4 tasks over two
  nodes; it passes on one node, 11776649). The 11 errors and 3 of the new reds were fixtures pinned to the pre-merge mesh
  (tip cap default, +19 cap elements): fixed, bd4a74f0. The other 9 new reds were ONE src regression of the merge: the BEM ring
  topology (force_projection.topological_ring_levels) skips a tube closed by the cap, so the whole mesh fell back to the legacy
  slope grouping and the tip ring had no closed cell (665 groups / 4 unrealisable vs 663 / 1). Consequence: the T15 N20 run of L38
  used the legacy grouping. Fix (this commit): force_projection.coupling_elements excludes TipCapEls at one place; back to 663 / 1;
  gmsh_blade_from_config now passes tip_cap and describe() prints it. 7 of the 9 pass again (verifier count; the two left are in (b)).
  (b) Anchor moved by the cap itself (structure, not BEM; same load to the digit): test_rated_twist_under_production_loads tip
  section rotation -4.087 deg with the cap vs -3.529 without (Zhou -3.60: 13.5 % vs 1.96 %, bound 5 %); the tip-ring distortion
  falls 0.597 -> 0.041; two Zhou guard tests flip with it. Band untouched; red in the registry. Still red by a test-side restatement:
  test_elastic_twist_matches_the_nodal_section_rotation (its _skin_arc_weights helper counts the cap chords; 2.8e-3 deg on the tip strip).
  (c) Cross-application on the run mesh (5e442dce, --run-case-solid; 11776621, guard 1.4e-14 m, N20 38485 nodes / 39667 elements):
  shell tip flap 14.094 -> 14.061 m, edge -1.4246 -> -1.4259, twist 0.6 / 0.8 / 0.95 R -0.4253 / -2.3495 / -5.0123 ->
  -0.4275 / -2.3374 / -5.0138 deg, W -0.08 % (T5f -> T15); every shell-vs-BeamDyn percentage moves <= 0.6 pp, no verdict change.
  (d) N30 on the merged mesh did not time out by slowness: it DIVERGES deterministically (11775738 = 11775045: Max Vel e-folds per
  ~0.2 s from step ~13, K_G rebuilt 418 times from step 238, NaN at t 32 s). 150-step pilots, N30, one change each: K_G(u) off
  11776710 same growth (not K_G(u)); cap + web-aware inset 11776746 unstable (16 / 210 / 1.3e4 m/s at steps 21 / 71 / 150); no cap +
  web-aware inset 11776747 unstable (0.49 / 42 / 3.1e4, node 5639); cap + pre-merge inset 11776748 unstable at once (9.4e3 at 21);
  no cap + pre-merge inset 11776749 stable (0.40 / 0.08 / 0.11 = T5f N30). Both merge features destabilise N30; N20 with both is
  stable (60 s). (Pilot 11776709 invalid: tip_cap was dropped by gmsh_blade_from_config.)
  (e) K + K_G + K_SP has negative eigenvalues in EVERY configuration, the stable ones too (A 3, B 2, C 2, D 1, E = N20 1): the free
  end of each web, z 112.15-112.23, 99.9 % rotation; node 5639 is the web1 free-end node; last web row 0.480 mm at N20, 0.320 mm at
  N30 (yaml tapers the web foam to zero at eta 0.9592; 32-36 web elements under 1 mm at N30 vs 4 at N20) = nl-rotating-blade L4.
  The count does not separate stable from unstable. UNVERIFIED lead (source read + N8 probe, not confirmed in the time loop):
  crates/aeroelast-py/src/fsi.rs:648-653 builds the stepper's m_diag from the first n_free entries of the reduced M COO, not the
  diagonal or a row sum (N8: 17.5 kg translational vs 65 982 kg true, median 0); if so which web-end DOFs carry mass follows the
  rcm numbering. Time-domain checks queued (11776916 E, 11776933 A, 11776934 D). Out of T15 scope to fix (crates/): user decision.
  Parent: T15 cannot state N20-N30 convergence on the merged mesh; the T5f pre-merge N20-N30 evidence stands for L5. Open decisions
  for the user: the web-end representation (also nl-rotating-blade S3), whether the cap stays default given (b), and the m_diag lead.
- L40 (2026-12-08, parent + explorer; logs/l5_twoway/t15/diag/newmark_{E,A,D}.json, diag_newmark.py; README section 8 not yet
  updated). Time-domain checks of L39 (e) read: homogeneous Newmark, 150 steps, dt 0.01, random 1e-6 m start, no BEM, the stepper's
  own operators; metric = growth rate of max|v| over the last third. Two mass variants per configuration:
  production m_diag: E (N20) stable -0.370 /s; A (N30 cap + web-aware inset) UNSTABLE +5.11 /s (pilot 11776746: ~5.2 /s), max|u|
  at web free-end node 5614; D (N30 no cap, pre-merge inset) stable -0.378 /s. Control (true row-sum lumped mass): E UNSTABLE
  +71.6 /s (stopped step 59), A UNSTABLE (6.6e3 m/s at step 10), D UNSTABLE +40.5 /s. Negative eigenvalues of K_eff
  production / control: E 1/1, A 3/2, D 1/1.
  m_diag lead CONFIRMED in source: crates/aeroelast-py/src/fsi.rs:648-653 fills m_diag[row] from the first n_free VALUES of the
  reduced M COO by position (no row index); the Python side passes the consistent M (rotor.py:1957 _petsc_to_coo(self.M), not a
  diagonal). That m_diag is the stepper's M (K_eff a0 M, the RHS, eta_m M damping), not an output quantity. Translational mass the
  stepper sees: 18.8 kg (E), 37.4 kg (A), 37.7 kg (D) vs 66 717 / 66 862 kg true; median entry 0; 122 393 / 266 786 / 267 025
  zero entries. The inertial loads and K_SP use the separate, correct m_lumped_full (fsi.rs:664-669). Same positional pattern at
  fsi.rs:186, 376, 1107 (not audited). Caveat: the emulation takes the COO in PETSc CSR order, as _petsc_to_coo is assumed to; the
  exact kg figures follow that order, the "mass << true" statement does not.
  Reading: (1) the production two-way stepper is quasi-static (about 0.05 % of the mass); steady rated means do not depend on M,
  so the T5f/T15 mean results are not invalidated by this alone, but nothing transient from this path is evidence (settling time,
  damping, any dynamic anchor through run_rotor_fsi_solver). (2) m_diag does not separate A/B/C from D/E; D and E are stable only
  under the defective mass. With the true mass every configuration, N20 included, diverges: K + K_G + K_SP is indefinite at the web
  free ends (L39 e) and the mass defect was masking it. So a mass fix alone turns the stable runs unstable; the web-end
  indefiniteness has to be resolved first or together. (3) README section 8 "sqrt(-lambda) does not reproduce the pilots" is
  superseded: the operator-level rate does (5.11 vs 5.2 /s). Not measured: B and C in the time domain (keff C 11776905 running),
  the same checks after either fix, which dynamic anchors run through the defective path. Open user decisions unchanged from L39,
  now ordered: web-end representation -> m_diag fix (crates/, rebuild + full suite) -> cap default.
- L41 (2026-12-08, T15 worker, diagnosis only, no src change; logs/l5_twoway/t15/README.md section 9, diag/variant_{E,A}_V*.json,
  diag_variant.py). User (choice): "Diagnóstico del extremo de web primero (recomendado)". Meshes: GmshBladeMesh chord-scaled, cap +
  web-aware inset, E = N20 38485 nodes / 39667 elements, A = N30 83953 / 85721; variants applied to the mesher arrays in the script.
  Yaml: the web laminate glass_biax / foam / glass_biax goes linearly to ZERO as a whole (all three plies, 21.04 mm -> 0) between
  eta 0.9388 (z 109.84) and 0.9592; last row 0.480 mm (N20), 0.320 mm (N30).
  Attribution (baseline): K and K + K_SP positive definite; K + K_G has the negatives of the full operator (E 1: -1.205e5; A 3:
  -4.775e5, -3.77e4, -4.84e3), all on web free-end nodes. K_G is the term; K_SP changes nothing.
  Variants, negative count | growth true mass (150 steps; last third of 1000) | growth production m_diag, 1/s:
  V0 baseline: E 1 | +71.6 | -0.37; A 3 | +170 | +5.11.
  V1a faces held at 0.52 mm (worker's assumption), V1b total floor 1 mm, V1c floor 2 mm: E 0 | -0.57; -0.12 | -0.37; A 0 | -0.53;
  -0.12 | -0.39. V2a web elements under 2 mm removed (16 at N20, 30 at N30; web ends z 112.02): E 0 | -0.46; -0.11 | -0.59;
  A 0 | -0.28; -0.10 | -0.59. Lowest eigenvalue 11.59-11.60 (0.542 Hz) in all four. Price: mass <= +0.002 %, first flap / edge /
  torsion <= 0.047 % (V1a), ~0 for V1b/V1c, <= 0.009 % V2a.
  V2b whole taper removed (web ends z 109.86): FAILS, E 2 negatives (-439), A 4 (-1034), unstable under both masses; the negative
  modes move to skin nodes z 108.8-113.8 (reading: panels lose the web support; inferred).
  Result: the N30 instability of L39 and the true-mass instability of L40 are one cause, the vanishing-thickness web end under
  K_G; a floor or a short truncation removes it at N20 and N30 under both masses. V1a/V1b/V1c/V2a are not separated by this test.
  Not measured: floors under 1 mm (threshold between 0.48 and 1 mm), B and C, several seeds, any variant in the two-way BEM loop
  or with the m_diag fix in Rust, any deflection or S-4 anchor under a variant (price = mass + three frequencies only), why K_G is
  negative there (membrane state of the end cells: inferred). T15 S5/S6 not closed; N20-N30 statement stays as L39.
- L42 (2026-12-08) User, after the open/closed review and the proposal of analytic cases (odd/tasks/fsi-analytic-ladder.md): "y
  tambien puedes hacerlo en paralelo, mientras resuelves los problemas onocidos de la pala, puedes implementar los ejemlos
  teoricos". Parent: T16 opened (the L41 recommendation: thickness floor, threshold swept first). The stepper mass fix (L40) moves
  to fsi-analytic-ladder T1/T2, where case 1 is its RED test. No transient blade number is read before that closes. The floor is
  an option with default off so no existing mesh or anchor moves; whether it becomes the default is a later user decision.
- L43 (2026-12-08, T16 worker; commit b09d8f99; logs/l5_twoway/t15/README.md section 10, diag/t16_prod_table.md; meshes
  GmshBladeMesh chord-scaled, cap on, E = N20 38485 / 39667, A = N30 83953 / 85721). Floor sweep, negatives of K + K_G + K_SP and
  true-mass growth: N20 0.5 mm 1 neg unstable, 0.6 mm 1 neg unstable, 0.65 mm 0 stable; N30 0.5 / 0.6 / 0.75 mm 1 neg unstable,
  0.85 mm 0 stable; 1 and 2 mm 0 stable at both. Threshold bracket N20 (0.60, 0.65], N30 (0.75, 0.85] mm: it RISES with
  refinement, so a fixed floor is not mesh-robust in principle; it holds in the N20-N30 range, nothing measured outside.
  Implementation: gmsh_blade.floor_web_thickness adds the deficit to the core (foam) ply only, on web elements under the floor
  outboard of the web's thickest element; faces keep their windIO thickness; symmetric stack required. Option web_min_thickness
  (metres, default None), under mesh.generator.params of a GmshBladeMesh case (type BladeMesh does not forward it: runner.py
  _BLADE_MESH_FORWARD_KEYS untouched). Off = sha256-identical mesh arrays at N20 and N30 vs the base commit. Production path at
  1 mm reproduces the L41 script variant to zero relative difference: 8 (N20) / 20 (N30) elements changed, negatives 1 -> 0 and
  3 -> 0, true-mass growth +71.6 -> -0.571 and +170 -> -0.529 /s (1000 steps -0.123 / -0.124), mass +0.0047 / +0.0044 kg, first
  flap / edge / torsion <= 0.00013 %. Tests: test_gmsh_web_floor.py 20 passed; mesh tests 278 passed, 1 failed
  (test_runner_gmsh_blade_dispatch_is_unchanged, FileNotFoundError blade.yaml, also red on the base src); check.sh quick OK.
  The production-path check caught a first-version bug (staggered gmsh rows at N30, 10 of 20 elements floored), fixed and pinned.
  Side effect: v2_blade.source_digest() hashes gmsh_blade.py, so the v2 mesh caches regenerate (same arrays).
  Not measured: any deflection or S-4 anchor under the floor, N outside 20-30, the floor with the Rust mass fix in the two-way
  loop. Open for the user: the production value (1 mm recommended, 1.18x over the N30 upper bracket) and whether it is the default.
- L44 (2026-12-08) User: "q podemos ir haciendo ya en paralelo?" (after "y tambien puedes hacerlo en paralelo, mientras resuelves
  los problemas onocidos de la pala"). Parent: T17 opened while the full suite 11777459 runs; the runs use a frozen snapshot of
  src and of the installed extension (mass fix in, case 2 refactor not needed), so the suite measurement is not disturbed. The
  floor value 1 mm is the L43 recommendation used for this measurement; it is not made the default. Fixture analytic evidence for
  the flow: odd/tasks/fsi-analytic-ladder.md L4-L6.
- L45 (2026-12-08, T17 worker + parent; logs/l5_twoway/t17/README.md sections 6-12, settle.{md,json}, report.{md,json},
  delta_vs_t15.md, cross_vs_t15.md; N20 run 11777597 COMPLETED 3h57, 6000 windows, 0 NaN, 2 K_G rebuilds, every window converged
  in <= 9 iterations; mesh N20 38485 / 39667 with web_min_thickness 0.001; ring grouping recomputed on the snapshot 663 groups / 1
  without a closed cell; cross-application 11777872). FINDING: with the real stepper mass the coupled blade does NOT settle. Tip-node
  flap peak-to-peak 12.7 m (4-8 s), 18 m (20-24 s), 33 m (36-40 s), 43 m (52-60 s), range -13.5 .. +30 m; torque swings -29.7 ..
  +20.4 MN m; amplitude growth +0.03 /s (e-fold 32 s) from ~6 s to 50 s, then +0.009 /s (saturating); frequency 0.79 Hz early,
  0.74 Hz late (not 1P 0.126 Hz, not the structural flap 0.542 or edge 0.690 Hz). N30 (11777598, read to 39 s) grows the same way
  (peak-to-peak within 0.4-11 % of N20): not a mesh effect, and every window converges: not a coupling-iteration failure. The T15
  settling criterion (growth 0.98 "stable") is blind to it. Revolution means therefore mean nothing: power 1.33 MW over the last
  revolution (T15 15.352), thrust 1.653 MN (2.228); every T17 verdict row is NOT evidence.
  Measured: under identical AeroDyn loads the T15 and T17 shells agree statically (tip flap 13.767 -> 13.774 m, +0.05 %; shell vs
  BeamDyn linear -7.44 vs -7.43 %): the floor and the ring fix do not change the static structure.
  Reading (parent): the T5f/T15 "steady" numbers were the static fixed point of the coupled equations, reached because the
  defective mass made the stepper quasi-static; they are a legitimate steady solution only if that fixed point is dynamically
  stable, which this run denies for OUR coupled model while OpenFAST's is stable. INFERRED, not shown: the Rayleigh decay would
  be -0.153 /s (zeta 0.03), so the coupling adds about +0.18 /s; the fluid participant reads Displacement only, so the aerodynamic
  model has no blade-velocity term, i.e. no aerodynamic damping, and a displacement-only feedback through twist/radius/precurve is
  a non-symmetric (circulatory) stiffness that can drive a flutter-type oscillation. The analytic case 3 (isotropic box, omega 0,
  real mass) settled to its static fixed point in 12 s, so the ladder did not exercise this. Not isolated: which feedback channel
  drives it, the effect of the ring fix on the growth, whether a velocity channel removes it. T18 opened.
  T15 ring count discrepancy noted: the worker counts 665 / 3 on the T15 snapshot, L39 says 665 / 4; not reconciled.
- L46 (2026-12-09, T18 parent; logs/l5_twoway/t18/README.md "Results", table.{md,json}; snapshot of T17 8be48220, N15 23070 / 23987
  with web_min_thickness 0.001, N15 gate 0 negative eigenvalues, flap 0.5414 / edge 0.6898 Hz; coned two-way, dt 0.01, 30 s; one switch
  per run). Tip-flap growth rate sigma (fit 6 s to end) and frequency: r0 control +0.0301 +- 0.0016 /s, 0.792 Hz (T17 N20 +0.030,
  0.79 Hz: N15 reproduces it); r2 deformed_twist off -0.1042 +- 0.0027 /s at 0.563 Hz (Rayleigh flap -0.1015 at 0.5414 Hz);
  r3 deformed_radius off +0.0403; r4 deformed_precurve off +0.0250; r6a zeta 0.10 -0.156 /s at 0.791 Hz (Rayleigh alone would give
  -0.51); r6b zeta 0.20 overdamped (half-amplitude 0.28 m at 6 s). r1 one-way (all three off) decays at -0.108 /s, 0.540 Hz over
  6-20 s (Rayleigh flap -0.1015, +6 %), then blows up numerically at 21.80 s.
  FINDING 1: the 0.79 Hz growing oscillation is driven by the deformed-twist feedback; with it off the coupled blade decays at the
  structural Rayleigh rate, with radius or precurve off it still grows. The stepper with the real mass and the Rayleigh damping
  behave as designed (r1 6-20 s, r2). FINDING 2 (new defect, separate from the oscillation): in r1 the 4th K_G(u) rebuild (step 2175,
  def_ratio 3.0e-2, ||K_G||_F 1.660e8, as the three before) is followed four steps later by ||K_G||_F 5.7e10 and a runaway
  (def_ratio 6.4 at step 2181, 4e75 at 2295, then NaN and "KSP did not converge in dynamic solve"); r0 rebuilt only at steps 1 and
  623 in 30 s, T17 N20 twice in 60 s, so a longer two-way run can reach the same path. Not diagnosed.
  Not shown (inference, parent): why the twist channel destabilises. Candidates, unranked: (a) sign or magnitude of the twist passed to
  the BEM (production _section_rotation, equal nodal weights, S8 / user L31 open; odd/tasks/rated-twist-sign-convention.md); (b) the
  missing aerodynamic damping: the fluid reads Displacement only, no blade velocity enters the BEM inflow (README section 2), while
  OpenFAST's AeroDyn sees the structural velocity, so a flap-twist circulatory coupling that OpenFAST damps aerodynamically is left
  only to zeta 0.03 here. r6a (coupling still worth about +0.35 /s at zeta 0.10) says the destabilising term is not a fixed offset.
  Decision for the user: which of (a) / (b) to test first, and whether the K_G rebuild blow-up is opened now as its own task.
- L47 (2026-12-09) User, on the L46 decision: hypotheses "Las dos en paralelo"; K_G blow-up "Sí, ahora" (S9). T19, T20, T21 opened.
- L48 (2026-12-09, T20 explorer, read-only; AeroDyn.f90 main https://github.com/OpenFAST/openfast/blob/main/modules/aerodyn/src/AeroDyn.f90,
  Jonkman https://forums.nlr.gov/t/issues-related-to-the-blade-element-momentum-bem-theory/8819 posts 5 and 7). AeroDyn SetInputsForBEMT
  forms the relative inflow as DisturbedInflow - BladeMotion%TranslationVel and projects it on orientationAnnulus for Vx / Vy; the
  disk-average velocity also subtracts the mean elastic velocity; RotationVel enters only as the torsion rate for unsteady aero (UA_Mod 3
  in our decks). No input flag switches the structural velocity off (not fully read; a cross-check without it needs a source patch).
  Our side: CCBlade builds Vx / Vy internally with no blade-velocity hook (engine.py:314); the participant reads Displacement only
  (fsi_participant.py:801); the solid has send_velocity_to_precice (config.py:373-374, stress_stiffened.rs:268,334-345, rotating-frame
  v) but the production run_rotor_fsi_solver path appears to write no velocity (fsi.rs:455-515 read, tail not read); the case template
  declares no Velocity data. Estimate (explorer's own, unverified, quasi-steady strip, guessed chord and generalized mass): aerodynamic
  1st-flap zeta about 0.2-0.3 after induction, sigma about 0.7-1 /s, several times the missing ~0.18 /s; plausible stabiliser, not
  proof, and r6a (still a coupling of about +0.35 /s at zeta 0.10) warns damping alone may not cure a circulatory flap-twist term.
  Literature value to fetch: Branlard et al. 2022, doi 10.1088/1742-6596/2265/3/032044. Design (not implemented): opt-in
  bem.structural_velocity (default off, bit-identical); Velocity exchanged Solid -> Fluid through preCICE (stepper v, no FD lag, no extra
  checkpoint state); Rust plumbing of velocity_write_data into run_rotor_fsi_solver (rebuild); per-strip mean velocity rotated with
  _to_rotating, flap component subtracted from Vx (cos cone), edge from Vy (sign to arbitrate); a CCBlade inflow hook. Tests: rigid
  uniform flap velocity v == wind change -v to rounding, v = 0 bit-identical, quasi-steady dF/dv vs 1/2 rho c W Cl_alpha with tolerance
  stated first, theta != 0 frame test, coupled T18 r0 on/off. Cost about 200-300 lines + 150 test lines + maturin rebuild.
- L49 (2026-12-09, T19 worker; commit 1e7d0273; logs/l5_twoway/t19/README.md section 1). Sign chain: NO sign error. Mesh +z rotation
  (LE at +x, thrust +y) is nose-up; _twist_mesh_to_bem = -1 (fsi_participant.py:626, _resolve_twist_sense :1089-1136); twist_def =
  ref + s * (factor * omega) (:960) to the BEM (:1345); CCBlade alpha = phi - (theta + pitch) (bem.f90:145,658); AeroDyn BlTwist
  positive to feather; OpenFAST tip twist 3.40 deg to feather, ours -3.13 deg in BEM sense, same sign (8 % less). Agrees with
  docs/validation_closures.md after revert 4ee98ab; odd/tasks/rated-twist-sign-convention.md E2 ("+z nose-down") predates the revert
  and is superseded. Real participant, rigid +2 deg about +z: dtheta -2.0000 deg (no key / 1.0), 0 (0), +2 (-1), -1 (0.5).
  Key bem.twist_feedback_scale (fluid yaml raw bem block; not a BEMConfig field): tests/bem/test_twist_feedback_scale.py RED 10 failed
  on the HEAD copy, GREEN 16 passed; differential on the IEA 15 MW participant: absent / 1.0 array_equal to HEAD; neighbouring
  validation suites 22 passed, 1 failed (test_elastic_twist_matches_the_nodal_section_rotation, known-red-full.txt:42, identical on
  HEAD); check.sh quick OK. Snapshot $SCRATCH/tmp/l5_t19/snap (T17 snapshot + this file; .so md5 3fa1b653, as T17). Runs N15 = T18 r0
  plus the key: s_m1 (-1) 11778160 sequana_cpu, s_05 (0.5) 11778162 sequana_cpu_bigmem. Not done: shell section rotation vs BeamDyn
  under the same load (T14 holds the linear split).
- L50 (2026-12-09, T21 worker, diagnosis only; logs/l5_twoway/t21/README.md, tools/diag_kg_rebuild{,_replay,_amp}.py; dev jobs
  11778158/177/189 spectral, 11778167/173/197 replay, 11778200 static). Verdict LIKELY, not shown end to end (no checkpoint at step
  2175; mean displacement reconstructed from 2 s snapshots, proxy within +1.2 % of the logged def_ratio at 13.91 s, 2.3x low at
  4.5 s, 1.5x high at 21.75 s). Mechanism: the K_G(u) rebuild assembles K_G on X0 + u_mean (rotor_fsi.rs:563-684,
  prestress.rs:169-190); A = K + K_G(u) + K_SP has a rotation-dominated local mode at z 112-114 m (the web-end / TE region of
  L16/L28/T16) where K_G is already -1.4e3 against K +3.2e3 at X0; A stays positive definite to 1.3x the 13.91 s state, 1 negative at
  1.4x, 22-29 negatives at the 21.75 s proxy. The Rayleigh damping is rebuilt from the current A (dynamic_newmark.rs:808-822), so those
  modes also get negative damping and K_eff is near-singular (amplification 21x / 178x per step at lambda -1.35e4 / -1.57e4; run
  250x, 12.5x, 16x, 12.5x over steps 2176-2179). Replay from t 20 s with K_G swapped to the 21.75 s proxy reproduces the runaway
  (7.6x / step), no swap stays bounded. Load and coupling normal to window 2178 (Force norm constant, 2-3 iterations). The per-step
  rebuilds from 2179 are a symptom (single-node max trigger, rotor_physics.rs:1343). Every rebuild after step 1 in every T18 run is
  followed by a local acceleration spike (x1.8-x20); only r1 at 2175 went exponential. Ruled out: stale / mixed K_G or KSP reuse,
  dropped centrifugal stiffening (||K_G|| 1.66-1.67e8, lowest eigenvalue 11.55 vs 11.57), units (K_G(X0) 1.6702e8 vs log 1.670e8),
  stress sign (tension-dominated, max +26 MPa), transient compressive stress, load / coupling jump. Not tested: the lumped-mass stepper
  as an independent cause. NOT DIAGNOSED, flagged: 2.4 rad nodal rotations in the linear static solution at z 102.4 m in all runs.
  A fix would touch (none made): reject a rebuilt K_G unless K + K_G + K_SP is positive definite, hysteresis / a non-single-node
  trigger; damping from a positive-definite part; the shell K_G rotation block; or the z 112-114 region itself. Parent: submitted the
  decisive control r1 with kg_use_deformed_coords false (T18 script, KGU=false, ONEWAY=true, N15, 30 s), job 11778206
  sequana_cpu_bigmem, run dir $SCRATCH/l5_twoway/t21/r1kgu-11778206.
- L51 (2026-12-09, parent, observation only). T19 run 11778160 (twist_feedback_scale -1, N15) FAILED: tip watchpoint diverged at
  t 14.25 s (displacement ~1e78), solid died with "Newmark stepper error: PETSc error -1 in context 'KSP did not converge in dynamic
  solve'", the job then hung to its 4 h TIMEOUT. Run dir $SCRATCH/l5_twoway/t19/s_m1-11778160. Growth rate and frequency not yet
  extracted; to be read together with the 0.5 run (11778162, running) before any conclusion.
- L52 (2026-12-09) User: "T20 si lo apruebo". Parent: T20 design (L48) approved for implementation: opt-in bem.structural_velocity
  (default off, bit-identical), Velocity Solid -> Fluid through preCICE, tests as listed in L48.
- L53 (2026-12-09, parent, T20 implementation, uncommitted at the time of writing). Python: BEMSolver.compute(structural_velocity=(v_n, v_t))
  offsets CCBlade's inflow for the call (Vx - v_n, Vy + v_t; wraps the name-mangled _CCBlade__windComponents, engine.py); participant
  key bem.structural_velocity (bool, default false), ctor / yaml velocity_data (default "Velocity"), read each sub-iteration, rotated
  with _displacements_from_partner, strip mean projected on projector._strip_load_normal(k) (v_n, +Np) and _rotor_tangential_dir
  (v_t, +Tp) (fsi_participant.py _strip_structural_velocity, _compute_forces(velocities=)). Solid: solver.rotor.send_velocity_to_precice
  (+ velocity_write_data, default "Velocity") read in rotor.py and passed as run_rotor_fsi_solver(velocity_write_data=...); Rust
  RotorFsiConfig.velocity_write_data, write after the Displacement write in rotor_fsi.rs (stepper current_v on interface dofs,
  disps_to_inertial at theta_target), PyO3 keyword with default None (fsi.rs). Tests tests/bem/test_structural_velocity.py (32 passed
  in tests/bem): no / zero velocity bit-identical; uniform v_n = c equals wind Uinf - c and v_t = dOmega r equals Omega + dOmega (Np, Tp,
  alpha rtol 1e-9, rotor without cone / tilt / yaw / shear / prebend); downwind flap velocity lowers Np; malformed input rejected;
  strip projection; key off calls the BEM without the argument. Finding while testing: the engine evaluates the two end stations at
  radii different from blade_aero.r (rotor.r - blade r = +1.17 m root, -0.29 m tip), so the Omega equivalence holds on rotor.r. NOT
  done: the L48 quasi-steady dF/dv vs 1/2 rho c W Cl_alpha test (no justified tolerance: the BEM induction responds, the strip value is
  frozen-wake); a Rust-side test of the velocity write; a theta != 0 frame test. RED was not observed before the implementation (tests
  and code written in the same step). Remaining: wheel build (logs/check/t20_maturin_build.log, $SCRATCH/tmp/t20_wheel), snapshot
  $SCRATCH/tmp/l5_t20/snap (T19 snap + engine.py, fsi_participant.py, rotor.py + the new .so), scripts/slurm/l5_t20_run.sbatch (T19 copy
  + SV=true: fluid bem.structural_velocity, solid solver.rotor.send_velocity_to_precice, Velocity declared / used / written / read /
  exchanged in the generated precice-config.xml, convergence measures and acceleration data unchanged), login dry generation, coupled
  T18 r0 with SV=true (N15, 30 s), check.sh quick, commit.

- L54 (2026-12-09, T20 worker; logs/l5_twoway/t20/README.md, scripts/slurm/l5_t20_run.sbatch). Built / installed the L53 extension:
  plain `maturin develop --release` installed a non-importable .so (the crates/target/release artifact had been patched in place by the
  parent's `maturin build`: hashed NEEDED names libslepc-9b11be1e / libpetsc-b18a6807, ImportError libslepc-9b11be1e.so.3.25); fixed with
  CARGO_TARGET_DIR=$SCRATCH/tmp/l5_t20/target, .so md5 204e5b01 (T17 / T19 .so 3fa1b653), run_rotor_fsi_solver signature ends with
  velocity_write_data=None. Snapshot $SCRATCH/tmp/l5_t20/snap = T19 snapshot + engine.py, fsi_participant.py, rotor.py + the new .so;
  diff -rq against the working tree (src/aeroelast, tools/l5tw_t5_cases): nothing differs. Rust since the T17 .so (built 12-08 11:37):
  only 39cc799b (12-08 12:25): lump_full_mass_diag refactor in run_rotor_fsi_solver (same arithmetic) plus code off the FSI path
  (install_rotating_operator, run_newmark_reduced_response, accessors, tests), and the uncommitted T20 velocity write (inactive when
  velocity_write_data is None); so SV=false is the T18 r0 baseline up to that refactor; not verified bit-equal to r0-11777893, the
  same-snapshot sv_off run is the baseline. Script l5_t20_run.sbatch = l5_t19_run.sbatch + SV=true|false (default false) + DRY=true;
  SV=true patches the generated case only: fluid bem.structural_velocity, solid solver.rotor.send_velocity_to_precice, precice-config
  Velocity (data, 2 mesh uses, Fluid read, Solid write, Solid -> Fluid exchange), each insertion checked (exit 3), convergence measures
  and IQN-ILS data untouched. Login dry generation: SV=false cmp-identical to a l5_t19_run.sbatch generation (fluid, solid, precice);
  SV=true differs by +1 line fluid, +1 line solid, +6 lines precice. Smoke 11778826 (dev, SV=true, MAXT 0.3, N15): COMPLETED 0:0 in 6:26,
  both exit 0, 30 windows, solid "interface velocity→preCICE ENABLED: data=Velocity", fluid "bem.structural_velocity on", preCICE maps
  Velocity Solid-Mesh -> Fluid-Mesh each sub-iteration; velocity magnitude at the BEM not checked. Checks: tests/bem 32 passed;
  check.sh quick OK (75 passed, 1 xfailed, 88 s); ruff clean on the 4 files. Submitted, same snapshot, T18 r0 settings (N15, WF false,
  30 s, CONE, 8 tasks, 4 h): sv_on 11778845 sequana_cpu_bigmem ($SCRATCH/l5_twoway/t20/sv_on-11778845), sv_off 11778846 sequana_cpu
  ($SCRATCH/l5_twoway/t20/sv_off-11778846); analysis command in the README section 8. Covers S9 (velocity channel) plumbing and the
  comparison runs; S5 not closed by this entry.
- L55 (2026-12-09, T19 analysis, parent/worker; logs/l5_twoway/t19/README.md section 7, table.md, table_t2-12.6.md; tool logs/l5_twoway/t18/analyze.py unchanged, tip-flap "Tip Disp Y [m]"; all N15, coned two-way, dt 0.01, T18 r0 settings; s_05 11778162 COMPLETED 30 s, s_m1 11778160 solid died at step 1425). Growth rate sigma (fit 6 s to end): scale 1 (r0) +0.0301 +- 0.0016 /s, 0.792 Hz; scale 0.5 (s_05, 6.0-28.3 s) -0.1204 +- 0.0202 /s, 0.589 Hz, halves -0.129 / -0.044 (se is a lower bound); scale 0 (T18 r2) -0.1042 +- 0.0027 /s, 0.563 Hz. Scale -1 (s_m1): 6 s window not fittable (3 blocks); over 2.0-12.6 s sigma -0.0542 +- 0.0029 /s, 0.519 Hz, mean tip 19.31 m, half-amplitude 15.3 -> 9.6 m (window ends at step 1260: from 1261 Max Disp separates from the tip). Same 2.0-12.6 s window for all: r0 +0.0578 +- 0.0277 (0.789 Hz; r0 over 4.0-12.3 s is +0.002 +- 0.014, growth not resolved that early), s_05 -0.0919 +- 0.0283 (0.597), r2 -0.0860 +- 0.0073 (0.564). Findings: (1) sigma is NOT linear in the twist scale: the line through s 0 and 1 predicts -0.037 at s 0.5 (observed -0.120, 4 se) and -0.230 at s -1 on the same-window line (observed -0.054, different amplitude); growth only at s 1, s 0.5 within about 1 se of s 0: a threshold between 0.5 and 1, not bracketed; frequency is monotone in s (0.519, 0.564, 0.59-0.60, 0.79 Hz) with a 0.59 -> 0.79 step between 0.5 and 1. (2) Sign: s -1 neither grows (to 12.6 s) nor shows a clean structural decay (-0.054 vs Rayleigh -0.098 at its frequency, vs -0.086 for s 0 on the same window); with L49 (no sign error in the chain) the data give no support to a sign error. (3) Magnitude: the instability needs a twist gain somewhere in 0.5-1; this does not show the production twist is too large (L49: tip twist 3.13 vs 3.40 deg, 8 % less than OpenFAST); the BeamDyn section-rotation comparison (S9 a) is not done. s_05 means over 6.0-28.3 s (plain means of bem_report.csv; T18 reported only the tip mean): tip 15.96 m, torque 1.993e7 N.m, thrust 2.383e6 N, power 1.578e7 W; r2 (6.0-29.4 s) 17.44 m, 1.994e7, 2.494e6, 1.578e7; r0 12.79 m, 1.380e7, 2.101e6 (mean of a growing oscillation, torque sd 42 %). s_m1 solid log before the blow-up: K_G rebuilds at 1, 452, 1249 (def_ratio 2.0027e-2, ||K_G||_F 1.662e8), 1309 (3.05e-2), 1311, 1312 (4.93e8), 1313 (5.33e9), then every step (def_ratio 551 and ||K_G|| 3.2e12 at 1326); Max Disp / Tip Disp Mag 1.0014 until 1260, 1.058 at 1263, 1.33 at 1271, Max Disp 348 m at 1301 with the tip 11 m, NaN torque / thrust from 1301, tip 3.5 / -23 / -217 m at 1310 / 1311 / 1312, solid error at step 1425 (t 14.25 s): the K_G(u) rebuild signature of L50 (rebuild at def_ratio 2e-2, then off-tip growth); tip diverged about 40 steps after the off-tip growth began; not diagnosed with eigenvalues. s_05 rebuilt at 1, 456, 1934 (2.0e-2) and stayed bounded, with an intermittent off-tip excess after 1934 (up to 1.097). Not determinable: scale -1 beyond 12.6 s, the threshold position, repeats (one run per scale), s_05 second-half rate. Covers S5 (partly) and S9 (a): sign not supported, magnitude sensitivity shown, magnitude correctness and BeamDyn comparison open.
- L56 (2026-12-09, T21 analysis, parent/worker; logs/l5_twoway/t21/README.md section 7, table.md, table_t6-20.3.md; estimator logs/l5_twoway/t18/analyze.py unchanged; run $SCRATCH/l5_twoway/t21/r1kgu-11778206 = T18 r1 settings (ONEWAY, N15, 30 s) with kg_use_deformed_coords false, COMPLETED 0:0 in 53:11, 3000 windows). Bounded through 30 s: max Max Disp 33.73 m at 0.95 s (start-up), last-second tip Y 17.29-18.33 m, no non-finite value, Max Disp / Tip Disp Mag <= 1.0019 after 1 s; T18 r1 (K_G(u) true) reached > 1e6 m at 21.84 s. K_G rebuilds: one line, step 1 (K_G(u)=false, ||K_G||_F 1.670e8 as r1); none after, because with the flag off the deflection ratio is forced to 0 and the trigger needs the flag (rotor_fsi.rs:595-613) and omega is constant; so no rebuild follow-up spike to compare (L50 x1.8-x20 not checkable; accelerations not logged). Off-tip proxy Max Disp / Tip Disp Mag: T18 r1 up to 2.88 after the step-1391 rebuild, 1977 in the runaway; r1kgu <= 1.0019. Tip flap sigma 6.0-28.4 s -0.1010 +- 0.0025 /s at 0.540 Hz vs Rayleigh flap -0.1015 /s at 0.5414 Hz; on r1's good range 6.0-20.3 s r1kgu -0.1056 +- 0.0034 vs r1 -0.1073 +- 0.0030, 0.540 Hz both (same within 1 se). Verdict: consistent with L50 (blow-up absent when the K_G(u) path is off, everything else equal; stepper, mass, Rayleigh damping and the one-way case do not blow up by themselves at about 22 s); the L55 s_m1 blow-up (3rd rebuild, step 1249 -> off-tip growth from 1261) shows the same signature in a two-way run, s_05 a bounded off-tip excess after its step-1934 rebuild. Not proven: the control switches off the deformed-coordinate assembly and the rebuild trigger together (a rebuild at X0 not exercised); the negative-eigenvalue / negative-damping chain remains the L50 proxy result (no checkpoint at 2175); one run each, no repeat of r1; def_ratio level alone does not decide (r1 survived 2.0e-2 at 1391, s_m1 did not at 1249); the cost of kg_use_deformed_coords=false for rated-state numbers was not measured (diagnostic, not a fix); no production fix made, needs the user. Covers S5 / S9 (K_G blow-up task).
- L57 (2026-12-09) User: "podemos ir haciendo lgo mientras esperamos?". Parent, two cheap items while T20 sv_on / sv_off run:
  (1) cost of kg_use_deformed_coords false on the one-way tip, from existing runs (no new job): mean tip displacement over 6.0-20.3 s,
  N15, awk on precice-Solid-watchpoint-tip.log (1431 samples each): T18 r1 (KGU true, before its blow-up) ux 0.2655 uy 17.3317
  uz 0.0351 m; T21 r1kgu (KGU false) ux 0.2669 uy 17.3525 uz 0.0340 m; flap mean +0.12 %. One-way only (loads do not depend on the
  deformation, so torque / thrust are the same by construction); the two-way cost is NOT measured. (2) T19 threshold run submitted:
  twist_feedback_scale 0.75, T19 snapshot and script, N15, 30 s, job 11778915 sequana_cpu_bigmem, run dir
  $SCRATCH/l5_twoway/t19/s_075-11778915.

- L58 (2026-12-09, T20 worker, uncommitted; covers S9; the two rules L53 left untested). Rust: the inline gather + rotate of the
  interface velocity in rotor_fsi.rs was extracted unchanged into `RotorFsiSolver::interface_velocity_global(theta) -> Option<(&str,
  Vec<f64>)>` (None when velocity_write_data is None; stepper current_v on the interface dofs, 0 for an out-of-range dof,
  disps_to_inertial at theta); the run loop calls it and writes the pair (non-test change: one helper + a 10-line block replaced).
  3 tests: written = closed-form Rodrigues R(0.7) v about axis (1,2,2)/3, max abs error < 1e-14 (one 3x3 rotation of O(1) inputs);
  the out-of-range dof gathers 0 (theta 0 returns the gather exactly); None writes nothing. Mutants killed (build + sequana_cpu_dev
  run, logs/check/t20_rust_red_*): R^T instead of R (1 failed / 2 passed) and theta forced to 0 (same), so the
  tests can fail; green 3 passed (job 11778952), module rotor_fsi::tests 25 passed (11778956), both COMPLETED 0:0, binary built with
  $SCRATCH/tmp/t20_cargoenv.sh (ladder cargoenv with the t5e target) and run with scripts/slurm/ladder_cargo.sbatch (the t5e script
  lacks psm2-compat: libpsm_infinipath not found, job 11778951 exit 127). Extension rebuilt with CARGO_TARGET_DIR=$SCRATCH/tmp/l5_t20/target
  maturin develop --release (logs/check/t20_maturin_develop_v2.log; .so md5 50e97684, import ok, signature ends velocity_write_data=None);
  the L54 snapshot of the running jobs is untouched. Python (tests/bem/test_structural_velocity.py, +2): v written as R(0.7) v
  (fp._to_inertial = v @ R.T = disps_to_inertial, rotor_physics.rs:128-140) and read with _displacements_from_partner comes back as v
  to 1.1e-16 (bound 1e-14) and gives the same (v_n, v_t); without the read rotation v_n / v_t differ by 0.14 / 0.24 m/s (> 1e-2), and
  a mutant with no read rotation fails the round trip (0.84). Checks: tests/bem 34 passed; ruff check clean (ruff format --check flags
  the file at HEAD as well, untouched); check.sh quick OK (75 passed, 1 xfailed). Still untested: the write through preCICE itself
  (participant.write_data with the helper's output, vertex ids), the Rust-written vs Python-read round trip across the extension, and
  the L48 quasi-steady dF/dv magnitude.
- L59 (2026-12-09, parent; T20 N15 result; logs/l5_twoway/t20/table.md, logs/l5_twoway/t18/analyze.py unchanged, series 'Tip Disp Y [m]' of
  bem_report.csv, fit 6 s to end). Same snapshot ($SCRATCH/tmp/l5_t20/snap), N15, 30 s, T18 r0 settings. sv_off (11778846) reproduces
  T18 r0: sigma +0.0301 +- 0.0017 /s at 0.792 Hz, mean 12.80 m, half-amplitude 5.89 -> 10.32 m (r0: +0.0301 +- 0.0016, 0.792 Hz, 12.80 m,
  5.88 -> 10.31), so the snapshot change (39cc799b mass-lumping refactor + T20 code off) does not move the baseline. sv_on (11778845,
  bem.structural_velocity true): no growth; the estimator finds only 4 period blocks with half-amplitude >= 0.02 m and returns no fit.
  5 s bins of bem_report.csv (awk, plain means), sv_on: tip Y mean 14.159 / 14.192 / 14.095 / 14.156 / 14.170 m and peak-to-peak
  0.308 / 0.189 / 0.202 / 0.230 / 0.228 m for 5-10 ... 25-30 s; thrust 2.231-2.240e6 N, torque 1.938-1.954e7 N m per bin. sv_off same
  bins: pk-pk 12.7 -> 21.2 m, torque falling 1.59e7 -> 1.09e7 N m. Start-up: sv_on reaches its level without overshoot (tip velocity
  max +12.3 m/s in 0-2.5 s, never negative there). Max Disp / Tip Disp Mag <= 1.0018 after 20 s; 2 K_G rebuild lines in each solid log,
  no NaN in the solid logs. OPEN, not explained: (1) the residual 0.19-0.23 m peak-to-peak does not decay between 10 and 30 s; its
  frequency and source are not identified. (2) The sv_on fluid log holds 6410 CCBlade "NaNs at i/53" lines (stations 45-52, bracket
  pi/2..pi, i.e. inflow angle beyond 90 deg), none in sv_off; sampled converged windows show zeroed outboard Np only at t 0.3 s (3 of 8
  stations) and none at 0.05-0.2, 0.5-5, 10, 20, 29.99 s, consistent with the impulsive start where the tip flap velocity exceeds the
  wind speed (relative axial inflow negative, no BEM solution, CCBlade zeroes the strip); not every window was checked and the log
  timing of the prints is not reliable (stdout buffering). The means above are N15 numbers of a 30 s run, not validation values: no
  comparison against OpenFAST is made at N15. Next: N20, 60 s, SV=true, same snapshot (T17 settings: WF=false, CONE=true), job 11778983
  sequana_cpu_bigmem, run dir $SCRATCH/l5_twoway/t20/n20_sv_on-11778983.
- L60 (2026-12-09) User, on the production default of bem.structural_velocity: "el valor por defecto es el que mejores resultados
  fisicamente entregue". Parent: decision rule recorded; the default is chosen by the physical result, not by backward compatibility.
  Evidence so far (L59, N15 only): on removes the coupled flap growth, off does not settle. The switch is applied after the N20 60 s
  run (11778983) is read against the OpenFAST means (L9), not before. Flipping the default touches three things that must change
  together or preCICE fails at initialize: bem.structural_velocity (fluid), solver.rotor.send_velocity_to_precice (solid), and the
  Velocity data in every precice-config that the two participants share (templates tools/l5tw_t5_cases, cases/l5_oneway_rated, tests).
- L61 (2026-12-09) User: "entonces cerramos aqui y volvemos cuando terminen, si es que no tenemos mas nada para hacer". HANDOFF.
  Running at close (both sequana_cpu, submitted about 11 min before): 11778983 l5t20_n20_sv (N20, 60 s, SV=true, T20 snapshot, expected
  about 4 h, limit 6 h, run dir $SCRATCH/l5_twoway/t20/n20_sv_on-11778983) and 11778915 l5t19_s_075 (N15, 30 s, twist_feedback_scale
  0.75, T19 snapshot, expected about 1.5 h, run dir $SCRATCH/l5_twoway/t19/s_075-11778915). Resume, in this order: (1) read the N20 run:
  `scripts/aeroenv.sh python -I logs/l5_twoway/t18/analyze.py --md logs/l5_twoway/t20/table_n20.md --json
  logs/l5_twoway/t20/table_n20.json n20_sv_on=$SCRATCH/l5_twoway/t20/n20_sv_on-11778983`, 5 s bin means of bem_report.csv (tip Y, thrust,
  torque) as in L59, the CCBlade "NaNs at" count and where in time, the residual oscillation (L59 open 1), then the means against the
  OpenFAST flexible means (thesis plan L9) and the T5f reds; (2) if N20 settles and compares better, apply the L60 default switch (three
  places together) with tests; (3) read the 0.75 run with the T19 method (L55) to place the twist-gain threshold; (4) decide the K_G(u)
  rebuild defect (T21, L50/L56): fix or kg_use_deformed_coords false, after measuring its two-way cost; (5) then the list the parent gave
  the user for the Zhou comparison: re-measure T5f and the one-way gate T2 on the settled case, a two-way + rigid run in Zhou's
  configuration (the repo's Zhou numbers are at cone / tilt 0), declare the remaining reds. User rule of this session: single-node jobs
  over 20 min go to sequana_cpu (Engram fem-shell/slurm/single-node-long-jobs-sequana-cpu). Commits of the session: aafef9e4 (T20),
  15b9c445, aff42e4c (T20 tests), 35a53f68, 52a14f6a and the docs commits between; nothing pushed.
- L62 (2026-12-09, parent; resume step 1 and 3 of L61). User: "continuamos, ya termino todo en el hpc".
  * T20 N20 (11778983 COMPLETED 3h36, gmsh N20 merged mesh, 60 s / 6000 windows, bem.structural_velocity true, T17 settings, T20
    snapshot; logs/l5_twoway/t20/table_n20.{md,json}). SETTLED: the last revolution (52.063-60 s, 794 windows) and the one before
    give the same means to 6 digits (T 2.22530e6 N, Q 1.93787e7 N m, P 1.53418e7 W, tip Y 13.9914 m), so the 0.16-0.22 m
    peak-to-peak of the 5 s bins (L59 open 1) is the rotor-periodic response, not a residual instability; estimator sigma
    -0.0043 +- 0.0044 /s (neutral), f 0.251 Hz (2P = 0.252 Hz), half-amplitude 0.15 -> 0.07 m. Its harmonic content (1P vs 2P) and
    source (tilt, gravity) are not decomposed. 5 s bins 5-60 s: T 2.2209-2.2310e6, Q 1.9315-1.9481e7, tip Y 13.941-14.042 m. Solid log:
    0 NaN, 2 K_G rebuild lines. Fluid log: 5894 CCBlade "NaNs at" lines, all in the last 5898 lines of 205866 (flushed at exit), so
    the log cannot place them in time (L59 open 2 stays: start-up is the hypothesis, not shown).
  * Against the references of L32 (OpenFAST SONATA [deck]; the references and our rigid twin are the T5f ones, pre-merge mesh, not
    re-measured here): power 15.342 MW vs 15.311 [15.351] PASS (+0.20 %); thrust 2.2253 MN vs 2.184 PASS (+1.89 %); vs T5f N20
    (15.346 MW, 2.2265 MN) -0.03 % / -0.05 %. Flex-minus-rigid with the T5f rigid (15.831 MW, 2.4891 MN, derived from the L32
    percentages): power -3.09 % vs -2.72 RED, thrust -10.60 % vs -11.78 RED, as T5f. Tip node flap (csv Tip Disp Y) 13.991 m vs
    SONATA 15.035 RED (-6.9 %), vs deck 14.583 PASS (-4.1 %); T5f tip node 14.016 (-0.18 %). Tip Disp X 1.427 m (T5f axis read
    1.422, OpenFAST 1.567: RED -8.9 %, node vs axis read not the same definition). Twist not read (needs the T5f report tools on
    the snapshots). Net: with the real mass (ca7ff689) the SV=off case has no steady value (T17, L45); SV=on settles and lands on the
    T5f values; no verdict of L32 changes. The L60 condition (settles, compares no worse) holds: default switch to be applied.
  * T19 scale 0.75 (11778915, N15, 30 s; logs/l5_twoway/t19/table_s075.{md,json}): decay, sigma -0.0404 +- 0.0079 /s (halves
    -0.068 / -0.023), 0.747 Hz, half-amplitude 4.86 -> 1.44 m, mean 15.04 m, no NaN. With L55 (0.5: -0.120, 1: +0.030) the
    threshold gain is bracketed in (0.75, 1); a straight line through 0.75 and 1 crosses zero at 0.89 (two points, the 0.5-0.75
    slope differs, so this is an estimate, not a measurement). Production twist feedback (scale 1, SV off) sits about 12 % above
    the stability limit at N15.
- L63 (2026-12-09, parent; L61 resume step 2, the L60 default switch). bem.structural_velocity defaults to true
  (fsi_participant._structural_velocity_enabled); solver.rotor.send_velocity_to_precice is Optional, None = solver default: on in
  the corotational rotor solver (rotor.resolve_velocity_write_data, the runner hands rotor.to_dict()), off as before in the
  inertial and stress-stiffened solvers (not measured there; docs/validation_results_v01_v02_v04.md:311 records an anomaly with
  it on). Velocity added to the three two-way preCICE configurations (cases/l5_twoway_rated, its smoke, tools/l5tw_t5_cases
  template: declaration, 2 mesh uses, Fluid read, Solid write, exchange; not a convergence measure, not in the IQN list). The
  one-way cases (cases/l5_oneway_rated, smoke) and tools/ladder_case3_cases set both keys false explicitly and keep their XML, so
  their results keep their provenance. scripts/slurm/l5_t20_run.sbatch: SV default true, SV=false writes both keys false and removes
  the six Velocity lines (needs a snapshot after this commit). docs/cli-reference.md documents the two keys. RED first:
  tests/test_structural_velocity_default.py failed at import (resolve_velocity_write_data absent); GREEN 169 passed, 3 skipped
  (that file, tests/bem, ch6 and frontiersin prepared-case tests); ruff clean; check.sh quick OK (75 passed, 1 xfailed).
  Through preCICE: two-way smoke 11779423 (sequana_cpu_dev, 14 min, working tree, no key in either yaml) COMPLETED, 50 windows,
  solid log "interface velocity->preCICE ENABLED: data=Velocity", fluid log "bem.structural_velocity on". Its fluid log holds 4454
  CCBlade "NaNs at" lines in 0-0.5 s (the N20 60 s run: 5894 in all), which supports the start-up reading of L59 open 2 (different
  case and mesh, so support, not proof). NOT changed and to know: the BEM fluid yamls under tests/IEA15MW omit the key and their
  XMLs already carry Velocity, so any rerun of those cases now includes the structural velocity; external case folders whose
  preCICE configuration lacks Velocity fail at initialize until the data is added or both keys are set false. SV=false sbatch
  path checked for syntax only, not run.
- L64 (2026-12-09) User, to the parent's proposal (1: twist read of the settled run + rigid re-measured on the same mesh; 2: N30 with
  structural velocity for the mesh band): "si metele. lo otro es que no se que seria mejor sobre KG? creo que correr con las
  coordenadas deformadas no seria lo mas eficientenumericamente, pero tal vez si lo fisicamente mas factible. que crees tu?".
  Parent: T22 and T23 opened. The K_G question is answered in the session as an opinion; T21 stays undecided until the user chooses.
- L65 (2026-12-09, T22/T23, worker; outputs logs/l5_twoway/t23/{README.md,report.md,table.md}, logs/l5_twoway/t22/README.md; new
  scripts/slurm/l5_t23_{rigid,cross}.sbatch; no tool change needed). Mesh of every T23 number: merged gmsh N20 (chord_divisions 20,
  span_aspect 1, tip_cap True, web_min_thickness 0.001, 33091 nodes / 33138 elements), run 11778983; T5f N20 is the pre-merge mesh
  (side by side, not a same-mesh delta). vs OpenFAST SONATA [deck], 5 % band: power 15.3418 MW +0.20 % PASS [-0.06 PASS]; torque
  19.3787 MN m +0.20 % PASS; thrust 2.2253 MN +1.88 % PASS [+1.81]. Rigid twin re-measured on the same mesh (11779448): 2.4890 MN,
  19.9963 MN m, 15.8307 MW (BEM-only, identical to the T5f/T17 rigid). Flex-minus-rigid: power/torque -3.089 % vs -2.726 / -2.717
  [-2.469 / -2.461] RED (+13.3 / +13.7 % rel); thrust -10.593 % vs -11.780 [-11.723] RED (-10.1 % rel). Tip flap axis read 14.086 m
  vs 15.035 RED (-6.31 %); tip node 13.991 RED (-6.94 %) [deck 14.583 PASS -4.06 %]. Tip edge axis 1.422 m vs 1.567 RED (-9.21 %);
  node 1.427 RED [deck 1.324 RED +7.78 %]. Twist 0.6/0.8/0.95 R production read -0.387 / -2.182 / -4.312 deg vs -0.909 / -2.409 /
  -3.672: RED -57.4 / -9.4 / +17.5 %; rigid-slab read -0.432 / -2.407 / -5.396: RED -52.4 %, PASS -0.06 % (two opposite errors,
  nonlinearity -0.401 vs structure +0.346 deg, and not mesh-converged in T5f: not agreement), RED +47.0 %. Health: 6000 windows,
  revolution drift <= 1e-6, K_G rebuilt at steps 1 and 663 only. Sampling spread of the snapshot reads <= 0.0018 m flap, 0.0023 deg
  twist. Cross-application 11779451 on the run mesh: tip-flap gap +0.949 m = reference closure +0.460, load -0.289, BeamDyn nl
  -0.328, structure +1.127, coupled-vs-static -0.021 (T5f: +0.934, same split); 0.6 R twist gap -0.476 deg about half nonlinearity,
  half linear structure. T23 minus T15 (same mesh, SV off, no web floor): power -0.06 %, thrust -0.13 %, flex-rigid power -0.06 pp.
  No number is claimed mesh-converged until T22. T22: 11779446 (sequana_cpu, ntasks 8, 8 h), run dir
  $SCRATCH/l5_twoway/t22/n30_sv_on-11779446, snapshot $SCRATCH/tmp/l5_t22/snap = git archive of 3d2c90af with the T20 .so copied in
  (md5 204e5b01; not rebuilt, the Rust diff to HEAD is test-only by reading the diff); DRY case diff vs the N20 case: chord_divisions
  20 -> 30, the two velocity keys absent (defaults since L63), one XML comment line. Solid log shows the velocity write ENABLED and
  the fluid log the structural velocity on (parent check).
- L66 (2026-12-09) User, on the K_G(u) decision (parent recommended reference coordinates as the consistent linearised model, cost
  in two-way not measured): "corelo antes de tomat cualquier decision sobre K_G creo qu lo mejor seria medir los dos". Parent: T24
  opened. The deformed-coordinates side is the settled run 11778983 (kg_use_deformed_coords true, T23); the reference-coordinates
  twin is 11779467 (sequana_cpu, ntasks 8, 6 h; l5_t20_run.sbatch KGU=false SV=true N=20 WF=false CONE=true MAXT=60 OUT=t24, snapshot
  $SCRATCH/tmp/l5_t22/snap, run dir $SCRATCH/l5_twoway/t24/n20_sv_kgu0-11779467). The two runs differ in snapshot (T20 vs T22: the
  L63 default switch, same behaviour by the T22 DRY diff) besides the key. To read on finish: the case echo of kg_use_deformed_coords
  false, then the T23 report recipe (logs/l5_twoway/t23/README.md).
- L67 (2026-12-09) Native review of 3c1ac252 (lineage review-b69c872a7819ac09, lenses risk + reliability, user: "correlos"):
  approved, 5 non-blocking findings; its acknowledgement was refused as not current because the parent had committed L64-L66 and
  the T23 sbatch files on top before acknowledging (parent ordering error). Offered: leave it, or a new review of 410110d5..HEAD.
  User: "me da igul lo unico que me importa es que sea fisicmente consistente". Parent: the review is left as it is by the user's
  disposition (no new lineage). The one finding that is a physical-consistency hole is taken as S10 / T25: the BEM reads Velocity
  by default with any solid solver, the solid writes it by default only in the corotational solver; with Velocity declared in the
  XML and an inertial or stress-stiffened solid the BEM reads zeros and logs the structural velocity as on. Other findings (test of
  the inertial default evaluates the expression only; case-consistency test covers six folders; SV sbatch with an old snapshot
  exits 3; external cases) recorded, not acted on.
- L68 (2026-12-09, T25, worker + parent). BEMFSIParticipant._require_written_structural_velocity (static, pure): at a converged
  window (inside `if adapter.is_time_window_complete`, after advance), with a previous window stored, the rotating-frame displacement
  changed and every component of the Velocity read exactly 0.0 -> RuntimeError naming solver.rotor.send_velocity_to_precice,
  bem.structural_velocity and the Velocity data of the preCICE configuration. No tolerance; never at the first window, with an
  unchanged displacement, with any nonzero component, or with the key false. RED: 5 tests failed (AttributeError, method absent);
  GREEN: tests/bem + tests/test_structural_velocity_default.py 50 passed; ruff clean. Through preCICE: two-way smoke 11779492
  (working tree with the guard) COMPLETED, 50 windows, no RuntimeError or Traceback in either log. At 0.5 s it gives thrust
  1.090553e6 N, torque 5.834148e6 N m, tip Y 4.925425 m against 1.090378e6 / 5.834704e6 / 4.925207 of smoke 11779423 without the
  guard: relative differences 1.6e-4 / 1.0e-4 / 4.4e-5. The guard does not enter any numeric path, and the preCICE convergence
  limit is 1e-4, so run-to-run variation of the implicit coupling is the likely reading; whether two identical runs repeat to
  more digits was NOT measured, so this is not shown. Not exercised: the guard firing in a real coupled run (unit tests only), and
  coupling schemes other than the production one (a Velocity lagging the Displacement by a window would fire it spuriously).
- L69 (2026-12-10, T24, worker; logs/l5_twoway/t24/{table.md,README.md,report.md}, scripts/slurm/l5_t24_cross.sbatch; SLURM 11779697,
  11779700, 11779708, 11779709). Twin check: the generated cases differ in kg_use_deformed_coords (true in 11778983, false in
  11779467), the two velocity keys explicit vs defaulted, one XML comment line; same mesh (merged gmsh N20, 33091 / 33138), same
  .so md5 204e5b01; snapshots differ (T20 vs T22, default resolution of the velocity keys only, by reading the diff). Reference
  minus deformed, same mesh, same rigid twin (T23): power 15.3926 vs 15.3418 MW (+0.33 %), torque +0.33 %, thrust 2.2358 vs 2.2253
  MN (+0.47 %), all PASS on both sides. Flex-minus-rigid power/torque -2.767 vs -3.089 % (+0.32 pp): vs SONATA -2.726 / -2.717 the
  reference side PASSES (+1.5 / +1.9 % rel), the deformed side is RED (+13.3 / +13.7 %); vs deck both RED. Flex-minus-rigid thrust
  -10.172 vs -10.593 % (+0.42 pp), RED on both (further from -11.78). Tip flap axis 14.183 vs 14.086 m (+0.69 %), tip edge 1.434
  vs 1.422 m (+0.81 %), RED on both. Twist production read 0.6/0.8/0.95 R: -0.380/-2.146/-4.268 vs -0.387/-2.182/-4.312 deg
  (+2.0/+1.6/+1.0 %), RED on both; rigid-slab 0.95 R -5.019 vs -5.396 (+7.0 %). Against the S6 mesh band (1 %, 0.2 pp): means and
  tip flap/edge inside, the three deltas and every twist outside. Health: both 6000 windows, 0 NaN, revolution drift <= 1e-7, growth
  neutral (-0.0043 +- 0.0044 and +0.0005 +- 0.0037 /s). K_G rebuilds: deformed at steps 1 and 663 (def_ratio 1.0e-2, ||K_G||_F
  1.994e8 -> 1.991e8, -0.15 %), reference at step 1 only. Cost: 3:36:02 vs 3:28:33 (different nodes, one sample each), coupling
  iterations 4.039 vs 4.031 mean, max 20 vs 12. OPEN: (a) the two runs are identical for windows 1-10 and differ from window 11
  (7e-9), about 1.5e-3 by window 600, i.e. BEFORE the step-663 rebuild: the key changes something other than the rebuild, not
  identified; no repeat run exists, so no noise floor; (b) a 0.32 pp change of the thesis delta from a 0.15 % change of ||K_G||
  is large and not explained; (c) one mesh, one operating point, 60 s. The reference side agreeing better with SONATA on the
  power delta is not by itself evidence that it is the right model (physics discipline 2, 8): thrust delta moves away, and the
  mechanism is not understood.
- L70 (2026-12-10, parent + explore; T24 open (a)). Code trace: Python only forwards kg_use_deformed_coords (rotor.py:484, :2435);
  in rotor_fsi.rs the flag acts only inside K_G rebuilds (compose_deformed_coords(X0, u_mean) -> CentrifugalPrestress::geometric_k,
  prestress and stress recovery at X0, only the K_G assembly on X0 + u_mean; Rayleigh C rebuilt from K + K_G in the same
  refactorization); centrifugal, K_SP, G_cor, mass and loads do not read it; no silent path found. The step-1 rebuild is forced for
  both keys and with the flag on assembles on X0 + u_1. Logs: step-1 def_ratio 4.7606e-8 (deformed) vs 0 (reference), ||K_G||_F
  1.994e8 in both at the printed precision; one "K_SP + G_cor updated" line in each (initial); omega_ramp_time and force_ramp_time 0.
  So the seed of the window-11 difference is a ~5e-8 relative geometry difference in the step-1 K_G. Time history of (reference -
  deformed) / deformed from bem_report.csv: windows 1-50 thrust mean -4.9e-6, max 1.35e-4 (two nominally identical 0.5 s smokes
  differed 1.6e-4 at window 50, L68); 51-300 tip Y mean -6.0e-4; 301-662 thrust -5.8e-4, tip Y -1.80e-3 (max 2.2e-3), a steady
  offset of one sign, before any deflection-triggered rebuild; 663-800 thrust +2.1e-3 (max 1.2e-2), tip Y +2.4e-3; 801-6000
  thrust +4.7e-3, tip Y +6.9e-3, constant. Reading: the step-663 rebuild on the deformed coordinates shifts the settled state
  (tip flap about -0.9 % and thrust about -0.5 % relative to the path without it: the deformed-K_G blade is stiffer); the
  -0.18 % tip offset before it is NOT explained: a 5e-8 seed cannot give it linearly, and the run-to-run floor of the coupled case
  is known only to window 50. Measurement submitted: repeat of the reference side, 7 s (700 windows), same snapshot and options as
  11779467 (job 11779716, sequana_cpu, run dir \/scratch/leahk/eduardo.donestevez/l5_twoway/t24/n20_sv_kgu0_repeat-11779716): its difference from 11779467 over windows
  1-662 is the noise floor to compare the -0.18 % against.

- L71 (2026-12-10, parent; noise floor). Repeat of the reference side 11779716 (7 s, 700 windows, same snapshot and options as
  11779467) minus 11779467, relative: windows 1-50 thrust mean +3.8e-6 (max 1.4e-4), tip Y -1.5e-6 (max 1.6e-5); 51-300 thrust
  -4.9e-5 (max 1.4e-3), tip Y -2.5e-4 (max 1.0e-3); 301-700 thrust -2.4e-5 (max 1.6e-4), tip Y -3.7e-5 (max 1.6e-4). Two runs of
  the same case therefore differ by up to 1e-3 in the start-up transient and by about 4e-5 (mean) once it decays. The
  reference-minus-deformed difference of L70 over 301-662 (tip Y -1.80e-3, thrust -5.8e-4, growing since window 51 instead of
  decaying) is about 50 times that floor: it is NOT run-to-run variation, and the parent's hypothesis of L70 is rejected. Something
  separates the two runs before the step-663 rebuild that the code trace did not find. Remaining confound: the two sides ran on
  different source snapshots (T20 for 11778983, T22 for 11779467 and the repeat). Measurement submitted to separate it: the
  deformed side on the T22 snapshot, 7 s (job 11779762, KGU=true, run dir $SCRATCH/l5_twoway/t24/n20_sv_kgu1_t22snap-11779762). If it follows
  11778983 the key is the cause and the early mechanism is a defect to find; if it follows the reference runs the snapshot is.
- L72 (2026-12-10, parent). Deformed side on the T22 snapshot, 7 s (11779762, node sdumont6262; K_G rebuilt at steps 1 and 664,
  def_ratio 4.7606e-8 and 1.0002e-2). Windows 301-662: against the reference side 11779467 (T22 snapshot) tip Y -2.1e-5, thrust
  -1.3e-5 (inside the L71 floor); against the original deformed run 11778983 (T20 snapshot, node sdumont6049) tip Y -1.82e-3,
  thrust -6.0e-4. So before the deflection-triggered rebuild the key has NO effect (as the code trace said), and the early
  difference of L70 belongs to the T20-snapshot run, not to the key. The L69 table therefore mixes two things and must not be used
  to decide T21: by these numbers the key alone moves the settled tip flap by about +0.87 % (reference minus deformed), not +0.69 %.
  What separates 11778983 from the three T22-snapshot runs is NOT identified: the source diff of the snapshots is the default
  resolution of the two velocity keys only (41 diff lines, read: no numeric path), the .so md5 is the same, the generated cases
  differ by the explicit keys, one comment and max-time, the logs show the same mesher line and node counts, velocity written and
  read in all four. Candidates not yet tested: a different mesh realization (same counts, different coordinates), node hardware
  (sdumont6049 vs 6147 / 6262), environment. Consequence until it is found: the T23 numbers (run 11778983) and the T22 N30 run
  (T22 snapshot) are not known to be the same system; the N20-N30 band must use an N20 run of the T22 snapshot.
- L73 (2026-12-10, T24 diagnosis, worker; logs/l5_twoway/t24/divergence.md and div_*.py; replicates 11779809, 11779810 (T20
  snapshot), 11779832, 11779833 (T22 snapshot), 5 s each, run dirs $SCRATCH/l5_twoway/t24diag/). Ruled out as what separates run
  11778983 from the T22-snapshot runs: mesh (reference nodes equal to 3e-14 m in node order, connectivity and area bit-equal,
  strips to 7e-9), inputs (cases, preCICE xml byte-equal but one comment, eta_k/eta_m, Newmark, DOFs, nnz, ||K_G||_F, IQN, yaml
  checksum), environment (same partition and node class Xeon Gold 6252, threads, PETSC_OPTIONS), snapshot (5 files + COMMIT, same
  .so). Replicates, tip-Y offset against 11779467 over windows 301-400: key false 0 and -1e-4 (two runs); key true -5e-5 (D,
  11779762), +3.5e-4, +1.0e-3, +1.9e-3 (11778983), +2.2e-3, +2.3e-3 (six runs, both snapshots, the same node giving +1.9e-3 and
  +3.5e-4). So 11778983 is one draw of a key-true scatter of about +-1e-3 in tip Y before any deflection-triggered rebuild; L72
  ("the difference belongs to the T20-snapshot run") is CORRECTED: it follows the key, and D was the low end of the spread. All
  six key-true runs show a coupling burst at windows 22-24 (10, 16-20, 8-12 iterations, QR2 filter deleting columns); the two
  key-false runs show 6, 6, 6. The first-window difference between the keys is 1.1e-7 (the step-1 K_G on X0 + u_1, 5e-8). The
  burst moves the accepted tip Y by 5-8e-5 m, the difference then grows about 300 times over windows 100-300 and decays at about
  0.12 /s (flap envelope 1.1 /s). NOT explained: why a 5e-8 seed gives a burst in every key-true run, and the amplification;
  candidates: a slow component with little aerodynamic damping, the 1e-4 convergence limit integrated by it, state not restored
  between sub-iterations (suspicion only). Not measured: whether the scatter survives to 60 s; the key-false floor rests on two
  runs. Consequence: the settled effect of the key (L69, L72) comes from one pair and carries at least this scatter. Proposed next
  measurement (not submitted): 5 s copies with the convergence limits at 1e-6, key true twice and false once. N30 run 11779446
  COMPLETED 5h43, 60 s, 0 NaN in the solid log (last window T 2.2156e6 N, Q 1.9244e7 N m, tip Y 14.034 m); read pending (T22).
- L74 (2026-12-10, T22, worker; logs/l5_twoway/t22/{table.md,report.md,README.md}; scripts/slurm/l5_t22_{rigid,cross}.sbatch; SLURM
  11779889 rigid, 11779898, 11779905; cross-application 11779899 FAILED: tools/l5tw_t5f_cross.py builds the N20 coupling mesh,
  not patched). N30 run 11779446 (merged gmsh N30, 70681 coupling nodes, kg_use_deformed_coords true, T22 snapshot): 6000 windows,
  0 NaN, growth neutral (-0.0047 +- 0.0045 /s), revolution drift <= 3.3e-8, K_G rebuilt at steps 1 and 664. Coupling: no burst in
  windows 15-40 (max 6), but windows 43-46 take 30 / 17 / 12 / 11 iterations and window 43 hit max-iterations 30 WITHOUT converging;
  N20 has no unconverged window (its burst: 20 at window 23). S6 band N20 (11778983) -> N30, (N20 - N30)/|N30|: power +0.043 %,
  thrust +0.062 %, torque +0.043 %; flex-minus-rigid power 0.042 pp, thrust 0.056 pp (rigid twin re-run on the N30 mesh: identical
  to the N20 record, 2.4890 MN / 19.9963 MN m / 15.8307 MW); tip flap axis +0.41 % (14.086 -> 14.029 m), tip node +0.42 %; tip edge
  axis +0.06 %, node +0.12 %; production twist 0.6 R +0.43 %, 0.95 R +0.32 %: all INSIDE. OUTSIDE: production twist 0.8 R -6.5 %
  (-2.182 -> -2.048 deg), rigid-slab twist 0.6 / 0.8 / 0.95 R +1.6 / +8.7 / +7.8 %. Same pattern and magnitudes as the T5f band of
  L32. S5 verdicts at N30 vs SONATA: power +0.16 %, torque +0.16 %, thrust +1.81 % PASS; flex-minus-rigid power -3.131 % vs -2.726
  RED (+14.8 % rel), thrust -10.649 % vs -11.780 RED; tip flap axis -6.69 % RED, tip edge -9.27 % RED; twist production 0.6 /
  0.8 / 0.95 R -57.2 / -15.0 / +17.8 % RED; rigid-slab 0.8 R goes PASS (N20) -> RED +9.4 % (N30), confirming L65 (cancellation,
  not agreement). Caveats: one run per mesh, key-true scatter of L73 (measured on tip Y only, about 1e-3, persistence to 60 s
  unknown); no in-band margin is closer to the limit than that scatter. Twist at 0.8 R is not mesh-converged in either read and
  is not a validation datum at either mesh.
- L75 (2026-12-10) Parent offered the K_G(u) key decision (T21/T24): (A) reference coordinates as the L5 default, (B) keep deformed
  coordinates and declare the +-1e-3 scatter, (C) measure more first. User chose "C: medir más antes de decidir". Parent submitted
  the L73 proposed measurement with scripts/slurm/l5_t24_tight.sbatch (copy of scripts/slurm/l5_t20_run.sbatch at HEAD
  eea8be6d; the only change: CONVLIM env replaces limit="1e-4" of both relative-convergence-measure lines, checked by chk 2; DRY run
  showed exactly those two XML lines change). T22 snapshot $SCRATCH/tmp/l5_t22/snap, N20, WF false, CONE true, SV true, MAXT 5,
  run dirs $SCRATCH/l5_twoway/t24diag/: 1e-6 key true 11780166, 11780167; 1e-6 key false 11780168; and two more key-false 1e-4
  repeats for the floor (L73 rests on two) 11780169, 11780170. Read per the L73 verdicts (logs/l5_twoway/t24/divergence.md:113-120)
  against 11779467 over windows 301-400. Also: the CalculiX run of this morning was ccx_modal_gap 11779879 (check.sh full --only
  test_blade_modal_gap_converges_with_mesh, post-merge check, not an L5 measurement): OUT_OF_MEMORY at 54 min in the es 0.12 deck
  with --ntasks=8 (MaxRSS 56.9 GB); the L-S80 pass (11757686) used --ntasks=16 (MaxRSS 92 GB). Resubmitted with --ntasks=16,
  OMP_NUM_THREADS=1 as 11780113.
- L76 (2026-12-10, parent; key-independent work while T24 C runs). (1) T22 cross-application: tools/l5tw_t5f_cross.py with
  --run-case-solid now builds the coupling mesh from the run's own case/fluid.yaml generator params (the 11779899 failure was the N20
  production yaml vs the N30 shell: "coupling mesh is not a vertex subset of the shell mesh: max dist 1.311e-01 m"); the N20-only
  guard applies only without --run-case-solid. Rerun 11780174 (scripts/slurm/l5_t22_cross.sbatch unchanged). (2) Zhou et al. 2025
  case (S5 secondary, L61 step 5): new opt-in knob ZHOU00=true in scripts/slurm/l5_t20_run.sbatch, requires CONE=false, sets
  bem.tilt -6 -> 0 and bem.precone -4 -> 0 in the generated fluid.yaml (checked by count); DRY diff shows exactly those two lines
  besides the usual web floor; CONE=true with ZHOU00 exits 2. Wind 10.59, 7.56 rpm, pitch 0 already equal Zhou's rated point
  (tests/validation/blade/test_blade_rated_twist.py:71-85: rigid 2.53 MN / 16.11 MW, flexible 2.20 MN / 14.76 MW, tip flap 13.86 m,
  edge -1.22 m, torsion -3.60 deg). The rigid twin is key-independent and is queued on the DRY case ($SCRATCH/l5_twoway/zhou/
  rigid_case_N20, out logs/l5_twoway/zhou/rigid_zhou00_N20.json; submission waits on AssocMaxSubmitJobLimit); the flexible Zhou
  run waits for the K_G key decision.
- L77 (2026-12-10, parent; T22 cross-application at N30, SLURM 11780174 COMPLETED 17:48, logs/l5_twoway/t22/cross_n30.json and
  t22-t22_cross2-11780174.out; the L76 patch: coupling params chord_divisions=30 from the run case, coupling 70681 nodes, guard run mesh
  vs coned shell 1.42e-14 m). Tip flap / edge [m]: BeamDyn SONATA under our N30 mean loads nl 14.816 / -1.524 (lin 15.142 / -1.486),
  under AeroDyn loads nl 14.570 / -1.503; our coned N30 shell under our loads 14.008 / -1.422, under AeroDyn loads 13.760 / -1.402;
  twist 0.6/0.8/0.95 R (cross read) ours-load -0.435/-2.539/-5.295, AD-load -0.448/-2.555/-5.409 deg. Split (shell/BD nl - 1 at our
  loads = structure; shell ours/AD load - 1 = load): flap structure -5.45 %, load +1.80 % (N20 run 11778983 cross: -5.38 %, +2.12 %);
  edge structure -6.69 %, load +1.43 % (N20: -6.75 %, +1.57 %). So the tip flap and edge reds are structural at both meshes, the load
  part is under 2.2 %. N20 -> N30 under the same AeroDyn loads: flap -0.10 %, twist 0.6/0.8/0.95 R +0.9/+7.1/+6.2 % (the rigid-slab
  band pattern of L74). Fills T6 draft V6 "PENDING (cross N30)".
- L78 (2026-12-10, parent; Zhou rigid twin, SLURM 11780192 COMPLETED 5:37, scripts/slurm/l5_t22_rigid.sbatch on the ZHOU00 DRY case
  $SCRATCH/l5_twoway/zhou/rigid_case_N20 (merged gmsh N20, tilt 0, precone 0, straight; T22 snapshot), logs/l5_twoway/zhou/
  rigid_zhou00_N20.json). Rigid: thrust 2.5445 MN, torque 20.7099 MN m, power 16.3957 MW. Against Zhou et al. 2025 Table 6 rigid
  (2.53 MN, 16.11 MW): thrust +0.57 %, power +1.77 %, both inside 5 %. (The older repo figure 16.327 MW / 2.525 MN of
  composite-bend-twist-verdict.md:873 predates the L4 BEM changes; not mixed.) The flexible Zhou run and the flex-minus-rigid deltas
  (Zhou -13.04 % thrust / -8.38 % power) wait for the K_G key decision.
- L79 (2026-12-10, T24 C, worker; logs/l5_twoway/t24/{tight.md,tight_measure.py,tight_measure.out}; SLURM 11780166, 11780167 (key true, preCICE
  relative limit 1e-6), 11780168 (key false, 1e-6), 11780169, 11780170 (key false, 1e-4); five 5 s N20 runs on the T22 snapshot, all COMPLETED
  exit 0, 37-43 min (1e-6) and 24-27 min (1e-4); limit and key of each run checked from case/precice-config.xml and case/solid.yaml; method and
  definition of L73, offsets to 11779467 over windows 301-400, 500 windows, 0 NaN in bem_report and solid.log). (Correction: L75's list
  put 11779716 under key true; its yaml is key false, so key true at 1e-4 is six runs: 11779762, 11779832, 11779833, 11779809, 11779810,
  11778983.) Tip Y offsets: key true 1e-6 +1.74e-3 and +1.74e-3 (difference between them -2.5e-7); key false 1e-6 +1.74e-3 (key true minus
  key false -1.4e-7 / +1.1e-7); thrust +6.1e-4 and torque +1.2e-3 equal in the three. Key false 1e-4, four runs: 0 (11779467), -9.7e-5
  (11779716), +4.1e-5 (11780169), +2.54e-3 (11780170: thrust +8.8e-4, torque +1.75e-3, NO window-22 burst, 6/6/6 iterations); so the
  L71/L73 key-false floor (4e-5 .. 1e-4) was two lucky draws: sd 1.3e-3 (n = 4) against 1.0e-3 for key true at 1e-4 (n = 6, -5e-5 ..
  +2.3e-3), not separable. Iterations: 1e-4 key false max 12 (window 5, start-up), w22-24 6/6/6, mean 4.36-4.38; 1e-4 key true w22-24
  burst 10/16-20/8-12 in 6 of 6, mean 4.40-4.46; 1e-6 all three: 14-18 iterations at w22-24 in key true, 30/24/13 in key false, mean
  7.01, one window each at max-iterations 30 without convergence (key true w29 and w28, key false w22; force residual 2e-6 .. 1.2e-5 against
  1e-6), 1 K_G rebuild (step 1) in all five. L73 rule: neither branch fires as written: the 1e-6 key-true offsets to 11779467 are
  not < 1e-4 and the window-22 counts exceed 6, but the key-false run at the same limit has the same offset and worse counts, so
  the tests (defined against 1e-4) do not apply at 1e-6; and the spread does not persist (2.5e-7 against 1e-3 sd), so a restart-level
  diagnostic is not called for. Shown: the +-1e-3 pre-rebuild scatter is a property of the 1e-4 coupling convergence, appears with both
  keys, and vanishes with both at 1e-6, where key true = key false to 2e-7 before any rebuild; 1e-4 moves the answer (the 1e-6 value is
  1.7-1.8e-3 above three of four key-false 1e-4 runs incl. the reference and 8e-4 below the fourth; ten 1e-4 runs mean +1.0e-3, sd
  1.1e-3); the key-true window-22-24 burst (6 of 6 against 0 of 4) is neither necessary for the offset (11780170) nor seen as key-specific
  at 1e-6. NOT shown: that 1e-6 is converged (three runs agree to 3e-7, no 1e-8 run); the mechanism linking the 1e-4 limit to the growth
  in windows 100-300 (the L73 candidates are not separated); anything at 60 s or after the deflection-triggered rebuild (step ~663, no
  run here reaches it), so the L69 settled key effect (+0.69 / +0.87 %, single runs at 1e-4) is neither confirmed nor refuted; the cause of
  the one non-converged window per 1e-6 run. Informs T21: the +-1e-3 scatter is no argument for A or B (option B's "declare the scatter"
  would name the wrong cause); the key decision rests on the post-rebuild settled effect and on K_G(u) physics, the evidence for which
  (L69) was taken at 1e-4 on single runs; the measurement the data call for is the key pair at 1e-6, 60 s (cost about 1.4-1.9x wall).
- L80 (2026-12-10) Parent offered: measure the key pair at 1e-6 for 60 s, decide A now, or both. User chose "Medir el par true/false
  con 1e-6 a 60 s". Submitted with scripts/slurm/l5_t24_tight.sbatch (CONVLIM=1e-6, MAXT=60, T22 snapshot, N20, WF false, CONE true,
  SV true, sequana_cpu, ntasks 8, 14 h limit): key true 11780238, key false 11780239, run dirs $SCRATCH/l5_twoway/t24/
  n20_sv_tight60_kgu_{true,false}-<job>. To read on finish: the T23 report recipe (logs/l5_twoway/t23/README.md) on both, the
  key-true K_G rebuild step, and the L69 quantities (means, flex-minus-rigid deltas against the same rigid twin, tip flap/edge, twist
  0.6/0.8/0.95 R) key true minus key false, against the 1e-4 single-pair values of L69.
- L81 (2026-12-10, T24, worker; logs/l5_twoway/t24/tight60.md and tight60_*; runs 11780238 key true, 11780239 key false, both
  COMPLETED 0:0, 1e-6 limit and key checked from case/, N20 T22 snapshot, 60 s, one rigid twin). Key true minus key false at 1e-6
  (% of |false|): power/torque -0.357 % (1e-4 L69 pair -0.330), thrust -0.482 (-0.469), flex-rigid power delta -0.348 pp (-0.321),
  flex-rigid thrust -0.433 pp (-0.421), tip flap -0.728 % (-0.686), tip edge -0.848 % (-0.799), twist 0.6/0.8/0.95 R -2.20/-1.72/-0.86 %
  (-2.04/-1.67/-1.04): the L69 1e-4 single-pair effect is reproduced at 1e-6 (<= 0.05 % on means/tips). Key true rebuilds K_G at step
  1 and 663 (def_ratio 1.0e-2, ||K_G||_F -0.15 %); before 663 the keys agree to 3.6e-5 in tip Y, the whole effect appears at the
  rebuild, stable 10-60 s. No growth after the rebuild in either run (Max Disp/Tip <= 1.0019; sigma -0.0041 +- 0.0043 vs +0.0003 +-
  0.0037 /s). 0 NaN; iterations mean 5.69 / 5.72, max-iter non-converged windows 22, 29 (true) and 22, 23 (false), all start-up. S5
  (T23 tool, 5 %, nothing widened): RED for both keys; means PASS both; flex-rigid power delta RED key true (+13.1 % rel) / PASS key
  false (+0.32 %); flex-rigid thrust RED both (false -13.8 %, true -10.1 % rel); tip flap/edge and twist RED both. NOT shown: which key
  is right (no independent K_G(u) reference; false better on power delta, worse on thrust delta); mechanism (-0.15 % ||K_G|| -> -0.73 %
  tip flap); 1e-6 converged (no 1e-8, one pair); N30 band; T18 r1 blow-up (4th rebuild) neither reproduced nor excluded; Zhou. Job
  scratch tmp/l5_t24/job-* and t24/bd-t60-* removed by parent. Key decision (T21) back to the user.
- L82 (2026-12-10) Parent offered the T21 key decision after L81: (A) reference coordinates as default, (B) keep deformed, (C) diagnose
  the mechanism first (K_G/eigenvalue diagnostic at the step-663 rebuild: why -0.15 % ||K_G||_F moves tip flap -0.73 %). User chose
  "C: diagnosticar el mecanismo primero".
- L83 (2026-12-10, T21/T24 mechanism diagnostic, worker; logs/l5_twoway/t24/kgdiag.md and kgdiag_*; jobs 11780714, 11780726,
  11780737 COMPLETED, 11780697 cancelled; offline on merged N20, 38485 shell nodes / 230526 free DOF, runs 11780238 / 11780239, T22
  snapshot; entry written 2026-12-11 from the report, no number recomputed). The key effect is a local torsional effect at z ~93-116 m
  (r/R 0.8-0.99): dK_G changes the local twist by -0.34 deg at z 100 m, -0.27 at 107 m, +0.24 at 116 m (94-105 % of the dynamic twist
  change there; sign alternates along the span), dalpha -0.2 to -0.3 deg, load at r/R 0.86-0.92 down 3-4 % (dNp/Np -3.74 / -3.18 %,
  97 % of the integrated load change), hence tip flap -0.73 %, edge -0.84 %, thrust -0.48 %, torque -0.36 %. ||dK_G||/||K_G|| 0.217 %;
  94 % of K_G(X0) row fro^2 sits at z < 80 m, the response is set by a region carrying 1e-3 of it; local rotation-dominated modes
  (3.5-4.3 Hz, z ~93-113 m) soften 2-22 % (mode 7 -21.9 %; K_G(X0) already removes 35-46 % of K there), global modes move 0.03-0.6 %.
  Fixed-load static effect of dK_G: tip flap +0.052 %, edge -0.160 %, twist 0.6/0.8/0.95 R +0.79 / -0.67 / -0.15 % (coupled, L81:
  -0.728 %, -0.848 %, -2.20 / -1.72 / -0.86 %): the -0.73 % is the load path, a decomposition from the runs, not a computed closed
  loop. 0 negative eigenvalues at the 6.63 s rebuild for both keys. Rayleigh C change 4.3e-7 (not the candidate). NOT shown (as
  written): which K_G is right (no independent K_G(u) reference); whether the local modes and the 2.4 rad rotations at z 102.4 m
  (L50) are the shell K_G formulation (translations only, no rotation block) rather than physics; the exact u of the rebuild
  (proxies within 4 % at the tip node); N30, 1e-8; mode pairing 6-12 (overlap 0.64-0.94); whether T18 r1 is the same mechanism.
- L84 (2026-12-11, T6/T21, parent; user verbatim: "ya terminaron las mediciones vamos a cerrar L5"). Parent first asked the key
  and the twist definition as open choices; user verbatim: "revisa vien, hemos estado dando vueltas aqui y midiendo y remidiendo y
  similando y resimulando precisamente para medir cual es lo mejor, no puedes venir ahora a decirme que decida sin un dato de las
  mediciones que hemos hecho" and "me sigues diciendo que decida sin evaluar los resultados". Evidence review (two read-only
  explorers over L22-L25, L28, L32, L46, L50, L55-L57, L69-L74, L79, L81, L83, tight60.md, kgdiag.md, the code trace of L70 and
  docs/formulations/solvers.md:178-198; no new number):
  (a) KEY. Only test with a known answer: one-way N15 frozen loads 30 s, key false decays at -0.1010 +- 0.0025 /s vs Rayleigh
  -0.1015 (L56); key true blows up after the 4th rebuild (> 1e6 m at 21.84 s, L46). Key true also died in the scale -1 run (L55)
  and at N30 before the 589508f9 filter (L28); key false in none. At N20, 1e-6, 60 s both are stable (L81). Formulation: with key
  true K_G is the only operator on X0 + u; the prestress that feeds it, K, K_SP, M and the loads stay on X0 (solvers.md:178-198,
  L70). Direction: the fixed-load dK_G effect on tip flap is +0.052 % (L83) against BeamDyn nl - lin -0.826 m (L25): opposite sign,
  ~1 % of the size, so key true does not supply the geometric nonlinearity; its coupled -0.73 % is the local-twist load path of L83.
  Agreement with OpenFAST + SONATA is mixed and was NOT used to choose (flex-rigid power: false -2.735 % PASS, true -3.082 % RED,
  reference -2.726; flex-rigid thrust: true -10.590, false -10.157, reference -11.780, both RED; means both PASS, true nearer; tip
  flap / edge both RED, false nearer). Missing for key false: the N20-N30 band (L74 is key true only). User chose "Referencia
  (false) (Recomendado)": reference coordinates are the L5 key and become the code default (T29); the L5 N20 number is run
  11780239 (1e-6, 60 s, L81), its mesh band is T28. Not established and declared as such: an independent K_G(u) reference.
  (b) TWIST DEFINITION. No decision was open: production already uses skin wall-length weights since l3-v2-closure D8 / T69
  (546acf7; section_contour.py:680, fsi_participant.py:1279 sets skin_arc when the mesh has connectivity), carried here as S6; the
  two-way runs log `weights skin_arc` (t5, t15, t17 reports; t22/t23/t24 run logs, checked by grep). The AGENTS.md row "section
  rotation (twist)" (equal nodal weights "until L5 decides") is stale and is corrected at the T6 closure. L5 adds only: the
  production read is inside the S6 band at 0.6 and 0.95 R, outside at 0.8 R; the rigid-slab read is outside at every station (L74).
  (c) Other draft points: C3 user chose "Correrlo antes de cerrar (Recomendado)" (T26); C4 user chose "Un run con twist-feedback
  0 (Recomendado)" (T27); C5 and C7 taken by the parent as covered by the instruction to close and stated to the user without
  objection: the one-way gate is declared with the L9 reds as written, the 0.6 R twist is declared split (T14), its nonlinear half
  moves to odd/tasks/nl-rotating-blade.md. Open contradiction to fix in T29: teoria_formulacion_fsi_rotor.md l.292 and l.799-801
  say F_cf is evaluated on deformed coordinates; the code and solvers.md:182 evaluate it at X0 (L70).
- L85 (2026-12-11, parent) Correction to L84 and to what the parent told the user ("el default del código cambia a false"): the
  code default is already false (src/aeroelast/core/config.py:443, comment "default OFF for parity"). The key is set explicitly in
  the L5 case files (cases/l5_twoway_rated, cases/l5_oneway_rated) and in about 35 non-L5 case YAMLs under tests/IEA15MW (git grep).
  T29 is therefore a case-file and documentation change, not a default change; the non-L5 YAMLs belong to other anchors and are
  out of L5 scope. Runs T26-T28 set the key through the run knob and check it from case/, as L81 did.
- L86 (2026-12-11, T26-T28, worker; logs/l5_twoway/t26|t27|t28/README.md, dry.log, readback.txt). Submitted on sequana_cpu,
  --ntasks=8, T22 snapshot $SCRATCH/tmp/l5_t22/snap (git archive 3d2c90af + the T20 .so, nothing rebuilt): T26 11781410 (14 h limit,
  $SCRATCH/l5_twoway/t26/n20_zhou00_kgu_false-<job>), T27 11781411 (14 h, t27/n20_twscale0_kgu_false-<job>), T28 11781412 (20 h,
  t28/n30_sv_tight60_kgu_false-<job>). T26 uses the new scripts/slurm/l5_t26_run.sbatch (l5_t24_tight.sbatch + the ZHOU00 block of
  l5_t20_run.sbatch, because no existing script had both CONVLIM and ZHOU00); T27 and T28 use l5_t24_tight.sbatch unchanged.
  Read-back from login-node DRY generations against the case/ of 11780239: the only differences are twist_feedback_scale 0 (T27),
  tilt / precone 0 with no cone_structure and no solid bem block (T26), chord_divisions 30 (T28). The Zhou rigid twin 11780192 has
  the T26 mesh and configuration (33091 nodes, skin_arc, tilt / precone 0, same snapshot). To check when each job starts: its own
  case/ against readback.txt, and the `snapshot=` / `aeroelast from` lines of the job log. T6 draft brought to the decided state
  by a worker (odd/tasks/l5-two-way-t6-draft.md: L5 column = 11780239, key true as sensitivity, new A10, V6/V7 N30 split from L77,
  V14a from L78; pending cells T26 / T27 / T28 only; no disagreement found between L81 and the tight60 files).
  User (verbatim): "estoy seguro de que ayer lanzamos algunas mediciones con N30 para decidir sobre K_G". Checked with sacct
  (2026-12-09 to 12-11) and the run directories: every K_G key run is N20 ($SCRATCH/l5_twoway/t24/n20_* and t24diag/n20_*: kgu0,
  repeat, kgu1_t22snap, Arep1-2, Drep1-2, Ttight1-2, Ftight1, Frep3-4, tight60 true / false). The N30 jobs of those days are the
  T22 mesh-band run 11779446 (key true, 1e-4), its rigid twin (t22_rigid 11779889) and its cross-applications (t22_cross 11779899,
  t22_cross2 11780174): they give the key-true band (L74) and the structural split at N30 (L77), not a key comparison. The six
  pending `claude-science-*` jobs (11780073-11780078) are OpenFOAM ALM cases of simulations/iea15-publicacion and phaseVI, not L5.
  The first N30 run with key false is T28.
- L87 (2026-12-11, T29, worker; spot-checked by the parent: diff, `bash -n` on the 8 scripts). (1) 41680b8e: the four L5 case files
  (cases/l5_twoway_rated and cases/l5_oneway_rated, solid and smoke) set kg_use_deformed_coords false. Consumers: only
  tests/test_structural_velocity_default.py:38-42 (reads send_velocity_to_precice) and tools/l5_orientation_audit.py:37 (rotation
  axis); no test and no registry row pins a number made with the key, no anchor moved. docs/formulations/solvers.md states the L5
  choice with the L84 (a) evidence. (2) F_cf finding: neither document statement was fully true. rotor_fsi.rs:948-983 evaluates
  compute_centrifugal_force at X0 when include_ksp is true and at X0 + u only when it is false (comment at :935-941: X0 + u together
  with K_SP would count the O(omega^2 |u|) term twice); include_spin_softening defaults to true (config.py:413) and is true in the L5
  cases, so L5 runs F_cf at X0 (L70). teoria_formulacion_fsi_rotor.md corrected to say that. (3) Run generation: the template
  tools/l5tw_t5_cases/solid.yaml.in is now false, and the scripts l5_t15/t17/t18/t19/t20/t24_tight/t26 set the key in both
  directions from KGU (default false, KGU=true is the only way to true, any other value exits 2), because t17-t26 read the template
  from the frozen snapshot, whose copy still says true; l5_t5e (knob KGD) the same. l5_t5d_cone_run and l5_t5f_run have no knob and
  now generate false from the repository template (historical runners, untouched). RED: DRY generation with l5_t24_tight, no KGU,
  old script -> key true; GREEN with l5_t24_tight and l5_t26_run: unset -> false, KGU=true -> true, KGU=false -> false.
  scripts/check.sh quick: ruff clean, 75 passed, 1 xfailed (logs/check/quick-20261211T075424.log, worker). Left as they are: about
  35 tests/IEA15MW YAMLs and tools/ladder_case3_cases set their own key (not L5). Jobs 11781410-11781412 are not affected (case/
  generated at 07:44 with KGU=false, scripts copied at submit).
- L88 (2026-12-11, parent; user S12 verbatim above). Context: the parent explained the delta verdict (ours -2.735 % vs SONATA
  -2.726 %, 0.009 pp, PASS; vs deck -2.469 %, 0.265 pp = +10.7 % relative, RED; OpenFAST's own SONATA-vs-deck difference is of the
  same size, L3) and the thrust delta (-10.157 % vs -11.780 %, 1.62 pp, -13.8 % relative, not attributed in the coned run, draft
  V5). The plan's step-5 text (thesis-validation-plan.md:25, S5) puts 5 % on the means and tip twist and says the deltas are
  "compared between the two codes"; the 5 % relative on the deltas was applied by L65. Following S12 the deltas are reported in
  pp of rigid and in MN / MW, and their verdict is whether the gap is attributed to named method differences (T30), not a relative
  percentage of a small number. Fixed BEFORE T30 is measured, so that it is not chosen to pass: the split is valid only if its tool
  closure (static BEM on our mean field vs the coupled run means) and its unattributed residual are each within 0.2 pp of rigid,
  the S6 band already carried for the deltas (the resolution of our own measurement); a term is called a method difference only if
  it is tied to a named model capability (geometric nonlinearity: BeamDyn nl - lin; section model: shell vs SONATA beam; aero
  model: our BEM vs AeroDyn on the same geometry) and the implementation of each side has its own independent check cited (TL
  path vs the elastica, L25; linear shell vs ccx, L22; rigid coning through the precurve path, S7 / L8; L4 rigid BEM closure). A
  term without those is reported as unexplained, not as physics. Which structural model is right is not arbitrated by this (A2).
- L89 (2026-12-11, parent; user S13 verbatim above). No tolerance was ever applied to the size of the flexible-minus-rigid delta
  inside one code: that delta (ours: power -2.735 %, thrust -10.157 % of rigid, run 11780239) is the result of the thesis, not a
  quantity to keep small. What L65 put under 5 % relative was the DIFFERENCE between our delta and OpenFAST's; L88 already replaced
  that by pp of rigid plus attribution (T30). The closure wording must keep the two apart: (i) the delta of each code, reported as
  a result with no pass band; (ii) the gap between the two codes' deltas (power 0.009 pp, thrust 1.62 pp vs SONATA), which T30
  attributes. The T6 text is written that way; the first T30 launch failed at start-up (session temp directory wiped at about
  08:28, cause not confirmed), relaunched unchanged plus a temp-directory rule.
- L90 (2026-12-11, T26-T28 read preparation and early health, worker; logs/l5_twoway/t26|t27|t28/{README.md, read.sbatch,
  submit_read.sh, health_early.py, early_health.txt}, t27 and t28 compare.py, t26 zhou_read.py; dry jobs 11781437, 11781446, 11781452,
  11781453, 11781457; parent spot check: `bash -n` on the six scripts). START-UP health at 08:35, not a verdict: windows done 872 /
  601 / 360 (T26 / T27 / T28), 0 non-finite, mean iterations 6.9 / 7.3 / 7.5, max-iteration windows 55, 56 / 32 / 43, 44, 45 (all
  start-up, as 11780239 and the T22 N30 run), Max Disp / Tip Disp <= 1.0029 after 1 s, K_G rebuild at step 1 only in all three; pace
  ~27 / 20 / 14 windows per minute (about 4 / 5 / 7 h). case/ of each run diffed against 11780239: only the intended lines differ;
  T22 snapshot in the three job logs. T28 vs 11780239 over the common 360 windows: <= 0.3 % at the last window. T27 vs 11780239 at
  6 s: tip Y +24 %, thrust +12 %, torque +2.7 %, in the direction expected for removing a nose-down twist, NOT settled: to be read
  after the run finishes, not quotable. Read on finish (each refuses a run that is not COMPLETED 0:0): logs/l5_twoway/t26|t27|t28/
  submit_read.sh; T27 dry-tested on 11780239 itself (reproduces L81, differences 0.000), T28 main on the mismatched stand-in
  11779446 and its chain in 16 min 41 s (dry outputs not quotable), T26 on 11780239 for plumbing only. N20 and N30 rigid twins have
  identical thrust / torque / power (L74 confirmed); T28 uses logs/l5_twoway/t22/rigid_cone_N30_t22.json. Zhou mapping (T26): the
  rigid / flexible thrust and power are Zhou Table 6 (tests/validation/blade/test_blade_rated_twist.py:76-80: deltas -13.04 % thrust,
  -8.38 % power), the tip flap 13.86 m, edge -1.22 m and torsion -3.60 deg are Table 4 (:81-84). Flap compares directly (positive
  downstream = mesh Y); edge is compared in the BeamDyn frame (-mesh X), the CSV "Tip Disp X" has the opposite sign and is never
  compared raw; torsion: three candidate reads printed, none declared Zhou's (his station and estimator are not known). Open and
  declared for T26: whether Zhou's root frame includes the 15.6 deg root twist; his tilt / precone 0 and "fixed condition" are the
  repository's reading (L61 / L76), the paper was not re-read; his aerodynamics is LL-FVW and his structure a GEBT beam; gravity off
  in our solid, unknown in his means; one mesh, no S6 band, no cross-application (the tool exits for a straight structure). Scratch
  left until no job runs: $SCRATCH/tmp/l5_t2x/job-*, $SCRATCH/l5_twoway/t27|t28/bd-read-*, the logs dry directories, the L86
  *-login* case directories.
- L91 (2026-12-11, T30, worker; tools/l5tw_t30_delta_split.py, logs/l5_twoway/t30/{README.md, table.md, closure.json, terms.json,
  t30.sbatch}; jobs 11781479 (crashed on a json key, nothing read), 11781493 closure, 11781518 terms; parent spot check: table.md
  read, ruff clean). All fields on the merged N20 mesh of run 11780239, BEM settings from its case/, T22 snapshot; F2 / F3 from
  tight60_false_cross.json; F4 mapped with the T5d convention (BeamDyn nodes -> strip z, prebend + TDxr, inextensible axial
  shortening, twist = ref + radians(-RDzr)); each code's delta relative to its own rigid; OpenFAST rigid known to 4 digits (+-0.03
  pp). Sense: ours minus OpenFAST, pp of our rigid twin. (0) Tool closure, static BEM on F1 vs the coupled means: thrust -0.0028,
  torque +0.0018, power +0.0018 pp (limit 0.2, L88): PASS; the production _compute_forces on the same mean displacement gives the
  same numbers; rigid through this path 2.488962 MN / 15.830721 MW. (1) BEM deltas per field, thrust / power %: F1 -10.160 /
  -2.733, F2 -9.276 / -1.862, F3 -11.318 / -2.879, F4 -11.173 / -2.777; AeroDyn -11.780 / -2.726. Terms, thrust pp (MN) | power pp
  (MW): structure F1 - F2 (shell vs SONATA beam, both linear) -0.884 (-0.0220) | -0.871 (-0.1379); geometric nonlinearity F2 - F3
  +2.042 (+0.0508) | +1.016 (+0.1609); load feedback F3 - F4 -0.145 (-0.0036) | -0.101 (-0.0160); aero model F4 - AeroDyn +0.606
  (+0.0151) | -0.051 (-0.0081); sum +1.620 | -0.007; total gap +1.622 | -0.009; residual +0.003 | -0.002. (2) Channel swaps: the
  nonlinearity term is the twist channel (+2.115 thrust, +1.124 power; radius -0.075 / -0.085, flap -0.001 / -0.026, remainder
  +0.003 / +0.004); the structure term too (twist -1.075 / -1.154, radius +0.235 / +0.265, flap -0.052 / +0.007); the flap /
  precurve channel carries almost nothing although tip flap differs by 1.2-1.3 m between fields. Tip twist (BEM sense, + nose-down):
  F1 4.013, F2 4.061, F3 4.396, F4 3.995 deg. FINDINGS: the power-delta agreement with SONATA (0.009 pp, draft V4 PASS) is a
  cancellation of two terms of about 1 pp of opposite sign, not agreement of the models; the thrust gap is dominated by the twist
  that BeamDyn's geometric nonlinearity adds. Parent reading against the L88 rule: F2 - F3 is BeamDyn linear vs BeamDyn nonlinear
  under the same loads through the same BEM, so it does not involve our structural implementation at all: it is the capability our
  linear solver does not have, as large as BeamDyn says it is; BeamDyn's nonlinear twist has no independent check here (the ccx
  proxy shows almost none of it, L22; our TL path is verified on benchmarks only, L25; real-blade nonlinear solve blocked, T8).
  F1 - F2 is shell vs beam section model with our linear shell checked against ccx (L22) and the beam side resting on SONATA +
  BeamDyn; consistent with the shear-centre split of L34, not re-measured. F4 - AeroDyn (thrust +0.606 pp) is NOT attributed: rigid
  closure (L4) and rigid coning (L8) are checked, our BEM vs AeroDyn on a deformed field is not (61-70 % of AeroDyn's flap-channel
  effect, cause open, L4 / L36) -> T31. NOT shown: which structural model is right; the mechanism of the nonlinear twist; UA_Mod 3
  vs steady; the mesh band of any term (N20 only); the F4 frame mapping beyond tip values and sign; structural velocity (zero in
  the static evaluation, inside the closure).
- L92 (2026-12-11, T31, worker; tools/l5tw_t31_aero_term.py, logs/l5_twoway/t31/{README.md, table.md, repro.json, strips.json,
  swaps.json}; login-node BEM-only evaluations, no job). Reproduction first: our BEM on F4 gives -11.173399 % / -2.777427 %, equal
  to T30; our strip rebuild equals CCBlade's to 2e-16; AeroDyn's node-sum thrust matches RtAeroFxh to 7e-5. Inventory: L4 flap
  channel alone, thrust / torque % of rigid, ours +2.27 / +2.32, AeroDyn +2.61 / +3.33 (ratio 0.87 / 0.70; T4b coned 0.65 / 0.61),
  edge AeroDyn +0.69 / +0.89 vs ours -0.67 / -2.05 (sign open); all on other fields and meshes, none explains +0.606 pp (the flap
  shortfall points the other way). Spanwise, flexible-minus-rigid change, ours minus AeroDyn, pp of each code's rigid thrust: r/R
  0-0.25 +0.001, 0.25-0.5 +0.018, 0.5-0.75 +0.134, 0.75-0.9 +0.263, 0.9-1.0 +0.187, sum +0.604; +0.631 in the load change, -0.028
  in the projection. Agree: relative velocity to 1 %, cone change to 0.2 deg of about +17, induction to 5 %, dNp/dalpha (mean ratio
  0.999 for r/R > 0.5). Differ: the angle-of-attack change, 0.075 deg at 0.74 R and 0.165 deg at 0.96 R, because AeroDyn's
  effective twist (Theta - BlTwist) is 0.03-0.18 deg more nose-down than the BeamDyn RDzr that the T5d / T30 mapping feeds (0.96 R:
  3.927 vs 3.750 deg). Swap of that single input on F4: thrust gap +0.606 -> -0.118 pp (moves 0.725, 119 % of the term), power gap
  -0.051 -> -0.482 pp (moves -0.430): the T30 power aero term was itself a cancellation. Thrust remainder -0.118 pp (-0.0029 MN)
  inside the 0.2 pp band; power remainder -0.482 pp (-0.0763 MW) outside, NOT attributed: it has the sign and thrust-to-power ratio
  of the L4 flap-channel shortfall (a signature, not a measurement on F4), and AeroDyn's flexible run includes the edge channel
  that ours does not feed (S7); feeding our edge channel in either sign moves power by more than 1 pp and matches AeroDyn in
  neither. Consequences (parent): (i) the T30 aero term is mostly the field mapping of the DIAGNOSTIC, not production (F1 uses our
  own twist); with the AeroDyn twist the load-feedback and aero terms of L91 exchange 0.725 pp of thrust, their sum is unchanged;
  (ii) the twist rows of the draft (V8-V10, V15) use RDzr as the OpenFAST reference while AeroDyn acts on a twist 0.03-0.18 deg more
  nose-down: which of the two is the reference for "the twist the aerodynamics sees" is open, mechanism of the difference not
  identified; (iii) F2 / F3 use the RDzr mapping too: an offset of that size is of the order of the 0.2 pp band on the structure and
  nonlinearity terms. NOT shown: which twist is right for a bent blade; our shell estimator against Theta; the cause of the
  remainders; AeroDyn's own flap and edge effect on F4; a per-strip AeroDyn torque (its node-sum does not close at the delta
  level); no AeroDyn option was switched (AoA34, UA_Mod 3, Skew_Mod 1, losses).
- L93 (2026-12-11, T31 second part, worker; tools/l5tw_t31_openfast_twin.py, logs/l5_twoway/t31/{README.md, table.md, twin_means.json,
  twin_compare.json, twin_strips.json}; nine OpenFAST rigid-structure twins run by the previous worker on the login node, validated and
  recorded here; no OpenFAST rerun; BEM-only reruns, login node, no job). Setup: L3 rigid deck, BeamDyn x1e3, UA_Mod 3, 60 s, last
  revolution (794 samples, std / mean <= 0.009 %); AeroDyn blade file and BeamDyn key points carry the T30 F4 shape (N20, one mesh):
  BlSpn += inextensible axial, BlCrvAC += flap, BlSwpAC += TDyr, BlCrvAng from the new slope, BlTwist += twist change; ours = production
  rebuild on the same arrays (run 11780239 BEM settings); each code relative to its own rigid; gap = ours minus AeroDyn, pp of our rigid.
  Checks: r0 null control vs the L3 rigid run -0.0020 / -0.0090 / -0.0177 % (thrust / torque / power; inside the 4-digit +-0.03 pp);
  nine decks byte-identical to what the tool writes; `means` and `compare` rerun give identical json; the stored `strips` had no
  edge case and our side dropped presweep, fixed (`ours_strips`) and rerun for eight cases (quadrature vs CCBlade <= 1e-6, AeroDyn
  thrust node-sum vs RtAeroFxh <= 2e-4); the dead `induction` stage (never run, no product) removed. AeroDyn rigid is now r0 at full
  digits (2.475950 MN, 15.737214 MW): AeroDyn flexible -11.778 / -2.709 % (L91 had -11.780 / -2.726, 4-digit rigid). (1) Identical
  geometry, gap thrust pp (MN) | power pp (MW): r1 flap + radius + AeroDyn twist -0.413 (-0.0103) | -0.841 (-0.1332); r2 with the RDzr
  twist (T30 F4) -0.414 | -0.851; r8 no radius -0.412 | -0.841; singles flap -0.344 | -1.042 (ours +2.292 / +2.288 % vs AeroDyn +2.635
  / +3.329 %), twist -0.121 | -0.187, radius -0.004 | -0.009; not additive (power singles -1.238, combined -0.841). All of it outboard
  of r/R 0.5 (r1 thrust by region 0.5-0.75 / 0.75-0.9 / 0.9-1.0: -0.106 / -0.117 / -0.194). Local: AoA change ours 0.02-0.05 deg more
  nose-down (r/R 0.74: -1.372 vs -1.330 deg; 0.98: -2.826 vs -2.772), dNp/dAoA ratio 0.994-1.009; in the flap channel alone the AoA
  change is +0.015 vs +0.062 deg (0.74) and -0.017 vs +0.048 (0.98). Both gaps are outside the 0.2 pp band (reported, band unchanged).
  Twist swap r2 - r1: ours +0.725 / +0.431, AeroDyn +0.726 / +0.440 pp: the sensitivity of L92 is confirmed on the AeroDyn side. (2) EDGE:
  increment case minus r1, thrust | power pp: r3 (+TDyr) ours +0.423 | +1.184, AeroDyn -0.382 | -0.487; r4 (-TDyr) ours -0.397 | -1.143,
  AeroDyn +0.411 | +0.521. Verdict from the strips: a pure sign inversion, not a model difference in the loads; at r/R 0.961, AoA +0.0897 vs
  -0.0891 deg, a -0.0023 vs +0.0024, Np +111.6 vs -109.6 N/m, Tp +21.4 vs -21.0 N/m (within 5 %), the same for every strip r/R >= 0.5 and
  mirrored for r4; thrust by region +0.088 / +0.169 / +0.169 (ours) vs -0.080 / -0.162 / -0.155 pp (AeroDyn). The AeroDyn twin feed is
  the sense of AeroDyn's own flexible run: r3 is within -0.089 / -0.144 pp of it (r1 +0.293 / +0.343, r4 +0.704 / +0.864). The torque
  magnitude (1.18 vs 0.49 pp) is a separate term: AeroDyn's RtAeroMxh carries the sweep lever of the in-plane force component (node-sum
  closure +0.062 % r1, -0.618 % r3, +0.717 % r4, so -0.68 / +0.66 pp; our estimate sum(B ds cos c tan c Np y) = 0.659 pp, 131.8 kN m),
  which CCBlade's torque Q = sum(Tp z_az ds) (bem.f90:337) does not have; ours flipped (-1.143) + 0.66 = -0.48 vs AeroDyn -0.487
  (arithmetic on recorded numbers, no run). Which sense is wrong is NOT determined: the tool feeds one signed array to both; AeroDyn's
  BlSwpAC sense is the TE side by the T4 VTK check, CCBlade's by Vrot = -Omega x p (bem.f90:269-273) and the T4 assertion; AeroDyn
  source not consulted. Edge stays unfed (S7). (3) L92 / L91: T30 aero term F4 - AeroDyn +0.605 | -0.068 pp (full-digit rigid; L91 -0.051)
  = aero gap on identical geometry (r2) -0.414 | -0.851 + twist mapping of the diagnostic (AeroDyn r2 - r1) +0.726 | +0.440 + AeroDyn
  r1 - flexible +0.293 | +0.343 (= minus the AeroDyn edge increment, plus a twin-vs-coupled remainder of 0.089 | 0.144 not separated).
  L92 remainders on the same basis -0.120 | -0.500 pp (L92 -0.118 | -0.482): the thrust remainder inside the band is a cancellation of
  -0.413 (outside) and +0.293, not agreement of the aero models; the power remainder is attributed: -0.841 pp of flap-channel aero gap
  on identical geometry less +0.343 pp of what AeroDyn's flexible run has beyond the twin (its edge channel), the L4 flap shortfall
  measured on F4 instead of a signature. Consequences (parent): (i) the aero model gap of -0.41 / -0.84 pp is a real, localised
  difference at fixed geometry (flap channel, r/R > 0.5, 0.02-0.06 deg of AoA change), to be reported as such; (ii) the other L91
  terms (structure, nonlinearity, feedback) are untouched; (iii) the edge sign needs an arbiter before any sweep feed. NOT shown: the
  mechanism of the flap-channel AoA gap and which code is closer to the physics; which edge sense (CCBlade presweep vs AeroDyn
  BlSwpAC kinematics) is wrong; the 0.089 | 0.144 pp twin-vs-coupled remainder; UA_Mod 3 vs steady, Skew_Mod, AoA34 (no AeroDyn
  option switched); any mesh band (N20 field only); the non-additivity (+0.40 pp power); scratch $SCRATCH/tmp/t31an (mine).
- L94 (2026-12-11, parent; user S14 verbatim: "entonces contra Zhou estamos usando metodos diferentes tanto para el fluido como para
  la estructura es de epserar una diferencia numerica ya que todos son metodos numericos. Aho volvemos ala comparacion, la validez
  estaria dada por la consideracion de que tenga un comportamiento tan fisico como el metodo numerico desarrollado pueda entregar.
  que esten tan cerca en unos aspectos y distantes en otros es aceptale siempre que sea limitaciones del metodo numerico usado.
  ninguno de los dos e puede considerar verdad absoluta con metodos numericos tan diferentes"). Recorded as said; this entry adds no
  requirement, tolerance or decision to S14.
- L95 (2026-12-11, T26, worker; logs/l5_twoway/t26/{zhou.md, zhou.json, report.md, report.json, growth.md, cost.json, health.json,
  means.npz, read_t26_read-11782117.out}; documentation only, no number recomputed). Run 11781410 COMPLETED 0:0 (4 h 23 min 33 s,
  sequana_cpu), $SCRATCH/l5_twoway/t26/n20_zhou00_kgu_false-11781410; read 11782117 COMPLETED 0:0 (3 min 23 s), its .out ends
  `end 2026-12-11T15:57:25-03:00`, no traceback (the "error" strings are the OpenFabrics warning and the label "sampling error").
  Mesh and configuration (case/ and the read): merged gmsh N20 (33091 coupling nodes / 33138 elements), tilt / precone 0 / 0, straight
  structure (no cone_structure, no solid bem block), kg_use_deformed_coords false (K_G rebuilt at step 1 only, def_ratio 0), 1e-6 limit,
  structural velocity on, skin_arc weights, 60 s, T22 snapshot, gravity [0, 0, 0] (case/solid.yaml:38); rigid twin 11780192 (same mesh and
  configuration, BEM-only). HEALTH: 6000 windows to 60.00 s, 0 non-finite cells, iterations mean 5.603, max 30 at windows 55 and 56 (2 not
  converged, start-up), 119 windows >= 9 its, Max Disp / Tip Disp <= 1.0029 after 1 s, growth last / prev 5 s 1.0000007, drift last vs
  previous revolution <= 9.1e-7 (power -6.0e-7, thrust -2.8e-7, torque -6.1e-7, tip flap -6.7e-7, edge -9.0e-7), tip flap peak-to-peak in
  the last revolution 1.0e-4 m, snapshot-phase spread of the axis reads 0.0000: steady; no oscillation block >= 0.02 m, so the growth fit
  has nothing to fit (growth.md). MEANS (last whole revolution) and tool verdicts (S5 5 %, as printed): rigid twin thrust 2.5445 MN vs Zhou
  Table 6 2.53 (+0.57 % PASS), power 16.3957 vs 16.11 MW (+1.77 % PASS); flexible thrust 2.2734 vs 2.20 MN (+3.34 % PASS), power 15.5923 vs
  14.76 MW (+5.64 % RED). FLEX-MINUS-RIGID (% of rigid): thrust -10.651 vs Zhou -13.04 (tool: -18.34 % relative, RED; gap +2.392 pp),
  power (= torque) -4.900 vs -8.38 (-41.53 % relative, RED; gap +3.480 pp). Per S13 the flexible-minus-rigid delta of one code carries no
  pass band: the two RED labels are the tool's relative comparison of our delta with Zhou's, and the quantity to carry is the gap in pp,
  which no run here attributes. TIPS (Zhou Table 4 "Present" row as in test_blade_rated_twist.py:81-84; the second row is in L98): flap
  +13.9393 m at the axis z 117 (+0.57 % PASS), +13.9412 m tip node (+0.59 % PASS); edge in the BeamDyn / Zhou sign (negative toward the LE)
  -1.4253 m axis (+16.83 % RED), -1.4299 m node (+17.21 % RED); torsion (nose-down negative, the sense of Zhou's toward-feather, L98)
  -3.7655 deg production tip strip (r 120.97, skin weights, +4.60 % PASS), -3.2747 deg rigid-slab extrapolated to z 117 (-9.04 % RED),
  -3.2676 deg last slab z 116.79 (-9.23 % RED); the slab profile tail (z 115.25 / 115.75 / 116.28 / 116.79: -4.95 / -3.78 / -3.25 / -3.27
  deg) varies slab to slab, so a slab torsion read is only as sharp as that tail; production twist 0.6 / 0.8 / 0.95 R -0.225 / -1.817 /
  -3.703 deg. Products to read with care: report.md also carries the T5 tables of this run against the OpenFAST SONATA and deck runs, which
  are -6 / -4 configurations (tip flap -7.28 % RED etc.), and its "Known sensitivities" footer still says no 0/0 two-way case was run and
  Zhou NOT compared: both are the generic T5 text, not like-for-like, not used here. Not a same-configuration pair with 11780239 (tilt,
  precone and the rigid twin differ): flex-minus-rigid power -4.900 vs -2.735 %, thrust -10.651 vs -10.157 %; no run separates which of
  tilt / precone moves it. NOT shown: an S6 mesh band for this configuration (one mesh, no N30); a cross-application or chain (the tool
  exits for a straight structure); any attribution of the 2.392 / 3.480 pp gaps (no BeamDyn / SONATA reference exists for 0 / 0, the T30
  machinery was not applied); Zhou's torsion station and estimator (three reads, none declared his, L98); gravity (off in ours, on in
  Zhou's, L98), so Zhou's 1P deflection fluctuation has no counterpart in this steady run.
- L96 (2026-12-11, T27, worker; logs/l5_twoway/t27/{sensitivity.md, sensitivity.json, report.md, report.json, cross.json, growth.md,
  growth.json, health.json, spread.json, cost.json, means.npz, read_t27_read-11782122.out}; documentation only). Run 11781411 COMPLETED
  0:0 (5 h 48 min 38 s, sequana_cpu), $SCRATCH/l5_twoway/t27/n20_twscale0_kgu_false-11781411; read 11782122 COMPLETED 0:0 (10 min 23 s),
  .out ends `end 2026-12-11T16:08:27-03:00`, no traceback. Mesh and configuration: merged gmsh N20 (33091 coupling nodes / 33138 elements),
  coned -6 / -4 with cone_structure, key false, 1e-6, structural velocity on, skin_arc, 60 s, T22 snapshot, gravity off, the rigid twin of
  11780239 (t23 rigid_cone_N20_t23.json); ONE change vs the reference 11780239: bem.twist_feedback_scale 1 -> 0 (case/fluid.yaml; only the
  elastic section rotation fed to the BEM is scaled, so the production twist read is 0 by construction and its -100 % RED rows in report.md
  carry no information). HEALTH: 6000 windows, 0 non-finite, iterations mean 5.908 (reference 5.714), max 30 at window 32 (1 not converged,
  start-up), 176 windows >= 9 its, K_G rebuilt at step 1 only, Max Disp / Tip Disp <= 1.0022 after 1 s, growth last / prev 5 s 0.99330
  (reference 0.99935), tip-flap sigma +0.0020 +- 0.0029 /s over 6.0-58.9 s (13.2 cycles; neutral, |sigma| < 2 se; reference +0.0003 +-
  0.0037), half-amplitude 0.25 -> 0.20 m (max 0.26; reference 0.10 -> 0.07), 0.250 Hz; drift last vs previous revolution <= 1.9e-6 (power
  -1.43e-6, thrust -3.9e-7, torque -1.43e-6, flap -1.2e-6, edge -1.9e-6; reference <= 5.7e-7); tip flap peak-to-peak in the last revolution
  0.515 m (reference 0.227 m); 4-snapshot sampling error Y 0.0022 m (0.013 %), snapshot-phase spread flap 0.0045 m, twist 0.95 R 0.0023
  deg. Settled in the sense of neutral growth and 1e-6 drift, with a larger tip oscillation than the reference; the "NOT settled" of L90
  (read at 6 s) is closed by these numbers. RESULT, run MINUS reference 11780239 as the tool printed (% of |reference|, pp for deltas):
  power 15.81519 vs 15.39780 MW (+0.41739, +2.711 %), torque 19.97671 vs 19.44949 MN m (+2.711 %), thrust 2.49714 vs 2.23615 MN (+0.26099,
  +11.671 %); flex-minus-rigid power / torque -0.09813 vs -2.73472 % of rigid (+2.63659 pp: the twist feedback accounts for 96.4 % of the
  reference delta), thrust +0.32842 vs -10.15747 % (+10.48589 pp, 103.2 %); gaps to OpenFAST SONATA (-2.7261 / -2.7170 / -11.7799): power
  reference -0.009 -> +2.628 pp, torque -0.018 -> +2.619, thrust +1.622 -> +12.108 pp; tool S5 verdicts for the deltas power RED
  (reference PASS), torque RED (reference PASS), thrust RED (reference RED); per S13 these label the gap to OpenFAST's delta, the
  sensitivity in pp is the quantity (thesis plan S3). Means vs SONATA: power +3.29 % PASS, torque +3.29 % PASS, thrust +14.32 % RED. Tips
  (axis z 117): flap 17.470 vs 14.191 m (+3.280 m, +23.110 %; +16.20 % vs OpenFAST 15.035 RED), edge -1.599 vs -1.435 m (-0.164 m,
  -11.462 %; +2.07 % vs OpenFAST PASS); rigid-slab twist 0.6 / 0.8 / 0.95 R -0.219 / -2.010 / -4.790 vs -0.423 / -2.362 / -5.017 deg (the
  shell still twists; only the BEM does not see it). The cross-application ran (cross.json): shell with our loads on the coned mesh 17.470 /
  -1.599 m (tip flap / edge, equal to the coupled axis reads), BeamDyn nl / lin with our loads 18.186 / 18.860 m flap, with AeroDyn loads
  14.575 / 14.882; not read further here. NOT shown: an S6 mesh band (N20 only); any scale between 0 and 1; the mechanism of the +11.7 %
  thrust (the tool states the difference only); that scale 0 is a physical configuration (it is a sensitivity: the BEM ignores the elastic
  twist, its S5 verdicts are not validation rows); which twist the BEM should see for a bent blade (open since L92 / L93).
- L97 (2026-12-11, T28, worker; logs/l5_twoway/t28/{table.md, table.json, report.md, report.json, report_n30_chain.md,
  report_n30_chain.json, cross_n30.json, growth.md, growth.json, health.json, spread.json, cost.json, means.npz,
  read_t28_main-11782140.out, read_t28_chain-11782141.out}; documentation only). Run 11781412 COMPLETED 0:0 (7 h 56 min 24 s, sequana_cpu),
  $SCRATCH/l5_twoway/t28/n30_sv_tight60_kgu_false-11781412; reads: main 11782140 COMPLETED 0:0 (1 min 42 s, `end 2026-12-11T16:10:49-03:00`),
  chain 11782141 COMPLETED 0:0 (20 min 4 s, `end 2026-12-11T16:31:05-03:00`), no traceback in either. Mesh and configuration: merged gmsh
  chord_divisions 30 (70681 coupling nodes / 70756 elements, 83953 coned shell nodes), tip_cap True, web_min_thickness 0.001, coned -6 / -4,
  key false (K_G rebuilt at step 1 only, def_ratio 0, both meshes), 1e-6, structural velocity on, skin_arc, 60 s, T22 snapshot; the only
  case difference vs the N20 run 11780239 is chord_divisions (L86 read-back); ONE run per mesh, one rigid twin (BEM-only record identical at
  both meshes, difference 0). HEALTH N30: 6000 windows, 0 non-finite, iterations mean 5.829 (N20 5.714), max 30 at windows 43, 44, 45 (3 not
  converged, start-up, as the T22 N30 run L74), 159 windows >= 9 its, Max Disp / Tip Disp <= 1.0029 after 1 s, growth last / prev 5 s 0.99937
  (N20 0.99935), tip-flap sigma +0.0003 +- 0.0037 /s (the same as N20; neutral), half-amplitude 0.09 -> 0.06 m (N20 0.10 -> 0.07), 0.251 Hz,
  drift last vs previous revolution <= 3.2e-6 (power +2.0e-6, thrust +9.0e-7, torque +2.0e-6, flap +2.4e-6, edge +3.2e-6; N20 <= 5.7e-7),
  tip flap peak-to-peak 0.221 m (N20 0.227), sampling error Y 0.0009 m (0.006 %), snapshot-phase spread flap 0.0019 m, twist 0.95 R 0.0023
  deg: stable and settled, no divergence (the N30 divergence of L27 was a different run). S6 BAND (N20 - N30)/|N30| %, limit 1 %, deltas 0.2
  pp, as the tool printed: INSIDE power +0.032 % (15.398 / 15.393 MW), torque +0.032 %, thrust +0.050 % (2.2361 / 2.2350 MN), flex-minus-rigid
  power / torque +0.031 pp (-2.7347 / -2.7654 %), thrust +0.045 pp (-10.157 / -10.203 %), tip flap axis +0.346 % (14.191 / 14.142 m), node
  +0.364 % (14.095 / 14.044), tip edge axis -0.033 % (-1.4345 / -1.4340), node +0.090 % (1.4394 / 1.4381), production twist 0.6 R +0.437 %
  (-0.37884 / -0.3805 deg), 0.95 R -0.264 % (-4.2702 / -4.259). OUTSIDE (4): production twist 0.8 R -5.721 % (-2.1444 -> -2.0284 deg, 0.116
  deg); rigid-slab twist 0.6 R +1.587 % (-0.42279 -> -0.42961 deg, 0.007 deg), 0.8 R +6.694 % (-2.3617 -> -2.5312, 0.169 deg), 0.95 R +5.044 %
  (-5.0172 -> -5.2838, 0.267 deg). Near the limit (within 20 % of it): none; one run per mesh cannot decide that (tool text). Same four outside
  and same twelve inside as L74 (key true, 1e-4: production 0.8 R -6.5 %, rigid-slab +1.6 / +8.7 / +7.8 %; tip flap +0.41 %): the pattern
  does not depend on the K_G key. S5 VERDICTS N20 / N30 (tool, 5 %, vs SONATA): means PASS / PASS (power +0.57 / +0.54 %, thrust +2.37 /
  +2.32 %, torque +0.57 / +0.54 %); flex-minus-rigid power gap -0.009 / -0.039 pp PASS / PASS, torque -0.018 / -0.048 pp PASS / PASS, thrust
  +1.622 / +1.577 pp RED / RED (S13: labels on the gap to OpenFAST's delta, not a band on our delta); tip flap -5.62 / -5.94 % RED / RED, tip
  edge -8.43 / -8.46 % RED / RED; rigid-slab twist 0.8 R -1.94 % PASS -> +5.09 % RED, the only S5 verdict that changes with the mesh (the
  L65 / L74 cancellation); production twist 0.6 / 0.8 / 0.95 R RED at both (N30 -58.12 / -15.78 / +16.00 %). CHAIN at N30 (report_n30_chain.md;
  the tool prints the fixed labels "n20" and "(N20)" for this run, it is the N30 one: 70681 / 83953 nodes), L29 chain OpenFAST - ours, coned
  shell, key false: tip flap gap +0.893 m = reference closure +0.466 + load -0.381 + nonlinearity -0.336 + structure +1.144 + ours closure
  -0.000 (BeamDyn nl / lin with our loads 14.951 / 15.286 m, shell with our loads 14.142, with AeroDyn loads 13.760); tip edge gap -0.132 m =
  -0.064 +0.033 -0.038 -0.064 +0.000; rigid-slab twist gap 0.6 / 0.8 / 0.95 R -0.479 / +0.123 / +1.612 deg with structure -0.231 / +0.484 /
  +1.903 and nonlinearity -0.243 / -0.398 / -0.446. The earlier N20 chain (L29, +0.934 m = +0.460 -0.315 -0.330 +1.127 -0.008) is another run
  and key setting, not a same-run pair. NOT shown: the same chain on the N20 key-false run (not run, so no N20-N30 comparison of the chain
  terms); run-to-run scatter at N30 (one run); mesh convergence of the twist reads at 0.8 R (production) and of the rigid-slab reads at all
  three stations (outside the band at N20-N30, no N40); 1e-8 convergence; an independent K_G(u) reference.
- L98 (2026-12-11, Zhou article re-read, worker; facts read by the parent from the held PDF and verified by the worker against it:
  .sources/papers/Unsteady aeroelastic performance of the 15 MW floating offshore wind turbine under surge condition.pdf, Zhou, Shen, Ma,
  Ouyang, Du, Energy 336 (2025) 138488, 26 pages; text extracted with fitz to $SCRATCH/tmp/zhou/z_w.txt, worker scratch; page = PDF page =
  printed page). Supersedes the "paper was not re-read" of L90 and of the T26 report. (1) METHODS: LL-FVW (bound vortex at 1/4 chord,
  Vatistas core Eq. 14, p3-4) with the Beddoes-Leishman dynamic stall model (p5); structure GEBT (generalized-alpha, p6); "two-way loose
  coupling" (p6, 3.3, Fig. 6): at each time step GEBT takes the LL-FVW loads, the profile is updated and the velocities from the blade
  deflection are fed back to LL-FVW for the NEXT step, with GEBT sub-steps; 50 stations, wake 12 rotations, azimuthal step 6 deg = 0.132 s
  at 7.55 rpm, GEBT 0.002 s (dt <= 0.005 s), 600 s simulated, ~6.5 h on 64 cores (p6); Table 2: Cp 0.443 at 6 deg / 0.002 s. (2) OPERATING
  POINT (p8, 4.1): rated 10.59 m/s, 7.55 rpm (ours 7.56), "the blade cone angle and shaft tilt angle are set to zero to ensure the unsteady
  factor is only the surge motion of the platform"; Table 1 (p3) lists no tilt, precone or pitch, and blade pitch is not stated anywhere (the
  word pitch appears in the body text only for the wake pitch); "fixed condition" = fixed platform (no surge), the repository's L61 / L76
  reading holds. (3) GRAVITY IS ON in his flexible case, stated in the results only (nothing in section 3): "the deflections of the blade will
  be affected by its own gravity" (p12); the 1P (0.126 Hz) fluctuation of the tip deflections under fixed condition, "nearly simple
  harmonic", "excited by the gravity of the blade"; edgewise "dominated by the gravity of the blade" (p12). All L5 solid runs checked
  (11780239, 11781410, 11781411, 11781412) have gravity [0, 0, 0] (case/solid.yaml:38). (4) TABLE 4 (p10), "mean tip deflections of the
  IEA-15 MW blade under rated condition", flap m / edge m / torsion deg: ALM-GEBT 14.10 / -1.27 / -3.77; Present 13.86 / -1.22 / -3.60 (the
  test constants are the Present row). The text (p8) gives the discrepancy between the two as 1.7 / 3.9 / 4.5 % (arithmetic against the
  ALM-GEBT row: 1.70 / 3.94 / 4.51). ALM-GEBT = Ref. [67], Chuang Z, Xia L, Qu Y, Li W, Li J, J Mar Sci Eng 2025;13(1):116, "coupling the
  CFD-based actuator line method (ALM) and GEBT ... under rated condition" (p8); the article states no mesh, blade data, gravity, tilt, cone
  or averaging for it; [67] is not held in .sources. (5) TABLE 6 (p11), "Mean values of the power and thrust under different conditions":
  rigid blade power 16.11 MW fixed / 16.67 surge, thrust 2.53 / 2.53 MN; flexible 14.76 / 14.61 MW, 2.20 / 2.16 MN; reduction rate 8.38 /
  12.36 % power, 13.04 / 14.62 % thrust (reduction = (flexible - rigid) / rigid, checked on the rounded values); surge 2 m, 0.15 Hz.
  Zhou's own tip-deflection direction conventions (p12, Fig. 19): flap positive downstream, edge positive toward the trailing edge, torsion
  positive toward stall (so -3.60 deg is toward feather, the sense the airfoil-section text of p12 gives for the aerodynamic moment). (6)
  NOT STATED, needed by the T26 mapping: the blade structural data source and version (only "technical report of the IEA-15 MW RWT [56] and
  the repository [57]", p3; no windIO, SONATA or commit, no stiffness table); prebend / precurve / presweep (no occurrence in the text);
  the torsion station (only "tip" deflection) and the reference axis the section rotates about (Fig. 19 only); whether the GEBT root frame
  carries the 15.6 deg root twist; whether the Table 4 means are over a revolution, the 600 s or another window, and whether the "Present"
  row of Table 4 is the fixed-platform or the surge case (the caption says only "under rated condition"); the averaging window of Table 6.
  His GEBT frequencies (Table 3, p8, Present / Ref. [56] IEA report): 1st flap 0.523 / 0.555 Hz (-5.8 %), 1st edge 0.665 / 0.642 (+3.6 %),
  2nd flap 1.475, 2nd edge 2.124, 1st torsion 4.072 Hz (the IEA report gives only the first two). CONSEQUENCE FOR THE T26 ROWS (facts, run
  11781410 of L95, relative differences are arithmetic on the L95 values; no verdict of L95 changes): flap axis 13.9393 m (node 13.9412)
  vs Present 13.86 (+0.57 %, the tool's PASS) and vs ALM-GEBT 14.10 (-1.14 %); edge magnitude 1.4253 m (node 1.4299) toward the LE vs
  Present 1.22 (+16.8 %, the tool's RED) and vs ALM-GEBT 1.27 (+12.2 %); torsion production tip strip -3.7655 deg vs Present -3.60
  (+4.60 % in magnitude, PASS) and vs ALM-GEBT -3.77 (-0.12 %), rigid-slab z 117 -3.2747 vs -3.60 (-9.04 %, RED) and vs -3.77 (-13.1 %),
  last slab -3.2676 deg vs -3.60 (-9.23 %) and vs -3.77 (-13.3 %). The two Zhou rows, from two codes with a different fluid and structure
  method each, differ from each other by 1.7 / 3.9 / 4.5 % on these three reads. The T26 gaps to Table 6 (L95) are against the one flexible
  code the article has; our run differs from his in the aerodynamic method (BEM vs LL-FVW), the structure (shell from the windIO v2 yaml vs
  GEBT of an unspecified blade file), gravity (off vs on), the coupling (iterated within the time window vs loose per step), and
  the unstated items above. S14 is the user's rule for reading these gaps; this entry adds no band and attributes none.
- L99 (2026-12-11, parent; user S15 verbatim: "1- sobre T6 quiero atacarlo y diagnosticarlo antes de cerrarlo. 2- si correlo activando la gravedad sino no estamos comparando el mismo modelo"). Answers the parent's two offers: (1) twist = declare vs attack before closing, (2) T26 twin with gravity = run vs declare. Recorded as said; this entry adds no requirement, tolerance or decision to S15. Consequence for the task list only: T6 waits on T32 (the gravity twin of T26) and T33 (the twist diagnosis, another agent in parallel).
- L100 (2026-12-11, T32, worker; logs/l5_twoway/t32/{README.md, submit_cmd.txt, readback.py, readback_real.txt, readback_on.txt, readback_off.txt, dry_base.log, dry_off.log, dry_on.log, early_health.txt, read.sbatch, submit_read.sh, zhou_read.py, health_early.py, dry/}; scripts/slurm/l5_t26_run.sbatch +10 lines; no change under src/ or crates/, no rebuild). Submitted, NOT finished, no number of the run is known. JOB 11782182 (`l5t32_zhou00_grav`, sequana_cpu, --ntasks=8, 14 h; 0 running jobs of the user on sequana_cpu and bigmem: tie, the partition of 11781410), run dir $SCRATCH/l5_twoway/t32/n20_zhou00_grav_kgu_false-11782182, snapshot $SCRATCH/tmp/l5_t22/snap (.so md5 204e5b01 printed by the job). It is the T26 command (L86) with ONE new variable, GRAVITY=true. GRAVITY SUPPORT, from the code (details with path:line in the README): the L5 solid cases carry gravity [0, 0, 0] by the one-way gate design (l5-one-way.md:101 "gravity is S-2's anchor, not the coupling's"; OpenFAST decks gravity 0), the Zhou configuration inherited it (no Log entry decides it); the production solver applies gravity in the Rust loop as m_i R^T(theta_target) g on the right-hand side every sub-iteration (rotor_fsi.rs:1022-1028, rotor_physics.rs:143-150, 259-269), so it rotates with azimuth; g = [0, 0, -9.81] with rotation_axis [0, 1, 0] and theta0 = 0 = blade vertical-up at theta 0, clockwise seen from upwind, blade moving toward the LE (+X) as the mesh convention (checked numerically with the Python twin: g_rot [0,0,-9.81] / [+9.81,0,0] / [0,0,+9.81] / [-9.81,0,0] at 0 / 90 / 180 / 270 deg); omega constant, so the gravity torque only enters the output. NO existing test or anchor checks gravity in the rotating solver: only the force vector and a 1-DOF step response (fsi_mock_loop.rs:241), marshalling in the parity test, and the frame of the output torque (test_rotor_callback_torque_frame.py:59); gravity_to_rotating has no test; V-03 / S-2 are parked static solves. Declared limit: gravity is an external load on the linear structure, it does not modulate K_G (centrifugal static solve only); size not measured. KNOB: GRAVITY=true|false (default false) in l5_t26_run.sbatch rewrites only the template gravity line (and the line-2 header comment) of the generated solid.yaml; DRY: with the knob unset the generated case is byte-identical to the pre-change script and to the real case of 11781410 (diff -r rc 0 twice); with it on, only those two lines of solid.yaml differ (diff -r). READ-BACK of the real job's case/ (identical to the DRY ON case, diff -r rc 0): gravity [0.0, 0.0, -9.81], kg_use_deformed_coords false, preCICE limits 1e-6 (Displacement and Force), structural velocity on (key absent, 6 Velocity lines), tilt / precone 0.0 / 0.0 (ZHOU00), no cone_structure and no solid bem block (CONE false), N20 / web_min_thickness 0.001 in both yamls, 60 s. READ prepared (read.sbatch, submit_read.sh, zhou_read.py): the T26 read plus the gravity-OFF column (11781410), the Zhou Table 4 ALM-GEBT row, and the last-revolution min / max / peak-to-peak / 1P and 2P amplitude of tip flap, edge, axial, tip-strip torsion, thrust and power, ON and OFF; DRY-tested on the finished 11781410 (job 11782194, COMPLETED 0:0, 1 min 17 s: reproduces the T26 numbers, ON - OFF = 0 by construction, not a result). EARLY HEALTH at 0.43 s (43 windows): 0 non-finite, 0 nan/inf, iterations mean 10.77 / max 18 (11781410 on the same windows 10.93), K_G rebuilt at step 1 only; tip X +0.146 m toward the LE vs 11781410 at azimuth 19.5 deg, the predicted sign of the gravity edge component, tip flap -0.5 %: the gravity is acting as designed; nothing about settling. NOT KNOWN: whether the run settles to a 1P-periodic state; every mean, delta and fluctuation of the read; the ON - OFF difference of the 2.392 / 3.480 pp gaps and of the edge +16.8 % (no expectation tested); the effect of the omitted gravity K_G modulation; S6 (N20 only). T6 stays waiting on T32 and T33.
- L101 (2026-12-11, T33, worker; user S15 verbatim: "1- sobre T6 quiero atacarlo y diagnosticarlo antes de cerrarlo."; tools/l5tw_t33_twist_diag.py, logs/l5_twoway/t33/{README.md, table.md, profiles.json, field.json, decomp.json, bem.json, structure_n20.{npz,json}, structure_n30.{npz,json}, t33.sbatch, *.stdout, t33_build_*.out}; documentation and a diagnostic tool only, no source change, no coupled run). Meshes: N20 = merged gmsh chord_divisions 20 (33091 coupling / 38485 shell nodes, 663 physical rings), run 11780239; N30 = chord_divisions 30 (70681 / 83953, 986 rings), run 11781412; same configuration (key false, 1e-6, SV on, coned -6 / -4, skin_arc, 60 s), mean field = snapshots 54 / 56 / 58 / 60 s; read code = the frozen T22 snapshot (`$SCRATCH/tmp/l5_t22/snap`), production `_section_rotation` called on the shell-indexed participant (reproduces the participant 4e-13 / 1e-12 deg, the per-window csv 0.0011 / 0.0010 deg). Build jobs 11782197 (N30, 7 min 19 s) and 11782212 (N20, 3 min 05 s) on sequana_cpu_dev, 0:0; 11782186 superseded; the rest on the login node. Correction: production weights are skin_arc (S46 / L84 b), not equal nodal weights, so the AGENTS.md "section rotation (twist)" row that says equal nodal weights is stale and is corrected at the T6 closure (L84 b). (1) FIELD: the same material lines on both meshes at the same heights (378 N20 rings, z 56.7-112.1 m, seam distance <= 2.75 mm) agree: flap N20 - N30 +0.0058 / +0.0155 / +0.0400 m at 0.6 / 0.8 / 0.95 R = +0.17 / +0.20 / +0.32 %, edge <= 0.006 m; web rotations (two points, no estimator) +0.0029 / +0.0075 / -0.0978 deg (leading) and +0.0009 / -0.0050 / -0.0671 (trailing), caps +0.044 at 0.8 R and +0.134 at 0.95 R; the chord line leading edge - trailing edge does NOT (-0.28 deg at 0.8 R, max 0.86 at z 104.6): on N20 it sits on a plateau of -0.947 deg while the webs keep rotating, and departs at z 93.3 m (+0.08 at 95.1, +1.50 at 99.5), and the trailing-edge panel residual of the strip rings (N20 | N30) is 3.5 | 3.5 mm at r/R 0.605, 14.5 | 14.5 at 0.743, 43.3 | 42.7 at 0.803, 140.7 | 149.4 at 0.822: a trailing-edge panel local mode sets in at 0.8 R (z 93-95.5 m) with a mesh-dependent onset; the 0.5 m slab rotations are themselves unconverged (w_z N20 - N30 +0.007 / +0.169 / +0.264 deg, w_x up to 1.9 deg at z 99.25 while the flap differs 0.05 m). The twist mismatch at 0.8 R is not a mismatch of the structural field (flap, webs, caps) but the read of a locally mesh-sensitive trailing-edge panel by a ring estimator (plus ring irregularity and the bending term, 3); the panel field itself is not shown converged. (2) PROFILE (N20 - N30 deg, own ring, 0.6 / 0.8 / 0.95 R, % of |N30|): production +0.0017 (+0.44 %) / -0.1161 (-5.72 %) / -0.0113 (-0.27 %); skin+web +0.0015 / -0.1042 (-5.05 %) / -0.0104; equal +0.0038 (+1.02 %) / -0.0700 (-3.50 %) / +0.2602 (+6.38 %); rigid slab +0.0068 (+1.59 %) / +0.1694 (+6.69 %) / +0.2665 (+5.04 %); slab with wall-length node weights +0.0009 / +0.0701 (+2.68 %) / +0.0752 (+1.35 %); box (webs + caps) -0.0002 / +0.0044 (+0.23 %) / +0.0480 (+1.44 %); production with wall-weighted centroids in the bending table -0.1176 at 0.8 R (no change). Production is a point artefact, not a bias: median |N20 - N30| 0.003 deg over r/R 0.5-0.96, per 5 m bin the mean is <= 0.02 deg from z 55 to 110 with excursions only at the strips r/R 0.803 (-0.136 deg, z 93.1 m), 0.941 (-0.055) and the tip strips 0.98 / 0.985 / 0.99 / 0.995 (+0.642 / -0.133 / -0.077 / -0.075); 0.8 R lies on a ring-irregular zone (z 90-95 m: N20 13 / N30 17 skin-node-count changes, 10 / 40 rings without the 4 junctions of two webs; 0.6 R and 0.95 R on regular rings) and on the onset of the TE mode; the N20 production profile steps there (z 92.30-92.71: -1.937, -1.877, -1.895, -2.028 deg), roughness 0.071 deg (N20) vs 0.031 (N30); webs end at z 112.2 m (r/R 0.960). The alternatives are spanwise biases: equal +0.22 / +0.33 / +0.23 / +0.35 deg in z 95-100 / 100-105 / 105-110 / 110-115, rigid slab +0.48 / +0.67 / +0.53 / +0.42 (peak 1.02 deg at r/R 0.882), box a smooth +0.03 to +0.05. (3) DISTORTION: ring residual rms at the strip r/R 0.803, N20 | N30: nose 8.8 | 7.2 mm, caps 10.1 | 11.0, TE panel 43.3 | 42.7, web 7.9 | 10.1 (affine strain terms +14.7 / -10.3 / -13.3 | +14.7 / -11.2 / -12.0 x 1e-3 against a rotation of 0.036-0.039 rad); strip medians r/R >= 0.5 TE panel 14.5 | 12.8 mm (max 167 | 178), so the distortion is converged in size; the spread between weightings is exactly the rotation read from that residual (identity, closes to 1e-15 deg): at the strip r/R 0.941 equal minus production +0.365 | +0.134 deg = TE panel +0.683 | +0.454, caps -0.351 | -0.336; skin+web minus production -0.036 | -0.035; and the production value includes a bending / tangent term from the strip centroid line that is -0.470 | -0.160 deg at the strip r/R 0.803 (+0.05 at neighbours): of the production difference -0.136 deg the raw affine part is +0.175 and the bending term -0.311. (4) BEM (static production BEM on each mesh's frozen mean field, 36 azimuths, run's own settings; closure vs the coupled means N20 -0.0028 / +0.0018, N30 -0.0029 / +0.0016 pp): N20 field with the N30 production twist: flex-minus-rigid thrust -10.160 -> -10.216 %, power = torque -2.733 -> -2.779 % (-0.056 / -0.047 pp, inside 0.2); N30 field with the N20 twist +0.056 / +0.047; the coupled N20 - N30 delta difference is +0.045 / +0.031 pp (T28), so the twist read is all of it; by region (N30 twist on N20 field) r/R 0.9-1 -0.080 / -0.050, 0.75-0.85 (the 0.8 R band) +0.028 / +0.011, 0.5-0.75 +0.007 / +0.002, inboard <= 0.002 pp: the local 0.8 R band matters 0.01-0.03 pp. Estimator instead of production on the N20 field (thrust / power pp): skin+web -0.230 / -0.163, equal +1.235 / +0.873, box +1.829 / +1.383 (hybrid, 11 strips filled), rigid slab -3.483 / -2.850, slab wall-weighted -5.500 / -4.802, reference twist +11.502 / +4.181; mesh band of each in the loads (N20 minus N30 twist, thrust / power pp): production 0.056 / 0.047, skin+web 0.069 / 0.057, box 0.195 / 0.122 inside; equal 0.731 / 0.510, slab wall 0.337 / 0.368, slab 1.484 / 1.456 outside. (5) CONVERGED N20 - N30 inside S6: production and skin+web twist at 0.6 and 0.95 R and over r/R 0.5-0.96 except the strips 0.803 and 0.941, the loads band of the production twist, the flap / edge / web / cap field; NOT: production twist at 0.8 R and at r/R 0.98-0.995, equal, rigid slab, slab wall, the TE-panel / chord-line field; marginal: box. The 0.95 R production agreement is a cancellation (webs -0.098 / -0.067, caps +0.134 / +0.136 deg at 0.95 R). Options measured for the user (none decided): keep production and declare the 0.8 R point read; average over rings (not measured); the box read (+1.83 / +1.38 pp, defined to r/R 0.96 only); drop equal / slab / slab-wall (0.07-1.0 deg biases, +1.2 to -5.5 pp); refine the TE panel (not run). NOT shown: N30 converged (no N40); the true section rotation (no independent reference read); that the TE mode starting at z 93 m is physical (L16) or its onset convergence; the origin of the ring-irregular zones in the mesher; the coupled response to another twist definition (the BEM rows are static; T27 scale 0 is the only coupled one); the box rows are hybrids; one run and one revolution mean per mesh; T26 / T27 fields not read.
- L102 (2026-12-11, T35, worker; user S16 verbatim in S16; logs/l5_twoway/t35/{README.md, table.md, trend.md, trend.json, facts_n40.json, proxy_{n20,n30,n40}.json, proxy_{n20,n30}{o,s}.npz, proxy_n40s.npz, structure_n40.{npz,json}, pair_*/{profiles,decomp,field,bem}.json + table.md, preserve/, read_pair.sh, read_n40.sh, run_n40/case/, *.out}; tools/l5tw_t35_static_proxy.py, tools/l5tw_t33_twist_diag.py (+ --pair, static-proxy fields, stage trend), scripts/slurm/l5_t35_run.sbatch; no change under src/ or crates/, no commit). MESHES (rule 9, the code's own `describe()`): merged gmsh chord-scaled, span_aspect 1, min_band_elements 2, min_band_fraction 1, skin_reference mid, tip_cap True, web_min_thickness 0.001, coned -4 about the hub, rcm, final quality gate enforced; N20 38485 shell / 33091 coupling nodes / 39667 elements / 663 rings, N30 83953 / 70681 / 85721 / 986, N40 182196 / 154931 / 185014 / 1633 (case = the N30 case of 11781412 with chord_divisions 40, one line per yaml; facts job 11782509, 19 min 44 s: gate passed, 0 violations; every strip ring one label, largest ring 135 nodes / 0.139 m, max ring span extent 0.52 m vs 0.63 / 0.48 at N20 / N30, no ring above 1 m). No mesher option refines only the TE panel (GmshBladeMesh forwards chord_divisions, span_aspect, h_range, min_band_elements, min_band_fraction, tip_cap, web_min_thickness; min_band_elements acts on every band): no fourth point. N40 IS NOT A UNIFORM REFINEMENT OUTBOARD OF z 95 m: median ring spacing N20 / N30 / N40 0.147 / 0.098 / 0.072 m at z 90-95 but 0.124 / 0.087 / 0.033 at z 95-100 and 0.100-0.123 / 0.071-0.083 / 0.031 at z 100-110 (skin nodes per ring 46 / 68 / 88): rows 2.6x closer than N30 while the chord is 1.3x finer; cause not traced (candidate: the strip-AR row shortening of kept thin bands, gmsh_skin.py clean_source). (a) STATIC PROXY (production operator K + K_G + K_SP of l5_oneway_bd_parity.rotating_keff on the run's own coned mesh, centrifugal load, clamped root, MUMPS solve_static; frozen T22 snapshot; loads = the run's stored nodal mean field): closes against the coupled mean fields 11780239 / 11781412: relative L2 of U 1.1e-05 / 2.0e-06, max |dU| 0.178 / 0.031 mm of 14.1 m, W ratio 0.9999904 / 0.9999976, flap of the six seams <= 0.159 / 0.022 mm, web / cap / chord rotations <= 7.0e-04 / 6.7e-05 deg, TE-panel / nose / cap / web residual rms <= 0.0063 / 0.0032 mm, production twist on every strip <= 7.6e-05 / 4.9e-05 deg, static BEM closure unchanged (thrust / power -0.0028 / +0.0019 and -0.0028 / +0.0017 pp). LOADS ON THE OTHER MESHES (conservative, the production projector): the N30 run's mean strip loads (Np, Tp, Mp) through each mesh's ForceProjector: total force 97672.2 / 740927.0 / 88841.6 N identical on N20, N30, N40 (<= 8e-15 relative), moment about the hub (-57.61e6 / 6.465e6 / 0.399e6 N m) within 2.9e-05; against the stored nodal mean of a run the re-projection is +0.50 / +0.55 % in force, +0.61 / +0.69 % in moment, so the common-load fields (s) are 0.8-1.0 % larger in twist than the coupled ones (N20s - N20o production twist +0.0009 / -0.0168 / -0.0427 deg at 0.6 / 0.8 / 0.95 R), the same on every mesh; the pair N20s - N30s reproduces the coupled N20 - N30 of L101 (production 0.8 R -0.1221 vs -0.1161 deg, the same six strips outside the peak band, chord line -0.2836 vs -0.2828 deg at 0.8 R). (b)+(c) N20s / N30s / N40s under the common loads (S6 band 1 %, % of |N40| and of |N30|; BEM band 0.2 pp): INSIDE, N30 - N40: seam flaps at 0.6 / 0.8 / 0.95 R (<= 0.14 %, monotone contracting; slab flap max 0.0102 m at z 113.75), web rotations at 0.6 / 0.8 R (+0.80 / -0.18 %), production twist at 0.6 R (+0.18 %, -0.3782 / -0.3781 / -0.3774 deg), box at 0.6 / 0.8 R (-0.38 / -0.89 %), TE residual at r/R 0.783, the BEM loads band of the production twist (0.154 / 0.103 pp thrust / power; N20 - N40 0.192 / 0.141). OUTSIDE: production twist at 0.8 R (-2.1618 / -2.0397 / -2.1095 deg, N30 - N40 -3.31 / -3.42 %, oscillating: the step reverses sign), at 0.95 R (-4.3139 / -4.3002 / -4.3594, -1.36 %; the N20 - N30 +0.27 % was a cancellation), tip strips r/R 0.98 / 0.985 / 0.995 (-4.137 / -3.672 / -3.624; -3.38 / -2.48 / -1.06 %; 0.99 inside +0.66 %), strips r/R 0.901, 0.921, 0.961 (new vs N20 - N30; 10 of 29 strips outside 1 % of |N40|), skin+web 0.8 R (-3.94 %), box 0.95 R (-4.38 %, monotone growing), caps at 0.6 / 0.8 R (-1.13 / -1.45 %), chord-line rotation at 0.8 R (-0.925 / -0.641 / -0.476 deg, +34.6 / +25.7 %, monotone contracting 0.283 -> 0.165) and 0.95 R, TE-panel residual at r/R 0.803 (+5.65 %), 0.822 (141.8 / 150.8 / 181.0 mm, +16.7 %, monotone growing) and 0.842. The static BEM flexible-minus-rigid delta (thrust / power % of rigid) -10.274 / -2.829, -10.309 / -2.861, -10.457 / -2.957: moves -0.035 then -0.148 pp (-0.032, -0.096 power), growing, entirely through the twist (the field swap +0.006 / +0.007 pp), 0.75-0.9 R carries -0.102 / -0.067 pp. ANSWER: (1) NO, the TE-panel mode does not converge: the two-point chord-line rotation (no ring, no estimator) agrees N30 / N40 to 0.02 deg for z 86-92 m and separates by +0.222 / +0.240 / +0.390 / +0.539 deg at z 93 / 94 / 95 / 96 m (36-93 % of |N30|); its onset sits at z ~ 92-93 m on N30 and N40 (1 m grid), N20 departs earlier from another plateau; the amplitude grows with refinement (partly the row doubling above z 95 m). (2) NO for the production twist at 0.8 R and in the tip strips. (3) both co-exist in the same z: the ring-irregular zone ends at ~95.5 m on all meshes and starts at 88.1 / 88.2 / 90.6 m (dense 91 / 90.7 / 92.3 m), the strip r/R 0.803 (z 93.1 m) lies in it and on the onset on every mesh, so location does not discriminate; the mode exists in two-point reads (rings do not create it), the strip r/R 0.941 has a regular ring (4 junctions, own window) and still leaves the band (TE-panel part of equal - production 0.460 -> 0.761 deg, panel residual 84.0 -> 89.0 mm), the production value at 0.8 R moves while webs (-0.18 %) and box (-0.89 %) do not; ring irregularity adds point artefacts (N20 steps, L101), it is not the cause. Diagnostics left out of the verdict table by S16: equal 0.8 R +3.85 % (21 of 29 strips outside), slab +4.64 % (24 of 29), slab_wall +2.51 %; loads bands of box / skin+web / equal / slab 0.735 / 0.160 / 0.931 / 0.748 pp (thrust). N40 OUTSIDE THE DECLARED RANGE (gmsh-chord-scaled-mesh L68): what it affects is every ring read (production, skin+web, box, equal twist; TE-panel residual): on this mesher the projector's labels at N40 are compact and the 53 strip rings are single rows, but the T33 web-row rule joins web rows in z 100-112 m (11-44 % of the rings with 16-45 junction nodes at 0.031 m row spacing), which weakens skin+web / box there; the production read does not use it; it does not touch the shell field, the two-point rotations, the load projection or the static BEM. TOOL: tools/l5tw_t33_twist_diag.py reads any two fields (--pair, default n20 n30; sections 1-4 of the regenerated default-pair table identical to logs/l5_twoway/t33/table.md, diff 0 lines) and has a stage `trend`; build_structure split out of cmd_build (re-run on the N20 proxy: ring sets, labels and edges identical to T33's structure_n20); ruff clean. Jobs: facts 11782395 (dev, TIMEOUT 19 min, superseded), 11782509 (19 min 44 s); solve N20 11782516 (6 min 36 s), N30 11782518 (15 min 41 s), N40 11782590 (37 min 41 s, 19.7 GB, 0:0); reads by read_pair.sh / read_n40.sh (7 min 25 s). NOT SHOWN: any mesh beyond N40 (the amplitude could saturate); a clean chord-only refinement outboard of z 95 m; a TE-panel-only refinement (no mesher option); that the TE mode is physical (L16); the N40 proxy has no coupled N40 run to be closed against (it rests on the N20 / N30 closure); the coupled response to the twist (static BEM only); one revolution mean per coupled run. No pass band was invented or widened (S6 1 % / 0.2 pp as written); T6 still waits on T32 (T33 and T35 are read).
- L103 (2026-12-11, T36, worker; user S15 verbatim in S15; logs/l5_twoway/t36/{README.md, table.md, var_{n20,n30,n40}.json, var_<mesh>{c,d,f,a,k}.npz, inertia_n40.json, pair_*/, preserve_t35/, read_pair.sh, *.out}; tools/l5tw_t36_te_mode.py, tools/l5tw_t35_static_proxy.py (build_case split out of cmd_solve, --out-dir), tools/l5tw_t33_twist_diag.py (fields c d f a k), scripts/slurm/l5_t36_run.sbatch; no change under src/ or crates/, no commit, no production change). METHOD: the T35 static proxy (production operator, centrifugal load, common strip loads) on N20 / N30 / N40 with one variant per hypothesis; control: the recomputed `s` equals the T35 proxy to 1.2e-09 / 4.2e-09 / 9.2e-09 m, the refactored T35 `solve` reproduces proxy_n20{o,s} to 2e-13. H1 LOAD INTRODUCTION: the production min-norm projection puts on the TE region (behind the trailing web: 55-58 % of the chord, 50-59 % of the strip nodes; the webs carry nothing, only outer-shell nodes are coupled) a force share 0.360 / 0.315 / 0.326 / 0.318 (N20), 0.374 / 0.348 / 0.349 / 0.344 (N30), 0.377 / 0.351 / 0.354 / 0.346 (N40) at r/R 0.783 / 0.803 / 0.822 / 0.842, against 0.230 / 0.224 / 0.219 / 0.212 for a flat-plate thin-airfoil loading (idealisation): 1.4-1.7x; TE moment share -0.23 to -0.59 (the couple is carried by nose +0.83 to +1.06 and caps +0.37 to +0.56). Variant c = the same strip force and moment (conservative to 1.9e-15 / 1.0e-14) redistributed over the cap nodes only: TE residual at 0.822 141.8 / 150.8 / 181.0 -> 9.3 / 10.3 / 12.8 mm, chord line at z 95 m +0.003 / +0.427 / +0.817 -> -1.703 / -1.707 / -1.645 deg; share of each step of s that vanishes in c: residual 89 % (N20-N30) and 92 % (N30-N40), chord line 101 / 84 %, production twist 0.8 R 81 / 70 %, 0.95 R 87 / 96 %, BEM thrust delta -192 / 62 %. In c: production twist 0.6 / 0.8 / 0.95 R -0.3569 / -1.7321 / -3.0754 (N20), -0.3582 / -1.7093 / -3.0737 (N30), -0.3603 / -1.7304 / -3.0762 (N40) deg (bands 0.4 / 1.3 / 0.05 % and 0.6 / 1.2 / 0.07 %); the panel's local response in the production twist = s - c = -0.43 / -0.33 / -0.38 deg at 0.8 R (16-20 %), -1.24 / -1.23 / -1.28 at 0.95 R (28-29 %), box 0.8 R only 4 %; static BEM flexible-minus-rigid thrust / power c -7.447 / -0.916, -7.550 / -0.978, -7.605 / -1.004 vs s -10.274 / -2.829, -10.309 / -2.861, -10.457 / -2.957 (2.8 / 1.9 pp). c is a bound (TE share 0 vs 0.33 production, ~0.22 thin airfoil), not a fix. Variant d (area-weighted, mesh-independent traction; N20 / N30 only): residual 149.3 / 157.6 mm (+5.6 % vs +6.3 % of s), chord line z 95 m +0.511 / +0.680, BEM -10.194 / -10.400: the node-count weighting of the rule is RULED OUT as the driver of the growth (the TE force share grows +7 % N20-N30 but +1.4 % N30-N40 while the residual grows +20 %). Verdict H1: explains the existence and ~93 % of the amplitude of the mode, not shown to cause its growth. H2 OPERATOR: negative pivots of K_eff 0 / 0 / 1 and of K 0 / 0 / 0 (N20 / N30 / N40); the N40 one lies in z 112.01-112.47 m (web free end, 112.2 m; bands below 110.6 m hold none; inertia_n40.json, job 11782700): not the TE-mode zone, shape and cause not extracted (T16 web floor). Smooth-patch compliance of the panel (1000 N on the TE nodes of strip 0.803) K only 1.9621 / 1.9469 / 1.9632e-5, K_eff 1.8251 / 1.8170 / 1.8373e-5 m/N: converged (-0.4 %, +1.1 %), K_G + K_SP STIFFEN it by 7-9 % (ratio 0.930 / 0.933 / 0.936; caps 0.911) on every mesh: no softening, no soft panel mode. Residual at 0.822 under aero alone: K only 66.3 / 68.2 / 73.3 mm (+2.8 / +7.5 %), K_eff 131.7 / 140.1 / 169.0 (+6.4 / +20.6 %): K_G + K_SP double it and the factor grows 1.99 / 2.05 / 2.31 (about half of the N20-N30 and 62 % of the N30-N40 log growth); centrifugal alone 10.1 / 10.6 / 12.0 (+5.3 / +12.5 %). Verdict H2: partly (amplification); why K_G + K_SP double the residual was not isolated. H3 PANEL MODEL: TE region z 94-96 m thickness min / median / max 1.01 / 4.89 / 36.7 (N20), 1.01 / 5.31 / 37.0 (N30), 1.00 / 4.80 / 36.9 mm (N40), foam in 56 / 57 / 48 %; the median falls 11.1 -> 4.7 mm over z 91.5-95.5 and the foam core ends at z 95.5 m: the mode zone is the thinning, sandwich-ending part of a 1-5 mm laminate over 55 % of the chord with gelcoat-only 1 mm elements at z 92-95.5; the field is mesh-consistent (N30 vs N40 median within 0.13 mm; the 1 mm elements reach z 95.5 on N40, 2.9 mm min on N20 / N30). Verdict: explains where / why soft, not the driver of the growth. H4 ANISOTROPY: TE elements N20 / N30 aspect median 1.03-1.20 (max 1.9-2.9) unchanged while the residual grows +6.3 %: ruled out for N20-N30; N40 z 88-94 1.11-1.18, z 94-96 1.41 (max 6.2), z 96-100 1.84-1.88 (max 6.0-6.2) (the row doubling of T35 above z 95 m): coincides with the +20 % at the transition strip (z 95.4 m), not separated from H2. NOT SHOWN: the single cause of the growth (needs a loaded panel, amplified by K_G + K_SP, absent for a smooth patch load; untested: the steps of the strip traction at the strip edges); d on N40; the N40 negative-eigenvalue mode shape; any independent reference of the panel; the fraction of TE elements below 2 mm; skin_reference offsets at the TE edge; one load set, linear static only. OPTIONS FOR THE USER (none decided, measured consequences in the README): (1) keep production and declare the panel footprint (0.33-0.43 deg at 0.8 R, 1.2-1.3 deg at 0.95 R of the production twist, 2.8 / 1.9 pp of the BEM thrust / power delta against the cap-loaded bound); (2) cap-only load introduction as a sensitivity (residual 15x smaller, twist inside the band at 0.6 / 0.95 R, 0.8 R 1.2-1.3 %, a different physical model); (3) area-weighted or another distribution rule (no effect on the mode; a Cp-based chordwise distribution unmeasured); (4) read the twist on the box (4 % between load introductions vs 20 % for the production read; 0.95 R outside at N30-N40); (5) a panel-model change (not measured); (6) inspect the N40 negative eigenvalue at the web end before using N40 in a coupled run. Jobs (all 0:0): variants N20 11782652 / 11782678 / 11782689, N30 11782662 / 11782693, N40 11782658 (39 min 29 s), inertia N40 11782700 (19 min 20 s), preserve 11782684; nothing is running. T6 still waits on T32.
- L104 (2026-12-11, T37, worker; user S15 and S10 verbatim in their entries; logs/l5_twoway/t37/{README.md, table.md, var_{n20,n30,n40}.json, var_<mesh><v>{,a,k}.npz, pair_*/, amp_*/, read_pair.sh, read_amp.sh, *.out}; tools/l5tw_t37_load_intro.py, tools/l5tw_t33_twist_diag.py (fields p q u v w with a / k), scripts/slurm/l5_t37_run.sbatch; no change under src/ or crates/, no commit, no production change). (1) PRODUCTION PATH (src/aeroelast/solvers/bem/force_projection.py): strip = every coupling node in the BEM span band (:843), centroid = unweighted node mean (:857); project() builds ONE resultant F_strip = Np dr n + Tp dr t (:1323-1332) and M_strip = Mp (cm about the AC) - ac_offset x F_strip (:1345-1352); with bem.wall_flow_realisation false (run_bem_fsi.py:207-213) every strip falls to ForceProjector._distribute (:1824-1825; log `distribute_fallbacks=53`): min sum|f_j|^2 s.t. sum f = F, sum d x f = M, f = A^T (A A^T)^-1 b (:1474-1543), i.e. f_j = l_F - d_j x l_M, one equal weight per node, no chordwise pressure, skin, area or thickness; the TE region (55-58 % of the chord, 50-59 % of the nodes) gets its node share minus the lever-arm part = 0.33-0.38 (T36). The min-norm choice is recorded (user L12 'Min-norm principal, wall-flow como banda', l5-one-way L69-L70, L11 'closest to how BeamDyn / AeroDyn introduce the load', docs/validation/gaps.yaml moment_realization_over_delivers); its chordwise consequence (per-node weighting, TE share, lever-arm couple) is discussed nowhere I searched: incidental. (2) VARIANTS (each keeps the production strip force and moment about the strip centroid, read back from the production field; 9 tip strips without two webs keep production): p flat plate dCp ~ sqrt((1-x)/x); q + camber term sqrt(x(1-x)) with weight from the strip polar cl, cm (cm_c/4 = -pi/4 A1, cl = 2 pi A0 + pi A1; law checked: integral = cl, cm_c/4 = -0.1000); element force dCp_avg/2 |A.F_hat| F_hat (equal split between the skins, projected area, Tp rides F_hat), dCp_avg = exact element mean by antiderivative (leading-edge singularity integrated), quarter to each corner, area-weighted minimum-norm correction for the rest (median correction of the strip moment p 0.65-0.68, q 0.14-0.15, u / v 0.017; force 0.1-0.4 %; deviation left <= 3e-14); u / v = production / q with the strip line loads linearly interpolated between strip centres; w = T36 d on every mesh (control vs T36 1.8e-13 m). (3) RESULTS N20 | N30 | N40: TE force share behind the trailing web, law alone (analytic): flat 0.22-0.23, cambered 0.350-0.365; production 0.315-0.374; after correction p 0.327-0.344, q 0.326-0.351. TE residual r/R 0.822 [mm] s 141.8 | 150.8 | 181.0, p 163.5 | 173.5 | 194.9, q 156.0 | 165.7 | 185.4, u 141.5 | 150.5 | 180.7, v 155.8 | 165.5 | 185.2, w 149.3 | 157.6 | 176.1 (c bound 9.3 | 10.3 | 12.8): steps +5.3-6.0 % and +10.5-16.7 %, all OUT of 1 %, growing; chord line z 95 m s +0.003 | +0.427 | +0.817, q +0.730 | +0.940 | +1.081, w +0.511 | +0.680 | +0.790 (steps OUT, contracting). Production twist 0.8 R s -2.162 | -2.040 | -2.110, q -2.203 | -2.095 | -2.161, p -2.414 | -2.350 | -2.391, w -2.153 | -2.053 | -2.115 (steps +5.2 to +6.0 % and -3.0 to -3.3 % for s / q / w, all OUT, contracting); 0.95 R q / v / p / w OUT N20-N30 (-1.7 to -1.9 %) and inside N30-N40 (-0.5 to -0.85 %), s / u inside then -1.36 % OUT; 0.6 R inside all; tip strip 0.98 R -16 to -18 % then -2.7 to -3.6 % OUT (the tip strips keep production loads: geometry); box twist 0.8 R inside all (<= 0.89 %), 0.95 R OUT all (-1.0 to -1.4 %, -4.0 to -4.7 %; c -10.5 % at N40); TE seam flap inside all. BEM delta thrust q -10.354 | -10.547 | -10.678 (steps -0.193, -0.131, inside 0.2 pp, contracting), s -10.274 | -10.309 | -10.457 (-0.035, -0.148), p -0.257 OUT, w -0.205 OUT; power q -0.142, -0.085 inside. SPANWISE INTERPOLATION (u, v): identical to s, q to 4 digits in every quantity: the strip-edge steps do not drive the panel response. (4) OPERATOR: TE residual under the aero load alone, K_eff / K only: p 153 / 78, 163 / 80, 183 / 82 = 1.97 / 2.04 / 2.24 (q 1.98 / 2.07 / 2.28, u 1.99 / 2.05 / 2.30, w 1.97 / 2.05 / 2.27); K only converges for the pressure laws (steps <= 2.6 %, q +2.0 / +1.2 %, w +1.6 / +1.1 %), K_eff does not: the non-convergence sits in K + K_G + K_SP, not in the law; K_G vs K_SP not split. (5) REFERENCES in the Log, no verdict: OpenFAST + SONATA twist 0.6 / 0.8 / 0.95 R -0.909 / -2.409 / -3.672 deg (L65); coupled N20 production read -0.387 / -2.182 / -4.312 (L65), N20 / N30 own-ring reads -0.3791 / -2.1451 / -4.2712 and -0.3808 / -2.0290 / -4.2599; static proxy q N30 -0.399 / -2.095 / -4.364, s -0.378 / -2.040 / -4.300. These are static numbers on frozen loads (the N30 run strips); a coupled rerun with the variant load introduction (a src option, none added) per mesh, or a static fixed-point loop (twist -> BEM -> projection -> solve, not built), is what would show where the coupled loop settles (the twist carries 96 % of the power delta, T27). (6) VERDICT: no physically meaningful load introduction gives a mesh-converged TE residual, chord line or production twist at 0.8 R / tip under S6; inside for all: production twist 0.6 R, box twist 0.8 R, seam flap; q is the best for the BEM delta; T36's 'production overloads the panel' is corrected (it was against a flat plate). N40 NEGATIVE EIGENVALUE (K_eff 1 negative pivot at N40 in every solve here, z 112.01-112.47 m): whether it changes an N40 number is NOT separated; the K_eff / K amplification of the TE residual jumps at N40 while K only does not; the box twist 0.95 R (1.2 m from it) steps -4.4 % at N40 (-10.5 % for c) against ~-1 %: treat box 0.95 R, strips r/R >= 0.94 and the N40 amplification factor as possibly affected; the TE residual and chord line (z 93-96 m) are 16-19 m away. NOT SHOWN: K_G vs K_SP split; the cause of the N40 jump; coupled numbers; a real Cp (CFD / panel code); more than one load set. OPTIONS (none decided, consequences in the README): keep production (L12) and declare; adopt the cambered law q (src option + coupled reruns); read the twist on the box; split the operator and trace the N40 direction (next diagnostic); declare the TE residual / chord line as not converged quantities. Jobs (0:0): N20 11782740, N30 11782738, N40 11782737 (46 min 55 s); nothing is running.
- L105 (2026-12-11, parent, user S17 verbatim: "solo quiero saber si el modelo de fluido explica la diferencia, haz todas las mediciones pertinentes. porque luego voy a usar un modelo ALM de fluido que deberi disminuir esa diferencia. pero para eso necesito definir si la diferencia la explica el modelo de fluido"). Recorded as said; this entry adds no requirement, tolerance or decision to S17. Consequence for the task list only: T38 (S17 S12-S14) is the fluid-model measurement, assigned to another agent (tools/l5tw_t38_fluid_term.py, scripts/slurm/l5_t38_run.sbatch, logs/l5_twoway/t38/); at 2026-12-11 22:45 the queue shows t38_flex_w4 11782771 running on sequana_cpu and t38_ed_w6 11782775, t38_flex_w4_g 11782772, t38_rigid_w4 11782778, t38_ed_w8 11782782 pending on sequana_cpu_bigmem. Nothing of T38 is read or claimed here; its result is not known to this entry.
- L106 (2026-12-11, T32, bookkeeping from logs/l5_twoway/t32/{zhou.md, zhou.json, report.md, read_t32_read-11782722.out}; numbers copied from the products, not recomputed). Run 11782182 (the T26 Zhou-configuration flexible run with gravity ON, case of L100) COMPLETED 4:42:10; read 11782722 COMPLETED 3 min 16 s. GRAVITY ON - OFF (11781410), last-revolution means: thrust -0.0013 MN (2.2721 vs 2.2734), power -0.0150 MW (15.5773 vs 15.5923), flex-minus-rigid thrust / power -0.0516 / -0.0916 pp (-10.7030 / -4.9916 % vs -10.6513 / -4.9000 %), tip flap by the axis read -0.0141 m (13.9252 vs 13.9393), tip edge by the axis read +0.0115 m (-1.4138 vs -1.4253), tip torsion of the production tip strip -0.0008 deg (-3.7663 vs -3.7655): all <= 0.1 pp / 0.015 MW / 0.014 m. Against Zhou: tip edge +15.89 % (OFF +16.83 %, RED), tip flap +0.47 % (PASS), production tip torsion +4.62 % (PASS), rigid-slab torsion -8.91 % (RED), power +5.54 % (RED), flex-minus-rigid thrust / power gaps +2.341 / +3.388 pp (OFF +2.392 / +3.480). 1P FLUCTUATION of the last revolution (ON; OFF is flat to <= 1e-3): tip flap amplitude A_1P 0.637 m (pk-pk 1.273), tip edge 1.293 m (pk-pk 2.585), tip axial 0.036 m, thrust 0.048 MN (pk-pk 0.095), power 0.802 MW (pk-pk 1.605), tip torsion 0.505 deg (pk-pk 1.010); A_2P <= 0.017 (power MW). NOT SHOWN: Zhou's amplitudes (only in his figures, not read; the text of L98 states none); whether the thrust / power 1P of the modelled blade is what Zhou's rotor sum would show (one blade of three; the rotor sum was not checked); no test covers gravity in the rotating solver (L100: gravity_to_rotating has none, only the force vector and a 1-DOF step response); the omitted K_G modulation by gravity; S6 (N20 only); Zhou's blade mass, gravity vector and starting azimuth are not stated; the snapshot-phase caveat of the axis reads (the four snapshots are 1.5832 rad apart in azimuth, 0.0124 rad off a quarter revolution, so the 1P part cancels only to that order). The T26 open gaps (+2.392 / +3.480 pp) are not attributed by gravity.
- L107 (2026-12-11, T34, bookkeeping from logs/l5_twoway/t34/{README.md, table.md}; numbers copied from the products). HEAD fdf6a682d1b4232f833c147c80de6a4ab688bd29, `.so` md5 8d1ae33ad5c32e2b6310420b5b270fb6 (the T22 frozen one 204e5b01), run 11782193 (submitted to bigmem, moved to sequana_cpu; same case as 11780239, solid.yaml differs by one comment line) COMPLETED 5:27:23, read 11782785. Against 11780239 under the criterion fixed in compare.py BEFORE the run (IDENTICAL |d| <= 1e-4 / 0.01 pp): 16 of 16 quantities IDENTICAL, 0 SCATTER, 0 DIFFERENT, no S5 verdict changes (power +15.397796 -> +15.397808 MW, d +8.1e-05 %; thrust +2.2361463 -> +2.2361471 MN, +3.6e-05 %; flex-minus-rigid power -2.7347154 -> -2.7346368 %, +7.9e-05 pp). NOT bit-identical per window: bit-identical windows of 6000 per bem_report column 565 (Tip Disp Y), 391 (Tip Disp X), 316 (Thrust), 130 (Torque), 176 (Power); first differing window 14-20; max abs rel 2.3e-05 to 5.8e-05; the differences stay below the pre-set limit and do not grow (windows 5001-6000: <= 4.5e-05). Cause of the non-identity NOT separated: a different build of the .so (HEAD-built vs the T20 develop build) AND a different placement (sacct: 11782193 ran in sequana_cpu on two nodes, NodeList sdumont[6045,6273], 8 tasks; the reference 11780239 on the single node sdumont6279); the separating experiment is the same case with the frozen snapshot on one node, or the HEAD build on the reference's node. FULL SUITE at the same commit: attempt 1 (11782196, 4 tasks, 4 h) TIMEOUT at 75.1 % of 2369 tests with 9 F not classified (the list is in the t34 README: #102 test_runner_gmsh_blade_dispatch_is_unchanged is known-red; #748 tests/test_bd_static_reference.py::test_build_preserves_geometry_and_matrices; #1540-1542 tests/validation/bem/test_force_projection_load_frame.py; the rest in the README, not classified against the registry because the run did not finish); attempt 2 = 11782724 (16 tasks, 125 GB, 8 h) was RUNNING at this entry (1 h 10 min), not read. NOT SHOWN: the suite result at fdf6a682 (counts, failures outside scripts/known-red-full.txt); whether the non-identity comes from the build or from the multi-node placement; S6 and the other meshes (N20 only); a --record was not made.
- L108 (2026-12-11, parent correction in the wake of L103, a new entry: L103 is not rewritten). T37 (L104) measured the TE share that a cambered thin-airfoil law with the strip's own polar cm (-0.098 / -0.099) puts behind the trailing web: 0.350-0.365 (flat plate 0.22-0.23), against production 0.315-0.374 (after the correction of the law: p 0.327-0.344, q 0.326-0.351). So the statement of L103 / T36 that the production projection puts 1.4-1.7 x what a pressure law would put on the TE panel, and that the mode is therefore a load-introduction artefact, held only against the FLAT PLATE, which ignores the pitching moment (it needs 68 % of the strip moment as correction); against the cambered law the production share is 0.01-0.04 lower to equal. What of L103 stands: the cap-only variant removes the mode (a bound, not a load); the growth is not the node-count weighting (area-weighted: same +5.6 %); the smooth-load compliance of the panel is converged; K_G + K_SP amplify the residual (T37: x1.97 / 2.04 / 2.24); the N40 negative pivot at the web end. NOT SHOWN here: anything new; this entry only changes how L103's H1 is read.
- L109 (2026-12-12, T39, worker; logs/l5_twoway/t39/{README.md, table.md, fields_<mesh>.json, buckling_<mesh>.json, var_<mesh>{g,r}.npz, yaml.json, pair_*/, read_pair.sh, *.out}; tools/l5tw_t39_prestress.py, tools/l5tw_t33_twist_diag.py (fields g r), scripts/slurm/l5_t39_run.sbatch; no change under src/ or crates/, no commit, no production change; numbers from table.md). (1) OPERATOR SPLIT (aero load of s alone, TE residual r/R 0.822 [mm] K / K+K_G / K+K_SP / K+K_G+K_SP): N20 66.3 / 131.8 / 66.2 / 131.7, N30 68.2 / 140.2 / 68.1 / 140.1, N40 73.3 / 169.1 / 73.3 / 169.0: K_G alone x1.99 / 2.06 / 2.31, K_SP x1.00; chord line z 95 m K -0.938 / K+K_G +0.230 (N20), -0.590 / +0.640 (N30), -0.366 / +1.021 (N40); K_G moves the global twist by +0.35 to +0.37 deg (production 0.8 R) and +0.43 deg (box 0.8 R) identically on every mesh; negative pivots K / K+K_G / K+K_SP 0 / 0 / 0, 0 / 0 / 0, 0 / 1 / 0 (the N40 pivot is K_G's); controls: K here vs T36 k 1.6e-13 to 1.8e-13 m, K_SP = K_eff - K - K_G has nothing outside the translational node blocks (1e-7 to 4e-7 relative). (2) PRESTRESS of the production K_G (the K u = f_cf solve, compute_prestress_field resultant / h in Pa, rotated to span / chord; z 92-96 m, N20 / N40): TE panel (h 5.4 mm) sigma_ss +0.62 / +0.62 MPa, sigma_cc median -0.006 / -0.005 (60 % of the elements negative, minimum -0.72 / -1.02 MPa), sigma_sc +0.377 / +0.368; caps sigma_ss +1.14 (N_ss +36 kN/m); nose sigma_sc -0.45; webs sigma_sc -0.38, sigma_cc -0.055: tension plus shear, essentially no chordwise compression; medians the same on N20 / N40. UNITS / SIGN: K_G rebuilt from these stresses equals the production K_G to 2.8e-10 / 1.3e-9 / 8.9e-9 (max abs diff / max abs); the section force against the centrifugal pull of the mass outboard of the cut: 0.956 / 1.011 / 1.008 / 1.013 / 1.004 (N20 z 91 / 92 / 95 / 97 / 99), 0.983 / 0.987 / 0.976 / 0.978 (N30 z 89 / 92 / 97 / 99), 1.005 / 1.012 (N40 z 90 / 99), but NOT in z 89-95 where the estimator fluctuates (N20 1.73 / 1.74 / 1.21 / 1.71 at z 89 / 90 / 93 / 94, N30 0.53 / 1.54 / 0.50 / 0.50 / 0.57 at z 90 / 91 / 93 / 94 / 95, N40 1.19 at z 95): the caps carry more than the whole pull and the other regions give it back (half of the cap elements in compression): read as an estimator limit, not separated from a recovery error. Shear and chordwise prestress: no independent check. (3) LINEAR BUCKLING (K + K_SP + lambda K_G) phi = 0, K + K_SP positive definite on every mesh: TE nodes of z 88-100 lambda_cr 1.545 / 1.490 / 1.415 (N20 / N30 / N40; second mode 1.957 / 1.825 / 1.697), z 88-100 all nodes 1.538 / 1.484 / 1.410; mode at z 95.3-95.4 m (the end of the yaml's TE foam core), energy-weighted position 0.33-0.34 from the edge to the trailing web, 3-4 % within 0.1 of the edge (not the 1 mm edge strip); 1/(1 - 1/lambda_cr) 2.83 / 3.04 / 3.41 against the measured K_eff/K factor 1.99 / 2.05 / 2.30 (relative to N20 1.00 / 1.07 / 1.20 against 1.00 / 1.03 / 1.16): the growth with the mesh is reproduced, the size is not. GLOBAL: lambda_cr 1.310 / 1.227 / 0.598 at z 113.1 / 112.2 / 112.2 m (web free end, energy beyond 110 m 99.8-100 %): at N40 lambda < 1 = the negative pivot of K + K_G (T16 chose the 1 mm web floor on N20 / N30). (4) YAML read directly (tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml): TE foam filler 8.76 / 7.42 / 6.07 / 5.40 / 3.37 / 1.14 / 0.02 / 0 mm at z 88 / 90 / 92 / 93 / 94 / 95 / 95.5 / 96 and the TE glass_uni reinforcement 2.25 -> 0 over the same z: the core ends at z 95.5 m IN THE YAML (blade-definition fact); laminate behind web1 min / median [mm] 3.25 / 13.76 (z 88), 1.25 / 10.40 (93), 1.04 / 5.98 (95), 1.00 / 4.72 (96); the 1.0-1.25 mm TE-edge strip (arcs 0-0.01 and 0.99-1: gelcoat + a sliver of glass_uni, gelcoat alone from z 95.5) is in the yaml, 3.8 % of the TE arcs; the mesh has it in z 92-95.5 (min 1.0-1.5 mm) and fills it from z ~95.5-96 (te_coating_fill; N40 keeps 1.00 mm to z 95.6); web_min_thickness acts on webs only; the mesh median follows the yaml within 2 % at z 88-90 and 96 and is 9-15 % thinner at z 93-95 (cause not separated). (5) VERDICT: yes, the non-converging TE response is that of a thin, centrifugally prestressed panel at 65-71 % of its linear buckling load (K_G is the amplifier, K_SP none), amplified by 1/(1 - 1/lambda_cr) with lambda_cr falling as the rows resolve the mode (steps -3.6 %, -5.0 %, not contracting: the converged value is unknown); its cause (thin laminate, core end at 95.5 m, tension + shear prestress) is the yaml's and the model's equilibrium, so physical for this blade definition; what could be ours: the mesh dependence of lambda_cr, the K_G recovery in z 89-95 m (above), the linear K_G / linear buckling without the nonlinear pre-buckling response (L16: ~105 deg rotation of the thin TE panels at N8 rated), the 9-15 % thickness difference. For the twist: the production (skin-ring) read contains the panel; the box read does not (T35 / T37); K_G shifts the global twist by +0.35 to +0.43 deg on every mesh. NOT SHOWN: converged lambda_cr (no N50); whether the z 89-95 section-force mismatch is the estimator or the recovery and its effect on lambda_cr; the shear / chordwise prestress against an independent estimate and why the panel is sheared; nonlinear pre-buckling; the N40 mode shape across the panel; the real blade's TE (the yaml is the only blade input); coupled numbers. OPTIONS (none decided, consequences in the README): declare the skin-ring twist and the TE residual as the response of a panel at 65-71 % of its buckling load; report lambda_cr and its trend as a validity number of the L5 operator (N40: the web end is already unstable); test web floor / TE stiffening / fill rule with lambda_cr as the gauge (model or yaml changes, not measured); check the K_G recovery in the irregular zone; keep the box read. Jobs (0:0 unless noted): fields N20 11782796, N30 11782813 (11782804 TIMEOUT dev), N40 11782794 (47 min 23 s); buckling N40 11782797 (28 min 35 s), N30 11782814; N20 buckling on the login node (the dev job 11782791 and the N40 job 11782793 failed / were cancelled on a bug of the hand estimate, fixed); nothing of T39 is running.
- L110 (2026-12-12, T40, worker; logs/l5_twoway/t40/{README.md, table.md, ccx_<mesh>.json, ccx_n30_nev20.json, closure_n40.json, plate.json, webend_*.json, yamlweb.json, modes/, cases/, *.out}; tools/l5tw_t40_arbiter.py, tools/l5tw_t39_prestress.py (cut_force, layup_at, buckling_sets, te_node_set, local_resultant factored out of the T39 stages), scripts/slurm/l5_t40_run.sbatch; no change under src/ or crates/, no commit, no production change; numbers from table.md and the README). (1) SECTION FORCE, closes L109 (2): the T39 estimator (sum of N_ss A / 0.5 m over the elements whose centroid is within 0.25 m of the cut) divides by the slab width, not by the spanwise extent the selected elements cover, and the mesh rows are not planar; the cut-force estimator (each element the plane meets contributes segment length x span . N nu) gives section force / centrifugal pull 1.0086 / 1.0090 / 1.0096 / 0.9954 / 0.9980 / 1.0096 / 0.9900 / 0.9760 / 0.9753 on N20 (z 89 / 90 / 91 / 92 / 93 / 94 / 95 / 97 / 99; the slab estimator gave 1.727 / 1.740 / 0.956 / 1.011 / 1.210 / 1.711 / 1.008 / 1.013 / 1.004), 0.985-1.010 on N30 (slab 0.50-1.54), 0.994-1.010 on N40 (slab 1.00-1.33), and the same with CalculiX's stresses (N20 0.9752-1.0096, N30 0.9847-1.0103): the statement 'the caps carry more than the whole pull and the other regions give it back' is withdrawn, z 89-95 m is a normal load path and the recovery is not the problem there. (2) CALCULIX S8R on the same mesh (write_ccx_mesh quadratic, plane-stress law as T10, ccx 2.20 ccx_i8_pardiso, *STATIC + *DLOAD CENTRIF 7.56 rpm about +y through (0, 0, -3.97), root clamped, then *BUCKLE with the same CENTRIF, linear, no spin softening; ours K only on the same sets). PRESTRESS element by element (z 88-100 m, 12 bin x region cells, 764-1703 elements per te cell): N_ss correlation >= 0.9995 (N20) / 0.9999 (N30), medians within 2.6 % except N20 z 92-96 le (+1.31 ours / +1.54 ccx kN/m); N_sc correlation >= 0.991 / 0.998, medians within 8 % / 5 % (worst z 92-96 cap +2.19 / +2.37); N_cc 100x smaller, correlation 0.89-1.00; TE panel z 92-96 N20 N_ss +2.44 / +2.44, N_sc +2.12 / +2.12 kN/m: tension + shear confirmed by an independent code. BUCKLING N20, ccx / ours: TE mode 1.337 (largest node z 95.34, energy 1.00 in the TE nodes of the band, position 0.32 from the edge) / 1.545 (z 95.3-95.4, 0.33-0.34): -13.5 %, second TE mode 1.559 (z 95.0) / 1.957: -20 %; lowest beyond 110 m 1.059 (largest node z 112.24) / 1.310 (z 113.1): -19 %, then 1.167, 1.194 / 1.347, 1.532. The panel is at 1 / 1.337 = 75 % of its linear buckling load (T39: 65-71 %), amplification 3.97 against 2.83 on the same mesh; ours falls with refinement 1.545 / 1.490 / 1.415 (N20 / N30 / N40) toward that; the S8R quadratic field on N20 already lies under our N40. N30 ccx buckling UNUSABLE: 20 factors 0.9994-1.0010 with scattered mode places (a cluster at the load factor of the applied state; no ccx warning, cause not found; re-run with 6 modes 11782943, kept result of the 20-mode run in ccx_n30_nev20.json); ccx N40 not run (N30: 1238 s of ccx, 6.9 GB .frd on 16 CPUs; N40 ~4x). Limits of the comparison: S8R / S6 quadratic per-ply against MITC4 bilinear with the section A55 transverse shear (rotating-local-tip-modes L16 / T7 iii); ccx section offsets not compared beyond the writer's defaults; the 13-22 % is not split between element order and K_G / shear input. T10 / T22 caveat (L22: ccx linear rotating twist disagrees with ours): it concerns the solved rotating response (no spin softening in ccx), not the prestress or the buckling; K_SP is x1.00 on the TE residual (L109) and leaves the TE lambda at 1.545 on N20, so it does not touch this. (3) K_G CLOSED FORM (none in tests/: test_plate_buckling_analytic.py and rotating-local-tip-modes L16 are uniaxial compression; script, not a test): SS square steel plate 1 m, h 10 mm, tau 1 MPa through assemble_geometric_stiffness, reference an independent Galerkin double-sine series (16 / 24 / 32 terms agree to 5 digits): shear only lambda 176.98 (k_s 9.325), MITC4 8 / 16 / 32 elements +14.27 / +3.20 / +0.67 %; tension 1 x tau + shear 540.93, +44.87 / +8.59 / +1.81 %; tension 4 x tau + shear 6403.4, +6134 / +58.0 / +9.88 %; positive (stiff side), order 2.2-2.5 between 16 and 32: no coupling fault between sigma_xx and tau terms on a flat isotropic plate; the TE panel's 1.7 : 1 tension : shear lies between the 1 : 1 and 4 : 1 rows. (4) WEB FREE END: yaml web laminate 19.60 / 10.79 / 1.98 / 0.00 mm at z 110 / 111 / 112 / 112.4 (z 112: foam 1.880 + 2 x 0.049 skins), beyond it the 3 mm skin (median 3.00 mm, 2.3 % of the arc below 2 mm, minimum 1.0 mm); the mesh web ends at z 112.254 and the 0.001 floor acts on the last ~0.05 m (linear interpolation of two yaml samples). Lowest K_eff modes of z >= 105 m: N20 floor 0.001 1.310 / 1.347 / 1.585 / 1.633 at z 113.1 / 112.5 / 114.0 / 113.5, web-node energy 0.00 (smooth skin modes, 47-86 nodes per wavelength across, none along); N40 floor 0.001 (1 negative pivot) 0.598 / 1.054 at z 112.23 / 112.21 with web energy 1.00 and 1.189 / 1.216 skin modes (web mode 1: 18 edges above 5 % of the peak, no sign change = one lobe a few elements wide, not a 2-node checkerboard); N40 floor 0.005 (0 pivots) 1.196 / 1.223 / 1.398 / 1.427, all skin: the T39 label 'web free end' for N20 / N30 (1.31 / 1.23) was a skin mode beyond the web, for N40 it is right; the skin mode converges 1.310 / 1.227 / 1.189 (-6.3 %, -3.1 %) and does not depend on the floor (1.189 / 1.196); the web mode is absent from the lowest four at N20 (> 1.633), 0.598 at N40, gone with floor 0.005: no converged value, and the floor chosen on N20 / N30 (T16) decides whether N40's K + K_G is indefinite. (5) VERDICT: T39's TE-panel mode CONFIRMED (place, chord shape, prestress), its lambda_cr CORRECTED downward (1.337 ccx N20 against 1.545 ours; >= 75 % of the buckling load), converged value unknown; the z 89-95 m load path physical (the L109 mismatch was the estimator); K_G second order to the closed form for shear and tension + shear; the N40 web-end lambda < 1 is a mesh- and floor-dependent mode of the thinnest web. For the BEM input: the skin-ring read contains a real, amplified (>= 3) and unconverged TE-panel response; the box read does not (T35 / T37, +0.43 deg K_G shift at 0.8 R on every mesh). NOT SHOWN: converged lambda_cr (ccx N40 and ours N50 not run, ccx N30 buckling unusable); why ccx is 13-22 % below ours; nonlinear pre-buckling; a closed form on a curved, twisted, composite or skewed shell; whether ccx's first mode beyond 110 m is on the web; the twist effect of the 0.005 floor; the N30 web-end modes; coupled numbers. OPTIONS (none decided, consequences in the README): keep the skin-ring twist (physical, panel amplification >= 3, not converged, the 0.8 R band of T22 cannot close by refinement); get the converged lambda_cr first (ccx N30 6 modes 11782943; N50 ours not built; ccx N40 >= 2.5 h, ~13 GB); feed the box twist (mesh-independent K_G shift, departs from the production estimator, S16); settle the web floor on N40 before any further N40 use. STILL RUNNING when written: N40 floor 0.002 (11782863, webend_n40_floor0.002.json), ccx N30 with 6 modes (11782943). Jobs (0:0 unless noted): ccx N20 11782839 + reuse 11782867, ccx N30 11782864 (buckling unusable), closure N40 11782868, webend N20 11782860, N40 0.001 11782862, N40 0.005 11782853, wavelength patches 11782904 / 11782908 / 11782914; N40 webend jobs 11782842-44 and 11782851-52 cancelled on a bug in the wavelength metric, the first N20 webend 11782845 failed on the same bug.
- L111 (2026-12-12, T40 addendum to L110, a new entry: L110 is not rewritten; logs/l5_twoway/t40/{webend_n40_floor0.002.json, table.md, README.md}, SLURM 11782863 0:0 28 min). N40 floor 0.002: 0 negative pivots of K_eff, lowest global lambda 1.191 / 1.218 / 1.392 / 1.420 at z 112.99 / 112.52 / 113.84 / 113.46 (web-node energy 0.00 in all four, 3922-5198 edges above 5 % of the peak, one lobe): the web-end modes of floor 0.001 (0.598, 1.054) are no longer in the lowest four; with the skin mode at 1.189 / 1.191 / 1.196 for floor 0.001 / 0.002 / 0.005. So any floor >= 0.002 removes the N40 negative pivot (lowest global lambda ~1.19), floor 0.001 leaves it; where between 0.001 and 0.002 the web mode crosses 1 was not measured (two floors only), nor the static twist at floors 0.002 / 0.005. Still running: ccx N30 with 6 modes 11782943 (ccx_n30.json when done; the 20-mode run stays in ccx_n30_nev20.json).
- L112 (2026-12-12, T38, worker, PARTIAL: SLURM job 11782896 running, every OLAF row UNCONVERGED in wake length; S17 verbatim in S17 (L105); logs/l5_twoway/t38/{README.md, means.json, manifest.json, wake.md, table_{w1,w2,wz}.{md,json}, span_{w2,wz}.{md,json}, strips.json, zhou_strips.npz, zhou_fig10_11.json, proxy.json, proxy_job11782781.json, proxy_*.npz, ours_rigid.npz, *.out}; tools/l5tw_t38_fluid_term.py, scripts/slurm/l5_t38_run.sbatch; no change under src/ or crates/, no commit). QUESTION: how much of the gap ours (BEM + linear shell, Zhou configuration tilt 0 / precone 0, 10.59 m/s, 7.56 rpm, merged N20, gravity on, 11782182) minus Zhou et al. 2025 (LL-FVW + GEBT) is the fluid model. METHOD: OpenFAST v5.0.0 double precision, SONATA BeamDyn (T3) flexible and x1e3 rigid, AeroDyn BEM and OLAF (guideline of RunningOLAF.rst: DTfvw 6 deg, near wake only, free 1 D, RegDeterMethod 3, 0.6 / 0.6, eddy viscosity 1000; and Zhou's own: 720 panels = 12 rotations, 0.7 / 0.4), gravity on / off; BeamDyn does not run in OLAF tight coupling or at the FVW step, so the flexible OLAF is a fixed-geometry twin (mean shape of the loose coupled BEM run in the AeroDyn blade file of an ElastoDyn rigid blade, T31 recipe) plus coupled runs in progress. Chain: gap = gravity + structure (ours vs OpenFAST BEM, nonlinear BeamDyn) + coupling scheme (tight vs loose) + fixed geometry + FLUID + remainder. CONTROLS: double precision vs the T3 single-precision decks -0.006 % thrust, flap 15.0351 vs 15.0352 m; rpm 7.55 vs 7.56 delta +0.040 / -0.007 pp; pitch -6.07 % / -0.24 % per deg (thrust / power); our BEM vs AeroDyn BEM rigid +0.39 % / +0.29 %, spanwise <= 0.4 % Np Tp, 0.02 deg AoA, 0.0025 axial induction; ElastoDyn rigid = loose BeamDyn x1e3 rigid to 4e-5; tight vs loose coupling moves the OpenFAST BEM rigid +0.14 / +0.42 % and the delta 0.35 / 1.10 pp (mechanism not isolated); the twin reproduces its coupled run to 0.13 / 0.18 pp. RESULTS (pp of rigid; OLAF w2 = 2 D wake, guideline regularisation, not converged in wake length, drift -0.1 .. -0.3 % per revolution): flex-minus-rigid thrust gap +2.338 = gravity -0.051 + structure +2.468 + scheme +0.354 + fixed geometry +0.133 + FLUID +0.149 (w1 +0.280, wz -0.259) + remainder -0.715 (wz -0.308); power gap +3.388 = -0.091 + 1.061 + 1.097 + 0.184 + FLUID +2.231 (w1 +3.081, wz -0.075) + remainder -1.093 (w1 -1.943, wz +1.213). BEM twin delta -13.610 / -7.242, OLAF w2 -13.759 / -9.473, w1 -13.890 / -10.323, wz (Zhou's wake and regularisation, settled to 0.07 / 0.17 % per revolution) -13.351 / -7.167, Zhou -13.043 / -8.380. Rigid blade (ED, vs BEM 2.53823 MN / 16.4164 MW): OLAF 0.6 / 0.6 +5.3 / +14.4 % (1 D), +3.1 / +8.4 % (2 D), 4 D partial +2.5 / +6.7 % (124 of 175 s, drift -0.14 / -0.37 % per revolution); OLAF with Zhou's wake and regularisation (2.67 D) +0.54 / +0.40 % (settled to 0.12 / 0.31 % per revolution): 2.55182 MN / 16.4812 MW vs Zhou 2.53 / 16.11. The rigid gaps (ours +0.57 / +1.77 %) are not explained by a vortex wake; OLAF's rigid power depends by 14 % on wake length and core. SPANWISE (digitised Zhou Fig. 10 / 11: these are FLEXIBLE; the repository csv holds the ALM-GEBT circles, not his line; Fig. 12 is NREL-5MW so B(ii) cannot be measured; reading error +-0.04 / +-0.01 kN/m, +-0.1 deg, checked against the repository copy): his red-line loads integrate to 2.2207 MN / 14.096 MW in the chord frame (Table 6: 2.20 / 14.76) and 10.8 MW read as rotor-plane forces, which fixes the frame; mid-span his loads are closest to OpenFAST BEM + BeamDyn nl (Np +0.8 %, Tp +3.2 %), ours is +6.8 % / +20.8 % there because the shell twists less, not because of the fluid; tip band Tp: both BEMs +11.5 .. +15 %, OLAF +8.7 %. C: our shell under his chord-frame loads (static proxy, closure 3.5e-6, job 11782781): flap 13.433 (his 13.86, our shell 3.1 % stiffer), edge -1.306 (his -1.22; under our own strips -1.437: his loads remove 60 % of the +15.9 % gap, the shell keeps +7 %), twist set by our Mp (Mp = 0 gives +1.7 deg: not a measurement); official-deck BeamDyn blade in OpenFAST BEM (Zhou configuration): edge -1.285 (+5.3 % vs Zhou) against SONATA -1.520 (+24.6 %), flap 14.15 / 14.57, delta -12.84 / -5.56 vs -13.09 / -6.00: the blade data carry the edge. D: Chuang et al., J Mar Sci Eng 13(1):116, doi 10.3390/jmse13010116 (ALM eps 5 m + GEBT; tilt 6 / precone -4 per Table 3, gravity and pitch not stated, no rigid result; flexible 15.07 MW, 2441.5 kN, 14.10 / -1.2664 / -3.768; linear Euler-Bernoulli vs GEBT under the same ALM: power -6.98 %, thrust -12.73 %, flap 15.92 -> 14.10 m, edge -0.685 -> -1.2714 m; ALM own spread eps 2.5-6.25 m: power 13.49-15.20 MW, thrust 2297-2453 kN; Table 1 and Table 2 of the same nominal case differ 4.1 % in power): two GEBT codes with different fluid models differ 1.7 / 3.9 / 4.5 % on the tip, ours from Zhou +0.5 / +15.9 / +4.6 %. E: T30 / T31 restated (coned config): structure -0.884 / -0.871, nonlinearity +2.042 / +1.016, feedback -0.145 / -0.101, aero (BEM vs BEM) +0.606 / -0.051 pp; in the Zhou configuration ours minus OpenFAST BEM + BeamDyn nl is +2.47 / +1.06 pp. VERDICT: thrust delta NOT fluid (structure + nonlinearity carry it, BeamDyn nl in BEM already gives -13.09 vs -13.04); power delta NOT fluid with Zhou's own OLAF settings (-0.08 pp) and +2.2 .. +3.1 pp with the guideline regularisation: the term is set by the core regularisation, not by the BEM-vs-vortex class; rigid gaps NOT fluid; edge mostly blade data / structure; an ALM would be expected to move rigid / power by the few-percent scatter of vortex-type models and deflections by <= a few percent, not to remove the thrust-delta or edge gaps (no ALM result in this configuration exists). SECOND PASS (2026-12-12): no login-node runs (parent stopped the restart loops; STAGE=login removed from the sbatch); 11782771 (coupled flex_w4) cancelled at 67 of 175 s; rigid ED w4 finished: +1.99 % / +5.36 % over BEM (guideline 0.6 / 0.6, settled 0.03 / 0.08 % per revolution), the series 1 D / 2 D / 4 D = power +14.4 / +8.4 / +5.4 %: NOT converged in wake length, so every OLAF number above is UNCONVERGED (bracket). Proxy 11782893 (our shell under the OpenFAST twin loads, same operator): tip flap / edge / production twist BEM 13.488 / -1.3742 / -3.762; OLAF w1 13.981 / -1.4606 / -3.823, w2 13.738 / -1.4132 / -3.855, Zhou's settings 13.244 / -1.3356 / -3.903: BEM -> OLAF moves our edge by -0.086 / -0.039 / +0.039 m, <= 20 % of the 0.194 m edge gap. Job 11782896 (sequana_cpu, ntasks 11, 12 h, `STAGE=multi`, restart-aware): rigid_ed_w6, w8, w4z, w6z, w8z, twin_w4, twin_w4z, coupled flex_w1 / rigid_w1 / flex_w2 / rigid_w2 (expected 2-3 h for w4z / twins, 4-5 h w6, 7-9 h w8, coupled pairs 3-6 h). NOT SHOWN: coupled flexible OLAF at a converged wake length (only the 1 D / 2 D pairs continue, as controls of the twin), the coupled flexible blade with Zhou's wake settings, OLAF convergence in wake length, time step, gravity under OLAF, Zhou's blade data / pitch / averaging, the twist rows (Mp unpublished), the coupling-scheme mechanism, mesh band (N20 only). Jobs: 11782781 and 11782893 done (0:0); 11782896 running; commands in the README section 9.
- L113 (2026-12-12, T38, worker, PARTIAL: job 11782896 harvested, S17 answered per quantity with the rows that exist, 6 D / 8 D twins still running; S17 verbatim in S17 (L105); logs/l5_twoway/t38/{README.md section 11, converge.{md,json}, wake.md, table_{w1,w2,w4,w4z,wz}.{md,json}, table.{md,json}, means.json, manifest.json, proxy.json, proxy_of_twin_w4*.npz, zhou_strips.npz, strips.json}; tools/l5tw_t38_fluid_term.py (stage `converge`, twins w6 / w6z / w8 / w8z, control twins twinc_w1 / w2, `twin_field` for restarted / non-60 s runs); no change to scripts/slurm/l5_t38_run.sbatch, src/ or crates/, no commit; test-first exception: measurement / diagnostic task, no production change, `converge` was run on the existing products). HARVEST (job 11782896, sequana_cpu, ntasks 11, TIMEOUT at 12:00:15): COMPLETE rigid_ed_w6, w4z, w6z, w8z, twin_w4, twin_w4z (rc 0, reached TMax, drift of the last revolution <= 0.05 / 0.13 % per rev), coupled flex_w1 / rigid_w1 / flex_w2 / rigid_w2 (complete, controls of the twin only); TRUNCATED rigid_ed_w8 (300.41 of 318 s, last checkpoint 299.6 s): not a result, resubmitted; earlier flex_w4 (67.6 of 175 s), rigid_w4 (15 s), flex_w1z / rigid_w1z (43 of 68 s) are truncated and not read; coupled flex_w4 has no checkpoint. WAKE LENGTH (rigid ElastoDyn blade, OLAF over rigid_ed_bem 2.53823 MN / 16.4164 MW; thrust / power %): guideline 0.6 / 0.6: 1 D +5.26 / +14.38, 2 D +3.09 / +8.36, 4 D +1.99 / +5.36, 6 D +1.75 / +4.70, 8 D TRUNCATED; steps (pp) 2 D -2.17 / -6.03, 4 D -1.10 / -3.00, 6 D -0.25 / -0.66; Zhou 0.7 / 0.4: 1 D +3.70 / +8.97, 2 D +1.21 / +2.20, 2.67 D (his 720 panels) +0.54 / +0.40, 4 D -0.17 / -1.49, 6 D -0.58 / -2.56, 8 D -0.69 / -2.84; steps 2.67 D -0.68 / -1.81, 4 D -0.71 / -1.88, 6 D -0.41 / -1.08, 8 D -0.10 / -0.28. Both series fall monotonically and the steps shrink (ratio 0.22 and 0.26 on the last pair) but are not flat: NOT CONVERGED (no wake-length tolerance exists, none invented); at 6 D the two regularisation sets differ by 2.33 / 7.26 pp. Unconverged rows: every guideline row, every Zhou row below 8 D, every twin row (twins at 1 / 2 / 4 D guideline, 2.67 / 4 D Zhou only). OLAF w8z / w6z / w4z vs Zhou's rigid 2.53 / 16.11: -0.36 / -0.99, -0.26 / -0.71, +0.15 / +0.39 %; his own 2.67 D +0.86 / +2.30 %; ours (BEM) +0.57 / +1.77 %. TWIN FLUID TERM of the flex-minus-rigid delta (BEM - OLAF, pp; thrust / power; gap +2.338 / +3.388): guideline 1 / 2 / 4 D +0.280 / +3.081, +0.149 / +2.231, -0.046 / +1.463; Zhou's set 2.67 / 4 D -0.259 / -0.075, -0.480 / -0.853 (tables table_w4, table_w4z). NEW CONTROL: the fixed-geometry twin reproduces the coupled BEM run to 0.13 / 0.18 pp but the coupled OLAF run only to 0.95 / 0.76 pp (1 D), 1.02 / 0.80 pp (2 D); the twin built from the coupled OLAF run's own shape (twinc_w1) is further off (1.39 / 1.22 pp); coupled direct fluid term (BEM - OLAF) -0.533 / +2.507 (1 D), -0.741 / +1.613 (2 D); mechanism not isolated; the twin's FLUID terms carry about 1 pp. TIPS (our shell under the twin loads, BEM -> OLAF, job 11783547): flap +0.493 / +0.250 / +0.145 (guideline 1 / 2 / 4 D), -0.244 / -0.300 m (Zhou 2.67 / 4 D); edge -0.086 / -0.039 / -0.019, +0.039 / +0.049 m; production twist -0.061 / -0.093 / -0.107, -0.141 / -0.148 deg. S17 PER QUANTITY (gap = ours gravity on minus Zhou 2025; fluid = BEM -> OLAF, OpenFAST v5 on the same structure; every OLAF row is wake-unconverged): flex-minus-rigid thrust +2.338 pp: DOES NOT explain: twin +0.28 .. -0.48, coupled -0.53 / -0.74, largest 0.74 pp = 32 % with unstable sign, structure +2.468 pp. flex-minus-rigid power +3.388 pp: NOT DECIDED: twin +3.08 / +2.23 / +1.46 (91 / 66 / 43 %) guideline, -0.08 / -0.85 Zhou's set, coupled +2.51 / +1.61, series still falling ~0.8 pp per step, sign set by the regularisation, twin off by ~0.8 pp. rigid thrust / power +0.57 / +1.77 %: NOT DECIDED (this REPLACES the L112 verdict NO, which rested on the unconverged 2.67 D row): OLAF over BEM +1.75 / +4.70 % (guideline 6 D, wrong sign) vs -0.69 / -2.84 % (Zhou's set 8 D, would explain and overshoot the needed -0.57 / -1.77 %). flexible power +5.54 %: NOT DECIDED (rigid part and delta part both undecided). tip edge -0.194 m (+15.9 %): DOES NOT explain: fluid <= 0.049 m = 25 % (Zhou's set), wrong sign with the guideline; blade data (official-deck blade -1.285 vs SONATA -1.520 in OpenFAST BEM) and his loads on our shell (60 %) carry it. tip flap +0.065 m (+0.47 %): NOT DECIDED (nothing to explain; fluid moves it 0.14-0.49 m with either sign). tip twist -0.166 deg (-4.6 %): DOES NOT explain: all five rows move ours away from Zhou by 0.06-0.15 deg; his Mp is unpublished, so the gap is not attributable. S13 / S14 respected: no band for our delta, neither code taken as truth. JOBS (SLURM only, STAGE=multi, restart-aware, TMPDIR under $SCRATCH/tmp/l5_t38; the three first sent to sequana_cpu_bigmem, estimated start 2026-12-13 16:56, were moved to sequana_cpu and wait on AssocMaxJobsLimit): 11783541 rigid_ed_w8 finish (3 h), 11783542 twin_w6 (14 h), 11783543 twin_w8 (24 h), 11783544 twin_w6z (6 h), 11783545 twin_w8z (9 h), 11783546 twinc_w1 + twinc_w2 (ntasks 2, 4 h; twinc_w1 done), limits sized from the measured wall times of 11782896; 11783547 proxy (dev, done 12 min, 0:0). They decide: the guideline 8 D rigid point, the 6 D / 8 D FLUID terms of the power delta in both sets (the only open S17 rows besides the rigid ones), and whether the twin from the coupled shape closes (twinc_w2). Then `means`, `converge`, `table --wake w6 w6z w8 w8z`, `strips` + proxy for the 6 / 8 D tips. NOT submitted: a coupled flexible OLAF run at 4 D (no checkpoint in its deck, from scratch an estimated >= 30 h on one core, still wake-unconverged): needs the user's go-ahead. NOT SHOWN: a converged coupled flexible OLAF, the mechanism of the twin-vs-coupled difference under OLAF, time-step convergence, gravity under OLAF, LL-FVW of Zhou, his blade data / pitch / Mp, mesh band (N20 only), an ALM result.
- L114 (2026-12-12, T40 addendum to L110 / L111, a new entry: neither is rewritten; logs/l5_twoway/t40/{ccx_n30.json, table.md, README.md, t40_ccx_n30_nev6-11782943.out}; no change under src/ or crates/ or to tools/l5tw_t40_arbiter.py, no commit; numbers from ccx_n30.json, ccx_n30_nev20.json, t40.stdout of the run and sacct). JOB 11782943 (ccx N30, 6 modes): COMPLETED 0:31:39, 0:0, sequana_cpu, MaxRSS 74.1 GB. ccx N30 BUCKLING IS STILL UNUSABLE: the six factors are 0.9998814 / 0.9998836 / 0.9998939 / 0.9999532 / 1.0000480 / 1.0000790, all within 1.2e-4 of 1 (the 20-mode run, ccx_n30_nev20.json: 0.99937-1.00066, spread 1.3e-3); in all six modes the largest node is at z 112.24 m, the energy-weighted z 104.2-105.6 m, the energy in the TE nodes of the band 0.25-0.28 and beyond 110 m 0.30-0.44, so no mode is the TE panel and none is localised; ccx's own log prints sigma=1.000000,d[0]=0.999881, the first factor equals the shift to 1e-4, while the N20 run printed d[0]=1.058909 with the spectrum 1.059 / 1.167 / 1.194 / 1.337 / 1.363 / 1.393; no ccx warning in t40.stdout or in the job output. PRESTRESS of the same run is the same as the 20-mode run's to the printed digits (N_ss corr >= 0.9999, N_sc >= 0.9976, N_cc >= 0.937; cut-force closure 0.9847-1.0103 ccx, 0.9856-1.0104 ours), so the static step is fine and the failure is in the *BUCKLE step. Cause NOT identified: a cluster at the shift is compatible with a near-singular K + K_G of the applied state, a hypothesis not tested. SAME-MESH COMPARISON: N30 TE panel ours (K only) 1.490 on the TE nodes of the band (band 88-100 1.484, global 1.227), ccx NOT AVAILABLE; N20 unchanged, ccx 1.337 against ours 1.545 (-13.5 %), the only same-mesh ccx pair for the TE panel. The second S8R mesh was not obtained: converged lambda_cr still unknown; ccx N40 not run (~4x the N30 cost). table.md regenerated with tools/l5tw_t40_arbiter.py table (only the N30 ccx mode table changed, now 6 modes; it prints lambda to 3 decimals, so every factor shows 1.000, the 7-digit values are in the README). Verdict beyond the numbers: none; the options of L110 stand, except that 'ccx N30 6 modes gives a second mesh' did not materialise.
- L115 (2026-12-12, T34, bookkeeping; logs/l5_twoway/t34/{README.md, submit_suite3.sh, submit_suite3.log, suite_import_proof_attempt2.txt}; clone $SCRATCH/tmp/l5_t34/suite_tree detached at fdf6a682d1b4232f833c147c80de6a4ab688bd29, .so md5 8d1ae33ad5c32e2b6310420b5b270fb6, checked by the script before submitting; the main tree is at a later docs commit, not used; closes the 'attempt 2 running' of L107). ATTEMPT 2 (11782724, read): ExitCode 0:125, Elapsed 05:44:10, 2 nodes. THE SUITE FINISHED: pytest 26 failed, 2312 passed, 18 skipped, 12 xfailed, 8 warnings, 1 error in 20495.37s (5:41:35) = 2369 tests; check.sh classification 26 KNOWN-RED, 0 NEW-FAIL, 0 FIXED, 0 UNEXPECTED, 2 NEW-SKIP; the 26 include the 9 F that attempt 1 left unclassified (e.g. #102, #748); the 2 NEW-SKIP are missing artifacts (logs/check/of_bd/bp20_0/modes.json, logs/check/l3/t8/shell-parked.npz); the 1 ERROR is tests/validation/parity/test_blade_iea15mw_mesh_convergence.py::test_blade_modal_gap_converges_with_mesh at setup, 'CCX failed for blade_es0.18.inp (rc=-9)' (the es 0.177 deck of the 0.25 / 0.177 / 0.125 ladder); check.sh ended 'FAIL - 1 test(s) errored before running', so the gate is not green and that test has NO result at fdf6a682. DIAGNOSIS: sacct shows NNodes=2 (sdumont[6264-6265]); the .batch step, where the single pytest process runs, had AllocTRES cpu=4,mem=32000M on sdumont6264 (MaxRSS 25.9 GB), i.e. the 125 GB was split over two nodes and the process that needs the memory got the 4-task limit, as in the OOM runs 11775739 and 11777702. It is NOT worker count times per-test memory: check.sh runs one serial pytest, no -n, no xdist workers; the attempt-2 premise 'ntasks=16 gives 125 GB on one node' was wrong. The runs that finished or passed that test had one node: 11774325 (96000M, MaxRSS 92.7 GB, check[full]: OK) and 11776649 (125G, 91.2 GB). ATTEMPT 3 = 11783533: submitted 2026-12-12 13:22:03, started at once on sdumont6275, sequana_cpu, limit 08:00:00, AllocTRES cpu=16,mem=125G,node=1; command scripts/check_sbatch.sh full -- --ntasks=16 --nodes=1 --time=08:00:00, no --record, same clone, commit and .so, TMPDIR $SCRATCH/tmp as the script sets it. DEVIATION: --nodes=1 added to --ntasks=16, against the AGENTS 'ntasks only' rule, because without it attempt 2 was split over two nodes; a 16-CPU job on one node started immediately. suite_import_proof.txt is overwritten by attempt 3's probe, attempt 2's copy is suite_import_proof_attempt2.txt. STATE AT WRITE TIME (2026-12-12 13:52, sacct -j 11783533 -X -n -o State,Elapsed): RUNNING 00:30:07; not waited for, not read. NOT SHOWN: the result of attempt 3; the real peak of the es 0.177 ccx plus the pytest process in a full run (sampled MaxRSS 25.9 GB did not catch it; the only evidence that 125 GB on one node suffices is 11774325, so it is not shown for the es 0.125 deck in a full run); the result of test_blade_modal_gap_converges_with_mesh at fdf6a682; a --record was not made and scripts/known-red-*.txt are not touched.
- L116 (2026-12-13, T38, worker, MEASURED: the jobs left open by L113 are read, the wake-length series is complete to 8 D in both regularisation sets and S17 is answered per quantity; S17 verbatim in S17 (L105); logs/l5_twoway/t38/{README.md section 12, converge.{md,json}, wake.md, table_{w6,w6z,w8,w8z}.{md,json}, table.{md,json}, means.json, proxy.json, proxy_of_twin_{w6,w6z,w8,w8z}.npz, strips.json, zhou_strips.npz, t38_readp-11785178.out, t38_*-1178354[1-7].out}; scripts/slurm/l5_t38_read.sbatch (new); tools/l5tw_t38_fluid_term.py unchanged (re-run of the existing stages means / wake / table / strips / proxy / converge, no new behaviour, so no test-first cycle; no test file exists for it); no change under src/ or crates/, no commit). JOBS (sacct, all COMPLETED 0:0): 11783541 rigid_ed_w8 finish 00:26:33 (318.00 / 318 s), 11783542 twin_w6 02:54:14 (246.04 / 246), 11783543 twin_w8 04:34:33 (318.00 / 318), 11783544 twin_w6z 02:54:06 (246.04 / 246), 11783545 twin_w8z 04:38:40 (318.00 / 318), 11783546 twinc_w1 + twinc_w2 00:37:33 (68.12 / 68, 104.10 / 104), 11783547 proxy 00:12:16 (ended 2026-12-12 13:38, before the 6 D / 8 D twins: it did NOT contain them, as suspected); every run.log says terminated normally; drift of the last revolution <= 0.04 % per rev. The missing proxy was run with the read job 11785178 (sequana_cpu, ntasks 8, 00:16:04, 0:0: means, wake, tables, strips, proxy of 16 load sets, converge; one job because AssocMaxSubmitJobLimit blocked three chained submissions); the proxy closure is unchanged (stored mean flap 13.9392 m, edge -1.4253 m). WAKE SERIES (rigid blade, OLAF over BEM 2.53823 MN / 16.4164 MW; thrust / power %): guideline 0.6 / 0.6 at 1 / 2 / 4 / 6 / 8 D +5.259 / +14.382, +3.089 / +8.357, +1.993 / +5.361, +1.748 / +4.699, +1.618 / +4.344 (last step -0.130 / -0.355 pp; L113's truncated 8 D value was +1.635 / +4.388); Zhou 0.7 / 0.4 at 1 / 2 / 2.67 / 4 / 6 / 8 D +3.698 / +8.972, +1.212 / +2.203, +0.535 / +0.395, -0.172 / -1.486, -0.582 / -2.562, -0.686 / -2.838 (last step -0.104 / -0.276 pp). TWIN delta flexible-minus-rigid (pp of rigid; BEM twin -13.610 / -7.242; Zhou -13.0435 / -8.3799; gap +2.338 / +3.388) and FLUID term (BEM - OLAF): guideline 6 D -13.499 / -8.480, -0.111 / +1.238; 8 D -13.461 / -8.347, -0.149 / +1.105 (last step -0.039 / -0.133); Zhou's set 6 D -13.031 / -6.008, -0.579 / -1.234; 8 D -12.996 / -5.884, -0.614 / -1.358 (last step -0.035 / -0.124). CONVERGED? No tolerance exists and none was chosen; against the gaps the last wake step is 3.9 / 3.7 % of the delta power gap, 1.7 % of the delta thrust gap, 20 / 16 % of the rigid power gap, 23 / 18 % of the rigid thrust gap, so each series is flat to well inside its gap, but the guideline ratio of the last two rigid-power steps is 0.54 (0.22 before): not flat, a geometric tail (extrapolation, not measured) adds about 0.4 pp to the guideline rigid power; what is NOT converged is the regularisation: at 8 D the two sets differ by 2.30 / 7.18 pp of the rigid thrust / power (4.0 / 4.1 times the rigid gaps) and by 0.46 / 2.46 pp in the twin FLUID term (0.73 of the delta power gap). TWIN CONTROL (twinc, the twin built from the coupled OLAF run's own mean shape; twinc minus coupled, pp of rigid, thrust / power): 1 D -1.388 / -1.224, 2 D -1.311 / -1.112, against the BEM-run-shape twin -0.946 / -0.758 and -1.022 / -0.802: twinc does NOT bound the offset 'twin off the coupled run by ~0.8 pp', it is larger, with the same sign, so the offset is not the mean shape; mechanism not isolated; allowance used for the verdicts 1.39 pp; the twin's power FLUID term exceeds the coupled direct one by 0.57 / 0.62 pp (1 / 2 D), the thrust one has the other sign (+0.28 / +0.15 twin, -0.53 / -0.74 coupled); all coupled / twin 1-2 D runs drift -0.1 .. -0.3 % per revolution. TIPS (our shell under the twin loads, BEM -> OLAF, flap / edge / production twist): guideline 8 D +0.1138 m / -0.0128 m / -0.111 deg, Zhou's set 8 D -0.3440 m / +0.0573 m / -0.154 deg (6 -> 8 D steps <= 0.0105 m, 0.0020 m, 0.0014 deg); gaps ours - Zhou +0.065 m / -0.194 m / -0.166 deg. S17 PER QUANTITY (rule written in README 12.5, no tolerance: DOES = reaches the gap in the explaining direction in both sets, DOES NOT = the largest explaining term over both sets plus the 1.39 pp twin allowance (delta and flexible rows) stays below the gap or every row has the wrong direction, otherwise NOT DECIDED): flex-minus-rigid thrust +2.338 pp: DOES NOT (fluid -0.149 / -0.614, wrong direction; <= 59 % with the allowance); flex-minus-rigid power +3.388 pp: DOES NOT (+1.105 guideline = 33 %, -1.358 Zhou's set wrong direction; <= 74 % with the allowance; L113 said NOT DECIDED on the 4 D rows +1.46 / -0.85); rigid thrust +0.573 % / power +1.773 %: NOT DECIDED (guideline +1.618 / +4.344 % wrong sign, Zhou's set -0.686 / -2.838 % overshoots to 120 / 160 %; the regularisation sets the sign; the thrust gap is 0.09 deg of the unstated pitch at -6.07 % per deg); flexible power +5.537 %: DOES NOT (best +1.461 % = 26 %, guideline -3.200 % wrong direction); tip edge -0.194 m: DOES NOT (best +0.0573 m = 30 %); tip flap +0.065 m: NOT DECIDED (+0.114 / -0.344 m, 1.8 / 5.3 times the gap, nothing to explain at +0.47 %); tip twist -0.166 deg: DOES NOT (both sets move it away by 0.111 / 0.154 deg; his Mp unpublished, not attributable). Answer for the user: with OpenFAST v5 OLAF on the same structure the fluid model explains at most a third of the flex-minus-rigid power gap and none of the thrust-delta, edge and twist gaps; the rigid gaps and the tip flap are decided by the OLAF regularisation, not by BEM-vs-vortex; an ALM is therefore not expected to remove the delta gaps, but no ALM run exists to show it. S13 / S14 respected (no band for our delta, neither code taken as truth). NOT SHOWN: a coupled flexible OLAF at 4-8 D (the deck has no checkpoint, >= 30 h on one core, not submitted, needs the user's go-ahead) which would also resolve the twin offset; the mechanism of the twin-vs-coupled offset (blade motion / lag, glue step, blade-file orientation: untested); a regularisation family beyond the two sets (a scan of WingRegFactor / WakeRegFactor / RegDeterMethod on the rigid blade at 6-8 D would decide the rigid rows and the tip flap, 5.3 h per 6 D case on one core); OLAF time step (DTfvw 6 deg only), gravity under OLAF; Zhou's LL-FVW, blade data, pitch, averaging window and Mp; the coupling-scheme mechanism (0.35 / 1.10 pp); mesh band of the proxy (N20 only); an ALM result. Scratch: $SCRATCH/tmp/t38_before2, $SCRATCH/tmp/t38_submit.sh, $SCRATCH/tmp/l5_t38/job-11785178; OLAF checkpoints left in $SCRATCH/l5_twoway/t38/<case>/.
- L117 (2026-12-13, T34, bookkeeping; logs/l5_twoway/t34/{README.md, skips_rerun.out, modeshapes_rerun.out, suite_import_proof_skips_rerun.txt, suite_import_proof_modeshapes_rerun.txt}; clone $SCRATCH/tmp/l5_t34/suite_tree detached at fdf6a682d1b4232f833c147c80de6a4ab688bd29, .so md5 8d1ae33ad5c32e2b6310420b5b270fb6; closes the 'attempt 3 running, not read' of L115). ATTEMPT 3 (11783533, read): FAILED 1:0, Elapsed 05:05:27, 1 node sdumont6275, AllocTRES cpu=16,mem=125G,node=1, batch MaxRSS 92268800K (88 GiB). pytest 26 failed, 2304 passed, 27 skipped, 12 xfailed, 8 warnings in 18236.00s (5:03:55) = 2369 tests, no error. check.sh: 26 KNOWN-RED, 0 NEW-FAIL, 11 NEW-SKIP, 'FAIL - 11 test(s) skipped outside scripts/known-skip-full.txt'; ExitCode 1 is that gate line, not a test failure. The 26 failures are the same known-red set as attempt 2. test_blade_modal_gap_converges_with_mesh PASSED (by elimination: in no failed / error / skipped / known-red / known-skip list, no xfail marker, 26+2304+27+12 = 2369 and 2312-9+1 = 2304 against attempt 2; the quiet log has no per-test line; no ccx rc=-9). The 11 NEW-SKIP: (a) 9 new, tests/software/test_check_git_snapshot.py::test_mesh_size_from_snapshot_matches_the_git_run (skipif shutil.which('git') is None, :50) and the 8 tests of tests/software/test_check_sources_guard.py (pytestmark, same condition, :27): CAUSE the run environment, not the code: the pytest process on sdumont6275 had no git (same clone, commit, .so, test files; the git snapshot dir was complete and used; compute nodes have no git, check.sh:131; a probe on sdumont6265 shows /usr/bin/git absent; attempt 2 ran these on sdumont6264, where a git was found, why is NOT established, its PATH was not recorded; probe jobs 11785181/11785182 pinned to 6264/6275 stayed PENDING and were cancelled). Re-measure, one run, no --record: scripts/check.sh full --only tests/software/test_check_git_snapshot.py --only tests/software/test_check_sources_guard.py in the clone, login node (git present): 12 passed in 71.98s, 0 skipped, check[full]: OK. (b) 2 of attempt 2, tests/software/test_mode_shapes.py x2, missing git-ignored artifacts in the clone. Re-measure, one run, no --record: copied from the main tree with cp -p, md5 verified, logs/check/of_bd/bp20_0/modes.json (b27309ff..., 2026-10-17 04:15, parsed from the OpenFAST v5.0.0 BeamDyn p20 parked run, SLURM 11617531), logs/check/l3/t8/shell-parked.npz (8c025967..., 2026-10-28 16:18, T8 corrected rerun, Oct 26 Rust build, revision not recorded) and, because the first test also reads it and skips without it, logs/check/of_bd/bp20_0/case.1.lin (5626e6a1..., a third file beyond the two named); scripts/check.sh full --only tests/software/test_mode_shapes.py: 8 passed in 40.49s, 0 skipped, check[full]: OK. WHAT THESE TWO SHOW: the fdf6a682 test and analysis code (bd_modes_from_lin, shell_station_modes, MAC pairing) agree with the stored artifacts (8 parked frequencies to 1e-6; stored shell modes pair as the T21 prediction, MAC 0.990 / 0.973 / 0.924); NOT shown: that the shell model, mesher, solver or .so of fdf6a682 reproduces those eigenvectors (the .npz is read, not regenerated, measured on an earlier tree), nor that the OpenFAST reference belongs to this commit. VERDICT at fdf6a682 (union of attempts 2 + 3 + the two re-measures; scripts/known-*.txt untouched): of 2369 tests, 2353 have a result (26 failed all in scripts/known-red-full.txt, 0 NEW-FAIL, 0 ERROR; 12 xfailed; 2304 passed in attempt 3 + 11 skipped in attempt 3 and passed in the re-measures); 16 tests have NO result: the registered known-skips of scripts/known-skip-full.txt (5 DLC Chapter 6, 3 yaw sweep, 2 SHARPy, 3 section-frame tear, 1 torsion stiffness, 2 twist anchor beam: data, decks or tools absent), identical skips in attempts 2 and 3, not re-measured; L115's tally 'all but 2' and my README's earlier '2367 of 2369' ignored them. NO single run has check[full]: OK (attempt 2 FAIL 1 error from the OOM split over 2 nodes, attempt 3 FAIL 11 NEW-SKIP); the OK lines exist only for the --only subsets. So fdf6a682 is shown green-modulo-known-red for 2353 of 2369 tests, 16 registered known-skips have no result, and no full run exits 0. No --record, no source change.
- L118 (2026-12-13, T38, worker, SUBMITTED: option (a) of S17 (OLAF regularisation scan on the rigid blade) designed, tooled and queued; NO scan number exists; S17 verbatim in S17 (L105); logs/l5_twoway/t38/{README.md section 13 (design, pre-set rule, jobs), manifest.json (+10 decks), scan.{md,json} (smoke run on the existing data, all rows INCOMPLETE, overwritten by the harvest)}; tools/l5tw_t38_fluid_term.py (pure functions scan_points, scan_case_names, reg_of, olaf_deck, effect_rigid, effect_flap, scan_gaps, wake_allowance, scan_verdict, factorial_split, crossing; stage `scan`; cmd_strips reads every twin_* case of case_table), tools/tests/test_l5tw_t38_scan.py (new), scripts/slurm/l5_t38_read.sbatch (usage comment only); nothing under src/ or crates/, no commit). USER DECISION (2026-12-13, verbatim, answering the three T38 options (a) regularisation scan on the rigid blade at 6-8 D, (b) coupled flexible OLAF at a converged wake, (c) close as is): "1- vamos con a. No entiendo porque la opcion b, cuesta 30h por cada caso. si se pudiera mejorar ese tiempo entonces vamos con b"; option (b) is being costed separately, this entry is (a) only. SCAN DESIGN (README 13.1-13.3): varied = `WingRegFactor` / `WakeRegFactor` of OLAF.dat (RegDeterMethod 3, r_c = factor x span segment); held = RegDeterMethod 3, RegFunction default, WakeRegMethod 3, CoreSpreadEddyVisc 1000, DTfvw 0.13228, 1619 panels (6 D), 269 free, everything else byte-identical to rigid_ed_w6 / twin_w6 (diff; existing decks and manifest entries unchanged). Points (wing / wake): 0.6 / 0.6 guideline (OpenFAST RunningOLAF.rst l.139) and 0.7 / 0.4 Zhou 2025 Eq. 16, both already run at 6 D (rigid and twin); NEW 0.6 / 0.4 (wake only), 0.7 / 0.6 (wing only), 0.6 / 0.25 (lower end of the guideline range 0.25-3, RunningOLAF.rst l.140), 0.6 / 1.5, 0.25 / 0.6. Wake length 6 D: the set-to-set spread is 2.330 / 7.261 pp at 6 D and 2.304 / 7.182 pp at 8 D (0.026 / 0.079 pp apart), the 6 -> 8 D step is 0.130 / 0.355 pp (guideline) and 0.104 / 0.276 pp (Zhou) of rigid thrust / power, 0.0105 / 0.0078 m of the flap; the larger step per row is the allowance w (0.130 % / 0.355 % / 0.0105 m), the only uncertainty in the rule; a 6 D case costs 2.9-3.1 h against 4.6-4.9 h at 8 D. Rows: rigid thrust and power (rigid_ed_<key> over rigid_ed_bem), tip flap (our shell under the twin_<key> loads, proxy; twin FLUID of the delta as information). Gaps (explaining direction): +0.573 % / +1.773 % of Zhou, +0.0652 m. PRE-SET RULE (README 13.4, written before any new number; no tolerance chosen): effect e = BEM -> OLAF change toward Zhou; INCOMPLETE if any point has no COMPLETE run (truncated runs never enter); DOES = both cited sets within w of the gap, or a plateau (the two smallest wake factors, 0.25 and 0.4 at wing 0.6, differ by <= w: small-core limit converged in the regularisation, the only physically preferred value the scan can show) whose value is within w of the gap; DOES NOT = no point reaches the gap (max e + w < gap) or the plateau value does not; both or neither: NOT DECIDED, reported with the spread S, S / gap, the 2 x 2 split wake-only / wing-only / interaction and the interpolated crossing of the gap (a free-parameter fit, not a DOES); no preferred value exists in the scanned range except the cited two and a plateau, so with no plateau and S > gap the verdict is NOT DECIDED with S as the result. Stated up front: the cited sets already sit on opposite sides of every gap at 6 D (guideline -1.748 / -4.699 % / -0.124 m, Zhou +0.582 / +2.562 % / +0.336 m), so only a plateau can change a row from NOT DECIDED. COST AND JOBS (SLURM only, STAGE=multi, --ntasks and --time only, TMPDIR=$SCRATCH/tmp at submission; sequana_cpu 3 running vs sequana_cpu_bigmem 0 of the user's jobs -> bigmem; sinfo: both partitions TIMELIMIT infinite): 10 new cases x one core, expected about 30 core-hours (measured 6 D from t = 0: 2:54:14, 2:54:06, 3:05:28), reserved at most 160; 11785240 t38_scan_rigid (5 rigid_ed cases, ntasks 5, 16:00:00) and 11785241 t38_scan_twin (5 twin cases, ntasks 5, 16:00:00), both PENDING (Priority) at submission, estimated starts 2026-12-13 18:25 and 2026-12-14 10:25. Why L113 timed out and how this avoids it: job 11782896 (12 h) restarted rigid_ed_w6 and rigid_ed_w8 from run.604 and they ran 3.0-3.3 x slower than the same wake from t = 0 (8 D, per 20 s simulated: rigid_ed_w8 1:27 h, rigid_ed_w8z 0:29 h in the same job, twin_w8 0:27 h alone; cause not isolated: restart, node or contention untested); the scan has no restarts and 16 h = 5.2 x the slowest 6 D case and 1.5 x it under the worst slowdown seen (10.5 h); a limit hit would continue from the checkpoints. TEST-FIRST: tools/tests/test_l5tw_t38_scan.py, scripts/aeroenv.sh python -m pytest tools/tests/test_l5tw_t38_scan.py -q: RED 14 failed (AttributeError, functions absent), GREEN 14 passed; ruff check clean; the preserved behaviour (existing wake keys, decks, panel counts) pinned by test_existing_wake_keys_keep_their_regularisation_and_deck and a differential check of every existing OLAF.dat against the new generator (0 differing). HARVEST (when both jobs COMPLETED): TMPDIR=$SCRATCH/tmp sbatch --partition=sequana_cpu_bigmem --ntasks=8 --time=01:00:00 --job-name=t38_scan_read --export=ALL,STAGES="means strips proxy scan" scripts/slurm/l5_t38_read.sbatch (partition = fewer running jobs then), then read scan.md / scan.json. NOT SHOWN YET: any scan value, hence no verdict for the rigid thrust, rigid power and tip flap rows (still NOT DECIDED per L116); not scanned: wake factor above 1.5, wing factor above 0.7, CoreSpreadEddyVisc, RegFunction, WakeRegMethod, DTfvw; a converged coupled flexible OLAF (option (b)); the twin-vs-coupled offset of L116; Zhou's LL-FVW on his blade data, pitch, averaging and Mp; an ALM result. Scratch: $SCRATCH/tmp/t38_manifest_before_scan.json, $SCRATCH/tmp/pt-t38-{red,green,green2}, the deck directories $SCRATCH/l5_twoway/t38/{rigid_ed,twin}_w6s*.)
- L119 (2026-12-13, T34, bookkeeping; logs/l5_twoway/t34/{README.md, submit_suite4.sh, submit_suite4.log, git_probe.sh, git_probe.out, probe/l5_t34_probe.py}; clone $SCRATCH/tmp/l5_t34/suite_tree detached at fdf6a682d1b4232f833c147c80de6a4ab688bd29, .so md5 8d1ae33ad5c32e2b6310420b5b270fb6; follows L117). User decision, verbatim (2026-12-13), answering (a) close T34 with the union of evidence vs (b) a fourth full run on one node with git reachable and the artifacts in the clone: "3- vamos con b. cuarta corrida completa". ATTEMPT 4 SUBMITTED, NOT READ: job 11785229, partition sequana_cpu, --time=08:00:00, ReqTRES cpu=16,mem=125G,node=1, PENDING (Priority) at hand-off, SLURM estimate 2026-12-14 03:05 (an estimate only); command scripts/check_sbatch.sh full -- --ntasks=16 --nodes=1 --time=08:00:00 --exclude=sdumont6265,sdumont6275 (no --record; the --nodes=1 deviation from 'ntasks only' is the one of L115; --exclude is new), wrapper logs/l5_twoway/t34/submit_suite4.sh. Checked before submitting: clone HEAD fdf6a682, tracked files clean, .so md5 8d1ae33a, artifacts modes.json b27309ff..., case.1.lin 5626e6a1..., shell-parked.npz 8c025967... as in the L117 table. A first submission on sequana_cpu_bigmem (the AGENTS rule: 0 running vs 3) was 11785227, cancelled within a minute: the same --ntasks=16 resolved to ReqTRES mem=750G there. GIT ON A COMPUTE NODE: there is NO shared git install: module git/2.23_sequana prepends /scratch/app/git/2.23/bin, which does not exist; no git in the venv, tools/, ~/.local/bin, /scratch/app_sequana/*/bin; aeroenv.sh and check_sbatch.sh add none. The only git is the node-local /usr/bin/git, present on some nodes only. ONE probe job (11785222, sequana_cpu_dev, sdumont6058, same environment the job will use): command -v git = /usr/bin/git, git --version 2.39.3, python shutil.which('git') = /usr/bin/git. Without it: sdumont6265 (probed) and sdumont6275 (inferred from attempt 3). Git was found in earlier completed check jobs on sdumont6264 (attempt 2), 6059, 6049, 6156, 6132, 6036, 6280; why 6264 had it and 6265 not is not explained. So git is NOT guaranteed on the node the job lands on: only the two known-bad nodes are excluded, the others are unprobed. To avoid losing hours, the probe plugin (probe/l5_t34_probe.py, extended, only py_compile-tested) records the pytest process's PATH, command -v git and git --version in suite_import_proof_attempt4.txt and, with L5_T34_REQUIRE_GIT=1 (set only by submit_suite4.sh; the top-level session decides, nested runs inherit 0), ends the session at once with exit code 3 if git is not visible; off by default, no effect on selection or results of a run that has git. WHAT WOULD COUNT AS CLOSED: a single run ending check[full]: OK with 0 NEW-FAIL, 0 NEW-SKIP and no ERROR at fdf6a682. Even then the 16 registered known-skips (5 DLC Chapter 6, 3 yaw sweep, 2 SHARPy, 3 section-frame tear, 1 torsion stiffness, 2 twist anchor beam: data, decks or tools absent) still have no result: the registry stops them counting as NEW-SKIP, it does not give them a result. State until then is L117: 2353 of 2369 with a result, no run with check[full]: OK. Read: sacct -j 11785229 -X -o JobID,State,ExitCode,Elapsed,NNodes,NodeList,AllocTRES%40 and the clone's logs/check/full-slurm-11785229.log. No --record, no source change, scripts/known-*.txt untouched.
- L120 (2026-12-13, T40, bookkeeping of a user decision; logs/l5_twoway/t40/README.md "Decision (2026-12-13)"; no source change, no run, no production change; numbers copied from L110, L101, the T35 task line (L102) and the README "Options for the user"). The parent offered the four options of the T40 README and recommended option 1 in these words: "Recomiendo la 1 con la limitación declarada. El efecto sobre las cargas del twist de producción ya está medido dentro de 0.2 pp (T33), así que la no convergencia es local al panel y no mueve los integrales. La 3 cambia qué se llama 'twist' en producción, y eso lo reservaste para decidirlo vos (S8)." The user answered, verbatim (2026-12-13): "2- vamos con tu recomendacion". Read as: 'vamos con tu recomendacion' = OPTION 1; the leading '2-' is taken as the number of the question in the user's multi-question reply (the T34 answer of the same day is '3- vamos con b.'), NOT as option 2; if the user meant option 2 this entry is wrong and must be revised. DECISION: option 1, keep the skin-ring twist (the production estimator, skin_arc weights, S16) as the BEM input; no production change; the S8 definition of the twist in production is not touched. DECLARED LIMITATION (not a pass): the production twist at 0.8 R is not mesh-converged over N20 / N30 / N40 because it contains the trailing-edge panel response, which exists in the blade as defined (CalculiX S8R on the same mesh reproduces mode, place z 95.34 m and prestress: N_ss correlation >= 0.9995 N20 / 0.9999 N30, tension + shear in the panel) and is amplified by K_G (K_G alone x1.99 / 2.06 / 2.31 on the TE residual N20 / N30 / N40, T39; amplification 3.97 against 2.83 on N20 in ccx vs ours); the panel sits at >= 75 % of its linear buckling load (ccx N20 lambda_cr 1.337 = 75 %, ours 1.545 on the same mesh, ours falling 1.545 / 1.490 / 1.415 N20 / N30 / N40 toward it); a converged lambda_cr was NOT obtained (ccx N30 spectrum unusable, also with 6 modes, 11782943; ccx N40 and ours N50 not run). The measured mesh dependence: TE-panel residual at r/R 0.822 141.8 -> 150.8 -> 181.0 mm (N20 / N30 / N40, T35), production twist at 0.8 R -2.162 / -2.040 / -2.110 deg (N30 - N40 -3.3 %, T35), N20 - N30 -0.1161 deg (-5.72 %, L101 (2)). So the S6 N20 - N30 band at 0.8 R (|q(N) - q(N30)| <= 1 %) stays OUTSIDE and cannot be closed by refinement on this mesh sequence: the 0.8 R twist band is declared OPEN by decision, the T6 twist row at 0.8 R is not a pass. LOADS CONSEQUENCE, as written in L101 (T33): 'N20 field with the N30 production twist: flex-minus-rigid thrust -10.160 -> -10.216 %, power = torque -2.733 -> -2.779 % (-0.056 / -0.047 pp, inside 0.2)'; 'the local 0.8 R band matters 0.01-0.03 pp'; the coupled N20 - N30 delta difference +0.045 / +0.031 pp (T28), so the twist read is all of it. The N30 - N40 loads band measured later (T35 task line, L102) is 0.154 / 0.103 pp, inside 0.2 'but growing', one mesh step, not shown converged. WHAT STAYS NOT SHOWN: a converged lambda_cr (ccx N40, ours N50, a working ccx N30 route not run); why ccx is 13-22 % below ours on the same mesh; nonlinear pre-buckling (all linear; L16 ~105 deg rotation of thin TE panels at N8 rated); the twist effect of the web floor (floors 0.002 / 0.005 remove the N40 negative pivot and move the lowest lambda 0.598 -> 1.191 / 1.196, but no static twist was measured with a floor change); a closed form on a curved, twisted, composite or skewed shell; whether ccx's first mode beyond 110 m is on the web; coupled numbers on N40. OPTIONS NOT TAKEN: 2 (converged lambda_cr before deciding), 3 (feed the box twist as BEM input, production estimator kept for the verdict table: it would change what production calls 'twist', reserved to the user in S8), 4 (settle the web floor on N40 before any further N40 use). Any of them can be reopened by the user; nothing was run for this decision.
