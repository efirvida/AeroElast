# L3 cross-model spread and multi-blade extension (IEA-15 gaps, IEA-22, IEA-3.4)

Extends the L3 v2 closure (odd/tasks/l3-v2-closure.md L134) from "shell vs BeamDyn deck" to a cross-model table per blade
(shell, CalculiX same mesh, BeamDyn deck, BeamDyn with SONATA 6x6, ElastoDyn) and repeats it on IEA-22 and IEA-3.4.

## Specs

- S1 (L1, L3 a) "rellena los huecos": the IEA-15 gaps of the cross-model table listed in L2:
  (a) ElastoDyn: S-2 LC1 gravity tip deflection from a real OpenFAST + ElastoDyn run (parked, gravity only, run to a steady
  state); LC2-LC4, EA, GJ and torsion declared not applicable, each with its reason (user L3: "LC1 con OpenFAST real,
  resto N/A"); (b) BeamDyn with the SONATA 6x6 of the official yaml, both variants (SONATA own TE adhesive; yaml as
  written, `noadh`), for parked modes (1F, 1E, 2F, 2E), blade mass and S-2 LC1-LC4 tip deflection; (c) CalculiX on the
  same N20 mesh and material as the shell: parked modes, rated 7.56 rpm modes (centrifugal prestress), S-2 LC1-LC4;
  (d) the L5 one-way rated tip flap / edge / twist rows (shell vs BeamDyn, shell vs ElastoDyn where they exist) in the same
  table.
- S2 One cross-model table per blade: quantity x {shell, CCX, BD deck, BD SONATA own adhesive, BD SONATA as written, ED,
  other official source}, absolute value and signed % vs the BD deck, the mesh and revision of every number, and a column
  that says whether the pair shares the same input (solver check) or not (model/input difference). An empty cell carries
  its reason. Negative results are reported, never smoothed.
- S3 (L1) "me sigue faltando las mismas pruebas para los modelos 3.4, y 22MW asi podemos probar que es consistentes y
  extrapolable a otrsa palas": the same test set (mass, S-1 sectional, S-2 static, S-4 parked and rated modes, S-7
  torsion, CCX parity, BD deck, ED, BD SONATA both variants) on IEA-22 (tests/IEA22MW/reference/upstream/IEA-22-280-RWT.yaml)
  and IEA-3.4 (tests/IEA34/reference/upstream/IEA-3.4-130-RWT.yaml), each with its own official OpenFAST decks.
- S4 (AGENTS.md rule 9) Every number of S2/S3 is measured on a mesh shown converged for that quantity on that blade:
  chord-scaled gmsh N15 / N20 / N30 per blade (N15 / N20 for modal), criterion < 1 % between consecutive N, written before
  the run. All numbers compared against each other on one blade come from the same mesh configuration.
- S5 (user L3) S-2 loads for IEA-22 and IEA-3.4: the same load-case types as IEA-15 (gravity, tip flap force, tip edge
  force, distributed), scaled so the BD-deck tip deflection is the same fraction of the blade length as on IEA-15.
- S6 (user L3) Order: IEA-15 gaps, then IEA-22, then IEA-3.4. IEA-3.4 missing OpenFAST files (ElastoDyn main, .fst) are
  downloaded from IEAWindSystems/IEA-3.4-130-RWT at a pinned commit recorded with its hash.
- S7 (rewritten by L48) "Extrapolable" means: the same method, applied to each blade against that blade's own reference
  models (BeamDyn, ElastoDyn, SONATA, CalculiX), puts aeroelast close to the reference on every blade; the blades are
  not compared with each other. User L48: "la idea es que nuestro aeroelast se valide en tres modelos diferentes."
  Per-blade tests are C1-C3 of L9 with their bands unchanged; C4's "mismo conjunto de cantidades fuera, con el mismo
  signo" cross-blade definition is withdrawn (kept as history), and the per-blade C4 range check is reported as
  information. Bands are never widened (AGENTS.md physics discipline).
- S8 (user L16 "si haz eso", on the parent's offer: atribuir el 7,5 % de LC2 propio de la cáscara comparando su perfil de
  deflexión contra su viga Euler-Bernoulli a lo largo de la envergadura) Locate along the span where the IEA-22 shell FE
  LC2 tip deflection (113.60 m, N20) exceeds the EB beam built with the shell's own EI(z) (104.60 m, +8.6 %), and say
  whether the IEA-15 shell shows the same decomposition. Read-only on existing fields: no new SLURM run, no band touched.
- S9 (user L20 "si" to: comparar el EI de flap de la cáscara contra el de SONATA estación por estación en las dos palas,
  para ver si el buen acuerdo de LC2 en IEA-15 era una compensación) Per station, shell EI flap/edge vs BD+SONATA EI
  (both variants) on IEA-15 and IEA-22, N20, same axes; close the LC2/LC3 chain FE_shell / BD_SONATA = (FE_shell / EB_shell)
  x (EB_shell / EB_SONATA) x (EB_SONATA / BD_SONATA) on both blades with measured factors.
- S10 (user L20 "si" to: el rated 2E corrido sin el término de ablandamiento por rotación (K_SP), el modo que falla C1 con
  -1,3 %) Locate the cause of the IEA-22 rated 2E shell/CCX -1.317 % (IEA-15 -0.35 %) with shell variants of the rated
  operator on the T7 N20 mesh; no tolerance widened.
- S11 (user L24, choice "Ancho en metros (Recomendado)" to "¿Con qué lectura del yaml medimos IEA-3.4?") IEA-3.4 numbers
  use the yaml whose TE_reinforcement_PS/SS honour `width 0.4` as metres of arc about the TE (T10a `width_m`), tracked in the
  repository with its provenance (official sha, the exact edit, the schema reference).
- S12 (user L24, choice "Que falle con un error (Recomendado)" to "¿Corregimos también el mallador para que no vuelva a pasar
  en silencio?", option text: "Si una capa tiene arcos de relleno que contradicen su ancho, el mallador se detiene con un
  mensaje claro. Cambio chico; no toca IEA-15/22.") The windIO v2 mesher path raises a clear error when a layer's nd_arc
  arrays contradict its `width`; IEA-15 and IEA-22 meshes stay identical.
- S13 (L31) Before the cross-blade verdict (T11), diagnose on IEA-3.4 N20 (width_m yaml): (a) why the shell flap EI is
  0.25-0.63 of BD+SONATA's in 0.85-1 L while the mass per band agrees within 4 % (L29), and (b) why shell vs CalculiX
  differs by +1.30..+1.77 % on S-2 LC1/LC3/LC4 (IEA-22 tip <= 0.088 %). Diagnosis only: the mesher and solvers are not
  changed and no band is widened; every candidate cause is confirmed or excluded by a measurement, and an unexplained
  remainder is reported as such.
- S14 (L36) The CalculiX shell reference uses the same constitutive law as the shell: "Cambio el writer de CCX para que
  use la misma ley constitutiva que la cáscara y vuelvo a correr todas las filas de CalculiX en las tres palas: S-2 LC1–LC4
  y modos parado/rotando. Tiene impacto en tests: es código compartido." (plane-stress-equivalent through-thickness
  constants, L33/L35). Every consumer of the writer is listed and its moved numbers are reported, never re-banded.
- S15 (L41) After the T11 verdict, "Diagnosticar IEA-3.4 primero (Recomendado)": "Es la pala atípica (todos los modos
  abajo, LC1-LC4 arriba, torsión sin converger). Ver si es la entrada o la referencia antes de dar el veredicto por
  cerrado." On IEA-3.4 N20 the shell and CalculiX (same mesh) agree (C1 0.866 %) but both sit outside the beam-model
  range in the opposite way to IEA-15/22. Locate where that gap is born: in the 3D input (mesher reading of the windIO
  yaml: layup, arcs, webs, TE, pitch axis, twist, units) or in the beam references (BeamDyn deck, SONATA 6x6 sampling
  and extraction), and say whether the IEA-3.4 torsion non-convergence at N30 (L25) bears on it. Diagnosis only: no
  production, mesher, criterion or band change; every candidate cause is confirmed or excluded by a measurement on the
  same mesh configuration, and an unexplained remainder is reported as such.
- S16 (L43) Verdict update after T19, user option "Actualizar el veredicto y cerrar L3": "Incorporo T19 al texto del
  veredicto cross-blade en docs/validation_cross_model.md, recalculo C3 con la referencia de 40 estaciones y dejo el
  déficit de raíz documentado como hallazgo abierto." The criterion as written (L9) and its as-written results stay; the
  40-station reading is reported beside them, never in place of them, and no band moves.
- S17 (L43) Root end effect, user option "Probar el efecto de borde en la raíz": "Abro T20 con un worker: alejo el
  empotramiento (raíz extendida o clamp por anillo/RBE) y veo si el déficit FE-vs-CLT en 0-0.2 L baja. Lleva jobs SLURM
  de dev." Diagnosis only, IEA-3.4 N20 mesh configuration of T19.
- S18 (L46) After T20, user option "Seguir con la raíz de la IEA-3.4": "T22: probar uno por uno los candidatos del
  déficit 0.48-0.66 (taper de espesor/laminado, transición círculo-perfil, twist, arranque del alma en 6.3 m) sobre
  geometrías armadas a mano. No cambia el veredicto C4." Diagnosis only, IEA-3.4 N20 mesh configuration of T19/T20;
  each candidate confirmed or excluded by a measurement, an unexplained remainder reported as such.
- S19 (L50) "PODEMOS HACE RUNA NUEVA REVICION DE LC2 EN LAS DOS PALAS": re-examine the failing C3 LC2 (IEA-22 +7.49 %,
  IEA-3.4 +29.79 %) against references built the same way as the shell case (same load introduction, same tip extent,
  station density converged for LC2 on the beam side), and say how much of each gap is reference construction, shell
  tip-region kinematics (T12) and section response. Diagnosis only: C3 and its 5 % band are not changed; the as-written
  results stay.
- S20 (L50) "ESTUDIAR LA FALTA DE CONVERGENCIA D EMALLA, SIN ESO NINGUN RESULTADO DE 3.4 SERIA CONFIABLE": find why the
  IEA-3.4 shell torsion (S-1 GJ, S-7 ratio, the "mixed" torsion-family modes) does not converge N15/N20/N30 while the
  compared quantities do, whether the cause (mesh region, TE, element quality, extraction) can also affect the compared
  quantities, and whether a mesh on which torsion converges changes any IEA-3.4 number. Diagnosis only.
- S21 (L53) Independent model-form arbiter for the IEA-3.4 root, user option "Árbitro sólido 3D de la raíz
  (Recomendado)": "Modelo de sólidos en CalculiX (C3D20R por capas) de la raíz 0-14 m con la misma geometría y laminado.
  Si coincide con la cáscara, la distorsión de sección es física real y las vigas son las que fallan ahí. Si coincide con
  las vigas, el problema está en la cáscara. Es la única prueba que separa las dos lecturas." Diagnosis only; the solid
  model's own convergence (through-thickness and in-plane) is demonstrated before any comparison (rule 9).

## Tasks

| ID | Specs | Route | Status | Commit |
|---|---|---|---|---|
| T1 | S1 a | worker: IEA-15 ElastoDyn LC1 gravity via OpenFAST; N/A reasons | done (L4) | |
| T2 | S1 b | worker: IEA-15 BeamDyn + SONATA 6x6 (both variants): parked modes, mass, S-2 LC1-LC4 | done (L5) | |
| T3 | S1 c | worker: IEA-15 CalculiX N20: parked + rated modes, S-2 LC1-LC4 | done (L6) | |
| T4 | S1 d, S2 | inline: IEA-15 cross-model table (docs) incl. L5 one-way rows | done (L7) | |
| T5 | S7 | inline: write the cross-blade consistency criterion | done (L9, user-approved) | |
| T6 | S3 | worker: blade-parametrized harness (yaml, decks, loads, rpm, band); IEA-15 numbers unchanged | done (L10) | |
| T7 | S4, S5 | worker: IEA-22 mesh convergence N15/N20/N30 + scaled S-2 loads | done (L13) | 88d7b5ef |
| T8 | S3 | workers (L14 split): T8a BeamDyn deck + SONATA x2; T8b CalculiX N20; T8c ElastoDyn; T8d parent table | done (L15, L18, L19) | 274e152f, 2d11ff9f, c05fdc75, T8d see L19 |
| T9 | S6 | worker: IEA-3.4 inputs (pinned download, SONATA on windIO 2.1.1) | done (L11); IEA-3.4 TE-width finding open for T10 | |
| T10 | S3, S4, S5 | workers (L22 split): T10a TE-width gate (mesher reading + shell mass vs deck); T10b convergence N15/N20/N30 + s2_factors; T10c full set (BD deck, SONATA x2, CCX N20, ED); T10d table | T10a done (L23); T10b done, C2 fails on torsion (L25); T10c done (L27, L32); T10d done, CCX modal cells filled (L29, L33) | 403fe725, 9fa9e8c3 |
| T11 | S7 | worker (context backstop): cross-blade consistency verdict; reopened by L48 (per-blade reading), parent inline | done (L40); reopened (L48); done (L49) | 76aa6b33, 5a321b72 |
| T12 | S8 | worker: LC2 shell-only flexibility, bending vs shear along the span, IEA-22 and IEA-15 (L16) | done (L17) | see L17 |
| T13 | S9 | worker: shell EI vs SONATA EI per station + EB triangle, IEA-15 and IEA-22 (L20) | done (L21) | see L21 |
| T14 | S10 | worker: rated 2E shell/CCX -1.317 % diagnosis on IEA-22 (K_SP / K_G variants) (L20) | done, cause narrowed (L21) | see L21 |
| T15 | S12 | worker: mesher fails on a layer whose placeholder nd_arc contradicts its windIO width (L24) | done, verified (L25); native review consent declined (L26) | 03ed4f65, 8aba3125 |
| T16 | S13 | worker: IEA-3.4 shell tip flap-EI deficit and shell-vs-CCX S-2 gap diagnosis (L31) | (a) done (L32); (b) cause found, 0.44 % remainder open (L33) | 245d5531, 13209281 |
| T17 | S13 | worker: E3 plane-stress CalculiX LC1 on IEA-22 and IEA-15 N20, no production change (L34) | done (L35) | ba230cf8 |
| T18 | S14 | T18a worker: CCX writer plane-stress law + consumer map + tests; T18b worker: rerun CCX S-2 LC1-LC4 and parked/rated modes on IEA-15/22/3.4 N20, update the three doc sections (L36) | done (L38, L39) | b573879d, aecfe01d, 6d8682d8 |
| T19 | S15 | worker: IEA-3.4 shell/CCX-vs-beam-range gap: input or reference (L41) | done (L42); 0-0.2 L FE-vs-CLT flap EI open | 91f53739 |
| T20 | S17 | worker: IEA-3.4 root clamp end effect on the 0-0.2 L FE-vs-CLT flap EI deficit (runs after T21) | done (L45); cause of the deficit still open | 5f54a12f |
| T21 | S16 | inline: cross-blade verdict text updated for T19, C3/C4 with the 40-station SON-a reading beside the as-written one | done (L44) | e0e5ab88 |
| T22 | S18 | worker: IEA-3.4 root 0-0.2 L FE-vs-CLT flap deficit, candidate by candidate on hand-built geometries | done (L47); 12-14 % remainder open | 61567a34 |
| T23 | S20 | worker: IEA-3.4 torsion mesh non-convergence, cause and bearing | done (L51) | a167cad0 |
| T24 | S19 | worker: LC2 review on IEA-22 and IEA-3.4, consistent references | done (L51); C3 reference choice open | 5a009bea, a167cad0 (doc) |
| T25 | S21 | worker: CalculiX layered-solid arbiter of the IEA-3.4 root 0-14 m vs shell vs CLT/beam | parked (L54), not started | |

## Log

- L1 (2026-11-30, user, after the L3 v2 closure summary and the 17 % S-7 discussion) "rellena los huecos, ademas me sigue
  faltando las mismas pruebas para los modelos 3.4, y 22MW asi podemos probar que es consistentes y extrapolable a otrsa
  palas". Preceding user message: "esos resultados son vs beamdyn? o sea todas esas comparaciones ya que comparamos contra
  CCX da lo smismo resultados. Ahora cual es la diferencia contra elastodyn. cual es la diferencia entre elastodyn y
  beamdyn. demostrar que todos los modelos tienen diferencias es alg importante. recuerda que estamos solo comparando
  contra modelos numericos. q nuestro resultado sea igual al de CCX da un aval contra el solver pero no descarta los
  problemas del modelo,malla,materiales etc etc".
- L2 (2026-11-30, parent) Existing IEA-15 evidence (explorer, no runs), signed % vs BD deck: mass shell +0.16, ED +2.3,
  xlsx +1.4; parked 1F/1E/2F shell +2.19/-1.29/-0.02, ED +7.1/+6.8/+8.8; rated 1F/2F shell +1.72/-0.13, ED +6.5/+8.6;
  EI_flap/EI_edge/EA shell +5.3/-4.7/+6.5, ED +8.7/+2.2/-, yaml layup alone +4.2/-2.8/+6.1; S-7 shell +17.6, ED no torsion
  DOF, BD SONATA full 6x6 +20 % tip twist (L117). Gaps: ED static tip deflection, EA, GJ, torsion; BD SONATA modes, mass,
  S-2; CCX on N20 for parked/rated modes and S-2 (only unit loads and es 0.25 parked modal exist); L5 one-way rows. BD
  rated (7.56 rpm) modal fails (BD_CheckRotMat DBDSQR, validation-l3-b3-audit.md:605): no rotating BD reference. IEA-22
  has yaml v2.0, BD and ED decks, ED modal case; IEA-3.4 has yaml 2.1.1 (commit not pinned), BD deck, ED blade file only.
  All v2 physics tests are hard-wired to IEA-15; the mesher takes any yaml. No chord-scaled convergence exists for 22/3.4.
- L3 (2026-11-30, user, decisions) ED static: "LC1 con OpenFAST real, resto N/A (Recomendado)"; S-2 loads 3.4/22:
  "Escaladas a igual deflexión relativa (Recomendado)"; SONATA 3.4/22: "Sí, ambas variantes (Recomendado)"; order:
  "Huecos IEA-15, luego 22, luego 3.4 (Recomendado)".
- L4 (2026-11-30, **T1**, worker mx3vidj7-5-sfup, SLURM 11764801, `logs/l3xm/t1/`, `tools/l3xm_t1_*.py`) ElastoDyn LC1
  gravity, real OpenFAST v5 run (ShftTilt +90, PreCone 0, CompAero 0, official 0.48 % damping, 1000 s): tip -1.950734 m,
  -12.58 % vs BD p60 (-2.231483), -8.22 % vs shell; steady (last 10 s p-p 1.8e-7); checks: mirrored tilt flips the sign,
  50 % damping gives the same value, root shear = m g. ED data as an EB beam -2.0480 m (-8.2 %), the 3-mode basis -4.75 %
  more. ED has no prebend (estimate ~0.5 %, unmeasured). N/A with reasons: LC2-LC4 (no static solve, no external load input
  without aero: ElastoDyn_Registry.txt:783-788, only TipMass), EA (no axial input/DOF), GJ and S-7 (no elastic torsion DOF,
  StrcTwst is fixed input).
- L5 (2026-11-30, **T2**, worker mx3vidk6-6-g46r, SLURM 11764804, `logs/l3xm/t2/`, `tools/l3xm_t2_run.py`) BeamDyn with the
  L117 SONATA 6x6 (own adhesive / as written; station 0.55 interpolated): controls reproduce the deck to 1e-9 Hz, 0.1 kg,
  4e-7 m. vs deck: 1F -0.88/-0.84, 1E -1.96/-2.12, 2F +0.65/+0.12, 2E -2.28/-2.84 %; mass -1.75/-2.05 %; LC1 +1.25/+0.92,
  LC2 +3.25/+3.55, LC3 +17.60/+19.39, LC4 +4.27/+4.49 %. Mode labels by frequency order (flap/edge character not resolved).
- L6 (2026-11-30, **T3**, worker mx3vidkz-7-nfez, SLURM 11764811-14, 11764874, `logs/l3xm/t3/`, `tools/l3xm_t3_*.py`)
  CalculiX S8R/S6 composite on the N20 corners (38 485 nodes): shell/CCX parked 1F/1E/2F/2E -0.03/+0.03/+0.02/+0.08 %,
  rated (linear CENTRIF + PERTURBATION) -0.01/-0.07/+0.04/-0.35 %, S-2 LC1-LC4 +0.03/-0.57/-0.31/+0.02 %; MAC >= 0.9999 per
  family. CCX includes spin softening (matches the shell with K_SP). NLGEOM rated preload diverged (cancelled, cause not
  diagnosed). LC1 CCX reaction/g 66 972 kg vs shell mass 67 104 kg (-0.20 %, unresolved, likely gravity on clamped nodes).
  Shell parked 2E 2.06527 Hz (new). One mesh only (N20); no N15/N30 for the CCX numbers.
- L7 (2026-11-30, parent, **T4**) IEA-15 cross-model table written: `docs/validation_cross_model.md`. Findings: solver
  closed (shell vs CCX <= 0.08 % modes, <= 0.6 % S-2); official representations disagree among themselves (mass 65.6-68.5 t,
  ED +6.5..8.8 % frequencies and -12.6 % LC1 vs BD); under the tip edge force every yaml-derived model is 12-19 % softer than
  the deck; the shell is stiffer than SONATA under root-weighted flap loads (LC4 -9.1 %, LC1 -5.9 %) while matching it under
  the tip flap force (0.2 %), not attributed; torsion: SONATA readings of one yaml span +5.2..+27.5 % vs the deck run, shell
  +24.7 %. L5 one-way rows quoted from l5-one-way L7 (a8cb874, predates phase 6-7 fixes; re-measure in L5).
- L8 (2026-11-30, parent) Native review of 1149c9ec (lenses reliability, readability; lineage review-345fa456129a31ea):
  approved with advisories. Applied: the hard-coded BeamDyn geometry path of `tools/l3xm_t2_run.py` is a named default
  with `L3XM_BD_GEOMETRY` override and a clear error (R2-hardcoded-scratch-path, R3-002); the CCX single-mesh caveat is in
  the doc (R3-003). Open, follow-up for T6 (harness generalisation): `l3xm_t3_report.py` writes measured numbers as fixed
  prose in table.md (R3-001) and has dead params (R2-mode-rows-dead-params); `l3xm_t3_rootcheck.py` runs at import
  (R2-rootcheck-module-level, R3-004); `l3xm_t1_ed_lc1.py:62-70` dead SumPrint branch with contradicting comments.
- L9 (2026-11-30, user, **T5**, approved before any IEA-22 number: "Aprobar como está (Recomendado)") Cross-blade
  consistency criterion (S7), verbatim as approved:
  C1 Solver (mismo input): cáscara vs CCX misma malla <= 1 % en todos los modos (estacionados y a rpm nominal) y en cada
  deflexión S-2. IEA-15: máx 0,57 %.
  C2 Malla: cada cantidad de la cáscara converge < 1 % entre N20 y N30 (modal: N15-N20) en cada pala.
  C3 Mismo yaml, viga vs cáscara: cáscara vs BD+SONATA (las dos variantes acotan) dentro de 5 % en masa, 1F/1E/2F/2E
  estacionados y S-2 de carga en punta (LC2/LC3). LC1/LC4 (cargas con peso en la raíz) se reportan con signo; si la cáscara
  resulta más rígida que SONATA en las tres palas, es un rasgo sistemático a atribuir, no ruido.
  C4 Dispersión entre modelos: por cantidad, ¿cae la cáscara dentro del rango [mín, máx] de {BD deck, SONATA-a, SONATA-w,
  ED}? IEA-15 hoy: 2 fuera (2E -3,34 %, LC4 -5,23 %). "Extrapolable" = mismo conjunto de cantidades fuera, con el mismo
  signo, en 22 y 3.4 que en 15.
  Ninguna banda se ensancha; un fallo es un hallazgo.
  Parent reading of C3 "las dos variantes acotan": a quantity passes when the shell is within 5 % of at least one SONATA
  variant. IEA-15 under C1-C4: C1 pass (max 0.57 %); C2 pass for the shell (N15-N30, gmsh-chord-scaled-mesh.md), CCX on N20
  only; C3 pass (mass +1.94/+2.26, 1F +3.09/+3.06, 1E +0.68/+0.85, 2F -0.66/-0.14, 2E -1.08/-0.51, LC2 +0.16/-0.13, LC3
  -4.82/-6.25 %), shell stiffer than SONATA under LC1 (-5.9 %) and LC4 (-9.1 %); C4 out: 2E, LC4.
- L10 (2026-11-30, **T6**, worker mx3yvo8z-8-ant6, SLURM 11764918/27/69, `logs/l3xm/iea15/N20/regression_vs_t123.md`)
  Blade-parametrized harness: `tools/l3xm_blade.py` (per-blade config iea15/iea22/iea34, unsourced values None + reason,
  `scaled_s2_loads` for S5), every l3xm tool takes `--blade` and `--chord-divisions`, output `logs/l3xm/<blade>/N<N>/<channel>/`;
  new runners `l3xm_mass.py`, `l3xm_shell_s1.py` (parity with the S-1 test: max rel diff 0.0), `l3xm_shell_s7.py` (1.1764).
  Regression IEA-15 N20 through the new harness: 191 pairs equal to T1-T3, max |diff| 4.7e-7 m (CCX FRD last digit, 8 vs 16
  threads). L8 advisories fixed (report numbers read from results, no import side effects, dead params/branches removed).
  `tools/tests/test_l3xm_blade.py` 47 passed. Smoke on IEA-22 only (scratch, not table numbers): ED LC1 runs, BD deck modal
  runs once the deck's OutNd 48 is zeroed at p20. Open for 22/3.4: s2 factors (T7/T10), BD parked/mass constants, SONATA,
  S-7 band unverified, IEA-3.4 ED case waits for T9; mode-classifier thresholds calibrated on IEA-15 only.
- L11 (2026-11-30, **T9**, worker mx41i5dc-9-h66s, SLURM 11764977/80-83/87-91, `logs/l3xm/t9/`, `tools/l3xm_t9_*.py`)
  Inputs pinned: IEA-3.4 yaml byte-identical to IEAWindSystems/IEA-3.4-130-RWT fa44294bd2ac0cfe4b8e426f79f709df4588ecab
  (HEAD aacff396 differs only in README); ED main/tower/.fst copied at that commit, BD files match upstream; ED and BD
  converted to the v5 format with format-only changes (`tests/IEA34/reference/openfast/{source.json,v5/conversion.json}`);
  ED parked modal smoke terminates normally (0.8002 / 1.0407 / 2.4291 Hz, smoke only); BD v5 runs. IEA-22: yaml and six
  OpenFAST files byte-identical to 7c3cf5df (`tests/IEA22MW/reference/openfast/source.json`). SONATA (0.3.6, windIO
  validate restrictive=False for unknown control/generator keys): IEA-22 runs (station 0.5 fails, Geom2d trimming; 0.55
  ok; material named `Adhesive`, noadh lookup case-insensitive); ~14 s per station, ~7-10 min per variant per blade.
  **IEA-3.4 finding**: the official 2.1.1 yaml defines TE_reinforcement_PS/SS by `width 0.4` + `defines` with placeholder
  nd_arc arrays (PS start_nd_arc is a YAML alias of a fiber-orientation dict, SS end_nd_arc [1, 1]); SONATA ignores width
  and fails at every station but 0.9. A derived yaml (PS start 0.6, SS end 0.4, as the repo's windIO 2.0 file) runs, but
  its 6x6 at eta 0.55 vs the deck: mass/length 1.34, EA 1.26, K44 1.20, K55 1.14, GJ 1.07 (IEA-22: -8..+1 %). Not
  diagnosed; how our shell mesher reads these anchors is unchecked: first T10 step is the IEA-3.4 shell mass vs deck.
  Parent wired the config (`tools/l3xm_blade.py` IEA34: v5 BD files, ed_case, bd_modal_ed_dat; sonata reason) and made the
  BD modal blade processing leave an existing MODAL DAMPING block (v5 file) as written; 47 tests pass. OpenFAST binary:
  `$SCRATCH/tools/openfast-env/bin/openfast` (tools/openfast-env is not in the checkout).
- L12 (2026-11-30, parent) Native review of e413ce31 (reliability, lineage review-dd89d679b19d7b6d): approved with
  advisories, carried to the tasks that use the code: R3-sonata-stale-cache (`l3xm_t9_sonata.py` skips a station whose .dat
  exists without checking yaml sha / resolution / variant; T8/T10 must key the cache or use fresh output dirs);
  R3-abs-paths-committed-harness (IEA-3.4 ed_0 case files carry absolute repo paths); R3-untested-modal-damping-skip (add a
  test for the v5 MODAL DAMPING branch); R3-tewidth-split-offset (suggestion).
- L13 (2026-12-01, **T7**, parent, SLURM 11765004 (BD static), 11765019-24 (shell A/R N15/N20/N30), 11765026 (S-2 attribution);
  `logs/l3xm/iea22/{convergence,labels,N15,N20,N30}/`, `tools/l3xm_t7_{report,labels,s2_attrib}.py`, `tools/l3xm_mesh_quality.py`)
  Jobs ran on HEAD 96e1127f plus the then-uncommitted `tools/l3xm_blade.py` IEA-22 constants committed with this entry (the
  sbatch `rev` field is empty: no git on compute nodes). Meshes chord-scaled gmsh AR 1, skin mid: N15 34067 nodes, N20 50075,
  N30 98965, all pass the quality gate. **C2 (L9) passes on every quantity**: mass +0.158 / +0.091 %; parked and rated
  1F/1E/2F/2E N15->N20 <= +0.293 % (N20->N30 <= +0.161 %, rated N30 measured after the first table, report regenerated);
  S-2 LC1-LC4 tip N20->N30 <= 0.284 %; S-1 band means N20->N30 <= 0.353 % (principal and load-case); S-7 ratio -0.319 %.
  Mode labels: 12 parked + 12 rated per N, classifier and dominant-direction check agree on all; MAC between meshes >= 0.9957.
  S5 loads: BD deck re-measured (v5 driver p60, scale 1e-4; scale 2e-4 within 4.7e-5, linear), s2_factors = each LC gives the
  IEA-15 BD-deck tip deflection / length: LC1 0.7059 (6.925 m/s^2), LC2 1.0304 (1.0304 MN), LC3 1.0275 (1.0275 MN), LC4
  0.9080 (4.540 kN/m). Rated rpm 7.0611 (yaml; 7.0611 rpm x TipRad 142 m = 105.0 m/s = yaml max tip speed).
  **Finding (reported, no band touched)**: shell N20 vs BD deck at the scaled loads LC1 +3.45, **LC2 +17.24**, LC3 +4.52,
  LC4 +2.42 % (N30: +3.19 / +17.04 / +4.40 / +2.13). Euler-Bernoulli attribution at N20 (same loads, EI(z) of each model):
  shell-EI vs deck-EI beam LC2 +9.01 %, LC3 +9.06 %; the shell FE is 8.6 % more flexible than its own EI beam in LC2 while the
  deck EI beam is within 1 % of the BD driver (LC3 EI beam vs BD driver -16.4 %: the edge case is not EI-only, coupling).
  So about half of LC2 is the shell's lower flap EI in the attributed band and half is a shell flexibility beyond beam
  bending (shear / coupling / section deformation, not yet separated). Not the IEA-15 17 % (that was LC3 vs BD+SONATA, L5):
  which LC carries the large gap differs between blades; T8 (SONATA, CCX) and T11 must explain it. Also open for T8/T11:
  S-7 ratio 1.18 and S-1 GJ band mean -5.4 % (shell vs deck). Harness tests: `tools/tests/test_l3xm_blade.py` 55 passed.
- L14 (2026-12-01, parent, user "si" to "¿Cierro T7 ahora y sigo con T8?") T8 split into three parallel workers with
  disjoint edit surfaces; the parent alone edits `tools/l3xm_blade.py` (workers report constants) and writes the table (T8d).
  Every IEA-22 number uses the T7 mesh configuration: chord-scaled gmsh N20, AR 1, skin mid (C2 passed, L13), and the S-2
  loads are the T7 s2_factors. T8a: key the SONATA station cache on yaml sha256 / mesh resolution / variant (advisory
  R3-sonata-stale-cache, L12) with a test, add the test for the v5 MODAL DAMPING branch (R3-untested-modal-damping-skip),
  then BD deck parked modes + mass, SONATA base and noadh 6x6, BD+SONATA parked modes + mass + S-2 LC1-LC4. T8b: CalculiX
  on the same N20 mesh, parked + rated modes and S-2 LC1-LC4. T8c: ElastoDyn LC1 gravity and parked modes; N/A with reasons
  as on IEA-15 (L4).
- L15 (2026-12-01, parent; workers mx4ngc0r-1-zn0z (T8a) and mx4ngc2k-3-4xeh (T8c); commits 274e152f, 2d11ff9f) IEA-22
  numbers, N20 configuration of L13, loads = T7 s2_factors. **T8a BeamDyn** (OpenFAST v5, p20 parked modal, p60 static
  driver; `logs/l3xm/iea22/bd/iea22/N20/report_bd/results.json`): deck (SLURM 11765213) parked 1F/1E/2F/2E 0.386700 /
  0.519225 / 1.066371 / 1.493473 Hz, mass 82816.3 kg (138.2035 m axis); BD+SONATA base (11765216) -1.99 / -0.60 / -1.90 /
  -1.18 %, mass -1.97 %; noadh (11765218) -1.78 / -0.57 / -1.62 / -1.14 %, mass -2.21 %. S-2 at the scaled loads [m]: deck
  -2.628 / +96.900 / +40.597 / +10.674 (reproduces T7 to 0.0000 %); SONATA base -2.745 / +105.684 / +43.971 / +11.455;
  noadh -2.732 / +105.692 / +44.224 / +11.456. Shell N20 vs BD+SONATA base: LC1 -1.0, **LC2 +7.5**, LC3 -3.5, LC4 -4.6 %
  (LC2 above the C3 5 % band, not attributed). SONATA 6x6 vs deck at six stations (`logs/l3xm/iea22/sonata/
  sixbysix_vs_deck.txt`): EA 0.94-0.97, K44 0.92-0.93, K55 0.91-0.97, GJ 0.97-1.02, mass/length 0.97-0.985 (outliers at eta
  0.897: K44 0.82, K55 0.86, GJ 0.89); noadh within ~1 % of base. SONATA fails at deck station eta 0.034483 (and 0.032;
  UnboundLocalError OriPnt in set_BSplineLst_to_Origin2, not diagnosed); interpolated linearly between 0.030 and 0.036 by the
  L117 rule (`bd_prep/provenance.json`); the other 29 deck stations are direct. R3 advisories closed: SONATA cache keyed on
  yaml sha256 / resolution / variant (stale .dat moved aside), v5 MODAL DAMPING branch tested.
  **T8c ElastoDyn** (SLURM 11765208, `logs/l3xm/iea22/ed/RESULT.md`): LC1 tip at 6.925 m/s^2 -2.855862 m: ED vs BD deck
  +8.66 %, ED vs shell +5.04 %, shell vs BD +3.45 %; parked 1F 0.397955 Hz (+4.99 % vs shell), 1E 0.543376 (+7.38 %), mass
  82427.6 kg (+0.42 %). **ED 2F 3.353 Hz vs shell 1.049 Hz is an artefact of the official BldFl2Sh polynomial**: a Ritz
  solve on the file's polynomials gives 3.42 Hz and tip -4.114 m (the same check on IEA-15 reproduces T1: 1.608 Hz). ED is
  11.4 % more flexible than its own EB beam on IEA-22 (IEA-15: 4.75 % stiffer); ED vs BD flips sign between blades (+8.66 %
  vs -12.58 %), so the ED row is mode-shape-limited on both blades, not a structural reference. N/A as in L4: LC2-LC4, EA,
  GJ, S-7; new: no 2E (one EdgeDOF). Not varied: BldNodes 50, DT.
  Parent: IEA22 `bd_modes_parked`, `bd_mass_kg`, `sonata` (sections None) wired in `tools/l3xm_blade.py`; four tests that
  pinned the pre-T8 IEA-22 state moved to IEA-3.4 (still without SONATA/BD modes) or now pin the new constants; 101 tests
  pass. T8b (CalculiX N20, SLURM 11765198 bigmem) is queued (Priority); its worker timed out waiting and its code edits
  (`tools/l3xm_t3_{ccx,report}.py`, `tools/tests/test_l3xm_t3_ccx.py`) stay uncommitted until the run is post-processed.
- L16 (2026-12-01, user: "si haz eso" to the offer to attribute the IEA-22 LC2 shell-only flexibility by comparing the
  shell deflection profile with its EB beam along the span; T12, S8). Parent map (explorer mx4pvixd-4-v9ef): the shell
  EI(z) of `l3xm_t7_s2_attrib.py` is the tangent-frame curvature EI of a separate 1 MN tip-load solve
  (`sectional.py:298`, `_ei_tangent_frame` :428, rigid rotation `station_rigid_rotation` :122), so an EB beam with that EI
  recovers only the bending part (int theta dz); the FE deflection also holds shear (w' - theta) and root/tip effects. The
  LC2 nodal fields are on disk (translations only): `$SCRATCH/tmp/l3xm/{iea22,iea15}/N20/shell_static_fields.npz` key LC2,
  node order = `C.build_mesh(run)` coords. The EB integral uses L = blade_length_m as the arm with EI held constant
  outside the station span; the shell EI/deck EI ratio collapses to 0.09-0.27 in the last ~3 m and dips to 0.60 near z 6.
- L17 (2026-12-01, **T12**, worker mx4pzb3b-5-0uzx, `tools/l3xm_t12_lc2_profile.py`, `logs/l3xm/{iea22,iea15}/N20/
  lc2_profile/`; read-only on the T7/T6 LC2 fields, no SLURM) Decomposition of the shell LC2 deflection w(z) into bending
  w_bend = int theta dz (theta = -rot_x of the all-node rigid fit, sign measured -1 on both blades) and shear w - w_bend.
  Load check: nodal force sum pure +Y (1.0304 MN / 1 MN), ring uy recomputed equals s2_shell to 6 digits.
  | blade | FE ring tip | EB (shell EI) | w_bend at last S-1 station | w_shear there | FE vs EB |
  | IEA-22 | 113.604 m | 104.599 m | 102.945 m (z 137.46) | 3.320 m (3.1 %) | +8.6 % |
  | IEA-15 | 85.086 m | 77.245 m (computed here, 4.5 min) | 73.450 m (z 115.80) | 2.564 m (3.4 %) | +10.2 % |
  The theta integral reproduces the EB beam of the same shell EI (-1.6 % / +0.3 % IEA-22, -4.9 % / -2.0 % IEA-15 on S-1 /
  all bays). The excess over EB accumulates in the outer 15 % of the span on both blades (0.85-1 L holds 95-101 % of the
  shear and 52-57 % of the bending); inboard of 0.5 L the shear is slightly negative (-0.15 / -0.17 m, ~0.15 % of w,
  unexplained beyond rotation-fit resolution). In the last 1-1.5 m (chord -> 0) theta is erratic, so the all-bays tip shear
  (7.9 / 8.6 m) is an upper bound. The spec's check "last-station w within 1 % of the ring tip" fails on the S-1 stations
  (-6.46 / -10.66 %) because the last S-1 station is 0.35 / 1.2 m short of the tip where the slope is ~13 / 4 m/m (the ring
  profile interpolated there agrees to 0.000 %); it passes on all bays (-0.68 / -0.92 %). Parent accepts the explanation.
  **Reading**: the shell-over-its-own-EB excess is not IEA-22-specific (+8.6 % vs +10.2 %, same place, same sign); it is a
  tip-region effect of the concentrated tip load on a vanishing section, which BeamDyn (point load on a beam node) does not
  see. So the LC2 difference between blades (shell vs BD+SONATA +7.5 % on IEA-22, +0.2 % on IEA-15) must come from the
  EI side: shell EI vs SONATA EI, which differs between the blades (not yet measured station by station; next diagnostic).
  Consequence for C3: LC2 compares a shell under a tip-ring load with a beam under a nodal load; the tip-region term
  (~9-10 % on both blades) is part of every shell-vs-beam LC2/LC3 number. Not a band change: recorded as a finding.
- L18 (2026-12-01, **T8b**, worker mx4ngc1q-2-ic51 timed out while its job queued; parent post-processed. SLURM 11765198,
  rev 362c4349, `logs/l3xm/iea22/N20/ccx/job_logs/report_ccx.log`) CalculiX S8R/S6 composite on the T7 N20 mesh (identity
  line checked against `s2_shell/result.json` before running, new `--expect-mesh` guard): shell/CCX parked 1F/1E/2F/2E
  -0.005 / -0.076 / -0.001 / -0.056 %; rated 7.0611 rpm +0.004 / -0.344 / -0.085 / **-1.317 %**; S-2 LC1-LC4 +0.001 /
  +0.028 / +0.088 / -0.003 %; MAC >= 0.9994 per family; whole-field max rel diff <= 7.1e-3; CCX force balance <= 6.2e-4;
  LC1 CCX reaction/g 81 976 kg vs shell mass 82 085.6 kg (-0.134 %, the IEA-15 -0.20 % pattern). **C1 fails on rated 2E
  (-1.317 % > 1 %)**; IEA-15 rated 2E was -0.35 % (L6). Not diagnosed: both models are linear about the centrifugal
  preload (shell K + K_G + K_SP, CCX CENTRIF + PERTURBATION); candidates are the spin-softening / geometric-stiffness
  treatment of edge modes at the larger IEA-22 radius. The tip-flap LC2 excess over the shell's EB beam (L17) is confirmed
  by CCX (113.572 vs 113.604 m): it is shell kinematics, not a solver artefact. Slurm warned that the inherited TMPDIR did
  not exist; the script sets its own TMPDIR under $SCRATCH/tmp, run unaffected.
- L19 (2026-12-01, **T8d**, worker mx4qproq-6-2d9c) IEA-22 section and "IEA-22 vs criterion" subsection added to
  `docs/validation_cross_model.md`, every number read from the result files (no Log-vs-file disagreement; three evidence
  files are stale on one cell each because the BD deck ran after them: `ed/RESULT.md`, `ed/compare.md`, `N20/mass/table.md`).
  Under L9: C1 fails rated 2E -1.317 %; C2 pass (shell; CCX N20 only); C3 fails LC2 +7.49 % (both SONATA variants), LC1/LC4
  shell stiffer than SONATA; C4 out set {parked 1E, parked 2E, LC2} vs IEA-15 {2E, LC4}: only 2E common. Not filled, with
  reasons in the doc: ED rated modes, ED EI, S-1/S-7 for CCX and BD+SONATA, BD rated, L5 one-way rows, xlsx mass. Open:
  the S-1 rows show principal and load-case references because the IEA-15 row's reference was not identifiable. T8 closed.
- L20 (2026-12-01, user "si" to running both diagnostics in parallel before T10) T13 (S9) and T14 (S10) launched as two
  workers with disjoint surfaces. Review note: RDD inspect offered START on the whole accumulated branch range since
  3f637b90 (~200 paths); START stopped with lens_context_budget_exceeded, no authority created; per-commit assess of this
  feature's commits was reviewDue false. Splitting the branch for review or disabling RDD is the user's decision (reported).
- L21 (2026-12-01, parent; **T13** worker mx4rny6f-7-93cu, `tools/l3xm_t13_ei_sonata.py`, `logs/l3xm/{iea15,iea22}/N20/
  ei_sonata/`; **T14** worker mx4rzg7b-8-fofw, SLURM 11765334, `tools/l3xm_t14_rated2e.py`, `logs/l3xm/iea22/t14/`)
  **T13 axes**: shell EI = tangent-frame |M|/kappa about untwisted global-derived axes; deck/SONATA `ei_*_ec` = principal
  elastic-centre EI (eigenvalues of K[3:5,3:5] - k k^T / K33). Past 0.2 L the load-case column agrees with the principal one
  to <= 0.6 %, inboard up to 10 % (inboard bands frame-uncertain). Band means shell/SONATA-adh flap (IEA-15 / IEA-22):
  0.2-0.5 1.144 / 1.070, 0.5-0.85 1.068 / 1.046, 0.85-1 1.054 / 0.843; SONATA is 6-7 % softer than the deck in flap on both.
  Chain FE_shell / BD_SONATA = (FE/EB_shell) x (EB_shell/EB_SON) x (EB_SON/BD_SON) (algebraic identity, checks inputs):
  IEA-15 LC2 adh +10.15 / -5.47 / -3.81 = +0.16 %; IEA-15 LC3 adh +7.59 / -4.78 / -7.10 = -4.82 %; IEA-22 LC2 adh +8.61 /
  +0.73 / -1.75 = +7.49 %; IEA-22 LC3 adh +14.63 / -0.74 / -15.19 = -3.50 %. **S9 answer**: the IEA-15 LC2 agreement IS a
  compensation: the shell tip-region excess (+10.2 %) is cancelled by a stiffer shell flap EI over 0.2-0.85 L (-5.5 %) and by
  BeamDyn's own tip above its EB beam (-3.8 %). On IEA-22 the stiffer mid-span shell EI (-3.96 m) is cancelled by the
  shell-EI collapse in 0.85-1 L (+4.62 m, the L16 extraction artefact at the vanishing tip), so the excess shows. LC3 on both
  blades: shell excess vs BeamDyn-over-EB residual (-7 % IEA-15, -15 % IEA-22; coupling, not measured). Interpretation: the
  shell-vs-beam S-2 tip numbers are a sum of three terms of 4-15 % each with blade-dependent signs; a small net difference
  is not evidence of agreement.
  **T14** (IEA-22 N20 rated_noKSP, mesh identity equal to s2_shell): shell parked vs CCX <= 0.08 % per family on both blades;
  under rotation, in units of f_rot^2, the shell K_SP term is -0.97 (IEA-22) / -0.96 (IEA-15) on 2E, as a pure in-plane mode
  should; CCX does carry spin softening (measured: implied strength 0.89 / 0.94; the `l3xm_t3_ccx.py` docstring said
  otherwise and is corrected). Removing K_SP closes ~23 % of the IEA-22 2E gap; CCX/noKSP is still +1.02 %. Mode identity
  (MAC >= 0.9999, runner-up <= 0.57) and mesh (N20->N30 <= 0.16 %) excluded. Remaining: a centrifugal-stiffening (K_G-type)
  difference specific to edge modes 2E (CCX 2.2x the shell K_G on IEA-22, 1.6x on IEA-15; 1F/1E/2F 1.02-1.07x; 3E same
  pattern). C1 stays failed (-1.317 %). Interpretation, untested: CalculiX expands shells to 3D and may carry through-thickness
  / rotary-inertia centrifugal terms the shell's membrane K_G and translational K_SP lack; a discriminating run needs a
  K_G- or rotary-inertia-isolating variant (not run). 136 harness tests pass.
- L22 (2026-12-01, user "ok vamos con eso" to starting T10) T10 split in order, each gated by the previous: T10a decides
  whether the shell mesh of the official IEA-3.4 yaml is a faithful reading of its TE_reinforcement (L11 finding: width 0.4
  + placeholder nd_arc arrays; SONATA fails on the official file; a derived yaml runs but its 6x6 at eta 0.55 differs from the
  deck by mass/length 1.34, EA 1.26, K44 1.20, K55 1.14, GJ 1.07). If the official file cannot be meshed faithfully, which
  yaml the IEA-3.4 numbers use is a user decision, asked before T10b.
- L23 (2026-12-01, **T10a**, worker mx4tbvgm-9-odmm, `tools/l3xm_t10a_tewidth_gate.py`, `logs/l3xm/iea34/t10a/`, login
  node, no SLURM) **Our shell mesher ignores windIO `width` / `defines`**: only explicit nd_arc arrays are read
  (`src/aeroelast/models/blade/windio.py:3, 56-80`; `width` reaches only the legacy NuMAD keypoints,
  `yaml_to_blade.py:751-766`). On the official IEA-3.4 yaml the placeholder arrays (PS start = alias of a 0.0
  fibre-orientation grid, SS end [1, 1]) make both TE reinforcements span the whole perimeter, silently (no error).
  windIO 2.1.1 schema: `width` is metres of anchor arc (`turbine_schema.yaml:373-386`), confirmed by the yaml's own LE and
  spar-cap anchors ((end-start) x perimeter / width = 0.999-1.007). Shell N20 mass (deck 14 424.0 kg, ED file 14 576.9 kg):
  official as read 20 671.6 kg (+43.3 %); T9 derived (0.4 taken as nd) 18 143.5 kg (+25.8 %); width honoured as 0.4 m of arc
  about the TE (`width_m`) 14 250.6 kg (-1.20 % deck, -2.24 % ED; bands eta 0.1-0.8 -6.8..+3.7 %). Mesh identities: official
  29815 nodes (cache 83858b2d), derived 30129 (b9d1108f), width_m 29426 (bd2cac2d). T9's SONATA 6x6 mismatch (mass 1.34, EA
  1.26 at eta 0.55) is consistent with the same nd misreading (not re-run). The yaml reading for IEA-3.4 is a user decision
  (L22). Possible mesher change (honour `width`, or fail on placeholder arcs that conflict with it) not made: user's call;
  IEA-15/IEA-22 use explicit arrays (unaffected by this path; IEA-15 arrays wider than its declared width is a known finding).
- L24 (2026-12-01, user answers to the parent's two questions after L23) "Ancho en metros (Recomendado)" (S11) and "Que
  falle con un error (Recomendado)" (S12). T10b (S11) and T15 (S12) launched as parallel workers with disjoint surfaces.
- L25 (2026-12-01, parent) **T15** (commits 03ed4f65, 8aba3125): `normalize_windio` raises `WindIOWidthError` when a
  layer's own-width median ratio |end-start| x P / width is outside 0.25..4 (IEA-15 medians 1.000-1.019, IEA-22
  0.993-1.037, IEA-3.4 official TE 16.4); BEM aero loading opts out (it reads no layers), `yaml_to_blade` takes an explicit
  opt-out used only by the T10a tool; mesh reproducibility test meshes IEA-3.4 from the tracked width_m yaml. IEA-15 / IEA-22
  / width_m mesh identity and geometry hash identical before/after. `check.sh full --only` (7 files): 1 failed (known red
  `test_the_grid_and_the_tear_do_not_move_the_section_geometry`), 55 passed, `check[full]: OK`; one known-red now passes
  (`test_blade_section_frame_tear.py::test_section_frame_invariants_per_station`, not re-recorded: T15 is a no-op for its
  IEA-15 input). Independent verify (mx4xj95h-e-jrg5): S12 clauses 1-4 pass; one test-path defect (gitignored yaml) fixed in
  8aba3125 and re-run with the log copy hidden (18 passed). Assess: high (item 3, escalated), review due.
  **T10b** (worker mx4v1lne-b-t6h3 / mx4verbs-c-e29j; SLURM 11765403 failed, 11765415, 11765406/12/07/08/14/09/17/25/38/74/77)
  IEA-3.4 on the width_m yaml (S11). BD deck static re-measured: LC1 -1.0211342, LC2 +198.61298, LC3 +61.108479, LC4
  +7.9792790 m (scale 2e-4 within 3.9e-4); s2_factors LC1 1.176699, LC2 0.223052, LC3 0.303730, LC4 0.611569. Harness fix:
  `tools/bd_static_reference.py` inserts MODAL DAMPING only when absent (IEA-15/22 generated files byte-identical, tested).
  Rated 11.6339 rpm x TipRad 64.9085 = 79.08 m/s (< yaml limit 80: a bound, not an equality). Meshes N15 16765 / N20 29426 /
  N30 66173 nodes, all pass the gate. **C2**: mass, parked + rated 1F/1E/2F/2E (<= 0.180 % N15->N20), S-2 LC1-4 (<= 0.234 %
  N20->N30), S-1 EI flap/edge/EA/mass (<= 0.567 %) pass; **fails: S-1 GJ band mean (+2.21 / +2.43 % N20->N30, -16 % N15->N20,
  per-station |error| 30-46 %) and S-7 ratio (1.688 / 1.712 / 1.778, +3.82 % N20->N30)**: torsion is not converged on this
  blade at N30; no band widened, cause not investigated. Labels: 1F/1E/2F/2E identical at every N, MAC >= 0.99993.
  **S-2 shell vs BD deck (N20)**: LC1 +9.92, **LC2 +31.33**, LC3 +9.34, LC4 +6.72 %. LC2 attribution: shell-EI EB beam
  +35.2 % over the deck-EI beam; shell FE +8.1 % over its own EB (IEA-22 +8.6, IEA-15 +10.2: the tip-region term again);
  shell flap EI / deck 0.54-0.81 at z 2.7-11.4 m and 0.24-0.9 beyond z 51 m, ~1.0 mid-span. Whether the yaml or the deck
  carries that difference needs SONATA on the same yaml (T10c). Mesh cache keys changed mid-campaign with T15's digest; the
  cached arrays were compared identical (N15, N20).
- L26 (2026-12-01, parent) Native review of T15: the whole-branch range and the T15+T10b range stopped with
  lens_context_budget_exceeded; the 9-file T15 range (4513ee6d..8aba3125, linked worktree) reached START and its consent
  was resolved by the host UI as `declined_this_candidate` (consent screen reported 873 files / 149 680 lines, i.e. the
  whole branch, not the 9-file range). Candidate-scoped decline respected; T15 stands on the independent verify (L25).
  T10c launched as three workers like T8 (BeamDyn deck + SONATA x2 on the width_m yaml; CalculiX N20; ElastoDyn). Rule 9:
  IEA-3.4 torsion (S-1 GJ, S-7) is not converged at N30 (L25), so no torsion number is compared on this blade.
- L27 (2026-12-01, parent, new session; L26 workers ended with their session) T10c reconciled from
  `logs/l3xm/iea34/`. **(a) BD + SONATA done**: `bd/iea34/N20/report_bd/table.md`; SONATA base and noadh 21/21 stations ok.
  Unit-load S-2 and parked modes, deck / adh / noadh: 1F 0.756966 / -1.34 / -0.72 %, 1E 0.992149 / -1.43 / -2.00 %,
  2F 2.270779 / -1.47 / -0.75 %, 2E 3.079039 / -1.33 / -2.02 %, mass 14424.0 kg / -2.39 / -3.10 %, LC1 +2.42 / +1.17 %,
  LC2 +1.19 / +1.22 %, LC3 +3.21 / +6.96 %, LC4 +2.26 / +2.30 %. Deck column equals T10b's constants. SONATA on the same
  yaml is within ~1-7 % of the deck, so the shell's LC2 +31.33 % over the deck (L25) is not explained by the deck alone (to
  settle in T10d). Earlier BD failures: group scratch quota (Errno 122, truncated `.lin`), retried. **(c) ED done**
  (`ed/RESULT.md`): LC1 at g 11.5434 -1.049927 m (-20.51 % vs shell, -12.62 % vs deck), 1F 0.800204 (+11.95 % vs shell),
  1E 1.040741 (+10.39 %), 2F 2.429122 (+10.93 %), mass 14576.9 kg; BldFlexL readings committed in 403fe725 (17 tests pass).
  **(b) CCX**: S-2 done (11765524, rc 0): ring tip LC1 -1.297813, LC2 +57.8779, LC3 +19.9912, LC4 +5.1408 m. Modal
  parked/rated OOM-killed (rc -9); resubmitted as 11765548 (bigmem, 32 tasks), pending at 16:34. Stray
  `anbax_BAR00.txt` (SONATA run from the repo root) deleted.
- L28 (2026-12-01, user, after the parent offered to start the IEA-3.4 table with the measured numbers, leaving gaps
  only for the CalculiX modes, including the analysis of why the shell gives +31 % in LC2 against the deck) "haz eso".
  T10d launched as one worker: IEA-3.4 section of `docs/validation_cross_model.md` in the IEA-22 format, CCX modal cells
  marked pending (11765548), T13 shell-EI-vs-SONATA chain (and T12 LC2 profile) extended to IEA-3.4 for the LC2 reading;
  no torsion number compared (L25/L26).
- L29 (2026-12-01, parent; worker mx54fq4b-2-chy5, SLURM 11765650 / 11765672 dev, commit 9fa9e8c3) **T10d**: IEA-3.4 section of
  `docs/validation_cross_model.md` in the IEA-22 format; CCX modal cells and C1-modal "pending (11765548)". S-2 compared at
  the scaled loads (BD `s2_tip_at_scaled_load_m`; the % equal the unit-load ones). **LC2** (`N20/ei_sonata/table.md`,
  `N20/lc2_profile/`): shell / BD SON-a +29.79 % = FE/EB_shell +8.11 x EB_shell/EB_SON +33.49 x EB_SON/BD_SON -10.07 %
  (SON-w +29.74); IEA-15 +10.15 / -5.47 / -3.81, IEA-22 +8.61 / +0.73 / -1.75. The EI side carries it: 13.01 of the
  13.50 m EB excess is in 0.85-1 L (11.8 m beyond z 58 m), shell/SON-a flap EI 0.630 in that band (last stations
  0.554..0.245); inboard 0-0.2 L 0.78-0.82 (+0.81 m); SONATA flap EI agrees with the deck (0.97-1.02), so the deficit
  is the shell's. Shell mass per band vs SONATA -1.1..+4.0 % (no missing layer); cause (placement, section distortion,
  extraction at the vanishing tip) untested, mesher unchanged. The -10 % BD residual is ~half the EB grid (shell stations
  end 0.47 m short) and ~half BD over its own EB. **C1 fails on S-2**: shell vs CCX LC1 +1.77, LC3 +1.52, LC4 +1.30, LC2
  +0.52 % (field 2.2-2.9 %; IEA-22 tip <= 0.088 %, field <= 0.71 %), cause not diagnosed. C2 fails on torsion only. C3 fails LC2; LC3 +5.94 /
  +2.23 passes via SON-w; LC1 +7.33 / +8.65 and LC4 +4.35 / +4.32 % shell softer than SONATA (opposite sign to IEA-15/22).
  C4 out on 8/9: all four parked modes below (-2.1..-5.6 %), LC1-LC4 above; mass inside. Log-vs-file: L25 "0.54-0.81 at
  z 2.7-11.4 m" reads 0.84 / 0.91 at z 8.6 / 9.9 m in the file. Stale: `tools/l3xm_blade.py` IEA-3.4 todo strings.
  Assess medium, review not due.

- L30 (2026-12-01, parent) Native review of b8dff553..35867656 (T10d; lenses readability, reliability): approved and
  acknowledged (lineage review-a2204dfe25b7390e, authority burned). Non-blocking findings applied: L29 mixed IEA-22 metrics
  (now tip <= 0.088 %, field <= 0.71 %, as in the doc); t13 `--mass-profile` + `--reuse-shell` is now an argparse error
  (test added, 4128de67). Left as suggestion: move the mass-profile branch out of main().
- L31 (2026-12-01, user, answering the parent's question "¿Investigamos la causa antes del veredicto, o lo cerramos
  documentándolo como hallazgo?") "so claro" (read by the parent as "sí, claro": investigate first). S13 / T16 added;
  T11 waits for T16 and the CCX modal (11765548).
- L32 (2026-12-01, parent; worker mx567c15-3-u1ax, SLURM 11765756 / 11765764 / 11765787 dev, commit 245d5531;
  `logs/l3xm/iea34/t16/SUMMARY.md`) **T16 (a) done**: the 0.85-1 L shell/SONATA flap EI 0.590 (geom. mean; 0.630
  arithmetic) = reference sampling 0.738 x section 0.987 x extraction 0.842 x FE response 0.961 (exact per station).
  Sampling: the 21-station deck/SONATA interpolated linearly at the shell stations; SONATA at 19 extra stations in
  0.9-0.995 eta is 18-26 % lower (2-5x at the last two). Extraction: S-1 on a perfect beam with the mesh's own CLT EI reads
  0.842 of it in the band; station 58.7 m straddles the cap/web end at z 59.2. Excluded by measurement: missing/misplaced
  layer and section geometry (plane-cut CLT of the mesh vs SONATA at the same 40 stations: flap 0.97-1.17 for z >= 53,
  chord 1.00 +- 0.01), mesh resolution. LC2 EB tips (m): deck-21 42.5, SONATA-40 linear/log 48.3/50.1, CLT of mesh 49.3,
  shell extracted 53.8, FE shell 58.18, FE CCX 57.88: the "+30 %" is ~+14-18 % reference sampling and ~+18-20 % FE over
  its own beam (T12 tip term). Root side finding: 0-0.2 L FE section softer than CLT (0.72 / 0.83), in both codes.
  IEA-22 tip collapse also mostly sampling (not separable: SONATA only at deck stations). **T16 (b) partial**: excluded
  mesh identity (cache bd2cac2d vs 065dda06 arrays identical), deck/laminate translation (30 209 elements, 22 432 sections,
  every ply), load/BC, shear-correction factor (bit-identical; mitc4.rs:704), thick shell alone; CCX S4/S3 unusable
  (100-145 % off). The gap is S8R 5-8 % stiffer than MITC4 in flap EI in 0-0.2 L (IEA-3.4 only). Open: transverse-shear
  laminate treatment, nu13/nu23 translation (writer sets nu13 = nu31), soft balsa core (G 16.7 MPa) with 48-65 mm root
  laminates (hypothesis). Proposed next run: CCX LC1 with nu13 = nu23 = nu12. No mesher change suggested.
  **CCX modal done** (11765548, rc 0, 15 min): shell/CCX parked 1F -1.033, 1E -1.856, 2F -0.731, 2E -1.443 %; rated
  1F -0.973, 1E -1.889, 2F -0.727, 2E -1.520 %; MAC >= 0.9995 same family; CCX LC1 |RF|/g 14 230.0 vs shell 14 250.6 kg.
- L33 (2026-12-01, parent; workers mx57n2a6-4-is2r (doc) and mx57n2bo-5-2tyf (T16b), SLURM 11765796-11765836 dev, commit
  13209281; `logs/l3xm/iea34/t16b/SUMMARY.md`) IEA-3.4 section: CCX modal cells filled (CCX vs deck parked -4.58 / -3.18
  / -2.86 / -4.11 %; C1 fails on 5 of 8 modes and 3 of 4 S-2; CCX also below every beam model on all parked modes),
  reading 8 (T16). **T16b**: the shell/CCX gap is CalculiX's 3D through-thickness law (S8R expanded to solids; E3, nu13,
  nu23 enter in-plane stiffness) acting on IEA-3.4's nu = 0.49 materials. LC1 gap +1.769 %: nu13 = nu23 = nu12 +2.167 %,
  core G x10 both models +1.760 %, E3 x1e-3 all materials -0.441 % (x1e-4 identical), core only +1.064, non-core only
  -0.046 %; shell insensitive (<= 0.03 %). Hypotheses nu-translation and transverse shear excluded. Remainder 0.44 %
  (shell stiffer than plane-stress CCX) untested; lead: root-region mesh (shell LC1 N20->N30 +0.23 %, CCX N30 not run).
  Worker's 0.85-1 L L32 wording corrections recorded in the doc's log-vs-file paragraph (sampling factor per station
  1.02-1.25 at z 57.6-59.5 m and 0.20-0.77 beyond; CLT/SON 0.471 at z 59.22 m; chord outliers 1.034 / 1.054). Open for the
  user: write E3 plane-stress-equivalent in the CCX reference deck (would change IEA-15/22 CCX references; first measure
  E3-soft CCX on IEA-22 / IEA-15).
- L34 (2026-12-01, user, answering "¿Qué hacemos con la referencia de CalculiX antes del veredicto entre palas (T11)?")
  "Medir primero en IEA-22/15 (Recomendado)" (option text: "Corro CalculiX con E3 de tensión plana en IEA-22 e IEA-15 (LC1,
  unos minutos cada una, sin cambiar nada de producción) y con eso decidimos."). T17 launched.
- L35 (2026-12-01, parent; worker mx59yxfa-6-c26d, SLURM 11765912/21/34/44/55/57 dev, commit ba230cf8;
  `logs/l3xm/{iea22,iea15}/t17/SUMMARY.md`) **T17**: CCX baseline rerun on the current N20 meshes (cache keys changed,
  counts/sizing identical) is bit-identical to the stored CCX fields (max |d| 0.0 m), so one mesh configuration throughout.
  shell/CCX base -> E3 x1e-3: IEA-22 LC1 +0.001 -> -0.068 %, LC2 +0.028 -> -0.337 %; IEA-15 LC1 +0.034 -> -0.003 %, LC2
  -0.568 -> -0.761 %; IEA-3.4 LC1 +1.769 -> -0.441 % (L33). Under E3-soft every measured pair is within C1's 1 %, all with
  CCX slightly stiffer. IEA-15/22 carry almost no nu ~ 0.49 material of structural weight (IEA-15 adhesive only; IEA-22
  biax nu12 0.688 factor 1.19-1.29), IEA-3.4 has biax/paint/adhesive/balsa/foam nu 0.49 (factor 13). Not compensation:
  the IEA-22/15 agreement does not need the 3D law. Separate finding: root bands 0-0.2 L stay 0.3-3.4 % apart on both
  blades in both states. LC3/LC4 and N30 not run. Open for the user: write plane-stress-equivalent E3 in the CCX reference.
- L36 (2026-12-01, user, answering "¿Cambiamos la referencia de CalculiX?") "Sí, E3 de tensión plana (Recomendado)" (option
  text quoted in S14). T18a launched; T11 waits for T18b.
- L37 (2026-12-01, user, after T18a stopped with interaction_required: the material writer is
  `src/aeroelast/core/mesh/io/writers.py`, used by the FSI runner export (`runner.py:349`), ~20 parity/benchmark tests and
  ~25 tools) "Opción en el writer, solo L3 la usa (Recomendado)" (option text: "Agrego through_thickness='plane_stress'|'3d'
  al writer con default '3d' (nada más cambia) y la campaña entre modelos la pide explícita. Migrar paridades y runner queda
  para después, medido."). S14 scope: writer keyword, default '3d'; only the l3xm cross-model campaign opts in.
- L38 (2026-12-01, parent; worker mx5c5abf-7-b555 / mx5cc8mp-8-3d2r, commit b573879d) **T18a**: `write_ccx_mesh(...,
  through_thickness="3d"|"plane_stress")`, default "3d" byte-identical (golden SHA-256, five fixtures); "plane_stress"
  scales E3 by 1e-3 in all four E3-writing branches, nu13/nu23 unchanged; `l3xm_t3_common.deck_prefix` defaults to
  "plane_stress", `l3xm_t16b_variants` base pinned to "3d"; writer plane_stress cards = t16b e3_soft rewrite byte for byte.
  Consumer map: runner.py:349 export, ~20 tests, ~25 tools (none moved: default unchanged). check.sh full --only (6 files)
  82 passed; quick 75 passed 1 xfailed. Native review (risk, reliability; escalated item 3) approved, lineage
  review-15b573670d46c0e7 burned; advisory: other `deck_prefix` callers (l3xm_t3_ccx, l3xm_t16_ccx_gap) now get plane
  stress silently — intended for the T18b rerun; t16_ccx_gap compares plies without E3. T18b launched.
- L39 (2026-12-01, parent; T18b worker mx5cpty6-9-44d0 timed out waiting on SLURM, chain finished by the parent's driver
  `logs/l3xm/t18b_driver.sh`; doc worker mx5gyscx-a-tmd0; commits aecfe01d, 6d8682d8) **T18b**: plane-stress CCX on all three
  blades, N20 (`logs/l3xm/<blade>/N20/ccx_ps/`; IEA-3.4 11766007/24/36/52, IEA-22 11766008/53/54/57, IEA-15
  11766072/100/102/130, all rc 0). Max |shell/CCX| 3D -> plane stress: IEA-15 parked 0.077 -> 0.142, rated 0.347 -> 0.270,
  S-2 0.568 -> 0.761 %; IEA-22 parked 0.076 -> 0.051, rated 1.317 -> 1.220 (2E), S-2 0.088 -> 0.337 %; IEA-3.4 parked
  1.856 -> 0.631, rated 1.889 -> 0.502, S-2 1.769 -> 0.866 %. C1: IEA-15 pass, IEA-22 fails on rated 2E only (-1.220 %,
  T14 K_G-type stands), IEA-3.4 passes 12/12 (was 5/8 modes + 3/4 S-2 failing). LC1/LC2 equal L35. With plane stress the
  shell is stiffer than CCX on every IEA-3.4 pair. **Correction to L35 (and to the parent's L35 question text)**: negative
  shell/CCX S-2 means the shell deflects less, i.e. CCX is the slightly MORE flexible model, not "slightly stiffer".
  Doc also corrected a pre-existing IEA-3.4 bullet (CCX 3D was above, not below, the shell on all eight modes). Open, not
  located: whole-field max difference 1.4-2.7 % vs tip gaps <= 0.87 % (IEA-3.4 LC2-4, IEA-15 LC2); T16 ei_fields (0-0.2 L
  S8R vs MITC4) was on 3D fields, not redone. T11 next.
- L40 (2026-12-01, parent; worker mx5hczvg-b-pxsg, commit 76aa6b33) **T11 verdict** (`docs/validation_cross_model.md`
  "Cross-blade verdict"): criterion C4 of L9 (same out-set, same sign, every blade) **NOT MET**. Out sets: IEA-15 {2E below,
  LC4 below}, IEA-22 {1E below, 2E below, LC2 above}, IEA-3.4 {1F, 1E, 2F, 2E below; LC1-LC4 above}; only 2E below is
  common; LC4 changes sign. C1 (plane-stress CCX) passes on IEA-15 (0.761 %) and IEA-3.4 (0.866 %), fails on IEA-22 rated
  2E -1.220 % only. C2 passes except IEA-3.4 torsion. C3 fails LC2 on IEA-22 (+7.49) and IEA-3.4 (+29.79; mostly beam
  reference sampling + extraction, T16). L9's LC1/LC4 clause: shell stiffer than SONATA on IEA-15/22, softer on IEA-3.4, so
  no systematic feature. Transfers: CCX agreement on S-2 and parked modes, shell mesh convergence (except IEA-3.4 torsion),
  mass within 5 %, 2E below the beam range. Does not transfer: the shell's position inside the beam-model range and LC2 vs
  SONATA. Doc fixes: stale "not measured" for T13 (IEA-15/22 readings) and header S1-S14/T1-T18. Note: the C3 parent
  reading is lenient (both-variant reading would also fail IEA-15 LC3 -6.25 vs SON-w and IEA-3.4 LC3 +5.94 vs SON-a).
- L41 (2026-12-02, user, answering "¿Qué hacemos ahora?" after the T11 verdict) "Diagnosticar IEA-3.4 primero
  (Recomendado)" — option text: "Es la pala atípica (todos los modos abajo, LC1-LC4 arriba, torsión sin converger). Ver si
  es la entrada o la referencia antes de dar el veredicto por cerrado." Recorded as S15; T19 opened.
- L42 (2026-12-02, parent; worker mx5nn0aw-1-08p1, SLURM 11766194/96/200/201/203/204/205 dev, commit 91f53739)
  **T19** on N20 (cache 065dda06aad3fc05, convergence = C2 study): the gap is **not in the 3D input** (plane-cut section
  not softer than SONATA over 0.2-0.85 L; BD with the mesh EI is +1.9..+3.3 % on modes, -1.7..-4.4 % on tips vs SONATA;
  twist sign, units, EC offsets 0.055 m RMS, mass/EA 0.98-1.06, geometry +-3 %, no mesh tear all excluded). Chain shell
  FE / BD SON-a 21 st = sampling x input x FE-beyond-section: 1F -4.29 = -0.69 x +1.89 x -5.41; LC2 +29.79 = +13.70 x
  -1.69 x +16.11 (parent re-multiplied both: identity holds). Reference sampling: SONATA 40 st vs 21 st LC2 +13.7 %,
  modes -0.5..-1.3 %. FE beyond its section lives in 0-0.2 L (FE flap EI 0.48-0.66 of its own CLT at z 2.7-7.1 m, pure
  moment = tip force, non-plane-section warping relaxing with distance from the clamp; root-clamp end effect untested)
  carrying the modal gap and LC1/LC4, and in 0.85-1 L carrying LC2. Torsion: scaling GJ x0.584 moves modes <= 0.36 %,
  LC1/2/4 <= 0.05 %, LC3 +1.43 % -> N30 torsion non-convergence does not bear. Open: cause of the root-region FE-vs-CLT
  deficit; +-2.3 % modes / 3.4-4.3 % tips unattributed. Doc header bumped to S15/T19; cross-blade verdict text not
  updated for T19.
- L43 (2026-12-02, user, answering "¿Cómo seguimos?" after T19, whose options were "Actualizar el veredicto y cerrar L3
  (Recomendado)", "Probar el efecto de borde en la raíz" and "Las dos, en orden") "Las dos, en orden": option text
  "Primero el veredicto con la referencia de 40 estaciones y después T20 sobre la raíz." Recorded as S16 (T21, done
  first) and S17 (T20).
- L44 (2026-12-02, parent, commit e0e5ab88; check.sh quick 75 passed, 1 xfailed) **T21**: verdict unchanged (C4 NOT MET,
  read on the 21-station references as written). Sensitivity row added for IEA-3.4 from `logs/l3xm/t19/bd/report/table.md`
  (son40 -> shell FE): C3 1F -3.62, 1E -3.07, 2F -0.86, 2E -3.16, LC3 +3.77 pass, LC2 +14.14 fails, LC1 +5.87 / LC4 +3.32
  softer; C4 keeps 8 of 9 out with the same signs (son40 sets the limit on 1F, 2F, 2E, LC1, LC2, LC4; SON-w 21 st on 1E,
  LC3). Not used for the verdict: no 40-station SONATA on IEA-15, IEA-22 SONATA at deck stations only. Verdict text
  gained the T19 attribution (not input, not sampling; F1 in 0-0.2 L for modes / LC1 / LC4, 0.85-1 L for LC2; torsion
  does not bear), the B0 test of the LC1/LC4 sign candidate, and open items (root deficit cause -> T20, F2, no IEA-15/22
  ladder). T20 next.
- L45 (2026-12-02, parent; worker mx63bzgg-1-7rad, SLURM dev 11766403/12/27/39, 11766417 failed on ext2 (not rerun),
  11766411 cancelled; commit 5f54a12f; check.sh quick 75 passed, 1 xfailed; RDD assess medium, review not due)
  **T20**: the root clamp is **not** the cause of the 0-0.2 L FE-vs-CLT flap deficit. Base reproduces T19 (EI to 5e-9,
  modes, LC1/LC2 tips). (a1) prismatic root extension 5.2 / 10.3 m, original mesh bit-identical (29 426 nodes, 30 209
  elements): min flap FE/CLT z 2.7-7.1 m 0.481 -> 0.469 / 0.467, warping residual at 4.7 m 0.42 -> 0.23, extension
  itself 1.001-1.002 (diagnostic model: 1F -5 / -10 %). (a2) supports that free warping (rigid_uz, rigid_u, rigid_uth)
  lower the band mean 0.549 -> 0.512 / 0.503 / 0.466: restraint adds stiffness, opposite sign. (b) station membership
  variants min 0.457-0.481 (largest effect +0.07 at 7.09 m); extraction bias on a perfect CLT beam <= 6 %. Controls:
  prismatic tubes of the z 2.7/3.7/4.7 m sections read 1.01-1.04, isotropic taper +-3/+-6 %/m 0.97-1.02; ovalization
  1.6-3.5 in the blade vs 0.07-0.24 in tubes. Open: what in z 1.5-7.1 m makes the FE section 0.48-0.66 of its CLT
  (wall/layup taper, circle-to-airfoil transition, twist, web start at 6.3 m untested; each needs a layup/loft outside
  the mesher); integrated tip rotation vs CLT integral not compared; no RBE3 clamp, no CCX variant, no IEA-15/22.
- L46 (2026-12-02, user) after the T20 report, "metele mano"; asked what to, the user chose "Seguir con la raíz de la
  IEA-3.4" (option text recorded as S18). A native review of the accumulated branch offered by inspect (base 3f637b90,
  ~300 paths) was not started: not a work-unit candidate; the T20 slice assessed medium, not due. T22 opened.
- L47 (2026-12-02, parent; workers mx66iblg / mx66rh3h / mx678rm5 / mx69t0te timed out by the 4-min stall watchdog
  (the last two left the runs), mx6bfiz9 wrote the doc; SLURM dev 11766511, 547, 548, 555, 576, 577, 582, 586, 593, 600;
  commit 61567a34; report.md regenerated with f = 2; check.sh quick OK; RDD assess medium, not due) **T22**: the root
  deficit is real flexibility (integrated rotation z 2.67-7.09 m FE / CLT 1.975, equivalent EI 0.506) and is carried by
  the **non-prismatic loft**, not by layup taper (c1 1.014), twist (c3 1.041) or the web start alone (c4 1.041, c4b
  1.023-1.026). Shape change alone 0.80, centre-line path alone 0.815 (leans 0.05/0.10/0.20 -> 0.988/0.865/0.620),
  shape + centre 0.60, real loft 0.61, all features 0.62-0.63 vs real blade 0.553 (integrated 0.578 vs 0.506). Rigid
  in-plane diaphragms remove it (x2_loft 0.613 -> 1.053 / 1.132; 0.947 of the control with the same diaphragms):
  interpretation, in-plane section distortion of the unstiffened non-prismatic wall, which plane-cut CLT and the beam
  references (rigid section) cannot carry. Remainder 0.066-0.080 (12-14 %), largest at z 7.09 m near the web start;
  web start not neutral in non-prismatic models (x5/x1 0.592 -> 0.802, x4/x3 0.669 -> 0.629). Convergence f 1/1.5/2:
  x4_all 0.629/0.633/0.619 (2.2 % f1.5->f2, not within 1 %), x3 0.023, x1 0.018, others <= 0.008. Not run: list_D/E.
- L48 (2026-12-02, user, after the parent listed what is closed) verbatim: "cuando me referia extrapolar, no es que las
  tres palas tuvieran comportamiento similar ya que son modelos completamente diferentes, la extrapolacion me referia a
  que, si usamos el mismo metodo con las tres palas, comparando con sus  modelos numericos de referencia
  beamdym,elastodymsonata calculix o el que fuera. nuestro modelo numerico aeroelast estba cerca de la referencia. Eso es
  a lo que me referia con la extrapolacion. No a comparar las tres palas entre si. la idea es que nuestro aeroelast se
  valide en tres modelos diferentes." S7 rewritten; T11 reopened for the per-blade verdict.
- L49 (2026-12-02, parent, commit 5a321b72; check.sh quick OK) **T11 per-blade verdict** (S7 as rewritten): vs CalculiX
  same mesh (C1) aeroelast is validated on all three blades, 35 of 36 pairs (IEA-22 rated 2E -1.220 % the exception);
  vs BeamDyn + SONATA (C3) mass, parked 1F/1E/2F/2E and LC3 pass on all three, LC2 fails on IEA-22 (+7.49 %) and IEA-3.4
  (+29.79 %, +14.14 % vs SON-a 40 st). Validated on IEA-15; not on IEA-22 / IEA-3.4 because of LC2 (and the IEA-22 rated
  2E vs CCX). LC2 gap attributed to the shell tip-region term (T12), beam tip sampling (T16/T19) and the IEA-3.4 root
  section distortion (T22); C3 not reinterpreted. Old C4 cross-blade verdict kept as history.
- L50 (2026-12-02, user, after the per-blade verdict and the question "¿damos L3 por cerrado?") verbatim: "CREO QUE
  PODEMOS HACE RUNA NUEVA REVICION DE LC2 EN LAS DOS PALAS, ADEMAS ESTUDIAR LA FALTA DE CONVERGENCIA D EMALLA, SIN ESO
  NINGUN RESULTADO DE 3.4 SERIA CONFIABLE". Parent note to the user: only IEA-3.4 torsion fails C2 (modes <= 0.18 %, S-2
  <= 0.23 %, EI/EA <= 0.57 % converge), but a non-converging torsion may signal a mesh defect not yet located. S19 (T24)
  and S20 (T23) opened, run in parallel (disjoint surfaces; doc text drafted in logs and integrated by the parent).
- L51 (2026-12-02, parent; workers mx6dolfg (T23), mx6dolg7 (T24); commits a167cad0 (both doc subsections + T23
  tools), 5a009bea (T24 tools); ruff clean; check.sh quick OK) **T23** (SLURM 11766673-11766792, list in the doc): IEA-3.4
  compared quantities converged to N40 (N40 passes the quality gate; parked modes <= 0.09 %, S-2 <= 0.07 % from N30).
  S-1 GJ non-convergence is the box station fit (two rings per slab); S-7 is response: 1.688 / 1.712 / 1.778 / 1.766
  (N15-N40), closing at N40; W converges (-0.08 % N30->N40). Cause: in-plane distortion of the unstiffened non-prismatic
  wall (rigid diaphragms: S-7 1.03-1.04, N-spread 9.5 -> 2.3 %); element quality, layer resolution, ring sampling
  excluded. Separate unattributed local hoop-strain concentration at the aft thickness step z 10-12 m (0.2 % of W).
  S-7 vs deck +76.6 % at N40: section distortion, not mesh. **T24** (sequana_cpu; dev MaxSubmit=1): LC2 chain closes
  (product = total): IEA-22 +7.49 = a1 sampling +6.04 x a2 tip reading +2.03 x a3 load +0.77 x b tip/root FE +4.39 x
  c section -5.55; IEA-3.4 +29.79 = +15.04 x +2.90 x +0.78 x +12.38 x -3.19. Against the converged, consistent
  reference (SONATA 141 / 115 stations, axis load and reading, BD p60): IEA-22 -1.40 % (inside 5 %), IEA-3.4 +8.79 %
  (outside; BD order not converged, p40-p150 +7.0..+9.0). T13's IEA-22 tip "collapse" (0.843) was the deck-station
  reference (1.104 against S*). T12 tip term falls to +5.6 / +4.3 % with consistent load and reading. Open: whether the
  converged consistent reference becomes the C3 reference (user decision); BD order on IEA-3.4; SON-w refined; IEA-15
  ladder; CCX with consistent load. Linear LC2 tip rotations are several rad at the scaled load (both models linear).
- L52 (2026-12-02, parent) Native review: the T23+T24 slice (base d0004a13) exceeded the reviewer context budget; the
  high-risk part (process boundary, tools/l3xm_t24_lc2.py) was reviewed as a167cad0..734ff4a7, lineage
  review-0a7d95b0808d1d3d, lenses risk + reliability: **approved**, authority burned. Four non-blocking reliability
  warnings left as follow-ups: R3-001 `--cases` without asw crashes and a failed control can reach the report unflagged;
  R3-002 bd run dir exist_ok=False (reruns not idempotent), report reads fixed bd dirs only; R3-003 doc prose hardcodes
  some measured values (p80/p100, node counts, extents); R3-004 profile table pairs blades by index, and the "as-written
  solve matches the stored S-2 field to 0.0 m over all nodes" claim is checked only on the scalar ring-tip control.
  T23 tools not natively reviewed (no risk signal of their own).
- L53 (2026-12-02, user) "me preocupan todavia todos los errores por encima del 10% q me muestras en la pala 3.4mw". Parent
  answer: every >10 % IEA-3.4 figure is shell vs beam (aeroelast vs CalculiX <= 0.87 % everywhere); the open question is
  which model form represents the root and tip. Options offered: solid arbiter / root input check / >10 % table. User
  chose "Árbitro sólido 3D de la raíz (Recomendado)" -> S21, T25.
- L54 (2026-12-04, user, l5-one-way L46) T25: "Aparcarlo y declararlo (Recomendado)". Parent: T25 parked, not started
  (no commit, no job). Declared: the >10 % IEA-3.4 shell-vs-beam differences at the root and tip stay without a
  model-form arbiter; aeroelast vs CalculiX on the same mesh <= 0.87 % everywhere, so they are not an implementation
  defect. Side study on IEA-3.4; it does not gate the IEA-15 L5 work. Resume from S21 when the user reopens it.
