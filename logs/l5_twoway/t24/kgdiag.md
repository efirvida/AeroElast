# T24 / L82 K_G(u) mechanism diagnostic (odd/tasks/l5-two-way.md T21 / T24, S5, S9): why -0.15 % of ||K_G||_F moves the two-way means

Question (L82 option C): the key-true rebuild at step 663 (t 6.63 s, def_ratio 1.0004e-2, ||K_G||_F 1.994e8 -> 1.991e8, -0.15 %) moves, against key false, tip flap -0.728 %,
tip edge -0.848 %, twist 0.6/0.8/0.95 R -2.20/-1.72/-0.86 % (L81, 1e-6 limit, 60 s). Offline, no FSI run.

**Mesh of every number: merged gmsh N20** (38485 shell nodes, 230526 free DOF, strip rings from the 53 BEM strips of the runs). Convergence of these quantities on N20 is the T22 band (L74), not re-shown.
Runs: `$SCRATCH/l5_twoway/t24/n20_sv_tight60_kgu_{true-11780238,false-11780239}`. Code: frozen T22 snapshot (3d2c90af + T20 `.so`, md5 204e5b01) via PYTHONPATH.
Files: `kgdiag_run.py` (main; mode `KGDIAG_MODE=profile` for the strip profiles and the matched modes), `kgdiag_kr.py` / `kgdiag_keff.py` (copies of `tools/diag_kg_rebuild.py` / `t15/diag/diag_keff.py`, N20 logged values 1.994e8 / 1.991e8 / 1.0004e-2),
`kgdiag_strips.py` (BEM strip channels), `kgdiag.sbatch`, `kgdiag_profile.sbatch`; outputs `kgdiag_result.json`, `kgdiag_profile.json` (run 2 of the profile mode; `kgdiag_profile_run1.json` is run 1, same numbers),
logs `kgdiag_kgdiag-11780714.out` (steps 1-6), `kgdiag_kgdiag_prof{,2}-11780726/37.out` (profiles, modes), `kgdiag_strips.out`. `kgdiag_kgdiag-11780697.out` is a first attempt that crashed in a zero division (cancelled, no result).
Read from the code (verified): rebuild uses the revolution-mean `u_mean` (rotor_fsi.rs:722-724, 731-745), `CentrifugalPrestress::geometric_k` keeps sigma from the X0 static solve and only moves the coordinates (prestress.rs:158-178),
`set_initial_geometric_stiffness` calls `refactorize`, which rebuilds Rayleigh C from the current `K + K_G + K_SP` (dynamic_newmark.rs:824-838, 961-972). K stays on X0.

## Step 1 - the u of the rebuild (proxies)
No snapshot at 6.63 s (2 s snapshots). Candidates, each checked against the logged `def_ratio` 1.0004e-2 and `||K_G||_F` 1.991e8 (`||K_G(X0)||_F` reconstructed 1.9943e8, rel. diff to production 4.8e-10).
Note `def_ratio` (rotor_physics.rs:1343) is the **in-plane** (edge/span) deflection only; the flap component (rotor axis y) is not in it.

| proxy | def_ratio | vs logged | `||K_G||_F` | vs logged 1.991e8 | change vs X0 (logged -0.150 %) | `||dK||_F/||K_G0||_F` |
|---|---|---|---|---|---|---|
| ubar:6.63 (exact first-order LP, tau 7.94 s, of the 0/2/4/6/8 s snapshots) | 9.600e-3 | -4.0 % | 1.9910e8 | +0.002 % | -0.161 % | 2.17e-3 |
| raw:6 x 0.5121 (def_ratio matched) | 1.0004e-2 | 0 | 1.9908e8 | -0.011 % | -0.174 % | 2.34e-3 |
| raw:8 x 0.5089 (def_ratio matched) | 1.0004e-2 | 0 | 1.9909e8 | -0.003 % | -0.166 % | 2.25e-3 |
| ubar:6.63 corrected x,y,z by 1.051/1.040/1.039 (exact LP of the tip-vertex node below) | 1.0012e-2 | +0.1 % | 1.9908e8 | -0.009 % | -0.172 % | 2.31e-3 |
| raw:6 / raw:8 unscaled (rejected) | 1.95e-2 / 1.97e-2 | +95 / +97 % | 1.9829e8 / 1.9833e8 | -0.41 / -0.39 % | -0.57 / -0.55 % | 7.7e-3 / 7.5e-3 |

Independent check of the filter: the run's watch-point log (100 Hz, tip vertex node 1431, z 114.8 m) rotated to the rotor frame (verified against the t = 6 snapshot to 1e-5 m) and low-passed exactly as the Rust update (alpha = 1 - exp(-dt/tau), u(0)=0):
exact in-run mean at step 663 (0.7009, 6.9629, 0.8918) m vs ubar proxy (0.6672, 6.6935, 0.8584): the proxy is 3.8-4.0 % low in all three components, flap component included.
Best match (rule: def_ratio within 5 %, then norm change closest to the logged -0.150 %): **ubar:6.63**, used below; all proxies agree on the norm to 0.02 % and on `||dK||` to 8 % (the logged 4-digit norms leave +-0.03 % on the -0.150 %).

## Step 2 - is the norm hiding structure?
`||K_G(X0+u) - K_G(X0)||_F / ||K_G(X0)||_F` = **0.217 %** (proxies 0.217-0.234 %) against the 0.15-0.16 % norm change: the **global** matrix is not rearranged behind a constant norm; dK is small in the Frobenius sense.
But it is not uniform: K_G(X0) is concentrated at the root (row fro^2 share: z < 80 m 94 %), dK at mid-outer span:

| band z [m] | K_G0 row fro^2 share | dK row fro^2 share | local `||dK||/||K_G0||` |
|---|---|---|---|
| 0-20 / 20-40 / 40-60 | 0.085 / 0.272 / 0.320 | 0.025 / 0.096 / 0.164 | 0.12 / 0.13 / 0.16 % |
| 60-80 | 0.266 | 0.407 | 0.27 % |
| 80-100 | 0.055 | 0.286 | 0.49 % |
| 100-112 | 1.3e-3 | 0.021 | 0.86 % |
| 112-114 | 4.4e-6 | 6.2e-4 | 2.6 % |
| 114-117.5 | 1.7e-6 | 5.9e-4 | 4.1 % |

DOF type: K_G(X0) and dK are **100 % translation-translation** (rot rows/columns exactly 0 in this assembly); nothing in dK is a rotation block.

## Step 3 - static mechanism (A = K + K_G + K_SP, f = mean F_AERO + f_cf(X0))
Static model check: `A u = f` with each run's last-revolution mean load (`tight60_*_means.npz`, rotor frame) and its own K_G reproduces that run's dynamic mean displacement to 1.1e-5 (false, K_G(X0)) and 1.5e-4 (true, K_G(X0+u)) relative norm; max nodal difference 0.18 mm / 9.7 mm.
Metrics: tip = mean of nodes z >= 116.99 in the blade frame (flap = blade-frame y, edge = |x|); twist = production estimator `section_contour.ring_section_rotation` (skin tributary weights, bending/tangent removal from the strip-ring centroid line, ring nearest every BEM strip centre, interpolated at r/R).
On the dynamic means it gives true-false -0.729 / -0.840 / -2.19 / -1.56 / -0.79 % (L81 -0.728 / -0.848 / -2.20 / -1.72 / -0.86): flap/edge/0.6 R reproduce, 0.8 and 0.95 R differ by 0.16 / 0.07 pp (ring choice).
Percentages are (x - y)/|y|.

| delta in % | tip flap | tip edge | twist 0.6 R | twist 0.8 R | twist 0.95 R |
|---|---|---|---|---|---|
| dynamic true-false, L81 | -0.728 | -0.848 | -2.20 | -1.72 | -0.86 |
| dynamic true-false, this estimator on the mean fields | -0.729 | -0.840 | -2.19 | -1.56 | -0.79 |
| static total (K_G(u), F_true) - (K_G(X0), F_false) | -0.731 | -0.825 | -1.88 | -1.38 | -0.81 |
| **static direct dK_G, load fixed (F_false)** | +0.052 | -0.160 | +0.79 | -0.67 | -0.15 |
| static load only, K_G(X0) fixed (F_true vs F_false) | -0.782 | -0.670 | -2.65 | -0.69 | -0.70 |

At the three L81 stations and at the tip, the direct dK_G effect explains **none of the flap (wrong sign, +0.05 vs -0.73 %), 19 % of the edge, and has the wrong sign or <= 43 % on the twists**; the load change carries it.
Sensitivity of the direct effect (tip flap / edge): proxy raw:6 +0.056 / -0.172, raw:8 +0.059 / -0.084, corrected +0.056 / -0.164; u x 0.5 +0.020 / -0.044, u x 1.5 +0.107 / -0.233 (roughly linear in dK).
**The station reads hide the actual site.** The strip-wise twist change (`kgdiag_profile.json`, deg, mesh sense; every 3rd strip):

| z [m] (r/R) | dynamic true-false (mean fields) | static direct dK_G (fixed load) | static load only | BEM twist column true-false (sign opposite) | dNp/Np |
|---|---|---|---|---|---|
| 71.6 (0.624) | -0.0086 | +0.0038 | -0.0110 | +0.0086 | -0.055 % |
| 85.8 (0.742) | -0.0024 | +0.0148 | -0.0154 | +0.0022 | -0.005 % |
| 92.9 (0.801) | -0.0352 | -0.0162 | -0.0145 | +0.0431 | -0.35 % |
| **100.0 (0.860)** | **-0.3520** | **-0.3398** | +0.0000 | +0.3715 | **-3.74 %** |
| **107.1 (0.918)** | **-0.2828** | **-0.2654** | -0.0086 | +0.2695 | **-3.18 %** |
| 114.2 (0.977) | -0.0562 | -0.0097 | -0.0281 | -0.1314 | +1.75 % |
| 115.9 (0.991) | +0.2316 | +0.2438 | -0.0226 | -0.1969 | +2.41 % |

At z 100-116 m the direct dK_G effect at fixed load reproduces 94-105 % of the dynamic twist change (a local twist of -0.34 deg at z 100 m, +0.24 deg at 116 m, against an elastic twist of -2.1 deg at 0.8 R and -4.4 deg at 0.95 R in these runs).
The inboard twist and the other stations come from the load path. BEM strip channels (`kgdiag_strips.out`, last-revolution means): twist and alpha changes correlate -0.997; at r/R 0.86 / 0.92 dalpha -0.29 / -0.21 deg, dcl/cl -3.74 / -3.19 %, dNp/Np -3.74 / -3.18 %, dW/W < 0.7 %;
**97 % of the integrated load change (thrust-like -0.49 %, root flap moment -0.65 %) sits in r/R 0.8-1.0** (115 % in 0.8-0.95, -19 % in 0.95-1.0). Chain consistent with the numbers: dK_G -> local twist at z 93-116 m -> alpha -> load at r/R 0.8-0.95 -> flap, edge, thrust, torque.
The amplification of the fixed-load tip flap (+0.05 %) to the observed -0.73 % is the load feedback, here a decomposition (load difference taken from the runs), not a computed closed loop.

## Step 4 - where dK_G acts
By DOF type: all in the translation block (step 2). By span: dK carries 69 % of its fro^2 in z 60-100 m, but its effect on the response is local: first-order response of tip flap to the force step `dK u_static` split by band (translation rows only; sum of pieces 0.0079 m vs exact +0.0074 m):
z 80-100 m 46 %, z 112-114 m 41 %, z 100-112 m 16 %, z 60-80 m 6 %, the rest (-0.1 to -5 %, root side) negative. Twist at 0.95 R from the same pieces: z 100-112 -0.089 deg, z 112-114 +0.122 deg (opposing, net +0.034 first order / -0.007 exact).
`||dK u||/||f||` 4.9 %; `u.dK.u / u.A.u` -8.5e-4.

## Step 5 - eigenvalues and inertia (A x = lambda M_lumped x, nev 12, N20)
Inertia of A for both K_G variants: 0 negative, 0 zero, 230526 positive (positive definite, no negative eigenvalue).
Global modes: f1 0.5419 Hz lambda 11.5946 -> 11.5864 (-0.071 %), mode 2 0.6899 Hz -0.035 %, mode 3 1.5057 Hz -0.17 %, mode 4 2.0703 Hz -0.084 %, mode 5 2.8796 Hz -0.58 % (first-order 0.5-1 of exact).
**Local rotation-dominated modes** (rotation fraction 0.93-0.95, 90 % support 239-919 nodes at z ~93-113 m, 3.5-4.3 Hz) soften 2-22 % (matched by overlap with the u-variant, overlap 0.64-0.94 for modes 6-12, so the pairing is approximate; two X0 modes map to the same u mode at 9/10):
mode 6 -5.4 %, mode 7 (z 99.6-104.9, top node z 102.3) -21.9 %, mode 8 -21.0 %, mode 9 -15.5 %, mode 10 -21.0 %, mode 11 -2.1 %, mode 12 -15.5 %.
Rayleigh split per unit M for these modes (K, K_G(X0), K_G(u)): mode 7 862 / -341 / -434, mode 8 968 / -412 / -511, mode 12 1349 / -620 / -721: K_G(X0) already removes 35-46 % of K on them, and dK changes that K_G share by 20-27 %.
For the global modes K_G is +0.4 to +2.9 on K 10-330 (stiffening) and dK is < 0.1 % of lambda. K_SP is negligible (<= -0.6).

## Step 6 - Rayleigh C at the refactorization (step 3 under-explains the station deltas, <50 %)
`C = eta_k A + eta_m M_l` (eta_k 7.9411e-3, eta_m 0.11117, solid.log): `||C_new - C_old||_F/||C||_F` = **4.3e-7**; modal damping ratio change of modes 1-4 <= 0.06 %, of mode 5 -0.27 %, of the softened local modes up to -7 %.
C does not enter the mean displacement (mean velocity 0 over a revolution), and its change is orders below the 0.2-0.7 % of the means: **null result, C is not the candidate**. The remaining carrier is the local twist -> aerodynamic load path above.

## Verdict
- **Not** a global stiffness effect: dK_G is 0.22 % of K_G in Frobenius norm, the global modes move 0.03-0.6 %, the fixed-load tip flap moves +0.05 %.
- A **local torsional effect at z ~93-116 m** (r/R 0.8-0.99): there K_G(X0) already cancels 35-46 % of K on the rotation-dominated modes, a 0.2 % global change is 20-27 % of the local K_G, local modes soften 5-22 %, and the static twist at fixed load changes by -0.34 deg at z 100 m, -0.27 deg at 107 m, +0.24 deg at 116 m
  (94-105 % of the dynamic twist change there). The BEM sees it (dalpha -0.2 to -0.3 deg), the load at r/R 0.86-0.92 drops 3-4 %, which is 97 % of the integrated load change and gives the means: tip flap -0.73 %, edge -0.84 %, thrust -0.48 %, torque -0.36 % (L81).
  The "-0.15 % norm" is therefore a poor predictor because the norm is dominated by the root (94 % of K_G0 fro^2 at z < 80 m) while the response is dominated by a region that carries 1e-3 of it.
- The two-way means move through the aerodynamic feedback of a small local structural change; stiffness alone (fixed load) would give +0.05 % flap.

## NOT established
- Which K_G is right: no independent K_G(u) reference. The local rotation-dominated modes, the 2.4 rad rotations at z 102.4 m flagged in L50 and the high sensitivity of this region may reflect the shell K_G formulation (no rotation block, translations only) rather than physics; not tested here. Mode support z 99.6-104.9 overlaps L50's z 102.4 but a common cause is not shown.
- The exact u of the rebuild (proxies within 4 % at the tip node, def_ratio only checks the in-plane part; direct twist profiles at z 100-116 m were computed for the ubar proxy only, the other proxies only at the three stations and the tip).
- A computed aeroelastic closure (BEM linearization) of the amplification; only the decomposition with the loads of the two runs. One mesh (N20), one operating point, one pair of runs, 60 s; no N30; no 1e-8 limit.
- The mode pairing of modes 6-12 (overlap 0.64-0.94); first-order dlambda understates the local shifts by up to 2x (modes 5, 9, 10, 11).
- Station twist deltas of the static solve differ from the dynamic mean fields by 0.3 pp at 0.6 R / 0.2 pp at 0.8 R (static-vs-dynamic-mean difference of the d case), the estimator reproduces L81 at 0.8 / 0.95 R only to 0.07-0.16 pp (my ring selection, not the production strip rings).
- Whether the T18 r1 blow-up (4th rebuild, 3.0e-2 def_ratio at N15) is the same local-mode softening: not tested here (this run: all PD, 0 negative eigenvalues at the 1.0e-2 rebuild).
- Covers S5 (explains the T24 key delta of the flex-minus-rigid quantities through the load path, not the 5 % verdicts) and S9 (K_G(u) rebuild mechanism); does not decide the T21 key.
