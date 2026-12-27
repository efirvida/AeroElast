# L5 T134 RESULT: section kinematics against beam kinematics (U2) and the shell's direct shear centre (U1) (2026-12-26)

Pre-set `README.md` sha256 `fdbff8d4...240606`, hashed 21:23:36 before any number. Addendum 1 `609d7772...` (21:26:23, before any
real mesh was read: skin / web classification rule), addendum 2 `249c6d3e...` (21:29:51, after U2, before the U1 job: definition of
the S introduction), addendum 3 `b54c7ef9...` (21:35:02, POST HOC to U2: the split of the distortion by load component). No band,
class, tolerance, row, reference or anchor was defined or changed; no coupled run; nothing committed; no existing tool, sbatch,
pre-set, product of t93 / t126 - t133 or the odd document was edited. NOT independently verified.

**Every number**: corrected mesher f7f18809; N20 = `cut_n20-11800099`, N30 = `cut_n30-11800097`; values are N20 / N30; each mesh
against its own numbers (two meshes are a difference, not a convergence proof). Blade frame, mesh convention: x chordwise, + toward
the LEADING edge; y flap; z span from the root; rotations about z, mesh sense. Section support = the flat cut z = const of the skin
at the station (`z = r/R x 120.97 - 3.97` m; cut points on element edges, tributary skin-length weights). "box" = cut points between
the outer web junctions (both caps, corners included); "all" = every skin cut point. BeamDyn = linear standalone, 0R blade.

## 0. Headline

1. **U2. From 0.4 to 0.7 R the box moves as a rigid body to within 0.4 - 1.0 mm (corner residual of the box-only rigid fit); the
   rest of the section does not follow it: the trailing edge sits 5 - 12 mm off the box's rigid motion there. Outboard of 0.7 R the
   section is not rigid at all: relative to the rigid box the trailing-edge point moves 56 / 68 mm at 0.8 R, 213 / 249 mm at 0.9 R,
   97 / 103 mm at 0.95 R, and the suction-side trailing-edge panel bulges by up to 389 / 413 mm at 0.9 R (chord 2.27 m).** Inboard of
   0.4 R the box itself distorts (corner residual 3.0 mm at 0.3 R, 4.6 / 5.0 mm at 0.2 R).
2. **The dispersion between the stored reads is this distortion.** On one and the same cut, "affine fit on the box points minus
   affine fit on all skin points" reproduces the stored `box_skin - flat_cut` at every station (share 0.91 - 1.09 at 0.2 - 0.9 R
   where the spread exceeds 0.03 deg; 1.00 / 1.00 at 0.6 R, 1.03 / 0.98 at 0.8 R, 1.13 / 1.18 at 0.95 R). `ring - flat_cut` is not
   distortion (same support, <= 0.05 deg).
3. **Shell minus beam kinematics at the box is a rigid-section difference** (a translation of the axis plus a rotation; what is left
   at the corners after removing them is 0.3 - 1.1 mm from 0.4 to 0.8 R). Its rotation is +0.03, +0.15 / +0.16, +0.32 / +0.33,
   +0.44 / +0.46, +0.39 / +0.41 deg at 0.4 ... 0.8 R: the linear twist difference of T133 (`box_skin`), now without any twist read.
4. U1: section 4.

## 1. Sources and controls of U2 (no job; login node)

Shell field: mean of the coupled run, `logs/l5_twoway/t128/cut_n*/long/means.npz`. Connectivity: `results/60/fields.vtu` of each
run (its points are X + U; matched to `means.npz` by coordinates). Skin / web: addendum 1; 33138 / 70756 skin elements, 2276 / 3392
junction edges; **the skin cut is one closed loop with exactly four junction points at all 9 stations on both meshes** (46 - 60 /
66 - 79 cut points, 8 - 14 / 10 - 24 of them in the box). BeamDyn linear: T133's stored `up4_noload` and `up4_total` (1 % of the mean
load rows) re-read from `bd_driver.out`, `base + (loaded - base) / 0.01` on translations and rotation vectors; output points equal
T133's `bd.json` to 1e-9 m; cubic spline in z; a point takes the motion of its foot on the reference axis.

| control | observed (N20 / N30) |
|---|---|
| C-U2a my affine fit on all cut points against the stored `flat_cut` (strip values interpolated) | <= 0.003 / 0.004 deg from 0.2 to 0.7 R; +0.014 / +0.010 at 0.8 R; +0.001 / -0.002 at 0.9 R; -0.026 / -0.048 at 0.95 R |
| my affine fit on the box cut points against the stored `box_skin` (a node-ring read) | <= 0.02 deg to 0.9 R (0.2 R: -0.019 / +0.016); 0.95 R: +0.107 / +0.126 (fall-back strips of `box_skin`, T133 section 5) |
| C-U2b synthetic rigid motion and known distortion | tests, 8 passed |
| C-U2c T133's static total field in place of the coupled mean | (i) and (ii) change by <= 0.048 / 0.080 mm (0.95 R), <= 0.006 mm to 0.7 R |

## 2. U2 tables (mm; N20 / N30)

(i) = shell minus BeamDyn-linear rigid-section kinematics at the four box corners, and the rigid in-plane motion fitted to that
difference on the box points (translation given at the reference axis). (ii) = distortion, no beam in it: residual of ONE rigid
in-plane motion fitted to the shell's own section; "rel. box" = displacement relative to the rigid motion of the box.

| r/R | chord m | (i) corners, max norm | (i) dx, dy at the axis | (i) rotation deg | (i) left at the corners | (ii) corners in the box fit | (ii) rel. box: LE | TE | TE1 | TE2 | TE as deg over the chord |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.2 | 5.72 | 31.9 / 32.1 | -5.5 / -5.5, -26.7 / -26.5 | -0.136 / -0.131 | 4.6 / 5.0 | 4.63 / 4.97 | 21.2 / 20.9 | 7.6 / 7.6 | 7.6 / 7.6 | 7.6 / 7.6 | 0.08 / 0.08 |
| 0.3 | 5.53 | 29.0 / 29.4 | -2.1 / -2.2, -26.2 / -26.7 | -0.158 / -0.160 | 3.0 / 3.0 | 2.96 / 2.96 | 14.6 / 14.7 | 11.2 / 11.5 | 8.8 / 11.2 | 6.4 / 9.2 | 0.12 / 0.12 |
| 0.4 | 4.81 | 22.1 / 22.8 | +3.8 / +3.9, -19.8 / -20.5 | +0.026 / +0.030 | 0.6 / 0.5 | 0.58 / 0.52 | 3.7 / 3.7 | 5.4 / 5.7 | 5.1 / 5.3 | 4.1 / 4.4 | 0.06 / 0.07 |
| 0.5 | 4.24 | 23.9 / 24.6 | +12.1 / +12.2, -12.7 / -13.7 | +0.153 / +0.156 | 0.4 / 0.4 | 0.42 / 0.37 | 0.3 / 0.4 | 6.4 / 6.3 | 5.8 / 5.7 | 4.0 / 4.7 | 0.09 / 0.09 |
| 0.6 | 3.73 | 37.0 / 37.7 | +22.0 / +22.3, -5.4 / -7.9 | +0.320 / +0.329 | 1.1 / 1.1 | 1.01 / 1.02 | 1.3 / 1.1 | 6.1 / 6.0 | 5.4 / 5.3 | 3.6 / 4.2 | 0.09 / 0.09 |
| 0.7 | 3.26 | 64.0 / 64.3 | +32.5 / +32.9, +4.1 / -0.7 | +0.439 / +0.459 | 0.4 / 0.6 | 0.53 / 0.72 | 0.2 / 0.1 | 10.0 / 11.9 | 7.0 / 8.7 | 6.0 / 5.3 | 0.18 / 0.21 |
| 0.8 | 2.79 | 107.7 / 105.6 | +45.6 / +46.3, +33.3 / +25.9 | +0.385 / +0.405 | 0.3 / 0.4 | 0.41 / 0.51 | 0.5 / 0.9 | 56.2 / 67.7 | 38.6 / 47.7 | 29.7 / 26.7 | 1.15 / 1.39 |
| 0.9 | 2.27 | 188.3 / 183.9 | +55.3 / +56.2, +100.2 / +92.1 | +0.237 / +0.219 | 2.0 / 2.0 | 2.00 / 2.06 | 10.5 / 11.7 | 213.3 / 249.3 | 144.5 / 173.4 | 105.2 / 73.6 | 5.39 / 6.30 |
| 0.95 | 1.98 | 238.7 / 233.2 | +57.2 / +58.1, +135.2 / +126.7 | +0.527 / +0.516 | 5.4 / 5.3 | 5.31 / 5.20 | 9.9 / 9.7 | 97.1 / 103.0 | 57.5 / 61.8 | 105.9 / 69.0 | 2.81 / 2.98 |

TE1 / TE2 = the larger of the two skin points one / two cut segments from TE (both values in `u2.json`). Residual of the ALL-skin
rigid fit (the fit the trailing edge takes part in), corners ; TE: 0.4 R 1.7 / 1.8 ; 2.5 / 3.5 - 0.5 R 1.2 ; 5.7 - 0.6 R 1.4 / 1.5 ;
7.1 / 7.2 - 0.7 R 2.6 / 2.5 ; 17.0 / 18.8 - 0.8 R 9.8 / 10.1 ; 80.6 / 92.7 - 0.9 R 54.6 / 57.5 ; 328 / 369 - 0.95 R 40.5 / 40.6 ;
173 / 180 (full table `u2_tables.md`). Out-of-plane warping (residual of the plane fit of u_z), listed: <= 0.4 mm at the corners to
0.7 R, 1.2 mm at 0.8 R, 7 mm at 0.9 R.

What (i) contains besides the rotation: the flap translation at the axis is -19.7 / -19.6 % of the local flap deflection at 0.2 R
(0.109 against 0.136 m), -5.4 / -5.5 % at 0.3 R, -1.8 % at 0.4 R, then within +-1.1 % to 0.95 R; the chordwise (edge) translation
grows from +4 mm at 0.4 R to +57 / +58 mm at 0.95 R; the spanwise (dz) difference grows to +184 mm at 0.95 R (the two models' axial
displacement, AGENTS "axial tip displacement"; not this task). All of these are axis translations: a rigid-section difference.

Rotations on the same cut and the stored reads (deg; full table in `u2_tables.md`):

| r/R | rigid fit, box | rigid fit, all skin | affine, box | affine, all skin | stored `box_skin - flat_cut` | distortion term (affine box - affine all, same cut) | share | stored `ring - flat_cut` |
|---|---|---|---|---|---|---|---|---|
| 0.6 | -0.429 / -0.425 | -0.439 / -0.437 | -0.481 / -0.478 | -0.386 / -0.385 | -0.095 / -0.094 | -0.095 / -0.094 | 1.00 / 1.00 | 0.000 / 0.000 |
| 0.8 | -1.826 / -1.839 | -2.378 / -2.391 | -1.825 / -1.843 | -1.945 / -1.929 | +0.117 / +0.089 | +0.120 / +0.087 | 1.03 / 0.98 | -0.053 / +0.049 |
| 0.95 | -3.038 / -3.084 | -5.507 / -5.584 | -3.121 / -3.147 | -4.253 / -4.261 | +1.000 / +0.940 | +1.132 / +1.114 | 1.13 / 1.18 | +0.012 / +0.013 |

So at 0.6 / 0.8 / 0.95 R the distortion accounts for 100 %, 98 - 103 % and 113 - 118 % of the `box_skin` against `flat_cut` spread
(the excess at 0.95 R is the fall-back of the stored `box_skin` there); the `ring` against `flat_cut` spread (0.05 deg at 0.8 R,
opposite signs on the two meshes) is a support difference, not distortion. The four fits on one cut also show that "the twist of the
section" is not one number where the section distorts: at 0.9 R the same displacement field reads -2.90 / -2.95 (rigid, box),
-2.91 / -2.94 (affine, box), -3.83 (affine, all skin) and -6.03 / -6.16 deg (rigid, all skin); at 0.2 R the box alone reads -0.139 /
-0.133 (rigid) against +0.168 / +0.176 deg (affine): the +0.15 deg inboard excess of `box_skin` that L304 / L306 left open is the
affine read of a box that shears, not a rotation.

## 3. Post hoc (addendum 3): which load component distorts the section

Same cut and box-only rigid fit on T133's static fields per component (`u2_components.md`; superposition residual <= 8e-4 mm).
In-plane displacement relative to the rigid box, (x, y) mm, N20 / N30:

| r/R | F at TE | M at TE | F largest | M largest (suction panel, s/c 0.12 - 0.16) | E largest | C largest | total largest |
|---|---|---|---|---|---|---|---|
| 0.6 | (+0.8, -6.4) / (+0.8, -6.1) | (-0.2, +1.3) / (-0.2, +1.1) | 6.4 / 6.2 | 1.7 / 1.5 | 1.1 | 0.7 / 0.8 | 7.0 / 7.2 |
| 0.8 | (+15.1, -76.0) / (+15.2, -76.1) | (-7.0, +27.1) / (-4.8, +15.9) | 77.5 / 77.6 | 53.1 / 58.1 | 4.9 / 5.4 | 7.2 / 7.4 | 89.4 / 91.6 |
| 0.9 | (+43.9, -214.8) / (+42.5, -206.5) | (-10.1, +20.0) / (-1.7, -24.8) | 219 / 211 | 222 / 265 | 20 / 22 | 18 / 19 | 400 / 425 |

The flap force pushes the trailing edge DOWN relative to the box (-76 mm at 0.8 R, -215 / -207 mm at 0.9 R); the pitching-moment
couple bulges the suction-side trailing-edge panel UP (+52 / +57 mm at 0.8 R, +216 / +257 mm at 0.9 R). E and C carry 5 % each at
0.9 R (expectation of addendum 3: HIT). This is panel bending of the trailing-edge panel under the nodal loads the projector puts on
it, in a linear solve; whether a deflection of that size is physical for this laminate was not examined.

## 4. U1: the shell's shear centre measured directly (job 11801309)

Job 11801309, `sequana_cpu_dev`, `--ntasks=8`, COMPLETED 0:0 in 11:23, accepted at the first submission; it ran a copy of the tool
taken at submission (sha256 `fd223db5...`); snapshot 137b3dff import proved in the log; no environment override reached the mesher.
Per mesh: solid mesh of the run's own case (38485 / 83953 nodes), `K_eff = K + K_G + K_SP` at 7.56 rpm (**the rotating prestress IS
in it**, as T133), one factorisation, 28 right-hand sides (7 stations x {R force, R torque, S force, S torque}), then the parked `K`
alone at 0.5 and 0.8 R; worst backward error 4.0e-17 / 9.2e-17. BeamDyn: 14 unit cases (5000 N / 5000 N m at the first GLL node at
or outboard of each station), T133's chain. Scratch: 105 MB under `$SCRATCH/l5_twoway/t134/`.

Loads as applied (verified in the job log): R force resultant (0, 1, 0) to 1e-12, through the weighted centroid of the cut
(`x_applied` -0.83 ... -0.35 m); R torque M_z = 1 to 1e-12, net force <= 3e-15; S force (band of the F component) resultant (<= 0.004,
1, 0), `x_applied` +0.35, +0.24 / +0.25, +0.17, +0.14, +0.15, +0.18, +0.19 m at 0.3 ... 0.9 R (the aerodynamic-centre arm of L305);
S torque M_z = 1, net force <= 0.007 N per N m. Convention: `x_sc = x_applied - theta_F / theta_T`, x from the reference axis,
+ toward the leading edge; theta = rotation about z of the rigid in-plane fit. `st` = read on the cut at the station, `in` = read on
the cut 0.25 m inboard of the S band.

### 4.1 Station values (cumulative from the root: the method's own definition), m, N20 / N30

| r/R | x_sc(R), box, st | x_sc(S), box, st | x_sc(R), box, in | x_sc(S), box, in | x_sc(R), all skin, st | BeamDyn, same method | 6x6 weighted mean | 6x6 local | R - BeamDyn (in) | S - R (in, box) |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.3 | +0.517 / +0.516 | +0.507 / +0.482 | +0.518 / +0.518 | +0.506 / +0.480 | +0.781 / +0.781 | +0.097 | +0.109 | +0.125 | +0.421 / +0.421 | -0.011 / -0.037 |
| 0.4 | +0.235 / +0.240 | +0.222 / +0.227 | +0.237 / +0.242 | +0.222 / +0.227 | +0.341 / +0.358 | +0.079 | +0.106 | +0.089 | +0.158 / +0.163 | -0.015 / -0.015 |
| 0.5 | +0.083 / +0.086 | +0.078 / +0.081 | +0.083 / +0.087 | +0.076 / +0.080 | +0.192 / +0.190 | +0.076 | +0.097 | +0.100 | +0.006 / +0.010 | -0.006 / -0.006 |
| 0.6 | +0.044 / +0.046 | +0.032 / +0.038 | +0.042 / +0.045 | +0.031 / +0.035 | +0.124 / +0.122 | +0.066 | +0.100 | +0.112 | -0.023 / -0.021 | -0.012 / -0.010 |
| 0.7 | +0.064 / +0.065 | +0.061 / +0.066 | +0.058 / +0.059 | +0.055 / +0.057 | +0.192 / +0.192 | +0.081 | +0.121 | +0.169 | -0.021 / -0.020 | -0.004 / -0.001 |
| 0.8 | +0.117 / +0.120 | +0.110 / +0.113 | +0.105 / +0.106 | +0.096 / +0.100 | +0.240 / +0.238 | +0.111 | +0.150 | +0.191 | -0.003 / -0.002 | -0.009 / -0.006 |
| 0.9 | +0.142 / +0.150 | +0.146 / +0.154 | +0.136 / +0.145 | +0.136 / +0.145 | +0.316 / +0.315 | +0.116 | +0.147 | +0.113 | +0.020 / +0.029 | +0.000 / +0.001 |

Controls of the method:
* **BeamDyn, same procedure, against the 6x6's compliance-weighted mean: -0.013, -0.027, -0.021, -0.034, -0.040, -0.038, -0.031 m**
  at 0.3 ... 0.9 R. This is the method's control error by the pre-set's definition. It is not noise: the parked control gives it a cause.
* **Parked `K` alone minus `K_eff`: +0.024 / +0.024 m at 0.5 R, +0.029 / +0.029 m at 0.8 R** (box, R, st; S moves by the same
  +0.024 / +0.031). The rotating prestress moves the measured value toward the trailing edge by 0.02 - 0.03 m; BeamDyn rotates too,
  the 6x6 integral does not. Parked shell against the 6x6 weighted mean: +0.107 / +0.110 against +0.097 at 0.5 R, +0.146 / +0.149
  against +0.150 at 0.8 R.
* Mixed value (S force with R torque, in, box): within 0.004 m of x_sc(S) except 0.3 R (+0.532 / +0.498 against +0.506 / +0.480).
  Twist per unit torque, S over R (in, box): 1.17 / 1.13, 1.06 / 1.05, 1.03, 1.02, 1.00, 0.97 / 0.99, 0.95 / 0.99 at 0.3 ... 0.9 R.
* Shell over BeamDyn twist per unit torque at the station (R, box): 0.86 / 0.85, 0.87 / 0.86, 1.00 / 0.99, 0.97, 0.99 / 0.98,
  1.06 / 1.05, 0.99 (listed; the torsion response is T133's and L3's subject).

By the pre-set's reading rule, station by station: at 0.5, 0.6, 0.7, 0.8 R both `x_sc(R) - BeamDyn` (|.| <= 0.023 m) and
`x_sc(S) - x_sc(R)` (|.| <= 0.012 m) are inside the method's control error (0.021 - 0.040 m): **the direct measurement does NOT
confirm the effective shift of L306 as a shear-centre position at those stations.** At 0.3 and 0.4 R `x_sc(R)` is +0.42 and
+0.16 m toward the LEADING edge of BeamDyn's (the opposite sign to L306's shift, far outside the control error), with the rigid
load already: something inboard of 0.4 R is not a beam shear centre (4.3). The box read and the all-skin read of the same solve
differ by 0.08 - 0.26 m at every station, for R as well.

### 4.2 Declared secondary: band-local values from increments, load at 0.9 R (box read), m

| band r/R | shell R | shell S | BeamDyn | 6x6 weighted in the band | R - BeamDyn | S - R |
|---|---|---|---|---|---|---|
| 0.3 - 0.4 | -0.320 / -0.329 | -0.316 / -0.327 | +0.014 | +0.105 | -0.334 / -0.343 | +0.004 / +0.002 |
| 0.4 - 0.5 | -0.110 / -0.110 | -0.106 / -0.108 | +0.001 | +0.089 | -0.110 / -0.111 | +0.004 / +0.002 |
| 0.5 - 0.6 | -0.081 / -0.082 | -0.079 / -0.081 | +0.044 | +0.104 | -0.125 / -0.127 | +0.002 / +0.001 |
| 0.6 - 0.7 | +0.013 / +0.013 | +0.013 / +0.013 | +0.097 | +0.144 | -0.084 / -0.083 | +0.001 / 0.000 |
| 0.7 - 0.8 | +0.121 / +0.122 | +0.121 / +0.122 | +0.151 | +0.182 | -0.029 / -0.028 | 0.000 |
| 0.8 - 0.9 | +0.253 / +0.270 | - | +0.130 | +0.145 | +0.123 / +0.141 | - |

With the load far outboard the same bands read 0.08 - 0.34 m toward the TRAILING edge of BeamDyn's, the sign and size of L306's
effective shift, and BeamDyn itself reads 0.03 - 0.10 m below its own 6x6. The station table and this one cannot both be a shear
centre: a shear centre does not depend on where the load is. Hence addenda 4 - 8 (post hoc).

### 4.3 Post hoc (addenda 4, 5, 6): shear centre and lever slope per band

For a band, `e_k = x_applied - d theta_F / d theta_T` over the loads at the stations k outboard, fitted as `e_k = x_sc - b L_k`
(`L_k` = distance of the load from the band): `x_sc` = the band's shear centre with the lever dependence removed; `b` [m per m] = a
twist rate proportional to the flap BENDING MOMENT (torque-equivalent per unit flap moment). R introduction, K_eff, box read; the
load on the band's own edge is left out (with it the band's twist per unit torque varies by 11 - 36 % with the load station; without
it by 0.05 - 3 %: the loaded section carries a local load-introduction deformation). N20 / N30; BeamDyn = the same fit.

| band r/R | shell x_sc | BeamDyn x_sc | 6x6 weighted in the band | **x_sc: shell - BeamDyn** | shell b | BeamDyn b | **b: shell - BeamDyn** | fit residual m | all-skin read: x_sc, b | loads in the fit |
|---|---|---|---|---|---|---|---|---|---|---|
| root - 0.3 | +0.093 / +0.089 | +0.132 | - | -0.039 / -0.043 | -0.0017 / -0.0019 | +0.0013 | -0.0030 / -0.0032 | 0.024 / 0.025 | +0.298 / +0.309, +0.0088 / +0.0089 | 6 |
| 0.3 - 0.4 | +0.107 / +0.110 | +0.104 | +0.105 | **+0.003 / +0.007** | +0.0065 / +0.0067 | +0.0012 | **+0.0052 / +0.0054** | 0.005 / 0.006 | +0.111 / +0.110, +0.0030 | 5 |
| 0.4 - 0.5 | +0.065 / +0.065 | +0.083 | +0.089 | **-0.018 / -0.019** | +0.0032 / +0.0032 | +0.0012 | **+0.0020 / +0.0020** | 0.001 / 0.002 | +0.088 / +0.090, +0.0035 | 4 |
| 0.5 - 0.6 | +0.076 / +0.076 | +0.092 | +0.104 | **-0.016 / -0.016** | +0.0037 / +0.0037 | +0.0011 | **+0.0026 / +0.0027** | 0.0004 / 0.0005 | +0.095 / +0.096, +0.0039 | 3 |
| 0.6 - 0.7 | +0.140 / +0.140 | +0.131 | +0.144 | **+0.009 / +0.009** | +0.0042 / +0.0042 | +0.0009 | **+0.0034 / +0.0033** | 0 (two loads) | +0.169 / +0.170, +0.0054 | 2 |
| 0.7 - 0.8 | (+0.306 / +0.316) | +0.168 | +0.182 | not determined | (+0.0102 / +0.0107) | +0.0007 | not determined | - | - | 2, one of them the edge load |

* On BeamDyn the fit returns the 6x6's own shear centre (0.001 - 0.013 m below it) once the lever term is removed, and a small
  b = +0.0007 to +0.0013 m/m (the 0R 6x6 has no bend-twist term; this is what the rotating, pre-bent BeamDyn puts there).
* **From 0.3 to 0.7 R the shell's band shear centre is within 0.02 m of BeamDyn's (+0.003 / +0.007, -0.018 / -0.019, -0.016,
  +0.009 m): smaller than L306's effective shift (0.03 - 0.12 m) and of both signs.**
* **What the shell has and BeamDyn does not is the lever term: b(shell) - b(BeamDyn) = +0.0052 / +0.0054, +0.0020, +0.0026 /
  +0.0027, +0.0034 / +0.0033 m/m, one sign, both meshes, box and all-skin read alike.** At a lever of 20 - 40 m that is an apparent
  shift of 0.04 - 0.2 m toward the trailing edge: the size and sign of L306's shift, and it explains why the "shift" was not one
  position. Parked control where it is clean (band 0.3 - 0.4, loads at 0.5 and 0.8 R): b = +0.0062 / +0.0064 against +0.0065 /
  +0.0067 with K_eff: the rotating prestress is not its source.
* Root to 0.3 R: not beam-like in this reading (residual 0.024 / 0.025 m, twist per unit torque varying 6 % with the load station,
  the all-skin read giving +0.30 m and the opposite sign of b). The +0.42 m of the 0.3 R station value sits here and in the load on
  the read section; it is NOT explained.
* Candidate for b tested on geometry only (addendum 5): the slope of the box centre line against the reference axis is -0.0016,
  0.0000, -0.0005, +0.0003, -0.0002 m/m in the bands 0.3-0.4 ... 0.7-0.8: not the size of b and not one sign. Inclined spar caps
  are NOT supported as its origin. The origin of b is not identified.

### 4.4 Post hoc closing check (addendum 7, formula corrected by addendum 8 AFTER its first table: weaker evidence)

Twist increment per band under T133's real flap-force component F: actual (shell: box rigid fit of T133's static F field on the
station cuts; BeamDyn: T133's stored increment) against the band model `c x sum f_y [(x - x_sc) + b L]` with the fitted numbers
of 4.3. deg, N20 / N30:

| band r/R | d actual (shell - BeamDyn) | d model | model part: shear centre | **model part: lever slope b** | model part: compliance | each side, model against actual: shell | BeamDyn |
|---|---|---|---|---|---|---|---|
| 0.3 - 0.4 | +0.192 / +0.197 | +0.198 / +0.203 | -0.003 / -0.006 | **+0.189 / +0.196** | +0.012 / +0.013 | +0.262 against +0.298 / +0.266 against +0.303 | +0.064 against +0.106 / +0.063 against +0.106 |
| 0.4 - 0.5 | +0.120 / +0.118 | +0.122 / +0.124 | +0.023 / +0.023 | **+0.085 / +0.085** | +0.014 / +0.015 | +0.223 against +0.286 / +0.224 against +0.285 | +0.101 against +0.166 / +0.101 against +0.167 |
| 0.5 - 0.6 | +0.178 / +0.176 | +0.175 / +0.175 | +0.031 / +0.031 | **+0.131 / +0.133** | +0.013 / +0.012 | +0.302 against +0.380 / +0.297 against +0.378 | +0.127 against +0.202 / +0.121 against +0.202 |
| 0.6 - 0.7 | +0.158 / +0.154 | +0.170 / +0.168 | -0.025 / -0.024 | **+0.183 / +0.181** | +0.012 / +0.011 | +0.245 against +0.341 / +0.243 against +0.336 | +0.076 against +0.183 / +0.075 against +0.182 |

The model reproduces the DIFFERENCE shell - BeamDyn within 3 - 9 % in all four bands and the lever-slope part is the largest part in
all four (71 - 116 % of d). Each side's own increment is missed by a common +0.04 to +0.11 deg (shell 12 - 28 % low, BeamDyn 37 -
59 % low; expectation of addendum 7 "within 20 %": MISS). Diagnostic after the fact (`u1_check_diag.py`, not part of the tool): the
part of F's torque the model left out (its chordwise forces at flap offsets, `-f_x y`, 34 ... 12 kN m) adds +0.048, +0.061, +0.076,
+0.091 deg on the shell and +0.046, +0.057, +0.073, +0.087 deg on BeamDyn (N20); with it the shell is reproduced within 4 % and
BeamDyn within 5 % in three bands, 11 % in 0.6 - 0.7 R. It is the same on both sides and cancels in d.

## 5. Predictions

U2 (pre-set section 2):
* P-U2-1 (all-skin fit residual at the TE points: 0.6 R in [1.2, 5], 0.8 R in [1, 4], 0.95 R in [7, 27] mm): **MISS at all three**
  (7.1 / 7.2, 80.6 / 92.7, 173 / 180 mm). The distortion is 1.4, 20 and 7 times larger than the spread of the reads suggested.
* P-U2-2 (< 1.5 mm at 0.4 and 0.7 R): MISS (2.5 / 3.5 and 17.0 / 18.8 mm).
* P-U2-3 (box corners within 1 mm of the box's rigid motion from 0.3 to 0.7 R): MISS at 0.3 R (2.96 mm) and by 0.02 mm at 0.6 R
  (1.01 / 1.02); HIT at 0.4, 0.5, 0.7 R (0.37 - 0.72 mm).
* P-U2-4 (distortion term has the sign of the stored spread; share 0.5 - 1.5 at 0.6 and 0.95 R): HIT (1.00 / 1.00, 1.13 / 1.18).
* P-U2-5 ((i) as a rotation equals T133's `box_skin` difference within 0.05 deg at 0.4 - 0.8 R): HIT at 0.4, 0.5, 0.7, 0.8 R
  (differences -0.026 to +0.024); MISS at 0.6 R by 0.002 / 0.003 deg (+0.320 / +0.329 against +0.268 / +0.276: rigid fit against the
  affine read of the same box).
* P-U2-6 (flap translation within 5 % of the local deflection): MISS at 0.2 R (-19.7 / -19.6 %) and 0.3 R (-5.4 / -5.5 %); HIT from
  0.4 R outboard (-1.8 % to +1.1 %).
* Controls C-U2a, C-U2b, C-U2c: as expected (section 1).

U1 (pre-set section 4):
* P-U1-1 (BeamDyn control within 0.02 m of the 6x6 weighted mean): MISS at 6 of 7 stations (-0.021 to -0.040 m; HIT at 0.3 R).
* P-U1-2 (band-local 0.5 - 0.7 R, `x_sc(R) - BeamDyn` in [-0.10, -0.02] m): MISS in 0.5 - 0.6 R (-0.125 / -0.127), HIT in 0.6 - 0.7 R
  (-0.084 / -0.083); **in substance MISS: I predicted a section shear-centre offset, and with the lever term removed there is none
  beyond 0.02 m.**
* P-U1-3 (`|x_sc(S) - x_sc(R)|` <= 0.03 m at 0.4 - 0.7 R, read at `in`, box): HIT (<= 0.015 m); its second half (larger when read
  inside the loaded band) MISS (the same within 0.003 m).
* P-U1-4 (parked control moves x_sc by <= 0.01 m): MISS (+0.024, +0.029 m).
* P-U1-5 (box and all-skin reads of x_sc(R) within 0.02 m at 0.3 - 0.7 R): MISS (0.08 - 0.26 m apart at every station).
* P-U1-6 (N20 against N30 within 0.01 m at 0.3 - 0.7 R): HIT (<= 0.005 m, box, st).

Post hoc expectations: addendum 3 (M and F carry the panel distortion, E and C < 10 %): HIT. Addendum 4: b(shell) one sign over
0.3 - 0.7 R HIT; |b| >= 0.005 inboard of 0.5 R HIT in 0.3 - 0.4 R, MISS in 0.4 - 0.5 R (0.0032); |b(BeamDyn)| <= 0.002 HIT;
x_sc(shell) - x_sc(BeamDyn) within 0.05 m HIT in 0.4 - 0.7 R, not determined in 0.7 - 0.8 R. Addendum 5 (box-line slope of the size
of b, one sign): MISS. Addendum 6 (root band residual < 0.02 m): MISS (0.024 / 0.025). Addendum 7 (each side within 20 %; b the
largest part in three of four bands): first half MISS, second half HIT (four of four).

## 6. Statements U1 and U2 allow

Mechanism in 0.3 - 0.7 R (configuration and reads as named; N20 and N30 alike; each statement is of these two linear models under
these loads, not of which is right):
1. It is not an offset or a read: the shell's displacements at the box differ from BeamDyn-linear rigid-section kinematics by a
   rigid motion (what is left at the corners is 0.4 - 1.1 mm from 0.4 to 0.7 R), whose rotation is the T133 difference (U2).
2. It is not a shear-centre POSITION difference: per band the shell's shear centre is within 0.02 m of BeamDyn's and of the 6x6's
   (4.3), where L306's effective shift is 0.03 - 0.12 m; and at 0.5 - 0.8 R the station measurement is inside the method's control
   error. The direct measurement does not confirm L306's shift as a shear centre.
3. It is not the introduction of the load on a deformable skin, as read on the box: the skin introduction moves the measured value
   by <= 0.015 m (station) and <= 0.004 m (band) from 0.4 to 0.9 R.
4. What differs is a twist proportional to the flap bending moment (a bend-twist term): b(shell) - b(BeamDyn) = +0.002 to +0.005
   m/m in every band of 0.3 - 0.7 R; applied to T133's flap-force component it reproduces the twist difference per band within
   3 - 9 % (post hoc, formula corrected once after a number). The 0R 6x6 has no bend-twist term (L305). This is a section /
   structure property difference and belongs to L3. "Effective shear centre closer to the trailing edge" (L306) is this term seen
   through a load whose lever is 20 - 40 m.
5. Separately, the section does distort there (TE 5 - 12 mm off the box's rigid motion), and that distortion is the whole of the
   `box_skin` against `flat_cut` spread (0.05 - 0.1 deg in 0.5 - 0.6 R): it decides which read sees what, not the difference in 4.

Outboard of 0.7 R:
6. The section is not rigid: the trailing-edge panel moves 56 - 249 mm relative to the box at 0.8 - 0.9 R (1.2 - 6.3 deg over the
   chord), driven by the flap force (TE down) and the pitching-moment couple (suction panel up) as the projector puts them on the
   skin. Any all-skin read (`flat_cut`, `ring`) contains this panel motion: -3.83 deg against -2.9 deg on the box at 0.9 R.
7. The box still moves rigidly to 0.4 - 0.5 mm at 0.8 R and 2 mm at 0.9 R; read on the box, shell minus beam kinematics is +0.39 /
   +0.41 deg at 0.8 R, +0.24 / +0.22 at 0.9 R, +0.53 / +0.52 at 0.95 R.
8. The shear centre and b are NOT determined outboard of 0.7 R by this task (one band with two loads, one of them on the read
   section; station values within 0.03 m of BeamDyn's at 0.8 - 0.9 R on the box, 0.13 - 0.20 m away on all skin).

This task changes no row, band or class.

## 7. NOT SHOWN

* The physical origin of the bend-twist term b (laminate coupling, geometry, the webs, something of the element): only inclined
  spar caps were looked at, and they are not supported. Whether SONATA's 0R reduction should carry such a term is not addressed.
* b by a pre-set measurement: it was found post hoc, and its closing check had its sign corrected after a first table. A direct
  test (a pure flap bending moment at a station, shell and BeamDyn) was not run.
* The shear centre and b outboard of 0.7 R, and anything quantitative inboard of 0.3 R: the root band is not beam-like in this
  reading and the +0.42 m station value at 0.3 R is unexplained; the -20 % flap translation at 0.2 R (0.109 against 0.136 m) is
  listed, not examined.
* Whether a trailing-edge panel deflection of 0.2 - 0.4 m at 0.9 R is physical for this laminate, or a consequence of how the
  projector distributes `Np` and `Mp` over the skin nodes, or of the linear solve; what it does to the BEM twist the production
  `flat_cut` read feeds back (D3, W rows): not computed here.
* The exact strip node sets of the projector (S uses the span band, addendum 2); the D3 worth (pp) of any of this; the nonlinear
  term; mesh convergence (two meshes, agreeing within 0.01 m and 0.0003 m/m).
* Why the parked control moves the measured value by +0.024 / +0.029 m (the rotating prestress acts like a small bend-twist
  term on both models; not separated further).
* Independent verification of this task.

## 8. Tests, lint, files

Tests `tools/tests/test_l5tw_t134_section.py`: written before the code and seen failing (`tests_red.out`, module absent); 9 passed
(`tests_green.out`). Disclosed: the first classification rule failed its test and was replaced together with the fixture (addendum
1); the ninth test (`lever_fit`, addendum 4) was written WITH its function, not before, and was never seen failing. `ruff check`
and `ruff format --check` clean (`ruff.out`).
Files: `README.md`, `README_addendum1..8.md` and their hash files; `u2.json`, `u2_tables.md`; `u2_components.json / .md`;
`u1_bd.json`; `n20/`, `n30/` (`u1_solve.json`, `solve-11801309.log`); `u1.json`, `u1_tables.md`; `u1_bendtwist.json / .md`;
`u1_check.json / .md`, `u1_check_first_wrong_sign.md`, `u1_check_diag.py / .txt`; `job-t134_u1-11801309.out`, `bd-11801309.log`,
`submit.log`, `tool_at_job1.txt`; `final_sha256.txt`. Tool `tools/l5tw_t134_section.py` (the login-side steps `u1`, `u2comp`,
`u1bt`, `u1check` were added after the job's copy was taken; the job steps `solve` and `bd` were not edited since, only re-wrapped by
`ruff format`, so the working file's hash is not the one the job ran), sbatch
`scripts/slurm/l5_t134_run.sbatch`. Scratch: `$SCRATCH/l5_twoway/t134/` (fields of the 36 solves per mesh, BeamDyn cases), 105 MB.
Nothing committed.
