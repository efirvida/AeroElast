# L5 T96 RESULT (2026-12-22): what carries the LINEAR twist difference shell - BeamDyn(0R) under the production loads

Pre-set, never edited, hashes checked by both drivers and by the job script before running: `README.md` (`preset_sha256.txt`, 13:56:40Z), `README_addendum1.md` (`addendum1_sha256.txt`, 13:59:29Z, before the one job). Specs covered: **S5** (the W1-W3 rows' linear term attributed, D3's twist channel by derivation), **S6** (SONATA as the structural arbiter: its 0R K16 / K26 is the term, and no stored arbiter says whether it or the shell is right), **S12** (formulation of the shell against a rigid-section 6x6, or implementation: three implementation invariants checked, none fails). Not covered: Zhou rows, any D row by measurement. Nothing edited outside `logs/l5_twoway/t96/`, `tools/l5tw_t96_*.py`, `scripts/slurm/l5_t96_bd.sbatch`; no shell run, no coupled run, no mesher change; not committed.

Tags: **M** measured (stored product or the one job), **D** derived by arithmetic on stored products, **G** guessed. Blade: SONATA style 0R (mesh 400, one build per station, K at eta 0.50 symmetrised, T92 control CO NOT met as pre-set: carried); shell: N20 field of run 11790528 (t64), T14 shell states are N20 / N30 under the T5f loads of the older projector (3 % different from t64: measured, term rho). Nothing is mesh-converged. Sign: shell - BeamDyn, nose-down negative (positive = shell less nose-down).

## 1. Result in one table (README section 3 rules, computed by `tools/l5tw_t96_stage2.py`, not hand-assigned)

| r/R | target L = box - BDlin (T93 U-lin) | d = box - slab (shell read, no BD counterpart) | S = slab - BDlin (structural target) | eps | class on S | what carries S |
|---|---|---|---|---|---|---|
| 0.6 | +0.2671 | -0.0504 | +0.3175 | 0.0225 | **EXPLAINED** (N20; N30 beside EXPLAINED) | c, the shear-twist state (K16 / K26 of the 6x6 against the shell): +0.311 deg = 98 % of S; a, b, p, i, k, rho each < eps |
| 0.8 | +0.3313 | +0.5185 | -0.1873 | 0.1288 | **NOT EXPLAINED** | the b / c split of the shell is not measurable (shell slab bend +7.6, shear -7.5 deg); the one measurable term a = -0.250 (shell GJ lower) is 134 % of S with the opposite pair (b + c = +0.164 as a sum) |
| 0.95 | +0.2474 | +1.7747 | -1.5273 | 0.2014 | **NOT EXPLAINED** | same; a = -0.447 (29 %), the pair b + c = -0.889 is a shell section-distortion read (T83: no read admissible) |

On L (T93's own target) the literal cancelling-pair convention gives NOT EXPLAINED at all three radii (0.6 R: c = +0.311 and d = -0.050 are opposite and both above eps; 0.8 / 0.95 R: d and S are opposite, +0.52 / +1.77 against -0.19 / -1.53): **L(0.6 R) = c + d + 0.007 is the shear-twist term with the read correction; L(0.8 R) and L(0.95 R) are residuals of a read-definition pair**. The difference does not grow outboard of 0.7 R: S(0.6 R) +0.322, S(0.7 R) +0.333 (N20, T5f, M) and L = +0.267 / +0.331 / +0.247 at 0.6 / 0.8 / 0.95 R, steps +0.064 / -0.084 against eps 0.129 / 0.201 [stored, inside eps].

**Overall: the linear twist difference is the shear-twist coupling of the 6x6 (the offset of the shear centre from the reference axis, K16 / K26) against the shell's effective response, measured on both models at 0.6 R and built inboard of 0.7 R; outboard of 0.7 R the shell has no unique section rotation to compare (section distortion) and no term is attributable. Whether the shell or SONATA is right about the shear-centre offset is NOT DECIDED: no stored arbiter exists (section 5).**

## 2. What was run

* Stage 1 (login node, seconds): `scripts/aeroenv.sh python tools/l5tw_t96_arith.py`: exit 0, 9 identity checks True (README hash, L = d + S at three radii to 1e-12, the stored T93 U-lin to 5e-4, 26 common stations, shell GJ / K66(style 2) = the stored factor). Output `stage1.json`. One-off driver; test-first not applicable (reads stored json, writes tables, no reusable logic).
* Addendum 1 hashed, then ONE job: `sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t96_bd scripts/slurm/l5_t96_bd.sbatch` -> **11796069 COMPLETED 0:0 in 00:01:20** (`sacct_bd.out`, `job-t96_bd-11796069.out`, 4 x rc 0): `tools/l5tw_t14_run.py --bd-only --no-tip` UNCHANGED, four BeamDyn standalone invocations (style 2 / 0R x T5f / t64 loads). Allowed because the stored products carry no 0R per-state value (README section 4).
* Stage 2 (login node): `scripts/aeroenv.sh python tools/l5tw_t96_stage2.py`: exit 0; output `stage2.json`. **Deviation (declared): the first run of this driver also required |N20 - N30| <= eps of each of b and c before counting them; that criterion is not in the pre-set (the pre-set has the 3-deg validity flag and, for the model-attribution only, the 0.075 deg stability); it gave NOT EXPLAINED at 0.6 R; it was removed and the pre-set rule applied; the first output is kept as `stage2_run1_unpreset_stability.json`.**
* `scripts/aeroenv.sh ruff check tools/l5tw_t96_arith.py tools/l5tw_t96_stage2.py`: All checks passed (after two `dict.fromkeys` autofixes).

## 3. Controls (pre-set limits, addendum 1)

| control | limit | observed |
|---|---|---|
| C1: style 2, T5f loads, against the stored T14 BeamDyn values (96 values: states, variants, group variants, preload at 0.4 .. 0.95 R) | 0.01 deg | max |difference| 0.0 (bitwise): MET |
| C2: 0R, t64, `full` total against the stored T92 BDlin (0.6 / 0.8 / 0.95 R) | 0.02 | 0.0 at all three: MET |
| C3: style 2, t64, against the stored style-2 t64 total | 0.02 | 0.0 at all three: MET |

The `--bd-only` strips reproduce the stored runs exactly, so the "prototype" strip-binning caveat of the tool has no effect here.

## 4. Predicted against computed, per term (README sections 2 and addendum 1)

**BeamDyn 0R, T5f loads, load-induced twist [deg]** (predicted by rescaling the stored style-2 rate profiles with the 0R / style-2 compliance ratios; 30 of 30 inside the pre-set windows):

| r/R | torque pred / meas | bend | shear | K16 / K26 part | full |
|---|---|---|---|---|---|
| 0.4 | -0.049 / -0.049 | +0.071 / +0.067 | -0.139 / -0.137 | -0.124 / -0.125 | -0.115 / -0.117 |
| 0.5 | -0.142 / -0.140 | +0.143 / +0.135 | -0.278 / -0.271 | -0.245 / -0.243 | -0.273 / -0.274 |
| 0.6 | -0.300 / -0.299 | +0.244 / +0.230 | -0.485 / -0.476 | -0.423 / -0.424 | -0.536 / -0.540 |
| 0.7 | -0.528 / -0.527 | +0.385 / +0.367 | -0.898 / -0.881 | -0.799 / -0.797 | -1.035 / -1.035 |
| 0.8 | -0.798 / -0.797 | +0.525 / +0.503 | -1.554 / -1.537 | -1.419 / -1.420 | -1.821 / -1.824 |
| 0.95 | -1.244 / -1.243 | +0.709 / +0.686 | -2.564 / -2.536 | -2.384 / -2.376 | -3.092 / -3.087 |

The worst miss is the bend state, 0.023 deg at 0.95 R (window 0.03). Variants of the 0R table at 0.6 / 0.8 / 0.95 R (T5f, load-induced; `stage2.json`): full -0.540 / -1.824 / -3.087; K16 = K26 = 0 (`no_shear_twist` = `no_twist_coupling`, K36 = K46 = K56 are exactly zero in the file) -0.153 / -0.530 / -0.893, i.e. **the shear-twist coupling is 72 / 71 / 71 % of BeamDyn's load-induced twist**; `no_ext_bend` (K34 / K35) -0.510 / -1.780 / -3.035 (-0.03 / -0.04 / -0.05); `diag_only` -0.141 / -0.514 / -0.882. K45 (bend-bend) does not enter the twist.

**Shell - BeamDyn(0R) by state, T5f loads, slab read, N20 (shell states stored in T14) [M both sides]:**

| r/R | a torque | b bend | c shear | p preload | i intro | k closure | S_T5f | pair b + c | f (shell share of the K16 / K26 effect) | split valid |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.4 | +0.006 | +0.181 | -0.083 | -0.0047 | 0.0000 | -0.0016 | +0.098 | +0.098 | 0.17 | yes |
| 0.5 | -0.001 | +0.208 | -0.014 | -0.0026 | 0.0000 | -0.0031 | +0.187 | +0.194 | 0.14 | yes |
| 0.6 | -0.001 | +0.019 | **+0.311** | -0.0025 | 0.0000 | -0.0046 | **+0.322** | +0.330 | 0.14 | yes |
| 0.7 | -0.064 | -0.194 | +0.611 | -0.0138 | -0.0002 | -0.0059 | +0.333 | +0.417 | 0.42 | yes (N30: no) |
| 0.8 | -0.250 | +7.617 | -7.453 | -0.0559 | -0.0043 | -0.0066 | -0.153 | +0.164 | 0.87 | **no** |
| 0.95 | -0.447 | +1.242 | -2.131 | -0.1193 | -0.0090 | -0.0066 | -1.471 | -0.889 | 1.41 | **no** |

N30 beside (BeamDyn on the N20 loads; the loads of the two means files differ by 0.05 % at 0.6 R): 0.6 R a -0.001, b +0.092, c +0.232, S +0.317, pair +0.325; f 0.16. The pair b + c is mesh-stable (N20 - N30 0.006 deg at 0.6 R), the split is not (b -0.073, c +0.079: the T14 caveat). For style 2 the same f was 0.23 / 0.24 / 0.27 / 0.58. The load set: rho = S_t64 - S_T5f = -0.005 / -0.035 / -0.056 deg at 0.6 / 0.8 / 0.95 R (< eps at all three).

**Scoreboard of the pre-set (README section 2 and addendum 1):**

| id | pre-set | observed | verdict |
|---|---|---|---|
| H1 | c >= 80 % of S(0.6 R), |a|, |b| <= 0.03 (contradiction line: c < 60 %, |a| or |b| > 0.05) | N20: c 98 %, a -0.001, b +0.019 | HELD at N20; **N30: b +0.092 (> 0.05), c 73 % (between 60 and 80 %): the N30 split misses the line, the pair holds (+0.325)** |
| H2 | pair >= 0, growing 0.4 .. 0.7 R, ratio 0.4 / 0.6 in 0.25 .. 0.55 | +0.098 / +0.194 / +0.330 / +0.417, ratio 0.297 | HELD |
| H3 | step of c between style 2 and 0R <= 25 % of the shell - BD(0R) c difference (> 50 % contradicts) | -0.094 against +0.368: 0.255 at 0.6 R (0.19 at 0.5, 0.29 at 0.7) | MISSED by 0.005 against the 0.25 line, far from the 0.50 line (addendum 1 had predicted 0.27) |
| H4 | a = -0.24 +- 0.10 at 0.8 R, -0.43 +- 0.12 at 0.95 R | -0.250 / -0.447 | HELD |
| H5 | d and S opposite and above eps at 0.8 / 0.95 R; shell slab states invalid there | d +0.519 / +1.775, S -0.187 / -1.527; |bend|, |shear| 7.6 / 7.5 and 1.2 / 2.1 deg (N30 also at 0.7 R) | HELD (stored facts) |
| H6 | rho(0.6 R) within +-0.03; BeamDyn totals t64 - T5f about -0.04 / -0.14 / -0.24 | rho -0.005; totals **-0.008 / -0.022 / -0.034** | rho HELD; the totals MISSED by a factor 5-7 (the BeamDyn response to the larger t64 loads is small; the shell steps -0.012 / -0.056 / -0.091) |
| H7 | adhesive reaches the twist only through GJ and the shear centre; GJ leaves no deficit | shell GJ / GJ_eff(0R) 0.97 .. 1.00 at 0.25 .. 0.5; the torque state is a tie to within 0.013 at 0.4 .. 0.6 R | GJ half HELD; the shear-centre half of (e) NOT ISOLATED (no run) |
| H8 | no stored arbiter of the shear-centre offset | none found (section 0 of the README) | HELD |
| Addendum | pair gap +0.096 / +0.192 / +0.326 / +0.417; shear state +0.321 at 0.6 R; torque gap -0.250 / -0.447 | +0.098 / +0.194 / +0.330 / +0.417; +0.311; -0.250 / -0.447 | HELD |

Torque term (a) is GJ alone at 0.4 .. 0.6 R: BeamDyn(0R) torque state recomputed with the shell's GJ profile against the shell's own torque state: residual +0.009 / +0.004 / +0.013 deg (eps 0.0225) [D]; at 0.7 R -0.029, at 0.8 R -0.183 (> eps 0.129: the GJ-only closure fails there), at 0.95 R not evaluable (the shell GJ of T14 is an extraction from a load at z = 100 m: at eta 0.85 it reads 0.085 of SONATA's, meaningless).

## 5. The class and the question of the task

* **The carrying term** (item 1 of the task): (c), the offset between the load line / reference axis and the shear centre times the shear force. BeamDyn 0R carries it as K16 / K26 (K16 / K11 0.087 .. 0.118 m at eta 0.4 .. 0.6, K26 / K22 0.033 .. 0.048 m; K16 is the one that matters: the C61 rescaling reproduces the stored 0R - style-2 BeamDyn totals to 0.007 / 0.015 / 0.007 deg, the C62 rescaling has the wrong sign [stored check]); the shell reproduces 14 % (0.4 .. 0.6 R) of it, 42 % at 0.7 R. (a) torsion about the shear centre: a tie to 0.013 deg (0.4 .. 0.6 R), GJ alone; outboard the shell GJ is 8-17 % lower (a = -0.25 / -0.45 at 0.8 / 0.95 R, opposite in sign to c). (b) bend-twist: K36 = K46 = K56 = 0; the geometric bend term is shared (|b| 0.019 at 0.6 R N20; N30 +0.092 inside the unstable split). (d) the read: d = box - slab, a shell-only term, -0.05 / +0.52 / +1.77 deg: the dominant term outboard and the reason L(0.8 R) and L(0.95 R) cannot be attributed. (e) SONATA content: the style 2 -> 0R step moves c by -0.094 deg at 0.6 R (25 % of the shell - BD difference), in the direction that WIDENS the difference (the corrected, thicker blade has the larger K16); the trailing-edge adhesive trim reaches the twist through GJ (a tie) and through a shear-centre effect that no stored product isolates.
* **Class under the rule**: 0.6 R EXPLAINED (on S, N20, with the pair stable at N30); 0.8 R and 0.95 R NOT EXPLAINED (shell state split not measurable; L is a read-definition residual). Class of the W1 linear term by this study: the +0.267 deg (46 % of W1's gap in T93) is c (+0.311) with d (-0.050); W2 / W3 linear terms (+0.331 / +0.247) are NOT attributable by state.
* **Property of the models, implementation, or reference** (README section 3 criteria): (iii) our implementation: three stored invariants hold (shell torque against GJ: tie to 0.013 deg at 0.4 .. 0.6 R; load introduction `intro` 0.000; the wrench identity: the three states add to the strip wrench to 2.9e-11) -> nothing points at our frames, load introduction or GJ. (ii) SONATA content against the yaml: the build step moves c by 25 % (< 50 %), and the wrong way: not the carrier. (i) FORMULATION would need N20 - N30 stability of the carrying term <= 0.075 (the pair 0.006 holds, c alone 0.079 misses by 0.004), the BeamDyn side stable across builds within 25 % (0.255 misses by 0.005) and no arbiter against the shell (none exists): **two marginal misses and no arbiter, so the attribution between "shell cross-section deformation and thin-wall content against a rigid-section 6x6" and "SONATA's shear-centre position against the yaml" is NOT DECIDED.** What is measured is that the two models differ in the shear-centre response by a factor 7 at 0.4 .. 0.6 R, in the same direction on three SONATA builds.
* **The one measurement that decides it** (NOT done, by instruction): the shear-centre offset of the yaml laminate at eta 0.25 .. 0.65 from a thin-wall shear-flow solution (the T79 integral extended with the open-section / multi-cell shear flow; independent of the shell, of SONATA and of the deck), compared with K16 / K11 and K26 / K22 of the 0R table and with the shell's effective offset (14 % of it); T79 stores the elastic centre and GJ but no shear centre. For the outboard radii the separate measurement is the box_skin read of the T14 shell states (the shell stage of `tools/l5tw_t14_run.py` plus the T83 read, one N20 dev job, 694 s as recorded), which would give b and c at 0.8 / 0.95 R on a read that passes C3.

## 6. Consequence for W1-W3 and for the +2.025 pp of D3 (DERIVED, not measured)

* W1 (0.6 R, g +0.576): the "linear section term +0.267 (46 %), torsion cannot carry it by sign" of T93 is the shear-twist term [M, 0.6 R, N20, one blade table]; its share of g is 46 % and the nonlinearity +0.209 (36 %) and the read +0.094 (16 %) are unchanged by this study. W1 stays PARTLY by T93's rule but with its linear term attributed to a named model difference.
* W2 / W3: the linear terms +0.331 / +0.247 are inside eps of the 0.6 R value (steps +0.064, -0.084 against eps 0.129 / 0.201) and S does not grow from 0.6 to 0.7 R: consistent with the same difference carried unchanged outboard [D, weak: eps is large]; not attributable by state at those radii.
* D3's +2.025 pp (T93b U-rest, twist channel of AeroDyn's frame): with our chain's sensitivities (T93 TERMS section 3) the linear terms are +0.437 (W1) + 0.740 (W2) + 0.291 (W3) = +1.467 pp of D3 [D, style-2 swap gains, our chain]; if the outboard terms are the same c-difference, this is 72 % of 2.025 pp at our chain's gain, and about 1.2 x of it at AeroDyn's 1.68-1.7 x gain (T93 TERMS section 2.2): the order of magnitude matches, the share is not measurable; only W1's +0.437 pp (22 % of 2.025) rests on a term measured on both models. NOT measured in the AeroDyn frame; no AeroDyn run was made.

## 7. Misses, limits, NOT SHOWN

* Misses: H3 (0.255 against 0.25); H6 second half (BeamDyn t64 - T5f totals, factor 5-7); H1 at N30 (b, c split); the addendum-1 prediction of H3 was 0.27 (measured 0.255).
* Limits carried: one mesh (N20 field; N30 shell states under the T5f loads, BeamDyn on N20 loads); one SONATA build per station at mesh 400; station 0.50 K symmetrised; T92 control CO not met as pre-set; T5f loads (older projector) for the state split, t64 for the totals (rho measured); the shell GJ of T14 is meaningless beyond z 100 m; eps(0.8, 0.95 R) is large (0.129, 0.201), so "inside eps" is weak there.
* NOT SHOWN: the shell's b / c / d at 0.8 and 0.95 R on a read that passes C3 (the box read of the states); an independent shear-centre offset of the yaml; whether the adhesive trim moves the shear centre; the K16 / K26 term of style 0 (not run, the 0R / style-2 pair only); the effect on any D or W row by a coupled or AeroDyn run; the 0.7 R split at N30 (invalid); nothing about Zhou rows.
* Scratch outside the worktree (not removed): `$SCRATCH/l5_twoway/t96/` (four BeamDyn work dirs), `$SCRATCH/tmp/t96/job-11796069/`.

## 8. Files

`README.md`, `README_addendum1.md`, `preset_sha256.txt`, `addendum1_sha256.txt`, `preset_time.txt`, `addendum1_time.txt`, `submit_time.txt`, `jobid_bd.txt`, `sacct_bd.out`, `job-t96_bd-11796069.out`, `bd_{s2,r0}_{t5f,t64}.json`, `stage1.json`, `stage2.json`, `stage2_run1_unpreset_stability.json`, `RESULT.md`, `log_entry_proposed.md`; `tools/l5tw_t96_arith.py`, `tools/l5tw_t96_stage2.py`, `scripts/slurm/l5_t96_bd.sbatch`.
