# L5 T86 RESULT (2026-12-20): the T73 recipe on the T71 (Zhou 0 / 0, N20) field with OpenFAST's Zhou-configuration profiles

Sections 0-7 of `README.md` (the pre-set) are not edited; this file is the result. N20 ONLY (33091 nodes / 33138 elements, the T71 run's mesh), CCBlade's rotor integral (D3 = thrust delta, D1 = power, D2 = torque, pp of rigid; effect = variant minus ours),
static replay of the mean field (54-60 s, gravity ON) at 24 azimuths. Reference = OpenFAST `flex_bem_lc` (T38; SONATA BeamDyn, tilt 0 / precone 0, gravity off, loose DT 0.01, last revolution to 60 s,
`$SCRATCH/l5_twoway/t38/flex_bem_lc/run.out`, sha256 238240c5c24e...). Products: `carrier.json` (the profile table, G-R), `bands.json` (the job), `table.{json,md}`, `report.out`, `job-l5t86_zhou-11794326.out`.

## 1. Job and gates

* Job **11794326**, `sequana_cpu_dev --ntasks=4 --time=00:19:00`, `sacct.out`: `11794326|l5t86_zhou|sequana_cpu_dev|4|COMPLETED|00:06:35|0:0` (start 17:32:55, end 17:39:29). The submission was refused 15 times with `AssocMaxSubmitJobLimit`
  (one direct try at 17:18:34, then 14 tries one minute apart; the T84 / T85 workers held the slots; `submit.log`) and accepted at the 16th, 17:32:52; the script was not edited while it waited. Import proof printed: `aeroelast`, `_aeroelast`, `force_projection` from
  the T69 snapshot (HEAD 1d906bfa), the one the run used. Run 11792251 COMPLETED 0:0 (checked by the job). One job, no rerun.
* The slurmstepd line at the head of the job log (`Unable to create TMPDIR [/tmp/...]`) is the node's own default TMPDIR; the script sets `TMPDIR=$SCRATCH/tmp/l5_t86/job-11794326` right after (AGENTS: temporary directory).
* Gates (README 5, all limits as pre-set, none changed); every one **PASS**:

| gate | limit | observed |
|---|---|---|
| G-R profiles read back (`carrier.out`, `carrier.json`) | 1e-6 rel / 1e-6 deg / 1e-9 / 794 samples | thrust, power, torque, tip flap, tip edge, tip rotation, `kp`, `z_qp`: all differences 0.0; 794 samples: PASS |
| G-R split arithmetic | -13.477 / -7.058 (0.0005 pp), +1.934 / +0.211 (0.001 pp) | OpenFAST loose D3 / D1 / D2 -13.477152 / -7.058043 / -7.058041; ours minus OpenFAST **+1.934489 / +0.210931 / +0.210927** pp: PASS |
| G-C stored flexible read (csv last revolution vs `zhou.json`) | 1e-9 | thrust, power 0.0: PASS |
| G-C no-swap closure, V0 against the stored T71 flexible values | 0.2 % and 0.2 pp | power +0.1482 %, torque +0.1482 %, thrust +0.0489 %; D1 / D2 / D3 +0.1381 / +0.1381 / +0.0433 pp: PASS (larger than T73's 0.003-0.006 % as anticipated in README 5: the gravity 1P fluctuation; inside the limit, which was not widened) |
| G-T rigid twin | 1e-4 | 0.0 in thrust, torque, power: PASS |
| G-W twist reached (all strips with a ring read) | 0.01 deg | whole 0.0023, inboard 0.0010, W1 0.0021, W2 0.0021, W3 0.0023 deg: PASS (whole twist needed a second pass, 0.0244 -> 0.0023 deg, as T73's did) |
| G-A additivity, four bands vs whole twist | 0.05 pp | D1 / D2 / D3 +0.0005 / +0.0005 / +0.0008 pp: PASS |
| information: azimuth spread of CCBlade's integral | expected 0 | 0.0 in every variant (rigid and V0 printed) |

Replay values: rigid twin 2.544467 MN / 16.395659 MW (equal to the stored twin); V0 2.251868 MN / 15.295664 MW against the stored 2.250768 MN / 15.273029 MW.

## 2. THE TABLE (`table.md`; N20, ONE mesh; CCBlade integral; effect = variant minus ours, pp of rigid; rotor change in % of ours; F1 / E1 = whole field swapped, W1-W3 and inboard = the twist swapped only at the strips of the band: inboard 24, W1 10, W2 9, W3 10 of 53 strips)

| row | band | dD1 power | dD2 torque | **dD3 thrust** | dP % | dQ % | dT % | share of the +1.934 pp thrust part |
|---|---|---|---|---|---|---|---|---|
| F1 flap | whole span | -0.5545 | -0.5545 | **-0.3731** | -0.594 | -0.594 | -0.422 | +0.193 |
| E1 edge | whole span | -0.0941 | -0.0941 | -0.0340 | -0.101 | -0.101 | -0.038 | +0.018 |
| W1 | 0.5 - 0.7 R | -0.1893 | -0.1893 | **-0.7875** | -0.203 | -0.203 | -0.890 | +0.407 |
| W2 | 0.7 - 0.875 R | -0.2181 | -0.2181 | **-0.6792** | -0.234 | -0.234 | -0.767 | +0.351 |
| W3 | 0.875 R - tip | +0.3609 | +0.3609 | +0.4380 | +0.387 | +0.387 | +0.495 | -0.226 |
| inboard | root - 0.5 R | -0.0129 | -0.0129 | -0.0860 | -0.014 | -0.014 | -0.097 | +0.044 |
| whole twist | all strips | -0.0599 | -0.0599 | -1.1156 | -0.064 | -0.064 | -1.261 | +0.577 |
| sum of the four bands | added | -0.0594 | -0.0594 | -1.1148 | -0.064 | -0.064 | -1.260 | +0.576 |

Share = `-effect / 1.934489` (positive = toward OpenFAST's loose value). Power: the gap +0.2109 pp is only 0.011 pp above the 0.2 pp resolution (S5 L185 (1)), so its shares (flap +2.63, ...) are ratios to a barely resolved gap and are not read.

Comparison table against T73 on the coned production field (CCBlade, D3 = thrust; the number the pre-set analogy used; different field, different carrier = Richardson `carrier_fo`, nodal not shown here):

| swap | T73 coned N20 CCBlade dD3 | T86 Zhou N20 CCBlade dD3 |
|---|---|---|
| flap | -0.3055 | -0.3731 |
| edge | -0.0223 | -0.0340 |
| W1 | -0.8456 | -0.7875 |
| W2 | -0.4973 | -0.6792 |
| W1 + W2 | -1.3429 | -1.4668 |
| W3 | +0.7724 | +0.4380 |
| inboard | -0.1005 | -0.0860 |
| whole twist | -0.6711 | -1.1156 |

The fed twist increment (OpenFAST `RDzr` minus ours, deg, the strip nearest each station): -0.509 at 0.605 R, -0.244 at 0.803 R, +0.384 at 0.941 R. Inside W2 it is -0.635 ... -0.549 up to r/R 0.80 and changes sign at 0.80-0.84 R (-0.244, +0.046, -0.024, +0.167), as in T73: the W2 effect is the net of two halves (the split was not run).

## 3. Measured against predicted and the pre-set reading, applied literally (README 6)

| prediction (basis **G**) | band | measured | inside? |
|---|---|---|---|
| P1: W1 + W2 move the thrust delta | -1.5 .. -1.0 pp | **-1.4668 pp** (W1 -0.7875, W2 -0.6792) | **YES** (0.0332 pp inside the lower edge) |
| P2: flap swap moves the thrust delta | -0.3 .. -0.2 pp | **-0.3731 pp** | **NO**: 0.0731 pp beyond the edge, 1.24 times the upper magnitude |

Gates G-R, G-C, G-T pass; the variants P1 needs (`twist_W1`, `twist_W2`) pass G-W. Exactly one of x1, x2 is inside its band (the neither-inside clause does not apply) -> **class: PARTLY** (`table.json` `reading.class`). Not "confirmed"
(P2 missed), not "not confirmed" (P1 hit). No band, gate or class was changed after the numbers appeared. P2's miss was disclosed as possible in README 3 (the CCBlade analogue of the same recipe on the coned field is -0.3055, already
outside the band; the Zhou field gives 1.22 times that).

Reported beside the class, not entering it (README 6): the single-field deformation swaps flap + edge + whole twist sum to -1.5228 pp of D3 = **78.7 % of the +1.934 pp** ours-minus-OpenFAST part (W1 + W2 alone 75.8 %); +0.41 pp remain (loads / aerodynamic response / the carrier's DT and gravity-off difference / interactions: no part of
that remainder is attributed here). The sum rests on additivity of three single-field swaps that was not tested in this configuration (the all-fields variant was not run; T68 measured D3 additivity of 0.002 pp on the coned field).
For power the same sum is -0.708 pp against a +0.211 pp part: the swaps would move our D1 to -7.56, past OpenFAST's -7.058 by 0.50 pp (over-closure; the flap swap carries -0.55 of it). The power row Z6 was not predicted and is not read.

## 4. What this supports and what it does not

* Supports (as pre-set): swapping OpenFAST's own Zhou-configuration twist profile in the bands W1 and W2 alone lowers our thrust delta by 1.47 pp of rigid, the size predicted by analogy with D3, and the flap swap lowers it by a further 0.37 pp
  (more than predicted). Together the deformation fields account for 78.7 % of the +1.934 pp that separates our chain from OpenFAST + SONATA in the Zhou configuration, i.e. Z5's ours-minus-OpenFAST part behaves like D3: carried
  mainly by the twist deficit inboard of 0.875 R, with the flap channel second. The W3 band works the other way (+0.44 pp, as in T73's +0.77) and the whole-twist effect (-1.12) is larger than on the coned field (-0.67).
* Does NOT support: any statement about OpenFAST-minus-Zhou (-0.433 pp) or about Z6; the CAUSE of the profile differences (the section / structure terms of T68 9.6 and the L3 residuals are untouched); mesh convergence (**N20 only, one mesh,
  one run, one carrier: nothing here is shown converged**); the nodal definition (not measured in this configuration; the stored +1.934 is in CCBlade / RtAero and so is this test); a coupled response (static replay at fixed
  deformation; the coupled structure would adapt to the changed loads, T73 section 10); a Richardson-extrapolated or gravity-on OpenFAST reference (the carrier is the loose DT 0.01 gravity-off run: the OpenFAST delta moves -0.036 pp thrust with
  gravity, `flex_bem_g_lc`, not used); that the W2 band effect is the gap at 0.8 R (it is the net of two halves); that a share is a cause.
* The Z5 gap of +1.501 pp splits into ours-minus-OpenFAST (+1.934) and OpenFAST-minus-Zhou (-0.433); **this test speaks only to the first part.**

## 5. Checks, deviations, files

* Tests: RED = collection error (`tests_red.out`, module absent); GREEN 29 passed (`tests_green.out`); `ruff check` on the two new files: All checks passed (`ruff.out`); PRESERVE `scripts/aeroenv.sh python -m pytest tools/tests -q -p no:cacheprovider -k "l5tw_t68 or l5tw_t73 or l5tw_t86"`: 190 passed, 2065 deselected (`tests_preserve.out`). The T73 tool and test were not edited (`git diff --stat` on `tools/l5tw_t73_bands.py`, `tools/tests/test_l5tw_t73_bands.py`, `logs/l5_twoway/t73`: empty), so its stored `table.json` is unchanged by construction. The participant job is verified by its gates, not by unit tests.
* Deviations: (1) the `carrier` step was also run once on the login node (4.7 s, `carrier.out`) before the submission, as a check of G-R; the job re-ran it (same sha256 and zero differences) and overwrote `carrier.json` with identical content;
  (2) the job function is a copy of T73's (the T73 tool is not editable by design), so the twist convergence, gain probe and evaluation are a second copy of that code; (3) no nodal column (precone 0 case; the nodal tools are coned-specific);
  (4) the additivity gate G-A is reported but, as pre-set, does not withdraw the reading.
* New: `tools/l5tw_t86_zhou_bands.py`, `tools/tests/test_l5tw_t86_zhou_bands.py` (29 tests), `scripts/slurm/l5_t86_zhou.sbatch`; this directory: `README.md`, `RESULT.md`, `log_entry_proposed.md`, `carrier.{json,out}`, `bands.json`, `table.{json,md}`, `report.out`, `sacct.out`, `submit.log`, `job-l5t86_zhou-11794326.out`, `tests_{red,green,preserve}.out`, `ruff.out`.
* Scratch outside the worktree (not deleted): `$SCRATCH/tmp/l5_t86/job-11794326` (the job's TMPDIR, empty) and `$SCRATCH/tmp/l5_t86` (login-node TMPDIR of the carrier check).
* NOT an independent verification; no native review of the new tool.
