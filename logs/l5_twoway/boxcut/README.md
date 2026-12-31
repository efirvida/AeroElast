# Coupled runs with the BEM fed by `box_cut`: rule

Written before any of these coupled runs. Never edited after its hash is taken (`preset_sha256.txt`, rev1).

## Question
How much does every row of the accepted table (`logs/l5_twoway/t128/`) move when the BEM reads the rotation of the box between the webs instead of the rotation of the whole skin?

## Runs
| Run | Mesh | Read of the twist |
|---|---|---|
| `boxcut_n20`, `boxcut_n30` | N20, N30 | `box_cut`: the box up to z 110.25 m, then a straight line to the section closed by the tip cap |
| `boxheld_n20` | N20 | the same up to z 110.25 m, then the rotation of that last box section kept to the tip |

Each case is that of the production run (`cut_n20-11800099`, `cut_n30-11800097`) with one line changed. Frozen production code plus the ported read, same extension, same meshes, dead load, 60 s. The production runs are the partners;
they are not repeated because the port gives the twists of the reviewed version on both meshes within 5e-13 deg (`logs/box_twist_read/port/`).

## Why the second read of the tip
Beyond the webs no section keeps its shape. The nonlinear study of the outer blade (`logs/tip_nonlinear/`) does not decide how to read it: stable states exist only up to 20 % of the load, and there the tip section turns more than
in linear theory (1.8 deg against 0.2 deg), a case its rule did not foresee. Uncoupled, on the stored mean field, the choice moves D1 = D2 by 0.1 pp and D3 by 0.2 pp, below the threshold of 0.5 pp fixed beforehand, but the tip flap
deflection F1 by 0.8 to 0.9 %, above it. So both are run on N20. They are two assumptions; the true value need not lie between them.

## What decides the default
Physics (user, 2026-12-30): the read that is most real or consistent, not the one closest to OpenFAST. **The distance to OpenFAST is reported and decides nothing.** The argument for the box: the polars belong to the undeformed airfoil, so
the bending of the thin trailing panel is not a twist of the section the BEM knows. `box_cut` becomes the default if all hold:
1. the runs pass the health gates of `logs/l5_twoway/t135/README.md` section 4, with this folder's names;
2. box minus production of D1, D2, D3 and F1 has the same sign on N20 and N30, and the two values differ by less than 0.5 pp (F1: 0.5 % of the deflection);
3. no strip other than strip 0 falls back to the ring;
4. the choice at the tip (`boxheld_n20` minus `boxcut_n20`) is smaller than the change being introduced (`boxcut_n20` minus production) in D3 and in F1. It is quoted beside every result as the uncertainty of the read.
If one fails, `flat_cut` stays the default and the reason is reported.

## Prediction, from the uncoupled calculation (box minus production, N20 / N30)
D3 +1.8 / +1.7 pp, D1 = D2 +1.3 / +1.3 pp, F1 +5 / +5 %; held minus anchored: D3 +0.2 pp, F1 +0.9 %. All move away from OpenFAST in D3. The coupling should reduce them somewhat. A result far from this needs an explanation before it is used.

## What it cannot say
That the read closer to OpenFAST is more correct; how a nonlinear shell would twist; anything about a blade in service.
