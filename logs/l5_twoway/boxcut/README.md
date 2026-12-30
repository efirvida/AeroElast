# Coupled runs with the BEM fed by `box_cut`, N20 and N30: rule

**Status: draft, not sealed.** It is sealed (sha256 in `preset_sha256.txt`, tag rev1) before the first run. The equality check of the port has passed on N20 and N30
(`logs/box_twist_read/port/`). Still missing: the nonlinear study of the tip (`logs/tip_nonlinear/`), which decides whether the read may be anchored on the tip section. The job script refuses to start without the seal.

## Question
How much does every row of the accepted table (`logs/l5_twoway/t128/`) move when the BEM reads the rotation of the box instead of the rotation of the whole skin?

## Runs
`cases/l5_twoway_rated/boxcut_n20` and `boxcut_n30`: the cases of the production runs `cut_n20-11800099` and `cut_n30-11800097` with one line changed (`twist_estimator`). Same frozen code plus the port of the read
(commit 3e919611), same extension, same meshes, dead load, 60 s. The production runs are the partners; they are not repeated, which is valid only if the port check says EQUAL for `flat_cut` and for `box_cut`.

## What decides the default
Physics, fixed by the user on 2026-12-30: the read that is most real or consistent, not the one closest to OpenFAST. **The distance to OpenFAST is reported for both reads and decides nothing.**
`box_cut` becomes the default if all of these hold:
1. the tip study allows its outer part (or that part is changed as the study says, before these runs);
2. both runs pass the health gates of `logs/l5_twoway/t135/README.md` section 4, with this folder's names;
3. the change (box minus cut) of D1, D2, D3 and F1 has the same sign on N20 and N30 and differs between them by less than the mesh difference of the production pair, or by less than 0.5 pp;
4. no strip other than strip 0 falls back to the ring.
If one fails, `flat_cut` stays the default, and the reason is reported.

## Prediction, written before the runs
From T135 (`box_skin`, a similar read except at the tip and near the root): D3 moves away from OpenFAST, to a gap of 3 to 4 pp, and F1 leaves the 5 % band. A result far from this needs an explanation before it is used.

## What it cannot say
That the read closer to OpenFAST is more correct; how a nonlinear shell would twist; anything about a blade in service.
