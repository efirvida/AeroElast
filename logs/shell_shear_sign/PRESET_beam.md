# Which part of the load and which state give the change of sign? (beam, written 2026-12-30 before the run)

Same beam, loads, stations and central difference as `logs/beam_increment`. Two questions.
1. Rotation: parked (omega 0) against rotating (7.56 rpm). The change of sign "survives parked" if the nonlinear increment
   is at most half of the linear one at 0.6 R and has the opposite sign, or is at most a quarter of it, at 0.8 R. If it survives, the shell
   can be compared parked against parked and needs no centrifugal terms; if not, those terms must come first.
2. Component: the increment is split in its flapwise (F), edgewise (E) and moment (M) parts, each around the same mean.
   Expected from Gözcü et al. 2023 (same blade): the change comes from E. Refuted if F or M carries more than half of the change at 0.8 R.
Gate: rotating with all the parts must repeat `logs/beam_increment/result.txt` within 0.001 deg.
