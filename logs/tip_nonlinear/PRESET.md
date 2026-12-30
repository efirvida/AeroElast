# What does the outer blade really do under its production load? (written 2026-12-30, before any run)

Model: the shell of the coupled runs (N20; N30 as a check), only the elements outboard of a clamped section at z 100 m (control: 90 m). Load: the stored mean nodal load of the coupled run, as the BEM projector spreads it over the skin,
fixed direction, fractions 0.02 to 1. Linear solution and corotational nonlinear solution (`tools/corotational_shell.py`), stable states only (no negative eigenvalue, no viscosity left, residual <= 1e-6 of the applied load).
Reads, span component of the best rigid motion of: B = the skin between the web lines, W = the whole skin; at z 105, 110 m (webs present), 114.6 m (no webs) and T = the section closed by the tip cap. All relative to the clamp.
Known before: linear, whole blade (`odd/tasks/box-twist-read.md` on fix/boxread): T - B(110) = +0.70 deg where a beam allows about 0.1; W - B = +0.9 deg at 105 - 110 m; B at 114.6 m = 7.6 deg.

Ratios nonlinear / linear at full load:
  r1 = W - B at 105 m (trailing panel read as twist), r2 = T - B(110) (the anchor of `box_cut`), r3 = B(110) - B(105) (the box itself).
Rule: r1 < 0.5 -> the whole-skin read contains a deflection the panel would not have; r1 > 0.8 -> it stands on this ground (the argument of the polars remains).
      r2 > 0.8 -> `box_cut` may anchor on the tip section; r2 < 0.5 -> it must not, and the outer part follows the box; between: the difference is quoted as uncertainty.
      The two clamp positions must agree on the class; otherwise not decided.
Not included: bending of the inner blade (compression of the suction side at the clamp section), centrifugal tension, pressure as a true surface load, imperfections.
If the march does not reach full load, the ratios are given at the last stable load, with linear at the same load, and labelled so.

Amended before any nonlinear result (only the linear solution had been seen): the best rigid motion of a thin section measures the slope of the chord almost alone (linear W - B 1.79, T - B 1.84 deg), not what `box_cut` reads.
The read is now that of `box_cut` made exact for large rotation: length-weighted affine fit of the clipped contour (class `BoxCut`, branch fix/boxread), rotation of its polar decomposition, span component; W with the window open.
In the small-rotation limit it is the mean of slope and slide, as in `box_cut` and `flat_cut`. Ratios and rule unchanged. Skins are cut at z 105, 110, 114.6 m and at the tip-cap section.

Linear answer with this read and with the tip cap (the structural test mesh leaves the tip open, the coupled runs close it), clamp 100 / 90 m, seen before the nonlinear runs: W - B(105) +0.77 / +0.64, T - B(110) +1.02 / +0.96,
B(110) - B(105) +0.16 / +0.16 deg; the coupled runs read +0.9, +0.70 and +0.15. Same sign and size, not equal: the ratios carry the answer, not the absolute values.
