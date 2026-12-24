# T122 ADDENDUM 2 (2026-12-24): a flat section cut at the same height on both meshes (post hoc, prompted by the data)

Written after all `base` and `cap` solves, both eigen runs and T120's stored all-ring profiles were read; BEFORE any flat-cut read exists. The `area` job (addendum 1) is running and unread. `README.md` and addendum 1 are not edited. POST HOC: it was suggested by what was seen and can support an explanation, not prove it.

**What prompted it.** Under K the N20_S20 / N30_S30 difference is 0.155 deg at strip 39 (z 93.1 m) and at most 0.063 deg on every other strip outboard of 90 m; the 0.8 R value is mostly strip 39. T120's rings of N20_S20 at z 92.45 - 93.65 m are not flat sections: span extent 0.28 - 0.34 m (0.16 m just inboard) and perimeter 6.5 m (6.03 m just inboard). N30_S30 has a 0.1 deg wiggle at z 92.8 - 93.4 m.

**Read `cut`.** Intersect the skin elements with the plane `X . span = z`, interpolate the displacement linearly along the cut edges, fit the same affine field with the wall length of the cut as weight, take the antisymmetric part (the production estimator's definition, without node rings; on a flat cut rigid bending gives no in-plane motion). Not a production read, not proposed as one.
* `cut-point`: at the heights the production strips read (the same height on both meshes: the mean of the two rings), interpolated to 0.6 / 0.8 / 0.95 R as production does.
* `cut-strip`: mean of the cuts every 0.1 m over each strip's height (half the distance to the neighbours), interpolated the same way.
Increment from eta 0.25 with the same read.

**Meaning (words of README section 3, against the production ring difference N30_S30 - N20_S20):** `cut-point` below half = the shape of the node rings is a main cause; `cut-strip` below half while `cut-point` is not = the read samples a real short ripple at one point; neither = the displacement field itself differs over metres of span.
