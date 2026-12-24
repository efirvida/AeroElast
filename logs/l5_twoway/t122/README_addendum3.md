# T122 ADDENDUM 3 (2026-12-24): the flat-cut read on T119's seven stored meshes (post hoc, no solve)

Written after the two-mesh flat-cut table of addendum 2 was read (0.8 R: N30_S30 - N20_S20 0.134 -> 0.039 deg under K, 0.122 -> 0.024 under K_eff) and BEFORE any flat cut on another mesh. POST HOC, but on fields that did not enter addendum 2 (N15_S30, N20_S15, N20_S25, N20_S30, N40_S30), so it is a real test of it.

* Fields: `logs/l5_twoway/t119/fields/<mesh>_base_<op>.npz` (skin nodes), skin connectivity from the cached mesh, matched by coordinates (<= 1e-6 m, one to one).
* Reads: `cut-point` and `cut-strip` of addendum 2, the SAME heights on all meshes. Families and criterion: T119's own (`CHORD_FAMILY`, `SPAN_FAMILIES[20]`, `verdict`, band = max(1 %, 0.01 deg)), unchanged.
* Reported beside the production ring read: value per mesh, T119 label, spread of the last three levels and spread over all seven meshes.
* Meaning: spread over the seven meshes below half of the ring's = the explanation of addendum 2 holds beyond the two meshes that suggested it; not below half = it was particular to them. A label other than CONVERGED stays not converged, whatever the spread.
