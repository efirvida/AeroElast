# L5 T119 ADDENDUM 1 (2026-12-24): how the common load's strips are matched to a mesh's participant

Written after the smoke job 11798970 (no factorisation, one mesh, N20_S20) stopped BEFORE mapping any load, and before any load-mapping number, solve or twist of this unit. The pre-set (`README.md`, sha256 `adb65cb2...`, unchanged) is not edited.

**What failed.** Section 3 of the pre-set says "The strips must be the participant's BEM strips (driver raises otherwise)", and the driver compared the source's `r[m]` column with the participant's strip radii to 1e-9 m. The source (`logs/l5_twoway/t28/means.npz`) is the mean of a COUPLED run, and its `r[m]` is the deformed radius: 3.97001 ... 120.48566 m against the undeformed 3.97 ... 120.97 m (53 strips in both; difference up to about 0.5 m at the tip). The check was an error of the driver, found by the smoke: T35, whose load this unit declares to use, matches the strips BY INDEX and records the radius difference without gating on it (`tools/l5tw_t35_static_proxy.py` lines 143, 159).

**Replacement (driver, `common_load`).** The source must have the participant's NUMBER of strips (raise otherwise); the strips are matched by index, as T35; the largest radius difference is recorded per mesh (`load_<mesh>.json`: `strip_r_max_abs_diff_vs_source_m`). No tolerance is introduced on it.

**What protects the load instead (unchanged gates of the pre-set, section 4).** G-load-ctl: on N30_S30 the mapped field must equal T35's stored `proxy_n30s.npz` node by node to 1e-9 relative L2, which fails if the strips were mis-matched; G-conserve: every mesh's resultant force (1e-9) and moment about the hub (1e-3) against that stored field. Both withhold as written.

Nothing else changes: matrix, load, operators, reads, gates, criterion, outcome statements. Also recorded: the smoke's `JOBS` list was cut at its comma by `--export` (it ran `N20_S20:base` with an empty thread count); the next smoke passes `JOBS` through the environment so that the floor variant is exercised.
