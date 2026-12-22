# T91 PRE-SET: deck provenance, 2021 SONATA at `cutoff_style` 0 vs the default

Written 2026-12-22, branch `feat/windio2-support`, BEFORE any SONATA number of this task (none exists: see section 1). Spec: `odd/tasks/l5-two-way.md` T91 (S3, S6), rule L193 (1) (reason before any run). Question source: Q2 / N01 of `odd/tasks/sonata-style0-adoption.md`, `logs/sonata_style0/t8/REPORT.md` E8, 4.4 and the closing-h1 bullet. This file is never edited after its sha256 is stored in `preset_sha256.txt`; results go to `RESULT.md`.

Labels: **M** measured by this task; **R** recomputed from stored tables; **Q** quoted from a document, not recomputed here; **D** derived by labelled arithmetic; **I** inference.

## 1. Feasibility (step 1; read-only, login node; evidence in `feasibility.out`)

Found BEFORE this pre-set was written; it is recorded here because it decides whether the protocol of sections 2-5 can run. No SONATA number was produced or read.

| item asked | result (M, `feasibility.out`) |
|---|---|
| `$SCRATCH/conda-envs/sonata2021` exists | yes (python 3.8.20, conda-meta lists fenics 2019.1.0, mshr, pythonocc-core 7.4.1, occt 7.4.0; `import OCC` works) |
| it imports SONATA | **NO**: `ModuleNotFoundError: No module named 'SONATA'` (`$E/bin/python -I -c "import SONATA"`, exit 1) |
| why | the env holds SONATA / anba4 only as develop-mode links: `site-packages/SONATA.egg-link` and `easy-install.pth` point to `$SCRATCH/tmp/sonata-src/SONATA2021`, `anba4.egg-link` to `$SCRATCH/tmp/sonata-src/anba4_2021`; **neither directory exists** (`ls: cannot access`, exit 2). `$SCRATCH/tmp/sonata-src` holds only `SONATA` (c067e7a, the 2026 pin) and `anba4` (9204862). Same disappearance class as N02 |
| 2021 source obtainable locally | **no**: `SONATA` clone is a shallow single-commit clone (`rev-list --count HEAD` = 1) and does not contain 0790d49 or c43a67a (`fatal: Not a valid object name`); the `anba4` clone does contain 8cea675 (97 commits) but the env link target `anba4_2021` is gone too. Fetching 0790d49 needs the network and a new source tree at the egg-link path = repairing the environment, which this task may not do |
| `cutoff_style` in the 2021 SONATA | **cannot be read**: the 2021 source is not on disk. Whether the 2021 `Blade` accepts the keyword was never tested (L4 of `l3-outboard-...`, REPORT E8). `cutoff.py:36-37, 61-72` was quoted as "the same in 2021 and 2026" by L19 (Q), from a reading whose copy is gone |
| in the 2026 SONATA (c067e7a, for reference only) | parameter `cutoff_style` in `SONATA/classBlade.py:203` (accepted kwarg), `SONATA/classBlade.py:535` (passed to `CBM`), default **2** at `SONATA/cbm/topo/layer.py:58-62` (`None` or non-int -> 2) and `SONATA/cbm/topo/cutoff.py:22` (`cutoff_style=2`; 0 step, 1 linear, 2 round, 3 Bezier, `cutoff.py:24`) |
| 2021 inputs of L12-L19 | windIO v1 yaml: deleted from the tree (`tests/IEA-15-240-RWT.yaml` absent) but rebuildable bit-exact from history (`git show 1298286c^:tests/IEA-15-240-RWT.yaml`, sha256 4b9d1afb...86b); repair 1: `logs/chord_scaled/t3b/make_yaml.py` (also needs `tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml`, present); repair 2 (`ud` filler = copy of `adhesive`): same script; code patch `logs/chord_scaled/t3b/sonata2021_patch.diff` (present, applies to the missing 2021 tree). NOT in the repository: the T3b run driver and the 2021 outputs (`$SCRATCH/tmp/t3b/out/{lo,hi}_r400.log`, directory gone); `sonata2021-env.yaml` (named in L15) is not in `tmp/sonata-src` either |
| other | `import dolfin` in the env fails with `Could not find DOLFIN pkg-config file` when the env is not activated; not diagnosed (activating or repairing the env is outside this task) |

VERDICT OF STEP 1: **not runnable without modifying the environment** (restoring `SONATA2021` and `anba4_2021` source trees). Step 3 is therefore not executed; step 4 applies (NOT OBTAINABLE, `RESULT.md`). Sections 2-5 below are the protocol that WOULD apply the day a 2021 tree is restored by the user, written now so the comparison cannot be tuned afterwards.

## 2. What is asked, and what the stored evidence already says

Stations eta 0.25 / 0.40 / 0.50 / 0.60; quantities EA, EI_flap, EI_edge, GJ, mass per length; reference the upstream deck `tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat` (O01, deck stations equal the table stations); 2021 SONATA 0790d49 + ANBA4 8cea675, windIO v1 yaml with the two repairs, `ud` = copy of `adhesive`, `span_adhesive` default 0.5, mesh_resolution 400, one build per station per style (no replicate: a style difference below the run-to-run scatter cannot be called).

Stored 2021 default-style results (Q, L16, raw 6x6 diagonals / deck, mesh 400): EA 0.990 / 0.996 / 1.004, EI_flap 1.0004 / 1.0005 / 1.0002, EI_edge 0.893 / 0.945 / 1.028, GJ(K66) 0.976 / 0.972 / 0.974 at eta 0.30 / 0.40 / 0.50. Station coverage of the 2021 code (Q, L16): no 2021 result at eta 0.25 is recorded in the files read (the table starts at 0.30); **0.60 crashes inside SONATA 2021** (as 0.55 / 0.70 / 0.601 / 0.699 / 0.701). So of the four requested stations only 0.40 and 0.50 have a stored control; 0.25 is an attempt without control, 0.60 is expected NOT to build (an attempt, reported as built / failed with the error).

Consequence stated now: the stored default already sits on the deck in EA (<= 1 %) and EI_flap (0.05 %). If the 2021 default is style 2 (what `cutoff.py` quoted in L19 says) the deck is style-2-like on those two quantities already, and the run would add one thing only: whether style 0 in the 2021 code moves the section by the amount the 2026 code moves it. If the 2021 code ignored the keyword (or its default were already 0) the run would show style 0 = default, i.e. it cannot discriminate.

## 3. Predictions (D = stored 2026 style-0 / style-2 ratio x stored 2021 default / deck; `preset_predictions.py`, `preset_predictions.out`)

2026 style-0 / style-2 ratios (R, `logs/sonata_style0/t8/recompute.json`), band 0.25-0.65 mean: EA 1.0847, EI_edge 1.0543, EI_flap 1.0814, GJ 1.0143, mass 1.0553 (T84 / T87 values, reproduced). Per station:

| eta | EA | EI_flap | EI_edge | GJ | mass |
|---|---|---|---|---|---|
| 0.25 | 1.0757 | 1.0777 | 1.0423 | 1.0096 | 1.0421 |
| 0.40 | 1.0926 | 1.0883 | 1.0484 | 1.0122 | 1.0592 |
| 0.50 | 1.0889 | 1.0790 | 1.0897 | 1.0123 | 1.0632 |
| 0.60 | 1.0778 | 1.0683 | 1.0415 | 1.0141 | 1.0517 |

Prediction per hypothesis for the 2021 style-0 run / deck (D, stations with a stored default):

* **H2, deck is style-2-like** (default reproduces deck, style 0 lies above by the 2026 ratio): 0.40: EA 1.088, EI_flap 1.089, EI_edge 0.991, GJ 0.984; 0.50: EA 1.093, EI_flap 1.079, EI_edge 1.120, GJ 0.986. At 0.25 and 0.60 (no stored default): style 0 / default = the table above (EA +7.6 / +7.8 %, EI_flap +7.8 / +6.8 %). Mass: style 0 / default +4.2 .. +6.3 % (no 2021 mass is stored).
* **H0, deck is style-0-like** (style 0 reproduces deck, default lies below by 1 / ratio): the 2021 default would have to read EA about 0.92 and EI_flap about 0.92 of the deck at 0.40-0.50. The stored default (EA 0.996-1.004, EI_flap 1.0005) contradicts that, so H0 is predicted NOT to hold; it can only appear if the control fails (then the comparison is void, section 4).
* EI_edge and GJ: predictions are listed for the record but do not classify (section 5): the 2021 edge depends on a `ud` filler chosen by us (deck inside the 0.82-1.18 filler bracket at 0.85, Q L21) and has a 3 % R200 / R400 mesh sensitivity at 0.50 (L16); the 2026 GJ ratio (1.01) is inside any run-to-run scatter.

## 4. Gates (checked before any ratio is read; failure = the comparison is VOID, reported as such, not reinterpreted)

* **G-a input identity**: the v1 yaml rebuilt from git history has sha256 4b9d1afbe6449d57335a253b31e7124909c6c405c2519d86ae183c33e5f7786b; the derived yaml is made by `make_yaml.py` unchanged (variant `adhesive`); the 2021 tree is at 0790d49 / 8cea675 with `sonata2021_patch.diff` applied (hashes printed). If the tree cannot be shown to be those commits: VOID.
* **G-b control (default style reproduces the stored 2021 result)**: at 0.40 and 0.50, mesh 400, the default-style run reproduces the quoted L16 ratios to deck within **0.5 %** in EA and EI_flap and **1 %** in EI_edge and GJ(K66). Reason for the numbers: the quoted values carry 3-4 digits (rounding <= 0.05 %), the code and mesh are the same so a reproduction should be near-exact; 3 % mesh sensitivity of the edge is between different meshes (R200 vs R400), not at the same one. Also CarbonUD area at 0.50 within 1 % of 0.1473 m2 (Q, L17). Failure of any: VOID.
* **G-c the keyword acts**: the style actually used is read back from the built layers (`Layer.cutoff_style`, as `tools/l7n_sonata.py:23` does for 2026) and CarbonUD area at 0.50 is reported for both styles; a style-0 area that is not larger than the default's by more than 3 % (2026 effect: +9 %) means the keyword is inert in the 2021 code: class **neither (inert)**.
* One build per station and style; any station that does not build is reported with its error and drops out of the classification (it is never substituted by an interpolation).

## 5. Decision rule (fixed now)

r(s, k, q) = 2021 run at style s, station k, quantity q, divided by the deck value. Classifying quantities: **EA and EI_flap** (set by the cap area, REPORT E1 / E4 / E5; the two the 2021 default reproduces to 1 % / 0.05 %). Usable stations U: stations of {0.25, 0.40, 0.50, 0.60} where both styles build and, if a stored default exists, G-b passed. Need |U| >= 2 including 0.40 and 0.50 (the two with a control); otherwise **neither (insufficient)**.

* **deck is style-2-like** iff for every k in U and q in {EA, EI_flap}: |r(2) - 1| <= 0.02 AND |r(0) - 1| >= |r(2) - 1| + 0.05.
* **deck is style-0-like** iff the same with the roles of the styles exchanged.
* **neither** in every other case, named by its cause: inert keyword (both styles within 0.02 of the deck, or G-c), both styles beyond 0.02, a split between quantities or stations, insufficient stations. VOID if G-a or G-b fails (not a class).

Where the numbers come from: 0.02 is larger than the largest stored default deviation on EA and EI_flap at 0.30-0.50 (1.0 % and 0.05 %), smaller than a quarter of the predicted style shift (7-9 %), and the 0.05 margin is below that shift by 2-4 pp. They are fixed here, not tuned. EI_edge, GJ and mass are reported with their ratios and are NOT used in the class: filler-dependent / within scatter (section 3). A class here is a statement about the 2021 SONATA code and the deck's EA and EI_flap, not about NREL's input file (N01 stays open: nothing here reads NREL's SONATA input or its `cutoff_style`).

## 6. Scope and what this task does not do

No anchor, band, tolerance, registry, store row, reference or default is changed. No environment is modified, nothing is installed, no network access. Test-first does not apply: `preset_predictions.py` is a one-off arithmetic driver under the log directory (no reusable tool code). Outputs: `feasibility.out`, `preset_predictions.{py,out}`, `RESULT.md`, `log_entry_proposed.md`.
