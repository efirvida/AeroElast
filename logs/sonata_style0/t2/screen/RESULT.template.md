# sonata-style0-adoption T2 closing step: RESULT — the per-layer read at all 26 adopted stations (style 0, base, SONATA mesh 400)

2026-12-21. Pre-set: `README.md` of this directory (sha256 `312e2f7dfad41d221526a6ffb662627857159df21a6ae2f890f5714ca84fad2a`, `README.sha256` stamped 10:56:45, embedded in `scripts/slurm/sonata_style0_t2_screen.sbatch` together with the reader's sha256 `3a30ee04...a034`; both verified at the start of the job: `README.md: OK`, `layer_read.py: OK`). Not edited. No band invented; no station accepted or rejected. Nothing committed.

## 0. Verdict in one paragraph

All 26 adopted stations built (job 11794921, `sequana_cpu_dev`, COMPLETED 0:0, 4 min 29 s) and were read per layer with the v3 reader unchanged. **No station has a layer-1001-type mesh excess**: nowhere does a layer's cell area exceed its region by an amount like the 38-fold of 0.54 / 0.555 (the largest |cells/region - 1| over layers is a thin layer of negligible mass at every station, section 2). **Five stations have a layer beyond the derived regular-defect scale**: eta 0.10 (layer 12, +17.6 cell-equivalents, +30.6 kg/m = +1.80 % of M11), 0.20 (layer 12, +23.6, +8.1 kg/m = +1.21 %), 0.55 (layer 12, +11.1, +0.90 kg/m = +0.24 %), 0.60 (layer 12, +8.8, +0.66 kg/m = +0.21 %) and 1.00 (layer 1 Gelcoat, -11.4, -0.037 kg/m = -0.68 % of the 5.38 kg/m tip mass); layer 12 is the inner shell skin, the layer that already carried +0.9 ... +3.2 % at mid-span in the mass probe. At the other 21 stations every layer is within its scale. The net mesh excess (cells minus the exact regions) is within +-0.5 % of M11 at 22 of 26 stations and is +1.65 % at 0.10, +1.21 % at 0.20, -0.62 % at 0.15, -0.89 % at 1.00. `noadh` was not done (section 6).

## 1. Job, gates

| item | result |
|---|---|
| job 11794921 `s0t2_screen` | COMPLETED 0:0, 00:04:29, `sequana_cpu_dev` `--ntasks=1`, node sdumont6048 (the earlier jobs ran on sdumont6259); 26 of 26 stations `ok` (5-9 s each), no failure, exit 0 |
| G-1 identity with job 11794912 (0.40, 0.45, 0.50, 0.55, 0.60, 0.65: per-layer cells and region areas, per-material totals) | **PASS**: all six `reproducible`, largest relative difference **0.0** (a different node, same mesh bit for bit) |
| G-2 sum(rho x cells) = stored replicate-1 M11 | **PASS**: 25 `reproducible`, 1 `scattered-accepted` (eta 0.10: -1.44e-6, the known cross-process scatter of that station, T2 M 1.1e-6), 0 finding; layers + core = total to 1.1e-15 |
| G-3 T79 recomputation = stored | **PASS**: max relative difference 0.0 at the 14 stored stations (mass and per-material areas) |
| G-4 manifest (1367 files: the 1260 of the mass probe + `massprobe/`) before / after | **PASS**: identical (`checksums_compare.out`); `git status --short`: only the new sbatch |
| G-5 tool tests | 141 passed (tool and tests unchanged in this step); `ruff` clean on the record scripts |

## 2. The 26-row table (`stations.md`; `analyze.py`)

Columns as pre-stated (README section 3): largest |cells/region - 1| over the layers (layer id, material, thickness in mm), its ratio, its mass equivalent rho x (cells - region) in kg/m and in % of M11; net mesh excess = cell mass minus (rho x regions + core) in kg/m and % of M11; number of layers beyond their scale (|n_eq| > 4, or > 6 for layer 12 where the section has two webs); the T79 class; M11 / T79 - 1 (shown for every computed station, usable or not).

@@TABLE@@

Reading notes (facts): the largest-ratio layer is the 0.5 mm adhesive layer (id 6001) at every station from 0.25 to 0.95 except 0.60 (ratio 0.84-0.95, i.e. cells 5-16 % BELOW region, mass equivalent -0.005 ... -0.024 kg/m) and the thin skins at the root; the metric picks thin layers by construction. Section layout: at 0.00-0.075 the section has one segment and 5 layers (no webs, no adhesive); 18 layers at 0.10-0.20 (two webs, no adhesive layer 6001); 19 at 0.25-0.80; 12 at 0.85-0.95 (5 shell layers, two webs and the adhesive layer 6001); 5 at 1.00 (one segment).

## 3. Layers beyond their scale (`beyond.md`; the complete list: 5)

@@BEYOND@@

Context for each (`layers_s0/*.json`): at 0.10 and 0.20 layer 12 is the thick inner skin of the root region (24.98 mm and 5.35 mm, `minLen` 35.8 and 33.2 mm; region 0.353127 and 0.068647 m^2, cells 0.368901 and 0.072828 m^2: +4.5 % and +6.1 % of the layer), the net mesh excess of the station is the same number (+28.0 and +8.1 kg/m); at 0.55 and 0.60 it is the 2 mm inner skin already seen in the mass probe (+3.2 %, +2.6 %); at 1.00 it is the 1 mm Gelcoat of a section with `minLen` 2.6 mm (cells 0.000996 against region 0.001026 m^2, -3.0 %, 11.4 cells of that size). Every other layer of every station, including all four web skins (1001, 3001, 3002, 5001) and the carbon layers, is within its scale (|n_eq| <= 4; web skins <= 1.5, carbon <= 2.3).

## 4. The T79 reference (`t79_reference.py`, `t79_areas.json`)

* **Usable** (computes and every geometry gate inside the range spanned by the 14 stored stations): **0.20 ... 0.95 (16 stations)**. M11 / T79 - 1 over them: -0.89 % ... +2.07 % (0.30 -0.89, 0.40 -0.83, 0.50 -0.76, 0.60 -0.69; 0.20 +2.07, 0.80 +1.30, 0.70 +1.17, 0.90 +1.09); T79's own conventions span 0.21-1.18 % in mass at those stations (a / no truncation / full webs). M11 lies inside the span of the three variants at 2 of the 16 (0.55, 0.65) and outside it by 0.16-1.43 pp at the other 14 (largest: 0.20, +1.43 pp above the largest variant; then 0.30 -0.89, 0.40 -0.83).
* **No usable reference (10 stations): 0.00, 0.01, 0.02, 0.03, 0.04, 0.05, 0.075, 0.10, 0.15 and 1.00.** All compute (no exception) but are *computed, outside the validated range* by the pre-stated rule: the web-plane gate is 350-394 mm at 0.00-0.075 and 1.00 (stored range 0.15-20.5 mm) because T79 builds two webs there while SONATA's section has none (5 layers, one segment: the yaml's web layers are absent at the root and the tip), 73.9 and 25.4 mm at 0.10 and 0.15; the LE-arc gate is above the stored maximum at 0.05, 0.075, 0.10 (7.0e-4, 1.75e-3, 1.97e-3 against 6.3e-4) and the relative-thickness gate at 0.03, 0.075, 0.10, 0.15 (6.3e-3, 5.0e-3, 1.1e-2, 6.7e-3 against 2.8e-3; the thick circular root airfoils are outside the model's validation, D). T79 has no model of a root cylinder's non-layer structure, and the `root` and `joint` entries of the yaml are not read (D). Their M11 / T79 - 1 is printed in the table for information only (-0.01 ... -3.25 % at 0.00-0.075, +3.83 % at 0.10, -0.05 % at 0.15, -3.43 % at 1.00).

## 5. Consequence for the adopted table (facts only; no station accepted or rejected)

* All 26 stations of the adopted table were read per layer at mesh 400 in style 0 with the reader of the mass probe. **No station carries a mesh excess of the layer-1001 kind** (that excess was +76 ... +84 kg/m in a 1.2 mm layer whose cells were 38 times its region); the probe stations 0.54 and 0.555 that carry it are not stations of the table.
* **Stations with a layer beyond its derived scale: 0.10, 0.20, 0.55, 0.60, 1.00**, all of them by layer 12 (inner skin) except 1.00 (Gelcoat). Mass effect on the table's M11: +30.6 kg/m (+1.80 %) at 0.10, +8.11 kg/m (+1.21 %) at 0.20, +0.90 kg/m (+0.24 %) at 0.55, +0.66 kg/m (+0.21 %) at 0.60, -0.037 kg/m (-0.68 %) at 1.00. At 0.10 the table's M11 is itself the cross-process scattered station of T2 (spread 1.1e-6 in M, negligible against the layer's +1.80 %). The effect of these excesses on each stiffness was **not measured** (it needs a build without the excess, which SONATA does not offer); the one measured sensitivity is the 0.555 layer-1001 pair (K11 x4.49, GJ x2.11), which does not apply to an inner-skin excess.
* At the other 21 stations every layer is within its scale; the net mesh excess is -0.25 ... +0.47 % of M11 at 20 of them (the 21st, 0.15, is -0.62 %) and |net| <= 0.5 % at 22 of the 26 stations in all; the four with more are 0.10 (+1.65 %), 0.15 (-0.62 %; no layer beyond its scale, the sum of small layer differences), 0.20 (+1.21 %) and 1.00 (-0.89 %).
* Independent mass reference: at the 16 stations 0.20-0.95 M11 is -0.89 ... +2.07 % against T79 (conventions 0.21-1.18 % wide); at 0.00-0.15 and 1.00 there is no usable T79 reference (section 4), so the mass of those 9 + 1 stations rests on the layer-region comparison alone (net mesh excess -0.62 ... +1.65 % at 0.00-0.15, -0.89 % at 1.00).
* Not covered: `noadh`; stations off the deck grid; the stiffness effect of any residual.

## 6. Skipped / deviations

* **`noadh` was not done**: the v3 reader has no `noadh` path and was to be used unchanged (stated in the README before the run); the job took 4:29 for the base variant, so time would have allowed a second run with another reader.
* The T79 extension's classification uses the literal rule "outside the range spanned" (below the minimum counts as outside, e.g. 0.00 and 0.02 have LE-arc and thickness errors BELOW the stored minimum, which is better than any stored station; they are outside only through the web-plane gate).
* `t79_reference.py` needed two fixes before its first complete run (the `Station` attribute is `layer_arcs`; an ordering bug in a print), no effect on numbers.
* Scratch outside the worktree, not deleted: `$SCRATCH/tmp/sonata_style0_t2_screen/job-11794921`. `RESULT.template.md` (assembly template) is left in this directory.
