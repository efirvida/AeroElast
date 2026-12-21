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

| eta | layers | M11 [kg/m] | largest abs(cells/region - 1): layer (material, t mm) | ratio | mass equiv [kg/m] | % of M11 | net mesh excess [kg/m] | % of M11 | layers beyond scale | T79 reference | M11 / T79 - 1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 5 | 3127.45 | 3 (CarbonUD, 0.10) | 0.9110 | -0.010 | -0.000 % | -0.08 | -0.00 % | 0 | computed, outside the validated range | -0.01 % |
| 0.01 | 5 | 2964.68 | 4 (CarbonUD, 0.78) | 0.9004 | -0.083 | -0.003 % | -0.20 | -0.01 % | 0 | computed, outside the validated range | -0.09 % |
| 0.02 | 5 | 2804.98 | 4 (CarbonUD, 1.88) | 0.8940 | -0.214 | -0.008 % | -0.41 | -0.01 % | 0 | computed, outside the validated range | -0.05 % |
| 0.03 | 5 | 2595.53 | 4 (CarbonUD, 3.48) | 0.9056 | -0.350 | -0.013 % | -1.11 | -0.04 % | 0 | computed, outside the validated range | -1.93 % |
| 0.04 | 5 | 2397.84 | 3 (CarbonUD, 5.68) | 0.9132 | -0.520 | -0.022 % | -1.77 | -0.07 % | 0 | computed, outside the validated range | -2.84 % |
| 0.05 | 5 | 2215.44 | 3 (CarbonUD, 8.44) | 0.9265 | -0.655 | -0.030 % | -2.42 | -0.11 % | 0 | computed, outside the validated range | -3.25 % |
| 0.075 | 5 | 1808.48 | 3 (CarbonUD, 17.54) | 0.9532 | -0.881 | -0.049 % | -4.52 | -0.25 % | 0 | computed, outside the validated range | -2.08 % |
| 0.1 | 18 | 1696.12 | 6 (glass_uni, 12.82) | 0.8883 | -2.022 | -0.119 % | +28.01 | +1.65 % | 1 | computed, outside the validated range | +3.83 % |
| 0.15 | 18 | 1024.24 | 7 (glass_uni, 29.42) | 0.9454 | -2.302 | -0.225 % | -6.32 | -0.62 % | 0 | computed, outside the validated range | -0.05 % |
| 0.2 | 18 | 668.45 | 12 (glass_triax, 5.35) | 1.0609 | +8.111 | +1.213 % | +8.08 | +1.21 % | 1 | usable | +2.07 % |
| 0.25 | 19 | 517.98 | 6001 (adhesive, 0.50) | 0.8392 | -0.024 | -0.005 % | +0.26 | +0.05 % | 0 | usable | -0.30 % |
| 0.3 | 19 | 475.57 | 6001 (adhesive, 0.50) | 0.8780 | -0.019 | -0.004 % | -0.27 | -0.06 % | 0 | usable | -0.89 % |
| 0.35 | 19 | 461.37 | 6001 (adhesive, 0.50) | 0.8986 | -0.016 | -0.003 % | -0.24 | -0.05 % | 0 | usable | -0.33 % |
| 0.4 | 19 | 440.92 | 6001 (adhesive, 0.50) | 0.9008 | -0.014 | -0.003 % | -0.05 | -0.01 % | 0 | usable | -0.83 % |
| 0.45 | 19 | 419.23 | 6001 (adhesive, 0.50) | 0.9096 | -0.012 | -0.003 % | +1.25 | +0.30 % | 0 | usable | -0.44 % |
| 0.5 | 19 | 394.20 | 6001 (adhesive, 0.50) | 0.9022 | -0.012 | -0.003 % | +1.84 | +0.47 % | 0 | usable | -0.76 % |
| 0.55 | 19 | 370.66 | 6001 (adhesive, 0.50) | 0.9418 | -0.007 | -0.002 % | +0.80 | +0.21 % | 1 | usable | +0.36 % |
| 0.6 | 19 | 319.20 | 7 (glass_uni, 19.79) | 0.9648 | -0.918 | -0.288 % | -0.39 | -0.12 % | 1 | usable | -0.69 % |
| 0.65 | 19 | 269.22 | 6001 (adhesive, 0.50) | 0.9449 | -0.006 | -0.002 % | +0.15 | +0.06 % | 0 | usable | +0.47 % |
| 0.7 | 19 | 230.49 | 6001 (adhesive, 0.50) | 0.9170 | -0.008 | -0.004 % | +0.01 | +0.01 % | 0 | usable | +1.17 % |
| 0.75 | 19 | 183.55 | 6001 (adhesive, 0.50) | 0.9450 | -0.005 | -0.003 % | +0.06 | +0.04 % | 0 | usable | +1.04 % |
| 0.8 | 19 | 129.44 | 6001 (adhesive, 0.50) | 0.9289 | -0.007 | -0.005 % | -0.05 | -0.04 % | 0 | usable | +1.30 % |
| 0.85 | 12 | 82.77 | 6001 (adhesive, 0.50) | 0.9398 | -0.006 | -0.007 % | -0.10 | -0.12 % | 0 | usable | +0.79 % |
| 0.9 | 12 | 52.27 | 6001 (adhesive, 0.50) | 0.9157 | -0.008 | -0.015 % | -0.07 | -0.13 % | 0 | usable | +1.09 % |
| 0.95 | 12 | 30.86 | 6001 (adhesive, 0.50) | 0.9488 | -0.005 | -0.015 % | -0.04 | -0.12 % | 0 | usable | +0.72 % |
| 1 | 5 | 5.38 | 1 (Gelcoat, 1.00) | 0.9710 | -0.037 | -0.682 % | -0.05 | -0.89 % | 1 | computed, outside the validated range | -3.43 % |

Reading notes (facts): the largest-ratio layer is the 0.5 mm adhesive layer (id 6001) at every station from 0.25 to 0.95 except 0.60 (ratio 0.84-0.95, i.e. cells 5-16 % BELOW region, mass equivalent -0.005 ... -0.024 kg/m) and the thin skins at the root; the metric picks thin layers by construction. Section layout: at 0.00-0.075 the section has one segment and 5 layers (no webs, no adhesive); 18 layers at 0.10-0.20 (two webs, no adhesive layer 6001); 19 at 0.25-0.80; 12 at 0.85-0.95 (5 shell layers, two webs and the adhesive layer 6001); 5 at 1.00 (one segment).

## 3. Layers beyond their scale (`beyond.md`; the complete list: 5)

| eta | id | material | t [mm] | cells/region | n_eq | excess [kg/m] | % of M11 |
|---|---|---|---|---|---|---|---|
| 0.1 | 12 | glass_triax | 24.98 | 1.0447 | +17.6 (scale 6) | +30.603 | +1.804 % |
| 0.2 | 12 | glass_triax | 5.35 | 1.0609 | +23.6 (scale 6) | +8.111 | +1.213 % |
| 0.55 | 12 | glass_triax | 2.00 | 1.0324 | +11.1 (scale 6) | +0.902 | +0.243 % |
| 0.6 | 12 | glass_triax | 2.00 | 1.0256 | +8.8 (scale 6) | +0.663 | +0.208 % |
| 1 | 1 | Gelcoat | 1.00 | 0.9710 | -11.4 (scale 4) | -0.037 | -0.682 % |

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
