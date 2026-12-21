# sonata-style0-adoption T2 (S1, S3): RESULT — SONATA-derived artefacts regenerated with `cutoff_style` 0 at new paths

2026-12-20, branch `feat/windio2-support`, tree HEAD `a4703af2` + untracked: `tools/sonata_style0_t2.py`, `tools/tests/test_sonata_style0_t2.py`, `scripts/slurm/sonata_style0_t2_{rep,conv}.sbatch` (nothing committed, staged or pushed). Pre-set: `README.md` (sha256 `5421f61df3ccd5f224bba671f5cbce971c2c0ebf8185d5c73f277f43c4d00166`, recorded in `README.sha256` at 22:18:20, BEFORE the first job; the README was not edited afterwards). Every deviation is in section 9. Mesh of every table: SONATA mesh 400 (convergence evidence: section 7).

## 0. Verdict in one paragraph

All artefacts of README section 1 were built at new paths under `logs/sonata_style0/t2/`; no stored product changed (G-3: the 462-file manifest is byte-identical before and after). **Reproducibility (R = 3 independent processes, mesh 400, style 0): 26 of 27 `base` stations and 26 of 26 `noadh` stations are `reproducible` (<= 1e-9; 25 / 24 of them bitwise 0.0); ONE station is `scattered-accepted`, `base` eta 0.1 (K 1.26e-5, M 1.06e-6, bound 1e-3); no `finding`, no failed station in any replicate.** The adopted table (replicate 1) differs from T84's stored table only at eta 0.1 (K 9.3e-6, M 1.0e-6, `scattered-accepted`) and at eta 0.2 (5.2e-14, `reproducible`). **Findings the parent must read** (none decided here): (1) **style-0 station 0.555 is anomalous**, reproduced bit-identically in T84 and in all three replicates: M11 442.7 kg/m (+27.9 % against the yaml mass, +19.4 % above the direct 0.55 station and 38.7 % above 0.60), K11 x4.49 against 0.55 and x5.60 against 0.60, GJ x2.11 and x2.91 (wording corrected post-hoc, section 12); no table reads it, but it means the interpolation of Q4 cannot be rebuilt from style-0 stations (interpolating style-0 0.50 and 0.555 puts GJ at 2.03x and M11 at 1.18x the direct 0.55); (2) **SONATA fails to mesh eta 0.5 at mesh 800** in two independent processes (`UnboundLocalError: tmp_idx`, `mesh_byprojection.py:193`), so the 400 -> 800 step is NOT measured at the one station where the 200 -> 400 step is large (GJ +6.9 %, EI_edge +6.4 %, M11 +1.5 %); (3) gate G-1 therefore FAILS for `conv/m800` (only), literally; (4) the eta 0.1 outcomes of T2's three replicates are three more distinct values (10 clusters among 19 style-0 files now; largest distance anywhere still 8.1e-5).

S1 covered: the regeneration part of T2 (tables, `noadh`, centres, BeamDyn blade, decks, with the reproducibility rule and gates). S3 covered: the rule, the gates and the convergence subset were stated before any job; two preliminary jobs only (3 replicates + 1 convergence), one post-hoc single-station re-submission (section 9) after a failure and a source read; no sweep.

## 1. Artefacts (old path / new path / sha256)

New paths are relative to `logs/sonata_style0/t2/`. Old products were only READ (G-3). File digests are sha256 of the file; directory digests are sha256 over (relative path, file sha256) of every file in sorted order (`artefact_sha256.out`).

| id | style-2 counterpart (old path, sha256 prefix) | new path | new sha256 prefix |
|---|---|---|---|
| A01 + A02 base stations | `logs/l3v2/p7n71/sonata` (51 files) `2ceb9d372031`; `.../sonata_extra` (3 files) `1f8c7cb34c27` | `base/r1/`, `base/r2/`, `base/r3/` (82 files each: 27 `eta_*` + `status.json`) | `17365cc14ed5` / `41798b1ef275` / `ffb20a5ae11d` |
| A03 `noadh` stations | `logs/l3v2/p7n71/sonata_noadh` (53 files) `c11ad7a9fa4f` | `noadh/r1/`, `r2/`, `r3/` (79 files each: 26 `eta_*` + `status.json`) | `eb58e96e637d` / `0da208206d18` / `ebd06495bf9a` |
| A04 base table | `logs/l3v2/p7n71/sections/sonata_yaml.json` `cad5495fe1cf` | `products/sonata_style0_base_r1.json` | `e539ba0333ef` |
| A05 `noadh` table | `.../sections/sonata_noadh.json` `f5d2b817c020` | `products/sonata_style0_noadh_r1.json` | `edad0946f916` |
| A06 centres | `.../sections/centres_deck_sonata.json` `5d786dacceba`; `centres_deck_noadh.json` `e084ddc69476` | `products/centres_deck_sonata_style0.json`; `products/centres_deck_noadh_style0.json` | `206a1e1fa1e8`; `bcf9302bdbaf` |
| A09 BeamDyn blade (K and M of replicate 1) | `logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat` (style 2) `7fd81ce35295`; T84 style 0: `logs/l5_twoway/t84/IEA-15-240-RWT_BeamDyn_blade_sonata_style0.dat` `cb24f9449ef2` | `products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_t2.dat` | `1891864880f0` |
| A10 decks (inputs only, not run) | `$SCRATCH/l5_twoway/t44/ref_dt{010,005,0025,00125}/flex` (q0, style 2, read only) | `decks/ref_dt{010,005,0025,00125}/flex/` (5 files each) + `common` symlink | `e43ddda82e25` / `449c74e2a719` / `b8106ef9543d` / `d3b587d255de` |
| convergence meshes | none | `conv/m200/` (19 files), `conv/m400/` (19), `conv/m800/` (17: eta 0.5 missing) | `450ea6d40fb6` / `92ee2e793578` / `8c4bbc1f6d00` |
| T84 style-0 references (not mine, read only) | table `logs/l5_twoway/t84/sonata_style0_table.json` `c23d4c0ced63`; stations `logs/l5_twoway/t84/sonata_style0` (55 files) `2e86aae2b093` | - | - |

Full 64-digit digests are in `artefact_sha256.out`. Reports: `readback.json`, `spread.{json,md}`, `vs_t84.{json,md}`, `convergence.{json,md}`, `convergence_summary.out`, `step2_report_r1.{json,out}` (T84's own `l5tw_t84_gate.py report` on the replicate-1 table), `bound.json`, `decks.json`, `station055.{py,out}`, `eta01_clusters.{py,out}`, `checksums_{before,after}.json`, `checksums_compare.out`, `git_status_{before,after}.txt`, `sacct.out`, `job-*.out`, `red.out`, `red_convergence_missing.out`, `green*.out`.

Configuration actually built (as pre-set, confirmed by the job logs and the stamps): yaml sha256 `af51499e4d4b35293f9c6bca7701a9af6df0b3884c532891b1cc133efd420978`, SONATA `c067e7a`, ANBA4 `9204862`, mesh 400, `--cutoff-style 0` explicit, no hash-seed or thread pin (each job log prints `PYTHONHASHSEED=unset OMP/OPENBLAS/MKL_NUM_THREADS=unset`, `nproc 1`, host `sdumont6036`).

## 2. Jobs (`sacct.out`)

| job | what | partition | state | elapsed |
|---|---|---|---|---|
| 11794551 `s0t2_r1` | replicate 1: `base` 27 stations (266 s station time), `noadh` 26 (256 s) | `sequana_cpu_dev` `--ntasks=1` | COMPLETED 0:0 | 00:08:55 |
| 11794554 `s0t2_r2` | replicate 2 (270 s, 261 s) | `sequana_cpu_dev` | COMPLETED 0:0 | 00:09:02 |
| 11794557 `s0t2_r3` | replicate 3 (251 s, 247 s) | `sequana_cpu_dev` | COMPLETED 0:0 | 00:08:45 |
| 11794561 `s0t2_conv` | convergence: 6 stations x meshes 200, 400, 800 (one FAILED build: eta 0.5 mesh 800) | `sequana_cpu` `--ntasks=1 --time=01:00:00` | COMPLETED 0:0 | 00:03:43 |
| 11794565 `s0t2_conv2` | post-hoc re-submission of the same script, only eta 0.5 mesh 800 rebuilt (FAILED again, same error) | `sequana_cpu_dev` (`--time=00:19:00` on the command line, script not edited) | COMPLETED 0:0 | 00:00:20 |

Every `l7n_sonata.py` process of the five jobs exited 0 and wrote `status.json` (a failed station does not change the exit code: the driver records it as `FAILED`); every `base` / `noadh` station is `ok` in all three replicates (53 of 53 each). Submission: the first attempt got job 11794551; two more were refused (`AssocMaxSubmitJobLimit`, 3 slots incl. two pending jobs of another task), so r2 and r3 were submitted one at a time when a slot freed. **Consequence: the three replicates ran one after another on the same node `sdumont6036`, not concurrently**; they are separate processes of separate jobs (T1's jobs also ran on that node). The conv job went to `sequana_cpu` by the README rule (`squeue -u $USER -p <partition> -t R`: 0 running on both `sequana_cpu` and `sequana_cpu_bigmem`, one pending job of another task on each).

## 3. Gates (README section 5)

| gate | result | evidence |
|---|---|---|
| G-1 read-back (style 0, variant, mesh, yaml, every station ok) | **PASS for `base/r1-3`, `noadh/r1-3`, `conv/m200`, `conv/m400`; FAIL for `conv/m800`** (read literally: the directory has a station that is `FAILED` and has no stamp or file: `eta 0.500000 is "FAILED UnboundLocalError ..."`). Every station that exists in `conv/m800` is stamped style 0, mesh 800. The failure is a SONATA meshing failure (section 7), not a style mismatch; stated literally, not re-labelled PASS | `readback.json`, `cmd_readback.out` (exit 1) |
| G-2 blade vs T84 | **PASS** (no `finding`): 25 stations `reproducible`, 1 (eta 0.1) `scattered-accepted` (K 9.3e-6, M 1.0e-6); sha256 differ (`18918648...` vs `cb24f944...`) as expected | `vs_t84.json`, section 6 |
| G-3 stored products unchanged | **PASS**: `checksums_before.json` and `checksums_after.json` both 462 files, `compare-manifest` exit 0 (`added 0, removed 0, changed 0`), the two manifest files are byte-identical (sha256 `3f63b122...db47`). `git status --short` after: only the two tool files and the two sbatch files (untracked) | `checksums_compare.out`, `git_status_after.txt` |
| G-4 decks | **PASS**: in all four decks only `IEA-15-240-RWT_BeamDyn_blade.dat` differs from q0's and equals the N-A09 blade | `decks.json` |
| G-5 tool tests | **PASS**: `scripts/aeroenv.sh python -m pytest tools/tests/test_sonata_style0_t2.py -q`: 43 passed; `ruff check` on the two files: All checks passed; the neighbours `test_sonata_style0_callers.py test_l7n_sonata.py test_sonata_style0_resume.py test_l5tw_t84_gate.py test_l5tw_t84_of.py`: 82 passed | `green_final.out`, `ruff_final.out`, `preserve_neighbours.out` |
| jobs | each COMPLETED 0:0; no `FAILED` line except eta 0.5 mesh 800 (jobs 11794561 and 11794565); no `refusing` / `did not take` line | section 2 |

## 4. Replicate spread, every station (`spread.json`, `spread.md`; max pairwise `max|dX|/max|X_ref|` over both orderings of the 3 pairs, mesh 400; class by `max(K, M)`: reproducible <= 1e-9, scattered-accepted <= 1e-3, finding above)

| eta | base K | base M | base class | noadh K | noadh M | noadh class |
|---|---|---|---|---|---|---|
| 0.000 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.010 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.020 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.030 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.040 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.050 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.075 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.100 | 1.26e-05 | 1.06e-06 | scattered-accepted | 1.38e-13 | 2.86e-17 | reproducible |
| 0.150 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.200 | 7.13e-14 | 2.01e-17 | reproducible | 5.64e-14 | 4.02e-17 | reproducible |
| 0.250 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.300 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.350 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.400 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.450 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.500 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.550 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.555 | 0 | 0 | reproducible | - | - | (not built) |
| 0.600 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.650 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.700 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.750 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.800 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.850 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.900 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 0.950 | 0 | 0 | reproducible | 0 | 0 | reproducible |
| 1.000 | 0 | 0 | reproducible | 0 | 0 | reproducible |

Counts: `base` 26 reproducible, 1 scattered-accepted, 0 finding (27 stations; 25 bitwise 0.0; eta 0.2 at 7.1e-14); `noadh` 26 reproducible, 0 scattered, 0 finding (24 bitwise 0.0; eta 0.1 at 1.4e-13, eta 0.2 at 5.6e-14). The two stations that moved at round-off level are the same two in both variants (0.1, 0.2) and the same two T1 saw.

Station eta 0.1, `base` (the only scattered station), `eta01_clusters.out`: pairs of replicates K / M: r1-r2 1.03e-5 / 1.06e-6, r1-r3 6.4e-6 / 1.0e-9, r2-r3 1.26e-5 / 1.06e-6 (worst pair 2-3). The three replicates are three distinct outcomes, none equal to T84's stored file (distances 9.3e-6, 1.8e-6, 1.4e-5), none equal to any of the 16 files of T1: among the 19 style-0 station-0.1 files (mesh 400) there are now 10 clusters at 1e-9 and 31 of 171 pairs agree; the largest distance between any two files is still T1's 8.1e-5 (a2 vs c), T2's replicates lie inside it. **The adopted replicate 1 at eta 0.1 is therefore one outcome of a distribution whose width is about 1e-5 (K) and 1e-6 (M) in these three, up to 8.1e-5 over 19 files.** The `noadh` section at eta 0.1 is reproducible to 1.4e-13 (three outcomes equal to round-off): the scatter belongs to the `base` section there; not diagnosed.

## 5. Replicate 1 against T84 (`vs_t84.json`, `vs_t84.md`; reference = T84, same two-class rule)

| eta | table K | table M | class | station file K | station file M | blade K | blade M |
|---|---|---|---|---|---|---|---|
| 0 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.01 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.02 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.03 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.04 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.05 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.075 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.1 | 9.34e-06 | 1.02e-06 | scattered-accepted | 9.34e-06 | 1.02e-06 | 9.34e-06 | 1.02e-06 |
| 0.15 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.2 | 5.22e-14 | 4.02e-17 | reproducible | 5.22e-14 | 4.02e-17 | 5.22e-14 | 4.02e-17 |
| 0.25 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.3 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.35 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.4 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.45 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.5 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.55 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.555 | - | - | - | 0 | 0 | - | - |
| 0.6 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.65 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.7 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.75 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.8 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.85 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.9 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 0.95 | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |
| 1. | 0 | 0 | reproducible | 0 | 0 | 0 | 0 |

Table (26 stations): 25 reproducible, 1 scattered-accepted (eta 0.1: K 9.34e-6, M 1.02e-6), 0 finding. Station files (27 incl. 0.555): same classes (26 reproducible, 1 scattered-accepted). Blade file (26 stations): same. Eta 0.2 differs by 5.2e-14 (as T1's gate run did: T84's own eta 0.2 file is the odd one out of the four runs that exist). Band means of replicate 1 against A04 / the deck / T79 (`step2_report_r1.out`) equal T84's to the 6th digit (the stations that differ lie outside 0.20-0.85): EA / EI_edge / EI_flap / GJ r1/A04 1.0847 / 1.0543 / 1.0814 / 1.0143 (0.25-0.65), 1.0706 / 1.0537 / 1.0661 / 1.0136 (0.20-0.85); mass gate (L3 mean rule) 2.48 % (14 stations), worst station 0.55 +5.76 % (T84: the same).

## 6. Station 0.55 (Q4) and the mass clause (Q3): reported, NOT decided (`station055.out`)

* Style 0 builds 0.55 directly in all three replicates, in `noadh`, in the convergence set and in T84; the table's 0.55 is that station (`notes[1]` = `[]`); style 2 failed there and A04 carries a linear interpolation of 0.50 and 0.555 (`notes[1]` = `[0.55]`). Direct style-0 0.55 / A04's interpolated value: K11 1.019, K22 1.043, EA 1.084, EI_edge 1.054, EI_flap 1.097, GJ 1.025, M11 1.059; replicate 1 = T84's station to 0.0.
* **Station 0.555 (style 0) is anomalous** (`station055.out`, neighbourhood table). K11 4.23e8 against 9.4e7 at 0.55 and 7.5e7 at 0.60 (x4.49 against 0.55, x5.60 against 0.60), GJ 3.43e8 against 1.63e8 and 1.18e8 (x2.11 and x2.91; wording corrected post-hoc, section 12), M11 442.7 kg/m against 370.7 (0.55) and 319.2 (0.60) (+27.9 % against the yaml mass 346.17, where style 2 at 0.555 is +0.5 % and style 0 at 0.50 / 0.55 / 0.60 are +4.4 / +5.8 / +3.9 %); EA, EI_edge, EI_flap and the shear K22 are continuous. It is bit-identical in T84 and the three replicates (<= 1e-9). No table uses it (the 26 deck stations do not include 0.555). Consequence for Q4: the "interpolation retained" alternative cannot be rebuilt from style-0 stations: linear interpolation of style-0 0.50 and 0.555 at 0.55 (w = 0.909) is 4.19x K11, 2.03x GJ and 1.18x M11 of the direct station (label D, arithmetic only; `|K_interp - K_direct| / max = 1.7e-2`, M 1.0e-1). The cause (an overlap / duplicated material area at that mesh, probably related to the layer ends at 0.55-0.555) is NOT diagnosed: a mesh-only material-area read of 0.55 / 0.555 (`tools/l5tw_t84_sonata.py areas`) would show which material, and was not run.
* Mass at 0.55: M11 370.66 kg/m, yaml `inertia_matrix` mass 350.48 -> **+5.76 %** (T84 +5.76 %, same station); A04's interpolated style-2 value -0.17 %. The mass trend of the style-0 stations against the yaml is +1.6 % (0.40), +3.5 (0.45), +4.4 (0.50), **+5.8 (0.55)**, +3.9 (0.60), +3.4 (0.65): 0.55 sits about 1.5 pp above its neighbours, which is the pattern one would expect if the 0.555 artefact has a milder form at 0.55 (a hypothesis, not tested). Mass gate over 0.20-0.85: mean |rel| 2.48 % (L3 mean rule 5 %: met), worst station 0.55 +5.76 % (per-station clause 5 %: not met; style 2: mean 2.91 %, worst 0.30 -6.52 %, also not met). **Q3 and Q4 are open.**

## 7. Convergence of the section discretisation (`convergence.json`, `convergence.md`; base variant, style 0, single builds, stations 0.1, 0.25, 0.5, 0.55, 0.8, 0.95; evidence only, no pass band)

| eta | quantity | mesh 200 | mesh 400 | mesh 800 | step 200->400 | step 400->800 |
|---|---|---|---|---|---|---|
| 0.100000 | K11 | 2.419740e+09 | 2.425260e+09 | 2.425733e+09 | +0.228 % | +0.019 % |
| 0.100000 | K22 | 4.038343e+09 | 4.043588e+09 | 4.036165e+09 | +0.130 % | -0.184 % |
| 0.100000 | K33 | 2.800311e+10 | 2.810277e+10 | 2.812363e+10 | +0.356 % | +0.074 % |
| 0.100000 | K44 | 7.442035e+10 | 7.508415e+10 | 7.535988e+10 | +0.892 % | +0.367 % |
| 0.100000 | K55 | 5.554511e+10 | 5.559124e+10 | 5.556377e+10 | +0.083 % | -0.049 % |
| 0.100000 | K66 | 2.621927e+10 | 2.626878e+10 | 2.625228e+10 | +0.189 % | -0.063 % |
| 0.100000 | M11 | 1.690589e+03 | 1.696121e+03 | 1.696772e+03 | +0.327 % | +0.038 % |
| 0.250000 | K11 | 2.736281e+08 | 2.737011e+08 | 2.736130e+08 | +0.027 % | -0.032 % |
| 0.250000 | K22 | 4.999442e+08 | 4.991639e+08 | 4.991917e+08 | -0.156 % | +0.006 % |
| 0.250000 | K33 | 2.151428e+10 | 2.151753e+10 | 2.151825e+10 | +0.015 % | +0.003 % |
| 0.250000 | K44 | 3.033123e+10 | 3.035739e+10 | 3.036835e+10 | +0.086 % | +0.036 % |
| 0.250000 | K55 | 1.655243e+10 | 1.655447e+10 | 1.655447e+10 | +0.012 % | -0.000 % |
| 0.250000 | K66 | 1.014903e+09 | 1.016880e+09 | 1.017425e+09 | +0.195 % | +0.054 % |
| 0.250000 | M11 | 5.177001e+02 | 5.179813e+02 | 5.179695e+02 | +0.054 % | -0.002 % |
| 0.500000 | K11 | 1.070499e+08 | 1.087367e+08 | not measured | +1.576 % | not measured |
| 0.500000 | K22 | 3.128235e+08 | 3.127385e+08 | not measured | -0.027 % | not measured |
| 0.500000 | K33 | 2.132666e+10 | 2.146082e+10 | not measured | +0.629 % | not measured |
| 0.500000 | K44 | 1.495651e+10 | 1.591141e+10 | not measured | +6.384 % | not measured |
| 0.500000 | K55 | 4.649740e+09 | 4.650740e+09 | not measured | +0.022 % | not measured |
| 0.500000 | K66 | 1.892095e+08 | 2.023495e+08 | not measured | +6.945 % | not measured |
| 0.500000 | M11 | 3.882889e+02 | 3.941975e+02 | not measured | +1.522 % | not measured |
| 0.550000 | K11 | 9.421638e+07 | 9.409399e+07 | 9.394877e+07 | -0.130 % | -0.154 % |
| 0.550000 | K22 | 3.042075e+08 | 3.040969e+08 | 3.039422e+08 | -0.036 % | -0.051 % |
| 0.550000 | K33 | 2.046592e+10 | 2.047773e+10 | 2.047119e+10 | +0.058 % | -0.032 % |
| 0.550000 | K44 | 1.318627e+10 | 1.318963e+10 | 1.318930e+10 | +0.025 % | -0.003 % |
| 0.550000 | K55 | 3.644750e+09 | 3.646917e+09 | 3.645964e+09 | +0.059 % | -0.026 % |
| 0.550000 | K66 | 1.633472e+08 | 1.629176e+08 | 1.624392e+08 | -0.263 % | -0.294 % |
| 0.550000 | M11 | 3.699502e+02 | 3.706628e+02 | 3.702420e+02 | +0.193 % | -0.114 % |
| 0.800000 | K11 | 3.610622e+07 | 3.607963e+07 | 3.604410e+07 | -0.074 % | -0.098 % |
| 0.800000 | K22 | 4.322469e+08 | 4.319288e+08 | 4.317018e+08 | -0.074 % | -0.053 % |
| 0.800000 | K33 | 7.468258e+09 | 7.470070e+09 | 7.470810e+09 | +0.024 % | +0.010 % |
| 0.800000 | K44 | 9.333412e+08 | 9.359743e+08 | 9.372754e+08 | +0.282 % | +0.139 % |
| 0.800000 | K55 | 4.768777e+08 | 4.769904e+08 | 4.770185e+08 | +0.024 % | +0.006 % |
| 0.800000 | K66 | 3.714990e+07 | 3.712963e+07 | 3.710251e+07 | -0.055 % | -0.073 % |
| 0.800000 | M11 | 1.293229e+02 | 1.294401e+02 | 1.294800e+02 | +0.091 % | +0.031 % |
| 0.950000 | K11 | 8.709921e+06 | 8.681219e+06 | 8.693878e+06 | -0.330 % | +0.146 % |
| 0.950000 | K22 | 9.694582e+07 | 9.696123e+07 | 9.696891e+07 | +0.016 % | +0.008 % |
| 0.950000 | K33 | 1.131262e+09 | 1.131490e+09 | 1.131604e+09 | +0.020 % | +0.010 % |
| 0.950000 | K44 | 1.283256e+08 | 1.284682e+08 | 1.285545e+08 | +0.111 % | +0.067 % |
| 0.950000 | K55 | 3.650371e+07 | 3.651023e+07 | 3.651272e+07 | +0.018 % | +0.007 % |
| 0.950000 | K66 | 6.472501e+06 | 6.464078e+06 | 6.464771e+06 | -0.130 % | +0.011 % |
| 0.950000 | M11 | 3.085078e+01 | 3.086025e+01 | 3.086716e+01 | +0.031 % | +0.022 % |

Reading aids (arithmetic on the table above, `convergence_summary.out`; no band): maximum |step| over the six diagonals and M11 per station: eta 0.1 200->400 0.89 % (EI_edge), 400->800 0.37 % (EI_edge); 0.25 0.20 % / 0.054 % (GJ); **0.5 6.9 % (GJ) / not measured**; 0.55 0.26 % / 0.29 % (GJ; M11 +0.19 % / -0.11 %: the step does not shrink); 0.8 0.28 % / 0.14 % (EI_edge); 0.95 0.33 % / 0.15 % (K11). At 0.1, 0.25, 0.8 and 0.95 the MAXIMUM 400->800 step is 2-4 times smaller than the maximum 200->400 step (2.4, 3.6, 2.0, 2.3); this holds for the maximum only, not for every quantity (K22 at 0.1 grows 0.130 % -> 0.184 %, K66 = GJ at 0.8 grows 0.055 % -> 0.073 % in magnitude); at 0.55 even the maximum does not shrink (wording corrected post-hoc, section 12). The replicate spread of the same stations at mesh 400 is 0 (0.25, 0.5, 0.55, 0.8, 0.95) and 1.3e-5 (eta 0.1), so the steps above are not noise except possibly the smallest ones at eta 0.1 (spread 1.3e-5 = 0.0013 %).
**Eta 0.5, mesh 800: SONATA fails** (`UnboundLocalError: local variable 'tmp_idx' referenced before assignment`, SONATA `cbm/mesh/mesh_byprojection.py:193`: `tmp_idx` is only bound when some B-spline accepts the projection, otherwise the stale `projected_point` of the previous node is used), in job 11794561 and again in job 11794565 (two independent processes; `conv/m800/status_attempt1_job11794561.json` keeps the first status). The job log carries only the filtered line (the sbatch greps `Traceback|Error`), so the traceback frames are not in the log; the location is from the exception text and the source. Consequence: at the station where mesh 400 is furthest from mesh 200 (GJ +6.9 %, EI_edge +6.4 %, K11 +1.6 %, M11 +1.5 %; style 2 showed the same 6 % on GJ at 0.50 for mesh 200, `l3-outboard-section-stiffness.md` L12), **this unit shows no evidence that mesh 400 is converged for the quantities at eta 0.5**; that cell is "not measured", nothing was tried at another mesh (600, 1200) because that is a sweep nobody asked for. What the table does NOT show: convergence of the couplings (K16, K26 ...), of the other 21 stations or of `noadh`. No statement of convergence "for the quantity reported" is made for any table of this unit beyond the stations and quantities above.

## 8. The literal reading of each pre-set rule

* **(a) artefact list**: built as listed, with these differences: none in the list; `0.545 / 0.549 / 0.551` and the rigid / `t3` decks were not built, as pre-set.
* **(b) reproducibility**: R = 3 done (3 jobs). Class counts: base 26 / 1 / 0, noadh 26 / 0 / 0 (reproducible / scattered-accepted / finding). The only scattered station (`base` 0.1, 1.26e-5 K, 1.06e-6 M) is accepted by the pre-set rule (<= 1e-3); no station is a finding; no station was dropped; **no bound was moved**. The adopted table is replicate 1, with eta 0.1's spread as the reference's own uncertainty. The comparison with T84's base table under the same two-class rule: 25 reproducible, 1 scattered-accepted (eta 0.1, 9.3e-6 / 1.0e-6), 0 finding; the same for the 27 station files and the blade. About the 1e-3 justification (README 2.3), whose weak points were pre-stated (EA residual 5x, GJ at 0.85 7.6x, root stations): the measured spreads are 1.3e-5 (K) at the worst station, 79 times below the bound; the weak points were not triggered by any measured spread.
* **(c) convergence**: stations and meshes as pre-set; 17 of 18 builds measured, one not measurable (eta 0.5, 800). Reported as evidence; no band; the user reads the table. The cost estimate was wrong in the safe direction: mesh 800 took 13-21 s per station (about 1.5x mesh 400's 9-13 s), not 40-80 s; the whole conv job took 3 min 43 s, so `sequana_cpu_dev` would have fitted (the README's partition rule for an unmeasured cost was followed as written).
* **(d) station 0.55**: built directly, reported against the style-2 interpolation and T84; the mass clause reported (+5.76 %); neither decided. Added finding: 0.555 (section 6).
* **(e) gates**: G-1 PASS except `conv/m800` (FAIL, literally); G-2 PASS; G-3 PASS; G-4 PASS; G-5 PASS.

## 9. Deviations, post-hoc items and what was skipped

1. **Replicates ran sequentially** (submit limit), not together; README section 1 said "submitted together"; the independence of the processes is unaffected (separate jobs, separate processes, random hash seed), the node is the same.
2. **Convergence job: one failed build (eta 0.5, mesh 800) and one post-hoc re-submission** (job 11794565) decided AFTER seeing the failure and reading the source line, to find out whether it was repeatable; it was (same error). Both outcomes are reported. The README said nothing about a retry. The first `status.json` is kept as `conv/m800/status_attempt1_job11794561.json`.
3. The README estimated mesh 800 at 40-80 s per station; measured 13-21 s.
4. `tools/sonata_style0_t2.py convergence` needed a change after the first job (a missing station is "not measured", not an exception): test-first (`red_convergence_missing.out`: 1 failed, 42 passed; then 43 passed).
5. Skipped, with reasons: 0.545 / 0.549 / 0.551 (no consumer); tables of replicates 2 and 3 (only replicate 1 is adopted; their station files are in `base/`, `noadh/`); rigid decks and `t3` DT 0.01 decks (T3); a mesh-only material-area read of 0.55 / 0.555 (outside the pre-set, see section 6); any OpenFAST or BeamDyn run (T3 / T4); the style-2 control and the `l7n_tables.py main` (it writes to stored paths); registries, `odd/tasks/`, `src/`, `crates/`, `tests/` not touched.
6. Scratch outside the worktree, not deleted: `$SCRATCH/tmp/sonata_style0_t2/job-{11794551,11794554,11794557,11794561,11794565}` (each holds `cwd/anbax_BAR00.txt` and `mpl/`). `logs/sonata_style0/t2/` is git-ignored (`git add -f` as for the other logs); `__pycache__` of the tools is ignored by git.

## 10. What T3-T7 should read, and from where

* **T3 / T4 (BeamDyn and OpenFAST on the style-0 blade)**: the blade is `products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_t2.dat` (replicate 1) or T84's `logs/l5_twoway/t84/IEA-15-240-RWT_BeamDyn_blade_sonata_style0.dat`; they are the same section at 25 of 26 stations to <= 1e-9 and differ at eta 0.1 by K 9.3e-6 / M 1.0e-6 and at eta 0.2 by 5e-14. T84's stored D01-D06 numbers were measured on T84's blade and stand within that eta 0.1 spread; which of the two blades T3 uses is the parent's decision. The decks are in `decks/ref_dt*/flex` (inputs only; copy to `$SCRATCH` before running, `run.out` is 130 MB; `common` resolves through a symlink); rigid decks are T3's.
* **T5 (L3 arbitration)**: `products/sonata_style0_noadh_r1.json` (C01, first style-0 `noadh`; 26 / 26 reproducible), `products/centres_deck_*_style0.json` (k16 / k26 for D23: the centres files hold the SC / TC derived from K, the couplings are in the tables), `step2_report_r1.json` (ratios against A04, the deck, T79; mass gate), `spread.json` (read a station's spread beside any residual at that station), `bound.json` (the 1e-3 arithmetic and its weak points).
* **T6**: nothing from T2 except that the `noadh` path of `tools/l7n_sonata.py` works with real SONATA at style 0 (3 x 26 stations, all ok), and the finding of section 7 (mesh 800 can fail).
* **T8 / the user**: sections 6 and 7 (station 0.555, the eta 0.5 mesh failure, Q3 / Q4, Q7: the convergence evidence at eta 0.5 is missing), section 4 (what "the reference" means at eta 0.1).

## 11. Additions beyond the smallest change (each with its reason)

* `tools/sonata_style0_t2.py` subcommands `bound`, `manifest` / `compare-manifest` and `decks` besides the comparison functions: the task required the 1e-3 arithmetic to be checked against stored numbers, the before / after checksums (G-3) and the decks of the artefact list; each is a pure function with tests.
* `logs/sonata_style0/t2/station055.py` and `eta01_clusters.py` (records, read-only): the task asks for the 0.55 block and the T1 comparison of the eta 0.1 outcomes; `station055.py` was extended after its first output showed the interpolation 2x off, which is how the 0.555 anomaly was found.
* `status_attempt1_job11794561.json`, `red_convergence_missing.out`: evidence of the post-hoc re-submission and of the one change to the tool after the jobs.
* The conv job at `sequana_cpu` for an unmeasured cost (README section 4), which turned out unnecessary (section 8 (c)).

## 12. POST-HOC (written after the independent verification of a20ff7d6 / a0c59ed2; nothing above this line changed except the three wording corrections marked in sections 0, 6 and 7)

### 12.1 A2: the 1e-3 bound mixes two metrics (verifier defect, confirmed)

The bound of README section 2 bounds the MATRIX-NORMALISED spread `max|dX| / max|X|` (the metric of T1 and of `replicate_spread`), but section 2.3 justified it against PER-COMPONENT relative style effects (GJ x1.014, EA x1.085 ...). The two are not the same size: the largest entry of K is EA or EI (about 2e10 at mid-span) while GJ is 2e8 there, so 1e-3 normalised is a much larger fraction of GJ. **The bound was NOT moved** (README is pre-set). A per-diagonal relative spread was added to the tool (`tools/sonata_style0_t2.py diag-spread`, `diag_spread.{json,md}`; test-first, section 12.4) and recomputed for the stored replicates. `bound_as_relative` = what 1e-3 normalised amounts to in that diagonal, `1e-3 max|K| / K66` (`diag_spread.md`):

| eta (base) | 0.1 | 0.2 | 0.4 | 0.5 | 0.55 | 0.65 | 0.8 | 0.85 | 0.95 |
|---|---|---|---|---|---|---|---|---|---|
| 1e-3 normalised = X of GJ (K66) | 0.3 % | 1.5 % | 6.7 % | **10.6 %** | 12.6 % | **17.8 %** | 20.1 % | **20.0 %** | 17.5 % |
| 1e-3 normalised = X of EA (K33) | 0.27 % | 0.19 % | 0.10 % | 0.10 % | 0.10 % | 0.10 % | 0.10 % | 0.10 % | 0.10 % |

(The GJ percentages at 0.5, 0.65, 0.85 are the verifier's 10.6 / 17.8 / 20 %, reproduced.) Against that, the style effect on GJ is 1.4 % (band mean) and 0.76 % at the smallest station of 0.20-0.85 (README 2.3 (ii)): **a `scattered-accepted` spread near 1e-3 would NOT be small for GJ at mid-span and outboard** (it could be 10-20 % of GJ, ten times the style effect). The bound as written is therefore not an order below the arbitrated quantities in GJ there; EA, EI and mass are covered (0.10 %).

The measured per-diagonal relative spreads of the stored replicates (`diag-spread`): `base` largest **7.25e-5 (K22 at eta 0.1)**, GJ at eta 0.1 3.59e-5, every other station <= 2.5e-12; `noadh` largest 5.0e-12. Over the 19 style-0 mesh-400 files of eta 0.1 (`diag_spread_eta01_files.out`; the verifier's figures reproduced): K22 4.06e-4, K66 (GJ) 2.31e-4, K11 1.44e-5, K55 6.1e-6, K33 3.9e-6, M11 2.6e-6, K44 6.9e-9, against 8.1e-5 normalised. **No measured spread came near the bound** (the largest per-diagonal relative value, 7.3e-5 in the replicates and 4.1e-4 over the 19 files, is 14x and 2.5x below 1e-3 in its own metric), **so no verdict of sections 0-8 changed**. The caveat stands for any future use of an "accepted" spread: read the per-diagonal table (`diag_spread.md`), not the normalised class, when the quantity is GJ.

### 12.2 A3: wording corrections

Station 0.555 (style 0), exact ratios: K11 x4.49 against 0.55 and x5.60 against 0.60 (4.228e8 / 9.409e7, 4.228e8 / 7.547e7); GJ x2.11 and x2.91 (3.430e8 / 1.629e8, 3.430e8 / 1.177e8); M11 x1.194 and x1.387. "The 400->800 step is 2-4 times smaller" holds for the MAXIMUM step per station only (ratios of the maxima 2.4, 3.6, 2.0, 2.3 at 0.1, 0.25, 0.8, 0.95); single quantities grow: K22 at 0.1 0.130 % -> 0.184 %, K66 (GJ) at 0.8 0.055 % -> 0.073 %. The three sentences in sections 0, 6 and 7 were corrected in place and say so.

### 12.3 A4: two verifier findings recorded as such

* **The tool was edited after the jobs.** True: `convergence()` was changed (a missing station is "not measured") at 22:53:20 on 2026-12-20, after the convergence jobs (22:52:10) and BEFORE every report (file times: `readback.json` 22:53:34, `spread.json` 22:53:38, `products/` 22:53:47, `vs_t84.json` 22:53:48, `convergence.json` 22:53:50, `decks.json` 22:53:51; `red_convergence_missing.out` 22:53:12 is the RED of that change). So the version committed in a20ff7d6 is the one that produced all reports, and `git` cannot show this but the file times can. Verified again now: `readback`, `spread`, `vs-t84`, `convergence` and `bound` were re-run with the current tool and the tracked files under `logs/sonata_style0/t2/` are unchanged (`git diff` empty), i.e. the reports reproduce byte for byte (the `readback` exit code 1 is the `conv/m800` finding of section 3). What the jobs ran is independent of the tool: the jobs ran `tools/l7n_sonata.py` only (unchanged since a4703af2).
* **The SONATA driver exits 0 when a station is FAILED** (jobs 11794561 and 11794565 are COMPLETED 0:0 although eta 0.5 mesh 800 failed). True, and it PREDATES T1: `git show bed4e9b1~1:tools/l7n_sonata.py` has the same structure (`try: ... except Exception as e: traceback.print_exc(); status[...] = f"FAILED ..."`, then `json.dump(... status ...)` and `print("done")`, no `sys.exit`), so the exit code never reflected a failed station; the failure is carried by `status.json` and the `FAILED` line only. The sbatch files of T1 and T2 grep for `FAILED`; the sacct state is therefore NOT evidence that every station built. The driver is not changed here (not allowed; a defect to report to the parent: a `--strict` exit code or a non-zero exit when any station failed would let SLURM show it).

### 12.4 Tests (A1, A2, A5)

* A1: `test_bound_arithmetic_on_the_stored_t84_numbers` is skipped with a stated reason when the git-ignored `logs/l5_twoway/t84/step2_report.json` is absent (here it exists: runs and passes).
* A2: `diag_spread` and `diag-spread`: RED `red_partA.out` (4 failed: the three synthetic tests and the stored-replicate test, `AttributeError: no attribute 'diag_spread'`; the A5 probes and A1 passed at once since they assert existing behaviour); GREEN `green_partA.out`.
* A5: appended `test_classify_sends_nan_to_finding`, `test_stored_base_replicates_are_26_reproducible_and_1_scattered_accepted_at_eta_0_1`, `test_stored_noadh_replicates_are_all_reproducible`, `test_stored_station_0_555_anomaly_is_recorded` (they read the committed station files directly), plus `test_stored_per_diagonal_spread_is_far_from_the_bound_but_its_largest_value_is_at_eta_0_1`.

## 13. Part B (mid-span mesh / style test)

A pre-stated test of 72 builds (6 stations x 6 meshes x 2 styles) and 24 mesh-only area reads followed the verification: `logs/sonata_style0/t2/mesh05/` (`README.md` pre-set with its sha256, `RESULT.md`, `log_entry_proposed.md`). In one line: GJ, K11, EA and EI_flap are on a plateau from N = 300 at 0.45 and 0.50 in both styles (200 is the outlier); EI_edge and the mass in style 0 are NOT converged at 0.45 and 0.50 (K44 +1.95 % from 400 to 500 at 0.50; style 2 <= 0.3 %); the 0.555 mass excess is glass_biax area at every mesh, absent in style 2. Section 6 above (station 0.555 "undiagnosed") is therefore partly diagnosed (the material, not the layer or the cause).

