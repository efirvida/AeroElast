# T91 RESULT: deck provenance, 2021 SONATA at `cutoff_style` 0 vs default — NOT OBTAINABLE

2026-12-22, branch `feat/windio2-support`. Pre-set: `README.md` (sha256 `4d90ee7d77f22585da72889c8dbc5204904fa02ddde3b379eadfb290f86f3ba7`, `preset_sha256.txt`; checked unchanged below). Spec: `odd/tasks/l5-two-way.md` T91 (S3, S6). Labels: M measured here, R recomputed from stored tables, Q quoted, D derived arithmetic, I inference.

## Verdict

**NOT OBTAINABLE.** The 2021 SONATA pipeline cannot run: `$SCRATCH/conda-envs/sonata2021` exists but does not contain SONATA, because the two source trees its develop-mode links point to are gone. No SONATA number (default or style 0) was produced; the table the task asked for (eta 0.25 / 0.40 / 0.50 / 0.60 x EA, EI_flap, EI_edge, GJ, mass, both styles) does not exist, the class of the pre-set rule (section 5 of the README) is **not assigned**, and the question "style-2-like or style-0-like" stays as REPORT E8 left it (I, one reproduction of two of four stiffnesses, N01 open). Nothing was repaired, installed, fetched or modified.

## Exact commands and errors (M; full log `feasibility.out`)

```
$ $SCRATCH/conda-envs/sonata2021/bin/python -I -c "import SONATA"
Traceback (most recent call last):
  File "<string>", line 1, in <module>
ModuleNotFoundError: No module named 'SONATA'            (exit 1)

$ cat $SCRATCH/conda-envs/sonata2021/lib/python3.8/site-packages/{SONATA.egg-link,anba4.egg-link,easy-install.pth}
/scratch/leahk/eduardo.donestevez/tmp/sonata-src/SONATA2021
/scratch/leahk/eduardo.donestevez/tmp/sonata-src/anba4_2021

$ ls -ld $SCRATCH/tmp/sonata-src/SONATA2021 $SCRATCH/tmp/sonata-src/anba4_2021
ls: cannot access '.../tmp/sonata-src/SONATA2021': No such file or directory
ls: cannot access '.../tmp/sonata-src/anba4_2021': No such file or directory      (exit 2)
   (the directory holds only `SONATA` = c067e7a, the 2026 pin, and `anba4` = 9204862)

$ git -C $SCRATCH/tmp/sonata-src/SONATA cat-file -t 0790d49      (also c43a67a)
fatal: Not a valid object name 0790d49                   (the clone is shallow: rev-list --count HEAD = 1)
$ git -C $SCRATCH/tmp/sonata-src/anba4 cat-file -t 8cea675
commit                                                   (97 commits; but the env links to the missing anba4_2021)
```

## Step 1 answers

1. Env exists: yes (python 3.8.20, fenics 2019.1.0 / pythonocc-core 7.4.1 packages in conda-meta; `import OCC` ok). Imports SONATA: **no** (above). `import dolfin` also fails here with `Could not find DOLFIN pkg-config file` in a non-activated shell (not diagnosed; not needed to reach the verdict).
2. `cutoff_style` in the 2021 SONATA: **not readable**, the 2021 source is not on disk (the only quote is L19 of `l3-outboard-section-stiffness.md`: `cbm/topo/cutoff.py:36-37, 61-72`, "same in 2021 and 2026", Q; whether the 2021 `Blade` accepts the keyword was never tested, E8 / L4). For the 2026 SONATA c067e7a (reference only, M by reading): accepted kwarg `SONATA/classBlade.py:203`, passed to `CBM` at `classBlade.py:535`, default **2** at `SONATA/cbm/topo/layer.py:58-62` and `SONATA/cbm/topo/cutoff.py:22`; styles 0 step / 1 linear / 2 round / 3 Bezier (`cutoff.py:24`).
3. 2021 inputs of L12-L19: windIO v1 yaml, **rebuildable** (`git show 1298286c^:tests/IEA-15-240-RWT.yaml`, sha256 4b9d1afb...86b, M); the two input repairs and the `ud` = `adhesive` filler: `logs/chord_scaled/t3b/make_yaml.py` present; code patch `logs/chord_scaled/t3b/sonata2021_patch.diff` present (offset.py, converter_WT.py; applies to the missing tree). **Not recoverable from the repository or `$SCRATCH`**: the SONATA 0790d49 tree, the T3b run driver, the 2021 outputs (`$SCRATCH/tmp/t3b/out` gone, as REPORT E8 states), `sonata2021-env.yaml`.

## What would make it runnable (for the decision owner; none of it was done)

Restore `$SCRATCH/tmp/sonata-src/SONATA2021` at 0790d49 (not in the local shallow clone, needs a fetch from `https://github.com/NLRWindSystems/SONATA.git`) and `anba4_2021` at 8cea675 (local `anba4` clone has the commit), apply `sonata2021_patch.diff`, rebuild the v1 yaml from history, write the T3b driver again (only `make_yaml.py` and the patch survive). That is an environment repair: it is for the user to authorise. Even then, per the README section 2, eta 0.25 has no stored control and eta 0.60 is recorded as crashing in the 2021 code, so the protocol could classify on 0.40 and 0.50 only. Cost estimate: not estimable (no 2021 station duration is recorded; 2026 style-0 table 27 stations 4 min 44 s, T84 job 11793515, is a different pipeline).

## What the stored evidence says without the run (R / D, from the pre-set; nothing new measured)

* Stored 2021 default / deck (Q, L16, mesh 400): EA 0.996 / 1.004, EI_flap 1.0005 / 1.0002 at eta 0.40 / 0.50. A style-0-like deck would need the 2021 default at about 0.92 of the deck there (D, 1 / the 2026 ratios 1.089 / 1.079); it is at 1.00. This is the existing basis of the E8 inference, and it holds only if the 2021 default style is 2 (the L19 quote), which is the one thing a run would have tested through the keyword.
* The 2026 ratios the run would have been compared against (R, T84 / T87 reproduced): style 0 / style 2 = EA 1.0847, EI_edge 1.0543, EI_flap 1.0814, GJ 1.0143, mass 1.0553 over eta 0.25-0.65; per station in README section 3.

## Checks

* `sha256sum -c preset_sha256.txt` (in `logs/l5_twoway/t91/`): `README.md: OK` (pre-set unchanged after the feasibility and prediction steps).
* `scripts/aeroenv.sh` was not used: no aeroelast import, no solver, no job, no SLURM submission, no `scripts/slurm/l5_t91_*.sbatch` written (nothing to submit).
* Test-first: does not apply. `preset_predictions.py` is a one-off arithmetic driver over stored tables under the log directory, not reusable tool code, and it is not a test target.

## Mesh / build statement

No SONATA mesh was built. Wherever a number of this file mentions SONATA: 2021 values are Q (L16 / L17, mesh 400, one build per station, raw 6x6 diagonals), 2026 values are R from `logs/sonata_style0/t8/recompute.json` (c067e7a + ANBA4 9204862, mesh 400, one build per station, style 0 = T2 replicate 1; style-0 EI_edge not converged at 0.45-0.50, +1.95 % from N 400 to 500, REPORT E6). None is mesh-converged for the quantity it reports.
