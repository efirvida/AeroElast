#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t92/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=t92_tables scripts/slurm/l5_t92_tables.sbatch
# L5 T92 (logs/l5_twoway/t92/README.md, sha256 below, written and hashed BEFORE this job) step 1 / 1b: SONATA c067e7a + ANBA4 9204862, cutoff_style 0, mesh 400, variant base, the 27 stations of T84 / T2,
#  R = the yaml with every master airfoil resampled (T90b), C = the official yaml (the control).  tools/l7n_sonata.py, unchanged.  New output directories only (the driver refuses one recorded with another key).
# One process after the other (R first); cwd = a scratch directory per process: beam_struct_eval writes anbax_BAR00.txt there.  Never edit this script while the job is pending or running.
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
README_SHA=3e74a42d5d319fde4a1afffe3d43f3e5885e0107ad54573a638e3ba0d7d533c6
echo "$README_SHA  logs/l5_twoway/t92/README.md" | sha256sum -c - || { echo "README of T92 does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t92/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR/cwdR" "$TMPDIR/cwdC" "$TMPDIR/mpl"
E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl
YA=$R/tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml
YB=$SCRATCH/l5_twoway/t90/IEA-15-240-RWT_resampled.yaml
OUT=$R/logs/l5_twoway/t92/sonata
YB_SHA=5f92514aea2abb45d115bdb648678576f64f29ff08ea6a43551654499fd9324d
echo "$YB_SHA  $YB" | sha256sum -c - || { echo "the derived yaml is not the one of T90b: refusing to run"; exit 3; }
ETAS=0.0,0.01,0.02,0.03,0.04,0.05,0.075,0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.55,0.555,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,1.0
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) host $(hostname) nproc $(nproc) TMPDIR=$TMPDIR"
echo "SONATA $(git -C $SCRATCH/tmp/sonata-src/SONATA rev-parse --short HEAD) ANBA4 $(git -C $SCRATCH/tmp/sonata-src/anba4 rev-parse --short HEAD)"
sha256sum "$YA" "$YB"
rc=0
for tag in R C; do
  if [ "$tag" = R ]; then Y=$YB; else Y=$YA; fi
  echo "== $tag $(date -Is)"
  cd "$TMPDIR/cwd$tag" || exit 2
  $E/bin/python -u "$R/tools/l7n_sonata.py" "$Y" "$OUT/$tag" $ETAS 400 base --cutoff-style 0 2>&1 | grep -E "^yaml|^eta |^done|Error|Traceback|FAILED|refusing|did not take"
  r=${PIPESTATUS[0]}; echo "$tag exit $r $(date -Is)"; [ "$r" -ne 0 ] && rc=$r
done
sha256sum "$YA" "$YB"
echo "end $(date -Is)"
exit "$rc"
