#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=3
#SBATCH --time=00:19:00
#SBATCH --output=logs/sonata_style0/t6/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=s0t6_areas scripts/slurm/sonata_style0_t6_areas.sbatch
# sonata-style0-adoption T6 J3 / N04 (logs/sonata_style0/t6/README.md, written and hashed BEFORE this job): SONATA mesh only (no ANBA4), per-layer and per-material cell area at eta 0.25 / 0.40 / 0.50 / 0.60 / 0.80,
# mesh 400, style 2 then style 0 (read back by the tool), one process per blade into NEW files logs/sonata_style0/t6/areas/<blade>_style<S>.json (the tool refuses an existing one). A failed station is recorded, not retried.
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
README_SHA=dfd31411cd9d0eefb888b109d700d8f7b233b81dcc24b3e23e541810f347c296
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) host $(hostname) nproc $(nproc)"
echo "$README_SHA  logs/sonata_style0/t6/README.md" | sha256sum -c - || { echo "README of T6 does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/sonata_style0/t6/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR/mpl"
E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo "SONATA $(git -C $SCRATCH/tmp/sonata-src/SONATA rev-parse --short HEAD) ANBA4 $(git -C $SCRATCH/tmp/sonata-src/anba4 rev-parse --short HEAD)"
ETAS=0.25,0.4,0.5,0.6,0.8
FILT='^eta |^done|Error|Traceback|FAILED|refusing|did not take|exists'
areas() { # blade yaml
  mkdir -p "$TMPDIR/cwd_$1"
  ( cd "$TMPDIR/cwd_$1" && for S in 2 0; do $E/bin/python -u "$R/tools/sonata_style0_t6.py" areas "$2" "$R/logs/sonata_style0/t6/areas/$1_style$S.json" $S $ETAS 400 2>&1 | grep -E "$FILT"; echo "$1 style $S exit ${PIPESTATUS[0]} $(date -Is)"; done )
}
areas iea15 $R/tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml &
areas iea22 $R/tests/IEA22MW/reference/upstream/IEA-22-280-RWT.yaml &
areas iea34 $R/tests/IEA34/reference/derived/IEA-3.4-130-RWT_tewidth_m.yaml &
wait
echo "end $(date -Is)"
