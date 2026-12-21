#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=00:19:00
#SBATCH --output=logs/sonata_style0/t2/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=s0t2_r1 scripts/slurm/sonata_style0_t2_rep.sbatch 1      (replicate 1, 2 or 3)
# sonata-style0-adoption T2 (logs/sonata_style0/t2/README.md, written before this job): one replicate = two processes of tools/l7n_sonata.py, mesh 400, --cutoff-style 0 given explicitly:
# `base` (T84's 27 stations: the 26 deck stations + 0.555) then `noadh` (the 26 deck stations). Output directories logs/sonata_style0/t2/{base,noadh}/r<N> are NEW (the tool refuses a directory
# recorded with another style or key). No hash seed or thread pinning (T1: it does not remove the eta 0.1 spread). cwd = a scratch directory: beam_struct_eval writes anbax_BAR00.txt into it.
set -u
REP=${1:?replicate number (1, 2 or 3) as the first argument}
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
export TMPDIR=$SCRATCH/tmp/sonata_style0_t2/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR/cwd" "$TMPDIR/mpl"
E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl
YAML=$R/tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml
OUT=$R/logs/sonata_style0/t2
BASE=0.0,0.01,0.02,0.03,0.04,0.05,0.075,0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.55,0.555,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,1.0
NOADH=0.0,0.01,0.02,0.03,0.04,0.05,0.075,0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.55,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,1.0
cd "$TMPDIR/cwd" || exit 2
echo "job ${SLURM_JOB_ID:-login} replicate $REP start $(date -Is) host $(hostname) nproc $(nproc) TMPDIR=$TMPDIR"
echo "env PYTHONHASHSEED=${PYTHONHASHSEED-unset} OMP_NUM_THREADS=${OMP_NUM_THREADS-unset} OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS-unset} MKL_NUM_THREADS=${MKL_NUM_THREADS-unset}"
echo "SONATA $(git -C $SCRATCH/tmp/sonata-src/SONATA rev-parse --short HEAD) ANBA4 $(git -C $SCRATCH/tmp/sonata-src/anba4 rev-parse --short HEAD)"
echo "== base r$REP"
$E/bin/python -u "$R/tools/l7n_sonata.py" "$YAML" "$OUT/base/r$REP" $BASE 400 base --cutoff-style 0 2>&1 | grep -E "^yaml|^eta |^done|Error|Traceback|FAILED|refusing|did not take"
echo "base r$REP exit ${PIPESTATUS[0]} $(date -Is)"
echo "== noadh r$REP"
$E/bin/python -u "$R/tools/l7n_sonata.py" "$YAML" "$OUT/noadh/r$REP" $NOADH 400 noadh --cutoff-style 0 2>&1 | grep -E "^yaml|^eta |^done|^noadh|Error|Traceback|FAILED|refusing|did not take"
echo "noadh r$REP exit ${PIPESTATUS[0]} $(date -Is)"
echo "end $(date -Is)"
