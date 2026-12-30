#!/bin/bash
# Outer blade alone, linear and nonlinear (logs/tip_nonlinear/PRESET.md): sbatch --partition=sequana_cpu --ntasks=8 --time=02:00:00 scripts/slurm/tip_nonlinear.sbatch 20 100 6000
#SBATCH --job-name=tipnl
#SBATCH --output=logs/tip_nonlinear/job-%j.out
set -u; cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
sha256sum -c logs/tip_nonlinear/PRESET.sha256 || exit 2
export TMPDIR=$SCRATCH/tmp/tipnl-$SLURM_JOB_ID OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 RAYON_NUM_THREADS=8; mkdir -p "$TMPDIR"
export PYTHONPATH=$SCRATCH/tmp/tipnl/pp  # the package with `BoxCut` (branch fix/boxread)
scripts/aeroenv.sh python tools/tip_nonlinear.py "$@"; echo "rc $? $SECONDS s"
