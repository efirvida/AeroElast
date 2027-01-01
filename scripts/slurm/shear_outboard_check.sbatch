#!/bin/bash
#SBATCH --job-name=outbchk
#SBATCH --output=logs/shell_shear_sign/outboard-%j.out
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/outb-$SLURM_JOB_ID OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 RAYON_NUM_THREADS=16; mkdir -p "$TMPDIR"
scripts/aeroenv.sh python tools/shear_outboard_check.py "${1:-20}" 1000 0.02 outboard; echo "rc $? $SECONDS s"
