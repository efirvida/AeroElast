#!/bin/bash
# Lowest eigenvalues of the tangent of the whole blade at saved nonlinear states.
#   sbatch --partition=sequana_cpu_dev --ntasks=16 --time=00:20:00 scripts/slurm/buckling_at_state.sbatch 20 0.0250 0.0563 0.0797
#SBATCH --job-name=buckst
#SBATCH --output=logs/shell_shear_sign/buckling-%j.out
set -u; cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/buckst-$SLURM_JOB_ID OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 RAYON_NUM_THREADS=16; mkdir -p "$TMPDIR"
scripts/aeroenv.sh python tools/buckling_at_state.py "$@"; echo "rc $? $SECONDS s"
