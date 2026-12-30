#!/bin/bash
# Nonlinear whole-blade shell and its tangent response (logs/shell_shear_sign/PRESET_shell.md).
#   sbatch --partition=sequana_cpu --ntasks=16 --time=06:00:00 scripts/slurm/shear_sign_shell.sbatch 20 20000 0.1
#SBATCH --job-name=shearsh
#SBATCH --output=logs/shell_shear_sign/job-%j.out
set -u; cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
sha256sum -c logs/shell_shear_sign/PRESET_shell.sha256 || exit 2
export TMPDIR=$SCRATCH/tmp/shearsh-$SLURM_JOB_ID OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 RAYON_NUM_THREADS=16; mkdir -p "$TMPDIR"
scripts/aeroenv.sh python tools/shear_sign_shell.py "$@"; echo "rc $? $SECONDS s"
