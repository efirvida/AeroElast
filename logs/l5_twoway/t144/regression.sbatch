#!/usr/bin/env bash
#SBATCH --partition=sequana_cpu_dev
#SBATCH --time=20
#SBATCH --ntasks=4
#SBATCH --job-name=t144reg
#SBATCH --output=logs/l5_twoway/t144/regression-%j.log
export TMPDIR=$SCRATCH/tmp/t144_reg/$SLURM_JOB_ID OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$TMPDIR"
for g in ${GROUPS_TO_RUN:?}; do
  echo "===== group $g"
  scripts/aeroenv.sh python tools/validation_matrix.py regression --group $g --json > logs/l5_twoway/t144/regression_g$g.json
  echo "rc $?"
done
