#!/usr/bin/env bash
#SBATCH --partition=sequana_cpu
#SBATCH --time=180
#SBATCH --ntasks=4
#SBATCH --job-name=t144reg
#SBATCH --output=logs/l5_twoway/t144/regression-%j.log
export TMPDIR=$SCRATCH/tmp/t144_reg OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
for g in 74 76 15 16 75; do
  echo "===== group $g"
  scripts/aeroenv.sh python tools/validation_matrix.py regression --group $g --json > logs/l5_twoway/t144/regression_g$g.json
  echo "rc $?"
done
