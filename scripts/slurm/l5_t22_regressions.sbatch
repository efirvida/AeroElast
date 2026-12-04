#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=08:00:00
#SBATCH --output=logs/l5_oneway/t22/t22-regressions-%j.out
# T22 (odd/tasks/l5-one-way.md): measure the class-B store groups, one at a time, WITHOUT --write.
# usage: sbatch --partition=<p> scripts/slurm/l5_t22_regressions.sbatch [groups...]   (default: 20 23 24 27 28 31 32 57)
# Do not edit src/ or tests/ while it runs: it measures the live tree.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
export TMPDIR=$SCRATCH/tmp/l5_t22/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
groups=${*:-20 23 24 27 28 31 32 57}
for g in $groups; do
  echo "== group $g start $(date -Is)"
  scripts/aeroenv.sh python tools/validation_matrix.py regression --group "$g" --json \
    > "logs/l5_oneway/t22/regression_g$g.json" 2> "logs/l5_oneway/t22/regression_g$g.err"
  echo "== group $g exit $? end $(date -Is)"
done
