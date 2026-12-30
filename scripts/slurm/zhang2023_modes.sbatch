#!/bin/bash
# Parked blade modes with and without the edge reinforcement (logs/zhang2023/PRESET.md), four cases side by side.
#   sbatch --partition=sequana_cpu_dev --ntasks=16 --time=00:20:00 scripts/slurm/zhang2023_modes.sbatch
#SBATCH --job-name=zhang
#SBATCH --output=logs/zhang2023/job-%j.out
set -u; cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
sha256sum -c logs/zhang2023/PRESET.sha256 || exit 2
export TMPDIR=$SCRATCH/tmp/zhang-$SLURM_JOB_ID OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4; mkdir -p "$TMPDIR"
for c in "base 20" "foam 20" "void 20" "foam 30"; do ( scripts/aeroenv.sh python -u tools/zhang2023_modes.py $c > "logs/zhang2023/${c// /_n}.log" 2>&1; echo "$c rc $?" ) & done; wait
