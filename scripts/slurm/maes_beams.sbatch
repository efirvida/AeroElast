#!/bin/bash
# Third mesh of the tested glass beams (logs/maes_beams/PRESET.md).
#   sbatch --partition=sequana_cpu_dev --ntasks=20 --time=00:20:00 scripts/slurm/maes_beams.sbatch
#SBATCH --job-name=maes
#SBATCH --output=logs/maes_beams/job-%j.out
set -u; cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
sha256sum -c logs/maes_beams/PRESET.sha256 || exit 2
export TMPDIR=$SCRATCH/tmp/maes-$SLURM_JOB_ID OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4; mkdir -p "$TMPDIR"
for b in D1 D2 D3 D3noweb D5; do ( scripts/aeroenv.sh python tools/maes_beams.py $b 1.25 2>&1 | grep '^{\|Error'; echo "$b $SECONDS s" ) & done; wait
