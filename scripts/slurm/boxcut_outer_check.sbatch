#!/bin/bash
#SBATCH --job-name=outerchk
#SBATCH --output=logs/box_twist_read/port/outer-%j.out
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/portchk/$SLURM_JOB_ID PYTHONPATH=$SCRATCH/tmp/portchk/pp PYTHONDONTWRITEBYTECODE=1; mkdir -p "$TMPDIR"
for n in n20 n30; do scripts/aeroenv.sh python tools/boxcut_outer_check.py $n & done; wait; echo "done $SECONDS s"
