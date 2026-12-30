#!/bin/bash
#SBATCH --job-name=portchk
#SBATCH --output=logs/box_twist_read/port/job-%x-%j.out
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/portchk/$SLURM_JOB_ID PYTHONPATH=$SCRATCH/tmp/portchk/pp PYTHONDONTWRITEBYTECODE=1; mkdir -p "$TMPDIR"
scripts/aeroenv.sh python tools/boxcut_port_check.py "$1"; echo "rc $? $SECONDS s"
