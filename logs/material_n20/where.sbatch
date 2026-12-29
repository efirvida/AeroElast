#!/bin/bash
#SBATCH --job-name=matwhere
#SBATCH --output=logs/material_n20/where-%j.out
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp PYTHONPATH=. PYTHONDONTWRITEBYTECODE=1
for n in h0.25 20 30; do scripts/aeroenv.sh python logs/material_n20/where.py $n > logs/material_n20/$n.txt 2>&1 & done; wait
