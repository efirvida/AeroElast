#!/bin/bash
#SBATCH --job-name=mechone
#SBATCH --output=logs/shell_shear_sign/mechanism-%j.out
# one check: sbatch --partition=... --time=... --ntasks=16 <this> <20|30> <ribs | nobuckle aft|skin>
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
n=${SLURM_CPUS_ON_NODE:-8}
export TMPDIR=$SCRATCH/tmp/mech-$SLURM_JOB_ID OMP_NUM_THREADS=$n OPENBLAS_NUM_THREADS=$n RAYON_NUM_THREADS=$n; mkdir -p "$TMPDIR"
scripts/aeroenv.sh python tools/shear_mechanism_check.py "$@"; echo "rc $? $SECONDS s"
