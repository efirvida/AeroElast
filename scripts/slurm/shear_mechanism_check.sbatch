#!/bin/bash
#SBATCH --job-name=mechchk
#SBATCH --output=logs/shell_shear_sign/mechanism-%j.out
# the three checks at once, each on its own share of the cores: sbatch --partition=sequana_cpu_dev --time=20 --ntasks=40 <this> [20|30]
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/mech-$SLURM_JOB_ID OMP_NUM_THREADS=12 OPENBLAS_NUM_THREADS=12 RAYON_NUM_THREADS=12; mkdir -p "$TMPDIR"
n=${1:-20}; o=logs/shell_shear_sign/mechanism-$SLURM_JOB_ID
scripts/aeroenv.sh python tools/shear_mechanism_check.py $n ribs > $o-ribs.txt 2>&1 &
scripts/aeroenv.sh python tools/shear_mechanism_check.py $n nobuckle aft > $o-aft.txt 2>&1 &
scripts/aeroenv.sh python tools/shear_mechanism_check.py $n nobuckle skin > $o-skin.txt 2>&1 &
wait; echo "done $SECONDS s"
