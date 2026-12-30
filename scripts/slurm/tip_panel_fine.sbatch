#!/bin/bash
# Fine mesh of the tip panel study (logs/tip_panel/PRESET.md): linear and nonlinear static.
#   sbatch --partition=sequana_cpu --ntasks=24 --time=08:00:00 scripts/slurm/tip_panel_fine.sbatch
#SBATCH --job-name=tipfine
#SBATCH --output=logs/tip_panel/fine-job-%j.out
set -u; cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/tipfine-$SLURM_JOB_ID OMP_NUM_THREADS=8 CCX_NPROC_EQUATION_SOLVER=8 PYTHONPATH=$PWD; mkdir -p $TMPDIR
W=$SCRATCH/tip_panel; R=$PWD
for c in "held cp" "held proj" "free proj"; do ( set -- $c; for k in lin static; do d=$W/fine_$1_$2_$k; t=$SECONDS
  scripts/aeroenv.sh python tools/tip_panel.py write $W/build_fine $d $1 $2 $k > $d.write.log 2>&1 || { echo "$d write FAILED"; continue; }
  (cd $d && timeout 7h /scratch/leahk/eduardo.donestevez/venv/bin/ccx_i8_pardiso run > ccx.log 2>&1); rc=$?; scripts/aeroenv.sh python tools/tip_panel.py read $d > $d/read.log 2>&1; echo "$(basename $d) ccx rc $rc $((SECONDS-t)) s"; done ) & done; wait
