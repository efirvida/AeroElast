#!/bin/bash
# Fine mesh of the tip diagnosis: straight segments (logs/te_states/PRESET_prism.md) and the real blade (tools/te_states_tip.py).
#   sbatch --partition=sequana_cpu --ntasks=40 --time=01:00:00 scripts/slurm/te_states_tip.sbatch
#SBATCH --job-name=tetip
#SBATCH --output=logs/te_states/tip-job-%j.out
set -u; cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
sha256sum -c logs/te_states/PRESET_prism.sha256 || exit 2
export TMPDIR=$SCRATCH/tmp/tetip-$SLURM_JOB_ID OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2; mkdir -p "$TMPDIR"
for z in 58.5 81.9 93.6 105.3; do for c in "30 base 8" "30 base 16" "20 glue 8" "20 glue 16"; do ( scripts/aeroenv.sh python tools/te_states_prism.py $z $c > /dev/null 2> "$TMPDIR/$z-${c// /_}.err"; echo "$z $c rc $? $SECONDS s" ) & done; done
( OMP_NUM_THREADS=8 scripts/aeroenv.sh python tools/te_states_tip.py 30 > /dev/null 2> "$TMPDIR/tip.err"; echo "tip 30 rc $? $SECONDS s" ) & wait
