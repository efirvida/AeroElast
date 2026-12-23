#!/bin/bash
# L5 T108 (logs/l5_twoway/t108/README.md section 6 step 2): the AeroDyn twins, one switch per case, flexible and rigid: 7 cases x 2 = 14 OpenFAST runs, one task each.
# Decks built beforehand by `tools/l5tw_t108_run.py decks` under $SCRATCH/l5_twoway/t108/<S0..S6>/{flex,rigid} (copies of the T80 decks, one AeroDyn15.dat edit per case).
#   sbatch --partition=sequana_cpu_dev --ntasks=14 --time=00:19:00 --job-name=l5t108_of scripts/slurm/l5_t108_openfast.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=14
#SBATCH --output=logs/l5_twoway/t108/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t108/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
echo "job ${SLURM_JOB_ID:-login} T108 openfast start $(date -Is)"
for s in S0 S1 S2 S3 S4 S5 S6; do
  for st in flex rigid; do
    [ -f "$SCRATCH/l5_twoway/t108/$s/$st/run.fst" ] || { echo "no deck for $s/$st"; exit 2; }
    ( scripts/aeroenv.sh python -u tools/l5tw_t108_run.py run "$s" "$st" 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$' ) &
  done
done
wait
echo "run end $(date -Is)"
