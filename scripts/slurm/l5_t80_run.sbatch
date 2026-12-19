#!/bin/bash
# L5 T80 (odd/tasks/l5-two-way.md T78 -> T80; README logs/l5_twoway/t80/README.md section 2): the two OpenFAST fixed-geometry twins (flexible = our mean field, rigid = the reference geometry) built by
# `tools/l5tw_t80_reverse_swap.py decks` under $SCRATCH/l5_twoway/t80/{flex,rigid}; one OpenFAST run each in parallel (the T31 binary, ~2 CPU-min each on the login node).
#   sbatch --partition=sequana_cpu_dev --ntasks=2 --time=00:19:00 --job-name=l5t80_run scripts/slurm/l5_t80_run.sbatch
# Output: $SCRATCH/l5_twoway/t80/<case>/run.out, run.log and the job log logs/l5_twoway/t80/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=2
#SBATCH --output=logs/l5_twoway/t80/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t80/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
echo "job ${SLURM_JOB_ID:-login} T80 run start $(date -Is)"
for c in flex rigid; do
  [ -f "$SCRATCH/l5_twoway/t80/$c/run.fst" ] || { echo "no deck for $c"; exit 2; }
  ( scripts/aeroenv.sh python -u tools/l5tw_t80_reverse_swap.py run "$c" ) &
done
wait
echo "run end $(date -Is)"
for c in flex rigid; do tail -n 3 "$SCRATCH/l5_twoway/t80/$c/run.log"; done
