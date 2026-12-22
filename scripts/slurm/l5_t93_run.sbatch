#!/bin/bash
# L5 T93b (odd/tasks/l5-two-way.md T93; pre-set logs/l5_twoway/t93/b/README.md + addenda 1-3): the ten OpenFAST fixed-geometry twins (T80 recipe) built by
# `tools/l5tw_t93_swap.py decks` under $SCRATCH/l5_twoway/t93b/<id>/, one OpenFAST run per id in parallel (flexible twins only; the rigid twin is T80's stored one).
#   sbatch --partition=sequana_cpu_dev --ntasks=10 --time=00:19:00 --job-name=l5t93b_run scripts/slurm/l5_t93_run.sbatch
# Output: $SCRATCH/l5_twoway/t93b/<id>/run.out, run.log and the job log logs/l5_twoway/t93/b/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=10
#SBATCH --output=logs/l5_twoway/t93/b/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t93b/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
echo "job ${SLURM_JOB_ID:-login} T93b run start $(date -Is) node $(hostname)"
IDS="none flap edge twist axial all Va Vb Vab all_s0"
for c in $IDS; do
  [ -f "$SCRATCH/l5_twoway/t93b/$c/run.fst" ] || { echo "no deck for $c"; exit 2; }
  ( t0=$(date +%s); scripts/aeroenv.sh python -u tools/l5tw_t93_swap.py run "$c" 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'; echo "$c wall $(( $(date +%s) - t0 )) s" ) &
done
wait
echo "run end $(date -Is)"
