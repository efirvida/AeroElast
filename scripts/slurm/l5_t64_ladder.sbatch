#!/bin/bash
# L5 T64 (odd/tasks/l5-two-way.md T64, S5 S11): the before / after ladder of the nodal resultants against CCBlade's own integrals (tools/l5tw_t64_ladder.py; pre-set readings logs/l5_twoway/t64/README.md).
#   MODE=before: rigid twin only, on the frozen HEAD src (SNAPSRC=$SCRATCH/tmp/l5_t64/head/src): the projector before T64 -> logs/l5_twoway/t64/ladder_before_rigid.json
#   MODE=after : rigid twin + the stored mean states of runs 11786724 (key off) and 11789095 (key on), the working tree -> logs/l5_twoway/t64/ladder_after.json
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t64_lbefore --export=ALL,MODE=before,SNAPSRC=$SCRATCH/tmp/l5_t64/head/src scripts/slurm/l5_t64_ladder.sbatch
#   sbatch --partition=sequana_cpu --ntasks=4 --time=01:00:00 --job-name=l5t64_lafter --export=ALL,MODE=after scripts/slurm/l5_t64_ladder.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t64/ladder-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${MODE:?before or after}"
export TMPDIR=$SCRATCH/tmp/l5_t64/ladder-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
F='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
ON=$SCRATCH/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095; OFF=$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724
echo "job ${SLURM_JOB_ID:-login} MODE=$MODE start $(date -Is)"
rc=0
if [ "$MODE" = before ]; then
  : "${SNAPSRC:?the HEAD src copy}"; export PYTHONPATH="$SNAPSRC"
  scripts/aeroenv.sh python -u tools/l5tw_t64_ladder.py --rigid-only --on "$ON" --out logs/l5_twoway/t64/ladder_before_rigid.json 2>&1 | grep -v -i "$F"
  rc=${PIPESTATUS[0]}
else
  scripts/aeroenv.sh python -u tools/l5tw_t64_ladder.py --off "$OFF" --on "$ON" --out logs/l5_twoway/t64/ladder_after.json 2>&1 | grep -v -i "$F"
  rc=${PIPESTATUS[0]}
fi
echo "ladder exit: $rc"
echo "end $(date -Is)"
exit "$rc"
