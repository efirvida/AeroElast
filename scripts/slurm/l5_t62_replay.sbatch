#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t62/replay-%x-%j.out
# L5 T62 M2 / M3: replay of the 17 CCBlade calls of one BEM evaluation on stored deformed states of a coupled run (tools/l5tw_t62_replay.py, README sections 0-1).
# usage (repo root):  sbatch --partition=sequana_cpu_dev --ntasks=4 --job-name=t62_replay_t59 scripts/slurm/l5_t62_replay.sbatch
#   env: LABEL (t59 | t51), RUN (run dir), TIMES (space separated simulated times, default the snapshots below)
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${LABEL:=t59}" "${RUN:=$SCRATCH/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095}" "${TIMES:=2 4 10 20 30 40 54 56 58 60}"
export TMPDIR=$SCRATCH/tmp/l5_t62/replay-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) label=$LABEL run=$RUN times=$TIMES tree=$(git rev-parse --short HEAD)+working-tree"
scripts/aeroenv.sh python -u tools/l5tw_t62_replay.py --run "$RUN" --census logs/l5_twoway/t62/census_$LABEL.npz --times $TIMES --out logs/l5_twoway/t62/replay_$LABEL.json 2>&1 \
  | grep -v -i 'openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "end $(date -Is)"
