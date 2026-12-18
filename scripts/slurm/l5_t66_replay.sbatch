#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t66/replay-%x-%j.out
# L5 T66 (odd/tasks/l5-two-way.md S5 S11): tools/l5tw_t66_replay.py on the stored states of run 11789095, for the tree before T66 or after it.
#   before: sbatch --partition=sequana_cpu_dev --ntasks=4 --job-name=t66_before --export=ALL,WHICH=before,SNAPSRC=$SCRATCH/tmp/l5_t66/headpkg/src scripts/slurm/l5_t66_replay.sbatch
#   after : sbatch --partition=sequana_cpu_dev --ntasks=4 --job-name=t66_after  --export=ALL,WHICH=after scripts/slurm/l5_t66_replay.sbatch
#   in-process (one participant, the engine of the tree before T66 as a second pass; the bit-identity of the loads):
#          sbatch --partition=sequana_cpu_dev --ntasks=4 --job-name=t66_inproc --export=ALL,WHICH=inproc,HEADENGINE=$SCRATCH/tmp/l5_t66/headpkg/src/aeroelast/solvers/bem/engine.py scripts/slurm/l5_t66_replay.sbatch
# SNAPSRC (a `git archive HEAD src/aeroelast` copy) goes on PYTHONPATH; the tool prints where `aeroelast` was imported from.
# The two separate-process runs (before / after) are NOT bit-identical to each other for a reason that is not the engine (README of T66); the in-process pair is the comparison.
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${WHICH:=after}" "${RUN:=$SCRATCH/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095}"
export TMPDIR=$SCRATCH/tmp/l5_t66/replay-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
[ -n "${SNAPSRC:-}" ] && export PYTHONPATH="$SNAPSRC"
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) which=$WHICH run=$RUN head=$(git rev-parse --short HEAD) snapsrc=${SNAPSRC:-none}"
scripts/aeroenv.sh python -u tools/l5tw_t66_replay.py --run "$RUN" --out logs/l5_twoway/t66/replay_$WHICH.npz ${HEADENGINE:+--head-engine "$HEADENGINE" --out-head logs/l5_twoway/t66/replay_${WHICH}_head.npz} 2>&1 \
  | grep --line-buffered -v -i 'openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "exit ${PIPESTATUS[0]} end $(date -Is)"
