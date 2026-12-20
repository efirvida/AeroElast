#!/bin/bash
# L5 T80b (logs/l5_twoway/t80/README.md sections 8.2, 8.4): the static replay of the mean field of run 11790528 (N20, snap60) with and without the pitching moment Mp, dead and follower load direction,
# rigid twin of each definition: tools/l5tw_t80_reverse_swap.py `replay`.  No shell solve, no coupled run, nothing under src/.
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t80b_replay scripts/slurm/l5_t80b_replay.sbatch
# Output: logs/l5_twoway/t80/t80b_replay.json and the job log logs/l5_twoway/t80/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t80/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
RUN=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528
SNAP=$SCRATCH/tmp/l5_t64/snap60
export PYTHONPATH=$SNAP/src
export TMPDIR=$SCRATCH/tmp/l5_t80/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
echo "job ${SLURM_JOB_ID:-login} T80b replay start $(date -Is); snapshot commit: $(head -n 1 "$SNAP/COMMIT")"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
st=$(sacct -j "${RUN##*-}" -X -n -P -o State,ExitCode 2>/dev/null | head -1); echo "run job state: $st"
[ "$st" = "COMPLETED|0:0" ] || { echo "run ${RUN##*-} is not COMPLETED 0:0"; exit 2; }
scripts/aeroenv.sh python -u tools/l5tw_t80_reverse_swap.py replay --run "$RUN" --snap-src "$SNAP/src" --out logs/l5_twoway/t80/t80b_replay.json 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
rc=${PIPESTATUS[0]}
echo "replay rc $rc end $(date -Is)"
exit "$rc"
