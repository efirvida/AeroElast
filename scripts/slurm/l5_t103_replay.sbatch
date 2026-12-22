#!/bin/bash
# L5 T103 (logs/l5_twoway/t103/README_addendum1.md section 7): the static replay of the stored mean field of run 11790528 (N20, snap60), dead and follower, rigid twin: tools/l5tw_t103_replay.py `replay`.
# No shell solve, no coupled run, nothing under src/.  Meant for the login node (a few minutes after the participant build); `sbatch` works too:
#   RUN=... SNAP=... MEANS=... OUT=... bash scripts/slurm/l5_t103_replay.sbatch      (defaults: N20, run 11790528)
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t103/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
RUN=${RUN:-$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528}
SNAP=${SNAP:-$SCRATCH/tmp/l5_t64/snap60}
MEANS=${MEANS:-logs/l5_twoway/t64/long/means.npz}
OUT=${OUT:-logs/l5_twoway/t103/replay_n20.json}
export PYTHONPATH=$SNAP/src
export TMPDIR=$SCRATCH/tmp/l5_t103/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
echo "job ${SLURM_JOB_ID:-login} T103 replay start $(date -Is); snapshot commit: $(head -n 1 "$SNAP/COMMIT")"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
scripts/aeroenv.sh python -u tools/l5tw_t103_replay.py replay --run "$RUN" --means "$MEANS" --snap-src "$SNAP/src" --out "$OUT" 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
rc=${PIPESTATUS[0]}
echo "replay rc $rc end $(date -Is)"
exit "$rc"
