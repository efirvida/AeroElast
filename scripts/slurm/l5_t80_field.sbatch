#!/bin/bash
# L5 T80 (odd/tasks/l5-two-way.md T78 -> T80; spec odd/tasks/l5-causal-study.md H.2 test 2; README logs/l5_twoway/t80/README.md section 1): the geometry the production participant of run 11790528 hands the BEM
# for the mean field (means.npz), as increments over the reference per strip: tools/l5tw_t80_reverse_swap.py `field`; aeroelast is imported from the run's own src snapshot snap60 (the import proof is printed, exit 5 otherwise).
# No BEM evaluation, no shell solve.
#   sbatch --partition=sequana_cpu_dev --ntasks=2 --time=00:19:00 --job-name=l5t80_field scripts/slurm/l5_t80_field.sbatch
# Output: logs/l5_twoway/t80/field.json and the job log logs/l5_twoway/t80/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=2
#SBATCH --output=logs/l5_twoway/t80/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
RUN=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528
SNAP=$SCRATCH/tmp/l5_t64/snap60
export PYTHONPATH=$SNAP/src
export TMPDIR=$SCRATCH/tmp/l5_t80/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
echo "job ${SLURM_JOB_ID:-login} T80 field start $(date -Is); snapshot commit: $(head -n 1 "$SNAP/COMMIT")"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
st=$(sacct -j "${RUN##*-}" -X -n -P -o State,ExitCode 2>/dev/null | head -1); echo "run job state: $st"
[ "$st" = "COMPLETED|0:0" ] || { echo "run ${RUN##*-} is not COMPLETED 0:0"; exit 2; }
scripts/aeroenv.sh python -u tools/l5tw_t80_reverse_swap.py field --run "$RUN" --snap-src "$SNAP/src" --out logs/l5_twoway/t80/field.json 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
rc=${PIPESTATUS[0]}
echo "field rc $rc end $(date -Is)"
exit "$rc"
