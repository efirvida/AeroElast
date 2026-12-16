#!/bin/bash
# L5 T61 (odd/tasks/l5-two-way.md T61, S5 S11): the new test files (incl. the T53 agreement test on the N20 participant) plus the BEM suites on the working tree (PRESERVE).
#   sbatch --partition=sequana_cpu --ntasks=4 --time=02:00:00 --job-name=l5t61_tests scripts/slurm/l5_t61_tests.sbatch   (T58: the dev partition's 19 min were not enough for tests/validation/bem)
#   TARGETS="tests/validation/bem tests/bem" is the default; override with TARGETS="<paths>".
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t61/tests-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${TARGETS:=tests/validation/bem tests/bem}"
export TMPDIR=$SCRATCH/tmp/l5_t61/tests-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
echo "job ${SLURM_JOB_ID:-login} targets=[$TARGETS] start $(date -Is)"
# shellcheck disable=SC2086
# streamed, one line per test (-v) so a time-out still leaves the partial result in the log
scripts/aeroenv.sh python -m pytest $TARGETS -v -p no:cacheprovider --basetemp="$TMPDIR/bt" --no-header -rfE --durations=10 2>&1 | grep -v -i 'openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|PASSED'
echo "pytest exit: ${PIPESTATUS[0]}"
echo "end $(date -Is)"
