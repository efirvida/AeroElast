#!/bin/bash
# L5 T64 (odd/tasks/l5-two-way.md T64, S5 S11): pytest targets on the working tree, streamed one line per test.
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t64_red TARGETS="tests/validation/bem/test_production_load_conservation.py" scripts/slurm/l5_t64_tests.sbatch
#   SNAPSRC=<dir>/src runs the same tests against a frozen copy of src (the HEAD snapshot of T64: the BEFORE numbers); proof of the import path is printed.
#   TARGETS="tests/validation/bem tests/bem" (default) needs --partition=sequana_cpu --time=02:00:00 (T58: the dev partition's 19 min are not enough).
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t64/tests-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${TARGETS:=tests/validation/bem tests/bem}"
export TMPDIR=$SCRATCH/tmp/l5_t64/tests-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
if [ -n "${SNAPSRC:-}" ]; then export PYTHONPATH="$SNAPSRC"; scripts/aeroenv.sh python -c "import aeroelast.solvers.bem.force_projection as m; print('IMPORT PROOF', m.__file__)" 2>&1 | grep 'IMPORT PROOF'; fi
echo "job ${SLURM_JOB_ID:-login} targets=[$TARGETS] start $(date -Is)"
# shellcheck disable=SC2086
scripts/aeroenv.sh python -m pytest $TARGETS -v -s -p no:cacheprovider --basetemp="$TMPDIR/bt" --no-header -rfE --durations=10 2>&1 | grep -v -i 'openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active' | grep -v 'PASSED'
echo "pytest exit: ${PIPESTATUS[0]}"
echo "end $(date -Is)"
