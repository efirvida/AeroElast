#!/bin/bash
# L5 T64 (odd/tasks/l5-two-way.md T64, S5 S11): attribution of the moved rated tip twist of tests/validation/blade/test_blade_rated_twist.py (13.5359 % -> 0.6435 % against Zhou's -3.60 deg) to the length part and the end-rule part of the correction:
# the same two tests under four integration rules (tools/l5tw_t64_variant.py): old, length_only, end_only, new.  Measurement only.
#   sbatch --partition=sequana_cpu --ntasks=4 --time=01:30:00 --job-name=l5t64_var scripts/slurm/l5_t64_variants.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t64/variants-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t64/variants-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONPATH="$PWD/tools"
F='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} start $(date -Is)"
rc=0
for v in old length_only end_only new; do
  echo "=== T64_VARIANT=$v $(date -Is)"
  T64_VARIANT=$v scripts/aeroenv.sh python -m pytest tests/validation/blade/test_blade_rated_twist.py -k "test_rated_twist_under_production_loads or the_two_moment_applications_agree_in_sign" -p l5tw_t64_variant -v -s -p no:cacheprovider --basetemp="$TMPDIR/bt_$v" --no-header 2>&1 | grep -v -i "$F" | grep -E 'T64 variant|tip torsion|production projector|_section_couples|passed|failed|error|Error|ERROR|^E |no tests ran'
  vrc=${PIPESTATUS[0]}
  echo "pytest exit ($v): $vrc"
  [ "$vrc" -ne 0 ] && rc=$vrc
done
echo "end $(date -Is)"
exit "$rc"
