#!/bin/bash
# L5 T64 (odd/tasks/l5-two-way.md T64, S5 S11): re-measure the validation-matrix groups whose test files drive the force projector, against the stored baseline (NO --write: the store is not touched).
#   sbatch --partition=sequana_cpu --ntasks=4 --time=03:00:00 --job-name=l5t64_matrix --export=ALL,GROUPS_LIST="27 20 35" scripts/slurm/l5_t64_matrix.sbatch
#   27 = tests/validation/blade/test_blade_rated_twist.py (3 rows), 20 = test_blade_twist_anchor_beam.py (1 row), 35 = parity/test_thin_walled_tube_projection.py (1 row).
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t64/matrix-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${GROUPS_LIST:=27 20 35}"
export TMPDIR=$SCRATCH/tmp/l5_t64/matrix-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
F='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} groups=[$GROUPS_LIST] start $(date -Is)"
for g in $GROUPS_LIST; do
  echo "=== group $g $(date -Is)"
  scripts/aeroenv.sh python tools/validation_matrix.py regression --group "$g" 2>&1 | grep -v -i "$F" | tail -n 60
  echo "regression rc: ${PIPESTATUS[0]}"
done
echo "end $(date -Is)"
