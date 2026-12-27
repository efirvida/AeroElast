#!/bin/bash
# T140 item 5: the COMMITTED tests/validation/bem/test_twist_estimator_box_skin_t53.py (git show HEAD, copy under $SCRATCH/tmp/l5_t140/committed; its one
# REPO line points at the checkout, logs/l5_twoway/t140/committed_test_path_diff.txt) on the working tree with the fixed tools/l5tw_t33_twist_diag.py.
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t140_t53 logs/l5_twoway/t140/box_skin_t53_committed.sbatch
#SBATCH --export=ALL
#SBATCH --output=logs/l5_twoway/t140/job-%x-%j.out
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
export TMPDIR=$SCRATCH/tmp/l5_t140/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) HEAD $(git rev-parse --short HEAD); tree: $(git status --short | tr '\n' ';')"
echo "md5: $(md5sum tools/l5tw_t33_twist_diag.py tools/l5tw_t30_delta_split.py src/aeroelast/solvers/bem/fsi_participant.py logs/l5_twoway/t137/reads_t137.json | tr '\n' ';')"
scripts/aeroenv.sh python -m pytest "$SCRATCH/tmp/l5_t140/committed/test_committed_box_skin_t53.py" -rA -s -q -p no:cacheprovider --rootdir="$PWD" \
  --basetemp="$TMPDIR/pytest" 2>&1 | grep -v "^\s*$" | grep -v -i "$FILT" | tail -n 40
rc=${PIPESTATUS[0]}
echo "end $(date -Is) pytest rc=$rc"
exit "$rc"
