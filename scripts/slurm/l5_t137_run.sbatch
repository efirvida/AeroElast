#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t137/%x-%j.out
# L5 T137: regenerate the T53 reads on the corrected mesher (STEP regen), then run the four tests (STEP test).  Pre-set: logs/l5_twoway/t137/README.md.
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t137 --export=ALL,STEP=all,REV=$(git rev-parse --short HEAD) scripts/slurm/l5_t137_run.sbatch
# TMPDIR is a per-job directory under $SCRATCH/tmp/l5_t137 and is never cleaned here.  Compute nodes have no git: REV comes from the login node.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${STEP:=all}" "${REV:=unknown}"
D=logs/l5_twoway/t137
export TMPDIR=$SCRATCH/tmp/l5_t137/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} STEP=$STEP tree $REV start $(date -Is)"
echo "pre-set md5 now: $(md5sum $D/README.md) | recorded: $(cat $D/PRESET.md5)"
echo "test md5: $(md5sum tests/validation/bem/test_twist_estimator_box_skin_t53.py)"
rc=0
if [ "$STEP" = all ] || [ "$STEP" = regen ]; then
  scripts/aeroenv.sh env PYTHONPATH="$PWD" python -u $D/regen.py 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
  rc=${PIPESTATUS[0]}
  echo "regen rc=$rc $(date -Is)"
fi
if [ "$rc" = 0 ] && { [ "$STEP" = all ] || [ "$STEP" = test ]; }; then
  scripts/aeroenv.sh env PYTHONPATH="$PWD/$D" python -m pytest tests/validation/bem/test_twist_estimator_box_skin_t53.py -p t137_report \
    -rA -s -q -p no:cacheprovider --basetemp="$TMPDIR/pytest" 2>&1 | grep -v "^\s*$" | grep -v -i "$FILT" | tail -n 120
  rc=${PIPESTATUS[0]}
  echo "pytest rc=$rc"
fi
echo "end $(date -Is) rc=$rc"
exit "$rc"
