#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t141/%x-%j.out
# L5 T141: the strengthened box_skin / T53 test (STEP test), then its mutation check (STEP mut).  Pre-set: logs/l5_twoway/t141/README.md.
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t141 --export=ALL,STEP=all,REV=$(git rev-parse --short HEAD) scripts/slurm/l5_t141_run.sbatch
# TMPDIR is a per-job directory under $SCRATCH/tmp/l5_t141 and is never cleaned here.  Compute nodes have no git: REV comes from the login node.
# STEP=mut alone needs CACHE=<measured.json of a real run> (default: the one STEP test writes).
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${STEP:=all}" "${REV:=unknown}"
D=logs/l5_twoway/t141
T=tests/validation/bem/test_twist_estimator_box_skin_t53.py
: "${CACHE:=$PWD/$D/measured.json}"
export TMPDIR=$SCRATCH/tmp/l5_t141/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} STEP=$STEP tree $REV start $(date -Is)"
echo "pre-set md5 now: $(md5sum $D/README.md) | recorded: $(head -1 $D/PRESET.md5)"
echo "test md5: $(md5sum $T) | reference md5: $(md5sum logs/l5_twoway/t137/reads_t137.json)"
echo "tools md5: $(md5sum tools/l5tw_t30_delta_split.py tools/l5tw_t33_twist_diag.py | tr '\n' ' ')"
rc=0
if [ "$STEP" = all ] || [ "$STEP" = test ]; then
  scripts/aeroenv.sh env PYTHONPATH="$PWD/$D" python -m pytest "$T" -p t141_report \
    -rA -s -q -p no:cacheprovider --basetemp="$TMPDIR/pytest" 2>&1 | grep -v "^\s*$" | grep -v -i "$FILT" | tail -n 150
  rc=${PIPESTATUS[0]}
  echo "pytest rc=$rc $(date -Is)"
fi
if [ "$STEP" = all ] || [ "$STEP" = mut ]; then
  # runs whatever rc is: a red strengthened test is a finding, and the mutations are judged against the control M0
  mkdir -p "$D/mut"
  for m in M0 M1 M2 M3 M4 M5 M6 M7 M8 M9; do
    scripts/aeroenv.sh env PYTHONPATH="$PWD/$D" T141_MUT=$m T141_CACHE="$CACHE" T141_SCRATCH="$TMPDIR/mut" python -m pytest "$T" -p t141_mutate \
      -rA -s -q -p no:cacheprovider --basetemp="$TMPDIR/pytest-$m" > "$D/mut/$m.txt" 2>&1
    echo "mutation $m pytest rc=$? : $(grep -c '^PASSED' "$D/mut/$m.txt") passed, $(grep -c '^FAILED' "$D/mut/$m.txt") failed, $(grep -c '^ERROR' "$D/mut/$m.txt") errors"
  done
  echo "tracked reference md5 after the mutations: $(md5sum logs/l5_twoway/t137/reads_t137.json)"
fi
echo "end $(date -Is) rc=$rc"
exit "$rc"
