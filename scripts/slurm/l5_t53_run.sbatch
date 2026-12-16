#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t53/%x-%j.out
# L5 T53 (W3 0.95 R twist diagnosis): STEP=reads (the TE-excluded reads of the three fields) | bd (BeamDyn under the field loads, two twist definitions).
# usage (repo root): sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t53_reads --export=ALL,STEP=reads scripts/slurm/l5_t53_run.sbatch
#                    sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t53_bd    --export=ALL,STEP=bd    scripts/slurm/l5_t53_run.sbatch
# TMPDIR is a per-job directory under $SCRATCH/tmp/l5_t53 and is never cleaned here; BeamDyn cases live under $SCRATCH/l5_twoway/t53/bd (outside the repository).
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${STEP:?reads | bd}"
export TMPDIR=$SCRATCH/tmp/l5_t53/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
OUT=logs/l5_twoway/t53
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} STEP=$STEP tree $(git rev-parse --short HEAD) start $(date -Is)"
echo "README (pre-run text) md5: $(md5sum $OUT/README.md)"
rc=0
case "$STEP" in
  reads)
    run() { # field snapshot
      SNAP=$2
      scripts/aeroenv.sh env PYTHONPATH=$SNAP/src:$PWD python -u tools/l5tw_t53_reads.py --field "$1" --snap "$SNAP" --out $OUT/reads_$1.json 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
      [ "${PIPESTATUS[0]}" = 0 ] || rc=1
    }
    run t51 $SCRATCH/tmp/l5_t51/snap
    run o20 $SCRATCH/tmp/l5_t22/snap
    run o30 $SCRATCH/tmp/l5_t22/snap
    ;;
  bd)
    scripts/aeroenv.sh python -u tools/l5tw_t53_bd.py --work $SCRATCH/l5_twoway/t53/bd --out $OUT/bd.json 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
    [ "${PIPESTATUS[0]}" = 0 ] || rc=1
    ;;
  *) echo "unknown STEP $STEP"; rc=2 ;;
esac
echo "exit $rc"
echo "end $(date -Is)"
exit $rc
